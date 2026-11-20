//! CP2K single-point (`ENERGY` / `ENERGY_FORCE`) output reader.
//!
//! A single-point run prints no `MD| Step number`, so it shares no anchor with
//! [`super::cp2k_md`] — and none of its blocks either. Where the MD log dumps
//! coordinates and forces as two xyz blocks, a single point prints tables:
//!
//! ```text
//!  MODULE QUICKSTEP: ATOMIC COORDINATES IN ANGSTROM      <- coordinates
//!    Atom Kind Element         X             Y             Z       Z(eff)  Mass
//!       1    1 O     8      0.010480     15.694100     10.158000  6.0000  15.9994
//!  ...
//!  *** SCF run converged in     4 steps ***
//!  ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]     -8399.118581052152877  <- the anchor
//!  FORCES| Atomic forces [hartree/bohr]                 <- forces
//!  FORCES|   Atom     x               y               z               |f|
//!  FORCES|      1  1.22541206E-02 -1.80351825E-02  7.92236219E-03   2.31990324E-02
//!  ...
//!  STRESS| Analytical stress tensor [bar]               <- stress
//! ```
//!
//! # Frame layout
//!
//! The anchor is the `ENERGY|` line. Coordinates and cell are looked for
//! BACKWARDS from it, forces and stress FORWARDS, each bounded by the
//! neighbouring anchors. That ordering is CP2K's own, and anchoring this way
//! means a file made by concatenating N single-point outputs — which is how
//! people hand a batch of FP calculations to a dataset builder — reads as N
//! frames with no extra work.
//!
//! A file carrying two CP2K headers but one energy (a run that died and was
//! redone in place) therefore takes the SECOND header's coordinates: the ones
//! belonging to the energy that was actually reached.
//!
//! # What is dropped
//!
//! Frames whose SCF did not converge, whose coordinates / cell / forces are
//! missing or truncated, whose force count differs from the atom count, or
//! whose composition differs from the first frame. A dropped frame is counted
//! and skipped; it never aborts the file, because a batch of FP jobs always
//! contains a few that did not finish. The SCF verdict is the nearest `SCF run`
//! line above the energy; a frame with none is kept, as the MD reader does.
//! FIST (force-field) output is not read at all: only the `MODULE QUICKSTEP:`
//! coordinate table is recognised, so a FIST frame counts as incomplete.
//!
//! Stress is the one optional quantity: a run without `STRESS_TENSOR` prints no
//! such block, and the frame is still perfectly good training data — it just
//! carries no virial.
//!
//! # Units
//!
//! Energy and stress carry their unit in the text and it is read from there.
//! Forces are printed in atomic units (Hartree/Bohr) in both block formats, the
//! new one saying so in its header and the old one not.
//!
//! The stress tensor keeps CP2K's own sign (positive = compression), matching
//! [`ferro_core::Frame::stress`].

use std::collections::HashMap;
use std::path::Path;

use anyhow::{bail, Context, Result};
use ferro_core::units::{convert_energy, convert_pressure, EnergyUnit, PressureUnit, BOHR_TO_ANG, HARTREE_TO_EV};
use ferro_core::{Atom, Cell, Frame, Trajectory};
use nalgebra::{Matrix3, Vector3};

use super::aimd::{AimdFormat, AimdStats};

/// Releases whose single-point log layout is read without comment.
///
/// 2025 is the fixture (`tests/5Al_0003_1500K_f394.out`) and 2026 carried its
/// layout forward unchanged. There is a second supported generation, 2023–2024,
/// which differs in two blocks; it parses too but says so, because ferro has no
/// single-point output from those releases to check against — only AIMD ones,
/// from which the block shapes were read off.
const VERIFIED_MAJORS: &[&str] = &["2025", "2026"];

/// Generations whose block layout is implemented, for the note's wording.
const SUPPORTED_GENERATIONS: &str = "2023-2024 and 2025-2026";

/// Says whether `version` is one ferro reads silently, and what to check if not.
///
/// Travels out through [`AimdStats`] rather than being printed here: `collect`
/// reads dozens of files in a row and a library that prints cannot be silenced.
///
/// Not shared with `cp2k_md.rs` / `qe_out.rs`: each judges its own reader's
/// verified releases (review D-4).
fn version_note(version: Option<&str>) -> Option<String> {
    let Some(v) = version else {
        return Some(format!(
            "no `CP2K| version string` line, so the release could not be checked; \
             ferro implements {SUPPORTED_GENERATIONS}"
        ));
    };
    let major = v.split('.').next().unwrap_or(v);
    if VERIFIED_MAJORS.contains(&major) {
        return None;
    }
    Some(format!(
        "CP2K {v}: ferro implements {SUPPORTED_GENERATIONS} and has a fixture only \
         for 2025-2026. This release is outside that fixture; the file was read with \
         whichever of the two layouts it matched — spot-check one frame's energy and forces \
         before training on it"
    ))
}

/// Headers of the stress tensor block, as `cp2k_md`'s `tag::STRESS` (kept per reader, as the
/// rest of the anchors are). `Numerical` is STRESS_TENSOR NUMERICAL, which used to be dropped
/// (review 2026-11-13 C1-6); `STRESS TENSOR` is CP2K <= 7.1.
const STRESS_HEADS: &[&[&str]] = &[
    &["STRESS|", "Analytical", "stress", "tensor"],
    &["STRESS|", "Numerical", "stress", "tensor"],
    &["STRESS", "TENSOR"],
];

/// True when the line's leading tokens match `tokens`.
///
/// Same three lines as `qe_out.rs::starts_with_tokens`, `cp2k_md.rs::line_matches`
/// and the loop in `aimd.rs::run_type`; left unshared on purpose (review D-2):
/// cp2k_md / cp2k_sp share no code by the user's 2026-09-22 decision, and a
/// three-line helper is not worth a cross-file dependency.
fn starts_with_tokens(line: &str, tokens: &[&str]) -> bool {
    let mut it = line.split_whitespace();
    tokens.iter().all(|t| it.next() == Some(*t))
}

// 单位标注在方括号里:"STRESS| Analytical stress tensor [bar]" -> "bar"
// Also in `cp2k_md.rs`, unshared on purpose (see `energy_to_ev`)
fn unit_in_brackets(line: &str) -> Option<&str> {
    let start = line.find('[')?;
    let end = line[start..].find(']')? + start;
    Some(line[start + 1..end].trim())
}

// 能量行的单位标注在版本间换过两次括号:
//   <=7.1    ENERGY| Total FORCE_EVAL ( QS ) energy (a.u.):   -1766.2
//   8.1-2024 ENERGY| Total FORCE_EVAL ( QS ) energy [a.u.]:    -551.5
//   2025+    ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]   -75.6
// 取"数值前一个 token",不能取"第一个括号" —— 行里更早还有一个 `( QS )`
fn energy_unit(line: &str) -> Option<&str> {
    let toks: Vec<&str> = line.split_whitespace().collect();
    let t = toks.get(toks.len().checked_sub(2)?)?;
    Some(
        t.trim_end_matches(':')
            .trim_start_matches(['[', '('])
            .trim_end_matches([']', ')']),
    )
}

/// Also in `cp2k_md.rs`: the unit names are looked up in `ferro_core::units`, the
/// extraction (`energy_unit`) stays per reader (2026-09-22: cp2k_md / sp share no code).
fn energy_to_ev(line: &str) -> Result<f64> {
    let unit = energy_unit(line).unwrap_or("");
    let Some(unit) = EnergyUnit::from_name(unit) else {
        bail!("unknown energy unit `[{unit}]` in: {}", line.trim());
    };
    let v: f64 = line
        .split_whitespace()
        .last()
        .context("energy line has no value")?
        .parse()
        .with_context(|| format!("cannot parse energy in: {}", line.trim()))?;
    Ok(convert_energy(v, unit, EnergyUnit::EV))
}

/// Also in `cp2k_md.rs`, as `energy_to_ev` is.
fn stress_unit(line: &str) -> Result<PressureUnit> {
    let unit = unit_in_brackets(line).unwrap_or("");
    PressureUnit::from_name(unit).with_context(|| format!(
        "unknown stress unit `[{unit}]`; STRESS_UNIT is a CP2K input keyword, \
         so ferro reads it from the text rather than guessing"
    ))
}

/// One row of the coordinate table: `idx kind symbol Z x y z Z(eff) mass`.
///
/// Nine fields exactly. The element column is really two — the symbol and the
/// atomic number — which is why `Kind` cannot simply be read as "the column
/// before the symbol" in the force table below.
fn coord_row(line: &str) -> Option<(usize, String, Vector3<f64>)> {
    let f: Vec<&str> = line.split_whitespace().collect();
    if f.len() != 9 {
        return None;
    }
    f[0].parse::<usize>().ok()?;
    let kind: usize = f[1].parse().ok()?;
    if !f[2].chars().all(|c| c.is_ascii_alphabetic()) {
        return None;
    }
    f[3].parse::<u32>().ok()?;
    let x: f64 = f[4].parse().ok()?;
    let y: f64 = f[5].parse().ok()?;
    let z: f64 = f[6].parse().ok()?;
    Some((kind, f[2].to_string(), Vector3::new(x, y, z)))
}

/// Reads the coordinate table whose header is at `head`.
///
/// Returns the kind index, element symbol and position of every atom. The rows
/// do not start at a fixed offset — 6.1 puts a blank line between the column
/// header and the first row and 2025 does not — so the search is for the first
/// line that parses as a row, then rows until one does not.
fn read_coord_table(lines: &[&str], head: usize, hi: usize) -> Option<Vec<(usize, String, Vector3<f64>)>> {
    let mut out = Vec::new();
    for l in lines.iter().take(hi).skip(head + 1) {
        match coord_row(l) {
            Some(r) => out.push(r),
            // 还没开始收就继续找表头下面的空行与列名行;已经收过就说明表结束了
            None if out.is_empty() => continue,
            None => break,
        }
    }
    (!out.is_empty()).then_some(out)
}

/// `1. Atomic kind: Fe1   Number of atoms:  6` -> `{1: "Fe1"}`.
///
/// The kind NAME is what the CP2K input called the species and it need not be
/// the element: `Fe1`/`Fe2` for two spin guesses, or an outright different
/// symbol when a site was substituted. It is kept as [`Atom::label`] so that
/// both readings survive; see `docs/src/data-model.md`.
fn read_kind_names(lines: &[&str], lo: usize, hi: usize) -> HashMap<usize, String> {
    let mut out = HashMap::new();
    for l in lines.iter().take(hi).skip(lo) {
        let f: Vec<&str> = l.split_whitespace().collect();
        if f.len() < 4 || f[1] != "Atomic" || f[2] != "kind:" {
            continue;
        }
        if let Ok(idx) = f[0].trim_end_matches('.').parse::<usize>() {
            out.insert(idx, f[3].to_string());
        }
    }
    out
}

/// Reads the three `CELL| Vector` rows into a row-major matrix.
///
/// Matches `CELL|` exactly: a 2025 output also prints `CELL_TOP|` and
/// `CELL_REF|` blocks with the same shape, and `starts_with("CELL")` would take
/// whichever came last.
///
/// The vector components are printed to three decimals while `|a|` gets six.
/// Rebuilding from lengths and angles would be more precise but would force the
/// a axis onto x, and releases up to 7.1 print only three decimals for the
/// lengths too, so there is nothing to rebuild from there. The resulting volume
/// error is ~1e-4 relative, i.e. <4e-3 eV of virial at 20 GPa — well under the
/// error a model trained on it would carry anyway.
fn read_cell(lines: &[&str], lo: usize, hi: usize) -> Option<(Matrix3<f64>, [bool; 3])> {
    let mut m = [[0.0_f64; 3]; 3];
    let mut seen = [false; 3];
    let mut pbc = [true; 3];
    for l in lines.iter().take(hi).skip(lo) {
        let f: Vec<&str> = l.split_whitespace().collect();
        if f.first() != Some(&"CELL|") {
            continue;
        }
        if f.get(1) == Some(&"Periodicity") {
            // XYZ (CP2K's default) when unrecognised, unlike the input reader: see `cp2k_periodic`
            pbc = f.get(2).and_then(|p| super::cp2k::cp2k_periodic(p)).unwrap_or([true; 3]);
            continue;
        }
        if f.get(1) != Some(&"Vector") {
            continue;
        }
        let row = match f.get(2) {
            Some(&"a") => 0,
            Some(&"b") => 1,
            Some(&"c") => 2,
            _ => continue,
        };
        // 分量在 `[angstrom]:` 之后。2025 的 CELL_TOP| 那行少一个 `]:`,
        // 按 token 找而不是按固定列号,两种写法都对
        let at = f.iter().position(|t| t.starts_with("[angstrom"))? + 1;
        for (c, slot) in m[row].iter_mut().enumerate() {
            *slot = f.get(at + c)?.parse().ok()?;
        }
        seen[row] = true;
    }
    seen.iter().all(|s| *s).then(|| {
        let flat: Vec<f64> = m.iter().flatten().copied().collect();
        (Matrix3::from_row_slice(&flat), pbc)
    })
}

/// Factor from the unit in the force table header to eV/Å.
///
/// `FORCE_EVAL%PRINT%FORCES%FORCE_UNIT` is an input keyword, so the unit is read from the
/// header (`[hartree/bohr]` in 2025+, `[a.u.]` before), as `stress_unit` reads STRESS_UNIT.
/// Assuming atomic units read an `eV/angstrom` table 51.4x too large.
fn force_factor(head: &str) -> Result<f64> {
    let unit = unit_in_brackets(head).unwrap_or("");
    match unit.to_ascii_lowercase().as_str() {
        "hartree/bohr" | "a.u." => Ok(HARTREE_TO_EV / BOHR_TO_ANG),
        "ev/angstrom" => Ok(1.0),
        _ => bail!(
            "unknown force unit `[{unit}]` in: {}; FORCE_UNIT is a CP2K input keyword, \
             so ferro reads it from the text rather than guessing",
            head.trim()
        ),
    }
}

/// Reads the force block whose header is at `head`, in whichever of the two formats.
///
/// Returns forces in eV/Å, converted from the unit the header names.
fn read_forces(lines: &[&str], head: usize, hi: usize) -> Result<Option<Vec<Vector3<f64>>>> {
    let factor = force_factor(lines[head])?;
    let mut out: Vec<Vector3<f64>> = Vec::new();
    for l in lines.iter().take(hi).skip(head + 1) {
        let f: Vec<&str> = l.split_whitespace().collect();
        // 2025+: `FORCES|  <i>  <x> <y> <z> <|f|>`, the block ends at `FORCES| Sum`
        let v = if f.first() == Some(&"FORCES|") {
            if f.len() != 6 || f[1].parse::<usize>().is_err() {
                if out.is_empty() { continue } else { break }
            }
            Some((f[2], f[3], f[4]))
        // <=2024: `<i> <kind> <symbol> <x> <y> <z>`, the block ends at `SUM OF ATOMIC FORCES`
        } else if f.len() == 6
            && f[0].parse::<usize>().is_ok()
            && f[1].parse::<usize>().is_ok()
            && f[2].chars().all(|c| c.is_ascii_alphabetic())
        {
            Some((f[3], f[4], f[5]))
        } else {
            None
        };
        match v {
            Some((x, y, z)) => {
                let (Ok(x), Ok(y), Ok(z)) = (x.parse::<f64>(), y.parse::<f64>(), z.parse::<f64>()) else {
                    return Ok(None);
                };
                out.push(Vector3::new(x, y, z) * factor);
            }
            None if out.is_empty() => continue,
            None => break,
        }
    }
    Ok((!out.is_empty()).then_some(out))
}

/// Reads the stress tensor whose header is at `head`, in eV/Å³.
///
/// Rows are `STRESS| x  <xx> <xy> <xz>` from 8.1 on and `X  <xx> <xy> <xz>`
/// before it. Both are accepted, but the row must begin with `STRESS|` or with
/// the row label itself — the eigenvector rows that follow the block are three
/// bare floats and would otherwise be read as the matrix.
fn read_stress(lines: &[&str], head: usize, hi: usize) -> Result<Option<Matrix3<f64>>> {
    let unit = stress_unit(lines[head])?;
    let mut t = Matrix3::zeros();
    let mut row = 0usize;
    for l in lines.iter().take(hi.min(head + 12)).skip(head + 1) {
        if row == 3 {
            break;
        }
        let f: Vec<&str> = l.split_whitespace().collect();
        let labelled = f
            .first()
            .is_some_and(|t| matches!(*t, "X" | "Y" | "Z" | "x" | "y" | "z"));
        if f.first() != Some(&"STRESS|") && !labelled {
            continue;
        }
        if f.len() < 4 {
            continue;
        }
        // 取末尾三个:前面是 `STRESS|` 加行标,或只有行标,列数变了都不影响。
        // 表头行与 `1/3 Trace` 摘要行解析不出三个浮点,于是自动跳过
        let vals: Option<Vec<f64>> = f[f.len() - 3..].iter().map(|x| x.parse::<f64>().ok()).collect();
        if let Some(v) = vals {
            for (col, x) in v.iter().enumerate() {
                t[(row, col)] = convert_pressure(*x, unit, PressureUnit::EVPerAng3);
            }
            row += 1;
        }
    }
    Ok((row == 3).then_some(t))
}

/// Reads a CP2K single-point output file and reports what was dropped.
pub fn read_cp2k_sp(path: &Path) -> Result<(Trajectory, AimdStats)> {
    let path_ = path.display();
    let content = super::util::read_text(path)?;
    parse_cp2k_sp(&content).with_context(|| format!("parsing {path_}"))
}

fn parse_cp2k_sp(content: &str) -> Result<(Trajectory, AimdStats)> {
    let lines: Vec<&str> = content.lines().collect();
    let mut stats = AimdStats::new(AimdFormat::Cp2kSp);

    let mut anchors: Vec<usize> = Vec::new();
    // (行号, 是否收敛)
    let mut scf: Vec<(usize, bool)> = Vec::new();
    let mut version: Option<String> = None;
    let mut run_type: Option<String> = None;
    for (i, l) in lines.iter().enumerate() {
        // Split once per line (review 2026-11-06 A2-11); `w.starts_with` is `starts_with_tokens`
        let w: Vec<&str> = l.split_whitespace().collect();
        // The word after `( PROG )` must be `energy`: SIRIUS also prints `... ) gap [unit]` and
        // `... ) free energy [unit]` after it, each an extra anchor (review 2026-11-13 C1-11).
        // Same test in cp2k_md.rs's energy scan (the two readers share no code)
        let total_energy = l.split_once(')').and_then(|(_, r)| r.split_whitespace().next()) == Some("energy");
        if (w.starts_with(&["ENERGY|", "Total", "FORCE_EVAL"]) || w.starts_with(&["ENERGY|", "Total", "force_eval"]))
            && total_energy {
            anchors.push(i);
        } else if w.windows(2).any(|p| p == ["SCF", "run"]) {
            // Same verdict as cp2k_md.rs (parse_cp2k_md), kept as two copies with a note each
            // (two sites, R6): converged only on `converged` without `NOT`, so `*** SCF run
            // terminated by external request ***` counts as not converged
            scf.push((i, w.contains(&"converged") && !w.contains(&"NOT")));
        } else if version.is_none() && w.starts_with(&["CP2K|", "version", "string:"]) {
            version = w.last().map(|v| v.to_string());
        } else if run_type.is_none() && w.starts_with(&["GLOBAL|", "Run", "type"]) {
            run_type = w.last().map(|v| v.to_string());
        }
    }

    match run_type.as_deref() {
        Some("ENERGY") | Some("ENERGY_FORCE") | None => {}
        Some(other) => bail!(
            "`GLOBAL| Run type {other}` is not a single point. ferro reads CP2K \
             ENERGY and ENERGY_FORCE here and MD through the MD reader; {other} \
             is not supported"
        ),
    }
    if anchors.is_empty() {
        bail!("no `ENERGY| Total FORCE_EVAL` line found; this is not a CP2K single-point output");
    }

    stats.version_note = version_note(version.as_deref());
    stats.version = version.clone();
    stats.n_steps = anchors.len();

    let mut frames: Vec<Frame> = Vec::with_capacity(anchors.len());
    let mut ref_comp: Option<Vec<String>> = None;

    for (k, &a) in anchors.iter().enumerate() {
        // 帧的前半在锚点之前,下界是上一个锚点;后半在锚点之后,上界是下一个
        let lo = if k == 0 { 0 } else { anchors[k - 1] };
        let hi = anchors.get(k + 1).copied().unwrap_or(lines.len());

        // An unconverged SCF still prints energy and forces, so the anchor exists but the data
        // must go. The verdict is the nearest SCF line above the anchor; a frame with none is
        // kept, the same rule as cp2k_md
        let verdict = scf.iter().rev().find(|&&(i, _)| i > lo && i < a).map(|&(_, ok)| ok);
        if verdict == Some(false) {
            stats.n_scf_failed += 1;
            continue;
        }

        // 坐标表与 kind 名表都在锚点之前,取最近的那一份
        let Some(head) = (lo..a)
            .rev()
            .find(|&i| starts_with_tokens(lines[i], &["MODULE", "QUICKSTEP:", "ATOMIC", "COORDINATES"]))
        else {
            stats.n_incomplete += 1;
            continue;
        };
        // Å or bohr (the `UNIT` of CP2K's print key), converted to Å; a table in another unit
        // is dropped, as `read_cell` drops a cell not in angstrom (review R1-9). A bohr table
        // used to be dropped too (review 2026-10-30 CR-5). CP2K 6.1 writes the unit in lower case
        let unit = lines[head].split_whitespace().skip_while(|t| !t.eq_ignore_ascii_case("IN")).nth(1);
        let to_ang = match unit.map(str::to_ascii_lowercase).as_deref() {
            Some("angstrom") => 1.0,
            Some("bohr") => BOHR_TO_ANG,
            _ => {
                stats.n_incomplete += 1;
                continue;
            }
        };
        let Some(rows) = read_coord_table(&lines, head, a) else {
            stats.n_incomplete += 1;
            continue;
        };
        let Some((matrix, pbc)) = read_cell(&lines, lo, a) else {
            stats.n_incomplete += 1;
            continue;
        };

        // The force block follows the energy; a frame without forces cannot enter a dataset,
        // force.npy is required
        let Some(fhead) = (a..hi).find(|&i| {
            starts_with_tokens(lines[i], &["FORCES|", "Atomic", "forces"])
                || starts_with_tokens(lines[i], &["ATOMIC", "FORCES", "in"])
        }) else {
            stats.n_incomplete += 1;
            continue;
        };
        let Some(forces) = read_forces(&lines, fhead, hi)? else {
            stats.n_incomplete += 1;
            continue;
        };
        if forces.len() != rows.len() {
            // 截断通常发生在力表中途:原子数对不上就是这一帧没写完
            stats.n_incomplete += 1;
            continue;
        }

        let mut comp: Vec<String> = rows.iter().map(|(_, s, _)| s.clone()).collect();
        comp.sort();
        match &ref_comp {
            None => ref_comp = Some(comp),
            Some(r) if &comp != r => {
                stats.n_bad_composition += 1;
                continue;
            }
            Some(_) => {}
        }

        // Stress may be missing: a single point without STRESS_TENSOR is still good data,
        // only without a virial
        let stress = match (a..hi).find(|&i| STRESS_HEADS.iter().any(|t| starts_with_tokens(lines[i], t))) {
            // A header with fewer than three rows is a truncated block: the frame is
            // incomplete, not a frame without stress (review 2026-10-30 A1-L11)
            Some(s) => match read_stress(&lines, s, hi)? {
                Some(t) => Some(t),
                None => {
                    stats.n_incomplete += 1;
                    continue;
                }
            },
            None => None,
        };

        let kinds = read_kind_names(&lines, lo, a);
        let atoms: Vec<Atom> = rows
            .iter()
            .map(|(kind, sym, pos)| {
                let mut atom = Atom::new(sym.as_str(), *pos * to_ang);
                // kind 名与元素相同时不填 label —— 绝大多数体系如此,
                // 填了只会让每个原子都带一个复述元素符号的字段
                if let Some(name) = kinds.get(kind).filter(|n| n.as_str() != sym.as_str()) {
                    atom.label = Some(name.clone());
                }
                atom
            })
            .collect();

        let mut frame = Frame::with_cell(Cell::from_matrix(matrix), pbc);
        frame.set_atoms(atoms);
        frame.energy = Some(energy_to_ev(lines[a])?);
        frame.set_forces(Some(forces))?;
        frame.stress = stress;
        frames.push(frame);
        stats.n_kept += 1;
    }

    if frames.is_empty() {
        bail!(
            "no usable frame: {} energy block(s), {} dropped ({})",
            stats.n_steps, stats.n_dropped(), stats.breakdown()
        );
    }

    let mut traj = Trajectory { frames, metadata: Default::default() };
    traj.metadata.program = Some(match version {
        Some(v) => format!("CP2K {v} single point"),
        None => "CP2K single point".to_string(),
    });
    Ok((traj, stats))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A 2025-layout single point of two atoms, one kind renamed.
    const MINI: &str = concat!(
        " CP2K| version string:                                       CP2K version 2025.2\n",
        " GLOBAL| Run type                                                   ENERGY_FORCE\n",
        "  1. Atomic kind: Si                                   Number of atoms:       1\n",
        "  2. Atomic kind: O_b                                  Number of atoms:       1\n",
        " CELL| Volume [angstrom^3]:                                           125.000000\n",
        " CELL| Vector a [angstrom]:       5.000     0.000     0.000   |a| =     5.000000\n",
        " CELL| Vector b [angstrom]:       0.000     5.000     0.000   |b| =     5.000000\n",
        " CELL| Vector c [angstrom]:       0.000     0.000     5.000   |c| =     5.000000\n",
        " CELL| Periodicity                                                           XYZ\n",
        "\n",
        " MODULE QUICKSTEP: ATOMIC COORDINATES IN ANGSTROM\n",
        "\n",
        "   Atom Kind Element         X             Y             Z       Z(eff)     Mass\n",
        "      1    1 Si   14      0.000000      0.000000      0.000000   4.0000  28.0855\n",
        "      2    2 O     8      1.000000      0.000000      0.000000   6.0000  15.9994\n",
        "\n",
        " *** SCF run converged in     4 steps ***\n",
        "\n",
        " ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]            -10.000000000000000\n",
        "\n",
        " FORCES| Atomic forces [hartree/bohr]\n",
        " FORCES|   Atom     x               y               z               |f|\n",
        " FORCES|      1  1.00000000E-02  0.00000000E+00  0.00000000E+00   1.00000000E-02\n",
        " FORCES|      2 -1.00000000E-02  0.00000000E+00  0.00000000E+00   1.00000000E-02\n",
        " FORCES| Sum     0.00000000E+00  0.00000000E+00  0.00000000E+00\n",
        "\n",
        " STRESS| Analytical stress tensor [bar]\n",
        " STRESS|                        x                   y                   z\n",
        " STRESS|      x        1.00000000000E+04   0.00000000000E+00   0.00000000000E+00\n",
        " STRESS|      y        0.00000000000E+00   2.00000000000E+04   0.00000000000E+00\n",
        " STRESS|      z        0.00000000000E+00   0.00000000000E+00   3.00000000000E+04\n",
        " STRESS| 1/3 Trace                                            2.00000000000E+04\n",
    );

    /// SIRIUS (PWDFT) prints `... ) gap [unit]` and `... ) free energy [unit]` after the energy
    /// line (CP2K `force_env_methods.F`); they were anchors too, three frames for one point
    /// (review 2026-11-13 C1-11).
    #[test]
    fn the_gap_and_free_energy_lines_are_not_anchors() {
        let e = " ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]            -10.000000000000000\n";
        let sirius = format!("{e}\n ENERGY| Total FORCE_EVAL ( QS ) gap [hartree]                0.100000000000000\n\
                              \n ENERGY| Total FORCE_EVAL ( QS ) free energy [hartree]      -10.200000000000000\n");
        let (traj, _) = parse_cp2k_sp(&MINI.replace(e, &sirius)).unwrap();
        assert_eq!(traj.n_frames(), 1);
        assert!((traj.frames[0].energy.unwrap() - -10.0 * HARTREE_TO_EV).abs() < 1e-9);
    }

    #[test]
    fn reads_energy_forces_cell_and_stress() {
        let (traj, st) = parse_cp2k_sp(MINI).unwrap();
        assert_eq!(traj.n_frames(), 1);
        assert_eq!(st.n_steps, 1);
        assert_eq!(st.n_dropped(), 0);
        assert_eq!(st.version.as_deref(), Some("2025.2"));
        assert_eq!(st.version_note, None, "2025 已验证,不该有提示");

        let f = &traj.frames[0];
        assert_eq!(f.n_atoms(), 2);
        assert!((f.energy.unwrap() - -10.0 * HARTREE_TO_EV).abs() < 1e-9);
        assert_eq!(f.cell.as_ref().unwrap().lengths(), [5.0, 5.0, 5.0]);
        assert_eq!(f.pbc, [true; 3]);

        let fx = f.forces().unwrap()[0].x;
        assert!((fx - 1e-2 * HARTREE_TO_EV / BOHR_TO_ANG).abs() < 1e-12, "{fx}");

        // 1e4 bar = 1 GPa,正 = 压缩,不变号
        let s = f.stress.unwrap();
        assert!((s[(0, 0)] * 160.217_663_4 - 1.0).abs() < 1e-6, "{s:?}");
        assert!((s[(2, 2)] * 160.217_663_4 - 3.0).abs() < 1e-6, "{s:?}");
        assert_eq!(s[(0, 1)], 0.0);
    }

    /// Coordinates in Å or bohr are read as Å; a table in any other unit is dropped as
    /// incomplete, as `read_cell` drops a cell that is not in angstrom. It used to be read
    /// as Å, and then a bohr table was dropped. CP2K 6.1 writes the unit in lower case,
    /// 2025 in upper case.
    #[test]
    fn coordinates_not_in_angstrom_are_not_read_as_angstrom() {
        let head = "ATOMIC COORDINATES IN ANGSTROM";
        let x1 = |text: &str| parse_cp2k_sp(text).unwrap().0.frames[0].atom(1).position.x;
        assert_eq!(x1(&MINI.replace(head, "ATOMIC COORDINATES in angstrom")), 1.0);
        assert_eq!(x1(&MINI.replace(head, "ATOMIC COORDINATES IN BOHR")), BOHR_TO_ANG);
        assert_eq!(x1(&MINI.replace(head, "ATOMIC COORDINATES IN bohr")), BOHR_TO_ANG);
        let e = parse_cp2k_sp(&MINI.replace(head, "ATOMIC COORDINATES IN nm")).unwrap_err();
        assert!(format!("{e:#}").contains("1 incomplete"), "{e:#}");
    }

    /// The kind name is kept as a label only when it is not the element.
    #[test]
    fn a_renamed_kind_becomes_a_label_and_never_replaces_the_element() {
        let (traj, _) = parse_cp2k_sp(MINI).unwrap();
        let atoms: Vec<_> = traj.frames[0].atoms().collect();
        assert_eq!(atoms[0].element, "Si");
        assert_eq!(atoms[0].label, None, "kind 名与元素相同时不该填 label");
        assert_eq!(atoms[1].element, "O", "element 必须是真元素,不是 kind 名");
        assert_eq!(atoms[1].label, Some("O_b"));
    }

    /// Concatenating N outputs is how a batch of FP jobs is handed over.
    #[test]
    fn a_concatenated_file_reads_as_one_frame_per_energy_block() {
        let two = format!("{MINI}{}", MINI.replace("-10.000000", "-11.000000"));
        let (traj, st) = parse_cp2k_sp(&two).unwrap();
        assert_eq!(traj.n_frames(), 2);
        assert_eq!(st.n_steps, 2);
        let (a, b) = (traj.frames[0].energy.unwrap(), traj.frames[1].energy.unwrap());
        assert!((a - -10.0 * HARTREE_TO_EV).abs() < 1e-9, "第一帧该是 -10 Ha: {a}");
        assert!((b - -11.0 * HARTREE_TO_EV).abs() < 1e-9, "第二帧该是 -11 Ha: {b}");
    }

    /// An unconverged frame is dropped and counted, never silently kept.
    #[test]
    fn an_unconverged_frame_is_dropped_not_kept() {
        let bad = MINI.replace("*** SCF run converged in     4 steps ***", "*** SCF run NOT converged ***");
        let err = parse_cp2k_sp(&bad).unwrap_err().to_string();
        assert!(err.contains("1 SCF"), "{err}");

        // 但同一批里收敛的那份照常留下,不因为有坏帧就整份作废
        let mixed = format!("{bad}{MINI}");
        let (traj, st) = parse_cp2k_sp(&mixed).unwrap();
        assert_eq!(traj.n_frames(), 1);
        assert_eq!(st.n_scf_failed, 1);
    }

    /// A single point with no `SCF run` line is kept, as the MD reader keeps it.
    #[test]
    fn a_frame_without_any_scf_line_is_kept() {
        let no_scf = MINI.replace(" *** SCF run converged in     4 steps ***\n", "");
        let (traj, st) = parse_cp2k_sp(&no_scf).unwrap();
        assert_eq!(traj.n_frames(), 1);
        assert_eq!(st.n_scf_failed, 0);

        // 上一帧收敛的 SCF 行不算到下一帧头上:第二帧最近的 SCF 行是 NOT
        let bad = MINI.replace("*** SCF run converged in     4 steps ***", "*** SCF run NOT converged ***");
        let (traj, st) = parse_cp2k_sp(&format!("{MINI}{bad}")).unwrap();
        assert_eq!(traj.n_frames(), 1);
        assert_eq!(st.n_scf_failed, 1);
    }

    /// `terminated by external request` has no `NOT`, yet the SCF stopped short (review 2026-10-30 H2).
    #[test]
    fn a_terminated_scf_is_not_converged() {
        let bad = MINI.replace("*** SCF run converged in     4 steps ***",
                               "*** SCF run terminated by external request ***");
        let err = parse_cp2k_sp(&bad).unwrap_err().to_string();
        assert!(err.contains("1 SCF"), "{err}");
    }

    #[test]
    fn a_numerical_stress_block_is_read_as_the_analytical_one() {
        let num = MINI.replace("STRESS| Analytical stress tensor", "STRESS| Numerical stress tensor");
        assert_ne!(num, MINI);
        let s = |t: &str| parse_cp2k_sp(t).unwrap().0.frames[0].stress;
        assert_eq!(s(&num).expect("Numerical stress must be read"), s(MINI).unwrap());
    }

    /// A run without STRESS_TENSOR is good training data, minus the virial.
    #[test]
    fn a_missing_stress_block_is_not_a_missing_frame() {
        let cut = MINI.split(" STRESS| Analytical").next().unwrap();
        let (traj, st) = parse_cp2k_sp(cut).unwrap();
        assert_eq!(traj.n_frames(), 1);
        assert_eq!(st.n_dropped(), 0);
        assert!(traj.frames[0].stress.is_none());
        assert!(traj.frames[0].forces().is_some(), "缺应力不该连带丢掉力");
    }

    /// Truncation lands in the force table; the atom count is what catches it.
    #[test]
    fn a_force_table_shorter_than_the_atom_count_drops_the_frame() {
        let cut = MINI.replace(
            " FORCES|      2 -1.00000000E-02  0.00000000E+00  0.00000000E+00   1.00000000E-02\n",
            "",
        );
        let err = parse_cp2k_sp(&cut).unwrap_err().to_string();
        assert!(err.contains("1 incomplete"), "{err}");
    }

    /// FORCE_UNIT is an input keyword: an `eV/angstrom` table is taken as it is, not
    /// converted from atomic units (it used to come out 51.4x too large), and a unit
    /// ferro does not know is refused rather than guessed.
    #[test]
    fn the_force_unit_is_read_from_the_table_header() {
        let head = "FORCES| Atomic forces [hartree/bohr]";
        let fx = |text: &str| parse_cp2k_sp(text).unwrap().0.frames[0].forces().unwrap()[0].x;
        assert!((fx(&MINI.replace(head, "FORCES| Atomic forces [eV/angstrom]")) - 1e-2).abs() < 1e-15);
        assert!((fx(MINI) - 1e-2 * HARTREE_TO_EV / BOHR_TO_ANG).abs() < 1e-12);

        let err = parse_cp2k_sp(&MINI.replace(head, "FORCES| Atomic forces [newton]")).unwrap_err().to_string();
        assert!(err.contains("unknown force unit `[newton]`"), "{err}");
    }

    /// `CELL_TOP|` and `CELL_REF|` print the same shape and must not be read.
    #[test]
    fn the_cell_top_and_cell_ref_blocks_are_not_mistaken_for_the_cell() {
        let noisy = MINI.replace(
            " CELL| Volume [angstrom^3]:                                           125.000000\n",
            concat!(
                " CELL_TOP| Vector a [angstrom     9.000     0.000     0.000   |a| =     9.000000\n",
                " CELL_TOP| Vector b [angstrom     0.000     9.000     0.000   |b| =     9.000000\n",
                " CELL_TOP| Vector c [angstrom     0.000     0.000     9.000   |c| =     9.000000\n",
            ),
        );
        let (traj, _) = parse_cp2k_sp(&noisy).unwrap();
        assert_eq!(
            traj.frames[0].cell.as_ref().unwrap().lengths(),
            [5.0, 5.0, 5.0],
            "读到 9.0 说明抓了 CELL_TOP|"
        );
    }

    /// The old `ATOMIC FORCES` block of releases up to 2024.
    #[test]
    fn the_old_force_table_is_read_and_the_release_is_flagged() {
        let old = MINI
            .replace("CP2K version 2025.2", "CP2K version 7.1")
            .replace(
                "energy [hartree]            -10.000000000000000",
                "energy (a.u.):              -10.000000000000000",
            )
            .replace(
                concat!(
                    " FORCES| Atomic forces [hartree/bohr]\n",
                    " FORCES|   Atom     x               y               z               |f|\n",
                    " FORCES|      1  1.00000000E-02  0.00000000E+00  0.00000000E+00   1.00000000E-02\n",
                    " FORCES|      2 -1.00000000E-02  0.00000000E+00  0.00000000E+00   1.00000000E-02\n",
                    " FORCES| Sum     0.00000000E+00  0.00000000E+00  0.00000000E+00\n",
                ),
                concat!(
                    " ATOMIC FORCES in [a.u.]\n",
                    "\n",
                    " # Atom   Kind   Element          X              Y              Z\n",
                    "      1      1      Si          0.01000000     0.00000000     0.00000000\n",
                    "      2      2      O          -0.01000000     0.00000000     0.00000000\n",
                    " SUM OF ATOMIC FORCES           0.00000000     0.00000000     0.00000000\n",
                ),
            );
        let (traj, st) = parse_cp2k_sp(&old).unwrap();
        assert_eq!(traj.n_frames(), 1);
        let note = st.version_note.expect("7.1 未验证,该有提示");
        assert!(note.contains("7.1"), "{note}");
        // 老格式的力与新格式一字不差,单位换算两条路必须一致
        let (new, _) = parse_cp2k_sp(MINI).unwrap();
        for (a, b) in traj.frames[0].forces().unwrap().iter()
            .zip(new.frames[0].forces().unwrap())
        {
            assert!((a - b).norm() < 1e-12, "{a:?} vs {b:?}");
        }
        // 圆括号的能量也得读出来
        assert!((traj.frames[0].energy.unwrap() - new.frames[0].energy.unwrap()).abs() < 1e-12);
    }

    /// The 2023–2024 generation: `[a.u.]:` energy, `ATOMIC FORCES`, GPa stress.
    ///
    /// Every block shape below was read off real 2023.1 / 2023.2 / 2024.1 outputs
    /// (cp2kdata's `test_dpdata/`), where the coordinate table, the kind block and
    /// the `CELL|` block are byte-identical in shape to 2025 — only the energy
    /// bracketing and the force table differ. Those files are all AIMD runs, so
    /// there is no single-point fixture for the generation to read whole; this
    /// pins the combination instead.
    #[test]
    fn the_2023_2024_generation_parses_to_the_same_numbers() {
        let older = MINI
            .replace("CP2K version 2025.2", "CP2K version 2024.1")
            .replace(
                "energy [hartree]            -10.000000000000000",
                "energy [a.u.]:              -10.000000000000000",
            )
            .replace(
                concat!(
                    " FORCES| Atomic forces [hartree/bohr]\n",
                    " FORCES|   Atom     x               y               z               |f|\n",
                    " FORCES|      1  1.00000000E-02  0.00000000E+00  0.00000000E+00   1.00000000E-02\n",
                    " FORCES|      2 -1.00000000E-02  0.00000000E+00  0.00000000E+00   1.00000000E-02\n",
                    " FORCES| Sum     0.00000000E+00  0.00000000E+00  0.00000000E+00\n",
                ),
                concat!(
                    " ATOMIC FORCES in [a.u.]\n",
                    "\n",
                    " # Atom   Kind   Element          X              Y              Z\n",
                    "      1      1      Si          0.01000000     0.00000000     0.00000000\n",
                    "      2      2      O          -0.01000000     0.00000000     0.00000000\n",
                    " SUM OF ATOMIC FORCES           0.00000000     0.00000000     0.00000000     0.00000000\n",
                ),
            )
            // 1e4 bar = 1 GPa,同一个应力换个单位写,结果必须一样
            .replace(
                concat!(
                    " STRESS| Analytical stress tensor [bar]\n",
                    " STRESS|                        x                   y                   z\n",
                    " STRESS|      x        1.00000000000E+04   0.00000000000E+00   0.00000000000E+00\n",
                    " STRESS|      y        0.00000000000E+00   2.00000000000E+04   0.00000000000E+00\n",
                    " STRESS|      z        0.00000000000E+00   0.00000000000E+00   3.00000000000E+04\n",
                ),
                concat!(
                    " STRESS| Analytical stress tensor [GPa]\n",
                    " STRESS|                        x                   y                   z\n",
                    " STRESS|      x        1.00000000000E+00   0.00000000000E+00   0.00000000000E+00\n",
                    " STRESS|      y        0.00000000000E+00   2.00000000000E+00   0.00000000000E+00\n",
                    " STRESS|      z        0.00000000000E+00   0.00000000000E+00   3.00000000000E+00\n",
                ),
            );
        assert!(older.contains("ATOMIC FORCES") && older.contains("[GPa]"), "替换没生效");

        let (old, st) = parse_cp2k_sp(&older).unwrap();
        let (new, _) = parse_cp2k_sp(MINI).unwrap();
        let note = st.version_note.expect("2024 该带提示");
        assert!(note.contains("2024.1") && note.contains("2023-2024"), "{note}");

        let (a, b) = (&old.frames[0], &new.frames[0]);
        assert!((a.energy.unwrap() - b.energy.unwrap()).abs() < 1e-12);
        for (fa, fb) in a.forces().unwrap().iter().zip(b.forces().unwrap()) {
            assert!((fa - fb).norm() < 1e-12, "{fa:?} vs {fb:?}");
        }
        let (sa, sb) = (a.stress.unwrap(), b.stress.unwrap());
        for i in 0..3 {
            for j in 0..3 {
                assert!((sa[(i, j)] - sb[(i, j)]).abs() < 1e-12, "({i},{j})");
            }
        }
    }

    /// An MD output must not be read here — it is a different layout entirely.
    #[test]
    fn an_md_run_type_is_refused_by_name() {
        let md = MINI.replace("ENERGY_FORCE", "MD");
        let err = parse_cp2k_sp(&md).unwrap_err().to_string();
        assert!(err.contains("MD") && err.contains("single point"), "{err}");
    }

    /// The 6.1 layout, against cp2kdata's own reading of the same file.
    ///
    /// Every number below comes from `tests/test_energy_force/v6.1/normal/answer/`
    /// in that project, so this pins ferro to an independent implementation
    /// rather than to its own output. The file is worth keeping whole: it is the
    /// only fixture where all three old-format blocks appear at once, on a
    /// triclinic cell, with two kinds sharing one element.
    #[test]
    fn the_old_layout_agrees_with_cp2kdata_on_a_real_file() {
        let (traj, st) = read_cp2k_sp(Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/cp2k_sp_v61.out"))).unwrap();
        assert_eq!(traj.n_frames(), 1);
        assert_eq!(st.n_dropped(), 0);
        assert_eq!(st.version.as_deref(), Some("6.1"));
        assert!(st.version_note.is_some(), "6.1 未验证,该带提示");

        let f = &traj.frames[0];
        assert_eq!(f.n_atoms(), 30);
        assert_eq!(f.count_element("Fe"), 12);
        assert_eq!(f.count_element("O"), 18);

        // energy (a.u.): -1766.2256538327742
        assert!((f.energy.unwrap() - -1_766.225_653_832_774_2 * HARTREE_TO_EV).abs() < 1e-6);

        // 三斜胞,gamma = 120 度:b 的 x 分量是负的,行优先存放
        // 按 (行,列) 点名取,不用 iter() —— nalgebra 是列优先,顺着迭代
        // 比出来的是转置,而转置在这个胞上恰好也"差不多对"
        let m = f.cell.as_ref().unwrap().matrix;
        assert!((m[(0, 0)] - 5.038).abs() < 1e-9);
        assert!((m[(1, 0)] - -2.519).abs() < 1e-9, "b 的 x 分量:行优先存放才是 m[(1,0)]");
        assert!((m[(1, 1)] - 4.363).abs() < 1e-9);
        assert!((m[(2, 2)] - 13.772).abs() < 1e-9);

        // atomic_forces_list[0][0] = [2.1561e-4, 3.4116e-4, 3.17438e-3] Hartree/Bohr
        let fac = HARTREE_TO_EV / BOHR_TO_ANG;
        let f0 = f.forces().unwrap()[0];
        assert!((f0.x - 2.156_1e-4 * fac).abs() < 1e-9, "{f0:?}");
        assert!((f0.z - 3.174_38e-3 * fac).abs() < 1e-9, "{f0:?}");

        // stress_tensor_list[0] 的对角,单位 GPa,符号照抄不变
        let s = f.stress.unwrap();
        for (i, want) in [-7.957_282_23, -8.056_781_06, -8.184_447_53].into_iter().enumerate() {
            let gpa = s[(i, i)] * 160.217_663_4;
            assert!((gpa - want).abs() < 1e-5, "对角 {i}: {gpa} vs {want}");
        }
        assert!((s[(0, 1)] * 160.217_663_4 - -0.076_865_33).abs() < 1e-6);

        // Fe1/Fe2 是两个 kind、同一个元素。element 必须是 Fe,区分留在 label
        let fe: Vec<_> = f.atoms().filter(|a| a.element == "Fe").collect();
        assert_eq!(fe.len(), 12, "两个 kind 都得算成 Fe");
        let labels: std::collections::BTreeSet<_> =
            fe.iter().filter_map(|a| a.label).collect();
        assert_eq!(labels, ["Fe1", "Fe2"].into_iter().collect());
        // O 的 kind 名就是 O,不该凭空多一个 label
        assert!(f.atoms().filter(|a| a.element == "O").all(|a| a.label.is_none()));
    }

    #[test]
    fn reads_the_reference_single_point() {
        let (traj, st) =
            read_cp2k_sp(Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/5Al_0003_1500K_f394.out"))).unwrap();
        assert_eq!(traj.n_frames(), 1);
        assert_eq!(st.n_dropped(), 0);
        assert_eq!(st.version.as_deref(), Some("2025.2"));
        assert_eq!(st.version_note, None);

        let f = &traj.frames[0];
        assert_eq!(f.n_atoms(), 457, "303 O + 96 P + 48 Zn + 10 Al");
        assert_eq!(f.count_element("O"), 303);
        assert_eq!(f.count_element("Al"), 10);
        // 这份体系的 kind 名就是元素,没有一个原子该带 label
        assert!(f.atoms().all(|a| a.label.is_none()));

        assert!((f.energy.unwrap() - -8_399.118_581_052_153 * HARTREE_TO_EV).abs() < 1e-6);
        assert_eq!(f.cell.as_ref().unwrap().lengths().map(|v| (v * 1e3).round()), [18742.0; 3]);
        assert_eq!(f.forces().unwrap().len(), 457);
        // STRESS| ... [bar] 对角三个都是负的(拉伸),符号照抄 CP2K 不变
        let s = f.stress.unwrap();
        assert!(s[(0, 0)] < 0.0 && s[(1, 1)] < 0.0 && s[(2, 2)] < 0.0, "{s:?}");
        assert!((s[(0, 1)] - s[(1, 0)]).abs() < 1e-12, "应力张量必须对称");
    }
}
