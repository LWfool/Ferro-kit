//! CP2K molecular-dynamics output (`.out`) reader.
//!
//! Reads the run log CP2K writes to stdout when the trajectory, the forces and
//! the stress tensor are all printed to `__STD_OUT__` instead of to sibling
//! files. Such a file is self-contained — it carries coordinates, forces, cell
//! and energy for every MD step — which is exactly what building a
//! machine-learning training set needs.
//!
//! # Frame layout
//!
//! Every MD step writes, in this order:
//!
//! ```text
//!  ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]   -2059.593202975
//!  STRESS| Analytical stress tensor [bar]
//!  STRESS|              x            y            z
//!  STRESS|    x   2.5718E+03  -1.5646E+03   8.6671E+02
//!  STRESS|    y   ...
//!  STRESS|    z   ...
//!  MD| Step number                       1          <- the anchor
//!  MD| Time [fs]                  2.000000
//!      112                                          <- coordinates, Angstrom
//!  i =  1, time = 2.000, E = -2059.5932029753
//!  Al  -4.196  -1.527   6.015
//!  ...
//!      112                                          <- forces, atomic units
//!  i =  1, time = 2.000, E = -2059.5932029753
//!  Al  -0.0021  -0.0013  -0.0006
//!  ...
//!  1  2.000  11.41 0 0  0.11 11.41 0  -5.64 -5.83 8.02   1046.109
//! ```
//!
//! The two xyz blocks are byte-for-byte indistinguishable — same atom count,
//! same `i = …, time = …, E = …` comment, same element column. Only their
//! ORDER separates them, so the scan is bounded by the neighbouring anchors and
//! `MD_INI|` lines: a frame whose blocks are missing is dropped rather than
//! silently borrowing the next frame's data, or a run's initial configuration.
//!
//! # What is dropped
//!
//! Frames whose SCF did not converge, whose blocks are truncated (a job killed
//! mid-step), or whose composition differs from the first frame. The last one
//! is a guard against block misalignment rather than a real change of system:
//! if a warning is printed inside an xyz block, the "element" column stops
//! holding element symbols and the composition check catches it.
//!
//! # Units
//!
//! Energy and stress carry their unit in the text (`[hartree]`, `[bar]`) and it
//! is read from there — CP2K's `STRESS_UNIT` is an input keyword, so the unit
//! is NOT a function of the code version and a version table cannot answer it.
//! An unknown unit is an error, never a default. Forces are the one quantity
//! printed with no unit at all; they are atomic units (Hartree/Bohr).
//!
//! The stress tensor is stored with CP2K's own sign (positive = compression),
//! matching [`ferro_core::Frame::stress`]. Note it is the POTENTIAL part only:
//! `MD| Pressure` additionally contains the kinetic term and must not be used
//! for a training set.

use std::path::Path;
use anyhow::{bail, Context, Result};
use ferro_core::units::{convert_energy, convert_pressure, EnergyUnit, PressureUnit, BOHR_TO_ANG, HARTREE_TO_EV};
use super::aimd::{extend_span, AimdFormat, AimdStats};
use ferro_core::{Cell, Trajectory};
use super::util::frame_on_prev_sites;
use nalgebra::{Matrix3, Vector3};

/// Text anchors, as token sequences rather than literal substrings.
///
/// CP2K reformats its log between releases — column alignment shifts, a field
/// widens, an extra space appears. Matching `" MD| Step number"` literally ties
/// the parser to one release's whitespace; matching the token sequence
/// `["MD|", "Step", "number"]` survives any amount of padding, because
/// `split_whitespace` has already thrown the padding away.
///
/// Each tag is a LIST of acceptable token sequences. Supporting a release that
/// renamed something is then one more line here, not a new branch in the
/// scanner — which is the whole point of keeping them in one table.
mod tag {
    /// Start of one MD step; the frame anchor everything else hangs off.
    pub const FRAME: &[&[&str]] = &[&["MD|", "Step", "number"]];
    /// Total potential energy of the step.
    pub const ENERGY: &[&[&str]] = &[
        &["ENERGY|", "Total", "FORCE_EVAL"],
        &["ENERGY|", "Total", "force_eval"],
    ];
    /// Header of the stress tensor block; carries the unit.
    ///
    /// The second form is CP2K <= 7.1, which printed the block with no `STRESS|`
    /// prefix at all. Without it those releases parse into frames that simply
    /// have no stress — no error, no virial, nothing to notice until the model
    /// trains badly. `Numerical` is `STRESS_TENSOR NUMERICAL`, the same block; it used to
    /// be dropped in silence (review 2026-11-13 C1-6).
    pub const STRESS: &[&[&str]] = &[
        &["STRESS|", "Analytical", "stress", "tensor"],
        &["STRESS|", "Numerical", "stress", "tensor"],
        &["STRESS", "TENSOR"],
    ];
    /// Any `STRESS|` line — the numeric rows of the block are a subset.
    pub const STRESS_ROW: &[&[&str]] = &[&["STRESS|"]];
    /// One per MD initialisation; more than one means the run was restarted.
    pub const RESTART: &[&[&str]] = &[&["MD_INI|", "MD", "initialization"]];
    /// Instantaneous ionic temperature of the step. The line carries **two**
    /// numbers, instantaneous then running average — take the first.
    pub const TEMPERATURE: &[&[&str]] = &[&["MD|", "Temperature", "[K]"]];
    /// Banner line carrying the CP2K release, kept for the trajectory metadata.
    pub const VERSION: &[&[&str]] = &[&["CP2K|", "version", "string:"]];
}

/// Releases whose MD log layout ferro has actually been run against.
///
/// 2025 is the fixture (`tests/cp2k_md_3frames.out`); 2026 carried the 2025
/// layout forward unchanged. Everything else parses too — the token anchors
/// above are deliberately release-agnostic — but it has only ever been checked
/// against cp2kdata's reading of it, so it earns a note rather than silence.
const VERIFIED_MAJORS: &[&str] = &["2025", "2026"];

/// Says whether `version` is one ferro has a fixture for, and why not if not.
///
/// The verdict travels out through [`AimdStats`] instead of being printed here:
/// a library that prints cannot be silenced by the one command that already
/// knows the answer, and `collect` reads dozens of files in a row.
///
/// `cp2k_sp.rs` and `qe_out.rs` each have their own `version_note`: each judges
/// its own reader's verified releases, so they change for different reasons
/// and stay apart (review D-4).
fn version_note(version: Option<&str>) -> Option<String> {
    let Some(v) = version else {
        return Some(
            "no `CP2K| version string` line, so the release could not be checked; \
             ferro's CP2K layout is verified for 2025 and 2026"
                .to_string(),
        );
    };
    // 主版本号是第一段:"2025.2" -> "2025","7.1" -> "7"
    let major = v.split('.').next().unwrap_or(v);
    if VERIFIED_MAJORS.contains(&major) {
        return None;
    }
    Some(format!(
        "CP2K {v}: ferro's layout is verified for 2025 and 2026 only. This file \
         parsed, but its block layout is unverified and was matched on token anchors \
         alone — spot-check one frame's energy and forces before training on it"
    ))
}

/// True when the line's leading tokens match any of `candidates`.
///
/// Also in `cp2k_sp.rs`, `qe_out.rs` and `aimd.rs`, unshared on purpose; the
/// reason is on `cp2k_sp.rs::starts_with_tokens` (review D-2).
fn line_matches(line: &str, candidates: &[&[&str]]) -> bool {
    candidates.iter().any(|tokens| {
        let mut it = line.split_whitespace();
        tokens.iter().all(|t| it.next() == Some(*t))
    })
}

/// Reads a CP2K MD output file and reports what was dropped.
pub fn read_cp2k_md(path: &Path) -> Result<(Trajectory, AimdStats)> {
    let path_ = path.display();
    parse_cp2k_md_lines(super::util::text_lines(path)?).with_context(|| format!("parsing {path_}"))
}

// 方括号里的单位标注: "ENERGY| ... [hartree]  -2059.5" -> "hartree"
// Also in `cp2k_sp.rs`, unshared on purpose (see `energy_to_ev`)
fn unit_in_brackets(line: &str) -> Option<&str> {
    let start = line.find('[')?;
    let end = line[start..].find(']')? + start;
    Some(line[start + 1..end].trim())
}

// 能量行的单位标注在版本间换过两次括号:
//   <=7.1    ENERGY| Total FORCE_EVAL ( QS ) energy (a.u.):   -1766.2
//   8.1-2024 ENERGY| Total FORCE_EVAL ( QS ) energy [a.u.]:    -551.5
//   2025+    ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]   -75.6
// 取"数值前一个 token"而不是"第一个括号",因为行里更早还有一个 `( QS )`
fn energy_unit(line: &str) -> Option<&str> {
    let toks: Vec<&str> = line.split_whitespace().collect();
    let t = toks.get(toks.len().checked_sub(2)?)?;
    Some(
        t.trim_end_matches(':')
            .trim_start_matches(['[', '('])
            .trim_end_matches([']', ')']),
    )
}

/// Also in `cp2k_sp.rs`: the unit names are looked up in `ferro_core::units`, the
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

/// Also in `cp2k_sp.rs`, as `energy_to_ev` is.
fn stress_unit(line: &str) -> Result<PressureUnit> {
    let unit = unit_in_brackets(line).unwrap_or("");
    PressureUnit::from_name(unit).with_context(|| format!(
        "unknown stress unit `[{unit}]`; STRESS_UNIT is a CP2K input keyword, \
         so ferro reads it from the text rather than guessing"
    ))
}

// 一行 xyz: "Al  -4.196  -1.527   6.015" -> ("Al", 三个数)
fn xyz_line(line: &str) -> Option<(&str, Vector3<f64>)> {
    let mut it = line.split_whitespace();
    let sym = it.next()?;
    let x: f64 = it.next()?.parse().ok()?;
    let y: f64 = it.next()?.parse().ok()?;
    let z: f64 = it.next()?.parse().ok()?;
    Some((sym, Vector3::new(x, y, z)))
}

/// Recognises an xyz block head structurally, without reading the comment line.
///
/// The comment CP2K writes (`i = 1, time = 2.000, E = -2059.59`) is not part of
/// the xyz format's contract and its wording has no guarantee across releases,
/// so it is only required NOT to parse as an atom row — which is what makes it
/// a comment. What must hold is the shape: an atom count, then a line that is
/// not data, then that many parsable atom rows.
fn block_head(lines: &[&str], i: usize) -> Option<usize> {
    let n: usize = lines.get(i)?.trim().parse().ok()?;
    if n == 0 {
        return None;
    }
    // 第二行必须是注释（即解析不成原子行），否则那个"数字"是数据的一部分
    if xyz_line(lines.get(i + 1)?).is_some() {
        return None;
    }
    let first = i + 2;
    // checked: a count past usize is no head, not an overflow (review 2026-12-10 F2-G1)
    if first.checked_add(n)? > lines.len() {
        return None;
    }
    // 只验首尾两行；全部 n 行随后真正读取时才逐行解析，不在这里做两遍
    xyz_line(lines[first])?;
    xyz_line(lines[first + n - 1])?;
    Some(n)
}

/// Reads `n` atom rows starting at the block-head line, returning symbols (borrowed from
/// `lines`) and vectors.
fn read_xyz_block<'a>(lines: &[&'a str], head: usize, n: usize) -> Option<(Vec<&'a str>, Vec<Vector3<f64>>)> {
    let first = head + 2;
    if first.checked_add(n)? > lines.len() {
        return None;
    }
    let mut syms = Vec::with_capacity(n);
    let mut vecs = Vec::with_capacity(n);
    for line in &lines[first..first + n] {
        let (s, v) = xyz_line(line)?;
        syms.push(s);
        vecs.push(v);
    }
    Some((syms, vecs))
}

/// The cell from the first non-empty line after the force block: step, time, nine
/// components, volume. None when the line is no such cell line (counted as no cell).
fn read_cell_line(line: &str) -> Option<Matrix3<f64>> {
    let fields: Vec<&str> = line.split_whitespace().collect();
    // The last field is the volume and the nine before it the cell; taken from the end, a
    // column more or less in front does not matter
    let ten = fields.get(fields.len().checked_sub(10)?..)?;
    let m = ten.iter().map(|s| s.parse::<f64>()).collect::<Result<Vec<f64>, _>>().ok()?;
    // The volume must be positive and |det| of the nine: with &STRESS but not &CELL printed to
    // stdout, the line after the force block is the 11-field stress line, and its last ten
    // fields parse as well (it used to be read as a cell of a = 3010 Å, review 2026-11-13 C1-2).
    // Written so that a NaN anywhere fails it too
    let (h, volume) = (Matrix3::from_row_slice(&m[..9]), m[9]);
    let det = h.determinant().abs();
    (volume > 0.0 && (det - volume).abs() <= 1e-6 * volume).then_some(h)
}

/// Reads the stress tensor whose header is at `head`, in eV/Å³, from the rows before `end`.
/// None when fewer than three rows are found.
///
/// cp2k_sp.rs keeps its own `read_stress`: the two readers share no unit handling or data
/// extraction (user, 2026-09-22; decisions.md, review 2026-10-03 A-18), so the copies stay
/// apart (R6) and each names the other.
fn read_stress(lines: &[&str], head: usize, end: usize) -> Result<Option<Matrix3<f64>>> {
    let unit = stress_unit(lines[head])?;
    // Header rows (`STRESS| x y z`) and summary rows (`1/3 Trace`, `Determinant`) parse
    // to no three floats and are skipped: how many header rows the block has does not matter
    let mut t = Matrix3::zeros();
    let mut row = 0usize;
    for l in &lines[head + 1..(head + 12).min(end)] {
        if row == 3 {
            break;
        }
        // Rows begin with `STRESS|` in new releases and with the row label X/Y/Z up to 7.1.
        // Both are taken, but a row must begin with one of the two: otherwise the eigenvector
        // rows after the block (three floats) would be read as the matrix
        let row_label = l
            .split_whitespace()
            .next()
            .is_some_and(|t| matches!(t, "X" | "Y" | "Z" | "x" | "y" | "z"));
        if !line_matches(l, tag::STRESS_ROW) && !row_label {
            continue;
        }
        let f: Vec<&str> = l.split_whitespace().collect();
        if f.len() < 4 {
            continue;
        }
        // The last three: before them come `STRESS|` and the row label, however many columns
        let vals: Option<Vec<f64>> = f[f.len() - 3..]
            .iter()
            .map(|x| x.parse::<f64>().ok())
            .collect();
        if let Some(v) = vals {
            for (col, x) in v.iter().enumerate() {
                t[(row, col)] = convert_pressure(*x, unit, PressureUnit::EVPerAng3);
            }
            row += 1;
        }
    }
    Ok((row == 3).then_some(t))
}

/// What the steps parsed so far establish for the ones after them.
#[derive(Default)]
struct StepAcc {
    traj: Trajectory,
    ref_comp: Option<Vec<String>>,
    ref_offsets: Option<(usize, usize)>,
}

/// Parses one MD step from `lines`, the window from the previous step's anchor (or
/// the start of the file) up to the next anchor (or the end), with this step's
/// anchor at `a`. `base` is the window's first line in the file, for messages.
///
/// `inis` are the window indices of `MD_INI|` lines. The step is read between the last one
/// before its anchor and the first one after it: a restart or an appended fresh run prints
/// its initial SCF (energy, stress) and configuration there, which belong to no step. Bounded
/// by the anchors only, the backward scan took a run's initial stress for a step 1 that
/// printed none, and the forward scan took the next run's initial configuration for
/// VELOCITIES on stdout (review 2026-11-13 C1-8).
fn parse_step(lines: &[&str], a: usize, base: usize, inis: &[usize], stats: &mut AimdStats, acc: &mut StepAcc) -> Result<()> {
    // The first half of the step precedes the anchor, bounded by the previous anchor (window
    // line 0) or a later MD_INI, so that no other step's quantities are taken
    let lo = inis.iter().rev().find(|&&i| i < a).copied().unwrap_or(0);
    let mut energy = None;
    let mut stress_at = None;
    for i in (lo..a).rev() {
        let l = lines[i];
        if energy.is_none() && line_matches(l, tag::ENERGY) {
            energy = Some(energy_to_ev(l)?);
        } else if stress_at.is_none() && line_matches(l, tag::STRESS) {
            stress_at = Some(i);
        }
        if energy.is_some() && stress_at.is_some() {
            break;
        }
    }
    // No energy is an incomplete step, as in the other output readers (review 2026-11-06 A2-2)
    if energy.is_none() {
        stats.n_incomplete += 1;
        return Ok(());
    }

    // The second half follows the anchor, bounded by the next anchor (the end of the window)
    // or the first MD_INI after it
    let hi = inis.iter().find(|&&i| i > a).copied().unwrap_or(lines.len());
    // The temperature follows the anchor and precedes the coordinate block.
    // Two numbers: instantaneous and running average. The first is taken; the second
    // raises no error, it only gives a curve that flattens out
    let temperature = lines.iter().take(hi).skip(a)
        .find(|l| line_matches(l, tag::TEMPERATURE))
        .and_then(|l| l.split_whitespace().find_map(|t| t.parse::<f64>().ok()));

    // The blocks end before `hi` too: a block read past a later MD_INI would take the next
    // run's lines (review 2026-12-10 F2-G1)
    let step = &lines[..hi];
    let mut heads: Vec<(usize, usize)> = Vec::new(); // (行号, 原子数)
    let mut i = a;
    while i < hi && heads.len() < 2 {
        if let Some(n) = block_head(step, i) {
            heads.push((i, n));
            i += n + 2;
        } else {
            i += 1;
        }
    }
    if heads.len() < 2 || heads[0].1 != heads[1].1 {
        stats.n_incomplete += 1;
        return Ok(());
    }
    let natoms = heads[0].1;
    // 第三个同构 xyz 块多半是 VELOCITIES 也打到了 __STD_OUT__（审查 A-17）。它若排在
    // 力块之前，上面取到的「第二块」就是速度，当力存而不报错。认不出哪块是力，整份报错
    while i < hi {
        if block_head(step, i) == Some(natoms) {
            bail!(
                "line {}: a third {natoms}-atom xyz block in the MD step at line {} — \
                 probably VELOCITIES printed to __STD_OUT__; ferro cannot tell which \
                 block holds the forces. Print velocities to their own file",
                base + i + 1, base + a + 1
            );
        }
        i += 1;
    }

    let Some((c_syms, coords)) = read_xyz_block(step, heads[0].0, natoms) else {
        stats.n_incomplete += 1;
        return Ok(());
    };
    let Some((f_syms, forces)) = read_xyz_block(step, heads[1].0, natoms) else {
        stats.n_incomplete += 1;
        return Ok(());
    };

    // The first non-empty line after the force block is the cell line: step, time, nine
    // components, volume
    let cell_line = lines.iter().take(hi).skip(heads[1].0 + 2 + natoms).find(|l| !l.trim().is_empty());
    // A missing cell line is counted on its own (review A-17): it is mostly &CELL not printed
    // to __STD_OUT__, which a report lumping it into incomplete could not say
    let Some(h) = cell_line.and_then(|l| read_cell_line(l)) else {
        stats.n_no_cell += 1;
        return Ok(());
    };

    // The composition must be the first frame's: another one is mostly a misplaced block,
    // not a system that changed. The force block lists the atoms in the coordinates' order, so the two are compared in
    // order: compared sorted, a block with rows swapped passed and each force went to another
    // atom (review 2026-12-10 F2-5). It is checked on the first frame too, which used to only
    // set the reference (review 2026-10-30 A1-L10). Against the first frame the composition is
    // what must match, in any order; in order first, the common case, which needs no sort
    let other_composition = |r: &[String]| {
        if r.iter().map(String::as_str).eq(c_syms.iter().copied()) {
            return false;
        }
        let mut r: Vec<&str> = r.iter().map(String::as_str).collect();
        let mut c = c_syms.clone();
        r.sort_unstable();
        c.sort_unstable();
        r != c
    };
    if f_syms != c_syms || acc.ref_comp.as_deref().is_some_and(other_composition) {
        stats.n_bad_composition += 1;
        return Ok(());
    }
    if acc.ref_comp.is_none() {
        acc.ref_comp = Some(c_syms.iter().map(|s| s.to_string()).collect());
    }

    // 块相对锚点的偏移在同一 ensemble 下是固定的；漂移说明有额外输出插入
    let offsets = (heads[0].0 - a, heads[1].0 - a);
    match acc.ref_offsets {
        None => acc.ref_offsets = Some(offsets),
        Some(r) if r != offsets => stats.n_layout_drift += 1,
        Some(_) => {}
    }

    // Up to the anchor: past it, the coordinate row of an yttrium atom starts with the row
    // label `Y` (review 2026-12-10 F2-G1)
    let stress = match stress_at.map(|s| read_stress(lines, s, a)).transpose()? {
        // A header with fewer than three rows is a truncated block: the frame is
        // incomplete, not a frame without stress (review 2026-10-30 A1-L11)
        Some(None) => {
            stats.n_incomplete += 1;
            return Ok(());
        }
        Some(t) => t,
        None => None,
    };

    let force_factor = HARTREE_TO_EV / BOHR_TO_ANG;
    // pbc is the header's, filled in once the whole file is read
    // The previous frame's site table is taken only when its symbols match these in order;
    // the composition check above compares them sorted
    let mut frame = frame_on_prev_sites(acc.traj.frames.last(), c_syms.iter().map(|&s| (s, None)), coords);
    frame.cell = Some(Cell::from_matrix(h));
    frame.pbc = [true; 3];
    frame.energy = energy;
    frame.temperature = temperature;
    // 直接从锚点行取,不用上面那个并行的 steps —— 某个锚点的步号解析不出时
    // 那个 Vec 会整体错位一位,而错位读到的是别帧的步号,不报错
    frame.step = lines[a].split_whitespace().last().and_then(|t| t.parse::<i64>().ok());
    frame.set_forces(Some(forces.iter().map(|f| f * force_factor).collect()))?;
    frame.stress = stress;
    acc.traj.add_frame(frame);
    stats.n_kept += 1;
    Ok(())
}

#[cfg(test)]
fn parse_cp2k_md(content: &str) -> Result<(Trajectory, AimdStats)> {
    parse_cp2k_md_lines(content.lines().map(|l| Ok(l.to_string())))
}

/// Parses a CP2K MD log holding two steps' worth of lines at a time, never the whole
/// file (review C-1: an MD `.out` runs to hundreds of MB of SCF iterations).
///
/// A step needs the lines between the previous anchor and the next one, so it is
/// parsed when the next anchor arrives (or at the end of the file). The SCF verdict
/// is the last one seen before the anchor; the header's periodicity, version and
/// restart count are file-wide and applied once everything is read.
fn parse_cp2k_md_lines(lines: impl Iterator<Item = Result<String>>) -> Result<(Trajectory, AimdStats)> {
    let mut stats = AimdStats::new(AimdFormat::Cp2kMd);
    let mut first_last: Option<(i64, i64)> = None;
    let mut last_scf: Option<bool> = None;
    let mut version: Option<String> = None;
    // 头部 ` CELL| Periodicity  XYZ`（CELL_TOP / CELL_REF / POISSON 是别的段，不取）；缺省 XYZ
    let mut pbc: Option<[bool; 3]> = None;
    let mut acc = StepAcc::default();
    // Lines from the previous anchor (or the start of the file) on; `base` is the
    // file line number of window[0]. `pending` is the anchor (index in the window,
    // SCF verdict) whose step still waits for the next anchor
    let mut window: Vec<String> = Vec::new();
    let mut base = 0usize;
    let mut pending: Option<(usize, bool)> = None;
    // Window indices of the `MD_INI|` lines, which bound a step on either side
    let mut inis: Vec<usize> = Vec::new();
    for l in lines {
        let l = l?;
        // Split once per line: these files run to hundreds of MB (review 2026-11-06 A2-11).
        // `is(tag)` is `line_matches` on the split line
        let w: Vec<&str> = l.split_whitespace().collect();
        let is = |candidates: &[&[&str]]| candidates.iter().any(|t| w.starts_with(t));
        if pbc.is_none() && w.len() >= 3 && w[0] == "CELL|" && w[1] == "Periodicity" {
            pbc = super::cp2k::cp2k_periodic(w[2]);
        }
        if is(tag::FRAME) {
            if let Some((a, converged)) = pending.take() {
                if converged {
                    let view: Vec<&str> = window.iter().map(|l| l.as_str()).collect();
                    parse_step(&view, a, base, &inis, &mut stats, &mut acc)?;
                } else {
                    stats.n_scf_failed += 1;
                }
                // The next step's window starts at this step's anchor
                window.drain(..a);
                base += a;
                inis.retain(|&i| i >= a);
                inis.iter_mut().for_each(|i| *i -= a);
            }
            stats.n_steps += 1;
            // 行末是步号本身；解析不出就不记，锚点本身仍然有效
            if let Some(n) = w.last().and_then(|t| t.parse::<i64>().ok()) {
                extend_span(&mut first_last, n);
            }
            // SCF 收敛与否：锚点上方最近的那一行；没有 SCF 行可依时不因此丢帧
            // take(): a step without its own verdict line must not inherit this one
            pending = Some((window.len(), last_scf.take().unwrap_or(true)));
        } else if w.windows(2).any(|p| p == ["SCF", "run"]) {
            // `SCF run` anywhere, not leading: CP2K writes `  *** SCF run converged in N
            // steps ***` and `*** WARNING in qs_scf.F:630 :: SCF run NOT converged ***`.
            // Converged only on the word `converged` without `NOT`, so `*** SCF run
            // terminated by external request ***` counts as not converged. cp2k_sp.rs keeps a
            // copy of this verdict (two sites, R6)
            last_scf = Some(w.contains(&"converged") && !w.contains(&"NOT"));
        } else if is(tag::RESTART) {
            stats.n_restarts += 1;
            inis.push(window.len());
        } else if version.is_none() && is(tag::VERSION) {
            // 行尾是版本号本身（`CP2K| version string: CP2K version 2024.1`）
            version = w.last().map(|v| v.to_string());
        }
        window.push(l);
    }
    stats.version_note = version_note(version.as_deref());
    stats.version = version.clone();
    stats.steps = first_last;
    if stats.n_steps == 0 {
        bail!("no `MD| Step number` line found; this is not a CP2K MD output");
    }
    // 重启段数比初始化次数少一（第一次不是重启）
    stats.n_restarts = stats.n_restarts.saturating_sub(1);
    match pending {
        Some((a, true)) => {
            let view: Vec<&str> = window.iter().map(|l| l.as_str()).collect();
            parse_step(&view, a, base, &inis, &mut stats, &mut acc)?;
        }
        Some((_, false)) => stats.n_scf_failed += 1,
        None => {}
    }
    let mut traj = acc.traj;
    for f in &mut traj.frames {
        // XYZ when unrecognised or absent, unlike the input reader: see `cp2k_periodic`
        f.pbc = pbc.unwrap_or([true; 3]);
    }

    if traj.frames.is_empty() {
        let hint = if stats.n_no_cell > 0 {
            "; frames without a cell line mean &MOTION/&PRINT/&CELL is not printed to __STD_OUT__"
        } else {
            ""
        };
        bail!(
            "no usable frame: {} step(s), {} dropped ({}){hint}",
            stats.n_steps, stats.n_dropped(), stats.breakdown()
        );
    }

    traj.metadata.program = Some(match version {
        Some(v) => format!("CP2K {v} out"),
        None => "CP2K out".to_string(),
    });
    Ok((traj, stats))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// CP2K moved the energy unit between brackets twice; all three parse.
    ///
    /// The `( QS )` earlier on the line is why this cannot be "the first
    /// parenthesised group": that would read the unit as `QS` on every release.
    #[test]
    fn the_energy_unit_is_read_in_all_three_bracketings() {
        let hartree = -1_766.225_653_832_774_2 * HARTREE_TO_EV;
        for line in [
            " ENERGY| Total FORCE_EVAL ( QS ) energy (a.u.):            -1766.225653832774242",
            " ENERGY| Total FORCE_EVAL ( QS ) energy [a.u.]:            -1766.225653832774242",
            " ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]          -1766.225653832774242",
        ] {
            let got = energy_to_ev(line).unwrap_or_else(|e| panic!("{line}: {e}"));
            assert!((got - hartree).abs() < 1e-9, "{line} -> {got}");
        }
        assert_eq!(energy_unit(" ENERGY| ... energy (a.u.):  -1.0"), Some("a.u."));
    }

    /// An unverified release is reported, not refused.
    #[test]
    fn a_release_without_a_fixture_earns_a_note_rather_than_a_refusal() {
        assert_eq!(version_note(Some("2025.2")), None);
        assert_eq!(version_note(Some("2026.1")), None, "2026 沿用 2025 布局");
        let old = version_note(Some("7.1")).expect("7.1 未验证,该有提示");
        assert!(old.contains("7.1") && old.contains("2025"), "{old}");
        assert!(version_note(None).is_some(), "没有版本行也该提示");
    }

    /// CP2K <= 7.1 printed the stress block with no `STRESS|` prefix.
    ///
    /// Asserts the tensor, not just that parsing succeeded: the failure this
    /// guards against is a frame that comes back fine but carries no stress,
    /// which only shows up as a missing `virial.npy` much later.
    #[test]
    fn the_prefixless_stress_block_of_old_releases_is_read() {
        let old = MINI.replace(
            " STRESS| Analytical stress tensor [bar]\n\
             \x20STRESS|                        x                   y                   z\n\
             \x20STRESS|      x        1.00000000000E+04   0.00000000000E+00   0.00000000000E+00\n\
             \x20STRESS|      y        0.00000000000E+00   2.00000000000E+04   0.00000000000E+00\n\
             \x20STRESS|      z        0.00000000000E+00   0.00000000000E+00   3.00000000000E+04\n",
            " STRESS TENSOR [GPa]\n\
             \n\
             \x20           X               Y               Z\n\
             \x20 X       1.00000000      0.00000000      0.00000000\n\
             \x20 Y       0.00000000      2.00000000      0.00000000\n\
             \x20 Z       0.00000000      0.00000000      3.00000000\n\
             \n\
             \x20 1/3 Trace(stress tensor):   2.00000000E+00\n\
             \n\
             \x20EIGENVECTORS AND EIGENVALUES OF THE STRESS TENSOR\n\
             \n\
             \x20        1.00000000      2.00000000      3.00000000\n",
        );
        assert!(old.contains("STRESS TENSOR [GPa]"), "替换没生效,测试在测别的东西");
        let (traj, _) = parse_cp2k_md(&old).unwrap();
        let s = traj.frames[0].stress.expect("旧格式应力块必须读出来");
        // 1 GPa 与 10 kbar 是同一个应力,两条路必须给出同一个张量
        let (base, _) = parse_cp2k_md(MINI).unwrap();
        let b = base.frames[0].stress.unwrap();
        for i in 0..3 {
            for j in 0..3 {
                assert!((s[(i, j)] - b[(i, j)]).abs() < 1e-12, "({i},{j}) {s:?} vs {b:?}");
            }
        }
    }

    // 两帧的迷你 out：第二帧的 SCF 故意不收敛
    const MINI: &str = concat!(
        " SCF run converged in     5 steps\n",
        " ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]          -10.500000000000000\n",
        " STRESS| Analytical stress tensor [bar]\n",
        " STRESS|                        x                   y                   z\n",
        " STRESS|      x        1.00000000000E+04   0.00000000000E+00   0.00000000000E+00\n",
        " STRESS|      y        0.00000000000E+00   2.00000000000E+04   0.00000000000E+00\n",
        " STRESS|      z        0.00000000000E+00   0.00000000000E+00   3.00000000000E+04\n",
        " MD| Step number                                                               1\n",
        " MD| Time [fs]                                                          1.000000\n",
        "      2\n",
        " i =        1, time =        1.000, E =       -10.5000000000\n",
        " Si         0.0000000000        0.0000000000        0.0000000000\n",
        "  O         1.0000000000        0.0000000000        0.0000000000\n",
        "      2\n",
        " i =        1, time =        1.000, E =       -10.5000000000\n",
        " Si         0.0100000000        0.0000000000        0.0000000000\n",
        "  O        -0.0100000000        0.0000000000        0.0000000000\n",
        "       1       1.000       5.0000000000        0.0000000000        0.0000000000",
        "        0.0000000000       5.0000000000        0.0000000000",
        "        0.0000000000        0.0000000000       5.0000000000          125.0000000000\n",
        " SCF run NOT converged\n",
        " ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]          -10.400000000000000\n",
        " STRESS| Analytical stress tensor [bar]\n",
        " STRESS|                        x                   y                   z\n",
        " STRESS|      x        1.00000000000E+04   0.00000000000E+00   0.00000000000E+00\n",
        " STRESS|      y        0.00000000000E+00   2.00000000000E+04   0.00000000000E+00\n",
        " STRESS|      z        0.00000000000E+00   0.00000000000E+00   3.00000000000E+04\n",
        " MD| Step number                                                               2\n",
        "      2\n",
        " i =        2, time =        2.000, E =       -10.4000000000\n",
        " Si         0.0000000000        0.0000000000        0.0000000000\n",
        "  O         1.0000000000        0.0000000000        0.0000000000\n",
        "      2\n",
        " i =        2, time =        2.000, E =       -10.4000000000\n",
        " Si         0.0100000000        0.0000000000        0.0000000000\n",
        "  O        -0.0100000000        0.0000000000        0.0000000000\n",
        "       2       2.000       5.0000000000        0.0000000000        0.0000000000",
        "        0.0000000000       5.0000000000        0.0000000000",
        "        0.0000000000        0.0000000000       5.0000000000          125.0000000000\n",
    );


    // 同一份数据的几种「换了排版」的写法；解析结果必须逐位相同。
    // 这是 token 匹配相对字面匹配的全部理由，所以它得有测试兜着。
    fn variants() -> Vec<(&'static str, String)> {
        let relayout = |f: fn(&str) -> String| -> String {
            MINI.lines().map(f).collect::<Vec<_>>().join("\n") + "\n"
        };
        vec![
            // 所有空白变三倍，模拟列宽调整
            ("wider columns", MINI.replace(' ', "   ")),
            // 行首缩进消失
            ("no indent", relayout(|l| l.trim_start().to_string())),
            // 缩进换成制表符
            ("tab indent", relayout(|l| format!("\t{}", l.trim_start()))),
            // cell 行前面多出一列（某个版本加了个计数器）
            (
                "extra cell column",
                MINI.replace("\n       1       1.000       5.0000000000",
                             "\n     42       1       1.000       5.0000000000"),
            ),
        ]
    }

    // CP2K 2025/2026 wording (qs_scf.F; examples/cp2k/md/.../02Al.out): every verdict
    // line starts with `***`, so a leading-token match never saw one and every frame
    // passed as converged. MINI's bare wording is what the tests used to cover
    #[test]
    fn real_scf_wording_drops_the_unconverged_step() {
        let text = MINI
            .replace(" SCF run converged in     5 steps", "  *** SCF run converged in     5 steps ***")
            .replace(
                " SCF run NOT converged",
                " *** SCF run terminated by external request ***\n\
                 *** WARNING in qs_scf.F:630 :: SCF run NOT converged ***",
            );
        let (t, st) = parse_cp2k_md(&text).unwrap();
        assert_eq!((st.n_steps, st.n_kept, st.n_scf_failed), (2, 1, 1));
        assert_eq!(t.frames[0].energy, Some(-10.5 * HARTREE_TO_EV));
    }

    // "terminated by external request" alone (no NOT converged line after it) is no
    // convergence either
    #[test]
    fn terminated_scf_is_not_converged() {
        let text = MINI.replace(" SCF run NOT converged", " *** SCF run terminated by external request ***");
        let (_, st) = parse_cp2k_md(&text).unwrap();
        assert_eq!((st.n_kept, st.n_scf_failed), (1, 1));
    }

    // A step without its own verdict line must not inherit the previous step's
    #[test]
    fn scf_verdict_does_not_carry_over_to_the_next_step() {
        let text = MINI
            .replace(" SCF run converged in     5 steps", " *** WARNING in qs_scf.F:630 :: SCF run NOT converged ***")
            .replace(" SCF run NOT converged\n", "");
        let (t, st) = parse_cp2k_md(&text).unwrap();
        assert_eq!((st.n_steps, st.n_kept, st.n_scf_failed), (2, 1, 1));
        assert_eq!(t.frames[0].energy, Some(-10.4 * HARTREE_TO_EV));
    }

    #[test]
    fn relayouts_parse_identically() {
        let (base, base_st) = parse_cp2k_md(MINI).unwrap();
        let b = &base.frames[0];
        for (name, text) in variants() {
            let (t, st) = parse_cp2k_md(&text)
                .unwrap_or_else(|e| panic!("{name}: {e:#}"));
            assert_eq!(st, base_st, "{name}: stats differ");
            assert_eq!(t.n_frames(), 1, "{name}");
            let f = &t.frames[0];
            assert_eq!(f.energy, b.energy, "{name}: energy");
            assert_eq!(f.forces(), b.forces(), "{name}: forces");
            assert_eq!(f.stress, b.stress, "{name}: stress");
            assert_eq!(
                f.cell.as_ref().unwrap().matrix,
                b.cell.as_ref().unwrap().matrix,
                "{name}: cell"
            );
            assert_eq!(
                f.atoms().map(|a| a.position).collect::<Vec<_>>(),
                b.atoms().map(|a| a.position).collect::<Vec<_>>(),
                "{name}: positions"
            );
        }
    }

    // 审查 A-17：手册模板曾漏了 &CELL，照它跑出的日志全部帧判 incomplete 且不说缺什么
    #[test]
    fn a_missing_cell_line_is_counted_on_its_own() {
        let cell = concat!(
            "       1       1.000       5.0000000000        0.0000000000        0.0000000000",
            "        0.0000000000       5.0000000000        0.0000000000",
            "        0.0000000000        0.0000000000       5.0000000000          125.0000000000\n",
        );
        assert_eq!(MINI.matches(cell).count(), 1);
        // MINI 的第 2 帧 SCF 未收敛，去掉第 1 帧的 cell 后一帧不剩：报错须点名缺 cell 与 &CELL
        let err = format!("{:#}", parse_cp2k_md(&MINI.replace(cell, "")).unwrap_err());
        assert!(err.contains("1 no cell line") && err.contains("0 incomplete") && err.contains("&CELL"),
                "缺 cell 行应单独计数并点名 &CELL：{err}");
    }

    /// With `&STRESS` printed to stdout and `&CELL` not, the stress line (step, time, nine
    /// components) follows the force block; its volume does not match the nine, so it is no cell.
    #[test]
    fn a_stress_line_in_place_of_the_cell_line_is_no_cell() {
        let cell = concat!(
            "       1       1.000       5.0000000000        0.0000000000        0.0000000000",
            "        0.0000000000       5.0000000000        0.0000000000",
            "        0.0000000000        0.0000000000       5.0000000000          125.0000000000\n",
        );
        let stress = concat!(
            "       1       1.000   3010.0000000000      12.0000000000     -40.0000000000",
            "      12.0000000000    2950.0000000000      25.0000000000",
            "     -40.0000000000      25.0000000000    3100.0000000000\n",
        );
        assert_eq!(MINI.matches(cell).count(), 1);
        let err = format!("{:#}", parse_cp2k_md(&MINI.replace(cell, stress)).unwrap_err());
        assert!(err.contains("1 no cell line") && err.contains("&CELL"), "{err}");

        // A NaN or an all-zero line fails the check as well
        let nan = cell.replace("125.0000000000", "NaN");
        let zero = cell.replace("5.0000000000", "0.0000000000").replace("125.0000000000", "0.0000000000");
        for bad in [nan, zero] {
            let err = format!("{:#}", parse_cp2k_md(&MINI.replace(cell, &bad)).unwrap_err());
            assert!(err.contains("1 no cell line"), "{bad}: {err}");
        }
    }

    // VELOCITIES 也打到 __STD_OUT__ 时多出一个同构 xyz 块；它若排在力块之前，
    // 「第二个块」读到的是速度却当力存。认不出哪块是力，整份报错
    /// Review 2026-10-30 A1-L10: a force block naming other elements than the coordinates
    /// on the first frame used to become the reference instead of being counted
    #[test]
    fn the_first_frame_compares_its_force_block_with_its_coordinates() {
        let o_force = "  O        -0.0100000000";
        assert_eq!(MINI.matches(o_force).count(), 2);
        let text = MINI.replacen(o_force, " Al        -0.0100000000", 1);
        // frame 2 is unconverged, so with frame 1 refused nothing is left
        let err = format!("{:#}", parse_cp2k_md(&text).unwrap_err());
        assert!(err.contains("1 composition"), "{err}");
    }

    /// Review 2026-12-10 F2-5: the two blocks list the atoms in one order, so they are
    /// compared in order. Compared sorted, a force block with its rows swapped passed, and
    /// each force went to the other atom
    #[test]
    fn a_force_block_in_another_atom_order_is_refused() {
        let rows = " Si         0.0100000000        0.0000000000        0.0000000000\n\
                    \x20 O        -0.0100000000        0.0000000000        0.0000000000\n";
        assert_eq!(MINI.matches(rows).count(), 2);
        let swapped = " O          0.0100000000        0.0000000000        0.0000000000\n\
                       \x20Si        -0.0100000000        0.0000000000        0.0000000000\n";
        let text = MINI.replacen(rows, swapped, 1);
        let err = format!("{:#}", parse_cp2k_md(&text).unwrap_err());
        assert!(err.contains("1 composition"), "{err}");
    }

    /// Review 2026-10-30 A1-L11: a stress block cut short is an incomplete frame, not a
    /// frame without stress (it used to surface only as "N frame(s) lack stress" downstream)
    #[test]
    fn a_short_stress_block_is_counted_incomplete() {
        let z_row = " STRESS|      z        0.00000000000E+00   0.00000000000E+00   3.00000000000E+04\n";
        assert_eq!(MINI.matches(z_row).count(), 2);
        let err = format!("{:#}", parse_cp2k_md(&MINI.replacen(z_row, "", 1)).unwrap_err());
        assert!(err.contains("1 incomplete"), "{err}");
    }

    /// A stress block cut short ends at its step's anchor: the coordinate row of an yttrium
    /// atom after it starts with `Y`, the row label of releases <= 7.1, and was read as the
    /// missing third row (review 2026-12-10 F2-G1)
    #[test]
    fn a_short_stress_block_takes_no_row_past_the_anchor() {
        let z_row = " STRESS|      z        0.00000000000E+00   0.00000000000E+00   3.00000000000E+04\n";
        let text = MINI.replacen(z_row, "", 1).replace(" Si ", "  Y ");
        assert!(text.contains("\n  Y         0.0000000000"), "the replacement did not take");
        let err = format!("{:#}", parse_cp2k_md(&text).unwrap_err());
        assert!(err.contains("1 incomplete"), "{err}");
    }

    /// An atom count past usize in a step is no block head; `first + n` used to overflow
    /// (review 2026-12-10 F2-G1)
    #[test]
    fn an_atom_count_past_usize_is_no_block_head() {
        let anchor = " MD| Step number                                                               1\n";
        let text = MINI.replacen(anchor, &format!("{anchor}{}\n", usize::MAX), 1);
        assert_ne!(text, MINI);
        let (traj, _) = parse_cp2k_md(&text).unwrap();
        let (base, _) = parse_cp2k_md(MINI).unwrap();
        assert_eq!(traj.n_frames(), base.n_frames());
        let (f, b) = (&traj.frames[0], &base.frames[0]);
        assert_eq!((f.positions(), f.forces(), f.stress, f.energy), (b.positions(), b.forces(), b.stress, b.energy));
    }

    /// Review 2026-11-06 A2-2: a step without its `ENERGY|` line is incomplete, as in the
    /// other output readers; it used to be kept with no energy
    #[test]
    fn a_step_without_energy_is_counted_incomplete() {
        let e_row = " ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]          -10.500000000000000\n";
        assert_eq!(MINI.matches(e_row).count(), 1);
        let err = format!("{:#}", parse_cp2k_md(&MINI.replace(e_row, "")).unwrap_err());
        assert!(err.contains("1 incomplete"), "{err}");
    }

    #[test]
    fn a_third_xyz_block_is_an_error() {
        let coords = concat!(
            "      2\n",
            " i =        1, time =        1.000, E =       -10.5000000000\n",
            " Si         0.0000000000        0.0000000000        0.0000000000\n",
            "  O         1.0000000000        0.0000000000        0.0000000000\n",
        );
        assert_eq!(MINI.matches(coords).count(), 1);
        let text = MINI.replace(coords, &format!("{coords}{coords}"));
        let err = format!("{:#}", parse_cp2k_md(&text).unwrap_err());
        assert!(err.contains("VELOCITIES"), "应点名 VELOCITIES：{err}");
    }

    /// Review 2026-11-13 C1-8: an appended fresh run prints its initial SCF (energy, stress),
    /// `MD_INI|` and its initial configuration between the first run's last step and its own
    /// step 1. The configuration was taken for a third block (VELOCITIES on stdout), and the
    /// initial stress would have gone to a step 1 that prints none.
    #[test]
    fn a_fresh_run_appended_is_read_between_its_md_ini_lines() {
        let init = concat!(
            " SCF run converged in     9 steps\n",
            " ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]          -99.000000000000000\n",
            " STRESS| Analytical stress tensor [bar]\n",
            " STRESS|      x        9.00000000000E+04   0.00000000000E+00   0.00000000000E+00\n",
            " STRESS|      y        0.00000000000E+00   9.00000000000E+04   0.00000000000E+00\n",
            " STRESS|      z        0.00000000000E+00   0.00000000000E+00   9.00000000000E+04\n",
            " MD_INI| MD initialization\n",
            "      2\n",
            " i =        0, time =        0.000, E =       -99.0000000000\n",
            " Si         0.0000000000        0.0000000000        0.0000000000\n",
            "  O         1.0000000000        0.0000000000        0.0000000000\n",
        );
        // Both steps converged, so the first run's last step is the one read up to the init block
        let run = MINI.replace(" SCF run NOT converged\n", " SCF run converged in     5 steps\n");
        assert_ne!(run, MINI);
        // The second run's step 1 prints no stress (STRESS each n steps)
        let first_stress = run.find(" STRESS| Analytical").unwrap();
        let step1 = run.find(" MD| Step number").unwrap();
        let run2 = format!("{}{}", &run[..first_stress], &run[step1..]);

        let (traj, _) = parse_cp2k_md(&format!("{run}{init}{run2}")).unwrap();
        assert_eq!(traj.n_frames(), 4);
        let f = &traj.frames[2];
        assert!(f.stress.is_none(), "the initial stress went to step 1: {:?}", f.stress);
        assert!((f.energy.unwrap() - -10.5 * HARTREE_TO_EV).abs() < 1e-9, "{:?}", f.energy);
    }

    #[test]
    fn stress_block_tolerates_extra_header_rows() {
        // 在表头与数值之间插一行；靠"解析得出三个浮点"筛选，多几行表头无所谓
        let text = MINI.replace(
            " STRESS|                        x                   y                   z\n",
            " STRESS|                        x                   y                   z\n STRESS|  (in the cell frame)\n",
        );
        let (t, _) = parse_cp2k_md(&text).unwrap();
        let (base, _) = parse_cp2k_md(MINI).unwrap();
        assert_eq!(t.frames[0].stress, base.frames[0].stress);
    }

    #[test]
    fn version_string_reaches_the_metadata() {
        let text = format!(" CP2K| version string:                 CP2K version 2024.1\n{MINI}");
        let (t, _) = parse_cp2k_md(&text).unwrap();
        assert_eq!(t.metadata.program.as_deref(), Some("CP2K 2024.1 out"));
    }

    #[test]
    fn a_numerical_stress_block_is_read_as_the_analytical_one() {
        let num = MINI.replace("STRESS| Analytical stress tensor", "STRESS| Numerical stress tensor");
        assert_ne!(num, MINI);
        let s = |t: &str| parse_cp2k_md(t).unwrap().0.frames[0].stress;
        assert_eq!(s(&num).expect("Numerical stress must be read"), s(MINI).unwrap());
    }

    #[test]
    fn parses_units_and_drops_unconverged_frames() {
        let (traj, st) = parse_cp2k_md(MINI).unwrap();
        assert_eq!(st.n_steps, 2);
        assert_eq!(st.n_kept, 1);
        assert_eq!(st.n_scf_failed, 1);
        assert_eq!(st.n_incomplete, 0);
        assert_eq!(traj.n_frames(), 1);

        let f = &traj.frames[0];
        assert_eq!(f.n_atoms(), 2);
        assert_eq!(f.element(0), "Si");
        // -10.5 hartree
        assert!((f.energy.unwrap() - -10.5 * HARTREE_TO_EV).abs() < 1e-9);
        // 0.01 Hartree/Bohr
        let fx = f.forces().unwrap()[0].x;
        assert!((fx - 0.01 * HARTREE_TO_EV / BOHR_TO_ANG).abs() < 1e-9);
        // 1e4 bar = 1 GPa；符号原样保留（正 = 压缩）
        let s = f.stress.unwrap();
        assert!((s[(0, 0)] - 1.0 / 160.217_663_4).abs() < 1e-9);
        assert!(s[(1, 1)] > s[(0, 0)]);
        assert_eq!(s[(0, 1)], 0.0);
        // cell 行优先：对角 5 Å
        let m = f.cell.as_ref().unwrap().matrix;
        assert_eq!((m[(0, 0)], m[(1, 1)], m[(2, 2)]), (5.0, 5.0, 5.0));
    }

    #[test]
    fn unknown_stress_unit_is_an_error() {
        let bad = MINI.replace("[bar]", "[atm]");
        let err = parse_cp2k_md(&bad).unwrap_err().to_string();
        assert!(err.contains("atm"), "{err}");
    }

    #[test]
    fn truncated_last_frame_is_dropped_not_fatal() {
        // 砍掉最后一帧的力块之后的一切，模拟作业被 kill
        let cut = MINI.find("       2       2.000").unwrap();
        let (traj, st) = parse_cp2k_md(&MINI[..cut]).unwrap();
        assert_eq!(traj.n_frames(), 1);
        assert_eq!(st.n_scf_failed, 1);
    }

    /// End-to-end against a real CP2K MD log, cut from `examples/cp2k/md/total.out`.
    ///
    /// The temperature line carries the instantaneous value and the running
    /// average; this fixture was chosen because the two differ from frame 2 on
    /// (866.567046 vs 915.738083), so reading the wrong column fails here
    /// instead of producing a plausible, slowly flattening curve.
    #[test]
    fn reads_temperature_from_the_instantaneous_column() {
        let (traj, st) =
            read_cp2k_md(Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/cp2k_md_3frames.out"))).unwrap();
        assert_eq!(traj.n_frames(), 3, "stats: {st:?}");
        assert!(traj.frames.iter().all(|f| f.shares_sites_with(&traj.frames[0])), "frames share one site table as read (E2-18)");
        let want = [964.909119, 866.567046, 724.603525];
        for (i, w) in want.iter().enumerate() {
            let got = traj.frames[i].temperature.expect("temperature should be read");
            assert!((got - w).abs() < 1e-9, "frame {i}: got {got}, want {w}");
        }
    }

    #[test]
    fn periodicity_comes_from_the_cell_header_line_only() {
        let text = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/cp2k_md_3frames.out")).unwrap();
        let (traj, _) = parse_cp2k_md(&text).unwrap();
        assert!(traj.frames.iter().all(|f| f.pbc == [true; 3]));
        // 只改 ` CELL| Periodicity`；CELL_TOP / CELL_REF 仍是 XYZ，不能被它们带偏
        let xy: String = text.lines().map(|l| {
            if l.trim_start().starts_with("CELL| Periodicity") { l.replace("XYZ", " XY") } else { l.to_string() }
        }).collect::<Vec<_>>().join("\n");
        let (traj, _) = parse_cp2k_md(&xy).unwrap();
        assert!(traj.frames.iter().all(|f| f.pbc == [true, true, false]));
    }
}
