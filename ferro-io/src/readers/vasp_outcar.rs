//! VASP `OUTCAR` reader for AIMD trajectories.
//!
//! # What is taken, and why that one
//!
//! * **Energy** — `free  energy   TOTEN`, not `energy(sigma->0)`. The forces
//!   printed alongside are the derivatives of *that* free energy, so pairing
//!   the extrapolated energy with them would hand a model two halves of
//!   different functionals. dpdata makes the same choice, which also keeps
//!   datasets converted by either tool comparable.
//! * **Stress** — the `in kB` line, six Voigt components in VASP's own order
//!   `XX YY ZZ XY YZ ZX` (note: *not* the `XX YY ZZ YZ XZ XY` of the extxyz
//!   spec), scaled to eV/Å³ and stored **without a sign change**:
//!   [`ferro_core::Frame::stress`] is positive-for-compression, which is what
//!   VASP prints. ASE negates the same line on its way in because its own
//!   convention is the opposite one.
//! * **Cell** — read per frame from the block under `VOLUME and BASIS-vectors`.
//!   A frame without one is dropped rather than inheriting its predecessor's:
//!   in a fixed-cell run the two are identical and the bug would be invisible,
//!   which is exactly how a variable-cell run would come out silently wrong.
//! * **Elements** — `VRHFIN` symbols zipped with `ions per type`. Both appear
//!   more than once in a real OUTCAR; the repeats must agree.
//!
//! Blocks are located by token sequence and bounded by the next frame anchor,
//! never by a fixed line offset — dpdata reads the stress 14 lines below its
//! anchor, and that offset is a property of one VASP version's layout.

use std::path::Path;

use anyhow::{anyhow, bail, Context, Result};
use ferro_core::{Cell, Trajectory};
use nalgebra::{Matrix3, Vector3};

use super::aimd::{extend_span, AimdFormat, AimdStats};
use super::util::frame_on_prev_sites;
use ferro_core::units::{convert_pressure, PressureUnit};

/// True when `needle` appears as a contiguous run of the whitespace-separated
/// tokens `toks` of a line.
///
/// Matching on tokens rather than on the raw line makes every anchor immune to
/// column widths, alignment and indentation, which differ between VASP builds
/// and between ensembles.
/// `toks` is the line already split, once per line rather than once per anchor (review R1-10).
fn has_tokens(toks: &[&str], needle: &[&str]) -> bool {
    if needle.len() > toks.len() {
        return false;
    }
    toks.windows(needle.len()).any(|w| w == needle)
}

/// The floats among a line's tokens, in order. Takes the tokens the loop has already
/// split, not the line (review 2026-12-09 E2-11).
fn floats(toks: &[&str]) -> Vec<f64> {
    toks.iter().filter_map(|t| t.parse::<f64>().ok()).collect()
}

/// The first `N` floats among a line's tokens, None when it has fewer. An array rather than
/// `floats`' Vec: atom lines are most of an OUTCAR (review 2026-12-10 F2-7).
fn first_floats<const N: usize>(toks: &[&str]) -> Option<[f64; N]> {
    let mut it = toks.iter().filter_map(|t| t.parse::<f64>().ok());
    let mut out = [0.0; N];
    for slot in &mut out {
        *slot = it.next()?;
    }
    Some(out)
}

/// `Iteration  <ionic>( <scf>)` → the two numbers. The ionic one is `None` when VASP
/// overflowed its I6 field (`******` from step 10^6; review 2026-11-10 M1). `None` overall
/// when the SCF count does not read: an overflowed one (> 9999) is not a step's first.
fn iteration_numbers(line: &str) -> Option<(Option<i64>, i64)> {
    let rest = line.split("Iteration").nth(1)?;
    let (ionic, rest) = rest.split_once('(')?;
    let scf = rest.split_once(')')?.0.trim().parse().ok()?;
    Some((ionic.trim().parse().ok(), scf))
}

/// Everything a frame needs, filled as its lines go by.
#[derive(Default)]
struct Pending {
    step: i64,
    converged: Option<bool>,
    cell: Option<Matrix3<f64>>,
    stress_kb: Option<[f64; 6]>,
    /// an `in kB` line without six numbers (`*****` overflow): the step is incomplete
    stress_bad: bool,
    positions: Vec<Vector3<f64>>,
    forces: Vec<Vector3<f64>>,
    energy: Option<f64>,
    temperature: Option<f64>,
}

/// Reads a VASP OUTCAR and reports what was dropped.
pub fn read_vasp_outcar(path: &Path) -> Result<(Trajectory, AimdStats)> {
    parse_outcar_lines(super::util::text_lines(path)?).with_context(|| format!("parsing {}", path.display()))
}

fn parse_outcar_lines(lines: impl Iterator<Item = Result<String>>) -> Result<(Trajectory, AimdStats)> {
    let mut stats = AimdStats::new(AimdFormat::VaspOutcar);

    let mut symbols: Vec<String> = Vec::new();
    let mut counts: Option<Vec<usize>> = None;
    let mut elements: Vec<String> = Vec::new();
    // The first run's VRHFIN symbols, to name them when a later run differs
    let mut species: Vec<String> = Vec::new();

    let mut traj = Trajectory::new();
    traj.metadata.program = Some("VASP OUTCAR".to_string());
    let mut pending: Option<Pending> = None;
    // 需要跨行读取的块:剩余行数与去向
    let mut want_cell = 0usize;
    let mut cell_rows: Vec<[f64; 3]> = Vec::new();
    let mut in_cell_block = false;
    let mut want_atoms = 0usize;
    let mut skip_before_atoms = 0usize;

    for (no, line) in lines.enumerate() {
        let line = line?;
        // Split once per line, for every has_tokens below (review R1-10, 2026-10-30 A1-L7)
        let toks: Vec<&str> = line.split_whitespace().collect();

        // ── 头部:元素与计数 ──────────────────────────────────────────────
        if line.contains("VRHFIN") {
            if let Some(sym) = line.split("VRHFIN").nth(1).and_then(|r| {
                r.trim_start().trim_start_matches('=').split(':').next()
            }) {
                let sym = sym.trim().to_string();
                if !sym.is_empty() {
                    symbols.push(sym);
                }
            }
            continue;
        }
        if has_tokens(&toks, &["ions", "per", "type"]) {
            let here = line.split('=').nth(1).unwrap_or_default()
                .split_whitespace()
                .map(|t| t.parse::<usize>()
                    .map_err(|_| anyhow!("line {}: `ions per type` count '{t}' is not a number", no + 1)))
                .collect::<Result<Vec<usize>>>()?;
            match &counts {
                None => counts = Some(here),
                Some(prev) if *prev != here => bail!(
                    "two `ions per type` lines disagree ({prev:?} vs {here:?})"
                ),
                Some(_) => {}
            }
            continue;
        }

        // ── 帧锚点 ───────────────────────────────────────────────────────
        if line.contains("Iteration") {
            if let Some((ionic, scf)) = iteration_numbers(&line)
                && scf == 1 {
                // An overflowed step number is the one after the last
                let ionic = ionic.unwrap_or_else(|| stats.steps.map_or(1, |(_, last)| last + 1));
                // 第一帧开始前把头部定下来。A run appended later brings its own header, checked
                // against the first at its first step (review 2026-12-10 F2-G7)
                if elements.is_empty() {
                    elements = resolve_elements(&symbols, &counts)?;
                    species = std::mem::take(&mut symbols);
                } else if !symbols.is_empty() {
                    if resolve_elements(&symbols, &counts)? != elements {
                        let k = counts.as_ref().map_or(0, Vec::len);
                        bail!("line {}: the species list changes within the file ({:?} then {:?})",
                            no + 1, &species[..k], &symbols[..k]);
                    }
                    symbols.clear();
                }
                finish(&mut pending, &mut traj, &mut stats, &elements);
                // 离子步倒退 = 又一段运行接在后面。VASP 重启通常另写一个
                // OUTCAR,但被 cat 到一起的文件在实际数据里很常见,而拼接处
                // 那一步往往是被中断的半帧
                if let Some((_, last)) = stats.steps
                    && ionic < last {
                    stats.n_restarts += 1;
                }
                stats.n_steps += 1;
                extend_span(&mut stats.steps, ionic);
                pending = Some(Pending { step: ionic, ..Default::default() });
                // A block the last step left half read ends here: its remaining rows would
                // be taken from this step (review 2026-12-10 F2-G2)
                want_cell = 0;
                cell_rows.clear();
                in_cell_block = false;
                want_atoms = 0;
                skip_before_atoms = 0;
            }
            continue;
        }
        let Some(p) = pending.as_mut() else { continue };

        // ── 跨行块的续读 ─────────────────────────────────────────────────
        if want_cell > 0 {
            // A row is 3F13.9: a component <= -10 fills its field and runs into the number
            // before it (`15.448966064-12.000000000`). Split a minus between two digits, as
            // ASE does; a row whose first three fields still do not read leaves the cell
            // unset, so the step is incomplete (review 2026-11-10 H1)
            let mut split = String::with_capacity(line.len() + 4);
            let mut prev = ' ';
            for c in line.chars() {
                if c == '-' && prev.is_ascii_digit() {
                    split.push(' ');
                }
                split.push(c);
                prev = c;
            }
            let row: Vec<f64> = split.split_whitespace().take(3).map_while(|t| t.parse().ok()).collect();
            if let [x, y, z] = row[..] {
                cell_rows.push([x, y, z]);
            }
            want_cell -= 1;
            if want_cell == 0 && cell_rows.len() == 3 {
                p.cell = Some(Matrix3::from_row_slice(cell_rows.as_flattened()));
            }
            continue;
        }
        if skip_before_atoms > 0 {
            skip_before_atoms -= 1;
            continue;
        }
        if want_atoms > 0 {
            let Some(v) = first_floats::<6>(&toks) else {
                // 块被截断:交给完整性检查处理
                want_atoms = 0;
                continue;
            };
            p.positions.push(Vector3::new(v[0], v[1], v[2]));
            p.forces.push(Vector3::new(v[3], v[4], v[5]));
            want_atoms -= 1;
            continue;
        }

        // ── 帧内锚点 ─────────────────────────────────────────────────────
        if has_tokens(&toks, &["aborting", "loop"]) {
            p.converged = Some(line.contains("EDIFF is reached"));
            continue;
        }
        // 离子温度。VASP 把它印在 EKIN_LAT(晶格自由度动能)那一行的括号里,
        // 标签因此有误导性 —— 它是离子温度,不是晶格温度:实测
        // EKIN=4.268142 eV、N=296 时 2*EKIN/(3N*k_B)=111.56,与该行打印的
        // 111.55 吻合。取 `(temperature` 之后的那个浮点,不写死列
        if has_tokens(&toks, &["kin.", "lattice"]) {
            let mut it = line.split_whitespace().skip_while(|t| !t.starts_with("(temperature"));
            it.next();
            p.temperature = it.next().and_then(|t| t.parse::<f64>().ok());
            continue;
        }
        if line.trim_start().starts_with("in kB") {
            match first_floats::<6>(&toks) {
                Some(v) => p.stress_kb = Some(v),
                None => p.stress_bad = true,
            }
            continue;
        }
        if has_tokens(&toks, &["VOLUME", "and", "BASIS-vectors"]) {
            in_cell_block = true;
            continue;
        }
        if in_cell_block && has_tokens(&toks, &["direct", "lattice", "vectors"]) {
            in_cell_block = false;
            want_cell = 3;
            cell_rows.clear();
            continue;
        }
        if has_tokens(&toks, &["POSITION", "TOTAL-FORCE"]) {
            want_atoms = elements.len();
            skip_before_atoms = 1; // 分隔线
            p.positions.clear();
            p.forces.clear();
            continue;
        }
        if has_tokens(&toks, &["free", "energy", "TOTEN"]) {
            let v = floats(&toks);
            p.energy = v.last().copied();
            continue;
        }
    }
    finish(&mut pending, &mut traj, &mut stats, &elements);

    if elements.is_empty() {
        bail!("no ionic step found (no `Iteration N( 1)` anchor)");
    }
    Ok((traj, stats))
}

/// Zips `VRHFIN` symbols with `ions per type`, checking the repeats agree.
fn resolve_elements(
    symbols: &[String],
    counts: &Option<Vec<usize>>,
) -> Result<Vec<String>> {
    let counts = counts
        .as_ref()
        .with_context(|| "no `ions per type` line before the first step")?;
    if counts.is_empty() {
        bail!("`ions per type` names no species");
    }
    if symbols.len() < counts.len() {
        bail!(
            "{} VRHFIN symbol(s) for {} species in `ions per type`. \
             A VASP <= 6.3 bug drops species names from OUTCAR; vasprun.xml \
             carries them properly",
            symbols.len(), counts.len()
        );
    }
    // A part list would shift every list after it (review 2026-12-10 F2-G7)
    if !symbols.len().is_multiple_of(counts.len()) {
        bail!(
            "{} VRHFIN symbol(s) do not make whole lists of the {} species in `ions per type`",
            symbols.len(), counts.len()
        );
    }
    // 头部会重复打印几遍;每一遍必须逐字相同,否则说明这不是同一个体系
    // At least one full list: there are no fewer symbols than species (checked above)
    let mut lists = symbols.chunks_exact(counts.len());
    let names = lists.next().expect("at least one full species list");
    if let Some(other) = lists.find(|l| l != &names) {
        bail!("the species list changes within the file ({names:?} then {other:?})");
    }
    Ok(names.iter().zip(counts).flat_map(|(sym, &n)| std::iter::repeat_n(sym.clone(), n)).collect())
}

/// Turns a completed [`Pending`] into a frame, or counts why it cannot.
fn finish(
    pending: &mut Option<Pending>,
    traj: &mut Trajectory,
    stats: &mut AimdStats,
    elements: &[String],
) {
    let Some(p) = pending.take() else { return };
    if p.converged == Some(false) {
        stats.n_scf_failed += 1;
        return;
    }
    let n = elements.len();
    let (Some(cell), Some(energy)) = (p.cell, p.energy) else {
        stats.n_incomplete += 1;
        return;
    };
    if p.positions.len() != n || p.forces.len() != n || p.converged.is_none() || p.stress_bad {
        stats.n_incomplete += 1;
        return;
    }
    let mut frame = frame_on_prev_sites(traj.frames.last(), elements.iter().map(|e| (e.as_str(), None)), p.positions);
    frame.cell = Some(Cell::from_matrix(cell));
    frame.pbc = [true; 3];
    frame.set_forces(Some(p.forces)).expect("one force per atom, checked above");
    frame.energy = Some(energy);
    frame.temperature = p.temperature;
    frame.step = Some(p.step);
    // in kB 的六个数是 VASP 自己的 Voigt 顺序 XX YY ZZ XY YZ ZX,与 extxyz 规格的
    // XX YY ZZ YZ XZ XY 不同。符号不变:VASP 与 Frame::stress 都是正 = 压缩
    if let Some(kb) = p.stress_kb {
        let e = |v: f64| convert_pressure(v, PressureUnit::Kbar, PressureUnit::EVPerAng3);
        let (xx, yy, zz) = (e(kb[0]), e(kb[1]), e(kb[2]));
        let (xy, yz, zx) = (e(kb[3]), e(kb[4]), e(kb[5]));
        frame.stress = Some(Matrix3::new(xx, xy, zx, xy, yy, yz, zx, yz, zz));
    }
    traj.add_frame(frame);
    stats.n_kept += 1;
}

#[cfg(test)]
mod tests {
    use super::*;

    const FIXTURE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/vasp_OUTCAR_2frames");

    /// Two frames with DIFFERENT cells, so a reader that reads the cell once
    /// and reuses it fails here. Real fixed-cell runs cannot catch that bug —
    /// the wrong answer is bit-identical to the right one.
    const VARIABLE_CELL: &str = r#" vasp.6.4.2 20Jul23 (build Aug 01 2023 12:00:00) complex
   VRHFIN =H: 1s1
   VRHFIN =O: 2s2 2p4
   ions per type =               1   1
--------------------------------------- Iteration      1(   1)  ---------------------------------------
------------------------ aborting loop because EDIFF is reached ----------------------------------------
  FORCE on cell =-STRESS in cart. coord.  units (eV):
  Total       1.00000     2.00000     3.00000     0.10000     0.20000     0.30000
  in kB      10.00000    20.00000    30.00000     1.00000     2.00000     3.00000
 VOLUME and BASIS-vectors are now :
 -----------------------------------------------------------------------------
      direct lattice vectors                 reciprocal lattice vectors
    10.000000000  0.000000000  0.000000000     0.100000000  0.000000000  0.000000000
     0.000000000 10.000000000  0.000000000     0.000000000  0.100000000  0.000000000
     0.000000000  0.000000000 10.000000000     0.000000000  0.000000000  0.100000000

 POSITION                                       TOTAL-FORCE (eV/Angst)
 -----------------------------------------------------------------------------------
      0.00000      0.00000      0.00000         0.100000      0.200000      0.300000
      1.00000      1.00000      1.00000        -0.100000     -0.200000     -0.300000
 -----------------------------------------------------------------------------------
    total drift:                                0.000000      0.000000      0.000000

  free  energy   TOTEN  =       -10.00000000 eV

--------------------------------------- Iteration      2(   1)  ---------------------------------------
------------------------ aborting loop because EDIFF is reached ----------------------------------------
  FORCE on cell =-STRESS in cart. coord.  units (eV):
  Total       1.00000     2.00000     3.00000     0.10000     0.20000     0.30000
  in kB      10.00000    20.00000    30.00000     1.00000     2.00000     3.00000
 VOLUME and BASIS-vectors are now :
 -----------------------------------------------------------------------------
      direct lattice vectors                 reciprocal lattice vectors
    11.000000000  0.000000000  0.000000000     0.090909091  0.000000000  0.000000000
     0.000000000 12.000000000  0.000000000     0.000000000  0.083333333  0.000000000
     0.000000000  0.000000000 13.000000000     0.000000000  0.000000000  0.076923077

 POSITION                                       TOTAL-FORCE (eV/Angst)
 -----------------------------------------------------------------------------------
      0.00000      0.00000      0.00000         0.100000      0.200000      0.300000
      1.00000      1.00000      1.00000        -0.100000     -0.200000     -0.300000
 -----------------------------------------------------------------------------------
  free  energy   TOTEN  =       -20.00000000 eV
"#;

    use crate::testutil::write_tmp as tmp;

    #[test]
    fn reads_two_real_frames() {
        let (traj, stats) = read_vasp_outcar(Path::new(FIXTURE)).unwrap();
        assert_eq!(traj.n_frames(), 2);
        assert_eq!(stats.n_kept, 2);
        assert_eq!(stats.n_dropped(), 0);
        assert_eq!(stats.steps, Some((1, 2)));
        let f = traj.first().unwrap();
        assert_eq!(f.n_atoms(), 297);
        // VRHFIN 的顺序 zip ions per type: O 198, P 66, Zn 33
        assert_eq!(f.atom(0).element, "O");
        assert_eq!(f.atom(197).element, "O");
        assert_eq!(f.atom(198).element, "P");
        assert_eq!(f.atom(263).element, "P");
        assert_eq!(f.atom(264).element, "Zn");
        assert_eq!(f.atom(296).element, "Zn");
    }

    /// Reference values from dpdata 1.0.2 reading the same file — an outside
    /// implementation, not this reader's own round trip.
    #[test]
    fn matches_dpdata_on_the_real_fixture() {
        let (traj, _) = read_vasp_outcar(Path::new(FIXTURE)).unwrap();
        let f0 = &traj.frames[0];
        assert!((f0.energy.unwrap() - -2041.07506914).abs() < 1e-8);
        assert!((traj.frames[1].energy.unwrap() - -2045.47272826).abs() < 1e-8);

        let p0 = f0.atom(0).position;
        for (got, want) in p0.iter().zip(&[2.15183, 5.81516, 1.20982]) {
            assert!((got - want).abs() < 1e-9, "{p0:?}");
        }
        let fl = f0.forces().unwrap().last().unwrap();
        for (got, want) in fl.iter().zip(&[-1.609282, 0.303173, -0.607801]) {
            assert!((got - want).abs() < 1e-9, "{fl:?}");
        }
        // sigma = virial/V from dpdata; 容差放到 1e-7 相对量,因为 dpdata 用的
        // eV/Å³→GPa 常数是 160.2176621 而 units.rs 用 CODATA 2018 的 160.2176634
        let s = f0.stress.unwrap();
        let want = [
            [0.10444031438653728, -0.000673727219491115, 0.005413310796275813],
            [-0.000673727219491115, 0.1040530100207972, -0.003939890220130731],
            [0.005413310796275813, -0.003939890220130731, 0.10906719503304999],
        ];
        for i in 0..3 {
            for j in 0..3 {
                let (g, w) = (s[(i, j)], want[i][j]);
                assert!((g - w).abs() <= 1e-7 * w.abs().max(1e-3), "({i},{j}) {g} vs {w}");
            }
        }
    }

    /// VASP 6.5.1 single points (`IBRION = -1`, r2SCAN-D3), one run per directory.
    /// Reference values from dpdata 1.0.2 on the same files; the atom checked is
    /// the one with the largest force component (frame_0161 holds 13.76 eV/Å).
    #[test]
    fn matches_dpdata_on_vasp_6_5_single_points() {
        // 循环体与 vasprun.rs 的同名测试相同；只两处，按 R6 不抽 helper
        // (帧目录, 能量, a, 原子号, 坐标, 力, dpdata 的 virial [eV] 行优先)
        type Case = (&'static str, f64, f64, usize, [f64; 3], [f64; 3], [f64; 9]);
        let cases: [Case; 3] = [
            ("frame_0011", -2724.82410263, 16.097083299, 74,
             [13.4443, 11.7632, 0.13422], [-4.344955, 8.577855, -0.540248],
             [-107.24791778309772, -2.491007558473333, 22.105417411592217,
              -2.491007558473333, -73.32043909350077, -4.5931799923884,
              22.105417411592217, -4.5931799923884, -58.82932771438383]),
            ("frame_0161", -2720.29256226, 15.961594023, 250,
             [14.5466, 11.3152, 0.15063], [-13.760733, -1.107166, 2.543958],
             [-60.961416673758784, 2.282868690706929, -8.862531703448,
              2.282868690706929, -80.22866395078611, 3.43681614744905,
              -8.862531703448, 3.43681614744905, -49.58770910528141]),
            ("frame_0194", -2733.85701426, 16.008691724, 66,
             [9.96777, 7.67749, 8.11269], [0.117336, 8.390219, -1.05019],
             [-32.26905676301085, 0.8548097898401235, 14.74407329827738,
              0.8548097898401235, -60.361703715538376, -4.227802874056789,
              14.74407329827738, -4.227802874056789, -49.205234994157856]),
        ];
        for (dir, e, a, i, pos, force, virial) in cases {
            let path = format!("{}/../tests/vasp651_sp/{dir}/OUTCAR", env!("CARGO_MANIFEST_DIR"));
            let (traj, stats) = read_vasp_outcar(Path::new(&path)).unwrap();
            assert_eq!((traj.n_frames(), stats.n_dropped()), (1, 0), "{dir}");
            let f = &traj.frames[0];
            assert_eq!(f.n_atoms(), 302, "{dir}");
            assert!((f.energy.unwrap() - e).abs() < 1e-8, "{dir} 能量");
            let cell = f.cell.as_ref().unwrap();
            assert!((cell.matrix[(0, 0)] - a).abs() < 1e-9, "{dir} 晶胞");
            for (g, w) in f.atom(i).position.iter().zip(&pos) {
                assert!((g - w).abs() < 1e-9, "{dir} 坐标 {g} vs {w}");
            }
            for (g, w) in f.forces().unwrap()[i].iter().zip(&force) {
                assert!((g - w).abs() < 1e-9, "{dir} 力 {g} vs {w}");
            }
            // 1e-7 相对容差同上:两边 eV/Å³ 换算常数差 8e-9
            let v = f.stress.unwrap() * cell.volume();
            let got = ferro_core::matrix3_row_major(&v);
            for (k, (g, w)) in got.iter().zip(&virial).enumerate() {
                assert!((g - w).abs() <= 1e-7 * w.abs().max(1.0), "{dir} virial[{k}] {g} vs {w}");
            }
        }
    }

    #[test]
    fn the_stress_is_symmetric_and_positive_for_compression() {
        let (traj, _) = read_vasp_outcar(Path::new(FIXTURE)).unwrap();
        let s = traj.frames[0].stress.unwrap();
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            assert!((s[(i, j)] - s[(j, i)]).abs() < 1e-15);
        }
        // 3000 K 的致密玻璃处于受压状态,VASP 打的 in kB 为正,Ferro 同号
        assert!(s[(0, 0)] > 0.0);
    }

    #[test]
    fn every_frame_reads_its_own_cell() {
        let (traj, _) =
            read_vasp_outcar(&tmp("vc.outcar", VARIABLE_CELL)).unwrap();
        assert_eq!(traj.n_frames(), 2);
        let a = traj.frames[0].cell.as_ref().unwrap().matrix;
        let b = traj.frames[1].cell.as_ref().unwrap().matrix;
        assert!((a[(0, 0)] - 10.0).abs() < 1e-12);
        assert!((b[(0, 0)] - 11.0).abs() < 1e-12, "frame 1 reused frame 0's cell");
        assert!((b[(1, 1)] - 12.0).abs() < 1e-12);
        assert!((b[(2, 2)] - 13.0).abs() < 1e-12);
    }

    /// VASP writes a lattice row as 3F13.9: a component <= -10 fills its field and runs into
    /// the number before it. It used to be skipped, and the reciprocal vectors filled the row
    /// (review 2026-11-10 H1)
    #[test]
    fn a_lattice_component_glued_to_its_neighbour_is_split() {
        let row = "     0.000000000 12.000000000  0.000000000";
        assert_eq!(VARIABLE_CELL.matches(row).count(), 1);
        let body = VARIABLE_CELL.replacen(row, "     5.000000000-12.000000000  0.000000000", 1);
        let (traj, _) = read_vasp_outcar(&tmp("glued.outcar", &body)).unwrap();
        let b = traj.frames[1].cell.as_ref().unwrap().matrix;
        assert_eq!([b[(1, 0)], b[(1, 1)], b[(1, 2)]], [5.0, -12.0, 0.0]);
        assert_eq!(b[(0, 0)], 11.0);
    }

    /// The ionic step is I6: from step 10^6 VASP writes `******`. The anchor used to need the
    /// number, so every later step was read into one frame (review 2026-11-10 M1)
    #[test]
    fn an_overflowed_ionic_step_number_still_starts_a_frame() {
        let anchor = "Iteration      2(   1)";
        assert_eq!(VARIABLE_CELL.matches(anchor).count(), 1);
        let body = VARIABLE_CELL.replacen(anchor, "Iteration ******(   1)", 1);
        let (traj, stats) = read_vasp_outcar(&tmp("overflow_step.outcar", &body)).unwrap();
        assert_eq!(traj.n_frames(), 2);
        assert_eq!((stats.steps, stats.n_restarts), (Some((1, 2)), 0));
        assert_eq!(traj.frames[1].cell.as_ref().unwrap().matrix[(0, 0)], 11.0);
    }

    /// A lattice row whose first three fields do not all read is an incomplete step, not a
    /// row filled from the reciprocal vectors or from the next row
    #[test]
    fn an_unreadable_lattice_row_is_counted_incomplete() {
        let row = "    11.000000000  0.000000000  0.000000000";
        assert_eq!(VARIABLE_CELL.matches(row).count(), 1);
        let body = VARIABLE_CELL.replacen(row, "    11.000000000*************  0.000000000", 1);
        let (traj, stats) = read_vasp_outcar(&tmp("badcell.outcar", &body)).unwrap();
        assert_eq!((traj.n_frames(), stats.n_incomplete), (1, 1));
    }

    #[test]
    fn the_voigt_order_is_vasps_own() {
        // in kB = 10 20 30 1 2 3 → XX YY ZZ XY YZ ZX（不是 extxyz 规格的
        // XX YY ZZ YZ XZ XY）。搞混的话 xy 与 yz 会互换,而对角线看不出来
        let (traj, _) =
            read_vasp_outcar(&tmp("voigt.outcar", VARIABLE_CELL)).unwrap();
        let s = traj.frames[0].stress.unwrap();
        let k = |kb: f64| convert_pressure(kb, PressureUnit::Kbar, PressureUnit::EVPerAng3);
        assert!((s[(0, 1)] - k(1.0)).abs() < 1e-15, "xy");
        assert!((s[(1, 2)] - k(2.0)).abs() < 1e-15, "yz");
        assert!((s[(0, 2)] - k(3.0)).abs() < 1e-15, "zx");
    }

    #[test]
    fn an_unconverged_frame_is_dropped_and_counted() {
        let body = VARIABLE_CELL.replace(
            "------------------------ aborting loop because EDIFF is reached ---",
            "------------------------ aborting loop EDIFF was not reached ---",
        );
        let (traj, stats) =
            read_vasp_outcar(&tmp("unconv.outcar", &body)).unwrap();
        assert_eq!(traj.n_frames(), 0);
        assert_eq!(stats.n_scf_failed, 2);
        assert_eq!(stats.n_kept, 0);
    }

    /// A count in `ions per type` that does not parse is an error naming the line; it used to
    /// be skipped, and the error came later with the wrong reason (review 2026-11-06 A2-4)
    #[test]
    fn an_unreadable_ions_per_type_count_names_the_line() {
        let body = VARIABLE_CELL.replace("ions per type =               1   1", "ions per type =               1   x");
        let err = format!("{:#}", read_vasp_outcar(&tmp("ipt.outcar", &body)).unwrap_err());
        assert!(err.contains("ions per type") && err.contains("'x'") && err.contains("line "), "{err}");
    }

    /// An `in kB` line VASP overflowed (`*****`) is an incomplete step, not a frame without
    /// stress (review 2026-11-06 A2-3)
    #[test]
    fn an_overflowed_stress_line_is_counted_incomplete() {
        let row = "  in kB      10.00000    20.00000";
        assert_eq!(VARIABLE_CELL.matches(row).count(), 2);
        let body = VARIABLE_CELL.replacen(row, "  in kB    **********    20.00000", 1);
        let (traj, stats) = read_vasp_outcar(&tmp("overflow.outcar", &body)).unwrap();
        assert_eq!((traj.n_frames(), stats.n_incomplete), (1, 1));
    }

    #[test]
    fn a_truncated_last_frame_is_dropped_not_half_read() {
        let cut = VARIABLE_CELL.find("  free  energy   TOTEN  =       -20").unwrap();
        let (traj, stats) =
            read_vasp_outcar(&tmp("trunc.outcar", &VARIABLE_CELL[..cut])).unwrap();
        assert_eq!(traj.n_frames(), 1);
        assert_eq!(stats.n_incomplete, 1);
    }

    #[test]
    fn fewer_species_than_ions_per_type_names_vasprun_as_the_way_out() {
        let body = VARIABLE_CELL.replace("   VRHFIN =O: 2s2 2p4\n", "");
        let e = read_vasp_outcar(&tmp("nospec.outcar", &body)).unwrap_err();
        let msg = format!("{e:#}");
        assert!(msg.contains("vasprun.xml"), "{msg}");
    }

    #[test]
    fn a_restart_appended_to_the_same_file_is_counted() {
        // 离子步倒退 = 又一段运行。真实数据里就是这样:examples 那份 OUTCAR
        // 是 1..1575 接 1..425
        let body = format!("{VARIABLE_CELL}{}", VARIABLE_CELL
            .split("--------------------------------------- Iteration      1(   1)")
            .nth(1)
            .map(|rest| format!(
                "--------------------------------------- Iteration      1(   1){rest}"))
            .unwrap());
        let (traj, stats) =
            read_vasp_outcar(&tmp("restart.outcar", &body)).unwrap();
        assert_eq!(traj.n_frames(), 4);
        assert_eq!(stats.n_restarts, 1);
    }

    /// A step cut inside its lattice block, then a run appended: the new step starts afresh. The
    /// rows the cut block still wanted were taken from the new step, here its `aborting loop`
    /// line, and the new step was dropped as unconverged (review 2026-12-10 F2-G2)
    #[test]
    fn a_half_step_at_a_splice_takes_no_line_of_the_next() {
        let row = "    11.000000000  0.000000000  0.000000000     0.090909091  0.000000000  0.000000000\n";
        let cut = VARIABLE_CELL.find(row).unwrap() + row.len();
        let start = VARIABLE_CELL.find("--------------------------------------- Iteration      1(   1)").unwrap();
        let body = format!("{}{}", &VARIABLE_CELL[..cut], &VARIABLE_CELL[start..]);
        let (traj, stats) = read_vasp_outcar(&tmp("splice.outcar", &body)).unwrap();
        assert_eq!((traj.n_frames(), stats.n_incomplete, stats.n_restarts), (3, 1, 1));
    }

    /// Review 2026-12-10 F2-G7: a run appended with the same counts but other species is
    /// another system, not more frames of the first one's elements
    #[test]
    fn an_appended_run_of_other_species_is_an_error() {
        let swapped = VARIABLE_CELL.replace("VRHFIN =H: 1s1\n   VRHFIN =O: 2s2 2p4", "VRHFIN =O: 2s2 2p4\n   VRHFIN =H: 1s1");
        assert_ne!(swapped, VARIABLE_CELL);
        let err = read_vasp_outcar(&tmp("splice_species.outcar", &format!("{VARIABLE_CELL}{swapped}"))).unwrap_err();
        assert!(format!("{err:#}").contains("species list changes"), "{err:#}");
        // The same system appended still reads
        assert!(read_vasp_outcar(&tmp("splice_same.outcar", &format!("{VARIABLE_CELL}{VARIABLE_CELL}"))).is_ok());
    }

    /// Each run is checked on its own header: a header short of a name no longer passes by
    /// borrowing the next run's, and a part list is an error rather than dropped
    #[test]
    fn a_run_header_short_of_a_species_is_an_error() {
        let short = VARIABLE_CELL.replace("   VRHFIN =H: 1s1\n", "");
        assert_ne!(short, VARIABLE_CELL);
        let err = read_vasp_outcar(&tmp("splice_short.outcar", &format!("{VARIABLE_CELL}{short}"))).unwrap_err();
        assert!(format!("{err:#}").contains("1 VRHFIN symbol(s) for 2 species"), "{err:#}");
        let err = read_vasp_outcar(&tmp("splice_short3.outcar", &format!("{VARIABLE_CELL}{short}{VARIABLE_CELL}"))).unwrap_err();
        assert!(format!("{err:#}").contains("1 VRHFIN symbol(s) for 2 species"), "{err:#}");
        let extra = VARIABLE_CELL.replace("   VRHFIN =O: 2s2 2p4\n", "   VRHFIN =O: 2s2 2p4\n   VRHFIN =H: 1s1\n");
        let err = read_vasp_outcar(&tmp("part_list.outcar", &extra)).unwrap_err();
        assert!(format!("{err:#}").contains("do not make whole lists"), "{err:#}");
    }

    /// The ionic temperature is printed inside the parentheses of the EKIN_LAT
    /// line, whose own value is a different quantity.
    ///
    /// The fixture pins both halves of that trap: `EKIN_LAT = 0.000000` on both
    /// frames while the temperatures are 0.00 and 111.55 K, so picking the first
    /// float of the line would pass frame 0 and fail frame 1. The 111.55 also
    /// cross-checks the constant the vasprun reader derives with:
    /// 2 * 4.268142 / (3 * 296 * k_B) = 111.554.
    #[test]
    fn reads_ion_temperature_not_the_lattice_one() {
        let (traj, _) =
            read_vasp_outcar(Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/vasp_OUTCAR_2frames"))).unwrap();
        assert_eq!(traj.n_frames(), 2);
        let got: Vec<f64> = traj.frames.iter().map(|f| f.temperature.unwrap()).collect();
        assert!((got[0] - 0.0).abs() < 1e-9, "frame 0: got {}", got[0]);
        assert!((got[1] - 111.55).abs() < 1e-9, "frame 1: got {}", got[1]);

        // 与 vasprun 那条路用的是同一个式子:由 111.55 反解 EKIN,应回到 4.268142
        let n = 296.0;
        let ek = got[1] * 3.0 * n * ferro_core::units::BOLTZMANN_EV_K / 2.0;
        assert!((ek - 4.268142).abs() < 5e-4, "EKIN back-solve: got {ek}, want 4.268142");
    }
}
