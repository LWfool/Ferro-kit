//! CHGCAR format reader (VASP charge density file).
//!
//! Returns `(Frame, ChargeGrid)` — the structural data and the volumetric charge density.
//! Density values are stored as-is (`ρ × V_cell`), not normalized, per VASP convention.

use std::path::Path;
use ferro_core::{ChargeGrid, Frame};
use anyhow::{ensure, Context, Result};
use super::vasp::parse_poscar_header;
use super::util::parse_fortran_float;

/// Read a VASP CHGCAR file, returning the structural frame and charge density grid.
pub fn read_chgcar(path: &Path) -> Result<(Frame, ChargeGrid)> {
    let path_ = path.display();
    let content = super::util::read_text(path)?;
    let (frame, grid) = parse_chgcar(&content).with_context(|| format!("parsing {path_}"))?;
    // `bader` reads this directly, past `read_as`'s check (review 2026-11-13 C1-12)
    super::util::check_finite([&frame], path)?;
    Ok((frame, grid))
}

fn parse_chgcar(content: &str) -> Result<(Frame, ChargeGrid)> {
    let mut lines = content.lines();
    // ── POSCAR-style header ────────────────────────────────────────────────
    let (_comment, frame, _fixed) = parse_poscar_header(&mut lines)?;
    let cell = frame.cell.clone().expect("parse_poscar_header always sets the cell");

    // ── Charge density grid ────────────────────────────────────────────────

    // Skip blank lines between atom coordinates and grid dimensions
    let grid_line = loop {
        let line = lines.next()
            .context("unexpected EOF before grid dimensions")?;
        let trimmed = line.trim();
        if !trimmed.is_empty() {
            break trimmed;
        }
    };

    let dims: Vec<usize> = grid_line.split_whitespace()
        .map(|s| s.parse().context("invalid grid dimension"))
        .collect::<Result<_>>()?;
    ensure!(dims.len() >= 3, "grid dimension line needs at least 3 integers");
    let shape = [dims[0], dims[1], dims[2]];
    // The grid line is not trusted for allocation: a product past usize is an error, and the
    // preallocation is bounded by what the text can hold, so a bad count reaches the too-short
    // error below instead of aborting (review of C1-17). Same guard in `cube.rs::parse_header`;
    // two formats, two headers, not merged.
    let nrho = shape.iter().try_fold(1usize, |n, &k| n.checked_mul(k)).with_context(|| {
        format!("grid {}×{}×{} overflows", shape[0], shape[1], shape[2])
    })?;

    // Only the first nrho values (x fastest) belong to this grid; the augmentation section
    // (with text) and the spin density block follow. A bad value among them is an error: it
    // used to be `unwrap_or(0.0)`, posing as "density 0 here"
    let mut rho: Vec<f64> = Vec::with_capacity(nrho.min(content.len() / 2));
    'grid: for (k, l) in lines.enumerate() {
        for tok in l.split_whitespace() {
            if rho.len() == nrho { break 'grid; }
            let v = parse_fortran_float(tok).with_context(|| format!(
                "invalid charge density value {tok:?} on line {} after the grid dimensions \
                 (value {} of {nrho})", k + 1, rho.len() + 1
            ))?;
            rho.push(v);
        }
    }
    ensure!(
        rho.len() == nrho,
        "charge density data too short: got {}, expected {}",
        rho.len(), nrho
    );

    let chg = ChargeGrid::new(rho, shape, &cell);
    Ok((frame, chg))
}


#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bad_density_value_is_an_error_but_trailing_sections_are_not() {
        // 网格内的坏值：以前静默变 0
        let bad = MINIMAL_CHGCAR.replace(" 5.0  6.0", " 5.0  6.O");
        let msg = format!("{:#}", parse_chgcar(&bad).unwrap_err());
        assert!(msg.contains("\"6.O\"") && msg.contains("value 6 of 8"), "应点名坏值与位置，实际：{msg}");
        // Fortran 三位指数省掉 E 的写法照常读
        let fortran = MINIMAL_CHGCAR.replace(" 5.0  6.0", " 0.5-100  6.0");
        let (_, chg) = parse_chgcar(&fortran).unwrap();
        assert!(chg.rho.iter().any(|&v| v > 0.0 && v < 1e-99), "0.5-100 应读成 5e-101");
        assert_eq!(parse_fortran_float("-0.25-101").unwrap(), -0.25e-101);
        assert!(parse_fortran_float("1.0E-3-2").is_err());
        // 网格之后的 augmentation 段是文字，不该报错
        let tail = format!("{MINIMAL_CHGCAR}augmentation occupancies   1  4\n 0.1 0.2 0.3 0.4\n");
        let (_, chg) = parse_chgcar(&tail).unwrap();
        assert_eq!(chg.shape, [2, 2, 2]);
    }

    /// A grid line's count is not trusted for allocation: a product past usize is an error,
    /// and a count the data does not back is the too-short error naming the file, not an
    /// abort (review of C1-17, the same guard as the cube reader's).
    #[test]
    fn a_grid_count_past_the_data_is_an_error() {
        // 1000³ fits a 32-bit usize, so the second case holds on every target
        for (n, want) in [("10000000", "overflows"), ("1000", "expected 1000000000")] {
            let text = MINIMAL_CHGCAR.replace("  2  2  2", &format!("  {n}  {n}  {n}"));
            let path = tmp("bad_count.CHGCAR", &text);
            let e = format!("{:#}", read_chgcar(&path).unwrap_err());
            assert!(e.contains(want) && e.contains("bad_count.CHGCAR"), "{n}: {e}");
        }
    }

    // Minimal CHGCAR: 2×2×2 grid, 1 atom (NaCl-like, single Na at origin)
    const MINIMAL_CHGCAR: &str = "\
NaCl minimal
  1.00000000
     5.64000000   0.00000000   0.00000000
     0.00000000   5.64000000   0.00000000
     0.00000000   0.00000000   5.64000000
  Na
  1
Direct
  0.000000  0.000000  0.000000

  2  2  2
 1.0  2.0  3.0  4.0  5.0  6.0  7.0  8.0
";

    // CHGCAR with VASP5 element line and selective dynamics
    const VASP5_CHGCAR: &str = "\
VASP5 test
  1.00000000
     4.00000000   0.00000000   0.00000000
     0.00000000   4.00000000   0.00000000
     0.00000000   0.00000000   4.00000000
  Fe  O
  1  1
Selective dynamics
Direct
  0.000000  0.000000  0.000000   T  T  T
  0.500000  0.500000  0.500000   T  T  T

  2  2  2
 10.0  20.0  30.0  40.0  50.0  60.0  70.0  80.0
";

    use crate::testutil::write_tmp as tmp;

    #[test]
    fn test_read_frame_atoms() {
        let (frame, _) = parse_chgcar(MINIMAL_CHGCAR).unwrap();
        assert_eq!(frame.n_atoms(), 1);
        assert_eq!(frame.atom(0).element, "Na");
    }

    #[test]
    fn test_read_cell() {
        let (frame, _) = parse_chgcar(MINIMAL_CHGCAR).unwrap();
        let cell = frame.cell.as_ref().unwrap();
        let [a, b, c] = cell.lengths();
        assert!((a - 5.64).abs() < 1e-6);
        assert!((b - 5.64).abs() < 1e-6);
        assert!((c - 5.64).abs() < 1e-6);
    }

    #[test]
    fn test_read_grid_shape() {
        let (_, chg) = parse_chgcar(MINIMAL_CHGCAR).unwrap();
        assert_eq!(chg.shape, [2, 2, 2]);
        assert_eq!(chg.nrho, 8);
    }

    #[test]
    fn test_read_density_values() {
        let (_, chg) = parse_chgcar(MINIMAL_CHGCAR).unwrap();
        // x fastest: rho[0]=1, rho[1]=2, rho[2]=3, rho[3]=4, ...
        assert!((chg.rho[0] - 1.0).abs() < 1e-10);
        assert!((chg.rho[1] - 2.0).abs() < 1e-10);
        assert!((chg.rho[4] - 5.0).abs() < 1e-10);
        assert!((chg.rho[7] - 8.0).abs() < 1e-10);
    }

    #[test]
    fn test_read_vasp5_elements() {
        let (frame, _) = parse_chgcar(VASP5_CHGCAR).unwrap();
        assert_eq!(frame.n_atoms(), 2);
        assert_eq!(frame.atom(0).element, "Fe");
        assert_eq!(frame.atom(1).element, "O");
    }

    #[test]
    fn test_element_line_and_coordinate_mode() {
        // 6.4.2 的 `标签/哈希`；`Fractional` 按 VASP 规则是 Direct（以前只认 d 开头）
        let text = VASP5_CHGCAR
            .replace("  Fe  O\n", "  Fe_pv/6a2f546d  O/\n")
            .replace("Direct\n", "Fractional\n");
        let (frame, _) = parse_chgcar(&text).unwrap();
        assert_eq!(frame.atom(0).element, "Fe");
        assert_eq!(frame.atom(1).element, "O");
        assert!((frame.atom(1).position.x - 2.0).abs() < 1e-6, "Fractional 应按 Direct 读");
    }

    #[test]
    fn test_read_vasp5_positions() {
        let (frame, chg) = parse_chgcar(VASP5_CHGCAR).unwrap();
        // Fe at origin
        let p0 = frame.atom(0).position;
        assert!(p0.norm() < 1e-6);
        // O at (0.5, 0.5, 0.5) → (2.0, 2.0, 2.0) Å
        let p1 = frame.atom(1).position;
        assert!((p1.x - 2.0).abs() < 1e-6);
        assert!((p1.y - 2.0).abs() < 1e-6);
        assert!((p1.z - 2.0).abs() < 1e-6);
        // Grid
        assert_eq!(chg.shape, [2, 2, 2]);
    }

    #[test]
    fn test_read_from_file() {
        let path = tmp("test_chgcar.CHGCAR", MINIMAL_CHGCAR);
        let (frame, chg) = read_chgcar(&path).unwrap();
        assert_eq!(frame.n_atoms(), 1);
        assert_eq!(chg.shape, [2, 2, 2]);
    }
}
