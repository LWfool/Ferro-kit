//! Supercell construction.

use nalgebra::Matrix3;

use ferro_core::Cell;
use ferro_core::{ChemError, Result};
use ferro_core::Frame;

/// Largest supercell built, in atoms: past it a typo in `min_length` or the multiples
/// used to overflow `usize` or abort on the allocation instead of reporting.
pub const MAX_SUPERCELL_ATOMS: usize = 100_000_000;

fn too_many(what: &str) -> ChemError {
    ChemError(format!("{what} would exceed {MAX_SUPERCELL_ATOMS} atoms"))
}

// ── 自动搜索 ──────────────────────────────────────────────────────────────────

/// Find the smallest `[nx, ny, nz]` satisfying the given box-size and
/// atom-count constraints.
///
/// - `min_length`: minimum required **interplanar spacing** of the supercell along each
///   axis (Å) — the perpendicular thickness, which is what bounds a minimum-image cutoff
///   (`rcut ≤ min_length / 2`). For a non-orthogonal cell it is smaller than the vector
///   length. Pass `0.0` to skip the length constraint.
/// - `min_atoms`: minimum required total atom count.
///   Pass `0` to skip the atom-count constraint.
///
/// When both constraints are `0` / `0.0`, returns `[1, 1, 1]`.
///
/// # Algorithm
/// 1. Set `ni = ceil(min_length / di)` for each axis, `di` the interplanar spacing.
/// 2. Iteratively increment the thinnest axis until
///    `nx * ny * nz * n_atoms >= min_atoms` (atom-count constraint).
///    Incrementing the thinnest axis keeps the box as isotropic as possible.
///
/// # Errors
/// - If the cell is singular or not finite (`Cell::check`).
/// - If `min_length` is negative, NaN or infinite.
/// - If `min_atoms > 0` and the cell has no atoms.
/// - If the result would hold more than 1e8 atoms.
pub fn find_supercell_dims(
    cell: &Cell,
    n_atoms: usize,
    min_length: f64,
    min_atoms: usize,
) -> Result<[usize; 3]> {
    // NaN would fall through to "no constraint", infinity to a usize::MAX multiple, and a
    // negative length to "no constraint" as well.
    if !(min_length.is_finite() && min_length >= 0.0) {
        return Err(ChemError(format!("min_length must be a finite number >= 0, got {min_length}")));
    }
    if min_atoms > MAX_SUPERCELL_ATOMS {
        return Err(too_many(&format!("min_atoms {min_atoms}")));
    }
    // No number of copies of an empty cell reaches min_atoms: the search would return a
    // box of 0 atoms as if it met the constraint (review 2026-12-10 F1-G2)
    if n_atoms == 0 && min_atoms > 0 {
        return Err(ChemError(format!("min_atoms {min_atoms} cannot be met: the cell has no atoms")));
    }
    // Interplanar spacings, not vector lengths: a minimum-image cutoff needs the
    // perpendicular thickness, and in a triclinic cell d < |a|, so lengths would give
    // too small a supercell. Repeating n times makes the spacing exactly n·d
    let spacings = cell.interplanar_spacings()?;
    // An empty cell counts as one atom in every cap below, so the multiples stay bounded
    // (and the f64 -> usize cast cannot saturate) even with no atoms to count
    let per_cell = n_atoms.max(1);
    // Names the supercell that broke the cap, not the constraint that led to it: the input
    // alone can be over it, or the last slab of the min_atoms search can carry it over
    let oversized = |d: [f64; 3]| ChemError(format!(
        "a {:.0}x{:.0}x{:.0} supercell of {n_atoms} atoms would hold {:.0} atoms, over {MAX_SUPERCELL_ATOMS}",
        d[0], d[1], d[2], d[0] * d[1] * d[2] * per_cell as f64));

    // Step 1: the smallest multiple per axis that meets min_length, bounded in f64
    // before the cast to usize can saturate
    // A ratio within 1e-9 (relative) of a whole number is that number, or 5.65 * 3 / 5.65
    // = 3.0000000000000004 takes 4 cells (review 2026-11-10 M10). The same rule as
    // ferro-analysis md/util.rs `bins`, written here because this crate cannot depend on it
    let ceil_dim = |d: f64| {
        let r = min_length / d;
        (r - r * 1e-9).ceil().max(1.0)
    };
    let nf = [ceil_dim(spacings[0]), ceil_dim(spacings[1]), ceil_dim(spacings[2])];
    if nf[0] * nf[1] * nf[2] * per_cell as f64 > MAX_SUPERCELL_ATOMS as f64 {
        return Err(oversized(nf));
    }
    let mut n = nf.map(|v| v as usize);

    // Step 2: grow the thinnest axis until there are enough atoms
    while n[0] * n[1] * n[2] * per_cell < min_atoms {
        // The thinnest axis
        let thinnest = (0..3)
            .min_by(|&i, &j| (n[i] as f64 * spacings[i]).total_cmp(&(n[j] as f64 * spacings[j])))
            .expect("three axes");
        n[thinnest] += 1;
    }
    // The last step adds a whole slab, which can carry the count past min_atoms
    if n[0] * n[1] * n[2] * per_cell > MAX_SUPERCELL_ATOMS {
        return Err(oversized(n.map(|v| v as f64)));
    }

    Ok(n)
}

// ── 扩胞 ──────────────────────────────────────────────────────────────────────

/// Build a supercell by replicating `frame` by `(nx, ny, nz)` along the
/// three lattice vectors.
///
/// # Errors
/// - If the frame has no cell (`cell` is `None`), or one refused by
///   `Cell::check` (singular or not finite).
/// - If any of `nx`, `ny`, `nz` is zero.
/// - If the supercell would hold more than 1e8 atoms.
///
/// # Notes
/// - Per-atom scalar fields (`label`, `mass`, `magmom`, `charge`) are
///   copied verbatim to every replica.
/// - `energy`, `forces`, `stress`, `velocities`, `temperature` and `step` are
///   **not** copied: they belong to a specific calculation result, not to the
///   structure.
/// - `pbc` and the box origin are kept; replicas extend along +a / +b / +c.
pub fn make_supercell(frame: &Frame, nx: usize, ny: usize, nz: usize) -> Result<Frame> {
    // ── Input checks ─────────────────────────────────────────────────────────
    if nx == 0 || ny == 0 || nz == 0 {
        return Err(ChemError(
            format!("supercell dimensions must be ≥ 1, got ({nx}, {ny}, {nz})"),
        ));
    }
    // An empty frame counts as one atom, as in find_supercell_dims: with 0 the product is 0
    // and any multiple passes the cap, then loops over every replica (review 2026-12-10 F1-G2)
    let total = nx.checked_mul(ny).and_then(|v| v.checked_mul(nz))
        .and_then(|v| v.checked_mul(frame.n_atoms().max(1)));
    if total.is_none_or(|t| t > MAX_SUPERCELL_ATOMS) {
        return Err(too_many(&format!("a {nx}x{ny}x{nz} supercell")));
    }
    let cell = frame.cell.as_ref().ok_or_else(|| {
        // No library name in the text: the CLI and ferro-py both show it (review 2026-11-13 C5-15)
        ChemError(format!("a supercell needs a cell, and {}", crate::NO_CELL))
    })?;
    cell.check("the cell")?;
    // Copies along an axis the frame is not periodic in would be stacked through its vacuum:
    // a slab made into several slabs (review 2026-10-30 A4-L11)
    for ((axis, n), periodic) in ["a", "b", "c"].iter().zip([nx, ny, nz]).zip(frame.pbc) {
        if n > 1 && !periodic {
            // pbc written as PeriodicCell::new writes it
            let pbc = frame.pbc.map(|p| if p { "T" } else { "F" }).join(" ");
            return Err(ChemError(format!(
                "cannot replicate {n} times along {axis}: the frame is not periodic along it \
                 (pbc = \"{pbc}\"); give 1 replica for that axis")));
        }
    }

    // ── 新格子矩阵（各行独立缩放）────────────────────────────────────────────
    let m = &cell.matrix;
    let new_matrix =
        Matrix3::from_rows(&[m.row(0) * nx as f64, m.row(1) * ny as f64, m.row(2) * nz as f64]);
    // 副本沿 +a/+b/+c 展开，盒子原点不动（审查 A-12：from_matrix 会把 LAMMPS 的 lo 清零）
    let new_cell = Cell { matrix: new_matrix, origin: cell.origin };

    // ── 晶格行向量（用于 Cartesian 偏移计算）──────────────────────────────────
    let a_vec = m.row(0).transpose();
    let b_vec = m.row(1).transpose();
    let c_vec = m.row(2).transpose();

    // ── 扩展原子列表 ──────────────────────────────────────────────────────────
    let n_orig = frame.n_atoms();
    let n_replicas = nx * ny * nz;
    let mut new_atoms = Vec::with_capacity(n_orig * n_replicas);

    for iz in 0..nz {
        for iy in 0..ny {
            for ix in 0..nx {
                let offset = ix as f64 * a_vec + iy as f64 * b_vec + iz as f64 * c_vec;
                for atom in frame.atoms() {
                    let mut new_atom = atom.to_atom();
                    new_atom.position += offset;
                    new_atoms.push(new_atom);
                }
            }
        }
    }

    // ── 组装新帧 ──────────────────────────────────────────────────────────────
    let mut out = Frame::with_cell(new_cell, frame.pbc);
    out.set_atoms(new_atoms);
    Ok(out)
}

// ── 测试 ──────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use nalgebra::Vector3;
    use ferro_core::Atom;

    /// 构造一个正交晶胞，含两个原子（分数坐标 0,0,0 和 0.5,0.5,0.5）
    fn bcc_frame(a: f64) -> Frame {
        let cell = Cell::from_lengths_angles(a, a, a, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("Fe", Vector3::new(0.0, 0.0, 0.0)));
        frame.add_atom(Atom::new("Fe", Vector3::new(a * 0.5, a * 0.5, a * 0.5)));
        frame
    }

    /// Review 2026-10-30 A4-L11: a slab replicates in plane, not across its vacuum
    #[test]
    fn a_non_periodic_axis_takes_no_copies() {
        let mut slab = bcc_frame(2.87);
        slab.pbc = [true, true, false];
        assert_eq!(make_supercell(&slab, 2, 2, 1).unwrap().n_atoms(), 8);
        let err = make_supercell(&slab, 1, 1, 2).unwrap_err().to_string();
        assert!(err.contains("along c") && err.contains("not periodic"), "{err}");
        assert!(err.contains("pbc = \"T T F\""), "{err}");
    }

    /// `--min-length` a whole number of cells: 5.65 * 3 / 5.65 is 3.0000000000000004, which
    /// rounded up to 4 (review 2026-11-10 M10). A ratio within 1e-9 of a whole number is it
    #[test]
    fn a_min_length_of_whole_cells_takes_that_many() {
        let cell = bcc_frame(5.65).cell.unwrap();
        assert_eq!(find_supercell_dims(&cell, 2, 5.65 * 3.0, 0).unwrap(), [3, 3, 3]);
        assert_eq!(find_supercell_dims(&cell, 2, 5.65 * 3.0 + 1e-6, 0).unwrap(), [4, 4, 4]);
    }

    #[test]
    fn a_negative_min_length_is_rejected() {
        let cell = bcc_frame(2.87).cell.unwrap();
        assert!(find_supercell_dims(&cell, 2, -1.0, 0).is_err());
    }

    /// Requests past MAX_SUPERCELL_ATOMS (1e8) are an error, not an overflow or a huge allocation.
    #[test]
    fn an_oversized_supercell_is_rejected() {
        let frame = bcc_frame(2.87);
        let cell = frame.cell.clone().unwrap();
        assert!(find_supercell_dims(&cell, 2, 1e9, 0).is_err());
        assert!(find_supercell_dims(&cell, 2, 0.0, usize::MAX).is_err());
        assert!(make_supercell(&frame, 1 << 22, 1 << 22, 1 << 22).is_err());
        assert!(make_supercell(&frame, 1000, 1000, 1000).is_err());
    }

    /// Review 2026-12-10 F1-G2: a frame with no atoms neither slips past the cap (its
    /// product is 0) nor meets min_atoms by growing the box
    #[test]
    fn a_frame_without_atoms_is_held_to_the_cap_and_cannot_meet_min_atoms() {
        let cell = bcc_frame(2.87).cell.unwrap();
        let empty = Frame::with_cell(cell.clone(), [true; 3]);
        assert!(make_supercell(&empty, 1000, 1000, 1000).is_err());
        assert_eq!(make_supercell(&empty, 2, 2, 2).unwrap().n_atoms(), 0);
        let err = find_supercell_dims(&cell, 0, 0.0, 10).unwrap_err().to_string();
        assert!(err.contains("no atoms"), "{err}");
        assert_eq!(find_supercell_dims(&cell, 0, 0.0, 0).unwrap(), [1, 1, 1]);
    }

    /// The error names the supercell that is too big, not min_length / min_atoms that
    /// were within bounds (review fb7d8c3-4).
    #[test]
    fn an_oversized_supercell_error_names_the_supercell() {
        let cell = bcc_frame(2.87).cell.unwrap();
        // The input alone is over the cap; min_length 0 played no part
        let err = find_supercell_dims(&cell, 150_000_000, 0.0, 0).unwrap_err().to_string();
        assert!(err.contains("1x1x1 supercell of 150000000 atoms") && !err.contains("min_length"), "{err}");
        // min_atoms is within the cap, the last slab carries the count over it
        let err = find_supercell_dims(&cell, 60_000_000, 0.0, 100_000_000).unwrap_err().to_string();
        assert!(err.contains("2x1x1 supercell of 60000000 atoms would hold 120000000"), "{err}");
    }

    #[test]
    fn test_identity_supercell() {
        let frame = bcc_frame(2.87);
        let sc = make_supercell(&frame, 1, 1, 1).unwrap();
        assert_eq!(sc.n_atoms(), frame.n_atoms());
        let [la, lb, lc] = sc.cell.as_ref().unwrap().lengths();
        assert!((la - 2.87).abs() < 1e-10);
        assert!((lb - 2.87).abs() < 1e-10);
        assert!((lc - 2.87).abs() < 1e-10);
    }

    // 审查 A-12：LAMMPS 读进来的 lo 不能被超胞清零
    #[test]
    fn test_box_origin_preserved() {
        let mut frame = bcc_frame(2.87);
        let o = Vector3::new(1.5, -2.0, 3.0);
        frame.cell.as_mut().unwrap().origin = o;
        let sc = make_supercell(&frame, 2, 1, 3).unwrap();
        assert_eq!(sc.cell.as_ref().unwrap().origin, o, "超胞应保留盒子原点");
    }

    #[test]
    fn test_2x2x2_atom_count_and_cell() {
        let a = 2.87;
        let frame = bcc_frame(a);
        let sc = make_supercell(&frame, 2, 2, 2).unwrap();

        // 原子数：2 * 2*2*2 = 16
        assert_eq!(sc.n_atoms(), 16);

        // 格子边长：各方向乘以倍数
        let [la, lb, lc] = sc.cell.as_ref().unwrap().lengths();
        assert!((la - 2.0 * a).abs() < 1e-10);
        assert!((lb - 2.0 * a).abs() < 1e-10);
        assert!((lc - 2.0 * a).abs() < 1e-10);
    }

    #[test]
    fn test_2x3x1_mixed() {
        let a = 3.0;
        let frame = bcc_frame(a);
        let sc = make_supercell(&frame, 2, 3, 1).unwrap();
        assert_eq!(sc.n_atoms(), 2 * 2 * 3);
        let [la, lb, lc] = sc.cell.as_ref().unwrap().lengths();
        assert!((la - 2.0 * a).abs() < 1e-10);
        assert!((lb - 3.0 * a).abs() < 1e-10);
        assert!((lc - a).abs() < 1e-10);
    }

    #[test]
    fn test_atom_positions_correct() {
        // 单原子正交晶胞，边长 4 Å，原子在原点
        let cell = Cell::from_lengths_angles(4.0, 4.0, 4.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("O", Vector3::new(0.0, 0.0, 0.0)));

        let sc = make_supercell(&frame, 2, 2, 1).unwrap();
        // 4 个副本的原子坐标应为 (0,0,0), (4,0,0), (0,4,0), (4,4,0)
        let mut xs: Vec<f64> = sc.atoms().map(|a| a.position.x).collect();
        let mut ys: Vec<f64> = sc.atoms().map(|a| a.position.y).collect();
        xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
        ys.sort_by(|a, b| a.partial_cmp(b).unwrap());
        assert!((xs[0] - 0.0).abs() < 1e-10);
        assert!((xs[1] - 0.0).abs() < 1e-10);
        assert!((xs[2] - 4.0).abs() < 1e-10);
        assert!((xs[3] - 4.0).abs() < 1e-10);
        assert!((ys[0] - 0.0).abs() < 1e-10);
        assert!((ys[1] - 0.0).abs() < 1e-10);
        assert!((ys[2] - 4.0).abs() < 1e-10);
        assert!((ys[3] - 4.0).abs() < 1e-10);
    }

    #[test]
    fn test_every_replica_keeps_the_atom_charges() {
        let cell = Cell::from_lengths_angles(4.0, 4.0, 4.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("O", Vector3::new(0.0, 0.0, 0.0)));
        frame.set_charge(0, Some(-0.8));
        let sc = make_supercell(&frame, 3, 1, 1).unwrap();
        assert!(sc.atoms().all(|a| a.charge == Some(-0.8)));
    }

    #[test]
    fn test_error_no_cell() {
        let mut frame = Frame::new();
        frame.add_atom(Atom::new("Fe", Vector3::zeros()));
        assert!(make_supercell(&frame, 2, 2, 2).is_err());
    }

    #[test]
    fn test_error_zero_dim() {
        let frame = bcc_frame(2.87);
        assert!(make_supercell(&frame, 0, 1, 1).is_err());
    }

    #[test]
    fn test_min_length_uses_interplanar_spacing() {
        // γ = 60° 的六方型胞：|a| = |b| = 5，但 a、b 方向的面间距只有 5·sin60° ≈ 4.33。
        // 要求 14 Å：按长度给 3（3·5 = 15），实际厚度 3·4.33 = 12.99 不够；按面间距给 4
        let cell = Cell::from_lengths_angles(5.0, 5.0, 20.0, 90.0, 90.0, 60.0).unwrap();
        let dims = find_supercell_dims(&cell, 1, 14.0, 0).unwrap();
        assert_eq!(dims, [4, 4, 1], "最小镜像要的是垂直厚度");
        let d = cell.interplanar_spacings().unwrap();
        for i in 0..3 {
            assert!(dims[i] as f64 * d[i] >= 14.0, "轴 {i} 的超胞厚度不足");
        }
    }

    #[test]
    fn test_find_dims_min_length_only() {
        // a=b=c=5 Å，min_length=12 Å → 需要 ceil(12/5)=3 → [3,3,3]
        let cell = Cell::from_lengths_angles(5.0, 5.0, 5.0, 90.0, 90.0, 90.0).unwrap();
        let dims = find_supercell_dims(&cell, 1, 12.0, 0).unwrap();
        assert_eq!(dims, [3, 3, 3]);
    }

    #[test]
    fn test_find_dims_min_atoms_only() {
        // a=5,b=6,c=7；2 atoms；min_atoms=20 → 1x1x1 给 2，不够
        // 递增最短轴（5 Å，即 x）：2x1x1=4, 3x1x1=6, 4x1x1=8, 5x1x1=10
        // 然后 y 也只有 6<10，比较后继续增 x：6x1x1=12, ...
        // 实际上：min_length=0 时先 [1,1,1]，然后每次增最短的超晶胞轴
        // 最短 super_length: 1*5=5 < 1*6=6 < 1*7=7 → 增 x
        // [2,1,1]: 2*5=10>6>7 → 最短 y=6 → 增 y
        // [2,2,1]: 10,12,7 → 最短 z → 增 z
        // [2,2,2]: 10,12,14 → 2*2*2*2=16 < 20 → 最短 x=10 → 增 x
        // [3,2,2]: 15,12,14 → 最短 y=12 → 增 y
        // [3,3,2]: 15,18,14 → 最短 z → 增 z
        // [3,3,3]: 15,18,21 → 3*3*3*2=54 ≥ 20 ✓
        let cell = Cell::from_lengths_angles(5.0, 6.0, 7.0, 90.0, 90.0, 90.0).unwrap();
        let dims = find_supercell_dims(&cell, 2, 0.0, 20).unwrap();
        assert!(dims[0] * dims[1] * dims[2] * 2 >= 20);
        // 同时验证各轴 super_length 尽量平衡（最大/最小比 < 2）
        let cell_lengths = cell.lengths();
        let super_lengths: Vec<f64> = dims.iter().zip(cell_lengths.iter()).map(|(&n, &l)| n as f64 * l).collect();
        let max_l = super_lengths.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let min_l = super_lengths.iter().cloned().fold(f64::INFINITY, f64::min);
        assert!(max_l / min_l < 2.5, "box too anisotropic: {:?}", super_lengths);
    }

    #[test]
    fn test_find_dims_both_constraints() {
        // a=b=c=3 Å，4 atoms，min_length=8, min_atoms=50
        // 长度约束：ceil(8/3)=3 → [3,3,3] → 3*3*3*4=108 ≥ 50 ✓
        let cell = Cell::from_lengths_angles(3.0, 3.0, 3.0, 90.0, 90.0, 90.0).unwrap();
        let dims = find_supercell_dims(&cell, 4, 8.0, 50).unwrap();
        assert!(dims[0] >= 3 && dims[1] >= 3 && dims[2] >= 3);
        assert!(dims[0] * dims[1] * dims[2] * 4 >= 50);
    }

    #[test]
    fn test_find_dims_no_constraint() {
        let cell = Cell::from_lengths_angles(5.0, 5.0, 5.0, 90.0, 90.0, 90.0).unwrap();
        assert_eq!(find_supercell_dims(&cell, 4, 0.0, 0).unwrap(), [1, 1, 1]);
    }

    #[test]
    fn a_min_length_that_is_not_finite_is_an_error() {
        let cell = Cell::from_lengths_angles(5.0, 5.0, 5.0, 90.0, 90.0, 90.0).unwrap();
        for bad in [f64::NAN, f64::INFINITY] {
            assert!(find_supercell_dims(&cell, 4, bad, 0).is_err(), "{bad}");
        }
    }

    // Review A-1: a NaN cell gave [1, 1, 1] or [50, 1, 1] instead of an error
    #[test]
    fn a_cell_that_is_not_finite_or_singular_is_an_error() {
        let ok = Cell::from_lengths_angles(5.0, 5.0, 5.0, 90.0, 90.0, 90.0).unwrap();
        let mut nan = ok.clone();
        nan.matrix[(0, 1)] = f64::NAN;
        let mut flat = ok.clone();
        flat.matrix[(2, 2)] = 0.0;
        for cell in [nan, flat] {
            assert!(find_supercell_dims(&cell, 4, 12.0, 0).is_err());
            assert!(find_supercell_dims(&cell, 4, 0.0, 50).is_err());
            let mut frame = Frame::with_cell(cell, [true; 3]);
            frame.add_atom(Atom::new("Fe", Vector3::zeros()));
            let e = make_supercell(&frame, 2, 1, 1).unwrap_err().to_string();
            assert!(e.starts_with("the cell is"), "{e}");
        }
    }
}
