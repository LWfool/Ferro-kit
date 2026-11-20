//! Gaussian cube format reader.
//!
//! Specification: <https://paulbourke.net/dataformats/cube/>
//!
//! File structure:
//!   line 1   comment
//!   line 2   comment
//!   line 3   n_atoms  ox  oy  oz        (origin, Bohr)
//!   line 4-6 n_i  vx  vy  vz            (voxel count + step vector, Bohr)
//!   atom rows  Z  charge  x  y  z       (Bohr)
//!   volumetric data (i1 outer/slowest, i3 inner/fastest)
//!
//! Two public entry points:
//!   - `read_cube`       → `CubeData`         (visualisation / density maps)
//!   - `read_cube_as_chg` → `(Frame, ChargeGrid)` (Bader charge analysis)

use std::path::Path;
use nalgebra::{Matrix3, Vector3};
use anyhow::{bail, Context, Result};
use ferro_core::{Atom, Cell, ChargeGrid, CubeData, Frame};
use ferro_core::units::BOHR_TO_ANG;
use ferro_core::data::elements::by_number;
use super::util::{floats, parse_fortran_float};

// ─── 内部中间结构 ─────────────────────────────────────────────────────────────

struct ParsedCube {
    /// 原点（Bohr，绝对 Cartesian）
    origin_bohr: Vector3<f64>,
    /// 网格尺寸 [N1, N2, N3]
    shape: [usize; 3],
    /// 体素步向量（Bohr），step_bohr[i] = v_i
    step_bohr: [[f64; 3]; 3],
    /// 原子列表（位置已转换为 Å）
    frame: Frame,
    /// 原始密度值，cube 存储顺序：i1 最慢，i3 最快（i3-fastest）
    /// flat index = i1*(N2*N3) + i2*N3 + i3
    raw: Vec<f64>,
}

fn parse_header(content: &str) -> Result<ParsedCube> {
    let mut lines = content.lines();
    // 已读行数，给体数据的报错算行号（MO 列表行数不定，不能按 6 + n_atoms 推）
    let mut used = 0usize;
    let mut next = |what: &str| -> Result<&str> {
        used += 1;
        lines.next().with_context(|| format!("unexpected EOF before {what}"))
    };

    // 两行注释
    next("comment 1")?;
    next("comment 2")?;

    // 第 3 行：n_atoms  ox  oy  oz（Bohr）
    let f3 = floats(next("atom count line")?, 4)?;
    // n_atoms < 0 是 Gaussian 轨道 cube 的写法：原子行之后多一段 MO 列表
    let has_mo_list = f3[0] < 0.0;
    let n_atoms = f3[0].abs() as usize;
    // 第 5 个数（可省，默认 1）是每个格点的值数；多值 cube 交错存放，单张网格装不下
    if let Some(&nval) = f3.get(4) {
        if nval != 1.0 {
            bail!("{nval} values per grid point (5th field of line 3); only single-valued cubes are supported");
        }
    }
    // 原点（Bohr）
    let origin_bohr = Vector3::new(f3[1], f3[2], f3[3]);

    // 第 4-6 行：N_i  v_ix  v_iy  v_iz（Bohr）
    let mut shape = [0usize; 3];
    let mut step_bohr = [[0.0f64; 3]; 3];
    let mut step_ang  = [[0.0f64; 3]; 3];

    for i in 0..3 {
        let fs = floats(next(&format!("grid line {i}"))?, 4)?;
        // 规范里 N_i < 0 表示该轴步长以 Å 计；原点与原子坐标此时用什么单位规范没说，
        // 各程序不一致，按任一种读都是猜。以前 `as usize` 把负数饱和成 0，读出空网格、
        // bader 报 0 e 且退出码 0
        if fs[0] < 1.0 || fs[0].fract() != 0.0 {
            bail!(
                "grid line {i}: voxel count {} is not a positive integer (a negative count marks \
                 Å units, whose origin/atom units the format leaves open; write the cube in Bohr)",
                fs[0]
            );
        }
        shape[i] = fs[0] as usize;
        step_bohr[i] = [fs[1], fs[2], fs[3]];
        step_ang[i]  = [fs[1] * BOHR_TO_ANG, fs[2] * BOHR_TO_ANG, fs[3] * BOHR_TO_ANG];
    }

    // 原子行：Z  charge  x  y  z（Bohr）
    // 单元格用 Å 的步向量构建
    let cell_mat = Matrix3::from_fn(|i, j| shape[i] as f64 * step_ang[i][j]);
    let cell = Cell::from_matrix(cell_mat);
    let pbc = [
        cell_mat.row(0).norm() > 1e-10,
        cell_mat.row(1).norm() > 1e-10,
        cell_mat.row(2).norm() > 1e-10,
    ];
    let mut frame = Frame::with_cell(cell, pbc);

    // 原子位置：绝对 Bohr → Å，保持绝对坐标（与 writer、CubeData 的约定一致）；
    // 只有 Bader 那条路径需要相对网格原点，在 parse_cube_as_chg 里自己减
    for idx in 0..n_atoms {
        let line_no = format!("atom line {} of {n_atoms}", idx + 1);
        let fs = floats(next(&line_no)?, 5)?;
        let pos = Vector3::new(fs[2], fs[3], fs[4]) * BOHR_TO_ANG;
        // An atomic number outside the element table is an error, not an `X{z}` placeholder;
        // the range test comes first so `as u8` cannot truncate (review 2026-10-30 A1-M2)
        let element = (fs[0].fract() == 0.0 && (1.0..=255.0).contains(&fs[0]))
            .then(|| by_number(fs[0] as u8))
            .flatten();
        let Some(element) = element else {
            bail!("{line_no}: atomic number {} is not an element ferro knows", fs[0]);
        };
        frame.add_atom(Atom::new(element.symbol, pos));
    }

    // MO 列表：首个数是轨道数 NMO，后跟 NMO 个轨道号，可能折行（同 ASE 的读法）
    if has_mo_list {
        let mut fields: Vec<&str> = next("MO list line")?.split_whitespace().collect();
        let nmo: usize = fields.first().and_then(|t| t.parse().ok())
            .context("MO list line (after the atoms of a cube with negative atom count) has no orbital count")?;
        while fields.len() < 1 + nmo {
            fields.extend(next("MO list continuation")?.split_whitespace());
        }
        if nmo != 1 {
            bail!("cube holds {nmo} orbitals interleaved; only single-orbital cubes are supported");
        }
    }

    // Read every remaining density value. The header's count is not trusted: a product past
    // usize is an error, and the preallocation is bounded by what the text can hold (a value
    // takes at least a digit and a separator), so a bad header reaches the value-count error
    // below instead of aborting on allocation (review 2026-11-13 C1-17). Same guard in
    // `chgcar.rs::parse_chgcar`; two formats, two headers, not merged.
    let nrho = shape.iter().try_fold(1usize, |n, &k| n.checked_mul(k)).with_context(|| {
        format!("voxel count {}×{}×{} overflows", shape[0], shape[1], shape[2])
    })?;
    // A bad value is an error, not a 0 posing as "density 0 here". Volume data start at line
    // 7 + n_atoms
    let first = used + 1;
    let mut raw: Vec<f64> = Vec::with_capacity(nrho.min(content.len() / 2));
    for (k, l) in lines.enumerate() {
        for tok in l.split_whitespace() {
            // Fortran drops the `E` of a three-digit exponent (`0.12345-100`), as in CHGCAR
            let v = parse_fortran_float(tok).with_context(|| {
                format!("line {}: invalid volumetric value {tok:?}", first + k)
            })?;
            raw.push(v);
        }
    }
    // 多了也报错：多出来的数说明头部（MO 列表、多值格点）没读对，截掉会让整张网格错位
    if raw.len() != nrho {
        bail!("volumetric data has {} values, expected {} ({}×{}×{})",
              raw.len(), nrho, shape[0], shape[1], shape[2]);
    }

    Ok(ParsedCube { origin_bohr, shape, step_bohr, frame, raw })
}

// ─── 公共入口：CubeData（可视化 / 密度图）────────────────────────────────────

/// Read a Gaussian cube file into `CubeData` (for visualisation and density maps).
///
/// No caller today: cube files are read through [`read_cube_as_chg`]. Kept to be merged
/// with it into one cube reader (user, 2026-10-18), not deleted.
#[allow(dead_code)]
pub fn read_cube(path: &Path) -> Result<CubeData> {
    let path_ = path.display();
    let content = super::util::read_text(path)?;
    parse_cube(&content).with_context(|| format!("parsing {path_}"))
}

#[allow(dead_code)]
fn parse_cube(content: &str) -> Result<CubeData> {
    let pc = parse_header(content)?;
    let spacing = Matrix3::from_row_slice(pc.step_bohr.as_flattened()) * BOHR_TO_ANG;
    // CubeData 保留 cube 原始数据顺序（i3 最快）和原始数值（不缩放）
    Ok(CubeData {
        frame: pc.frame,
        data: pc.raw,
        shape: pc.shape,
        origin: pc.origin_bohr * BOHR_TO_ANG,
        spacing,
    })
}

// ─── 公共入口：(Frame, ChargeGrid)（Bader 电荷分析）──────────────────────────

/// Read a Gaussian cube file into `(Frame, ChargeGrid)` for Bader charge analysis.
///
/// Handles:
/// - Unit conversion: positions Bohr → Å; density e/Bohr³ → ChargeGrid convention.
/// - Index transposition: cube (i1 slowest, i3 fastest) → ChargeGrid (n1 fastest, n3 slowest).
/// - Non-zero origin: atom positions are shifted to be relative to the grid origin.
///
/// Density convention: the cube file must store physical charge density in e/Bohr³,
/// which is the standard used by Quantum ESPRESSO `pp.x` and Gaussian.
/// ChargeGrid internally stores `rho_stored = ρ_phys × V_cell`, so the conversion is:
/// `rho_stored = cube_value × V_cell_Bohr` (unit-independent invariant).
pub fn read_cube_as_chg(path: &Path) -> Result<(Frame, ChargeGrid)> {
    let path_ = path.display();
    let content = super::util::read_text(path)?;
    let (frame, grid) = parse_cube_as_chg(&content).with_context(|| format!("parsing {path_}"))?;
    // `bader` / `map chg-sdf` read this directly, past `read_as`'s check (review 2026-11-13 C1-12)
    super::util::check_finite([&frame], path)?;
    Ok((frame, grid))
}

fn parse_cube_as_chg(content: &str) -> Result<(Frame, ChargeGrid)> {
    let pc = parse_header(content)?;
    let [n1, n2, n3] = pc.shape;
    // parse_header checked n1·n2·n3 against the values read; not multiplied again
    let nrho = pc.raw.len();

    // 步向量矩阵（Bohr）：行 i = v_i
    let vm = Matrix3::from_row_slice(pc.step_bohr.as_flattened());
    // V_cell_Bohr = N1*N2*N3 × |det(v1, v2, v3)|
    let v_voxel_bohr = vm.determinant().abs();
    let v_cell_bohr = nrho as f64 * v_voxel_bohr;

    // The Å cell ChargeGrid needs: parse_header has built it once already (review 2026-10-30 A1-L13)
    let cell = pc.frame.cell.clone().expect("parse_header gives the frame a cell");

    // 索引转置 + 密度缩放
    //
    // cube 存储顺序：flat = i1*(N2*N3) + i2*N3 + i3  （i3 最快）
    // ChargeGrid 顺序：flat = n1 + N1*n2 + N1*N2*n3  （n1 最快，n3 最慢）
    //
    // 映射：cube i1 → ChargeGrid n1（同为第一轴方向）
    //       cube i2 → ChargeGrid n2
    //       cube i3 → ChargeGrid n3
    //
    // 缩放：rho_stored = ρ_cube × V_cell_Bohr
    let mut rho = vec![0.0_f64; nrho];
    for i1 in 0..n1 {
        for i2 in 0..n2 {
            for i3 in 0..n3 {
                let cube_flat = i1 * n2 * n3 + i2 * n3 + i3;
                let chg_flat  = i1 + n1 * (i2 + n2 * i3);
                rho[chg_flat] = pc.raw[cube_flat] * v_cell_bohr;
            }
        }
    }

    // ChargeGrid 的网格从 0 起，原子要换到相对网格原点的坐标
    let origin_ang = pc.origin_bohr * BOHR_TO_ANG;
    let mut frame = pc.frame;
    frame.translate(-origin_ang);

    let chg = ChargeGrid::new(rho, pc.shape, &cell);
    Ok((frame, chg))
}

// ─── 测试 ─────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    // 2×2×2 格，2 个 H 原子，原点在 (0,0,0)
    const CUBE_H2: &str = "\
H2 molecule test cube
OUTER LOOP: X, MIDDLE LOOP: Y, INNER LOOP: Z
  2   0.000000   0.000000   0.000000
  2   1.889726   0.000000   0.000000
  2   0.000000   1.889726   0.000000
  2   0.000000   0.000000   1.889726
  1   0.000000   0.000000   0.000000   0.000000
  1   0.000000   1.889726   0.000000   0.000000
 1.0e+00
 2.0e+00
 3.0e+00
 4.0e+00
 5.0e+00
 6.0e+00
 7.0e+00
 8.0e+00
";

    // 非零原点（1×1×1 Bohr 偏移）
    const CUBE_OFFSET: &str = "\
Offset origin test
comment
  1   1.000000   0.000000   0.000000
  2   1.889726   0.000000   0.000000
  2   0.000000   1.889726   0.000000
  2   0.000000   0.000000   1.889726
  1   0.000000   2.889726   0.000000   0.000000
 1.0 2.0 3.0 4.0 5.0 6.0 7.0 8.0
";

    use crate::testutil::write_tmp;

    /// Fortran writes a three-digit exponent without its `E` (`0.12345-100`); tiny densities
    /// in vacuum come out that way and used to fail the whole cube.
    #[test]
    fn test_three_digit_exponent_without_e() {
        let text = CUBE_OFFSET.replace(" 8.0\n", " 0.25-101\n");
        let (_, chg) = parse_cube_as_chg(&text).unwrap();
        assert!(chg.rho.iter().any(|&v| v > 0.0 && v < 1e-90), "the tiny value was not read");
    }

    // ── CubeData tests ────────────────────────────────────────────────────────

    #[test]
    fn test_header_variants() {
        let err = |text: String| format!("{:#}", parse_cube(&text).unwrap_err());
        // N_i < 0（Å 单位）：以前饱和成 0 → 空网格、bader 报 0 e
        let neg = CUBE_H2.replacen("  2   1.889726", " -2   1.889726", 1);
        assert!(err(neg).contains("not a positive integer"), "负的网格数应报错");

        // 轨道 cube：n_atoms < 0，原子行后跟 MO 列表；单轨道照常读，数据不错位
        let mo1 = CUBE_H2.replacen("  2   0.000000   0.000000   0.000000\n", " -2   0.000000   0.000000   0.000000\n", 1)
            .replacen(" 1.0e+00\n", "    1   5\n 1.0e+00\n", 1);
        let cd = parse_cube(&mo1).unwrap();
        assert_eq!(cd.frame.n_atoms(), 2);
        assert_eq!(cd.get(0, 0, 0), 1.0, "MO 列表行没跳过时体数据会整体错位");
        assert_eq!(cd.get(1, 1, 1), 8.0);

        // 多轨道交错存放，单张网格装不下
        let mo2 = mo1.replacen("    1   5\n", "    2   5   6\n", 1);
        assert!(err(mo2).contains("2 orbitals"), "多轨道 cube 应报错");

        // 数据多于 N1·N2·N3：说明头部没读对，不能截掉了事
        let long = format!("{CUBE_H2} 9.0e+00\n");
        assert!(err(long).contains("has 9 values, expected 8"), "数据过长应报错");
    }

    #[test]
    fn test_read_atom_count() {
        let cd = parse_cube(CUBE_H2).unwrap();
        assert_eq!(cd.frame.n_atoms(), 2);
    }

    #[test]
    fn test_read_element_symbol() {
        let cd = parse_cube(CUBE_H2).unwrap();
        assert_eq!(cd.frame.atom(0).element, "H");
        assert_eq!(cd.frame.atom(1).element, "H");
    }

    #[test]
    fn test_read_positions_angstrom() {
        let cd = parse_cube(CUBE_H2).unwrap();
        let p0 = cd.frame.atom(0).position;
        assert!(p0.norm() < 1e-10, "atom0 should be at origin");
        // atom1: x = 1.889726 Bohr = 1.0 Å
        let p1 = cd.frame.atom(1).position;
        assert!((p1.x - 1.0).abs() < 1e-4, "atom1 x = {:.4} Å", p1.x);
    }

    #[test]
    fn test_read_cell_angstrom() {
        let cd = parse_cube(CUBE_H2).unwrap();
        let [a, b, c] = cd.frame.cell.as_ref().unwrap().lengths();
        // 2 × 1.889726 Bohr = 2.0 Å
        assert!((a - 2.0).abs() < 1e-4);
        assert!((b - 2.0).abs() < 1e-4);
        assert!((c - 2.0).abs() < 1e-4);
    }

    #[test]
    fn test_read_grid_shape() {
        let cd = parse_cube(CUBE_H2).unwrap();
        assert_eq!(cd.shape, [2, 2, 2]);
    }

    #[test]
    fn test_read_grid_values_cube_order() {
        // CubeData 保持原始 cube 顺序：i3 最快
        // get(ix, iy, iz) → ix*(ny*nz)+iy*nz+iz
        let cd = parse_cube(CUBE_H2).unwrap();
        // cube file: 1 2 3 4 5 6 7 8
        // (0,0,0)=1, (0,0,1)=2, (0,1,0)=3, ...
        assert!((cd.get(0, 0, 0) - 1.0).abs() < 1e-10);
        assert!((cd.get(0, 0, 1) - 2.0).abs() < 1e-10);
        assert!((cd.get(1, 1, 1) - 8.0).abs() < 1e-10);
    }

    #[test]
    fn test_read_from_file() {
        let path = write_tmp("test_h2.cube", CUBE_H2);
        let cd = read_cube(&path).unwrap();
        assert_eq!(cd.frame.n_atoms(), 2);
    }

    // ── ChargeGrid tests ──────────────────────────────────────────────────────

    #[test]
    fn test_chg_grid_shape() {
        let (_, chg) = parse_cube_as_chg(CUBE_H2).unwrap();
        assert_eq!(chg.shape, [2, 2, 2]);
        assert_eq!(chg.nrho, 8);
    }

    #[test]
    fn test_chg_grid_cell_angstrom() {
        let (frame, _) = parse_cube_as_chg(CUBE_H2).unwrap();
        let [a, b, c] = frame.cell.as_ref().unwrap().lengths();
        assert!((a - 2.0).abs() < 1e-4);
        assert!((b - 2.0).abs() < 1e-4);
        assert!((c - 2.0).abs() < 1e-4);
    }

    #[test]
    fn test_chg_grid_index_transposition() {
        // cube 顺序：i3 最快 → ChargeGrid 顺序：n1 最快
        // cube 2×2×2，值 1..8：cube(0,0,0)=1, cube(0,0,1)=2, cube(0,1,0)=3...
        // ChargeGrid: rho[n1 + 2*n2 + 4*n3]
        // n1=0,n2=0,n3=0 → cube(0,0,0)=1 → chg_flat=0
        // n1=1,n2=0,n3=0 → cube(1,0,0)=5 → chg_flat=1
        // n1=0,n2=0,n3=1 → cube(0,0,1)=2 → chg_flat=4  (flat = 0+0+4)
        let (_, chg) = parse_cube_as_chg(CUBE_H2).unwrap();
        // V_cell_bohr 用 2×1.889726 步向量立方体计算
        let v_vox_bohr = 1.889726_f64.powi(3); // 只适用于正交情形
        let v_cell_bohr = 8.0 * v_vox_bohr;
        let scale = v_cell_bohr;

        // ChargeGrid flat 0 = (n1=0,n2=0,n3=0) → cube(i1=0,i2=0,i3=0) = raw[0] = 1.0
        assert!((chg.rho[0] - 1.0 * scale).abs() < 1e-6, "rho[0] = {}", chg.rho[0]);
        // ChargeGrid flat 1 = (n1=1,n2=0,n3=0) → cube(i1=1,i2=0,i3=0) = raw[4] = 5.0
        assert!((chg.rho[1] - 5.0 * scale).abs() < 1e-6, "rho[1] = {}", chg.rho[1]);
        // ChargeGrid flat 4 = (n1=0,n2=0,n3=1) → cube(i1=0,i2=0,i3=1) = raw[1] = 2.0
        assert!((chg.rho[4] - 2.0 * scale).abs() < 1e-6, "rho[4] = {}", chg.rho[4]);
    }

    #[test]
    fn test_chg_charge_conservation() {
        // Σ rho[i] / nrho 应等于 Σ density × V_voxel_bohr
        // = mean_density × V_cell_bohr = mean_density × nrho × V_vox
        // 原始值 1..8，均值 4.5
        let (_, chg) = parse_cube_as_chg(CUBE_H2).unwrap();
        let total_chg: f64 = chg.rho.iter().sum::<f64>() / chg.nrho as f64;
        let v_vox_bohr = 1.889726_f64.powi(3);
        let v_cell_bohr = 8.0 * v_vox_bohr;
        let expected = 4.5 * v_cell_bohr; // mean density × V_cell
        assert!((total_chg - expected).abs() / expected < 1e-6,
            "total_chg = {total_chg:.6}, expected = {expected:.6}");
    }

    #[test]
    fn test_chg_offset_origin() {
        // 非零原点时，原子位置应相对于格点原点
        let (frame, _) = parse_cube_as_chg(CUBE_OFFSET).unwrap();
        // atom at x=2.889726 Bohr (absolute) − origin.x=1.0 Bohr = 1.889726 Bohr = 1.0 Å
        let p = frame.atom(0).position;
        assert!((p.x - 1.0).abs() < 1e-4, "p.x = {:.4}", p.x);
        assert!((p.y).abs() < 1e-4, "p.y = {:.4}", p.y);
    }

    #[test]
    fn test_cube_data_keeps_absolute_positions() {
        // CubeData 带着 origin，原子坐标应是文件里的绝对坐标，不减原点
        let cd = parse_cube(CUBE_OFFSET).unwrap();
        let p = cd.frame.atom(0).position;
        assert!((p.x - 2.889726 * BOHR_TO_ANG).abs() < 1e-6, "p.x = {:.6}", p.x);
        assert!((cd.origin.x - BOHR_TO_ANG).abs() < 1e-6, "origin.x = {:.6}", cd.origin.x);
    }

    #[test]
    fn test_bad_volumetric_value_is_an_error_naming_its_line() {
        // Fortran 的 d 指数不是合法浮点，以前被静默读成 0
        let bad = CUBE_H2.replace(" 5.0e+00", " 5.0d+00");
        let e = parse_cube(&bad).unwrap_err();
        let msg = format!("{e:#}");
        assert!(msg.contains("line 13") && msg.contains("5.0d+00"), "{msg}");
        assert!(parse_cube_as_chg(&bad).is_err());
    }

    #[test]
    fn test_chg_from_file() {
        let path = write_tmp("test_h2_chg.cube", CUBE_H2);
        let (frame, chg) = read_cube_as_chg(&path).unwrap();
        assert_eq!(frame.n_atoms(), 2);
        assert_eq!(chg.shape, [2, 2, 2]);
    }

    /// Atom lines are numbered from 1 out of the count, as the LAMMPS dump reader does.
    #[test]
    fn test_atom_line_errors_count_from_one() {
        let text = CUBE_H2.replacen("  1   0.000000   1.889726", "  300   0.000000   1.889726", 1);
        let e = format!("{:#}", parse_cube(&text).unwrap_err());
        assert!(e.contains("atom line 2 of 2"), "{e}");
    }

    /// A header voxel count is not trusted for allocation: a product past usize is an error,
    /// and a huge count the data does not back is the value-count error, not an abort
    /// (review 2026-11-13 C1-17).
    #[test]
    fn a_header_voxel_count_past_the_data_is_an_error() {
        // 1000³ fits a 32-bit usize, so the second case holds on every target
        for (n, want) in [("10000000", "overflows"), ("1000", "expected 1000000000")] {
            let text = CUBE_H2.replacen("  2   1.889726", &format!("  {n}   1.889726"), 1)
                .replacen("  2   0.000000   1.889726", &format!("  {n}   0.000000   1.889726"), 1)
                .replacen("  2   0.000000   0.000000   1.889726", &format!("  {n}   0.000000   0.000000   1.889726"), 1);
            // through the production entry, which names the file
            let path = write_tmp("bad_count.cube", &text);
            let e = format!("{:#}", read_cube_as_chg(&path).unwrap_err());
            assert!(e.contains(want) && e.contains("bad_count.cube"), "{n}: {e}");
        }
    }

    /// An atomic number outside the element table is an error, not `X{z}`; 300 must not
    /// wrap to 44 through `as u8`.
    #[test]
    fn test_unknown_atomic_number_is_an_error() {
        for z in ["0", "120", "300", "1.5"] {
            let text = CUBE_H2.replacen("  1   0.000000   0.000000", &format!("  {z}   0.000000   0.000000"), 1);
            let e = format!("{:#}", parse_cube(&text).unwrap_err());
            assert!(e.contains("is not an element ferro knows"), "{z}: {e}");
        }
    }
}
