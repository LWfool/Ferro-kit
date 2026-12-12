use std::path::Path;
use crate::Notice;
use ferro_core::{Atom, Cell, Frame, Trajectory};
use nalgebra::{Matrix3, Vector3};
use anyhow::{bail, ensure, Context, Result};
use super::util::{check_symbol_case, floats};

/// Reads a POSCAR / CONTCAR, returning what the reader noticed alongside it
/// (a velocity block shorter than the atom count, which is dropped).
pub fn read_poscar(path: &Path) -> Result<(Trajectory, Vec<Notice>)> {
    let path_ = path.display();
    let content = super::util::read_text(path)?;
    parse_poscar(&content).with_context(|| format!("parsing {path_}"))
}

fn parse_poscar(content: &str) -> Result<(Trajectory, Vec<Notice>)> {
    let mut warnings = Vec::new();
    let mut lines = content.lines();
    let (comment, mut frame, fixed) = parse_poscar_header(&mut lines)?;
    let total = frame.n_atoms();
    // Frame carries no fixed flags: a slab's frozen bottom layers come out free in a POSCAR written
    // from it (build, ferro-py job), which was said nowhere (review 2026-12-10 F9-1, D4)
    if fixed > 0 {
        warnings.push(Notice::warning(None, format!(
            "Selective dynamics holds {fixed} of {total} atoms fixed; ferro does not keep the T/F flags, \
             so a structure written from this frame lets every atom move")));
    }

    // 速度块（可选），口径同 VASP 文档与 ASE 的 read_vasp：
    // - 坐标之后一行是**模式行**，无论内容都占一行：空行或首字符 C/c/K/k = Cartesian
    //   （Å/fs，不乘缩放因子）；其余 = Direct（晶格矢量/时间步，换算要 POSCAR 里没有
    //   的 POTIM）→ 报错不猜。此前过滤掉空行后把模式行也当速度行，ASE 写的
    //   `Cartesian` 一行让速度少一条、整块静默丢弃
    // - NPT 的 CONTCAR 在这里先有一段 `Lattice velocities and vectors`（首字符 L）：
    //   1 行初始化状态 + 3 行晶格速度 + 3 行晶格矢量，其后一行才是速度的模式行
    // - 模式行之后首行不足两个词 = 没有速度（文件尾，或 MD 的预测校正块）
    let rest: Vec<&str> = lines.collect();
    // An XDATCAR (fixed cell, or a header per frame) heads every frame after the first with a
    // `Direct configuration=     2` line; read as a POSCAR it kept frame 0 with exit code 0, or blamed a
    // "velocity block" (review 2026-12-10 F9-3). One frame still reads: VASP takes a snapshot cut out of
    // an XDATCAR as a POSCAR. Trailing lines alone prove nothing: an MD CONTCAR carries a predictor-corrector block
    if let Some(next) = rest.iter().find(|l| l.to_lowercase().contains("configuration=")) {
        bail!("this is an XDATCAR (a second frame starts {:?}), which ferro does not read; a POSCAR reader \
               would keep only its first frame", next.trim());
    }
    let k = if rest.first().is_some_and(|l| l.trim_start().starts_with(['L', 'l'])) { 8 } else { 0 };
    let has_vel = rest.get(k + 1).is_some_and(|l| l.split_whitespace().count() >= 2);
    if has_vel {
        let mode = rest[k].trim();
        ensure!(
            mode.is_empty() || mode.starts_with(['C', 'c', 'K', 'k']),
            "velocity block is in direct coordinates (mode line {mode:?}); converting it to \
             Å/fs needs POTIM, which a POSCAR does not carry"
        );
        let vels: Vec<Vector3<f64>> = rest[k + 1..].iter().take(total)
            .map_while(|l| floats(l, 3).ok())
            .map(|v| Vector3::new(v[0], v[1], v[2]))
            .collect();
        if vels.len() == total {
            frame.set_velocities(Some(vels))?;
        } else {
            warnings.push(Notice::warning(None, format!(
                "velocity block has {} of {total} lines; velocities dropped",
                vels.len()
            )));
        }
    }

    let mut traj = Trajectory::from_frame(frame);
    if !comment.is_empty() { traj.metadata.title = Some(comment); }
    Ok((traj, warnings))
}



/// A POSCAR up to and including the coordinates: comment line, scale, lattice,
/// element / count lines, `Selective dynamics`, coordinate mode and positions.
/// Leaves `lines` at the first line after the coordinates. Also returns how many atoms
/// Selective dynamics holds fixed along some axis (an `F` flag), 0 without it.
///
/// A CHGCAR's header is a POSCAR by VASP's own specification, so `chgcar.rs`
/// reads it through this same function (review D-3).
pub(super) fn parse_poscar_header(lines: &mut std::str::Lines<'_>) -> Result<(String, Frame, usize)> {
    let mut next = |what: &str| -> Result<&str> {
        lines.next().with_context(|| format!("unexpected EOF before {what}"))
    };

    let comment = next("comment")?.trim().to_string();

    let scale: f64 = next("scaling factor")?
        .trim().parse().context("invalid scaling factor")?;
    ensure!(scale > 0.0, "negative scaling factor (volume-based) is not supported");

    // Lattice vectors — rows of the Cell matrix
    let mut m = [[0.0_f64; 3]; 3];
    for (i, row) in m.iter_mut().enumerate() {
        let v = floats(next(&format!("lattice vector {i}"))?, 3)
            .with_context(|| format!("invalid lattice vector {i}"))?;
        *row = [v[0] * scale, v[1] * scale, v[2] * scale];
    }
    let cell = Cell::from_matrix(Matrix3::from_row_slice(m.as_flattened()));

    // An element line, then counts (VASP 5 on). Counts with no element line are the VASP 4 format,
    // no longer read (user's call, 2026-10-19): its placeholder elements `X1`, `X2` made densities,
    // masses and per-element analyses all wrong with exit status 0
    let element_line = next("element/count line")?.trim();
    if element_line.split_whitespace().all(|t| t.parse::<usize>().is_ok()) {
        bail!("no element line above the atom counts ({element_line:?}): this is the VASP 4 format, \
               which ferro does not read; add a line of element symbols (VASP 5+)");
    }
    // From 6.4.2 (HDF5 builds) an entry is `POTCAR label/hash`, as in `C_h/1e4d9ea6ed`, `Cs/`; older
    // versions such as 5.4.4 write `Na`. One rule takes the element from both: before `/`, then
    // before `_` (as ASE vasp.py does). The CHGCAR header goes through this same function
    let elements: Vec<String> = element_line.split_whitespace().map(potcar_symbol).collect();
    for e in &elements {
        check_symbol_case(e).context("POSCAR element line")?;
    }
    let counts: Vec<usize> = next("atom counts")?
        .split_whitespace()
        .map(|s| s.parse().context("invalid count"))
        .collect::<Result<_>>()?;
    ensure!(elements.len() == counts.len(), "element/count length mismatch");

    // Optional "Selective dynamics"
    let mut coord_type = next("coordinate type")?;
    let selective = coord_type.trim().to_lowercase().starts_with('s');
    if selective {
        coord_type = next("coordinate type after Selective dynamics")?;
    }
    // VASP 的规则：首字符 C/c/K/k 为 Cartesian，其余（含 `Fractional`、空行）一律 Direct。
    // 以前反过来只认 d 开头为 Direct，`Fractional` 之类被当 Cartesian 读
    let is_direct = !coord_type.trim_start().starts_with(['C', 'c', 'K', 'k']);

    // Atom positions
    let mut frame = Frame::with_cell(cell.clone(), [true; 3]);
    let mut fixed = 0;
    for (elem, &count) in elements.iter().zip(counts.iter()) {
        for _ in 0..count {
            let line = next("coordinate")?;
            let v = floats(line, 3).context("invalid coordinate")?;
            if selective && line.split_whitespace().skip(3).take(3).any(|t| t.starts_with(['F', 'f'])) {
                fixed += 1;
            }
            let pos = if is_direct {
                cell.fractional_to_cartesian(Vector3::new(v[0], v[1], v[2]))
            } else {
                Vector3::new(v[0] * scale, v[1] * scale, v[2] * scale)
            };
            frame.add_atom(Atom::new(elem.as_str(), pos));
        }
    }
    Ok((comment, frame, fixed))
}

/// 元素行的一项 → 元素符号：`Na_pv/6a2f546d` → `Na`，`Na` 原样
fn potcar_symbol(s: &str) -> String {
    let label = s.split('/').next().expect("split yields a first piece");
    label.split('_').next().expect("split yields a first piece").to_string()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse_traj(content: &str) -> Result<Trajectory> {
        Ok(parse_poscar(content)?.0)
    }

    const BCC_FE: &str = "BCC Fe
  1.00000000
     2.87000000   0.00000000   0.00000000
     0.00000000   2.87000000   0.00000000
     0.00000000   0.00000000   2.87000000
   Fe
   2
Direct
  0.0000000  0.0000000  0.0000000
  0.5000000  0.5000000  0.5000000
";

    const SCALE_POSCAR: &str = "Scaled
  2.00000000
     1.435 0.0 0.0
     0.0   1.435 0.0
     0.0   0.0   1.435
Fe
1
Direct
  0.0 0.0 0.0
";

    use crate::testutil::write_tmp as tmp;

    #[test]
    fn test_coordinate_mode_follows_vasp_rule() {
        // 第 2 个原子在分数坐标 (0.5,0.5,0.5) = 笛卡尔 (1.435,…)；Cartesian 读则是 (0.5,…)
        let x1 = |mode: &str| {
            let text = BCC_FE.replace("Direct\n", &format!("{mode}\n"));
            parse_traj(&text).unwrap().frames[0].positions()[1].x
        };
        for mode in ["Direct", "direct", "Fractional", ""] {
            assert!((x1(mode) - 1.435).abs() < 1e-9, "{mode:?} 应按 Direct 读");
        }
        for mode in ["Cartesian", "cart", "K", "k-space"] {
            assert!((x1(mode) - 0.5).abs() < 1e-9, "{mode:?} 应按 Cartesian 读");
        }
    }

    #[test]
    fn test_element_line_across_vasp_versions() {
        let elems = |line: &str| -> Vec<String> {
            let text = BCC_FE.replace("   Fe\n   2\n", line);
            parse_traj(&text).unwrap().frames[0].atoms().map(|a| a.element.to_string()).collect()
        };
        // 5.4.4 等旧版：纯元素符号
        assert_eq!(elems("Fe Co\n1 1\n"), ["Fe", "Co"]);
        // 6.4.2（HDF5 编译）：`POTCAR 标签/哈希`，POTCAR 无哈希时只剩 `/`
        assert_eq!(elems("Fe_pv/6a2f546d Co/\n1 1\n"), ["Fe", "Co"]);
        // 手写的 POTCAR 标签
        assert_eq!(elems("Fe_sv_GW Co_h\n1 1\n"), ["Fe", "Co"]);
        // VASP 4 (counts, no element line) is an error, no longer X1 X2
        let text = BCC_FE.replace("   Fe\n   2\n", "1 1\n");
        let err = format!("{:#}", parse_traj(&text).unwrap_err());
        assert!(err.contains("VASP 4 format"), "{err}");
    }

    #[test]
    fn test_bcc_fe() {
        let traj = read_poscar(&tmp("bcc.poscar", BCC_FE)).unwrap().0;
        let frame = traj.first().unwrap();
        assert_eq!(frame.n_atoms(), 2);
        assert_eq!(frame.atom(0).element, "Fe");
        let [a, ..] = frame.cell.as_ref().unwrap().lengths();
        assert!((a - 2.87).abs() < 1e-6);
    }

    /// ASE 3.29.0 `write(..., format="vasp", direct=True)` 对 O Si O、速度 0.1/0.2/0.3 Å/fs
    /// 的原样输出（元素行不重排、速度块前一行 `Cartesian`），后接各测试自己的速度块
    const ASE_HEAD: &str = "O  Si O
 1.0000000000000000
    10.0000000000000000    0.0000000000000000    0.0000000000000000
     0.0000000000000000   10.0000000000000000    0.0000000000000000
     0.0000000000000000    0.0000000000000000   10.0000000000000000
 O   Si  O
   1   1   1
Direct
  0.1000000000000000  0.0000000000000000  0.0000000000000000
  0.2000000000000000  0.0000000000000000  0.0000000000000000
  0.3000000000000000  0.0000000000000000  0.0000000000000000
";
    const VELS: &str = "  0.1 0.0 0.0\n  0.2 0.0 0.0\n  0.3 0.0 0.0\n";

    fn vel_x(text: &str) -> Option<Vec<f64>> {
        let traj = parse_traj(text).unwrap();
        traj.first().unwrap().velocities().map(|v| v.iter().map(|v| v.x).collect())
    }

    #[test]
    fn test_velocity_mode_line() {
        // ASE 写 `Cartesian`、VASP 的 CONTCAR 与 ferro 写空行、`K` 也是 Cartesian
        for mode in ["Cartesian", "", "  ", "K"] {
            let text = format!("{ASE_HEAD}{mode}\n{VELS}");
            assert_eq!(vel_x(&text), Some(vec![0.1, 0.2, 0.3]), "模式行 {mode:?} 下速度应完整读出");
        }
        // NPT 的 CONTCAR：晶格速度块在前，其后一行空行才是速度的模式行
        let lattice = "Lattice velocities and vectors\n  1\n  0 0 0\n  0 0 0\n  0 0 0\n  \
                       10 0 0\n  0 10 0\n  0 0 10\n\n";
        assert_eq!(vel_x(&format!("{ASE_HEAD}{lattice}{VELS}")), Some(vec![0.1, 0.2, 0.3]),
                   "晶格速度块之后的原子速度应读出");
    }

    #[test]
    fn test_no_velocity_block() {
        // 文件尾、只有空行、MD 预测校正块（单个数开头）都不是速度
        for tail in ["", "\n", "\n\n", "\n 1\n"] {
            assert_eq!(vel_x(&format!("{ASE_HEAD}{tail}")), None, "尾部 {tail:?} 不应读出速度");
        }
    }

    #[test]
    fn test_direct_velocities_are_an_error() {
        // Direct 速度的单位是 晶格矢量/时间步，换算要 POTIM —— 不猜
        let err = parse_traj(&format!("{ASE_HEAD}Direct\n{VELS}")).expect_err("Direct 速度应报错");
        assert!(format!("{err:#}").contains("POTIM"), "{err:#}");
    }

    #[test]
    fn test_short_velocity_block_is_dropped() {
        // One line short: warn and drop, rather than pairing two velocities with three atoms
        let text = format!("{ASE_HEAD}Cartesian\n  0.1 0 0\n  0.2 0 0\n");
        assert_eq!(vel_x(&text), None);
        let (_, w) = parse_poscar(&text).unwrap();
        assert!(w.len() == 1 && w[0].message.contains("2 of 3 lines"), "{w:?}");
        assert!(parse_poscar(BCC_FE).unwrap().1.is_empty());
    }


    /// Read as a POSCAR, an XDATCAR with a header per frame kept frame 0 with exit code 0, and a
    /// fixed-cell one blamed a "velocity block in direct coordinates" (review 2026-12-10 F9-3).
    #[test]
    fn an_xdatcar_is_an_error_naming_it() {
        let frame = |k: usize| format!("Direct configuration=     {k}\n  0.0 0.0 0.0\n  0.5 0.5 0.5\n");
        let header = BCC_FE.split("Direct\n").next().unwrap();
        let fixed_cell = format!("{header}{}{}", frame(1), frame(2));
        let per_frame = format!("{header}{}{header}{}", frame(1), frame(2));
        for text in [fixed_cell, per_frame] {
            let err = format!("{:#}", parse_traj(&text).unwrap_err());
            assert!(err.contains("this is an XDATCAR"), "{err}");
        }
        // One frame (a snapshot cut out of an XDATCAR) is a POSCAR to VASP, and reads whole
        let one = parse_traj(&format!("{header}{}", frame(500))).unwrap();
        assert_eq!(one.frames[0].positions()[1].x, 1.435);
    }

    /// Fixed atoms used to read as free with nothing said (review 2026-12-10 F9-1).
    #[test]
    fn fixed_atoms_of_selective_dynamics_are_warned_about() {
        let selective = |flags: &str| BCC_FE.replace("Direct\n", "Selective dynamics\nDirect\n")
            .replace("0.0000000  0.0000000  0.0000000\n", &format!("0.0000000  0.0000000  0.0000000 {flags}\n"))
            .replace("0.5000000  0.5000000  0.5000000\n", "0.5000000  0.5000000  0.5000000 T T T\n");
        let (traj, w) = parse_poscar(&selective("F F T")).unwrap();
        assert_eq!(traj.frames[0].positions()[1].x, 1.435);
        assert!(w.len() == 1 && w[0].message.starts_with("Selective dynamics holds 1 of 2 atoms fixed"), "{w:?}");
        assert!(parse_poscar(&selective("T T T")).unwrap().1.is_empty());
    }

    #[test]
    fn test_scaling_factor() {
        let traj = read_poscar(&tmp("scale.poscar", SCALE_POSCAR)).unwrap().0;
        let [a, ..] = traj.first().unwrap().cell.as_ref().unwrap().lengths();
        assert!((a - 2.87).abs() < 1e-6);
    }
}
