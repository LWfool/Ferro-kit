use std::fmt::Write as _;
use std::path::Path;
use ferro_core::{Frame, Trajectory};
use anyhow::{Context, Result};
use std::borrow::Cow;
use crate::readers::util::symbol_case;

/// 写 VASP5 POSCAR 格式，坐标使用 Direct（分数坐标），原子按元素分组。
pub fn write_poscar(trajectory: &Trajectory, path: &Path) -> Result<()> {
    let frame = super::single_frame(trajectory, "POSCAR")?;
    let text = poscar_string(frame, trajectory.metadata.title.as_deref().unwrap_or("ferro"))?;
    std::fs::write(path, text).with_context(|| format!("cannot create {}", path.display()))
}

/// 单帧的 POSCAR 全文（`comment` 为首行）。`ferro.jobs` 生成 VASP 任务用它，
/// 与 `write_poscar` 同一份格式
pub fn poscar_string(frame: &Frame, comment: &str) -> Result<String> {
    let cell = frame.cell.as_ref().context("frame has no cell (POSCAR requires periodic frame)")?;
    // A singular cell fails the fractional conversion only after the header is built; refused as
    // the other writers refuse it (review 2026-11-10 B3-4)
    cell.check("the cell")?;


    let mut w = String::new();

    // Comment
    writeln!(w, "{}", super::header_line("the comment", comment)?)?;
    // Scale
    writeln!(w, "  1.00000000000000")?;
    // Lattice vectors (row = lattice vector)
    for i in 0..3 {
        let r = cell.matrix.row(i);
        writeln!(w, "   {:>20.16}  {:>20.16}  {:>20.16}", r[0], r[1], r[2])?;
    }

    // Unique elements in first-appearance order, in symbol case (the reader refuses `fe`), so
    // `fe` and `Fe` are one group
    let names: Vec<Cow<str>> = frame.atoms().map(|a| symbol_case(a.element)).collect();
    let mut elem_order: Vec<&str> = Vec::new();
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for (i, name) in names.iter().enumerate() {
        let g = match elem_order.iter().position(|e| e == name) {
            Some(g) => g,
            None => {
                elem_order.push(name);
                groups.push(Vec::new());
                groups.len() - 1
            }
        };
        groups[g].push(i);
    }
    let counts: Vec<usize> = groups.iter().map(Vec::len).collect();

    // Element and count lines (VASP5)
    writeln!(w, "  {}", elem_order.join("   "))?;
    writeln!(w, "  {}", counts.iter().map(|n| n.to_string()).collect::<Vec<_>>().join("   "))?;

    // Atoms are written grouped by element (matching the count line). The grouped order is
    // computed once and both positions and velocities follow it: the velocity block must match
    // the position block line by line (VASP docs: velocities of each ion defined in the "Ion
    // positions" section); velocities used to follow the original order, wrong atoms when
    // elements interleave
    let order: Vec<usize> = groups.concat();

    writeln!(w, "Direct")?;
    let to_frac = cell.to_fractional_matrix()?;
    // Relative to the cell origin (a LAMMPS lo), which POSCAR has no place for; the same rule as
    // the QE and CP2K writers (review 2026-11-13, user decision)
    for &i in &order {
        let f = to_frac * (frame.positions()[i] - cell.origin);
        writeln!(w, "  {:>18.16}  {:>18.16}  {:>18.16}", f.x, f.y, f.z)?;
    }

    // Optional velocities（空行 = Cartesian，Å/fs）
    if let Some(vels) = frame.velocities() {
        writeln!(w)?;
        for &i in &order {
            let vel = vels[i];
            writeln!(w, "  {:>18.16}  {:>18.16}  {:>18.16}", vel.x, vel.y, vel.z)?;
        }
    }

    Ok(w)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::readers::vasp::read_poscar;
    use ferro_core::{Atom, Cell, Frame, Trajectory};
    use nalgebra::Vector3;

    fn bcc_traj() -> Trajectory {
        let frame = crate::testutil::bcc_fe();
        let mut traj = Trajectory::from_frame(frame);
        traj.metadata.title = Some("BCC Fe".to_string());
        traj
    }

    #[test]
    fn test_roundtrip() {
        let path = crate::testutil::tmp_path("bcc_rt.poscar");
        let p = &path;
        let orig = bcc_traj();
        write_poscar(&orig, p).unwrap();

        let loaded = read_poscar(p).unwrap().0;
        let f = loaded.first().unwrap();
        assert_eq!(f.n_atoms(), 2);
        assert_eq!(f.atom(0).element, "Fe");
        let [a, ..] = f.cell.as_ref().unwrap().lengths();
        assert!((a - 2.87).abs() < 1e-10);
    }

    /// A box origin (a LAMMPS lo) is taken off: POSCAR has no place for it
    #[test]
    fn positions_are_written_relative_to_the_cell_origin() {
        let mut cell = Cell::from_lengths_angles(10.0, 10.0, 10.0, 90.0, 90.0, 90.0).unwrap();
        cell.origin = Vector3::new(-5.0, -5.0, -5.0);
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("O", Vector3::new(-4.0, 0.0, 4.5)));
        let text = poscar_string(&frame, "t").unwrap();
        let line = text.lines().skip_while(|l| *l != "Direct").nth(1).unwrap();
        let f: Vec<f64> = line.split_whitespace().map(|s| s.parse().unwrap()).collect();
        assert!((f[0] - 0.1).abs() < 1e-12 && (f[1] - 0.5).abs() < 1e-12 && (f[2] - 0.95).abs() < 1e-12, "{line}");
    }

    /// With elements interleaved, positions are written grouped by element and the
    /// velocities must follow the same order.
    ///
    /// Asserts on the written text rather than a read-back: the x component of each
    /// velocity numbers its atom (its x coordinate / 10), so line k of the position block
    /// and line k of the velocity block must be the same atom
    #[test]
    fn test_interleaved_elements_keep_velocity_with_its_atom() {
        let cell = Cell::from_lengths_angles(10.0, 10.0, 10.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        for (el, x) in [("O", 1.0), ("Si", 2.0), ("O", 3.0), ("Si", 4.0)] {
            frame.add_atom(Atom::new(el, Vector3::new(x, 0.0, 0.0)));
        }
        frame.set_velocities(Some((1..=4).map(|k| Vector3::new(k as f64 / 10.0, 0.0, 0.0)).collect())).unwrap();
        let path = crate::testutil::tmp_path("interleaved_vel.poscar");
        write_poscar(&Trajectory::from_frame(frame), &path).unwrap();

        let text = std::fs::read_to_string(&path).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        let first_x = |l: &str| l.split_whitespace().next().unwrap().parse::<f64>().unwrap();
        let start = lines.iter().position(|l| *l == "Direct").unwrap() + 1;
        let pos_x: Vec<f64> = lines[start..start + 4].iter().map(|l| first_x(l)).collect();
        let vel_x: Vec<f64> = lines[start + 5..start + 9].iter().map(|l| first_x(l)).collect();
        // 分组后是 O(x=1) O(x=3) Si(x=2) Si(x=4)，分数坐标 = x/10，速度 = x/10
        assert_eq!(pos_x, vec![0.1, 0.3, 0.2, 0.4], "坐标应按元素分组");
        assert_eq!(vel_x, pos_x, "速度块第 k 行应与坐标块第 k 行是同一个原子");
    }
}
