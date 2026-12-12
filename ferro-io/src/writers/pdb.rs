use std::path::Path;
use ferro_core::{Cell, Trajectory};
use nalgebra::Matrix3;
use std::fs::File;
use std::io::{BufWriter, Write};
use anyhow::{bail, Context, Result};

/// Writes a trajectory as PDB; several frames go in MODEL/ENDMDL records.
pub fn write_pdb(trajectory: &Trajectory, path: &Path) -> Result<()> {
    // Every check runs before the file is created, so a refusal leaves no half-written file.
    // Frame numbers in the messages are 0-based, as in the other writers.
    let mut to_std_all = Vec::with_capacity(trajectory.n_frames());
    for (k, frame) in trajectory.frames.iter().enumerate() {
        // CRYST1 holds only a b c α β γ; the reader rebuilds the cell with a along x and b in the
        // xy plane (ASE's standard_form), so coordinates are mapped to that orientation through
        // fractional coordinates, or a cell in another orientation reads back shifted
        let mut to_std = Matrix3::identity();
        if let Some(cell) = &frame.cell {
            cell.check(&format!("frame {k}: the cell"))?;
            let m = &cell.matrix;
            // Already standard (a LAMMPS cell always is): leave it, since the 1e-16 noise of M⁻¹·S
            // pushes a coordinate sitting at x.xxx5 across the 3-decimal rounding point
            let standard = m[(0, 1)] == 0.0 && m[(0, 2)] == 0.0 && m[(1, 2)] == 0.0
                && m[(0, 0)] > 0.0 && m[(1, 1)] > 0.0 && m[(2, 2)] > 0.0;
            if !standard {
                let [a, b, c] = cell.lengths();
                let [al, be, ga] = cell.angles();
                let std_cell = Cell::from_lengths_angles(a, b, c, al, be, ga)
                    .with_context(|| format!("frame {k}: cell cannot be written as CRYST1"))?;
                let inv = m.try_inverse().expect("check() refused a singular cell");
                // Row vectors: p_std = p · M⁻¹ · S, i.e. (M⁻¹ S)ᵀ p for column vectors
                to_std = (inv * std_cell.matrix).transpose();
            }
        }
        for (i, atom) in frame.atoms().enumerate() {
            let p = to_std * atom.position;
            // The coordinate fields are 8 wide with 3 decimals: outside -999.999..9999.999 a value pushes
            // into the next field and the whole line reads back shifted. The field as formatted is
            // measured, not a range: -999.9995 was inside the range and rounds to `-1000.000`
            // (review 2026-12-10 F3-G5)
            if let Some(v) = p.iter().find(|v| !v.is_finite() || format!("{v:.3}").len() > 8) {
                bail!("frame {k}, atom {}: coordinate {v:.3} Å does not fit PDB's 8-column field \
                       (-999.999 to 9999.999)", i + 1);
            }
        }
        to_std_all.push(to_std);
    }

    let title = trajectory.metadata.title.as_deref().map(|t| super::header_line("the title", t)).transpose()?;
    let path_ = path.display();
    let file = File::create(path).with_context(|| format!("cannot create {path_}"))?;
    let mut writer = BufWriter::new(file);

    if let Some(source) = title {
        writeln!(writer, "HEADER    {source}")?;
    }

    let multi = trajectory.n_frames() > 1;

    for (model_idx, (frame, to_std)) in trajectory.frames.iter().zip(&to_std_all).enumerate() {
        // CRYST1 per frame (an NPT cell changes), before MODEL, in ASE's order
        if let Some(cell) = &frame.cell {
            let [a, b, c] = cell.lengths();
            let [al, be, ga] = cell.angles();
            writeln!(writer, "CRYST1{:>9.3}{:>9.3}{:>9.3}{:>7.2}{:>7.2}{:>7.2} P 1           1", a, b, c, al, be, ga)?;
        }
        if multi {
            writeln!(writer, "MODEL     {:>4}", model_idx + 1)?;
        }
        for (i, atom) in frame.atoms().enumerate() {
            let p = to_std * atom.position;
            writeln!(
                writer,
                "{:<6}{:>5} {:^4} {:3} {:1}{:>4}    {:>8.3}{:>8.3}{:>8.3}{:>6.2}{:>6.2}          {:>2}",
                "ATOM",
                // The serial field is 5 wide: past 99999 it wraps (ASE's MAXNUM), or every later field shifts
                (i + 1) % 100_000,
                atom.element,
                "UNK",
                "A",
                1,
                p.x,
                p.y,
                p.z,
                1.00,
                0.00,
                atom.element,
            )?;
        }
        if multi {
            writeln!(writer, "ENDMDL")?;
        }
    }

    writeln!(writer, "END")?;
    writer.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::readers::pdb::read_pdb;
    use ferro_core::{Atom, Frame};
    use nalgebra::Vector3;

    fn make_traj() -> Trajectory {
        let mut frame = Frame::new();
        frame.add_atom(Atom::new("O", Vector3::new(0.0, 0.0, 0.119)));
        frame.add_atom(Atom::new("H", Vector3::new(0.0, 0.763, -0.477)));
        frame.add_atom(Atom::new("H", Vector3::new(0.0, -0.763, -0.477)));
        let mut traj = Trajectory::from_frame(frame);
        traj.metadata.title = Some("Water molecule".to_string());
        traj
    }

    #[test]
    fn test_roundtrip() {
        let path = crate::testutil::tmp_path("roundtrip_water.pdb");
        let path_str = &path;
        let original = make_traj();
        write_pdb(&original, path_str).unwrap();

        let loaded = read_pdb(path_str).unwrap().0;
        assert_eq!(loaded.n_frames(), 1);
        assert_eq!(loaded.first().unwrap().n_atoms(), 3);
    }

    fn cubic_frame(l: f64) -> Frame {
        let mut frame = Frame::new();
        frame.add_atom(Atom::new("O", Vector3::new(1.0, 2.0, 3.0)));
        frame.cell = Some(Cell::from_matrix(Matrix3::from_diagonal_element(l)));
        frame.pbc = [true; 3];
        frame
    }

    // 审查 A2：NPT 轨迹每帧胞不同，只写第 0 帧的 CRYST1 会让读回的所有帧共用一个胞
    #[test]
    fn test_cryst1_per_model() {
        let traj = Trajectory { frames: vec![cubic_frame(10.0), cubic_frame(11.0)], ..Default::default() };
        let path = crate::testutil::tmp_path("ferro_pdb_cryst1_per_model.pdb");
        write_pdb(&traj, &path).unwrap();

        let text = std::fs::read_to_string(&path).unwrap();
        let tags: Vec<&str> = text.lines()
            .map(|l| &l[..l.len().min(6)])
            .filter(|t| *t == "CRYST1" || *t == "MODEL ")
            .collect();
        assert_eq!(tags, ["CRYST1", "MODEL ", "CRYST1", "MODEL "], "每个 MODEL 前应有本帧的 CRYST1");

        let loaded = read_pdb(&path).unwrap().0;
        for (f, l) in loaded.frames.iter().zip([10.0_f64, 11.0]) {
            let v = f.cell.as_ref().unwrap().volume();
            assert!((v - l.powi(3)).abs() / l.powi(3) < 1e-4, "读回体积 {v}，应为 {}", l.powi(3));
        }
    }

    // CRYST1 只存 a b c α β γ，reader 按 a 沿 x、b 在 xy 平面重建胞；
    // 非标准取向的胞若不先旋转坐标，读回后坐标与胞对不上
    #[test]
    fn test_rotated_cell_keeps_fractional() {
        // a 沿 y、b 沿 -x：右手系，但不是标准取向
        let m = Matrix3::new(
            0.0, 5.0, 0.0,
            -6.0, 0.0, 0.0,
            0.0, 0.0, 7.0,
        );
        let cell = Cell::from_matrix(m);
        let fracs = [Vector3::new(0.1, 0.2, 0.3), Vector3::new(0.7, 0.4, 0.9)];
        let mut frame = Frame::new();
        for s in &fracs {
            frame.add_atom(Atom::new("O", cell.fractional_to_cartesian(*s)));
        }
        frame.cell = Some(cell);
        frame.pbc = [true; 3];

        let path = crate::testutil::tmp_path("ferro_pdb_rotated_cell.pdb");
        write_pdb(&Trajectory::from_frame(frame), &path).unwrap();

        let loaded = read_pdb(&path).unwrap().0;
        let f = loaded.first().unwrap();
        let c = f.cell.as_ref().unwrap();
        for (atom, s) in f.atoms().zip(&fracs) {
            let got = c.cartesian_to_fractional(atom.position).unwrap();
            assert!((got - s).norm() < 1e-3, "读回分数坐标 {got:?}，应为 {s:?}");
        }
    }

    /// A coordinate wider than the 8-column field used to push every later column over.
    #[test]
    fn test_coordinate_out_of_field_is_an_error() {
        let path = crate::testutil::tmp_path("ferro_pdb_wide.pdb");
        let one = |x: f64| {
            let mut f = Frame::new();
            f.add_atom(Atom::new("O", Vector3::new(x, 0.0, -999.999)));
            write_pdb(&Trajectory::from_frame(f), &path)
        };
        one(9999.999).unwrap();
        let err = one(12345.0).unwrap_err().to_string();
        assert!(err.contains("atom 1") && err.contains("12345.000"), "{err}");
        assert!(one(-1000.0).is_err());
        // Rounds to -1000.000, nine columns (review 2026-12-10 F3-G5)
        assert!(one(-999.9995).is_err());
        one(-999.9994).unwrap();
        assert!(one(f64::NAN).is_err());
    }

    /// A refusal used to come after File::create and leave a half-written file; the frame number
    /// in the message is 0-based like the other writers'.
    #[test]
    fn test_refusal_leaves_no_file() {
        let path = crate::testutil::tmp_path("ferro_pdb_refused.pdb");
        let _ = std::fs::remove_file(&path);
        let mut bad = cubic_frame(10.0);
        bad.positions_mut()[0] = Vector3::new(1.0e5, 0.0, 0.0);
        let traj = Trajectory { frames: vec![cubic_frame(10.0), bad], ..Default::default() };
        let err = write_pdb(&traj, &path).unwrap_err().to_string();
        assert!(err.starts_with("frame 1, atom 1:"), "{err}");
        assert!(!path.exists(), "a refused write must not leave a file");
    }

    /// Serial numbers wrap past 99999 (as ASE does) instead of widening the column.
    #[test]
    fn test_serial_wraps_at_100000() {
        let mut f = Frame::new();
        for _ in 0..100_001 { f.add_atom(Atom::new("H", Vector3::zeros())); }
        let path = crate::testutil::tmp_path("ferro_pdb_serial.pdb");
        write_pdb(&Trajectory::from_frame(f), &path).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let last = text.lines().rfind(|l| l.starts_with("ATOM")).unwrap();
        assert_eq!(&last[6..11], "    1");
        assert!(text.lines().filter(|l| l.starts_with("ATOM")).all(|l| l.len() == 78));
        assert_eq!(read_pdb(&path).unwrap().0.frames[0].n_atoms(), 100_001);
    }
}
