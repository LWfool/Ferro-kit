use std::path::Path;
use ferro_core::Trajectory;
use std::fs::File;
use std::io::{BufWriter, Write};
use anyhow::{Context, Result};
use crate::readers::util::symbol_case;

/// 将轨迹写入 XYZ 文件。多帧轨迹写为连续的多个 XYZ block。
pub fn write_xyz(trajectory: &Trajectory, path: &Path) -> Result<()> {
    let path_ = path.display();
    let title = super::header_line("the title", trajectory.metadata.title.as_deref().unwrap_or(""))?;
    let file = File::create(path).with_context(|| format!("cannot create {path_}"))?;
    let mut writer = BufWriter::new(file);

    for (i, frame) in trajectory.frames.iter().enumerate() {
        writeln!(writer, "{}", frame.n_atoms())?;
        let comment = if i == 0 { title } else { "" };
        writeln!(writer, "{comment}")?;
        for atom in frame.atoms() {
            writeln!(
                writer,
                "{:<2}  {:>16.10}  {:>16.10}  {:>16.10}",
                symbol_case(atom.element), atom.position.x, atom.position.y, atom.position.z
            )?;
        }
    }

    writer.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::readers::xyz::read_xyz;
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
        let path = crate::testutil::tmp_path("roundtrip_water.xyz");
        let path_str = &path;
        let original = make_traj();
        write_xyz(&original, path_str).unwrap();

        let loaded = read_xyz(path_str).unwrap().0;
        assert_eq!(loaded.n_frames(), 1);
        assert_eq!(loaded.first().unwrap().n_atoms(), 3);
        assert_eq!(loaded.metadata.title.as_deref(), Some("Water molecule"));
    }

    /// Coordinates go out with 10 decimals, as in the other writers: `.6` lost 1e-6 Å per
    /// conversion (review 2026-11-06 D9)
    #[test]
    fn test_coordinates_keep_ten_decimals() {
        let mut frame = Frame::new();
        frame.add_atom(Atom::new("O", Vector3::new(1.234567890123, -98.7654321098, 0.0)));
        let path = crate::testutil::tmp_path("ferro_xyz_precision.xyz");
        write_xyz(&Trajectory::from_frame(frame), &path).unwrap();
        let back = read_xyz(&path).unwrap().0.frames[0].positions()[0];
        assert!((back - Vector3::new(1.234567890123, -98.7654321098, 0.0)).norm() < 1e-9, "{back}");
    }
}
