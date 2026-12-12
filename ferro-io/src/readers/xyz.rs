use std::path::Path;
use crate::Notice;
use ferro_core::{Atom, Frame};
#[cfg(test)]
use ferro_core::Trajectory;
use nalgebra::Vector3;
use anyhow::{anyhow, bail, Context, Result};
use super::util::{drop_truncated, species_element, FrameSink};

/// Reads an XYZ file, multi-frame (consecutive blocks), returning what the reader
/// noticed: an incomplete last frame is dropped and named, as the LAMMPS dump reader does.
#[cfg(test)]
pub fn read_xyz(path: &Path) -> Result<(Trajectory, Vec<Notice>)> {
    let mut traj = Trajectory::new();
    let warnings = read_xyz_into(path, &mut traj)?;
    Ok((traj, warnings))
}

/// Reads plain XYZ into `traj` one frame at a time, returning what the reader noticed.
pub(crate) fn read_xyz_into(path: &Path, traj: &mut impl FrameSink) -> Result<Vec<Notice>> {
    parse_xyz_lines(super::util::text_lines(path)?, traj).with_context(|| format!("parsing {}", path.display()))
}

fn parse_xyz_lines(lines: impl Iterator<Item = Result<String>>, traj: &mut impl FrameSink) -> Result<Vec<Notice>> {
    let mut lines = lines.enumerate().map(|(i, l)| (i + 1, l)).peekable();
    let mut warnings = Vec::new();

    'frames: loop {
        // Find the next frame's atom-count line, skipping blank lines
        let (count_no, count_line) = loop {
            match lines.next() {
                None => break 'frames,
                Some((no, l)) => {
                    let trimmed = l.context("read error")?.trim().to_string();
                    if !trimmed.is_empty() {
                        break (no, trimmed);
                    }
                }
            }
        };

        let k = traj.n_frames();
        let n_atoms: usize = count_line
            .parse()
            .with_context(|| format!("frame {k}, line {count_no}: expected atom count, got {count_line:?}"))?;

        let Some((_, comment)) = lines.next() else {
            drop_truncated(&mut warnings, k, count_no, "no comment line")?;
            break;
        };
        let comment = comment.context("read error")?;

        let mut frame = Frame::new();
        for i in 0..n_atoms {
            let Some((line_no, line)) = lines.next() else {
                drop_truncated(&mut warnings, k, count_no, &format!("{i} of {n_atoms} atoms"))?;
                break 'frames;
            };
            let line = line.context("read error")?;
            match parse_atom_line(&line, line_no, lines.peek().is_none())? {
                Some(atom) => frame.add_atom(atom),
                None => {
                    drop_truncated(&mut warnings, k, count_no, &format!("{i} of {n_atoms} atoms"))?;
                    break 'frames;
                }
            }
        }

        if traj.n_frames() == 0 {
            let s = comment.trim();
            if !s.is_empty() {
                traj.metadata_mut().title = Some(s.to_string());
            }
        }

        traj.push(frame)?;
    }
    Ok(warnings)
}

/// One atom line: element (or atomic number) and three coordinates.
///
/// `None` when the file's last line was written only in part — too short, or cut inside
/// a number — which is an MD run cut off (as the dump reader judges it); anywhere else
/// that is a bad file. A bad element is never a cut: the coordinates came after it.
fn parse_atom_line(line: &str, line_no: usize, last: bool) -> Result<Option<Atom>> {
    let parts: Vec<&str> = line.split_whitespace().collect();
    if parts.len() < 4 {
        if last { return Ok(None); }
        bail!("line {line_no}: expected element + 3 coords, got {line:?}");
    }
    let mut xyz = [0.0; 3];
    for (k, name) in ["x", "y", "z"].into_iter().enumerate() {
        match parts[k + 1].parse() {
            Ok(v) => xyz[k] = v,
            Err(_) if last => return Ok(None),
            Err(_) => bail!("line {line_no}: invalid {name} {:?}", parts[k + 1]),
        }
    }
    let element = species_element(parts[0]).map_err(|e| anyhow!("line {line_no}: {e}"))?;
    Ok(Some(Atom::new(element, Vector3::from(xyz))))
}

#[cfg(test)]
mod tests {
    use super::*;

    const WATER_XYZ: &str = "\
3
Water molecule
O     0.000000    0.000000    0.119262
H     0.000000    0.763239   -0.477047
H     0.000000   -0.763239   -0.477047
";

    const MULTI_XYZ: &str = "\
2
frame 0
C  0.0  0.0  0.0
C  1.4  0.0  0.0

2
frame 1
C  0.0  0.0  0.1
C  1.4  0.0  0.1
";

    use crate::testutil::write_tmp;

    #[test]
    fn test_single_frame() {
        let path = write_tmp("test_water.xyz", WATER_XYZ);
        let traj = read_xyz(&path).unwrap().0;
        assert_eq!(traj.n_frames(), 1);
        let frame = traj.first().unwrap();
        assert_eq!(frame.n_atoms(), 3);
        assert_eq!(frame.atom(0).element, "O");
        assert_eq!(traj.metadata.title.as_deref(), Some("Water molecule"));
    }

    #[test]
    fn test_multi_frame() {
        let path = write_tmp("test_multi.xyz", MULTI_XYZ);
        let traj = read_xyz(&path).unwrap().0;
        assert_eq!(traj.n_frames(), 2);
        assert_eq!(traj.frame(0).unwrap().n_atoms(), 2);
        assert_eq!(traj.frame(1).unwrap().n_atoms(), 2);
    }

    /// MD cut off mid-frame: the earlier frames stay, the cut one is dropped and named.
    #[test]
    fn test_truncated_last_frame_is_dropped() {
        for (name, tail) in [
            ("trunc_atoms.xyz", "2\nframe 1\nC 0 0 0.1\n"),       // 1 of 2 atom lines
            ("trunc_half.xyz", "2\nframe 1\nC 0 0 0.1\nC 1.4"),   // last line cut
            ("trunc_comment.xyz", "2\n"),                         // only the count line
            ("trunc_number.xyz", "2\nframe 1\nC 0 0 0.1\nC 1.4 0 -"), // last line cut inside a number
        ] {
            let path = write_tmp(name, &format!("2\nframe 0\nC 0 0 0\nC 1.4 0 0\n{tail}"));
            let (traj, warnings) = read_xyz(&path).unwrap();
            assert_eq!(traj.n_frames(), 1, "{name}");
            assert_eq!(warnings.len(), 1, "{name}");
            assert!(warnings[0].line == Some(5) && warnings[0].message.contains("frame 1"), "{name}: {:?}", warnings[0]);
        }
        // A bad atom count names its frame and line, as extxyz does (review 2026-11-06 A2-16)
        let path = write_tmp("bad_count.xyz", "2\nf0\nC 0 0 0\nC 1 0 0\ntwo\nf1\n");
        let err = format!("{:#}", read_xyz(&path).unwrap_err());
        assert!(err.contains("frame 1, line 5"), "{err}");
        // An incomplete middle frame is still an error
        let path = write_tmp("trunc_middle.xyz", "2\nf0\nC 0 0 0\n2\nf1\nC 0 0 0\nC 1 0 0\n");
        assert!(read_xyz(&path).is_err());
        // A bad number on a line that is not the last is a bad file, named by line (scan B-2)
        let path = write_tmp("bad_number.xyz", "2\nf0\nC 0 0 0\nC 1 0 -\n2\nf1\nC 0 0 0\nC 1 0 0\n");
        let err = format!("{:#}", read_xyz(&path).unwrap_err());
        assert!(err.contains("line 4: invalid z"), "{err}");
        // The only frame cut off leaves nothing: an error, not an empty trajectory
        let path = write_tmp("trunc_only.xyz", "2\nf0\nC 0 0 0\nC 1 0 -");
        let err = format!("{:#}", read_xyz(&path).unwrap_err());
        assert!(err.contains("only frame"), "{err}");
    }

    /// An atomic number in the first column is an element, as ASE reads it.
    #[test]
    fn test_atomic_number_column() {
        let path = write_tmp("znum.xyz", "2\n\n8 0 0 0\n1 0.96 0 0\n");
        let frame = read_xyz(&path).unwrap().0.frames.remove(0);
        assert_eq!(frame.atom(0).element, "O");
        assert_eq!(frame.atom(1).element, "H");
        let path = write_tmp("znum_bad.xyz", "1\n\n200 0 0 0\n");
        assert!(format!("{:#}", read_xyz(&path).unwrap_err()).contains("atomic number 200"));
        // Past u8 or negative: still a number, not an element named "300" (review 2026-12-10 F2-G7)
        for z in ["300", "-1"] {
            let path = write_tmp("znum_wide.xyz", &format!("1\n\n{z} 0 0 0\n"));
            let err = format!("{:#}", read_xyz(&path).unwrap_err());
            assert!(err.contains(&format!("atomic number {z}")), "{z}: {err}");
        }
    }
}
