//! File writer modules.

pub mod xyz;
pub mod pdb;
pub mod cif;
pub mod vasp;
pub mod extxyz;
pub mod lammps_data;
pub mod lammps_dump;
pub mod qe;
pub mod cp2k;
pub mod cube;
pub mod table;
pub mod deepmd;

pub use xyz::write_xyz;
pub use pdb::write_pdb;
pub use cif::write_cif;
pub use vasp::{write_poscar, poscar_string};
pub use extxyz::{write_extxyz_with, StressKey};
pub use lammps_data::write_lammps_data;
pub use lammps_dump::{dump_name, write_lammps_dump};
pub use qe::qe_structure_cards;
pub use cp2k::cp2k_structure_sections;
pub use cube::write_cube;
pub use table::{write_table, TableFormat};
pub use deepmd::{set_bounds, write_deepmd_npy, write_deepmd_npy_bounds, write_deepmd_npy_sets};

use ferro_core::{AtomRef, Frame, Trajectory};
use std::path::{Path, PathBuf};

/// The one frame a single-structure format (POSCAR, CIF, LAMMPS data) holds.
///
/// Several frames are an error rather than "write the first": the rest would vanish
/// with a success status. Callers wanting one file per frame split first, naming the
/// files with [`indexed_path`].
pub(crate) fn single_frame<'a>(trajectory: &'a Trajectory, format: &str) -> anyhow::Result<&'a Frame> {
    match trajectory.n_frames() {
        0 => anyhow::bail!("trajectory is empty"),
        1 => Ok(&trajectory.frames[0]),
        n => anyhow::bail!(
            "{format} holds one structure but the trajectory has {n} frames; \
             write one file per frame or select a frame first"
        ),
    }
}

/// Whether to write a per-atom column (charge, magnetic moment) of `frame`, whose atoms
/// carry it when `has` says so; counted here, not by each writer (review 2026-12-09 E3-7).
///
/// None: no column. All: the column. Some but not all is an error, unless
/// `drop_partial`, which leaves the column out: filling the gaps with 0 (as the
/// writers used to) passes "not known" off as "measured 0". Shared by the extxyz,
/// LAMMPS dump and LAMMPS data writers.
pub(crate) fn partial_column(
    name: &str,
    frame: &Frame,
    has: impl Fn(&AtomRef) -> bool,
    frame_no: usize,
    drop_partial: bool,
) -> anyhow::Result<bool> {
    let (with, n) = (frame.atoms().filter(|a| has(a)).count(), frame.n_atoms());
    if with == 0 || with == n {
        return Ok(with > 0);
    }
    if drop_partial {
        return Ok(false);
    }
    anyhow::bail!(
        "frame {frame_no}: {with} of {n} atoms have a {name}, the rest none; refusing to write \
         0 for the missing ones (CLI: --drop-partial, Python: drop_partial=True leaves the \
         column out)"
    )
}

/// The one mass the atoms of `elem` share, for a format with one mass per element (QE
/// species, LAMMPS data type); `why` ends the error. Masses spread over more than
/// `SAME_MASS_TOL` are refused: the spread over all atoms, not each against the first, which
/// lets three masses be twice the tolerance apart. A non-finite mass is refused too, as it
/// passes every comparison. Shared by the QE and LAMMPS data writers (review 2026-11-13 C7-4).
pub(crate) fn one_mass(elem: &str, masses: &[f64], why: &str) -> anyhow::Result<f64> {
    if let Some(m) = masses.iter().find(|m| !m.is_finite()) {
        anyhow::bail!("element {elem}: mass {m} is not a finite number");
    }
    let (lo, hi) = masses.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &m| (lo.min(m), hi.max(m)));
    if hi - lo > crate::SAME_MASS_TOL {
        anyhow::bail!("atoms of element {elem} carry different masses ({lo} and {hi}); {why}");
    }
    Ok(masses[0])
}

/// `text` for a header line of its own (an xyz comment, a POSCAR comment, a LAMMPS data
/// title, a PDB HEADER): a line break in it would end the line early and shift every fixed
/// line after it. Only a title set by hand (Python) can hold one: a reader takes a title from
/// one line. Shared by those four writers (review 2026-12-10 F3-G4).
pub(crate) fn header_line<'a>(what: &str, text: &'a str) -> anyhow::Result<&'a str> {
    anyhow::ensure!(!text.contains(['\n', '\r']), "{what} {text:?} holds a line break; it is written as one line");
    Ok(text)
}

/// Zero-padded width for frame indices, at least 4 so `ls` sorts the products in
/// frame order.
pub(crate) fn index_width(max_index: usize) -> usize {
    max_index.to_string().len().max(4)
}

/// Inserts `_<frame index>` before the extension: `out.vasp` -> `out_0010.vasp`,
/// and `POSCAR` -> `POSCAR_0010`.
///
/// The number goes before the extension so the product keeps the extension its
/// format is detected by; extension-less VASP names keep their POSCAR prefix, which
/// is what detects them.
pub(crate) fn indexed_path(base: &Path, frame_idx: usize, width: usize) -> PathBuf {
    let stem = base.file_stem().and_then(|s| s.to_str()).unwrap_or("frame");
    let mut name = format!("{stem}_{frame_idx:0width$}");
    if let Some(ext) = base.extension().and_then(|e| e.to_str()) {
        name.push('.');
        name.push_str(ext);
    }
    base.with_file_name(name)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ferro_core::{Atom, Cell, Frame, Trajectory};
    use nalgebra::Vector3;

    /// A singular cell is refused before the file is created: the fractional conversion
    /// used to fail mid-file and leave half of it behind (review 2026-10-30 A1-L9).
    #[test]
    fn a_singular_cell_is_refused_before_the_file_is_created() {
        let flat = Cell::from_matrix(nalgebra::Matrix3::new(3.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.0, 0.0));
        let mut frame = Frame::with_cell(flat, [true; 3]);
        frame.add_atom(Atom::new("Fe", Vector3::zeros()));
        let traj = Trajectory::from_frame(frame);
        let dir = crate::testutil::fresh_dir("ferro_singular");
        type Writer = fn(&Trajectory, &std::path::Path) -> anyhow::Result<()>;
        let writers: [(&str, Writer); 3] = [
            ("x.cif", write_cif),
            ("x.data", |t, p| write_lammps_data(t, p, false)),
            ("x.dump", |t, p| write_lammps_dump(t, p, None, false)),
        ];
        for (name, write) in writers {
            let path = dir.join(name);
            let err = format!("{:#}", write(&traj, &path).unwrap_err());
            assert!(err.contains("singular"), "{name}: {err}");
            assert!(!path.exists(), "{name}: file left behind");
        }
    }

    /// Review 2026-12-10 F3-G4: a title holding a line break is refused before the file is
    /// created; written, it split the comment / header line and shifted every line after it
    #[test]
    fn a_title_with_a_line_break_is_refused_before_the_file_is_created() {
        let cell = Cell::from_lengths_angles(3.0, 3.0, 3.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("Fe", Vector3::zeros()));
        let dir = crate::testutil::fresh_dir("ferro_title_break");
        type Writer = fn(&Trajectory, &std::path::Path) -> anyhow::Result<()>;
        let writers: [(&str, Writer); 4] = [
            ("x.xyz", write_xyz),
            ("POSCAR", write_poscar),
            ("x.data", |t, p| write_lammps_data(t, p, false)),
            ("x.pdb", write_pdb),
        ];
        for title in ["two\nlines", "two\rlines"] {
            let mut traj = Trajectory::from_frame(frame.clone());
            traj.metadata.title = Some(title.to_string());
            for (name, write) in writers {
                let path = dir.join(name);
                let err = format!("{:#}", write(&traj, &path).unwrap_err());
                assert!(err.contains("line break"), "{name}: {err}");
                assert!(!path.exists(), "{name}: file left behind");
            }
        }
    }

    /// POSCAR, CIF and LAMMPS data hold one structure: several frames are refused
    /// (before any file is created) instead of silently writing the first one.
    #[test]
    fn single_structure_writers_refuse_several_frames() {
        let cell = Cell::from_lengths_angles(3.0, 3.0, 3.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("Fe", Vector3::zeros()));
        let mut traj = Trajectory::from_frame(frame.clone());
        traj.add_frame(frame);

        let dir = crate::testutil::fresh_dir("ferro_single");
        type Writer = fn(&Trajectory, &std::path::Path) -> anyhow::Result<()>;
        let writers: [(&str, Writer); 3] = [
            ("x.vasp", write_poscar),
            ("x.cif", write_cif),
            ("x.data", |t, p| write_lammps_data(t, p, false)),
        ];
        for (name, write) in writers {
            let path = dir.join(name);
            let err = write(&traj, &path).unwrap_err().to_string();
            assert!(err.contains("2 frames"), "{name}: {err}");
            assert!(!path.exists(), "{name}: a refused write must not leave a file");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The readers of these formats refuse `fe`, so their writers put an element in symbol
    /// case: what ferro writes it reads back, and `fe` next to `Fe` becomes one element
    /// (review of 30a3cd6)
    #[test]
    fn writers_put_an_element_in_symbol_case() {
        let cell = Cell::from_lengths_angles(5.0, 5.0, 5.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("fe", Vector3::zeros()));
        frame.add_atom(Atom::new("Fe", Vector3::new(1.0, 0.0, 0.0)));
        frame.add_atom(Atom::new("O", Vector3::new(2.0, 0.0, 0.0)));
        let traj = Trajectory::from_frame(frame);
        let dir = crate::testutil::fresh_dir("ferro_symbol_case");

        let p = dir.join("x.xyz");
        write_xyz(&traj, &p).unwrap();
        let mut back = vec![("xyz", crate::readers::read_xyz(&p).unwrap().0)];
        let p = dir.join("x.extxyz");
        write_extxyz_with(&traj, &p, StressKey::Stress, false).unwrap();
        back.push(("extxyz", crate::readers::read_extxyz(&p).unwrap().0));
        let p = dir.join("POSCAR");
        write_poscar(&traj, &p).unwrap();
        assert!(std::fs::read_to_string(&p).unwrap().contains("  Fe   O\n"), "one Fe group");
        back.push(("POSCAR", crate::readers::read_poscar(&p).unwrap().0));
        let p = dir.join("x.dump");
        write_lammps_dump(&traj, &p, None, false).unwrap();
        back.push(("dump", crate::readers::read_lammps_dump(&p, Some(crate::LammpsUnits::Metal)).unwrap().0));
        let p = dir.join("deepmd");
        write_deepmd_npy(&traj, &p).unwrap();
        assert_eq!(std::fs::read_to_string(p.join("type_map.raw")).unwrap(), "O\nFe\n");
        back.push(("deepmd", crate::readers::read_deepmd_npy(&p).unwrap().0));

        for (name, t) in back {
            let mut elements: Vec<&str> = t.frames[0].atoms().map(|a| a.element).collect();
            elements.sort();
            assert_eq!(elements, ["Fe", "Fe", "O"], "{name}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn indexed_path_keeps_the_name_its_format_is_detected_by() {
        // Extension formats: the index goes before the extension, which must survive
        assert_eq!(indexed_path(Path::new("out.lmp"), 10, 4), PathBuf::from("out_0010.lmp"));
        // POSCAR has no extension and is detected by its prefix: the index is appended
        assert_eq!(indexed_path(Path::new("POSCAR"), 2, 4), PathBuf::from("POSCAR_0002"));
        // The directory part is kept as written
        assert_eq!(
            indexed_path(Path::new("runs/700K/conf.lmp"), 7, 4),
            PathBuf::from("runs/700K/conf_0007.lmp")
        );
    }

    /// Indices are padded to at least 4 digits, or `ls` puts frame 10 before frame 2
    #[test]
    fn index_width_pads_for_ls_ordering() {
        assert_eq!(index_width(9), 4);
        assert_eq!(index_width(9999), 4);
        assert_eq!(index_width(10000), 5);
        let w = index_width(12345);
        assert_eq!(indexed_path(Path::new("a.xyz"), 7, w), PathBuf::from("a_00007.xyz"));
    }

    /// A charge on some atoms only used to have the rest written as 0 by extxyz, the
    /// dump and LAMMPS data alike. Refused, nothing written; `drop_partial` leaves the
    /// column out (data: every charge 0).
    #[test]
    fn partial_charge_is_refused_unless_dropped() {
        use crate::{write, WriteOptions};
        let cell = Cell::from_lengths_angles(5.0, 5.0, 5.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        let mut na = Atom::new("Na", Vector3::zeros());
        na.charge = Some(1.0);
        frame.add_atom(na);
        frame.add_atom(Atom::new("O", Vector3::new(2.0, 0.0, 0.0)));
        let traj = Trajectory::from_frame(frame);
        let dir = crate::testutil::fresh_dir("ferro_partial");
        for name in ["x.extxyz", "x.lammpstrj", "x.data"] {
            let path = dir.join(name);
            let _ = std::fs::remove_file(&path);
            let err = write(&traj, &path, &WriteOptions::default()).unwrap_err().to_string();
            assert!(err.contains("1 of 2 atoms have a charge"), "{name}: {err}");
            assert!(!path.exists(), "{name}: nothing is written on refusal");
            let opts = WriteOptions { drop_partial: true, ..Default::default() };
            write(&traj, &path, &opts).unwrap();
            let text = std::fs::read_to_string(&path).unwrap();
            match name {
                "x.extxyz" => assert!(!text.contains("charges"), "{text}"),
                "x.lammpstrj" => assert!(!text.contains(" q"), "{text}"),
                _ => assert!(text.lines().filter(|l| l.split_whitespace().count() == 7)
                                 .all(|l| l.split_whitespace().nth(3) == Some("0.0000000000")), "{text}"),
            }
        }
    }

    /// LAMMPS refuses a box whose tilt exceeds half the edge it leans along (`read_data`:
    /// "Triclinic box skew is too large"). A strongly skewed cell is written as the same
    /// lattice on a reduced basis, with the atoms where they were.
    #[test]
    fn strongly_skewed_cell_is_written_with_reduced_tilts() {
        use crate::{read, write, ReadOptions, WriteOptions};
        let cell = Cell::from_lengths_angles(4.0, 4.0, 6.0, 60.0, 75.0, 30.0).unwrap();
        let mut frame = Frame::with_cell(cell.clone(), [true; 3]);
        frame.add_atom(Atom::new("Si", cell.fractional_to_cartesian(Vector3::new(0.1, 0.2, 0.3))));
        frame.add_atom(Atom::new("O", cell.fractional_to_cartesian(Vector3::new(0.6, 0.7, 0.9))));
        let traj = Trajectory::from_frame(frame.clone());
        let dir = crate::testutil::fresh_dir("ferro_skew");
        for name in ["x.data", "x.lammpstrj"] {
            let path = dir.join(name);
            write(&traj, &path, &WriteOptions::default()).unwrap();
            let opts = ReadOptions { atom_style: Some(crate::AtomStyle::Full), ..Default::default() };
            let back = read(&path, &opts).unwrap().0.frames.remove(0);
            let m = back.cell.as_ref().unwrap().matrix;
            let (lx, ly) = (m[(0, 0)], m[(1, 1)]);
            let (xy, xz, yz) = (m[(1, 0)], m[(2, 0)], m[(2, 1)]);
            let eps = 1e-9;
            assert!(xy.abs() <= lx / 2.0 + eps && xz.abs() <= lx / 2.0 + eps && yz.abs() <= ly / 2.0 + eps,
                    "{name}: tilts {xy} {xz} {yz} for lx {lx}, ly {ly}");
            // The same lattice: each new vector is an integer combination of the old ones
            for r in 0..3 {
                let f = cell.cartesian_to_fractional(m.row(r).transpose()).unwrap();
                assert!(f.iter().all(|x| (x - x.round()).abs() < 1e-9), "{name}: row {r} is {f:?}");
            }
            assert!((back.cell.as_ref().unwrap().volume() - cell.volume()).abs() < 1e-9, "{name}");
            for (a, b) in back.positions().iter().zip(frame.positions()) {
                assert!((a - b).norm() < 1e-8, "{name}: {a:?} vs {b:?}");
            }
        }
    }
    /// A tilt of exactly half the edge is within what LAMMPS takes and is kept: a hexagonal
    /// cell stays gamma = 120 deg instead of flipping to 60 deg (review 2026-11-13 C2-3)
    #[test]
    fn a_tilt_of_exactly_half_the_edge_is_kept() {
        use crate::{read, write, ReadOptions, WriteOptions};
        // xy exactly -lx/2, as a data file writes it (from_lengths_angles lands a hair inside),
        // and a hair past it, which LAMMPS (|t/l| > 0.5 strictly) would refuse if written as is
        let h = 3.0 * 3f64.sqrt() / 2.0;
        for xy in [-1.5, -1.5 * (1.0 + 5e-10)] {
            let cell = Cell::from_matrix(nalgebra::Matrix3::new(3.0, 0.0, 0.0, xy, h, 0.0, 0.0, 0.0, 5.0));
            let mut frame = Frame::with_cell(cell, [true; 3]);
            frame.add_atom(Atom::new("Si", Vector3::new(0.5, 0.5, 0.5)));
            let traj = Trajectory::from_frame(frame);
            let dir = crate::testutil::fresh_dir("ferro_hex");
            for name in ["x.data", "x.lammpstrj"] {
                let path = dir.join(name);
                write(&traj, &path, &WriteOptions::default()).unwrap();
                let opts = ReadOptions { atom_style: Some(crate::AtomStyle::Full), ..Default::default() };
                let back = read(&path, &opts).unwrap().0.frames.remove(0);
                let c = back.cell.as_ref().unwrap();
                let gamma = c.angles()[2];
                assert!((gamma - 120.0).abs() < 1e-6, "{name} xy {xy}: gamma {gamma}");
                assert!(c.matrix[(1, 0)].abs() <= c.matrix[(0, 0)] / 2.0, "{name} xy {xy}: {}", c.matrix[(1, 0)]);
            }
        }
    }
}
