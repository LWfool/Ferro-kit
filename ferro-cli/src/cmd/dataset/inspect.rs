//! Diagnostic products for one collected AIMD run.
//!
//! `ferro dataset collect --type inspect` writes three files into a
//! `ferro_inspect/` folder **inside** the AIMD directory, so each run keeps its
//! own diagnostics next to the output that produced them — CP2K logs are very
//! often all called `total.out` and are told apart only by their directory.
//!
//! The three are a trajectory to look at, the last structure to carry on from,
//! and one table of the per-frame scalars that say whether the run was healthy.
//! Nothing here is part of a dataset: no npy is written on this path.

use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use ferro_core::Table;
use ferro_analysis::ml::dataset::frame_table;
use ferro_core::Trajectory;
use ferro_io::{write_numbered, write_table, AimdFormat, Format, LammpsUnits, TableFormat, WriteOptions};

/// The folder the three products go into, inside the AIMD directory.
///
/// Prefixed because it is created in the user's own data directory rather than
/// under `-o`: a bare `inspect/` gives nobody a way to tell, three months later,
/// what put it there or whether it is safe to delete.
pub const DIR_NAME: &str = "ferro_inspect";

/// Writes the trajectory, the last structure and the per-frame table.
///
/// `sources` names the file each frame came from, one entry per frame; `collect`
/// stitches restart segments, and that column plus the step numbers are what make
/// a seam — or a doubled run — visible. `format` is the reader the frames came
/// through.
pub fn write_all(
    traj: &Trajectory,
    format: AimdFormat,
    dir: &Path,
    name: &str,
    sources: &[String],
) -> Result<(Vec<PathBuf>, usize)> {
    // `collect_group` has checked `dir` with ensure_writable before reading any input
    std::fs::create_dir_all(dir)
        .with_context(|| format!("cannot create {}", dir.display()))?;

    // Through write_numbered, as convert writes: its notes (a dropped site label, a slab's pbc
    // lost in LAMMPS data) reach the user here too (review of e06563d). The format is given, not
    // taken from the name: a run directory named `poscar_300K` would make the name a POSCAR one
    let write = |t: &Trajectory, path: &Path, format, units| -> Result<()> {
        let opts = WriteOptions { units, drop_partial: false };
        let mut made = write_numbered(t, path, format, &opts, &[])?;
        // A note ends with its advice, `; write extxyz ...` (format.rs, write_numbered); the dump
        // and data are fixed here, so only the fact is kept
        for n in &mut made.warnings {
            if let Some(i) = n.message.find("; write extxyz") {
                n.message.truncate(i);
            }
        }
        crate::report::notices(path, &made.warnings);
        Ok(())
    };
    let trj = dir.join(format!("{name}.lammpstrj"));
    write(traj, &trj, Format::LammpsDump, Some(LammpsUnits::Metal))?;

    // The last frame, not frame 0: frame 0 is the starting structure fed to CP2K, which the
    // user already has; the last one is what this AIMD made, the one to go on from
    let data = dir.join(format!("{name}.data"));
    let last = Trajectory::from_frame(
        traj.last().context("the trajectory has no frame")?.clone(),
    );
    write(&last, &data, Format::LammpsData, None)?;

    let info = dir.join(format!("{name}_info.csv"));
    let (table, n_errors) = info_table(traj, format, sources, &info);
    write_table(&table, &info, TableFormat::Csv)?;

    Ok((vec![trj, data, info], n_errors))
}

/// The per-frame table, plus the note a vasprun.xml run needs. An atom with no mass
/// leaves the density empty and is reported as an error (review A-3).
///
/// vasprun.xml has no temperature field, so the column is derived; without saying
/// so, the same run read from another file gives numbers nobody can explain.
/// Decided by the reader the frames came through, not by a metadata string, which
/// no reader ever set to "vasprun.xml" (review B4).
///
/// The errors are counted back to `collect`, which exits 1 on them as `info` does for the
/// same missing mass; they used to be printed with exit code 0 (review 2026-10-30 A5-M5).
fn info_table(traj: &Trajectory, format: AimdFormat, sources: &[String], dest: &Path) -> (Table, usize) {
    let (mut t, errors) = frame_table(traj, sources);
    for e in &errors {
        crate::report::error(dest.display(), e);
    }
    if format == AimdFormat::VaspXml && traj.frames.iter().any(|f| f.temperature.is_some()) {
        t.meta_line(
            "note: temperature is derived from the ionic kinetic energy \
             (T = 2*E_kin/(3N*k_B)); vasprun.xml does not print it"
                .to_string(),
        );
    }
    (t, errors.len())
}

#[cfg(test)]
mod tests {
    use super::*;
    use ferro_core::{Atom, Cell, Frame};
    use nalgebra::Vector3;

    fn traj_of(temps: &[Option<f64>], steps: &[Option<i64>]) -> Trajectory {
        let mut t = Trajectory::new();
        for (i, (temp, step)) in temps.iter().zip(steps).enumerate() {
            let cell = Cell::from_lengths_angles(10.0, 10.0, 10.0, 90.0, 90.0, 90.0).unwrap();
            let mut f = Frame::with_cell(cell, [true; 3]);
            f.add_atom(Atom::new("Si", Vector3::new(0.0, 0.0, 0.0)));
            f.add_atom(Atom::new("O", Vector3::new(1.0, 1.0, 1.0)));
            f.energy = Some(-10.0 - i as f64);
            f.temperature = *temp;
            f.step = *step;
            t.add_frame(f);
        }
        t
    }

    /// The derived-temperature note is shown for vasprun.xml and only for it.
    #[test]
    fn the_vasprun_temperature_note_follows_the_reader() {
        let traj = traj_of(&[Some(300.0), Some(310.0)], &[None, None]);
        let note = |f| info_table(&traj, f, &["a".into(), "a".into()], Path::new("info.csv")).0.meta.join("\n");
        assert!(note(AimdFormat::VaspXml).contains("derived from the ionic kinetic energy"));
        assert!(!note(AimdFormat::VaspOutcar).contains("derived"));
    }

    /// An atom with no mass is counted, so `collect --type inspect` exits 1 as `info` does
    /// (review 2026-10-30 A5-M5).
    #[test]
    fn missing_masses_are_counted() {
        let mut traj = traj_of(&[None], &[None]);
        let dest = Path::new("info.csv");
        assert_eq!(info_table(&traj, AimdFormat::Cp2kMd, &["a".into()], dest).1, 0);
        traj.frames[0].add_atom(Atom::new("Xx", Vector3::new(2.0, 2.0, 2.0)));
        assert_eq!(info_table(&traj, AimdFormat::Cp2kMd, &["a".into()], dest).1, 1);
    }
}
