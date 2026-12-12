//! The CLI side of reading: the format itself is recognised by `ferro_io::Format`;
//! this file adds what is particular to the command line — errors that name the
//! flags, the reader warnings printed to stderr, and the help-page format matrix.

use std::path::Path;
use anyhow::{bail, Context, Result};
use ferro_core::{Frame, Trajectory};
use ferro_io::{Format, ReadEach, ReadOptionMisfit, ReadOptions};

use crate::args::common::ReadArgs;

/// `--format-out EXT`: the extension as products are named (no leading dot, lowercase) and
/// its format. Unknown formats fail here, before any directory is made or input read.
pub fn format_out(given: &str) -> Result<(String, Format)> {
    let ext = given.trim_start_matches('.').to_lowercase();
    let format = Format::for_extension(&ext).with_context(|| format!("--format-out {given}"))?;
    Ok((ext, format))
}

/// Fails when the reading options do not fit `path`: a LAMMPS data file with no
/// `--atom-style`, or `--type-map` on anything but a LAMMPS dump. The format is
/// `--format-in`'s when given, else the one the name declares.
///
/// The `Atoms` layout is not recoverable from the file: the `# style` comment is
/// optional and charge/molecular share a column count, so it is never guessed.
/// Batch commands call this on every input before reading the first one.
pub fn check_read_args(path: &Path, opts: &ReadArgs) -> Result<()> {
    let format = opts.format_in.or_else(|| Format::from_name(path));
    match ReadOptionMisfit::of(format, opts.type_map.is_some(), opts.atom_style.is_some()) {
        Some(ReadOptionMisfit::TypeMapNotDump) =>
            bail!("--type-map applies to LAMMPS dump input only, not {}", path.display()),
        Some(ReadOptionMisfit::NoAtomStyle) => bail!(
            "{} is a LAMMPS data file: give its atom style with --atom-style atomic|charge|full \
             (Ferro never guesses it from the Atoms comment or the column count)",
            path.display()
        ),
        None => Ok(()),
    }
}

/// Reads any supported file or DeePMD directory, printing what the reader noticed.
pub fn read_trajectory(path: &Path, opts: &ReadArgs) -> Result<Trajectory> {
    check_read_args(path, opts)?;
    let options = read_options(opts);
    let (traj, report) = match opts.format_in {
        Some(f) => ferro_io::read_as(path, f, &options)?,
        None => ferro_io::read(path, &options)?,
    };
    crate::report::notices(path, &report.warnings);
    Ok(traj)
}

/// [`read_trajectory`] frame by frame: each frame goes to `each` and is not kept
/// (`ferro_io::read_each`), and what the reader noticed is printed after the last.
pub fn read_frames(path: &Path, opts: &ReadArgs, each: impl FnMut(usize, &Frame) -> Result<()>) -> Result<ReadEach> {
    let summary = read_frames_quietly(path, opts, each)?;
    crate::report::notices(path, &summary.report.warnings);
    Ok(summary)
}

/// [`read_frames`] without printing what the reader noticed: for a file read more than once,
/// whose notices are printed once (`args::common::Frames`).
pub fn read_frames_quietly(path: &Path, opts: &ReadArgs, each: impl FnMut(usize, &Frame) -> Result<()>) -> Result<ReadEach> {
    check_read_args(path, opts)?;
    ferro_io::read_each(path, opts.format_in, &read_options(opts), each)
}

fn read_options(opts: &ReadArgs) -> ReadOptions {
    ReadOptions {
        units: opts.units,
        atom_style: opts.atom_style,
        type_map: opts.type_map.as_ref().map(|m| m.0.clone()),
    }
}

/// Returns the format matrix of `ferro convert`'s page: how each format is
/// recognised, its `--format-in` name(s), and the `--format-out` value that writes it.
///
/// The rows, the other `--format-out` values and the one-structure formats come from
/// `Format::ALL` and `Format::extensions`, so the matrix cannot drift from what is read
/// and written. Every format is read; the inputs and the program outputs are not
/// written, so their `--format-out` is `-`. The cell holds only what is typed after
/// `--format-out`: a mark beside it would be copied into the command line.
pub fn supported_formats() -> String {
    let mut rows = String::new();
    let (mut others, mut single) = (Vec::new(), Vec::new());
    for f in Format::ALL {
        // CP2K's two logs share a row and a name, and have a label each
        let labels: Vec<&str> = Format::LABELS.iter()
            .filter(|(_, g)| g.name() == f.name()).map(|(l, _)| *l).collect();
        let out = f.extension().unwrap_or("-");
        if let Some(ext) = f.extension() {
            others.extend_from_slice(&f.extensions()[1..]);
            if !f.multi_frame() {
                single.push(ext);
            }
        }
        rows.push_str(&format!("  {:<13}{:<34}{:<16}{out}\n", f.name(), f.detected_by(), labels.join(" ")));
    }
    let (others, single) = (others.join(", "), single.join(", "));
    format!(
        "  Format       Detected by                       --format-in     --format-out
  ---------------------------------------------------------------------------
{rows}
  The input format, first answer wins: --format-in; a directory holding
  type.raw is DeePMD; the extension, in any case; a POSCAR/CONTCAR prefix
  when the extension says nothing (POSCAR_x.cif is CIF); a name that says
  nothing (OUTCAR, vasprun.xml, .out) is read by its program banner,
  dropping frames whose SCF did not converge. Anything else is an error.
  A .xyz is plain XYZ even when it holds extended XYZ (a note says so):
  give --format-in extxyz to keep its cell.
  --format-out takes the value shown, in any case, or another extension of
  its row ({others}); never a name such as POSCAR.
  {single} hold one structure: a trajectory gives one file per frame
  (thin with --stride / --number). `-` = read-only; generate a CP2K / QE
  input with `ferro-py job -s cp2k|qe`."
    )
}


#[cfg(test)]
mod tests {
    use super::*;

    /// The reading rules the format table does not own: flag-named errors that fail
    /// before any file is read. Format recognition itself is tested in `ferro_io::format`.
    #[test]
    fn flag_errors_name_the_flag() {
        for name in ["t.data", "t.lmp", "T.LAMMPS"] {
            let err = check_read_args(Path::new(name), &ReadArgs::default()).unwrap_err().to_string();
            assert!(err.contains("--atom-style"), "{name}: {err}");
        }
        assert!(check_read_args(Path::new("t.lammpstrj"), &ReadArgs::default()).is_ok());
        assert!(check_read_args(Path::new("t.xyz"), &ReadArgs::default()).is_ok());

        let opts = ReadArgs { type_map: Some(crate::args::common::TypeMap(vec![(1, "P".into())])), ..Default::default() };
        assert!(check_read_args(Path::new("t.lammpstrj"), &opts).is_ok());
        let err = read_trajectory(Path::new("t.extxyz"), &opts).unwrap_err().to_string();
        assert!(err.contains("--type-map applies to LAMMPS dump input only"), "{err}");

        // --format-in overrides the name in both directions
        let data = ReadArgs { format_in: Some(Format::LammpsData), ..Default::default() };
        assert!(check_read_args(Path::new("t.txt"), &data).unwrap_err().to_string().contains("--atom-style"));
        let xyz = ReadArgs { format_in: Some(Format::Xyz), ..Default::default() };
        assert!(check_read_args(Path::new("t.data"), &xyz).is_ok());
    }

    #[test]
    fn the_matrix_lists_every_format_once() {
        let table = supported_formats();
        for f in Format::ALL {
            let rows = table.lines().filter(|l| l.trim_start().starts_with(f.name())
                && l.contains(&f.detected_by())).count();
            assert_eq!(rows, 1, "{f:?}\n{table}");
        }
    }
}
