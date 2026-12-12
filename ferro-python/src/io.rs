//! File read / write bindings, through the format table of `ferro_io::format`
//! (the same one `ferro convert` uses).

use std::path::{Path, PathBuf};

use ferro_io::{AtomStyle, Format, LammpsUnits, ReadOptionMisfit, ReadOptions, read_aimd, TableFormat};
use ferro_core::Table;
use pyo3::prelude::*;

use crate::pyerr;
use crate::types::PyTrajectory;

/// Raises each reader notice as a `ferro.FerroWarning` / `ferro.FerroNote`, the channel a
/// Python caller filters and captures; the Rust readers never print.
///
/// The text starts with `source[:line]: `, so the same notice from two files is two warnings:
/// Python shows a warning once per (text, category, caller line), and without the path a
/// loop over several files showed only the first (scan E-12). `source`, `line` and `detail`
/// ride on the instance for ferro-py's `_show_warning`, which renders the CLI's layout.
fn emit_warnings(py: Python<'_>, source: &str, notices: &[ferro_io::Notice]) -> PyResult<()> {
    let warn = py.import("warnings")?.getattr("warn")?;
    for n in notices {
        let category = match n.level {
            ferro_io::Level::Note => py.get_type::<crate::FerroNote>(),
            ferro_io::Level::Warning => py.get_type::<crate::FerroWarning>(),
        };
        let place = match n.line {
            Some(l) => format!("{source}:{l}"),
            None => source.to_string(),
        };
        let w = category.call1((format!("{place}: {}", n.message),))?;
        w.setattr("source", source)?;
        w.setattr("line", n.line)?;
        w.setattr("detail", &n.message)?;
        // stacklevel 1 is the Python line that called into ferro: there is no Python frame here
        warn.call1((w, py.None(), 1))?;
    }
    Ok(())
}

fn parse_units(units: Option<&str>) -> PyResult<Option<LammpsUnits>> {
    units.map(|u| u.parse::<LammpsUnits>().map_err(pyerr)).transpose()
}

fn parse_atom_style(atom_style: Option<&str>) -> PyResult<Option<AtomStyle>> {
    atom_style.map(|s| s.parse::<AtomStyle>().map_err(pyerr)).transpose()
}

/// Checks `units` / `atom_style` / `format` as `read` does, for `ferro-py` to call before reading the
/// first file: a typo is reported at once, not after a long trajectory has been read. With `paths`,
/// also what `read` checks per file: `type_map` on anything but a dump, a LAMMPS data file without
/// `atom_style` (review 2026-11-22 D7-5: the third file's mistake waited for two reads). `cli`
/// words those two as `ferro-py`'s flags, the way the Rust CLI does (review of a38afd8).
#[pyfunction]
#[pyo3(name = "_check_read_options",
       signature = (units = None, atom_style = None, format = None, paths = Vec::new(), type_map = None, cli = false))]
fn check_read_options(
    units: Option<&str>,
    atom_style: Option<&str>,
    format: Option<&str>,
    paths: Vec<String>,
    type_map: Option<std::collections::BTreeMap<u32, String>>,
    cli: bool,
) -> PyResult<()> {
    parse_units(units)?;
    parse_atom_style(atom_style)?;
    let given = format.map(Format::from_label).transpose().map_err(pyerr)?;
    for path in &paths {
        check_fits(Path::new(path), given, type_map.is_some(), atom_style, if cli { Wording::Cli } else { Wording::Python })?;
    }
    Ok(())
}

/// Whose names an error uses for the options: a Python call's keywords, or the `ferro-py`
/// command line's flags. A bare `bool` at the call sites read as nothing (review 2026-12-09 E7-9).
#[derive(Clone, Copy, PartialEq)]
enum Wording {
    Python,
    Cli,
}

/// The options that do not fit `path`, the format `given` or else the one its name declares;
/// the Rust CLI's `io_dispatch::check_read_args`, in the words `wording` names.
fn check_fits(path: &Path, given: Option<Format>, type_map: bool, atom_style: Option<&str>, wording: Wording) -> PyResult<()> {
    let by_name = given.or_else(|| Format::from_name(path));
    match ReadOptionMisfit::of(by_name, type_map, atom_style.is_some()) {
        Some(ReadOptionMisfit::TypeMapNotDump) => {
            let name = match wording { Wording::Cli => "--type-map", Wording::Python => "type_map" };
            Err(pyerr(format!("{name} applies to LAMMPS dump input only, not {}", path.display())))
        }
        Some(ReadOptionMisfit::NoAtomStyle) => {
            let how = match wording {
                Wording::Cli => "give its atom style with --atom-style atomic|charge|full",
                Wording::Python => "pass atom_style='atomic', 'charge' or 'full'",
            };
            Err(pyerr(format!("{} is a LAMMPS data file: {how}", path.display())))
        }
        None => Ok(()),
    }
}

/// The frame-selection checks of `Trajectory.frame_indices` that need no trajectory.
#[pyfunction]
#[pyo3(name = "_check_selection", signature = (start = None, end = None, stride = None, number = None))]
fn check_selection(
    start: Option<usize>,
    end: Option<usize>,
    stride: Option<usize>,
    number: Option<usize>,
) -> PyResult<()> {
    crate::types::check_selection(start, end, stride, number)
}

/// Reads a structure / trajectory file, recognising its format as `ferro convert` does.
///
/// Recognised by name the way `ferro convert` recognises it: the same table, which
/// `ferro convert -h` prints (not copied here, where it drifted, review 2026-10-30 A6-L3).
/// A file whose name says nothing (OUTCAR, vasprun.xml, a CP2K / pw.x `.out`) is read by its
/// program banner, dropping unconverged frames; a directory holding `type.raw` is a DeePMD
/// system. What the reader noticed (a
/// dropped frame, a site-label split) arrives as `ferro.FerroWarning` / `ferro.FerroNote`
/// (both `UserWarning`s), the path at the front of the text.
///
/// A LAMMPS dump with velocity / force columns needs `units` ("real" / "metal"): the
/// dump does not record them unless it carries `ITEM: UNITS`, and they are never guessed.
/// LAMMPS data needs `atom_style` ("atomic" / "charge" / "full"), never guessed from the
/// comment or the column count. A dump without an element column takes `type_map`
/// (`{1: "Zr", 2: "O"}`), the same function as the CLI's `--type-map`.
///
/// `format` reads the file as that format whatever its name and content, with the
/// names of the CLI's `--format-in`: "qe/in", "vasp/outcar", "lammps/dump", ...
#[pyfunction]
#[pyo3(signature = (path, units = None, atom_style = None, type_map = None, format = None))]
fn read(
    py: Python<'_>,
    path: PathBuf,
    units: Option<&str>,
    atom_style: Option<&str>,
    type_map: Option<std::collections::BTreeMap<u32, String>>,
    format: Option<&str>,
) -> PyResult<PyTrajectory> {
    let given = format.map(Format::from_label).transpose().map_err(pyerr)?;
    // Checked before reading, in Python's own words: the parameters are what is wrong
    check_fits(&path, given, type_map.is_some(), atom_style, Wording::Python)?;
    let options = ReadOptions {
        units: parse_units(units)?,
        atom_style: parse_atom_style(atom_style)?,
        type_map: type_map.map(|m| m.into_iter().collect()),
    };
    // Reading is the long part; other Python threads run meanwhile
    let (traj, report) = py.detach(|| match given {
        Some(f) => ferro_io::read_as(&path, f, &options),
        None => ferro_io::read(&path, &options),
    }).map_err(pyerr)?;
    emit_warnings(py, &path.to_string_lossy(), &report.warnings)?;
    Ok(PyTrajectory::new(traj))
}

/// Writes a trajectory to `path` in `format`, an extension as for `ferro convert --format-out`
/// ("cif", "vasp", "extxyz", ...).
///
/// Without `format`, the format comes from `path`: its extension, else a POSCAR / CONTCAR
/// prefix (`"POSCAR"`), else an error; given, `format` wins over whatever `path` says
/// (user decision 2026-12-09).
/// xyz, extxyz, pdb, lammpstrj/dump hold a whole trajectory; cif, vasp/poscar/pos
/// and data/lmp/lammps hold one structure, so several frames go to one file each,
/// numbered by frame (`conf.cif` -> `conf_0000.cif`, ...). xyz stores no cell: a frame
/// with a periodic cell gets a FerroNote that it is dropped. The inputs and
/// program outputs are read-only. A trajectory with velocities / forces written to a
/// dump needs `units` ("real" / "metal"). A charge / magnetic-moment column that only
/// some atoms of a frame carry is an error, never filled with 0; `drop_partial=True`
/// leaves it out (LAMMPS data, whose charge column is mandatory, then writes 0 for all).
#[pyfunction]
#[pyo3(signature = (traj, path, format = None, units = None, drop_partial = false))]
fn write(
    py: Python<'_>,
    traj: &PyTrajectory,
    path: PathBuf,
    format: Option<&str>,
    units: Option<&str>,
    drop_partial: bool,
) -> PyResult<()> {
    let opts = ferro_io::WriteOptions { units: parse_units(units)?, drop_partial };
    let report = match format {
        Some(f) => {
            let fmt = Format::for_extension(f).map_err(pyerr)?;
            py.detach(|| ferro_io::write_numbered(&traj.inner, &path, fmt, &opts, None))
        }
        None => py.detach(|| ferro_io::write(&traj.inner, &path, &opts)),
    }.map_err(pyerr)?;
    emit_warnings(py, &path.to_string_lossy(), &report.warnings)
}

/// Reads a calculation output (VASP OUTCAR / vasprun.xml, CP2K single-point and MD
/// output, pw.x output), identifying the program by content, as `ferro dataset collect`
/// does. Returns `(Trajectory, stats)`: frames carry energy, forces and stress; frames
/// dropped for an unconverged SCF and the like are not in the trajectory, their counts
/// are in the stats (`scf_failed`, `incomplete`, ...). `version_note` says why the
/// program version deserves a second look (None when it does not), and `step_range` is the
/// `(first, last)` step number the file claims.
#[pyfunction]
fn read_output(py: Python<'_>, path: PathBuf) -> PyResult<(PyTrajectory, OutputStats)> {
    let (traj, s) = py.detach(|| read_aimd(&path)).map_err(pyerr)?;
    let stats = OutputStats {
        format: s.format.name(),
        version: s.version,
        version_note: s.version_note,
        step_range: s.steps,
        steps: s.n_steps,
        kept: s.n_kept,
        scf_failed: s.n_scf_failed,
        incomplete: s.n_incomplete,
        bad_composition: s.n_bad_composition,
        no_cell: s.n_no_cell,
        not_finite: s.n_not_finite,
        layout_drift: s.n_layout_drift,
        restarts: s.n_restarts,
    };
    Ok((PyTrajectory::new(traj), stats))
}

/// `read_output`'s stats, a dict in Python whose keys follow the fields: what the file is,
/// the step counts, then the steps dropped and why.
#[derive(IntoPyObject)]
struct OutputStats {
    format: &'static str,
    version: Option<String>,
    version_note: Option<String>,
    step_range: Option<(i64, i64)>,
    steps: usize,
    kept: usize,
    scf_failed: usize,
    incomplete: usize,
    bad_composition: usize,
    no_cell: usize,
    not_finite: usize,
    layout_drift: usize,
    restarts: usize,
}

/// Write a table in the format of ferro's other analysis products (`# ` metadata lines, a
/// header, the data; NaN is written as an empty field). `columns` is
/// `[(name, list of numbers or of strings)]`, all of the same length. A column of booleans
/// (Python's or numpy's) is refused.
#[pyfunction]
#[pyo3(signature = (path, columns, meta = Vec::new()))]
fn write_table(path: PathBuf, columns: Vec<(String, Bound<'_, PyAny>)>, meta: Vec<String>) -> PyResult<()> {
    let mut table = Table::new();
    for line in meta {
        table.meta_line(line);
    }
    for (name, values) in columns {
        // A str iterates by character and a generator is used up by the boolean check below:
        // both ended in "must be all numbers or all strings" (review 2026-12-10 F7-G3)
        if values.is_instance_of::<pyo3::types::PyString>() || values.hasattr("__next__")? {
            let kind = values.get_type().name()?;
            return Err(pyerr(format!("column {name}: give a list, tuple or array of values, not a {kind}")));
        }
        // A bool extracts as a number and was written as 1 / 0 (review 2026-11-22 D7-10). An
        // array (numpy, pandas) is judged once by its dtype; a list element by element, numpy's
        // bool scalar by its type name, as it is not a Python bool. A bool inside anything else
        // (a list of 0-d arrays, an object array) still goes through as a number
        let is_bool = |x: &Bound<'_, PyAny>| x.is_instance_of::<pyo3::types::PyBool>()
            || x.get_type().name().is_ok_and(|n| n.to_str().is_ok_and(|n| n == "bool" || n == "bool_"));
        let bools = match values.getattr("dtype") {
            Ok(dtype) => dtype.getattr("kind").is_ok_and(|k| k.extract::<String>().is_ok_and(|k| k == "b")),
            Err(_) => values.try_iter().is_ok_and(|mut it| it.any(|x| x.is_ok_and(|x| is_bool(&x)))),
        };
        if bools {
            return Err(pyerr(format!("column {name}: booleans are not written; give numbers or strings")));
        }
        if let Ok(v) = values.extract::<Vec<f64>>() {
            table.push_num(name, v);
        } else if let Ok(v) = values.extract::<Vec<String>>() {
            table.push_text(name, v);
        } else {
            return Err(pyerr(format!("column {name}: values must be all numbers or all strings")));
        }
    }
    ferro_io::write_table(&table, &path, TableFormat::Csv).map_err(pyerr)
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(read, m)?)?;
    m.add_function(wrap_pyfunction!(write, m)?)?;
    m.add_function(wrap_pyfunction!(read_output, m)?)?;
    m.add_function(wrap_pyfunction!(write_table, m)?)?;
    m.add_function(wrap_pyfunction!(check_read_options, m)?)?;
    m.add_function(wrap_pyfunction!(check_selection, m)?)?;
    Ok(())
}
