//! The one table of file formats: how each is recognised, whether it can be
//! written, and whether it holds more than one frame.
//!
//! The CLI and the Python bindings both read and write through [`read`] and
//! [`write`], so a format added here is reachable from both, and the help-page
//! format matrix is generated from [`Format::ALL`] rather than written by hand.

use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use ferro_core::{ChargeGrid, Frame, Trajectory, TrajectoryMetadata};
use crate::Notice;

use crate::readers::{
    apply_type_map, check_type_map, is_extxyz, map_type, read_aimd_as, read_chgcar, read_cif, read_cp2k_inp,
    read_cube_as_chg, read_deepmd_npy, read_extxyz_into, read_lammps_data, read_lammps_dump_into,
    read_pdb, read_poscar, read_qe_input, read_xyz_into, sniff, AimdFormat, AimdStats,
    AtomStyle, LammpsUnits,
};
use crate::readers::util::{check_frame_finite, FrameSink};
use crate::writers::{
    index_width, indexed_path, write_cif, write_extxyz_with, write_lammps_data,
    write_lammps_dump, StressKey,
    write_pdb, write_poscar, write_xyz,
};

/// A file format ferro reads, and for some of them writes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    Xyz,
    Extxyz,
    Pdb,
    LammpsDump,
    Cif,
    Poscar,
    LammpsData,
    QeInput,
    Cp2kInput,
    Cp2kRestart,
    /// A program's output log, recognised by its banner rather than its name
    Aimd(AimdFormat),
    /// A DeePMD system directory (`type.raw` + `set.*/`)
    Deepmd,
}

impl Format {
    /// Every format, in the order the help page lists them.
    ///
    /// CP2K's single-point and MD logs share one row: they share a name and a
    /// banner, and only the run type inside tells them apart.
    pub const ALL: [Format; 15] = [
        Format::Xyz, Format::Extxyz, Format::Pdb, Format::LammpsDump,
        Format::Cif, Format::Poscar, Format::LammpsData,
        Format::QeInput, Format::Cp2kInput, Format::Cp2kRestart,
        Format::Aimd(AimdFormat::VaspOutcar), Format::Aimd(AimdFormat::VaspXml),
        Format::Aimd(AimdFormat::Cp2kMd), Format::Aimd(AimdFormat::QeOut), Format::Deepmd,
    ];

    /// The names a user gives to read a file as a format (`--format-in`, Python
    /// `read(format=)`): `program/kind`, or the bare name of a format no one program
    /// owns. CP2K's two logs get a name each, though they share a row of [`Format::ALL`].
    pub const LABELS: [(&'static str, Format); 16] = [
        ("xyz", Format::Xyz), ("extxyz", Format::Extxyz), ("pdb", Format::Pdb), ("cif", Format::Cif),
        ("lammps/dump", Format::LammpsDump), ("lammps/data", Format::LammpsData),
        ("vasp/poscar", Format::Poscar),
        ("vasp/outcar", Format::Aimd(AimdFormat::VaspOutcar)), ("vasp/xml", Format::Aimd(AimdFormat::VaspXml)),
        ("qe/in", Format::QeInput), ("qe/pw", Format::Aimd(AimdFormat::QeOut)),
        ("cp2k/inp", Format::Cp2kInput), ("cp2k/restart", Format::Cp2kRestart),
        ("cp2k/md", Format::Aimd(AimdFormat::Cp2kMd)), ("cp2k/sp", Format::Aimd(AimdFormat::Cp2kSp)),
        ("deepmd/npy", Format::Deepmd),
    ];

    /// The format a [`Format::LABELS`] name stands for, in any case.
    pub fn from_label(label: &str) -> Result<Format> {
        let want = label.to_lowercase();
        match Format::LABELS.iter().find(|(l, _)| *l == want) {
            Some(&(_, f)) => Ok(f),
            None => {
                let all: Vec<&str> = Format::LABELS.iter().map(|(l, _)| *l).collect();
                bail!("unknown input format '{label}'; one of: {}", all.join(" | "))
            }
        }
    }

    /// Short name, for the format matrix and messages. The AIMD logs have a longer one for
    /// their own messages, [`AimdFormat::name`]; kept apart on purpose (review 2026-10-30 A1-L13).
    pub fn name(self) -> &'static str {
        match self {
            Format::Xyz => "XYZ",
            Format::Extxyz => "extended XYZ",
            Format::Pdb => "PDB",
            Format::LammpsDump => "LAMMPS dump",
            Format::Cif => "CIF",
            Format::Poscar => "VASP",
            Format::LammpsData => "LAMMPS data",
            Format::QeInput => "QE (pw.x)",
            Format::Cp2kInput => "CP2K input",
            Format::Cp2kRestart => "CP2K restart",
            Format::Aimd(AimdFormat::VaspOutcar) => "VASP OUTCAR",
            Format::Aimd(AimdFormat::VaspXml) => "vasprun.xml",
            Format::Aimd(AimdFormat::Cp2kMd | AimdFormat::Cp2kSp) => "CP2K output",
            Format::Aimd(AimdFormat::QeOut) => "QE output",
            Format::Deepmd => "DeePMD",
        }
    }

    /// What recognises the format, for the format matrix: the [`Format::extensions`], then
    /// what is not an extension. Generated from that list rather than written out again, as
    /// the copy had drifted (review 2026-12-09 E3-1).
    pub fn detected_by(self) -> String {
        let tail = match self {
            // The prefix without a `*`: the table's width is 78 columns, and the note under it says prefix
            Format::Poscar => "POSCAR CONTCAR",
            Format::Aimd(AimdFormat::VaspOutcar) => "banner (OUTCAR)",
            Format::Aimd(AimdFormat::VaspXml) => "banner (.xml)",
            Format::Aimd(AimdFormat::Cp2kMd | AimdFormat::Cp2kSp) => "banner (.out)",
            Format::Aimd(AimdFormat::QeOut) => "banner (.out)",
            Format::Deepmd => "directory with type.raw",
            // Listed rather than `_`: a new format must be placed here by the compiler
            Format::Xyz | Format::Extxyz | Format::Pdb | Format::LammpsDump | Format::Cif
            | Format::LammpsData | Format::QeInput | Format::Cp2kInput | Format::Cp2kRestart => "",
        };
        self.extensions().iter().map(|e| format!(".{e}"))
            .chain((!tail.is_empty()).then(|| tail.to_string()))
            .collect::<Vec<_>>()
            .join(" ")
    }

    /// Whether ferro writes this format. The inputs and the program outputs are
    /// read-only: a full CP2K / QE input is a job generator's work, not a converter's.
    pub fn can_write(self) -> bool {
        self.extension().is_some()
    }

    /// The extensions that name this format, lower case; the first is the one ferro writes.
    /// The one list [`Format::from_name`], [`Format::extension`] and `ferro convert`'s
    /// format table all read. Empty for the formats found by banner or by directory.
    pub fn extensions(self) -> &'static [&'static str] {
        match self {
            Format::Xyz => &["xyz"],
            Format::Extxyz => &["extxyz"],
            Format::Pdb => &["pdb"],
            Format::LammpsDump => &["dump", "lammpstrj"],
            Format::Cif => &["cif"],
            Format::Poscar => &["vasp", "poscar", "pos"],
            Format::LammpsData => &["data", "lmp", "lammps"],
            Format::QeInput => &["in", "qe", "qein"],
            Format::Cp2kInput => &["inp"],
            Format::Cp2kRestart => &["restart"],
            Format::Aimd(_) | Format::Deepmd => &[],
        }
    }

    /// The extension a product in this format is named with, `None` for a format ferro
    /// does not write. `ferro build` falls back on it when the input's own name declares
    /// another format than the one it was read as (`--format-in extxyz` on a `.xyz`).
    pub fn extension(self) -> Option<&'static str> {
        match self {
            Format::QeInput | Format::Cp2kInput | Format::Cp2kRestart => None,
            _ => self.extensions().first().copied(),
        }
    }

    /// Whether one file holds a whole trajectory. CIF can technically carry several
    /// `data_` blocks, but VESTA / Materials Studio show only the first, so it holds
    /// one structure like POSCAR (user decision, 2026-10-18).
    pub fn multi_frame(self) -> bool {
        matches!(self, Format::Xyz | Format::Extxyz | Format::Pdb | Format::LammpsDump)
    }

    /// Whether [`read_each`] reads it one frame at a time; any other format is read whole and
    /// then handed on, so a caller reading it more than once holds the trajectory instead.
    pub fn streamed(self) -> bool {
        matches!(self, Format::Xyz | Format::Extxyz | Format::LammpsDump)
    }

    /// The format a file NAME declares, without touching the disk; `None` when the
    /// name says nothing (an OUTCAR, a `.out`, an unknown extension).
    ///
    /// The extension comes first, in any case; a POSCAR / CONTCAR prefix decides only
    /// a name whose extension says nothing (`POSCAR`, `CONTCAR_relaxed`, `POSCAR.0001`),
    /// so ferro's own `POSCAR_left.cif` is a CIF (user decision 2026-12-09).
    pub fn from_name(path: &Path) -> Option<Format> {
        let ext = path.extension().and_then(|e| e.to_str()).unwrap_or_default().to_lowercase();
        Format::ALL.into_iter().find(|f| f.extensions().contains(&ext.as_str())).or_else(|| {
            let name = path.file_name().and_then(|n| n.to_str()).unwrap_or_default().to_uppercase();
            (name.starts_with("POSCAR") || name.starts_with("CONTCAR")).then_some(Format::Poscar)
        })
    }

    /// Whether a NAME is one a structure file of a format ferro reads or writes would have: an
    /// extension of a format, or `POSCAR` / `CONTCAR` alone or before a `.` (`POSCAR.0001`).
    /// Stricter than [`Format::from_name`]'s prefix rule, which reads `POSCAR_frames` as a
    /// POSCAR: `-o poscars` / `-o POSCAR_frames` are natural directory names (review of
    /// 785aaf6). For ferro-cli's check of a `-o` that names a file (outpath.rs; review
    /// 2026-12-10 F6-6: it kept its own POSCAR rule and probed `from_name` with `x.<ext>`).
    pub fn names_a_file(path: &Path) -> bool {
        let name = path.file_name().and_then(|n| n.to_str()).unwrap_or_default().to_uppercase();
        let poscar = ["POSCAR", "CONTCAR"].iter().any(|p| name == *p || name.starts_with(&format!("{p}.")));
        let ext = path.extension().map_or_default(|e| e.to_string_lossy().to_lowercase());
        poscar || Format::ALL.into_iter().any(|f| f.extensions().contains(&ext.as_str()))
    }

    /// The format to read `path` as: the name, else, for a name that says nothing, the
    /// program banner — VASP writes `OUTCAR` with no extension and `.out` belongs to no
    /// one program. Nothing else is read off the content: a `.xyz` is plain XYZ whatever
    /// its line 2 declares (user decision 2026-12-09; [`read`] notes an extended XYZ inside).
    pub fn detect(path: &Path) -> Result<Format> {
        if path.is_dir() {
            if is_deepmd_system(path) {
                return Ok(Format::Deepmd);
            }
            bail!("{} is a directory but not a DeePMD system (no type.raw)", path.display());
        }
        match Format::from_name(path) {
            Some(f) => Ok(f),
            None => {
                let sniffed = sniff(path).map(Format::Aimd);
                // Program outputs carry no extension or a generic one: a failure there
                // is the banner's to explain. Any other extension is simply unknown
                let ext = path.extension().map(|e| e.to_string_lossy().to_lowercase());
                match ext.as_deref() {
                    None | Some("out" | "xml" | "log") => sniffed,
                    Some(ext) => sniffed.with_context(|| format!("Unsupported input format: .{ext}")),
                }
            }
        }
    }

    /// The format to write `path` as, from its name alone, so a caller can refuse a
    /// bad output path before reading a multi-GB input.
    pub fn for_output(path: &Path) -> Result<Format> {
        let ext = || path.extension().map(|e| e.to_string_lossy().to_string()).unwrap_or_default();
        match Format::from_name(path) {
            Some(f) if f.can_write() => Ok(f),
            Some(Format::QeInput) => bail!(
                "unsupported output format: .{} (QE input is read-only here; \
                 generate a pw.x input with `ferro-py job -s qe`)", ext()
            ),
            Some(_) => bail!("unsupported output format: .{} (read-only)", ext()),
            None if path.extension().is_some() => bail!("unsupported output format: .{}", ext()),
            None => bail!("cannot determine format (no extension): {}", path.display()),
        }
    }

    /// The format a user names to write, as an extension (`cif`, `.vasp`, `EXTXYZ`), with
    /// the checks of [`Format::for_output`]. For the CLI's `--format-out` and Python's
    /// `write(format=)`, which name the format apart from any path.
    pub fn for_extension(ext: &str) -> Result<Format> {
        Format::for_output(Path::new(&format!("x.{}", ext.trim_start_matches('.').to_lowercase())))
    }
}

/// Reads a charge-density grid: a `.cube` file (Gaussian / QE pp.x), or a VASP CHGCAR
/// for any other name (VASP writes `CHGCAR`, `AECCAR0`, `CHG` with no extension).
///
/// The grid formats are not rows of [`Format`]: they carry one structure plus a
/// volumetric field and feed `bader` only, never [`read`] / `convert`. The extension
/// test lives here all the same, so format recognition stays in this one file.
pub fn read_charge_grid(path: &Path) -> Result<(Frame, ChargeGrid)> {
    let is_cube = path.extension().and_then(|e| e.to_str()).is_some_and(|e| e.eq_ignore_ascii_case("cube"));
    if is_cube { read_cube_as_chg(path) } else { read_chgcar(path) }
}

/// Whether `dir` looks like a DeePMD system: a directory holding `type.raw`.
pub fn is_deepmd_system(dir: &Path) -> bool {
    dir.join("type.raw").is_file()
}

/// Reading choices a file cannot carry.
///
/// `units` and `atom_style` are ignored by the formats they do not apply to, so one batch
/// can mix a data file, a dump and an xyz under the same flags. `type_map` is refused on
/// anything but a LAMMPS dump: it renames elements, and a map that silently did nothing would
/// leave the user believing the atoms were renamed (review 2026-10-30 A1-L15).
#[derive(Debug, Clone, Default)]
pub struct ReadOptions {
    /// LAMMPS units of a dump's velocity / force columns; never guessed
    pub units: Option<LammpsUnits>,
    /// LAMMPS data atom style; never guessed
    pub atom_style: Option<AtomStyle>,
    /// LAMMPS dump without an element column: type number -> element symbol
    pub type_map: Option<Vec<(u32, String)>>,
}

/// A read option that does not fit the format; each caller words it in its own option names.
/// The rule was written three times, in [`read_as`], the CLI and the Python binding (review
/// 2026-12-10 F8-7)
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReadOptionMisfit {
    /// A type map on anything but a LAMMPS dump
    TypeMapNotDump,
    /// A LAMMPS data file without its atom style, which is never guessed
    NoAtomStyle,
}

impl ReadOptionMisfit {
    /// The first option that does not fit `format` (`None` when it is not known), if any.
    pub fn of(format: Option<Format>, type_map: bool, atom_style: bool) -> Option<Self> {
        if type_map && format != Some(Format::LammpsDump) {
            Some(Self::TypeMapNotDump)
        } else if !atom_style && format == Some(Format::LammpsData) {
            Some(Self::NoAtomStyle)
        } else {
            None
        }
    }
}

/// What a read noticed beyond the frames themselves.
#[derive(Debug, Clone, Default)]
pub struct ReadReport {
    /// Messages for the caller to show; the readers never print
    pub warnings: Vec<Notice>,
    /// Drop counts and version of a program output, when one was read
    pub aimd: Option<AimdStats>,
}

/// Reads any supported file or DeePMD directory, recognising its format.
///
/// Program outputs drop frames the way `dataset collect` does (unconverged SCF,
/// an incomplete last step); the counts are in the report, and a file with no
/// usable frame is an error.
pub fn read(path: &Path, opts: &ReadOptions) -> Result<(Trajectory, ReadReport)> {
    let format = Format::detect(path)?;
    if format != Format::Xyz {
        return read_as(path, format, opts);
    }
    let ((traj, mut report), note) = plain_xyz(path, read_as(path, format, opts))?;
    report.warnings.extend(note);
    Ok((traj, report))
}

/// The outcome of reading a file recognised as `.xyz`, which is plain XYZ by its name (user decision
/// 2026-12-09), and the note it then takes. An extended XYZ inside either reads with its cell and
/// properties lost, which the note says, or fails outright when its species column is not the first
/// (OVITO's `pos:R:3:species:S:1`), which the error says. [`read`] and [`read_each`] both use it.
fn plain_xyz<T>(path: &Path, result: Result<T>) -> Result<(T, Option<Notice>)> {
    const WAY_OUT: &str = "read it as extended XYZ (CLI: --format-in extxyz, Python: format=\"extxyz\")";
    match result {
        // A file that does not open says nothing of line 2: the read's own error stands
        Err(e) if is_extxyz(path).unwrap_or(false) => Err(e.context(format!(
            "line 2 of {} declares Lattice= or Properties=, but a .xyz is read as plain XYZ; {WAY_OUT}",
            path.display()))),
        Err(e) => Err(e),
        Ok(v) => {
            let note = is_extxyz(path)?.then(|| Notice::note(Some(2), format!(
                "line 2 declares Lattice= or Properties=, but a .xyz is read as plain XYZ: the \
                 cell, energy, forces and every other property are dropped; to keep them, {WAY_OUT}")));
            Ok((v, note))
        }
    }
}

/// What [`read_each`] read besides the frames it handed on.
#[derive(Debug, Clone, Default)]
pub struct ReadEach {
    pub n_frames: usize,
    pub metadata: TrajectoryMetadata,
    pub report: ReadReport,
}

/// Reads `path` frame by frame, handing each to `each` with its 0-based number. `format` is the one
/// named (`--format-in`), or `None` to recognise it as [`read`] does.
///
/// XYZ, extended XYZ and LAMMPS dump are read one frame at a time, holding only the frame handed on
/// last, so the memory is that of a frame whatever the file's length: a whole read holds every frame
/// (review 2026-12-10 F8-1, D2 step 1). Any other format is read whole and then handed on. Each frame is
/// the one [`read_as`] gives, with its checks (a position not finite, no frame at all) and type map
/// applied frame by frame in `Streamed`; `read_as` applies them to the whole trajectory. The two are
/// held equal by the test `read_each_hands_on_the_frames_read_as_gives`.
pub fn read_each(
    path: &Path,
    format: Option<Format>,
    opts: &ReadOptions,
    mut each: impl FnMut(usize, &Frame) -> Result<()>,
) -> Result<ReadEach> {
    let detected = match format {
        Some(f) => f,
        None => Format::detect(path)?,
    };
    if !detected.streamed() {
        let (traj, report) = match format {
            Some(f) => read_as(path, f, opts)?,
            None => read(path, opts)?,
        };
        for (k, frame) in traj.frames.iter().enumerate() {
            each(k, frame)?;
        }
        return Ok(ReadEach { n_frames: traj.n_frames(), metadata: traj.metadata, report });
    }
    // Every error of the read, its checks included, passes plain_xyz, as in read (review of 80948ce)
    let streamed = read_streamed(path, detected, opts, &mut each);
    let ((mut warnings, n_frames, metadata), note) = if format.is_none() && detected == Format::Xyz {
        plain_xyz(path, streamed)?
    } else {
        (streamed?, None)
    };
    warnings.extend(note);
    Ok(ReadEach { n_frames, metadata, report: ReadReport { warnings, aimd: None } })
}

/// [`read_each`] of a format read frame by frame (xyz, extxyz, LAMMPS dump): its notices, frame
/// count and metadata, or the first error, from the reader, from `Streamed` or from the checks
/// read_as makes too (a type map that does not fit, no frame at all).
fn read_streamed(
    path: &Path,
    format: Format,
    opts: &ReadOptions,
    each: impl FnMut(usize, &Frame) -> Result<()>,
) -> Result<(Vec<Notice>, usize, TrajectoryMetadata)> {
    check_type_map_fits(path, format, opts)?;
    if let Some(map) = &opts.type_map {
        check_type_map(map)?;
    }
    let mut sink = Streamed {
        each, path, type_map: opts.type_map.as_deref(),
        n: 0, last: None, raw_sites: None, metadata: TrajectoryMetadata::default(), failed: None,
    };
    let read = match format {
        Format::Xyz => read_xyz_into(path, &mut sink),
        Format::Extxyz => read_extxyz_into(path, &mut sink),
        Format::LammpsDump => read_lammps_dump_into(path, opts.units, &mut sink),
        _ => unreachable!("read_each reads the other formats whole"),
    };
    if let Some(e) = sink.failed.take() {
        return Err(e);
    }
    let warnings = read?;
    // As read_as: a file that reads as no frame at all is an error
    if sink.n == 0 {
        bail!("no frame found in {}", path.display());
    }
    Ok((warnings, sink.n, sink.metadata))
}

/// [`read_each`]'s sink: each frame goes to the callback, then replaces the one held.
struct Streamed<'a, F> {
    each: F,
    path: &'a Path,
    type_map: Option<&'a [(u32, String)]>,
    n: usize,
    /// The frame handed on last, its sites renamed when there is a type map
    last: Option<Frame>,
    /// With a type map, a frame on the reader's own site table (`X1`, `X2`): the one the reader
    /// compares the next frame with, and the one a frame sharing it takes `last`'s renamed table for
    raw_sites: Option<Frame>,
    metadata: TrajectoryMetadata,
    /// An error of the sink's own (a check, or `each`), kept to be returned as it is: through the
    /// reader it would gain the reader's "parsing <path>", which read_as's checks do not have
    failed: Option<anyhow::Error>,
}

impl<F: FnMut(usize, &Frame) -> Result<()>> Streamed<'_, F> {
    fn hand_on(&mut self, mut frame: Frame) -> Result<()> {
        if let Some(prev) = FrameSink::last(self) {
            frame.share_sites_with(prev);
        }
        check_frame_finite(&frame, self.n, self.path)?;
        if let Some(map) = self.type_map {
            match (&self.raw_sites, &self.last) {
                (Some(raw), Some(renamed)) if frame.shares_sites_with(raw) => frame.adopt_sites_of(renamed),
                _ => {
                    let raw = vec![nalgebra::Vector3::zeros(); frame.n_atoms()];
                    self.raw_sites = Some(Frame::on_sites_of(&frame, raw)?);
                    frame.sites_mut().iter_mut().try_for_each(|site| map_type(site, map))?;
                }
            }
        }
        (self.each)(self.n, &frame)?;
        self.last = Some(frame);
        self.n += 1;
        Ok(())
    }
}

impl<F: FnMut(usize, &Frame) -> Result<()>> FrameSink for Streamed<'_, F> {
    fn n_frames(&self) -> usize {
        self.n
    }
    fn last(&self) -> Option<&Frame> {
        if self.type_map.is_some() { self.raw_sites.as_ref() } else { self.last.as_ref() }
    }
    /// What read_as does to the whole trajectory, for one frame: the table shared with the frame
    /// before (`Trajectory::add_frame`), positions finite, the type map applied. An error stops the
    /// reader and is kept in `failed`
    fn push(&mut self, frame: Frame) -> Result<()> {
        self.hand_on(frame).map_err(|e| {
            self.failed = Some(e);
            anyhow::anyhow!("stopped by read_each")
        })
    }
    fn metadata_mut(&mut self) -> &mut TrajectoryMetadata {
        &mut self.metadata
    }
}

/// Reads `path` as the given format.
pub fn read_as(path: &Path, format: Format, opts: &ReadOptions) -> Result<(Trajectory, ReadReport)> {
    check_type_map_fits(path, format, opts)?;
    let mut report = ReadReport::default();
    let mut warned = |(traj, w): (Trajectory, Vec<Notice>)| {
        report.warnings.extend(w);
        traj
    };
    let mut traj = match format {
        Format::Xyz => {
            let mut traj = Trajectory::new();
            let w = read_xyz_into(path, &mut traj)?;
            warned((traj, w))
        }
        Format::Extxyz => {
            let mut traj = Trajectory::new();
            let w = read_extxyz_into(path, &mut traj)?;
            warned((traj, w))
        }
        Format::Pdb => warned(read_pdb(path)?),
        Format::Cif => read_cif(path)?,
        Format::Poscar => warned(read_poscar(path)?),
        Format::LammpsData => {
            let Some(style) = opts.atom_style else {
                bail!(
                    "{} is a LAMMPS data file: its atom style (atomic, charge or full) must be \
                     given; ferro never guesses it from the Atoms comment or the column count",
                    path.display()
                );
            };
            warned(read_lammps_data(path, style)?)
        }
        Format::LammpsDump => {
            let mut traj = Trajectory::new();
            let w = read_lammps_dump_into(path, opts.units, &mut traj)?;
            let mut traj = warned((traj, w));
            if let Some(map) = &opts.type_map {
                apply_type_map(&mut traj, map)?;
            }
            traj
        }
        Format::QeInput => read_qe_input(path)?,
        // A restart file is an input file, read by the same parser (review 2026-10-30 A1-L13)
        Format::Cp2kInput | Format::Cp2kRestart => warned(read_cp2k_inp(path)?),
        Format::Deepmd => warned(read_deepmd_npy(path)?),
        Format::Aimd(fmt) => {
            let (traj, stats) = read_aimd_as(path, fmt)?;
            report.warnings.extend(aimd_warnings(&stats));
            report.aimd = Some(stats);
            traj
        }
    };
    // A file that reads as no frame at all is an error for every format, checked once here
    // rather than in each reader (review 2026-10-30 A1-M1)
    if traj.n_frames() == 0 {
        bail!("no frame found in {}", path.display());
    }
    // Once here for the text formats; DeePMD and the charge grids check in their own
    // readers, which `collect`, `merge` and `bader` call directly; program outputs have
    // already dropped such frames (review 2026-11-13 C1-12)
    crate::readers::util::check_finite(&traj.frames, path)?;
    // Every reader then stores one site table for a run of identical frames (review B15)
    traj.share_sites();
    Ok((traj, report))
}

/// A type map is for a LAMMPS dump only; [`read_as`] and [`read_each`] refuse it on any other format.
/// NoAtomStyle is read_as's LammpsData arm's, which takes the style out.
fn check_type_map_fits(path: &Path, format: Format, opts: &ReadOptions) -> Result<()> {
    if ReadOptionMisfit::of(Some(format), opts.type_map.is_some(), opts.atom_style.is_some())
        == Some(ReadOptionMisfit::TypeMapNotDump) {
        bail!("a type map applies to LAMMPS dump input only, not {}", path.display());
    }
    Ok(())
}

/// The drop counts and version note of a program output, as messages.
fn aimd_warnings(stats: &AimdStats) -> Vec<Notice> {
    let mut out = Vec::new();
    if stats.n_dropped() > 0 {
        out.push(Notice::warning(None, format!(
            "{} of {} step(s) dropped ({})",
            stats.n_dropped(), stats.n_steps, stats.breakdown()
        )));
    }
    if let Some(note) = &stats.version_note {
        out.push(Notice::note(None, note.clone()));
    }
    out
}

/// Writing choices a trajectory cannot carry.
#[derive(Debug, Clone, Copy, Default)]
pub struct WriteOptions {
    /// LAMMPS units of a dump's velocity / force columns; never guessed
    pub units: Option<LammpsUnits>,
    /// Leave out a charge / magnetic-moment column that only some atoms of a frame
    /// carry (LAMMPS data: write every charge as 0), instead of refusing the frame
    pub drop_partial: bool,
}

/// What a write made, and what it noticed.
#[derive(Debug, Clone, Default)]
pub struct WriteReport {
    /// The files written, in frame order
    pub files: Vec<PathBuf>,
    /// Messages for the caller to show; the writers never print
    pub warnings: Vec<Notice>,
}

/// Writes `traj` to `path` in the format its name declares, returning the files
/// written. A format that holds one structure gets one file per frame,
/// `conf.cif` -> `conf_0000.cif`, `conf_0001.cif`, ...
pub fn write(traj: &Trajectory, path: &Path, opts: &WriteOptions) -> Result<WriteReport> {
    write_numbered(traj, path, Format::for_output(path)?, opts, None)
}

/// [`write()`] in a given `format`. `numbers`, one per frame, name the per-frame files
/// instead of their position (`None`): `ferro convert` numbers them by the frame they came
/// from in the input. A format holding every frame in one file uses neither.
///
/// The format is given, not read off `path`: the caller already has it (`--format-out`,
/// Python `write(format=)`); [`write()`] is the call that takes it from the name.
pub fn write_numbered(
    traj: &Trajectory,
    path: &Path,
    format: Format,
    opts: &WriteOptions,
    numbers: Option<&[usize]>,
) -> Result<WriteReport> {
    // Checked once here for every format (review 2026-11-06 A3-13)
    if traj.n_frames() == 0 {
        bail!("cannot write an empty trajectory");
    }
    let warnings = write_notes(traj, format);
    if format.multi_frame() || traj.n_frames() <= 1 {
        write_one(traj, path, format, opts)?;
        return Ok(WriteReport { files: vec![path.to_path_buf()], warnings });
    }
    // By position unless given: callers writing one file no longer make up numbers for it
    // (review 2026-12-10 F3-2)
    let by_position: Vec<usize>;
    let numbers = match numbers {
        Some(given) => {
            assert_eq!(given.len(), traj.n_frames(), "one number per frame");
            given
        }
        None => {
            by_position = (0..traj.n_frames()).collect();
            &by_position
        }
    };
    // Each frame goes to `<file>.part` first, and the files take their names only once every
    // frame is written. A refusal leaves nothing behind, as a single-file write does (review
    // R2-3), and no longer takes an earlier run's products with it: deleting the frames
    // already written deleted what they had overwritten (review 2026-11-22 D3-11). A file of
    // the user's own named `<file>.part` is overwritten and removed: not guarded, as no tool
    // ferro reads from writes such names (user decision, review of the D3-11 fix)
    let files = numbered_paths(path, format, numbers);
    // A name a rename cannot take (a directory) is refused before any frame is written: the
    // renames used to stop there, with the frames before it replaced and the rest left as .part
    if let Some(dir) = files.iter().find(|f| f.is_dir()) {
        bail!("cannot write frame to {}: it is a directory", dir.display());
    }
    let mut parts: Vec<PathBuf> = Vec::with_capacity(numbers.len());
    for ((&n, frame), file) in numbers.iter().zip(&traj.frames).zip(&files) {
        let part = file.with_added_extension("part");
        let one = Trajectory { frames: vec![frame.clone()], metadata: traj.metadata.clone() };
        let written = write_one(&one, &part, format, opts);
        parts.push(part);
        if let Err(e) = written {
            for p in &parts {
                let _ = std::fs::remove_file(p);
            }
            return Err(e.context(format!("writing frame {n} to {}", file.display())));
        }
    }
    for (i, (part, file)) in parts.iter().zip(&files).enumerate() {
        if let Err(e) = std::fs::rename(part, file) {
            for p in &parts[i..] {
                let _ = std::fs::remove_file(p);
            }
            return Err(e).with_context(|| format!("cannot rename {} to {}", part.display(), file.display()));
        }
    }
    Ok(WriteReport { files, warnings })
}

/// What writing `traj` as `format` loses or changes, for the caller to show: a left-handed
/// cell mirrored, a cell or pbc the format cannot hold, dump labels folded into their element.
fn write_notes(traj: &Trajectory, format: Format) -> Vec<Notice> {
    let mut notes = WriteNotes::new(format);
    for frame in &traj.frames {
        notes.see(frame);
    }
    notes.finish()
}

/// [`write_notes`] gathered frame by frame, for [`WritePlan`], which sees the frames one at a
/// time: counts and first instances, the notes worded once every frame is in.
struct WriteNotes {
    format: Format,
    /// Frames seen
    n: usize,
    /// Frame 0's pbc
    first_pbc: [bool; 3],
    /// Frames with a left-handed cell
    left: usize,
    /// Frames with a cell periodic along some axis
    periodic: usize,
    /// Frames with the 1 x 1 x 1 cell PDB reads back as no cell
    placeholder: usize,
    /// Frames with a cell, pbc not all true and no placeholder cell; the first one's pbc
    partial: usize,
    partial_pbc: Option<[bool; 3]>,
    /// Dump labels dropped, in the order met; the set answers membership: a Vec search per atom
    /// is labels x atoms x frames comparisons on a long trajectory
    lost: Vec<String>,
    seen: std::collections::HashSet<String>,
}

impl WriteNotes {
    fn new(format: Format) -> Self {
        WriteNotes {
            format, n: 0, first_pbc: [false; 3], left: 0, periodic: 0, placeholder: 0,
            partial: 0, partial_pbc: None, lost: Vec::new(), seen: Default::default(),
        }
    }

    fn see(&mut self, f: &Frame) {
        if self.n == 0 {
            self.first_pbc = f.pbc;
        }
        self.n += 1;
        if f.cell.as_ref().is_some_and(|c| c.matrix.determinant() < 0.0) {
            self.left += 1;
        }
        if f.cell.is_some() && f.pbc.contains(&true) {
            self.periodic += 1;
        }
        let placeholder = self.format == Format::Pdb && f.cell.as_ref().is_some_and(|c| {
            c.lengths().iter().all(|&l| format!("{l:.3}") == "1.000")
                && c.angles().iter().all(|&g| format!("{g:.2}") == "90.00")
        });
        if placeholder {
            self.placeholder += 1;
        }
        if f.pbc != [true; 3] && f.cell.is_some() && !placeholder {
            self.partial += 1;
            self.partial_pbc.get_or_insert(f.pbc);
        }
        if self.format == Format::LammpsDump {
            for l in f.atoms()
                .filter_map(|a| a.label.filter(|l| *l != a.element && crate::writers::dump_name(a) == a.element))
            {
                if !self.seen.contains(l) {
                    self.seen.insert(l.to_string());
                    self.lost.push(l.to_string());
                }
            }
        }
    }

    fn finish(self) -> Vec<Notice> {
        let (format, n) = (self.format, self.n);
        // A LAMMPS box is right-handed by construction (a along x, b in the xy plane, lz > 0):
        // a left-handed cell goes in as its mirror image, the same lengths and angles, with the
        // atoms through fractional coordinates. Harmless for a bulk, not for a chiral structure;
        // ASE does the same silently (review 2026-11-10 B3-2, user: warn). CIF and PDB store
        // lengths and angles only, read back as a right-handed cell: the same mirror image
        // (review 2026-11-22 D3-2)
        let mut warnings = Vec::new();
        let right_handed = match format {
            Format::LammpsDump | Format::LammpsData => Some("a LAMMPS box is right-handed".to_string()),
            Format::Cif | Format::Pdb => Some(format!(
                "{} stores the cell as lengths and angles, which read back right-handed", format.name())),
            _ => None,
        };
        if let Some(why) = right_handed
            && self.left > 0 {
            warnings.push(Notice::warning(None, format!(
                "{} of {n} frames have a left-handed cell; {why}, \
                 so those frames are written as their mirror image", self.left)));
        }
        // Each note below ends with `; write extxyz ...`: `dataset collect --type inspect`
        // (ferro-cli cmd/dataset/inspect.rs) cuts its notes there, as its formats are fixed
        // XYZ is the one written format without a cell: a supercell or a slab written to it
        // loses the periodicity it was built for (review 2026-11-13, doubtful item turned fix)
        // A molecule in a box (pbc all false) loses no periodicity; POSCAR is one file per frame,
        // so a trajectory is pointed at extxyz alone, and so is a slab, whose pbc POSCAR loses
        if format == Format::Xyz && self.periodic > 0 {
            let (what, keep) = match n {
                1 if self.first_pbc == [true; 3] => ("the cell is".to_string(), "extxyz or POSCAR"),
                1 => ("the cell is".to_string(), "extxyz"),
                n => (format!("the cells of {} of {n} frames are", self.periodic), "extxyz"),
            };
            warnings.push(Notice::note(None, format!(
                "XYZ stores no cell: {what} dropped; write {keep} to keep it")));
        }
        // These store a cell but no pbc, and read back periodic along all three axes: a slab
        // (T T F) or a molecule in a box loses its pbc as XYZ loses the cell (review 2026-11-22 D3-3).
        // A PDB cell written as `CRYST1 1 1 1 90 90 90` reads back as the placeholder for no cell
        // (readers/pdb.rs), not as periodic: it gets a note of its own, whatever the pbc, as the
        // whole cell is lost (a molecule in a box loses its box). extxyz alone is suggested, since a dump with forces or velocities
        // also needs its units
        if matches!(format, Format::Poscar | Format::Cif | Format::Pdb | Format::LammpsData) {
            if self.placeholder > 0 {
                let what = match n {
                    1 => "the cell is 1 x 1 x 1 cubic".to_string(),
                    n => format!("{} of {n} frames have a 1 x 1 x 1 cubic cell", self.placeholder),
                };
                warnings.push(Notice::note(None, format!(
                    "{what}, written as CRYST1 1 1 1 90 90 90, \
                     which PDB reads back as the placeholder for no cell; write extxyz to keep it")));
            }
            if let Some(pbc) = self.partial_pbc {
                let pbc = pbc.map(|p| if p { "T" } else { "F" }).join(" ");
                let what = match n {
                    1 => format!("pbc = {pbc} reads"),
                    n => format!("{} of {n} frames (the first with pbc = {pbc}) read", self.partial),
                };
                warnings.push(Notice::note(None, format!(
                    "{} stores no pbc: {what} back as periodic along all three axes; \
                     write extxyz to keep it", format.name())));
            }
        }
        // A dump folds only `<element>_<suffix>` labels into its one name column; any other (a CIF
        // `O1`) is written as its element and lost, which the manual promises to say (review
        // 2026-11-22 D3-4). A CIF can name dozens of sites: the first few met are named, the rest
        // counted
        if !self.lost.is_empty() {
            const SHOWN: usize = 5;
            let names: Vec<&str> = self.lost.iter().map(String::as_str).take(SHOWN).collect();
            let more = match self.lost.len().saturating_sub(SHOWN) {
                0 => String::new(),
                n => format!(" and {n} more"),
            };
            warnings.push(Notice::note(None, format!(
                "{} site label(s) not of the form <element>_<suffix> ({}{more}): the dump's one name \
                 column holds their element and the labels are dropped; write extxyz to keep them",
                self.lost.len(), names.join(", "))));
        }
        warnings
    }
}

/// A multi-frame file written one frame at a time, for a caller that cannot hold the
/// trajectory (`ferro net --export-traj`, review 2026-12-10 F8-1): [`Self::see`] every frame,
/// then [`Self::open`] and hand [`FrameWriter::write`] the same frames in the same order. The
/// refusals, in their order, the notes and the file are those of [`write_numbered`] on the
/// whole trajectory, the refusals decided before the file is created; the writers of the two
/// formats are themselves these two passes. LAMMPS dump and extxyz only.
pub struct WritePlan {
    kind: PlanKind,
    notes: WriteNotes,
}

enum PlanKind {
    Dump(crate::writers::lammps_dump::DumpPlan),
    Extxyz(crate::writers::extxyz::ExtxyzPlan),
}

impl WritePlan {
    pub fn new(format: Format, opts: &WriteOptions) -> Result<Self> {
        let kind = match format {
            Format::LammpsDump => PlanKind::Dump(crate::writers::lammps_dump::DumpPlan::new(opts.units, opts.drop_partial)),
            Format::Extxyz => PlanKind::Extxyz(crate::writers::extxyz::ExtxyzPlan::new(StressKey::Stress, opts.drop_partial)),
            other => bail!("{} is not written frame by frame", other.name()),
        };
        Ok(WritePlan { kind, notes: WriteNotes::new(format) })
    }

    /// The next frame, first pass
    pub fn see(&mut self, frame: &Frame) {
        self.notes.see(frame);
        match &mut self.kind {
            PlanKind::Dump(p) => p.see(frame),
            PlanKind::Extxyz(p) => p.see(frame),
        }
    }

    /// The first refusal, or `path` created for the frames seen
    pub fn open(self, path: &Path) -> Result<FrameWriter> {
        if self.notes.n == 0 {
            bail!("cannot write an empty trajectory");
        }
        let kind = match self.kind {
            PlanKind::Dump(p) => WriterKind::Dump(p.open(path)?),
            PlanKind::Extxyz(p) => WriterKind::Extxyz(p.open(path)?),
        };
        let seen = self.notes.n;
        Ok(FrameWriter { kind, path: path.to_path_buf(), warnings: self.notes.finish(), seen, written: 0 })
    }
}

/// The second pass of a [`WritePlan`]: it takes the frames the plan saw, all of them, in the
/// same order, and checks none of them again (a frame the plan did not see may fail where the
/// whole write would have refused it before creating the file). A frame more or fewer is an error.
pub struct FrameWriter {
    kind: WriterKind,
    path: PathBuf,
    warnings: Vec<Notice>,
    /// Frames the plan saw, and written so far
    seen: usize,
    written: usize,
}

enum WriterKind {
    Dump(crate::writers::lammps_dump::DumpWriter),
    Extxyz(crate::writers::extxyz::ExtxyzWriter),
}

impl FrameWriter {
    /// The next frame the plan saw
    pub fn write(&mut self, frame: &Frame) -> Result<()> {
        if self.written == self.seen {
            bail!("{}: a frame more than the {} the writer saw before the file was created", self.path.display(), self.seen);
        }
        self.written += 1;
        match &mut self.kind {
            WriterKind::Dump(w) => w.write(frame),
            WriterKind::Extxyz(w) => w.write(frame),
        }
    }

    /// The file and the notes, as [`write_numbered`] reports them
    pub fn finish(self) -> Result<WriteReport> {
        if self.written < self.seen {
            bail!("{}: {} of the {} frames seen were written", self.path.display(), self.written, self.seen);
        }
        match self.kind {
            WriterKind::Dump(w) => w.finish()?,
            WriterKind::Extxyz(w) => w.finish()?,
        }
        Ok(WriteReport { files: vec![self.path], warnings: self.warnings })
    }
}

/// The files [`write_numbered`] writes frames numbered `numbers` to: `path` itself when
/// `format` holds several frames or there is one frame, else one per frame, numbered
/// before the extension (`out_0010.vasp`). Known before writing, so a caller can check
/// none of them is its input (review 2026-11-22, review of the D6-1 fix)
pub fn numbered_paths(path: &Path, format: Format, numbers: &[usize]) -> Vec<PathBuf> {
    if format.multi_frame() || numbers.len() <= 1 {
        return vec![path.to_path_buf()];
    }
    let width = index_width(numbers.iter().copied().max().expect("several frames"));
    numbers.iter().map(|&n| indexed_path(path, n, width)).collect()
}

fn write_one(traj: &Trajectory, path: &Path, format: Format, opts: &WriteOptions) -> Result<()> {
    match format {
        Format::Xyz => write_xyz(traj, path),
        Format::Extxyz => write_extxyz_with(traj, path, StressKey::Stress, opts.drop_partial),
        Format::Pdb => write_pdb(traj, path),
        Format::LammpsDump => write_lammps_dump(traj, path, opts.units, opts.drop_partial),
        Format::Cif => write_cif(traj, path),
        Format::Poscar => write_poscar(traj, path),
        Format::LammpsData => write_lammps_data(traj, path, opts.drop_partial),
        other @ (Format::QeInput | Format::Cp2kInput | Format::Cp2kRestart | Format::Aimd(_)
            | Format::Deepmd) => bail!("unsupported output format: {}", other.name()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ferro_core::{Atom, Cell, Frame};
    use nalgebra::Vector3;

    use crate::testutil::write_tmp;

    /// What read_each hands on, as clones, with its summary; the frames are compared through
    /// their Debug text, which holds every field
    fn each_of(path: &Path, format: Option<Format>, opts: &ReadOptions) -> Result<(Vec<Frame>, ReadEach)> {
        let mut frames = Vec::new();
        let summary = read_each(path, format, opts, |k, f| {
            assert_eq!(k, frames.len(), "frames are numbered in order");
            frames.push(f.clone());
            Ok(())
        })?;
        Ok((frames, summary))
    }

    fn whole_of(path: &Path, format: Option<Format>, opts: &ReadOptions) -> Result<(Trajectory, ReadReport)> {
        match format {
            Some(f) => read_as(path, f, opts),
            None => read(path, opts),
        }
    }

    /// Review 2026-12-10 D2 step 1: frame by frame or whole, a read gives the same frames,
    /// metadata, notices and errors; read_each's per-frame checks mirror read_as's whole ones
    #[test]
    fn read_each_hands_on_the_frames_read_as_gives() {
        let fixture = |name: &str| PathBuf::from(concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/")).join(name);
        let real = ReadOptions { units: Some(LammpsUnits::Real), ..Default::default() };
        let none = ReadOptions::default();
        let typed = ReadOptions { type_map: Some(vec![(1, "Zr".into()), (2, "O".into())]), ..Default::default() };
        let dump_frame = |step: usize, x: f64| format!(
            "ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n2\nITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n\
             ITEM: ATOMS id type x y z\n1 1 {x} 0 0\n2 2 5 5 5\n");
        let typed_dump = write_tmp("each_typed.lammpstrj", &format!("{}{}{}", dump_frame(0, 1.0), dump_frame(1, 1.5), dump_frame(2, 2.0)));
        let xyz_cut = write_tmp("each_cut.xyz", "2\nfirst\nC 0 0 0\nC 1.4 0 0\n2\nsecond\nC 0 0 0.1\nC 1.4 0 0.1\n2\nthird\nC 0 0\n");
        let ext_in_xyz = write_tmp("each_ext.xyz", "1\nLattice=\"5 0 0 0 5 0 0 0 5\" Properties=species:S:1:pos:R:3\nFe 0 0 0\n");
        let mace = write_tmp("each_mace.extxyz", "1\nLattice=\"5 0 0 0 5 0 0 0 5\" \
            Properties=species:S:1:pos:R:3:REF_forces:R:3 config_type=bulk\nFe 0 0 0 0.1 0 0\n\
            1\nLattice=\"5 0 0 0 5 0 0 0 5\" Properties=species:S:1:pos:R:3 config_type=slab\nFe 0 0 0.5\n");
        let poscar = write_tmp("POSCAR_each", "Fe\n1.0\n2.87 0 0\n0 2.87 0\n0 0 2.87\nFe\n2\nDirect\n0 0 0\n0.5 0.5 0.5\n");
        let cases: Vec<(PathBuf, Option<Format>, &ReadOptions)> = vec![
            (fixture("43Z43P15A_NPT_5.lammpstrj"), None, &real),
            (fixture("triclinic_2frames.lammpstrj"), None, &none),
            (typed_dump.clone(), None, &typed),
            (xyz_cut, None, &none),
            (ext_in_xyz.clone(), None, &none),
            (ext_in_xyz, Some(Format::Extxyz), &none),
            (mace, None, &none),
            (poscar, None, &none),
        ];
        for (path, format, opts) in cases {
            let (traj, report) = whole_of(&path, format, opts).unwrap();
            let (frames, each) = each_of(&path, format, opts).unwrap();
            let name = path.display();
            assert_eq!(each.n_frames, traj.n_frames(), "{name}");
            assert_eq!(format!("{frames:?}"), format!("{:?}", traj.frames), "{name}");
            assert_eq!(format!("{:?}", each.metadata), format!("{:?}", traj.metadata), "{name}");
            assert_eq!(each.report.warnings, report.warnings, "{name}");
        }

        // A type map renames every frame, and frames on one raw table share one renamed table
        let (frames, _) = each_of(&typed_dump, None, &typed).unwrap();
        assert_eq!(frames[2].atom(0).element, "Zr");
        assert!(frames[1].shares_sites_with(&frames[0]) && frames[2].shares_sites_with(&frames[1]));

        // The same errors: a position not finite, no frame, a type map off a dump, a bad symbol
        let nan = write_tmp("each_nan.xyz", "1\na\nC 0 0 0\n1\nb\nC nan 0 0\n");
        let empty = write_tmp("each_empty.xyz", "");
        let bad_map = ReadOptions { type_map: Some(vec![(1, "Xx".into())]), ..Default::default() };
        // An extended XYZ in a .xyz: every error, the checks' too, carries the hint (review of 80948ce)
        let nan_ext = write_tmp("each_nan_ext.xyz", "1\nLattice=\"5 0 0 0 5 0 0 0 5\" Properties=species:S:1:pos:R:3\nFe nan 0 0\n");
        let cut_ext = write_tmp("each_cut_ext.xyz", "2\nLattice=\"5 0 0 0 5 0 0 0 5\" Properties=species:S:1:pos:R:3\nFe 0 0 0\n");
        for (path, opts) in [(&nan, &none), (&empty, &none), (&nan, &typed), (&typed_dump, &bad_map),
                             (&nan_ext, &none), (&nan_ext, &typed), (&cut_ext, &none)] {
            let whole = format!("{:#}", whole_of(path, None, opts).unwrap_err());
            let each = format!("{:#}", each_of(path, None, opts).unwrap_err());
            assert_eq!(each, whole, "{}", path.display());
        }
    }

    /// Review 2026-12-10 F8-7: the one judgement behind read_as, the CLI and the Python binding
    #[test]
    fn a_read_option_fits_its_format_or_names_the_misfit() {
        use ReadOptionMisfit::*;
        let (dump, data) = (Some(Format::LammpsDump), Some(Format::LammpsData));
        for (format, type_map, atom_style, want) in [
            (dump, true, false, None),
            (Some(Format::Xyz), true, true, Some(TypeMapNotDump)),
            (None, true, true, Some(TypeMapNotDump)),
            (data, true, false, Some(TypeMapNotDump)),
            (data, false, false, Some(NoAtomStyle)),
            (data, false, true, None),
            (None, false, false, None),
            (Some(Format::Xyz), false, false, None),
        ] {
            assert_eq!(ReadOptionMisfit::of(format, type_map, atom_style), want, "{format:?} {type_map} {atom_style}");
        }
    }

    fn one_atom_traj() -> Trajectory {
        let mut frame = Frame::new();
        frame.cell = Some(Cell::from_lengths_angles(10.0, 10.0, 10.0, 90.0, 90.0, 90.0).unwrap());
        frame.pbc = [true; 3];
        frame.add_atom(Atom::new("Si", Vector3::new(0.0, 0.0, 0.0)));
        Trajectory { frames: vec![frame], metadata: Default::default() }
    }

    fn tmp_dir(name: &str) -> PathBuf {
        crate::testutil::fresh_dir(&format!("ferro_format_{name}"))
    }

    fn read_plain(path: &Path) -> Result<Trajectory> {
        Ok(read(path, &ReadOptions::default())?.0)
    }

    /// Files that hold no frame are errors, not an empty trajectory with exit code 0.
    #[test]
    fn zero_frames_is_an_error() {
        let dir = tmp_dir("zero");
        for (name, text) in [
            ("empty.xyz", ""),
            ("empty.extxyz", ""),
            ("no_atoms.pdb", "REMARK nothing here\nEND\n"),
            ("no_step.lammpstrj", ""),
        ] {
            let p = dir.join(name);
            std::fs::write(&p, text).unwrap();
            let err = read_plain(&p).unwrap_err();
            assert!(format!("{err:#}").contains("no frame found"), "{name}: {err:#}");
        }
    }

    /// A nan / inf coordinate is refused as a nan cell is, in every format (review 2026-11-13 C1-12)
    #[test]
    fn a_coordinate_that_is_not_finite_is_an_error() {
        let dir = tmp_dir("nonfinite");
        let opts = ReadOptions { atom_style: Some(crate::AtomStyle::Atomic), ..Default::default() };
        for (name, text) in [
            ("x.lammpstrj", "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\nITEM: BOX BOUNDS pp pp pp\n\
                             0 10\n0 10\n0 10\nITEM: ATOMS id element x y z\n1 Si @ 1 1\n"),
            ("x.data", "test\n\n1 atoms\n1 atom types\n\n0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\n\
                        Masses\n\n1 28.0855\n\nAtoms # atomic\n\n1 1 @ 1 1\n"),
            ("x.in", "&control\n/\n&system\n ibrav = 0, nat = 1, ntyp = 1\n/\n&electrons\n/\n\
                      ATOMIC_SPECIES\nSi 28.0855 Si.upf\nCELL_PARAMETERS angstrom\n10 0 0\n0 10 0\n0 0 10\n\
                      ATOMIC_POSITIONS angstrom\nSi @ 1 1\n"),
        ] {
            let p = dir.join(name);
            std::fs::write(&p, text.replace('@', "1.0")).unwrap();
            read(&p, &opts).unwrap_or_else(|e| panic!("{name}: {e:#}"));
            for bad in ["nan", "inf"] {
                std::fs::write(&p, text.replace('@', bad)).unwrap();
                let err = format!("{:#}", read(&p, &opts).unwrap_err());
                assert!(err.contains("frame 0, atom 0 (both 0-based)") && err.contains("not finite"), "{name}: {err}");
            }
        }
    }

    /// A `.xyz` is plain XYZ by its name, whatever its content (user decision 2026-12-09). An
    /// extended XYZ inside (ASE, GPUMD's `train.xyz`, ferro's own `dataset --type nep`) keeps
    /// its atoms and positions and loses the rest, so the read says so and names the way out.
    #[test]
    fn an_extended_xyz_named_xyz_is_read_as_plain_xyz_with_a_note() {
        let dir = tmp_dir("xyz");
        let note_of = |name: &str, text: &str| {
            let p = dir.join(name);
            std::fs::write(&p, text).unwrap();
            assert_eq!(Format::detect(&p).unwrap(), Format::Xyz, "{name}");
            let (t, report) = read(&p, &ReadOptions::default()).unwrap();
            assert!(t.frames[0].cell.is_none(), "{name}: plain XYZ has no cell");
            let notes: Vec<String> = report.warnings.iter().map(|n| format!("{:?} {}", n.line, n.message)).collect();
            notes.join("\n")
        };

        // ASE: Lattice + Properties; GPUMD's lower-case keys
        let ase = "1\nLattice=\"5 0 0 0 5 0 0 0 5\" \
            Properties=species:S:1:pos:R:3:forces:R:3 energy=-1.5 pbc=\"T T T\"\nSi 0 0 0 0.1 0.2 0.3\n";
        for (name, text) in [
            ("ase.xyz", ase),
            ("gpumd.xyz", "1\nlattice=\"5 0 0 0 5 0 0 0 5\" \
                properties=species:S:1:pos:R:3:force:R:3 energy=-2.0\nSi 0 0 0 0.1 0.2 0.3\n"),
        ] {
            let n = note_of(name, text);
            assert!(n.starts_with("Some(2) ") && n.contains("--format-in extxyz") && n.contains("format=\"extxyz\""), "{name}: {n}");
        }
        // Named as extended XYZ, it reads whole
        let p = dir.join("ase.txt");
        std::fs::write(&p, ase).unwrap();
        let f = &read_as(&p, Format::Extxyz, &ReadOptions::default()).unwrap().0.frames[0];
        assert!(f.cell.is_some() && f.forces().is_some() && f.energy == Some(-1.5));

        // Plain XYZ, including a CP2K trajectory comment with `=` in it, gets no note
        assert_eq!(note_of("plain.xyz", "2\ni = 0, time = 0.000, E = -1.0\nO 0 0 0\nH 0 0 1\n"), "");

        // The species column not first (OVITO): plain XYZ cannot read it, and the error names
        // the way out, as the note does (review of 96feab1)
        let p = dir.join("ovito.xyz");
        std::fs::write(&p, "1\nLattice=\"5 0 0 0 5 0 0 0 5\" Properties=pos:R:3:species:S:1\n0 0 0 Si\n").unwrap();
        let e = format!("{:#}", read(&p, &ReadOptions::default()).unwrap_err());
        assert!(e.contains("line 2 of") && e.contains("--format-in extxyz"), "{e}");
        assert_eq!(read_as(&p, Format::Extxyz, &ReadOptions::default()).unwrap().0.frames[0].element(0), "Si");
        // A plain .xyz that fails gets no such hint
        let p = dir.join("bad.xyz");
        std::fs::write(&p, "1\nplain\n0 0 0 Si\n").unwrap();
        let e = format!("{:#}", read(&p, &ReadOptions::default()).unwrap_err());
        assert!(!e.contains("--format-in"), "{e}");
    }

    /// The read-only formats are refused on write, and leave no empty file behind.
    #[test]
    fn read_only_formats_are_rejected_on_write() {
        let traj = one_atom_traj();
        let dir = tmp_dir("ro");
        for ext in ["inp", "restart", "in", "qe", "qein", "out", "xml"] {
            let path = dir.join(format!("t.{ext}"));
            let err = write(&traj, &path, &WriteOptions { units: Some(LammpsUnits::Real), ..Default::default() }).unwrap_err();
            assert!(err.to_string().contains("unsupported output format"), ".{ext}: {err}");
            assert!(!path.exists(), ".{ext} must not leave a file");
        }
    }

    #[test]
    fn multi_frame_follows_the_name() {
        for (name, multi) in [
            ("t.xyz", true), ("t.extxyz", true), ("t.pdb", true), ("t.cif", false),
            ("t.dump", true), ("t.lammpstrj", true),
            ("POSCAR", false), ("CONTCAR", false), ("poscar", false),
            ("t.vasp", false), ("t.poscar", false), ("t.pos", false), ("conf_0000.vasp", false),
            ("t.lmp", false), ("t.data", false), ("t.lammps", false),
            ("T.XYZ", true), ("T.CIF", false),
        ] {
            assert_eq!(Format::for_output(Path::new(name)).unwrap().multi_frame(), multi, "{name}");
        }
        // A prefix match, not a substring match
        assert!(Format::for_output(Path::new("run1_POSCAR")).is_err());
    }

    /// Several frames to a one-structure format: one file per frame, named by position
    /// (`write`) or by the numbers given (`write_numbered`).
    #[test]
    fn single_structure_formats_split_into_numbered_files() {
        let mut traj = one_atom_traj();
        traj.frames.push(traj.frames[0].clone());
        traj.frames.push(traj.frames[0].clone());
        let dir = tmp_dir("split");
        let made = write(&traj, &dir.join("conf.cif"), &WriteOptions::default()).unwrap().files;
        assert_eq!(made, ["conf_0000.cif", "conf_0001.cif", "conf_0002.cif"].map(|n| dir.join(n)));
        let made = write_numbered(&traj, &dir.join("POSCAR"), Format::Poscar, &WriteOptions::default(), Some(&[0, 50, 12345])).unwrap().files;
        assert_eq!(made, ["POSCAR_00000", "POSCAR_00050", "POSCAR_12345"].map(|n| dir.join(n)));
        assert!(made.iter().all(|p| p.is_file()));
        let one = write(&traj, &dir.join("all.extxyz"), &WriteOptions::default()).unwrap().files;
        assert_eq!(read_plain(&one[0]).unwrap().n_frames(), 3);
    }

    /// XYZ drops the cell, and says so; a frame without a periodic cell, or a format with one, is silent.
    #[test]
    fn a_cell_written_to_xyz_is_noted_as_dropped() {
        let dir = tmp_dir("xyz_cell");
        let made = write(&one_atom_traj(), &dir.join("c.xyz"), &WriteOptions::default()).unwrap();
        assert_eq!(made.warnings.len(), 1);
        assert_eq!(made.warnings[0].level, crate::notice::Level::Note);
        assert!(made.warnings[0].message.ends_with("the cell is dropped; write extxyz or POSCAR to keep it"),
                "{:?}", made.warnings);
        // A trajectory is pointed at extxyz alone: POSCAR would be one file per frame
        let mut two = one_atom_traj();
        two.frames.push(two.frames[0].clone());
        two.frames[1].pbc = [false; 3];
        let made = write(&two, &dir.join("t.xyz"), &WriteOptions::default()).unwrap();
        assert!(made.warnings[0].message.ends_with("the cells of 1 of 2 frames are dropped; write extxyz to keep it"),
                "{:?}", made.warnings);
        let kept = write(&one_atom_traj(), &dir.join("c.extxyz"), &WriteOptions::default()).unwrap();
        assert!(kept.warnings.is_empty(), "{:?}", kept.warnings);
        // No cell, or a molecule in a box (pbc all false): no periodicity is lost
        for cell in [None, one_atom_traj().frames[0].cell.clone()] {
            let mut bare = one_atom_traj();
            bare.frames[0].cell = cell;
            bare.frames[0].pbc = [false; 3];
            let none = write(&bare, &dir.join("n.xyz"), &WriteOptions::default()).unwrap();
            assert!(none.warnings.is_empty(), "{:?}", none.warnings);
        }
    }

    /// A dump folds `<element>_<suffix>` labels into its name column and drops any other: the
    /// write names those in a note, as the manual says (review 2026-11-22 D3-4)
    #[test]
    fn a_label_a_dump_cannot_fold_is_named_in_a_note() {
        let mut traj = one_atom_traj();
        let f = &mut traj.frames[0];
        f.add_atom(Atom::new("O", Vector3::new(1.0, 0.0, 0.0)));
        f.add_atom(Atom::new("Zn", Vector3::new(2.0, 0.0, 0.0)));
        f.sites_mut()[0].label = Some("Si_3".into());
        f.sites_mut()[1].label = Some("O1".into());
        f.sites_mut()[2].label = Some("Zn".into());
        let made = write(&traj, &tmp_dir("dump_label").join("l.dump"), &WriteOptions::default()).unwrap();
        assert_eq!(made.warnings.len(), 1, "{:?}", made.warnings);
        let m = &made.warnings[0].message;
        assert!(m.starts_with("1 site label(s) not of the form <element>_<suffix> (O1):"),
            "folded Si_3 and Zn = element are not lost: {m}");
        let kept = write(&traj, &tmp_dir("dump_label").join("l.extxyz"), &WriteOptions::default()).unwrap();
        assert!(kept.warnings.is_empty(), "{:?}", kept.warnings);

        // The element in another case is a label too; past five labels the rest are counted,
        // the first met named (O1 to O4 before O10, not string order)
        let mut many = one_atom_traj();
        let f = &mut many.frames[0];
        f.sites_mut()[0].label = Some("si".into());
        for k in 1..=11 {
            f.add_atom(Atom::new("O", Vector3::new(k as f64, 0.0, 0.0)));
            f.sites_mut()[k].label = Some(format!("O{k}"));
        }
        let made = write(&many, &tmp_dir("dump_label").join("m.dump"), &WriteOptions::default()).unwrap();
        let m = &made.warnings[0].message;
        assert!(m.starts_with("12 site label(s) not of the form <element>_<suffix> (si, O1, O2, O3, O4 and 7 more):"), "{m}");
    }

    /// POSCAR, CIF, PDB and LAMMPS data store no pbc and read back T T T: a slab written to
    /// them says so; extxyz and dump keep it and say nothing (review 2026-11-22 D3-3)
    #[test]
    fn a_partial_pbc_written_where_it_reads_back_periodic_is_noted() {
        let mut traj = one_atom_traj();
        traj.frames[0].pbc = [true, true, false];
        let dir = tmp_dir("pbc_note");
        for name in ["POSCAR", "s.cif", "s.pdb", "s.data"] {
            let made = write(&traj, &dir.join(name), &WriteOptions::default()).unwrap();
            assert_eq!(made.warnings.len(), 1, "{name}: {:?}", made.warnings);
            let m = &made.warnings[0].message;
            assert!(m.contains("stores no pbc: pbc = T T F reads back as periodic"), "{name}: {m}");
            // LAMMPS data reads back only with an atom style; the other three show it
            if name != "s.data" {
                assert_eq!(read_plain(&dir.join(name)).unwrap().frames[0].pbc, [true; 3], "{name}");
            }
        }
        for name in ["s.extxyz", "s.dump"] {
            let made = write(&traj, &dir.join(name), &WriteOptions::default()).unwrap();
            assert!(made.warnings.is_empty(), "{name}: {:?}", made.warnings);
            assert_eq!(read_plain(&dir.join(name)).unwrap().frames[0].pbc, [true, true, false], "{name}");
        }

        // A 1 x 1 x 1 cubic PDB cell is the placeholder for no cell: it reads back F F F, not
        // T T T. A molecule (F F F) loses its box, a slab its whole cell: one note each, no pbc
        // note beside it
        let mut molecule = one_atom_traj();
        molecule.frames[0].cell = Some(Cell::from_lengths_angles(1.0, 1.0, 1.0, 90.0, 90.0, 90.0).unwrap());
        for pbc in [[false; 3], [true, true, false]] {
            molecule.frames[0].pbc = pbc;
            let made = write(&molecule, &dir.join("m.pdb"), &WriteOptions::default()).unwrap();
            assert_eq!(made.warnings.len(), 1, "{pbc:?}: {:?}", made.warnings);
            assert!(made.warnings[0].message.starts_with("the cell is 1 x 1 x 1 cubic, written as CRYST1"),
                    "{:?}", made.warnings);
        }
        let mut two = molecule.clone();
        two.add_frame(molecule.frames[0].clone());
        let made = write(&two, &dir.join("m.pdb"), &WriteOptions::default()).unwrap();
        assert!(made.warnings[0].message.starts_with("2 of 2 frames have a 1 x 1 x 1 cubic cell"),
                "{:?}", made.warnings);
        // A slab written to XYZ is not pointed at POSCAR, which loses its pbc
        let made = write(&traj, &dir.join("s.xyz"), &WriteOptions::default()).unwrap();
        assert!(made.warnings[0].message.ends_with("write extxyz to keep it"), "{:?}", made.warnings);
    }

    /// A left-handed cell reaches LAMMPS, CIF and PDB as its mirror image: the box is
    /// right-handed by construction, and lengths and angles read back right-handed. The
    /// write says so; a right-handed cell and other formats say nothing.
    #[test]
    fn a_left_handed_cell_stored_as_lengths_and_angles_is_mirrored_with_a_warning() {
        let mut traj = one_atom_traj();
        let f = &mut traj.frames[0];
        f.add_atom(Atom::new("O", Vector3::new(1.0, 2.0, 3.0)));
        let right = write(&traj, &tmp_dir("hand_r").join("r.data"), &WriteOptions::default()).unwrap();
        assert!(right.warnings.is_empty(), "{:?}", right.warnings);
        // c -> -c: same lengths and angles, opposite handedness
        let f = &mut traj.frames[0];
        let mut m = f.cell.as_ref().unwrap().matrix;
        m.set_row(2, &(-m.row(2)));
        f.cell = Some(Cell::from_matrix(m));
        let dir = tmp_dir("hand_l");
        for name in ["l.data", "l.dump", "l.cif", "l.pdb"] {
            let made = write(&traj, &dir.join(name), &WriteOptions::default()).unwrap();
            assert_eq!(made.warnings.len(), 1, "{name}");
            assert!(made.warnings[0].message.contains("1 of 1 frames have a left-handed cell"), "{name}");
        }
        // PDB keeps 3 decimals
        for name in ["l.dump", "l.cif", "l.pdb"] {
            let back = read_plain(&dir.join(name)).unwrap();
            let p = back.frames[0].positions()[1];
            assert!((p - Vector3::new(1.0, 2.0, -3.0)).norm() < 1e-3, "{name}: same fractional coordinates, z flipped: {p}");
        }
        for name in ["l.extxyz", "POSCAR"] {
            let kept = write(&traj, &dir.join(name), &WriteOptions::default()).unwrap();
            assert!(kept.warnings.is_empty(), "{name}: {:?}", kept.warnings);
        }
    }

    /// A frame refused partway through a split leaves no files behind: the frames
    /// before it used to stay on disk next to the error.
    #[test]
    fn a_refused_frame_leaves_no_split_files() {
        let mut traj = one_atom_traj();
        let mut bad = traj.frames[0].clone();
        let mut na = Atom::new("Na", Vector3::new(1.0, 0.0, 0.0));
        na.charge = Some(1.0);
        bad.add_atom(na);
        traj.frames.push(bad);
        let dir = tmp_dir("split_refused");
        let e = write(&traj, &dir.join("conf.data"), &WriteOptions::default()).unwrap_err();
        assert!(format!("{e:#}").contains("have a charge"), "{e:#}");
        assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 0, "files were left behind");

        // An earlier run's products survive a refused rewrite (review 2026-11-22 D3-11)
        let mut good = one_atom_traj();
        good.frames.push(good.frames[0].clone());
        let files = write(&good, &dir.join("conf.data"), &WriteOptions::default()).unwrap().files;
        let before: Vec<String> = files.iter().map(|f| std::fs::read_to_string(f).unwrap()).collect();
        traj.frames[0].positions_mut()[0].x = 0.5;
        write(&traj, &dir.join("conf.data"), &WriteOptions::default()).unwrap_err();
        let after: Vec<String> = files.iter().map(|f| std::fs::read_to_string(f).unwrap()).collect();
        assert_eq!(after, before, "the earlier products were changed or removed");
        assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 2, "a .part file was left behind");

        // A frame's name taken by a directory is refused before any file is replaced: the
        // renames used to stop there, the frames before it replaced and the rest left as .part
        let blocked = files[1].clone();
        std::fs::remove_file(&blocked).unwrap();
        std::fs::create_dir(&blocked).unwrap();
        let e = write(&good, &dir.join("conf.data"), &WriteOptions::default()).unwrap_err();
        assert!(format!("{e:#}").contains("is a directory"), "{e:#}");
        assert_eq!(std::fs::read_to_string(&files[0]).unwrap(), before[0], "a product was replaced");
        assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 2, "a .part file was left behind");
    }

    /// The extension comes before the POSCAR / CONTCAR prefix (user decision 2026-12-09), so
    /// ferro's own `POSCAR_left.cif` is a CIF (review 2026-11-22 D3-7); the prefix decides only
    /// a name whose extension says nothing, as VASP writes them. Reading and writing alike.
    #[test]
    fn the_extension_wins_over_a_poscar_prefix() {
        for (name, want) in [
            ("POSCAR_left.cif", Some(Format::Cif)), ("POSCAR.data", Some(Format::LammpsData)),
            ("CONTCAR.xyz", Some(Format::Xyz)), ("poscar_x.EXTXYZ", Some(Format::Extxyz)),
            ("POSCAR", Some(Format::Poscar)), ("CONTCAR_relaxed", Some(Format::Poscar)),
            ("POSCAR.0001", Some(Format::Poscar)), ("CONTCAR.out", Some(Format::Poscar)),
            ("run1_POSCAR", None),
        ] {
            assert_eq!(Format::from_name(Path::new(name)), want, "{name}");
        }
        assert_eq!(Format::for_output(Path::new("POSCAR_x.extxyz")).unwrap(), Format::Extxyz);

        let dir = tmp_dir("poscar_named_cif");
        let path = dir.join("POSCAR_left.cif");
        write_cif(&one_atom_traj(), &path).unwrap();
        assert_eq!(read_plain(&path).unwrap().n_frames(), 1);
        let path = dir.join("POSCAR_left.data");
        write_one(&one_atom_traj(), &path, Format::LammpsData, &WriteOptions::default()).unwrap();
        let opts = ReadOptions { atom_style: Some(AtomStyle::Full), ..Default::default() };
        assert_eq!(read(&path, &opts).unwrap().0.frames[0].element(0), "Si");
    }

    /// `.vasp` / `.pos` go through the same reader and writer as a POSCAR name,
    /// and an upper-case extension is the same format.
    /// Writing a product by its extension gives back the format the extension was taken from.
    /// An empty trajectory is refused for every format, before any file is made: the
    /// writers used to differ (an error, an empty file, a file holding only END; review
    /// 2026-11-06 A3-13).
    #[test]
    fn an_empty_trajectory_is_refused_for_every_format() {
        let dir = tmp_dir("empty");
        for f in Format::ALL {
            let Some(ext) = f.extension() else { continue };
            let path = dir.join(format!("t.{ext}"));
            let opts = WriteOptions { units: Some(LammpsUnits::Real), ..Default::default() };
            let err = write(&Trajectory::new(), &path, &opts).unwrap_err().to_string();
            assert!(err.contains("empty trajectory"), "{ext}: {err}");
            assert!(!path.exists(), "{ext}");
        }
    }

    /// Every extension of a writable format is a `--format-out` value for it, as `ferro
    /// convert`'s table says; a POSCAR / CONTCAR name is not one (review of f601eaf)
    #[test]
    fn every_writable_format_has_an_extension_naming_it() {
        for f in Format::ALL {
            if f.can_write() {
                for ext in f.extensions() {
                    assert_eq!(Format::for_extension(ext).unwrap(), f, "{ext}");
                    assert_eq!(Format::from_name(Path::new(&format!("a.{ext}"))), Some(f), "{ext}");
                }
            }
        }
        for name in ["poscar_x", "contcar", "CONTCAR"] {
            assert!(Format::for_extension(name).is_err(), "{name}");
        }
    }

    /// Every name the format matrix (`detected_by`) shows must be recognised by `from_name` as
    /// that format. Its extensions come from `extensions()`; what this still guards is the
    /// hand-written rest, the POSCAR / CONTCAR prefixes, which drifted once (CONTCAR, review
    /// 2026-11-06 A3-4). Names that `from_name` knows but the matrix does not list are not
    /// caught here.
    #[test]
    fn every_name_in_the_format_matrix_is_recognised_by_from_name() {
        for f in Format::ALL {
            for tok in f.detected_by().split_whitespace() {
                let (name, want) = match tok {
                    _ if tok.starts_with("banner") || tok.starts_with('(') => continue,
                    _ if f == Format::Deepmd => continue,
                    _ if tok.starts_with('.') => (format!("a{tok}"), f),
                    _ => (tok.replace('*', "_1"), f),
                };
                assert_eq!(Format::from_name(Path::new(&name)), Some(want), "{} lists {tok}", f.name());
            }
        }
    }

    #[test]
    fn vasp_extensions_and_case_round_trip() {
        let traj = one_atom_traj();
        let dir = tmp_dir("vasp");
        for name in ["t.vasp", "t.poscar", "t.pos", "T.VASP", "t.XYZ"] {
            let path = dir.join(name);
            write(&traj, &path, &WriteOptions { units: Some(LammpsUnits::Real), ..Default::default() }).unwrap();
            let back = read_plain(&path).unwrap();
            assert_eq!(back.n_frames(), 1, "{name}");
            assert_eq!(back.frames[0].element(0), "Si", "{name}");
        }
    }

    #[test]
    fn unknown_extension_is_rejected_both_ways() {
        let traj = one_atom_traj();
        let path = tmp_dir("unknown").join("t.nosuchfmt");
        assert!(write(&traj, &path, &WriteOptions::default()).unwrap_err().to_string().contains("unsupported output format"));
        std::fs::write(&path, "hello\n").unwrap();
        let err = format!("{:#}", read_plain(&path).unwrap_err());
        assert!(err.contains("Unsupported input format: .nosuchfmt"), "{err}");
    }

    /// A LAMMPS data file is not read without its atom style, whatever the extension;
    /// a type map on anything but a dump is refused rather than ignored.
    #[test]
    fn lammps_data_needs_an_atom_style() {
        let traj = one_atom_traj();
        let dir = tmp_dir("data");
        for name in ["t.data", "t.lmp", "t.lammps"] {
            let path = dir.join(name);
            write(&traj, &path, &WriteOptions::default()).unwrap();
            let err = read_plain(&path).unwrap_err().to_string();
            assert!(err.contains("atom style"), "{name}: {err}");
            let full = ReadOptions { atom_style: Some(AtomStyle::Full), ..Default::default() };
            assert_eq!(read(&path, &full).unwrap().0.frames[0].element(0), "Si", "{name}");
            let mapped = ReadOptions { type_map: Some(vec![(1, "P".into())]), ..full };
            assert!(read(&path, &mapped).unwrap_err().to_string().contains("LAMMPS dump input only"));
        }
    }

    /// A stray byte in a program log (MPI noise sent through `2>&1`) is an error at
    /// its line, from the banner check and from the reader alike (review C-8; user
    /// decision: strict, not replaced).
    #[test]
    fn a_non_utf8_byte_in_a_log_names_its_line() {
        let mut bytes = std::fs::read(concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/cp2k_sp_v61.out")).unwrap();
        let at = bytes.iter().enumerate().filter(|&(_, &c)| c == b'\n').nth(199).unwrap().0 + 1;
        bytes.insert(at, 0xff);
        let path = tmp_dir("utf8").join("bad.out");
        std::fs::write(&path, &bytes).unwrap();
        let err = format!("{:#}", read_plain(&path).unwrap_err());
        assert!(err.contains("line 201, column 1: byte 0xff"), "{err}");
        let err = format!("{:#}", read_as(&path, Format::Aimd(AimdFormat::Cp2kSp), &ReadOptions::default()).unwrap_err());
        assert!(err.contains("line 201, column 1: byte 0xff"), "{err}");
    }

    /// Program outputs and DeePMD systems are found by content and by directory, so
    /// `convert` / `info` / `traj` read them like any structure file (review C-2).
    #[test]
    fn program_outputs_and_deepmd_systems_are_detected() {
        let fx = Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/../tests"));
        for (name, want) in [
            ("vasp_OUTCAR_2frames", Format::Aimd(AimdFormat::VaspOutcar)),
            ("vasp651_sp/frame_0011/OUTCAR", Format::Aimd(AimdFormat::VaspOutcar)),
            ("vasp651_sp/frame_0011/vasprun.xml", Format::Aimd(AimdFormat::VaspXml)),
            ("cp2k_sp_v61.out", Format::Aimd(AimdFormat::Cp2kSp)),
        ] {
            let path = fx.join(name);
            assert_eq!(Format::detect(&path).unwrap(), want, "{name}");
            let (traj, report) = read(&path, &ReadOptions::default()).unwrap();
            assert!(traj.n_frames() >= 1 && report.aimd.is_some(), "{name}");
        }

        let dir = tmp_dir("deepmd");
        let mut traj = one_atom_traj();
        traj.frames[0].energy = Some(-1.0);
        traj.frames[0].set_forces(Some(vec![Vector3::zeros()])).unwrap();
        crate::write_deepmd_npy(&traj, &dir).unwrap();
        assert_eq!(Format::detect(&dir).unwrap(), Format::Deepmd);
        assert_eq!(read_plain(&dir).unwrap().frames[0].element(0), "Si");
        let err = Format::detect(dir.join("set.000").as_path()).unwrap_err().to_string();
        assert!(err.contains("not a DeePMD system"), "{err}");
    }

    /// A named format is read as that format whatever the file is called; every
    /// label names a distinct format, and an unknown one lists the choices.
    #[test]
    fn a_label_reads_a_file_whatever_its_name() {
        for (i, (a, fa)) in Format::LABELS.iter().enumerate() {
            assert!(Format::LABELS[i + 1..].iter().all(|(_, fb)| fb != fa), "{a}: two labels for one format");
        }
        // A format missing here cannot be named by `--format-in` or Python `read(format=)`
        for f in Format::ALL {
            assert!(Format::LABELS.iter().any(|(_, l)| *l == f), "{}: no label", f.name());
        }
        assert_eq!(Format::from_label("QE/IN").unwrap(), Format::QeInput);
        let err = Format::from_label("qe").unwrap_err().to_string();
        assert!(err.contains("qe/in | qe/pw"), "{err}");

        let dir = tmp_dir("label");
        let text = "&SYSTEM\n ibrav = 0\n nat = 1\n ntyp = 1\n/\n\
            ATOMIC_SPECIES\nSi 28.085 Si.UPF\n\
            CELL_PARAMETERS angstrom\n5 0 0\n0 5 0\n0 0 5\n\
            ATOMIC_POSITIONS angstrom\nSi 0 0 0\n";
        for name in ["pw.qein", "pw.txt"] {
            std::fs::write(dir.join(name), text).unwrap();
        }
        assert_eq!(Format::detect(&dir.join("pw.qein")).unwrap(), Format::QeInput);
        assert!(read_plain(&dir.join("pw.txt")).is_err(), ".txt says nothing");
        let (t, _) = read_as(&dir.join("pw.txt"), Format::from_label("qe/in").unwrap(), &ReadOptions::default()).unwrap();
        assert_eq!(t.frames[0].element(0), "Si");

        let fx = Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/vasp_OUTCAR_2frames"));
        let (t, _) = read_as(fx, Format::from_label("vasp/outcar").unwrap(), &ReadOptions::default()).unwrap();
        assert_eq!(t.n_frames(), 2);
    }

    /// The name picks the reader: `.cube` in any case goes to the cube reader, anything
    /// else to CHGCAR. The same CHGCAR text under a `.cube` name fails as a cube (review D-10)
    #[test]
    fn read_charge_grid_dispatches_on_the_extension() {
        let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("../tests/CHGCAR_2atoms");
        let text = std::fs::read_to_string(&fixture).unwrap();
        let (frame, chg) = read_charge_grid(&fixture).unwrap();
        assert_eq!((frame.n_atoms(), chg.shape), (2, [8, 8, 8]));
        for name in ["ferro_grid_dispatch.cube", "ferro_grid_dispatch.CUBE"] {
            let as_cube = crate::testutil::write_tmp(name, &text);
            assert!(read_charge_grid(&as_cube).is_err(), "{name} must go to the cube reader");
        }
        let as_chgcar = crate::testutil::write_tmp("ferro_grid_dispatch_AECCAR0", &text);
        assert_eq!(read_charge_grid(&as_chgcar).unwrap().1.shape, [8, 8, 8]);
    }

    /// Three frames for the frame-by-frame writer: a label a dump folds (`Fe_2`) and one it
    /// drops (`Fe1`), a left-handed cell in frame 1, velocities in frame 2 and, with `bad`, a
    /// partial charge column in frame 2 besides
    fn plan_traj(bad: bool) -> Trajectory {
        let mut traj = Trajectory::new();
        for k in 0..3 {
            let mut f = crate::testutil::bcc_fe();
            f.sites_mut()[0].label = Some("Fe_2".into());
            f.sites_mut()[1].label = Some("Fe1".into());
            if k == 1 {
                let c = f.cell.as_mut().unwrap();
                c.matrix = -c.matrix;
            }
            if k == 2 {
                f.set_velocities(Some(vec![Vector3::new(0.01, 0.0, 0.0); f.n_atoms()])).unwrap();
                if bad {
                    let mut atoms: Vec<Atom> = f.atoms().map(|a| a.to_atom()).collect();
                    atoms[0].charge = Some(0.5);
                    let v = f.velocities().map(<[_]>::to_vec);
                    f.set_atoms(atoms);
                    f.set_velocities(v).unwrap();
                }
            }
            traj.add_frame(f);
        }
        traj
    }

    /// WritePlan + FrameWriter on the frames of `traj`, as ferro net writes them
    fn write_by_frame(traj: &Trajectory, path: &Path, format: Format, opts: &WriteOptions) -> Result<WriteReport> {
        let mut plan = WritePlan::new(format, opts)?;
        traj.frames.iter().for_each(|f| plan.see(f));
        let mut w = plan.open(path)?;
        for f in &traj.frames {
            w.write(f)?;
        }
        w.finish()
    }

    #[test]
    fn test_write_plan_gives_the_file_and_notes_of_the_whole_write() {
        let traj = plan_traj(false);
        for (format, units) in [(Format::LammpsDump, Some(LammpsUnits::Metal)), (Format::Extxyz, None)] {
            let opts = WriteOptions { units, drop_partial: false };
            let whole = crate::testutil::tmp_path(&format!("plan_whole.{}", format.extensions()[0]));
            let by_frame = crate::testutil::tmp_path(&format!("plan_frame.{}", format.extensions()[0]));
            let want = write_numbered(&traj, &whole, format, &opts, None).unwrap();
            let got = write_by_frame(&traj, &by_frame, format, &opts).unwrap();
            assert_eq!(std::fs::read(&whole).unwrap(), std::fs::read(&by_frame).unwrap(), "{format:?}");
            assert_eq!(format!("{:?}", got.warnings), format!("{:?}", want.warnings), "{format:?}");
            assert_eq!(got.files, vec![by_frame]);
            if format == Format::LammpsDump {
                // The left-handed frame and the dropped label are both noted
                assert_eq!(want.warnings.len(), 2, "{:?}", want.warnings);
            }
        }
    }

    #[test]
    fn test_write_plan_refuses_as_the_whole_write_and_leaves_no_file() {
        // Velocities without units (any frame) are refused before the partial charges of frame
        // 2, by both; with units, the charges
        let bad = plan_traj(true);
        for units in [None, Some(LammpsUnits::Real)] {
            let opts = WriteOptions { units, drop_partial: false };
            let whole = crate::testutil::tmp_path("plan_refused_whole.lammpstrj");
            let by_frame = crate::testutil::tmp_path("plan_refused_frame.lammpstrj");
            let want = format!("{:#}", write_numbered(&bad, &whole, Format::LammpsDump, &opts, None).unwrap_err());
            let got = format!("{:#}", write_by_frame(&bad, &by_frame, Format::LammpsDump, &opts).unwrap_err());
            assert_eq!(got.replace("plan_refused_frame", "plan_refused_whole"), want);
            assert!(!by_frame.exists(), "{units:?}: a refusal leaves no file");
        }
        let empty = crate::testutil::tmp_path("plan_empty.extxyz");
        let err = write_by_frame(&Trajectory::new(), &empty, Format::Extxyz, &WriteOptions::default()).unwrap_err();
        assert_eq!(err.to_string(), "cannot write an empty trajectory");
        assert!(WritePlan::new(Format::Cif, &WriteOptions::default()).is_err(), "CIF is one file per frame");
    }

    /// FrameWriter takes the frames its plan saw: one more or one fewer is an error
    #[test]
    fn test_frame_writer_takes_as_many_frames_as_seen() {
        let traj = plan_traj(false);
        let path = crate::testutil::tmp_path("plan_count.extxyz");
        let open = || {
            let mut plan = WritePlan::new(Format::Extxyz, &WriteOptions::default()).unwrap();
            traj.frames.iter().for_each(|f| plan.see(f));
            plan.open(&path).unwrap()
        };
        let mut w = open();
        w.write(&traj.frames[0]).unwrap();
        w.write(&traj.frames[1]).unwrap();
        let err = w.finish().unwrap_err().to_string();
        assert!(err.ends_with("2 of the 3 frames seen were written"), "{err}");
        let mut w = open();
        traj.frames.iter().for_each(|f| w.write(f).unwrap());
        let err = w.write(&traj.frames[0]).unwrap_err().to_string();
        assert!(err.contains("a frame more than the 3 the writer saw"), "{err}");
    }
}
