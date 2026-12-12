//! The one table of file formats: how each is recognised, whether it can be
//! written, and whether it holds more than one frame.
//!
//! The CLI and the Python bindings both read and write through [`read`] and
//! [`write`], so a format added here is reachable from both, and the help-page
//! format matrix is generated from [`Format::ALL`] rather than written by hand.

use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use ferro_core::{ChargeGrid, Frame, Trajectory};
use crate::Notice;

use crate::readers::{
    apply_type_map, is_extxyz, read_aimd_as, read_chgcar, read_cif, read_cp2k_inp, read_cube_as_chg,
    read_deepmd_npy, read_extxyz, read_lammps_data, read_lammps_dump,
    read_pdb, read_poscar, read_qe_input, read_xyz, sniff, AimdFormat, AimdStats,
    AtomStyle, LammpsUnits,
};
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
    const WAY_OUT: &str = "read it as extended XYZ (CLI: --format-in extxyz, Python: format=\"extxyz\")";
    let format = Format::detect(path)?;
    // A `.xyz` is plain XYZ by its name (user decision 2026-12-09). An extended XYZ inside either
    // reads with its cell and properties lost, which a note says, or fails outright when its
    // species column is not the first (OVITO's `pos:R:3:species:S:1`), which the error says
    match read_as(path, format, opts) {
        // A file that does not open says nothing of line 2: the read's own error stands
        Err(e) if format == Format::Xyz && is_extxyz(path).unwrap_or(false) => Err(e.context(format!(
            "line 2 of {} declares Lattice= or Properties=, but a .xyz is read as plain XYZ; {WAY_OUT}",
            path.display()))),
        Err(e) => Err(e),
        Ok((traj, mut report)) => {
            if format == Format::Xyz && is_extxyz(path)? {
                report.warnings.push(Notice::note(Some(2), format!(
                    "line 2 declares Lattice= or Properties=, but a .xyz is read as plain XYZ: the \
                     cell, energy, forces and every other property are dropped; to keep them, {WAY_OUT}")));
            }
            Ok((traj, report))
        }
    }
}

/// Reads `path` as the given format.
pub fn read_as(path: &Path, format: Format, opts: &ReadOptions) -> Result<(Trajectory, ReadReport)> {
    // NoAtomStyle is the LammpsData arm's below, which takes the style out
    if ReadOptionMisfit::of(Some(format), opts.type_map.is_some(), opts.atom_style.is_some())
        == Some(ReadOptionMisfit::TypeMapNotDump) {
        bail!("a type map applies to LAMMPS dump input only, not {}", path.display());
    }
    let mut report = ReadReport::default();
    let mut warned = |(traj, w): (Trajectory, Vec<Notice>)| {
        report.warnings.extend(w);
        traj
    };
    let mut traj = match format {
        Format::Xyz => warned(read_xyz(path)?),
        Format::Extxyz => warned(read_extxyz(path)?),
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
            let mut traj = warned(read_lammps_dump(path, opts.units)?);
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
    if let Some(why) = right_handed {
        let left = traj.frames.iter()
            .filter(|f| f.cell.as_ref().is_some_and(|c| c.matrix.determinant() < 0.0)).count();
        if left > 0 {
            warnings.push(Notice::warning(None, format!(
                "{left} of {} frames have a left-handed cell; {why}, \
                 so those frames are written as their mirror image", traj.n_frames())));
        }
    }
    // Each note below ends with `; write extxyz ...`: `dataset collect --type inspect`
    // (ferro-cli cmd/dataset/inspect.rs) cuts its notes there, as its formats are fixed
    // XYZ is the one written format without a cell: a supercell or a slab written to it
    // loses the periodicity it was built for (review 2026-11-13, doubtful item turned fix)
    // A molecule in a box (pbc all false) loses no periodicity; POSCAR is one file per frame,
    // so a trajectory is pointed at extxyz alone, and so is a slab, whose pbc POSCAR loses
    if format == Format::Xyz {
        let periodic = traj.frames.iter().filter(|f| f.cell.is_some() && f.pbc.contains(&true)).count();
        if periodic > 0 {
            let (what, keep) = match traj.n_frames() {
                1 if traj.frames[0].pbc == [true; 3] => ("the cell is".to_string(), "extxyz or POSCAR"),
                1 => ("the cell is".to_string(), "extxyz"),
                n => (format!("the cells of {periodic} of {n} frames are"), "extxyz"),
            };
            warnings.push(Notice::note(None, format!(
                "XYZ stores no cell: {what} dropped; write {keep} to keep it")));
        }
    }
    // These store a cell but no pbc, and read back periodic along all three axes: a slab
    // (T T F) or a molecule in a box loses its pbc as XYZ loses the cell (review 2026-11-22 D3-3).
    // A PDB cell written as `CRYST1 1 1 1 90 90 90` reads back as the placeholder for no cell
    // (readers/pdb.rs), not as periodic: it gets a note of its own, whatever the pbc, as the
    // whole cell is lost (a molecule in a box loses its box). extxyz alone is suggested, since a dump with forces or velocities
    // also needs its units
    if matches!(format, Format::Poscar | Format::Cif | Format::Pdb | Format::LammpsData) {
        let placeholder = |f: &Frame| format == Format::Pdb && f.cell.as_ref().is_some_and(|c| {
            c.lengths().iter().all(|&l| format!("{l:.3}") == "1.000")
                && c.angles().iter().all(|&g| format!("{g:.2}") == "90.00")
        });
        let lost = traj.frames.iter().filter(|f| placeholder(f)).count();
        if lost > 0 {
            let what = match traj.n_frames() {
                1 => "the cell is 1 x 1 x 1 cubic".to_string(),
                n => format!("{lost} of {n} frames have a 1 x 1 x 1 cubic cell"),
            };
            warnings.push(Notice::note(None, format!(
                "{what}, written as CRYST1 1 1 1 90 90 90, \
                 which PDB reads back as the placeholder for no cell; write extxyz to keep it")));
        }
        let partial: Vec<&Frame> = traj.frames.iter()
            .filter(|f| f.pbc != [true; 3] && f.cell.is_some() && !placeholder(f))
            .collect();
        if let Some(first) = partial.first() {
            let pbc = first.pbc.map(|p| if p { "T" } else { "F" }).join(" ");
            let what = match traj.n_frames() {
                1 => format!("pbc = {pbc} reads"),
                n => format!("{} of {n} frames (the first with pbc = {pbc}) read", partial.len()),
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
    if format == Format::LammpsDump {
        // The Vec keeps the order met, the set answers membership: a Vec search per atom is
        // labels x atoms x frames comparisons on a long trajectory
        let mut lost: Vec<&str> = Vec::new();
        let mut seen = std::collections::HashSet::new();
        for l in traj.frames.iter()
            .flat_map(|f| f.atoms())
            .filter_map(|a| a.label.filter(|l| *l != a.element && crate::writers::dump_name(a) == a.element))
        {
            if seen.insert(l) {
                lost.push(l);
            }
        }
        if !lost.is_empty() {
            const SHOWN: usize = 5;
            let names: Vec<&str> = lost.iter().copied().take(SHOWN).collect();
            let more = match lost.len().saturating_sub(SHOWN) {
                0 => String::new(),
                n => format!(" and {n} more"),
            };
            warnings.push(Notice::note(None, format!(
                "{} site label(s) not of the form <element>_<suffix> ({}{more}): the dump's one name \
                 column holds their element and the labels are dropped; write extxyz to keep them",
                lost.len(), names.join(", "))));
        }
    }
    warnings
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
}
