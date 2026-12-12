use std::path::Path;
use crate::Notice;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use ferro_core::data::elements::by_symbol;
use ferro_core::{Cell, Frame, Trajectory};
use ferro_core::units::{convert_energy, convert_time, EnergyUnit, TimeUnit};
use nalgebra::{Matrix3, Vector3};
use anyhow::{bail, Context, Result};
use super::util::FrameSink;

/// One atom line, kept until the frame's lines are sorted by id. The name is borrowed from
/// the line; its element is looked up in the site map when the frame is assembled.
struct AtomRaw<'a> {
    id: usize,
    name: AtomName<'a>,
    pos: Vector3<f64>,
    mass: Option<f64>,
    charge: Option<f64>,
    vel: Option<Vector3<f64>>,
    force: Option<Vector3<f64>>,
}

/// What names an atom: its element / typelabel field, or without either column its type
/// number, the atom then being `X<type>`.
#[derive(Clone, Copy)]
enum AtomName<'a> {
    Column(&'a str),
    Type(usize),
}

/// Where an atom line's fields are, read once per frame from its `ITEM: ATOMS` header.
struct Columns<'a> {
    /// The header's column names, for messages; an atom line has at least this many fields
    names: Vec<&'a str>,
    id: Option<usize>,
    type_no: Option<usize>,
    /// The element column: only it is held to symbol case
    element: Option<usize>,
    /// The column naming the atoms: element, or typelabel without one
    name: Option<usize>,
    charge: Option<usize>,
    mass: Option<usize>,
    pos: [usize; 3],
    /// Whether `pos` holds scaled (fractional) coordinates
    scaled: bool,
    vel: Option<[usize; 3]>,
    force: Option<[usize; 3]>,
}

impl<'a> Columns<'a> {
    /// Reads the `ITEM: ATOMS col1 col2 ...` header. Velocity / force columns need `units`.
    fn from_header(header: &'a str, units: Option<LammpsUnits>) -> std::result::Result<Self, FrameError> {
        let names: Vec<&str> = header
            .trim_start_matches("ITEM: ATOMS")
            .split_whitespace()
            .collect();
        let col: HashMap<&str, usize> = names.iter()
            .enumerate()
            .map(|(idx, &name)| (name, idx))
            .collect();
        let get = |name: &str| col.get(name).copied();

        let dynamic: Vec<&str> = ["vx", "vy", "vz", "fx", "fy", "fz"].into_iter()
            .filter(|c| col.contains_key(c))
            .collect();
        if units.is_none() && !dynamic.is_empty() {
            return Err(FrameError::Invalid(format!(
                "dump has velocity/force columns ({}) whose unit depends on the LAMMPS `units` \
                 command, which this dump does not record (no ITEM: UNITS real|metal; LAMMPS writes \
                 one with `dump_modify units yes`); give it explicitly \
                 (CLI: --units real|metal, Python: units=\"real\"|\"metal\")",
                dynamic.join(" ")
            )));
        }

        // The coordinates are the first complete set of x > xs > xu > xsu (ASE's order); with
        // none of the four complete there are no coordinates to read, an error rather than
        // coordinates silently 0
        let (pos, scaled) = [("x", "y", "z", false), ("xs", "ys", "zs", true),
                             ("xu", "yu", "zu", false), ("xsu", "ysu", "zsu", true)]
            .into_iter()
            .find_map(|(a, b, c, s)| Some(([get(a)?, get(b)?, get(c)?], s)))
            .ok_or_else(|| FrameError::Invalid(
                "ITEM: ATOMS has no complete coordinate columns (x y z, xs ys zs, xu yu zu or xsu ysu zsu)".into()))?;
        // Without any of these every atom used to become type 1, one element under --type-map
        if ["type", "element", "typelabel"].iter().all(|c| !col.contains_key(c)) {
            return Err(FrameError::Invalid(
                "ITEM: ATOMS has no type, element or typelabel column, so nothing names the atoms' elements".into()));
        }

        let triple = |a, b, c| Some([get(a)?, get(b)?, get(c)?]);
        Ok(Self {
            id: get("id"),
            type_no: get("type"),
            element: get("element"),
            name: get("element").or_else(|| get("typelabel")),
            charge: get("q"),
            mass: get("mass"),
            pos,
            scaled,
            vel: triple("vx", "vy", "vz"),
            force: triple("fx", "fy", "fz"),
            names,
        })
    }
}

/// One atom line's fields as written: the caller names the atom, applies the units and
/// restores scaled coordinates.
struct AtomLine<'a> {
    id: usize,
    /// The element or typelabel field; None without either column
    name: Option<&'a str>,
    type_no: Option<usize>,
    pos: Vector3<f64>,
    charge: Option<f64>,
    mass: Option<f64>,
    vel: Option<Vector3<f64>>,
    force: Option<Vector3<f64>>,
}

/// Parses atom line `k` (0-based) of `n`, split into `parts`. `fail` makes its error: a cut
/// on the file's last line, a broken file anywhere else (see `parse_frame`).
fn parse_atom_line<'a>(
    parts: &[&'a str],
    c: &Columns,
    k: usize,
    n: usize,
    fail: impl Fn(String) -> FrameError,
) -> std::result::Result<AtomLine<'a>, FrameError> {
    if parts.len() < c.names.len() {
        return Err(fail(format!(
            "atom line {} of {n} has {} of {} columns",
            k + 1, parts.len(), c.names.len()
        )));
    }
    // A field that does not parse is an error naming it, not a "measured 0"
    let bad = |i: usize| fail(format!("atom line {} of {n}: {} = '{}' is not a number",
                                      k + 1, c.names[i], parts[i]));
    let num = |i: usize| parts[i].parse::<f64>().map_err(|_| bad(i));
    let int = |i: usize| parts[i].parse::<usize>().map_err(|_| bad(i));
    let vec3 = |[cx, cy, cz]: [usize; 3]| -> std::result::Result<Vector3<f64>, FrameError> {
        Ok(Vector3::new(num(cx)?, num(cy)?, num(cz)?))
    };

    let id = c.id.map(int).transpose()?.unwrap_or(0);
    let type_no = c.type_no.map(int).transpose()?;
    let pos = vec3(c.pos)?;
    let charge = c.charge.map(num).transpose()?;
    let mass = c.mass.map(num).transpose()?;
    // A NaN mass would pass the comparison with the table's and read as it
    if let Some(m) = mass.filter(|m| !m.is_finite()) {
        return Err(fail(format!("atom line {} of {n}: mass = '{m}' is not a finite number", k + 1)));
    }
    Ok(AtomLine {
        id,
        name: c.name.map(|i| parts[i]),
        type_no,
        pos,
        charge,
        mass,
        vel: c.vel.map(vec3).transpose()?,
        force: c.force.map(vec3).transpose()?,
    })
}

/// LAMMPS unit system for dump files.
///
/// Positions are always Å in both systems. Differences:
/// - `Real`:  velocities Å/fs, forces kcal/(mol·Å)
/// - `Metal`: velocities Å/ps, forces eV/Å
///
/// No default: a dump records the `units` command only with `dump_modify units yes`
/// (`ITEM: UNITS`), the two systems differ 1000x in velocity and 23x in force, and a wrong
/// guess is silent (DeePMD runs only in metal, the old default was real). Callers pass an
/// `Option`; `None` reads only a file without velocity / force columns or with `ITEM: UNITS`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LammpsUnits {
    Real,
    Metal,
}

impl LammpsUnits {
    /// Every accepted name; the CLI's possible values come from here.
    pub const NAMES: [(&'static str, LammpsUnits); 2] = [("real", LammpsUnits::Real), ("metal", LammpsUnits::Metal)];
}

impl std::str::FromStr for LammpsUnits {
    type Err = String;
    fn from_str(s: &str) -> std::result::Result<Self, String> {
        LammpsUnits::NAMES.iter().find(|(n, _)| *n == s).map(|&(_, u)| u)
            .ok_or_else(|| format!("unknown LAMMPS units '{s}' (expected real or metal)"))
    }
}

/// Reads a LAMMPS dump, returning what the reader noticed alongside the frames.
///
/// The warnings name a dropped incomplete last frame and the element-column split
/// (`P_3` -> element `P`, label `P_3`); the caller prints them, the library never does.
///
/// With `units` `None`, a dump carrying velocity or force columns (`vx`, `fx`, ...) is an
/// error unless the file carries `ITEM: UNITS`: their dimensions depend on LAMMPS's `units`
/// command, which a dump records only with `dump_modify units yes`.
#[cfg(test)]
pub fn read_lammps_dump(
    path: &Path,
    units: Option<LammpsUnits>,
) -> Result<(Trajectory, Vec<Notice>)> {
    let mut traj = Trajectory::new();
    let warnings = read_lammps_dump_into(path, units, &mut traj)?;
    Ok((traj, warnings))
}

/// Reads a LAMMPS dump into `traj` one frame at a time, returning what the reader noticed.
pub(crate) fn read_lammps_dump_into(
    path: &Path,
    units: Option<LammpsUnits>,
    traj: &mut impl FrameSink,
) -> Result<Vec<Notice>> {
    let path_ = path.display();
    parse_dump_lines(super::util::text_lines(path)?, units, traj).with_context(|| format!("parsing {path_}"))
}

/// Replaces the placeholder `X<type>` that a dump with no element column reads as, by `map`
/// (type number → element symbol).
///
/// Only this reader's own `X<type>` is taken: a dump that already names elements in an element
/// or typelabel column is an error, so two sources never overwrite each other; so are a type the
/// map leaves out and a symbol that is no element. The messages name no option: the CLI's
/// `--type-map` and Python's `type_map=` reach this alike (`dev/issues.md`, scan B-7)
pub fn apply_type_map(traj: &mut Trajectory, map: &[(u32, String)]) -> Result<()> {
    check_type_map(map)?;
    traj.try_map_sites(|atom| map_type(atom, map))
}

/// Every symbol of `map` is an element; [`apply_type_map`] and `read_each` check it before any site.
pub(crate) fn check_type_map(map: &[(u32, String)]) -> Result<()> {
    for (_, sym) in map {
        anyhow::ensure!(ferro_core::data::elements::by_symbol(sym).is_some(),
                        "type map: unknown element symbol {sym:?}");
    }
    Ok(())
}

/// One site's `X<type>` replaced by its symbol in `map`; see [`apply_type_map`].
pub(crate) fn map_type(atom: &mut ferro_core::Site, map: &[(u32, String)]) -> Result<()> {
    let tp: u32 = atom.element.strip_prefix('X').and_then(|n| n.parse().ok())
        .with_context(|| format!(
            "a type map was given, but the dump already names elements ({:?}) in its element or typelabel column",
            atom.element))?;
    let (_, sym) = map.iter().find(|(t, _)| *t == tp)
        .with_context(|| format!("atom type {tp} is missing from the type map"))?;
    atom.element = sym.clone();
    Ok(())
}

#[cfg(test)]
fn parse_lammps_dump(content: &str, units: Option<LammpsUnits>) -> Result<(Trajectory, Vec<Notice>)> {
    let mut traj = Trajectory::new();
    let warnings = parse_dump_lines(content.lines().map(|l| Ok(l.to_string())), units, &mut traj)?;
    Ok((traj, warnings))
}

/// The units after an `ITEM: UNITS` line naming `style`, given the units in force.
///
/// `real` / `metal` are taken, and must agree with units already in force (from the caller or
/// an earlier `ITEM: UNITS`). Any other style (`lj`, `si`, ...) is no error while nothing is in
/// force: a positions-only dump reads as before, and velocity / force columns still ask for
/// units. With units in force it disagrees with them.
fn units_item(style: &str, units: Option<LammpsUnits>) -> Result<Option<LammpsUnits>> {
    let file = style.parse::<LammpsUnits>().ok();
    if let Some(given) = units.filter(|&u| Some(u) != file) {
        let given = LammpsUnits::NAMES.iter().find(|(_, u)| *u == given).expect("NAMES lists every variant").0;
        bail!("the dump says ITEM: UNITS {style}, but the units in force are {given} \
               (from --units / units=, or an earlier ITEM: UNITS)");
    }
    Ok(file.or(units))
}

/// Parses a dump one frame at a time: only the current frame's lines are held, never
/// the whole file (review C-1 — a 327 MB dump used to cost its size twice over in
/// text before a single atom was built).
///
/// A frame runs from its `ITEM: TIMESTEP` line to the line before the next one, and
/// [`parse_frame`] sees exactly that slice, so "is another frame after this one"
/// becomes "did this frame end at a TIMESTEP line rather than at the end of the file".
fn parse_dump_lines(
    mut lines: impl Iterator<Item = Result<String>>,
    units: Option<LammpsUnits>,
    traj: &mut impl FrameSink,
) -> Result<Vec<Notice>> {
    let is_step = |l: &str| l.trim().starts_with("ITEM: TIMESTEP");
    let mut warnings = Vec::new();
    // Raw element column -> split element symbol; returned once as a Notice at the end of the read
    let mut site_map: BTreeMap<String, String> = BTreeMap::new();
    let mut unknown_prefixes: BTreeSet<String> = BTreeSet::new();

    // Skip to the first frame; `start` is the 0-based line number of its TIMESTEP line.
    // `dump_modify units yes` writes `ITEM: UNITS` and the style once, before the first frame
    // (it used to be skipped, review 2026-11-13 C1-5)
    let mut units = units;
    let mut after_units_item = false;
    let mut start = 0usize;
    let mut next = loop {
        match lines.next().transpose()? {
            None => return Ok(warnings),
            Some(l) if is_step(&l) => break Some(l),
            Some(l) => {
                if after_units_item {
                    units = units_item(l.trim(), units)?;
                }
                after_units_item = l.trim() == "ITEM: UNITS";
                start += 1;
            }
        }
    };

    while let Some(head) = next.take() {
        let mut frame_lines = vec![head];
        for l in lines.by_ref() {
            let l = l?;
            if is_step(&l) {
                next = Some(l);
                break;
            }
            frame_lines.push(l);
        }
        // Concatenated dumps carry the next run's `ITEM: UNITS` at the end of this frame's slice;
        // a run in other units would otherwise be converted with these
        if let Some(k) = frame_lines.iter().position(|l| l.trim() == "ITEM: UNITS") {
            units = units_item(frame_lines.get(k + 1).map_or("", |l| l.trim()), units)?;
        }
        let view: Vec<&str> = frame_lines.iter().map(|l| l.as_str()).collect();
        match parse_frame(&view, traj.last(), next.is_none(), units, &mut site_map, &mut unknown_prefixes) {
            Ok(frame) => traj.push(frame)?,
            Err(FrameError::Invalid(why)) => bail!("frame {} (line {}): {why}", traj.n_frames(), start + 1),
            Err(FrameError::Incomplete(why)) => {
                let k = traj.n_frames();
                // 不完整的帧后面还有帧 = 文件中间坏了，报错；只有末帧不完整才是
                // MD 被中断的常态（dump 写到一半），丢掉它，前面的帧照常可用
                if next.is_some() {
                    bail!("frame {k} (line {}) is incomplete: {why}", start + 1);
                }
                super::util::drop_truncated(&mut warnings, k, start + 1, &why)?;
                break;
            }
        }
        start += frame_lines.len();
    }

    warnings.extend(site_map_warnings(&site_map, &unknown_prefixes));
    Ok(warnings)
}

/// 一帧读不成的两种原因，调用者对它们的处置不同。
enum FrameError {
    /// 写到一半被截断：末帧是 MD 中断的常态（丢帧 + 告警），中间帧才报错
    Incomplete(String),
    /// 文件本身写得不对（缺坐标列、字段不是数）：截断解释不了，恒报错
    Invalid(String),
}

/// The cell, its origin set, and the pbc of the `ITEM: BOX BOUNDS` section whose header is
/// `lines[bb]`; split out of [`parse_frame`] (review 2026-12-09 E2-17).
fn parse_box(
    lines: &[&str],
    bb: usize,
    fail_at: impl Fn(usize, String) -> FrameError,
) -> std::result::Result<(Cell, [bool; 3]), FrameError> {
    let header: Vec<&str> = lines[bb].split_whitespace().collect();
    // Boundary flags `pp pp ff`: a leading p is periodic, f / s / m are not. Old LAMMPS
    // writes no flags; that reads as periodic (as it always did)
    let flags: Vec<&str> = header.iter().copied()
        .filter(|t| t.len() == 2 && t.chars().all(|c| "pfsm".contains(c)))
        .collect();
    let pbc = match flags.as_slice() {
        [x, y, z] => [x.starts_with('p'), y.starts_with('p'), z.starts_with('p')],
        _ => [true; 3],
    };

    // General triclinic (`dump_modify triclinic/general yes`): the header is `BOX BOUNDS abc origin`,
    // then `ax ay az ox` / `bx by bz oy` / `cx cy cz oz`. Coordinates and vector columns such as
    // velocities and forces are written in that frame (LAMMPS dump / dump_modify manuals) and are
    // taken as written; scaled coordinates are still relative to A B C
    let general = header.contains(&"abc") && header.contains(&"origin");
    // The numbers of the box line `dim` (0..3) up to the first word that is not one; one
    // reading for both box forms (review 2026-12-09 E2-8)
    let numbers = |dim: usize| -> Vec<f64> {
        lines.get(bb + 1 + dim)
            .map(|l| l.split_whitespace().map_while(|s| s.parse().ok()).collect())
            .unwrap_or_default()
    };
    let (mut cell, origin) = if general {
        let mut rows = [[0.0_f64; 4]; 3];
        for (dim, row) in rows.iter_mut().enumerate() {
            let vals = numbers(dim);
            let Ok(v) = <[f64; 4]>::try_from(vals.get(..4).unwrap_or_default()) else {
                return Err(fail_at(bb + 1 + dim,
                    format!("BOX BOUNDS abc origin line {} of 3 is missing or cut short", dim + 1)));
            };
            *row = v;
        }
        let [a, b, c] = rows;
        let m = Matrix3::new(a[0], a[1], a[2], b[0], b[1], b[2], c[0], c[1], c[2]);
        (Cell::from_matrix(m), Vector3::new(a[3], b[3], c[3]))
    } else {
        let mut lo = [0.0_f64; 3];
        let mut hi = [0.0_f64; 3];
        let mut tilt = [0.0_f64; 3]; // xy, xz, yz
        // A header naming `xy xz yz` promises a tilt on every line: a missing one would read
        // as 0, another cell (review 2026-12-10 F2-G3)
        let triclinic = header.contains(&"xy");

        for dim in 0..3 {
            let vals = numbers(dim);
            if vals.len() < 2 {
                return Err(fail_at(bb + 1 + dim,
                    format!("BOX BOUNDS line {} of 3 is missing or cut short", dim + 1)));
            }
            if triclinic && vals.len() < 3 {
                return Err(fail_at(bb + 1 + dim,
                    format!("BOX BOUNDS line {} of 3 has no tilt, but the header says xy xz yz", dim + 1)));
            }
            lo[dim] = vals[0];
            hi[dim] = vals[1];
            if vals.len() >= 3 {
                tilt[dim] = vals[2]; // xy on dim 0, xz on dim 1, yz on dim 2
            }
        }

        let (xy, xz, yz) = (tilt[0], tilt[1], tilt[2]);
        // For a triclinic box these six numbers are the *_bound (the box around the tilted cell); the
        // real edges take the tilts back off:
        //   lx = (xhi_b - xlo_b) - |xy| - |xz|,  ly = (yhi_b - ylo_b) - |yz|
        // this equals the specification's MAX(0,xy,xz,xy+xz) - MIN(...) in all four quadrants,
        // as in ase/io/lammpsrun.py::construct_cell. Orthogonal, the three tilts are 0 and it
        // reduces to hi - lo, so orthogonal trajectories read bit for bit as before
        let lx = (hi[0] - lo[0]) - xy.abs() - xz.abs();
        let ly = (hi[1] - lo[1]) - yz.abs();
        let lz = hi[2] - lo[2];

        let cell = crate::lammps_box::lammps_cell(lx, ly, lz, xy, xz, yz);

        // Scaled coordinates are restored by LAMMPS's definition x = lo + s·L, lo being the box's real
        // origin, not the *_bound, so one atom written as x or as xs reads the same (ASE 3.29 does not
        // add lo to xs, inconsistent with its own x)
        let origin = Vector3::new(
            lo[0] - 0.0_f64.min(xy).min(xz).min(xy + xz),
            lo[1] - 0.0_f64.min(yz),
            lo[2],
        );
        (cell, origin)
    };
    // The origin travels with the box and the writer writes it back as lo (review A-12: losing it put
    // atoms outside the box after a round trip)
    cell.origin = origin;
    Ok((cell, pbc))
}

/// Parse the frame whose `ITEM: TIMESTEP` line is `lines[0]`.
///
/// Whether an `Err` is fatal is the caller's call: see [`FrameError`].
fn parse_frame(
    lines: &[&str],
    prev: Option<&Frame>,
    last_in_file: bool,
    units: Option<LammpsUnits>,
    site_map: &mut BTreeMap<String, String>,
    unknown_prefixes: &mut BTreeSet<String>,
) -> std::result::Result<Frame, FrameError> {
    // 找本帧的下一个段头；先撞上下一帧的 TIMESTEP 或到文件尾，都说明本帧缺这一段
    let seek = |from: usize, tag: &str| -> std::result::Result<usize, FrameError> {
        for (k, l) in lines.iter().enumerate().skip(from) {
            if l.contains(tag) { return Ok(k); }
            if l.trim().starts_with("ITEM: TIMESTEP") { break; }
        }
        Err(FrameError::Incomplete(format!("no ITEM: {tag} section")))
    };
    // Line `idx` fails to read: a cut only if the line is missing or is the file's last line
    // (truncation cuts there, often mid-number); a complete line that is wrong is a broken file
    let fail_at = |idx: usize, msg: String| {
        if idx >= lines.len() || (last_in_file && idx == lines.len() - 1) {
            FrameError::Incomplete(msg)
        } else {
            FrameError::Invalid(msg)
        }
    };

    // TIMESTEP 的值紧跟段头；时间相关分析靠它查重复帧与不等间隔
    let step: i64 = lines.get(1)
        .and_then(|l| l.trim().parse().ok())
        .ok_or_else(|| fail_at(1, "ITEM: TIMESTEP has no step number".into()))?;

    // NUMBER OF ATOMS
    let na = seek(1, "NUMBER OF ATOMS")?;
    let n: usize = lines.get(na + 1)
        .and_then(|l| l.trim().parse().ok())
        .ok_or_else(|| fail_at(na + 1, "NUMBER OF ATOMS has no count".into()))?;

    // BOX BOUNDS
    let bb = seek(na + 2, "BOX BOUNDS")?;
    let (cell, pbc) = parse_box(lines, bb, fail_at)?;

    // ITEM: ATOMS col1 col2 ...
    let ah = seek(bb + 4, "ITEM: ATOMS")?;
    let c = Columns::from_header(lines[ah], units)?;

    // Velocity: real Å/fs (internal), metal Å/ps. A velocity in Å/ps is per ps, so it becomes
    // Å/fs by the factor that turns 1 fs into ps (×1e-3). With units None a file with velocity or
    // force columns was refused above, so the None arm is never used here
    let vscale = match units {
        Some(LammpsUnits::Metal) => convert_time(1.0, TimeUnit::Femtosecond, TimeUnit::Picosecond),
        _ => 1.0,
    };
    // Force: real kcal/(mol·Å) → eV/Å, metal eV/Å already
    let fscale = match units {
        Some(LammpsUnits::Metal) => 1.0,
        // Through the unit enum, as the velocity scale goes through convert_time
        // (review 2026-10-30 A4-L9); 1 kcal/mol in eV, the same factor as before
        _ => convert_energy(1.0, EnergyUnit::KcalPerMol, EnergyUnit::EV),
    };

    let mut atoms_raw: Vec<AtomRaw> = Vec::new();
    // `X<type>` for a dump without a name column, one string per type rather than one per
    // atom (review 2026-12-10 F2-4)
    let mut type_names: BTreeMap<usize, String> = BTreeMap::new();
    // One field buffer for the frame, refilled per atom line
    let mut parts: Vec<&str> = Vec::with_capacity(c.names.len());

    for k in 0..n {
        // 文件尾、下一个段头、空行都说明原子段没写完；列数不足是最后一行被截在中间
        let line = lines.get(ah + 1 + k)
            .filter(|l| !l.trim().is_empty() && !l.trim_start().starts_with("ITEM:"))
            .ok_or_else(|| fail_at(ah + 1 + k, format!("only {k} of {n} atom lines")))?;
        parts.clear();
        parts.extend(line.split_whitespace());
        // A cut falls on the file's last line only (often mid-number); too few columns or a bad
        // field anywhere else is a broken file
        let fail = |msg: String| fail_at(ah + 1 + k, msg);
        let a = parse_atom_line(&parts, &c, k, n, fail)?;

        // The element column may hold a site-type label (`O_b_P_P`, `Zn_f`), split at the first
        // underscore into element + label; a plain symbol without one passes as is. Without an element column the
        // typelabel column (LAMMPS type labels, set by labelmap) is used, split the same way
        let (name, raw) = match a.name {
            Some(s) => (AtomName::Column(s), s),
            None => {
                // The header check guarantees a type column when element and typelabel are absent
                let t = a.type_no.expect("a type column, checked with the header");
                (AtomName::Type(t), type_names.entry(t).or_insert_with(|| format!("X{t}")).as_str())
            }
        };
        // Each distinct name is split and checked once; later atoms take the cached element,
        // looked up again when the frame is assembled rather than copied per atom
        if !site_map.contains_key(raw) {
            let element = match split_element_label(raw) {
                LabelSplit::Plain(e) | LabelSplit::Split { element: e, .. } => e,
                LabelSplit::Unknown(s) => {
                    unknown_prefixes.insert(s.to_string());
                    s
                }
            };
            // Only the element column is held to symbol case: a typelabel is a force-field type by
            // LAMMPS's definition (GAFF `c3`, OPLS `CT`) and reads as written
            if c.element.is_some() {
                super::util::check_symbol_case(element)
                    .map_err(|e| fail_at(ah + 1 + k, format!("atom line {} of {n}: {e}", k + 1)))?;
            }
            site_map.insert(raw.to_string(), element.to_string());
        }

        let pos = if c.scaled { cell.origin + cell.fractional_to_cartesian(a.pos) } else { a.pos };
        // LAMMPS mass is g/mol, i.e. amu, under both real and metal. The table's own mass is
        // no explicit mass (as the QE reader), so a column ferro wrote for one isotope does not
        // turn every other atom explicit on read-back (review 2026-11-13 C2-4)
        let mass = a.mass.filter(|&m| {
            let table = by_symbol(&site_map[raw]).map(|e| e.atomic_mass);
            table.is_none_or(|t| (t - m).abs() > crate::SAME_MASS_TOL)
        });
        let vel = a.vel.map(|v| v * vscale);
        let force = a.force.map(|f| f * fscale);

        atoms_raw.push(AtomRaw { id: a.id, name, pos, mass, charge: a.charge, vel, force });
    }


    // Sort by atom id
    atoms_raw.sort_by_key(|a| a.id);

    // A split name keeps the whole string as its label; a plain or unknown one has none
    let sites = atoms_raw.iter().map(|a| {
        let raw = match a.name {
            AtomName::Column(s) => s,
            AtomName::Type(t) => type_names[&t].as_str(),
        };
        let element = site_map[raw].as_str();
        (element, (element != raw).then_some(raw))
    });
    let mut frame = super::util::frame_on_prev_sites(prev, sites, atoms_raw.iter().map(|a| a.pos).collect());
    frame.cell = Some(cell);
    frame.pbc = pbc;
    frame.step = Some(step);
    // An explicit mass makes this table differ from the previous one, which then is not taken
    // above: a dump with a mass column builds its table every frame, as it did before
    if atoms_raw.iter().any(|a| a.mass.is_some()) {
        for (site, a) in frame.sites_mut().iter_mut().zip(&atoms_raw) {
            site.mass = a.mass;
        }
    }
    for (i, a) in atoms_raw.iter().enumerate() {
        if a.charge.is_some() { frame.set_charge(i, a.charge); }
    }
    let all_vels: Vec<Vector3<f64>> = atoms_raw.iter().filter_map(|a| a.vel).collect();
    let all_forces: Vec<Vector3<f64>> = atoms_raw.iter().filter_map(|a| a.force).collect();

    // The vx / fx columns belong to the frame: every atom line has a velocity or none does,
    // so the lengths match (review 2026-11-06 A2-9: a zero filler for the others was unreachable)
    if !all_vels.is_empty() { frame.set_velocities(Some(all_vels)).expect("one velocity per atom"); }
    if !all_forces.is_empty() { frame.set_forces(Some(all_forces)).expect("one force per atom"); }

    Ok(frame)
}

/// Result of splitting a site string into a chemical element and an optional type label.
///
/// See [`split_element_label`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LabelSplit<'a> {
    /// No underscore — the whole string is the element symbol.
    Plain(&'a str),
    /// Underscore present and the prefix is a real element symbol.
    Split { element: &'a str, label: &'a str },
    /// Underscore present but the prefix is not a known element symbol.
    ///
    /// The caller should warn and fall back to treating the whole string as the element,
    /// which an element column must still write in symbol case (`Foo_bar`, not `foo_bar`).
    Unknown(&'a str),
}

/// Split a site string into `(element, label)` at the **first** underscore.
///
/// Convention for pseudo-element / site-type labels: `<Element>_<suffix>`, where the
/// suffix may itself contain underscores (`O_b_P_P` → element `O`, label `O_b_P_P`).
///
/// ```text
/// "O"          → Plain("O")                                   element O, no label
/// "Zn_f"       → Split { element: "Zn", label: "Zn_f" }        element Zn, label Zn_f
/// "O_b_P_P"    → Split { element: "O",  label: "O_b_P_P" }     element O,  label O_b_P_P
/// "Foo_bar"    → Unknown("Foo_bar")                            warn; treat whole as element
/// ```
///
/// Splitting on an explicit separator — rather than greedily matching the longest
/// element prefix — avoids silently reading `Pb` as lead(82) when "P bridging" was
/// meant. Plain trajectories (`O`, `P`, `Zn`) are unaffected.
///
/// Note this is deliberately *not* the rule used by the CIF / CP2K / QE readers, whose
/// native site names (`Fe1`, `O2`) carry no separator and are correctly handled by an
/// alphabetic-prefix rule instead.
fn split_element_label(s: &str) -> LabelSplit<'_> {
    match s.split_once('_') {
        None => LabelSplit::Plain(s),
        Some((prefix, _)) if by_symbol(prefix).is_some() => {
            LabelSplit::Split { element: prefix, label: s }
        }
        Some(_) => LabelSplit::Unknown(s),
    }
}

/// The raw-string → element mapping, once per file, so a silently wrong split
/// is visible rather than buried in the results.
///
/// Empty for ordinary trajectories where every element column entry is already
/// a plain chemical symbol.
fn site_map_warnings(site_map: &BTreeMap<String, String>, unknown: &BTreeSet<String>) -> Vec<Notice> {
    let mut out = Vec::new();
    let split: Vec<String> = site_map.iter()
        .filter(|(raw, elem)| raw.as_str() != elem.as_str())
        .map(|(raw, elem)| format!("{raw} -> {elem}"))
        .collect();
    if !split.is_empty() {
        // One line, as every message is: the label is the raw string, so `raw -> element` says it all
        out.push(Notice::note(None, format!(
            "element / typelabel column carries site labels, split into element + label (label = the whole \
             string): {}", split.join(", "))));
    }
    if !unknown.is_empty() {
        let list: Vec<&str> = unknown.iter().map(|s| s.as_str()).collect();
        out.push(Notice::warning(None, format!(
            "underscore present but prefix is not a known element, \
             kept as element verbatim: {}",
            list.join(", ")
        )));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_split_element_label_plain_passthrough() {
        // a plain trajectory (no underscore) is unaffected
        for s in ["O", "P", "Zn", "Fe", "Al"] {
            assert_eq!(split_element_label(s), LabelSplit::Plain(s), "{s}");
        }
    }

    #[test]
    fn test_split_element_label_underscore_forms() {
        assert_eq!(
            split_element_label("Zn_f"),
            LabelSplit::Split { element: "Zn", label: "Zn_f" }
        );
        assert_eq!(
            split_element_label("P_0"),
            LabelSplit::Split { element: "P", label: "P_0" }
        );
        // an underscore inside the suffix: split at the first one only
        assert_eq!(
            split_element_label("O_b_P_P"),
            LabelSplit::Split { element: "O", label: "O_b_P_P" }
        );
        assert_eq!(
            split_element_label("O_n_P"),
            LabelSplit::Split { element: "O", label: "O_n_P" }
        );
    }

    #[test]
    fn test_split_element_label_unknown_prefix() {
        // the prefix is no element: the caller warns and takes the whole string
        assert_eq!(split_element_label("foo_bar"), LabelSplit::Unknown("foo_bar"));
        assert_eq!(split_element_label("On_P"), LabelSplit::Unknown("On_P"));
        assert_eq!(split_element_label("_x"), LabelSplit::Unknown("_x"));
    }

    #[test]
    fn test_split_element_label_no_greedy_misread() {
        // the point of the separator rule: "P bridging" is never misread as a real element
        assert_eq!(split_element_label("Pb"), LabelSplit::Plain("Pb"));   // lead, not split
        assert_eq!(split_element_label("Po"), LabelSplit::Plain("Po"));   // polonium, not split
        assert_eq!(
            split_element_label("P_b"),
            LabelSplit::Split { element: "P", label: "P_b" }
        );
    }

    const DUMP_ORTHO: &str = "ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS pp pp pp
0 2.87
0 2.87
0 2.87
ITEM: ATOMS id type element x y z
1 1 Fe 0.0   0.0   0.0
2 1 Fe 1.435 1.435 1.435
ITEM: TIMESTEP
10
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS pp pp pp
0 2.87
0 2.87
0 2.87
ITEM: ATOMS id type element x y z
1 1 Fe 0.01  0.0   0.0
2 1 Fe 1.445 1.435 1.435
";

    use crate::testutil::write_tmp as tmp;

    fn parse_traj(content: &str, units: Option<LammpsUnits>) -> Result<Trajectory> {
        Ok(parse_lammps_dump(content, units)?.0)
    }

    /// The reader reports, it does not print: a dropped last frame and the site-label
    /// split come back as warnings, and an ordinary dump yields none.
    #[test]
    fn warnings_are_returned_not_printed() {
        let (_, plain) = parse_lammps_dump(DUMP_ORTHO, None).unwrap();
        assert!(plain.is_empty(), "{plain:?}");

        let cut: String = DUMP_ORTHO.lines().take(21).map(|l| format!("{l}\n")).collect();
        let (traj, w) = parse_lammps_dump(&cut, None).unwrap();
        assert_eq!(traj.n_frames(), 1);
        assert!(w.len() == 1 && w[0].message.contains("last frame (frame 1"), "{w:?}");

        let labelled = DUMP_ORTHO.replace(" 1 Fe ", " 1 Fe_a ");
        let (_, w) = parse_lammps_dump(&labelled, None).unwrap();
        assert!(w.len() == 1 && w[0].level == crate::Level::Note
            && w[0].message.contains("Fe_a -> Fe"), "{w:?}");
        assert!(!w[0].message.contains("-a/-b/-c"), "CLI option names stay out of the library: {w:?}");
    }

    #[test]
    fn test_type_map_on_dump_without_element_column() {
        let no_elem = DUMP_ORTHO.replace("id type element x y z", "id type x y z")
            .replace(" 1 Fe ", " 1 ").replace("2 1 1.4", "2 2 1.4");
        let read = || parse_traj(&no_elem, None).unwrap();
        let t = read();
        assert_eq!((t.frames[0].element(0), t.frames[0].element(1)),
                   ("X1", "X2"), "无映射时仍是占位符");

        let mut t = read();
        apply_type_map(&mut t, &[(1, "Zr".into()), (2, "O".into()), (3, "P".into())]).unwrap();
        for f in &t.frames {
            assert_eq!((f.atom(0).element, f.atom(1).element), ("Zr", "O"), "每帧都要换");
        }
        assert!(t.frames.len() > 1 && t.frames.iter().all(|f| f.shares_sites_with(&t.frames[0])),
                "mapping keeps one site table for the run, not a copy per frame");

        let err = |map: &[(u32, String)], t: &mut Trajectory| format!("{:#}", apply_type_map(t, map).unwrap_err());
        assert!(err(&[(1, "Zr".into())], &mut read()).contains("type 2 is missing"));
        assert!(err(&[(1, "Zr".into()), (2, "Xx".into())], &mut read()).contains("unknown element"));
        let mut named = parse_traj(DUMP_ORTHO, None).unwrap();
        assert!(err(&[(1, "Zr".into())], &mut named).contains("already names elements"),
                "有 element 列时不应被映射覆盖");
    }

    const DUMP_VEL: &str = "ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
0 5.0
0 5.0
0 5.0
ITEM: ATOMS id type element x y z vx vy vz
1 1 Fe 0.0 0.0 0.0 2.0 0.0 0.0
";

    /// Review 2026-11-13 C1-5: `ITEM: UNITS` was skipped, so a dump that names its units still
    /// needed --units, and a --units contradicting it went unnoticed
    #[test]
    fn the_units_item_is_used_and_must_agree() {
        let with = |style: &str| format!("ITEM: UNITS\n{style}\n{DUMP_VEL}");
        let vx = |text: &str, u| parse_lammps_dump(text, u).unwrap().0.frames[0].velocities().unwrap()[0].x;
        let metal = vx(&with("metal"), None);
        assert_eq!(metal, vx(DUMP_VEL, Some(LammpsUnits::Metal)), "taken when none is given");
        assert_eq!(metal, vx(&with("metal"), Some(LammpsUnits::Metal)), "agreeing is fine");

        let err = parse_lammps_dump(&with("metal"), Some(LammpsUnits::Real)).unwrap_err().to_string();
        assert!(err.contains("ITEM: UNITS metal, but the units in force are real"), "{err}");

        // Another style: a positions-only dump still reads; velocity columns still ask for units
        let positions = DUMP_VEL.replace(" vx vy vz", "").replace(" 2.0 0.0 0.0\n", "\n");
        assert_eq!(parse_lammps_dump(&format!("ITEM: UNITS\nlj\n{positions}"), None).unwrap().0.n_frames(), 1);
        let err = parse_lammps_dump(&with("lj"), None).unwrap_err().to_string();
        assert!(err.contains("give it explicitly"), "{err}");
        let err = parse_lammps_dump(&with("lj"), Some(LammpsUnits::Metal)).unwrap_err().to_string();
        assert!(err.contains("ITEM: UNITS lj, but the units in force are metal"), "{err}");

        // A concatenated run in other units is refused, not converted with the first run's
        let err = parse_lammps_dump(&format!("{}{}", with("metal"), with("real")), None).unwrap_err().to_string();
        assert!(err.contains("ITEM: UNITS real, but the units in force are metal"), "{err}");
        assert_eq!(parse_lammps_dump(&format!("{}{}", with("metal"), with("metal")), None).unwrap().0.n_frames(), 2);
    }

    const DUMP_LABELS: &str = "ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
5
ITEM: BOX BOUNDS pp pp pp
0 10.0
0 10.0
0 10.0
ITEM: ATOMS id type element x y z
1 1 P_0     0.0 0.0 0.0
2 2 O_b_P_P 1.5 0.0 0.0
3 2 O_f     3.0 0.0 0.0
4 3 Zn_f    4.5 0.0 0.0
5 2 O       6.0 0.0 0.0
";

    const DUMP_BAD_LABEL: &str = "ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS pp pp pp
0 10.0
0 10.0
0 10.0
ITEM: ATOMS id type element x y z
1 1 Foo_bar 0.0 0.0 0.0
2 2 O       1.5 0.0 0.0
";

    #[test]
    fn test_label_split_fills_element_and_label() {
        let traj = read_lammps_dump(&tmp("labels.dump", DUMP_LABELS), Some(LammpsUnits::Real)).unwrap().0;
        let f = traj.first().unwrap();
        let got: Vec<(&str, Option<&str>)> = f.atoms()
            .map(|a| (a.element, a.label))
            .collect();
        assert_eq!(got, vec![
            ("P",  Some("P_0")),
            ("O",  Some("O_b_P_P")),   // 后缀含下划线，只在第一个处拆
            ("O",  Some("O_f")),
            ("Zn", Some("Zn_f")),
            ("O",  None),              // 普通符号：label 保持 None
        ]);
    }

    #[test]
    fn test_plain_element_column_leaves_label_none() {
        // 普通轨迹不受拆分影响
        let traj = read_lammps_dump(&tmp("plain.dump", DUMP_ORTHO), Some(LammpsUnits::Real)).unwrap().0;
        for atom in traj.first().unwrap().atoms() {
            assert_eq!(atom.element, "Fe");
            assert!(atom.label.is_none(), "plain symbol should not produce a label");
        }
    }

    #[test]
    fn test_unknown_prefix_kept_verbatim_as_element() {
        let traj = read_lammps_dump(&tmp("bad.dump", DUMP_BAD_LABEL), Some(LammpsUnits::Real)).unwrap().0;
        let f = traj.first().unwrap();
        // Unknown prefix: the whole string is the element, label is None (the reader warns)
        assert_eq!(f.atom(0).element, "Foo_bar");
        assert!(f.atom(0).label.is_none());
        assert_eq!(f.atom(1).element, "O");
    }

    #[test]
    fn test_multiframe() {
        let traj = read_lammps_dump(&tmp("bcc.dump", DUMP_ORTHO), Some(LammpsUnits::Real)).unwrap().0;
        assert_eq!(traj.n_frames(), 2);
        assert_eq!(traj.first().unwrap().n_atoms(), 2);
        assert_eq!(traj.first().unwrap().atom(0).element, "Fe");
    }

    /// `DUMP_ORTHO` 的前 `n` 行；每帧 11 行，第 1 帧从第 12 行开始
    fn head(n: usize) -> String {
        DUMP_ORTHO.lines().take(n).map(|l| format!("{l}\n")).collect()
    }

    #[test]
    fn test_truncated_last_frame_is_dropped() {
        // MD 被中断时 dump 末帧写到一半：截在原子段、截在一行中间、截在段头之间
        let cases = [
            ("原子段只写了 1 行", head(21)),
            ("最后一行被截在中间", head(21) + "2 1 Fe 1.44"),
            ("截在 BOX BOUNDS 之前", head(15)),
            ("BOX BOUNDS 只写了一行", head(17)),
            ("只有 TIMESTEP 一行", head(12)),
            ("ATOMS 表头之后为空", head(20)),
        ];
        for (what, text) in cases {
            let traj = parse_traj(&text, Some(LammpsUnits::Real))
                .unwrap_or_else(|e| panic!("{what}：应丢掉末帧而不是报错，实际 {e:#}"));
            assert_eq!(traj.n_frames(), 1, "{what}：应只剩第 0 帧");
            assert_eq!(traj.first().unwrap().n_atoms(), 2, "{what}：第 0 帧应完整");
        }
    }

    #[test]
    fn test_incomplete_middle_frame_is_an_error() {
        // 第 0 帧少一行原子、后面还有完整的第 1 帧 = 文件中间坏了，不能静默丢帧
        let mut lines: Vec<&str> = DUMP_ORTHO.lines().collect();
        lines.remove(10);
        let err = parse_traj(&lines.join("\n"), Some(LammpsUnits::Real))
            .expect_err("中间帧不完整应报错");
        let msg = format!("{err:#}");
        assert!(msg.contains("frame 0") && msg.contains("1 of 2 atom lines"), "报错应点名帧与行数：{msg}");
    }

    #[test]
    fn test_box_bounds() {
        let traj = read_lammps_dump(&tmp("box.dump", DUMP_ORTHO), Some(LammpsUnits::Real)).unwrap().0;
        let [a, ..] = traj.first().unwrap().cell.as_ref().unwrap().lengths();
        assert!((a - 2.87).abs() < 1e-6);
    }

    #[test]
    fn test_velocity_real_units() {
        let traj = read_lammps_dump(&tmp("vel_real.dump", DUMP_VEL), Some(LammpsUnits::Real)).unwrap().0;
        let vx = traj.first().unwrap().velocities().unwrap()[0].x;
        assert!((vx - 2.0).abs() < 1e-10, "real units: vx should be 2.0 Å/fs, got {vx}");
    }

    #[test]
    fn test_timestep_is_kept() {
        let traj = read_lammps_dump(&tmp("steps.dump", DUMP_ORTHO), None).unwrap().0;
        let steps: Vec<_> = traj.frames.iter().map(|f| f.step).collect();
        assert!(steps.iter().all(|s| s.is_some()), "每帧都应带上 TIMESTEP，实际 {steps:?}");
    }

    #[test]
    fn test_dynamic_columns_require_units() {
        // 有速度列而不给单位：两种体系差 1000 倍，不能猜
        let err = read_lammps_dump(&tmp("vel_none.dump", DUMP_VEL), None).unwrap_err();
        let msg = format!("{err:#}");
        assert!(msg.contains("vx") && msg.contains("--units"), "错误信息应点名速度列与 --units，实际：{msg}");
        // 只有坐标的 dump 不受单位影响，None 照常读
        let traj = read_lammps_dump(&tmp("plain_none.dump", DUMP_ORTHO), None).unwrap().0;
        assert!(traj.first().unwrap().velocities().is_none());
    }

    #[test]
    fn test_velocity_metal_units() {
        let traj = read_lammps_dump(&tmp("vel_metal.dump", DUMP_VEL), Some(LammpsUnits::Metal)).unwrap().0;
        let vx = traj.first().unwrap().velocities().unwrap()[0].x;
        // 2.0 Å/ps × 1e-3 = 0.002 Å/fs
        assert!((vx - 0.002).abs() < 1e-12, "metal units: vx should be 0.002 Å/fs, got {vx}");
    }

    /// Triclinic box rows are `*_bound`; the true edge lengths subtract the tilts back out.
    ///
    /// Reads `tests/triclinic_2frames.lammpstrj`, whose cell was cross-checked against
    /// `ase.io.read(..., format="lammps-dump-text")`: lx/ly/lz = 10/12/14 with
    /// xy/xz/yz = 2/-3/1. Reading the bounds as xlo/xhi would give lx = 15 and ly = 13 —
    /// plausible numbers, wrong cell.
    #[test]
    fn test_triclinic_bounds_are_not_xlo_xhi() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../tests/triclinic_2frames.lammpstrj");
        let traj = read_lammps_dump(&path, Some(LammpsUnits::Metal)).unwrap().0;
        assert_eq!(traj.n_frames(), 2);
        // Row-major: rows are the lattice vectors
        let want = [[10.0, 0.0, 0.0], [2.0, 12.0, 0.0], [-3.0, 1.0, 14.0]];
        for (k, frame) in traj.frames.iter().enumerate() {
            assert_eq!(frame.n_atoms(), 3);
            let m = frame.cell.as_ref().unwrap().matrix;
            for (i, row) in want.iter().enumerate() {
                for (j, w) in row.iter().enumerate() {
                    assert!((m[(i, j)] - w).abs() < 1e-10,
                            "frame {k} cell[{i}][{j}]: got {}, want {w}", m[(i, j)]);
                }
            }
        }
    }

    /// 三斜、原点不在 0 的盒子：真实 lo = (1, 2, -1)，a = (10,0,0)、b = (2,8,0)、
    /// c = (-1,1.5,6)；BOX BOUNDS 写的是 *_bound（xlo_b = 1 + min(0,2,-1,1) = 0）
    fn tri_dump(cols: &str, rows: [&str; 2]) -> String {
        format!("ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\n\
                 ITEM: BOX BOUNDS xy xz yz pp pp pp\n0 13 2\n2 11.5 -1\n-1 5 1.5\n\
                 ITEM: ATOMS id type element {cols}\n1 1 O {}\n2 1 O {}\n", rows[0], rows[1])
    }

    #[test]
    fn test_four_coordinate_kinds_give_the_same_positions() {
        // 期望值 = lo + s·cell（numpy 算），即 LAMMPS 对 xs 的定义 xs = (x - lo)/L 的逆
        let want = [[2.1, 4.05, 0.8], [10.25, 7.125, 3.5]];
        let cart = ["2.1 4.05 0.8", "10.25 7.125 3.5"];
        let frac = ["0.1 0.2 0.3", "0.9 0.5 0.75"];
        for (cols, rows) in [("x y z", cart), ("xs ys zs", frac), ("xu yu zu", cart), ("xsu ysu zsu", frac)] {
            let traj = parse_traj(&tri_dump(cols, rows), Some(LammpsUnits::Real)).unwrap();
            let f = traj.first().unwrap();
            for (k, w) in want.iter().enumerate() {
                let p = f.atom(k).position;
                for d in 0..3 {
                    assert!((p[d] - w[d]).abs() < 1e-9, "{cols} 原子 {k}：{p:?}，应为 {w:?}");
                }
            }
        }
    }

    /// Review 2026-12-10 F2-G3: a header that says `xy xz yz` with a bounds line of two
    /// numbers lost that tilt as 0, a different cell with no word said
    #[test]
    fn a_triclinic_bounds_line_without_its_tilt_is_an_error() {
        let text = tri_dump("x y z", ["2.1 4.05 0.8", "10.25 7.125 3.5"]).replace("2 11.5 -1\n", "2 11.5\n");
        let err = format!("{:#}", parse_traj(&text, Some(LammpsUnits::Real)).unwrap_err());
        assert!(err.contains("BOX BOUNDS line 2 of 3") && err.contains("tilt"), "{err}");
    }

    #[test]
    fn test_missing_coordinates_or_bad_fields_are_errors() {
        let err = |text: String| format!("{:#}", parse_traj(&text, Some(LammpsUnits::Real)).unwrap_err());
        // 没有坐标列、坐标列不全：以前坐标静默为 0
        assert!(err(tri_dump("q", ["0.1", "0.2"])).contains("no complete coordinate columns"));
        assert!(err(tri_dump("x y", ["1 2", "3 4"])).contains("no complete coordinate columns"));
        // 字段读不出来：以前当 0
        assert!(err(tri_dump("x y z", ["2.1 4.05 nan?", "1 2 3"])).contains("z = 'nan?'"));
        assert!(err(tri_dump("x y z vx vy vz", ["1 2 3 0.1 x 0.3", "1 2 3 0 0 0"])).contains("vy = 'x'"));
        assert!(err(tri_dump("x y z q", ["1 2 3 -", "1 2 3 0"])).contains("q = '-'"));
        // No type / element / typelabel column: every atom used to become type 1 (review 2026-10-30 H3)
        let untyped = "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\nITEM: BOX BOUNDS pp pp pp\n\
                       0 10\n0 10\n0 10\nITEM: ATOMS id x y z\n1 0 0 0\n2 1 0 0\n";
        assert!(err(untyped.to_string()).contains("no type, element or typelabel column"));
    }

    #[test]
    fn test_mass_column_is_kept() {
        let traj = parse_traj(&tri_dump("x y z mass", ["1 2 3 2.014", "1 2 3 15.999"]), Some(LammpsUnits::Real)).unwrap();
        let f = traj.first().unwrap();
        assert_eq!(f.atom(0).mass, Some(2.014));
        // O's table mass is no explicit mass
        assert_eq!(f.atom(1).mass, None);
        // A NaN mass is refused, not read as the table's mass (review of C7-4)
        let e = parse_traj(&tri_dump("x y z mass", ["1 2 3 nan", "1 2 3 15.999"]), Some(LammpsUnits::Real)).unwrap_err();
        assert!(format!("{e:#}").contains("mass = 'NaN' is not a finite number"), "{e:#}");
        // No mass column is None, never zero
        let plain = parse_traj(&tri_dump("x y z", ["1 2 3", "1 2 3"]), Some(LammpsUnits::Real)).unwrap();
        assert_eq!(plain.first().unwrap().atom(0).mass, None);
    }

    #[test]
    fn test_broken_header_of_a_complete_last_frame_is_an_error() {
        // The last frame is complete but a header value is not a number: truncation cannot
        // explain it, so it is an error, not a dropped frame (review 2026-11-06 A2-1)
        let cases = [
            ("TIMESTEP", DUMP_ORTHO.replace("TIMESTEP\n10\n", "TIMESTEP\nabc\n"), "TIMESTEP"),
            ("NUMBER OF ATOMS", DUMP_ORTHO.replacen("ATOMS\n2\n", "ATOMS\nabc\n", 2)
                .replacen("ATOMS\nabc\n", "ATOMS\n2\n", 1), "NUMBER OF ATOMS"),
            ("BOX BOUNDS", format!("{}0 x\n0 2.87\n0 2.87\n{}", head(19 - 3),
                DUMP_ORTHO.lines().skip(19).map(|l| format!("{l}\n")).collect::<String>()), "BOX BOUNDS"),
        ];
        for (what, text, needle) in cases {
            let err = parse_traj(&text, Some(LammpsUnits::Real))
                .expect_err(&format!("{what}: a broken header in a complete frame must be an error"));
            let msg = format!("{err:#}");
            assert!(msg.contains("frame 1") && msg.contains(needle), "{what}: {msg}");
        }
        // The same broken value as the file's last line is a cut, the frame is dropped
        let traj = parse_traj(&(head(12) + "1a"), Some(LammpsUnits::Real)).unwrap();
        assert_eq!(traj.n_frames(), 1);
    }

    #[test]
    fn test_bad_field_is_truncation_only_on_the_last_line_of_the_file() {
        // 截断切在最后一行的数字中间（`1.4e`）：末帧丢弃，前面的帧照常
        let cut = DUMP_ORTHO.replace("2 1 Fe 1.445 1.435 1.435\n", "2 1 Fe 1.445 1.435 1.4e");
        let traj = parse_traj(&cut, Some(LammpsUnits::Real)).unwrap();
        assert_eq!(traj.n_frames(), 1);
        // 同样的坏字段不在最后一行：截断解释不了，即使在末帧也报错
        let bad = DUMP_ORTHO.replace("1 1 Fe 0.01  0.0   0.0", "1 1 Fe 0.01  0.0   0.0e");
        let msg = format!("{:#}", parse_traj(&bad, Some(LammpsUnits::Real)).unwrap_err());
        assert!(msg.contains("frame 1") && msg.contains("z = '0.0e'"), "{msg}");
    }

    #[test]
    fn test_boundary_flags_set_pbc() {
        let with = |flags: &str| {
            let mut text = DUMP_ORTHO.replace("ITEM: BOX BOUNDS pp pp pp", &format!("ITEM: BOX BOUNDS {flags}"));
            if flags.starts_with("xy") {
                // A triclinic header has a tilt on every bounds line
                text = text.replace("0 2.87\n", "0 2.87 0\n");
            }
            parse_traj(&text, Some(LammpsUnits::Real)).unwrap().frames[0].pbc
        };
        assert_eq!(with("pp pp pp"), [true; 3]);
        assert_eq!(with("pp pp ff"), [true, true, false]);
        assert_eq!(with("pp ss fm"), [true, false, false]);
        assert_eq!(with("xy xz yz pp fs pp"), [true, false, true]);
        // 旧版 LAMMPS 不写标志：按周期
        assert_eq!(with(""), [true; 3]);
    }

    /// `dump_modify triclinic/general yes` (LAMMPS dump manual): the box is three edge
    /// vectors plus the origin, and coordinates are already in that frame. It used to be
    /// read as `lo hi tilt`, giving a nonsense box.
    #[test]
    fn test_general_triclinic_box() {
        // A along +y, B along −x: not lower-triangular, so reading it as restricted goes wrong
        let text = "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\n\
                    ITEM: BOX BOUNDS abc origin pp pp ff\n0 4 0 1\n-4 0 0 2\n0 0 4 3\n\
                    ITEM: ATOMS id type element x y z\n1 1 O 1 4 3\n2 1 H 0 2 4\n";
        let (traj, _) = parse_lammps_dump(text, None).unwrap();
        let f = &traj.frames[0];
        let cell = f.cell.as_ref().unwrap();
        assert_eq!(cell.matrix, Matrix3::new(0.0, 4.0, 0.0, -4.0, 0.0, 0.0, 0.0, 0.0, 4.0));
        assert_eq!(cell.origin, Vector3::new(1.0, 2.0, 3.0));
        assert_eq!(f.pbc, [true, true, false]);
        assert_eq!(f.positions()[1], Vector3::new(0.0, 2.0, 4.0), "x y z taken as written");
        // Scaled coordinates are relative to A B C: origin + 0.5·A = (1, 4, 3)
        let scaled = text.replace("x y z\n1 1 O 1 4 3", "xs ys zs\n1 1 O 0.5 0 0")
                         .replace("2 1 H 0 2 4", "2 1 H 0.5 0.25 0.25");
        let (traj, _) = parse_lammps_dump(&scaled, None).unwrap();
        assert!((traj.frames[0].positions()[0] - Vector3::new(1.0, 4.0, 3.0)).norm() < 1e-12);
        // One number short is an error (it used to give an empty trajectory and a warning)
        let bad = text.replace("-4 0 0 2", "-4 0 0");
        let err = format!("{:#}", parse_lammps_dump(&bad, None).unwrap_err());
        assert!(err.contains("frame 0") && err.contains("abc origin line 2"), "{err}");
    }

    /// A dump with a `typelabel` column and no `element` column used to give `X<type>`.
    #[test]
    fn test_typelabel_column() {
        let text = "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\nITEM: BOX BOUNDS pp pp pp\n\
                    0 10\n0 10\n0 10\nITEM: ATOMS id typelabel x y z\n1 O_b 0 0 0\n2 P 1 0 0\n";
        let f = parse_lammps_dump(text, None).unwrap().0.frames.remove(0);
        assert_eq!((f.atom(0).element, f.atom(0).label), ("O", Some("O_b")));
        assert_eq!((f.atom(1).element, f.atom(1).label), ("P", None));
        // The element column wins
        let both = text.replace("id typelabel x y z\n1 O_b", "id element typelabel x y z\n1 Si O_b")
                       .replace("2 P 1", "2 P P 1");
        assert_eq!(parse_lammps_dump(&both, None).unwrap().0.frames[0].atom(0).element, "Si");
    }
}
