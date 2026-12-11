use std::path::Path;
use ferro_core::{Atom, Cell, Frame, Trajectory};
use ferro_core::units::{convert_length, LengthUnit};
use nalgebra::{Matrix3, Vector3};
use super::util::{capitalize_symbol, element_from_label};
use anyhow::{bail, Context, Result};
use crate::Notice;

pub fn read_cp2k_inp(path: &Path) -> Result<(Trajectory, Vec<Notice>)> {
    let content = super::util::read_text(path)?;
    parse_cp2k(&content).with_context(|| format!("parsing {}", path.display()))
}

/// The notes on the input's &SUBSYS sections, or an error when the one ferro reads is not
/// the one CP2K uses.
///
/// A MIXED run has one &FORCE_EVAL per force field, but only MULTIPLE_SUBSYS T gives each
/// its own &SUBSYS; the structure comes from the first one, which a note says rather than
/// passing the others over. CP2K takes the master's (first of FORCE_EVAL_ORDER), so another
/// master is refused rather than read wrong (review 2026-11-13 C1-15 and its review).
fn subsys_notes(stripped: &[&str]) -> Result<Vec<Notice>> {
    let subsys: Vec<usize> = (0..stripped.len()).filter(|&i| stripped[i].eq_ignore_ascii_case("&subsys")).collect();
    let mut notes = Vec::new();
    if subsys.len() > 1 {
        // CP2K's multiple_fe_list (force_env_types.F): an order as long as the &FORCE_EVAL count
        // puts its first entry first; one entry short, the &FORCE_EVAL it leaves out is the master
        // (a MIXED one listing `2 3`), whatever its METHOD. Absent, the order is `1`
        // (review 2026-11-22 D8-3, checked against cp2k 88442da4f9)
        let n_fe = stripped.iter().filter(|l| l.eq_ignore_ascii_case("&force_eval")).count();
        let order: Vec<usize> = stripped.iter()
            .find_map(|l| {
                let mut w = l.split_whitespace();
                w.next()?.eq_ignore_ascii_case("force_eval_order")
                    .then(|| w.filter_map(|v| v.parse().ok()).collect())
            })
            .unwrap_or_else(|| vec![1]);
        let master = if order.len() + 1 == n_fe {
            (1..=n_fe).find(|i| !order.contains(i))
        } else {
            order.first().copied()
        };
        if let Some(m) = master.filter(|&m| m != 1) {
            bail!(
                "FORCE_EVAL_ORDER makes &FORCE_EVAL {m} the master (listed first, or the one \
                 left out of a list one short), whose &SUBSYS CP2K uses; ferro reads only the first \
                 &SUBSYS, so put the master &FORCE_EVAL first"
            );
        }
        notes.push(Notice::note(Some(subsys[1] + 1), format!(
            "{} &SUBSYS sections; the structure is read from the first (line {})",
            subsys.len(), subsys[0] + 1
        )));
    }
    Ok(notes)
}

/// The lines trimmed and cut at the first `!` or `#`, one per input line
fn strip_comments(content: &str) -> Vec<&str> {
    content.lines()
        .map(|l| {
            let l = l.trim();
            // CP2K comments start with ! or #
            // ferro-python/python/ferro/jobs/cp2k.py `_split_comment` strips them too, but cuts at the
            // first of the two outside quotes; this one cuts at the first of the two and ignores quotes. Not
            // merged: one reads coordinates out of an input, the other rewrites a template and must
            // keep the comment, and a Rust helper would have to cross the FFI for one line
            // Trim again after the cut: section names are compared as whole lines, and the
            // trailing blank `&CELL ! note` leaves would make it miss
            // The earlier of the two: `&CELL # note ! x` used to keep `&CELL # note` (review 2026-10-30 A1-L3)
            if let Some(p) = l.find(['!', '#']) { l[..p].trim_end() } else { l }
        })
        .collect()
}

/// The structure and the notes on it. The comments are stripped once, for both
/// (review 2026-12-10 F2-15).
fn parse_cp2k(content: &str) -> Result<(Trajectory, Vec<Notice>)> {
    let stripped = strip_comments(content);

    // ── Find &SUBSYS ──────────────────────────────────────────────────────────
    let subsys_start = stripped.iter().position(|l| {
        // 段名按整行比较（注释已剥、已 trim）：前缀匹配会让 `&COLVAR` 里的 `&COORDINATION`
        // 命中 `&coord`、`&CELL_REF` 命中 `&cell`（CP2K regtest H2O-meta.inp 即报错）
        l.eq_ignore_ascii_case("&subsys")
    }).context("&SUBSYS section not found")?;

    let subsys_end = find_end(&stripped, subsys_start)
        .context("&END SUBSYS not found")?;

    let subsys: &[&str] = &stripped[subsys_start..=subsys_end];

    // ── &KIND label → element map ─────────────────────────────────────────────
    let mut kind_map: std::collections::HashMap<String, String> = Default::default();
    {
        let mut j = 0;
        while j < subsys.len() {
            let low = subsys[j].to_lowercase();
            // `&KIND` 行带 kind 名（`&KIND O`），比较第一个词
            if low.split_whitespace().next() == Some("&kind") {
                let label = low.strip_prefix("&kind").expect("its first word is &kind").trim().to_string();
                // An unclosed &KIND is closed by depth at `&END SUBSYS`: the end line must be a
                // bare `&END` or `&END KIND` (review 2026-11-06 A2-7)
                let end = find_end(subsys, j)
                    .filter(|&e| subsys[e].split_whitespace().nth(1).is_none_or(|n| n.eq_ignore_ascii_case("kind")))
                    .with_context(|| format!("&END KIND not found for &KIND {label}"))?;
                for l in &subsys[j..=end] {
                    let kv: Vec<&str> = l.split_whitespace().collect();
                    // ELEMENT_SYMBOL is the keyword's alias and the value is case-free
                    // (input_cp2k_subsys.F); `ELEMENT fe` used to be stored as `fe`
                    // (review 2026-11-13 C1-7)
                    let key = kv.first().map(|s| s.to_lowercase());
                    if matches!(key.as_deref(), Some("element" | "element_symbol"))
                        && let Some(elem) = kv.get(1) {
                        kind_map.insert(label.clone(), capitalize_symbol(elem));
                    }
                }
            }
            j += 1;
        }
    }

    // ── &CELL ─────────────────────────────────────────────────────────────────
    let (cell_start, cell_end) = top_level_section(subsys, "&cell")?.context("&CELL not found")?;
    let cell_section: &[&str] = &subsys[cell_start..=cell_end];

    let (unit_cell, pbc, cell_muc) = parse_cell_section(cell_section)?;

    // MULTIPLE_UNIT_CELL (cell_methods.F:556, topology_multiple_unit_cell.F): the &CELL one only enlarges
    // the cell, the &TOPOLOGY one only replicates the coordinates; when the latter is not 1 1 1 the two
    // must agree (CP2K aborts too). The &CELL one alone is legal: the coordinates already fill the
    // supercell. CP2K's restart files reset both to 1 1 1 and write the full cell and coordinates
    let topo_muc = match top_level_section(subsys, "&topology")? {
        Some((t, end)) => multiple_unit_cell(&subsys[t..=end])?,
        None => [1; 3],
    };
    if topo_muc != [1; 3] && topo_muc != cell_muc {
        bail!("TOPOLOGY%MULTIPLE_UNIT_CELL {topo_muc:?} and CELL%MULTIPLE_UNIT_CELL {cell_muc:?} \
               have to agree (as CP2K requires)");
    }
    let cell = if cell_muc == [1; 3] {
        unit_cell.clone()
    } else {
        let mut m = unit_cell.matrix;
        for (r, &n) in cell_muc.iter().enumerate() {
            let row = m.row(r) * n as f64;
            m.set_row(r, &row);
        }
        Cell::from_matrix(m)
    };

    // ── &COORD ────────────────────────────────────────────────────────────────
    let Some((coord_start, coord_end)) = top_level_section(subsys, "&coord")? else {
        // CP2K can take them from another file (&TOPOLOGY COORD_FILE_NAME); name it rather than
        // just say &COORD is missing (review 2026-11-22 D2-6)
        let file = top_level_section(subsys, "&topology")?.and_then(|(t, end)| {
            subsys[t + 1..end].iter().find_map(|l| {
                let mut p = l.split_whitespace();
                p.next().filter(|k| k.eq_ignore_ascii_case("coord_file_name")).and(p.next())
            })
        });
        match file {
            Some(f) => bail!("&COORD not found: the coordinates are in {f} (&TOPOLOGY COORD_FILE_NAME), \
                              which ferro does not open; read that file, or write &COORD into the input"),
            None => bail!("&COORD not found"),
        }
    };
    let coord_section: &[&str] = &subsys[coord_start..=coord_end];

    // &COORD 的两个关键字。UNIT 默认 angstrom；SCALED 默认假、单写即真
    // （input_cp2k_subsys.F：default_l_val=.FALSE., lone_keyword_l_val=.TRUE.）
    let mut coord_scale = 1.0;
    let mut scaled = false;
    for l in &coord_section[1..coord_section.len().saturating_sub(1)] {
        let parts: Vec<&str> = l.split_whitespace().collect();
        match parts.first().map(|s| s.to_lowercase()).as_deref() {
            Some("unit") => {
                let u = parts.get(1).context("&COORD UNIT has no value")?;
                coord_scale = length_unit(u)?;
            }
            Some("scaled") => scaled = cp2k_logical(parts.get(1).copied(), true)?,
            _ => {}
        }
    }

    let mut frame = Frame::with_cell(cell, pbc);

    for &l in &coord_section[1..coord_section.len().saturating_sub(1)] {
        let first = l.split_whitespace().next().map(|s| s.to_lowercase());
        if l.is_empty() || matches!(first.as_deref(), Some("unit" | "scaled")) { continue; }

        // 行格式 `KIND x y z [分子名 ...]`（第 5 列起是分子名，不是速度 ——
        // 速度在独立的 &VELOCITY 段，单位 bohr/au_time，本 reader 不读）
        let parts: Vec<&str> = l.split_whitespace().collect();
        let Some([x, y, z]) = parse_vec3(&parts[1..]) else {
            bail!("invalid &COORD line {l:?}: expected KIND x y z ({NUMBERS_ONLY})");
        };

        let label = parts[0].to_string();
        let elem = kind_map.get(&label.to_lowercase())
            .cloned()
            .unwrap_or_else(|| element_from_label(&label));

        let v = Vector3::new(x, y, z);
        // SCALED is relative to the unit cell (topology_cp2k.F:108 uses cell_muc, the A B C as written)
        let position = if scaled { unit_cell.fractional_to_cartesian(v) } else { v * coord_scale };

        let mut atom = Atom::new(elem, position);
        // Only a kind name that is not the element is a label, as the output readers fill it
        // (review 2026-11-22 D2-3, user decision)
        if atom.element != label {
            atom.label = Some(label);
        }
        frame.add_atom(atom);
    }

    if topo_muc != [1; 3] {
        // Order as in topology_multiple_unit_cell.F: k outer, j, i inner; each block keeps the atom
        // order; the shifts are unit-cell vectors
        let base = frame.clone();
        let (a, b, c) = (unit_cell.matrix.row(0).transpose(), unit_cell.matrix.row(1).transpose(),
                         unit_cell.matrix.row(2).transpose());
        for k in 0..topo_muc[2] {
            for j in 0..topo_muc[1] {
                for i in 0..topo_muc[0] {
                    if (i, j, k) == (0, 0, 0) { continue; }
                    let shift = a * i as f64 + b * j as f64 + c * k as f64;
                    for n in 0..base.n_atoms() {
                        let mut atom = base.atom(n).to_atom();
                        atom.position += shift;
                        frame.add_atom(atom);
                    }
                }
            }
        }
    }

    let notes = subsys_notes(&stripped)?;
    Ok((Trajectory::from_frame(frame), notes))
}

/// `MULTIPLE_UNIT_CELL n1 n2 n3` at the top level of `section` (default 1 1 1);
/// CP2K accepts integers greater than zero only.
fn multiple_unit_cell(section: &[&str]) -> Result<[usize; 3]> {
    let mut depth = 0usize;
    for l in section {
        let parts: Vec<&str> = l.split_whitespace().collect();
        let Some(key) = parts.first().map(|s| s.to_lowercase()) else { continue };
        if key.starts_with("&end") { depth = depth.saturating_sub(1); continue; }
        if key.starts_with('&') { depth += 1; continue; }
        if depth == 1 && key == "multiple_unit_cell" {
            // Regtests often write `${NREP}`: this reader does not expand @SET variables, and says so
            // rather than read one unit cell
            if parts[1..].iter().any(|s| s.contains('$')) {
                bail!("{l:?} uses a CP2K preprocessor variable; ferro does not expand @SET, \
                       write the numbers in");
            }
            let n: Option<Vec<usize>> = parts[1..].iter().map(|s| s.parse().ok().filter(|&n| n > 0)).collect();
            return match n.as_deref() {
                Some(&[n1, n2, n3]) => Ok([n1, n2, n3]),
                _ => bail!("invalid {l:?}: MULTIPLE_UNIT_CELL takes three integers greater than zero"),
            };
        }
    }
    Ok([1; 3])
}

fn parse_cell_section(section: &[&str]) -> Result<(Cell, [bool; 3], [usize; 3])> {
    // Supports:
    //   A x y z / B x y z / C x y z  (explicit vectors)
    //   ABC a b c  (diagonal only, Angstrom)
    //   ALPHA_BETA_GAMMA α β γ (angles, paired with ABC)
    let mut vecs: [Option<[f64; 3]>; 3] = [None; 3];
    let mut abc: Option<[f64; 3]> = None;
    let mut angles: [f64; 3] = [90.0; 3];
    // PERIODIC：X Y Z XY XZ YZ XYZ NONE，缺省 XYZ（input_cp2k_subsys.F）
    let mut pbc = [true; 3];
    let mut symmetry: Option<String> = None;
    let mut cell_file: Option<&str> = None;

    // CP2K 的 &CELL 没有 UNIT 关键字：单位逐关键字写在数值前，`A [bohr] 10 0 0`，
    // 缺省 angstrom / deg（input_cp2k_subsys.F 的 unit_str）
    // 只读 &CELL 本层：子段 &CELL_REF（NPT 的参考胞）也有 ABC / A B C，以前后写的覆盖前写的
    let mut depth = 0usize;
    for l in section {
        let parts: Vec<&str> = l.split_whitespace().collect();
        let Some(key) = parts.first().map(|s| s.to_lowercase()) else { continue };
        if key.starts_with("&end") { depth = depth.saturating_sub(1); continue; }
        if key.starts_with('&') { depth += 1; continue; }
        if depth != 1 { continue; }
        let (unit, vals) = match parts.get(1) {
            Some(u) if u.starts_with('[') && u.ends_with(']') => (Some(&u[1..u.len() - 1]), &parts[2..]),
            _ => (None, &parts[1..]),
        };
        let parsed = || -> Result<[f64; 3]> {
            parse_vec3(vals).with_context(|| format!("invalid &CELL line {l:?} ({NUMBERS_ONLY})"))
        };
        match key.as_str() {
            "a" | "b" | "c" | "abc" => {
                let scale = length_unit(unit.unwrap_or("angstrom"))?;
                let v = parsed()?.map(|x| x * scale);
                match key.as_str() {
                    "a" => vecs[0] = Some(v),
                    "b" => vecs[1] = Some(v),
                    "c" => vecs[2] = Some(v),
                    _ => abc = Some(v),
                }
            }
            "alpha_beta_gamma" => {
                let to_deg = match unit.map(str::to_lowercase).as_deref() {
                    None | Some("deg") => 1.0,
                    Some("rad") => 180.0 / std::f64::consts::PI,
                    Some(u) => bail!("unsupported angle unit [{u}] in &CELL (expected deg or rad)"),
                };
                angles = parsed()?.map(|x| x * to_deg);
            }
            "periodic" => {
                let v = vals.first().copied().unwrap_or("");
                pbc = cp2k_periodic(v).with_context(|| format!(
                    "unknown &CELL PERIODIC {v:?} (expected X Y Z XY XZ YZ XYZ NONE)"))?;
            }
            "unit" => bail!(
                "&CELL has no UNIT keyword in CP2K; give the unit per keyword, e.g. A [bohr] 10 0 0"
            ),
            "symmetry" => symmetry = vals.first().map(|v| v.to_uppercase()),
            "cell_file_name" => cell_file = vals.first().copied(),
            _ => {}
        }
    }

    let cell = if let (Some(a), Some(b), Some(c)) = (vecs[0], vecs[1], vecs[2]) {
        Cell::from_matrix(Matrix3::from_row_slice([a, b, c].as_flattened()))
    } else if let Some([a, b, c]) = abc {
        Cell::from_lengths_angles(a, b, c, angles[0], angles[1], angles[2])?
    } else if let Some(f) = cell_file {
        // review 2026-11-22 D2-6
        bail!("cannot parse &CELL: the cell is in {f} (CELL_FILE_NAME), which ferro does not open; \
               write A/B/C vectors or ABC lengths into &CELL")
    } else {
        bail!("cannot parse &CELL: need A/B/C vectors or ABC lengths")
    };
    if let Some(sym) = &symmetry {
        check_symmetry(sym, &cell)?;
    }
    Ok((cell, pbc, multiple_unit_cell(section)?))
}

/// `&CELL SYMMETRY`: CP2K's `init_cell` (cell_methods.F) rebuilds the cell in that shape,
/// whether it was given as ABC + ALPHA_BETA_GAMMA or as A/B/C, and uses the result. ferro does
/// not symmetrise; it reads the cell as written when that already has the shape, and refuses it
/// otherwise. `ABC` with `SYMMETRY HEXAGONAL` used to be read as an orthogonal cell where CP2K
/// runs one with gamma = 60 (review 2026-11-13 C1-3). Names and constraints from CP2K master's
/// `input_cp2k_subsys.F` / `init_cell`; plain HEXAGONAL is HEXAGONAL_GAMMA_60, TETRAGONAL is
/// TETRAGONAL_AB.
///
/// `init_cell` also rebuilds the orientation (a along x, b in the xy plane), so A/B/C vectors
/// of the right shape but another orientation are refused too. The tolerances (1e-4 relative,
/// 0.01°) let hand-rounded vectors through: CP2K symmetrises those by that much.
fn check_symmetry(sym: &str, cell: &Cell) -> Result<()> {
    if matches!(sym, "NONE" | "TRICLINIC") {
        return Ok(());
    }
    let [a, b, c] = cell.lengths();
    let [al, be, ga] = cell.angles();
    let len = |x: f64, y: f64| (x - y).abs() <= 1e-4 * x.max(y);
    let ang = |x: f64, y: f64| (x - y).abs() <= 1e-2;
    let ab90 = ang(al, 90.0) && ang(be, 90.0);
    let right = ab90 && ang(ga, 90.0);
    let (ok, shape) = match sym {
        "MONOCLINIC" => (ang(al, 90.0) && ang(ga, 90.0), "alpha = gamma = 90"),
        "MONOCLINIC_GAMMA_AB" => (len(a, b) && ab90, "a = b, alpha = beta = 90"),
        "ORTHORHOMBIC" => (right, "alpha = beta = gamma = 90"),
        "TETRAGONAL" | "TETRAGONAL_AB" => (right && len(a, b), "a = b, all angles 90"),
        "TETRAGONAL_AC" => (right && len(a, c), "a = c, all angles 90"),
        "TETRAGONAL_BC" => (right && len(b, c), "b = c, all angles 90"),
        "CUBIC" => (right && len(a, b) && len(a, c), "a = b = c, all angles 90"),
        "HEXAGONAL" | "HEXAGONAL_GAMMA_60" => (len(a, b) && ab90 && ang(ga, 60.0), "a = b, alpha = beta = 90, gamma = 60"),
        "HEXAGONAL_GAMMA_120" => (len(a, b) && ab90 && ang(ga, 120.0), "a = b, alpha = beta = 90, gamma = 120"),
        "RHOMBOHEDRAL" => (len(a, b) && len(a, c) && ang(al, be) && ang(al, ga), "a = b = c, alpha = beta = gamma"),
        _ => bail!("unknown &CELL SYMMETRY {sym}"),
    };
    let standard = Cell::from_lengths_angles(a, b, c, al, be, ga)?;
    let oriented = (cell.matrix - standard.matrix).abs().max() <= 1e-4 * a.max(b).max(c);
    if !ok || !oriented {
        let what = if ok { "a along x and b in the xy plane".to_string() } else { shape.to_string() };
        bail!("&CELL SYMMETRY {sym}: CP2K rebuilds the cell with {what}, but the cell given has \
               a b c = {a:.6} {b:.6} {c:.6} Å, alpha beta gamma = {al:.4} {be:.4} {ga:.4}°{}; ferro \
               does not symmetrise, so write the cell that way or drop SYMMETRY",
              if ok { " in another orientation" } else { "" });
    }
    Ok(())
}

/// A CP2K periodicity value (`&CELL PERIODIC`, the output header's `CELL| Periodicity`) → pbc per
/// axis. Values X Y Z XY XZ YZ XYZ NONE (input_cp2k_subsys.F), case-insensitive; `None` when not one
/// of them. Shared by cp2k.rs, cp2k_sp.rs and cp2k_md.rs, which treat `None` differently on
/// purpose: the input reader errors (a user typed it, and a guessed pbc changes every distance),
/// while the two output readers fall back to XYZ, CP2K's default, because CP2K itself printed the
/// value and only accepts the names above (review 2026-10-30 A1-L4).
pub(crate) fn cp2k_periodic(v: &str) -> Option<[bool; 3]> {
    let v = v.to_uppercase();
    match v.as_str() {
        "NONE" => Some([false; 3]),
        "X" | "Y" | "Z" | "XY" | "XZ" | "YZ" | "XYZ" => Some([v.contains('X'), v.contains('Y'), v.contains('Z')]),
        _ => None,
    }
}

/// Length unit → its size in Å. CP2K takes any unit; only angstrom and bohr are read here, anything
/// else is an error — every non-bohr unit used to be taken as Å, so `UNIT nm` was off tenfold, silently
fn length_unit(u: &str) -> Result<f64> {
    let Some(unit) = LengthUnit::from_name(u) else {
        bail!("unsupported length unit {:?} (supported: angstrom, bohr)", u.to_lowercase());
    };
    Ok(convert_length(1.0, unit, LengthUnit::Angstrom))
}

/// CP2K 的逻辑值，照 cp_parser_methods.F `parser_get_logical` 的那张表（不区分大小写）；
/// 关键字单写时取 `lone`。表外的值报错 —— CP2K 自己也会 abort
fn cp2k_logical(value: Option<&str>, lone: bool) -> Result<bool> {
    let Some(v) = value else { return Ok(lone) };
    match v.to_uppercase().as_str() {
        "1" | "T" | ".T." | "TRUE" | ".TRUE." | "Y" | "YES" | "ON" => Ok(true),
        "0" | "F" | ".F." | "FALSE" | ".FALSE." | "N" | "NO" | "OFF" => Ok(false),
        other => bail!("{other:?} is not a CP2K logical value"),
    }
}

/// The `name` section (`&cell`, matched as the whole line) directly inside `subsys`, whose
/// line 0 is `&SUBSYS`, as (start, end) line indices. Nested sections are skipped whole: the
/// `&SUBSYS/&PRINT/&CELL` print key before the real `&CELL` used to be taken for it and a valid
/// input refused, and a `&COORD` nested in a colvar is no structure either (review 2026-11-13
/// C1-9). `subsys` is a slice of the trimmed, comment-stripped lines of `parse_cp2k`.
fn top_level_section(subsys: &[&str], name: &str) -> Result<Option<(usize, usize)>> {
    let mut j = 1;
    while j < subsys.len() {
        let l = subsys[j];
        if l.starts_with('&') && !l.get(..4).is_some_and(|p| p.eq_ignore_ascii_case("&end")) {
            let end = find_end(subsys, j).with_context(|| format!("no &END for {l}"))?;
            if l.eq_ignore_ascii_case(name) {
                return Ok(Some((j, end)));
            }
            j = end + 1;
        } else {
            j += 1;
        }
    }
    Ok(None)
}

fn find_end(lines: &[&str], start: usize) -> Option<usize> {
    let mut depth = 0usize;
    for (j, l) in lines[start..].iter().enumerate() {
        let is_end = l.get(..4).is_some_and(|p| p.eq_ignore_ascii_case("&end"));
        if l.starts_with('&') && !is_end {
            depth += 1;
        } else if is_end {
            depth = depth.saturating_sub(1);
            if depth == 0 { return Some(start + j); }
        }
    }
    None
}

/// Appended to a `&COORD` / `&CELL` line that does not parse (review 2026-11-13 C1-14). Same
/// wording as qe.rs's `fortran_vec3`; one sentence is not worth a cross-reader constant
const NUMBERS_ONLY: &str =
    "arithmetic expressions such as 1/3 or sqrt(3)/2 are not supported; write each value as a decimal number";

fn parse_vec3(parts: &[&str]) -> Option<[f64; 3]> {
    if parts.len() < 3 { return None; }
    // CP2K reads reals with Fortran READ, so `1.435D0` is a number; the hint above told such a
    // line to write decimals (review of C1-14). Same one-liner as qe.rs's `ffloat`, not shared
    // for one line across readers
    let f = |s: &str| s.replace(['d', 'D'], "e").parse().ok();
    Some([f(parts[0])?, f(parts[1])?, f(parts[2])?])
}

#[cfg(test)]
mod tests {
    use super::*;

    const WATER_INP: &str = "
&FORCE_EVAL
  METHOD Quickstep
  &SUBSYS
    &CELL
      ABC 10.0 10.0 10.0
    &END CELL
    &COORD
      O  0.000  0.000  0.119
      H  0.000  0.763 -0.477
      H  0.000 -0.763 -0.477
    &END COORD
  &END SUBSYS
&END FORCE_EVAL
";

    const FE_INP: &str = "
&FORCE_EVAL
  &SUBSYS
    &CELL
      A 2.87 0.0  0.0
      B 0.0  2.87 0.0
      C 0.0  0.0  2.87
    &END CELL
    &COORD
      Fe1  0.0   0.0   0.0
      Fe2  1.435 1.435 1.435
    &END COORD
    &KIND Fe1
      ELEMENT Fe
    &END KIND
    &KIND Fe2
      ELEMENT Fe
    &END KIND
  &END SUBSYS
&END FORCE_EVAL
";

    use crate::testutil::write_tmp as tmp;

    /// A kind name is a label only when it is not the element, as the output readers fill it
    /// (review 2026-11-22 D2-3)
    #[test]
    fn a_kind_named_as_its_element_is_no_label() {
        let water = parse_cp2k(WATER_INP).unwrap().0;
        assert!(water.frames[0].atoms().all(|a| a.label.is_none()));
        let fe = parse_cp2k(FE_INP).unwrap().0;
        let labels: Vec<_> = fe.frames[0].atoms().map(|a| a.label.map(str::to_string)).collect();
        assert_eq!(labels, [Some("Fe1".to_string()), Some("Fe2".to_string())]);
    }

    /// A cell or coordinates kept in another file (CELL_FILE_NAME, &TOPOLOGY COORD_FILE_NAME)
    /// are named in the error (review 2026-11-22 D2-6).
    #[test]
    fn external_cell_and_coordinate_files_are_named() {
        let text = WATER_INP.replace("ABC 10.0 10.0 10.0", "CELL_FILE_NAME box.cell");
        let err = format!("{:#}", parse_cp2k(&text).unwrap_err());
        assert!(err.contains("box.cell") && err.contains("CELL_FILE_NAME"), "{err}");

        let start = WATER_INP.find("    &COORD").unwrap();
        let end = WATER_INP.find("  &END SUBSYS").unwrap();
        let text = format!("{}    &TOPOLOGY\n      COORD_FILE_NAME water.xyz\n      COORD_FILE_FORMAT XYZ\n    \
                            &END TOPOLOGY\n{}", &WATER_INP[..start], &WATER_INP[end..]);
        let err = format!("{:#}", parse_cp2k(&text).unwrap_err());
        assert!(err.contains("water.xyz") && err.contains("COORD_FILE_NAME"), "{err}");
    }

    #[test]
    fn test_section_names_match_whole_words() {
        // From CP2K regtest QS/regtest-gpw-2-2/H2O-meta.inp: the &COORDINATION in &COLVAR comes
        // before &COORD; a &CELL_REF subsection before and after ABC in &CELL, and a trailing comment
        let text = WATER_INP
            .replace("    &CELL\n", "    &CELL ! comment\n      &CELL_REF\n        ABC 9 9 9\n      &END CELL_REF\n")
            .replace("    &END CELL\n", "      &CELL_REF\n        ABC 8 8 8\n      &END CELL_REF\n    &END CELL\n")
            .replace("    &COORD\n", "    &COLVAR\n      &COORDINATION\n        ATOMS_FROM 1\n        \
                ATOMS_TO 2\n      &END COORDINATION\n    &END COLVAR\n    &COORD\n");
        let traj = read_cp2k_inp(&tmp("colvar.inp", &text)).unwrap().0;
        let f = traj.first().unwrap();
        assert_eq!(f.n_atoms(), 3);
        let [a, ..] = f.cell.as_ref().unwrap().lengths();
        assert!((a - 10.0).abs() < 1e-9, "the cell is &CELL's ABC 10, not &CELL_REF's 9 / 8: {a}");
    }

    /// A MIXED run (several `&FORCE_EVAL`) is read from the first `&SUBSYS`: a second one gets
    /// a note at its line, and a FORCE_EVAL_ORDER whose master is not the first is an error,
    /// as CP2K would take the master's structure (review 2026-11-13 C1-15 and its review)
    #[test]
    fn a_second_subsys_is_noted_and_another_master_refused() {
        let read = |name: &str, text: &str| read_cp2k_inp(&tmp(name, text));
        // MULTIPLE_SUBSYS F (the default): sub-force-evals carry no &SUBSYS, nothing is passed over
        let one = format!("{FE_INP}&FORCE_EVAL\n&END FORCE_EVAL\n");
        assert!(read("one_subsys.inp", &one).unwrap().1.is_empty());
        // A comment glued to the section name still counts
        let two = format!("{FE_INP}{}", FE_INP.replacen("  &SUBSYS\n", "  &subsys!second\n", 1));
        let line = FE_INP.lines().count() + 1 + FE_INP.lines().position(|l| l.trim() == "&SUBSYS").unwrap();
        let order = |o: &str| format!("{two}&MULTIPLE_FORCE_EVALS\n  FORCE_EVAL_ORDER {o}\n&END MULTIPLE_FORCE_EVALS\n");
        let (traj, notes) = read("two_subsys.inp", &order("1 2")).unwrap();
        assert_eq!(traj.frames[0].n_atoms(), 2);
        assert_eq!(notes.len(), 1, "{notes:?}");
        assert!(notes[0].message.contains("2 &SUBSYS sections"), "{:?}", notes[0]);
        assert_eq!(notes[0].line, Some(line));
        // The master is the first of an order as long as the &FORCE_EVAL count, else the one an
        // order one short leaves out, METHOD aside (CP2K's multiple_fe_list, review 2026-11-22
        // D8-3). Absent, the order is `1`: of two &FORCE_EVAL, the second is the master
        let three = |o: &str| format!("{two}&FORCE_EVAL\n&END FORCE_EVAL\n\
                                       &MULTIPLE_FORCE_EVALS\n  FORCE_EVAL_ORDER {o}\n&END MULTIPLE_FORCE_EVALS\n");
        let (_, notes) = read("order_23.inp", &three("2 3")).unwrap();
        assert_eq!(notes.len(), 1, "the second &SUBSYS is still noted: {notes:?}");
        for (name, text) in [("order_none.inp", two.clone()), ("order_21.inp", order("2 1")),
                             ("order_13.inp", three("1 3")), ("order_213.inp", three("2 1 3"))] {
            let err = format!("{:#}", read(name, &text).unwrap_err());
            assert!(err.contains("FORCE_EVAL_ORDER makes &FORCE_EVAL 2 the master"), "{name}: {err}");
        }
    }

    /// An expression in `&COORD` or `&CELL` is an error saying expressions are not read
    /// (review 2026-11-13 C1-14)
    #[test]
    fn an_expression_in_coord_or_cell_is_an_error_saying_so() {
        for (k, (from, to)) in [("1.435 1.435 1.435", "2.87/2 1.435 1.435"), ("A 2.87 0.0  0.0", "A 2.87 0.0  0*1")]
            .into_iter().enumerate() {
            let text = FE_INP.replacen(from, to, 1);
            assert_ne!(text, FE_INP);
            let err = format!("{:#}", read_cp2k_inp(&tmp(&format!("expr_{k}.inp"), &text)).unwrap_err());
            assert!(err.contains("arithmetic expressions"), "{err}");
        }
        // A Fortran D exponent is a number, not an expression (review of C1-14)
        let text = FE_INP.replacen("1.435 1.435 1.435", "1.435D0 1.435d0 14.35D-1", 1)
            .replacen("A 2.87 0.0  0.0", "A 2.87D0 0.0  0.0", 1);
        let (traj, _) = read_cp2k_inp(&tmp("d_exp.inp", &text)).unwrap();
        assert!((traj.frames[0].positions()[1] - Vector3::new(1.435, 1.435, 1.435)).norm() < 1e-12);
        assert!((traj.frames[0].cell.as_ref().unwrap().matrix[(0, 0)] - 2.87).abs() < 1e-12);
    }

    /// An unclosed `&KIND` is an error like every other unclosed section; it used to run on to
    /// `&END SUBSYS` silently (review 2026-11-06 A2-7)
    #[test]
    fn an_unclosed_kind_is_an_error() {
        let text = FE_INP.replacen("      ELEMENT Fe\n    &END KIND\n", "      ELEMENT Fe\n", 1);
        assert_ne!(text, FE_INP);
        let err = format!("{:#}", read_cp2k_inp(&tmp("open_kind.inp", &text)).unwrap_err());
        assert!(err.contains("&END KIND not found for &KIND fe1"), "{err}");
    }

    /// Review 2026-11-13 C1-3: CP2K rebuilds the cell in the SYMMETRY's shape; ferro reads a
    /// cell already in that shape and refuses one that is not (ABC + HEXAGONAL was read as
    /// orthogonal where CP2K runs gamma = 60)
    #[test]
    fn a_cell_symmetry_is_checked_against_the_cell() {
        let abc = "      A 2.87 0.0  0.0\n      B 0.0  2.87 0.0\n      C 0.0  0.0  2.87\n";
        assert!(FE_INP.contains(abc));
        let read = |cell: &str, k: usize| read_cp2k_inp(&tmp(&format!("sym_{k}.inp"), &FE_INP.replace(abc, cell))).map(|(t, _)| t);
        // (input, gamma read back)
        let ok = [
            ("      ABC 2.87 2.87 2.87\n      SYMMETRY CUBIC\n", 90.0),
            ("      ABC 3 3 5\n      ALPHA_BETA_GAMMA 90 90 60\n      SYMMETRY hexagonal\n", 60.0),
            ("      ABC 3 3 5\n      ALPHA_BETA_GAMMA 90 90 120\n      SYMMETRY HEXAGONAL_GAMMA_120\n", 120.0),
            ("      ABC 3 4 5\n      ALPHA_BETA_GAMMA 90 100 90\n      SYMMETRY MONOCLINIC\n", 90.0),
            ("      ABC 3 4 5\n      ALPHA_BETA_GAMMA 70 80 100\n      SYMMETRY NONE\n", 100.0),
            // sqrt(3)/2 * 3 written to 4 decimals: CP2K symmetrises it, ferro takes it as written
            ("      A 3 0 0\n      B 1.5 2.5981 0\n      C 0 0 5\n      SYMMETRY HEXAGONAL\n", 60.0),
        ];
        for (k, (cell, gamma)) in ok.iter().enumerate() {
            let traj = read(cell, k).unwrap_or_else(|e| panic!("{cell}: {e:#}"));
            let g = traj.first().unwrap().cell.as_ref().unwrap().angles()[2];
            assert!((g - gamma).abs() < 1e-2, "{cell}: gamma {g}");
        }
        let bad = [
            ("      ABC 3 3 5\n      SYMMETRY HEXAGONAL\n", "gamma = 60"),
            ("      ABC 2.87 2.87 3\n      SYMMETRY CUBIC\n", "a = b = c"),
            ("      A 2.87 0 0\n      B 1 2.87 0\n      C 0 0 2.87\n      SYMMETRY ORTHORHOMBIC\n", "= 90"),
            ("      ABC 3 3 3\n      SYMMETRY TRIGONAL\n", "unknown &CELL SYMMETRY TRIGONAL"),
            // Right shape, other orientation: CP2K runs diag(3, 4, 5)
            ("      A 0 3 0\n      B 4 0 0\n      C 0 0 5\n      SYMMETRY ORTHORHOMBIC\n", "in another orientation"),
        ];
        for (k, (cell, want)) in bad.iter().enumerate() {
            let err = format!("{:#}", read(cell, 10 + k).unwrap_err());
            assert!(err.contains(want), "{cell}: {err}");
        }
    }

    /// Review 2026-11-13 C1-9: the &SUBSYS/&PRINT/&CELL print key before the real &CELL was
    /// taken for the cell, and the input refused
    #[test]
    fn the_cell_print_key_is_not_the_cell() {
        // A &PRINT/&CELL print key and a colvar's nested &COORD (x y z, no kind) before the
        // real sections, and a real &CELL with PERIODIC that must still be read
        let nested = "  &SUBSYS\n    &PRINT\n      &CELL\n        UNIT angstrom\n      &END CELL\n    &END PRINT\n    \
                      &COLVAR\n      &RMSD\n        &FRAME\n          &COORD\n            0.0 0.0 0.0\n          \
                      &END COORD\n        &END FRAME\n      &END RMSD\n    &END COLVAR\n";
        let text = FE_INP.replace("  &SUBSYS\n", nested).replace("      C 0.0  0.0  2.87\n", "      C 0.0  0.0  2.87\n      PERIODIC XY\n");
        assert!(text.contains(nested) && text.contains("PERIODIC XY"));
        let traj = read_cp2k_inp(&tmp("print_cell.inp", &text)).unwrap().0;
        let f = traj.first().unwrap();
        assert!((f.cell.as_ref().unwrap().lengths()[0] - 2.87).abs() < 1e-9);
        assert_eq!(f.n_atoms(), 2);
        assert_eq!(f.pbc, [true, true, false]);
    }

    /// Review 2026-11-13 C1-7: `ELEMENT_SYMBOL` was not read, and `ELEMENT fe` became element `fe`
    #[test]
    fn the_kind_element_takes_its_alias_and_any_case() {
        for (k, (key, val)) in [("ELEMENT", "fe"), ("ELEMENT_SYMBOL", "Fe"), ("element_symbol", "FE")].into_iter().enumerate() {
            // Kinds named so that the label alone gives no element
            let text = FE_INP.replace("      ELEMENT Fe\n", &format!("      {key} {val}\n"))
                .replace("Fe1", "Q1").replace("Fe2", "Q2");
            assert_eq!(text.matches(&format!("      {key} {val}\n")).count(), 2, "{key} {val}: not substituted");
            // Names differing only in case are one file on a case-insensitive file system
            let traj = read_cp2k_inp(&tmp(&format!("kind_{k}.inp"), &text)).unwrap().0;
            let f = traj.first().unwrap();
            assert!((0..f.n_atoms()).all(|i| f.element(i) == "Fe"), "{key} {val}: {:?}", f.element(0));
        }
    }

    #[test]
    fn a_comment_starts_at_the_first_of_bang_and_hash() {
        let text = WATER_INP.replace("    &CELL\n", "    &CELL # note ! more\n");
        assert_ne!(text, WATER_INP, "fixture has no plain &CELL line");
        let traj = read_cp2k_inp(&tmp("hash_bang.inp", &text)).unwrap().0;
        assert!(traj.first().unwrap().cell.is_some());
    }

    #[test]
    fn test_water_abc() {
        let traj = read_cp2k_inp(&tmp("water.inp", WATER_INP)).unwrap().0;
        let f = traj.first().unwrap();
        assert_eq!(f.n_atoms(), 3);
        assert_eq!(f.atom(0).element, "O");
    }

    #[test]
    fn test_fe_bcc_explicit_vectors() {
        let traj = read_cp2k_inp(&tmp("fe.inp", FE_INP)).unwrap().0;
        let f = traj.first().unwrap();
        assert_eq!(f.n_atoms(), 2);
        assert_eq!(f.atom(0).element, "Fe");
        let [a, ..] = f.cell.as_ref().unwrap().lengths();
        assert!((a - 2.87).abs() < 1e-4);
    }

    /// Si 原胞：`cell` 是 &CELL 段内容，`coord_kw` 是 &COORD 里坐标前的关键字行
    fn si(cell: &str, coord_kw: &str, x2: &str) -> String {
        format!("&FORCE_EVAL\n&SUBSYS\n&CELL\n{cell}\n&END CELL\n&COORD\n{coord_kw}\n\
                 Si 0.0 0.0 0.0\nSi {x2} {x2} {x2}\n&END COORD\n&END SUBSYS\n&END FORCE_EVAL\n")
    }
    const FCC: &str = "A 0.0 2.715 2.715\nB 2.715 0.0 2.715\nC 2.715 2.715 0.0";

    /// 第 2 个 Si 的 x 坐标与 a1 的 y 分量
    fn x2_and_a1y(text: &str) -> (f64, f64) {
        let f = parse_cp2k(text).unwrap_or_else(|e| panic!("{e:#}\n{text}")).0;
        (f.first().unwrap().atom(1).position.x, f.first().unwrap().cell.as_ref().unwrap().matrix[(0, 1)])
    }

    #[test]
    fn test_scaled_follows_cp2k_logical_table() {
        // 期望值手算（ASE 没有 CP2K 输入的 reader）；真值表取自 CP2K 2026.2
        // cp_parser_methods.F parser_get_logical，单写取 lone_keyword_l_val=.TRUE.
        for kw in ["SCALED", "SCALED T", "scaled yes", "SCALED .TRUE.", "SCALED on", "SCALED 1"] {
            let (x, _) = x2_and_a1y(&si(FCC, kw, "0.25"));
            assert!((x - 1.3575).abs() < 1e-9, "{kw:?} 应为真：分数坐标 0.25 → 1.3575 Å，实际 {x}");
        }
        for kw in ["", "SCALED F", "SCALED .FALSE.", "scaled no", "SCALED OFF", "SCALED 0"] {
            let (x, _) = x2_and_a1y(&si(FCC, kw, "1.3575"));
            assert!((x - 1.3575).abs() < 1e-9, "{kw:?} 应为假：坐标按 Å 原样，实际 {x}");
        }
        let err = parse_cp2k(&si(FCC, "SCALED maybe", "0.25")).expect_err("表外的逻辑值应报错");
        assert!(format!("{err:#}").contains("logical"), "{err:#}");
    }

    #[test]
    fn test_units() {
        const B: f64 = 0.529_177_210_903; // CODATA 2018
        // &COORD 的 UNIT；&CELL 的单位逐关键字写在 [] 里
        let (x, _) = x2_and_a1y(&si(FCC, "UNIT bohr", "2.0"));
        assert!((x - 2.0 * B).abs() < 1e-9, "UNIT bohr：{x}");
        let (x, _) = x2_and_a1y(&si(FCC, "UNIT Angstrom", "1.5"));
        assert!((x - 1.5).abs() < 1e-9, "UNIT Angstrom：{x}");
        let (_, a1y) = x2_and_a1y(&si("A [bohr] 0 5.13 5.13\nB [bohr] 5.13 0 5.13\nC [bohr] 5.13 5.13 0", "", "1"));
        assert!((a1y - 5.13 * B).abs() < 1e-9, "A [bohr]：{a1y}");
        let (_, a1y) = x2_and_a1y(&si("ABC [bohr] 10 10 10\nALPHA_BETA_GAMMA [rad] 1.5707963267948966 \
                                       1.5707963267948966 1.5707963267948966", "", "1"));
        assert!(a1y.abs() < 1e-9, "ABC [bohr] + [rad]：a1 应沿 x");

        for (what, text, needle) in [
            ("&COORD UNIT nm", si(FCC, "UNIT nm", "0.1"), "unsupported length unit"),
            ("&CELL [nm]", si("ABC [nm] 1 1 1", "", "0.1"), "unsupported length unit"),
            ("&CELL UNIT", si(&format!("UNIT bohr\n{FCC}"), "", "0.1"), "no UNIT keyword"),
            ("坐标行解析失败", si(FCC, "", "x"), "invalid &COORD line"),
        ] {
            let err = parse_cp2k(&text).expect_err(what);
            assert!(format!("{err:#}").contains(needle), "{what}：报错应含 {needle:?}，实际 {err:#}");
        }
    }

    #[test]
    fn test_fifth_column_is_a_molecule_name_not_a_velocity() {
        // &COORD 第 5 列是分子名；速度在 &VELOCITY 段。此前第 5–7 列能解析成数就当速度
        let text = si(FCC, "", "1.0 1 2 3");
        let f = parse_cp2k(&text).unwrap().0;
        assert!(f.first().unwrap().velocities().is_none());
    }

    #[test]
    fn test_periodic_keyword_sets_pbc() {
        let pbc = |kw: &str| parse_cp2k(&si(&format!("{FCC}\n{kw}"), "", "1.0")).unwrap().0.frames[0].pbc;
        assert_eq!(pbc(""), [true; 3], "缺省 XYZ");
        assert_eq!(pbc("PERIODIC XYZ"), [true; 3]);
        assert_eq!(pbc("PERIODIC xy"), [true, true, false]);
        assert_eq!(pbc("PERIODIC Z"), [false, false, true]);
        assert_eq!(pbc("PERIODIC NONE"), [false; 3]);
        assert!(parse_cp2k(&si(&format!("{FCC}\nPERIODIC XYZW"), "", "1.0")).is_err());
    }

    /// `&SUBSYS` with the given `&CELL` / `&COORD` / `&TOPOLOGY` bodies.
    fn muc_input(cell: &str, coord: &str, topology: &str) -> String {
        format!("&FORCE_EVAL\n&SUBSYS\n&CELL\n{cell}\n&END CELL\n&COORD\n{coord}\n&END COORD\n\
                 &TOPOLOGY\n{topology}\n&END TOPOLOGY\n&END SUBSYS\n&END FORCE_EVAL\n")
    }

    /// MULTIPLE_UNIT_CELL used to be ignored: one unit cell of atoms in a one-cell box.
    #[test]
    fn test_multiple_unit_cell_replicates_as_cp2k_does() {
        let cell = "A 5.64 0 0\nB 0 5.64 0\nC 0 0 5.64\nMULTIPLE_UNIT_CELL 2 2 1";
        let unit = "SCALED\nNa 0 0 0\nCl 0.5 0 0";
        let f = parse_cp2k(&muc_input(cell, unit, "MULTIPLE_UNIT_CELL 2 2 1")).unwrap().0.frames.remove(0);
        assert_eq!(f.cell.as_ref().unwrap().lengths(), [11.28, 11.28, 5.64]);
        // Blocks i inner, j outer: (0,0) (1,0) (0,1) (1,1); Na, Cl in order within each; SCALED is
        // relative to the unit cell
        let want = [(0.0, 0.0), (2.82, 0.0), (5.64, 0.0), (8.46, 0.0),
                    (0.0, 5.64), (2.82, 5.64), (5.64, 5.64), (8.46, 5.64)];
        assert_eq!(f.n_atoms(), want.len());
        for (n, &(x, y)) in want.iter().enumerate() {
            let p = f.positions()[n];
            assert!((p.x - x).abs() < 1e-12 && (p.y - y).abs() < 1e-12 && p.z.abs() < 1e-12, "{n}: {p:?}");
            assert_eq!(f.atom(n).element, if n % 2 == 0 { "Na" } else { "Cl" });
        }
        // The &CELL one alone: the cell is enlarged, the coordinates (the full supercell) taken as
        // written; atom for atom the same as above
        let full: String = want.iter().enumerate()
            .map(|(n, (x, y))| format!("{} {x} {y} 0\n", if n % 2 == 0 { "Na" } else { "Cl" })).collect();
        let g = parse_cp2k(&muc_input(cell, &full, "")).unwrap().0.frames.remove(0);
        assert_eq!(g.cell.as_ref().unwrap().matrix, f.cell.as_ref().unwrap().matrix);
        assert!(g.positions().iter().zip(f.positions()).all(|(p, q)| (p - q).norm() < 1e-12));
    }

    #[test]
    fn test_multiple_unit_cell_must_agree_and_be_positive() {
        let cell = "ABC 5.64 5.64 5.64";
        let err = parse_cp2k(&muc_input(cell, "Na 0 0 0", "MULTIPLE_UNIT_CELL 2 1 1")).unwrap_err();
        assert!(err.to_string().contains("have to agree"), "{err:#}");
        let err = parse_cp2k(&muc_input(&format!("{cell}\nMULTIPLE_UNIT_CELL 2 0 1"), "Na 0 0 0", "")).unwrap_err();
        assert!(format!("{err:#}").contains("greater than zero"), "{err:#}");
    }
}
