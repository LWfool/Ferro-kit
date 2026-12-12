use std::path::Path;
use crate::Notice;
use std::collections::{BTreeSet, HashMap};
use ferro_core::{matrix3_row_major, Atom, Cell, Frame};
#[cfg(test)]
use ferro_core::Trajectory;
use ferro_core::units::ASE_FS;
use nalgebra::{Matrix3, Vector3};
use anyhow::{bail, ensure, Context, Result};
use super::util::{drop_truncated, species_element, FrameSink};

/// One parsed atom line: the atom, and its force and velocity when the file has them.
type AtomLine = (Atom, Option<Vector3<f64>>, Option<Vector3<f64>>);

/// Reads extended XYZ, returning what the reader noticed alongside the frames: an
/// incomplete last frame is dropped and named, as the LAMMPS dump reader does.
#[cfg(test)]
pub fn read_extxyz(path: &Path) -> Result<(Trajectory, Vec<Notice>)> {
    let mut traj = Trajectory::new();
    let warnings = read_extxyz_into(path, &mut traj)?;
    Ok((traj, warnings))
}

/// Reads extended XYZ into `traj` one frame at a time, returning what the reader noticed.
pub(crate) fn read_extxyz_into(path: &Path, traj: &mut impl FrameSink) -> Result<Vec<Notice>> {
    let path_ = path.display();
    parse_frames(super::util::text_lines(path)?, traj).with_context(|| format!("parsing {path_}"))
}

/// Whether a `.xyz` file is really extended XYZ: its first comment line (line 2)
/// declares `Lattice=` or `Properties=` (keys are case-insensitive, as in the reader).
///
/// ASE, GPUMD (`train.xyz`), CP2K's EXTXYZ output and ferro's own `dataset --type
/// nep|extxyz` all write extended XYZ under the `.xyz` extension. A `.xyz` is read as plain
/// XYZ all the same (user decision 2026-12-09), which drops the cell, energy, forces, stress
/// and velocities; `ferro_io::read` uses this to say so.
pub fn is_extxyz(path: &Path) -> Result<bool> {
    // 只读前两行，不为判格式把整条轨迹读进来
    let Some(comment) = super::util::text_lines(path)?.nth(1).transpose()? else {
        return Ok(false);
    };
    // The reader's own tokenizer, so `Lattice = "..."` counts too. A bare word parses
    // as a flag ("T"), so "lattice energy study" is no key, and a Lattice must be the
    // nine numbers of a cell, so "lattice = 4.05 Angstrom" is no cell either: it used
    // to send a plain file to this reader, which then refused it (review 2026-10-30 CR-4)
    Ok(match parse_comment(&comment) {
        Ok(m) => m.get("lattice").is_some_and(|v| parse_lattice(v).is_ok())
            || m.get("properties").is_some_and(|v| v.contains(':')),
        // A comment that does not parse (an apostrophe in free text) is plain, unless
        // it names the keys outright
        Err(_) => comment.split_whitespace().any(|tok| {
            let tok = tok.to_lowercase();
            tok.starts_with("lattice=") || tok.starts_with("properties=")
        }),
    })
}

#[cfg(test)]
fn parse_extxyz(content: &str) -> Result<Trajectory> {
    let mut traj = Trajectory::new();
    parse_frames(content.lines().map(|l| Ok(l.to_string())), &mut traj)?;
    Ok(traj)
}

/// Parses extended XYZ from its lines, one frame at a time (review C-1: the whole
/// file is never held as text).
///
/// A read error is returned where the line is taken, as in the other streaming readers
/// (review 2026-12-09 E2-7): it never reaches the parse as a shortened file, where a
/// "missing atom line" would name the wrong problem.
fn parse_frames(lines: impl Iterator<Item = Result<String>>, traj: &mut impl FrameSink) -> Result<Vec<Notice>> {
    // Line numbers from 1, so a parse error names the file's line
    let mut lines = lines.enumerate().map(|(i, l)| l.map(|l| (i + 1, l))).peekable();
    let mut warnings = Vec::new();
    // Columns and comment-line keys some frame had and this reader does not read, for one note
    let mut unread_cols: BTreeSet<String> = BTreeSet::new();
    let mut unread_keys: BTreeSet<String> = BTreeSet::new();
    // A file ending inside its last frame is an MD run cut off: `drop_truncated` drops that frame,
    // keeping the others (as the dump reader does). An incomplete middle frame never gets there: the
    // next frame's count line is read as an atom line and fails its column count

    loop {
        // Skip blank lines between frames
        while matches!(lines.peek(), Some(Ok((_, l))) if l.trim().is_empty()) {
            lines.next();
        }
        let Some((count_no, count_line)) = lines.next().transpose()? else { break };
        // Not empty: the loop above skipped blank lines
        let count_line = count_line.trim();

        let frame_no = traj.n_frames();
        let n: usize = count_line.parse()
            .with_context(|| format!("frame {frame_no}, line {count_no}: expected atom count, got {count_line:?}"))?;

        let Some((comment_no, comment)) = lines.next().transpose()? else {
            drop_truncated(&mut warnings, frame_no, count_no, "no comment line")?;
            break;
        };
        // Nothing after the comment line: the frame is cut off whatever that line says, and
        // a line cut inside a quote (`Lattice="10.0 0.0`) used to fail the whole file
        // (review 2026-12-10 F2-G7)
        if n > 0 && lines.peek().is_none() {
            drop_truncated(&mut warnings, frame_no, count_no, &format!("0 of {n} atoms"))?;
            break;
        }
        let kv = parse_comment(&comment)
            .with_context(|| format!("frame {frame_no}, line {comment_no}: bad comment line"))?;

        // Cell and pbc
        let (cell, pbc) = match kv.get("lattice") {
            Some(lat) => {
                let c = parse_lattice(lat).with_context(|| format!("frame {frame_no}, line {comment_no}: invalid Lattice"))?;
                let pbc = match kv.get("pbc") {
                    Some(s) => parse_pbc(s).with_context(|| format!("frame {frame_no}, line {comment_no}"))?,
                    None => [true; 3],
                };
                (Some(c), pbc)
            }
            None => (None, [false; 3]),
        };

        // Scalar properties in comment
        // 写了这个键却解析不出，是坏文件，不是「没有能量」
        let scalar = |key: &str| -> Result<Option<f64>> {
            kv.get(key)
                .map(|v| v.parse::<f64>().with_context(|| {
                    format!("frame {frame_no}, line {comment_no}: invalid {key} {v:?}")
                }))
                .transpose()
        };
        let energy = scalar("energy")?;
        // 非标准键，但 MD 产出的 extxyz 常带着它。读侧收下是纯收益（别人的文件里
        // 有就别丢）；写侧不写 —— 见 writers/extxyz.rs
        let temperature = scalar("temperature")?;
        let stress = read_stress(&kv, cell.as_ref())
            .with_context(|| format!("frame {frame_no}, line {comment_no}"))?;

        // Properties column spec
        let props = kv.get("properties").map(|s| parse_properties(s))
            .transpose()
            .with_context(|| format!("frame {frame_no}, line {comment_no}: bad Properties"))?
            .unwrap_or_else(|| vec![
                ("species".to_string(), 1),
                ("pos".to_string(), 3),
            ]);
        let ncols: usize = props.iter().map(|(_, c)| c).sum();

        // Build column → field map
        let mut col_idx: HashMap<&str, usize> = HashMap::new();
        let mut offset = 0;
        for (name, count) in &props {
            col_idx.insert(name.as_str(), offset);
            offset += count;
        }

        // Every column found is read, so what `find` never returned is what this frame drops
        let mut read_cols: Vec<&str> = Vec::new();
        let mut find = |name: &'static str| {
            let k = col_idx.get(name).copied();
            if k.is_some() { read_cols.push(name); }
            k
        };
        // Without these an atom used to land at the origin, or be named X, silently
        let Some(pos_col) = find("pos") else {
            bail!("frame {frame_no}, line {comment_no}: Properties has no pos column (pos:R:3)");
        };
        let species = find("species");
        // ASE's atomic-number column, read only without species (names are lowercased)
        let z = if species.is_none() { find("z") } else { None };
        if species.is_none() && z.is_none() {
            bail!("frame {frame_no}, line {comment_no}: Properties has neither a species nor a Z column");
        }
        // ASE writes the calculator's `charges` as a `charge` column and `initial_charges` under its own
        // name (ase/io/extxyz.py PROPERTY_NAME_MAP); with several, take the one most like this frame's
        // charges
        let charge = ["charges", "charge", "initial_charges"].into_iter()
            .find_map(|name| find(name).map(|c| (name, c)));
        let masses = find("masses");
        let magmoms = find("magmoms");
        let label = find("label");
        let forces = find("forces").or_else(|| find("force"));
        // Velocities (review A-2): velocities (ferro's old spelling), vel (GPUMD) and velo (QUIP)
        let velocities = find("velocities").or_else(|| find("vel")).or_else(|| find("velo"));
        let momenta = if velocities.is_none() { find("momenta") } else { None };
        unread_cols.extend(props.iter().map(|(name, _)| name).filter(|name| !read_cols.contains(&name.as_str())).cloned());
        let columns = Columns {
            count: ncols, species, z, pos: pos_col, charge, masses, magmoms, label, forces, velocities, momenta,
        };

        let mut frame = match cell {
            Some(c) => Frame::with_cell(c, pbc),
            None => Frame::new(),
        };
        frame.energy = energy;
        frame.stress = stress;
        frame.temperature = temperature;

        let mut all_forces: Vec<Vector3<f64>> = Vec::new();
        let mut all_vels: Vec<Vector3<f64>> = Vec::new();

        let mut complete = true;
        for i in 0..n {
            let Some((line_no, line)) = lines.next().transpose()? else {
                drop_truncated(&mut warnings, frame_no, count_no, &format!("{i} of {n} atoms"))?;
                complete = false;
                break;
            };
            // A read error after this line is the problem to report: judged as the file's end, a
            // short line here would be a cut frame dropped with a note, or a "too few fields"
            if matches!(lines.peek(), Some(Err(_))) {
                lines.next().transpose()?;
            }
            let last = lines.peek().is_none();
            match parse_atom_line(&line, &columns, frame_no, line_no) {
                Ok((atom, force, vel)) => {
                    frame.add_atom(atom);
                    all_forces.extend(force);
                    all_vels.extend(vel);
                }
                Err(LineError::Short(_)) if last => {
                    drop_truncated(&mut warnings, frame_no, count_no, &format!("{i} of {n} atoms"))?;
                    complete = false;
                    break;
                }
                Err(LineError::Short(e) | LineError::Invalid(e)) => return Err(e),
            }
        }

        if !complete { break; }
        if all_forces.len() == n { frame.set_forces(Some(all_forces))?; }
        if all_vels.len() == n { frame.set_velocities(Some(all_vels))?; }

        // The first frame's config_type (else comment) is the title; every other frame's is dropped
        let title_key = (traj.n_frames() == 0)
            .then(|| ["config_type", "comment"].into_iter().find(|k| kv.contains_key(*k)))
            .flatten();
        if let Some(key) = title_key {
            traj.metadata_mut().title = Some(kv[key].clone());
        }
        unread_keys.extend(kv.into_keys().filter(|k| !READ_KEYS.contains(&k.as_str()) && Some(k.as_str()) != title_key));
        traj.push(frame)?;
    }

    // One note for the file, not one per frame: an ASE / MACE file (REF_energy, REF_forces,
    // weight) used to come out as species and positions with nothing said (review 2026-12-10 F9-2)
    let mut unread = Vec::new();
    if !unread_cols.is_empty() {
        unread.push(format!("Properties columns {}", unread_cols.into_iter().collect::<Vec<_>>().join(", ")));
    }
    if !unread_keys.is_empty() {
        unread.push(format!("comment-line keys {}", unread_keys.into_iter().collect::<Vec<_>>().join(", ")));
    }
    if !unread.is_empty() {
        warnings.push(Notice::note(None, format!("not read, and lost if written back: {}", unread.join("; "))));
    }

    Ok(warnings)
}

/// The comment-line keys every frame reads (config_type / comment are read as the title, first frame only).
const READ_KEYS: [&str; 7] = ["lattice", "pbc", "energy", "temperature", "stress", "virial", "properties"];

/// Where each property an atom line can carry starts among its fields, from the frame's
/// Properties: looked up once per frame rather than once per atom line.
struct Columns {
    /// Fields an atom line has at least
    count: usize,
    species: Option<usize>,
    /// ASE's atomic-number column; used only without species (one of the two is checked to exist)
    z: Option<usize>,
    pos: usize,
    /// The charge column's name, for the error message, and where it starts
    charge: Option<(&'static str, usize)>,
    masses: Option<usize>,
    magmoms: Option<usize>,
    label: Option<usize>,
    forces: Option<usize>,
    velocities: Option<usize>,
    momenta: Option<usize>,
}

/// Why an atom line did not read; the caller treats the two differently.
enum LineError {
    /// A short line or a last field that does not parse: on the file's last line a run cut off
    /// (as the dump reader judges it), anywhere else a bad file
    Short(anyhow::Error),
    /// A whole line that says something wrong; never a cut
    Invalid(anyhow::Error),
}

/// Parses one atom line by the frame's [`Columns`].
fn parse_atom_line(line: &str, c: &Columns, frame_no: usize, line_no: usize)
    -> std::result::Result<AtomLine, LineError>
{
    let invalid = |e: &dyn std::fmt::Display| LineError::Invalid(anyhow::anyhow!("frame {frame_no}, line {line_no}: {e}"));
    let cols: Vec<&str> = line.split_whitespace().collect();
    if cols.len() < c.count {
        return Err(LineError::Short(anyhow::anyhow!(
            "frame {frame_no}, line {line_no}: expected {} columns, got {}", c.count, cols.len())));
    }
    // Every parse failure is an error: a 0 would pose as "measured 0", a None as "no such column".
    // Only the line's last field can be cut: a bad one before it is never a cut (review
    // 2026-12-10 F2-G7)
    let failed = |k: usize, e: anyhow::Error| if k + 1 == cols.len() { LineError::Short(e) } else { LineError::Invalid(e) };
    let num = |name: &str, k: usize| -> std::result::Result<f64, LineError> {
        cols[k].parse().with_context(|| {
            format!("frame {frame_no}, line {line_no}: invalid {name} value {:?}", cols[k])
        }).map_err(|e| failed(k, e))
    };
    let vec3 = |name: &str, k: usize| -> std::result::Result<Vector3<f64>, LineError> {
        Ok(Vector3::new(num(name, k)?, num(name, k + 1)?, num(name, k + 2)?))
    };

    // species, or else ASE's atomic-number column Z (checked with the header that one exists)
    let element = match c.species {
        // An atomic number here becomes its symbol, as the xyz reader takes it (scan B-5)
        Some(k) => species_element(cols[k]).map_err(|e| invalid(&e))?,
        None => {
            let k = c.z.expect("species or Z checked with the header");
            // Wide, as the species column reads its numbers: a 300 is no element, not a cut
            // field (review 2026-12-10 F2-G7)
            let z: i64 = cols[k].parse().with_context(|| format!(
                "frame {frame_no}, line {line_no}: invalid Z value {:?}", cols[k])).map_err(|e| failed(k, e))?;
            match u8::try_from(z).ok().and_then(ferro_core::data::elements::by_number) {
                Some(e) => e.symbol.to_string(),
                None => return Err(invalid(&format!("no element has atomic number {z}"))),
            }
        }
    };

    let pos = vec3("pos", c.pos)?;

    let mut atom = Atom::new(element, pos);
    if let Some((name, k)) = c.charge {
        atom.charge = Some(num(name, k)?);
    }
    if let Some(k) = c.masses {
        atom.mass = Some(num("masses", k)?);
    }
    if let Some(k) = c.magmoms {
        atom.magmom = Some(num("magmoms", k)?);
    }
    // The site label has a column of its own and species stays a plain element — unlike a
    // LAMMPS dump there is nothing to split at an underscore, so nothing is guessed here
    if let Some(k) = c.label {
        atom.label = Some(cols[k].to_string());
    }

    let force = c.forces.map(|k| vec3("forces", k)).transpose()?;
    // velocities / vel / velo are all Å/fs. ASE knows only momenta = m·v in its own time unit:
    // divide by the mass (masses column first, as ASE's get_velocities) and convert to Å/fs.
    // Momenta used to be stored as velocities, off by m/ASE_FS
    let vel = if let Some(k) = c.velocities {
        Some(vec3("velocities", k)?)
    } else if let Some(k) = c.momenta {
        // An element with no mass is a wrong line, not a cut (review A-3: it used to be 1 amu)
        let mass = atom.effective_mass().map_err(|e| invalid(&e))?;
        Some(vec3("momenta", k)? / mass * ASE_FS)
    } else {
        None
    };
    Ok((atom, force, vel))
}

// ─── Comment line parser ──────────────────────────────────────────────────────

/// 注释行切成键值对，切词规则同 ASE `key_val_str_to_dict`：引号 / 括号（`"` `'`
/// `[]` `{}`）外的空白分词，`=` 分开键与值（两侧可有空格，多出的 `=` 留在值里），
/// `\` 转义下一个字符，不带 `=` 的裸词记作 `"T"`。键名转小写。
///
/// 与 ASE 有意不同的两处：未闭合的引号 / 括号报错（ASE 把行尾全吞进值里，
/// `Lattice="…` 会吞掉 `Properties`）；`a="" b=1` 读作两个键（ASE 把 `b=1` 并进 `a`）
fn parse_comment(line: &str) -> Result<HashMap<String, String>> {
    // 每个词是 [键, 值, …] 的片段列表；`touched` 记最后一个片段是否已开始
    // （空引号 `""` 也算开始，否则其后的空白不分词）
    let mut pairs: Vec<Vec<String>> = vec![vec![String::new()]];
    let mut touched = false;
    let mut close: Option<char> = None;
    let mut escaped = false;
    for ch in line.trim().chars() {
        let frag = pairs.last_mut().unwrap().last_mut().unwrap();
        if escaped {
            frag.push(ch);
            escaped = false;
        } else if ch == '\\' {
            escaped = true;
            touched = true;
        } else if let Some(c) = close {
            if ch == c { close = None } else { frag.push(ch) }
        } else if let Some(c) = match ch { '"' => Some('"'), '\'' => Some('\''), '[' => Some(']'), '{' => Some('}'), _ => None } {
            close = Some(c);
            touched = true;
        } else if ch.is_whitespace() {
            if touched {
                pairs.push(vec![String::new()]);
                touched = false;
            }
        } else if ch == '=' {
            // `a = 1`：空白已开了新词，`=` 把它退回去，接到上一个词的值上
            if !touched && pairs.len() > 1 && pairs.last().unwrap().len() == 1 {
                pairs.pop();
            }
            pairs.last_mut().unwrap().push(String::new());
            touched = false;
        } else {
            frag.push(ch);
            touched = true;
        }
    }
    if let Some(c) = close {
        anyhow::bail!("unclosed quote or bracket (missing {c:?})");
    }

    let mut map = HashMap::new();
    for mut pair in pairs {
        let key = pair.remove(0).to_lowercase();
        if key.is_empty() { continue; }
        let val = if pair.is_empty() { "T".to_string() } else { pair.join("=") };
        map.insert(key, val);
    }
    Ok(map)
}

fn parse_lattice(s: &str) -> Result<Cell> {
    let v: Vec<f64> = s.split_whitespace()
        .map(|x| x.parse::<f64>().context("float"))
        .collect::<Result<_>>()?;
    anyhow::ensure!(v.len() == 9, "Lattice must have 9 values");
    Ok(Cell::from_matrix(Matrix3::from_row_slice(&v)))
}

/// Three of T / F (also True / False / 1 / 0, any case). Anything else is an error: an
/// unrecognised word used to read as F, and a short list was padded with F (review 2026-10-30 A1-L5)
fn parse_pbc(s: &str) -> Result<[bool; 3]> {
    let toks: Vec<&str> = s.split_whitespace().collect();
    ensure!(toks.len() == 3, "pbc={s:?}: need three values (T or F), got {}", toks.len());
    let mut pbc = [false; 3];
    for (p, tok) in pbc.iter_mut().zip(&toks) {
        *p = match tok.to_uppercase().as_str() {
            "T" | "TRUE" | "1" => true,
            "F" | "FALSE" | "0" => false,
            _ => bail!("pbc={s:?}: {tok:?} is not T or F"),
        };
    }
    Ok(pbc)
}

/// Relative tolerance for the symmetry check and the stress/virial cross-check.
/// Both compare numbers that were rounded on their way into text.
const TENSOR_TOL: f64 = 1e-6;

/// Reads `stress=` / `virial=` into the convention [`ferro_core::Frame::stress`]
/// uses (eV/Å³, positive = compression).
///
/// extxyz carries the tensor under two keys that mean different things:
///
/// | key | file holds | conversion |
/// |---|---|---|
/// | `stress` | eV/Å³, positive = tension | negate |
/// | `virial` | eV, positive = compression | divide by the cell volume |
///
/// Three independent sources agree on this: the extxyz specification states
/// that `virial -> stress` is a multiplication by `-1/cell_vol`; the GPUMD
/// manual documents `virial` as positive-for-compressed and `stress` as
/// positive-for-stretched; dpdata 1.0.2 writes `virials = -volume * stress`
/// against ASE's stress (`dpdata/plugins/ase.py`).
///
/// A file carrying both keys is cross-checked rather than resolved by
/// precedence — the two disagreeing is a defect in the file, and picking a
/// winner would hide it.
fn read_stress(
    kv: &HashMap<String, String>,
    cell: Option<&Cell>,
) -> Result<Option<Matrix3<f64>>> {
    let stress = kv.get("stress").map(|v| parse_tensor9("stress", v)).transpose()?;
    let virial = kv.get("virial").map(|v| parse_tensor9("virial", v)).transpose()?;

    // virial 是 eV,要除体积才是应力;没有 Lattice 就没有体积可除
    let from_virial = match virial {
        None => None,
        Some(v) => {
            let cell = cell.context(
                "virial= without a Lattice — no cell volume to divide by")?;
            Some(cell.stress_from_virial(&v).context("virial=")?)
        }
    };
    let from_stress = stress.map(|s| -s);

    match (from_stress, from_virial) {
        (Some(s), Some(v)) => {
            if !close(&s, &v) {
                let vol = cell.expect("virial= was read, which needs the Lattice").volume();
                // 行优先渲染 —— nalgebra 的 as_slice() 是列优先,连报错都会打出转置
                bail!(
                    "stress= and virial= disagree: virial/V gives {:?} but -stress gives {:?} \
                     (eV/Å³, row-major, cell volume {vol}). One of the two keys was written \
                     under a different convention; fix the file rather than letting this \
                     reader pick a winner",
                    matrix3_row_major(&v), matrix3_row_major(&s)
                );
            }
            Ok(Some(s))
        }
        (Some(s), None) => Ok(Some(s)),
        (None, Some(v)) => Ok(Some(v)),
        (None, None) => Ok(None),
    }
}

/// Parses the nine numbers of a `stress=` / `virial=` value.
///
/// The extxyz specification requires this tensor to be symmetric ("fail if not
/// symmetric"), and that requirement is what makes the row-major/column-major
/// question moot: ASE documents these nine numbers as Fortran-ordered while the
/// GPUMD manual spells them out row-major (`vxx vxy vxz vyx ...`), and both
/// readings agree on every symmetric tensor. So this parser checks symmetry
/// instead of betting on one of the two descriptions.
///
/// A six-number Voigt value is rejected on purpose: the component order is not
/// universal (the spec and ASE use `xx yy zz yz xz xy`, while VASP's `in kB`
/// line and GPUMD's own `stress_*.out` use `xx yy zz xy yz zx`), and nothing in
/// the file says which one produced it. Guessing would silently transpose the
/// off-diagonal components.
fn parse_tensor9(key: &str, s: &str) -> Result<Matrix3<f64>> {
    let v: Vec<f64> = s
        .split_whitespace()
        .map(|x| x.parse::<f64>().with_context(|| format!("{key}=: {x:?} is not a number")))
        .collect::<Result<_>>()?;

    if v.len() == 6 {
        bail!(
            "{key}= holds 6 numbers (Voigt). Ferro does not read this form: the component \
             order is not universal — the extxyz spec and ASE use `xx yy zz yz xz xy`, \
             VASP's `in kB` line and GPUMD's `stress_*.out` use `xx yy zz xy yz zx` — and \
             the file does not say which one wrote it. Re-emit the tensor as 9 numbers"
        );
    }
    anyhow::ensure!(v.len() == 9, "{key}= holds {} numbers, expected 9", v.len());

    let m = Matrix3::new(v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8]);
    let scale = v.iter().fold(0.0f64, |a, b| a.max(b.abs())).max(1.0);
    for (i, j) in [(0, 1), (0, 2), (1, 2)] {
        if (m[(i, j)] - m[(j, i)]).abs() > TENSOR_TOL * scale {
            bail!(
                "{key}= is not symmetric ({},{}) = {} but ({},{}) = {}. The extxyz \
                 specification requires a symmetric tensor; an asymmetric one means the \
                 nine numbers are not what this reader takes them for",
                i, j, m[(i, j)], j, i, m[(j, i)]
            );
        }
    }
    Ok(m)
}

/// Component-wise comparison with [`TENSOR_TOL`], scaled by the larger operand.
fn close(a: &Matrix3<f64>, b: &Matrix3<f64>) -> bool {
    a.iter().zip(b.iter()).all(|(x, y)| {
        (x - y).abs() <= TENSOR_TOL * x.abs().max(y.abs()).max(1.0)
    })
}

/// Columns the reader takes, and how many values each holds. Unknown columns are skipped
/// by their declared count.
const COLUMN_WIDTHS: [(&str, usize); 15] = [
    ("pos", 3), ("forces", 3), ("force", 3), ("velocities", 3), ("vel", 3), ("velo", 3), ("momenta", 3),
    ("species", 1), ("z", 1), ("charges", 1), ("charge", 1), ("initial_charges", 1), ("masses", 1),
    ("magmoms", 1), ("label", 1),
];

/// `name:type:count` triples as `(name, count)`; the type letter is not used. A count that
/// is not a positive integer, or a spec that does not split into triples, is an error:
/// taking it as 1 (as before) shifts every column after it onto the wrong field. So is a
/// known column with the wrong count: `forces:R:1` used to panic, `pos:R:2` read a force
/// component as z.
fn parse_properties(spec: &str) -> Result<Vec<(String, usize)>> {
    let parts: Vec<&str> = spec.split(':').collect();
    if !parts.len().is_multiple_of(3) {
        bail!("{spec:?} is not a list of name:type:count triples");
    }
    parts.as_chunks::<3>().0.iter().map(|[name, _, count]| {
        let name = name.to_lowercase();
        let count: usize = count.parse().ok().filter(|&c| c > 0)
            .with_context(|| format!("column {name}: count {count:?} is not a positive integer"))?;
        if let Some(&(_, width)) = COLUMN_WIDTHS.iter().find(|(n, _)| *n == name)
            && count != width {
            bail!("column {name}: count {count}, but {name} takes {width}");
        }
        Ok((name, count))
    }).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The whole-read form the tests below were written against; shadows the glob import.
    fn parse_frames(lines: impl Iterator<Item = Result<String>>) -> Result<(Trajectory, Vec<Notice>)> {
        let mut traj = Trajectory::new();
        let warnings = super::parse_frames(lines, &mut traj)?;
        Ok((traj, warnings))
    }

    const SINGLE: &str = r#"2
Lattice="2.87 0.0 0.0 0.0 2.87 0.0 0.0 0.0 2.87" Properties=species:S:1:pos:R:3 pbc="T T T" energy=-17.43
Fe 0.0    0.0    0.0
Fe 1.435  1.435  1.435
"#;

    const WITH_FORCES: &str = r#"2
Lattice="5.0 0.0 0.0 0.0 5.0 0.0 0.0 0.0 5.0" Properties=species:S:1:pos:R:3:forces:R:3 pbc="T T T"
Fe 0.0 0.0 0.0 0.1 0.0 0.0
Fe 2.5 2.5 2.5 -0.1 0.0 0.0
"#;

    // ── stress / virial fixtures ─────────────────────────────────────────────
    //
    // 下面两份文本是 ASE 3.29.0 亲手写出的,不是照约定手敲的 —— 符号约定的依据
    // 必须来自外部实物:ferro 写出→ferro 读回的回路里符号错两次会互相抵消,
    // 测试照样全绿。生成方式(~/.miniforge3/envs/deepmd,ase 3.29.0 + dpdata 1.0.2):
    //
    //   cell   = [[10,0,0],[1,11,0],[2,3,12]]        V = 1320 Å³
    //   σ_ase  = [[0.01,0.002,0.003],[0.002,0.02,0.004],[0.003,0.004,0.03]]
    //   at.calc = SinglePointCalculator(at, stress=σ_ase, ...); ase.io.write(...)
    //   virial = -V * σ_ase                          (dpdata 1.0.2 的换算式)
    //
    // 两份的期望值相同:σ_ferro = -σ_ase = virial/V,亦即 dpdata 读同一份 virial
    // 键再除体积得到的数。
    const ASE_STRESS: &str = r#"2
Lattice="10.0 0.0 0.0 1.0 11.0 0.0 2.0 3.0 12.0" Properties=species:S:1:pos:R:3:forces:R:3 energy=-1.5 stress="0.01 0.002 0.003 0.002 0.02 0.004 0.003 0.004 0.03" pbc="T T T"
H        0.00000000       0.00000000       0.00000000       0.10000000       0.20000000       0.30000000
H        1.00000000       1.00000000       1.00000000      -0.10000000      -0.20000000      -0.30000000
"#;

    const ASE_VIRIAL: &str = r#"2
Lattice="10.0 0.0 0.0 1.0 11.0 0.0 2.0 3.0 12.0" Properties=species:S:1:pos:R:3:forces:R:3 virial="-13.200000000000012 -2.6400000000000023 -3.9600000000000035 -2.6400000000000023 -26.400000000000023 -5.280000000000005 -3.9600000000000035 -5.280000000000005 -39.60000000000003" energy=-1.5 pbc="T T T"
H        0.00000000       0.00000000       0.00000000       0.10000000       0.20000000       0.30000000
H        1.00000000       1.00000000       1.00000000      -0.10000000      -0.20000000      -0.30000000
"#;

    /// σ_ferro（正 = 压缩）for both fixtures above.
    const EXPECT: [[f64; 3]; 3] = [
        [-0.01,  -0.002, -0.003],
        [-0.002, -0.02,  -0.004],
        [-0.003, -0.004, -0.03 ],
    ];

    fn assert_expect(f: &Frame) {
        let s = f.stress.expect("stress");
        for i in 0..3 {
            for j in 0..3 {
                assert!((s[(i, j)] - EXPECT[i][j]).abs() < 1e-9,
                    "({i},{j}): {} vs {}", s[(i, j)], EXPECT[i][j]);
            }
        }
    }

    fn err_of(name: &str, text: &str) -> String {
        format!("{:#}", read_extxyz(&tmp(name, text)).unwrap_err())
    }

    #[test]
    fn a_pbc_it_cannot_read_is_an_error() {
        let slab = SINGLE.replace(r#"pbc="T T T""#, r#"pbc="t True 0""#);
        let (t, _) = read_extxyz(&tmp("pbc_ok.extxyz", &slab)).unwrap();
        assert_eq!(t.frames[0].pbc, [true, true, false]);
        for (bad, want) in [(r#"pbc="T, T, T""#, "is not T or F"), (r#"pbc="T T""#, "need three values")] {
            let err = err_of("pbc_bad.extxyz", &SINGLE.replace(r#"pbc="T T T""#, bad));
            assert!(err.contains(want), "{bad}: {err}");
        }
    }

    use crate::testutil::write_tmp as tmp;

    /// The sniff split on whitespace on its own, so `Lattice = "..."` (spaces round
    /// `=`, which `parse_comment` and ASE accept) went to the plain reader and the cell
    /// and energy were dropped with exit code 0 (review R1-2).
    #[test]
    fn test_sniff_accepts_spaces_around_equals() {
        let spaced = "1\nLattice = \"5 0 0 0 5 0 0 0 5\" energy=-1.0\nO 0 0 0\n";
        assert!(is_extxyz(&tmp("sniff_spaced.xyz", spaced)).unwrap());
        let props = "1\nProperties = species:S:1:pos:R:3\nO 0 0 0\n";
        assert!(is_extxyz(&tmp("sniff_props.xyz", props)).unwrap());
        // A plain comment stays plain, including free text that is no key=value list
        assert!(!is_extxyz(&tmp("sniff_plain.xyz", "1\nwater, it's cold\nO 0 0 0\n")).unwrap());
        assert!(!is_extxyz(&tmp("sniff_word.xyz", "1\nlattice energy study\nO 0 0 0\n")).unwrap());
        // A lattice constant in prose is no cell (review 2026-10-30 CR-4)
        for (name, c) in [("sniff_const.xyz", "lattice = 4.05 Angstrom"), ("sniff_const2.xyz", "Lattice=4.05")] {
            let p = tmp(name, &format!("1\n{c}\nO 0 0 0\n"));
            assert!(!is_extxyz(&p).unwrap(), "{c}");
            assert_eq!(crate::read(&p, &Default::default()).unwrap().0.frames[0].n_atoms(), 1, "{c}");
        }
    }

    /// A frame without a `pos` column used to read every atom at the origin, and one
    /// without `species` named every atom X: both silently, with exit code 0.
    #[test]
    fn test_missing_pos_is_an_error_and_z_names_the_element() {
        const NO_POS: &str = "1
Properties=species:S:1:positions:R:3
O 1.0 2.0 3.0
";
        let err = read_extxyz(&tmp("no_pos.extxyz", NO_POS)).unwrap_err();
        assert!(format!("{err:#}").contains("pos"), "{err:#}");

        // ASE writes Z when the atoms carry no symbols column
        const Z_ONLY: &str = "2
Properties=Z:I:1:pos:R:3
8 0.0 0.0 0.0
14 1.0 0.0 0.0
";
        let traj = read_extxyz(&tmp("z_only.extxyz", Z_ONLY)).unwrap().0;
        let f = traj.first().unwrap();
        assert_eq!((f.atom(0).element, f.atom(1).element), ("O", "Si"));

        const NO_NAME: &str = "1
Properties=pos:R:3
0.0 0.0 0.0
";
        let err = read_extxyz(&tmp("no_name.extxyz", NO_NAME)).unwrap_err();
        assert!(format!("{err:#}").contains("species"), "{err:#}");
    }

    /// `Temperature=` is read back; the writer deliberately never emits it.
    #[test]
    fn test_temperature_is_read_but_never_written() {
        const T: &str = "1
Lattice=\"3.0 0.0 0.0 0.0 3.0 0.0 0.0 0.0 3.0\" Properties=species:S:1:pos:R:3 Temperature=866.567046 energy=-1.0 pbc=\"T T T\"
Si 0.0 0.0 0.0
";
        let traj = read_extxyz(&tmp("temp.extxyz", T)).unwrap().0;
        let t = traj.first().unwrap().temperature.expect("Temperature= should be read");
        assert!((t - 866.567046).abs() < 1e-9, "got {t}");

        // The writer does not carry it out
        let out = crate::testutil::tmp_path("temp_out.extxyz");
        crate::writers::extxyz::write_extxyz_with(&traj, &out, crate::StressKey::Stress, false).unwrap();
        let text = std::fs::read_to_string(&out).unwrap();
        assert!(
            !text.to_lowercase().contains("temperature="),
            "writer must not emit Temperature=, got:\n{text}"
        );
    }

    #[test]
    fn test_basic() {
        let traj = read_extxyz(&tmp("bcc.extxyz", SINGLE)).unwrap().0;
        assert_eq!(traj.n_frames(), 1);
        let f = traj.first().unwrap();
        assert_eq!(f.n_atoms(), 2);
        assert_eq!(f.atom(0).element, "Fe");
        assert!((f.energy.unwrap() - (-17.43)).abs() < 1e-10);
        let [a, ..] = f.cell.as_ref().unwrap().lengths();
        assert!((a - 2.87).abs() < 1e-6);
    }

    #[test]
    fn test_forces() {
        let traj = read_extxyz(&tmp("forces.extxyz", WITH_FORCES)).unwrap().0;
        let f = traj.first().unwrap();
        let forces = f.forces().unwrap();
        assert!((forces[0].x - 0.1).abs() < 1e-10);
        assert!((forces[1].x - (-0.1)).abs() < 1e-10);
    }
    #[test]
    fn test_stress_sign_from_ase() {
        // ASE 写的 stress= 是正 = 拉伸;Ferro 存正 = 压缩,故对角必须转负
        let traj = read_extxyz(&tmp("ase_stress.extxyz", ASE_STRESS)).unwrap().0;
        let f = traj.first().unwrap();
        assert_expect(f);
        assert!(f.stress.unwrap()[(0, 0)] < 0.0);
    }

    #[test]
    fn test_virial_matches_dpdata() {
        // virial= 是 eV 且正 = 压缩:除以体积、不变号,结果应与 stress fixture 相同
        let traj = read_extxyz(&tmp("ase_virial.extxyz", ASE_VIRIAL)).unwrap().0;
        assert_expect(traj.first().unwrap());
    }

    #[test]
    fn test_stress_and_virial_agree() {
        let both = ASE_STRESS.replace(
            "energy=-1.5",
            "energy=-1.5 virial=\"-13.2 -2.64 -3.96 -2.64 -26.4 -5.28 -3.96 -5.28 -39.6\"");
        let traj = read_extxyz(&tmp("both_ok.extxyz", &both)).unwrap().0;
        assert_expect(traj.first().unwrap());
    }

    #[test]
    fn test_stress_and_virial_conflict() {
        // virial 少一个负号 —— 正是「两处约定不一致」的真实故障形态
        let bad = ASE_STRESS.replace(
            "energy=-1.5",
            "energy=-1.5 virial=\"13.2 2.64 3.96 2.64 26.4 5.28 3.96 5.28 39.6\"");
        let e = err_of("both_bad.extxyz", &bad);
        assert!(e.contains("disagree"), "{e}");
    }

    #[test]
    fn test_virial_without_lattice() {
        let no_cell = "1\nvirial=\"1 0 0 0 1 0 0 0 1\"\nH 0.0 0.0 0.0\n";
        let e = err_of("no_lattice.extxyz", no_cell);
        assert!(e.contains("no cell volume"), "{e}");
    }

    #[test]
    fn test_asymmetric_tensor_rejected() {
        // 非对称张量:规格要求对称,而这也是行/列优先唯一能显形的地方
        let asym = ASE_STRESS.replace(
            "stress=\"0.01 0.002 0.003 0.002 0.02 0.004 0.003 0.004 0.03\"",
            "stress=\"0.01 0.002 0.003 0.009 0.02 0.004 0.003 0.004 0.03\"");
        let e = err_of("asym.extxyz", &asym);
        assert!(e.contains("not symmetric"), "{e}");
    }

    #[test]
    fn test_voigt6_rejected() {
        let v6 = ASE_STRESS.replace(
            "stress=\"0.01 0.002 0.003 0.002 0.02 0.004 0.003 0.004 0.03\"",
            "stress=\"0.01 0.02 0.03 0.004 0.003 0.002\"");
        let e = err_of("voigt6.extxyz", &v6);
        assert!(e.contains("6 numbers"), "{e}");
    }

    #[test]
    fn test_nep_singular_force_column() {
        // GPUMD 的 train.xyz 用 force:R:3,ASE 用 forces:R:3,两种拼法都要收 ——
        // 只认复数时,读 NEP 数据集会一声不吭地把受力全丢了
        let nep = ASE_STRESS.replace("forces:R:3", "force:R:3");
        let traj = read_extxyz(&tmp("nep_force.extxyz", &nep)).unwrap().0;
        let f = traj.first().unwrap();
        let forces = f.forces().expect("force column not read");
        assert!((forces[0].x - 0.1).abs() < 1e-12);
        assert!((forces[1].z + 0.3).abs() < 1e-12);
    }

    // 审查 A5：不带 `=` 的裸键（ASE 读作 True）以前与后一个键名粘连，Lattice 被静默丢弃
    #[test]
    fn test_bare_flag_does_not_swallow_next_key() {
        let text = "1\nenergy=-1.5 is_relaxed Lattice=\"5 0 0 0 5 0 0 0 5\" \
                    Properties=species:S:1:pos:R:3\nO 0 0 0\n";
        let traj = parse_extxyz(text).unwrap();
        let f = traj.first().unwrap();
        let [a, ..] = f.cell.as_ref().expect("裸键之后的 Lattice 应被读到").lengths();
        assert!((a - 5.0).abs() < 1e-12, "a = {a}");
        assert_eq!(f.energy, Some(-1.5));
    }

    // 期望值取自 ASE 3.29 `key_val_str_to_dict` 在类型转换前的原始字符串
    #[test]
    fn test_parse_comment_matches_ase() {
        let cases: [(&str, &[(&str, &str)]); 9] = [
            ("a = 1 b=2", &[("a", "1"), ("b", "2")]),
            ("a =1 b= 2", &[("a", "1"), ("b", "2")]),
            ("x=\"p q\" is_relaxed c=3", &[("x", "p q"), ("is_relaxed", "T"), ("c", "3")]),
            (r#"name="say \"hi\"" n=1"#, &[("name", "say \"hi\""), ("n", "1")]),
            ("arr=[1, 2, 3] obj={4 5}", &[("arr", "1, 2, 3"), ("obj", "4 5")]),
            ("s='single quoted' t=u=v", &[("s", "single quoted"), ("t", "u=v")]),
            ("Energy=-1.5 PBC=\"T T F\"", &[("energy", "-1.5"), ("pbc", "T T F")]),
            ("mid=ab\"c d\"e", &[("mid", "abc de")]),
            // 与 ASE 有意不同：ASE 得 {a: "b=1"}
            ("a=\"\" b=1", &[("a", ""), ("b", "1")]),
        ];
        for (line, want) in cases {
            let got = parse_comment(line).unwrap();
            let want: HashMap<String, String> =
                want.iter().map(|(k, v)| (k.to_string(), v.to_string())).collect();
            assert_eq!(got, want, "注释行 {line:?}");
        }
        for bad in ["a=\"open", "a=[1 2", "a={x", "a='x"] {
            assert!(parse_comment(bad).is_err(), "{bad:?} 应报未闭合");
        }
    }

    // 审查 A4：未闭合引号以前切片越界 panic；ASE 则把行尾全吞进值里
    #[test]
    fn test_unclosed_quote_is_an_error_naming_frame_and_line() {
        let good = "1\nLattice=\"5 0 0 0 5 0 0 0 5\" Properties=species:S:1:pos:R:3\nO 0 0 0\n";
        let bad = "1\nLattice=\"5 0 0 0 5 0 0 0 5 Properties=species:S:1:pos:R:3\nO 0 0 0\n";
        let msg = format!("{:#}", parse_extxyz(&format!("{good}{bad}")).unwrap_err());
        assert!(msg.contains("frame 1") && msg.contains("line 5") && msg.contains("unclosed"),
            "应点名帧号、行号与未闭合，实得：{msg}");
    }

    // 审查 A-2：GPUMD 写 vel、QUIP 写 velo，单位都是 Å/fs，以前整列静默丢
    #[test]
    fn test_vel_and_velo_columns_are_velocities() {
        for name in ["vel", "velo", "velocities"] {
            let text = format!("1\nProperties=species:S:1:pos:R:3:{name}:R:3\nO 0 0 0 0.1 -0.2 0.3\n");
            let f = &parse_extxyz(&text).unwrap().frames[0];
            let v = f.velocities().unwrap_or_else(|| panic!("{name} 列应读成速度"))[0];
            assert_eq!((v.x, v.y, v.z), (0.1, -0.2, 0.3), "{name}");
        }
    }

    // ASE 的 momenta 是 m·v，时间单位是 ASE 自己的 Å·√(amu/eV)，以前直接当 Å/fs 的速度存。
    // 锚点由 ASE 3.29 写出：set_velocities(v_fs / units.fs)，v_fs 即下面的期望值
    #[test]
    fn test_ase_momenta_become_velocities_in_ang_per_fs() {
        let ase = "2\nLattice=\"10.0 0.0 0.0 0.0 10.0 0.0 0.0 0.0 10.0\" \
                   Properties=species:S:1:pos:R:3:momenta:R:3 pbc=\"T T T\"\n\
                   O 0.00000000 0.00000000 0.00000000 1.62877910 -3.25755820 4.88633731\n\
                   H 0.96000000 0.00000000 0.00000000 1.02619497 2.05238994 -3.07858491\n";
        let v = parse_extxyz(ase).unwrap().frames.remove(0).velocities().unwrap().to_vec();
        let want = [[0.01, -0.02, 0.03], [0.1, 0.2, -0.3]];
        for (got, want) in v.iter().zip(want) {
            for k in 0..3 {
                assert!((got[k] - want[k]).abs() < 1e-8, "实得 {got:?}，应为 {want:?}");
            }
        }
    }

    // 有 masses 列时 momenta 按它换算（ASE 的 get_velocities 也用 arrays['masses']）
    #[test]
    fn test_momenta_use_the_masses_column() {
        let text = "1\nProperties=species:S:1:pos:R:3:masses:R:1:momenta:R:3\n\
                    O 0 0 0 2.0 0.098226947884640630 0 0\n";
        let v = parse_extxyz(text).unwrap().frames.remove(0).velocities().unwrap().to_vec()[0];
        // p / m = 0.0491 Å/ase_t，乘 units.fs 得 Å/fs
        let want = 0.098_226_947_884_640_63 / 2.0 * 0.098_226_947_884_640_63;
        assert!((v.x - want).abs() < 1e-15, "实得 {}，应为 {want}", v.x);
    }

    // Review A-3: momenta of an element with no mass used to be divided by 1 amu
    #[test]
    fn test_momenta_of_an_element_with_no_mass_are_an_error() {
        let text = "1\nProperties=species:S:1:pos:R:3:momenta:R:3\nXx 0 0 0 1 0 0\n";
        let e = format!("{:#}", parse_extxyz(text).unwrap_err());
        assert!(e.contains("line 3") && e.contains("no mass for element 'Xx'"), "{e}");
        // A masses column gives it one; without momenta no mass is needed
        let given = "1\nProperties=species:S:1:pos:R:3:masses:R:1:momenta:R:3\nXx 0 0 0 2.0 1 0 0\n";
        assert!(parse_extxyz(given).is_ok());
        assert!(parse_extxyz("1\nProperties=species:S:1:pos:R:3\nXx 0 0 0\n").is_ok());
    }

    #[test]
    fn test_bad_numeric_field_is_an_error_naming_frame_and_line() {
        // 以前：力/速度补 0，电荷/质量/磁矩与能量/温度静默变 None
        let props = "Properties=species:S:1:pos:R:3:forces:R:3:velocities:R:3:\
                     charges:R:1:masses:R:1:magmoms:R:1";
        let good = format!(
            "1\nenergy=-1.0 temperature=300 {props}\nO 0 0 0 0.1 0.2 0.3 1 2 3 -0.8 16.0 0.5\n"
        );
        let traj = parse_extxyz(&format!("{good}{good}")).unwrap();
        let f = &traj.frames[1];
        assert_eq!(f.atom(0).charge, Some(-0.8));
        assert_eq!(f.velocities().unwrap()[0].z, 3.0);
        // 坏值放在第 2 帧（注释第 5 行、原子第 6 行），断言消息点名帧号、行号和字段
        let cases = [
            ("0.2", "1.0d0", "forces"),
            (" 2 ", " 2x ", "velocities"),
            ("-0.8", "-0.8d0", "charges"),
            ("16.0", "nan?", "masses"),
            ("0.5\n", "0.5.\n", "magmoms"),
            ("O 0 0 0", "O 0 zero 0", "pos"),
            ("energy=-1.0", "energy=-1.0d0", "energy"),
            ("temperature=300", "temperature=hot", "temperature"),
        ];
        for (from, to, field) in cases {
            let bad = good.replacen(from, to, 1);
            // A good frame after it: a bad last line of the file reads as a cut-off run instead
            let e = parse_extxyz(&format!("{good}{bad}{good}")).unwrap_err();
            let msg = format!("{e:#}");
            let line = if matches!(field, "energy" | "temperature") { "line 5" } else { "line 6" };
            assert!(msg.contains("frame 1") && msg.contains(line) && msg.contains(field),
                "{field}：{msg}");
        }
    }

    /// A read error is reported, not the short line before it (review of 6407ade)
    #[test]
    fn a_read_error_after_a_short_atom_line_is_the_error_reported() {
        let lines = ["2", "Properties=species:S:1:pos:R:3", "C 0 0 0", "C 1.4 0"].map(|l| Ok(l.to_string()));
        let failing = lines.into_iter().chain([Err(anyhow::anyhow!("byte 0xff is not UTF-8"))]);
        let e = format!("{:#}", parse_frames(failing).unwrap_err());
        assert!(e.contains("not UTF-8"), "{e}");
    }

    /// Review 2026-12-10 F2-G7: a run cut off inside its last comment line is a cut frame,
    /// not a bad file; a bad field before the last one of the file's last line is no cut
    #[test]
    fn a_cut_comment_line_is_a_cut_frame_and_a_bad_inner_field_is_not() {
        let frames = |text: &str| parse_frames(text.lines().map(|l| Ok(l.to_string())));
        let head = "2\nProperties=species:S:1:pos:R:3\nC 0 0 0\nC 1.4 0 0\n";
        let (traj, warnings) = frames(&format!("{head}2\nLattice=\"10.0 0.0")).unwrap();
        assert!(traj.n_frames() == 1 && warnings.len() == 1 && warnings[0].line == Some(5), "{warnings:?}");
        for last in ["C 1.4 zero 0", "C 1.4 0 0 extra"] {
            let text = format!("{head}{}", head.replacen("C 1.4 0 0", last, 1));
            match frames(&text) {
                Err(e) if last.contains("zero") => assert!(format!("{e:#}").contains("line 8: invalid pos"), "{e:#}"),
                Ok((traj, w)) if last.contains("extra") => assert!(traj.n_frames() == 2 && w.is_empty(), "{w:?}"),
                other => panic!("{last}: {other:?}"),
            }
        }
        let z = "2\nProperties=Z:I:1:pos:R:3\n8 0 0 0\nX 1 0 0";
        let err = format!("{:#}", parse_extxyz(z).unwrap_err());
        assert!(err.contains("invalid Z"), "{err}");
        // A Z too wide for a u8 in the last column of the last line is no element, not a cut
        for bad in ["300", "-1"] {
            let z = format!("2\nProperties=pos:R:3:Z:I:1\n0 0 0 8\n1 0 0 {bad}");
            let err = format!("{:#}", parse_extxyz(&z).unwrap_err());
            assert!(err.contains(&format!("line 4: no element has atomic number {bad}")), "{err}");
        }
    }

    /// MD cut off mid-frame: the earlier frames stay, the cut one is dropped and named.
    /// Used to reject the whole file, unlike the dump reader.
    #[test]
    fn test_truncated_last_frame_is_dropped() {
        let head = "2\nProperties=species:S:1:pos:R:3\nC 0 0 0\nC 1.4 0 0\n";
        for (what, tail) in [
            ("atom lines", "2\nProperties=species:S:1:pos:R:3\nC 0 0 0.1\n"),
            ("half a line", "2\nProperties=species:S:1:pos:R:3\nC 0 0 0.1\nC 1.4"),
            ("comment line", "2\n"),
            ("cut inside a number", "2\nProperties=species:S:1:pos:R:3\nC 0 0 0.1\nC 1.4 0 -"),
        ] {
            let lines = format!("{head}{tail}");
            let (traj, warnings) = parse_frames(lines.lines().map(|l| Ok(l.to_string()))).unwrap();
            assert_eq!(traj.n_frames(), 1, "{what}");
            assert_eq!(warnings.len(), 1, "{what}");
            assert!(warnings[0].line == Some(5) && warnings[0].message.contains("frame 1"), "{what}: {:?}", warnings[0]);
        }
        // An incomplete middle frame is still an error
        let bad = format!("2\nProperties=species:S:1:pos:R:3\nC 0 0 0\n{head}");
        // Named by frame and file line, not by the atom's index in the frame (review 2026-11-06 A2-5)
        let err = format!("{:#}", parse_extxyz(&bad).unwrap_err());
        assert!(err.contains("frame 0, line 4: expected 4 columns"), "{err}");
        // A bad number on a line that is not the last is a bad file (scan B-2)
        let bad = format!("{head}{head}").replacen("C 1.4 0 0", "C 1.4 0 -", 1);
        let err = format!("{:#}", parse_extxyz(&bad).unwrap_err());
        assert!(err.contains("line 4: invalid pos"), "{err}");
        // A whole last line naming no element is not a cut
        let z = "2\nProperties=Z:I:1:pos:R:3\n8 0 0 0\n200 1 0 0";
        let err = format!("{:#}", parse_extxyz(z).unwrap_err());
        assert!(err.contains("atomic number 200"), "{err}");
        // The only frame cut off leaves nothing: an error, not an empty trajectory
        let err = format!("{:#}", parse_extxyz("2\nProperties=species:S:1:pos:R:3\nC 0 0 0\nC 1").unwrap_err());
        assert!(err.contains("only frame"), "{err}");
    }

    /// An atomic number in the species column is an element, as the xyz reader takes it; the
    /// same file used to read as O/H when named .xyz and as elements `8`/`1` when .extxyz (scan B-5).
    #[test]
    fn test_atomic_number_in_species_column() {
        let f = parse_extxyz("2\nProperties=species:S:1:pos:R:3\n8 0 0 0\n1 0.96 0 0\n")
            .unwrap().frames.remove(0);
        assert_eq!(f.atom(0).element, "O");
        assert_eq!(f.atom(1).element, "H");
        let err = format!("{:#}", parse_extxyz("1\nProperties=species:S:1:pos:R:3\n200 0 0 0\n").unwrap_err());
        assert!(err.contains("line 3: no element has atomic number 200"), "{err}");
    }

    /// ASE 3.29 output, verbatim: it writes initial charges as `initial_charges` and the
    /// calculator's as `charge`. Only `charges` used to be read.
    #[test]
    fn test_charge_columns_written_by_ase() {
        let init = "2\nLattice=\"5.6 0.0 0.0 0.0 5.6 0.0 0.0 0.0 5.6\" \
            Properties=species:S:1:pos:R:3:initial_charges:R:1 pbc=\"T T T\"\n\
            Na 0.0 0.0 0.0 0.9\nCl 2.8 0.0 0.0 -0.9\n";
        let f = parse_extxyz(init).unwrap().frames.remove(0);
        assert_eq!(f.atom(0).charge, Some(0.9));
        // With both columns, the calculator's `charge` wins
        let calc = "2\nLattice=\"5.6 0.0 0.0 0.0 5.6 0.0 0.0 0.0 5.6\" \
            Properties=species:S:1:pos:R:3:initial_charges:R:1:charge:R:1 energy=-1.0 pbc=\"T T T\"\n\
            Na 0.0 0.0 0.0 0.0 0.8\nCl 2.8 0.0 0.0 0.0 -0.8\n";
        let f = parse_extxyz(calc).unwrap().frames.remove(0);
        assert_eq!(f.atom(1).charge, Some(-0.8));
    }

    /// A MACE-style file (ASE `REF_*` names) used to lose its reference energy and forces with
    /// nothing said; `forces` next to `REF_forces` was taken without a word either (review 2026-12-10 F9-2).
    #[test]
    fn columns_and_keys_not_read_are_named_in_one_note() {
        let text = "1\nLattice=\"5.0 0.0 0.0 0.0 5.0 0.0 0.0 0.0 5.0\" \
            Properties=species:S:1:pos:R:3:forces:R:3:REF_forces:R:3 REF_energy=-1.0 config_type=bulk weight=1.0 pbc=\"T T T\"\n\
            Fe 0 0 0 0.1 0 0 0.2 0 0\n\
            1\nLattice=\"5.0 0.0 0.0 0.0 5.0 0.0 0.0 0.0 5.0\" \
            Properties=species:S:1:Z:I:1:pos:R:3 config_type=slab pbc=\"T T T\"\n\
            Fe 26 0 0 0\n";
        let (traj, notes) = read_extxyz(&tmp("mace.xyz", text)).unwrap();
        assert_eq!(traj.metadata.title.as_deref(), Some("bulk"));
        assert_eq!(traj.frames[0].forces().unwrap()[0].x, 0.1);
        let [note] = notes.as_slice() else { panic!("{notes:?}") };
        assert_eq!(note.level, crate::Level::Note);
        // The second frame's config_type is no title; Z is not read next to species
        assert_eq!(note.message, "not read, and lost if written back: Properties columns ref_forces, z; \
            comment-line keys config_type, ref_energy, weight");
    }

    /// What the writer puts down, the reader reads: no note on a file ferro wrote.
    #[test]
    fn a_file_ferro_wrote_reads_back_without_a_note() {
        let mut traj = parse_extxyz(ASE_STRESS).unwrap();
        traj.frames[0].set_velocities(Some(vec![Vector3::new(0.1, 0.0, 0.0); 2])).unwrap();
        let path = tmp("roundtrip.xyz", "");
        crate::writers::write_extxyz_with(&traj, &path, crate::writers::StressKey::Stress, false).unwrap();
        let (_, notes) = read_extxyz(&path).unwrap();
        assert!(notes.is_empty(), "{notes:?}");
    }

    /// A bad count used to be taken as 1, shifting every later column onto the wrong field.
    /// A known column with the wrong width used to panic (forces:R:1) or misread (pos:R:2).
    #[test]
    fn test_bad_properties_count_is_an_error() {
        for spec in ["species:S:1:pos:R:x", "species:S:1:pos:R:0", "species:S:1:pos:R",
                     "species:S:1:pos:R:3:forces:R:1", "species:S:1:pos:R:2:forces:R:3",
                     "species:S:2:pos:R:3", "species:S:1:pos:R:3:magmoms:R:3"] {
            let text = format!("1\nProperties={spec}\nO 0 0 0 0.5 1 2 3\n");
            let err = format!("{:#}", parse_extxyz(&text).unwrap_err());
            assert!(err.contains("bad Properties"), "{spec}: {err}");
        }
    }
}
