use std::path::Path;
use std::collections::HashMap;
use ferro_core::{Atom, Cell, Frame, Trajectory};
use ferro_core::units::BOHR_TO_ANG;
use nalgebra::{Matrix3, Vector3};
use super::util::element_from_label;
use anyhow::{bail, Context, Result};


pub fn read_qe_input(path: &Path) -> Result<Trajectory> {
    let path_ = path.display();
    let content = super::util::read_text(path)?;
    parse_qe(&content).with_context(|| format!("parsing {path_}"))
}

/// Strips `!` and `#` comments line by line (as pw.x does) and trims each line; line numbers
/// match the original. Marks inside quotes are text (`prefix = 'run#2'`), also on the later
/// lines of a string that spans lines (review 2026-11-13 C1-13)
fn strip_comments(content: &str) -> Vec<&str> {
    let mut quote = None;
    content.lines()
        .map(|l| {
            let t = l.trim();
            first_unquoted(t, &['!', '#'], &mut quote).map_or(t, |p| t[..p].trim_end())
        })
        .collect()
}

fn parse_qe(content: &str) -> Result<Trajectory> {
    let stripped = strip_comments(content);

    // ── &SYSTEM namelist ──────────────────────────────────────────────────────
    let namelists = parse_namelists(&stripped)?;
    let sys: HashMap<String, String> = namelists.iter()
        .map(|(n, _)| n)
        .find(|n| n.name == "system")
        .context("&SYSTEM namelist not found")?
        .entries.iter()
        .map(|(k, v)| (k.clone(), v.trim_matches('\'').trim_matches('"').to_string()))
        .collect();
    // 写了却解析不了要报错：以前回落 0，空白分隔切坏的值会让非零 ibrav 蒙混过关。
    // 缺省也报错：INPUT_PW 标 ibrav 为 REQUIRED，回落 0 会把丢掉的 &SYSTEM 内容藏起来
    let s = sys.get("ibrav").context("ibrav missing in &SYSTEM (pw.x requires it)")?;
    let ibrav: i32 = s.parse().with_context(|| format!("invalid ibrav = {s:?}"))?;
    if ibrav != 0 {
        bail!("ibrav={ibrav} is not supported; use ibrav=0 with explicit CELL_PARAMETERS");
    }
    // starting_magnetization is not read into magmom: it is a fraction in -1..1 (spin polarisation
    // over valence electrons), not μB, and extxyz output took it for a moment (user's call, 2026-10-19)

    // ── ATOMIC_SPECIES card ───────────────────────────────────────────────────
    // label → (element, mass): `label mass pseudo` per line. Blank lines are skipped, as in the
    // other two cards (review 2026-10-30 A1-L6)
    let mut species: HashMap<String, (String, f64)> = HashMap::new();
    if let Some(start) = find_card(&stripped, "ATOMIC_SPECIES") {
        for &l in &stripped[start+1..] {
            if l.is_empty() { continue; }
            if is_card_or_namelist(l) { break; }
            let parts: Vec<&str> = l.split_whitespace().collect();
            if parts.len() < 2 {
                bail!("ATOMIC_SPECIES line {l:?} is not 'label mass pseudo'");
            }
            let label = parts[0].to_string();
            // Try to extract element: first alphabetic chars of label
            let elem = element_from_label(&label);
            // A NaN mass would pass the table comparison below and read as the table's mass
            let mass = ffloat(parts[1]).filter(|m| m.is_finite())
                .with_context(|| format!("ATOMIC_SPECIES {label}: mass {:?} is not a finite number", parts[1]))?;
            species.insert(label, (elem, mass));
        }
    }

    // ── Lattice parameter alat ────────────────────────────────────────────────
    // As pw.x does (Modules/cell_base.f90 cell_base_init): celldm(1) [Bohr] first, then A [Å];
    // 0 for either counts as not given
    let lat = |key: &str| -> Result<Option<f64>> {
        let Some(v) = sys.get(key) else { return Ok(None) };
        // An array value (`celldm = 10.26, 1.0, 1.633`) starts with element 1, a null one
        // (`celldm = , 1.0`) leaves it unset; A is a scalar, a list is a typo (C1-16)
        let mut elems = v.split(',').map(str::trim);
        let first = elems.next().expect("split yields a first piece");
        anyhow::ensure!(key != "a" || elems.next().is_none(), "A = {v}: A takes one value");
        if first.is_empty() { return Ok(None); }
        let x = ffloat(first).with_context(|| format!("invalid {key} = {v}"))?;
        Ok((x != 0.0).then_some(x))
    };
    let alat: Option<f64> = match lat("celldm(1)")? {
        Some(c) => Some(c * BOHR_TO_ANG),
        None => lat("a")?,
    };

    // ── CELL_PARAMETERS card ──────────────────────────────────────────────────
    let cell_start = find_card(&stripped, "CELL_PARAMETERS").context("CELL_PARAMETERS card not found")?;
    let cell_opt = card_option(stripped[cell_start], "CELL_PARAMETERS");
    let cell_scale = match cell_opt.as_str() {
        "angstrom" | "bohr" if alat.is_some() => bail!(
            "CELL_PARAMETERS {cell_opt} together with celldm(1) or A in &SYSTEM: the lattice \
             parameter is given twice (pw.x rejects this too)"
        ),
        "angstrom" => 1.0,
        "bohr" => BOHR_TO_ANG,
        "alat" => alat.context("CELL_PARAMETERS alat needs celldm(1) or A in &SYSTEM")?,
        // pw.x 的旧默认：有 celldm(1)/A 按 alat，否则按 bohr（ASE 同）
        "" => alat.unwrap_or(BOHR_TO_ANG),
        other => bail!("unknown CELL_PARAMETERS option {other:?} (expected alat, bohr or angstrom)"),
    };

    let mut cell_vecs: Vec<Vector3<f64>> = Vec::with_capacity(3);
    for &l in &stripped[cell_start + 1..] {
        if cell_vecs.len() == 3 { break; }
        if l.is_empty() { continue; }
        if is_card_or_namelist(l) { break; }
        let v = fortran_vec3(l).with_context(|| format!("invalid CELL_PARAMETERS line {l:?}"))?;
        cell_vecs.push(v * cell_scale);
    }
    anyhow::ensure!(cell_vecs.len() == 3, "CELL_PARAMETERS must have 3 vectors");
    let cell = Cell::from_matrix(Matrix3::from_rows(&[
        cell_vecs[0].transpose(), cell_vecs[1].transpose(), cell_vecs[2].transpose(),
    ]));

    // ── ATOMIC_POSITIONS card ─────────────────────────────────────────────────
    let pos_start = find_card(&stripped, "ATOMIC_POSITIONS").context("ATOMIC_POSITIONS card not found")?;
    let pos_opt = card_option(stripped[pos_start], "ATOMIC_POSITIONS");
    // 坐标的 alat 在没有 celldm(1)/A 时取 |a1|（pw.x 同上处；ASE 不支持这一情形）
    let pos_alat = alat.unwrap_or_else(|| cell.matrix.row(0).norm());
    match pos_opt.as_str() {
        "angstrom" | "bohr" | "crystal" | "alat" | "" => {}
        "crystal_sg" => bail!("ATOMIC_POSITIONS crystal_sg (Wyckoff positions) is not supported"),
        other => bail!(
            "unknown ATOMIC_POSITIONS option {other:?} (expected alat, bohr, angstrom or crystal)"
        ),
    }
    let to_cart = |v: Vector3<f64>| -> Vector3<f64> {
        match pos_opt.as_str() {
            "angstrom" => v,
            "bohr" => v * BOHR_TO_ANG,
            "crystal" => cell.fractional_to_cartesian(v),
            // alat, or no option (pw.x's default)
            "alat" | "" => v * pos_alat,
            _ => unreachable!("the option was checked above"),
        }
    };

    let mut frame = Frame::with_cell(cell.clone(), [true; 3]);

    for &l in &stripped[pos_start+1..] {
        if l.is_empty() { continue; }
        if is_card_or_namelist(l) { break; }
        let (label, rest) = l.split_once(char::is_whitespace).unwrap_or((l, ""));
        let label = label.to_string();
        let v = fortran_vec3(rest)
            .with_context(|| format!("invalid ATOMIC_POSITIONS line {l:?}"))?;
        // 未声明的标签 pw.x 拒收；以前按标签字母猜元素，磁矩也随之静默丢失
        let (elem, mass) = species.get(&label).cloned().with_context(|| {
            format!("ATOMIC_POSITIONS label {label:?} is not declared in ATOMIC_SPECIES")
        })?;

        let mut atom = Atom::new(elem, to_cart(v));
        // The species mass is kept when it is not the table's (an isotope, D for H), within the
        // writers' tolerance, so a plain file reads with no explicit masses and a deuterated
        // one round-trips (review 2026-10-30 A1-L6)
        if atom.effective_mass().map_or(true, |t| (t - mass).abs() > crate::SAME_MASS_TOL) {
            atom.mass = Some(mass);
        }
        // Only a species name that is not the element is a label, as qe_out fills it (review
        // 2026-11-22 D2-3, user decision)
        if atom.element != label {
            atom.label = Some(label);
        }
        frame.add_atom(atom);
    }
    if let Some(nat) = sys.get("nat")
        .map(|s| s.parse::<usize>().with_context(|| format!("invalid nat = {s:?}")))
        .transpose()?
    {
        anyhow::ensure!(
            frame.n_atoms() == nat,
            "ATOMIC_POSITIONS has {} atoms but nat = {nat}", frame.n_atoms()
        );
    }

    Ok(Trajectory::from_frame(frame))
}

// ─── Helpers ─────────────────────────────────────────────────────────────────

/// One namelist: name lower-cased; entries in input order, keys lower-cased (a subscripted key
/// such as `celldm(1)` is one key), values as written (quotes included: `'scf'`, `.true.`,
/// `1.0d-8`), except that an array's values are joined by `, ` with a null one left empty
/// (`10.26, , 1.633`)
#[derive(Debug, Clone, PartialEq)]
pub struct Namelist {
    pub name: String,
    pub entries: Vec<(String, String)>,
}

/// pw.x 输入拆成两部分：全部 namelist，与 namelist 之外的原文行（卡片，含注释）
#[derive(Debug, Clone, PartialEq)]
pub struct QeInputParts {
    pub namelists: Vec<Namelist>,
    pub cards: String,
}

/// 拆 pw.x 输入。供 `ferro.jobs` 编辑 QE 模板：改 namelist 条目、替换结构卡片，
/// 其余卡片（K_POINTS 等）原样保留。namelist 语法只在本文件实现一份
pub fn parse_qe_input_parts(content: &str) -> Result<QeInputParts> {
    let original: Vec<&str> = content.lines().collect();
    let found = parse_namelists(&strip_comments(content))?;
    let inside = |i: usize| found.iter().any(|(_, span)| span.contains(&i));
    let cards: Vec<&str> = original.iter().enumerate()
        .filter(|&(i, _)| !inside(i))
        .map(|(_, l)| *l)
        .collect();
    Ok(QeInputParts {
        namelists: found.into_iter().map(|(n, _)| n).collect(),
        cards: cards.join("\n"),
    })
}

/// namelist 写回文本：名字大写、每条一行 `  key = value`，`/` 收尾。值原样写出，
/// 引号由调用方负责
pub fn write_namelists(namelists: &[Namelist]) -> String {
    let mut s = String::new();
    for n in namelists {
        s.push_str(&format!("&{}\n", n.name.to_uppercase()));
        for (k, v) in &n.entries {
            s.push_str(&format!("  {k} = {v}\n"));
        }
        s.push_str("/\n");
    }
    s
}

/// 全部 namelist 及其所占行号区间（闭区间）。按 token 流收：`&name` 之后（同行剩余
/// 也算）到引号外的 `/`（或旧式 `&end`）为止，可跨行。以前按行收、要求 `&name`
/// 独占一行，`&SYSTEM ibrav=0, celldm(1)=10.26, … /` 写在一行（Fortran 合法，pw.x
/// 照收）时整段被忽略，celldm(1) 丢失、无选项的 CELL_PARAMETERS 回落 Bohr（审查 A-13）
fn parse_namelists(lines: &[&str]) -> Result<Vec<(Namelist, std::ops::RangeInclusive<usize>)>> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < lines.len() {
        let Some(rest) = lines[i].trim().strip_prefix('&') else { i += 1; continue };
        let first_idx = i;
        // The name is a Fortran name: it ends at the first other char, so `&ELECTRONS/` is
        // the name ELECTRONS closed at once, not a name `ELECTRONS/` with its `/` still to
        // find (review 2026-12-10 F2-G5)
        let (name, first) = rest.split_at(
            rest.find(|c: char| !(c.is_alphanumeric() || c == '_')).unwrap_or(rest.len()));
        let first_line = i + 1;
        let mut body = first.to_string();
        let end = loop {
            // the first `/` or `&` outside quotes (the `/` of `pseudo_dir='./pp/'` does not
            // count); whether a `&` is a valid `&end` is checked below
            if let Some(end) = first_unquoted(&body, &['/', '&'], &mut None) { break end; }
            i += 1;
            anyhow::ensure!(i < lines.len(), "namelist &{name} (line {first_line}) is not closed with /");
            body.push('\n');
            body.push_str(lines[i]);
        };
        anyhow::ensure!(
            body[end..].starts_with('/') || body[end..].to_lowercase().starts_with("&end"),
            "namelist &{name} (line {first_line}) is not closed with / before the next namelist"
        );
        let entries = namelist_items(&body[..end]).into_iter()
            .filter_map(|item| {
                let (k, v) = item.split_once('=')?;
                (!k.is_empty()).then(|| Ok((celldm_key(&k.to_lowercase())?, v.to_string())))
            })
            .collect::<Result<_>>()?;
        out.push((Namelist { name: name.to_lowercase(), entries }, first_idx..=i));
        i += 1;
    }
    Ok(out)
}

/// `celldm` keys in one spelling, so that every reader of the namelist sees `celldm(1)`:
/// Fortran takes `celldm = 10.26` (no subscript) and `celldm(01)` for element 1 (review
/// 2026-11-13 C1-4). A range that covers element 1 with other elements (`celldm(1:2)`) is an
/// error; one that does not (`celldm(2:3)`, unused with ibrav = 0) stays as written. Other keys
/// pass unchanged.
fn celldm_key(k: &str) -> Result<String> {
    let Some(rest) = k.strip_prefix("celldm") else { return Ok(k.to_string()) };
    if rest.is_empty() { return Ok("celldm(1)".into()); }
    let Some(sub) = rest.strip_prefix('(').and_then(|r| r.strip_suffix(')')) else { return Ok(k.to_string()) };
    let (lo, hi) = sub.split_once(':').unwrap_or((sub, sub));
    let bound = |b: &str, empty: i64| if b.is_empty() { Ok(empty) } else { b.parse::<i64>() };
    let (Ok(lo), Ok(hi)) = (bound(lo, 1), bound(hi, 6)) else { return Ok(k.to_string()) };
    if lo == hi { return Ok(format!("celldm({lo})")); }
    anyhow::ensure!(!(lo..=hi).contains(&1),
                    "{k}: a subscript range over celldm(1) is not supported, write celldm(1) = ...");
    Ok(k.to_string())
}

/// Byte position in `s` of the first char of `set` outside Fortran quotes (`'` or `"`, closed by
/// the same mark; a doubled `''` closes and reopens, which comes to the same). `quote` carries an
/// open quote in and out, so a string may span lines. Shared by `strip_comments` and
/// `parse_namelists`; `namelist_items` tracks the same quotes but splits words and parentheses as
/// it goes, so it keeps its own loop (review of C1-13).
fn first_unquoted(s: &str, set: &[char], quote: &mut Option<char>) -> Option<usize> {
    for (p, c) in s.char_indices() {
        match *quote {
            Some(q) => if c == q { *quote = None },
            None if c == '\'' || c == '"' => *quote = Some(c),
            None if set.contains(&c) => return Some(p),
            None => {}
        }
    }
    None
}

/// One namelist body → `key=value` items. In a Fortran namelist commas and blanks both separate
/// (`ibrav=0 nat=3 ntyp=1` is valid, pw.x and ASE take it); blanks around `=` and inside
/// parentheses do not count, nor do commas inside parentheses (`Hubbard_V(1,2,1)`); quoted text
/// is kept as is. Quotes tracked as in `first_unquoted`, not shared: see there.
///
/// An array's values (`celldm = 10.26, 1.0, 1.633`) stay with their key, joined by `, `, which
/// writes back as the same Fortran; a null value (`10.26, , 1.633`, or `= , 1.0` for element 1)
/// is kept as an empty slot so that no later element moves up (review 2026-11-13 C1-16). Words
/// before the first key have none and are dropped
fn namelist_items(body: &str) -> Vec<String> {
    enum Tok { Word(String), Eq, Comma }
    let mut toks: Vec<Tok> = Vec::new();
    let mut cur = String::new();
    let (mut quote, mut paren) = (None, 0usize);
    let flush = |cur: &mut String, toks: &mut Vec<Tok>| {
        if !cur.is_empty() { toks.push(Tok::Word(std::mem::take(cur))); }
    };
    for c in body.chars() {
        if let Some(q) = quote {
            cur.push(c);
            if c == q { quote = None; }
            continue;
        }
        match c {
            '\'' | '"' => { quote = Some(c); cur.push(c); }
            '(' => { paren += 1; cur.push(c); }
            ')' => { paren = paren.saturating_sub(1); cur.push(c); }
            c if paren > 0 && c.is_whitespace() => {}
            ',' if paren > 0 => cur.push(c),
            '=' => { flush(&mut cur, &mut toks); toks.push(Tok::Eq); }
            ',' => { flush(&mut cur, &mut toks); toks.push(Tok::Comma); }
            c if c.is_whitespace() => flush(&mut cur, &mut toks),
            _ => cur.push(c),
        }
    }
    flush(&mut cur, &mut toks);

    let word = |j: usize| match toks.get(j) { Some(Tok::Word(w)) => Some(w.as_str()), _ => None };
    // A key is a word before `=`, or a word and its subscript after a blank (`celldm (1) =`)
    let key_len = |j: usize| -> Option<usize> {
        word(j)?;
        if matches!(toks.get(j + 1), Some(Tok::Eq)) { return Some(1); }
        (word(j + 1)?.starts_with('(') && matches!(toks.get(j + 2), Some(Tok::Eq))).then_some(2)
    };
    let mut items = Vec::new();
    let mut j = 0;
    while j < toks.len() {
        let Some(n) = key_len(j) else { j += 1; continue };
        let key: String = (j..j + n).filter_map(word).collect();
        j += n + 1;
        let (mut values, mut want) = (Vec::<&str>::new(), true);
        while j < toks.len() && key_len(j).is_none() {
            match &toks[j] {
                Tok::Word(w) => { values.push(w); want = false; }
                Tok::Comma if want => values.push(""),
                Tok::Comma => want = true,
                Tok::Eq => {}
            }
            j += 1;
        }
        // a trailing comma (`ibrav = 0,`) ends the item, it is no null value
        while values.last() == Some(&"") { values.pop(); }
        items.push(format!("{key}={}", values.join(", ")));
    }
    items
}

/// A line's first word, upper-cased, ended by a blank or an option bracket: pw.x accepts
/// `CELL_PARAMETERS{angstrom}` (review 2026-10-30 A1-L6).
fn first_word(l: &str) -> String {
    let up = l.trim_start().to_uppercase();
    up.split(|c: char| c.is_whitespace() || c == '{' || c == '(').next().expect("split yields a first piece").to_string()
}

fn find_card(lines: &[&str], card: &str) -> Option<usize> {
    lines.iter().position(|l| first_word(l) == card)
}

/// 卡片行上的选项：去掉卡片名后忽略 `{}()`、空白与大小写。`{bohr}`、`(bohr)`、
/// `bohr` 是同一个选项（pw.x 与 ASE 都按关键字匹配，不要求括号）；未写返回空串
///
/// `qe_out.rs::card_unit` parses the same options as pw.x echoes them in its output,
/// where `(alat= 8.1)` also carries a value. Not merged: the input and the output
/// format change for different reasons (R6, review 2026-11-06 A2-17).
fn card_option(line: &str, card: &str) -> String {
    line.trim()[card.len()..]
        .chars()
        .filter(|c| !matches!(c, '{' | '}' | '(' | ')') && !c.is_whitespace())
        .collect::<String>()
        .to_lowercase()
}

/// Fortran 实数：指数字母可写 d/D（`0.25d0`、`1.026D+01`），QE 输入里常见
fn ffloat(s: &str) -> Option<f64> {
    s.replace(['d', 'D'], "e").parse().ok()
}

/// 行首三个 Fortran 实数；不足三个或解析失败即 `Err`，不补零
fn fortran_vec3(line: &str) -> Result<Vector3<f64>> {
    let v: Vec<f64> = line.split_whitespace().take(3).map_while(ffloat).collect();
    // pw.x evaluates expressions in ATOMIC_POSITIONS (CELL_PARAMETERS is a plain list-directed
    // READ, where `2*2.565` repeats a value); ferro evaluates none (review 2026-11-13 C1-14). Same
    // wording as cp2k.rs's NUMBERS_ONLY; one sentence is not worth a cross-reader constant
    anyhow::ensure!(
        v.len() == 3,
        "expected 3 numbers (arithmetic expressions such as 1/3 or sqrt(3)/2 are not supported; \
         write each value as a decimal number)"
    );
    Ok(Vector3::new(v[0], v[1], v[2]))
}

/// The card names are pw.x's full list (QE 7.x `INPUT_PW`): any one missing here
/// is read as a data line of the block before it (review R1-6)
fn is_card_or_namelist(l: &str) -> bool {
    matches!(
        first_word(l).as_str(),
        "ATOMIC_POSITIONS" | "ATOMIC_SPECIES" | "CELL_PARAMETERS" |
        "K_POINTS" | "ADDITIONAL_K_POINTS" | "CONSTRAINTS" | "OCCUPATIONS" |
        "ATOMIC_VELOCITIES" | "ATOMIC_FORCES" | "SOLVENTS" | "HUBBARD"
    ) || l.trim().starts_with('&')
}

#[cfg(test)]
mod tests {
    use super::*;

    const WATER_QE: &str = "
&CONTROL
  calculation = 'scf',
  prefix = 'water',
/
&SYSTEM
  ibrav = 0,
  nat = 3,
  ntyp = 2,
  ecutwfc = 30.0,
/
&ELECTRONS
/
ATOMIC_SPECIES
O  15.999  O.pbesol.UPF
H  1.008   H.pbesol.UPF

ATOMIC_POSITIONS {angstrom}
O  0.000  0.000  0.119
H  0.000  0.763 -0.477
H  0.000 -0.763 -0.477

CELL_PARAMETERS {angstrom}
10.0  0.0  0.0
0.0  10.0  0.0
0.0   0.0 10.0

K_POINTS {gamma}
";

    const CRYSTAL_POS: &str = "
&SYSTEM
  ibrav = 0,
  nat = 2,
  ntyp = 1,
/
ATOMIC_SPECIES
Fe  55.845  Fe.UPF

ATOMIC_POSITIONS {crystal}
Fe  0.0  0.0  0.0
Fe  0.5  0.5  0.5

CELL_PARAMETERS {angstrom}
2.87  0.0   0.0
0.0   2.87  0.0
0.0   0.0   2.87
";

    use crate::testutil::write_tmp as tmp;

    /// Review 2026-10-30 A1-L6: a blank line inside ATOMIC_SPECIES, a card name glued to its
    /// option, and a species mass that is not the table's (D) kept on its atoms
    #[test]
    fn species_masses_blank_lines_and_glued_card_options() {
        let text = "&SYSTEM\n ibrav=0, nat=2, ntyp=2\n/\nATOMIC_SPECIES\nO 15.999 O.upf\n\n\
                    H1 2.014 H.upf\nCELL_PARAMETERS{angstrom}\n10 0 0\n0 10 0\n0 0 10\n\
                    ATOMIC_POSITIONS(angstrom)\nO 0 0 0\nH1 0.96 0 0\n";
        let t = read_qe_input(&tmp("deut.qe", text)).unwrap();
        let f = &t.frames[0];
        assert_eq!((f.atom(1).element, f.atom(1).mass), ("H", Some(2.014)));
        assert_eq!(f.atom(0).mass, None, "O at the table's mass stays implicit");
        assert!((f.cell.as_ref().unwrap().lengths()[0] - 10.0).abs() < 1e-12);
        // a species named as its element is no label, as qe_out reads it (review 2026-11-22 D2-3)
        assert_eq!((f.atom(0).label, f.atom(1).label), (None, Some("H1")));
    }

    /// A species line without its mass is an error naming it; it used to be skipped, and the
    /// error came later as "label not declared" (review 2026-11-06 A2-18)
    #[test]
    fn a_short_species_line_is_an_error() {
        let text = WATER_QE.replace("H  1.008   H.pbesol.UPF", "H");
        let err = format!("{:#}", read_qe_input(&tmp("short_sp.qe", &text)).unwrap_err());
        assert!(err.contains("ATOMIC_SPECIES line \"H\""), "{err}");
        // A NaN mass is refused, not read as the table's mass (review of C7-4)
        let text = WATER_QE.replace("H  1.008   H.pbesol.UPF", "H  NaN   H.pbesol.UPF");
        let err = format!("{:#}", read_qe_input(&tmp("nan_sp.qe", &text)).unwrap_err());
        assert!(err.contains("ATOMIC_SPECIES H: mass \"NaN\" is not a finite number"), "{err}");
    }

    #[test]
    fn test_water() {
        let traj = read_qe_input(&tmp("water.qe", WATER_QE)).unwrap();
        let f = traj.first().unwrap();
        assert_eq!(f.n_atoms(), 3);
        assert_eq!(f.atom(0).element, "O");
        assert_eq!(f.atom(1).element, "H");
    }

    /// Si 原胞输入：`sys` 追加进 &SYSTEM，`cell`/`pos` 是两张卡的表头行
    fn si(sys: &str, cell_hdr: &str, cell: &str, pos_hdr: &str, pos: &str) -> String {
        format!("&SYSTEM\n ibrav=0, nat=2, ntyp=1{sys}\n/\nATOMIC_SPECIES\nSi 28.086 Si.upf\n\
                 {cell_hdr}\n{cell}\n{pos_hdr}\n{pos}\n")
    }
    const FCC_BOHR: &str = "0.0 5.13 5.13\n5.13 0.0 5.13\n5.13 5.13 0.0";
    const FCC_ANG: &str = "0.0 2.715 2.715\n2.715 0.0 2.715\n2.715 2.715 0.0";
    const FCC_UNIT: &str = "0.0 0.5 0.5\n0.5 0.0 0.5\n0.5 0.5 0.0";
    const P: &str = "Si 0.00 0.00 0.00\nSi 0.25 0.25 0.25";

    #[test]
    fn test_card_options_and_units_match_pw_x() {
        // 期望值：除注明者外取自 ASE 3.29.0 read_espresso_in 读同一份输入
        // （ASE 的 Bohr 是 CODATA 2014，与本仓差 ~1e-9 相对，容差 1e-6 Å）
        let (b, c) = (2.714679078854, 1.357339539427); // 5.13 Bohr、0.25×10.26 Bohr
        let cases: [(&str, String, f64, f64); 6] = [
            ("bohr + crystal（不带括号）",
             si("", "CELL_PARAMETERS bohr", FCC_BOHR, "ATOMIC_POSITIONS crystal", P), b, c),
            ("angstrom + (crystal)",
             si("", "CELL_PARAMETERS angstrom", FCC_ANG, "ATOMIC_POSITIONS (crystal)", P), 2.715, 1.3575),
            ("两张卡都不写选项：有 celldm(1) 即 alat",
             si(", celldm(1)=10.26", "CELL_PARAMETERS", FCC_UNIT, "ATOMIC_POSITIONS", P), b, c),
            // 手算：ASE 查 'A' 而它的 namelist 键已转小写，A 在 ASE 里从不生效
            ("A + {alat} / alat",
             si(", A=5.43", "CELL_PARAMETERS {alat}", FCC_UNIT, "ATOMIC_POSITIONS alat", P), 2.715, 1.3575),
            // 与第三条数值等价；ASE 的 namelist 解析读不了 1.026D+01
            ("Fortran d 指数",
             si(", celldm(1)=1.026D+01", "CELL_PARAMETERS alat", &FCC_UNIT.replace("0.5", "0.5d0"),
                "ATOMIC_POSITIONS crystal", "Si 0.0d0 0.0d0 0.0d0\nSi 0.25d0 0.25D0 2.5d-1"), b, c),
            // 手算：无 celldm/A 时坐标的 alat = |a1|（pw.x cell_base_init；ASE 不支持）
            ("angstrom 胞 + alat 坐标",
             si("", "CELL_PARAMETERS angstrom", FCC_ANG, "ATOMIC_POSITIONS alat", P), 2.715, 0.959897455461),
        ];
        for (what, text, a12, p2) in cases {
            let traj = parse_qe(&text).unwrap_or_else(|e| panic!("{what}：{e:#}"));
            let f = traj.first().unwrap();
            let m = f.cell.as_ref().unwrap().matrix;
            assert!((m[(0, 1)] - a12).abs() < 1e-6 && m[(0, 0)].abs() < 1e-12, "{what}：a1 = {:?}", m.row(0));
            let x = f.atom(1).position;
            assert!((x - Vector3::repeat(p2)).norm() < 1e-6, "{what}：第 2 个 Si 在 {x:?}，应为 {p2}");
        }
    }

    #[test]
    fn test_namelist_items_split_on_commas_and_blanks() {
        assert_eq!(namelist_items("ibrav=0 nat=3 ntyp=1"), ["ibrav=0", "nat=3", "ntyp=1"]);
        assert_eq!(namelist_items("ibrav = 0, nat= 3 ,ntyp =1,"), ["ibrav=0", "nat=3", "ntyp=1"]);
        assert_eq!(namelist_items("starting_magnetization( 1 ) = 0.5 title='a b, c'"),
                   ["starting_magnetization(1)=0.5", "title='a b, c'"]);
    }

    #[test]
    fn test_blank_separated_namelist() {
        let fe = |sys: &str| read_qe_input(&tmp("fe_blank.qe", &CRYSTAL_POS
            .replace("  ibrav = 0,\n  nat = 2,\n  ntyp = 1,\n", sys)));
        // Blank-separated: nat is checked; starting_magnetization is a fraction, not μB, so no magmom
        let traj = fe("  ibrav=0 nat=2 ntyp=1 starting_magnetization(1)=0.5\n").unwrap();
        assert_eq!(traj.first().unwrap().atom(0).magmom, None);
        let e = fe("  ibrav=0 nat=3 ntyp=1\n").unwrap_err();
        assert!(format!("{e:#}").contains("nat = 3"), "{e:#}");
        // 非零 ibrav 不再因切坏的值蒙混过关
        let e = fe("  ibrav=2 nat=2 ntyp=1\n").unwrap_err();
        assert!(format!("{e:#}").contains("ibrav=2"), "{e:#}");
        // 写坏的值报错
        let e = fe("  ibrav=0, nat=two, ntyp=1\n").unwrap_err();
        assert!(format!("{e:#}").contains("invalid nat"), "{e:#}");
    }

    #[test]
    fn a_namelist_closed_right_after_its_name_is_empty() {
        let parts = parse_qe_input_parts("&CONTROL/\n&SYSTEM\n ibrav=0 /\n&ELECTRONS/\nK_POINTS gamma\n").unwrap();
        let names: Vec<_> = parts.namelists.iter().map(|n| (n.name.as_str(), n.entries.len())).collect();
        assert_eq!(names, [("control", 0), ("system", 1), ("electrons", 0)]);
    }

    #[test]
    fn test_one_line_namelists() {
        // 审查 A-13 的复现：&SYSTEM 写在一行，无选项的 CELL_PARAMETERS 须按 celldm(1) 取 alat。
        // 修前 celldm(1) 丢失、胞回落 Bohr：a = 0.3742 Å
        let text = "&CONTROL calculation='scf', pseudo_dir='./pp/' /\n\
                    &SYSTEM ibrav=0, celldm(1)=10.26, nat=2, ntyp=1 /\n\
                    &ELECTRONS /\n\
                    ATOMIC_SPECIES\nSi 28.086 Si.upf\n\
                    CELL_PARAMETERS\n{FCC_UNIT}\nATOMIC_POSITIONS crystal\n{P}\n"
            .replace("{FCC_UNIT}", FCC_UNIT).replace("{P}", P);
        let traj = parse_qe(&text).unwrap();
        let m = traj.first().unwrap().cell.as_ref().unwrap().matrix;
        assert!((m[(0, 1)] - 2.714679078854).abs() < 1e-6, "一行 namelist 的 celldm(1) 丢了：a1 = {:?}", m.row(0));

        // 与上同义的多行跨行写法、`/` 与末项同行
        let split = text.replace("&SYSTEM ibrav=0, celldm(1)=10.26, nat=2, ntyp=1 /",
                                 "&SYSTEM\n ibrav=0,\n celldm(1)=10.26, nat=2,\n ntyp=1 /");
        let m2 = parse_qe(&split).unwrap().first().unwrap().cell.as_ref().unwrap().matrix;
        assert!((m - m2).norm() < 1e-12, "跨行写法与一行写法结果应相同");

        let nl = parse_namelists(&["&control calculation='scf', pseudo_dir='./pp/' /"]).unwrap();
        assert_eq!(nl[0].0.entries, [("calculation".into(), "'scf'".into()),
                                     ("pseudo_dir".into(), "'./pp/'".into())],
                   "引号内的 / 不应结束 namelist，值保持原样");
        let old = parse_namelists(&["&SYSTEM", "ibrav=0", "&END"]).unwrap();
        assert_eq!(old[0].0.entries, [("ibrav".into(), "0".into())], "旧式 &END 结束");
    }

    /// `celldm = 10.26` without a subscript sets celldm(1) (Fortran namelist), and the later of
    /// `celldm` / `celldm(1)` wins. Before the fix the key was not seen and the cell fell back to
    /// Bohr: a = 0.5292 Å (review 2026-11-13 C1-4).
    #[test]
    fn celldm_without_a_subscript_is_celldm_1() {
        let a1 = |sys: &str| {
            let t = parse_qe(&si(sys, "CELL_PARAMETERS", FCC_UNIT, "ATOMIC_POSITIONS crystal", P)).unwrap();
            t.first().unwrap().cell.as_ref().unwrap().matrix[(0, 1)]
        };
        let b = 2.714679078854; // 0.5 × 10.26 Bohr, as in test_card_options_and_units_match_pw_x
        assert!((a1(", celldm = 10.26") - b).abs() < 1e-6, "celldm = 10.26 was not read as celldm(1)");
        assert!((a1(", celldm(1)=1.0, celldm=10.26") - b).abs() < 1e-6, "the later celldm should win");
        assert!((a1(", celldm=1.0, celldm(1)=10.26") - b).abs() < 1e-6, "the later celldm(1) should win");
        for sys in [", celldm (1) = 10.26", ", celldm(01)=10.26", ", celldm(+1)=10.26", ", celldm(1:1)=10.26",
                    ", celldm(1)=10.26, celldm(2:3)=1.0, 1.0"] {
            assert!((a1(sys) - b).abs() < 1e-6, "{sys:?} was not read as celldm(1) = 10.26");
        }
        // every reader of the namelist sees the one spelling, ferro.jobs included
        let parts = parse_qe_input_parts("&SYSTEM\n celldm = 10.26 /\n").unwrap();
        assert_eq!(parts.namelists[0].entries, [("celldm(1)".to_string(), "10.26".to_string())]);
    }

    /// An array's further values (`celldm = 10.26, 1.0, 1.633` sets celldm(1..3)) stay with their
    /// key: they used to be dropped, also from the `parse_qe_input_parts` round trip (review
    /// 2026-11-13 C1-16).
    #[test]
    fn an_array_value_keeps_every_element() {
        let parts = parse_qe_input_parts("&SYSTEM\n celldm = 10.26, 1.0, 1.633\n nat = 2 /\n").unwrap();
        assert_eq!(parts.namelists[0].entries, [
            ("celldm(1)".to_string(), "10.26, 1.0, 1.633".to_string()),
            ("nat".to_string(), "2".to_string()),
        ]);
        let t = parse_qe(&si(", celldm = 10.26, 1.0, 1.633", "CELL_PARAMETERS", FCC_UNIT,
                             "ATOMIC_POSITIONS crystal", P)).unwrap();
        let b = 2.714679078854; // 0.5 × 10.26 Bohr, as in celldm_without_a_subscript_is_celldm_1
        assert!((t.first().unwrap().cell.as_ref().unwrap().matrix[(0, 1)] - b).abs() < 1e-6);

        // review of C1-16: commas inside a subscript, null values and a scalar given a list
        let entries = |text: &str| parse_qe_input_parts(text).unwrap().namelists.remove(0).entries;
        let kv = |k: &str, v: &str| (k.to_string(), v.to_string());
        assert_eq!(entries("&SYSTEM ecutwfc = 30, Hubbard_V(1,2,1) = 3.0 /"),
                   [kv("ecutwfc", "30"), kv("hubbard_v(1,2,1)", "3.0")]);
        assert_eq!(entries("&SYSTEM celldm = 10.26, , 1.633, nat = 2, /"),
                   [kv("celldm(1)", "10.26, , 1.633"), kv("nat", "2")]);
        assert_eq!(entries("&SYSTEM celldm = , 1.0 /"), [kv("celldm(1)", ", 1.0")]);
        // a null celldm(1) is not given: A sets alat
        let t = parse_qe(&si(", celldm = , 1.0, A = 5.43", "CELL_PARAMETERS", FCC_UNIT,
                             "ATOMIC_POSITIONS crystal", P)).unwrap();
        assert!((t.first().unwrap().cell.as_ref().unwrap().matrix[(0, 1)] - 2.715).abs() < 1e-9);
        let e = format!("{:#}", parse_qe(&si(", A = 5.43 1.0", "CELL_PARAMETERS", FCC_UNIT,
                                             "ATOMIC_POSITIONS crystal", P)).unwrap_err());
        assert!(e.contains("A takes one value"), "{e}");
    }

    /// `!` and `#` inside a quoted value are text, not a comment: the value used to be cut at
    /// them, and a quote left open swallowed the namelist's closing `/` (review 2026-11-13 C1-13).
    #[test]
    fn a_comment_mark_inside_quotes_is_text() {
        let text = "&CONTROL\n prefix = 'run#2', outdir = \"./tmp!x/\" ! a comment\n/\n";
        let parts = parse_qe_input_parts(text).unwrap();
        assert_eq!(parts.namelists[0].entries, [
            ("prefix".to_string(), "'run#2'".to_string()),
            ("outdir".to_string(), "\"./tmp!x/\"".to_string()),
        ]);
        // a string that spans lines keeps its marks on the later line too (review of C1-13)
        let parts = parse_qe_input_parts("&CONTROL\n title = 'first part\n second!part' ! c\n/\n").unwrap();
        assert_eq!(parts.namelists[0].entries,
                   [("title".to_string(), "'first part\nsecond!part'".to_string())]);
    }

    #[test]
    fn test_input_parts_round_trip() {
        let parts = parse_qe_input_parts(WATER_QE).unwrap();
        let names: Vec<&str> = parts.namelists.iter().map(|n| n.name.as_str()).collect();
        assert_eq!(names, ["control", "system", "electrons"]);
        assert_eq!(parts.namelists[0].entries[1], ("prefix".into(), "'water'".into()));
        assert!(!parts.cards.contains('&') && !parts.cards.contains("ibrav"),
                "卡片部分不应混入 namelist 行：{}", parts.cards);
        assert!(parts.cards.contains("K_POINTS {gamma}") && parts.cards.contains("ATOMIC_SPECIES"));

        // 写回再拆，namelist 逐条相同；拼回的整份输入读出的结构与原文相同
        let text = format!("{}{}", write_namelists(&parts.namelists), parts.cards);
        let again = parse_qe_input_parts(&text).unwrap();
        assert_eq!(again, parts, "写回再拆应得到同一份");
        let (a, b) = (parse_qe(WATER_QE).unwrap(), parse_qe(&text).unwrap());
        let (a, b) = (a.first().unwrap(), b.first().unwrap());
        assert_eq!(a.n_atoms(), b.n_atoms());
        assert!((a.atom(2).position - b.atom(2).position).norm() < 1e-12);
    }

    /// pw.x evaluates `1/4` or `sqrt(3)/2` in ATOMIC_POSITIONS; ferro does not, and says so
    /// (review 2026-11-13 C1-14)
    #[test]
    fn an_expression_in_a_card_is_an_error_saying_so() {
        let text = si("", "CELL_PARAMETERS bohr", FCC_BOHR, "ATOMIC_POSITIONS crystal",
                      "Si 0 0 0\nSi 1/4 sqrt(3)/2 0.25");
        let err = format!("{:#}", parse_qe(&text).unwrap_err());
        assert!(err.contains("arithmetic expressions"), "{err}");
    }

    #[test]
    fn test_card_options_that_must_fail() {
        let cases = [
            ("celldm 与 bohr 同时给", si(", celldm(1)=10.26", "CELL_PARAMETERS bohr", FCC_BOHR,
                                       "ATOMIC_POSITIONS crystal", P), "given twice"),
            ("crystal_sg", si("", "CELL_PARAMETERS bohr", FCC_BOHR, "ATOMIC_POSITIONS crystal_sg", P), "crystal_sg"),
            ("未知选项", si("", "CELL_PARAMETERS {bohrr}", FCC_BOHR, "ATOMIC_POSITIONS crystal", P), "unknown"),
            ("alat 胞缺 celldm", si("", "CELL_PARAMETERS alat", FCC_UNIT, "ATOMIC_POSITIONS crystal", P), "celldm"),
            ("celldm with a subscript range", si(", celldm(1:2)=10.26, 1.0", "CELL_PARAMETERS alat", FCC_UNIT,
                                                 "ATOMIC_POSITIONS crystal", P), "subscript range"),
            ("bare celldm with angstrom", si(", celldm=10.26", "CELL_PARAMETERS angstrom", FCC_ANG,
                                             "ATOMIC_POSITIONS crystal", P), "given twice"),
            ("坐标解析失败", si("", "CELL_PARAMETERS bohr", FCC_BOHR, "ATOMIC_POSITIONS crystal",
                               "Si 0 0 0\nSi 0.25 x 0.25"), "ATOMIC_POSITIONS line"),
            ("原子数与 nat 不符", si("", "CELL_PARAMETERS bohr", FCC_BOHR, "ATOMIC_POSITIONS crystal",
                                   "Si 0 0 0"), "nat = 2"),
            ("未声明的标签", si("", "CELL_PARAMETERS bohr", FCC_BOHR, "ATOMIC_POSITIONS crystal",
                               "Si 0 0 0\nSi1 0.25 0.25 0.25"), "not declared"),
            ("缺 ibrav", si("", "CELL_PARAMETERS bohr", FCC_BOHR, "ATOMIC_POSITIONS crystal", P)
                .replace("ibrav=0, ", ""), "ibrav missing"),
            ("缺 &SYSTEM", "ATOMIC_SPECIES\nSi 28.086 Si.upf\n".into(), "&SYSTEM namelist not found"),
            ("namelist 未闭合", si("", "CELL_PARAMETERS bohr", FCC_BOHR, "ATOMIC_POSITIONS crystal", P)
                .replace("\n/\n", "\n"), "not closed"),
        ];
        for (what, text, needle) in cases {
            let err = parse_qe(&text).expect_err(what);
            assert!(format!("{err:#}").contains(needle), "{what}：报错应含 {needle:?}，实际 {err:#}");
        }
    }

    #[test]
    fn test_crystal_coords() {
        let traj = read_qe_input(&tmp("bcc.qe", CRYSTAL_POS)).unwrap();
        let f = traj.first().unwrap();
        assert_eq!(f.n_atoms(), 2);
        // Fe at (0,0,0) should be at Cartesian (0,0,0)
        assert!(f.atom(0).position.norm() < 1e-6);
        // Fe at (0.5,0.5,0.5) fractional = (1.435,1.435,1.435) Cartesian
        assert!((f.atom(1).position.x - 1.435).abs() < 1e-3);
    }

    /// Every pw.x card ends the block before it; `HUBBARD` (QE >= 7.1) right after
    /// the positions used to be read as a fourth atom line.
    #[test]
    fn test_every_pw_x_card_ends_a_block() {
        for card in ["HUBBARD {ortho-atomic}\nU O-2p 1.0", "OCCUPATIONS\n1.0", "ATOMIC_VELOCITIES a.u\nO 0 0 0",
                     "ADDITIONAL_K_POINTS tpiba_b\n1", "SOLVENTS {1/cell}\nH2O 1.0 H2O.MOL"] {
            let text = WATER_QE.replace("H  0.000 -0.763 -0.477\n", &format!("H  0.000 -0.763 -0.477\n{card}\n"));
            let traj = parse_qe(&text).unwrap_or_else(|e| panic!("{card}: {e:#}"));
            assert_eq!(traj.first().unwrap().n_atoms(), 3, "{card}");
        }
    }
}
