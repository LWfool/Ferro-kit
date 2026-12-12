//! Helpers shared by two or more readers.

use std::borrow::Cow;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

use anyhow::{anyhow, ensure, Context, Result};

/// The first atom of `frame` whose position is not finite. A `nan` / `inf` coordinate
/// parses as a number in every text format; the cell is refused for it, so the positions
/// are too (review 2026-11-13 C1-12)
pub(crate) fn first_non_finite(frame: &ferro_core::Frame) -> Option<usize> {
    frame.positions().iter().position(|p| !p.iter().all(|x| x.is_finite()))
}

/// A frame of `atoms` (`(element, label)`, in order) at `positions`, one per atom. When
/// `prev` (the frame read before) holds the same atoms, the frame shares its site table
/// and no `String` is allocated; otherwise the table is built. Every other field is left
/// for the caller. Multi-frame readers used to build the table every frame only for
/// `Trajectory::add_frame` to drop it (review 2026-12-10 F2-1).
pub(crate) fn frame_on_prev_sites<'a>(
    prev: Option<&ferro_core::Frame>,
    atoms: impl ExactSizeIterator<Item = (&'a str, Option<&'a str>)> + Clone,
    positions: Vec<nalgebra::Vector3<f64>>,
) -> ferro_core::Frame {
    if let Some(prev) = prev.filter(|p| p.has_sites(atoms.clone())) {
        return ferro_core::Frame::on_sites_of(prev, positions).expect("the caller gives one position per atom");
    }
    assert_eq!(atoms.len(), positions.len(), "the caller gives one position per atom");
    let mut frame = ferro_core::Frame::new();
    frame.set_atoms(atoms.zip(positions).map(|((element, label), p)| {
        let mut atom = ferro_core::Atom::new(element, p);
        atom.label = label.map(str::to_string);
        atom
    }));
    frame
}

/// Refuses the first frame holding a `nan` / `inf` coordinate, naming the frame and atom
/// (both 0-based). Program outputs drop such a frame instead (`read_aimd_as`).
pub(crate) fn check_finite<'a>(
    frames: impl IntoIterator<Item = &'a ferro_core::Frame>,
    path: &Path,
) -> Result<()> {
    frames.into_iter().enumerate().try_for_each(|(k, f)| check_frame_finite(f, k, path))
}

/// [`check_finite`] for frame `k` alone, as `read_each` checks each frame it hands on.
pub(crate) fn check_frame_finite(frame: &ferro_core::Frame, k: usize, path: &Path) -> Result<()> {
    if let Some(i) = first_non_finite(frame) {
        let p = frame.positions()[i];
        anyhow::bail!("{}: frame {k}, atom {i} (both 0-based): position ({}, {}, {}) is not finite",
            path.display(), p.x, p.y, p.z);
    }
    Ok(())
}

/// Where a multi-frame text reader (xyz, extxyz, LAMMPS dump) puts its frames: a
/// [`ferro_core::Trajectory`] for a whole read, or `read_each`'s sink, which keeps one frame.
pub(crate) trait FrameSink {
    /// Frames taken so far
    fn n_frames(&self) -> usize;
    /// The frame read before, whose site table the next one may share
    fn last(&self) -> Option<&ferro_core::Frame>;
    fn push(&mut self, frame: ferro_core::Frame) -> Result<()>;
    fn metadata_mut(&mut self) -> &mut ferro_core::TrajectoryMetadata;
}

impl FrameSink for ferro_core::Trajectory {
    fn n_frames(&self) -> usize {
        ferro_core::Trajectory::n_frames(self)
    }
    fn last(&self) -> Option<&ferro_core::Frame> {
        self.frames.last()
    }
    fn push(&mut self, frame: ferro_core::Frame) -> Result<()> {
        self.add_frame(frame);
        Ok(())
    }
    fn metadata_mut(&mut self) -> &mut ferro_core::TrajectoryMetadata {
        &mut self.metadata
    }
}

/// The leading floats of `line`, stopping at the first token that is not a number.
///
/// **Stopping** is the point: header lines carry a trailing comment or label that must not
/// abort the parse.  `readers/vasp_outcar.rs` needs the opposite (skip non-numbers and keep
/// going, for the `in kB` label at the *start* of a line) and therefore keeps its own —
/// merging the two would silently change how both parse.
pub(crate) fn floats(line: &str, min: usize) -> Result<Vec<f64>> {
    let v: Vec<f64> = line
        .split_whitespace()
        .map_while(|s| s.parse::<f64>().ok())
        .collect();
    ensure!(v.len() >= min, "expected ≥{min} floats on line {line:?}, got {}", v.len());
    Ok(v)
}

/// A file ending inside its last frame is an MD run cut off: that frame is dropped with a
/// warning and the frames before it stand. When it was the only frame nothing is left, and
/// reading on would hand back an empty trajectory with no error, so that is an error.
/// Shared by the xyz, extxyz, PDB and LAMMPS dump readers; `line` is the line the dropped
/// frame starts on (review 2026-11-06 A2-16).
pub(crate) fn drop_truncated(warnings: &mut Vec<crate::Notice>, k: usize, line: usize, why: &str) -> Result<()> {
    ensure!(k > 0, "the only frame (line {line}) is incomplete: {why}");
    warnings.push(crate::Notice::warning(Some(line), format!("last frame (frame {k}) is incomplete and was dropped: {why}")));
    Ok(())
}

/// A species column entry: an element symbol, kept as written once [`check_symbol_case`] passes,
/// or an atomic number, which becomes its symbol (as ASE reads both). `8` used to be the element
/// name. Shared by the xyz and extxyz readers; extxyz's `Z` column, a number by definition, does
/// not come here.
pub(crate) fn species_element(token: &str) -> Result<String> {
    // Any integer is a number: past u8 (`300`) or negative (`-1`) it used to fall through
    // and pass as an element named so (review 2026-12-10 F2-G7)
    match token.parse::<i64>() {
        Ok(z) => Ok(u8::try_from(z).ok().and_then(ferro_core::data::elements::by_number)
            .ok_or_else(|| anyhow!("no element has atomic number {z}"))?
            .symbol.to_string()),
        Err(_) => {
            check_symbol_case(token)?;
            Ok(token.to_string())
        }
    }
}

/// Refuses an element written out of symbol case (`FE`, `fe`): the formats that keep the
/// element as written would read `FE` and `Fe` as two elements. Only the leading letters are
/// looked at, so a label such as `Ow` or `Fe1` passes; no lookup in the element table.
/// Shared by the xyz / extxyz, POSCAR, LAMMPS dump and DeePMD readers (review 2026-11-22 D2-2)
pub(crate) fn check_symbol_case(element: &str) -> Result<()> {
    let fixed = symbol_case(element);
    ensure!(fixed == element, "element {element:?} is not written in symbol case; write {fixed:?}");
    Ok(())
}

/// `element` with its leading letters in symbol case and the rest as written: `FE` -> `Fe`,
/// `fe2` -> `Fe2`, `FE_a` -> `Fe_a`; borrowed when already so. The writers of the formats whose
/// readers run [`check_symbol_case`] write this, so what ferro writes it reads back.
pub(crate) fn symbol_case(element: &str) -> Cow<'_, str> {
    let n = element.find(|c: char| !c.is_alphabetic()).unwrap_or(element.len());
    let (head, rest) = element.split_at(n);
    let mut cs = head.chars();
    if cs.next().is_none_or(char::is_uppercase) && cs.all(char::is_lowercase) {
        return Cow::Borrowed(element);
    }
    Cow::Owned(capitalize_symbol(head) + rest)
}

/// The element a site label names: its leading letters, capitalised as a symbol
/// (`fe2` -> `Fe`, `O1` -> `O`, `CA` -> `Ca`); `X` when it starts with no letter.
///
/// Not checked against the element table — the callers keep a label such as `Ow`
/// as written and leave validation to the analyses. Shared by the CP2K input, QE
/// input / output and CIF readers.
pub(crate) fn element_from_label(label: &str) -> String {
    let letters = &label[..label.find(|c: char| !c.is_alphabetic()).unwrap_or(label.len())];
    if letters.is_empty() { "X".to_string() } else { capitalize_symbol(letters) }
}

/// An element symbol in the case the element table uses: `FE` / `fe` → `Fe`. Shared by
/// [`element_from_label`], [`symbol_case`] and the PDB and LAMMPS data readers (scan B, one case rule).
pub(crate) fn capitalize_symbol(s: &str) -> String {
    let mut ch = s.chars();
    match ch.next() {
        None => String::new(),
        Some(first) => first.to_uppercase().chain(ch.flat_map(char::to_lowercase)).collect(),
    }
}

/// Reads a whole text file.
///
/// Bytes that are not UTF-8 are an error naming the file, line and column of the
/// first one (review C-8): a parse past them would be guessing, and "cannot open"
/// for a file that opened fine sends the user looking for the wrong problem.
pub(crate) fn read_text(path: &Path) -> Result<String> {
    let bytes = std::fs::read(path).with_context(|| format!("cannot open {}", path.display()))?;
    String::from_utf8(bytes).map_err(|e| {
        let at = e.utf8_error().valid_up_to();
        let b = e.as_bytes();
        let line_start = b[..at].iter().rposition(|&c| c == b'\n').map_or(0, |p| p + 1);
        let line = 1 + b[..at].iter().filter(|&&c| c == b'\n').count();
        not_utf8(path, line, at - line_start + 1, b[at])
    })
}

/// The lines of a text file, read one at a time, ending as `str::lines` ends them
/// (`\n` or `\r\n` removed). A line that is not UTF-8 is the same error as in
/// [`read_text`], so the streaming readers report the same position.
pub(crate) fn text_lines(path: &Path) -> Result<TextLines> {
    let file = std::fs::File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    Ok(TextLines { reader: BufReader::with_capacity(1 << 16, file), path: path.to_path_buf(), n: 0, width: 0 })
}

pub(crate) struct TextLines {
    reader: BufReader<std::fs::File>,
    path: PathBuf,
    n: usize,
    /// Length of the previous line: sizing the next buffer from it saves the
    /// reallocations that dominate reading many short lines
    width: usize,
}

impl Iterator for TextLines {
    type Item = Result<String>;

    fn next(&mut self) -> Option<Result<String>> {
        let mut buf = Vec::with_capacity(self.width + 8);
        match self.reader.read_until(b'\n', &mut buf) {
            Ok(0) => return None,
            Ok(_) => {}
            Err(e) => return Some(Err(anyhow::Error::new(e).context(format!("reading {}", self.path.display())))),
        }
        self.n += 1;
        self.width = buf.len();
        if buf.last() == Some(&b'\n') {
            buf.pop();
            if buf.last() == Some(&b'\r') {
                buf.pop();
            }
        }
        Some(String::from_utf8(buf).map_err(|e| {
            let at = e.utf8_error().valid_up_to();
            not_utf8(&self.path, self.n, at + 1, e.as_bytes()[at])
        }))
    }
}

fn not_utf8(path: &Path, line: usize, column: usize, byte: u8) -> anyhow::Error {
    anyhow!(
        "{}: line {line}, column {column}: byte 0x{byte:02x} is not UTF-8 text \
         (a binary file, or another program's output mixed into this one?)",
        path.display()
    )
}

/// Parses a number, also in the Fortran form that drops the `E` of a three-digit
/// exponent (`0.1234-100` = 0.1234E-100). VASP's CHGCAR writes these for the tiny
/// densities in a vacuum region; Gaussian-style cube files can too.
pub(crate) fn parse_fortran_float(tok: &str) -> Result<f64> {
    if let Ok(v) = tok.parse::<f64>() {
        return Ok(v);
    }
    // An `E` goes before the last sign past position 0; an `E`/`e` already before it is a bad value
    let split = tok.rfind(['+', '-']).filter(|&i| i > 0 && !tok[..i].contains(['E', 'e']));
    split
        .and_then(|i| format!("{}E{}", &tok[..i], &tok[i..]).parse::<f64>().ok())
        .ok_or_else(|| anyhow::anyhow!("not a number"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_frame_takes_the_previous_site_table_only_when_its_atoms_are_the_same() {
        use nalgebra::Vector3;
        let p = |n: usize| vec![Vector3::new(1.0, 2.0, 3.0); n];
        let atoms = [("O", Some("O_b")), ("P", None)];
        let first = frame_on_prev_sites(None, atoms.into_iter(), p(2));
        assert_eq!((first.element(0), first.atom(0).label, first.atom(1).label), ("O", Some("O_b"), None));
        assert_eq!(first.positions(), p(2).as_slice());

        let same = frame_on_prev_sites(Some(&first), atoms.into_iter(), p(2));
        assert!(same.shares_sites_with(&first));
        for other in [[("O", None), ("P", None)], [("P", None), ("O", Some("O_b"))]] {
            let f = frame_on_prev_sites(Some(&first), other.into_iter(), p(2));
            assert!(!f.shares_sites_with(&first), "{other:?}");
            assert_eq!((f.element(0), f.atom(0).label), other[0], "built from its own atoms");
        }
        let longer = frame_on_prev_sites(Some(&first), [("O", Some("O_b")), ("P", None), ("P", None)].into_iter(), p(3));
        assert_eq!(longer.n_atoms(), 3);
    }

    /// `FE` / `fe` would be a second element next to `Fe` in the formats that keep the element
    /// as written; labels in symbol case still pass (review 2026-11-22 D2-2)
    #[test]
    fn an_element_out_of_symbol_case_is_refused_by_every_reader_that_keeps_it() {
        use crate::testutil::{fresh_dir, write_tmp};
        for ok in ["Fe", "O", "Ow", "Fe1", "X", "X3", "O_b_P_P"] {
            check_symbol_case(ok).unwrap_or_else(|e| panic!("{ok}: {e}"));
        }
        for (bad, fixed) in [("FE", "Fe"), ("fe", "Fe"), ("OW", "Ow"), ("fE2", "Fe2"), ("FE_a", "Fe_a")] {
            let e = check_symbol_case(bad).unwrap_err().to_string();
            assert!(e.contains(&format!("write {fixed:?}")), "{bad}: {e}");
        }

        let errs = [
            crate::readers::read_xyz(&write_tmp("case.xyz", "1\n\nFE 0 0 0\n")).unwrap_err(),
            crate::readers::read_extxyz(&write_tmp("case.extxyz",
                "1\nLattice=\"5 0 0 0 5 0 0 0 5\" Properties=species:S:1:pos:R:3\nfe 0 0 0\n")).unwrap_err(),
            crate::readers::read_poscar(&write_tmp("case_POSCAR",
                "x\n1.0\n5 0 0\n0 5 0\n0 0 5\nFE\n1\nDirect\n0 0 0\n")).unwrap_err(),
            crate::readers::read_lammps_dump(&write_tmp("case.dump",
                "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\nITEM: BOX BOUNDS pp pp pp\n0 5\n0 5\n0 5\n\
                 ITEM: ATOMS id type element x y z\n1 1 FE 0 0 0\n"), Some(crate::LammpsUnits::Metal)).unwrap_err(),
            {
                let d = fresh_dir("case_deepmd");
                std::fs::create_dir_all(d.join("set.000")).unwrap();
                std::fs::write(d.join("type.raw"), "0\n").unwrap();
                std::fs::write(d.join("type_map.raw"), "FE\n").unwrap();
                ndarray_npy::write_npy(d.join("set.000/coord.npy"), &ndarray::Array2::<f64>::zeros((1, 3))).unwrap();
                crate::readers::read_deepmd_npy(&d).unwrap_err()
            },
        ];
        for e in errs {
            assert!(format!("{e:#}").contains("not written in symbol case"), "{e:#}");
        }
    }

    /// A dump's typelabel column holds force-field types (GAFF `c3` / `hc`), read as written;
    /// a bad element column names its atom line. DeePMD checks only the types type.raw uses
    /// and names dpdata's `TYPE_n` placeholder (review of 30a3cd6)
    #[test]
    fn symbol_case_spares_typelabels_and_unused_types() {
        use crate::testutil::{fresh_dir, write_tmp};
        let head = "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\nITEM: BOX BOUNDS pp pp pp\n0 5\n0 5\n0 5\n";
        let t = crate::readers::read_lammps_dump(&write_tmp("tl.dump", &format!(
            "{head}ITEM: ATOMS id type typelabel x y z\n1 1 c3 0 0 0\n2 2 hc 1 0 0\n")),
            Some(crate::LammpsUnits::Metal)).unwrap().0;
        assert_eq!(t.frames[0].atom(0).element, "c3");
        let e = crate::readers::read_lammps_dump(&write_tmp("el.dump", &format!(
            "{head}ITEM: ATOMS id type element x y z\n1 1 Fe 0 0 0\n2 1 fe2 1 0 0\n")),
            Some(crate::LammpsUnits::Metal)).unwrap_err();
        assert!(format!("{e:#}").contains("atom line 2 of 2") && format!("{e:#}").contains("write \"Fe2\""), "{e:#}");

        let deepmd = |name: &str, map: &str| {
            let d = fresh_dir(name);
            std::fs::create_dir_all(d.join("set.000")).unwrap();
            std::fs::write(d.join("type.raw"), "1\n").unwrap();
            std::fs::write(d.join("type_map.raw"), map).unwrap();
            ndarray_npy::write_npy(d.join("set.000/coord.npy"), &ndarray::Array2::<f64>::zeros((1, 3))).unwrap();
            crate::readers::read_deepmd_npy(&d)
        };
        assert_eq!(deepmd("unused_type", "FE\nO\n").unwrap().0.frames[0].atom(0).element, "O");
        let e = deepmd("dpdata_placeholder", "TYPE_0\nTYPE_1\n").unwrap_err();
        assert!(format!("{e:#}").contains("dpdata's placeholder"), "{e:#}");
    }

    /// One bad byte is an error at its own line and column, from both the whole-file
    /// and the line-by-line path; good text reads unchanged, `\r\n` included.
    #[test]
    fn non_utf8_names_the_line_and_column() {
        let path = crate::testutil::tmp_path("ferro_util_not_utf8.txt");
        std::fs::write(&path, b"first\r\nsec\xffond\nthird\n").unwrap();
        for err in [
            read_text(&path).unwrap_err(),
            text_lines(&path).unwrap().collect::<Result<Vec<_>>>().unwrap_err(),
        ] {
            let msg = err.to_string();
            assert!(msg.contains("line 2, column 4: byte 0xff"), "{msg}");
        }

        std::fs::write(&path, "a\r\nb\nc").unwrap();
        assert_eq!(read_text(&path).unwrap().lines().collect::<Vec<_>>(), ["a", "b", "c"]);
        assert_eq!(text_lines(&path).unwrap().collect::<Result<Vec<_>>>().unwrap(), ["a", "b", "c"]);
        let _ = std::fs::remove_file(&path);

        let missing = read_text(Path::new("/no/such/ferro/file")).unwrap_err().to_string();
        assert!(missing.starts_with("cannot open"), "{missing}");
    }

    #[test]
    fn element_from_label_takes_the_leading_letters() {
        for (label, want) in [("Fe1a", "Fe"), ("H12", "H"), ("CA", "Ca"), ("fe2", "Fe"),
                              ("O", "O"), ("Ow", "Ow"), ("1O", "X"), ("", "X")] {
            assert_eq!(element_from_label(label), want, "{label}");
        }
    }
}
