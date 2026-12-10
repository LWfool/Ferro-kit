//! Writer for [`ferro_core::Table`] — the single exit point for every analysis result.
//!
//! Replaces the nine per-analysis `write_*` functions that used to live in
//! `ferro-analysis`. Analysis code now only builds a `Table`; deciding what the bytes
//! look like happens here.

use std::borrow::Cow;
use std::path::Path;
use ferro_core::Table;
use std::fs::File;
use std::io::{BufWriter, Write};
use anyhow::{bail, Context, Result};

/// Output container for a [`Table`].
///
/// `Csv` is the only format the analysis binaries emit. The enum exists so adding a
/// second container is a new match arm rather than a new call path through the CLI.
/// A one-variant enum was raised in the 2026-10-11 review; kept (user's call, 2026-10-19).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum TableFormat {
    #[default]
    Csv,
}

/// Writes `table` to `path`.
///
/// Layout: the metadata block first, one `# `-prefixed line each, then the header row
/// of column names, then the data. Missing numeric values render as empty fields
/// (see [`ferro_core::Column::cell`]), so `pandas.read_csv` reads them back as `NaN`.
///
/// The table is validated first — a ragged table fails before the file is created.
pub fn write_table(table: &Table, path: &Path, format: TableFormat) -> Result<()> {
    if let Err(e) = table.validate() {
        bail!("refusing to write {}: {e}", path.display());
    }
    match format {
        TableFormat::Csv => write_csv(table, path),
    }
}

fn write_csv(table: &Table, path: &Path) -> Result<()> {
    let path_ = path.display();
    let file = File::create(path).with_context(|| format!("cannot create {path_}"))?;
    let mut w = BufWriter::new(file);

    // A meta line holding a newline is written as several, each behind its own `#`
    // (review R2-6); `\r\n` and a lone `\r` break a line too (review 2026-11-22 D3-9)
    let lines = table.meta.iter().flat_map(|l| l.split('\n'))
        .flat_map(|l| l.strip_suffix('\r').unwrap_or(l).split('\r'));
    for line in lines {
        if line.is_empty() {
            writeln!(w, "#")?;
        } else {
            writeln!(w, "# {line}")?;
        }
    }

    write_record(&mut w, table.names())?;
    for row in 0..table.n_rows() {
        write_record(&mut w, table.cols.iter().map(|(_, c)| c.cell(row)))?;
    }

    w.flush()?;
    Ok(())
}

/// One CSV record: the fields escaped and written straight out, comma-separated. Every
/// analysis table goes through here, so no per-row Vec and join (review 2026-12-09 E3-4).
fn write_record<S: AsRef<str>>(w: &mut impl Write, fields: impl IntoIterator<Item = S>) -> Result<()> {
    for (i, field) in fields.into_iter().enumerate() {
        if i > 0 {
            w.write_all(b",")?;
        }
        w.write_all(escape(field.as_ref()).as_bytes())?;
    }
    writeln!(w)?;
    Ok(())
}

/// Quotes a field only when it would otherwise break the CSV structure.
///
/// Element symbols and site labels never need it; the escape exists so a stray comma
/// in a file name or a failure message cannot shift every following column. `#` is
/// quoted because the manual reads these files with `read_csv(comment="#")`, which
/// would cut the row there, and `\r` because it ends a line as `\n` does (review R2-5).
fn escape(s: &str) -> Cow<'_, str> {
    if s.contains([',', '"', '\n', '\r', '#']) {
        Cow::Owned(format!("\"{}\"", s.replace('"', "\"\"")))
    } else {
        Cow::Borrowed(s)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ferro_core::Table;

    fn tmp(name: &str) -> std::path::PathBuf {
        crate::testutil::tmp_path(name)
    }

    fn sample() -> Table {
        let mut t = Table::new();
        t.meta_line("ferro test")
            .meta_line("")
            .push_text("file", vec!["a".into(), "b".into()])
            .push_num("r", vec![1.0, f64::NAN]);
        t
    }

    #[test]
    fn test_csv_layout() {
        let p = tmp("ferro_table_layout.csv");
        write_table(&sample(), &p, TableFormat::Csv).unwrap();
        let s = std::fs::read_to_string(&p).unwrap();
        let lines: Vec<&str> = s.lines().collect();

        assert_eq!(lines[0], "# ferro test");
        assert_eq!(lines[1], "#", "an empty meta line is a bare #, no trailing space");
        assert_eq!(lines[2], "file,r", "the header follows the meta block");
        assert_eq!(lines[3], format!("a,{:.10e}", 1.0));
        assert_eq!(lines[4], "b,", "NaN is an empty field");
        let _ = std::fs::remove_file(&p);
    }

    #[test]
    fn test_ragged_table_is_refused_before_creating_file() {
        let p = tmp("ferro_table_ragged.csv");
        let _ = std::fs::remove_file(&p);
        let mut t = sample();
        t.push_num("bad", vec![1.0]);
        assert!(write_table(&t, &p, TableFormat::Csv).is_err());
        assert!(!std::path::Path::new(&p).exists(), "失败时不应留下半个文件");
    }

    #[test]
    fn test_comma_in_field_is_quoted() {
        let p = tmp("ferro_table_quote.csv");
        let mut t = Table::new();
        t.push_text("status", vec!["failed: pair 'P-O' missing, skipped".into()]);
        write_table(&t, &p, TableFormat::Csv).unwrap();
        let s = std::fs::read_to_string(&p).unwrap();
        assert!(s.lines().nth(1).unwrap().starts_with('"'));
        let _ = std::fs::remove_file(&p);
    }

    /// The manual reads these files with `read_csv(comment="#")`: an unquoted `#` cut the
    /// rest of the row off, and a bare `\r` ended it. A meta line holding a newline left its
    /// second half outside the comment block; a column name was never escaped at all.
    #[test]
    fn test_hash_carriage_return_and_newlines_cannot_break_the_layout() {
        let p = tmp("ferro_table_hash.csv");
        let mut t = Table::new();
        // a `\r` in a meta line breaks it as a newline does (review 2026-11-22 D3-9)
        t.meta_line("first\nsecond\r\nthird\rfourth")
            .push_text("a,b", vec!["run#2".into()])
            .push_text("c", vec!["x\ry".into()]);
        write_table(&t, &p, TableFormat::Csv).unwrap();
        let s = std::fs::read_to_string(&p).unwrap();
        assert_eq!(s, "# first\n# second\n# third\n# fourth\n\"a,b\",c\n\"run#2\",\"x\ry\"\n");
        let _ = std::fs::remove_file(&p);
    }
}
