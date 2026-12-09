//! Every message ferro prints outside its products: one line on stderr,
//! `<source>[:<line>]: <category>: <message>`, Python's warning layout.
//!
//! The source is the input path as the user typed it, or [`PROGRAM`] for a message
//! about no file in particular. The categories are `FerroNote` (worth knowing),
//! `FerroWarning` (may be wrong) and `FerroError` (failed). stdout carries results
//! and progress only, so a pipe or a redirect never mixes the two.
//!
//! ferro-py renders the same layout in Python (`ferro/cli.py`, `_show_warning`): two
//! implementations of one format, too small to share across the language boundary.

use std::fmt::Display;
use std::path::Path;
use std::sync::Mutex;

use ferro_io::{Level, Notice};

/// The source of a message about no file in particular.
pub const PROGRAM: &str = "ferro";

/// Messages kept back by [`hold`] until [`release`]; `None` prints at once.
static HELD: Mutex<Option<Vec<String>>> = Mutex::new(None);

fn emit(source: &dyn Display, line: Option<usize>, category: &str, message: &dyn Display) {
    let text = match line {
        Some(n) => format!("{source}:{n}: {category}: {message}"),
        None => format!("{source}: {category}: {message}"),
    };
    match HELD.lock().unwrap().as_mut() {
        Some(held) => held.push(text),
        None => errln!("{text}"),
    }
}

/// Keeps every message back until [`release`], so none breaks into a progress bar.
///
/// Process-wide: a unit test that calls `run_collect` with stdout on a terminal also holds
/// the messages of tests running beside it, which come out reordered. Test output only.
pub fn hold() {
    *HELD.lock().unwrap() = Some(Vec::new());
}

/// Prints the messages kept back, in the order they came; later ones print at once.
pub fn release() {
    let held = HELD.lock().unwrap().take();
    for text in held.into_iter().flatten() {
        errln!("{text}");
    }
}

pub fn note(source: impl Display, message: impl Display) {
    emit(&source, None, &Level::Note.to_string(), &message);
}

pub fn warn(source: impl Display, message: impl Display) {
    emit(&source, None, &Level::Warning.to_string(), &message);
}

pub fn error(source: impl Display, message: impl Display) {
    emit(&source, None, "FerroError", &message);
}

/// What a reader noticed about `path`.
pub fn notices(path: &Path, notices: &[Notice]) {
    for n in notices {
        emit(&path.display(), n.line, &n.level.to_string(), &n.message);
    }
}
