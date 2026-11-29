// The doc comments on the clap structs double as `--help` text, which is what users
// read: `[Å]` and `<suffix>` are right there, and escaping them for rustdoc would put
// the backslashes into `--help`.  Real links elsewhere in this crate lose the check too;
// that is the price of one text serving both readers.
#![allow(rustdoc::broken_intra_doc_links, rustdoc::invalid_html_tags)]

/// Writes one piece of screen output; behind [`outln!`], [`out!`], [`errln!`] and [`err!`].
///
/// `println!` / `eprintln!` panic when the reader of the stream has gone (`ferro info a.xyz |
/// head -1`, also `2>&1 | head`): exit code 101 before the products are written. The screen
/// text is a log, and the products are what the run is for, so a reader that has gone only
/// stops the output on that stream; the run goes on, and later writes to it are skipped
/// before anything is formatted. Gone is a closed pipe (EPIPE) or a terminal hung up under
/// a run left going after the ssh session closed (EIO, ENXIO; Unix only, where the numbers mean
/// that). The hung-up case counts only for a stream that was a terminal when the run began
/// ([`check_terminals`], called first thing in `main`, and again by the first write here):
/// both streams are checked then, since a hung-up terminal may no longer answer, and stderr
/// may first be written long after the ssh session closed. A failing disk under
/// `> info.txt` also gives EIO. Any other write error (a full disk under `> info.txt`) still
/// panics, as `println!` did: stdout may be the result there,
/// and a cut-short file must not end with exit code 0 (review 2026-11-22 D6-2). `clippy.toml`
/// bans the std macros.
#[doc(hidden)]
pub fn write_screen(to_stderr: bool, args: std::fmt::Arguments) {
    use std::io::Write as _;
    use std::sync::atomic::{AtomicBool, Ordering};
    static CLOSED: [AtomicBool; 2] = [AtomicBool::new(false), AtomicBool::new(false)];
    let closed = &CLOSED[to_stderr as usize];
    if closed.load(Ordering::Relaxed) {
        return;
    }
    let terminal = check_terminals()[to_stderr as usize];
    let written = if to_stderr {
        std::io::stderr().write_fmt(args)
    } else {
        std::io::stdout().write_fmt(args)
    };
    match written {
        Ok(()) => {}
        // EIO 5 and ENXIO 6 have these numbers on Linux and macOS alike; on Windows 5 and 6
        // are access denied and an invalid handle
        Err(e) if e.kind() == std::io::ErrorKind::BrokenPipe
            || (cfg!(unix) && terminal && matches!(e.raw_os_error(), Some(5 | 6))) =>
        {
            closed.store(true, Ordering::Relaxed)
        }
        Err(e) => panic!("failed printing to {}: {e}", if to_stderr { "stderr" } else { "stdout" }),
    }
}

/// Whether stdout and stderr are terminals, checked once for both at the first call; see
/// [`write_screen`].
#[doc(hidden)]
pub fn check_terminals() -> [bool; 2] {
    use std::io::IsTerminal as _;
    static TERMINAL: std::sync::OnceLock<[bool; 2]> = std::sync::OnceLock::new();
    *TERMINAL.get_or_init(|| [std::io::stdout().is_terminal(), std::io::stderr().is_terminal()])
}

/// `println!` that outlives a closed stdout; see [`write_screen`].
#[macro_export]
macro_rules! outln {
    () => { $crate::write_screen(false, format_args!("\n")) };
    ($($arg:tt)*) => { $crate::write_screen(false, format_args!("{}\n", format_args!($($arg)*))) };
}

/// `print!` that outlives a closed stdout; see [`write_screen`].
#[macro_export]
macro_rules! out {
    ($($arg:tt)*) => { $crate::write_screen(false, format_args!($($arg)*)) };
}

/// `eprintln!` that outlives a closed stderr; see [`write_screen`].
#[macro_export]
macro_rules! errln {
    () => { $crate::write_screen(true, format_args!("\n")) };
    ($($arg:tt)*) => { $crate::write_screen(true, format_args!("{}\n", format_args!($($arg)*))) };
}

/// `eprint!` that outlives a closed stderr; see [`write_screen`].
#[macro_export]
macro_rules! err {
    ($($arg:tt)*) => { $crate::write_screen(true, format_args!($($arg)*)) };
}

pub mod args;
pub mod batch;
pub mod cmd;
pub mod doc;
pub mod help;
pub mod io_dispatch;
pub mod outpath;
pub mod report;
