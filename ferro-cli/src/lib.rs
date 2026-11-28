// The doc comments on the clap structs double as `--help` text, which is what users
// read: `[Å]` and `<suffix>` are right there, and escaping them for rustdoc would put
// the backslashes into `--help`.  Real links elsewhere in this crate lose the check too;
// that is the price of one text serving both readers.
#![allow(rustdoc::broken_intra_doc_links, rustdoc::invalid_html_tags)]

/// `println!` that drops a write error instead of panicking. When stdout is closed early
/// (`ferro info a.xyz | head -1`) every later write gets EPIPE; `println!` then panics with
/// exit code 101 before the products are written. The text on stdout is a progress log, and
/// the products are what the run is for, so the run goes on (review 2026-11-22 D6-2).
/// `clippy.toml` bans `println!` / `print!` so the panicking form does not creep back.
#[macro_export]
macro_rules! outln {
    ($($arg:tt)*) => {{
        use std::io::Write as _;
        let _ = writeln!(std::io::stdout(), $($arg)*);
    }};
}

/// `print!` that drops a write error; see [`outln!`].
#[macro_export]
macro_rules! out {
    ($($arg:tt)*) => {{
        use std::io::Write as _;
        let _ = write!(std::io::stdout(), $($arg)*);
    }};
}

pub mod args;
pub mod batch;
pub mod cmd;
pub mod doc;
pub mod help;
pub mod io_dispatch;
pub mod outpath;
pub mod report;
