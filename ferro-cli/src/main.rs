//! `ferro` — the single entry point.
//!
//! One binary, subcommands grouped by what they produce. Not separate front-ends: a
//! future script/REPL session (`read` → `gr` → `sq` without re-reading) needs every
//! command in one process, and separate binaries would duplicate each command surface.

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
fn write_screen(to_stderr: bool, args: std::fmt::Arguments) {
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
fn check_terminals() -> [bool; 2] {
    use std::io::IsTerminal as _;
    static TERMINAL: std::sync::OnceLock<[bool; 2]> = std::sync::OnceLock::new();
    *TERMINAL.get_or_init(|| [std::io::stdout().is_terminal(), std::io::stderr().is_terminal()])
}

/// `println!` that outlives a closed stdout; see [`write_screen`].
macro_rules! outln {
    () => { $crate::write_screen(false, format_args!("\n")) };
    ($($arg:tt)*) => { $crate::write_screen(false, format_args!("{}\n", format_args!($($arg)*))) };
}

/// `print!` that outlives a closed stdout; see [`write_screen`].
macro_rules! out {
    ($($arg:tt)*) => { $crate::write_screen(false, format_args!($($arg)*)) };
}

/// `eprintln!` that outlives a closed stderr; see [`write_screen`].
macro_rules! errln {
    () => { $crate::write_screen(true, format_args!("\n")) };
    ($($arg:tt)*) => { $crate::write_screen(true, format_args!("{}\n", format_args!($($arg)*))) };
}

/// `eprint!` that outlives a closed stderr; see [`write_screen`].
macro_rules! err {
    ($($arg:tt)*) => { $crate::write_screen(true, format_args!($($arg)*)) };
}

mod args;
mod batch;
mod cmd;
mod doc;
mod help;
mod io_dispatch;
mod outpath;
mod report;

use anyhow::Result;
use clap::{error::ErrorKind, CommandFactory, FromArgMatches, Parser, Subcommand};


#[derive(Parser)]
#[command(
    name = "ferro",
    version,
    // -V 保持一行供脚本解析；--version 加上 build.rs 导出的构建信息
    long_version = concat!(
        env!("CARGO_PKG_VERSION"),
        "\ncommit:   ", env!("FERRO_BUILD_COMMIT"),
        "\nbuilt:    ", env!("FERRO_BUILD_DATE"),
        "\nprofile:  ", env!("FERRO_BUILD_PROFILE"),
        "\ntarget:   ", env!("FERRO_BUILD_TARGET"),
        "\nrustc:    ", env!("FERRO_BUILD_RUSTC"),
        "\nfeatures: ", env!("FERRO_BUILD_FEATURES"),
    ),
    about = "Computational chemistry toolkit for periodic systems",
    disable_help_subcommand = true,
    arg_required_else_help = false,
)]
struct Cli {
    #[command(subcommand)]
    command: Option<Command>,
}

#[derive(Subcommand)]
enum Command {
    /// Trajectory analyses — one stacked CSV per run (gr, sq, msd, angle, vacf, ...)
    Traj {
        #[command(subcommand)]
        cmd: cmd::traj::TrajCmd,
    },
    /// Spatial maps — one .cube grid file per input (density, sdf, ...)
    Map {
        #[command(subcommand)]
        cmd: cmd::map::MapCmd,
    },
    /// Glass network topology — Qn speciation, ligand types, coordination numbers
    Net(cmd::net::NetCmd),
    /// Bader charge partitioning from CHGCAR or cube
    Bader(cmd::bader::BaderCmd),
    /// Convert between structure/trajectory formats
    Convert(cmd::convert::ConvertCmd),
    /// Print structure / trajectory information
    Info(cmd::info::InfoCmd),
    /// Make structures: supercells, vacuum layers, stacked pairs, mixed boxes
    Build {
        #[command(subcommand)]
        cmd: cmd::build::BuildCmd,
    },
    /// Build machine-learning training sets from AIMD output
    Dataset {
        #[command(subcommand)]
        cmd: cmd::dataset::DatasetCmd,
    },
    /// Read the user manual (`ferro doc` lists the topics)
    Doc {
        /// Topic, named after the subcommand: `dataset filter`, `traj gr`, `net`
        #[arg(value_name = "TOPIC", num_args = 0..)]
        topic: Vec<String>,
    },
}

fn main() {
    // Before a terminal can hang up under a long run (see write_screen)
    check_terminals();
    // One line in the shared layout, instead of anyhow's `Error:` and `Caused by:` block; exit code 1 as before
    let mut suffix = true;
    let result = run(&mut suffix);
    // A product replaced is said out loud, also when the run failed after writing it
    crate::outpath::report_overwritten(suffix);
    match result {
        Err(e) => {
            report::error(report::PROGRAM, format!("{e:#}"));
            std::process::exit(1);
        }
        // A non-zero exit code, or `ferro traj gr ... && next-step` in a shell takes failures
        // in a batch for success. It does not say which file holds the reasons: only the csv
        // of an analysis has an `[inputs]` block, and dataset products are directories. Each
        // SKIP line has given its reason; this line only explains the exit code, and pointing
        // to the wrong place is worse than pointing nowhere
        Ok(failures) if failures > 0 => {
            report::error(report::PROGRAM, format!("{failures} failure(s); see the messages above"));
            std::process::exit(1);
        }
        Ok(_) => {}
    }
}

/// Lets every value-taking option take a negative number (`--dr -1`, `--refine -2`), so the
/// range check that knows the option reports it. clap otherwise reads `-1` as an unknown
/// short option, "unexpected argument '-1'" with no option named, and `--refine -2` (a valid
/// value) could not be typed with a space (review 2026-11-13 C5-7). clap 4 has the switch
/// per argument only; no ferro option has a digit as its short name, so nothing is shadowed.
/// Options taking at most one value or a fixed count only: one taking a list (`-i A B`) would
/// read a stray `-5` as one more input and fail on it as a file, not as a usage error. An
/// optional single value (`--oo-min [DMIN]`) cannot swallow a second one, so it counts.
fn allow_negative_values(cmd: clap::Command) -> clap::Command {
    cmd.mut_args(|a| {
        let fixed = a.get_num_args().is_none_or(|n| n.max_values() <= 1 || n.min_values() == n.max_values());
        if a.get_action().takes_values() && fixed { a.allow_negative_numbers(true) } else { a }
    })
    .mut_subcommands(allow_negative_values)
}

/// Every subcommand but `doc` (which lists its topics bare) stops at its name alone, for the
/// page main prints instead of running it.
fn bare_shows_page(cmd: clap::Command) -> clap::Command {
    cmd.mut_subcommands(|sub| {
        if sub.get_name() == "doc" { sub } else { bare_shows_page(sub.arg_required_else_help(true)) }
    })
}

/// The number of inputs that failed. `suffix` is set once the command is known: whether it
/// takes `-s`, for the overwrite note main prints whether or not the run fails (review
/// 2026-12-10 F6-7: main read argv again for it).
fn run(suffix: &mut bool) -> Result<usize> {
    // `--P-O=2.3` 这类 cutoff 的元素对写在**参数名**里，clap 无法建模，
    // 所以在解析前先从 argv 剥离，剩下的交给 clap（只有 `net` 用得到）
    // args_os: std::env::args panics on an argument that is not UTF-8 (review 2026-12-10 F6-1)
    let argv: Vec<std::ffi::OsString> = std::env::args_os().collect();
    let (pair_args, clap_argv) = cmd::net::split_pair_args(&argv);

    let mut clap_cmd = bare_shows_page(allow_negative_values(Cli::command()));
    let matches = match clap_cmd.try_get_matches_from_mut(clap_argv) {
        Ok(m) => m,
        // The command name alone asks for its page (`ferro traj gr`, `ferro traj`): clap's
        // arg_required_else_help (set by bare_shows_page) stops it there, so the argv after the
        // program name is the subcommand path. Options without an input are clap's missing
        // `--input` error, exit code 2 (review 2026-12-10 F6-3, D7)
        Err(e) if e.kind() == ErrorKind::DisplayHelpOnMissingArgumentOrSubcommand => {
            // The path is the subcommand names clap knows, walked from the front of argv. Anything
            // after them (a stray `--`, which clap counts as no argument, or the `--P-O=2.3`
            // pairs taken out before clap) is options without an input: an error, not a page
            let mut path: Vec<String> = Vec::new();
            let mut at = &clap_cmd;
            for arg in &argv[1..] {
                let Some(sub) = arg.to_str().and_then(|name| at.find_subcommand(name)) else { break };
                path.push(sub.get_name().to_string());
                at = sub;
            }
            if argv.len() - 1 > path.len() {
                let mut at = &mut clap_cmd;
                for name in &path {
                    at = at.find_subcommand_mut(name).expect("walked above");
                }
                at.error(ErrorKind::MissingRequiredArgument, "options were given but no input").exit();
            }
            let path: Vec<&str> = path.iter().map(String::as_str).collect();
            match path.as_slice() {
                ["traj"] => help::print_traj_overview(),
                ["map"] => help::print_map_overview(),
                ["build"] => help::print_build_overview(),
                ["dataset"] => help::print_dataset_overview(),
                // The one table of pages (review 2026-12-10 F6-4)
                leaf => help::show_page(leaf),
            }
            return Ok(0);
        }
        Err(e) => e.exit(),
    };
    let cli = Cli::from_arg_matches(&matches).unwrap_or_else(|e| e.format(&mut clap_cmd).exit());

    let Some(command) = cli.command else {
        help::print_overview();
        return Ok(0);
    };
    *suffix = !matches!(command, Command::Dataset { .. });

    let failures = match &command {
        Command::Traj { cmd } => cmd::traj::run(cmd)?,
        Command::Map { cmd } => cmd::map::run(cmd)?,
        Command::Net(c) => cmd::net::run(c, &pair_args)?,
        Command::Bader(c) => {
            cmd::bader::run(c)?;
            0
        }
        Command::Convert(c) => {
            cmd::convert::run(c)?;
            0
        }
        Command::Info(c) => cmd::info::run(c)?,
        Command::Build { cmd } => {
            cmd::build::run(cmd)?;
            0
        }
        Command::Dataset { cmd } => cmd::dataset::run(cmd)?,
        Command::Doc { topic } => {
            doc::run(topic)?;
            0
        }
    };

    Ok(failures)
}

/// The clap definitions and the rich help pages state the same facts twice.
///
/// `--shuffle` was added to `dataset filter` and its page's parameter table was
/// not updated; the drift went unnoticed until a user looked for the flag. These
/// tests turn that from "someone notices eventually" into a red `cargo test`.
///
/// The pages are extracted from this crate's own source rather than captured
/// from stdout: `help::print_*` writes to the terminal, and refactoring 25
/// functions to return their text would be a larger change than the check is
/// worth.
#[cfg(test)]
mod help_sync {
    use clap::CommandFactory;

    const HELP_SRC: &str = include_str!("help.rs");

    /// Options clap accepts on a command that its page deliberately omits.
    ///
    /// `SelectArgs` is shared by `gr` and `angle`, so `gr` accepts `-c`/`-z` even
    /// though a radial distribution has no third atom. Removing the *use* of a
    /// shared argument group does not remove the argument, and documenting one
    /// that means nothing here would be worse than the silence.
    const UNDOCUMENTED: &[(&[&str], &str)] =
        &[(&["traj", "gr"], "atom-c"), (&["traj", "gr"], "label-z")];

    /// The body of `fn <name>(` up to the closing brace in column 0, with the
    /// shared option blocks it names (`{COMMON_OPTS}`, `{READ_OPTS}`, `{OUT_OPTS}`) spelled out.
    fn page(name: &str) -> String {
        let needle = format!("fn {name}() {{");
        let at = HELP_SRC
            .find(&needle)
            .unwrap_or_else(|| panic!("help.rs has no `{name}`; the PAGES table is stale"));
        let rest = &HELP_SRC[at..];
        let end = rest.find("\n}\n").unwrap_or(rest.len());
        // A group overview's command list is generated from clap; checked here as printed
        let commands = match name {
            "print_traj_overview" => crate::help::command_list::<crate::cmd::traj::TrajCmd>(),
            "print_map_overview" => crate::help::command_list::<crate::cmd::map::MapCmd>(),
            "print_dataset_overview" => crate::help::command_list::<crate::cmd::dataset::DatasetCmd>(),
            "print_build_overview" => crate::help::command_list::<crate::cmd::build::BuildCmd>(),
            _ => String::new(),
        };
        rest[..end]
            .replace("{commands}", &commands)
            .replace("{COMMON_OPTS}", crate::help::COMMON_OPTS)
            .replace("{READ_OPTS}", crate::help::READ_OPTS)
            .replace("{OUT_OPTS}", crate::help::OUT_OPTS)
    }

    fn subcommand(path: &[&str]) -> clap::Command {
        let mut cmd = super::Cli::command();
        for step in path {
            let next = cmd
                .get_subcommands()
                .find(|c| c.get_name() == *step)
                .unwrap_or_else(|| panic!("no subcommand `{}`", path.join(" ")))
                .clone();
            cmd = next;
        }
        cmd
    }

    /// Every leaf subcommand but `doc` has a page in help::PAGES. The dispatch looks the
    /// page up at run time; the per-command `match`es it replaced made the compiler say so
    /// (review 2026-12-10 F6-4)
    #[test]
    fn every_subcommand_has_a_page() {
        fn leaves(cmd: &clap::Command, path: &mut Vec<String>, out: &mut Vec<Vec<String>>) {
            let subs: Vec<_> = cmd.get_subcommands().filter(|c| c.get_name() != "help").collect();
            if subs.is_empty() {
                out.push(path.clone());
            }
            for sub in subs {
                path.push(sub.get_name().to_string());
                leaves(sub, path, out);
                path.pop();
            }
        }
        let mut all = Vec::new();
        leaves(&super::Cli::command(), &mut Vec::new(), &mut all);
        for path in all.iter().filter(|p| *p != &["doc"]) {
            assert!(
                crate::help::PAGES.iter().any(|p| p.path == path.as_slice()),
                "`ferro {}` has no entry in help::PAGES", path.join(" ")
            );
        }
        assert_eq!(all.len(), crate::help::PAGES.len() + 1, "every page is a subcommand's: {all:?}");
    }

    #[test]
    fn every_option_appears_on_its_page() {
        for &crate::help::Page { path, name: fname, .. } in crate::help::PAGES {
            let text = page(fname);
            // A name counts only where a row names its option: the `-` words of the option
            // column (columns 2-25 of a block's first line; `-a ELEM  -b ELEM` names two).
            // `-o ` in an Examples line is a use, not a description (review 2026-10-30 A5-L3);
            // `--dr` used to pass on `--drop-partial`, `--r-bond` on the `[--r-bond]` default of
            // `--r-break`'s row (review 2026-11-13 C5-19 and its review)
            let names: Vec<String> = option_blocks(&text).iter()
                .flat_map(|b| b[0].chars().take(25).collect::<String>().split_whitespace()
                    .filter(|w| w.starts_with('-')).map(|w| w.trim_end_matches(',').to_string())
                    .collect::<Vec<_>>())
                .collect();
            for arg in subcommand(path).get_arguments() {
                let Some(long) = arg.get_long() else { continue };
                if long == "help" || long == "version" {
                    continue;
                }
                if UNDOCUMENTED.iter().any(|(p, o)| *p == path && *o == long) {
                    continue;
                }
                // A short name on the page (`-a ELEM`, `-o SUFFIX`) counts too: what is asserted
                // is that the option is described, not how it is spelled
                let named = names.contains(&format!("--{long}"))
                    || arg.get_short().is_some_and(|c| names.contains(&format!("-{c}")));
                assert!(
                    named,
                    "`ferro {}` takes --{long} but {fname} never mentions it; \
                     if that is deliberate, add it to UNDOCUMENTED with the reason",
                    path.join(" ")
                );
            }
        }
    }

    /// Each option of a page's `Parameters:` / `Common options:` section as one
    /// block: its first line, starting with `-`, plus the indented continuation
    /// lines below it. `Output:` lines such as `--type inspect  three files…` are
    /// prose, not option rows.
    fn option_blocks(text: &str) -> Vec<Vec<&str>> {
        let mut blocks: Vec<Vec<&str>> = Vec::new();
        let mut in_options = false;
        for line in text.lines() {
            let trimmed = line.trim_start();
            let indent = line.len() - trimmed.len();
            if indent == 0 && trimmed.ends_with(':') {
                in_options = trimmed == "Parameters:" || trimmed == "Common options:";
                blocks.push(Vec::new());
                continue;
            }
            if !in_options {
                continue;
            }
            if trimmed.starts_with('-') && indent <= 6 {
                blocks.push(vec![line]);
            } else if indent >= 20 && !trimmed.is_empty() {
                if let Some(b) = blocks.last_mut() {
                    b.push(line);
                }
            } else {
                // 一个空行或段落标题结束当前块
                blocks.push(Vec::new());
            }
        }
        blocks.retain(|b| !b.is_empty());
        blocks
    }

    /// Review E2-5: a page's `[x]` must be clap's default. `--qn` of `map chg-sdf`
    /// said 2 while clap used 3; the option-name checks above cannot see that.
    /// An option clap gives no default (`--ncore`, `--max-lag`) is not checked: its
    /// `[all cores]` / `[N/2]` describes what the code does without one. Except the
    /// `Option` ones whose default is a constant in code (review D-4 made them `Option`
    /// to tell "given" from "default"): the page is compared with the constant, listed
    /// below (review 2026-10-30 A5-M9).
    #[test]
    fn every_default_on_a_page_is_clap_s_default() {
        use ferro_analysis::ml::dataset::{DEFAULT_F_MAX, DEFAULT_S_MAX_GPA};
        use ferro_analysis::ml::dataset::DEFAULT_SEED;
        let constants: &[(&[&str], &str, String)] = &[
            (&["dataset", "filter"], "f-max", DEFAULT_F_MAX.to_string()),
            (&["dataset", "filter"], "s-max", DEFAULT_S_MAX_GPA.to_string()),
            (&["dataset", "filter"], "seed", DEFAULT_SEED.to_string()),
            (&["dataset", "merge"], "seed", DEFAULT_SEED.to_string()),
        ];
        let mut constants_seen = 0;
        let same = |page: &str, clap: &str| {
            page == clap
                || matches!((page.parse::<f64>(), clap.parse::<f64>()), (Ok(a), Ok(b)) if a == b)
        };
        for &crate::help::Page { path, name: fname, .. } in crate::help::PAGES {
            let cmd = subcommand(path);
            for block in option_blocks(&page(fname)) {
                let Some(long) = longs_in(block[0]).into_iter().next() else { continue };
                let Some(arg) = cmd.get_arguments().find(|a| a.get_long() == Some(long.as_str()))
                else {
                    continue;
                };
                let defaults = arg.get_default_values();
                let constant = constants.iter()
                    .find(|(p, l, _)| *p == path && *l == long)
                    .map(|(_, _, v)| v.clone());
                constants_seen += usize::from(constant.is_some());
                let Some(clap) = defaults.first().map(|d| d.to_string_lossy().into_owned()).or(constant) else {
                    continue;
                };
                let written = block.iter().rev().find_map(|l| {
                    let l = l.trim_end();
                    let open = l.rfind("  [")?;
                    l.ends_with(']').then(|| l[open + 3..l.len() - 1].to_string())
                });
                match written {
                    Some(w) => assert!(
                        same(&w, &clap),
                        "{fname}: --{long} shows [{w}] but clap's default is {clap}"
                    ),
                    None => panic!("{fname}: --{long} has the default {clap} but its line shows none"),
                }
            }
        }
        assert_eq!(constants_seen, constants.len(), "an entry of the constants table matches no option");
    }

    /// `COMMON_OPTS` holds `OUT_OPTS` verbatim rather than a copy of its three lines
    /// (review 2026-11-06 D15)
    #[test]
    fn common_opts_hold_out_opts() {
        assert!(crate::help::COMMON_OPTS.contains(crate::help::OUT_OPTS));
    }

    /// Every library `XxxParams::default()` field the CLI has an option for equals clap's
    /// default (review 2026-11-06 D3): the library used to say bondlife Si-O 2.0 where the CLI
    /// requires them, sq `None` where the CLI says `both`. A required option's field holds a
    /// "not set" value that `validate` refuses; that is checked next to each `validate`.
    #[test]
    fn every_library_default_is_clap_s_default() {
        use ferro_analysis::*;
        type Same = Box<dyn Fn(&str) -> bool>;
        fn num(v: f64) -> Same { Box::new(move |s| s.parse::<f64>() == Ok(v)) }
        fn text(v: impl ToString) -> Same {
            let v = v.to_string().to_lowercase();
            Box::new(move |s| s.to_lowercase() == v)
        }
        let (gr, sq, angle) = (GrParams::default(), SqParams::default(), AngleParams::default());
        let (rot, bond, vh) = (RotCorrParams::default(), BondLifeParams::default(), VanHoveParams::default());
        let (dens, rad) = (CubeDensityParams::default(), CubeRadiusParams::default());
        let (sdf, chg, bader) = (ClusterSdfParams::default(), ChgSdfParams::default(), BaderParams::default());
        let cases: Vec<(&[&str], &str, Same)> = vec![
            (&["traj", "gr"], "r-min", num(gr.r_min)),
            (&["traj", "gr"], "r-max", num(gr.r_max)),
            (&["traj", "gr"], "dr", num(gr.dr)),
            (&["traj", "sq"], "r-max", num(gr.r_max)),
            (&["traj", "sq"], "dr", num(gr.dr)),
            (&["traj", "sq"], "q-min", num(sq.q_min)),
            (&["traj", "sq"], "q-max", num(sq.q_max)),
            (&["traj", "sq"], "dq", num(sq.dq)),
            (&["traj", "sq"], "weighting", text(format!("{:?}", sq.weighting))),
            (&["traj", "angle"], "rcut-ab", num(angle.rcut_ab)),
            (&["traj", "angle"], "rcut-bc", num(angle.rcut_bc)),
            (&["traj", "angle"], "angle-min", num(angle.angle_min)),
            (&["traj", "angle"], "angle-max", num(angle.angle_max)),
            (&["traj", "angle"], "d-angle", num(angle.d_angle)),
            (&["traj", "rotcorr"], "rcut", num(rot.rcut)),
            (&["traj", "rotcorr"], "vector", text(format!("{:?}", rot.vector))),
            (&["traj", "rotcorr"], "legendre", Box::new(move |s| format!("P{s}") == format!("{:?}", rot.legendre))),
            (&["traj", "bondlife"], "intermittency", num(bond.intermittency as f64)),
            (&["traj", "vanhove"], "shift", num(vh.shift as f64)),
            (&["traj", "vanhove"], "r-max", num(vh.r_max)),
            (&["traj", "vanhove"], "dr", num(vh.dr)),
            (&["map", "density"], "nx", num(dens.nx as f64)),
            (&["map", "density"], "ny", num(dens.ny as f64)),
            (&["map", "density"], "nz", num(dens.nz as f64)),
            (&["map", "radius"], "nx", num(rad.nx as f64)),
            (&["map", "radius"], "ny", num(rad.ny as f64)),
            (&["map", "radius"], "nz", num(rad.nz as f64)),
            (&["map", "radius"], "radius", num(rad.radius)),
            (&["map", "sdf"], "qn", num(sdf.target_qn as f64)),
            (&["map", "sdf"], "former", text(&sdf.former)),
            (&["map", "sdf"], "ligand", text(&sdf.ligand)),
            (&["map", "sdf"], "cutoff-fl", num(sdf.former_ligand_cutoff)),
            (&["map", "sdf"], "cutoff-ml", num(sdf.modifier_cutoff)),
            (&["map", "sdf"], "rmsd-warn", num(sdf.rmsd_warn_threshold)),
            (&["map", "sdf"], "grid-res", num(sdf.grid_res)),
            (&["map", "sdf"], "sigma", num(sdf.sigma)),
            (&["map", "sdf"], "padding", num(sdf.padding)),
            (&["map", "chg-sdf"], "qn", num(chg.target_qn as f64)),
            (&["map", "chg-sdf"], "former", text(&chg.former)),
            (&["map", "chg-sdf"], "ligand", text(&chg.ligand)),
            (&["map", "chg-sdf"], "cutoff-fl", num(chg.former_ligand_cutoff)),
            (&["map", "chg-sdf"], "cutoff-ml", num(chg.modifier_cutoff)),
            (&["map", "chg-sdf"], "rmsd-warn", num(chg.rmsd_warn_threshold)),
            (&["map", "chg-sdf"], "chg-padding", num(chg.padding)),
            (&["bader"], "method", text(format!("{:?}", bader.method))),
            (&["bader"], "refine", num(bader.refine as f64)),
            (&["bader"], "vacval", num(bader.vacval)),
        ];
        for (path, long, same) in cases {
            let cmd = subcommand(path);
            let arg = cmd.get_arguments().find(|a| a.get_long() == Some(long))
                .unwrap_or_else(|| panic!("{}: no --{long}", path.join(" ")));
            let clap = arg.get_default_values().first()
                .unwrap_or_else(|| panic!("{}: --{long} has no clap default", path.join(" ")))
                .to_string_lossy().into_owned();
            assert!(same(&clap), "{}: --{long} defaults to {clap} on the CLI but not in the library", path.join(" "));
        }
        let filter = ml::dataset::FilterParams::default();
        assert_eq!(filter.f_max, ml::dataset::DEFAULT_F_MAX);
        assert_eq!(filter.s_max, ferro_core::units::convert_pressure(
            ml::dataset::DEFAULT_S_MAX_GPA, ferro_core::units::PressureUnit::GPa, ferro_core::units::PressureUnit::EVPerAng3));
    }

    /// Every page fits a 79-column terminal (review 2026-11-13 C5-11: eight lines on
    /// seven pages ran past it). Covers each `print_*` page of help.rs, overviews included;
    /// a `{}` filled at run time (the convert format table) is not seen here.
    #[test]
    fn every_page_line_fits_79_columns() {
        let mut long = Vec::new();
        for (at, _) in HELP_SRC.match_indices("pub fn print_") {
            let name = &HELP_SRC[at + 7..][..HELP_SRC[at + 7..].find('(').unwrap()];
            let body = page(name);
            let text = &body[body.find("r#\"").unwrap() + 3..body.rfind("\"#").unwrap()];
            for line in text.replace("{{", "{").replace("}}", "}").lines() {
                if line.chars().count() > 79 {
                    long.push(format!("{name}: {line}"));
                }
            }
        }
        assert!(long.is_empty(), "lines over 79 columns:\n{}", long.join("\n"));
    }

    /// Review E2-5: every subcommand is listed on the overview page of its group
    /// (`ferro traj` lacked `bondlife`), and every group on `ferro`'s own page.
    #[test]
    fn every_subcommand_is_listed_on_its_overview() {
        let listed = |page: &str, name: &str| {
            page.lines().any(|l| l.split(|c: char| c.is_whitespace() || c == '|').any(|w| w == name))
        };
        let top = page("print_overview");
        for group in super::Cli::command().get_subcommands() {
            assert!(listed(&top, group.get_name()), "print_overview lacks `{}`", group.get_name());
        }
        for (group, fname) in [
            ("traj", "print_traj_overview"),
            ("map", "print_map_overview"),
            ("dataset", "print_dataset_overview"),
            ("build", "print_build_overview"),
        ] {
            let text = page(fname);
            for sub in subcommand(&[group]).get_subcommands() {
                assert!(listed(&text, sub.get_name()), "{fname} lacks `{}`", sub.get_name());
                assert!(listed(&top, sub.get_name()), "print_overview lacks `{group} {}`", sub.get_name());
            }
        }
    }

    #[test]
    fn every_option_named_on_a_page_exists() {
        // 反向的一半：删掉参数忘了改帮助，帮助会教人敲一条会报错的命令 ——
        // 比漏写更坏，而正向断言抓不到
        // 允许交叉引用别的命令的参数(`ferro net --export-traj` 就出现在 gr 页里),
        // 只要它在 ferro 的某个命令上真的存在。要抓的是**哪儿都不存在**的那种
        let mut known: Vec<String> = Vec::new();
        collect_longs(&super::Cli::command(), &mut known);

        // The overview pages too: they name options in their examples (review 2026-10-30 A5-L3)
        let overviews = ["print_overview", "print_traj_overview", "print_map_overview",
                         "print_dataset_overview", "print_build_overview"];
        for fname in crate::help::PAGES.iter().map(|p| p.name).chain(overviews) {
            for line in page(fname).lines() {
                // 「there is no --from / --to flag」这类**否定陈述**正是在做对的事:
                // 明说某个拼法不存在。断言它存在会把这句话判成错的
                // Only the sentence that says so: a bare `no --` also skipped lines such as
                // "no --elements -> msd_all.csv" (review 2026-10-30 A5-L3)
                if line.contains("there is no --") {
                    continue;
                }
                for name in longs_in(line) {
                    if name == "help" || name == "version" {
                        continue;
                    }
                    assert!(
                        known.contains(&name),
                        "{fname} names --{name}, which no ferro command takes"
                    );
                }
            }
        }
    }

    /// Every `--name` written in one line of text.
    ///
    /// Scans for the `--` marker rather than splitting on whitespace, so a
    /// slash-separated list (`--start/--end/--stride`) yields all three.
    fn longs_in(line: &str) -> Vec<String> {
        let bytes: Vec<char> = line.chars().collect();
        let mut out = Vec::new();
        let mut i = 0;
        while i + 2 < bytes.len() {
            if bytes[i] == '-' && bytes[i + 1] == '-' {
                let mut j = i + 2;
                while j < bytes.len() && (bytes[j].is_ascii_alphanumeric() || bytes[j] == '-') {
                    j += 1;
                }
                let name: String =
                    bytes[i + 2..j].iter().collect::<String>().trim_matches('-').to_string();
                // `--P-O=2.4` 是 net 的配对参数：元素对写在**参数名**里,clap 建模
                // 不了,所以 main 在解析前就从 argv 剥离了。clap 永远不知道它,
                // 断言它存在必然失败。判据取那个 `=` —— 别处的参数从不这么写
                let assigned = j < bytes.len() && bytes[j] == '=';
                if !name.is_empty() && !assigned {
                    out.push(name);
                }
                i = j.max(i + 2);
            } else {
                i += 1;
            }
        }
        out
    }

    /// clap 自己会把 `default_value(_t)` 渲染成 `[default: …]`；doc 注释里再手写一份，
    /// 短帮助就显示两遍（`dataset collect --type` 曾如此）
    #[test]
    fn a_clap_default_is_not_also_written_by_hand() {
        fn walk(cmd: &clap::Command, path: &str, bad: &mut Vec<String>) {
            for a in cmd.get_arguments() {
                let hand = a.get_help().is_some_and(|h| h.to_string().contains("[default:"));
                if hand && !a.get_default_values().is_empty() {
                    bad.push(format!("{path} --{}", a.get_long().unwrap_or("?")));
                }
            }
            for sub in cmd.get_subcommands() {
                walk(sub, &format!("{path} {}", sub.get_name()), bad);
            }
        }
        let mut bad = Vec::new();
        walk(&super::Cli::command(), "ferro", &mut bad);
        assert!(bad.is_empty(), "默认值手写与 clap 重复：{bad:?}");
    }

    fn collect_longs(cmd: &clap::Command, out: &mut Vec<String>) {
        out.extend(cmd.get_arguments().filter_map(|a| a.get_long()).map(String::from));
        for sub in cmd.get_subcommands() {
            collect_longs(sub, out);
        }
    }
}
