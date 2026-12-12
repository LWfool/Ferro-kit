//! A command typed alone prints its page; options without an input are an error.
//!
//! Both used to exit 0, so `ferro traj gr --dr 0.1 && next-step` ran `next-step`
//! after printing a help page nobody asked for. The error is clap's missing-argument one,
//! exit code 2, since the input became a required argument (review 2026-12-10 F6-3, D7).

use std::process::Command;

fn ferro(args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_ferro")).args(args).output().unwrap()
}

#[test]
fn the_command_name_alone_prints_its_page() {
    for args in [&["traj", "gr"][..], &["map", "chg-sdf"], &["dataset", "merge"], &["net"], &["info"],
                 &["traj"], &["build"]] {
        let out = ferro(args);
        assert!(out.status.success(), "{args:?}");
        // Its own page, not any text: the first line names the command (review 2026-11-13 C5-19)
        let page = String::from_utf8_lossy(&out.stdout);
        let title = format!("ferro {} \u{2014} ", args.join(" "));
        assert!(page.starts_with(&title), "{args:?} printed another page: {page}");
    }
}

#[test]
fn options_without_an_input_fail() {
    for args in [
        &["traj", "gr", "--dr", "0.1"][..],
        &["map", "chg-sdf", "--qn", "3"],
        &["dataset", "merge", "--seed", "1"],
        &["net", "--P-O=2.3"],
        &["convert", "-o", "out"],
        // clap counts a bare `--` as no argument; it used to reach the page lookup and panic
        &["traj", "gr", "--"],
        &["net", "--"],
        &["traj", "--"],
    ] {
        let out = ferro(args);
        assert_eq!(out.status.code(), Some(2), "{args:?}");
        let err = String::from_utf8_lossy(&out.stderr);
        // clap's missing --input (chg-sdf: --cubes), or main's own for what follows the
        // subcommand names (a bare `--`, the net pairs)
        assert!(err.contains("--input <") || err.contains("--cubes <") || err.contains("but no input"),
                "{args:?}: {err}");
    }
}

/// `doc` alone lists its topics: it is the one command left out of "alone prints its page".
#[test]
fn doc_alone_lists_the_topics() {
    let out = ferro(&["doc"]);
    assert!(out.status.success());
    assert!(String::from_utf8_lossy(&out.stdout).contains("traj gr"));
}
