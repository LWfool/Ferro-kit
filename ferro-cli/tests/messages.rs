//! Every message outside the products is one stderr line, `<source>[:<line>]: <category>: <message>`
//! (see `src/report.rs`); stdout keeps results and progress only.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn ferro(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_ferro")).args(args).output().unwrap()
}

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("ferro_messages_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

const NPT: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/43Z43P15A_NPT_5.lammpstrj");

/// The batch driver's notes and per-input failures, and the run's failure count: stderr only,
/// so stdout holds nothing but progress.
#[test]
fn batch_notes_and_failures() {
    let d = scratch("batch");
    std::fs::create_dir_all(d.join("sub")).unwrap();
    let twin = d.join("sub/43Z43P15A_NPT_5.lammpstrj");
    std::fs::copy(NPT, &twin).unwrap();
    let broken = d.join("broken.lammpstrj");
    std::fs::write(&broken, "garbage\n").unwrap();
    let out = ferro(&["traj", "gr", "-i", NPT, NPT, twin.to_str().unwrap(), broken.to_str().unwrap(),
                      "-o", d.join("o").to_str().unwrap(), "--mkdir"]);
    assert_eq!(out.status.code(), Some(1));
    let err = text(&out.stderr);
    let lines: Vec<&str> = err.lines().collect();
    assert_eq!(lines[0], "ferro: FerroNote: 1 duplicate input(s) skipped", "{err}");
    assert_eq!(lines[1], format!("{}: FerroNote: shares the name '43Z43P15A_NPT_5' with an earlier input, \
                                  labelled '43Z43P15A_NPT_5_2'", twin.display()), "{err}");
    assert!(lines[2].starts_with(&format!("{}: FerroError: ", broken.display())) && lines[2].ends_with("; skipped"),
            "{err}");
    assert_eq!(*lines.last().unwrap(), "ferro: FerroError: 1 failure(s); see the messages above");
    assert!(!text(&out.stdout).contains("Note"), "notes left stdout");
}

/// Review 2026-11-13 C5-1: an input without the `-a/-b` pair is a failure of that input, as
/// in `angle`; the batch used to stop after reading every input, with no product and no name.
#[test]
fn gr_input_without_the_pair_is_skipped_and_named() {
    let d = scratch("gr_pair");
    let nvt = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/70Z30P00A_NVT_5.lammpstrj");
    let out = ferro(&["traj", "gr", "-i", NPT, nvt, "-a", "Al", "-b", "O",
                      "-o", d.to_str().unwrap()]);
    assert_eq!(out.status.code(), Some(1));
    let err = text(&out.stderr);
    assert!(err.lines().any(|l| l.starts_with(&format!("{nvt}: FerroError: "))
                                && l.contains("pair 'Al-O' not found: this input has elements O, P, Zn")
                                && l.ends_with("; skipped")), "{err}");
    let csv = std::fs::read_to_string(d.join("gr_Al-O.csv")).unwrap();
    let files: Vec<&str> = csv.lines().filter(|l| !l.starts_with('#')).skip(1)
        .map(|l| l.split(',').next().unwrap()).collect();
    assert!(!files.is_empty() && files.iter().all(|f| *f == "43Z43P15A_NPT_5"), "{files:?}");
}

/// The last two frames of a dump as extended XYZ under the dump's stem, with velocities and
/// forces (no fixture has them), so vacf and the velocity / force maps can run too. The NVT
/// dump's step gap changes before its last two frames.
fn with_motion(dump: &str, dir: &Path) -> String {
    let mut t = ferro_io::read(Path::new(dump), &ferro_io::ReadOptions::default()).unwrap().0;
    t.frames.drain(..t.frames.len() - 2);
    for (k, f) in t.frames.iter_mut().enumerate() {
        let v: Vec<_> = (0..f.n_atoms()).map(|i| nalgebra::Vector3::new(1e-3 * (i + k) as f64, 0.0, 0.0)).collect();
        f.set_velocities(Some(v.clone())).unwrap();
        f.set_forces(Some(v)).unwrap();
    }
    let path = dir.join(format!("{}.extxyz", Path::new(dump).file_stem().unwrap().to_str().unwrap()));
    ferro_io::write(&t, &path, &ferro_io::WriteOptions::default()).unwrap();
    path.to_str().unwrap().to_string()
}

/// Review 2026-11-13 C5-19: what C5-1 fixed for `gr` holds for every command that selects
/// elements: an input without them fails alone, named, and the product holds the others.
#[test]
fn an_input_without_the_selection_is_skipped_by_every_selecting_command() {
    let inputs = scratch("select_inputs");
    let npt = with_motion(NPT, &inputs);
    let nvt = with_motion(concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/70Z30P00A_NVT_5.lammpstrj"), &inputs);
    let failed = |err: &str, why: &str| err.lines().any(|l| l.starts_with(&format!("{nvt}: FerroError: "))
                                                          && l.contains(why) && l.ends_with("; skipped"));
    let cases: [(&[&str], &str, &str); 6] = [
        (&["angle", "-a", "Al", "-b", "O", "-c", "Al"], "angle_Al-O-Al.csv", "triplet 'Al-O-Al' not found"),
        (&["msd", "--dt", "1", "--elements", "Al"], "msd_Al.csv", "no atom of element Al"),
        (&["vanhove", "--dt", "1", "--elements", "Al", "--tau", "1"], "vanhove_Al.csv", "no atom of element Al"),
        (&["rotcorr", "--center", "Al", "--neighbor", "O", "--dt", "1", "--rcut", "2.2"], "rotcorr_Al-O.csv",
         "no atom of element Al"),
        (&["bondlife", "--center", "Al", "--neighbor", "O", "--r-bond", "2.2", "--dt", "1"], "bondlife_Al-O.csv",
         "no atom of element Al"),
        (&["vacf", "--dt", "1", "--elements", "Al"], "vacf_Al.csv", "no atom of element Al"),
    ];
    for (args, product, why) in cases {
        let d = scratch(&format!("select_{}", args[0]));
        let mut all = vec!["traj"];
        all.extend_from_slice(args);
        all.extend_from_slice(&["-i", &npt, &nvt, "-o", d.to_str().unwrap()]);
        let out = ferro(&all);
        assert_eq!(out.status.code(), Some(1), "{}: {}", args[0], text(&out.stderr));
        assert!(failed(&text(&out.stderr), why), "{}: {}", args[0], text(&out.stderr));
        // Data rows only: the `[inputs]` block lists the failed input with its reason
        let csv = std::fs::read_to_string(d.join(product)).unwrap();
        let files: Vec<&str> = csv.lines().filter(|l| !l.starts_with('#')).skip(1)
            .map(|l| l.split(',').next().unwrap()).collect();
        assert!(!files.is_empty() && files.iter().all(|f| *f == "43Z43P15A_NPT_5"), "{}: {files:?}", args[0]);
    }
    // The maps write one product per input: only the NPT one
    for mode in ["density", "velocity", "force", "radius"] {
        let d = scratch(&format!("select_map_{mode}"));
        let out = ferro(&["map", mode, "--elements", "Al", "-i", &npt, &nvt, "-o", d.to_str().unwrap()]);
        assert_eq!(out.status.code(), Some(1), "{mode}: {}", text(&out.stderr));
        assert!(failed(&text(&out.stderr), "no atom of element Al"), "{mode}: {}", text(&out.stderr));
        let made: Vec<String> = std::fs::read_dir(&d).unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned()).collect();
        assert!(!made.is_empty() && made.iter().all(|n| n.contains("43Z43P15A_NPT_5")), "{mode}: {made:?}");
    }
}

/// The analysis commands' notes and warnings: one line each, sourced to the input or to `ferro`.
#[test]
fn analysis_notes_and_warnings() {
    let d = scratch("analysis");
    let o = d.to_str().unwrap();
    let out = ferro(&["net", "-i", NPT, "--Zn-O=auto", "--Al-O=2.3", "-o", o, "--mkdir"]);
    assert!(out.status.success());
    let err = text(&out.stderr);
    assert!(err.lines().any(|l| l.starts_with("ferro: FerroNote: no former is a Qn element (Al,Zn given")), "{err}");
    assert!(err.lines().any(|l| l.starts_with(&format!("{NPT}: FerroWarning: "))
        && l.contains("share 2+ ligands")), "{err}");
    assert!(!text(&out.stdout).contains("note:"), "notes left stdout");

    // A numeric pair naming an element the input lacks (review 2026-11-13 C5-2); an auto
    // pair says so on stdout instead, so Zn gets no warning
    let out = ferro(&["net", "-i", NPT, "--Zn-O=auto", "--Al-O=2.3", "--Ga-O=2.0", "-o", o]);
    assert!(out.status.success());
    let err = text(&out.stderr);
    assert_eq!(err.lines().filter(|l| l.contains("absent from this input")).collect::<Vec<_>>(),
               [format!("{NPT}: FerroWarning: Ga is named in a cutoff but absent from this input; \
                         its pairs count nothing")], "{err}");

    let out = ferro(&["traj", "vanhove", "-i", NPT, "--dt", "1", "--r-max", "0.3", "-o", o, "--mkdir"]);
    assert!(out.status.success());
    let err = text(&out.stderr);
    assert!(err.starts_with(&format!("{NPT}: FerroWarning: ")) && err.contains("raise --r-max")
            && err.lines().count() == 1, "{err}");
}

/// dataset collect's version note is sourced to the file, its kind-name note to the AIMD
/// directory; both on stderr, and stdout off a terminal holds only the `--mkdir` line.
#[test]
fn dataset_note_is_sourced_to_the_file() {
    let d = scratch("dataset");
    let input = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/cp2k_sp_v61.out");
    let db = d.join("db");
    let out = ferro(&["dataset", "collect", "-i", input, "-o", db.to_str().unwrap(), "--mkdir"]);
    assert!(out.status.success());
    let err = text(&out.stderr);
    let lines: Vec<&str> = err.lines().collect();
    assert_eq!(lines.len(), 2, "{err}");
    assert!(lines[0].starts_with(&format!("{input}: FerroNote: CP2K 6.1: ")), "{err}");
    assert!(lines[1].ends_with("FerroNote: kind names kept as labels, type_map uses the element: \
                                Fe1 -> Fe (6)  Fe2 -> Fe (6)"), "{err}");
    assert_eq!(text(&out.stdout), format!("Created: {}\n", db.display()));
}

/// A clean collect prints nothing; a file with dropped frames is one warning, held back to
/// the end of the run, and the inputs kept out of every system come after it, last.
#[test]
fn collect_prints_only_what_went_wrong_and_the_skipped_inputs_last() {
    let d = scratch("collect_quiet");
    let md = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/cp2k_md_3frames.out");
    std::fs::create_dir_all(d.join("clean")).unwrap();
    std::fs::copy(md, d.join("clean/md.out")).unwrap();
    let clean = ferro(&["dataset", "collect", "-i", d.join("clean/md.out").to_str().unwrap()]);
    assert!(clean.status.success(), "{}", text(&clean.stderr));
    assert_eq!(text(&clean.stdout), "");
    assert_eq!(text(&clean.stderr), "");

    // The second SCF of the file is the first collected frame's
    std::fs::create_dir_all(d.join("bad")).unwrap();
    let src = std::fs::read_to_string(md).unwrap();
    let unconverged = src.replacen("SCF run converged", "SCF run NOT converged", 2)
        .replacen("SCF run NOT converged", "SCF run converged", 1);
    std::fs::write(d.join("bad/md.out"), unconverged).unwrap();
    std::fs::write(d.join("bad/junk.out"), "garbage\n").unwrap();
    let out = ferro(&["dataset", "collect", "-i", d.join("bad/junk.out").to_str().unwrap(),
                      d.join("bad/md.out").to_str().unwrap()]);
    assert_eq!(out.status.code(), Some(1));
    assert_eq!(text(&out.stdout), "");
    let err = text(&out.stderr);
    let lines: Vec<&str> = err.lines().collect();
    assert!(lines[0].starts_with(&format!("{}: FerroWarning: 1 of 3 frame(s) dropped (1 SCF not converged (",
                                          d.join("bad/md.out").display())), "{err}");
    assert_eq!(lines[1], "ferro: FerroError: 1 input(s) skipped, NOT in any system:", "{err}");
    assert!(lines[2].starts_with(&format!("{}: FerroError: ", d.join("bad/junk.out").display())), "{err}");
    assert_eq!(lines.len(), 4, "{err}");
}

/// A fatal error is one line, not anyhow's `Error:` + `Caused by:` block.
#[test]
fn fatal_error_is_one_line() {
    let out = ferro(&["traj", "gr", "-i", "no_such_file.lammpstrj"]);
    assert_eq!(out.status.code(), Some(1));
    assert_eq!(text(&out.stderr), "ferro: FerroError: no file matches 'no_such_file.lammpstrj'\n");
}

/// An argument that is not UTF-8 (a Latin-1 file name on Linux) is an input like any other,
/// not a panic with exit code 101 (review 2026-12-10 F6-1). `net` too: its pair arguments are
/// split out of argv before clap sees it.
#[cfg(unix)]
#[test]
fn an_argument_that_is_not_utf8_is_an_error_not_a_panic() {
    use std::os::unix::ffi::OsStrExt;
    let name = std::ffi::OsStr::from_bytes(b"a\xffb.xyz");
    for cmd in [&["info"][..], &["net", "--P-O=2.3"][..]] {
        let out = Command::new(env!("CARGO_BIN_EXE_ferro")).args(cmd).arg("-i").arg(name).output().unwrap();
        let err = text(&out.stderr);
        assert_eq!(out.status.code(), Some(1), "{cmd:?}: {err}");
        assert!(err.starts_with("ferro: FerroError: ") && err.lines().count() == 1, "{cmd:?}: {err}");
    }
}

/// A reader's notice names the file as typed and the line it is about.
#[test]
fn reader_notice_carries_source_and_line() {
    let d = scratch("reader");
    let input = d.join("cut.xyz");
    std::fs::write(&input, "2\nc\nO 0 0 0\nH 1 0 0\n2\nc\nO 0 0 0\n").unwrap();
    let out = ferro(&["convert", "-i", input.to_str().unwrap(), "-o", d.join("o").to_str().unwrap(), "--format-out", "xyz"]);
    assert!(out.status.success());
    assert_eq!(
        text(&out.stderr),
        format!("{}:5: FerroWarning: last frame (frame 1) is incomplete and was dropped: 1 of 2 atoms\n",
                input.display())
    );
}

/// An atom with no mass (review A-3): `info` prints everything but the density, says
/// why in one FerroError line per frame shown, and exits 1.
#[test]
fn info_without_a_mass_leaves_out_the_density() {
    let d = scratch("nomass");
    let xyz = d.join("unknown.extxyz");
    std::fs::write(&xyz, "2\nLattice=\"5 0 0 0 5 0 0 0 5\" Properties=species:S:1:pos:R:3\nO 0 0 0\nXx 1 0 0\n").unwrap();
    let out = ferro(&["info", "-i", xyz.to_str().unwrap()]);
    assert_eq!(out.status.code(), Some(1));
    let (o, err) = (text(&out.stdout), text(&out.stderr));
    assert!(o.contains("Volume: 125.0000") && !o.contains("Density"), "{o}");
    let lines: Vec<&str> = err.lines().collect();
    assert_eq!(lines[0], format!("{}: FerroError: frame 0: no mass for 1 atom(s) (Xx\u{d7}1): not in the \
                                  element table and no mass given; density not computed", xyz.display()), "{err}");
    assert_eq!(*lines.last().unwrap(), "ferro: FerroError: 1 failure(s); see the messages above");
}

/// `chg-sdf --cubes` is expanded and checked like `-i`: a pattern that matches nothing is an
/// error before the output directory is made; it used to be read as a file name
/// (review 2026-10-30 A5-M8).
#[test]
fn chg_sdf_cubes_are_expanded_like_inputs() {
    let d = scratch("chg_sdf_cubes");
    let pat = d.join("nomatch*.cube");
    let o = d.join("out");
    let out = ferro(&["map", "chg-sdf", "--cubes", pat.to_str().unwrap(), "--qn", "3",
                      "-o", o.to_str().unwrap(), "--mkdir"]);
    assert_eq!(out.status.code(), Some(1));
    assert!(text(&out.stderr).contains("no file matches"), "{}", text(&out.stderr));
    assert!(!o.exists());
}

#[test]
fn info_lists_elements_by_atomic_number() {
    // (Z, symbol) order, as md and the writers use (review 2026-11-06 D5): O before Al
    let fixture = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/43Z43P15A_NPT_5.lammpstrj");
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_ferro"))
        .args(["info", "-i", fixture]).output().unwrap();
    let text = String::from_utf8_lossy(&out.stdout);
    assert!(text.contains("(O: 1314, Al: 132, P: 372, Zn: 186)"), "{text}");
}

#[test]
fn a_glob_that_gives_too_many_files_is_a_ferro_error() {
    // `-i *.lammpstrj` reaches convert as several files once the shell expands it: a FerroError
    // naming them, not clap's "unexpected argument" on the second (user, 2026-11-08)
    for (args, want) in [
        (&["convert", "-i", "a.dump", "b.dump", "c.dump", "-o", "o", "--format-out", "vasp"][..],
         "convert takes one input file, got 3"),
        (&["info", "-i", "a.dump", "b.dump"][..], "info takes one input file, got 2"),
        (&["bader", "-i", "a/CHGCAR", "b/CHGCAR"][..], "bader takes one input file, got 2"),
        (&["build", "merge", "-i", "a.vasp", "b.vasp", "c.vasp", "--axis", "z", "--gap", "1", "-o", "o"][..],
         "build merge takes two input files, got 3"),
    ] {
        let out = ferro(args);
        let err = text(&out.stderr);
        assert_eq!(out.status.code(), Some(1), "{args:?}: {err}");
        assert!(err.contains(&format!("FerroError: {want}")), "{args:?}: {err}");
        let second = args[args.iter().position(|a| *a == "-i").unwrap() + 2];
        assert!(err.contains(second), "{args:?} should name the files: {err}");
    }
}

/// A negative number after a value-taking option is its value, so the range check that
/// knows the option names it; clap used to read `-1` as an unknown option and say
/// "unexpected argument '-1'" (review 2026-11-13 C5-7)
#[test]
fn a_negative_value_reaches_the_range_check() {
    for (args, want) in [
        (&["traj", "gr", "-i", NPT, "--dr", "-1"][..], "dr"),
        // clap_lex takes `-1e3` as a number but not `-1e-3` (no sign after the e); `--dr=-1e-3` works
        (&["traj", "gr", "-i", NPT, "--dr", "-1e3"][..], "dr"),
        (&["build", "vacuum", "-i", NPT, "--thickness", "-2", "-o", "o"][..], "thickness"),
        // an optional single value (`num_args = 0..=1`) takes it too
        (&["dataset", "filter", "-i", NPT, "--oo-min", "-1"][..], "oo-min"),
    ] {
        let out = ferro(args);
        let err = text(&out.stderr);
        assert_eq!(out.status.code(), Some(1), "{args:?}: {err}");
        assert!(!err.contains("unexpected argument"), "{args:?}: {err}");
        assert!(err.contains("FerroError") && err.contains(want), "{args:?} should name {want}: {err}");
    }
    // `--refine -2` (single pass) is a valid value that could not be typed with a space
    let d = scratch("negative");
    let chg = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/CHGCAR_2atoms");
    let out = ferro(&["bader", "-i", chg, "--refine", "-2", "-o", d.to_str().unwrap()]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    // an option taking a list keeps refusing `-5`: it is a usage error, not one more input
    let out = ferro(&["traj", "gr", "-i", NPT, "-5"]);
    assert_eq!(out.status.code(), Some(2), "{}", text(&out.stderr));
    assert!(text(&out.stderr).contains("unexpected argument '-5'"), "{}", text(&out.stderr));
}

/// Review 2026-11-13 C5-17: a product that replaces an existing file is noted the same way by
/// every command (convert used to be the only one), once per run and also when an input
/// failed; files the run did not write are not its business; `--overwrite` asked for it, so
/// dataset filter says nothing then, and dataset, which has no -s, is not told to give one.
#[test]
fn an_overwritten_product_is_noted_by_every_command() {
    let d = scratch("overwrite");
    let o = d.join("o");
    let o = o.to_str().unwrap();
    let broken = d.join("broken.lammpstrj");
    std::fs::write(&broken, "garbage\n").unwrap();
    let gr = ["traj", "gr", "-i", NPT, broken.to_str().unwrap(), "-o", o, "--mkdir"];
    assert!(!text(&ferro(&gr).stderr).contains("overwrote"));
    std::fs::write(d.join("o/unrelated.txt"), "x").unwrap();
    let out = ferro(&gr);
    assert_eq!(out.status.code(), Some(1));
    let err = text(&out.stderr);
    let lines: Vec<&str> = err.lines().collect();
    assert_eq!(lines[lines.len() - 2], format!("ferro: FerroNote: overwrote 1 existing file(s), {o}/gr_all.csv first; \
                                                give -s SUFFIX or another -o to keep both"), "{err}");
    assert!(!text(&ferro(&["traj", "gr", "-i", NPT, "-o", o, "-s", "b"]).stderr).contains("overwrote"));

    let conv = ["convert", "-i", NPT, "-o", o, "--format-out", "xyz"];
    assert!(!text(&ferro(&conv).stderr).contains("overwrote"));
    assert!(text(&ferro(&conv).stderr).contains("overwrote 1 existing file(s)"));
    // Review of the D6-1 fix: a product overwriting a file spelt in another case is noted too,
    // where the file system ignores case (macOS, Windows); elsewhere they are two files
    let upper = d.join("upper");
    std::fs::create_dir_all(&upper).unwrap();
    std::fs::write(upper.join("43Z43P15A_NPT_5.XYZ"), "x").unwrap();
    if upper.join("43Z43P15A_NPT_5.xyz").exists() {
        let conv = ["convert", "-i", NPT, "-o", upper.to_str().unwrap(), "--format-out", "xyz"];
        assert!(text(&ferro(&conv).stderr).contains("overwrote 1 existing file(s)"));
    }

    // Without -o the reports go next to the input, and that is where they are replaced
    let chg = d.join("run1/CHGCAR_2atoms");
    std::fs::create_dir_all(chg.parent().unwrap()).unwrap();
    std::fs::copy(concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/CHGCAR_2atoms"), &chg).unwrap();
    let bader = ["bader", "-i", chg.to_str().unwrap()];
    assert!(!text(&ferro(&bader).stderr).contains("overwrote"));
    assert!(text(&ferro(&bader).stderr).contains("overwrote 3 existing file(s)"));

    let db = d.join("db");
    let cp2k = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/cp2k_sp_v61.out");
    assert!(ferro(&["dataset", "collect", "-i", cp2k, "-o", db.to_str().unwrap(), "--mkdir"]).status.success());
    let filter = ["dataset", "filter", "-i", db.to_str().unwrap(), "-o", o, "--overwrite"];
    for _ in 0..2 {
        let out = ferro(&filter);
        assert!(out.status.success(), "{}", text(&out.stderr));
        assert!(!text(&out.stderr).contains("overwrote"), "{}", text(&out.stderr));
    }
    // Without --overwrite the system directory must be new; the reports are replaced, noted
    std::fs::remove_dir_all(d.join("o/tests.train")).unwrap();
    let err = text(&ferro(&filter[..6]).stderr);
    assert!(err.contains("overwrote 3 existing file(s)") && err.contains("; give another -o to keep both"), "{err}");
}

/// Two logs of one step span, frame count and first frame are one run collected twice:
/// collect still keeps both (no de-duplication), and warns naming the first. One log alone,
/// or a restart of the same span with other frames, says nothing.
#[test]
fn collect_warns_on_two_files_of_one_step_span() {
    let d = scratch("same_span");
    let md = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/cp2k_md_3frames.out");
    std::fs::create_dir_all(d.join("run")).unwrap();
    std::fs::copy(md, d.join("run/a.out")).unwrap();
    let db = d.join("db");
    let one = ferro(&["dataset", "collect", "-i", d.join("run/a.out").to_str().unwrap(),
                      "-o", db.to_str().unwrap(), "--mkdir"]);
    assert!(one.status.success(), "{}", text(&one.stderr));
    assert!(!text(&one.stderr).contains("exactly those of"), "{}", text(&one.stderr));
    std::fs::copy(md, d.join("run/b.out")).unwrap();
    let two = ferro(&["dataset", "collect", "-i", d.join("run/a.out").to_str().unwrap(),
                      "-i", d.join("run/b.out").to_str().unwrap(), "-o", d.join("db2").to_str().unwrap(),
                      "--mkdir"]);
    assert!(two.status.success(), "{}", text(&two.stderr));
    let err = text(&two.stderr);
    assert!(err.contains(&format!("b.out: FerroWarning: repeats {}: steps", d.join("run/a.out").display())),
            "{err}");
    // An equal-length restart counted from the start again shares the span, not the frames
    let restart = std::fs::read_to_string(md).unwrap()
        .replacen("-2059.593202975265285", "-2059.590000000000000", 1);
    std::fs::write(d.join("run/b.out"), restart).unwrap();
    let other = ferro(&["dataset", "collect", "-i", d.join("run/a.out").to_str().unwrap(),
                        "-i", d.join("run/b.out").to_str().unwrap(), "-o", d.join("db3").to_str().unwrap(),
                        "--mkdir"]);
    assert!(other.status.success(), "{}", text(&other.stderr));
    assert!(!text(&other.stderr).contains("repeats"), "{}", text(&other.stderr));
    // Both files are in the system: three frames each
    let energy = std::fs::read(d.join("db3/run.db/set.000/energy.npy")).unwrap();
    assert!(text(&energy[..128]).contains("'shape': (6, 1)"), "{}", text(&energy[..128]));
}

/// `--type inspect` writes its dump and LAMMPS data in those formats whatever the run directory
/// is called: `poscar_300K` names `poscar_300K.lammpstrj`, which a format taken from the name
/// would make a POSCAR (review of 8088f9b..376dfd1)
#[test]
fn collect_inspect_writes_a_dump_from_a_run_directory_named_like_poscar() {
    let d = scratch("inspect_poscar_name").join("poscar_300K");
    std::fs::create_dir_all(&d).unwrap();
    let md = d.join("md.out");
    std::fs::copy(concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/cp2k_md_3frames.out"), &md).unwrap();
    let out = ferro(&["dataset", "collect", "-i", md.to_str().unwrap(), "--type", "inspect"]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let dump = std::fs::read_to_string(d.join("ferro_inspect/poscar_300K.lammpstrj")).unwrap();
    assert!(dump.starts_with("ITEM: TIMESTEP"), "{dump}");
    let data = std::fs::read_to_string(d.join("ferro_inspect/poscar_300K.data")).unwrap();
    assert!(data.contains("Atoms"), "{data}");
}

/// `--type inspect` passes on the writer's notes without their `write extxyz` advice: its dump
/// and data are fixed, and no flag of it writes extxyz (review of 5eed6da..1e9b86e). A pw.x
/// species `O1` is a site label the dump drops
#[test]
fn collect_inspect_notes_carry_no_advice_it_cannot_follow() {
    let d = scratch("inspect_note_advice").join("run");
    std::fs::create_dir_all(&d).unwrap();
    let src = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/qe75_md.out")).unwrap();
    let pw: String = src.lines()
        .map(|l| match l.strip_prefix("O ") {
            Some(rest) if rest.trim_start().starts_with(|c: char| c == '-' || c.is_ascii_digit()) => format!("O1 {rest}\n"),
            _ => format!("{l}\n"),
        })
        .collect();
    std::fs::write(d.join("pw.out"), pw).unwrap();
    let out = ferro(&["dataset", "collect", "-i", d.join("pw.out").to_str().unwrap(), "--type", "inspect"]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let err = text(&out.stderr);
    assert!(err.contains("site label(s) not of the form <element>_<suffix> (O1)"), "{err}");
    assert!(!err.contains("write extxyz"), "{err}");
}

/// A closed stdout (`ferro traj gr ... | head -1`) does not stop the run: the progress lines
/// are lost, the product is written and the exit code is the run's own, not a panic with 101
/// (review 2026-11-22 D6-2). The read end is dropped before the spawn, so every write gets EPIPE.
/// The hung-up terminal (EIO on a stream that was a terminal) needs a pty hung up mid-run and is
/// not tested.
#[test]
fn a_closed_stdout_still_writes_the_products() {
    let d = scratch("closed_stdout");
    let (reader, writer) = std::io::pipe().unwrap();
    drop(reader);
    let out = Command::new(env!("CARGO_BIN_EXE_ferro"))
        .args(["traj", "gr", "-i", NPT, "-o", d.to_str().unwrap()])
        .stdout(writer)
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    assert!(d.join("gr_all.csv").exists(), "no gr_all.csv in {}", d.display());

    // `2>&1 | head`: stderr closed too, while an unreadable input gives a SKIP line and exit code 1
    let d = scratch("closed_stderr");
    let broken = d.join("broken.lammpstrj");
    std::fs::write(&broken, "not a dump\n").unwrap();
    let (reader, writer) = std::io::pipe().unwrap();
    drop(reader);
    let status = Command::new(env!("CARGO_BIN_EXE_ferro"))
        .args(["traj", "gr", "-i", NPT, broken.to_str().unwrap(), "-o", d.to_str().unwrap()])
        .stdout(writer.try_clone().unwrap())
        .stderr(writer)
        .status()
        .unwrap();
    assert_eq!(status.code(), Some(1));
    assert!(d.join("gr_all.csv").exists(), "no gr_all.csv in {}", d.display());
}
