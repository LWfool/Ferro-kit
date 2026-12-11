use anyhow::{bail, Context, Result};
use clap::Args;
use crate::args::common::ReadArgs;
use crate::io_dispatch::read_trajectory;
use ferro_core::Trajectory;
use std::path::{Path, PathBuf};

#[derive(Args, Debug)]
pub struct ConvertCmd {
    /// Input file (format auto-detected; omit to list the supported formats)
    #[arg(short, long, num_args = 1.., value_name = "FILE")]
    pub input: Vec<PathBuf>,

    /// Output directory, created if missing; products are named after the input
    #[arg(short, long)]
    pub output: Option<PathBuf>,

    /// Format to write (an extension: cif, vasp, extxyz…)
    #[arg(long, value_name = "EXT")]
    pub format_out: Option<String>,

    /// Batch tag, the last segment of the product name: <input>_<suffix>.<ext>
    #[arg(short, long, value_name = "SUFFIX")]
    pub suffix: Option<String>,

    /// First frame to take (0-based, inclusive)               [default: 0]
    #[arg(long, value_name = "N")]
    pub start: Option<usize>,

    /// Last frame to take (0-based, INCLUSIVE)     [default: the last frame]
    #[arg(long, value_name = "N")]
    pub end: Option<usize>,

    /// Take every Nth frame within [start, end]
    #[arg(long, value_name = "N")]
    pub stride: Option<usize>,

    /// Take this many frames, spread evenly over [start, end], both ends included
    #[arg(short = 'N', long, value_name = "N", conflicts_with = "stride")]
    pub number: Option<usize>,

    /// Leave out a charge / magnetic-moment column only some atoms carry (refused otherwise)
    #[arg(long)]
    pub drop_partial: bool,

    #[command(flatten)]
    pub read: ReadArgs,
}

/// True when `ferro convert` was typed with no input: print the format matrix
/// rather than clap's bare "required argument" error.
pub fn wants_help(args: &ConvertCmd) -> bool {
    args.input.is_empty()
}

/// What a convert run checks before it reads the input: one input, -o and --format-out
/// given, the frame selection and -s, and an -o that can be a directory. Parameter errors
/// fail before the first file is read, a trajectory can be several GB (review 2026-12-10
/// F6-11: the first half of a 137-line `run`).
struct Checked<'a> {
    input: &'a Path,
    dir: &'a Path,
    /// The extension the product is written with
    ext: String,
    format: ferro_io::Format,
    /// `--start`, 0 when not given
    start: usize,
}

fn checked(args: &ConvertCmd) -> Result<Checked<'_>> {
    // main sends a missing -i to the help page
    let input = &crate::batch::exact_inputs("convert", &args.input, 1)?[0];
    let Some(dir) = &args.output else {
        bail!("convert needs an output directory: -o <DIR>  (run `ferro convert` for the format list)");
    };
    // Not clap's `required`: bare `ferro convert` must still reach the format list
    let Some(given) = &args.format_out else {
        bail!(
            "convert needs a target format: --format-out <EXT>, e.g. `-o {} --format-out extxyz`",
            dir.display()
        );
    };
    // The format comes from --format-out alone, which convert requires (user decision
    // 2026-12-09): -o is a directory, so no name of the user's declares one. Checked here, so
    // an unknown format is refused before the directory is made or the input read (review D-M15)
    let (ext, format) = crate::io_dispatch::format_out(given)?;

    // Parameter errors fail before the first file is read: a trajectory can be several
    // GB, and reading it all to report "--start is past --end" is a wasted wait.
    // `Trajectory::check_selection` is the one check, shared with `dataset filter` and
    // Python's frame selection (review 2026-10-30 A6-M-6)
    let start = args.start.unwrap_or(0);
    Trajectory::check_selection(start, args.end, args.stride, args.number)?;
    crate::batch::check_suffix(args.suffix.as_deref())?;
    // An existing file is no directory to write into: said before a long trajectory is read,
    // not after (review 2026-11-22 D6-4), in `outpath::ensure_dir`'s words. A -o under a file
    // (`notes.txt/out`) or a dangling link still waits for ensure_dir (review of 9147a33)
    if dir.exists() && !dir.is_dir() {
        bail!("-o '{}' exists and is not a directory", dir.display());
    }
    // The old habit `-o out.extxyz` would now make a directory of that name, and the
    // reader of out.extxyz meets "is a directory" far from the command that did it.
    // Only a -o yet to be made: an existing directory of any name is used as it is. The test is
    // `outpath::ensure_dir`'s; checked here too for the hint that fits convert
    if !dir.exists() && crate::outpath::looks_like_a_file(dir) {
        bail!(
            "-o is the output directory, and '{}' looks like a file name; products are named \
             after the input, e.g. `-o {} --format-out {ext}` (a directory of that name: end it with /)",
            dir.display(),
            dir.parent().filter(|p| !p.is_empty()).unwrap_or(Path::new(".")).display()
        );
    }

    Ok(Checked { input, dir, ext, format, start })
}

pub fn run(args: &ConvertCmd) -> Result<()> {
    let Checked { input, dir, ext, format, start } = checked(args)?;

    // metadata first: its error carries the OS reason (permission denied, no such file)
    std::fs::metadata(input).with_context(|| format!("cannot open {}", input.display()))?;
    let real = file_id(input).with_context(|| format!("cannot open {}", input.display()))?;
    // The product is named after the input: `traj.dump` -> DIR/traj.<EXT>, and a
    // format holding one structure per file numbers it, DIR/traj_0000.<EXT>.
    // A name without an extension (POSCAR) is the name as a whole, and so is a DeePMD
    // directory: DP-GEN's data.000 / data.001 must not both become `data`. `-i .` and
    // `-i ..` name the directory they stand for. The same rule as the batch labels
    let name = crate::batch::input_name(input)
        .with_context(|| format!("{}: no name to give the product", input.display()))?;
    let product = crate::batch::product_name(&[&name], args.suffix.as_deref(), &ext);
    let output = &dir.join(&product);

    let traj = read_trajectory(input, &args.read)?;
    let n_read = traj.n_frames();

    let indices = match args.number {
        Some(count) => traj.spread_indices(start, args.end, count),
        None => traj.select_indices(start, args.end, args.stride.unwrap_or(1)),
    };
    if indices.is_empty() {
        bail!(
            "no frames selected: {} holds {n_read} frame(s) (0..={}), \
             but --start {start}{} selects none",
            input.display(),
            n_read.saturating_sub(1),
            args.end.map_or_default(|e| format!(" --end {e}"))
        );
    }

    // Made only now, once there is something to write: a mistyped -i or a selection of
    // nothing leaves no empty directory behind. convert writes into this one directory,
    // typed out by the user: no need to ask
    crate::outpath::ensure_dir(dir, true)?;
    // Compared as files now that -o exists: `-o .`, `-o sub/..` or a just-made
    // `-o new/..` for `-i x.extxyz --format-out extxyz` is the input itself, and so is
    // `-i T.EXTXYZ` on a case-insensitive file system; writing it truncates the input.
    // Split per frame too: x_NNNN.EXT is never the input by name, but may be a link to it
    let targets = ferro_io::numbered_paths(output, format, &indices);
    if targets.iter().any(|p| file_id(p).as_ref() == Some(&real)) {
        bail!("input and output paths are identical");
    }
    // Same-named inputs from different runs (OUTCAR, vasprun.xml) share a product name;
    // overwriting is said out loud (`outpath::report_overwritten`), with -s as the way to keep both
    // Kept as file identities: `T.extxyz` overwrites `T.EXTXYZ` on a case-insensitive file system
    let before: std::collections::HashSet<_> = std::fs::read_dir(dir)
        .with_context(|| format!("-o {}", dir.display()))?
        .filter_map(|e| file_id(&e.ok()?.path()))
        .collect();

    // Every product has its atoms in (Z, symbol) order, one block per element in
    // periodic-table order as in a POSCAR, so one system is written in the same atom
    // order whichever program it came from. The sort takes a permutation per frame:
    // xyz and the like do not promise a constant atom order. The picked frames are moved
    // out, not copied: the input can run to GBs (review 2026-12-09 E6-2)
    let picked = traj.into_subset(&indices).canonically_sorted();

    // One file when the format holds several frames, one per frame when it does not:
    // 20 frames to POSCAR can only be 20 files, so there is no switch to remember.
    // The per-frame files are numbered by the frame they came from in the input
    let opts = ferro_io::WriteOptions { units: args.read.units, drop_partial: args.drop_partial };
    let report = ferro_io::write_numbered(&picked, output, format, &opts, Some(&indices))?;
    crate::report::notices(output, &report.warnings);
    let written = report.files;
    // The per-frame file names are known only once written, so the listing taken before.
    // A file replaced under another case keeps its stored name: the note names the typed one
    for p in written.iter().filter(|p| file_id(p).is_some_and(|id| before.contains(&id))) {
        crate::outpath::claim(p);
    }
    if written.len() == 1 {
        outln!(
            "Converted {} -> {}  ({} of {n_read} frame{} in 1 file)",
            input.display(),
            output.display(),
            picked.n_frames(),
            if n_read == 1 { "" } else { "s" },
        );
    } else {
        outln!(
            "Converted {} -> {} files  ({} of {n_read} frames, {} holds one structure each)",
            input.display(),
            indices.len(),
            indices.len(),
            ext,
        );
        outln!(
            "  {}  ...  {}",
            written[0].display(),
            written[written.len() - 1].display(),
        );
    }
    Ok(())
}

/// What makes two paths one file, compared without resolving either: `T.extxyz` and
/// `T.EXTXYZ` differ as text yet are one file on a case-insensitive file system (macOS,
/// Windows), and resolving only `-o` with the product's name joined on as typed missed it
/// (review 2026-11-22 D6-1). The writers truncate in place (`File::create`), so an
/// overwritten file keeps its identity. On a network or FUSE mount whose inode numbers are
/// not unique two files can pass for one: the convert is then refused, never an input lost
#[cfg(unix)]
fn file_id(p: &Path) -> Option<(u64, u64)> {
    use std::os::unix::fs::MetadataExt;
    std::fs::metadata(p).ok().map(|m| (m.dev(), m.ino()))
}

/// No stable file identity off Unix: the resolved path, as before D6-1
#[cfg(not(unix))]
fn file_id(p: &Path) -> Option<PathBuf> {
    p.canonicalize().ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cmd(input: Option<&str>, output: Option<&str>) -> ConvertCmd {
        ConvertCmd {
            input: input.map(PathBuf::from).into_iter().collect(),
            output: output.map(PathBuf::from),
            start: None,
            end: None,
            stride: None,
            number: None,
            drop_partial: false,
            read: ReadArgs::default(),
            format_out: Some("extxyz".into()),
            suffix: None,
        }
    }

    /// `-o .` / `-o sub/..` / `-o new/..` for `-i same.extxyz --format-out extxyz` lands on
    /// the input itself: comparing the text would let it through and the write truncate
    /// the input. `new` does not exist beforehand, so nothing can be resolved up front
    #[test]
    fn the_same_file_spelt_differently_is_refused() {
        let dir = std::env::temp_dir().join(format!("ferro_convert_same_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(dir.join("sub")).unwrap();
        let input = dir.join("same.extxyz");
        let text = "1\nProperties=species:S:1:pos:R:3 note=keepme\nO 0 0 0\n";
        std::fs::write(&input, text).unwrap();
        for out in [dir.join("."), dir.join("sub/.."), dir.join("new/..")] {
            let err = run(&cmd(Some(input.to_str().unwrap()), Some(out.to_str().unwrap())))
                .unwrap_err().to_string();
            assert!(err.contains("identical"), "{}: {err}", out.display());
        }
        assert_eq!(std::fs::read_to_string(&input).unwrap(), text, "the input was rewritten");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Review 2026-11-22 D6-1: on a case-insensitive file system (macOS, Windows) the
    /// product `T.extxyz` of the input `T.EXTXYZ` is the input, though no path text says so
    /// (`canonicalize` keeps the case as typed). On a case-sensitive one they are two files
    /// and the run is allowed, so the test only bites where the clash can happen
    #[test]
    fn the_same_file_in_another_case_is_refused() {
        let dir = std::env::temp_dir().join(format!("ferro_convert_case_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let input = dir.join("T.EXTXYZ");
        let text = "1\nProperties=species:S:1:pos:R:3\nO 0 0 0\n1\nProperties=species:S:1:pos:R:3\nO 1 0 0\n";
        std::fs::write(&input, text).unwrap();
        if dir.join("T.extxyz").exists() {
            let mut c = cmd(Some(input.to_str().unwrap()), Some(dir.to_str().unwrap()));
            c.end = Some(0);
            let err = run(&c).unwrap_err().to_string();
            assert!(err.contains("identical"), "{err}");
            assert_eq!(std::fs::read_to_string(&input).unwrap(), text, "the input was rewritten");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Review of the D6-1 fix: split per frame, a product is never the input by name, but
    /// one can be a link to it, and writing frame 0 through the link truncated the input
    #[cfg(unix)]
    #[test]
    fn a_per_frame_product_linked_to_the_input_is_refused() {
        let dir = std::env::temp_dir().join(format!("ferro_convert_link_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let input = dir.join("x.xyz");
        let text = "1\n\nO 0 0 0\n1\n\nO 1 0 0\n";
        std::fs::write(&input, text).unwrap();
        let first = ferro_io::numbered_paths(&dir.join("x.vasp"), ferro_io::Format::Poscar, &[0, 1]).remove(0);
        std::os::unix::fs::symlink(&input, &first).unwrap();
        let mut c = cmd(Some(input.to_str().unwrap()), Some(dir.to_str().unwrap()));
        c.format_out = Some("vasp".into());
        let err = run(&c).unwrap_err().to_string();
        assert!(err.contains("identical"), "{err}");
        assert_eq!(std::fs::read_to_string(&input).unwrap(), text, "the input was rewritten");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Review R7-4: `-s` goes into the product name, and convert never checked it, so
    /// `-s a/../../x` wrote outside `-o`. Refused before the input is opened.
    #[test]
    fn a_suffix_that_could_leave_the_output_is_refused() {
        let dir = std::env::temp_dir().join(format!("ferro_convert_suffix_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let out = dir.join("out");
        let mut c = cmd(Some("no/such/input.extxyz"), Some(out.to_str().unwrap()));
        c.suffix = Some("a/../../x".into());
        let err = run(&c).unwrap_err().to_string();
        assert!(err.contains("in -s"), "{err}");
        assert!(!dir.exists(), "nothing may be created for a refused suffix");
    }

    /// The product name comes from the resolved input: `-i .` in a DeePMD system is the
    /// directory's name, and a DeePMD directory keeps its whole name, so DP-GEN's
    /// data.000 and data.001 are two products, not one `data` overwritten
    #[test]
    fn a_deepmd_directory_names_the_product_whole() {
        let root = std::env::temp_dir().join(format!("ferro_convert_dp_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let read = ReadArgs { units: Some(ferro_io::LammpsUnits::Metal), ..ReadArgs::default() };
        let mut t = read_trajectory(&fixture(), &read).unwrap();
        t.frames.truncate(1);
        let out = root.join("out");
        for sys in ["data.000", "data.001"] {
            ferro_io::write_deepmd_npy(&t, &root.join(sys)).unwrap();
            run(&cmd(root.join(sys).to_str(), out.to_str())).unwrap_or_else(|e| panic!("{sys}: {e:#}"));
            assert!(out.join(format!("{sys}.extxyz")).is_file(), "missing {sys}.extxyz");
        }
        // `DIR/.` is the directory itself, not a hidden `..extxyz`
        run(&cmd(root.join("data.000/.").to_str(), root.join("dot").to_str())).unwrap();
        assert!(root.join("dot/data.000.extxyz").is_file());
        let _ = std::fs::remove_dir_all(&root);
    }

    /// Without --format-out there is nothing to name the target format: refused before
    /// anything is read, with a line to copy
    #[test]
    fn a_missing_format_is_refused_with_a_usable_hint() {
        let mut c = cmd(Some("no_such_input.xyz"), Some("out"));
        c.format_out = None;
        let err = run(&c).unwrap_err().to_string();
        assert!(err.contains("-o out --format-out extxyz"), "should give a line to copy: {err}");
    }

    /// -o is a directory, created when missing (no question, no --mkdir). Products are
    /// named after the input: one STEM_NNNN.EXT per frame for a single-structure format,
    /// one STEM.EXT for a trajectory format
    #[test]
    fn output_is_a_directory_created_on_demand_and_named_after_the_input() {
        let root = std::env::temp_dir().join(format!("ferro_convert_dir_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        for (ext, want) in [
            ("cif", vec!["43Z43P15A_NPT_5_0000.cif", "43Z43P15A_NPT_5_0004.cif"]),
            (".vasp", vec!["43Z43P15A_NPT_5_0000.vasp", "43Z43P15A_NPT_5_0004.vasp"]),
            ("extxyz", vec!["43Z43P15A_NPT_5.extxyz"]),
        ] {
            let dir = root.join(ext.trim_start_matches('.')).join("nested");
            let mut c = cmd(fixture().to_str(), dir.to_str());
            c.read.units = Some(ferro_io::LammpsUnits::Metal);
            c.format_out = Some(ext.into());
            run(&c).unwrap_or_else(|e| panic!("--format-out {ext}: {e}"));
            for name in want {
                assert!(dir.join(name).is_file(), "--format-out {ext}: missing {name}");
            }
        }
        let _ = std::fs::remove_dir_all(&root);
    }

    /// `-N` is `--number`, as in `dataset filter` (review D-15)
    #[test]
    fn short_n_is_number() {
        #[derive(clap::Parser, Debug)]
        struct Wrap {
            #[command(flatten)]
            cmd: ConvertCmd,
        }
        use clap::Parser;
        let w = Wrap::try_parse_from(["convert", "-i", "a.xyz", "-o", "b.xyz", "-N", "3"]).unwrap();
        assert_eq!(w.cmd.number, Some(3));
        assert!(Wrap::try_parse_from(["convert", "-i", "a.xyz", "-o", "b.xyz", "-N", "3", "--stride", "2"]).is_err());
    }

    /// Review D-M15: bad values and an unknown target format fail before -o is created
    /// or the input read, leaving no empty directory behind
    #[test]
    fn bad_values_fail_before_the_directory_is_made() {
        let dir = std::env::temp_dir().join(format!("ferro_d_m15_convert_must_not_exist_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        type Case<'a> = (fn(&mut ConvertCmd), &'a str);
        // A missing --format-out has its own test (a_missing_format_is_refused_with_a_usable_hint)
        let cases: [Case; 4] = [
            (|c| c.stride = Some(0), "stride must be at least 1"),
            (|c| c.number = Some(0), "number must be at least 1"),
            (|c| { c.start = Some(5); c.end = Some(2); }, "start 5 is past end 2"),
            (|c| c.format_out = Some("nosuchfmt".into()), "unsupported output format"),
        ];
        for (tweak, want) in cases {
            let mut c = cmd(Some("no_such_input.xyz"), dir.to_str());
            tweak(&mut c);
            let err = format!("{:#}", run(&c).unwrap_err());
            assert!(err.contains(want), "should report '{want}', got {err}");
            assert!(!dir.exists(), "'{want}': a bad value must not create the -o directory");
        }
    }

    /// A name without an extension (POSCAR) is the stem as a whole
    #[test]
    fn an_input_without_extension_names_the_product_whole() {
        let dir = std::env::temp_dir().join(format!("ferro_convert_noext_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let read = ReadArgs { units: Some(ferro_io::LammpsUnits::Metal), ..ReadArgs::default() };
        let mut t = read_trajectory(&fixture(), &read).unwrap();
        t.frames.truncate(1);
        let poscar = dir.join("POSCAR");
        ferro_io::write(&t, &poscar, &ferro_io::WriteOptions::default()).unwrap();
        run(&cmd(poscar.to_str(), dir.join("out").to_str())).unwrap();
        // Written as extxyz, not as the POSCAR its name would suggest
        let text = std::fs::read_to_string(dir.join("out/POSCAR.extxyz")).unwrap();
        assert!(text.contains("Properties="), "POSCAR.extxyz is not extxyz:\n{text}");
        // --format-out is checked on its own: a POSCAR-named product does not make it valid
        let mut c = cmd(poscar.to_str(), dir.join("bad").to_str());
        c.format_out = Some("nosuchfmt".into());
        let err = format!("{:#}", run(&c).unwrap_err());
        assert!(err.contains("unsupported output format"), "{err}");
        assert!(!dir.join("bad").exists(), "an unknown format must not create -o");
        let _ = std::fs::remove_dir_all(&dir);
    }

    fn fixture() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../tests/43Z43P15A_NPT_5.lammpstrj")
    }

    #[test]
    fn test_frame_range_is_validated_before_the_file_is_read() {
        // The input does not exist: reading it first would report "cannot open", not the parameter error
        let mut c = cmd(Some("no_such_file.dump"), Some("out"));
        c.start = Some(9);
        c.end = Some(2);
        let err = run(&c).unwrap_err();
        assert!(err.to_string().contains("start 9 is past end 2"), "{err}");

        let mut c = cmd(Some("no_such_file.dump"), Some("out"));
        c.stride = Some(0);
        assert!(run(&c).unwrap_err().to_string().contains("stride must be at least 1"));

        let mut c = cmd(Some("no_such_file.dump"), Some("out"));
        c.number = Some(0);
        assert!(run(&c).unwrap_err().to_string().contains("number must be at least 1"));
    }

    #[test]
    fn test_selecting_nothing_is_an_error_that_names_the_available_range() {
        let out = std::env::temp_dir().join(format!("ferro_convert_empty_{}", std::process::id()));
        let mut c = cmd(fixture().to_str(), out.to_str());
        c.start = Some(99);
        let err = run(&c).unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("no frames selected"), "{msg}");
        assert!(msg.contains("0..=4"), "the error should name the available range: {msg}");
        assert!(!out.exists(), "selecting nothing must leave no directory");
    }

    /// Several frames to CIF: one file per frame, one data_ block per file. VESTA and the
    /// like read only the first block, so a multi-block file would show frame 0 alone
    #[test]
    fn test_cif_is_written_one_frame_per_file() {
        let dir = std::env::temp_dir().join(format!("ferro_convert_cif_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let mut c = cmd(fixture().to_str(), dir.to_str());
        c.format_out = Some("cif".into());
        c.read.units = Some(ferro_io::LammpsUnits::Metal);
        run(&c).unwrap();
        for i in 0..5 {
            let p = dir.join(format!("43Z43P15A_NPT_5_{i:04}.cif"));
            let text = std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
            assert_eq!(text.matches("data_").count(), 1, "{} should hold one data_ block", p.display());
        }
        assert!(!dir.join("43Z43P15A_NPT_5.cif").exists(), "no multi-block CIF should be written");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// 输出的原子按 (Z, 符号) 排：Zn Al P O → O Al P Zn。每个原子的坐标与力
    /// 跟着自己走；逐帧取置换，第 1 帧的原子顺序与第 0 帧不同也照样排对
    #[test]
    fn atoms_are_written_in_atomic_number_order() {
        use ferro_core::{Atom, Cell, Frame};
        use nalgebra::{Matrix3, Vector3};
        let frame_of = |elements: &[&str]| {
            let mut f = Frame::with_cell(Cell::from_matrix(Matrix3::identity() * 10.0), [true; 3]);
            // 坐标与力都由元素决定，排序后能逐原子核对是否跟对了
            let x = |e: &str| match e { "O" => 1.0, "Al" => 2.0, "P" => 3.0, _ => 4.0 };
            f.set_atoms(elements.iter().map(|e| Atom::new(*e, Vector3::new(x(e), 0.5, 0.5))));
            f.set_forces(Some(elements.iter().map(|e| Vector3::new(-x(e), 0.0, 0.0)).collect())).unwrap();
            f
        };
        let dir = std::env::temp_dir().join(format!("ferro_convert_sort_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let input = dir.join("in.extxyz");
        let t = Trajectory {
            frames: vec![frame_of(&["Zn", "Al", "P", "O"]), frame_of(&["O", "P", "Zn", "Al"])],
            metadata: Default::default(),
        };
        ferro_io::write(&t, &input, &ferro_io::WriteOptions::default()).unwrap();

        let output = dir.join("out");
        run(&cmd(input.to_str(), output.to_str())).unwrap();
        let output = output.join("in.extxyz");
        let back = read_trajectory(&output, &ReadArgs::default()).unwrap();
        for (k, f) in back.frames.iter().enumerate() {
            let order: Vec<&str> = f.atoms().map(|a| a.element).collect();
            assert_eq!(order, ["O", "Al", "P", "Zn"], "frame {k} should be in atomic-number order");
            let forces = f.forces().expect("forces should be written");
            for (a, fv) in f.atoms().zip(forces) {
                assert_eq!(fv.x, -a.position.x, "frame {k}: the force of {} did not move with its atom", a.element);
            }
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_wants_help_only_without_input() {
        assert!(wants_help(&cmd(None, None)));
        assert!(wants_help(&cmd(None, Some("out.xyz"))));
        assert!(!wants_help(&cmd(Some("in.xyz"), None)));
    }

    /// 有输入却没有输出是**用法错误**，不是求助：报错而不是把帮助页当成功输出，
    /// 否则 shell 里 `ferro convert -i a.xyz && next` 会把漏参数当成转换完成
    #[test]
    fn test_missing_output_is_an_error_not_a_help_page() {
        let err = run(&cmd(Some("in.xyz"), None)).unwrap_err();
        assert!(err.to_string().contains("-o"), "{err}");
    }

    /// A missing input is reported as such and leaves no -o directory; a -o yet to be
    /// made that reads like a file name (`out.extxyz`) is refused with the directory form;
    /// a -o that is an existing file is refused before the input is opened (D6-4); a directory
    /// name that only starts like a POSCAR is used
    #[test]
    fn a_missing_input_or_a_file_like_output_makes_no_directory() {
        let root = std::env::temp_dir().join(format!("ferro_convert_nodir_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let err = format!("{:#}", run(&cmd(Some("no_such_input.dump"), root.join("o").to_str())).unwrap_err());
        assert!(err.contains("cannot open"), "{err}");
        for name in ["out.extxyz", "POSCAR", "CONTCAR.relaxed"] {
            let err = format!("{:#}", run(&cmd(fixture().to_str(), root.join(name).to_str())).unwrap_err());
            assert!(err.contains("looks like a file name"), "{name}: {err}");
        }
        assert!(!root.exists(), "neither may create a directory");
        // An existing file as -o is refused before the input is opened
        std::fs::create_dir_all(&root).unwrap();
        std::fs::write(root.join("taken"), "").unwrap();
        let err = format!("{:#}", run(&cmd(Some("no_such_input.dump"), root.join("taken").to_str())).unwrap_err());
        assert!(err.contains("exists and is not a directory"), "{err}");
        // A directory name that only starts like a POSCAR is used as one
        for name in ["poscars", "POSCAR_frames"] {
            let mut c = cmd(fixture().to_str(), root.join(name).to_str());
            c.read.units = Some(ferro_io::LammpsUnits::Metal);
            run(&c).unwrap_or_else(|e| panic!("{name}: {e:#}"));
            assert!(root.join(name).is_dir(), "{name}");
        }
        // An existing directory is used whatever its name
        std::fs::create_dir_all(root.join("run.xyz")).unwrap();
        let mut c = cmd(fixture().to_str(), root.join("run.xyz").to_str());
        c.read.units = Some(ferro_io::LammpsUnits::Metal);
        run(&c).unwrap();
        let _ = std::fs::remove_dir_all(&root);
    }

    /// Splitting a multi-frame file into per-frame files in its own directory writes
    /// x_NNNN.EXT, never the input, so it is not "identical paths"
    #[test]
    fn splitting_in_place_is_not_the_same_file() {
        let dir = std::env::temp_dir().join(format!("ferro_convert_split_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let read = ReadArgs { units: Some(ferro_io::LammpsUnits::Metal), ..ReadArgs::default() };
        let mut t = read_trajectory(&fixture(), &read).unwrap();
        t.frames.truncate(2);
        let input = dir.join("x.extxyz");
        ferro_io::write(&t, &input, &ferro_io::WriteOptions::default()).unwrap();
        let mut c = cmd(input.to_str(), dir.to_str());
        c.format_out = Some("xyz".into());
        run(&c).unwrap();
        let mut c = cmd(input.to_str(), dir.to_str());
        c.format_out = Some("vasp".into());
        run(&c).unwrap();
        assert!(dir.join("x_0000.vasp").is_file() && dir.join("x_0001.vasp").is_file());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// -s tags the product, so same-named inputs from two runs can share one -o
    #[test]
    fn suffix_is_the_last_segment_of_the_product_name() {
        let dir = std::env::temp_dir().join(format!("ferro_convert_suffix_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut c = cmd(fixture().to_str(), dir.to_str());
        c.read.units = Some(ferro_io::LammpsUnits::Metal);
        c.suffix = Some("700K".into());
        run(&c).unwrap();
        assert!(dir.join("43Z43P15A_NPT_5_700K.extxyz").is_file());
        let _ = std::fs::remove_dir_all(&dir);
    }
}
