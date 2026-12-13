//! Argument groups shared by several subcommands, flattened in with
//! `#[command(flatten)]` so each subcommand declares them once instead of copying
//! the fields.

use anyhow::{anyhow, Result};
use clap::builder::TypedValueParser;
use clap::Args;
use ferro_analysis::GroupBy;
use ferro_core::{Frame, Trajectory, TrajectoryMetadata};
use ferro_io::{AtomStyle, Format, LammpsUnits, ReadEach};
use std::path::{Path, PathBuf};

use crate::batch;
use crate::io_dispatch::{check_read_args, read_frames_quietly, read_trajectory};

/// A count of at least one (`--last-n`, `--ncore`, `build --dims`): 0 is a usage error. clap's own
/// range parser would print the bound as `1..18446744073709551615` (review 2026-11-06 D15,
/// 2026-12-10 F6-2: --dims had this, --last-n the range parser, --ncore nothing).
pub(crate) fn at_least_one(v: &str) -> std::result::Result<usize, String> {
    match v.parse::<usize>() {
        Ok(n) if n >= 1 => Ok(n),
        _ => Err(format!("expects a whole number >= 1, got `{v}`")),
    }
}

/// Reading choices a file name cannot carry. Shared by every command that reads
/// a structure or trajectory through `io_dispatch::read_trajectory`.
#[derive(Args, Clone, Debug, Default)]
pub struct ReadArgs {
    /// Read the input as this format, not by its name or content: qe/in, vasp/outcar, …
    #[arg(long, value_name = "FMT", value_parser = |s: &str| Format::from_label(s).map_err(|e| e.to_string()))]
    pub format_in: Option<Format>,

    /// LAMMPS units of a dump's velocity/force columns: real (Å/fs, kcal/mol/Å) or
    /// metal (Å/ps, eV/Å); required when the dump has them (never guessed)
    #[arg(
        long,
        value_name = "UNITS",
        value_parser = clap::builder::PossibleValuesParser::new(LammpsUnits::NAMES.map(|(n, _)| n))
            .map(|s| s.parse::<LammpsUnits>().expect("PossibleValuesParser admits only these names")),
    )]
    pub units: Option<LammpsUnits>,

    /// LAMMPS data atom style; required to read .data/.lmp/.lammps (never guessed)
    #[arg(
        long,
        value_name = "STYLE",
        value_parser = clap::builder::PossibleValuesParser::new(AtomStyle::NAMES.map(|(n, _)| n))
            .map(|s| s.parse::<AtomStyle>().expect("PossibleValuesParser admits only these names")),
    )]
    pub atom_style: Option<AtomStyle>,

    /// LAMMPS dump without an element column: type number → element, e.g. 1=Zr,2=P,3=O
    #[arg(long, value_name = "MAP", value_parser = parse_type_map)]
    pub type_map: Option<TypeMap>,
}

/// `--type-map` 的值。包一层：clap 把 `Option<Vec<T>>` 字段当作「可给多个值的参数」，
/// 解析器整体返回一个 Vec 会在取值时类型不符而 panic
#[derive(Clone, Debug)]
pub struct TypeMap(pub Vec<(u32, String)>);

/// `1=Zr,2=P,3=O` → [(1, "Zr"), …]. Whether the symbols are elements is ferro-io's to check;
/// this is syntax and repeats only.
///
/// ferro-py has a second implementation, `parse_type_map` in `ferro/cli.py`: the binding takes
/// the parsed mapping, so it parses in Python. Kept apart on purpose, change both (R6, review
/// 2026-10-30 A6-L10).
fn parse_type_map(s: &str) -> Result<TypeMap> {
    let mut map: Vec<(u32, String)> = Vec::new();
    for item in s.split(',') {
        let (t, e) = item.split_once('=')
            .ok_or_else(|| anyhow!("{item:?} is not TYPE=ELEMENT (e.g. 1=Zr,2=O)"))?;
        let t: u32 = t.trim().parse().map_err(|_| anyhow!("type {t:?} is not a number"))?;
        if map.iter().any(|(k, _)| *k == t) {
            return Err(anyhow!("type {t} is given twice"));
        }
        map.push((t, e.trim().to_string()));
    }
    Ok(TypeMap(map))
}

/// Input/output and run-wide options carried by every analysis subcommand.
#[derive(Args, Clone, Debug)]
pub struct CommonArgs {
    /// Input file(s); glob patterns allowed — quote them so the shell leaves them alone
    #[arg(short, long, required = true, num_args = 1.., value_name = "FILE")]
    pub input: Vec<PathBuf>,

    /// Directory to write every product into (default: current dir)
    #[arg(short, long, value_name = "DIR")]
    pub output: Option<PathBuf>,

    /// Batch tag, the last segment of every product name:
    /// <command>[_<table>][_<selection>][_<input>]_<suffix>.<ext>
    #[arg(short, long, value_name = "SUFFIX")]
    pub suffix: Option<String>,

    /// Create the output directory without asking (required when there is no terminal)
    #[arg(long)]
    pub mkdir: bool,

    /// Use only the last N frames (skip equilibration)
    // 0 is refused here: it used to read every file and then fail as "trajectory is empty".
    #[arg(long, value_parser = at_least_one)]
    pub last_n: Option<usize>,

    /// Parallel threads (default: all CPU cores)
    // 0 is refused: rayon took it as "every core", which nobody asked for (review 2026-12-10 F6-2)
    #[arg(long, value_parser = at_least_one)]
    pub ncore: Option<usize>,

    #[command(flatten)]
    pub read: ReadArgs,
}

impl CommonArgs {
    /// Expands `-i` and checks, before any file is read, that the inputs can be
    /// read with the options given (a LAMMPS data file needs `--atom-style`,
    /// `--type-map` only fits a LAMMPS dump).
    pub fn inputs(&self) -> Result<Vec<PathBuf>> {
        batch::check_suffix(self.suffix.as_deref())?;
        let inputs = batch::expand_trajectories(&self.input)?;
        for p in &inputs {
            check_read_args(p, &self.read)?;
        }
        Ok(inputs)
    }

    /// Applies `--ncore` to the global rayon pool. Call once, before any analysis.
    ///
    /// `map chg-sdf` (`cmd/map.rs::run_chg_sdf`) repeats the line: it has no `CommonArgs`.
    /// Two sites on purpose, see the note there.
    pub fn init_threads(&self) {
        if let Some(n) = self.ncore {
            rayon::ThreadPoolBuilder::new().num_threads(n).build_global().ok();
        }
    }

    /// Reads one trajectory and applies `--last-n`, the skip-equilibration step every
    /// analysis subcommand performs.
    pub fn load(&self, path: &Path) -> Result<Trajectory> {
        let mut traj = read_trajectory(path, &self.read)?;
        // Dropped in place: `tail` would copy the kept frames (review 2026-12-09 E6-1)
        if let Some(n) = self.last_n {
            let start = traj.n_frames().saturating_sub(n);
            traj.frames.drain(..start);
        }
        Ok(traj)
    }

    /// [`Self::load`] frame by frame: the frames of one input with `--last-n` applied, read
    /// as often as the analysis needs and never held whole.
    pub fn frames<'a>(&'a self, path: &'a Path) -> Frames<'a> {
        Frames { path, read: &self.read, last_n: self.last_n, skip: None, noticed: false, held: None }
    }

    /// Builds the naming/placement bundle for this run.
    ///
    /// `label` says what was analysed and lands in the file name; pass `None` for the
    /// modes that have no type selection (`sq`, `net`) and for `map`, which puts its
    /// selection (`--elements`, `Q<n>`) into each per-input product name itself.
    pub fn out(&self, label: Option<String>) -> crate::batch::Output {
        crate::batch::Output {
            dir: self.output.clone(),
            label,
            suffix: self.suffix.clone(),
            mkdir: self.mkdir,
        }
    }
}

/// One input read frame by frame ([`CommonArgs::frames`]): a chunk of frames is held at a
/// time, never the trajectory (review 2026-12-10 F8-1, D2 step 2).
pub struct Frames<'a> {
    path: &'a Path,
    read: &'a ReadArgs,
    last_n: Option<usize>,
    /// The frames `--last-n` drops, known once the file has been counted
    skip: Option<usize>,
    /// Whether the reader's notices are printed: a file read twice says them once
    noticed: bool,
    /// The trajectory of a format `read_each` reads whole anyway (`Format::streamed`): held
    /// from the first read, so a second read costs no second parse (review of 5f8049d)
    held: Option<Trajectory>,
}

impl Frames<'_> {
    /// Hands the frames on in order, in chunks of two frames per thread, the batch
    /// `par_map_in_order` maps at once. With `--last-n` the first call counts the frames in a
    /// read of its own beforehand: holding the last N to drop the rest held N frames, which a
    /// `--last-n` of half a long trajectory makes as large as the whole read. A format read
    /// whole anyway is parsed once and held for every later read.
    ///
    /// Returns the trajectory's metadata, as the whole read gives it.
    pub fn chunks(&mut self, mut each: impl FnMut(&[Frame]) -> Result<()>) -> Result<TrajectoryMetadata> {
        let skip = match (self.skip, self.last_n) {
            (Some(s), _) => s,
            (None, None) => 0,
            (None, Some(n)) => self.read_through(|_, _| Ok(()))?.n_frames.saturating_sub(n),
        };
        self.skip = Some(skip);
        let batch = 2 * rayon::current_num_threads();
        let mut chunk = Vec::with_capacity(batch);
        let read = self.read_through(|k, frame| {
            if k >= skip {
                chunk.push(frame.clone());
                if chunk.len() == batch {
                    each(&chunk)?;
                    chunk.clear();
                }
            }
            Ok(())
        })?;
        if !chunk.is_empty() {
            each(&chunk)?;
        }
        Ok(read.metadata)
    }

    /// The trajectory of a format read whole anyway (`Format::streamed` is false), `--last-n`
    /// applied as [`CommonArgs::load`] does; for a format read frame by frame, these `Frames`
    /// back, to be read so. Taken by value: once the trajectory is taken nothing is held, and a
    /// later read would parse the file again (Gemini review of ee0fc76). For an
    /// analysis that keeps a part of every frame (`TrackedFrames`): the whole trajectory is in
    /// memory regardless, so a kept copy beside it only raised the peak above the whole read,
    /// and handing the frames on by value freed nothing the copy could reuse (macOS malloc
    /// keeps the arrays of a parse for their own size; Gemini review of 91b3937).
    pub fn into_held(mut self) -> Result<std::result::Result<Trajectory, Self>> {
        self.hold()?;
        let Some(mut traj) = self.held.take() else { return Ok(Err(self)) };
        if let Some(n) = self.last_n {
            let start = traj.n_frames().saturating_sub(n);
            traj.frames.drain(..start);
        }
        Ok(Ok(traj))
    }

    /// Parses a format `read_each` reads whole anyway, once, into `held` (its notices
    /// printed by the whole read).
    fn hold(&mut self) -> Result<()> {
        if !self.noticed && !self.read.format_in.map_or_else(|| Format::detect(self.path), Ok)?.streamed() {
            self.held = Some(read_trajectory(self.path, self.read)?);
            self.noticed = true;
        }
        Ok(())
    }

    /// One read of the file, its frames handed to `each`.
    fn read_through(&mut self, mut each: impl FnMut(usize, &Frame) -> Result<()>) -> Result<ReadEach> {
        self.hold()?;
        if let Some(traj) = &self.held {
            for (k, frame) in traj.frames.iter().enumerate() {
                each(k, frame)?;
            }
            return Ok(ReadEach { n_frames: traj.n_frames(), metadata: traj.metadata.clone(), ..Default::default() });
        }
        let summary = read_frames_quietly(self.path, self.read, each)?;
        if !self.noticed {
            crate::report::notices(self.path, &summary.report.warnings);
            self.noticed = true;
        }
        Ok(summary)
    }
}

/// Type selection for the pair/triplet analyses.
///
/// Flattened into `gr` and `angle` only — **not `sq`**, whose partials are always all
/// written.
///
/// Two mutually exclusive groups: `-a/-b/-c` pick chemical elements, `-x/-y/-z` pick
/// site labels. Position carries meaning — the first slot is the centre for a pair and
/// end A for a triplet — so the order the caller wrote is preserved downstream rather
/// than being re-sorted by atomic number.
#[derive(Args, Clone, Debug, Default)]
pub struct SelectArgs {
    /// Centre element (gr) or end atom A (angle); requires -b
    #[arg(short = 'a', long)]
    pub atom_a: Option<String>,

    /// Neighbour element (gr) or centre atom B (angle); requires -a
    #[arg(short = 'b', long)]
    pub atom_b: Option<String>,

    /// End atom C by element (angle only); requires -a -b
    #[arg(short = 'c', long)]
    pub atom_c: Option<String>,

    /// Centre site label (gr) or end atom A (angle); requires -y
    #[arg(short = 'x', long)]
    pub label_x: Option<String>,

    /// Neighbour site label (gr) or centre atom B (angle); requires -x
    #[arg(short = 'y', long)]
    pub label_y: Option<String>,

    /// End atom C by site label (angle only); requires -x -y
    #[arg(short = 'z', long)]
    pub label_z: Option<String>,
}

impl SelectArgs {
    /// Resolves the grouping mode and the three slots, rejecting a mixed selection.
    pub fn resolve(&self) -> Result<(GroupBy, [Option<String>; 3])> {
        let by_elem = [&self.atom_a, &self.atom_b, &self.atom_c];
        let by_label = [&self.label_x, &self.label_y, &self.label_z];
        let n_elem = by_elem.iter().filter(|x| x.is_some()).count();
        let n_label = by_label.iter().filter(|x| x.is_some()).count();

        if n_elem > 0 && n_label > 0 {
            return Err(anyhow!(
                "-a/-b/-c (by element) and -x/-y/-z (by label) are mutually exclusive; use one group"
            ));
        }
        let slots = if n_label > 0 { by_label } else { by_elem };
        let mode = if n_label > 0 { GroupBy::Label } else { GroupBy::Element };
        Ok((mode, [slots[0].clone(), slots[1].clone(), slots[2].clone()]))
    }

    /// Pair selection for gr: either both members or neither.
    ///
    /// `sq` used to share this and no longer does — it has no type selection at all.
    pub fn resolve_pair(&self) -> Result<(GroupBy, Option<(String, String)>)> {
        let (mode, slots) = self.resolve()?;
        if slots[2].is_some() {
            return Err(anyhow!("-c / -z applies to the angle command only"));
        }
        match (&slots[0], &slots[1]) {
            (Some(a), Some(b)) => Ok((mode, Some((a.clone(), b.clone())))),
            (None, None) => Ok((mode, None)),
            _ => Err(anyhow!(
                "pair filter needs both members: -a CENTRE -b NEIGHBOUR (by element) \
                 or -x CENTRE -y NEIGHBOUR (by label)"
            )),
        }
    }

    /// Triplet selection for angle: all three or none.
    pub fn resolve_triplet(&self) -> Result<(GroupBy, Option<[String; 3]>)> {
        let (mode, slots) = self.resolve()?;
        match slots {
            [Some(a), Some(b), Some(c)] => Ok((mode, Some([a, b, c]))),
            [None, None, None] => Ok((mode, None)),
            _ => Err(anyhow!(
                "angle filter needs all three: -a END_A -b CENTRE -c END_C (by element) \
                 or -x END_A -y CENTRE -z END_C (by label)"
            )),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sel(a: Option<&str>, b: Option<&str>, c: Option<&str>, x: Option<&str>) -> SelectArgs {
        SelectArgs {
            atom_a: a.map(str::to_string),
            atom_b: b.map(str::to_string),
            atom_c: c.map(str::to_string),
            label_x: x.map(str::to_string),
            ..Default::default()
        }
    }

    #[test]
    fn test_mixed_groups_rejected() {
        let s = sel(Some("P"), None, None, Some("P_0"));
        assert!(s.resolve().is_err(), "元素组与标签组不能混用");
    }

    #[test]
    fn test_pair_needs_both_members() {
        assert!(sel(Some("P"), None, None, None).resolve_pair().is_err());
        assert!(sel(None, None, None, None).resolve_pair().is_ok(), "两个都不给是合法的");
        let (_, pair) = sel(Some("P"), Some("O"), None, None).resolve_pair().unwrap();
        assert_eq!(pair, Some(("P".into(), "O".into())), "顺序原样保留,中心在前");
    }

    #[test]
    fn last_n_must_be_at_least_one() {
        use clap::Parser;
        #[derive(Parser)]
        struct Cli {
            #[command(flatten)]
            common: CommonArgs,
        }
        let parse = |n: &str| Cli::try_parse_from(["ferro", "-i", "x.xyz", "--last-n", n]);
        // The bound is said in words, not as clap's `1..18446744073709551615` (review 2026-12-10 F6-2)
        let err = parse("0").err().expect("--last-n 0 is refused").to_string();
        assert!(err.contains("expects a whole number >= 1, got `0`"), "{err}");
        assert_eq!(parse("1").unwrap().common.last_n, Some(1));
        // --ncore 0 was taken by rayon as "every core", silently (review 2026-12-10 F6-2)
        let ncore = |n: &str| Cli::try_parse_from(["ferro", "-i", "x.xyz", "--ncore", n]);
        let err = ncore("0").err().expect("--ncore 0 is refused").to_string();
        assert!(err.contains("expects a whole number >= 1, got `0`"), "{err}");
        assert_eq!(ncore("2").unwrap().common.ncore, Some(2));
    }

    #[test]
    fn load_keeps_the_last_n_frames() {
        use clap::Parser;
        #[derive(Parser)]
        struct Cli {
            #[command(flatten)]
            common: CommonArgs,
        }
        let input = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/70Z30P00A_NVT_5.lammpstrj");
        let load = |n: &str| Cli::try_parse_from(["ferro", "-i", input, "--last-n", n]).unwrap()
            .common.load(Path::new(input)).unwrap();
        let all = read_trajectory(Path::new(input), &Cli::try_parse_from(["ferro", "-i", input]).unwrap().common.read)
            .unwrap();
        assert_eq!(all.n_frames(), 5);
        let want = all.tail(2);
        let got = load("2");
        assert_eq!(got.n_frames(), 2);
        for (g, w) in got.frames.iter().zip(&want.frames) {
            assert_eq!((g.step, g.positions()), (w.step, w.positions()));
        }
        assert_eq!(load("99").n_frames(), 5, "more than there are keeps them all");
    }

    /// Frames::chunks hands on the frames load keeps, in order, however often it is called
    #[test]
    fn frames_hand_on_what_load_keeps() {
        use clap::Parser;
        #[derive(Parser)]
        struct Cli {
            #[command(flatten)]
            common: CommonArgs,
        }
        let input = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/43Z43P15A_NPT_5.lammpstrj");
        for args in [vec![], vec!["--last-n", "3"], vec!["--last-n", "99"]] {
            let common = Cli::try_parse_from([&["ferro", "-i", input][..], &args].concat()).unwrap().common;
            let want = common.load(Path::new(input)).unwrap();
            let mut frames = common.frames(Path::new(input));
            for pass in 0..2 {
                let mut got = Vec::new();
                frames.chunks(|chunk| {
                    assert!(!chunk.is_empty());
                    got.extend(chunk.iter().map(|f| (f.step, f.positions().to_vec())));
                    Ok(())
                }).unwrap();
                let want: Vec<_> = want.frames.iter().map(|f| (f.step, f.positions().to_vec())).collect();
                assert_eq!(got, want, "{args:?}, pass {pass}");
            }
        }
    }

    /// Frames::into_held gives what load gives for a format read whole, before or after a
    /// read by chunks, and nothing for a streamed one
    #[test]
    fn frames_into_held_is_load_for_a_whole_read_format() {
        use clap::Parser;
        #[derive(Parser)]
        struct Cli {
            #[command(flatten)]
            common: CommonArgs,
        }
        let outcar = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/vasp_OUTCAR_2frames");
        let steps_and_positions = |t: &Trajectory| t.frames.iter().map(|f| (f.step, f.positions().to_vec())).collect::<Vec<_>>();
        for args in [vec![], vec!["--last-n", "1"], vec!["--last-n", "99"]] {
            let common = Cli::try_parse_from([&["ferro", "-i", outcar][..], &args].concat()).unwrap().common;
            let want = steps_and_positions(&common.load(Path::new(outcar)).unwrap());
            let alone = common.frames(Path::new(outcar)).into_held().unwrap().ok().expect("an OUTCAR is read whole");
            assert_eq!(steps_and_positions(&alone), want, "{args:?}");
            let mut frames = common.frames(Path::new(outcar));
            frames.chunks(|_| Ok(())).unwrap();
            assert_eq!(steps_and_positions(&frames.into_held().unwrap().ok().unwrap()), want, "{args:?}, after chunks");
        }
        let dump = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/43Z43P15A_NPT_5.lammpstrj");
        let common = Cli::try_parse_from(["ferro", "-i", dump]).unwrap().common;
        // A streamed format gives the Frames back, and they read as before
        let mut back = common.frames(Path::new(dump)).into_held().unwrap().expect_err("a dump is read frame by frame");
        let mut n = 0;
        back.chunks(|chunk| { n += chunk.len(); Ok(()) }).unwrap();
        assert_eq!(n, common.load(Path::new(dump)).unwrap().n_frames());
    }

    /// A format read whole anyway (an OUTCAR) is parsed once: the count `--last-n` makes and
    /// every later pass read the held trajectory, so they succeed with the file gone
    /// (review of 5f8049d: each pass parsed it whole again).
    #[test]
    fn frames_parse_a_whole_read_format_once() {
        use clap::Parser;
        #[derive(Parser)]
        struct Cli {
            #[command(flatten)]
            common: CommonArgs,
        }
        let dir = std::env::temp_dir().join(format!("ferro_frames_held_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let input = dir.join("OUTCAR");
        std::fs::copy(concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/vasp_OUTCAR_2frames"), &input).unwrap();
        let common = Cli::try_parse_from(["ferro", "-i", input.to_str().unwrap(), "--last-n", "1"]).unwrap().common;
        let want: Vec<_> = common.load(&input).unwrap().frames.iter().map(|f| f.positions().to_vec()).collect();
        let mut frames = common.frames(&input);
        let pass = |frames: &mut Frames| {
            let mut got = Vec::new();
            frames.chunks(|chunk| {
                got.extend(chunk.iter().map(|f| f.positions().to_vec()));
                Ok(())
            }).unwrap();
            got
        };
        assert_eq!(pass(&mut frames), want);
        std::fs::remove_dir_all(&dir).unwrap();
        assert_eq!(pass(&mut frames), want, "the second pass read the file again");
    }

    /// Review R7-5: `--type-map` with a non-dump input used to fail only when that file's
    /// turn came, after the dumps before it were read and analysed.
    #[test]
    fn a_type_map_on_a_non_dump_input_fails_before_any_read() {
        use clap::Parser;
        #[derive(Parser)]
        struct Cli {
            #[command(flatten)]
            common: CommonArgs,
        }
        let dump = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/triclinic_2frames.lammpstrj");
        let cp2k = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/cp2k_md_3frames.out");
        let cli = Cli::try_parse_from(["ferro", "-i", dump, cp2k, "--type-map", "1=P"]).unwrap();
        let err = cli.common.inputs().unwrap_err().to_string();
        assert!(err.contains("--type-map") && err.contains("cp2k_md_3frames.out"), "{err}");
        let cli = Cli::try_parse_from(["ferro", "-i", dump, "--type-map", "1=P"]).unwrap();
        assert_eq!(cli.common.inputs().unwrap().len(), 1);
    }

    #[test]
    fn test_pair_rejects_third_slot() {
        assert!(sel(Some("O"), Some("P"), Some("O"), None).resolve_pair().is_err());
    }

    #[test]
    fn test_triplet_is_all_or_nothing() {
        assert!(sel(Some("O"), Some("P"), None, None).resolve_triplet().is_err());
        assert!(sel(Some("O"), Some("P"), Some("O"), None).resolve_triplet().is_ok());
        assert!(sel(None, None, None, None).resolve_triplet().is_ok());
    }

    #[test]
    fn test_label_group_switches_mode() {
        let s = SelectArgs { label_x: Some("P_0".into()), label_y: Some("O_f".into()), ..Default::default() };
        let (mode, _) = s.resolve_pair().unwrap();
        assert!(matches!(mode, GroupBy::Label));
    }

    /// 经 clap 真取一次值：字段类型与解析器返回类型不符时 clap 在取值处 panic，
    /// 帮助页防漂测试只比对参数名，抓不到
    #[test]
    fn test_type_map_through_clap() {
        use clap::Parser;
        #[derive(Parser)]
        struct T { #[command(flatten)] read: ReadArgs }
        let t = T::try_parse_from(["t", "--type-map", "1=Zr, 2=O"]).unwrap();
        assert_eq!(t.read.type_map.unwrap().0, [(1, "Zr".to_string()), (2, "O".to_string())]);
        for bad in ["1=Zr,1=O", "Zr", "a=Zr"] {
            assert!(T::try_parse_from(["t", "--type-map", bad]).is_err(), "{bad} 应被拒");
        }
    }
}
