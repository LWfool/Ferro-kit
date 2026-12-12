//! `ferro dataset filter`: quality selection on an existing dataset.

use super::*;

#[derive(Args, Debug)]
pub struct FilterCmd {
    /// System directories, or a directory holding them (searched recursively)
    #[arg(short, long, required = true, num_args = 1..)]
    pub input: Vec<PathBuf>,

    /// Output root; each system is rebuilt under its path relative to -i (several -i: their common parent).
    /// Omit for a read-only run that only reports.
    #[arg(short, long, value_name = "DIR")]
    pub output: Option<PathBuf>,

    /// Create the output root without asking (required when there is no terminal)
    #[arg(long)]
    pub mkdir: bool,

    // Option 而非 default_value_t（审查 D-4）：要分清「用户给了」与「默认值」——
    // 默认值遇到缺该标签的 system 只关掉这一条，显式给了才报错
    /// Drop frames whose largest force magnitude exceeds this, eV/A; 0 = off   [default: 20]
    #[arg(short = 'f', long, value_name = "EV_PER_A")]
    pub f_max: Option<f64>,

    /// Drop frames whose largest |stress component| exceeds this, GPa; 0 = off  [default: 10]
    // 没有短名：全仓 -s 是批次标记，`filter -s 5` 曾被读成 5 GPa（审查 E2-2）
    #[arg(long, value_name = "GPA")]
    pub s_max: Option<f64>,

    /// First surviving frame to take (0-based, inclusive)          [default: 0]
    #[arg(long, value_name = "N")]
    pub start: Option<usize>,

    /// Last surviving frame to take (0-based, INCLUSIVE)        [default: last]
    #[arg(long, value_name = "N")]
    pub end: Option<usize>,

    /// Take every Nth surviving frame
    #[arg(long, value_name = "N")]
    pub stride: Option<usize>,

    /// Take this many surviving frames, spread evenly
    #[arg(short = 'N', long, value_name = "N", conflicts_with = "stride")]
    pub number: Option<usize>,

    /// Drop frames whose smallest O-O distance is below this, A.
    /// Bare --oo-min uses 2.0; omit the flag to switch the criterion off
    #[arg(long, num_args = 0..=1, default_missing_value = "2.0", value_name = "DMIN")]
    pub oo_min: Option<f64>,

    /// Keep only frames holding a 6-coordinated Al. Bare --al6 takes the cutoff
    /// from the Al-O RDF; give a number to set it by hand
    #[arg(long, num_args = 0..=1, default_missing_value = "auto", value_name = "RCUT", value_parser = parse_al6)]
    pub al6: Option<Al6>,

    /// Shuffle the kept frames before writing, after every criterion has run
    #[arg(long)]
    pub shuffle: bool,

    /// Seed for --shuffle and for --ratio                        [default: 666]
    #[arg(long, value_name = "N")]
    pub seed: Option<u64>,

    /// Frames per output set; 0 keeps everything in one set
    #[arg(long, value_name = "N", default_value_t = DEFAULT_SET_SIZE)]
    pub set_size: usize,

    /// Allow writing into an existing non-empty output directory
    #[arg(long)]
    pub overwrite: bool,

    /// What to write
    #[arg(long = "type", value_enum, default_value_t = OutType::Deepmd)]
    pub out_type: OutType,

    /// Split each system train:valid:test, e.g. 8:1:1 (or 9:1 for train:test)
    #[arg(long, value_name = "A:B:C")]
    pub ratio: Option<String>,
}

/// `--al6`: the Al-O cutoff taken from each system's own RDF, or one given by hand
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Al6 {
    Auto,
    Cutoff(f64),
}

/// `--al6`'s value, parsed once here (review 2026-11-06 D15: the string "auto" used to be
/// interpreted in three places). A NaN or inf parses, for validate to name
fn parse_al6(v: &str) -> std::result::Result<Al6, String> {
    if v == "auto" {
        return Ok(Al6::Auto);
    }
    v.parse::<f64>().map(Al6::Cutoff).map_err(|_| format!("expects a cutoff in Å or nothing, got `{v}`"))
}

impl FilterCmd {
    // Not named f_max() / s_max(): beside the Option fields of those names, the call sites
    // differed only by the parentheses (review 2026-12-09 E5-12)
    /// The `-f` in force: as given, else the default.
    fn f_max_or_default(&self) -> f64 { self.f_max.unwrap_or(DEFAULT_F_MAX) }
    /// The `-s` in force, GPa: as given, else the default.
    fn s_max_gpa(&self) -> f64 { self.s_max.unwrap_or(DEFAULT_S_MAX_GPA) }
}

pub(super) fn run_filter(args: &FilterCmd) -> Result<usize> {
    // Parameter errors surface before the first system is read; the value ranges are
    // FilterParams::validate's alone (review C-2)
    let manual_rcut = match args.al6 {
        Some(Al6::Cutoff(r)) => Some(r),
        None | Some(Al6::Auto) => None,
    };
    let split = filter_split(args)?;
    if args.seed.is_some() && !args.shuffle && split.is_off() {
        bail!("--seed only means something with --shuffle or --ratio");
    }
    if !split.is_off() && args.output.is_none() {
        bail!("--ratio needs an output directory (-o DIR); a read-only run writes nothing");
    }

    let params = FilterParams {
        f_max: args.f_max_or_default(),
        // CLI 收 GPa（用起来顺手），内部一律 eV/Å³
        s_max: convert_pressure(args.s_max_gpa(), PressureUnit::GPa, PressureUnit::EVPerAng3),
        start: args.start.unwrap_or(0),
        end: args.end,
        stride: args.stride.unwrap_or(1),
        number: args.number,
        oo_min: args.oo_min.unwrap_or(0.0),
        shuffle: args.shuffle.then(|| args.seed.unwrap_or(DEFAULT_SEED)),
        // 每个 system 各算各的，此处只放手动值
        al6_rcut: manual_rcut,
    };
    params.validate()?;

    let roots = crate::batch::expand_dirs(&args.input)?;
    let jobs = relative_jobs(&roots)?;
    // merge 侧同一条守卫:只看路径,故在读第一条轨迹之前就判得出
    if !split.is_off() {
        refuse_held_out_inputs(&jobs.iter().map(|(sys, _)| sys.clone()).collect::<Vec<_>>())?;
    }

    if let Some(out) = &args.output {
        // Every destination is known from paths alone, so these fail before the first read, and
        // before -o is asked for or created
        let targets = refuse_colliding_targets(out, &jobs, &split)?;
        if args.out_type.stress_key().is_none() {
            refuse_writing_over_inputs(&targets, &jobs.iter().map(|(sys, _)| sys.clone()).collect::<Vec<_>>())?;
        }
        crate::outpath::ensure_dir(out, args.mkdir)?;
    } else {
        outln!("(read-only: no -o given, nothing will be written)\n");
    }

    let mut auto_rcuts: Vec<f64> = Vec::new();
    // 报告按表名分组堆叠（batch::stack_as），行标签用**相对路径**而不是目录名 ——
    // 嵌套结构下 a/md 与 b/md 的叶子名相同，堆起来就分不出是谁
    let mut results: Vec<(crate::batch::Input, Vec<(String, ferro_core::Table)>)> = Vec::new();
    // 逐 system 的统计（O–O 分位、实际所用 Al–O 截断）进 [inputs] 的列，
    // 不进表头：表头堆叠后只剩第一个 system 的，会冒充整批
    let mut columns = vec!["frames_out"];
    if params.oo_min > 0.0 {
        columns.extend(OO_COLUMNS);
    }
    if args.al6.is_some() {
        columns.push("al6_rcut");
    }
    let mut summary = crate::batch::Summary::new(&columns);

    let inputs = jobs.iter()
        .map(|(sys, rel)| crate::batch::Input { path: sys.clone(), label: rel.display().to_string() })
        .collect();
    let (done, failed) = crate::batch::map_labelled(inputs, |input| {
        let (sys, rel) = jobs.iter().find(|(sys, _)| *sys == input.path).expect("an input is one of the jobs");
        filter_one(sys, rel, args, &params, &split)
    });
    let mut write_failures = 0;
    for (input, one) in done {
        if args.al6 == Some(Al6::Auto) {
            auto_rcuts.extend(one.rcut);
        }
        // frames_out counts what was written: unknown whenever the write failed, since the
        // error does not say how many frames went out before it (none, for a refusal)
        let written = if one.write_error.is_some() && one.n_kept > 0 { f64::NAN } else { one.n_kept as f64 };
        let mut values = vec![written];
        if params.oo_min > 0.0 {
            values.extend(one.min_oo.unwrap_or([f64::NAN; 6]));
        }
        if args.al6.is_some() {
            values.push(one.rcut.unwrap_or(f64::NAN));
        }
        summary.ok(input.label.clone(), one.n_input, one.n_atoms, &values);
        if let Some(reason) = one.write_error {
            summary.set_status(reason);
            write_failures += 1;
        }
        results.push((input, one.tables));
    }
    summary.failed(&failed);
    let failures = failed.len() + write_failures;
    // 自动截断参与了删帧决定，不能是个看不见的数；多 system 时报均值与范围
    if auto_rcuts.len() > 1 {
        let mean = auto_rcuts.iter().sum::<f64>() / auto_rcuts.len() as f64;
        let lo = auto_rcuts.iter().cloned().fold(f64::INFINITY, f64::min);
        let hi = auto_rcuts.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        outln!(
            "Al-O cutoff over {} system(s): mean {mean:.3} Å  (range {lo:.3} - {hi:.3})",
            auto_rcuts.len()
        );
    }

    // 报告经 write_table 落盘（分析产物的唯一出口），与 traj / net 同一条路。
    // 平铺在 -o 根下而不是塞进子目录：expand_dirs 只收 is_dir(),所以 csv 会
    // 被后续 `merge -i clean/*` 自动滤掉,而一个 report/ 子目录反倒会被收进去
    if let Some(out) = &args.output {
        let tables = crate::batch::stack_as("system", &results, |t| Ok(t.clone()))?;
        let outp = crate::batch::Output {
            mkdir: true,
            dir: Some(out.clone()),
            label: None,
            suffix: None,
        };
        outln!();
        crate::batch::write_all(
            "filter",
            "ferro dataset filter — frame selection report",
            &report_params(args, &params),
            &summary.into_table_named("system"),
            tables,
            &outp,
        )?;
        if args.overwrite {
            crate::outpath::forget();
        }
    }

    // main prints the one summary line (review 2026-10-30 A5-M10)
    Ok(failures)
}

/// Every system under `roots` with the path that names it under -o: relative to the
/// deepest directory holding every root (review 2026-12-10 F5-10: inline in run_filter).
fn relative_jobs(roots: &[PathBuf]) -> Result<Vec<(PathBuf, PathBuf)>> {
    // Paths are taken relative to the deepest directory holding every root (review R7-2):
    // stripping each root on its own sent runs/a/md and runs/b/md both to `md`. Resolved,
    // so `-i .` / `-i ..` name the directory they stand for instead of joining `..`
    // onto -o (review R7-3)
    let resolve = |p: &Path| p.canonicalize().with_context(|| format!("cannot open {}", p.display()));
    // Not collect.rs's common_ancestor (R6): paths sharing no component (two Windows drives)
    // make that an empty path, which strip_prefix takes as a prefix of everything and the
    // join below would then drop -o for; this loop stops at the first root's drive root
    let mut common = resolve(&roots[0])?;
    for root in &roots[1..] {
        let root = resolve(root)?;
        while !root.starts_with(&common) && common.pop() {}
    }
    let mut jobs: Vec<(PathBuf, PathBuf)> = Vec::new(); // (system, path under -o)
    for (root, sys) in find_systems(roots)? {
        let under = resolve(root)?;
        let rel = under.strip_prefix(&common).unwrap_or(Path::new(""))
            .join(sys.strip_prefix(root).unwrap_or(Path::new("")));
        let rel = if rel.as_os_str().is_empty() {
            PathBuf::from(common.file_name().context("a system at the file-system root has no name")?)
        } else {
            rel
        };
        jobs.push((sys, rel));
    }
    if jobs.is_empty() {
        bail!("no DeePMD system (a directory holding type.raw) found under the given paths");
    }
    Ok(jobs)
}

/// Every path the jobs write under `out`, or an error when two systems would write one.
/// `x`, `x.db` and `x.train` all write `x.train`: under --overwrite they used to replace each
/// other with exit code 0, so --overwrite does not let this through (review 2026-11-13 C4-1).
fn refuse_colliding_targets(out: &Path, jobs: &[(PathBuf, PathBuf)], split: &Split) -> Result<Vec<PathBuf>> {
    let mut written_by: BTreeMap<PathBuf, &Path> = BTreeMap::new();
    for (sys, rel) in jobs {
        for t in split_targets(&out.join(rel), split) {
            if let Some(other) = written_by.insert(t.clone(), sys) {
                bail!("{} and {} would both write {}; filter them into different -o directories",
                      other.display(), sys.display(), t.display());
            }
        }
    }
    Ok(written_by.into_keys().collect())
}

/// The shared parameter block at the top of every report file.
fn report_params(args: &FilterCmd, params: &FilterParams) -> Vec<String> {
    // the unit only follows a value: `off` carries none (review R5-3). The same closure is in
    // ferro-analysis ml/dataset/filter.rs `meta_lines`; not shared (R6, review 2026-10-30 CR-9)
    let off = |v: f64, unit: &str| if v > 0.0 { format!("{v} {unit}") } else { "off".to_string() };
    let mut v = vec![
        format!("f_max     = {}", off(args.f_max_or_default(), "eV/Ang")),
        format!("s_max     = {}", off(args.s_max_gpa(), "GPa")),
        format!("oo_min    = {}", off(params.oo_min, "Ang")),
        match args.al6 {
            None => "al6       = off".to_string(),
            Some(Al6::Auto) => "al6       = on (cutoff from the Al-O RDF, per system; off without Al or O)".to_string(),
            Some(Al6::Cutoff(v)) => format!("al6       = on (cutoff {v} Ang; off for systems without Al or O)"),
        },
        // Both ends inclusive, as FilterResult::meta_lines writes it (review 2026-10-30 CR-8)
        format!("range     = [{}, {}]", params.start, params.end.map_or("last".to_string(), |e| e.to_string())),
        match params.number {
            Some(k) => format!("number    = {k}"),
            None => format!("stride    = {}", params.stride),
        },
        format!("set_size  = {}", args.set_size),
        match &args.ratio {
            Some(r) => format!("ratio     = {r} (seed {})", args.seed.unwrap_or(DEFAULT_SEED)),
            None => "ratio     = off".to_string(),
        },
        format!("type      = {}", clap::ValueEnum::to_possible_value(&args.out_type).expect("no variant is skipped").get_name()),
    ];
    if let Some(seed) = params.shuffle {
        v.push(format!("shuffle   = yes (seed {seed})"));
    }
    v
}

/// `[inputs]` columns for the quantiles of the per-frame minimum O–O distance,
/// in the order [`quantiles`] returns them.
const OO_COLUMNS: [&str; 6] =
    ["min_oo_min", "min_oo_p1", "min_oo_p50", "min_oo_p99", "min_oo_max", "min_oo_mean"];

/// What one system contributed: its report tables and its frame counts.
struct FilterOne {
    /// The Al-O cutoff this system was judged with; none when `--al6` is off for it.
    rcut: Option<f64>,
    /// Quantiles of the per-frame minimum O–O distance, when `--oo-min` is on.
    min_oo: Option<[f64; 6]>,
    tables: Vec<(String, ferro_core::Table)>,
    n_input: usize,
    n_kept: usize,
    n_atoms: usize,
    /// Why nothing was written under -o, when the system was read and filtered but not
    /// written; the statistics above still go to the report (review 2026-11-13 C4-3)
    write_error: Option<String>,
}

fn filter_one(
    sys: &Path,
    rel: &Path,
    args: &FilterCmd,
    params: &FilterParams,
    split: &Split,
) -> Result<FilterOne> {
    let (traj, warnings) = read_deepmd_npy(sys)?;
    crate::report::notices(sys, &warnings);
    if args.output.is_some() {
        refuse_partial_labels(sys, &traj, args.out_type)?;
    }

    // --al6 不带值：从这个 system 自己的 Al-O RDF 取第一壳层的外沿。
    // 逐 system 各算各的 —— 成分不同，壳层位置本来就不同
    let mut params = params.clone();
    // 审查 D-4：-f / -s 默认开着，无 virial 的数据集很常见。用户没给时，缺该标签的 system
    // 只关掉这一条并说明；显式给了才交给 filter_frames 按「给了阈值却缺标签」报错
    // " on N of M frames" when some frames have the label (a read-only run of a system whose
    // sets differ), nothing when none has it (review 2026-11-22 D5-5)
    let lacking_on = |n: usize| if n == traj.frames.len() { String::new() }
                                else { format!(" on {n} of {} frames", traj.frames.len()) };
    let n = traj.frames.iter().filter(|f| f.stress.is_none()).count();
    if args.s_max.is_none() && params.s_max > 0.0 && n > 0 {
        params.s_max = 0.0;
        crate::report::note(sys.display(), format!("no virial{}; the default stress criterion is off for it",
                                                   lacking_on(n)));
    }
    let n = traj.frames.iter().filter(|f| f.forces().is_none()).count();
    if args.f_max.is_none() && params.f_max > 0.0 && n > 0 {
        params.f_max = 0.0;
        crate::report::note(sys.display(), format!("no forces{}; the default force criterion is off for it",
                                                   lacking_on(n)));
    }
    // A system without Al or without O has no Al-O pair to judge: the criterion is off for it
    // and its frames stay, as ferro net skips an input lacking the pair (review 2026-11-13 C4-7)
    let has = |e: &str| traj.frames.iter().any(|f| f.sites().iter().any(|s| s.element == e));
    let no_pair = args.al6.is_some() && !(has("Al") && has("O"));
    if no_pair {
        params.al6_rcut = None;
        crate::report::note(sys.display(), "no Al or no O; the --al6 criterion is off for it");
    }
    if args.al6 == Some(Al6::Auto) && !no_pair {
        let shell = first_shell_cutoffs(&traj, &[("Al", "O")])?[0]
            .context("no Al-O pair, no Al-O g(r) peak above 1, or no minimum behind it, in this system: \
                      give --al6 a number")?;
        outln!(
            "  Al-O first shell: peak {:.2} Å (g={:.1}), cutoff {:.2} Å (g={:.3})",
            shell.peak_r, shell.peak_g, shell.min_r, shell.depth
        );
        // Same threshold as the matching warning in net's auto cutoffs (cmd/net.rs, R6: two sites)
        if shell.depth > 0.5 {
            crate::report::warn(sys.display(), format!(
                "the Al-O g(r) minimum at {:.2} Å is shallow (g={:.2}); Al-O may have no clear shell here",
                shell.min_r, shell.depth
            ));
        }
        params.al6_rcut = Some(shell.min_r);
    }

    let result = filter_frames(&traj, &params)?;
    let mut tables = result.to_tables();
    let n_report = tables.len();
    outln!("{}", sys.display());
    print_report(&result, &tables);

    // 诊断表恒算：实测 1110 帧 / 302 原子挂钟时间与不算时相同（rayon 跑满），
    // 而它是选阈值的依据，只在只读模式算就等于永远落不了盘
    tables.extend(filter_diagnostics(&traj, &result)?);
    let min_oo = if params.oo_min > 0.0 {
        quantiles(&result.verdicts.iter().filter_map(|x| x.min_oo).collect::<Vec<_>>())
    } else {
        None
    };

    if args.output.is_none() {
        // Read-only mode: the four diagnostic tables are printed too, but nothing is written
        for (name, table) in &tables[n_report..] {
            outln!("  [{name}]");
            if let (Some(q), "min_oo") = (min_oo, name.as_str()) {
                outln!(
                    "    min d(O-O) [A]: min {:.3}  p1 {:.3}  p50 {:.3}  p99 {:.3}  max {:.3}  mean {:.3}",
                    q[0], q[1], q[2], q[3], q[4], q[5]
                );
            }
            print_table(table);
        }
        outln!();
    }

    let mut one = FilterOne {
        rcut: params.al6_rcut,
        min_oo,
        tables,
        n_input: result.n_input,
        n_kept: result.keep.len(),
        n_atoms: traj.frames.first().map(|f| f.n_atoms()).unwrap_or(0),
        write_error: None,
    };

    let Some(out_root) = &args.output else {
        return Ok(one);
    };
    // The filtered trajectory replaces the original one; the input dataset is not touched
    let written = if result.keep.is_empty() {
        Err(anyhow::anyhow!("every frame was dropped; nothing to write"))
    } else {
        let spec = OutSpec { ty: args.out_type, set_size: args.set_size, overwrite: args.overwrite };
        write_split(traj.into_subset(&result.keep), &out_root.join(rel), rel, split, spec)
    };
    if let Err(e) = written {
        crate::report::error(sys.display(), format!("{e:#}; not written"));
        one.write_error = Some(format!("{e:#}"));
    }
    outln!();
    Ok(one)
}

/// The split `filter` was asked for; the seed is shared with `--shuffle`.
///
/// Same body as `merge_split` in merge.rs; two copies of five lines over two argument
/// types, not merged (R6, review 2026-10-30 A5-L8). Change one, change the other.
fn filter_split(args: &FilterCmd) -> Result<Split> {
    let seed = args.seed.unwrap_or(DEFAULT_SEED);
    match &args.ratio {
        None => Ok(Split::off(seed)),
        Some(spec) => Ok(Split::parse(spec, seed)?),
    }
}

/// `tables` is `r.to_tables()`.
fn print_report(r: &FilterResult, tables: &[(String, ferro_core::Table)]) {
    for line in r.meta_lines() {
        outln!("  {line}");
    }
    for (name, table) in tables {
        outln!("  [{name}]");
        print_table(table);
    }
}

fn print_table(t: &ferro_core::Table) {
    for line in t.to_comment_lines() {
        outln!("    {line}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use super::super::test_ids::*;

    /// A system whose set.001 has no virial.npy while set.000 has one is refused as it is read
    /// when an output is written, naming it; the writer used to refuse it after the filtering.
    /// Read-only, it is filtered with the stress criterion off (review 2026-11-22 D5-5)
    #[test]
    fn a_system_whose_sets_differ_in_labels_is_refused_before_filtering() {
        #[derive(clap::Parser)]
        struct Wrap {
            #[command(flatten)]
            cmd: FilterCmd,
        }
        use clap::Parser;
        let root = std::env::temp_dir().join(format!("ferro_filter_partial_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let sys = root.join("in/sys");
        ferro_io::write_deepmd_npy(&id_system(&[0], &[0, 1, 2]), &sys).unwrap();
        let mut bare = id_system(&[1], &[0, 1, 2]);
        bare.frames[0].stress = None;
        ferro_io::write_deepmd_npy(&bare, &root.join("bare")).unwrap();
        std::fs::rename(root.join("bare/set.000"), sys.join("set.001")).unwrap();

        let (inp, out) = (root.join("in"), root.join("out"));
        let argv = ["filter", "-i", inp.to_str().unwrap(), "-o", out.to_str().unwrap(), "--mkdir"];
        assert_eq!(run_filter(&Wrap::try_parse_from(argv).unwrap().cmd).unwrap(), 1);
        assert!(!out.join("sys").exists(), "a refused system is not written");
        let err = refuse_partial_labels(&sys, &read_deepmd_npy(&sys).unwrap().0, OutType::Deepmd)
            .unwrap_err().to_string();
        assert!(err.contains("1 of its 2 frames lack a virial"), "{err}");
        let argv = ["filter", "-i", inp.to_str().unwrap()];
        assert_eq!(run_filter(&Wrap::try_parse_from(argv).unwrap().cmd).unwrap(), 0);
        let _ = std::fs::remove_dir_all(&root);
    }

    /// `--al6` is parsed by clap: bare means `auto`, anything else must be a number
    /// (review 2026-11-06 D15: the string "auto" used to be interpreted in three places)
    #[test]
    fn al6_is_parsed_by_clap() {
        #[derive(clap::Parser)]
        struct Wrap {
            #[command(flatten)]
            cmd: FilterCmd,
        }
        use clap::Parser;
        let parse = |v: &[&str]| Wrap::try_parse_from(["filter", "-i", "d"].iter().chain(v)).map(|w| w.cmd.al6);
        assert!(parse(&["--al6", "abc"]).is_err());
        assert_eq!(parse(&["--al6"]).unwrap(), Some(Al6::Auto));
        assert_eq!(parse(&["--al6", "2.5"]).unwrap(), Some(Al6::Cutoff(2.5)));
        assert_eq!(parse(&[]).unwrap(), None);
    }

    /// A report's parameter block is a file header: the angstrom in ASCII, `Ang`, as every
    /// other header writes it (review 2026-11-06 D4)
    #[test]
    fn report_params_spell_the_angstrom_in_ascii() {
        #[derive(clap::Parser)]
        struct Wrap {
            #[command(flatten)]
            cmd: FilterCmd,
        }
        use clap::Parser;
        let w = Wrap::try_parse_from(["filter", "-i", "d", "--oo-min", "--al6", "2.5"]).unwrap();
        let params = FilterParams { oo_min: 2.0, ..Default::default() };
        let lines = report_params(&w.cmd, &params);
        assert!(lines.iter().all(|l| !l.contains('\u{c5}')), "{lines:?}");
        assert!(lines.contains(&"f_max     = 20 eV/Ang".to_string()), "{lines:?}");
        assert!(lines.contains(&"oo_min    = 2 Ang".to_string()), "{lines:?}");
        assert!(lines.contains(&"al6       = on (cutoff 2.5 Ang; off for systems without Al or O)".to_string()), "{lines:?}");
    }

    /// The report header carries every parameter that decides which frames land where, so a
    /// filtering can be repeated from the report alone (review 2026-11-13 C4-2)
    #[test]
    fn report_params_name_the_range_thinning_split_and_type() {
        #[derive(clap::Parser)]
        struct Wrap {
            #[command(flatten)]
            cmd: FilterCmd,
        }
        use clap::Parser;
        let w = Wrap::try_parse_from([
            "filter", "-i", "d", "-o", "o", "--start", "3", "--end", "40", "-N", "7",
            "--ratio", "8:1:1", "--seed", "5", "--type", "nep",
        ])
        .unwrap();
        let params = FilterParams { start: 3, end: Some(40), number: Some(7), ..Default::default() };
        let lines = report_params(&w.cmd, &params);
        for want in ["range     = [3, 40]", "number    = 7", "ratio     = 8:1:1 (seed 5)", "type      = nep"] {
            assert!(lines.contains(&want.to_string()), "missing {want:?}: {lines:?}");
        }

        let w = Wrap::try_parse_from(["filter", "-i", "d", "-o", "o", "--stride", "4"]).unwrap();
        let params = FilterParams { stride: 4, ..Default::default() };
        let lines = report_params(&w.cmd, &params);
        for want in ["range     = [0, last]", "stride    = 4", "ratio     = off", "type      = deepmd"] {
            assert!(lines.contains(&want.to_string()), "missing {want:?}: {lines:?}");
        }
    }

    /// 审查 C-D4 连带：`-f nan` / `--oo-min nan` 曾静默关掉判据，`--al6 nan` 要删光帧才失败
    #[test]
    fn non_finite_thresholds_fail_before_any_input_is_read() {
        #[derive(clap::Parser)]
        struct Wrap {
            #[command(flatten)]
            cmd: FilterCmd,
        }
        use clap::Parser;
        for (args, want) in [
            ("-f nan", "f-max must be a finite number"),
            ("-f inf", "f-max must be a finite number"),
            ("--s-max nan", "s-max must be a finite number"),
            ("--oo-min nan", "oo-min must be a finite number"),
            ("--oo-min inf", "oo-min must be a finite number"),
            ("--al6 nan", "al6 must be a finite number"),
            ("--al6 inf", "al6 must be a finite number"),
        ] {
            let mut argv = vec!["filter", "-i", "no_such_system_dir"];
            argv.extend(args.split_whitespace());
            let w = Wrap::try_parse_from(&argv).unwrap_or_else(|e| panic!("{args}: {e}"));
            let err = format!("{:#}", run_filter(&w.cmd).expect_err(args));
            assert!(err.contains(want), "{args}：应报「{want}」，实际 {err}");
        }
    }

    /// `--stride 0`, `-N 0` and `--start` past `--end` fail before any input is read, as
    /// they do in convert (review D-1)
    #[test]
    fn bad_frame_selection_fails_before_any_input_is_read() {
        #[derive(clap::Parser)]
        struct Wrap {
            #[command(flatten)]
            cmd: FilterCmd,
        }
        use clap::Parser;
        for (args, want) in [
            ("--stride 0", "stride must be at least 1"),
            ("-N 0", "number must be at least 1"),
            ("--start 3 --end 1", "start 3 is past end 1"),
        ] {
            let mut argv = vec!["filter", "-i", "no_such_system_dir"];
            argv.extend(args.split_whitespace());
            let w = Wrap::try_parse_from(&argv).unwrap_or_else(|e| panic!("{args}: {e}"));
            let err = format!("{:#}", run_filter(&w.cmd).expect_err(args));
            assert!(err.contains(want), "{args}: expected `{want}`, got {err}");
        }
    }

    /// 审查 C-D6：多 system 的报告曾只留第一个 system 的表头，
    /// 它的 O–O 分位数与 Al 截断摆在头部冒充整批
    #[test]
    fn per_system_statistics_go_to_inputs_not_the_table_header() {
        use ferro_core::{Atom, Cell, Frame};
        use nalgebra::{Matrix3, Vector3};
        #[derive(clap::Parser)]
        struct Wrap {
            #[command(flatten)]
            cmd: FilterCmd,
        }
        use clap::Parser;

        let root = std::env::temp_dir().join(format!("ferro_cd6_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        // 两个 system 各一个 AlO6 八面体，Al–O 分别 1.8 / 2.0 Å，故最近 O–O 为 d·√2；
        // 要有 Al6：--al6 删的是不含六配位 Al 的帧
        for (name, d) in [("a", 1.8), ("b", 2.0)] {
            let cell = Cell::from_matrix(Matrix3::from_diagonal_element(10.0));
            let frames = (0..3)
                .map(|_| {
                    let mut f = Frame::with_cell(cell.clone(), [true; 3]);
                    let c = Vector3::new(5.0, 5.0, 5.0);
                    f.set_atoms(vec![Atom::new("Al", c)]);
                    for k in 0..3 {
                        for sgn in [1.0, -1.0] {
                            let mut v = Vector3::zeros();
                            v[k] = sgn * d;
                            f.add_atom(Atom::new("O", c + v));
                        }
                    }
                    f.energy = Some(-1.0);
                    f.set_forces(Some(vec![Vector3::zeros(); 7])).unwrap();
                    f.stress = Some(Matrix3::zeros());
                    f
                })
                .collect();
            let t = Trajectory { frames, metadata: Default::default() };
            ferro_io::write_deepmd_npy(&t, &root.join("in").join(name)).unwrap();
        }
        let (inp, out) = (root.join("in"), root.join("out"));
        let argv = [
            "filter", "-i", inp.to_str().unwrap(), "-o", out.to_str().unwrap(),
            "--mkdir", "--oo-min", "1.0", "--al6", "2.3",
        ];
        let w = Wrap::try_parse_from(argv).unwrap();
        assert_eq!(run_filter(&w.cmd).unwrap(), 0);

        let text = std::fs::read_to_string(out.join("filter_min_oo.csv")).unwrap();
        assert!(!text.contains("min d(O-O)"), "分位数不应留在表头：\n{text}");
        let text = std::fs::read_to_string(out.join("filter_al_cn.csv")).unwrap();
        assert!(!text.contains("rcut ="), "截断不应留在表头：\n{text}");

        // [inputs] 两行各带自己的分位数与截断
        let row = |sys: &str| -> String {
            text.lines()
                .find(|l| l.split_whitespace().nth(1) == Some(sys))
                .unwrap_or_else(|| panic!("[inputs] 缺 {sys} 行：\n{text}"))
                .to_string()
        };
        let header = text.lines().find(|l| l.contains("min_oo_p50")).expect("[inputs] 缺 min_oo_p50 列");
        let col = |name: &str| header.split_whitespace().position(|c| c == name).unwrap();
        for (sys, d) in [("a", 1.8f64), ("b", 2.0)] {
            let r = row(sys);
            let cells: Vec<&str> = r.split_whitespace().collect();
            let p50: f64 = cells[col("min_oo_p50")].parse().unwrap();
            assert!((p50 - d * 2f64.sqrt()).abs() < 1e-3, "{sys} 的 p50：{r}");
            assert_eq!(cells[col("al6_rcut")].parse::<f64>().unwrap(), 2.3, "{sys} 的截断：{r}");
        }
        let _ = std::fs::remove_dir_all(&root);
    }

    /// With -o, a system whose frames are all dropped keeps its statistics in the report, the
    /// reason in its status, as a read-only run shows them; its row used to vanish
    /// (review 2026-11-13 C4-3)
    #[test]
    fn a_system_emptied_by_the_criteria_keeps_its_report_row() {
        use ferro_core::{Atom, Cell, Frame};
        use nalgebra::{Matrix3, Vector3};
        #[derive(clap::Parser)]
        struct Wrap {
            #[command(flatten)]
            cmd: FilterCmd,
        }
        use clap::Parser;

        let root = std::env::temp_dir().join(format!("ferro_c43_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        // One AlO6 octahedron per frame, nearest O-O = d·√2: 2.83 Å in a, 2.55 Å in b
        for (name, d) in [("a", 2.0), ("b", 1.8)] {
            let cell = Cell::from_matrix(Matrix3::from_diagonal_element(10.0));
            let frames = (0..3)
                .map(|_| {
                    let mut f = Frame::with_cell(cell.clone(), [true; 3]);
                    let c = Vector3::new(5.0, 5.0, 5.0);
                    f.set_atoms(vec![Atom::new("Al", c)]);
                    for k in 0..3 {
                        for sgn in [1.0, -1.0] {
                            let mut v = Vector3::zeros();
                            v[k] = sgn * d;
                            f.add_atom(Atom::new("O", c + v));
                        }
                    }
                    f.energy = Some(-1.0);
                    f.set_forces(Some(vec![Vector3::zeros(); 7])).unwrap();
                    f.stress = Some(Matrix3::zeros());
                    f
                })
                .collect();
            let t = Trajectory { frames, metadata: Default::default() };
            ferro_io::write_deepmd_npy(&t, &root.join("in").join(name)).unwrap();
        }
        let (inp, out) = (root.join("in"), root.join("out"));
        let argv = ["filter", "-i", inp.to_str().unwrap(), "-o", out.to_str().unwrap(), "--mkdir", "--oo-min", "2.7"];
        let w = Wrap::try_parse_from(argv).unwrap();
        assert_eq!(run_filter(&w.cmd).unwrap(), 1, "the emptied system is a failure");
        assert!(out.join("a.train").is_dir() && !out.join("b.train").exists());

        let text = std::fs::read_to_string(out.join("filter_min_oo.csv")).unwrap();
        let row = text.lines().find(|l| l.split_whitespace().nth(1) == Some("b"))
            .unwrap_or_else(|| panic!("[inputs] lost the b row:\n{text}"));
        assert!(row.contains("every frame was dropped"), "{row}");
        let header = text.lines().find(|l| l.contains("min_oo_p50")).expect("no min_oo_p50 column");
        let at = header.split_whitespace().position(|c| c == "min_oo_p50").unwrap();
        let p50: f64 = row.split_whitespace().nth(at).unwrap().parse().unwrap();
        assert!((p50 - 1.8 * 2f64.sqrt()).abs() < 1e-3, "{row}");

        // Again without --overwrite: a cannot be written, and its row does not claim frames out
        let w = Wrap::try_parse_from(argv).unwrap();
        assert_eq!(run_filter(&w.cmd).unwrap(), 2);
        let text = std::fs::read_to_string(out.join("filter_min_oo.csv")).unwrap();
        let frames_out = |name: &str| {
            let row = text.lines().find(|l| l.split_whitespace().nth(1) == Some(name)).expect("row");
            (row.split_whitespace().nth(4).unwrap().to_string(), row.to_string())
        };
        let (a, row) = frames_out("a");
        assert!(a == "-" && row.contains("pass --overwrite"), "{row}");
        assert_eq!(frames_out("b").0, "0", "an emptied system wrote 0 frames");
        let _ = std::fs::remove_dir_all(&root);
    }

    /// `--al6` on a system without Al or without O keeps its frames, whether the cutoff is given
    /// or derived; a given one dropped them all, a derived one failed the system. A system with
    /// both, in the same batch, is still judged (review 2026-11-13 C4-7)
    #[test]
    fn al6_is_off_for_a_system_without_al_or_o() {
        use ferro_core::{Atom, Cell, Frame};
        use nalgebra::{Matrix3, Vector3};
        #[derive(clap::Parser)]
        struct Wrap {
            #[command(flatten)]
            cmd: FilterCmd,
        }
        use clap::Parser;

        let root = std::env::temp_dir().join(format!("ferro_c47_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let cell = Cell::from_matrix(Matrix3::from_diagonal_element(10.0));
        // A centre with six ligands at 1.9 Å: "al" holds an Al6 in every frame
        for (name, centre, ligand) in [("al", "Al", "O"), ("noal", "Si", "O"), ("noo", "Al", "F")] {
            let frames = (0..3)
                .map(|_| {
                    let mut f = Frame::with_cell(cell.clone(), [true; 3]);
                    let c = Vector3::new(5.0, 5.0, 5.0);
                    f.set_atoms(vec![Atom::new(centre, c)]);
                    for k in 0..3 {
                        for sgn in [1.0, -1.0] {
                            let mut v = Vector3::zeros();
                            v[k] = sgn * 1.9;
                            f.add_atom(Atom::new(ligand, c + v));
                        }
                    }
                    f.energy = Some(-1.0);
                    f.set_forces(Some(vec![Vector3::zeros(); 7])).unwrap();
                    f.stress = Some(Matrix3::zeros());
                    f
                })
                .collect();
            let t = Trajectory { frames, metadata: Default::default() };
            ferro_io::write_deepmd_npy(&t, &root.join("in").join(name)).unwrap();
        }
        let (inp, out) = (root.join("in"), root.join("out"));
        for al6 in [&["--al6", "2.3"][..], &["--al6"][..]] {
            let _ = std::fs::remove_dir_all(&out);
            let mut argv = vec!["filter", "-i", inp.to_str().unwrap(), "-o", out.to_str().unwrap(), "--mkdir"];
            argv.extend(al6);
            let w = Wrap::try_parse_from(&argv).unwrap();
            assert_eq!(run_filter(&w.cmd).unwrap(), 0, "{al6:?}");
            let text = std::fs::read_to_string(out.join("filter_funnel.csv")).unwrap();
            let header = text.lines().find(|l| l.contains("al6_rcut")).expect("no al6_rcut column");
            let at = header.split_whitespace().position(|c| c == "al6_rcut").unwrap();
            for name in ["al", "noal", "noo"] {
                let (kept, _) = ferro_io::read_deepmd_npy(&out.join(format!("{name}.train"))).unwrap();
                assert_eq!(kept.n_frames(), 3, "{al6:?} {name}");
                // Only the judged system reports a cutoff in [inputs]
                let row = text.lines().find(|l| l.split_whitespace().nth(1) == Some(name)).expect("no row");
                assert_eq!(row.split_whitespace().nth(at) == Some("-"), name != "al", "{al6:?}: {row}");
            }
        }
        let _ = std::fs::remove_dir_all(&root);
    }

    /// 审查 D-4：`-s` 默认开着 10 GPa，无 virial 的数据集按默认参数整批失败，报错却说「你给了阈值」
    #[test]
    fn a_default_threshold_is_switched_off_for_a_system_without_that_label() {
        use ferro_core::{Atom, Cell, Frame};
        use nalgebra::{Matrix3, Vector3};
        #[derive(clap::Parser)]
        struct Wrap {
            #[command(flatten)]
            cmd: FilterCmd,
        }
        use clap::Parser;

        let root = std::env::temp_dir().join(format!("ferro_d4_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let cell = Cell::from_matrix(Matrix3::from_diagonal_element(10.0));
        let frames = (0..3)
            .map(|_| {
                let mut f = Frame::with_cell(cell.clone(), [true; 3]);
                f.set_atoms(vec![Atom::new("O", Vector3::new(1.0, 1.0, 1.0)), Atom::new("H", Vector3::new(2.0, 1.0, 1.0))]);
                f.energy = Some(-1.0);
                f.set_forces(Some(vec![Vector3::zeros(); 2])).unwrap();
                f
            })
            .collect();
        let sys = root.join("novirial");
        ferro_io::write_deepmd_npy(&Trajectory { frames, metadata: Default::default() }, &sys).unwrap();
        let run = |extra: &[&str]| {
            let mut argv = vec!["filter", "-i", sys.to_str().unwrap()];
            argv.extend_from_slice(extra);
            run_filter(&Wrap::try_parse_from(argv).unwrap().cmd)
        };
        // 默认参数：应力判据对这个 system 关掉，照常完成
        assert_eq!(run(&[]).unwrap(), 0, "默认参数下无 virial 的 system 不应失败");
        // 显式给了 -s：仍按「给了阈值却缺标签」处理
        assert!(!matches!(run(&["--s-max", "10"]), Ok(0)), "显式 --s-max 时应失败");
        let _ = std::fs::remove_dir_all(&root);
    }

    /// filter 删掉的正是坏帧；留下的帧打乱、切 set 之后各量仍属同一帧同一原子
    #[test]
    fn filter_drops_exactly_the_bad_frames_and_keeps_the_rest_intact() {
        #[derive(clap::Parser)]
        struct Wrap {
            #[command(flatten)]
            cmd: FilterCmd,
        }
        use clap::Parser;
        let root = std::env::temp_dir().join(format!("ferro_filter_ids_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let mut t = id_system(&[0, 1, 2, 3, 4, 5], &[1, 0, 2]);
        // 帧 1、4 的力超过默认的 20 eV/Å
        for g in [1, 4] {
            for fv in t.frames[g].forces_mut().unwrap() {
                fv.z = 50.0;
            }
        }
        ferro_io::write_deepmd_npy(&t, &root.join("in/sys")).unwrap();
        let (inp, out) = (root.join("in"), root.join("out"));
        let argv = [
            "filter", "-i", inp.to_str().unwrap(), "-o", out.to_str().unwrap(),
            "--mkdir", "--shuffle", "--set-size", "2",
        ];
        let w = Wrap::try_parse_from(argv).unwrap();
        assert_eq!(run_filter(&w.cmd).unwrap(), 0);

        let mut got = check_ids(&out);
        got.sort();
        assert_eq!(got, vec![0, 2, 3, 5], "应恰好删掉帧 1 与 4");
        let _ = std::fs::remove_dir_all(&root);
    }

    /// Review R7-2 / R7-3: each root used to be stripped on its own, so `-i in/a/md in/b/md`
    /// sent both systems to `out/md`, and a root ending in `..` joined `..` onto -o.
    #[test]
    fn products_are_placed_relative_to_the_common_parent_of_the_roots() {
        #[derive(clap::Parser)]
        struct Wrap {
            #[command(flatten)]
            cmd: FilterCmd,
        }
        use clap::Parser;
        let root = std::env::temp_dir().join(format!("ferro_filter_rel_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        for (src, ids) in [("in/a/md", [0, 1, 2]), ("in/b/md", [10, 11, 12])] {
            ferro_io::write_deepmd_npy(&id_system(&ids, &[0, 1, 2]), &root.join(src)).unwrap();
        }
        std::fs::create_dir_all(root.join("in/a/md/sub")).unwrap();
        let run = |inputs: &[PathBuf], out: &Path| {
            let mut argv = vec!["filter".to_string(), "-i".into()];
            argv.extend(inputs.iter().map(|p| p.to_str().unwrap().to_string()));
            argv.extend(["-o".into(), out.to_str().unwrap().into(), "--mkdir".into()]);
            assert_eq!(run_filter(&Wrap::try_parse_from(argv).unwrap().cmd).unwrap(), 0);
        };
        let out = root.join("out");
        run(&[root.join("in/a/md"), root.join("in/b/md")], &out);
        for (leaf, want) in [("a", vec![0, 1, 2]), ("b", vec![10, 11, 12])] {
            let mut got = check_ids(&out.join(leaf));
            got.sort();
            assert_eq!(got, want, "out/{leaf}");
        }

        let out = root.join("deep/out");
        run(&[root.join("in/a/md/sub/..")], &out);
        assert_eq!(check_ids(&out).len(), 3, "the product must land inside -o");
        assert!(!root.join("deep/md.train").exists() && !root.join("deep/type.raw").exists(),
                "the product escaped -o");
        let _ = std::fs::remove_dir_all(&root);
    }

    /// Review 2026-11-10 H2: a `.train` input keeps its name, so `-i d/x.train -o d` wrote
    /// the product back onto the input, and --overwrite let it replace the input
    #[test]
    fn a_product_landing_on_its_input_is_refused() {
        #[derive(clap::Parser)]
        struct Wrap {
            #[command(flatten)]
            cmd: FilterCmd,
        }
        use clap::Parser;
        let root = std::env::temp_dir().join(format!("ferro_filter_self_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let sys = root.join("x.train");
        ferro_io::write_deepmd_npy(&id_system(&[0, 1, 2, 3], &[0, 1, 2]), &sys).unwrap();
        for extra in ["", "--ratio 0.5:0.5:0"] {
            let mut argv = vec!["filter".to_string(), "-i".into(), sys.to_str().unwrap().into(),
                                "-o".into(), root.to_str().unwrap().into(), "--overwrite".into(),
                                "--stride".into(), "2".into()];
            argv.extend(extra.split_whitespace().map(String::from));
            let err = format!("{:#}", run_filter(&Wrap::try_parse_from(argv).unwrap().cmd).expect_err(extra));
            assert!(err.contains("is an input"), "{extra}: {err}");
        }
        assert_eq!(check_ids(&sys), vec![0, 1, 2, 3], "the input was rewritten");
        let _ = std::fs::remove_dir_all(&root);
    }

    /// Review 2026-11-13 C4-1: `x`, `x.db` and `x.train` all map to `<-o>/x.train`, and
    /// --overwrite let them replace each other with exit code 0
    #[test]
    fn inputs_sharing_a_product_are_refused_before_any_write() {
        #[derive(clap::Parser)]
        struct Wrap {
            #[command(flatten)]
            cmd: FilterCmd,
        }
        use clap::Parser;
        let root = std::env::temp_dir().join(format!("ferro_filter_dup_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        for name in ["x", "x.db", "x.train"] {
            ferro_io::write_deepmd_npy(&id_system(&[0, 1, 2, 3], &[0, 1, 2]), &root.join("in").join(name)).unwrap();
        }
        let out = root.join("out");
        for (pair, extra) in [
            (["x", "x.db"], ""),
            (["x", "x.train"], ""),
            (["x.db", "x.train"], "--ratio 0.5:0.5:0"),
            (["x", "x.db"], "--type extxyz"),
        ] {
            let mut argv = vec!["filter".to_string(), "-i".into()];
            argv.extend(pair.iter().map(|n| root.join("in").join(n).to_str().unwrap().to_string()));
            argv.extend(["-o".into(), out.to_str().unwrap().into(), "--mkdir".into(), "--overwrite".into()]);
            argv.extend(extra.split_whitespace().map(String::from));
            let err = format!("{:#}", run_filter(&Wrap::try_parse_from(argv).unwrap().cmd).expect_err(extra));
            assert!(err.contains("would both write"), "{pair:?} {extra}: {err}");
        }
        assert!(!out.exists(), "-o must not even be created");
        let _ = std::fs::remove_dir_all(&root);
    }
}
