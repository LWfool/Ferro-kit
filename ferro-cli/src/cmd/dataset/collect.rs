//! `ferro dataset collect`: AIMD output -> DeePMD system directories.

use super::*;

#[derive(Args, Debug)]
pub struct CollectCmd {
    /// AIMD output files (glob patterns allowed; PJM job logs x0-<job>.<id>.out are
    /// skipped; `ferro dataset collect` alone prints the full help)
    #[arg(short, long, required = true, num_args = 1..)]
    pub input: Vec<PathBuf>,

    /// Output root; default is beside each input, as <AIMD dir>.db
    #[arg(short, long, value_name = "DIR")]
    pub output: Option<PathBuf>,

    /// Create the output root without asking (required when there is no terminal)
    #[arg(long)]
    pub mkdir: bool,

    /// Allow writing into an existing non-empty output directory
    #[arg(long)]
    pub overwrite: bool,

    /// What to write
    #[arg(long = "type", value_enum, default_value_t = CollectType::Deepmd)]
    pub out_type: CollectType,

    /// Read the inputs as this format instead of trusting their banner
    #[arg(long, value_name = "FMT", value_parser = parse_aimd_label)]
    pub format_in: Option<AimdFormat>,
}

/// A `--format-in` name that stands for a program output: `collect` reads nothing else.
fn parse_aimd_label(s: &str) -> std::result::Result<AimdFormat, String> {
    match Format::from_label(s).map_err(|e| e.to_string())? {
        Format::Aimd(f) => Ok(f),
        _ => {
            let outputs: Vec<&str> = Format::LABELS.iter()
                .filter(|(_, f)| matches!(f, Format::Aimd(_))).map(|(l, _)| *l).collect();
            Err(format!("'{s}' is not a program output; collect reads {}", outputs.join(" | ")))
        }
    }
}

pub(super) fn run_collect(args: &CollectCmd) -> Result<usize> {
    let inspect = args.out_type == CollectType::Inspect;
    // -o 的含义是「数据集写到哪」，而 --type inspect 一个 npy 都不写。静默忽略
    // 会让用户回头去那个目录找数据集 —— 参数级错误在读第一个文件之前失败
    if inspect && args.output.is_some() {
        bail!(
            "--type inspect writes no dataset; its three files always go to <AIMD dir>/{}. Drop -o, or drop --type inspect",
            super::inspect::DIR_NAME
        );
    }
    let inputs = drop_pjm_logs(expand_inputs(&args.input)?)?;
    // 与其余命令一致：路径问题在读第一个文件之前就暴露，而不是跑完才发现写不出去
    if let Some(root) = &args.output {
        crate::outpath::ensure_dir(root, args.mkdir)?;
    }

    let groups = group_by_directory(&inputs);
    // A run directory already named *.db, without -o, is its own destination: with --overwrite
    // the system went in among the .out files (review 2026-11-22 D5-4). So is one under an -o
    // that is its parent. A parameter error: the whole batch fails before anything is read,
    // rather than that group being skipped as a failed input
    if !inspect {
        // `foo/` and `foo.db/` both go to `foo.db`: the later group overwrote the earlier one
        // under --overwrite (review 2026-12-10 F5-G5). Compared case-folded: on a
        // case-insensitive filesystem (macOS by default) `Foo.db` and `foo.db` are one directory
        let mut taken: BTreeMap<String, &Path> = BTreeMap::new();
        for group in &groups {
            let dest = collect_dest(args.output.as_deref(), group);
            if dest.canonicalize().ok().is_some_and(|d| group.dir.canonicalize().ok() == Some(d)) {
                let fix = if args.output.is_some() { "give another -o" } else { "give -o" };
                bail!("{} would be written into itself, the directory of its own outputs; {fix}",
                      dest.display());
            }
            if let Some(other) = taken.insert(dest.to_string_lossy().to_lowercase(), &group.dir) {
                bail!("{} and {} would both be written to {} (names that differ only in case \
                       land in one directory on a case-insensitive filesystem); rename one of them",
                      other.display(), group.dir.display(), dest.display());
            }
        }
    }
    // (source, reason, inputs it kept out of every system). The count is in input
    // files, which is what main reports; a directory entry carries only the files
    // not already listed one by one, so no input is counted twice
    let mut failed: Vec<(PathBuf, String, usize)> = Vec::new();
    // Systems written whose report holds an error (inspect: an atom with no mass)
    let mut n_reported = 0;

    // A system written cleanly prints nothing. On a terminal every warning and note is held
    // back until the bar is done, so a run over hundreds of files shows one line while it
    // goes. Redirected there is no bar to protect, and a log written as the run goes keeps
    // the dropped-frame counts of the systems already written when a job is killed at walltime
    let shown = crate::check_terminals()[0];
    let mut progress = ferro_render::Progress::new("collect", inputs.len(), "files", shown);
    if shown {
        crate::report::hold();
    }
    for group in &groups {
        let dest = if inspect {
            group.dir.join(super::inspect::DIR_NAME)
        } else {
            collect_dest(args.output.as_deref(), group)
        };
        let before = failed.len();
        match collect_group(group, &dest, args, &mut failed, &mut progress) {
            Ok(n) => n_reported += usize::from(n > 0),
            Err(e) => {
                // "No usable file" after every file failed on its own says nothing new
                let rest = group.files.len() - (failed.len() - before);
                if rest > 0 {
                    failed.push((group.dir.clone(), format!("{e:#}"), rest));
                }
            }
        }
    }
    progress.finish();
    crate::report::release();

    // Reported once, after the run and after every other message: in a directory per
    // single point the bad ones would otherwise be scattered among the rest. Merging lets a
    // bad file not poison its system, but the system directory then looks normal
    // while holding fewer frames — so the list says which inputs are NOT in it
    let failures: usize = failed.iter().map(|(_, _, n)| n).sum();
    if failures > 0 {
        crate::report::error(crate::report::PROGRAM, format!(
            "{failures} input(s) skipped, NOT in any system:"
        ));
        for (source, reason, n) in &failed {
            match n {
                1 => crate::report::error(source.display(), reason),
                _ => crate::report::error(source.display(), format!("{reason} ({n} files)")),
            }
        }
    }
    Ok(failures + n_reported)
}

/// Removes PJM job logs (`x0-<job>.<id>.out`) before grouping.
///
/// `-i '*.out'` matches them beside the real output, and they are empty or hold
/// scheduler messages — each one used to count as a failure and turn the exit
/// code to 1, which hid the files that were really broken.
fn drop_pjm_logs(inputs: Vec<PathBuf>) -> Result<Vec<PathBuf>> {
    let total = inputs.len();
    let (logs, kept): (Vec<PathBuf>, Vec<PathBuf>) = inputs.into_iter().partition(|p| {
        p.file_name()
            .and_then(|n| n.to_str())
            .is_some_and(is_pjm_log)
    });
    if logs.is_empty() {
        return Ok(kept);
    }
    // 在分组之前剔除：只剩 PJM 日志的目录不成组，也就不会报 no usable file
    if kept.is_empty() {
        bail!("all {total} input(s) are PJM job logs (x<N>-<job>.<id>.out); nothing to collect");
    }
    crate::report::note(crate::report::PROGRAM, format!(
        "excluded {} PJM job log(s) matching x<N>-<job>.<id>.out",
        logs.len()
    ));
    Ok(kept)
}

/// `x<digits>-<jobname>.<jobid digits>.out`, the stdout/stderr name PJM gives.
///
/// The jobid part is what keeps a user's own `x1-run.out` out of the match.
fn is_pjm_log(name: &str) -> bool {
    let all_digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    let Some(rest) = name.strip_prefix('x') else {
        return false;
    };
    let Some((n, rest)) = rest.split_once('-') else {
        return false;
    };
    let Some(rest) = rest.strip_suffix(".out") else {
        return false;
    };
    // jobname 自身可含 `.` 与 `-`，故 jobid 取最后一个 `.` 之后
    let Some((job, id)) = rest.rsplit_once('.') else {
        return false;
    };
    all_digits(n) && !job.is_empty() && all_digits(id)
}

/// Where one group's system directory goes.
///
/// Without `-o` the system lands **beside** the AIMD directory it came from —
/// `/data/md/*.out` gives `/data/md.db`. That is the shape dpgen and the
/// reference script use, and it keeps a collected dataset next to the run that
/// produced it. A default of `.` was rejected earlier for scattering npy files
/// into the working directory; a default that follows the input cannot do that,
/// which is why `-o` is no longer required.
///
/// With `-o` the directory tree below the shared ancestor is rebuilt inside it;
/// a single group, whose path below the ancestor is empty, goes in under its
/// directory's own name, so `-o` is the folder the systems go into whatever
/// their number. Either way the name carries `.db`, so a downstream `filter -i`
/// sees one shape.
fn collect_dest(root: Option<&Path>, group: &Group) -> PathBuf {
    let with_db = |p: &Path| -> PathBuf {
        let name = p.file_name().and_then(|n| n.to_str()).unwrap_or("system");
        // 已经带着 .db 的不叠加（重跑同一条命令时 -i 可能指到上一轮的产物旁）
        if name.ends_with(COLLECT_SUFFIX) {
            p.to_path_buf()
        } else {
            p.with_file_name(format!("{name}{COLLECT_SUFFIX}"))
        }
    };
    // The path as the user wrote it, not canonicalized: the absolute path fills
    // the screen and is hard to recognise. `with_file_name` swaps the last
    // component, so beside it is exactly where the system lands. Only `.` / `..`
    // (`-i *.out` in the current directory) have no last name and fall back.
    let dir = if group.dir.file_name().is_some() {
        group.dir.clone()
    } else {
        group.dir.canonicalize().unwrap_or_else(|_| group.dir.clone())
    };
    match root {
        Some(r) if group.rel.as_os_str().is_empty() => {
            with_db(&r.join(dir.file_name().unwrap_or("system".as_ref())))
        }
        Some(r) => with_db(&r.join(&group.rel)),
        None => with_db(&dir),
    }
}

/// The `.out` files of one directory, which become one system.
struct Group {
    /// The directory itself, as the user wrote it — for messages.
    dir: PathBuf,
    /// Where the system goes under `-o`; empty when there is only one group.
    rel: PathBuf,
    files: Vec<PathBuf>,
}

/// One group per directory, named by the path below the shared ancestor.
///
/// The files of a directory are the restart segments of one run, so they become
/// one system rather than one each. Naming keeps the directory structure instead
/// of flattening it with separators: `-i /s/a/md/x.out /s/b/md/x.out` gives
/// `a/md` and `b/md`, and the file stem never enters the name at all.
///
/// With a single group the shared ancestor is the whole path, so `rel` is empty
/// and `collect_dest` names the system after its directory.
fn group_by_directory(inputs: &[PathBuf]) -> Vec<Group> {
    // The grouping key is the canonical path, so `a/x.out` and `./a/y.out` land in one
    // group; the names (`rel`) come from it too. The path shown is the one as written
    // (see `as_written` below), not the canonical one.
    // A bare `a.out` has parent `Some("")`, which canonicalize rejects: read it as `.`.
    let dir_of = |p: &Path| -> PathBuf {
        match p.parent() {
            Some(d) if !d.as_os_str().is_empty() => d.to_path_buf(),
            _ => PathBuf::from("."),
        }
    };
    let key_of = |p: &Path| -> PathBuf {
        let dir = dir_of(p);
        std::fs::canonicalize(&dir).unwrap_or(dir)
    };

    let mut by_dir: BTreeMap<PathBuf, (PathBuf, Vec<PathBuf>)> = BTreeMap::new();
    for p in inputs {
        let k = key_of(p);
        // 显示路径取用户写下的那一个（规范化后是绝对路径，刷屏且认不出）
        let as_written = dir_of(p);
        by_dir
            .entry(k)
            .or_insert_with(|| (as_written, Vec::new()))
            .1
            .push(p.clone());
    }
    // In key order, as the BTreeMap holds them (a separate sorted list of keys was the same)
    let order: Vec<PathBuf> = by_dir.keys().cloned().collect();

    let mut ancestor = common_ancestor(&order);
    // A group sitting at the ancestor itself would get an empty name and land in
    // `<-o>.db`, beside the `<-o>/` holding its siblings. One level up, every
    // group keeps a name and all of them nest under `-o`.
    if order.len() > 1 && order.contains(&ancestor)
        && let Some(up) = ancestor.parent() {
        ancestor = up.to_path_buf();
    }
    by_dir
        .into_iter()
        .map(|(key, (dir, files))| {
            // The ancestor (or its parent) is a prefix of every key
            let rel = key.strip_prefix(&ancestor).expect("the common ancestor of every key").to_path_buf();
            Group { dir, rel, files }
        })
        .collect()
}

/// The longest path prefix every input shares, component by component.
///
/// A shared prefix carries no distinguishing information by definition, so what
/// is left after stripping it is exactly what tells the systems apart.
///
/// filter.rs `relative_jobs` finds its common directory with its own loop, kept apart (R6):
/// for paths sharing no component (Windows paths on two drives) this returns an empty path,
/// which `strip_prefix` takes as a prefix of everything, while that loop stops at the first
/// root's drive root (review of the 2026-12-10 F5-13 change, which merged them).
fn common_ancestor(dirs: &[PathBuf]) -> PathBuf {
    let Some(first) = dirs.first() else {
        return PathBuf::new();
    };
    let mut prefix: Vec<_> = first.components().collect();
    for d in &dirs[1..] {
        let comps: Vec<_> = d.components().collect();
        let keep = prefix
            .iter()
            .zip(&comps)
            .take_while(|(a, b)| a == b)
            .count();
        prefix.truncate(keep);
    }
    prefix.iter().collect()
}

/// Reads every file of a group, concatenates them, and writes one system; returns the
/// number of errors the written products report (inspect's missing masses).
///
/// Takes the command rather than its `--overwrite`, `--type` and `--format-in` one by one
/// (review 2026-12-10 F5-9: seven parameters, two of them bare bools).
fn collect_group(
    group: &Group,
    dest: &Path,
    args: &CollectCmd,
    skipped: &mut Vec<(PathBuf, String, usize)>,
    progress: &mut ferro_render::Progress,
) -> Result<usize> {
    let inspect = args.out_type == CollectType::Inspect;
    // Checked before any file is read, for both kinds: `dest` is the system directory or,
    // for inspect, `ferro_inspect/`. ensure_writable rather than a hand-made copy (review
    // E2-11, D-2): the copy inspect had missed a plain file in the way, which surfaced as
    // the raw io error of listing it, and it only ran after every input had been read.
    // The group's files count as done then, or the bar would stop short of its total
    ensure_writable(dest, args.overwrite).inspect_err(|_| progress.advance(group.files.len()))?;

    // 先全部读进来，坏文件跳过而不毒化整个 system —— 与 reader 对坏帧的态度一致。
    //
    // Each file goes into canonical order as soon as it is read (a permutation per
    // frame): two files written independently have their own atom orders, and one
    // file does not promise a constant order from frame to frame either
    let mut parts: Vec<(PathBuf, Trajectory, AimdStats)> = Vec::new();
    // 嗅探结果单独留一份：--format-in 一给，stats.format 就恒等于它，下面那条
    // 「同目录两种格式」的守卫会失去比较的对象。嗅探本来就要跑（它出告警），
    // 守卫白拿
    let mut sniffed: Vec<(PathBuf, AimdFormat)> = Vec::new();
    for path in &group.files {
        let banner = ferro_io::sniff(path);
        if let Ok(f) = &banner {
            sniffed.push((path.clone(), *f));
        }
        let fmt = match (args.format_in, &banner) {
            // 用户说了算，但手滑写错与有意覆盖长得一样，所以说一声
            (Some(asked), Ok(seen)) if *seen != asked => {
                crate::report::note(path.display(), format!(
                    "looks like {} but --format-in says {}; reading as {}",
                    seen.name(),
                    asked.name(),
                    asked.name()
                ));
                asked
            }
            (Some(asked), _) => asked,
            (None, _) => match banner {
                Ok(f) => f,
                Err(e) => {
                    // The banner check is ferro-io's, and knows nothing of this flag
                    skipped.push((path.clone(), format!("{e:#} (--format-in reads it as a given program)"), 1));
                    progress.advance(1);
                    continue;
                }
            },
        };
        match read_aimd_as(path, fmt) {
            Ok((traj, stats)) => parts.push((path.clone(), traj.canonically_sorted(), stats)),
            Err(e) => skipped.push((path.clone(), format!("{e:#}"), 1)),
        }
        progress.advance(1);
    }
    if parts.is_empty() {
        bail!("no usable file in this directory");
    }

    // A real VASP run directory holds OUTCAR and vasprun.xml side by side, recording the
    // same frames. collect's rule is "files of one directory = segments of one run",
    // and following it would double the frame count silently: same composition, both
    // files readable, no other symptom
    if let Some((first, fmt0)) = sniffed.first()
        && let Some((path, other)) = sniffed.iter().find(|(_, f)| f != fmt0) {
        bail!(
            "{} is {} but {} is {}. A run directory holds both, and they record \
             the same frames — concatenating them would double the dataset. \
             Narrow -i to one of the two",
            first.display(), fmt0.name(), path.display(), other.name(),
        );
    }

    // Sort by first step and check one composition (ferro-analysis); the report reads the
    // ordered parts, then their frames are moved into one trajectory
    order_segments(&mut parts, |(path, traj, stats)| {
        (path.as_path(), traj, stats.steps.map(|(s, _)| s))
    })?;
    report_group(&parts);
    let format = parts[0].2.format;
    let (all, sources) = stitch_segments(parts.into_iter().map(|(path, traj, _)| (path, traj)));
    // `-i md.out` in the run directory makes it `.`, which names no run: the system it went to does
    let source = if group.dir.file_name().is_some() { group.dir.as_path() } else { dest };
    report_kind_labels(source, &all);
    if inspect {
        let name = group
            .dir
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_else(|| "run".to_string());
        return super::inspect::write_all(&all, format, dest, &name, &sources);
    }
    write_deepmd_npy(&all, dest)?;
    Ok(0)
}

/// What one system's source files hold that is not a clean read; a clean file says nothing.
fn report_group(parts: &[(PathBuf, Trajectory, AimdStats)]) {
    for (path, _, st) in parts {
        if st.n_dropped() > 0 {
            // Dropped frames are never silent: 3000 of 5000 dropped means the SCF settings are
            // wrong. The rule depends on the format (OUTCAR reads VASP's own verdict, vasprun
            // can only count SCF steps), so the breakdown gives it too: otherwise one run read
            // from another source drops a different count, and nobody can say why
            let hint = if st.n_no_cell > 0 {
                "; for no cell line print &MOTION/&PRINT/&CELL to __STD_OUT__, see `ferro doc dataset collect`"
            } else {
                ""
            };
            crate::report::warn(path.display(), format!(
                "{} of {} frame(s) dropped ({}){hint}",
                st.n_dropped(), st.n_kept + st.n_dropped(), st.breakdown()
            ));
        }
        if st.n_layout_drift > 0 {
            crate::report::warn(path.display(), format!(
                "{} frame(s) print their blocks at a different offset than the first; \
                 extra output may be interleaved — check a few frames by hand",
                st.n_layout_drift
            ));
        }
        // 版本提示由 reader 判定、这里打印:库自己 print 就没人关得掉,
        // 而 collect 一次要读几十个文件
        if let Some(note) = &st.version_note {
            crate::report::note(path.display(), note);
        }
    }
    // A restart overlaps by a few steps; two files of one span, frame count and first frame
    // are one run collected twice (a copied or renamed log), and their frames are not
    // de-duplicated either (review 2026-11-13, doubtful item turned fix). The span alone is
    // not enough: ferro numbers vasprun.xml's steps itself from 1, and an OUTCAR, a pw.x md and
    // a CP2K run restarted without a checkpoint count from the start again, so two equal-length
    // restarts share a span with different frames (review of the first version; pw.x's own
    // numbers since review 2026-11-22 D2-7)
    for (k, (path, traj, st)) in parts.iter().enumerate() {
        let Some((a, b)) = st.steps else { continue };
        let same = |t: &Trajectory, s: &AimdStats| {
            s.steps == st.steps && t.n_frames() == traj.n_frames()
                && t.frames.first().map(|f| (f.energy, f.positions()))
                    == traj.frames.first().map(|f| (f.energy, f.positions()))
        };
        if let Some((first, _, _)) = parts[..k].iter().find(|(_, t, s)| same(t, s)) {
            crate::report::warn(path.display(), format!(
                "repeats {}: steps {a}-{b} and the same first frame, one run collected twice; \
                 its frames are in the system twice, leave out one of the two files", first.display()));
        }
    }
}

/// Notes the kind names CP2K carried in, once per system, against `source` (its AIMD directory).
///
/// `type_map.raw` is built from the ELEMENT, so two kinds sharing one element
/// (`Fe1`/`Fe2`, a spin guess) become one training type. That is the right
/// default for a DeePMD model, but it throws away a distinction the person
/// deliberately made in the CP2K input, so it is said out loud rather than
/// left to be discovered in the type map.
fn report_kind_labels(source: &Path, traj: &Trajectory) {
    let Some(first) = traj.first() else { return };
    let mut seen: BTreeMap<(&str, &str), usize> = BTreeMap::new();
    for a in first.atoms() {
        if let Some(l) = a.label {
            *seen.entry((l, a.element)).or_default() += 1;
        }
    }
    if seen.is_empty() {
        return;
    }
    let pairs: Vec<String> = seen
        .iter()
        .map(|((label, element), n)| format!("{label} -> {element} ({n})"))
        .collect();
    crate::report::note(source.display(), format!(
        "kind names kept as labels, type_map uses the element: {}", pairs.join("  ")));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hidden() -> ferro_render::Progress {
        ferro_render::Progress::new("collect", 0, "files", false)
    }

    /// The command `collect_group` takes: no --overwrite, no --format-in.
    fn cmd(out_type: CollectType) -> CollectCmd {
        CollectCmd { input: Vec::new(), output: None, mkdir: false, overwrite: false, out_type, format_in: None }
    }

    fn rels(inputs: &[&str]) -> Vec<String> {
        let paths: Vec<PathBuf> = inputs.iter().map(PathBuf::from).collect();
        group_by_directory(&paths)
            .iter()
            .map(|g| g.rel.display().to_string())
            .collect()
    }

    #[test]
    fn the_shared_ancestor_is_stripped_and_the_rest_kept_nested() {
        // 公共祖先 /s 剥掉，其余层级原样保留 —— 不用分隔符压平
        assert_eq!(rels(&["/s/a/md/x.out", "/s/b/md/x.out"]), vec!["a/md", "b/md"]);
        assert_eq!(rels(&["run1/total.out", "run2/total.out"]), vec!["run1", "run2"]);
    }

    /// One CP2K single point of the same two atoms, written in a chosen order.
    ///
    /// `si_first` flips only the order the atoms appear in — the physics is
    /// identical, which is what makes the assertion below sharp.
    fn sp_text(si_first: bool) -> String {
        let head = " CP2K| version string:                                       CP2K version 2025.2\n\
                    \x20GLOBAL| Run type                                                   ENERGY_FORCE\n\
                    \x20CELL| Volume [angstrom^3]:                                           125.000000\n\
                    \x20CELL| Vector a [angstrom]:       5.000     0.000     0.000   |a| =     5.000000\n\
                    \x20CELL| Vector b [angstrom]:       0.000     5.000     0.000   |b| =     5.000000\n\
                    \x20CELL| Vector c [angstrom]:       0.000     0.000     5.000   |c| =     5.000000\n\
                    \x20CELL| Periodicity                                                           XYZ\n\n\
                    \x20MODULE QUICKSTEP: ATOMIC COORDINATES IN ANGSTROM\n\n\
                    \x20\x20 Atom Kind Element         X             Y             Z       Z(eff)     Mass\n";
        let si = "Si   14      0.000000      0.000000      0.000000   4.0000  28.0855";
        let ox = "O     8      1.000000      0.000000      0.000000   6.0000  15.9994";
        let (first, second) = if si_first { (si, ox) } else { (ox, si) };
        // 力跟着各自的原子走：Si 受 +x，O 受 -x
        let (f1, f2) = if si_first { (1.0, -1.0) } else { (-1.0, 1.0) };
        format!(
            "{head}      1    1 {first}\n      2    2 {second}\n\n\
             \x20*** SCF run converged in     4 steps ***\n\n\
             \x20ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]            -10.000000000000000\n\n\
             \x20FORCES| Atomic forces [hartree/bohr]\n\
             \x20FORCES|   Atom     x               y               z               |f|\n\
             \x20FORCES|      1 {f1:.8E}  0.00000000E+00  0.00000000E+00   1.00000000E-02\n\
             \x20FORCES|      2 {f2:.8E}  0.00000000E+00  0.00000000E+00   1.00000000E-02\n\
             \x20FORCES| Sum     0.00000000E+00  0.00000000E+00  0.00000000E+00\n",
            f1 = f1 * 1e-2,
            f2 = f2 * 1e-2,
        )
    }

    /// A plain file where the system directory should go is refused by name, not with
    /// the raw io error of listing it (review E2-11).
    #[test]
    fn a_file_in_the_way_of_the_system_directory_is_refused() {
        let dir = std::env::temp_dir().join(format!("ferro_collect_file_in_the_way_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("a.out"), sp_text(true)).unwrap();
        let dest = dir.join("out.db");
        std::fs::write(&dest, "occupied").unwrap();
        let group = Group { dir: dir.clone(), rel: PathBuf::new(), files: vec![dir.join("a.out")] };
        let err = collect_group(&group, &dest, &cmd(CollectType::Deepmd), &mut Vec::new(), &mut hidden()).unwrap_err();
        assert!(format!("{err:#}").contains("--overwrite"), "{err:#}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The same for `--type inspect`, and before any input is read: the file listed in
    /// the group does not exist, so reading first would fail differently (review D-2)
    #[test]
    fn a_file_in_the_way_of_the_inspect_directory_is_refused_before_reading() {
        let dir = std::env::temp_dir().join(format!("ferro_collect_inspect_in_the_way_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let dest = dir.join(super::super::inspect::DIR_NAME);
        std::fs::write(&dest, "occupied").unwrap();
        let group = Group { dir: dir.clone(), rel: PathBuf::new(), files: vec![dir.join("missing.out")] };
        let err = collect_group(&group, &dest, &cmd(CollectType::Inspect), &mut Vec::new(), &mut hidden()).unwrap_err();
        assert!(format!("{err:#}").contains("exists and is not empty (pass --overwrite)"), "{err:#}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Two files of one composition written in different atom orders are one system.
    ///
    /// CP2K writes the atoms in whatever order the input listed them, so two single
    /// points of the same material routinely disagree. Before the canonical sort this
    /// was an error message holding two identical formulas.
    #[test]
    fn files_whose_atom_order_differs_collect_into_one_system() {
        let dir = std::env::temp_dir().join(format!("ferro_collect_atom_order_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("a.out"), sp_text(true)).unwrap();
        std::fs::write(dir.join("b.out"), sp_text(false)).unwrap();

        let group = Group {
            dir: dir.clone(),
            rel: PathBuf::new(),
            files: vec![dir.join("a.out"), dir.join("b.out")],
        };
        let dest = dir.join("out.db");
        let mut skipped = Vec::new();
        collect_group(&group, &dest, &cmd(CollectType::Deepmd), &mut skipped, &mut hidden()).unwrap();
        assert!(skipped.is_empty());

        let (traj, _) = read_deepmd_npy(&dest).unwrap();
        assert_eq!(traj.n_frames(), 2);
        // 规范序是 (Z, 符号)：O(8) 在前，Si(14) 在后 —— 与写出的顺序无关
        let elems: Vec<&str> = traj.frames[0].atoms().map(|a| a.element).collect();
        assert_eq!(elems, vec!["O", "Si"]);

        // 两份文件描述的是同一个构型，重排之后两帧必须逐位相同
        let (f0, f1) = (&traj.frames[0], &traj.frames[1]);
        for i in 0..2 {
            assert!(
                (f0.positions()[i] - f1.positions()[i]).norm() < 1e-12,
                "atom {i}: {:?} vs {:?}",
                f0.positions()[i],
                f1.positions()[i]
            );
            let (a, b) = (f0.forces().unwrap()[i], f1.forces().unwrap()[i]);
            assert!((a - b).norm() < 1e-12, "force {i}: {a:?} vs {b:?}");
        }
        // 力确实跟着原子走了，而不是两帧都成了零
        assert!(f0.forces().unwrap()[0].x < 0.0, "O 受 -x");
        assert!(f0.forces().unwrap()[1].x > 0.0, "Si 受 +x");

        let _ = std::fs::remove_dir_all(&dir);
    }

    fn collect_dir(name: &str, files: &[(&str, String)]) -> (PathBuf, Result<Trajectory>) {
        let dir = std::env::temp_dir().join(format!("{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        for (file, text) in files {
            std::fs::write(dir.join(file), text).unwrap();
        }
        let group = Group {
            dir: dir.clone(),
            rel: PathBuf::new(),
            files: files.iter().map(|(f, _)| dir.join(f)).collect(),
        };
        let dest = dir.join("out.db");
        let mut skipped = Vec::new();
        let read = collect_group(&group, &dest, &cmd(CollectType::Deepmd), &mut skipped, &mut hidden())
            .and_then(|_| Ok(read_deepmd_npy(&dest)?.0));
        (dir, read)
    }

    /// 一批单点里有一个没收敛：reader 对「一帧不剩」报错，collect 把这份文件 SKIP 掉，
    /// 不能让它以空组成去和别的文件比、使整个目录失败。排在第一个的就是它时也一样
    #[test]
    fn a_file_whose_frames_were_all_dropped_does_not_fail_the_directory() {
        let failed = sp_text(true).replace("SCF run converged", "SCF run NOT converged");
        let (dir, read) = collect_dir("ferro_collect_all_dropped",
            &[("a.out", failed), ("b.out", sp_text(true)), ("c.out", sp_text(false))]);
        assert_eq!(read.unwrap().n_frames(), 2);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A run directory named *.db, without -o, would be its own destination: refused before
    /// anything is read or written, --overwrite or not (review 2026-11-22 D5-4)
    #[test]
    fn a_run_directory_named_db_is_not_its_own_destination() {
        let root = std::env::temp_dir().join(format!("ferro_collect_self_dest_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let run = root.join("run.db");
        std::fs::create_dir_all(&run).unwrap();
        std::fs::write(run.join("sp.out"), sp_text(true)).unwrap();
        let args = CollectCmd {
            input: vec![run.join("sp.out")],
            output: None,
            mkdir: false,
            overwrite: true,
            out_type: CollectType::Deepmd,
            format_in: None,
        };
        let err = run_collect(&args).unwrap_err().to_string();
        assert!(err.contains("would be written into itself") && err.contains("; give -o"), "{err}");
        assert_eq!(std::fs::read_dir(&run).unwrap().count(), 1, "the run directory was touched");
        // Under an -o that is its parent: the hint is another -o (review of 72ea41c)
        let args = CollectCmd { output: Some(root.clone()), ..args };
        let err = run_collect(&args).unwrap_err().to_string();
        assert!(err.contains("would be written into itself") && err.contains("give another -o"), "{err}");
        let _ = std::fs::remove_dir_all(&root);
    }

    /// Review 2026-12-10 F5-G5: `foo/` and `foo.db/` under one -o map to the same system;
    /// refused before anything is written, rather than the later one overwriting the earlier
    #[test]
    fn two_groups_with_one_destination_are_refused() {
        let root = std::env::temp_dir().join(format!("ferro_collect_one_dest_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let inputs: Vec<PathBuf> = ["foo", "foo.db", "Bar", "bar.db"].iter().map(|d| {
            std::fs::create_dir_all(root.join(d)).unwrap();
            std::fs::write(root.join(d).join("sp.out"), sp_text(true)).unwrap();
            root.join(d).join("sp.out")
        }).collect();
        let out = root.join("out");
        let args = CollectCmd {
            input: inputs,
            output: Some(out.clone()),
            mkdir: true,
            overwrite: true,
            out_type: CollectType::Deepmd,
            format_in: None,
        };
        let err = run_collect(&args).unwrap_err().to_string();
        assert!(err.contains("would both be written to"), "{err}");
        assert!(!out.join("foo.db").exists(), "a system was written");
        // Only in case: one directory on a case-insensitive filesystem
        let args = CollectCmd { input: args.input[2..].to_vec(), ..args };
        let err = run_collect(&args).unwrap_err().to_string();
        assert!(err.contains("would both be written to") && err.contains("differ only in case"), "{err}");
        assert!(!out.join("bar.db").exists(), "a system was written");
        let _ = std::fs::remove_dir_all(&root);
    }

    /// One directory per single point (the VASP SP layout): a directory whose only
    /// file is unusable is one failed input, not two. It used to count once as the
    /// skipped file and once more as the directory left with no usable file
    #[test]
    fn a_directory_whose_only_file_is_unusable_counts_as_one_failure() {
        let root = std::env::temp_dir().join(format!("ferro_collect_one_failure_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let failed = sp_text(true).replace("SCF run converged", "SCF run NOT converged");
        for (d, text) in [("bad", failed), ("good", sp_text(true))] {
            std::fs::create_dir_all(root.join(d)).unwrap();
            std::fs::write(root.join(d).join("sp.out"), text).unwrap();
        }
        let args = CollectCmd {
            input: vec![root.join("bad/sp.out"), root.join("good/sp.out")],
            output: Some(root.join("out")),
            mkdir: true,
            overwrite: false,
            out_type: CollectType::Deepmd,
            format_in: None,
        };
        assert_eq!(run_collect(&args).unwrap(), 1);
        assert!(root.join("out/good.db/type.raw").exists());
        let _ = std::fs::remove_dir_all(&root);
    }

    /// QE pw.x 实算输出：单点按文件成帧（没收敛的那份被 SKIP），md 逐步成帧，
    /// virial = 应力 × 体积（同号，正 = 受压）
    #[test]
    fn quantum_espresso_outputs_collect() {
        let fixture = |n: &str| std::fs::read_to_string(format!("{}/../tests/{n}", env!("CARGO_MANIFEST_DIR"))).unwrap();
        let (dir, read) = collect_dir("ferro_collect_qe_sp",
            &[("a.out", fixture("qe75_sp_noconv.out")), ("b.out", fixture("qe75_sp.out"))]);
        let sp = read.unwrap();
        assert_eq!(sp.n_frames(), 1);
        assert!((sp.frames[0].energy.unwrap() - -3567.569297968025).abs() < 1e-8);
        let _ = std::fs::remove_dir_all(&dir);

        let (dir, read) = collect_dir("ferro_collect_qe_md", &[("pw.out", fixture("qe75_md.out"))]);
        let md = read.unwrap();
        assert_eq!(md.n_frames(), 5);
        let direct = ferro_io::read_aimd_as(Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/qe75_md.out")), ferro_io::AimdFormat::QeOut).unwrap().0;
        for (a, b) in md.frames.iter().zip(&direct.frames) {
            assert!((a.energy.unwrap() - b.energy.unwrap()).abs() < 1e-9);
            let ds = (a.stress.unwrap() - b.stress.unwrap()).abs().max();
            assert!(ds < 1e-12, "virial.npy 读回的应力与 reader 一致（差 {ds}）");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn pjm_log_names_are_recognised_and_nothing_else() {
        assert!(is_pjm_log("x0-job.123.out"));
        assert!(is_pjm_log("x1-a.b-c.99.out"), "jobname 可含 . 与 -");
        assert!(!is_pjm_log("x1-run.out"), "无 jobid 的是用户自己的文件");
        assert!(!is_pjm_log("x0-.123.out"), "jobname 不能为空");
        assert!(!is_pjm_log("x0-job.12a.out"), "jobid 必须全是数字");
        assert!(!is_pjm_log("total.out"));
    }

    #[test]
    fn a_directory_of_only_pjm_logs_forms_no_group() {
        let paths: Vec<PathBuf> = ["/s/run1/total.out", "/s/run1/x0-j.1.out", "/s/run2/x1-j.2.out"]
            .iter()
            .map(PathBuf::from)
            .collect();
        let kept = drop_pjm_logs(paths).unwrap();
        assert_eq!(kept, vec![PathBuf::from("/s/run1/total.out")]);
        assert_eq!(group_by_directory(&kept).len(), 1, "run2 只有 PJM 日志，不应成组");
    }

    #[test]
    fn all_inputs_being_pjm_logs_is_an_error() {
        let paths = vec![PathBuf::from("x0-j.1.out"), PathBuf::from("x1-j.1.out")];
        let err = drop_pjm_logs(paths).unwrap_err().to_string();
        assert!(err.contains("all 2 input(s)"), "报错应点明全部被剔除：{err}");
    }

    #[test]
    fn a_single_directory_leaves_an_empty_name() {
        // One group: the shared ancestor is the whole path; collect_dest names it
        assert_eq!(rels(&["/s/run1/a.out", "/s/run1/b.out"]), vec![""]);
    }

    #[test]
    fn files_of_one_directory_become_one_group() {
        let paths: Vec<PathBuf> = ["/s/run1/a.out", "/s/run1/b.out", "/s/run2/c.out"]
            .iter()
            .map(PathBuf::from)
            .collect();
        let groups = group_by_directory(&paths);
        assert_eq!(groups.len(), 2);
        assert_eq!(groups[0].files.len(), 2);
        assert_eq!(groups[1].files.len(), 1);
    }

    #[test]
    fn uneven_depth_is_kept_as_given() {
        // 输入本来就不齐，产物忠实反映；find_systems 与 merge 都是递归的
        assert_eq!(rels(&["/s/a/total.out", "/s/b/md/total.out"]), vec!["a", "b/md"]);
    }

    #[test]
    fn a_group_sitting_at_the_ancestor_is_named_by_its_directory() {
        // Otherwise its rel is empty and it lands in `<-o>.db`, outside the
        // `<-o>/` that holds its sibling groups.
        assert_eq!(rels(&["/s/md/x.out", "/s/md/sub/y.out"]), vec!["md", "md/sub"]);
    }

    #[test]
    fn a_bare_file_name_groups_under_the_current_directory() {
        // `Path::new("a.out").parent()` is `Some("")`, not `None`. cargo runs
        // tests from the crate directory, so `.` canonicalises to `ferro-cli`.
        assert_eq!(rels(&["a.out", "src/b.out"]), vec!["ferro-cli", "ferro-cli/src"]);
        let groups = group_by_directory(&[PathBuf::from("a.out")]);
        let dest = collect_dest(None, &groups[0]);
        assert_eq!(dest.file_name().unwrap(), "ferro-cli.db", "got {}", dest.display());
    }

    #[test]
    fn the_common_ancestor_stops_at_the_first_difference() {
        let dirs = vec![PathBuf::from("/s/a/md"), PathBuf::from("/s/a/opt")];
        assert_eq!(common_ancestor(&dirs), PathBuf::from("/s/a"));
        let disjoint = vec![PathBuf::from("/x/a"), PathBuf::from("/y/b")];
        assert_eq!(common_ancestor(&disjoint), PathBuf::from("/"));
    }

    /// The default destination sits beside the AIMD directory and carries `.db`.
    #[test]
    fn collect_defaults_beside_the_input_and_never_doubles_the_suffix() {
        let g = |dir: &str, rel: &str| Group {
            dir: PathBuf::from(dir),
            rel: PathBuf::from(rel),
            files: vec![],
        };
        // 不给 -o：同级，加 .db
        assert_eq!(collect_dest(None, &g("data/md", "")), PathBuf::from("data/md.db"));
        // 给了 -o：重建目录结构，末级同样加 .db
        assert_eq!(
            collect_dest(Some(Path::new("out")), &g("data/md", "a/md")),
            PathBuf::from("out/a/md.db")
        );
        // An empty rel is a single group: it still goes inside -o, under its own name.
        // It used to become `out.db` beside an empty `out/`.
        assert_eq!(
            collect_dest(Some(Path::new("out")), &g("data/md", "")),
            PathBuf::from("out/md.db")
        );
        // 已带 .db 的不叠加
        assert_eq!(collect_dest(None, &g("data/md.db", "")), PathBuf::from("data/md.db"));
    }
}
