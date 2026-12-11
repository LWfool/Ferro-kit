//! `ferro dataset` — build and maintain machine-learning training sets.
//!
//! Three steps, deliberately separate commands rather than one pipeline flag,
//! because the first one is expensive and its output is what gets backed up:
//!
//! - `collect` — AIMD output → DeePMD system directories
//! - `filter`  — quality selection on an existing dataset
//! - `merge`   — combine same-composition datasets, resize sets
//!
//! `collect` writes one system directory per input DIRECTORY: the `.out` files
//! sitting together are the restart segments of one run, so putting them back
//! together is restoring a trajectory, not merging datasets. That is the line
//! between the two commands — `collect` reassembles the pieces of ONE run,
//! `merge` combines DIFFERENT runs of the same composition.

mod collect;
mod filter;
mod inspect;
mod merge;

pub use collect::CollectCmd;
pub use filter::FilterCmd;
pub use merge::MergeCmd;
use collect::run_collect;
use filter::run_filter;
use merge::run_merge;

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use clap::{Args, Subcommand};

use crate::batch::expand_inputs;
use ferro_analysis::ml::dataset::{
    composition_key, filter_diagnostics, filter_frames, group_name, order_segments, quantiles,
    shuffle_order, shuffle_within, stitch_segments, FilterParams, FilterResult, Split, DEFAULT_F_MAX, DEFAULT_S_MAX_GPA,
    DEFAULT_SEED,
};
use ferro_analysis::first_shell_cutoffs;
use ferro_core::units::{convert_pressure, PressureUnit};
use ferro_core::Trajectory;
use ferro_io::{
    read_aimd_as, read_deepmd_npy, set_bounds, write_deepmd_npy,
    write_deepmd_npy_bounds, write_deepmd_npy_sets, write_extxyz_with, AimdFormat, AimdStats, Format,
    StressKey,
};

#[derive(Subcommand, Debug)]
pub enum DatasetCmd {
    /// Extract AIMD output into DeePMD system directories
    Collect(CollectCmd),
    /// Drop low-quality frames from existing datasets
    Filter(FilterCmd),
    /// Combine datasets of the same composition
    Merge(MergeCmd),
}

/// What `collect` produces.
///
/// A separate enum from [`OutType`] on purpose. `collect` cannot write nep/extxyz
/// today, so the two value sets do not overlap beyond `deepmd`; folding `Inspect`
/// into `OutType` would list it in `filter --help` and `merge --help`, where it is
/// rejected at run time — and the help/clap drift test checks option *names*, not
/// value sets, so that dishonesty would go unnoticed.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, clap::ValueEnum)]
pub enum CollectType {
    /// DeePMD system directory (`type.raw` + `set.NNN/*.npy`)
    #[default]
    Deepmd,
    /// Diagnostics only: trajectory, last structure and per-frame scalars.
    /// Writes no dataset.
    Inspect,
}

/// What `filter` / `merge` write out.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, clap::ValueEnum)]
pub enum OutType {
    /// DeePMD system directory (`type.raw` + `set.NNN/*.npy`)
    #[default]
    Deepmd,
    /// One extxyz file per system, stress carried as `virial=` (GPUMD / NEP)
    Nep,
    /// One extxyz file per system, stress carried as `stress=` (ASE convention)
    Extxyz,
}

impl OutType {
    /// The stress key, or `None` for the DeePMD path.
    fn stress_key(self) -> Option<StressKey> {
        match self {
            Self::Deepmd => None,
            Self::Nep => Some(StressKey::Virial),
            Self::Extxyz => Some(StressKey::Stress),
        }
    }

    /// What the output is called, and the labels it holds for every frame or for none:
    /// DeePMD all four, NEP (GPUMD) energy and forces. extxyz has none: it is written per
    /// frame, a missing label is a missing key.
    fn all_or_none_labels(self) -> (&'static str, &'static [(&'static str, Has)]) {
        const LABELS: [(&str, Has); 4] = [
            ("energy", |f| f.energy.is_some()),
            ("forces", |f| f.forces().is_some()),
            ("a virial", |f| f.stress.is_some()),
            // As the DeePMD writer's nopbc: no cell, or periodic along no axis
            ("a periodic box", |f| f.cell.is_some() && f.pbc != [false; 3]),
        ];
        match self {
            Self::Deepmd => ("a DeePMD set", &LABELS),
            Self::Nep => ("a NEP training set", &LABELS[..2]),
            Self::Extxyz => ("an extxyz file", &[]),
        }
    }
}

/// Whether a frame carries one label, for [`OutType::all_or_none_labels`].
type Has = fn(&ferro_core::Frame) -> bool;

/// Refuses a system that carries one of the labels `out_type` holds all-or-none on some of its
/// frames only. DeePMD itself loads a system set by set, so `set.*` directories that differ are
/// legal input; ferro's writers are not, and used to refuse it only after the work was done
/// (review 2026-11-22 D5-5). For `filter` and `merge`, on each system as it was read.
fn refuse_partial_labels(sys: &Path, traj: &Trajectory, out_type: OutType) -> Result<()> {
    let (format, labels) = out_type.all_or_none_labels();
    for (what, has) in labels {
        let n = traj.frames.iter().filter(|f| !has(f)).count();
        if n > 0 && n < traj.frames.len() {
            bail!("{}: {n} of its {} frames lack {what} (its set.* directories differ), which {format} \
                   holds for every frame or none; split it by set first",
                  sys.display(), traj.frames.len());
        }
    }
    Ok(())
}

/// The three split parts, in output order; their suffixes (dpgen / dpdata's) are recognised
/// on input and written on output. One table: a second list of the suffixes, in another
/// order, used to sit beside it (review 2026-12-09 E5-6).
const SPLIT_PARTS: [(&str, &str); 3] =
    [("train", ".train"), ("valid", ".valid"), ("test", ".test")];

/// What an unsplit product is called: everything filter and merge write is training
/// data unless a split says otherwise.
const TRAIN_SUFFIX: &str = ".train";

/// What `collect` calls its products — raw, unfiltered data straight off an AIMD run.
///
/// Not a split suffix: it says where the data came from, not which part of a split
/// it is, so it never enters `SPLIT_PARTS`. Putting it there would make the
/// "a `.valid` input must not be split again" guard reject `.db` inputs too.
/// `filter` and `merge` strip it before naming their own products, so a collected
/// `run1.db` filters to `run1.train` rather than `run1.db.train`.
const COLLECT_SUFFIX: &str = ".db";

/// Frames per set unless told otherwise, for `filter` and `merge` alike.
const DEFAULT_SET_SIZE: usize = 400;

/// Appends a split suffix to the last component of a path.
fn with_suffix(p: &Path, suffix: &str) -> PathBuf {
    let name = p.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
    p.with_file_name(format!("{name}{suffix}"))
}

/// Refuses to write over an existing dataset unless told to.
fn ensure_writable(dest: &Path, overwrite: bool) -> Result<()> {
    if !overwrite && occupied(dest)? {
        bail!("{} exists and is not empty (pass --overwrite)", dest.display());
    }
    Ok(())
}

/// A file, or a directory with something in it.
fn occupied(dest: &Path) -> Result<bool> {
    Ok(if dest.is_dir() { std::fs::read_dir(dest)?.next().is_some() } else { dest.exists() })
}

/// Removes a product `write_as` wrote: a DeePMD directory or an extxyz file.
fn remove_dest(dest: &Path) -> Result<()> {
    if dest.is_dir() {
        std::fs::remove_dir_all(dest)
    } else {
        std::fs::remove_file(dest)
    }
    .with_context(|| format!("cannot remove {}", dest.display()))
}

/// Checks that writing `base` leaves no split of two draws behind (review 2026-11-22 D5-2).
/// Run by `write_split`, per system: an occupied destination fails that system alone,
/// like any write error, so it is not checked before the inputs are read. Split: every part, the ones this draw leaves
/// empty included, is free or `--overwrite` was given (`write_split` then removes the empty
/// ones). Unsplit: `x.train` holds every frame, so an old `x.valid` / `x.test` beside it
/// holds frames of the new train, whatever `--overwrite` says (review of b3d9156).
fn check_split_dests(base: &Path, split: &Split, ty: OutType, overwrite: bool) -> Result<()> {
    let targets = split_targets(base, split);
    for t in &targets {
        ensure_writable(&dest_of(t, ty), overwrite)?;
    }
    if split.is_off() {
        refuse_stale_held_out(&targets[0], ty)?;
    }
    Ok(())
}

/// Refuses an unsplit `x.train` beside an `x.valid` / `x.test` left by an earlier split: the
/// new train holds every frame, so the old held-out parts hold frames of it, whatever
/// `--overwrite` says (review of b3d9156). Also run by `merge --mode by-source`, which is
/// never split (review 2026-12-10 F5-G1).
fn refuse_stale_held_out(train: &Path, ty: OutType) -> Result<()> {
    if !train.file_name().is_some_and(|n| n.to_string_lossy().ends_with(TRAIN_SUFFIX)) {
        return Ok(());
    }
    let stem = without_suffix(train, TRAIN_SUFFIX);
    for (_, suffix) in &SPLIT_PARTS[1..] {
        let held = dest_of(&with_suffix(&stem, suffix), ty);
        if occupied(&held)? {
            bail!("{} is left from an earlier split, and the unsplit {} would hold its frames; \
                   remove it or give another -o", held.display(), dest_of(train, ty).display());
        }
    }
    Ok(())
}

/// How every part of a run is written: the form, the DeePMD set size, and whether an existing
/// destination may be replaced (review 2026-12-10 F5-12: the three were passed one by one
/// through write_split to write_as).
#[derive(Clone, Copy)]
struct OutSpec {
    ty: OutType,
    /// Frames per `set.NNN`; only the DeePMD form has sets
    set_size: usize,
    overwrite: bool,
}

/// Writes one trajectory in the requested form; returns the path written.
fn write_as(traj: &Trajectory, base: &Path, spec: OutSpec) -> Result<PathBuf> {
    let path = dest_of(base, spec.ty);
    ensure_writable(&path, spec.overwrite)?;
    match spec.ty.stress_key() {
        None => {
            write_deepmd_npy_sets(traj, &path, spec.set_size)?;
            Ok(path)
        }
        Some(key) => {
            if let Some(parent) = path.parent() {
                std::fs::create_dir_all(parent)
                    .with_context(|| format!("cannot create {}", parent.display()))?;
            }
            write_extxyz_with(traj, &path, key, false)?;
            Ok(path)
        }
    }
}

/// The path `write_as` writes for `base`: the DeePMD system directory itself, `base.xyz` for
/// NEP (GPUMD's `train.xyz`), or `base.extxyz`, which ferro reads back whole: it reads a `.xyz`
/// as plain XYZ (user decision 2026-12-09, review of 96feab1).
fn dest_of(base: &Path, ty: OutType) -> PathBuf {
    let ext = match ty {
        OutType::Deepmd => return base.to_path_buf(),
        OutType::Nep => "xyz",
        OutType::Extxyz => "extxyz",
    };
    // Not with_extension: base often ends in .train, which it would replace as an extension
    PathBuf::from(format!("{}.{ext}", base.display()))
}

/// The split suffix `name` already carries, if any.
fn split_suffix_of(name: &str) -> Option<&'static str> {
    SPLIT_PARTS.iter().map(|&(_, s)| s).find(|s| name.ends_with(s))
}

/// Strips a trailing `suffix` from the last component of a path, which is otherwise kept.
///
/// - [`COLLECT_SUFFIX`] (`.db`), so a collected system can be renamed by filter / merge.
///   Applied before the split logic: `.db` is not one of the split suffixes, so leaving it
///   on would stack a second suffix onto the name and break `merge`'s shared-suffix check,
///   which reads only the trailing segment.
/// - [`TRAIN_SUFFIX`] (`.train`), so the parts of a split can be named afresh. Only `.train`
///   is stripped, and only the split path reaches this: `.valid` / `.test` inputs are refused
///   before any file is read, because slicing a training set out of a held-out set is a
///   mistake, not a workflow.
fn without_suffix(base: &Path, suffix: &str) -> PathBuf {
    let Some(name) = base.file_name().and_then(|n| n.to_str()) else {
        return base.to_path_buf();
    };
    match name.strip_suffix(suffix) {
        Some(stem) => base.with_file_name(stem),
        None => base.to_path_buf(),
    }
}

/// Writes every non-empty part of a split and reports each line.
///
/// Unsplit output still gets `.train`: everything `filter` and `merge` write is meant
/// for training unless a split says otherwise, and an unlabelled directory downstream is
/// one nobody can place. A name that already ends in a split suffix keeps it — appending
/// would give `sysA.train.train`. `system` is `base` relative to `-o`; it seeds the split.
fn write_split(traj: Trajectory, base: &Path, system: &Path, split: &Split, spec: OutSpec) -> Result<()> {
    check_split_dests(base, split, spec.ty, spec.overwrite)?;
    let targets = split_targets(base, split);
    if split.is_off() {
        let dest = write_as(&traj, &targets[0], spec)?;
        outln!("  -> {}", dest.display());
        return Ok(());
    }
    let base = without_suffix(base, COLLECT_SUFFIX);
    // Seeded per system by its path under -o, without `.db` / `.train`, so neither -o nor the
    // suffix the input came with changes the draw, and a/md and b/md differ (review 2026-11-13,
    // doubtful item turned fix, user decision: filter and merge alike; the leaf name alone
    // made nested systems of one name collide). Hashed as bytes, not lossily as text
    let system = without_suffix(&without_suffix(system, COLLECT_SUFFIX), TRAIN_SUFFIX);
    if system.as_os_str().is_empty() {
        bail!("{}: no system name under -o to seed the split with", base.display());
    }
    let parts = split.for_system(system.as_os_str().as_encoded_bytes())
        .parts(traj.n_frames(), &base.display().to_string())?;
    // A part this draw leaves empty keeps no old one: under --overwrite an old valid beside
    // the new train is a split of two draws (review of b3d9156; check_split_dests has refused
    // it without --overwrite)
    for (idx, t) in targets.iter().enumerate() {
        let dest = dest_of(t, spec.ty);
        if parts[idx].is_empty() && dest.exists() {
            remove_dest(&dest)?;
        }
    }
    // A part that fails takes the parts written before it along: a new train without its
    // held-out parts is half a split (review of b3d9156)
    let mut written: Vec<PathBuf> = Vec::new();
    // Moved, not copied: the parts together hold the system once (review 2026-12-09 E5-2)
    let subs = traj.into_parts(&parts);
    for (idx, ((label, _), sub)) in SPLIT_PARTS.iter().zip(subs).enumerate() {
        if parts[idx].is_empty() {
            continue;
        }
        match write_as(&sub, &targets[idx], spec) {
            Ok(dest) => {
                outln!("  {:<5} {:5} frames -> {}", label, parts[idx].len(), dest.display());
                written.push(dest);
            }
            Err(e) => {
                for w in &written {
                    let _ = remove_dest(w);
                }
                return Err(e);
            }
        }
    }
    Ok(())
}

/// The paths `write_split` writes for `base` (a DeePMD system directory each; nep / extxyz add
/// `.xyz` / `.extxyz`): one unsplit, else the train / valid / test parts in `SPLIT_PARTS` order, empty
/// parts included. Callers that guard the destination ask here, so they cannot drift from
/// what is written.
fn split_targets(base: &Path, split: &Split) -> Vec<PathBuf> {
    // Strip collect's `.db` first: it says where the data came from, not which part of a split.
    // Kept, it would stack into run1.db.train, and merge's shared-suffix check reads only the last part
    let base = without_suffix(base, COLLECT_SUFFIX);
    if split.is_off() {
        return vec![match base.file_name().and_then(|n| n.to_str()) {
            Some(name) if split_suffix_of(name).is_some() => base.clone(),
            _ => with_suffix(&base, TRAIN_SUFFIX),
        }];
    }
    let stem = without_suffix(&base, TRAIN_SUFFIX);
    SPLIT_PARTS.iter().map(|(_, suffix)| with_suffix(&stem, suffix)).collect()
}

/// Refuses a DeePMD product that would land on one of the input systems: a `.train` input
/// keeps its name, so `-i d/x.train -o d` writes `d/x.train`, and `--overwrite` used to let
/// it replace the input. Refused whatever `--overwrite` says (review 2026-11-10 H2).
fn refuse_writing_over_inputs(targets: &[PathBuf], inputs: &[PathBuf]) -> Result<()> {
    let inputs: Vec<PathBuf> = inputs.iter().filter_map(|p| p.canonicalize().ok()).collect();
    if let Some(t) = targets.iter().find(|t| t.canonicalize().is_ok_and(|c| inputs.contains(&c))) {
        bail!("{} is an input; a product never replaces its input, give another -o", t.display());
    }
    Ok(())
}

/// True when a `ferro dataset` subcommand (collect, filter or merge) was typed with no
/// input, so its help page is shown instead of running.
pub fn wants_help(cmd: &DatasetCmd) -> bool {
    match cmd {
        DatasetCmd::Collect(c) => c.input.is_empty(),
        DatasetCmd::Filter(c) => c.input.is_empty(),
        DatasetCmd::Merge(c) => c.input.is_empty(),
    }
}

pub fn print_help(cmd: &DatasetCmd) {
    match cmd {
        DatasetCmd::Collect(_) => crate::help::print_dataset_collect(),
        DatasetCmd::Filter(_) => crate::help::print_dataset_filter(),
        DatasetCmd::Merge(_) => crate::help::print_dataset_merge(),
    }
}

/// Returns the number of inputs that failed, for the process exit code.
pub fn run(cmd: &DatasetCmd) -> Result<usize> {
    match cmd {
        DatasetCmd::Collect(c) => run_collect(c),
        DatasetCmd::Filter(c) => run_filter(c),
        DatasetCmd::Merge(c) => run_merge(c),
    }
}

/// The systems under every root, each once, with the root it was found under.
///
/// Overlapping roots (`data` and `data/sysA`) find the same system twice; merging it
/// twice puts its frames into both train and test (review R7-1).
fn find_systems(roots: &[PathBuf]) -> Result<Vec<(&Path, PathBuf)>> {
    let mut out = Vec::new();
    let mut seen = std::collections::HashSet::new();
    let mut duplicates = 0usize;
    for root in roots {
        for sys in find_systems_under(root)? {
            if seen.insert(std::fs::canonicalize(&sys).unwrap_or_else(|_| sys.clone())) {
                out.push((root.as_path(), sys));
            } else {
                duplicates += 1;
            }
        }
    }
    if duplicates > 0 {
        crate::report::note(crate::report::PROGRAM, format!("{duplicates} duplicate system(s) skipped"));
    }
    Ok(out)
}

/// Directories holding a `type.raw`, searched depth-first and not descended into.
fn find_systems_under(root: &Path) -> Result<Vec<PathBuf>> {
    if !root.is_dir() {
        bail!("{} is not a directory", root.display());
    }
    if root.join("type.raw").exists() {
        return Ok(vec![root.to_path_buf()]);
    }
    let mut out = Vec::new();
    let mut stack = vec![root.to_path_buf()];
    while let Some(dir) = stack.pop() {
        for entry in std::fs::read_dir(&dir)
            .with_context(|| format!("cannot list {}", dir.display()))?
            .filter_map(|e| e.ok())
        {
            let p = entry.path();
            if !p.is_dir() {
                continue;
            }
            if p.join("type.raw").exists() {
                out.push(p); // 认作 system 就不再往下走
            } else {
                stack.push(p);
            }
        }
    }
    out.sort();
    Ok(out)
}

/// Refuses to split inputs that are already a held-out part.
///
/// `.train` is fine and common — everything unsplit now carries it, and re-splitting a
/// training set is a normal thing to want; `without_suffix` keeps the names from
/// growing into `X.train.test`. `.valid` / `.test` are refused: carving a training set
/// out of a held-out set silently destroys what it was held out for.
fn refuse_held_out_inputs(systems: &[PathBuf]) -> Result<()> {
    let held = systems.iter().find_map(|p| {
        let name = p.file_name()?.to_str()?;
        split_suffix_of(name).filter(|s| *s != TRAIN_SUFFIX).map(|s| (p.clone(), s))
    });
    if let Some((path, suffix)) = held {
        bail!(
            "{} is the `{suffix}` part of a split; splitting it again would carve a \
             training set out of held-out data. Split the `.train` part, or the \
             unsplit sources",
            path.display()
        );
    }
    Ok(())
}

// Frames whose energy, cell, stress, coordinates and forces name the frame and atom
// they belong to; shared by the merge and filter tests.
#[cfg(test)]
mod test_ids {
    use super::*;

    // 逐帧、逐原子可反查身份的 system：帧号 g 编进能量、盒子、应力与坐标，原子号 id
    // 编进力的 x 分量。原子按 `order` 给出的 id 顺序写，用来检验重排
    pub(super) const ID_ELEM: [&str; 3] = ["O", "Si", "O"];

    pub(super) fn id_base(id: usize) -> nalgebra::Vector3<f64> {
        nalgebra::Vector3::repeat(1.0 + 2.0 * id as f64)
    }

    pub(super) fn id_cell(g: usize) -> nalgebra::Matrix3<f64> {
        // 三斜且非对称，转置或错帧都会变样
        nalgebra::Matrix3::from_row_slice(&[
            10.0 + 0.01 * g as f64, 0.1, 0.2, 0.3, 11.0, 0.4, 0.5, 0.6, 12.0,
        ])
    }

    pub(super) fn id_stress(g: usize) -> nalgebra::Matrix3<f64> {
        let d = 1e-3 * g as f64;
        nalgebra::Matrix3::from_row_slice(&[d, 1e-3, 2e-3, 3e-3, d, 4e-3, 5e-3, 6e-3, 7e-3])
    }

    pub(super) fn id_system(keys: &[usize], order: &[usize]) -> Trajectory {
        use ferro_core::{Atom, Cell, Frame};
        let frames = keys
            .iter()
            .map(|&g| {
                let mut f = Frame::with_cell(Cell::from_matrix(id_cell(g)), [true; 3]);
                let shift = nalgebra::Vector3::new(0.001 * g as f64, 0.0, 0.0);
                f.set_atoms(order.iter().map(|&id| Atom::new(ID_ELEM[id], id_base(id) + shift)));
                f.set_forces(Some(
                    order.iter().map(|&id| nalgebra::Vector3::new(id as f64, 0.01 * g as f64, 0.5)).collect(),
                )).unwrap();
                f.energy = Some(-(g as f64) - 1.0);
                f.stress = Some(id_stress(g));
                f
            })
            .collect();
        Trajectory { frames, metadata: Default::default() }
    }

    /// 读回 `root` 下全部 system，逐帧逐原子核对身份，返回帧号 g 的出现顺序
    pub(super) fn check_ids(root: &Path) -> Vec<usize> {
        let mut seen = Vec::new();
        for sys in find_systems_under(root).unwrap() {
            let (traj, _) = read_deepmd_npy(&sys).unwrap();
            for f in &traj.frames {
                let g = (-f.energy.unwrap() - 1.0).round() as usize;
                assert_eq!(f.cell.as_ref().unwrap().matrix, id_cell(g), "帧 {g} 的盒子错配");
                let ds = (f.stress.unwrap() - id_stress(g)).abs().max();
                assert!(ds < 1e-12, "帧 {g} 的应力错配（差 {ds}）");
                let forces = f.forces().unwrap();
                let mut ids: Vec<usize> = Vec::new();
                for (atom, fv) in f.atoms().zip(forces) {
                    let id = fv.x.round() as usize;
                    ids.push(id);
                    assert_eq!(atom.element, ID_ELEM[id], "帧 {g} 原子 {id} 的元素错配");
                    let want = id_base(id) + nalgebra::Vector3::new(0.001 * g as f64, 0.0, 0.0);
                    assert!((atom.position - want).norm() < 1e-9, "帧 {g} 原子 {id} 的坐标错配");
                    assert!((fv.y - 0.01 * g as f64).abs() < 1e-12 && fv.z == 0.5, "帧 {g} 原子 {id} 的力错配");
                }
                ids.sort();
                assert_eq!(ids, vec![0, 1, 2], "帧 {g} 的原子不是原来那三个");
                seen.push(g);
            }
        }
        seen
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 已经划分过的输入:.train 可以再划(剥掉后缀重新命名),.valid / .test 拒绝。
    #[test]
    fn splitting_accepts_train_and_refuses_held_out_parts() {
        refuse_held_out_inputs(&[PathBuf::from("a/x.train"), PathBuf::from("b/y")]).unwrap();
        let err = refuse_held_out_inputs(&[PathBuf::from("a/x.valid")]).unwrap_err().to_string();
        assert!(err.contains("held-out"), "{err}");
        assert_eq!(without_suffix(Path::new("o/sysA.train"), TRAIN_SUFFIX), PathBuf::from("o/sysA"));
        assert_eq!(without_suffix(Path::new("o/sysA"), TRAIN_SUFFIX), PathBuf::from("o/sysA"));
    }

    /// `--type extxyz` writes `.extxyz`, so ferro reads its own product back whole: a `.xyz` is
    /// plain XYZ by its name (user decision 2026-12-09). `--type nep` keeps `.xyz`, GPUMD's
    /// `train.xyz` (review of 96feab1).
    #[test]
    fn extxyz_products_read_back_whole_nep_keeps_xyz() {
        let root = std::env::temp_dir().join(format!("ferro_dataset_ext_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let mut f = ferro_core::Frame::with_cell(ferro_core::Cell::from_lengths_angles(5.0, 5.0, 5.0, 90.0, 90.0, 90.0).unwrap(), [true; 3]);
        f.add_atom(ferro_core::Atom::new("Si", nalgebra::Vector3::zeros()));
        f.set_forces(Some(vec![nalgebra::Vector3::new(0.1, 0.2, 0.3)])).unwrap();
        f.energy = Some(-1.0);
        let traj = Trajectory { frames: vec![f], metadata: Default::default() };
        let made = write_as(&traj, &root.join("sys.train"), OutSpec { ty: OutType::Extxyz, set_size: 0, overwrite: true }).unwrap();
        assert_eq!(made, root.join("sys.train.extxyz"));
        let (back, _) = ferro_io::read(&made, &Default::default()).unwrap();
        let f = &back.frames[0];
        assert!(f.cell.is_some() && f.forces().is_some() && f.energy.is_some(), "own extxyz must read back whole");
        let made = write_as(&traj, &root.join("sys.train"), OutSpec { ty: OutType::Nep, set_size: 0, overwrite: true }).unwrap();
        assert_eq!(made, root.join("sys.train.xyz"));
        let _ = std::fs::remove_dir_all(&root);
    }

    /// Review of 754fd5f: a split is seeded by the system's path under -o, without `.db` /
    /// `.train`. Two nested systems of one leaf name draw differently; the suffix the input
    /// came with does not change the draw.
    #[test]
    fn the_split_is_seeded_by_the_system_path_under_o() {
        let traj = super::test_ids::id_system(&(0..40).collect::<Vec<_>>(), &[0, 1, 2]);
        let split = Split::parse("8:1:1", DEFAULT_SEED).unwrap();
        let root = std::env::temp_dir().join(format!("ferro_split_seed_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let test_energies = |rel: &str, stem: &str| -> Vec<f64> {
            write_split(traj.clone(), &root.join(rel), Path::new(rel), &split, OutSpec { ty: OutType::Deepmd, set_size: 5000, overwrite: true }).unwrap();
            read_deepmd_npy(&root.join(format!("{stem}.test"))).unwrap().0
                .frames.iter().map(|f| f.energy.unwrap()).collect()
        };
        let a = test_energies("a/md.db", "a/md");
        assert_eq!(a.len(), 4);
        assert_ne!(a, test_energies("b/md.db", "b/md"), "a/md and b/md drew the same test frames");
        assert_eq!(a, test_energies("a/md.train", "a/md"), "the input's suffix changed the draw");
        let _ = std::fs::remove_dir_all(&root);
    }

    /// No split of two draws is left behind (review 2026-11-22 D5-2 and the review of b3d9156):
    /// an old held-out part refuses the split, even one this draw leaves empty; --overwrite
    /// removes an old part this draw leaves empty; an unsplit train beside an old valid is
    /// refused whatever --overwrite says; a part that fails takes the parts written before it.
    #[test]
    fn no_split_of_two_draws_is_left_behind() {
        let traj = super::test_ids::id_system(&(0..40).collect::<Vec<_>>(), &[0, 1, 2]);
        let root = std::env::temp_dir().join(format!("ferro_split_stale_{}", std::process::id()));
        let md = root.join("md");
        let old_valid = || {
            std::fs::create_dir_all(root.join("md.valid")).unwrap();
            std::fs::write(root.join("md.valid/type.raw"), "0\n").unwrap();
        };
        let write = |split: &Split, overwrite: bool| {
            write_split(traj.clone(), &md, Path::new("md"), split, OutSpec { ty: OutType::Deepmd, set_size: 5000, overwrite })
        };
        let ratio = |spec: &str| Split::parse(spec, DEFAULT_SEED).unwrap();
        let _ = std::fs::remove_dir_all(&root);
        old_valid();
        for spec in ["8:1:1", "9:1"] {
            let err = write(&ratio(spec), false).unwrap_err().to_string();
            assert!(err.contains("md.valid"), "{spec}: {err}");
            assert!(!root.join("md.train").exists(), "{spec}: the new train was written next to the old valid");
        }
        write(&ratio("9:1"), true).unwrap();
        assert!(root.join("md.train").is_dir() && root.join("md.test").is_dir());
        assert!(!root.join("md.valid").exists(), "the old valid stayed beside a 9:1 split");

        let _ = std::fs::remove_dir_all(&root);
        old_valid();
        for overwrite in [false, true] {
            let err = write(&Split::off(DEFAULT_SEED), overwrite).unwrap_err().to_string();
            assert!(err.contains("earlier split"), "{err}");
            assert!(!root.join("md.train").exists());
        }

        // valid cannot be written (a file stands where its directory goes): train goes too
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        std::fs::write(root.join("md.valid"), "not a directory").unwrap();
        assert!(write(&ratio("8:1:1"), true).is_err());
        assert!(!root.join("md.train").exists(), "a train was left without its held-out parts");
        let _ = std::fs::remove_dir_all(&root);
    }

    /// 不叠加:名字已经以划分后缀结尾时不再追加。
    #[test]
    fn a_name_that_already_carries_a_suffix_keeps_it() {
        assert_eq!(split_suffix_of("sysA.train"), Some(".train"));
        assert_eq!(split_suffix_of("sysA.test"), Some(".test"));
        assert_eq!(split_suffix_of("sysA"), None);
        assert_eq!(split_suffix_of("init.011"), None);
    }

    #[test]
    fn a_split_suffix_lands_on_the_last_component_only() {
        // sys.train 这种名字里的点不是扩展名,不能被 with_extension 吃掉
        assert_eq!(with_suffix(Path::new("a/b/sysA"), ".train"),
                   PathBuf::from("a/b/sysA.train"));
        assert_eq!(with_suffix(Path::new("a/b/sysA"), ""), PathBuf::from("a/b/sysA"));
    }

    #[test]
    fn the_stress_key_follows_the_output_type() {
        assert_eq!(OutType::Deepmd.stress_key(), None);
        assert_eq!(OutType::Nep.stress_key(), Some(StressKey::Virial));
        assert_eq!(OutType::Extxyz.stress_key(), Some(StressKey::Stress));
    }
}
