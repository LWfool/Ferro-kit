//! `ferro net` — glass network topology.
//!
//! A leaf command, not a subcommand group. The old `net qn` / `net type` split was
//! never two analyses: both classify every atom of every frame the same way, and
//! `type` merely wrote the classification out instead of summarising it. So the
//! export is a **flag**, `--export-traj`, and the statistics always run.
//!
//! Cutoffs are given as `--<Former>-<Ligand>=<Å>` (e.g. `--P-O=2.3`), which clap cannot
//! model as a fixed flag set: the element pair is part of the flag name. `main` strips
//! those out of argv before clap parses and hands them here.
//!
//! A cutoff may also be `auto` (`--P-O=auto`): the first minimum of that pair's g(r)
//! behind its first peak, taken from **each input separately**. The shell edge moves
//! with composition, and one shared hard cutoff either cuts into the shell of one
//! composition or reaches past it in another, which shifts the coordination fractions.

use anyhow::{anyhow, bail, Result};
use clap::{Args, ValueEnum};
use ferro_analysis::{shell_cutoffs, GrResult, ShellCutoff, SHELL_GR_PARAMS};
use ferro_analysis::{AtomType, NetworkAccumulator, NetworkResult, TypeParams};
use ferro_core::Frame;
use std::ffi::OsString;
use std::path::Path;
use ferro_io::{Format, LammpsUnits, WriteOptions, WritePlan};
use std::collections::{BTreeMap, BTreeSet};

use crate::args::common::{CommonArgs, Frames};
use crate::batch::{self, Summary};
use crate::cmd::traj::gr_of;

#[derive(Args, Debug)]
pub struct NetCmd {
    #[command(flatten)]
    pub common: CommonArgs,

    /// Modifier elements, comma separated (e.g. Zn,Na). They count towards
    /// coordination numbers but take no part in bridging counts or ligand types
    #[arg(long)]
    pub modifier: Option<String>,

    /// Formers reported as a Qn speciation, comma separated. REPLACES the default
    /// list (B,P,Si); every other former is described by its coordination number
    #[arg(long)]
    pub qn: Option<String>,

    /// Also write the classified trajectory, one file per input:
    /// network_types_<input stem>[_<suffix>].<ext>. Defaults to lammpstrj
    #[arg(long, value_enum, num_args = 0..=1, default_missing_value = "lammpstrj")]
    pub export_traj: Option<ExportFormat>,
}

/// Where a classified trajectory can go, and how the label survives the trip.
#[derive(Copy, Clone, Debug, PartialEq, Eq, ValueEnum)]
pub enum ExportFormat {
    /// One name column only, so the label replaces the element; the dump reader
    /// splits `<element>_<suffix>` back apart, so nothing downstream sees a new column
    Lammpstrj,
    /// Self-describing columns, so the label gets its own `label:S:1` and
    /// `species` stays a pure element symbol — lossless in both directions
    Extxyz,
}

/// Written through `Format` like every other product: the LAMMPS dump writer folds the label
/// into the element column itself (`dump_name`). The extension is kept apart: the products
/// have always been `.lammpstrj`, while `Format::LammpsDump` names its products `.dump`, and
/// taking it from `Format` would rename them (review 2026-11-06 A3-1).
impl ExportFormat {
    fn ext(self) -> &'static str {
        match self {
            ExportFormat::Lammpstrj => "lammpstrj",
            ExportFormat::Extxyz => "extxyz",
        }
    }

    fn format(self) -> Format {
        match self {
            ExportFormat::Lammpstrj => Format::LammpsDump,
            ExportFormat::Extxyz => Format::Extxyz,
        }
    }
}

/// One input's result and the `auto` shells it was classified with (`None`: pair absent).
type Resolved = (NetworkResult, Vec<Option<ShellCutoff>>);

/// Runs the network analysis. `pair_args` are the `--P-O=2.3`-style cutoffs `main`
/// pulled out of argv.
pub fn run(cmd: &NetCmd, pair_args: &[String]) -> Result<usize> {
    // 参数错误在读第一个文件之前就失败
    if pair_args.is_empty() {
        bail!("no pair cutoffs specified; use --Former-Ligand=cutoff, e.g. --P-O=2.3");
    }
    let (params, auto) = build_params(pair_args, cmd.modifier.as_deref(), cmd.qn.as_deref())?;
    if params.cutoffs.is_empty() {
        bail!("every cutoff names a modifier element; at least one former is required");
    }

    print_label_scheme(&params);
    // Elements of the numeric pairs; an auto pair already says on stdout when it is absent
    let named: std::collections::BTreeSet<&String> = params.cutoffs.keys()
        .chain(params.modifier_cutoffs.keys())
        .filter(|k| !auto.contains(k))
        .flat_map(|(a, b)| [a, b])
        .collect();
    // net 没有类型选择,故无 label 段
    let (results, failures, out) = batch::drive_frames(&cmd.common, None, |inp, mut frames, out| {
        // Frame 0's elements, taken with the first frame of the first read: the g(r) of an
        // `auto` cutoff, else the classification
        let mut present = None;
        let (params, shells) = if auto.is_empty() {
            (params.clone(), Vec::new())
        } else {
            let gr = gr_of(&mut frames, &SHELL_GR_PARAMS, |first| {
                present = Some(say_absent(first, &named, &inp.path));
                Ok(())
            })?;
            resolve_auto(&params, &auto, &gr, present.as_deref().expect("gr_of saw frame 0"), &inp.path)?
        };
        // One classification feeds both the statistics and the labelled trajectory (review
        // 2026-12-10 F5-1). Each frame's types are kept as numbers and its labelled frame is seen
        // by the writer's first pass; the file is written once the statistics succeed, reading
        // the input again: the labelled frames held until then took 327 MB for 5003 atoms x 400
        // frames (review 2026-12-10 F8-1)
        let mut acc = NetworkAccumulator::new(&params)?;
        let mut export = match cmd.export_traj {
            Some(fmt) => Some((fmt, export_plan(fmt, cmd.common.read.units)?, TypeIds::default())),
            None => None,
        };
        frames.chunks(|chunk| {
            if present.is_none() {
                present = Some(say_absent(&chunk[0], &named, &inp.path));
            }
            Ok(acc.push(chunk, |frame, types| if let Some((_, plan, ids)) = &mut export {
                let frame = labelled(frame, types);
                ids.push(&frame);
                plan.see(&frame);
            })?)
        })?;
        let result = acc.finish()?;
        if let Some((fmt, plan, ids)) = export {
            let path = out.join(&batch::product_name(&["network", "types", &inp.label], out.suffix.as_deref(), fmt.ext()));
            write_relabelled(plan, &path, &ids, &mut frames)?;
        }
        Ok((result, shells))
    })?;

    let tables = batch::stack(&results, |(r, _): &Resolved| {
        Ok(r.to_tables())
    })?;
    note_missing_qn_tables(&params);
    warn_edge_sharing(&results);

    let mut summary = Summary::new(&[]);
    for (input, (r, shells)) in &results {
        summary.ok(input.label.clone(), r.n_frames, r.n_atoms, &[]);
        // auto 截断逐输入各取各的，故值进 [inputs] 而不是共享头部；g_min 是
        // 极小处的 g(r)，读者据此判断那个极小是不是一道干净的空隙
        if !auto.is_empty() {
            let pairs = || auto.iter().zip(shells);
            let show = |f: fn(&ShellCutoff) -> String| pairs()
                .map(|((a, b), s)| format!("{a}-{b}={}", s.as_ref().map_or("-".into(), f)))
                .collect::<Vec<_>>().join(" ");
            summary.note("cutoff", show(|s| format!("{:.3}", s.min_r)));
            summary.note("g_min", show(|s| format!("{:.3}", s.depth)));
        }
        summary.note("mean_qn", fmt_means(&r.mean_qn, &r.qn_dist));
        // mean_n_bo 与 mean_qn 并列：前者是桥氧个数(旧口径的那个数)，后者只数
        // 同元素连接。两者在无三簇氧的纯磷酸盐里相等，混合体系里分叉，摆在
        // 一行让读者一眼看出这条轨迹的异核桥有多少
        summary.note("mean_n_bo", fmt_means(&r.mean_n_bo, &r.cn_dist));
        summary.note("mean_cn", fmt_means(&r.mean_cn, &r.cn_dist));
    }
    summary.failed(&failures);

    batch::write_all(
        "network",
        "Glass Network Topology — Qn speciation, ligand types, coordination numbers",
        &results[0].1.0.meta_lines(&auto),
        &summary.into_table(),
        tables,
        &out,
    )?;

    Ok(failures.len())
}

/// Prints the label scheme once per run, with this run's elements filled in.
///
/// It lives here rather than in the help text because it is **derived from the
/// arguments**: which element gets a Qn and which gets a coordination number depends
/// on `--qn` and on the cutoffs given, so a static block in `--help` would have to
/// describe every case in the abstract. Printed once, above the results, it says what
/// the labels in *this* run's files mean.
fn print_label_scheme(params: &TypeParams) {
    let join = |v: Vec<String>| -> String {
        if v.is_empty() { "-".to_string() } else { v.join(",") }
    };
    let qn: Vec<String> = params.qn_formers();
    let cn_formers: Vec<String> = params.formers().into_iter()
        .filter(|e| !params.is_qn_former(e)).collect();

    outln!("Labels:");
    // The example bridges are this run's: a fixed P-O-P misread on a silicate (review 2026-11-13 C5-16)
    if let Some(q) = qn.first() {
        let ligands_of = |f: &str| -> Vec<String> {
            params.cutoffs.keys().filter(|(a, _)| a == f).map(|(_, l)| l.clone()).collect()
        };
        let homo: Vec<String> = ligands_of(q).iter().map(|l| format!("{q}-{l}-{q}")).collect();
        outln!("  {:<10} <elem>_<Qn>   digit = HOMONUCLEAR connections ({}), the n",
                 join(qn.clone()), homo.join(", "));
        // A heteronuclear example only through a ligand both formers bond to
        let hetero = params.formers().into_iter().filter(|f| f != q).find_map(|f| {
            let theirs = ligands_of(&f);
            ligands_of(q).into_iter().find(|l| theirs.contains(l)).map(|l| format!("{q}-{l}-{f}"))
        });
        match hetero {
            Some(bridge) => outln!("  {:<10}               of Q^n_m; {bridge} etc. are the m_ columns", ""),
            None => outln!("  {:<10}               of Q^n_m", ""),
        }
    } else {
        outln!("  {:<10} <elem>_<Qn>   digit = HOMONUCLEAR connections, the n of Q^n_m", "-");
    }
    if !cn_formers.is_empty() {
        outln!("  {:<10} <elem>_<CN>   digit = COORDINATION number, not Qn",
                 join(cn_formers));
    }
    outln!("  {:<10} _f free  _n non-bridging  _b bridging  _t tricluster",
             join(params.ligands()));
    if !params.modifiers().is_empty() {
        outln!("  {:<10} bare element symbol, no role suffix",
                 join(params.modifiers()));
    }
}

/// Warns when the Qn tables will not be written, and why.
///
/// A run whose formers are all coordination-described produces four tables instead of
/// six. Silence would read as a bug; an empty `network_qn.csv` would read as "measured,
/// and the answer was zero".
fn note_missing_qn_tables(params: &TypeParams) {
    if !params.qn_formers().is_empty() { return; }
    crate::report::note(crate::report::PROGRAM, format!(
        "no former is a Qn element ({} given, default list is B,P,Si), so network_qn.csv and \
         network_qn_partner.csv are not written; use --qn <ELEM> to report one of them as a Qn speciation",
        params.formers().join(",")
    ));
}

/// Warns when formers share two or more ligands (edge-sharing polyhedra).
///
/// The conventional Qn analysis assumes an all-corner-sharing network.  Edge
/// sharing is genuinely rare in phosphates, so the likelier cause is a cutoff
/// that reaches into the second shell — say so rather than leaving the user to
/// wonder why one neighbour produced two bridges.
fn warn_edge_sharing(results: &[(batch::Input, Resolved)]) {
    for (input, (r, _)) in results {
        if r.n_edge_sharing == 0 { continue; }
        // A sum over frames (NetworkResult::n_edge_sharing): a pair that shares an edge in
        // every frame counts once per frame (review 2026-11-22 D5-6)
        crate::report::warn(input.path.display(), format!(
            "former pairs share 2+ ligands (edge-sharing) {} time(s), summed over frames; Qn assumes corner sharing, so one \
             neighbour here yields two bridges. Edge sharing is very rare in phosphates — check the \
             cutoffs first", r.n_edge_sharing));
    }
}

/// `Zn=3.98 P=4.00` — per-input, so it belongs in the `[inputs]` block rather than
/// the shared parameter block.
fn fmt_means<T>(
    means: &std::collections::HashMap<String, f64>,
    present: &std::collections::HashMap<String, T>,
) -> String {
    let mut elems: Vec<&String> = present.keys().collect();
    elems.sort_by(|a, b| ferro_core::data::elements::canonical_cmp(a, b));
    elems.iter()
        .filter_map(|e| means.get(*e).map(|v| format!("{e}={v:.2}")))
        .collect::<Vec<_>>()
        .join(" ")
}

// ─── 标注轨迹导出 ─────────────────────────────────────────────────────────────

/// `frame` with each atom's network type as its label.
fn labelled(frame: &Frame, types: Vec<AtomType>) -> Frame {
    let mut out = frame.clone();
    out.set_labels(types.iter().map(AtomType::label).collect())
        .expect("the classification gives one type per atom");
    out
}

/// Writes the classified trajectory (the frames [`labelled`]) as `network_types_<input stem>[_<suffix>].<ext>`.
///
/// The name carries the input stem because this is a **one product per input**
/// product, like `ferro map`'s cubes — a fixed output path would make the second
/// input overwrite the first.
///
/// The labels live in `Atom::label` throughout; the LAMMPS dump writer folds the
/// `<element>_<suffix>` ones into its element column (`dump_name`), on every write path,
/// and names in a note the labels it has to drop.
///
/// Frame by frame: `plan` has seen every labelled frame, and `frames` hands each to the
/// writer again, in order. A failure on the way removes the part written.
fn export_labelled(
    plan: WritePlan,
    path: &Path,
    frames: impl FnOnce(&mut dyn FnMut(&Frame) -> Result<()>) -> Result<()>,
) -> Result<()> {
    crate::outpath::claim(path);
    let mut writer = plan.open(path)?;
    let written = frames(&mut |frame| writer.write(frame));
    let report = written.and_then(|()| writer.finish());
    let report = match report {
        Ok(report) => report,
        Err(e) => {
            let _ = std::fs::remove_file(path);
            return Err(e);
        }
    };
    // The dump writer names the labels it drops (review of 634b50e: net counted them a second time)
    crate::report::notices(path, &report.warnings);
    outln!("        traj -> {}", path.display());
    Ok(())
}

/// The second pass of the export: the input read again, each frame given the labels `ids`
/// kept for it, written through `plan` ([`export_labelled`]).
fn write_relabelled(plan: WritePlan, path: &Path, ids: &TypeIds, frames: &mut Frames) -> Result<()> {
    let n = ids.frames.len();
    let mut k = 0;
    export_labelled(plan, path, |write| {
        // A run still writing the input appends frames between the two reads: those past the
        // frames classified are left out, as the single read never saw them (`--last-n` skips
        // the count of the first read again)
        frames.chunks(|chunk| chunk.iter().take(n - k).try_for_each(|frame| {
            k += 1;
            write(&ids.relabel(k - 1, frame)?)
        }))?;
        if k < n {
            bail!("the input gave {k} frames when read again to write them, {n} when classified: it changed in between");
        }
        Ok(())
    })
}

/// The writer's first pass for `fmt`. As convert: the --units the input was read with; without
/// one, frames with velocities or forces are refused by the writer. Both formats are multi-frame:
/// one file, no numbers
fn export_plan(fmt: ExportFormat, units: Option<LammpsUnits>) -> Result<WritePlan> {
    WritePlan::new(fmt.format(), &WriteOptions { units, drop_partial: false })
}

/// Every frame's network types as numbers into one table of labels: 2 bytes an atom, where the
/// labelled frames held whole took the frames over again (review 2026-12-10 F8-1).
#[derive(Default)]
struct TypeIds {
    names: Vec<String>,
    number: std::collections::HashMap<String, u16>,
    frames: Vec<Vec<u16>>,
    /// Every frame's step, to tell the input read again is the one classified
    steps: Vec<Option<i64>>,
}

impl TypeIds {
    /// The labels of the next frame, [`labelled`]
    fn push(&mut self, frame: &Frame) {
        let ids = frame.atoms().map(|a| {
            let label = a.label.expect("labelled gives every atom a label");
            *self.number.entry(label.to_string()).or_insert_with(|| {
                self.names.push(label.to_string());
                u16::try_from(self.names.len() - 1).expect("fewer than 65536 network types")
            })
        }).collect();
        self.frames.push(ids);
        self.steps.push(frame.step);
    }

    /// Frame `k` of the input read again, one of the frames pushed, with the labels pushed
    /// for it; an error when it is not the frame classified (its step or atom count differs)
    fn relabel(&self, k: usize, frame: &Frame) -> Result<Frame> {
        let changed = |what: String| anyhow!("frame {k} of the input changed since it was classified: {what}");
        if frame.step != self.steps[k] {
            let step = |s: Option<i64>| s.map_or_else(|| "none".to_string(), |s| s.to_string());
            return Err(changed(format!("step {}, was {}", step(frame.step), step(self.steps[k]))));
        }
        let mut out = frame.clone();
        out.set_labels(self.frames[k].iter().map(|&i| self.names[usize::from(i)].clone()).collect())
            .map_err(|e| changed(e.to_string()))?;
        Ok(out)
    }
}

// ─── Pair 参数解析 ────────────────────────────────────────────────────────────

/// Splits `--Former-Ligand=cutoff` arguments out of argv; the rest goes to clap.
pub fn split_pair_args(all: &[OsString]) -> (Vec<String>, Vec<OsString>) {
    // Only net takes pairs; any other subcommand gets argv untouched, and clap reports a
    // stray pair as an unexpected argument
    if all.get(1).is_none_or(|a| a != "net") {
        return (Vec::new(), all.to_vec());
    }
    let mut pairs = Vec::new();
    let mut clap  = Vec::new();
    let mut args = all.iter().peekable();
    while let Some(arg) = args.next() {
        // An argument that is not UTF-8 is no pair: clap takes it, as a file name or as an
        // error, not a panic (review 2026-12-10 F6-1)
        // `--P-O=2.3`: an element symbol starts upper-case, no clap option does
        let Some(text) = arg.to_str()
            .filter(|a| a.strip_prefix("--").is_some_and(|inner| inner.starts_with(|c: char| c.is_ascii_uppercase())))
        else {
            clap.push(arg.clone());
            continue;
        };
        if text.contains('=') {
            pairs.push(text.to_string());
        } else {
            // `--P-O 2.4` used to be clap's bare "unexpected argument '--P-O'": kept, with the
            // value it was meant to take, for parse_pairs to name the `=` (review 2026-11-13 C5-16)
            // Only a cutoff is taken: `--P-O b.dump` must not suggest `--P-O=b.dump`
            let value = args.next_if(|v| v.to_str().is_some_and(|v| v == "auto" || v.parse::<f64>().is_ok()));
            pairs.push(value.map_or(text.to_string(), |v| format!("{text} {}", v.display())));
        }
    }
    (pairs, clap)
}

fn split_elems(s: Option<&str>) -> Vec<String> {
    s.map(|s| s.split(',').map(|e| e.trim().to_string()).filter(|e| !e.is_empty()).collect())
        .unwrap_or_default()
}

/// Builds the run's parameters and lists the `auto` pairs.
///
/// An `auto` pair holds `NaN` in the returned table until [`resolve_auto`] fills it
/// from each input; the table is needed before any input is read, to validate the
/// element roles and print the label scheme, and those only look at the keys. A placeholder
/// that slipped past `resolve_auto` would be refused by the classifier, not computed with.
fn build_params(
    pair_args: &[String],
    modifier: Option<&str>,
    qn: Option<&str>,
) -> Result<(TypeParams, Vec<(String, String)>)> {
    let modifier_elems: std::collections::HashSet<String> =
        split_elems(modifier).into_iter().collect();

    let mut cutoffs = BTreeMap::new();
    let mut modifier_cutoffs = BTreeMap::new();
    let mut auto = Vec::new();
    for ((elem, ligand), cutoff) in parse_pairs(pair_args)? {
        let cutoff = cutoff.unwrap_or_else(|| {
            auto.push((elem.clone(), ligand.clone()));
            f64::NAN
        });
        if modifier_elems.contains(&elem) {
            modifier_cutoffs.insert((elem, ligand), cutoff);
        } else {
            cutoffs.insert((elem, ligand), cutoff);
        }
    }

    // 点名了修饰子却没给它截断:静默当成形成子会让氧的分类整体错位
    for m in &modifier_elems {
        if !modifier_cutoffs.keys().any(|(e, _)| e == m) {
            bail!("--modifier names {m} but no --{m}-<Ligand>=<cutoff> was given");
        }
    }

    let mut params = TypeParams::new(cutoffs, modifier_cutoffs);
    // --qn 替换默认列表而不是叠加:「本体系里 B 不当形成子」是真实需求,
    // 追加式标志没法把默认项摘出去
    if let Some(list) = qn {
        let elems = split_elems(Some(list));
        if elems.is_empty() { bail!("--qn was given an empty element list"); }
        // 两条静默失败的路都堵死,理由同 --modifier:错的分类不会报错,只会给出
        // 一份看着正常的错数据
        for e in &elems {
            if modifier_elems.contains(e) {
                bail!("--qn names {e}, but --modifier already claims it; \
                       a modifier has no bridging count, so it can have no Qn");
            }
            if !params.cutoffs.keys().any(|(f, _)| f == e) {
                bail!("--qn names {e} but no --{e}-<Ligand>=<cutoff> was given, \
                       so {e} is not a former in this run");
            }
        }
        params = params.with_qn_elements(elems);
    }
    // The ranges and roles are TypeParams::validate's alone (review C-2); checked here, with
    // the auto placeholders set to a valid 1.0 so their pairs still count for the roles, a bad
    // cutoff fails before any input is read
    let mut given = params.clone();
    for k in &auto {
        given.cutoffs.entry(k.clone()).and_modify(|c| *c = 1.0);
        given.modifier_cutoffs.entry(k.clone()).and_modify(|c| *c = 1.0);
    }
    given.validate()?;
    Ok((params, auto))
}

/// Warns of each element named in a cutoff but absent from `first`, an input's frame 0, and
/// returns its elements. Analysed as usual (an Al-free sample in a composition scan is common),
/// but said: a cutoff naming an absent element (or a misspelt one) counts nothing in this input
fn say_absent(first: &Frame, named: &BTreeSet<&String>, source: &Path) -> Vec<String> {
    let present = first.unique_elements();
    for e in named.iter().filter(|e| !present.contains(e)) {
        crate::report::warn(source.display(), format!(
            "{e} is named in a cutoff but absent from this input; its pairs count nothing"));
    }
    present
}

/// Fills the `auto` cutoffs from this input's own g(r) and prints what it chose.
///
/// Each input gets its own value: the first-shell edge moves with composition, so one
/// shared number would cut into the shell of some inputs and reach past it in others.
fn resolve_auto(
    template: &TypeParams,
    auto: &[(String, String)],
    gr: &GrResult,
    present: &[String],
    source: &Path,
) -> Result<(TypeParams, Vec<Option<ShellCutoff>>)> {
    let pairs: Vec<(&str, &str)> = auto.iter().map(|(a, b)| (a.as_str(), b.as_str())).collect();
    let found = shell_cutoffs(gr, &pairs);

    let mut params = template.clone();
    let mut shells = Vec::with_capacity(auto.len());
    for ((a, b), shell) in auto.iter().zip(found) {
        let key = (a.clone(), b.clone());
        let slot = params.cutoffs.get_mut(&key)
            .or_else(|| params.modifier_cutoffs.get_mut(&key))
            .expect("an auto pair comes from build_params, so it is in one of the two tables");
        // The pair is absent from this input (common in a composition scan, e.g. a sample
        // without Al): analysed as with a numeric cutoff. With no such atoms the value changes
        // nothing; it is the smallest positive number rather than NaN so that it passes
        // validate (cutoffs > 0) and stays clear of calc_network's minimum-image bound
        if !present.contains(a) || !present.contains(b) {
            outln!("        {a}-{b} cutoff -     (no {a}-{b} pair in this input)");
            *slot = f64::MIN_POSITIVE;
            shells.push(None);
            continue;
        }
        let s = shell.ok_or_else(|| anyhow!(
            "--{a}-{b}=auto: g(r) of {a}-{b} has no peak above 1 in this input \
             (or none with a minimum behind it); give the cutoff as a number"))?;
        outln!(
            "        {a}-{b} cutoff {:.3} Å  (first shell peak {:.2} Å, g(min) = {:.3})",
            s.min_r, s.peak_r, s.depth
        );
        // Same threshold as the matching warning in dataset filter --al6 (cmd/dataset/filter.rs filter_one)
        if s.depth > 0.5 {
            crate::report::warn(source.display(), format!(
                "{a}-{b}: the g(r) minimum at {:.2} Å is shallow (g = {:.2}); \
                 there is no clean gap behind the first shell, so the coordination \
                 numbers depend on where inside the trough the cutoff falls",
                s.min_r, s.depth
            ));
        }
        *slot = s.min_r;
        shells.push(Some(s));
    }
    Ok((params, shells))
}

/// `None` is `auto`: the cutoff is derived from each input's g(r).
fn parse_pairs(pair_args: &[String]) -> Result<BTreeMap<(String, String), Option<f64>>> {
    let mut map = BTreeMap::new();
    for arg in pair_args {
        let inner = arg.trim_start_matches('-');
        // split_pair_args passes a pair missing its `=` as `--P-O` or `--P-O 2.4`; its shape
        // is checked first, so `--PO 2.4` is told about the '-' before the '='
        let (pair, cutoff_str) = match inner.split_once('=') {
            Some((pair, c)) => (pair, Some(c)),
            None => (inner.split_once(' ').map_or(inner, |(pair, _)| pair), None),
        };
        let (former, ligand) = pair.split_once('-')
            .ok_or_else(|| anyhow!("invalid pair argument (missing '-'): {arg}"))?;
        // `--P-O-Al=2.4` used to be the pair P / "O-Al", which no atom matches, so every P
        // came out Q0 with exit code 0 (review 2026-11-13 C5-2). The names are not checked
        // against the element table: extxyz keeps a species such as `Ow` as its element, and a
        // misspelt name is warned about by each input it is absent from
        if former.is_empty() || ligand.is_empty() || ligand.contains('-') {
            bail!("invalid pair argument {arg}: a pair is two names joined by one '-', \
                   --Former-Ligand=cutoff, e.g. --P-O=2.3");
        }
        let Some(cutoff_str) = cutoff_str else {
            let value = inner.split_once(' ').map_or("<cutoff|auto>", |(_, v)| v);
            bail!("--{pair} takes its cutoff after '=': --{pair}={value}");
        };
        let cutoff = if cutoff_str == "auto" {
            None
        } else {
            // The range is checked in build_params, by TypeParams::validate
            let c: f64 = cutoff_str.parse()
                .map_err(|_| anyhow!("invalid cutoff value in '{arg}' (a number or auto)"))?;
            Some(c)
        };
        // A second value for the same pair used to replace the first in silence; clap
        // refuses a repeated ordinary flag, and so does this (review 2026-10-30 A5-L4)
        if map.insert((former.to_string(), ligand.to_string()), cutoff).is_some() {
            bail!("--{former}-{ligand} is given twice");
        }
    }
    Ok(map)
}



#[cfg(test)]
mod tests {
    use super::*;
    use ferro_analysis::{calc_gr, calc_network, calc_network_typed};
    use ferro_core::Trajectory;

    fn args(v: &[&str]) -> Vec<String> {
        v.iter().map(|s| s.to_string()).collect()
    }

    fn argv(v: &[&str]) -> Vec<OsString> {
        v.iter().map(OsString::from).collect()
    }

    #[test]
    fn a_pair_given_twice_is_an_error() {
        let err = parse_pairs(&args(&["--P-O=2.3", "--P-O=2.5"])).unwrap_err().to_string();
        assert!(err.contains("--P-O is given twice"), "{err}");
        assert_eq!(parse_pairs(&args(&["--P-O=2.3", "--Al-O=auto"])).unwrap().len(), 2);
    }

    #[test]
    fn test_split_pair_args_keeps_the_rest_for_clap() {
        let (pairs, rest) = split_pair_args(&argv(&[
            "ferro", "net", "-i", "a.dump", "--P-O=2.4", "--modifier", "Zn", "--Zn-O=2.6", "--qn=P", "--Si-O",
        ]));
        // A pair missing its `=` is a pair too, for parse_pairs to name the `=`
        assert_eq!(pairs, args(&["--P-O=2.4", "--Zn-O=2.6", "--Si-O"]));
        assert_eq!(rest, argv(&["ferro", "net", "-i", "a.dump", "--modifier", "Zn", "--qn=P"]));
    }

    /// `--P-O 2.4` was clap's bare "unexpected argument '--P-O'"; it now names the `=`, with
    /// the value it was meant to take (review 2026-11-13 C5-16)
    #[test]
    fn a_pair_without_its_equals_sign_names_it() {
        for (given, want) in [
            (&["--P-O", "2.4"][..], "--P-O=2.4"),
            (&["--P-O", "-1"][..], "--P-O=-1"),
            (&["--P-O", "auto"][..], "--P-O=auto"),
            (&["--P-O", "--qn", "P"][..], "--P-O=<cutoff|auto>"),
            // Only a cutoff is taken as the value: a file name stays with clap
            (&["--P-O", "b.dump"][..], "--P-O=<cutoff|auto>"),
        ] {
            let mut all = argv(&["ferro", "net", "-i", "a.dump"]);
            all.extend(argv(given));
            let (pairs, rest) = split_pair_args(&all);
            assert!(!rest.iter().any(|a| a == "--P-O" || a == "2.4"), "{given:?}: {rest:?}");
            assert_eq!(rest.iter().any(|a| a == "b.dump"), given.contains(&"b.dump"), "{given:?}: {rest:?}");
            let err = parse_pairs(&pairs).unwrap_err().to_string();
            assert!(err.contains(&format!("after '=': {want}")), "{given:?}: {err}");
        }
        // The pair's shape is checked before its `=`
        let (pairs, _) = split_pair_args(&argv(&["ferro", "net", "--PO", "2.4"]));
        let err = parse_pairs(&pairs).unwrap_err().to_string();
        assert!(err.contains("missing '-'"), "{err}");
    }

    #[test]
    fn test_pair_args_are_only_stripped_for_net() {
        // 审查 D-M16：对所有子命令都剥离时，`traj gr --P-O=2.3` 被静默吞掉
        let all = argv(&["ferro", "traj", "gr", "-i", "a.dump", "--P-O=2.3"]);
        let (pairs, rest) = split_pair_args(&all);
        assert!(pairs.is_empty(), "非 net 子命令不应剥离元素对参数");
        assert_eq!(rest, all, "原样交给 clap，由它报 unexpected argument");
    }

    #[test]
    fn test_non_finite_cutoffs_are_rejected() {
        // Review D-M3: `--P-O=nan` once passed (nan <= 0 is false), giving P cn = 1314 and all Q0.
        // The check is now TypeParams::validate's, run by build_params before any input is read
        for arg in ["--P-O=nan", "--P-O=inf", "--P-O=-inf", "--P-O=-1"] {
            let err = build_params(&args(&[arg]), None, None).expect_err(arg).to_string();
            assert!(err.contains("P-O cutoff must be a finite number > 0"), "{arg}: {err}");
        }
        let err = build_params(&args(&["--P-O=2.3", "--Zn-O=-2"]), Some("Zn"), None).unwrap_err().to_string();
        assert!(err.contains("Zn-O cutoff"), "modifier cutoff: {err}");
        // 0 is an error: a pair named is a pair that bonds (user decision 2026-11-20, reversing
        // 2026-10-22's "never bonds", which only gave an all-Q0 run); auto placeholders pass
        let err = build_params(&args(&["--P-O=0"]), None, None).unwrap_err().to_string();
        assert!(err.contains("P-O cutoff must be a finite number > 0"), "{err}");
        assert!(build_params(&args(&["--P-O=2.3", "--Al-O=auto"]), None, None).is_ok());
    }

    #[test]
    fn test_modifier_cutoffs_are_routed_out_of_the_former_table() {
        let p = build_params(&args(&["--P-O=2.4", "--Zn-O=2.6"]), Some("Zn"), None).unwrap().0;
        assert_eq!(p.formers(), vec!["P".to_string()]);
        assert_eq!(p.modifiers(), vec!["Zn".to_string()]);
    }

    #[test]
    fn test_modifier_without_its_cutoff_is_rejected() {
        // 静默通过的话 Zn 会被当成形成子,氧的分类整体错位
        let err = build_params(&args(&["--P-O=2.4"]), Some("Zn"), None).unwrap_err();
        assert!(err.to_string().contains("--modifier names Zn"), "{err}");
    }

    #[test]
    fn test_qn_replaces_the_default_list_rather_than_adding_to_it() {
        let p = build_params(&args(&["--P-O=2.4", "--Al-O=2.4"]), None, Some("Al")).unwrap().0;
        assert_eq!(p.qn_formers(), vec!["Al".to_string()], "P 必须被替换掉,不是叠加");
        // 不给 --qn 时走默认表:P 有 Qn,Al 没有
        let d = build_params(&args(&["--P-O=2.4", "--Al-O=2.4"]), None, None).unwrap().0;
        assert_eq!(d.qn_formers(), vec!["P".to_string()]);
    }

    #[test]
    fn test_qn_rejects_a_non_former_and_a_modifier() {
        // 点名了不是形成子的元素:静默忽略会让人以为报了 Qn 而其实没有
        let err = build_params(&args(&["--P-O=2.4"]), None, Some("Ti")).unwrap_err();
        assert!(err.to_string().contains("not a former"), "{err}");
        // 点名了修饰子:修饰子没有桥接数,给它 Qn 是自相矛盾
        let err = build_params(&args(&["--P-O=2.4", "--Zn-O=2.6"]), Some("Zn"), Some("Zn"))
            .unwrap_err();
        assert!(err.to_string().contains("--modifier already claims it"), "{err}");
    }

    /// Review 2026-11-13 C5-2: these used to run, `--P-O-Al=2.4` with every P as Q0
    #[test]
    fn pair_names_must_be_two_names_in_distinct_roles() {
        for bad in ["--P-O-Al=2.4", "--P-=2.4", "--P--O=2.4"] {
            let err = parse_pairs(&args(&[bad])).unwrap_err().to_string();
            assert!(err.contains("two names joined by one '-'"), "{bad}: {err}");
        }
        // Not checked against the element table: extxyz keeps a species such as Ow
        assert_eq!(parse_pairs(&args(&["--Si-Ow=2.0"])).unwrap().len(), 1);

        let roles = |v: &[&str], modifier: Option<&str>| build_params(&args(v), modifier, None)
            .map(|_| ()).unwrap_err().to_string();
        for (bad, modifier) in [
            (&["--O-O=2.4"][..], None),
            (&["--P-O=2.3", "--O-P=auto"], None),
            (&["--P-O=2.3", "--Na-O=3", "--O-Na=3"], Some("Na")),
        ] {
            let err = roles(bad, modifier);
            assert!(err.contains("both on the left of a pair (former or modifier) and on the right"),
                    "{bad:?}: {err}");
        }
        assert!(build_params(&args(&["--P-O=2.3", "--Na-O=3.0"]), Some("Na"), None).is_ok());
    }

    #[test]
    fn test_bad_cutoffs_are_rejected() {
        assert!(parse_pairs(&args(&["--P-O=abc"])).is_err());
        assert!(parse_pairs(&args(&["--PO=2.4"])).is_err());
        assert!(parse_pairs(&args(&["--P-O=AUTO"])).is_err(), "只认小写 auto");
        assert_eq!(parse_pairs(&args(&["--P-O=auto"])).unwrap()
                   [&("P".to_string(), "O".to_string())], None);
    }

    #[test]
    fn test_auto_pairs_are_listed_and_hold_nan_until_resolved() {
        let (p, auto) = build_params(&args(&["--P-O=auto", "--Al-O=2.4", "--Zn-O=auto"]),
                                     Some("Zn"), None).unwrap();
        assert_eq!(auto, vec![("P".to_string(), "O".to_string()),
                              ("Zn".to_string(), "O".to_string())]);
        assert!(p.cutoffs[&("P".to_string(), "O".to_string())].is_nan());
        assert!(p.modifier_cutoffs[&("Zn".to_string(), "O".to_string())].is_nan());
        assert_eq!(p.cutoffs[&("Al".to_string(), "O".to_string())], 2.4);
    }

    /// 周期盒里一圈 P 各带 4 个 O（P-O 1.5 Å），其余空着：P-O 第一壳层外是干净空隙
    fn phosphate_box() -> Trajectory {
        use ferro_core::{Atom, Cell, Frame};
        use nalgebra::{Matrix3, Vector3};
        let cell = Cell::from_matrix(Matrix3::identity() * 20.0);
        let mut f = Frame::with_cell(cell, [true; 3]);
        let d = 1.5 / 3f64.sqrt();
        for c in [[3.0, 3.0, 3.0], [3.0, 13.0, 8.0], [13.0, 6.0, 15.0], [10.0, 15.0, 4.0]] {
            let c = Vector3::new(c[0], c[1], c[2]);
            f.add_atom(Atom::new("P", c));
            for s in [[1.0, 1.0, 1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0]] {
                f.add_atom(Atom::new("O", c + Vector3::new(s[0], s[1], s[2]) * d));
            }
        }
        Trajectory { frames: vec![f], metadata: Default::default() }
    }

    // 审查 D-S4：--export-traj lammpstrj 原先恒以 real 写速度，无视 --units
    #[test]
    fn test_export_lammpstrj_follows_units() {
        let mut traj = phosphate_box();
        let n = traj.frames[0].n_atoms();
        let v = nalgebra::Vector3::new(0.001, 0.0, 0.0); // 内部 Å/fs = metal 的 1 Å/ps
        traj.frames[0].set_velocities(Some(vec![v; n])).unwrap();
        let (p, _) = build_params(&args(&["--P-O=2.0"]), None, None).unwrap();
        let dir = std::env::temp_dir().join(format!("ferro_net_export_units_{}", std::process::id()));
        let out = batch::Output { dir: Some(dir.clone()), label: None, suffix: None, mkdir: true };
        out.prepare().unwrap();
        let mut frames = Vec::new();
        calc_network_typed(&traj, &p, |frame, types| frames.push(labelled(frame, types))).unwrap();
        let path = dir.join("network_types_box.lammpstrj");
        // The two passes run_net makes: the plan sees every labelled frame, then they are written
        let export = |units| {
            let mut plan = export_plan(ExportFormat::Lammpstrj, units)?;
            frames.iter().for_each(|f| plan.see(f));
            export_labelled(plan, &path, |write| frames.iter().try_for_each(write))
        };
        export(Some(LammpsUnits::Metal)).unwrap();
        let opts = ferro_io::ReadOptions { units: Some(LammpsUnits::Metal), ..Default::default() };
        let back = ferro_io::read_as(&path, ferro_io::Format::LammpsDump, &opts).unwrap().0;
        let got = back.frames[0].velocities().unwrap()[0];
        assert!((got - v).norm() < 1e-12, "按 metal 写出再按 metal 读回应不变，得到 {got:?}");

        std::fs::remove_file(&path).unwrap();
        let err = export(None).unwrap_err();
        assert!(!path.exists(), "a refusal leaves no file");
        assert!(format!("{err:#}").contains("--units"), "没给 --units 且有速度应报错：{err:#}");
    }

    /// The export's second read is checked against the first: frames a run appends in between
    /// are left out; fewer frames, another step or other elements are an error that leaves no
    /// file, not a short file or a panic (review of d64334c)
    #[test]
    fn test_export_reads_the_classified_frames_again_or_fails() {
        use clap::Parser;
        #[derive(Parser)]
        struct Cli {
            #[command(flatten)]
            common: CommonArgs,
        }
        let dir = std::env::temp_dir().join(format!("ferro_net_reread_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let input = dir.join("in.lammpstrj");
        let out = dir.join("types.lammpstrj");
        let dump = |steps: &[i64], element_of_atom_1: &str| {
            let mut traj = Trajectory::new();
            for &step in steps {
                let mut f = phosphate_box().frames.remove(0);
                f.sites_mut()[1].element = element_of_atom_1.into();
                f.step = Some(step);
                traj.add_frame(f);
            }
            ferro_io::write_numbered(&traj, &input, Format::LammpsDump, &WriteOptions::default(), None).unwrap();
        };
        let common = Cli::try_parse_from(["ferro", "-i", input.to_str().unwrap()]).unwrap().common;
        // The first pass on three frames, steps 0, 10, 20; then the input is rewritten and the
        // second pass reads it
        let export_after = |steps: &[i64], element: &str| {
            dump(&[0, 10, 20], "O");
            let mut frames = common.frames(&input);
            let (mut plan, mut ids) = (export_plan(ExportFormat::Lammpstrj, None).unwrap(), TypeIds::default());
            frames.chunks(|chunk| {
                for f in chunk {
                    let mut f = f.clone();
                    f.set_labels(f.atoms().map(|a| format!("{}_1", a.element)).collect()).unwrap();
                    ids.push(&f);
                    plan.see(&f);
                }
                Ok(())
            }).unwrap();
            dump(steps, element);
            let _ = std::fs::remove_file(&out);
            write_relabelled(plan, &out, &ids, &mut frames)
        };

        export_after(&[0, 10, 20, 30], "O").unwrap();
        let back = ferro_io::read_as(&out, Format::LammpsDump, &Default::default()).unwrap().0;
        assert_eq!(back.frames.iter().map(|f| f.step).collect::<Vec<_>>(), [Some(0), Some(10), Some(20)]);
        for (steps, element, says) in [
            (&[0, 10][..], "O", "gave 2 frames when read again"),
            (&[0, 10, 30][..], "O", "frame 2 of the input changed since it was classified: step 30, was 20"),
            (&[0, 10, 20][..], "Ar", "atom name Ar is in no frame the writer saw"),
        ] {
            let err = format!("{:#}", export_after(steps, element).unwrap_err());
            assert!(err.contains(says), "{steps:?} {element}: {err}");
            assert!(!out.exists(), "{steps:?} {element}: a failed export leaves no file");
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn test_resolve_auto_fills_the_cutoff_from_the_gap_behind_the_first_shell() {
        let (p, auto) = build_params(&args(&["--P-O=auto"]), None, None).unwrap();
        let (p, shells) = resolve_auto(&p, &auto, &calc_gr(&phosphate_box(), &SHELL_GR_PARAMS).unwrap(), &phosphate_box().frames[0].unique_elements(), Path::new("box")).unwrap();
        let rc = p.cutoffs[&("P".to_string(), "O".to_string())];
        assert!(rc > 1.6 && rc < 4.6, "截断应落在 1.5 Å 壳层之后的空隙里，得到 {rc}");
        let s = shells[0].expect("P-O 有第一壳层");
        assert_eq!(s.min_r, rc);
        assert_eq!(s.depth, 0.0);
    }

    #[test]
    fn test_resolve_auto_skips_a_pair_absent_from_the_input() {
        // A sample without Al is analysed, as with a numeric cutoff, rather than failing the file
        let (p, auto) = build_params(&args(&["--P-O=auto", "--Al-O=auto"]), None, None).unwrap();
        let (p, shells) = resolve_auto(&p, &auto, &calc_gr(&phosphate_box(), &SHELL_GR_PARAMS).unwrap(), &phosphate_box().frames[0].unique_elements(), Path::new("box")).unwrap();
        assert!(shells[0].is_none(), "Al-O is absent, so its shell is None");
        assert_eq!(p.cutoffs[&("Al".to_string(), "O".to_string())], f64::MIN_POSITIVE);
        assert!(p.cutoffs.values().all(|c| c.is_finite()), "no NaN may reach calc_network");
        calc_network(&phosphate_box(), &p).expect("an input without Al is analysed");
    }
}
