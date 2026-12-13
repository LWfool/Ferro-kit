//! `ferro traj` — the eight trajectory analyses that share one output pipeline.
//!
//! Grouped together because they produce the **same product**: a long- or wide-format
//! CSV with a `file` column. The old `fe-traj` /
//! `fe-corr` split tried to separate "structural" from "dynamic", but `msd` is a time
//! correlation and sat on the structural side, so the line never held.
//!
//! Each subcommand owns its own argument struct. That is the point of the subcommand
//! layout: `--dt` means one thing for `msd` and another for `vacf`, and they no longer
//! have to share a field.

use anyhow::{anyhow, Result};
use clap::{Args, Subcommand};
use ferro_analysis::{
    calc_bondlife, calc_msd, calc_rotcorr, calc_sq_from_gr, calc_vacf, calc_vanhove, sorted_types,
    AngleAccumulator, AngleParams, AngleResult, BondLifeParams, BondLifeResult, GroupBy, GrAccumulator, GrParams, GrResult, Legendre, MsdParams, MsdResult, RotCorrParams,
    RotCorrResult, SqParams, SqResult, TrackedFrames, VacfParams, VacfResult, VanHoveParams, VanHoveResult,
};

use ferro_core::units::{ANG2_FS_TO_CM2_S, ANG2_FS_TO_M2_S};

use crate::args::common::{CommonArgs, Frames, SelectArgs};
use ferro_core::{Frame, Trajectory};
use crate::args::traj::{RotVectorCli, SqWeightingCli};
use crate::batch::{self, Summary};

#[derive(Subcommand, Debug)]
pub enum TrajCmd {
    /// Radial distribution function g(r) and coordination number CN(r)
    Gr(GrCmd),
    /// Structure factor S(q) via Fourier transform of g(r)
    Sq(SqCmd),
    /// Mean square displacement MSD(t) and self-diffusion coefficient
    Msd(MsdCmd),
    /// Bond angle distribution P(θ) for A-B-C triplets
    Angle(AngleCmd),
    /// Velocity autocorrelation function and Green-Kubo diffusion
    Vacf(VacfCmd),
    /// Rotational correlation C₂(t) / C₁(t) for molecular bond vectors
    Rotcorr(RotcorrCmd),
    /// Van Hove self-correlation Gs(r, τ)
    Vanhove(VanhoveCmd),
    /// Bond lifetimes and bond formation / breaking events per frame
    Bondlife(BondlifeCmd),
}

// ─── 参数 ────────────────────────────────────────────────────────────────────

/// g(r) range options. S(q) has its own two (`SqCmd`): its transform must start at r = 0.
#[derive(Args, Debug)]
pub struct GrKnobs {
    /// Min cutoff radius [Å]
    #[arg(long, default_value = "0.001")]
    pub r_min: f64,

    /// Max cutoff radius [Å]; clamped to half the smallest interplanar spacing
    #[arg(long, default_value = "10.005")]
    pub r_max: f64,

    /// Histogram bin width [Å]
    #[arg(long, default_value = "0.002")]
    pub dr: f64,
}

impl GrKnobs {
    fn params(&self, group_by: ferro_analysis::GroupBy) -> GrParams {
        GrParams { r_min: self.r_min, r_max: self.r_max, dr: self.dr, group_by }
    }
}

#[derive(Args, Debug)]
pub struct GrCmd {
    #[command(flatten)]
    pub common: CommonArgs,
    #[command(flatten)]
    pub select: SelectArgs,
    #[command(flatten)]
    pub knobs: GrKnobs,
}

#[derive(Args, Debug)]
/// No `SelectArgs`: S(q) has no type selection.
///
/// The primary product is the pair of weighted totals; the partials are a diagnostic
/// decomposition that sums back to them (`Σ w_ij·S_ij == total`), so filtering to one
/// pair hides the very closure they exist to show. `-x/-y` used to double as the only
/// way to reach label-resolved partials — dropped with it, since a site label rarely
/// carries enough atoms for its partial to show a signal.
pub struct SqCmd {
    #[command(flatten)]
    pub common: CommonArgs,

    // 没有 --r-min（审查 B-1）：变换须从 r = 0 积分，否则漏掉 [0, r_min] 段的 −ρ 项
    /// Max radius of the transformed g(r) [Å]; clamped to half the smallest interplanar spacing
    #[arg(long, default_value = "10.005")]
    pub r_max: f64,

    /// g(r) histogram bin width [Å]
    #[arg(long, default_value = "0.002")]
    pub dr: f64,

    /// Min q [Å⁻¹]
    #[arg(long, default_value = "0.1")]
    pub q_min: f64,
    /// Max q [Å⁻¹]
    #[arg(long, default_value = "25.0")]
    pub q_max: f64,
    /// q bin width [Å⁻¹]
    #[arg(long, default_value = "0.02")]
    pub dq: f64,
    /// Scattering weighting scheme
    #[arg(long, value_enum, default_value = "both")]
    pub weighting: SqWeightingCli,
}

#[derive(Args, Debug)]
pub struct MsdCmd {
    #[command(flatten)]
    pub common: CommonArgs,

    #[command(flatten)]
    pub time: LagKnobs,
    /// Track only these elements, e.g. Fe,O
    #[arg(long, value_delimiter = ',')]
    pub elements: Option<Vec<String>>,
    /// Linear-fit window as fractions of the lag axis FMIN,FMAX (e.g. 0.3,0.8) -> D
    #[arg(long, value_delimiter = ',')]
    pub fit_range: Option<Vec<f64>>,
}

#[derive(Args, Debug)]
pub struct AngleCmd {
    #[command(flatten)]
    pub common: CommonArgs,
    #[command(flatten)]
    pub select: SelectArgs,

    /// Cutoff for the A-to-centre bond [Å]; A is the atom given by -a / -x
    #[arg(long, default_value = "2.3")]
    pub rcut_ab: f64,
    /// Cutoff for the centre-to-C bond [Å]; C is the atom given by -c / -z
    #[arg(long, default_value = "2.3")]
    pub rcut_bc: f64,
    /// Histogram lower edge [°]
    #[arg(long, default_value = "0.0")]
    pub angle_min: f64,
    /// Histogram upper edge [°]
    #[arg(long, default_value = "180.0")]
    pub angle_max: f64,
    /// Histogram bin width [°]
    #[arg(long, default_value = "0.1")]
    pub d_angle: f64,
}

/// Time-axis options of the correlation functions: every lag uses all time origins.
#[derive(Args, Debug)]
pub struct LagKnobs {
    /// Time between stored frames [fs] = MD timestep × dump interval; required
    #[arg(long)]
    pub dt: Option<f64>,
    /// Longest lag in frames (default: half the trajectory); every lag uses all time origins
    #[arg(long)]
    pub max_lag: Option<usize>,
}

/// Time-axis options of `vanhove`: one fixed lag, origins every `shift` frames.
#[derive(Args, Debug)]
pub struct TimeKnobs {
    /// Time between stored frames [fs] = MD timestep × dump interval; required
    #[arg(long)]
    pub dt: Option<f64>,
    /// Time-origin stride
    #[arg(long, default_value = "1")]
    pub shift: usize,
    /// Lag time in frames (default: half the trajectory)
    #[arg(long)]
    pub tau: Option<usize>,
}

#[derive(Args, Debug)]
pub struct VacfCmd {
    #[command(flatten)]
    pub common: CommonArgs,
    #[command(flatten)]
    pub time: LagKnobs,
    /// Element filter, e.g. Fe,O
    #[arg(long, value_delimiter = ',')]
    pub elements: Option<Vec<String>>,
}

#[derive(Args, Debug)]
pub struct RotcorrCmd {
    #[command(flatten)]
    pub common: CommonArgs,
    #[command(flatten)]
    pub time: LagKnobs,
    /// Central atom element
    #[arg(long)]
    pub center: Option<String>,
    /// Neighbour atom element
    #[arg(long)]
    pub neighbor: Option<String>,
    /// Bond search cutoff [Å]
    #[arg(long, default_value = "1.2")]
    pub rcut: f64,
    /// Orientation vector: sum of the centre's bonds, or each bond fixed in frame 0
    #[arg(long, value_enum, default_value_t = RotVectorCli::Sum)]
    pub vector: RotVectorCli,
    /// Legendre order of the correlation: 1 or 2
    #[arg(long, default_value = "2", value_parser = clap::value_parser!(u8).range(1..=2))]
    pub legendre: u8,
}

#[derive(Args, Debug)]
pub struct BondlifeCmd {
    #[command(flatten)]
    pub common: CommonArgs,
    #[command(flatten)]
    pub time: LagKnobs,
    /// Central atom element
    #[arg(long)]
    pub center: Option<String>,
    /// Neighbour atom element (may equal --center)
    #[arg(long)]
    pub neighbor: Option<String>,
    /// A free pair bonds at r <= r-bond [Å] (first g(r) minimum)
    #[arg(long)]
    pub r_bond: Option<f64>,
    /// A bonded pair stays bonded while r <= r-break [Å] (default: --r-bond)
    #[arg(long)]
    pub r_break: Option<f64>,
    /// Breaks of at most this many frames are filled (continuous function and events)
    #[arg(long, default_value = "0")]
    pub intermittency: usize,
}

#[derive(Args, Debug)]
pub struct VanhoveCmd {
    #[command(flatten)]
    pub common: CommonArgs,
    #[command(flatten)]
    pub time: TimeKnobs,
    /// Element filter, e.g. Fe,O
    #[arg(long, value_delimiter = ',')]
    pub elements: Option<Vec<String>>,
    /// Max displacement [Å]
    #[arg(long, default_value = "10.0")]
    pub r_max: f64,
    /// Bin width [Å]
    #[arg(long, default_value = "0.01")]
    pub dr: f64,
}

// ─── 分派 ────────────────────────────────────────────────────────────────────

/// Runs one trajectory analysis. Returns the number of inputs that failed.
///
/// Every arm follows the same four steps — build params (validating before any file is
/// read), map over the inputs, stack the per-input tables, write.
pub fn run(cmd: &TrajCmd) -> Result<usize> {
    match cmd {
        TrajCmd::Gr(c)      => run_gr(c),
        TrajCmd::Sq(c)      => run_sq(c),
        TrajCmd::Msd(c)     => run_msd(c),
        TrajCmd::Angle(c)   => run_angle(c),
        TrajCmd::Vacf(c)    => run_vacf(c),
        TrajCmd::Rotcorr(c) => run_rotcorr(c),
        TrajCmd::Vanhove(c) => run_vanhove(c),
        TrajCmd::Bondlife(c) => run_bondlife(c),
    }
}

// ─── 各分析 ──────────────────────────────────────────────────────────────────

/// An option `analysis` needs and clap leaves optional: `--dt` (the other analyses share
/// its flag group), `--center` / `--neighbor` (one error for all four, review 2026-12-09 E6-5).
fn required<T>(value: Option<T>, flag: &str, analysis: &str) -> Result<T> {
    value.ok_or_else(|| anyhow!("{flag} is required for {analysis} (run `ferro traj {analysis}` alone to see help)"))
}

/// What `-a/-b/-c` (elements) or `-x/-y/-z` (labels) name, for the missing-pair messages.
fn type_word(by: GroupBy) -> &'static str {
    match by {
        GroupBy::Element => "elements",
        GroupBy::Label => "labels",
    }
}

fn run_gr(c: &GrCmd) -> Result<usize> {
    let (group_by, pair) = c.select.resolve_pair()?;
    let params = c.knobs.params(group_by);
    // 取值范围在建目录、读第一个文件之前查完（审查 M3）
    params.validate()?;
    let label = match &pair {
        Some((a, b)) => batch::file_label(&[a, b])?,
        None => batch::file_label::<&str>(&[])?,
    };
    let (results, failures, out) = batch::drive_frames(&c.common, Some(label), |_, mut frames, _| {
        // Per input, as angle does: a missing pair skips this input, not the batch
        // (review 2026-11-13 C5-1). Checked on the first frame's types before the g(r) is
        // computed: calc_gr makes a pair of every two of them. GrResult::to_tables checks
        // again for library callers
        gr_of(&mut frames, &params, |first| {
            if let Some((a, b)) = &pair {
                let types = sorted_types(first, group_by)?;
                if !types.contains(a) || !types.contains(b) {
                    return Err(anyhow!("pair '{a}-{b}' not found: this input has {} {}",
                                       type_word(group_by), types.join(", ")));
                }
            }
            Ok(())
        })
    })?;

    let pair_ref = pair.as_ref().map(|(a, b)| (a.as_str(), b.as_str()));
    let tables = batch::stack(&results, |r: &GrResult| Ok(r.to_tables(pair_ref)?))?;

    // r_max is clamped per input to that box's minimum-image bound and dr narrowed to
    // fit whole bins in it; both can differ between inputs, so they go in [inputs]
    let mut summary = Summary::new(&["volume", "volume_std", "r_max"]);
    for (input, r) in &results {
        let atoms: usize = r.element_counts.values().sum();
        summary.ok(
            input.label.clone(),
            r.n_frames,
            atoms,
            &[r.avg_volume, r.volume_std, r.r_max_used],
        );
        // Full precision, as the header used to print it: four digits would show the
        // narrowed 0.0019994 as 0.0020
        summary.note("dr", r.dr_used.to_string());
        summary.note("composition", r.composition());
    }
    summary.failed(&failures);

    batch::write_all(
        "gr",
        "Radial Distribution Function g(r) and Coordination Number CN(r)",
        &results[0].1.meta_lines(),
        &summary.into_table(),
        tables,
        &out,
    )?;
    Ok(failures.len())
}

/// The g(r) of one input read frame by frame, `first` checking frame 0 before it is counted.
/// One pass, and a second when a frame's box falls below the bound frame 0 clamped `r_max` to
/// (`GrAccumulator`): the second knows the tightest frame's bound, so it cannot fall again.
pub(crate) fn gr_of(frames: &mut Frames, params: &GrParams, mut first: impl FnMut(&Frame) -> Result<()>) -> Result<GrResult> {
    let mut checked = false;
    let mut bound = None;
    loop {
        let mut acc = GrAccumulator::new(params, bound)?;
        frames.chunks(|chunk| {
            if !checked {
                first(&chunk[0])?;
                checked = true;
            }
            Ok(acc.push(chunk)?)
        })?;
        match acc.shrunk_to() {
            Some(tightest) => bound = Some(tightest),
            None => return Ok(acc.finish()?),
        }
    }
}

fn run_sq(c: &SqCmd) -> Result<usize> {
    // S(q) 恒输出全部 partial 与两条 total:主产物是那两条 total,partial 是能加回
    // total 的诊断分解,只留一对反而看不出闭合。故这里没有类型选择,也没有 label 段
    let gr_params = GrParams { r_min: 0.0, r_max: c.r_max, dr: c.dr, group_by: GroupBy::Element };
    let sq_params = SqParams {
        q_min: c.q_min,
        q_max: c.q_max,
        dq: c.dq,
        weighting: c.weighting.into(),
    };
    // 取值范围在建目录、读第一个文件之前查完（审查 M3）
    gr_params.validate()?;
    sq_params.validate()?;
    let (results, failures, out) = batch::drive_frames(&c.common, None, |_, mut frames, _| {
        let gr = gr_of(&mut frames, &gr_params, |_| Ok(()))?;
        let sq = calc_sq_from_gr(&gr, &sq_params)?;
        Ok((gr, sq))
    })?;

    let tables =
        batch::stack(&results, |(_, sq): &(GrResult, SqResult)| Ok(sq.to_tables()))?;

    let mut summary = Summary::new(&["volume", "volume_std", "r_max", "q_trunc"]);
    for (input, (gr, sq)) in &results {
        let atoms: usize = gr.element_counts.values().sum();
        // g(r) 截断在 r_max，q ≲ 2π/r_max 的 S(q) 由截断振荡主导（审查 B-3）。
        // r_max 逐输入截到最小镜像上界，故此值逐输入、进 [inputs] 而不进共享头部
        let q_trunc = 2.0 * std::f64::consts::PI / gr.r_max_used;
        summary.ok(
            input.label.clone(),
            gr.n_frames,
            atoms,
            &[gr.avg_volume, gr.volume_std, gr.r_max_used, q_trunc],
        );
        summary.note("dr", gr.dr_used.to_string());
        summary.note("composition", gr.composition());
        if c.q_min < q_trunc {
            crate::report::warn(input.path.display(), format!(
                "S(q) below q_trunc = 2π/r_max = {:.3} Å⁻¹ (r_max = {:.3} Å) \
                 is dominated by the truncation of g(r); --q-min is {}",
                q_trunc, gr.r_max_used, c.q_min
            ));
        }
        for w in &sq.warnings {
            crate::report::warn(input.path.display(), w);
        }
    }
    summary.failed(&failures);

    batch::write_all(
        "sq",
        "Structure Factor S(q) [computed from g(r) via Fourier sine transform]",
        &results[0].1 .1.meta_lines(&results[0].1 .0),
        &summary.into_table(),
        tables,
        &out,
    )?;
    Ok(failures.len())
}

/// One input as a time-correlation analysis keeps it ([`TrackedFrames`]): read frame by
/// frame, holding only the atoms of `elements` (`None` = all) and the velocities when asked
/// (review 2026-12-10 F8-1, D2 step 3).
///
/// A format read whole anyway (an OUTCAR) is analysed whole, as before: its trajectory is in
/// memory regardless, and a kept copy beside it only raised the peak.
fn tracked(frames: Frames, elements: Option<&[String]>, velocities: bool) -> Result<Trajectory> {
    let mut frames = match frames.into_held()? {
        Ok(traj) => return Ok(traj),
        Err(frames) => frames,
    };
    let mut kept = TrackedFrames::new(elements, velocities);
    let metadata = frames.chunks(|chunk| Ok(kept.push(chunk)?))?;
    Ok(kept.finish(metadata)?)
}

fn run_msd(c: &MsdCmd) -> Result<usize> {
    let fit_range = match &c.fit_range {
        None => None,
        Some(v) if v.len() == 2 => Some((v[0], v[1])),
        Some(v) => return Err(anyhow!(
            "--fit-range expects exactly two comma-separated fractions, e.g. 0.3,0.8 (got {} value(s))",
            v.len()
        )),
    };
    let params = MsdParams {
        dt: required(c.time.dt, "--dt", "msd")?,
        max_lag: c.time.max_lag,
        elements: c.elements.clone(),
        fit_range,
    };
    // 取值范围在建目录、读第一个文件之前查完（审查 M3）
    params.validate()?;
    let label = batch::set_label(c.elements.as_ref())?;
    let (results, failures, out) =
        batch::drive_frames(&c.common, Some(label), |_, frames, _| {
            Ok(calc_msd(&tracked(frames, params.elements.as_deref(), false)?, &params)?)
        })?;

    let tables = batch::stack(&results, |r: &MsdResult| Ok(r.to_tables()))?;

    // 拟合的一切（窗口换算成的 t、斜率、截距、D、误差、R²）都逐文件不同，
    // 只能进 [inputs]；头部共享区只放比例这类全批一致的参数
    let fit_cols = ["t_lo", "t_hi", "points", "slope", "intercept", "d_ang2_per_fs", "d_err", "r2"];
    // max_lag 默认随帧数取半，逐文件不同；min_origins 是最长 lag 的原点数
    let mut cols = vec!["max_lag", "min_origins"];
    if params.fit_range.is_some() {
        cols.extend(fit_cols);
    }
    let mut summary = Summary::new(&cols);
    for (input, r) in &results {
        let mut vals = vec![(r.time.len() - 1) as f64, r.min_origins as f64];
        if let Some(f) = &r.fit {
            vals.extend([
                f.t_lo, f.t_hi, f.n_points as f64, f.slope, f.intercept,
                f.d_ang2_per_fs, f.d_err, f.r2,
            ]);
        }
        summary.ok(input.label.clone(), r.n_frames, r.n_atoms, &vals);
        summary.note("species", r.elements.join(" "));
    }
    summary.failed(&failures);

    for (input, r) in &results {
        if let Some(f) = &r.fit {
            outln!(
                "{}: D = {:.6e} ± {:.1e} Å²/fs = {:.6e} cm²/s = {:.6e} m²/s  (R²={:.4})",
                input.label,
                f.d_ang2_per_fs,
                f.d_err,
                f.d_ang2_per_fs * ANG2_FS_TO_CM2_S,
                f.d_ang2_per_fs * ANG2_FS_TO_M2_S,
                f.r2
            );
        }
    }

    batch::write_all(
        "msd",
        "Mean Squared Displacement (MSD)",
        &results[0].1.meta_lines(),
        &summary.into_table(),
        tables,
        &out,
    )?;
    Ok(failures.len())
}

fn run_angle(c: &AngleCmd) -> Result<usize> {
    let (group_by, triplet) = c.select.resolve_triplet()?;

    // A named triplet passes its end order down as written: --rcut-ab belongs to the -a/-x end,
    // --rcut-bc to the -c/-z end, no longer dispatched by atomic number (see AngleParams::ends)
    let ends = triplet.as_ref().map(|[a, _, c2]| (a.clone(), c2.clone()));
    let params = AngleParams {
        rcut_ab: c.rcut_ab,
        rcut_bc: c.rcut_bc,
        angle_min: c.angle_min,
        angle_max: c.angle_max,
        d_angle: c.d_angle,
        group_by,
        ends,
    };
    // 取值范围在建目录、读第一个文件之前查完（审查 M3）
    params.validate()?;
    let label = match &triplet {
        Some(t) => batch::file_label(t)?,
        None => batch::file_label::<&str>(&[])?,
    };

    let triplet_keys = triplet.as_ref().map(|[a, b, cc]| (format!("{a}-{b}-{cc}"), format!("{cc}-{b}-{a}")));

    let (results, failures, out) = batch::drive_frames(&c.common, Some(label), |_, mut frames, _| {
        let mut acc = AngleAccumulator::new(&params)?;
        frames.chunks(|chunk| Ok(acc.push(chunk)?))?;
        let mut result = acc.finish()?;
        // 指定三元组时过滤输出（端原子已规范排序，两种顺序均检查）
        if let Some((key1, key2)) = &triplet_keys {
            result.hist.retain(|k, _| k == key1 || k == key2);
            if result.hist.is_empty() {
                return Err(anyhow!(
                    "triplet '{key1}' not found (the centre goes in the middle): this input has {} {}",
                    type_word(group_by), result.elements.join(", ")
                ));
            }
        }
        Ok(result)
    })?;

    let tables = batch::stack(&results, |r: &AngleResult| Ok(r.to_tables()))?;

    let mut summary = Summary::new(&["triplets"]);
    for (input, r) in &results {
        summary.ok(input.label.clone(), r.n_frames, r.n_atoms, &[r.hist.len() as f64]);
        summary.note("species", r.elements.join(" "));
    }
    summary.failed(&failures);

    batch::write_all(
        "angle",
        "Bond Angle Distribution A-B-C  (B = center)",
        &results[0].1.meta_lines(),
        &summary.into_table(),
        tables,
        &out,
    )?;
    Ok(failures.len())
}

fn run_vacf(c: &VacfCmd) -> Result<usize> {
    let params = VacfParams {
        dt: required(c.time.dt, "--dt", "vacf")?,
        max_lag: c.time.max_lag,
        elements: c.elements.clone(),
    };
    // 取值范围在建目录、读第一个文件之前查完（审查 M3）
    params.validate()?;
    let label = batch::set_label(c.elements.as_ref())?;
    let (results, failures, out) =
        batch::drive_frames(&c.common, Some(label), |_, frames, _| {
            Ok(calc_vacf(&tracked(frames, params.elements.as_deref(), true)?, &params)?)
        })?;

    let tables = batch::stack(&results, |r: &VacfResult| Ok(r.to_tables()))?;
    // Green-Kubo 积分的末值逐文件不同，放进清单方便横向比（D 要看 diffusion 列走平处）
    let mut summary = Summary::new(&["max_lag", "min_origins", "diffusion_end"]);
    for (input, r) in &results {
        summary.ok(input.label.clone(), r.n_frames, r.n_atoms, &[
            (r.time.len() - 1) as f64, r.min_origins as f64, *r.diffusion.last().expect("calc_vacf returns max_lag + 1 >= 2 points"),
        ]);
        summary.note("species", r.elements.join(" "));
    }
    summary.failed(&failures);

    batch::write_all(
        "vacf",
        "Velocity Autocorrelation Function (VACF)",
        &results[0].1.meta_lines(),
        &summary.into_table(),
        tables,
        &out,
    )?;
    Ok(failures.len())
}

fn run_rotcorr(c: &RotcorrCmd) -> Result<usize> {
    let center = required(c.center.clone(), "--center", "rotcorr")?;
    let neighbor = required(c.neighbor.clone(), "--neighbor", "rotcorr")?;

    // 两个参数都是必填的(上面已 bail),所以 rotcorr 恒有 label,走不到 "all"
    let label = batch::file_label(&[&center, &neighbor])?;

    let params = RotCorrParams {
        center,
        neighbor,
        rcut: c.rcut,
        dt: required(c.time.dt, "--dt", "rotcorr")?,
        max_lag: c.time.max_lag,
        vector: c.vector.into(),
        legendre: if c.legendre == 1 { Legendre::P1 } else { Legendre::P2 },
    };
    // 取值范围在建目录、读第一个文件之前查完（审查 M3）
    params.validate()?;
    let (results, failures, out) =
        batch::drive_frames(&c.common, Some(label), |_, frames, _| {
            let pair = [params.center.clone(), params.neighbor.clone()];
            Ok(calc_rotcorr(&tracked(frames, Some(&pair), false)?, &params)?)
        })?;

    let tables = batch::stack(&results, |r: &RotCorrResult| Ok(r.to_tables()))?;
    // valid_fraction: share of (molecule, frame) with an orientation vector -- low means rcut does not hold the neighbours
    // atoms = number of centres; units = units correlated (as many as centres in sum mode, bonds in bond mode)
    let mut summary = Summary::new(&["units", "max_lag", "min_origins", "valid_fraction"]);
    for (input, r) in &results {
        summary.ok(input.label.clone(), r.n_frames, r.n_centers, &[
            r.n_units as f64, (r.time.len() - 1) as f64, r.min_origins as f64, r.valid_fraction,
        ]);
    }
    summary.failed(&failures);

    batch::write_all(
        "rotcorr",
        // --legendre 1 used to be titled <P2> too; clap limits it to 1 or 2
        &format!("Rotational Autocorrelation Function C(t) = <P{}(cos theta)>", c.legendre),
        &results[0].1.meta_lines(),
        &summary.into_table(),
        tables,
        &out,
    )?;
    Ok(failures.len())
}

fn run_bondlife(c: &BondlifeCmd) -> Result<usize> {
    let center = required(c.center.clone(), "--center", "bondlife")?;
    let neighbor = required(c.neighbor.clone(), "--neighbor", "bondlife")?;
    let r_bond = c.r_bond
        .ok_or_else(|| anyhow!("--r-bond is required: take the first minimum of the {center}-{neighbor} g(r)"))?;
    let label = batch::file_label(&[&center, &neighbor])?;
    let params = BondLifeParams {
        center, neighbor, r_bond,
        r_break: c.r_break,
        intermittency: c.intermittency,
        max_lag: c.time.max_lag,
        dt: required(c.time.dt, "--dt", "bondlife")?,
    };
    // 取值范围（含 r-break >= r-bond）在建目录、读第一个文件之前查完
    params.validate()?;
    let (results, failures, out) =
        batch::drive_frames(&c.common, Some(label), |_, frames, _| {
            let pair = [params.center.clone(), params.neighbor.clone()];
            Ok(calc_bondlife(&tracked(frames, Some(&pair), false)?, &params)?)
        })?;

    let tables = batch::stack(&results, |r: &BondLifeResult| Ok(r.to_tables()))?;
    let mut summary = Summary::new(&[
        "candidates", "mean_bonds", "max_lag", "min_origins", "integral_to", "c_int_tail",
        "tau_int_integral", "tau_int_1e", "tau_cont_integral", "tau_cont_1e",
    ]);
    for (input, r) in &results {
        let (to, [ii, i1, ci, c1]) = r.taus();
        summary.ok(input.label.clone(), r.n_frames, r.n_centers, &[
            r.n_candidates as f64, r.mean_bonds(), (r.time.len() - 1) as f64, r.min_origins as f64,
            to as f64, r.c_int_tail, ii, i1, ci, c1,
        ]);
        for w in &r.warnings {
            crate::report::warn(input.path.display(), w);
        }
    }
    summary.failed(&failures);

    batch::write_all(
        "bondlife",
        "Bond lifetimes: intermittent C_I(t), continuous S_C(t); per-frame bond events",
        &results[0].1.meta_lines(),
        &summary.into_table(),
        tables,
        &out,
    )?;
    Ok(failures.len())
}

fn run_vanhove(c: &VanhoveCmd) -> Result<usize> {
    let params = VanHoveParams {
        tau: c.time.tau,
        dt: required(c.time.dt, "--dt", "vanhove")?,
        shift: c.time.shift,
        r_max: c.r_max,
        dr: c.dr,
        elements: c.elements.clone(),
        ..VanHoveParams::default()
    };
    // 取值范围在建目录、读第一个文件之前查完（审查 M3）
    params.validate()?;
    let label = batch::set_label(c.elements.as_ref())?;
    let (results, failures, out) = batch::drive_frames(&c.common, Some(label), |_, frames, _| {
        Ok(calc_vanhove(&tracked(frames, params.elements.as_deref(), false)?, &params)?)
    })?;

    let tables = batch::stack(&results, |r: &VanHoveResult| Ok(r.to_tables()))?;
    // tau differs per file under the N/2 default (and time = tau*dt with it), as do
    // origins; outside_fraction is the share of displacements outside [r_min, r_max)
    // that never made it into p_r
    let mut summary = Summary::new(&["tau_frames", "time_fs", "origins", "outside_fraction"]);
    for (input, r) in &results {
        summary.ok(
            input.label.clone(),
            r.n_frames,
            r.n_atoms,
            &[r.tau_frames as f64, r.time, r.n_origins as f64, r.outside_fraction],
        );
        summary.note("species", r.elements.join(" "));
        if r.outside_fraction > 0.01 {
            crate::report::warn(input.path.display(), format!(
                "{:.1}% of displacements exceed r_max = {} Å and are not in p_r; raise --r-max",
                r.outside_fraction * 100.0, c.r_max
            ));
        }
    }
    summary.failed(&failures);

    batch::write_all(
        "vanhove",
        "van Hove Self-Correlation Function Gs(r, tau)",
        &results[0].1.meta_lines(),
        &summary.into_table(),
        tables,
        &out,
    )?;
    Ok(failures.len())
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::Parser;

    #[derive(Parser)]
    struct Wrap {
        #[command(subcommand)]
        cmd: TrajCmd,
    }

    /// 坏参数必须在读文件、建目录之前报错（审查 M3）。输入文件不存在：若先读文件，
    /// 报的会是「找不到输入」而不是参数错误；`-o` 目录不存在且给了 --mkdir：若先建
    /// 目录，测试结束时它就在
    #[test]
    fn test_bad_values_fail_before_any_file_or_directory() {
        let out = std::env::temp_dir().join(format!("ferro_m3_traj_must_not_exist_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        for (args, want) in [
            ("gr --dr 0", "dr must be"),
            ("gr --dr nan", "dr must be"),
            ("gr --r-min 5 --r-max 3", "r-min (5) must be < r-max (3)"),
            ("gr --r-min=-1", "r-min must be a finite number >= 0"),
            ("sq --q-max inf", "q-max must be a finite number"),
            ("sq --q-min 0", "q-min must be a finite number > 0"),
            ("sq --dq 0", "dq must be"),
            ("sq --q-min 5 --q-max 1", "q-min (5) must be < q-max (1)"),
            ("msd --dt 0", "dt must be"),
            ("msd --dt 1 --max-lag 0", "max-lag must be >= 1"),
            ("angle -a O -b P -c O --d-angle 0", "d-angle must be"),
            ("angle -a O -b P -c O --angle-max 200", "angle-max must be <= 180"),
            ("vacf --dt=-1", "dt must be"),
            ("rotcorr --dt 1 --center P --neighbor O --rcut 0", "rcut must be"),
            ("bondlife --dt 1 --center P --neighbor O --r-bond 2 --r-break 1", "r-break (1) must be finite and >= r-bond (2)"),
            ("vanhove --dt 1 --dr 0", "dr must be"),
            ("vanhove --dt 1 --shift 0", "shift must be >= 1"),
            ("msd", "--dt is required"),
            ("vacf", "--dt is required"),
            ("rotcorr --center P --neighbor O", "--dt is required"),
            ("bondlife --center P --neighbor O --r-bond 2", "--dt is required"),
            ("vanhove", "--dt is required"),
            // 审查 D-M13：-s 进文件名，`a/../../x` 会写到 -o 之外
            ("gr -s a/../../escaped", "-s"),
            ("sq -s ..", "-s"),
        ] {
            let mut argv = vec!["traj"];
            argv.extend(args.split_whitespace());
            argv.extend(["-i", "no_such_input.lammpstrj", "-o", out.to_str().unwrap(), "--mkdir"]);
            let w = Wrap::try_parse_from(&argv).unwrap_or_else(|e| panic!("{args}: {e}"));
            let err = format!("{:#}", run(&w.cmd).expect_err(args));
            assert!(err.contains(want), "{args}：应报「{want}」，实际 {err}");
            assert!(!out.exists(), "{args}：参数错误时不该建 -o 目录");
        }
    }
}
