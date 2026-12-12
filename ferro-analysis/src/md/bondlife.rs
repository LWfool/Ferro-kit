//! Bond lifetimes: intermittent and continuous bond correlation functions, and
//! per-frame bond formation / breaking events.
//!
//! A *candidate* is a center–neighbor pair that comes within `r_bond` in at least one
//! frame. Its existence function h(t) ∈ {0, 1} follows a hysteresis rule: a free pair
//! bonds when `r ≤ r_bond`; a bonded pair stays bonded while `r ≤ r_break`
//! (`r_break ≥ r_bond`, equal by default — then it is the single-threshold contact
//! criterion of `gmx hbond -contact`).
//!
//! - Intermittent (Luzar–Chandler; `gmx hbond -ac`):
//!   `C_I(m) = Σ h(t)h(t+m) / Σ h(t)`, sums over all pairs and all origins `t ≤ N−1−m`,
//!   then tail-corrected as `gmx hbond` does: `(C_I − tail) / (1 − tail)`, the tail being
//!   the mean of `C_I` over the second half of the lag axis (see `tail_corrected`).
//! - Continuous (Rapaport; MDAnalysis `autocorrelation`):
//!   `S_C(m)` = the same ratio with the numerator counting only origins whose bond
//!   exists at **every** frame of `[t, t+m]`. Gaps of at most `intermittency` frames
//!   inside a bonded stretch are filled first (MDAnalysis `intermittency`).
//! - Events: bonds present, formed and broken per frame, on the gap-filled h.
//!
//! Parallelism: per frame for distances, per candidate for the correlations.

use crate::check;
use super::util::select_atoms;
use rayon::prelude::*;
use crate::neighbor::NeighborList;
use ferro_core::{Table, Trajectory};
use ferro_core::ChemError;
use std::collections::BTreeSet;

use super::correlate::{cumulative_trapezoid, time_series_entry, AutocorrPlan};

// ─── 参数 ────────────────────────────────────────────────────────────────────

/// Parameters for the bond-lifetime analysis.
#[derive(Debug, Clone)]
pub struct BondLifeParams {
    /// Element of the center atoms (e.g. `"Si"`)
    pub center: String,
    /// Element of the neighbor atoms (e.g. `"O"`); may equal `center`
    pub neighbor: String,
    /// A free pair becomes bonded at `r ≤ r_bond` \[Å\]
    pub r_bond: f64,
    /// A bonded pair stays bonded while `r ≤ r_break` \[Å\] (`None` = `r_bond`)
    pub r_break: Option<f64>,
    /// Breaks of at most this many frames inside a bonded stretch are filled
    /// (continuous function and events only; default 0)
    pub intermittency: usize,
    /// Longest lag in frames, `1 ..= n_frames − 1` (`None` = `n_frames / 2`)
    pub max_lag: Option<usize>,
    /// Time between stored frames \[fs\]
    pub dt: f64,
}

impl BondLifeParams {
    /// Value ranges that do not depend on the trajectory; the CLI calls this
    /// before reading the first file, and the `calc_*` entry calls it again.
    pub fn validate(&self) -> ferro_core::Result<()> {
        check::named("center", &self.center)?;
        check::named("neighbor", &self.neighbor)?;
        check::positive("r-bond", self.r_bond)?;
        if let Some(r_break) = self.r_break {
            // 写成「合法则放行」，NaN 落到报错分支（同 check.rs）
            // inf passed, and a non-periodic trajectory has no bound to stop it (review
            // 2026-12-10 F4-G4)
            let ok = r_break.is_finite() && r_break >= self.r_bond;
            if !ok {
                return Err(ChemError(format!(
                    "r-break ({r_break}) must be finite and >= r-bond ({})", self.r_bond)));
            }
        }
        check::frame_interval(self.dt)?;
        check::at_least_one_if_given("max-lag", self.max_lag)
    }
}

impl Default for BondLifeParams {
    fn default() -> Self {
        BondLifeParams {
            // Required, as on the CLI: empty / NaN is "not set", which validate refuses
            center: String::new(),
            neighbor: String::new(),
            r_bond: f64::NAN,
            r_break: None,
            intermittency: 0,
            max_lag: None,
            dt: f64::NAN,
        }
    }
}

// ─── 结果 ────────────────────────────────────────────────────────────────────

/// Result of the bond-lifetime analysis.
#[derive(Debug, Clone)]
pub struct BondLifeResult {
    /// Lag-time axis \[fs\], `m = 0 ..= max_lag`
    pub time: Vec<f64>,
    /// Intermittent bond correlation, tail-corrected: `(c_int_raw − tail) / (1 − tail)`
    /// (NaN at a lag with no bonded origin, and throughout when the tail is 1)
    pub c_int: Vec<f64>,
    /// `C_I` before the tail correction (GROMACS `cct`; NaN at a lag with no bonded origin)
    pub c_int_raw: Vec<f64>,
    /// The tail subtracted: mean of `c_int_raw` over the second half of the lag axis
    pub c_int_tail: f64,
    /// For the caller to report: no plateau in the tail, or no decorrelation at all
    pub warnings: Vec<String>,
    /// Continuous bond correlation `S_C`
    pub s_cont: Vec<f64>,
    /// Frame times \[fs\], all frames
    pub frame_time: Vec<f64>,
    /// Bonds present in each frame (gap-filled)
    pub n_bonds: Vec<f64>,
    /// Bonds formed since the previous frame (NaN at frame 0)
    pub formed: Vec<f64>,
    /// Bonds broken since the previous frame (NaN at frame 0)
    pub broken: Vec<f64>,
    /// Frames in the trajectory
    pub n_frames: usize,
    /// Atoms of the center element
    pub n_centers: usize,
    /// Pairs within `r_bond` in at least one frame
    pub n_candidates: usize,
    /// Time origins at the longest lag, `n_frames − max_lag`
    pub min_origins: usize,
    pub params: BondLifeParams,
}

// ─── 内部辅助 ─────────────────────────────────────────────────────────────────

/// Fills breaks of at most `k` frames that lie **between** two bonded stretches.
/// A break running into either end of the trajectory is left alone — it cannot be
/// known to close.
fn fill_gaps(h: &mut [bool], k: usize) {
    if k == 0 {
        return;
    }
    let mut t = 0;
    while t < h.len() {
        if h[t] {
            t += 1;
            continue;
        }
        let start = t;
        while t < h.len() && !h[t] {
            t += 1;
        }
        if start > 0 && t < h.len() && t - start <= k {
            h[start..t].iter_mut().for_each(|v| *v = true);
        }
    }
}

/// Existence function with hysteresis: bond at `d ≤ r_bond`, keep while `d ≤ r_break`.
fn existence(d: &[f64], r_bond: f64, r_break: f64) -> Vec<bool> {
    let mut on = false;
    d.iter().map(|&r| {
        on = if on { r <= r_break } else { r <= r_bond };
        on
    }).collect()
}

/// `(c_int, tail, warnings)`: the tail correction of `gmx hbond -ac` (`do_hbac` in GROMACS
/// gmx_hbond.cpp). `C_I` does not decay to 0 but to a plateau, `Σp²/Σp` for pairs bonded a
/// fraction p of the time, so its integral grew with `--max-lag` (review 2026-11-22 D4-1). The
/// plateau is the mean over the second half of the lag axis, as in GROMACS; a spread there
/// above GROMACS's 1e-3 means the lag axis has not reached it. A tail of 1 (no bond ever broke
/// within the lag axis), or fewer than `MIN_TAIL` lags with a value in the second half, leaves
/// nothing to correct: `c_int` is NaN throughout
fn tail_corrected(raw: &[f64]) -> (Vec<f64>, f64, Vec<String>) {
    // Fewer cannot tell a plateau from the last points of a decay: one value has no spread, so
    // the warning could not fire, and the correction set c_int there to 0 whatever the bonds
    // (`--max-lag 1` gave tau_int_integral = dt/2 for every system; review of the D4-1 fix)
    const MIN_TAIL: usize = 4;
    let half: Vec<f64> = raw[raw.len() / 2..].iter().copied().filter(|v| !v.is_nan()).collect();
    if half.len() < MIN_TAIL {
        return (vec![f64::NAN; raw.len()], f64::NAN, vec![format!(
            "the second half of the lag axis has {} lag(s) with a bonded origin, too few to take \
             C_I's tail from (at least {MIN_TAIL}): c_int and tau_int_* are empty; raise --max-lag \
             or read c_int_raw and s_cont", half.len())]);
    }
    let n = half.len() as f64;
    let tail = half.iter().sum::<f64>() / n;
    let sd = (half.iter().map(|v| (v - tail).powi(2)).sum::<f64>() / n).sqrt();
    let mut warnings = Vec::new();
    if tail >= 1.0 - 1e-12 {
        warnings.push("no bond decorrelates within the lag axis (tail of C_I = 1): c_int and \
                       tau_int_* are empty; read c_int_raw and s_cont".to_string());
        return (vec![f64::NAN; raw.len()], tail, warnings);
    }
    if sd > 1e-3 {
        warnings.push(format!(
            "C_I has no plateau over the second half of the lag axis (tail {tail:.4}, sd {sd:.1e} > 1e-3): \
             the tail correction and tau_int_* depend on --max-lag"));
    }
    (raw.iter().map(|v| (v - tail) / (1.0 - tail)).collect(), tail, warnings)
}

/// `(integral, integral_to, cross)`: the running trapezoidal integral at the last lag
/// with a value and that lag's index [frames] (lags without an origin are NaN and, at the
/// end of the axis, would make the integral NaN), and the lag where the function first
/// drops below 1/e (linear interpolation; NaN if it never does within the lag axis).
pub fn lifetimes(c: &[f64], dt: f64) -> (f64, usize, f64) {
    let (m_end, integral) = cumulative_trapezoid(c, dt).into_iter().enumerate()
        .rfind(|(_, v)| !v.is_nan())
        .expect("C(0) is 1 whenever a pair bonds");
    let target = (-1.0f64).exp();
    let cross = c.array_windows().enumerate().find(|&(_, &[a, b])| a >= target && b < target)
        .map(|(m, &[a, b])| (m as f64 + (a - target) / (a - b)) * dt)
        .unwrap_or(f64::NAN);
    (integral, m_end, cross)
}

// ─── 计算 ────────────────────────────────────────────────────────────────────

/// Runs the bond-lifetime analysis.
///
/// Returns `Err`, each with its own message, if (in the order checked; review 2026-12-10 F4-10):
/// - a parameter is out of range ([`BondLifeParams::validate`]: `0 < r_bond ≤ r_break` among them)
/// - frames are repeated or unevenly spaced by their step numbers
/// - the frames hold different atoms
/// - `max_lag` is not within `1 ..= n_frames − 1`, which refuses fewer than 2 frames
/// - some frames have a cell and others do not, a cell is singular or not periodic on all
///   three axes, or `r_break` (`r_bond` without one) exceeds a frame's minimum-image bound
/// - no atom is of the center element, or none of the neighbor element
/// - no pair comes within `r_bond` in any frame
pub fn calc_bondlife(traj: &Trajectory, params: &BondLifeParams) -> ferro_core::Result<BondLifeResult> {
    params.validate()?;
    let (n_frames, max_lag) = time_series_entry(traj, "max-lag", params.max_lag)?;
    let r_bond = params.r_bond;
    // 0 < r_bond <= r_break 已由 validate 查过
    let r_break = params.r_break.unwrap_or(r_bond);
    // 距离取最小镜像：r_break 超过上界时更远镜像里的键被漏掉
    let r_break_name = if params.r_break.is_some() { "r-break" } else { "r-bond" };
    let cells = check::periodic_cells(traj, Some((r_break_name, r_break)))?;

    let ref_frame = &traj.frames[0];
    let centers = select_atoms(ref_frame, Some(std::slice::from_ref(&params.center)))?;
    let neighbors = select_atoms(ref_frame, Some(std::slice::from_ref(&params.neighbor)))?;
    let same = params.center == params.neighbor;

    // Minimum image in a frame with a box, plain Cartesian difference without one
    let dist = |k: usize, i: usize, j: usize| -> f64 {
        let f = &traj.frames[k];
        let d = f.positions()[j] - f.positions()[i];
        match &cells[k] {
            Some(pc) => pc.minimum_image(d).norm(),
            None => d.norm(),
        }
    };

    // Pass 1: a pair that comes within r_bond in any frame is a candidate (i < j for
    // one element). A frame with a box searches a neighbour list, one without scans all
    let mut is_neighbor = vec![false; ref_frame.n_atoms()];
    for &j in &neighbors { is_neighbor[j] = true; }
    // Each rayon job folds its frames into one set, and the sets are merged: memory goes
    // with the distinct pairs, not with frames x bonds as a Vec of every frame's hits did
    // before one sort + dedup (review 2026-12-10 F4-G2). A BTreeSet iterates sorted, the
    // order the series and the table below rely on
    let candidates: Vec<(usize, usize)> = (0..n_frames).into_par_iter().fold(BTreeSet::new, |mut hit, k| {
        let mut take = |i: usize, j: usize| {
            if i != j && !(same && j < i) && dist(k, i, j) <= r_bond { hit.insert((i, j)); }
        };
        match &cells[k] {
            Some(pc) => {
                let nl = NeighborList::build(traj.frames[k].positions(), pc, r_bond)
                    .expect("r_bond <= r_break, checked against every frame's bound at the entry");
                let mut found = Vec::new();
                for &i in &centers {
                    nl.neighbors_into(i, &mut found);
                    for &(j, _, _) in &found {
                        if is_neighbor[j] { take(i, j); }
                    }
                }
            }
            None => for &i in &centers {
                for &j in &neighbors { take(i, j); }
            },
        }
        hit
    }).reduce(BTreeSet::new, |mut a, mut b| { a.append(&mut b); a }).into_iter().collect();
    if candidates.is_empty() {
        return Err(ChemError(format!(
            "no {}-{} pair within r-bond = {r_bond} Å in any frame", params.center, params.neighbor)));
    }

    // 第二遍：每个候选的存在序列 h（滞后规则）与补缺口后的 h_fill
    let series: Vec<(Vec<bool>, Vec<bool>)> = candidates.par_iter().map(|&(i, j)| {
        let d: Vec<f64> = (0..n_frames).map(|k| dist(k, i, j)).collect();
        let h = existence(&d, r_bond, r_break);
        let mut hf = h.clone();
        fill_gaps(&mut hf, params.intermittency);
        (h, hf)
    }).collect();

    // 间歇型：FFT 自相关；连续型：成段长度 L 对 lag m 贡献 max(0, L − m)
    let plan = AutocorrPlan::new(n_frames);
    let zero = || [vec![0.0; max_lag + 1], vec![0.0; max_lag + 1], vec![0.0; max_lag + 1], vec![0.0; max_lag + 1]];
    // The four sums per lag, by name rather than bare index (review 2026-12-09 E4-13):
    // intermittent numerator / denominator, continuous numerator / denominator
    const NUM_I: usize = 0;
    const DEN_I: usize = 1;
    const NUM_C: usize = 2;
    const DEN_C: usize = 3;
    let [mut num_i, den_i, num_c, den_c] = series.par_iter()
        .map_init(|| (plan.worker(), vec![0.0; n_frames]), |(ac, x), (h, hf)| {
            let mut out = zero();
            for (xt, &b) in x.iter_mut().zip(h) { *xt = if b { 1.0 } else { 0.0 }; }
            ac.sums(x, &mut out[NUM_I]);
            // Denominators: of the origins t <= N-1-m that lag m can use, how many are bonded
            for (bonded, den) in [(h, DEN_I), (hf, DEN_C)] {
                let mut acc: f64 = bonded.iter().filter(|&&b| b).count() as f64;
                for m in 0..=max_lag {
                    if m > 0 && bonded[n_frames - m] { acc -= 1.0; }
                    out[den][m] = acc;
                }
            }
            let mut t = 0;
            while t < n_frames {
                if !hf[t] { t += 1; continue; }
                let a = t;
                while t < n_frames && hf[t] { t += 1; }
                let len = t - a;
                for (m, v) in out[NUM_C].iter_mut().take(len.min(max_lag + 1)).enumerate() {
                    *v += (len - m) as f64;
                }
            }
            out
        })
        // A rayon reduce, not `util::par_map_in_order` (review 2026-10-30 A2-L11): the sums are
        // order-free here. num_c / den_* add integers (exact in f64), and num_i, the one FFT sum
        // with rounding, is rounded to an integer in `ratio` before use
        .reduce(zero, |mut a, b| {
            for (aa, bb) in a.iter_mut().zip(&b) {
                for (x, y) in aa.iter_mut().zip(bb) { *x += y; }
            }
            a
        });
    // The FFT sum carries rounding; the correlation of a 0/1 series is a whole number. Rounded
    // here, not by a bool argument of ratio (review 2026-12-09 E4-14)
    num_i.iter_mut().for_each(|v| *v = v.round());
    let ratio = |n: &[f64], d: &[f64]| -> Vec<f64> {
        n.iter().zip(d).map(|(&a, &b)| if b < 0.5 { f64::NAN } else { a / b }).collect()
    };
    let c_int_raw = ratio(&num_i, &den_i);
    let (c_int, c_int_tail, warnings) = tail_corrected(&c_int_raw);
    let s_cont = ratio(&num_c, &den_c);

    // 事件：补缺口后的 h 上逐帧计数
    let mut n_bonds = vec![0.0; n_frames];
    let mut formed = vec![0.0; n_frames];
    let mut broken = vec![0.0; n_frames];
    for (_, hf) in &series {
        for k in 0..n_frames {
            if hf[k] { n_bonds[k] += 1.0; }
            if k > 0 && hf[k] && !hf[k - 1] { formed[k] += 1.0; }
            if k > 0 && !hf[k] && hf[k - 1] { broken[k] += 1.0; }
        }
    }
    // 第 0 帧没有「上一帧」：形成/断裂无定义，给 NaN 而不是 0
    formed[0] = f64::NAN;
    broken[0] = f64::NAN;

    Ok(BondLifeResult {
        time: (0..=max_lag).map(|m| m as f64 * params.dt).collect(),
        c_int, c_int_raw, c_int_tail, warnings, s_cont,
        frame_time: (0..n_frames).map(|k| k as f64 * params.dt).collect(),
        n_bonds, formed, broken,
        n_frames,
        n_centers: centers.len(),
        n_candidates: candidates.len(),
        min_origins: n_frames - max_lag,
        params: params.clone(),
    })
}

// ─── 输出函数 ────────────────────────────────────────────────────────────────

impl BondLifeResult {
    /// Two tables: `bondlife` (`time, c_int, c_int_raw, s_cont`) and `events`
    /// (`time, n_bonds, formed, broken`, one row per frame).
    pub fn to_tables(&self) -> Vec<(String, Table)> {
        let mut c = Table::new();
        c.push_num("time", self.time.clone())
            .push_num("c_int", self.c_int.clone())
            .push_num("c_int_raw", self.c_int_raw.clone())
            .push_num("s_cont", self.s_cont.clone());
        // Counts are integers (`465`, not `4.650000e2`); NaN at frame 0 is an empty field
        let ints = |v: &[f64]| -> Vec<String> {
            v.iter().map(|x| if x.is_nan() { String::new() } else { x.to_string() }).collect()
        };
        let mut e = Table::new();
        e.push_num("time", self.frame_time.clone())
            .push_text("n_bonds", ints(&self.n_bonds))
            .push_text("formed", ints(&self.formed))
            .push_text("broken", ints(&self.broken));
        vec![("bondlife".to_string(), c), ("events".to_string(), e)]
    }

    /// `(integral_to, [tau_int_integral, tau_int_1e, tau_cont_integral, tau_cont_1e])`:
    /// the last lag the integrals reach \[frames\] and the lifetimes \[fs\] — see `lifetimes`.
    /// One `integral_to` serves both: a lag has an origin with the gap-filled bond exactly when
    /// it has one with the raw bond (a filled frame always has a raw bonded frame before it),
    /// so C_I and S_C are NaN at the same lags. The tail-corrected `c_int` is NaN at those lags
    /// too, or throughout when it has no tail (see `tail_corrected`): then the C_I lifetimes are empty.
    pub fn taus(&self) -> (usize, [f64; 4]) {
        let (ci, to, c1) = lifetimes(&self.s_cont, self.params.dt);
        let (ii, i1) = if self.c_int[0].is_nan() {
            (f64::NAN, f64::NAN)
        } else {
            let (ii, _, i1) = lifetimes(&self.c_int, self.params.dt);
            (ii, i1)
        };
        (to, [ii, i1, ci, c1])
    }

    /// Mean number of bonds per frame.
    pub fn mean_bonds(&self) -> f64 {
        self.n_bonds.iter().sum::<f64>() / self.n_frames as f64
    }

    /// Parameter block for the comment header above the data (batch-shared values only).
    pub fn meta_lines(&self) -> Vec<String> {
        let p = &self.params;
        vec![
            format!("center       = {}", p.center),
            format!("neighbor     = {}", p.neighbor),
            format!("r_bond       = {} Ang  (a free pair bonds at r <= r_bond)", p.r_bond),
            format!("r_break      = {} Ang  (a bonded pair stays bonded while r <= r_break)",
                p.r_break.unwrap_or(p.r_bond)),
            format!("intermittency = {} frames  (breaks this short are filled; s_cont and events only)",
                p.intermittency),
            super::correlate::lag_meta_line("max lag      ", p.max_lag),
            format!("dt           = {} fs", p.dt),
            "c_int_raw    = sum h(t)h(t+m) / sum h(t), all origins (Luzar-Chandler, intermittent)".to_string(),
            "c_int        = (c_int_raw - tail) / (1 - tail), tail = mean c_int_raw over the second half \
             of the lag axis (gmx hbond -ac; tail per input in [inputs] c_int_tail)".to_string(),
            "s_cont       = bonded at every frame of [t, t+m] / bonded at t (Rapaport, continuous)".to_string(),
            "tau_int_* from c_int (tail-corrected), tau_cont_* from s_cont: *_integral = trapezoidal \
             integral to integral_to (in [inputs]); *_1e = first crossing of 1/e".to_string(),
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ferro_core::{Atom, Cell, Frame};
    use nalgebra::Vector3;

    #[test]
    fn default_leaves_the_pair_and_r_bond_to_the_caller() {
        // Required on the CLI, so the Default names no pair and no cutoff (review 2026-11-06 D3)
        let e = BondLifeParams { dt: 1.0, ..Default::default() }.validate().unwrap_err().to_string();
        assert!(e.contains("center is required"), "{e}");
        let p = BondLifeParams { dt: 1.0, center: "Si".into(), neighbor: "O".into(), ..Default::default() };
        let e = p.validate().unwrap_err().to_string();
        assert!(e.contains("r-bond") && e.contains("NaN"), "{e}");
    }

    /// n_o 组 Si–O，第 k 组的键长在第 t 帧为 `r(t, k)`（沿 x）。各组沿 y 相隔 6 Å，
    /// 跨组距离恒 > 6 Å，不会成为候选
    fn traj_from(n: usize, n_o: usize, r: impl Fn(usize, usize) -> f64) -> Trajectory {
        let cell = Cell::from_lengths_angles(40.0, 40.0, 40.0, 90.0, 90.0, 90.0).unwrap();
        let mut traj = Trajectory::new();
        for t in 0..n {
            let mut f = Frame::with_cell(cell.clone(), [true; 3]);
            for k in 0..n_o {
                let y = 5.0 + 6.0 * k as f64;
                f.add_atom(Atom::new("Si", Vector3::new(20.0, y, 20.0)));
                f.add_atom(Atom::new("O", Vector3::new(20.0 + r(t, k), y, 20.0)));
            }
            traj.add_frame(f);
        }
        traj
    }

    fn params() -> BondLifeParams {
        BondLifeParams { center: "Si".into(), neighbor: "O".into(), r_bond: 2.0, dt: 1.0, ..Default::default() }
    }

    /// 暴力参考：逐原点逐 lag 直接数
    fn brute(h: &[Vec<bool>], max_lag: usize, continuous: bool) -> Vec<f64> {
        let n = h[0].len();
        (0..=max_lag).map(|m| {
            let (mut num, mut den) = (0.0, 0.0);
            for s in h {
                for t in 0..n - m {
                    if !s[t] { continue; }
                    den += 1.0;
                    let ok = if continuous { (t..=t + m).all(|u| s[u]) } else { s[t + m] };
                    if ok { num += 1.0; }
                }
            }
            if den == 0.0 { f64::NAN } else { num / den }
        }).collect()
    }

    /// 伪随机但可复现
    fn jitter(k: usize) -> f64 {
        ((k as f64 * 12.9898).sin() * 43758.5453).fract() - 0.5
    }

    #[test]
    fn test_both_functions_match_brute_force() {
        // 3 个 O 在 2.0 Å 阈值附近乱跳：间歇、连续两种都与逐原点直接计数一致
        let (n, no) = (40, 3);
        let traj = traj_from(n, no, |t, k| 2.0 + 0.6 * jitter(7 * t + 13 * k));
        let r = calc_bondlife(&traj, &BondLifeParams { max_lag: Some(39), ..params() }).unwrap();
        let h: Vec<Vec<bool>> = (0..no)
            .map(|k| (0..n).map(|t| 2.0 + 0.6 * jitter(7 * t + 13 * k) <= 2.0).collect()).collect();
        for (m, (&ci, &sc)) in r.c_int_raw.iter().zip(&r.s_cont).enumerate() {
            let (wi, wc) = (brute(&h, 39, false)[m], brute(&h, 39, true)[m]);
            assert!((ci - wi).abs() < 1e-12 || (ci.is_nan() && wi.is_nan()), "C_I lag {m}: {ci} vs {wi}");
            assert!((sc - wc).abs() < 1e-12 || (sc.is_nan() && wc.is_nan()), "S_C lag {m}: {sc} vs {wc}");
        }
    }

    #[test]
    fn test_permanent_bond_is_one() {
        // 20 frames: max lag 10, six lags in the second half, enough for a tail
        let traj = traj_from(20, 1, |_, _| 1.6);
        let r = calc_bondlife(&traj, &params()).unwrap();
        assert!(r.c_int_raw.iter().chain(&r.s_cont).all(|&v| (v - 1.0).abs() < 1e-12));
        // A bond that never breaks does not fall to 1/e within the lag axis: the crossing
        // stays empty, not extrapolated
        assert!(lifetimes(&r.s_cont, 1.0).2.is_nan());
        // Its tail is 1: nothing decorrelates, so the corrected C_I and its lifetimes are empty
        assert_eq!(r.c_int_tail, 1.0);
        assert!(r.c_int.iter().all(|v| v.is_nan()));
        let (_, [ii, i1, ..]) = r.taus();
        assert!(ii.is_nan() && i1.is_nan());
        assert!(r.warnings.len() == 1 && r.warnings[0].contains("tail of C_I = 1"), "{:?}", r.warnings);
    }

    /// Review of the D4-1 fix: a second half of the lag axis with fewer than four values has no
    /// tail to take; with one value the correction used to set c_int there to 0, no warning
    #[test]
    fn too_short_a_lag_axis_has_no_tail() {
        let traj = traj_from(40, 3, |t, k| 2.0 + 0.6 * jitter(7 * t + 13 * k));
        let r = calc_bondlife(&traj, &BondLifeParams { max_lag: Some(1), ..params() }).unwrap();
        assert!(r.c_int.iter().all(|v| v.is_nan()) && r.c_int_tail.is_nan(), "{:?}", r.c_int);
        assert!(r.c_int_raw.iter().all(|v| !v.is_nan()));
        assert!(r.warnings.len() == 1 && r.warnings[0].contains("1 lag(s)"), "{:?}", r.warnings);
        let (_, [ii, i1, ..]) = r.taus();
        assert!(ii.is_nan() && i1.is_nan());
    }

    /// Review 2026-11-22 D4-1: two-state Markov bonds (break with probability a per frame,
    /// re-form with b) have C_I(m) = p + (1 − p)·λ^m, λ = 1 − a − b, a plateau at
    /// p = b / (a + b), and its integral grew linearly with --max-lag. Tail-corrected, C_I is
    /// λ^m whatever the lag axis, its trapezoidal integral (1 + λ) / (2(1 − λ))
    #[test]
    fn test_tail_corrected_lifetime_does_not_grow_with_max_lag() {
        let (n, pairs, a, b) = (6000, 40, 0.03, 0.02);
        let mut state = 0x2545_F491_4F6C_DD1Du64;
        let mut u = || {
            state ^= state << 13; state ^= state >> 7; state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut h = vec![vec![false; pairs]; n];
        for k in 0..pairs {
            let mut on = u() < 0.4;
            for row in h.iter_mut() {
                row[k] = on;
                let x = u();
                on = if on { x >= a } else { x < b };
            }
        }
        let traj = traj_from(n, pairs, |t, k| if h[t][k] { 1.6 } else { 2.5 });
        let want = (1.0 + 0.95) / (2.0 * 0.05);
        for max_lag in [200, 1000, 2000] {
            let r = calc_bondlife(&traj, &BondLifeParams { max_lag: Some(max_lag), ..params() }).unwrap();
            let (_, [ii, ..]) = r.taus();
            assert!((ii - want).abs() < 0.25 * want, "max_lag {max_lag}: tau_int_integral {ii}, want {want}");
            assert!((r.c_int_tail - 0.4).abs() < 0.05, "max_lag {max_lag}: tail {}", r.c_int_tail);
        }
    }

    #[test]
    fn test_intermittent_counts_reformed_continuous_does_not() {
        // 键：成、成、断、成、成 —— lag 3 从 t=0 到 t=3 两端都成键：间歇算存活，连续不算
        let d = [1.8, 1.8, 2.5, 1.8, 1.8, 1.8, 1.8, 1.8];
        let traj = traj_from(8, 1, |t, _| d[t]);
        let r = calc_bondlife(&traj, &BondLifeParams { max_lag: Some(3), ..params() }).unwrap();
        // 间歇 lag 3：原点 t∈{0,1,3,4}（t≤4 且成键），两端成键的是 0→3、1→4、3→6、4→7 → 4/4
        assert!((r.c_int_raw[3] - 1.0).abs() < 1e-12, "C_I(3) = {}", r.c_int_raw[3]);
        // 连续 lag 3：只有 t=3、4 的 [t, t+3] 全程成键 → 2/4
        assert!((r.s_cont[3] - 0.5).abs() < 1e-12, "S_C(3) = {}", r.s_cont[3]);
    }

    #[test]
    fn test_hysteresis_suppresses_flicker() {
        // 在 1.9 ↔ 2.1 之间抖动：单阈值 2.0 会反复断连；r_break = 2.3 时一直成键
        let traj = traj_from(10, 1, |t, _| if t % 2 == 0 { 1.9 } else { 2.1 });
        let single = calc_bondlife(&traj, &params()).unwrap();
        let hyst = calc_bondlife(&traj, &BondLifeParams { r_break: Some(2.3), ..params() }).unwrap();
        assert!(single.formed.iter().skip(1).sum::<f64>() > 0.0);
        assert_eq!(hyst.formed.iter().skip(1).sum::<f64>(), 0.0);
        assert!(hyst.s_cont.iter().all(|&v| (v - 1.0).abs() < 1e-12));
    }

    #[test]
    fn test_hysteresis_needs_r_bond_to_form() {
        // 起始在 2.1（介于 r_bond 与 r_break 之间）：未成键的对要到 r_bond 以内才成键
        let d = [2.1, 2.1, 1.9, 2.1, 2.4];
        let h = existence(&d, 2.0, 2.3);
        assert_eq!(h, vec![false, false, true, true, false]);
    }

    #[test]
    fn test_fill_gaps_boundaries() {
        let mut h = vec![true, false, false, true, false, false, false, true, false];
        fill_gaps(&mut h, 2);
        // 2 帧缺口补上；3 帧不补；末尾缺口通向轨迹尽头，不补
        assert_eq!(h, vec![true, true, true, true, false, false, false, true, false]);
        let mut lead = vec![false, true];
        fill_gaps(&mut lead, 5);
        assert_eq!(lead, vec![false, true], "开头的缺口不知道从何时开始，不补");
    }

    #[test]
    fn test_intermittency_changes_only_continuous() {
        let d = [1.8, 1.8, 2.5, 1.8, 1.8, 1.8, 1.8, 1.8];
        let traj = traj_from(8, 1, |t, _| d[t]);
        let r = calc_bondlife(&traj, &BondLifeParams { max_lag: Some(3), intermittency: 1, ..params() }).unwrap();
        assert!((r.s_cont[3] - 1.0).abs() < 1e-12, "补上 1 帧缺口后连续型应全程存活");
        assert!((r.c_int_raw[3] - 1.0).abs() < 1e-12);
        assert!(r.formed[1..].iter().all(|&v| v == 0.0), "补缺口后没有断后重连事件");
    }

    #[test]
    fn test_events_conserve_bond_count() {
        let traj = traj_from(30, 4, |t, k| 2.0 + 0.8 * jitter(3 * t + 5 * k + 1));
        let r = calc_bondlife(&traj, &params()).unwrap();
        assert!(r.formed[0].is_nan() && r.broken[0].is_nan());
        for k in 1..30 {
            assert_eq!(r.n_bonds[k], r.n_bonds[k - 1] + r.formed[k] - r.broken[k], "frame {k}");
        }
    }

    #[test]
    fn test_same_element_counts_each_pair_once() {
        let cell = Cell::from_lengths_angles(20.0, 20.0, 20.0, 90.0, 90.0, 90.0).unwrap();
        let mut traj = Trajectory::new();
        for _ in 0..4 {
            let mut f = Frame::with_cell(cell.clone(), [true; 3]);
            f.add_atom(Atom::new("O", Vector3::new(5.0, 5.0, 5.0)));
            f.add_atom(Atom::new("O", Vector3::new(7.0, 5.0, 5.0)));
            traj.add_frame(f);
        }
        let r = calc_bondlife(&traj, &BondLifeParams {
            center: "O".into(), neighbor: "O".into(), r_bond: 3.0, dt: 1.0, ..Default::default()
        }).unwrap();
        assert_eq!(r.n_candidates, 1);
        assert_eq!(r.n_bonds[0], 1.0);
    }

    #[test]
    fn test_minimum_image_across_the_box() {
        // Si 在 0.5，O 在 39.0：盒长 40 下相距 1.5 Å
        let cell = Cell::from_lengths_angles(40.0, 40.0, 40.0, 90.0, 90.0, 90.0).unwrap();
        let mut traj = Trajectory::new();
        for _ in 0..3 {
            let mut f = Frame::with_cell(cell.clone(), [true; 3]);
            f.add_atom(Atom::new("Si", Vector3::new(0.5, 1.0, 1.0)));
            f.add_atom(Atom::new("O", Vector3::new(39.0, 1.0, 1.0)));
            traj.add_frame(f);
        }
        assert_eq!(calc_bondlife(&traj, &params()).unwrap().n_candidates, 1);
    }

    #[test]
    fn test_lifetimes() {
        // C = e^{-m/4}, dt = 1: the 1/e crossing is at m = 4 (linear interpolation is off a little)
        let c: Vec<f64> = (0..20).map(|m| (-(m as f64) / 4.0).exp()).collect();
        let (_, _, t1e) = lifetimes(&c, 1.0);
        assert!((t1e - 4.0).abs() < 0.1, "{t1e}");
    }

    /// Review 2026-11-13 C3-2: lags without an origin are NaN, and the integral used to be
    /// the running integral's last value, NaN as soon as the longest lag had none.
    #[test]
    fn the_integral_ends_at_the_last_lag_with_a_value() {
        let c = [1.0, 0.8, f64::NAN, 0.4, f64::NAN, f64::NAN];
        let (integral, to, _) = lifetimes(&c, 2.0);
        // trapezoids over 0-1 and 1-3, the NaN at lag 2 bridged as cumulative_trapezoid does
        assert!((integral - (0.5 * 2.0 * 1.8 + 0.5 * 4.0 * 1.2)).abs() < 1e-12, "{integral}");
        assert_eq!(to, 3, "integrated up to lag 3");
        let (full, full_to, _) = lifetimes(&[1.0, 0.5], 1.0);
        assert!((full - 0.75).abs() < 1e-12 && full_to == 1);
    }

    /// End to end for C3-2: the bond forms only after frame N-1-max_lag, so the longest lags
    /// have no origin with it and are NaN in both functions.
    #[test]
    fn late_bonds_integrate_up_to_the_last_lag_with_an_origin() {
        // 10 frames, bonded from frame 7: lag m has origins t <= 9 - m, a bonded one for m <= 2
        let traj = traj_from(10, 1, |t, _| if t >= 7 { 1.6 } else { 3.0 });
        let r = calc_bondlife(&traj, &BondLifeParams { max_lag: Some(5), ..params() }).unwrap();
        assert!(r.c_int_raw[3..].iter().chain(&r.s_cont[3..]).all(|v| v.is_nan()), "{:?}", r.c_int_raw);
        let (to, [ii, _, ci, _]) = r.taus();
        assert_eq!(to, 2, "integral stops before max_lag = 5");
        assert!((ci - 2.0).abs() < 1e-12, "{ci}");
        // The second half of the lag axis has no value, so C_I has no tail to take (D4-1)
        assert!(ii.is_nan() && r.c_int_tail.is_nan() && r.warnings.len() == 1, "{ii} {:?}", r.warnings);
    }

    #[test]
    fn test_bad_thresholds_and_no_pair() {
        let traj = traj_from(4, 1, |_, _| 3.0);
        // The parameter is named as the CLI spells it (review 2026-11-06 A4-13)
        let err = calc_bondlife(&traj, &params()).unwrap_err().to_string();
        assert!(err.contains("no Si-O pair within r-bond = "), "{err}");
        assert!(calc_bondlife(&traj, &BondLifeParams { r_break: Some(1.0), ..params() }).is_err());
        // Review 2026-12-10 F4-G4: like r-bond, r-break is finite
        let err = BondLifeParams { r_break: Some(f64::INFINITY), ..params() }.validate().unwrap_err().to_string();
        assert!(err.contains("r-break (inf) must be finite"), "{err}");
    }

    #[test]
    fn test_tables() {
        let traj = traj_from(6, 1, |_, _| 1.6);
        let r = calc_bondlife(&traj, &params()).unwrap();
        let t = r.to_tables();
        assert_eq!(t[0].1.names(), vec!["time", "c_int", "c_int_raw", "s_cont"]);
        assert_eq!(t[1].0, "events");
        assert_eq!(t[1].1.names(), vec!["time", "n_bonds", "formed", "broken"]);
        assert_eq!(t[1].1.n_rows(), 6);
        // Counts are integers, frame 0 has no formed / broken (review 2026-11-13 C5-13)
        let e = &t[1].1;
        assert_eq!(e.column("n_bonds").unwrap().cell(0), "1");
        assert_eq!(e.column("formed").unwrap().cell(0), "");
        assert_eq!(e.column("broken").unwrap().cell(1), "0");
    }
}
