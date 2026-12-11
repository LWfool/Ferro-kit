//! FFT autocorrelation shared by the time-correlation analyses.
//!
//! `Σ_t x[t]·x[t+m]` over every time origin in `O(N log N)` (Wiener–Khinchin):
//! zero-pad to at least `2N` so the circular correlation of the FFT equals the
//! linear one, transform, take `|X|²`, transform back.
//!
//! Used by `msd`, `vacf`, `rotcorr` and `bondlife`.

use std::sync::Arc;

use rustfft::num_complex::Complex;
use rustfft::{Fft, FftPlanner};

/// A planned forward/inverse transform pair for series of one length.
///
/// Planning is the expensive part and the plans are `Send + Sync`, so plan once
/// with [`AutocorrPlan::new`] and give each worker thread its own
/// [`Autocorr`] (scratch buffers) via [`AutocorrPlan::worker`].
#[derive(Clone)]
pub struct AutocorrPlan {
    n: usize,
    len: usize,
    fwd: Arc<dyn Fft<f64>>,
    inv: Arc<dyn Fft<f64>>,
}

impl AutocorrPlan {
    /// Plans transforms for series of length `n`.
    pub fn new(n: usize) -> Self {
        // ≥ 2N 才能让循环相关不回卷；取 2 的幂让 rustfft 走最快的基数
        let len = (2 * n).next_power_of_two();
        let mut planner = FftPlanner::new();
        AutocorrPlan {
            n,
            len,
            fwd: planner.plan_fft_forward(len),
            inv: planner.plan_fft_inverse(len),
        }
    }

    /// Scratch buffers for one thread.
    pub fn worker(&self) -> Autocorr {
        let scratch = self.fwd.get_inplace_scratch_len().max(self.inv.get_inplace_scratch_len());
        Autocorr {
            plan: self.clone(),
            buf: vec![Complex::new(0.0, 0.0); self.len],
            scratch: vec![Complex::new(0.0, 0.0); scratch],
        }
    }
}

/// One thread's view of an [`AutocorrPlan`].
pub struct Autocorr {
    plan: AutocorrPlan,
    buf: Vec<Complex<f64>>,
    scratch: Vec<Complex<f64>>,
}

impl Autocorr {
    /// Writes `out[m] = Σ_{t=0}^{N-1-m} x[t]·x[t+m]` for `m < out.len()` —
    /// the **sum** over origins, not the mean; divide by `N − m` for that.
    pub fn sums(&mut self, x: &[f64], out: &mut [f64]) {
        let p = &self.plan;
        assert_eq!(x.len(), p.n, "series length differs from the planned length");
        assert!(out.len() <= p.n, "lag beyond the series length");
        for (b, &v) in self.buf.iter_mut().zip(x) {
            *b = Complex::new(v, 0.0);
        }
        for b in &mut self.buf[p.n..] {
            *b = Complex::new(0.0, 0.0);
        }
        p.fwd.process_with_scratch(&mut self.buf, &mut self.scratch);
        for b in &mut self.buf {
            *b = Complex::new(b.norm_sqr(), 0.0);
        }
        p.inv.process_with_scratch(&mut self.buf, &mut self.scratch);
        // rustfft 不归一化：正反变换一轮放大 len 倍
        let inv_len = 1.0 / p.len as f64;
        for (o, b) in out.iter_mut().zip(&self.buf) {
            *o = b.re * inv_len;
        }
    }
}

/// The longest lag to output: `max_lag`, or `n_frames / 2` when `None` (the
/// default of GROMACS `-acflen`). Must lie in `1 ..= n_frames − 1`.
///
/// `name` is the option the error names: `max-lag` for the correlation functions,
/// `tau` for vanhove, whose single lag follows the same rule.
pub fn resolve_max_lag(name: &str, n_frames: usize, max_lag: Option<usize>) -> ferro_core::Result<usize> {
    if n_frames < 2 {
        return Err(ferro_core::ChemError(
            "trajectory requires at least 2 frames".into()));
    }
    let m = max_lag.unwrap_or(n_frames / 2);
    if m == 0 || m >= n_frames {
        return Err(ferro_core::ChemError(format!(
            "{name} must be within 1..={} for {n_frames} frames, got {m}", n_frames - 1)));
    }
    Ok(m)
}

/// The file-header line of the lag `key` (padded to its block's alignment): the lag as given,
/// or the [`resolve_max_lag`] default, which differs per input and is listed in `[inputs]`.
/// One wording for msd, vacf, rotcorr, bondlife and vanhove (review 2026-12-09 E4-4).
pub(crate) fn lag_meta_line(key: &str, lag: Option<usize>) -> String {
    match lag {
        Some(m) => format!("{key}= {m} frames"),
        None => format!("{key}= half of each input's frames (see [inputs])"),
    }
}

/// The file-header line of the element selection `key` (padded as for [`lag_meta_line`]):
/// the elements tracked, or `all`. One wording for msd, vacf and vanhove (review 2026-12-10 F4-5).
pub(crate) fn elements_meta_line(key: &str, elements: Option<&[String]>) -> String {
    match elements {
        Some(els) => format!("{key}= {}", els.join(" ")),
        None => format!("{key}= all"),
    }
}

/// The entry checks every time-correlation analysis makes, in one order so that a bad
/// input gets the same first error from each: frame steps in order, the same atoms in
/// every frame, then the lag (`lag_name` is the option the error names; at least 2
/// frames). Returns `(n_frames, lag)`; each analysis still validates its own parameters
/// first (review 2026-12-09 E4-1: vanhove had drifted to checking tau before the atoms).
pub(crate) fn time_series_entry(
    traj: &ferro_core::Trajectory,
    lag_name: &str,
    lag: Option<usize>,
) -> ferro_core::Result<(usize, usize)> {
    crate::check::frame_spacing(traj)?;
    crate::check::same_atoms(traj)?;
    let n_frames = traj.n_frames();
    Ok((n_frames, resolve_max_lag(lag_name, n_frames, lag)?))
}

/// Running trapezoidal integral: `out[0] = 0`,
/// `out[m] = out[m−1] + dt·(y[m−1] + y[m])/2`.
///
/// The rule GROMACS (`print_and_integrate`) and MDAnalysis transport-analysis
/// (`scipy.integrate.trapezoid`) use for correlation integrals. The running form
/// shows where the integral levels off.
///
/// A NaN point (a rotcorr lag with no valid pair) is a gap: its own integral is NaN,
/// and one trapezoid spans it between the valid points on either side. Summed through,
/// it made every later integral NaN (review R3-2).
pub fn cumulative_trapezoid(y: &[f64], dt: f64) -> Vec<f64> {
    let mut out = Vec::with_capacity(y.len());
    let mut acc = 0.0;
    let mut last: Option<(usize, f64)> = None;
    for (m, &v) in y.iter().enumerate() {
        if v.is_nan() {
            out.push(f64::NAN);
            continue;
        }
        if let Some((k, u)) = last {
            acc += 0.5 * dt * (m - k) as f64 * (u + v);
        }
        last = Some((m, v));
        out.push(acc);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cumulative_trapezoid_exact_on_lines() {
        // 梯形法对直线精确：∫₀ᵗ (2 + 3τ) dτ = 2t + 1.5t²
        let dt = 0.5;
        let y: Vec<f64> = (0..9).map(|m| 2.0 + 3.0 * m as f64 * dt).collect();
        for (m, v) in cumulative_trapezoid(&y, dt).iter().enumerate() {
            let t = m as f64 * dt;
            assert!((v - (2.0 * t + 1.5 * t * t)).abs() < 1e-12, "m={m}: {v}");
        }
    }

    #[test]
    fn test_sums_match_direct_correlation() {
        // 非 2 的幂长度 + 非平凡数据，与 O(N²) 直接求和逐点比
        let n = 37;
        let x: Vec<f64> = (0..n).map(|i| ((i * 7 % 11) as f64 - 5.0) * 0.3 + (i as f64).sin()).collect();
        let mut out = vec![0.0; n];
        AutocorrPlan::new(n).worker().sums(&x, &mut out);
        for m in 0..n {
            let direct: f64 = (0..n - m).map(|t| x[t] * x[t + m]).sum();
            assert!((out[m] - direct).abs() < 1e-10, "lag {m}: fft {} vs direct {direct}", out[m]);
        }
    }

    #[test]
    fn test_worker_reusable_across_series() {
        // 同一 worker 连续处理两条序列，缓冲区残留不得串到第二条
        let plan = AutocorrPlan::new(4);
        let mut w = plan.worker();
        let mut a = vec![0.0; 4];
        w.sums(&[9.0, 9.0, 9.0, 9.0], &mut a);
        let mut b = vec![0.0; 4];
        w.sums(&[1.0, 0.0, 0.0, 0.0], &mut b);
        assert!((b[0] - 1.0).abs() < 1e-12 && b[1..].iter().all(|v| v.abs() < 1e-12), "{b:?}");
    }
}
