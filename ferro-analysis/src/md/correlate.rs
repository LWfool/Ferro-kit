//! FFT autocorrelation shared by the time-correlation analyses.
//!
//! `Σ_t x[t]·x[t+m]` over every time origin in `O(N log N)` (Wiener–Khinchin):
//! zero-pad to at least `2N` so the circular correlation of the FFT equals the
//! linear one, transform, take `|X|²`, transform back.
//!
//! Used by `msd`, `vacf`, `rotcorr` and `bondlife`.
//!
//! Also [`TrackedFrames`], the frames all five time-correlation analyses (these four
//! and `vanhove`) keep when the CLI reads a trajectory one frame at a time.

use std::sync::Arc;

use ferro_core::{Atom, ChemError, Frame, Trajectory, TrajectoryMetadata};
use nalgebra::Vector3;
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

/// The frames a time-correlation analysis needs, collected one at a time: only the atoms
/// of `elements` (`None` = all), each frame keeping its positions, cell, periodicity and
/// step, and its velocities only when asked. Forces, charges and the frame's other values
/// are dropped. The trajectory it gives is what `calc_msd` and the others take: they follow
/// every atom across all frames, so the series must be held, but not the atoms nor the
/// arrays they do not use (review 2026-12-10 F8-1, D2 step 3).
///
/// Atoms are picked on frame 0, in index order, so the analyses' own selection on the
/// result picks the same atoms in the same order and the output is the same as from the
/// whole trajectory. Labels are dropped too: they may change from frame to frame (a
/// trajectory `net` exported), and the kept frames share frame 0's table.
///
/// The errors are those of the analysis on the whole trajectory, in its order. An element
/// of `elements` with no atom keeps nothing rather than failing here: the analysis then
/// reports it with the wording and at the point it always has. Every frame is checked
/// against frame 0, since frames picked by frame 0's indices would hide a frame with other
/// atoms; a mismatch is reported by [`Self::finish`], after the file has been read through
/// (a later parse error comes first, as from a whole read) and after the step spacing,
/// which `time_series_entry` checks first.
pub struct TrackedFrames {
    elements: Option<Vec<String>>,
    velocities: bool,
    /// Frame 0 as read, which every later frame is checked against
    first: Option<Frame>,
    /// The kept atoms' indices in a frame as read
    keep: Vec<usize>,
    /// The kept atoms' site table, which every collected frame shares
    sites: Frame,
    frames: Vec<Frame>,
    /// Every frame's step number, kept on after a mismatch for the spacing check
    steps: Vec<Option<i64>>,
    /// The first frame whose atoms differ from frame 0's; no frame is kept after it
    mismatch: Option<ChemError>,
}

impl TrackedFrames {
    pub fn new(elements: Option<&[String]>, velocities: bool) -> Self {
        TrackedFrames {
            elements: elements.map(<[String]>::to_vec),
            velocities,
            first: None,
            keep: Vec::new(),
            sites: Frame::new(),
            frames: Vec::new(),
            steps: Vec::new(),
            mismatch: None,
        }
    }

    /// Adds the next frames of the trajectory, in order. After an error the collection is
    /// not to be used further.
    pub fn push(&mut self, frames: &[Frame]) -> ferro_core::Result<()> {
        for frame in frames {
            let k = self.steps.len();
            self.steps.push(frame.step);
            if self.mismatch.is_some() {
                continue;
            }
            match &self.first {
                None => {
                    self.keep = frame.atoms().enumerate()
                        .filter(|(_, a)| self.elements.as_ref().is_none_or(|els| els.iter().any(|e| e == a.element)))
                        .map(|(i, _)| i)
                        .collect();
                    for &i in &self.keep {
                        self.sites.add_atom(Atom { charge: None, label: None, ..frame.atom(i).to_atom() });
                    }
                    self.first = Some(frame.clone());
                }
                Some(first) => if let Err(e) = frame.check_same_atoms_as(first, k) {
                    // finish reports it; the frames kept so far are of no further use
                    self.mismatch = Some(crate::check::follows_by_index(e));
                    self.frames = Vec::new();
                    continue;
                },
            }
            let pick = |v: &[Vector3<f64>]| self.keep.iter().map(|&i| v[i]).collect::<Vec<_>>();
            let mut kept = Frame::on_sites_of(&self.sites, pick(frame.positions()))?;
            kept.cell = frame.cell.clone();
            kept.pbc = frame.pbc;
            kept.step = frame.step;
            if self.velocities {
                kept.set_velocities(frame.velocities().map(pick))?;
            }
            self.frames.push(kept);
        }
        Ok(())
    }

    /// The collected trajectory, with the metadata of the one read; or the error of a frame
    /// whose atoms differ from frame 0's, unless the step spacing fails first.
    pub fn finish(self, metadata: TrajectoryMetadata) -> ferro_core::Result<Trajectory> {
        if let Some(e) = self.mismatch {
            crate::check::step_spacing(&self.steps)?;
            return Err(e);
        }
        Ok(Trajectory { frames: self.frames, metadata })
    }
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

    use crate::{MsdParams, VacfParams, calc_msd, calc_vacf};
    use ferro_core::Cell;

    /// Six frames of Fe, Na, O, Fe, O at steps 0, 10, …, with a charge on atom 0, labels that
    /// change from frame to frame, forces and velocities: everything `TrackedFrames` must
    /// keep or drop.
    fn whole() -> Trajectory {
        let cell = Cell::from_lengths_angles(8.0, 8.0, 8.0, 90.0, 90.0, 90.0).unwrap();
        let mut traj = Trajectory::new();
        for k in 0..6 {
            let mut frame = Frame::with_cell(cell.clone(), [true; 3]);
            for (j, el) in ["Fe", "Na", "O", "Fe", "O"].into_iter().enumerate() {
                let x = (k * 7 + j * 3) as f64 * 0.37 % 8.0;
                let charge = (j == 0).then_some(0.5);
                let label = Some(format!("{el}{k}"));
                frame.add_atom(Atom { charge, label, ..Atom::new(el, Vector3::new(x, 0.1 * j as f64, 0.3 * k as f64)) });
            }
            let v = (0..5).map(|j| Vector3::new(j as f64, k as f64, 1.0)).collect::<Vec<_>>();
            frame.set_forces(Some(v.clone())).unwrap();
            frame.set_velocities(Some(v)).unwrap();
            frame.step = Some(10 * k as i64);
            traj.add_frame(frame);
        }
        traj
    }

    /// The whole trajectory through `TrackedFrames`, pushed in chunks of four frames
    fn tracked(traj: &Trajectory, elements: Option<&[String]>, velocities: bool) -> ferro_core::Result<Trajectory> {
        let mut kept = TrackedFrames::new(elements, velocities);
        for chunk in traj.frames.chunks(4) {
            kept.push(chunk)?;
        }
        kept.finish(traj.metadata.clone())
    }

    #[test]
    fn test_tracked_frames_keep_the_selected_atoms_and_give_the_whole_result() {
        let traj = whole();
        let fe_o = ["Fe".to_string(), "O".to_string()];
        let kept = tracked(&traj, Some(&fe_o), false).unwrap();
        assert_eq!(kept.n_frames(), 6);
        for (k, (f, g)) in kept.frames.iter().zip(&traj.frames).enumerate() {
            let want: Vec<_> = [0, 2, 3, 4].iter().map(|&i| g.positions()[i]).collect();
            assert_eq!(f.positions(), want.as_slice(), "frame {k}");
            assert_eq!(f.atoms().map(|a| a.element).collect::<Vec<_>>(), ["Fe", "O", "Fe", "O"]);
            assert_eq!((f.cell.as_ref().map(|c| c.matrix), f.pbc, f.step), (g.cell.as_ref().map(|c| c.matrix), g.pbc, g.step));
            assert!(f.forces().is_none() && f.velocities().is_none(), "frame {k}");
            assert!(f.atoms().all(|a| a.charge.is_none() && a.label.is_none()), "frame {k}");
            assert!(f.shares_sites_with(&kept.frames[0]), "frame {k} has a site table of its own");
        }
        let with_v = tracked(&traj, None, true).unwrap();
        assert_eq!(with_v.frames[3].velocities(), traj.frames[3].velocities());

        // The analyses select again on the kept atoms and give the whole trajectory's result
        let p = MsdParams { dt: 1.0, elements: Some(vec!["Fe".into()]), ..Default::default() };
        assert_eq!(calc_msd(&kept, &p).unwrap().msd, calc_msd(&traj, &p).unwrap().msd);
        let p = VacfParams { dt: 1.0, elements: Some(vec!["O".into()]), ..Default::default() };
        let v = tracked(&traj, p.elements.as_deref(), true).unwrap();
        assert_eq!(calc_vacf(&v, &p).unwrap().vacf, calc_vacf(&traj, &p).unwrap().vacf);
    }

    #[test]
    fn test_tracked_frames_refuse_a_frame_of_other_atoms_as_the_analyses_do() {
        let p = MsdParams { dt: 1.0, elements: Some(vec!["Fe".into()]), ..Default::default() };
        // Frame 4 is in the second chunk: the error names its index in the whole stream
        let mut short = whole();
        short.frames[4].truncate_atoms(4);
        let mut swapped = whole();
        swapped.frames[2].sites_mut()[3].element = "Na".into();
        for traj in [short, swapped] {
            let err = tracked(&traj, p.elements.as_deref(), false).unwrap_err().to_string();
            assert_eq!(err, calc_msd(&traj, &p).unwrap_err().to_string());
            assert!(err.contains("follows atoms by index"), "{err}");
        }
    }

    #[test]
    fn test_tracked_frames_report_a_mismatch_in_the_order_of_the_analyses() {
        // time_series_entry checks the step spacing before the atoms, and vacf the atoms before
        // the velocities: a mismatch read first must not come out first
        let msd = MsdParams { dt: 1.0, ..Default::default() };
        let mut repeated = whole();
        repeated.frames[5].step = repeated.frames[4].step;
        repeated.frames[1].truncate_atoms(3);
        let mut uneven = whole();
        uneven.frames[2].sites_mut()[0].element = "O".into();
        uneven.frames[4].step = Some(45);
        for traj in [repeated, uneven] {
            let err = tracked(&traj, None, false).unwrap_err().to_string();
            assert_eq!(err, calc_msd(&traj, &msd).unwrap_err().to_string());
            assert!(err.contains("steps"), "the spacing comes first: {err}");
        }
        let vacf = VacfParams { dt: 1.0, ..Default::default() };
        let mut no_velocities = whole();
        no_velocities.frames[1].set_velocities(None).unwrap();
        no_velocities.frames[3].truncate_atoms(4);
        let err = tracked(&no_velocities, None, true).unwrap_err().to_string();
        assert_eq!(err, calc_vacf(&no_velocities, &vacf).unwrap_err().to_string());
        assert!(err.contains("frame 3 has 4 atoms"), "{err}");
    }

    #[test]
    fn test_tracked_frames_leave_a_missing_element_to_the_analysis() {
        let traj = whole();
        for elements in [vec!["Xx".to_string()], vec![]] {
            let kept = tracked(&traj, Some(&elements), false).unwrap();
            assert_eq!(kept.frames[0].n_atoms(), 0);
            let p = MsdParams { dt: 1.0, elements: Some(elements), ..Default::default() };
            assert_eq!(calc_msd(&kept, &p).unwrap_err().to_string(), calc_msd(&traj, &p).unwrap_err().to_string());
        }
    }
}
