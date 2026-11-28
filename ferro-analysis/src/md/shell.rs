//! RDF-derived coordination cutoffs: the first minimum of g(r) past its first peak.
//!
//! Shared by `ferro net` (`--P-O=auto`) and `ferro dataset filter --al6`. Both need the
//! same answer for the same trajectory, so there is one definition of "the edge of the
//! first shell" in the project.

use crate::md::gr::{calc_gr, GrParams};

/// The first minimum of g(r) past its first peak, i.e. the edge of the first
/// coordination shell.
///
/// This is how a coordination cutoff is chosen in practice: the first peak is
/// the bonded shell, and the trough behind it is where "bonded" stops meaning
/// anything. Returning it lets a caller pick its own cutoff per system instead of
/// carrying a number copied from another composition.
///
/// **Only meaningful when the pair actually has a coordination shell.** For a
/// bonded pair (Al–O, P–O) the trough is deep and unambiguous; for a pair that
/// does not bond (O–O) the "first minimum" is a shallow feature several Å out
/// and means nothing. The caller is expected to know which case it is in — this
/// function cannot tell them apart, and a shallow trough is reported as
/// [`ShellCutoff::depth`] so the caller can judge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ShellCutoff {
    /// Position of the first peak \[Å\]: the global maximum of the 0.10 Å moving average
    pub peak_r: f64,
    /// g(r) at the first peak, on the same moving average
    pub peak_g: f64,
    /// Position of the first minimum past the peak \[Å\] — the cutoff
    pub min_r: f64,
    /// g(r) at that minimum, on the 0.10 Å moving average the minimum is located on;
    /// near zero means a clean shell, ~1 means no shell
    pub depth: f64,
}

/// Locates the first coordination shell of each pair `(a, b)` in a trajectory.
///
/// One g(r) pass serves every pair: `calc_gr` computes all element pairs anyway, and
/// it is the expensive part. `None` for a pair the trajectory does not contain, whose
/// g(r) never rises above 1, or whose g(r) is still falling at the end of the search (3 Å
/// past the peak, or the end of g(r)): no trough there, so no shell edge to cut at.
///
/// Uses a coarse bin of about 0.02 Å on purpose: the default 0.002 Å of `GrParams`
/// gives a noisy curve whose local minima are sampling artefacts rather than
/// structure. "About": `calc_gr` narrows the request so whole bins fill the range, and
/// [0.001, 6] Å holds 299.95 steps of 0.02, so the width is 5.999 / 300 = 0.0199967 Å;
/// a box whose minimum-image bound clamps r_max below 6 Å narrows it again. The peak and
/// the minimum are then both located on a 0.10 Å moving average, so a few empty bins in a
/// sparsely sampled tail do not pass for a clean gap.
pub fn first_shell_cutoffs(
    traj: &ferro_core::Trajectory,
    pairs: &[(&str, &str)],
) -> ferro_core::Result<Vec<Option<ShellCutoff>>> {
    let params = GrParams { r_min: 0.001, r_max: 6.0, dr: 0.02, ..Default::default() };
    let res = calc_gr(traj, &params)?;
    Ok(pairs
        .iter()
        .map(|(a, b)| res.gr.get(&format!("{a}-{b}")).and_then(|g| shell_from_curve(&res.r, g)))
        .collect())
}

/// The peak/trough search itself, split out so it can be tested on a synthetic curve.
fn shell_from_curve(r: &[f64], g: &[f64]) -> Option<ShellCutoff> {
    if r.len() != g.len() || r.len() < 3 {
        return None;
    }
    // No shell unless the raw curve rises above 1. Checked before smoothing: a narrow
    // first peak whose 5-bin average stays below 1 is still a shell
    if !g.iter().any(|&v| v > 1.0) {
        return None;
    }
    // Peak and trough are both searched on a 0.10 Å moving average.
    // With few frames the peak tail is a sparsely sampled low tail with scattered
    // bins that are exactly 0; unsmoothed, those would pass for a clean gap and report
    // g_min = 0 (measured on 43Z43P15A Al-O: raw minimum 0.000, smoothed 0.027, while
    // CN keeps rising between 2.2 and 2.6 Å). A real gap stays 0 after smoothing.
    // The window is 2*half+1 bins, so half = round(0.10/dr)/2 gives exactly 5 bins on
    // the ~0.02 Å grid of `first_shell_cutoffs` (0.10 / 0.0199967 rounds to 5 all the
    // same; the grid is read from `r`, not assumed).
    let dr = r[1] - r[0];
    let half = ((0.10 / dr).round() as usize / 2).max(1);
    let g: Vec<f64> = (0..g.len())
        .map(|i| {
            let w = &g[i.saturating_sub(half)..(i + half + 1).min(g.len())];
            w.iter().sum::<f64>() / w.len() as f64
        })
        .collect();
    // The first peak is the global maximum of the smoothed curve, as in ASAP3 and
    // nanoCAT. The old rule (first maximum after g first passes 1, stop once g halves)
    // took a single-bin spike from an isolated short contact as the shell and cut
    // right behind it (review C3-1: cutoff 1.611, mean CN 0.04 instead of 1.971 / 4.00).
    // Smoothing spreads such a spike over 5 bins; for a bonded pair the shell is the
    // tallest feature. A spike tall enough to survive that still wins: this is an
    // estimate, and the caller prints the peak it used. So does a second shell taller
    // than the first (a low-coordination first shell, a single crystalline frame): the
    // old rule guarded against it, the global maximum does not, and the cutoff then lands
    // behind the second shell. Not met on the glasses and melts this is used on (user
    // decision, 2026-11-19); `the_tallest_peak_is_taken_even_when_it_is_the_second`
    // pins it.
    let mut ip = 0;
    for i in 1..g.len() {
        if g[i] > g[ip] {
            ip = i;
        }
    }
    let peak_g = g[ip];
    let window = ((3.0 / dr) as usize).max(1);
    let hi = (ip + window).min(g.len());
    if ip + 1 >= hi {
        return None;
    }
    let mut im = ip + 1;
    for i in ip + 1..hi {
        if g[i] < g[im] {
            im = i;
        }
    }
    // 极小是一段平台（壳层间隙里 g 恒为 0）时，取等于最小值的**最长**连续段的
    // 中点。取首格会把截断贴在第一峰的尾巴上：帧少时峰尾是零星采样，孤立的零格
    // 后面还跟着一个样本（审查 C-D5：tests/cp2k_md_3frames 的 Al-O 在 2.051 为 0、
    // 2.071 为 0.32、2.091 起才是真空隙；取首格得 cn6=46，空隙内任取一点都是 48）
    let (mut best, mut best_len) = (im, 0);
    let mut i = im;
    while i < hi {
        if g[i] != g[im] {
            i += 1;
            continue;
        }
        let s = i;
        while i < hi && g[i] == g[im] {
            i += 1;
        }
        if i - s > best_len {
            (best, best_len) = (s, i - s);
        }
    }
    // The lowest point is the last bin searched and g is not 0 there: g(r) is still falling,
    // which is no trough. It used to be taken as the cutoff, silently when its depth was below
    // 0.5 (review 2026-11-22 D4-3). An empty gap reaching the end is a clean gap all the same:
    // every cutoff in it counts the same neighbours
    if best + best_len == hi && g[best] > 0.0 {
        return None;
    }
    let mid = best + (best_len - 1) / 2;
    Some(ShellCutoff { peak_r: r[ip], peak_g, min_r: r[mid], depth: g[mid] })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// g(r) still falling where the search ends has no trough: no cutoff, rather than the
    /// last bin searched (review 2026-11-22 D4-3)
    #[test]
    fn a_curve_still_falling_at_the_end_of_the_search_has_no_trough() {
        let r: Vec<f64> = (0..300).map(|i| i as f64 * 0.02).collect();
        let falling: Vec<f64> = r.iter().map(|&x| 5.0 * (-((x - 1.8) / 0.25).powi(2)).exp() + 0.3 / x).collect();
        assert_eq!(shell_from_curve(&r, &falling), None);
        // Cut short (a small box) before the trough behind a clean shell: the same
        let clean: Vec<f64> = r.iter().map(|&x| 5.0 * (-((x - 1.8) / 0.25).powi(2)).exp()
            + 1.0 / (1.0 + (-(x - 3.5) * 2.0).exp())).collect();
        assert_eq!(shell_from_curve(&r[..110], &clean[..110]), None);
    }

    /// A clean shell: peak at 1.8, trough at 2.4, then rising again.
    #[test]
    fn finds_the_trough_behind_the_first_peak() {
        let r: Vec<f64> = (0..300).map(|i| i as f64 * 0.02).collect();
        let g: Vec<f64> = r
            .iter()
            .map(|&x| {
                let peak = 5.0 * (-((x - 1.8) / 0.25).powi(2)).exp();
                let bulk = 1.0 / (1.0 + (-(x - 3.5) * 2.0).exp());
                peak + bulk
            })
            .collect();
        let s = shell_from_curve(&r, &g).unwrap();
        assert!((s.peak_r - 1.8).abs() < 0.05, "peak at {}", s.peak_r);
        assert!((2.3..2.9).contains(&s.min_r), "trough at {}", s.min_r);
        assert!(s.depth < 0.3, "depth {}", s.depth);
    }

    /// A single-bin spike ahead of the shell (an isolated short contact in a few
    /// frames) is not the first peak: the shell behind it is (review C3-1)
    #[test]
    fn an_isolated_short_contact_is_not_the_first_peak() {
        let r: Vec<f64> = (0..300).map(|i| i as f64 * 0.02).collect();
        let g: Vec<f64> = r
            .iter()
            .enumerate()
            .map(|(i, &x)| {
                let spike = if i == 60 { 15.0 } else { 0.0 }; // r = 1.20
                let peak = 5.0 * (-((x - 1.8) / 0.25).powi(2)).exp();
                let bulk = 1.0 / (1.0 + (-(x - 3.5) * 2.0).exp());
                spike + peak + bulk
            })
            .collect();
        let s = shell_from_curve(&r, &g).unwrap();
        assert!((s.peak_r - 1.8).abs() < 0.05, "peak at {}", s.peak_r);
        assert!((2.3..2.9).contains(&s.min_r), "trough at {}", s.min_r);
    }

    /// Known limitation of the global-maximum rule: a second shell taller than the first
    /// is taken as the first, and the cutoff lands behind it. Kept on purpose (see
    /// `shell_from_curve`); this test fails if the rule changes, so the change is deliberate
    #[test]
    fn the_tallest_peak_is_taken_even_when_it_is_the_second() {
        let r: Vec<f64> = (0..300).map(|i| i as f64 * 0.02).collect();
        let g: Vec<f64> = r
            .iter()
            .map(|&x| {
                let first = 2.0 * (-((x - 1.8) / 0.15).powi(2)).exp();
                let second = 6.0 * (-((x - 3.5) / 0.2).powi(2)).exp();
                // g -> 1 behind it, so the second shell has a trough to find (D4-3: a curve
                // still falling at the end of the search has none)
                let bulk = 1.0 / (1.0 + (-(x - 5.0) * 4.0).exp());
                first + second + bulk
            })
            .collect();
        let s = shell_from_curve(&r, &g).unwrap();
        assert!((s.peak_r - 3.5).abs() < 0.05, "peak at {}", s.peak_r);
        assert!(s.min_r > 3.5, "trough at {}", s.min_r);
    }

    /// A narrow raw peak above 1 is a shell even when its moving average stays below 1
    #[test]
    fn a_narrow_peak_above_one_is_a_shell() {
        let r: Vec<f64> = (0..200).map(|i| i as f64 * 0.02).collect();
        let g: Vec<f64> = (0..200).map(|i| if i == 90 { 1.5 } else if i > 130 { 0.2 } else { 0.0 }).collect();
        let s = shell_from_curve(&r, &g).unwrap();
        assert!((s.peak_r - 1.8).abs() < 0.05, "peak at {}", s.peak_r);
    }

    /// A curve that never rises above 1 has no shell to find.
    #[test]
    fn a_curve_without_a_peak_gives_none() {
        let r: Vec<f64> = (0..100).map(|i| i as f64 * 0.02).collect();
        let g = vec![0.4; 100];
        assert!(shell_from_curve(&r, &g).is_none());
    }

    /// 壳层间隙是 g = 0 的平台时，截断取平台中点而不是第一个零格
    #[test]
    fn a_zero_plateau_gives_its_midpoint() {
        // 峰 1.8–2.1，2.2–2.6 恒为 0，2.6 之后回到 1
        let r: Vec<f64> = (0..200).map(|i| i as f64 * 0.02).collect();
        let g: Vec<f64> = r
            .iter()
            .map(|&x| match x {
                x if x < 1.79 => 0.0,
                x if x < 2.19 => 6.0,
                x if x < 2.61 => 0.0,
                _ => 1.0,
            })
            .collect();
        let s = shell_from_curve(&r, &g).unwrap();
        assert!((s.min_r - 2.4).abs() < 0.03, "平台中点应在 2.4 附近，得到 {}", s.min_r);
        assert_eq!(s.depth, 0.0);
    }

    /// 峰尾有孤立零格、后面还有一个样本时，取的是真空隙而不是那个孤立零格
    #[test]
    fn an_isolated_zero_on_the_peak_tail_is_skipped() {
        let r: Vec<f64> = (0..200).map(|i| i as f64 * 0.02).collect();
        let g: Vec<f64> = r
            .iter()
            .map(|&x| match x {
                x if x < 1.79 => 0.0,
                x if x < 2.03 => 6.0,
                x if x < 2.05 => 0.0, // 孤立零格 2.04
                x if x < 2.07 => 0.3, // 峰尾最后一个样本 2.06
                x if x < 2.61 => 0.0,
                _ => 1.0,
            })
            .collect();
        let s = shell_from_curve(&r, &g).unwrap();
        assert!((2.3..2.4).contains(&s.min_r), "应取 2.08–2.60 空隙的中点，得到 {}", s.min_r);
    }

    /// 低尾巴里零星的空格不算空隙：depth 报平滑后的值，不是 0
    #[test]
    fn a_sparse_tail_does_not_report_a_clean_gap() {
        let r: Vec<f64> = (0..200).map(|i| i as f64 * 0.02).collect();
        let g: Vec<f64> = r
            .iter()
            .enumerate()
            .map(|(i, &x)| match x {
                x if x < 1.79 => 0.0,
                x if x < 2.01 => 6.0,
                x if x < 3.01 => if i % 3 == 0 { 0.0 } else { 0.1 },
                _ => 1.0,
            })
            .collect();
        let s = shell_from_curve(&r, &g).unwrap();
        assert!(s.depth > 0.03, "稀疏尾巴不应报成干净空隙，depth = {}", s.depth);
        assert!((2.0..3.0).contains(&s.min_r), "极小应在尾巴里，得到 {}", s.min_r);
    }

    /// The moving average spans 0.10 Å (5 bins at 0.02 Å): a gap exactly that wide
    /// reads as clean, which a wider window would blur into a nonzero minimum
    #[test]
    fn the_smoothing_window_is_a_tenth_of_an_angstrom() {
        let r: Vec<f64> = (0..200).map(|i| i as f64 * 0.02).collect();
        let g: Vec<f64> = (0..200)
            .map(|i| match i {
                0..=89 => 0.0,
                90..=100 => 6.0,
                120..=124 => 0.0,
                _ => 0.5,
            })
            .collect();
        let s = shell_from_curve(&r, &g).unwrap();
        assert_eq!(s.depth, 0.0, "a 0.10 Å gap should read as clean");
        assert!((s.min_r - 2.44).abs() < 1e-9, "trough at {}", s.min_r);
    }
}
