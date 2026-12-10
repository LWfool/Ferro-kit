//! Helpers shared by several `md` analyses. `build_avg_frame` has a single caller
//! (`cube_from_grid`) but is kept on its own for its tests.

use ferro_core::{ChemError, Result};
use ferro_core::{Cell, CubeData, Frame, PeriodicCell, Trajectory};
use rayon::prelude::*;
use std::sync::Mutex;
use nalgebra::{Matrix3, Vector3};
use ndarray::Array3;

/// A `range / step` quotient within this relative distance of a whole number counts as
/// that number. One constant for every reader of "a whole number of steps" — `bins`,
/// the S(q) sample count, `check::holds_a_bin` — so a later change cannot split them
/// again (review R4-2 was such a split).
pub(crate) const WHOLE_STEPS_TOL: f64 = 1e-9;

/// The binning rule of every histogram analysis (CLAUDE.md's coding conventions require
/// it; this comment is the spec): the bin count is `ceil((hi - lo) / step)` and the width actually used is `(hi - lo) / count`,
/// so the last bin ends exactly at `hi` and no bin is wider than requested. A ratio
/// within 1e-9 (relative) of a whole number counts as that number, or `10.004 / 0.002`
/// would round up to one bin too many. ferro-structure's `find_supercell_dims` applies the
/// same 1e-9 rule to `--min-length`, written there (no dependency between the two crates).
///
/// The three analyses used to differ: gr dropped a partial last bin (floor), vanhove and
/// angle kept it but normalised it as a full one, so with `--r-max 1.0 --dr 0.07` the
/// last vanhove bin read 3.5 times too low. Returns 0 bins for `hi <= lo`.
///
/// Mapping a value to its bin, `((x - lo) / width) as usize`, stays written at each of
/// the three sites (gr, vanhove, angle): one line each, and the range test around it
/// differs (angle keeps `angle_max` itself in the last bin), so not shared (R6, review
/// 2026-11-06 A8-15).
pub(crate) fn bins(lo: f64, hi: f64, step: f64) -> (usize, f64) {
    let ratio = (hi - lo) / step;
    if ratio.is_nan() || ratio <= 0.0 {
        return (0, step);
    }
    let n = (ratio - ratio * WHOLE_STEPS_TOL).ceil().max(1.0) as usize;
    // A whole number of steps keeps the request as given: (hi - lo) / n would be one ulp
    // off (0.0020000000000000005)
    if (ratio - n as f64).abs() <= ratio * WHOLE_STEPS_TOL {
        return (n, step);
    }
    (n, (hi - lo) / n as f64)
}

/// Maps `items` in parallel and hands each result to `consume` in item order.
///
/// The map runs in batches of a few items per thread, so only one batch of results
/// is alive at a time: collecting every frame's grid before summing held hundreds of
/// MB for a `map density` (review D-P1). Consuming in item order keeps a float sum
/// bit-identical to the sequential one, which a parallel `reduce` would not — its
/// grouping follows the thread schedule.
pub(crate) fn par_map_in_order<T: Sync, R: Send>(
    items: &[T],
    map: impl Fn(&T) -> R + Sync,
    mut consume: impl FnMut(R),
) {
    let batch = 2 * rayon::current_num_threads().max(1);
    for chunk in items.chunks(batch) {
        let out: Vec<R> = chunk.par_iter().map(&map).collect();
        out.into_iter().for_each(&mut consume);
    }
}

/// [`par_map_in_order`] with a scratch state per thread, such as an FFT worker.
///
/// A state is taken from a pool shared by all batches and put back after each item, so
/// a run builds at most one per thread; `map_init` inside each batch would build one per
/// batch, and `init` per item cost an FFT plan clone and a `next_pow2(2N)` buffer per
/// atom (review 2026-12-09 E4-2). `map` must not depend on what an earlier item left in
/// the state.
pub(crate) fn par_map_init_in_order<T: Sync, S: Send, R: Send>(
    items: &[T],
    init: impl Fn() -> S + Sync,
    map: impl Fn(&mut S, &T) -> R + Sync,
    mut consume: impl FnMut(R),
) {
    let pool = Mutex::new(Vec::new());
    par_map_in_order(items, |item| {
        let popped = pool.lock().unwrap().pop();
        let mut state = popped.unwrap_or_else(&init);
        let out = map(&mut state, item);
        pool.lock().unwrap().push(state);
        out
    }, &mut consume);
}

/// Indices of the atoms of `frame` whose element is in `elements` (`None` = every atom).
///
/// Selection is made once, on one frame, and applied to the whole trajectory; callers
/// check `same_atoms` first. An empty selection is an error: an analysis of no atoms
/// would write zeros that look like a measurement. `cube_density` and `cube_radius`
/// take only the count (the first frame's, which they report) and the error: they do not
/// check `same_atoms`, and they filter by element again in every frame.
pub(crate) fn select_atoms(frame: &Frame, elements: Option<&[String]>) -> Result<Vec<usize>> {
    // An empty list (ferro-py `elements=[]`) used to read "no atom of element  in the first
    // frame" (review 2026-11-22 D7-10)
    if elements.is_some_and(|els| els.is_empty()) {
        return Err(ChemError("the element list is empty: name at least one, or none for every atom".into()));
    }
    let picked: Vec<usize> = frame.atoms().enumerate()
        .filter(|(_, a)| elements.is_none_or(|els| els.iter().any(|e| e == a.element)))
        .map(|(i, _)| i)
        .collect();
    if picked.is_empty() {
        // one wording for every analysis that selects atoms (review R3-7)
        let what = elements.map_or(String::new(), |els| format!(" of element {}", els.join(", ")));
        return Err(ChemError(format!("no atom{what} in the first frame")));
    }
    Ok(picked)
}

/// The distinct elements of the atoms `indices` of `frame`, for a result's `elements`
/// field; msd, vacf and vanhove each wrote it out (review 2026-10-30 A2-M3). Sorted by
/// `canonical_cmp` (atomic number, then symbol), the order of gr and angle: these three
/// used to sort alphabetically (review 2026-10-30 A2-L5).
pub(crate) fn selected_elements(frame: &Frame, indices: &[usize]) -> Vec<String> {
    let mut out: Vec<String> = indices.iter().map(|&i| frame.element(i).to_string()).collect();
    out.sort_by(|a, b| ferro_core::data::elements::canonical_cmp(a, b));
    out.dedup();
    out
}

/// Packs a grid accumulated on `ref_cell` into a cube file: voxel `i` along an axis is
/// `cell row / n` wide, and the values sit at voxel centres, so the origin is half a
/// voxel in (the cube format places point `i` at `origin + i·spacing`; review B-2).
/// Shared by `cube_density`, `cube_radius` and `cube_jump`.
///
/// The reference structure is the time-averaged frame with atoms that left the cell
/// along a periodic axis folded back into `[0, 1)`. **This is a special case: only cube
/// output does it** (review M5, user decision 2026-10-02). Everywhere else Ferro keeps
/// the coordinates the reader produced, neither shifted nor folded — folding on read
/// perturbs an NPT MSD (a ΔL-sized residue under TOR unwrapping) and subtracting `lo`
/// per frame adds a spurious drift, see `dev/issues.md`. A cube differs: the grid always
/// spans `[0, L)` from origin 0 and voxels are assigned from folded fractional
/// coordinates, so an unfolded reference would draw atoms outside the grid whenever a
/// LAMMPS box has `lo ≠ 0` (659 of them in `tests/70Z30P00A_NVT_5`). Densities are
/// unaffected.
pub(crate) fn cube_from_grid(traj: &Trajectory, ref_cell: &Cell, data: Array3<f64>) -> CubeData {
    let [nx, ny, nz] = [data.dim().0, data.dim().1, data.dim().2];
    let m = ref_cell.matrix;
    let spacing = Matrix3::new(
        m[(0, 0)] / nx as f64, m[(0, 1)] / nx as f64, m[(0, 2)] / nx as f64,
        m[(1, 0)] / ny as f64, m[(1, 1)] / ny as f64, m[(1, 2)] / ny as f64,
        m[(2, 0)] / nz as f64, m[(2, 1)] / nz as f64, m[(2, 2)] / nz as f64,
    );
    let mut frame = build_avg_frame(traj);
    frame.wrap_all();
    CubeData {
        frame,
        data: data.into_iter().collect(),
        shape: [nx, ny, nz],
        origin: spacing.transpose() * Vector3::repeat(0.5),
        spacing,
    }
}

/// Build a time-averaged representative frame for the cube file header.
///
/// Frames whose atom count differs from the first frame are skipped rather than
/// truncated — a changed count means the trajectory is not one system.
///
/// Averaging happens in **unwrapped fractional coordinates**: an atom that crosses a
/// periodic boundary has Cartesian components that jump between 0 and L, and averaging
/// those puts it in the middle of the box.
///
/// Every frame is converted through the **reference frame's** cell, not its own.  That
/// keeps this a pure bug fix: a fractional mean taken under one fixed matrix maps back to
/// exactly the Cartesian mean, so atoms that never cross a boundary come out bit-for-bit
/// unchanged and only the wrapped ones move.  Using each frame's own cell would also
/// change what the average *means* under NPT — that is the open question recorded for
/// `cube_density`'s reference-frame volume normalisation, and it is not settled here.
///
/// The one caller, [`cube_from_grid`], serves the cube analyses, which refuse a frame without
/// a 3-D periodic cell at their entry: the Cartesian-mean fallback for no cell and the one for
/// a singular cell were unreachable (review 2026-11-06 A4-3). The cell is inverted once, not
/// per atom; the products are the same, so the result is bit for bit as before.
pub(crate) fn build_avg_frame(traj: &Trajectory) -> Frame {
    let ref_f = traj.frames.first().expect("the cube analyses refuse an empty trajectory at their entry");
    let n = ref_f.n_atoms();
    let mut out = ref_f.clone();
    let pc = PeriodicCell::of(ref_f).expect("the cube analyses check every frame's periodic cell");

    // ref_f is one of them, so there is at least one
    let frames: Vec<&Frame> = traj.frames.iter().filter(|f| f.n_atoms() == n).collect();
    let inv_n = 1.0 / frames.len() as f64;
    let sum = unwrapped_frac_sum(&frames, n, &pc);
    for (p, s) in out.positions_mut().iter_mut().zip(sum.iter()) {
        *p = pc.to_cartesian(s * inv_n);
    }
    out
}

/// Unwrapped Cartesian series, `[atom][axis][frame]`.
pub(crate) type Series = Vec<[Vec<f64>; 3]>;

/// Continuous Cartesian series of `atom_indices`, shared by `msd` and `vanhove`.
/// `cells` is [`crate::check::periodic_cells`]' result, which rejects a mix, so either
/// every frame has a cell or none does; without cells the positions are used as they are.
///
/// Periodic: TOR unwrapping (Bullerjahn et al. 2023, eq 2), in 3-D:
/// `u[i+1] = u[i] + mic_{i+1}(w[i+1] − w[i])`, `u[0] = w[0]`, where `mic_{i+1}`
/// is the minimum image in frame `i+1`'s cell, taken in fractional coordinates as
/// `f − ⌊f + 1/2⌋`. A step is far below half a cell, so this is exact for any
/// cell shape, and NPT box fluctuations do not turn into displacement.
pub(crate) fn unwrapped_series(traj: &Trajectory, cells: &[Option<PeriodicCell>], atom_indices: &[usize]) -> Series {
    let Some(boxes) = cells.iter().map(Option::as_ref).collect::<Option<Vec<&PeriodicCell>>>() else {
        return atom_indices.iter().map(|&i| {
            let p: Vec<Vector3<f64>> = traj.frames.iter().map(|f| f.positions()[i]).collect();
            [p.iter().map(|v| v.x).collect(), p.iter().map(|v| v.y).collect(),
             p.iter().map(|v| v.z).collect()]
        }).collect();
    };
    atom_indices.par_iter().map(|&i| {
        let n = traj.n_frames();
        let mut s = [Vec::with_capacity(n), Vec::with_capacity(n), Vec::with_capacity(n)];
        let mut w_prev = traj.frames[0].positions()[i];
        let mut u = w_prev;
        for (k, frame) in traj.frames.iter().enumerate() {
            if k > 0 {
                let w = frame.positions()[i];
                let pc = boxes[k];
                let f = pc.to_fractional(w - w_prev);
                // ⌊x + 1/2⌋ 而非 round()：与论文式 2 逐字一致（两者只在恰好 ±0.5 处不同）
                let f_mic = f.map(|c| c - (c + 0.5).floor());
                u += pc.to_cartesian(f_mic);
                w_prev = w;
            }
            for (axis, v) in s.iter_mut().zip([u.x, u.y, u.z]) {
                axis.push(v);
            }
        }
        s
    }).collect()
}

/// Lattice-view unwrap of one atom's fractional series, in place: each step is moved
/// by the whole lattice vector that brings it nearest the previous one (`|Δ| > 0.5` is a
/// boundary crossing). Used by `cube_jump`; `msd` and `vanhove` use the TOR scheme
/// ([`unwrapped_series`]), which is the correct one under NPT — `map jump` is suspended
/// (`dev/plan/suspended.md`) and moves with its rewrite.
///
/// [`unwrapped_frac_sum`] applies the same rule frame by frame while summing, so it never
/// holds a whole series; it keeps its own loop for that reason.
pub(crate) fn unwrap_lattice(frac: &mut [[f64; 3]]) {
    for i in 1..frac.len() {
        let (prev, curr_and_later) = frac.split_at_mut(i);
        for (c, p) in curr_and_later[0].iter_mut().zip(prev[i - 1].iter()) {
            *c -= (*c - *p).round();
        }
    }
}

/// Per-atom sum of the unwrapped fractional coordinates under `pc`.
///
/// Unwrapping is relative to the *previous* frame, not the first, so an atom that drifts
/// across several periodic images stays continuous — the same rule as
/// [`unwrap_lattice`], applied while summing.
fn unwrapped_frac_sum(frames: &[&Frame], n: usize, pc: &PeriodicCell) -> Vec<Vector3<f64>> {
    let mut sum = vec![Vector3::<f64>::zeros(); n];
    let mut prev: Vec<Vector3<f64>> = Vec::with_capacity(n);
    for (fi, frame) in frames.iter().enumerate() {
        for (ai, atom) in frame.atoms().enumerate() {
            let mut f = pc.to_fractional(atom.position);
            if fi == 0 {
                prev.push(f);
            } else {
                for k in 0..3 {
                    f[k] -= (f[k] - prev[ai][k]).round();
                }
                prev[ai] = f;
            }
            sum[ai] += f;
        }
    }
    sum
}

/// 时间相关分析的前提：帧等间隔、不重复。轨迹带步号（LAMMPS dump、CP2K、OUTCAR）时
/// 逐帧核对；没有步号的格式无从查起，只能信调用方给的 `dt`。
///
/// 重启拼接的 dump 常把重启点写两次（同一个 TIMESTEP），或中途改过 dump 间隔；
/// 全原点平均把每一对帧都当成 `lag × dt` 相隔，这两种情形都会静默算错。
pub(crate) fn check_frame_spacing(traj: &Trajectory) -> Result<()> {
    let steps: Option<Vec<i64>> = traj.frames.iter().map(|f| f.step).collect();
    let Some(steps) = steps else { return Ok(()) };
    let Some(first_gap) = steps.get(1).map(|s1| s1 - steps[0]) else { return Ok(()) };
    for (k, w) in steps.windows(2).enumerate() {
        let gap = w[1] - w[0];
        if gap <= 0 {
            return Err(ChemError(format!(
                "frames {k} and {} have steps {} and {}: duplicated or out-of-order frames \
                 (a restart written twice?); remove them before a time-correlation analysis",
                k + 1, w[0], w[1]
            )));
        }
        if gap != first_gap {
            return Err(ChemError(format!(
                "frames are not evenly spaced: step gap {first_gap} at the start, {gap} between \
                 frames {k} and {} (steps {} → {}); dt assumes one constant spacing",
                k + 1, w[0], w[1]
            )));
        }
    }
    Ok(())
}

/// Simple-cubic `n`x`n`x`n` test crystal with lattice constant `a`; the element of site
/// (i, j, k) is `elems[(i + j + k) % elems.len()]`.
#[cfg(test)]
pub(crate) fn sc_crystal(n: usize, a: f64, elems: &[&str]) -> Frame {
    let side = n as f64 * a;
    let cell = Cell::from_lengths_angles(side, side, side, 90.0, 90.0, 90.0).unwrap();
    let mut frame = Frame::with_cell(cell, [true; 3]);
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                let pos = Vector3::new(i as f64 * a, j as f64 * a, k as f64 * a);
                frame.add_atom(ferro_core::Atom::new(elems[(i + j + k) % elems.len()], pos));
            }
        }
    }
    frame
}

#[cfg(test)]
mod tests {
    use super::*;
    use ferro_core::Atom;
    use nalgebra::Matrix3;
    use std::sync::atomic::{AtomicUsize, Ordering};

    /// Results come in item order and the states are reused across batches: at most one
    /// per thread, not one per item or per batch (review 2026-12-09 E4-2)
    #[test]
    fn par_map_init_in_order_keeps_order_and_builds_a_state_per_thread_at_most() {
        let items: Vec<usize> = (0..1000).collect();
        let built = AtomicUsize::new(0);
        let mut seen = Vec::new();
        par_map_init_in_order(&items, || { built.fetch_add(1, Ordering::Relaxed); vec![0usize; 4] },
            |buf, &i| { buf.fill(i); buf.iter().sum::<usize>() / 4 }, |r| seen.push(r));
        assert_eq!(seen, items);
        let built = built.into_inner();
        assert!((1..=rayon::current_num_threads()).contains(&built), "{built} states built");
    }

    /// An empty element list says so, not "no atom of element  …" (review 2026-11-22 D7-10)
    #[test]
    fn an_empty_element_list_says_so() {
        let mut f = Frame::new();
        f.add_atom(Atom::new("O", nalgebra::Vector3::zeros()));
        let e = select_atoms(&f, Some(&[])).unwrap_err().to_string();
        assert!(e.contains("element list is empty"), "{e}");
        assert_eq!(select_atoms(&f, None).unwrap(), vec![0]);
    }

    #[test]
    fn selected_elements_are_in_atomic_number_order() {
        let mut f = Frame::new();
        for e in ["Cl", "Na", "Cl", "Na"] {
            f.add_atom(Atom::new(e, nalgebra::Vector3::zeros()));
        }
        assert_eq!(selected_elements(&f, &[0, 1, 2, 3]), ["Na", "Cl"]);
    }

    /// Spacing rows are the cell rows over the grid counts, and the origin sits half a
    /// voxel in along each — checked on a triclinic cell, where the two differ per axis
    #[test]
    fn cube_from_grid_puts_values_at_voxel_centres() {
        let cell = Cell::from_matrix(Matrix3::new(8.0, 0.0, 0.0, 2.0, 6.0, 0.0, 1.0, 1.0, 5.0));
        let mut frame = Frame::with_cell(cell.clone(), [true; 3]);
        frame.add_atom(Atom::new("O", Vector3::new(9.0, 1.0, 1.0)));
        let mut traj = Trajectory::new();
        traj.frames.push(frame);
        let cube = cube_from_grid(&traj, &cell, Array3::zeros((2, 4, 5)));
        assert_eq!(cube.shape, [2, 4, 5]);
        let want = Matrix3::new(4.0, 0.0, 0.0, 0.5, 1.5, 0.0, 0.2, 0.2, 1.0);
        assert!((cube.spacing - want).norm() < 1e-12, "{}", cube.spacing);
        assert!((cube.origin - Vector3::new(2.35, 0.85, 0.5)).norm() < 1e-12, "{}", cube.origin);
        // the reference atom past the a face is folded back into the cell
        assert!((cube.frame.positions()[0] - Vector3::new(1.0, 1.0, 1.0)).norm() < 1e-12);
    }

    /// A walk across the x face, twice, comes back continuous; y and z stay put
    #[test]
    fn unwrap_lattice_follows_an_atom_across_faces() {
        let mut f = [[0.9, 0.5, 0.5], [0.1, 0.5, 0.5], [0.3, 0.5, 0.5], [0.1, 0.5, 0.5], [0.9, 0.5, 0.5]];
        unwrap_lattice(&mut f);
        let x: Vec<f64> = f.iter().map(|p| p[0]).collect();
        for (got, want) in x.iter().zip([0.9, 1.1, 1.3, 1.1, 0.9]) {
            assert!((got - want).abs() < 1e-12, "{x:?}");
        }
        assert!(f.iter().all(|p| p[1] == 0.5 && p[2] == 0.5));
    }

    /// One atom sitting either side of the x = 0 face of a 10 Å cube.
    fn boundary_crosser() -> Trajectory {
        let cube = Cell::from_matrix(Matrix3::new(10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0));
        let mut traj = Trajectory::new();
        for x in [0.5, 9.5] {
            let mut f = Frame::with_cell(cube.clone(), [true; 3]);
            f.add_atom(Atom::new("O", Vector3::new(x, 5.0, 5.0)));
            traj.frames.push(f);
        }
        traj
    }

    #[test]
    fn an_atom_crossing_the_boundary_does_not_average_to_the_box_centre() {
        let avg = build_avg_frame(&boundary_crosser());
        // 0.5 与 9.5 隔着 x = 0 这个面，最短路径的中点是 0（等价于 10），不是 5。
        // 直接对笛卡尔分量取平均会给出 5.0 —— 原子被放到了盒子正中央。
        let x = avg.positions()[0].x;
        assert!(x.abs() < 1e-10 || (x - 10.0).abs() < 1e-10, "got x = {x}, expected 0 or 10");
        assert!((avg.positions()[0].y - 5.0).abs() < 1e-10);
    }

    #[test]
    fn frames_with_a_different_atom_count_are_skipped() {
        let mut traj = boundary_crosser();
        let mut odd = Frame::new();
        odd.add_atom(Atom::new("O", Vector3::new(1.0, 1.0, 1.0)));
        odd.add_atom(Atom::new("O", Vector3::new(2.0, 2.0, 2.0)));
        traj.frames.push(odd);
        let avg = build_avg_frame(&traj);
        assert_eq!(avg.n_atoms(), 1);
        let x = avg.positions()[0].x;
        assert!(x.abs() < 1e-10 || (x - 10.0).abs() < 1e-10, "got x = {x}");
    }



    fn frames_with_steps(steps: &[i64]) -> Trajectory {
        let mut t = Trajectory::new();
        for &s in steps {
            let mut f = Frame::new();
            f.step = Some(s);
            t.add_frame(f);
        }
        t
    }

    #[test]
    fn test_frame_spacing() {
        assert!(check_frame_spacing(&frames_with_steps(&[0, 100, 200, 300])).is_ok());
        assert!(check_frame_spacing(&frames_with_steps(&[0])).is_ok(), "单帧无间隔可查");
        assert!(check_frame_spacing(&Trajectory::from_frame(Frame::new())).is_ok(), "无步号的格式只能信调用方给的 dt");
        let dup = format!("{:#}", check_frame_spacing(&frames_with_steps(&[0, 100, 100, 200])).unwrap_err());
        assert!(dup.contains("frames 1 and 2") && dup.contains("duplicated"), "重启点写两次应点名帧，实际 {dup}");
        let uneven = format!("{:#}", check_frame_spacing(&frames_with_steps(&[0, 100, 200, 400])).unwrap_err());
        assert!(uneven.contains("not evenly spaced") && uneven.contains("frames 2 and 3"), "改过 dump 间隔应点名帧，实际 {uneven}");
    }

    #[test]
    fn bins_round_up_and_end_on_the_upper_bound() {
        // A whole number: no extra bin (the float quotient 10.004 / 0.002 is just above 5002)
        let (n, w) = bins(0.001, 10.005, 0.002);
        assert_eq!(n, 5002);
        assert_eq!(w, 0.002, "a whole number of steps keeps the request exactly");
        // Not a whole number: round up, narrowing the width to end exactly at the bound
        let (n, w) = bins(0.0, 1.0, 0.07);
        assert_eq!(n, 15);
        assert!((w * 15.0 - 1.0).abs() < 1e-15 && w < 0.07);
        // Less than one step still gives one bin; an empty range none
        assert_eq!(bins(0.0, 0.05, 0.07).0, 1);
        assert_eq!(bins(1.0, 1.0, 0.1).0, 0);
    }
}
