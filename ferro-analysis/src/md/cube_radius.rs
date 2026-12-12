//! Hard-sphere spatial occupancy map.
//!
//! For each voxel, counts how many (frame, atom) pairs have the atom
//! within `radius` Å of the voxel centre.  Applies the minimum-image
//! convention for periodic cells.
//!
//! Algorithm mirrors `private/code1/cube_radius.c` (not in git):
//! 1. voxel centre in fractional: `(ix+0.5)/nx`, …
//! 2. fractional displacement atom → voxel, minimum-image applied
//! 3. convert to Cartesian: `cart = matrix.transpose() * frac_disp`
//! 4. if `|cart| < radius`: `rho[ix][iy][iz] += 1`
//!
//! Rust 侧改进：
//! - rayon 帧级并行
//! - 对每个原子计算 bounding-box，只遍历可能在 radius 内的 voxel

use crate::check;
use ferro_core::{CubeData, Frame, PeriodicCell, Trajectory};
use nalgebra::Vector3;
use ndarray::Array3;
use rayon::prelude::*;
use std::sync::atomic::{AtomicU64, Ordering};
use super::util::{cube_from_grid, select_atoms, AvgFrame};
use ferro_core::ChemError;

// ─── 参数 ────────────────────────────────────────────────────────────────────

/// Parameters for the hard-sphere spatial occupancy calculation.
#[derive(Debug, Clone)]
pub struct CubeRadiusParams {
    /// Grid divisions along a axis (CLI: `--nx`)
    pub nx: usize,
    /// Grid divisions along b axis (CLI: `--ny`)
    pub ny: usize,
    /// Grid divisions along c axis (CLI: `--nz`)
    pub nz: usize,
    /// Hard-sphere cutoff radius \[Å\] (CLI: `--radius`)
    pub radius: f64,
    /// Elements to include (`None` = all atoms; CLI: `--elements Li,Na`)
    pub elements: Option<Vec<String>>,
}

impl CubeRadiusParams {
    /// Value ranges that do not depend on the trajectory; the CLI calls this
    /// before reading the first file, and the `calc_*` entry calls it again.
    pub fn validate(&self) -> ferro_core::Result<()> {
        check::grid(self.nx, self.ny, self.nz)?;
        check::positive("radius", self.radius)
    }
}

impl Default for CubeRadiusParams {
    fn default() -> Self {
        Self { nx: 50, ny: 50, nz: 50, radius: 0.7, elements: None }
    }
}

// ─── 结果 ────────────────────────────────────────────────────────────────────

/// Result of a hard-sphere occupancy cube calculation.
pub struct CubeRadiusResult {
    /// 3-D voxel data (raw counts) + time-averaged structure
    pub cube: CubeData,
    /// Number of frames that contributed to the grid
    pub n_frames: usize,
    /// Number of selected atoms (counted in the first frame)
    pub n_atoms: usize,
    pub params: CubeRadiusParams,
}

// ─── 内部辅助 ────────────────────────────────────────────────────────────────

/// Compute the voxel search extent along each crystal axis.
///
/// From `frac = (M^T)^{-1} * cart`, a Cartesian distance `radius` moves fraction i by at
/// most `radius / d_i`, `d_i` the interplanar spacing (`1 / ‖row i of (M^T)^{-1}‖`).
/// Multiply by the voxel count along that axis, ceil, and add 1 as a safety margin.
fn search_range(
    cell: &PeriodicCell,
    radius: f64,
    nx: usize,
    ny: usize,
    nz: usize,
) -> (i64, i64, i64) {
    // radius / d_i voxels of the spacing d_i (review 2026-12-09 E4-7: was the reciprocal norm by hand)
    let d = cell.spacings();
    let sx = (radius / d[0] * nx as f64).ceil() as i64 + 1;
    let sy = (radius / d[1] * ny as f64).ceil() as i64 + 1;
    let sz = (radius / d[2] * nz as f64).ceil() as i64 + 1;
    (sx, sy, sz)
}

/// The voxel indices to visit along one axis: centred on `c`, half-width `s`, folded
/// periodically into `[0, n)`.
///
/// A window `2s+1` of at least `n` takes all of `0..n`: otherwise `rem_euclid` folds
/// several offsets onto one voxel and the same atom is counted there more than once
/// (review M4). A window smaller than `n` folds to distinct indices, identical to the
/// original loop. Same hole as the missing de-duplication in `box_builder`'s `CellList`.
/// An iterator, not a Vec: it was three allocations per atom per frame (review 2026-12-09 E4-11).
fn window(c: i64, s: i64, n: usize) -> impl Iterator<Item = usize> + Clone {
    let (lo, hi) = if 2 * s + 1 >= n as i64 { (0, n as i64 - 1) } else { (c - s, c + s) };
    (lo..=hi).map(move |i| i.rem_euclid(n as i64) as usize)
}

/// Adds one frame's counts to `counts`, the grid every thread shares, in row-major voxel order.
/// Not sparse as in cube_density's process_frame: a sphere touches so many voxels that a
/// HashMap per frame took 2.84 GB where a grid takes 396 MB, and twice the time (review
/// 2026-11-22 D8-1, user decision).
fn process_frame(
    counts: &[AtomicU64],
    frame: &Frame,
    cell: &PeriodicCell,
    params: &CubeRadiusParams,
) {
    let (nx, ny, nz) = (params.nx, params.ny, params.nz);
    // The search window follows this frame's cell: under NPT a window from the first frame
    // is too small once the cell shrinks, which only a one-voxel margin used to cover
    let (sx, sy, sz) = search_range(cell, params.radius, nx, ny, nz);
    let radius2 = params.radius * params.radius;

    for atom in frame.atoms() {
        if let Some(elems) = &params.elements
            && !elems.iter().any(|e| e == atom.element) { continue; }

        // The atom's fractional coordinates, wrapped into [0, 1)
        let frac = cell.to_fractional(atom.position);
        let fx = frac.x.rem_euclid(1.0);
        let fy = frac.y.rem_euclid(1.0);
        let fz = frac.z.rem_euclid(1.0);

        // Indices of the voxel the atom is in
        let cx = (fx * nx as f64).floor() as i64;
        let cy = (fy * ny as f64).floor() as i64;
        let cz = (fz * nz as f64).floor() as i64;

        // Only the voxels of the bounding box, each at most once
        let (wx, wy, wz) = (window(cx, sx, nx), window(cy, sy, ny), window(cz, sz, nz));
        for ix in wx {
            for iy in wy.clone() {
                for iz in wz.clone() {
                    // Fractional coordinates of the voxel centre
                    let vx = (ix as f64 + 0.5) / nx as f64;
                    let vy = (iy as f64 + 0.5) / ny as f64;
                    let vz = (iz as f64 + 0.5) / nz as f64;

                    // Fractional displacement under the minimum image (the C code's dx = dx - rint(dx))
                    let d = Vector3::new(fx - vx, fy - vy, fz - vz);
                    let dfrac = d.map(|v| v - v.round());

                    // To Cartesian and compare (the C code's transform + `if r < RADIUS`)
                    if cell.to_cartesian(dfrac).norm_squared() < radius2 {
                        counts[(ix * ny + iy) * nz + iz].fetch_add(1, Ordering::Relaxed);
                    }
                }
            }
        }
    }
}


// ─── 主函数 ──────────────────────────────────────────────────────────────────

/// Calculate a hard-sphere spatial occupancy map from a trajectory.
///
/// Each voxel accumulates the total count of (frame, atom) pairs where
/// the atom lies within `params.radius` Å of the voxel centre.
///
/// Returns `Err` if a parameter is out of range, the trajectory is empty, a frame has no periodic cell, or
/// `radius` exceeds the minimum-image bound (half the smallest interplanar spacing) of
/// any frame — beyond it a voxel sees the same atom through several images, and only
/// the nearest would be counted.
pub fn calc_cube_radius(
    traj: &Trajectory,
    params: &CubeRadiusParams,
) -> ferro_core::Result<CubeRadiusResult> {
    let mut acc = CubeRadiusAccumulator::new(params)?;
    acc.push(&traj.frames)?;
    acc.finish()
}

/// [`calc_cube_radius`] for frames that come one chunk at a time, such as a trajectory read
/// frame by frame: `new`, then `push` every frame in order, then `finish`, which gives
/// `calc_cube_radius`'s result to the bit (review 2026-12-10 F8-1, D2 step 2).
pub struct CubeRadiusAccumulator {
    params: CubeRadiusParams,
    n_frames: usize,
    /// The tightest frame and its bound, once a frame's minimum-image bound is below the
    /// radius: the counting stops, and `finish` names it
    exceeded: Option<(usize, f64)>,
    /// Set from the first frame
    state: Option<RadiusState>,
}

/// What a [`CubeRadiusAccumulator`] takes from its first frame, and its counts.
struct RadiusState {
    ref_cell: ferro_core::Cell,
    /// Selected atoms of the first frame
    n_atoms: usize,
    /// One count grid shared by every thread, frames taken one at a time: a grid per frame in
    /// flight (2 x the thread count, review of 386d77a) or per thread (review of 5ad19ad) ran a
    /// map near the voxel cap to tens of GB on many cores. The counts are whole numbers, so the
    /// order the threads add them in changes no bit of the product
    counts: Vec<AtomicU64>,
    avg: AvgFrame,
}

impl CubeRadiusAccumulator {
    pub fn new(params: &CubeRadiusParams) -> ferro_core::Result<Self> {
        params.validate()?;
        Ok(Self { params: params.clone(), n_frames: 0, exceeded: None, state: None })
    }

    /// Counts `frames`, the next ones in order. Each frame is checked as it comes, its errors
    /// naming it by its number in the whole stream.
    /// An error leaves the accumulator part-way through `frames`: drop it, push and finish no more.
    pub fn push(&mut self, frames: &[Frame]) -> ferro_core::Result<()> {
        let params = &self.params;
        let mut pcs = Vec::with_capacity(frames.len());
        for frame in frames {
            let k = self.n_frames;
            let pc = check::periodic_cell_at(k, frame)?;
            let st = match &mut self.state {
                Some(st) => st,
                None => {
                    let n_atoms = select_atoms(frame, params.elements.as_deref())?.len();
                    self.state.insert(RadiusState {
                        ref_cell: frame.cell.clone().expect("periodic_cell_at: the frame has a cell"),
                        n_atoms,
                        counts: (0..params.nx * params.ny * params.nz).map(|_| AtomicU64::new(0)).collect(),
                        avg: AvgFrame::default(),
                    })
                }
            };
            let bound = pc.mic_bound();
            if params.radius > bound && self.exceeded.is_none_or(|(_, b)| bound < b) {
                self.exceeded = Some((k, bound));
            }
            st.avg.push(frame);
            pcs.push(pc);
            self.n_frames += 1;
        }
        // Past the bound the counts are wrong, and finish refuses them
        let (Some(st), None) = (&self.state, self.exceeded) else { return Ok(()) };
        frames.par_iter().zip(&pcs).for_each(|(f, pc)| process_frame(&st.counts, f, pc, params));
        Ok(())
    }

    /// The map of the frames pushed.
    pub fn finish(self) -> ferro_core::Result<CubeRadiusResult> {
        let Some(RadiusState { ref_cell, n_atoms, counts, avg }) = self.state else {
            return Err(ChemError("trajectory is empty".into()));
        };
        let params = self.params;
        if let Some((i, bound)) = self.exceeded {
            // check::within_mic_bound's words, for the tightest frame as it names it
            return Err(ChemError(format!(
                "radius {:.3} Å exceeds the minimum-image bound {bound:.3} Å of the cell (frame {i})",
                params.radius
            )));
        }
        let data = Array3::from_shape_vec(
            (params.nx, params.ny, params.nz),
            counts.into_iter().map(|c| c.into_inner() as f64).collect(),
        ).expect("one count per voxel");

        let cube = cube_from_grid(avg, &ref_cell, data);

        Ok(CubeRadiusResult { cube, n_frames: self.n_frames, n_atoms, params })
    }
}

// ─── 测试 ────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use ferro_core::{Atom, Cell, Frame, Trajectory};
    use nalgebra::Vector3;

    fn make_traj(positions: Vec<(f64, f64, f64)>, elements: Vec<&str>) -> Trajectory {
        let cell = Cell::from_lengths_angles(10.0, 10.0, 10.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        for (pos, elem) in positions.iter().zip(elements.iter()) {
            frame.add_atom(Atom::new(*elem, Vector3::new(pos.0, pos.1, pos.2)));
        }
        let mut traj = Trajectory::new();
        traj.frames.push(frame);
        traj
    }

    // 审查 B-2：占据按体素中心判定，格点 i 须写在 origin + i·spacing = 体素中心
    #[test]
    fn test_grid_point_sits_on_voxel_centre() {
        let atom = Vector3::new(3.75, 6.25, 1.25); // 4³ 网格、spacing 2.5 时体素 (1,2,0) 的中心
        let traj = make_traj(vec![(atom.x, atom.y, atom.z)], vec!["Li"]);
        let params = CubeRadiusParams { nx: 4, ny: 4, nz: 4, radius: 1.0, elements: None };
        let cube = calc_cube_radius(&traj, &params).unwrap().cube;
        assert!(cube.get(1, 2, 0) > 0.0, "原子应占据体素 (1,2,0)");
        let at = cube.origin + cube.spacing.transpose() * Vector3::new(1.0, 2.0, 0.0);
        assert!((at - atom).norm() < 1e-10, "被占据的格点应在原子上，实得 {at:?}");
    }

    #[test]
    fn test_no_cell_returns_none() {
        let mut frame = Frame::default();
        frame.add_atom(Atom::new("Li", Vector3::zeros()));
        let mut traj = Trajectory::new();
        traj.frames.push(frame);
        let params = CubeRadiusParams { nx: 10, ny: 10, nz: 10, ..Default::default() };
        assert!(calc_cube_radius(&traj, &params).is_err());
    }

    #[test]
    fn test_atom_marks_nearby_voxels() {
        // 10Å 立方盒子，10×10×10 网格 → voxel 边长 1Å
        // 原子在 (5,5,5)，radius=1.2Å → 应标记以 (5,5,5) 为中心的若干 voxel
        let traj = make_traj(vec![(5.0, 5.0, 5.0)], vec!["Li"]);
        let params = CubeRadiusParams {
            nx: 10, ny: 10, nz: 10, radius: 1.2, elements: None,
        };
        let res = calc_cube_radius(&traj, &params).unwrap();
        // 原子所在 voxel (5,5,5)（中心在 5.5Å，原子在 5.0Å，距离 0.5Å < 1.2Å）→ 应被标记
        assert!(res.cube.get(5, 5, 5) > 0.0);
        // 远处 voxel (0,0,0)（中心在 0.5Å）距离 > 1.2Å → 应为 0
        assert_eq!(res.cube.get(0, 0, 0), 0.0);
    }

    #[test]
    fn test_multi_frame_accumulates() {
        // 同一位置的两帧 → 计数翻倍
        let cell = Cell::from_lengths_angles(10.0, 10.0, 10.0, 90.0, 90.0, 90.0).unwrap();
        let mut traj = Trajectory::new();
        for _ in 0..2 {
            let mut frame = Frame::with_cell(cell.clone(), [true; 3]);
            frame.add_atom(Atom::new("Li", Vector3::new(5.0, 5.0, 5.0)));
            traj.frames.push(frame);
        }
        let params = CubeRadiusParams {
            nx: 10, ny: 10, nz: 10, radius: 1.2, elements: None,
        };
        let res1 = calc_cube_radius(&{
            let mut t = Trajectory::new();
            t.frames.push(traj.frames[0].clone());
            t
        }, &params).unwrap();
        let res2 = calc_cube_radius(&traj, &params).unwrap();
        // 两帧计数应恰好是单帧的两倍
        for ix in 0..10 { for iy in 0..10 { for iz in 0..10 {
            assert!((res2.cube.get(ix,iy,iz) - 2.0 * res1.cube.get(ix,iy,iz)).abs() < 1e-10);
        }}}
        assert_eq!(res2.n_frames, 2);
    }

    #[test]
    fn test_element_filter() {
        // 两个原子：Li 在 (5,5,5)，O 在 (1,1,1)；只统计 Li
        let traj = make_traj(vec![(5.0, 5.0, 5.0), (1.0, 1.0, 1.0)], vec!["Li", "O"]);
        let params = CubeRadiusParams {
            nx: 10, ny: 10, nz: 10,
            radius: 1.2,
            elements: Some(vec!["Li".to_string()]),
        };
        let res = calc_cube_radius(&traj, &params).unwrap();
        // O 所在区域（voxel (1,1,1) 中心 1.5Å）距离 O (1,1,1) 约 0.87Å < 1.2Å
        // 但 Li 与之距离 ≈ 6.9Å > 1.2Å，所以 voxel (1,1,1) 应为 0
        assert_eq!(res.cube.get(1, 1, 1), 0.0);
        // Li 附近 voxel (5,5,5) 应有计数
        assert!(res.cube.get(5, 5, 5) > 0.0);
        assert_eq!(res.n_atoms, 1);
    }

    #[test]
    fn test_periodic_wrap() {
        // 原子在 (10.5, 5.0, 5.0) → 分数 (1.05, 0.5, 0.5) → 折叠到 (0.05, 0.5, 0.5)
        // 等同于原子在 (0.5, 5.0, 5.0)，voxel (0,5,5) 中心在 0.5Å，距离 0Å < radius
        let traj = make_traj(vec![(10.5, 5.0, 5.0)], vec!["Li"]);
        let params = CubeRadiusParams {
            nx: 10, ny: 10, nz: 10, radius: 1.2, elements: None,
        };
        let res = calc_cube_radius(&traj, &params).unwrap();
        // voxel (0,5,5) 的中心在 (0.5, 5.5, 5.5)Å，原子在 (0.5, 5.0, 5.0)Å
        // 距离 = sqrt(0 + 0.25 + 0.25) ≈ 0.71Å < 1.2Å → 应被标记
        assert!(res.cube.get(0, 5, 5) > 0.0);
    }

    #[test]
    fn test_search_range_cubic() {
        // 10Å 立方盒子，10 voxel，radius=1.5Å → 每轴搜索 ceil(1.5/1.0)+1 = 3
        let cell = Cell::from_lengths_angles(10.0, 10.0, 10.0, 90.0, 90.0, 90.0).unwrap();
        let (sx, sy, sz) = search_range(&PeriodicCell::new(&cell, [true; 3]).unwrap(), 1.5, 10, 10, 10);
        assert!(sx >= 2 && sy >= 2 && sz >= 2);
    }

    #[test]
    fn test_grid_shape() {
        let traj = make_traj(vec![(5.0, 5.0, 5.0)], vec!["Li"]);
        let params = CubeRadiusParams { nx: 4, ny: 5, nz: 6, radius: 0.7, elements: None };
        let res = calc_cube_radius(&traj, &params).unwrap();
        assert_eq!(res.cube.shape, [4, 5, 6]);
    }

    /// 对照：照 `code1/cube_radius.c` 遍历**全部** voxel，最小像取分数坐标 rint，
    /// 距离 < radius 记 1。没有搜索窗，也就没有折叠
    fn brute_force(traj: &Trajectory, n: [usize; 3], radius: f64) -> Vec<f64> {
        let mut rho = vec![0.0; n[0] * n[1] * n[2]];
        for frame in &traj.frames {
            let cell = frame.cell.as_ref().unwrap();
            for atom in frame.atoms() {
                let f = cell.cartesian_to_fractional(atom.position).unwrap();
                for ix in 0..n[0] {
                    for iy in 0..n[1] {
                        for iz in 0..n[2] {
                            let v = Vector3::new(
                                (ix as f64 + 0.5) / n[0] as f64,
                                (iy as f64 + 0.5) / n[1] as f64,
                                (iz as f64 + 0.5) / n[2] as f64,
                            );
                            let d = (f - v).map(|x| x - x.round());
                            if (cell.matrix.transpose() * d).norm() < radius {
                                rho[(ix * n[1] + iy) * n[2] + iz] += 1.0;
                            }
                        }
                    }
                }
            }
        }
        rho
    }

    #[test]
    fn test_matches_brute_force_when_the_window_exceeds_the_grid() {
        let cubic = make_traj(vec![(1.3, 7.9, 4.4)], vec!["Li"]);
        // 三斜、两帧、多原子，坐标有越出胞的
        let tri = {
            let cell = Cell::from_lengths_angles(9.0, 11.0, 8.0, 80.0, 105.0, 70.0).unwrap();
            let mut traj = Trajectory::new();
            for shift in [0.0, 0.37] {
                let mut f = Frame::with_cell(cell.clone(), [true; 3]);
                for p in [(0.2, 0.1, 0.3), (5.5 + shift, 9.8, -1.2), (12.1, -3.0, 7.7 - shift)] {
                    f.add_atom(Atom::new("Li", Vector3::new(p.0, p.1, p.2)));
                }
                traj.frames.push(f);
            }
            traj
        };
        // (轨迹, 网格, radius)：4³ 与 40³ 配 4.9 是登记的复现；窗口小于网格的普通情形
        // 也要一致；非立方网格各轴分别超或不超
        for (name, traj, n, r) in [
            ("4³ r4.9", &cubic, [4, 4, 4], 4.9),
            ("40³ r4.9", &cubic, [40, 40, 40], 4.9),
            ("20³ r1.2", &cubic, [20, 20, 20], 1.2),
            ("tri 6×30×5 r3", &tri, [6, 30, 5], 3.0),
        ] {
            let params = CubeRadiusParams { nx: n[0], ny: n[1], nz: n[2], radius: r, ..Default::default() };
            let got = calc_cube_radius(traj, &params).unwrap().cube.data;
            let want = brute_force(traj, n, r);
            let bad = got.iter().zip(&want).filter(|(g, w)| g != w).count();
            assert_eq!(bad, 0, "{name}：{bad} 个 voxel 与全遍历不同（max {} vs {}）",
                got.iter().cloned().fold(0.0, f64::max), want.iter().cloned().fold(0.0, f64::max));
        }
    }

    #[test]
    fn test_radius_beyond_minimum_image_is_an_error() {
        // 半径超过半个面间距：一个 voxel 经几个镜像都在半径内，只计最近的那个就少算了。
        // 以前这两种情形照算（旧测试还把它们当作与全遍历一致的用例）
        let cubic = make_traj(vec![(1.3, 7.9, 4.4)], vec!["Li"]);
        let params = CubeRadiusParams { nx: 12, ny: 12, nz: 12, radius: 7.0, ..Default::default() };
        let msg = format!("{}", calc_cube_radius(&cubic, &params).err().expect("应报错"));
        assert!(msg.contains("minimum-image bound 5.000"), "应点名上界，实际：{msg}");
        let params = CubeRadiusParams { radius: 5.0, ..params };
        assert!(calc_cube_radius(&cubic, &params).is_ok(), "恰好等于上界可以");
    }

    /// Pushed one frame at a time: the whole call's grid to the count, and a radius past a later
    /// frame's bound names the tightest frame, as the whole check did (review 2026-12-10 D2 step 2)
    #[test]
    fn test_stream_matches_the_whole_call_and_names_the_tightest_frame() {
        let mut traj = Trajectory::new();
        for side in [12.0, 9.0, 11.0, 8.0, 10.0] {
            let cell = Cell::from_lengths_angles(side, side, side, 90.0, 90.0, 90.0).unwrap();
            let mut f = Frame::with_cell(cell, [true; 3]);
            f.add_atom(Atom::new("Li", Vector3::new(1.1, 2.2, 0.4)));
            traj.frames.push(f);
        }
        let push_each = |params: &CubeRadiusParams| {
            let mut acc = CubeRadiusAccumulator::new(params).unwrap();
            for f in &traj.frames {
                acc.push(std::slice::from_ref(f)).unwrap();
            }
            acc.finish()
        };
        let params = CubeRadiusParams { nx: 10, ny: 10, nz: 10, radius: 2.9, ..Default::default() };
        let whole = calc_cube_radius(&traj, &params).unwrap();
        let got = push_each(&params).unwrap();
        assert_eq!(got.cube.data, whole.cube.data);
        assert_eq!(got.cube.frame.positions(), whole.cube.frame.positions());
        let params = CubeRadiusParams { radius: 4.6, ..params };
        let err = push_each(&params).err().unwrap().to_string();
        assert!(err.contains("radius 4.600 Å exceeds the minimum-image bound 4.000 Å of the cell (frame 3)"), "{err}");
    }

    #[test]
    fn test_search_window_follows_each_frames_cell() {
        // NPT：第二帧晶胞缩到一半，窗口若仍按第一帧算会漏 voxel；与全遍历逐 voxel 对
        let big = Cell::from_lengths_angles(12.0, 12.0, 12.0, 90.0, 90.0, 90.0).unwrap();
        let small = Cell::from_lengths_angles(6.0, 6.0, 6.0, 90.0, 90.0, 90.0).unwrap();
        let mut traj = Trajectory::new();
        for cell in [big, small] {
            let mut f = Frame::with_cell(cell, [true; 3]);
            f.add_atom(Atom::new("Li", Vector3::new(1.1, 2.2, 0.4)));
            traj.frames.push(f);
        }
        let n = [30, 30, 30];
        let params = CubeRadiusParams { nx: 30, ny: 30, nz: 30, radius: 2.9, ..Default::default() };
        let got = calc_cube_radius(&traj, &params).unwrap().cube.data;
        assert_eq!(got, brute_force(&traj, n, 2.9));
    }

    #[test]
    fn test_single_atom_counts_each_voxel_at_most_once() {
        // 登记的复现：10 Å 立方胞、单原子单帧、radius 4.9，以前 4³ 网格 max = 8
        let traj = make_traj(vec![(5.0, 5.0, 5.0)], vec!["Li"]);
        for n in [4, 40] {
            let params = CubeRadiusParams { nx: n, ny: n, nz: n, radius: 4.9, ..Default::default() };
            let data = calc_cube_radius(&traj, &params).unwrap().cube.data;
            let max = data.iter().cloned().fold(0.0, f64::max);
            assert_eq!(max, 1.0, "{n}³：单原子单帧任一 voxel 至多计 1 次");
        }
    }

    /// An element filter that matches nothing is an error, not a grid of zeros
    #[test]
    fn an_empty_selection_is_an_error() {
        let traj = make_traj(vec![(5.0, 5.0, 5.0)], vec!["Li"]);
        let params = CubeRadiusParams { nx: 4, ny: 4, nz: 4, elements: Some(vec!["Na".into()]), ..Default::default() };
        let err = calc_cube_radius(&traj, &params).err().unwrap().to_string();
        assert!(err.contains("no atom of element Na in the first frame"), "{err}");
    }
}
