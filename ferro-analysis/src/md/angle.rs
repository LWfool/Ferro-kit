//! Bond angle distribution calculation and output.
//!
//! Three-atom angle A-B-C with B as the center atom.
//! Automatically enumerates all chemical element triplets.
//!
//! Canonical key `"ElemA-ElemCenter-ElemC"`:
//!   - B is always the center; endpoints sorted by atomic number, Z(A) ≤ Z(C).
//!   - Symmetric pairs (e.g. Si-O-Si) are not double-counted: enumeration requires A_idx < C_idx.
//!
//! `rcut_ab`: cutoff from end atom A to center; `rcut_bc`: from end atom C to center.
//! Which physical end is "A" comes from `AngleParams::ends` — the order the caller wrote
//! `-a`/`-c` — falling back to the canonical (Z, symbol) order when the triplet was not
//! named. When both end atoms are the same type, `min(rcut_ab, rcut_bc)` is used for both.
//!
//! Counting: each geometric angle once (a PO₄ tetrahedron gives 6 O-P-O angles, not 12).
//! `code1/dump2analysis` enumerates ordered end pairs instead, so its histogram is exactly
//! twice this one whenever both ends are the same type; `p` and the peak positions are equal.
//!
//! Parallelism: per-frame `par_iter().fold().reduce()`. The histograms are integer counts,
//! so the thread schedule cannot change the sum; gr, which sums floats, goes through
//! `util::par_map_in_order` instead.
//! Algorithm reference: code1/angle.c (`EstimateAngle`).

use crate::check;
use ferro_core::ChemError;
use crate::neighbor::NeighborList;
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap};
use ferro_core::{Table, Trajectory};
use super::gr::{GroupBy, group_key, sorted_types};
use ferro_core::data::elements::canonical_cmp;

// ─── 内部辅助 ─────────────────────────────────────────────────────────────────

/// Construct a canonical triplet key `"ElemA-ElemCenter-ElemC"` with A ≤ C in
/// [`canonical_cmp`] order: by Z, then by string, so pseudo-element labels sharing a Z
/// still order deterministically.
pub(crate) fn canonical_triplet(a: &str, b: &str, c: &str) -> String {
    if canonical_cmp(a, c).is_gt() { format!("{}-{}-{}", c, b, a) } else { format!("{}-{}-{}", a, b, c) }
}

/// Sort triplet keys by centre, then left end, then right end, each in [`canonical_cmp`]
/// order (Z, then string, so pseudo-element labels sharing a Z order deterministically).
fn sort_triplet_keys(map: &BTreeMap<String, Vec<u64>>) -> Vec<String> {
    let mut keys: Vec<String> = map.keys().cloned().collect();
    keys.sort_by(|ka, kb| {
        let ((a1, b1, c1), (a2, b2, c2)) = (split_triplet(ka), split_triplet(kb));
        canonical_cmp(b1, b2).then_with(|| canonical_cmp(a1, a2)).then_with(|| canonical_cmp(c1, c2))
    });
    keys
}

// ─── 参数 ────────────────────────────────────────────────────────────────────

/// Parameters for bond angle distribution calculation.
#[derive(Debug, Clone)]
pub struct AngleParams {
    /// Distance cutoff from end atom A to the center B \[Å\] (default: 2.3).
    ///
    /// Which physical end counts as "A" is decided by `ends`: when the caller names the
    /// triplet, A is the end they wrote first; otherwise A is the lower-Z end.
    pub rcut_ab: f64,
    /// Distance cutoff from end atom C to the center B \[Å\] (default: 2.3). See `rcut_ab`.
    pub rcut_bc: f64,
    /// Lower edge of the histogram \[degrees\] (default: 0.0)
    pub angle_min: f64,
    /// Upper edge of the histogram \[degrees\] (default: 180.0)
    pub angle_max: f64,
    /// Histogram bin width \[degrees\] (default: 0.1, same as code1 180/1800 split)
    pub d_angle: f64,
    /// Whether triplets are resolved over elements or site labels (default: `Element`)
    pub group_by: GroupBy,
    /// End-atom order exactly as the caller wrote it — `(A, C)` from `-a`/`-c` (or `-x`/`-z`).
    ///
    /// `rcut_ab` is applied to A and `rcut_bc` to C. Without this the two cutoffs would
    /// be handed out by the canonical (Z, symbol) order, which silently ignores the order
    /// the caller typed: `-a Zn -b O -c P --rcut-ab 2.5 --rcut-bc 2.0` would give 2.5 to
    /// P, because Z(P)=15 < Z(Zn)=30.
    ///
    /// `None` (the default, and the only option when scanning every triplet at once) falls
    /// back to the canonical order. Ignored when both ends are the same type — see
    /// `calc_angle`.
    pub ends: Option<(String, String)>,
}

impl AngleParams {
    /// Value ranges that do not depend on the trajectory; the CLI calls this
    /// before reading the first file, and the `calc_*` entry calls it again.
    pub fn validate(&self) -> ferro_core::Result<()> {
        check::positive("rcut-ab", self.rcut_ab)?;
        check::positive("rcut-bc", self.rcut_bc)?;
        check::positive("d-angle", self.d_angle)?;
        check::non_negative("angle-min", self.angle_min)?;
        check::ordered("angle-min", self.angle_min, "angle-max", self.angle_max)?;
        check::holds_a_bin("angle range", self.angle_min, self.angle_max, "d-angle", self.d_angle)?;
        // 写成「合法则放行」，NaN 落到报错分支（同 check.rs）
        if self.angle_max <= 180.0 { return Ok(()); }
        Err(ChemError(format!("angle-max must be <= 180, got {}", self.angle_max)))
    }
}

impl Default for AngleParams {
    fn default() -> Self {
        AngleParams {
            rcut_ab: 2.3,
            rcut_bc: 2.3,
            angle_min: 0.0,
            angle_max: 180.0,
            d_angle: 0.1,
            group_by: GroupBy::default(),
            ends: None,
        }
    }
}

// ─── 结果 ────────────────────────────────────────────────────────────────────

/// Result of a bond angle distribution calculation.
///
/// Key format: `"ElemA-ElemCenter-ElemC"` with Z(ElemA) ≤ Z(ElemC).
/// The histogram stores raw integer counts accumulated over all frames.
#[derive(Debug, Clone)]
pub struct AngleResult {
    /// Bin-centre angles \[degrees\]
    pub angle: Vec<f64>,
    /// Raw count histogram per triplet key
    pub hist: BTreeMap<String, Vec<u64>>,
    pub n_frames: usize,
    /// Atoms per frame (all atoms; angle has no element filter)
    pub n_atoms: usize,
    pub params: AngleParams,
    /// Types present (elements or site labels), sorted by (Z, string)
    pub elements: Vec<String>,
}

// ─── 计算 ────────────────────────────────────────────────────────────────────

/// Compute bond angle distribution for all element triplets (A-B-C, B = center).
///
/// All possible center elements B and endpoint pairs (A, C) are considered
/// automatically; no manual selection is needed.
///
/// Returns `Err`, each with its own message, if:
/// - a parameter is out of range ([`AngleParams::validate`])
/// - the trajectory is empty
/// - any frame is missing a cell
/// - no valid angle triplets are found
///
/// # Canonical key and counting convention
/// For a given B center, its neighbors are enumerated as unordered pairs
/// `(α, β)` with `α_global_index < β_global_index` to avoid double-counting.
/// The canonical key uses Z(ElemA) ≤ Z(ElemC).
///
/// Each geometric angle is therefore counted **once**: a PO₄ tetrahedron contributes 6
/// O-P-O angles, not 12. `code1/dump2analysis -m angle` instead enumerates ordered end
/// pairs and counts (O₁,P,O₂) and (O₂,P,O₁) separately, so its histogram is exactly
/// twice this one whenever the two ends are the same type (for A ≠ C the two agree).
/// The factor cancels out of `p` and the peak positions.
///
/// # Cutoff assignment
/// `rcut_ab` goes to end A and `rcut_bc` to end C, where A/C are taken from
/// `params.ends` when the caller named the triplet, and from the canonical (Z, symbol)
/// order otherwise. When both ends are the same type, which one is "A" would depend on
/// the neighbour enumeration order, so `min(rcut_ab, rcut_bc)` is applied to both —
/// the only assignment that gives a reproducible result.
pub fn calc_angle(traj: &Trajectory, params: &AngleParams) -> ferro_core::Result<AngleResult> {
    params.validate()?;
    if traj.frames.is_empty() {
        return Err(ChemError("trajectory is empty".into()));
    }

    // validate guarantees angle_min < angle_max and d_angle > 0, so at least one bin.
    // Everything downstream (histogram, bin centres, header) uses the width actually used
    let (n_bins, d_angle) = super::util::bins(params.angle_min, params.angle_max, params.d_angle);
    let params = &AngleParams { d_angle, ..params.clone() };
    let n_frames = traj.frames.len();

    // 类型列表（元素或位点标签），按 (Z, 字符串) 排序：字符串二级比较使同 Z 的
    // 多个标签（O_f / O_b_P_P）顺序可复现，而非随 HashSet 迭代序漂移。
    let first_frame = &traj.frames[0];
    let by = params.group_by;
    // Every frame's types, not the first frame's: a label that first appears later used to
    // skip the '-' check (and be split wrongly) and to be missing from `elements` (review
    // 2026-10-30 A2-L7). Unlike gr, the set may change between frames (labels from
    // `ferro net --export-traj` do): angle counts no per-type normalisation
    let mut elements: Vec<String> = Vec::new();
    for f in &traj.frames {
        for t in sorted_types(f, by)? {
            if !elements.contains(&t) {
                elements.push(t);
            }
        }
    }
    elements.sort_by(|a, b| canonical_cmp(a, b));

    // Beyond the minimum-image bound each pair sees only its nearest image, so neighbours are missed
    let (rcut_name, max_rcut) = if params.rcut_ab >= params.rcut_bc {
        ("rcut-ab", params.rcut_ab)
    } else {
        ("rcut-bc", params.rcut_bc)
    };
    let cells = check::all_periodic_cells(traj, Some((rcut_name, max_rcut)))?;

    // 并行逐帧计数：每个线程独立维护局部直方图，最后 reduce 合并
    let init = || BTreeMap::<String, Vec<u64>>::new();

    let total_hist: BTreeMap<String, Vec<u64>> = traj.frames.par_iter().zip(cells.par_iter())
        .fold(init, |mut h, (frame, pc)| {
            let n = frame.n_atoms();

            // 每帧构建 linked-cell list，将邻居搜索从 O(N²) 降至 O(N)
            let cl = NeighborList::build(frame.positions(), pc, max_rcut)
                .expect("checked against every frame's minimum-image bound at the entry");

            // The frame's types in canonical order and each atom's index into them: ordering
            // two ends is then comparing two integers, and a triplet is counted under three of
            // them until the frame is done — not a canonical_cmp element-table scan and a
            // format! per angle (review R3-4)
            let keys: Vec<&str> = frame.atoms().map(|a| group_key(a, by)).collect();
            let mut types = keys.clone();
            types.sort_unstable();
            types.dedup();
            types.sort_by(|a, b| canonical_cmp(a, b));
            let index: HashMap<&str, usize> = types.iter().enumerate().map(|(k, &t)| (t, k)).collect();
            let ti: Vec<usize> = keys.iter().map(|k| index[k]).collect();
            let mut local: HashMap<(usize, usize, usize), Vec<u64>> = HashMap::new();

            let mut neighbors = Vec::new();
            for b_idx in 0..n {
                // Only the 27 adjacent bins are searched: ~30 atoms on average, not all N
                cl.neighbors_into(b_idx, &mut neighbors);

                // 枚举所有无序邻居对 (ai, ci)，ai < ci，避免重复计数
                let nn = neighbors.len();
                for ai in 0..nn {
                    for ci in (ai + 1)..nn {
                        let (a_idx, a_dist, a_vec) = neighbors[ai];
                        let (c_idx, c_dist, c_vec) = neighbors[ci];

                        // 规范排序：低 Z 端 → rcut_ab，高 Z 端 → rcut_bc
                        // 相同元素两端使用 min(rcut_ab, rcut_bc)
                        // The same canonical_cmp order as canonical_triplet (`types` is sorted
                        // by it); otherwise which of two same-Z labels gets rcut_ab would
                        // follow neighbour order
                        let (a_t, c_t) = (ti[a_idx], ti[c_idx]);
                        let (lo_t, lo_dist, lo_vec, hi_t, hi_dist, hi_vec) =
                            if a_t <= c_t {
                                (a_t, a_dist, a_vec, c_t, c_dist, c_vec)
                            } else {
                                (c_t, c_dist, c_vec, a_t, a_dist, a_vec)
                            };
                        let (lo_elem, hi_elem) = (types[lo_t], types[hi_t]);

                        let (rcut_lo, rcut_hi) = if lo_t == hi_t {
                            // 两端同类型时谁被排成 lo 取决于邻居枚举顺序，
                            // 只有取两者较小值才能给出可复现的结果
                            let m = params.rcut_ab.min(params.rcut_bc);
                            (m, m)
                        } else {
                            match &params.ends {
                                // The caller named the triplet: --rcut-ab belongs to the end written first.
                                // A swap is needed only when the user's A lands on the hi end.
                                Some((ea, ec))
                                    if hi_elem == ea.as_str() && lo_elem == ec.as_str() =>
                                {
                                    (params.rcut_bc, params.rcut_ab)
                                }
                                _ => (params.rcut_ab, params.rcut_bc),
                            }
                        };

                        if lo_dist >= rcut_lo || hi_dist >= rcut_hi { continue; }
                        // A coincident atom (the neighbour list keeps d = 0) has no bond
                        // direction: 0/0 would be NaN, which `as usize` puts in bin 0
                        if lo_dist == 0.0 || hi_dist == 0.0 { continue; }

                        // 计算夹角 A-B-C（vec_BA · vec_BC）
                        let dot = lo_vec[0]*hi_vec[0] + lo_vec[1]*hi_vec[1] + lo_vec[2]*hi_vec[2];
                        let cos_a = (dot / (lo_dist * hi_dist)).clamp(-1.0, 1.0);
                        let angle_deg = cos_a.acos().to_degrees();
                        // 直方图区间可由调用方收窄，区间外的角丢弃。上界取闭区间：
                        // 完全共线的三元组 acos(-1) 恰为 180.0，半开区间会把它整个丢掉
                        if angle_deg < params.angle_min || angle_deg > params.angle_max {
                            continue;
                        }
                        let bin = (((angle_deg - params.angle_min) / params.d_angle) as usize)
                            .min(n_bins - 1);

                        local.entry((lo_t, ti[b_idx], hi_t)).or_insert_with(|| vec![0u64; n_bins])[bin] += 1;
                    }
                }
            }
            // lo 已是低 Z 端，canonical_triplet 确保与其他调用点的键一致
            for ((lo_t, b_t, hi_t), counts) in local {
                let key = canonical_triplet(types[lo_t], types[b_t], types[hi_t]);
                let entry = h.entry(key).or_insert_with(|| vec![0u64; n_bins]);
                for (x, y) in entry.iter_mut().zip(&counts) { *x += y; }
            }
            h
        })
        .reduce(init, |mut a, b| {
            for (key, b_hist) in b {
                let entry = a.entry(key).or_insert_with(|| vec![0u64; n_bins]);
                for (x, y) in entry.iter_mut().zip(b_hist.iter()) { *x += y; }
            }
            a
        });

    if total_hist.is_empty() {
        return Err(ChemError(format!(
            "no triplet within the cutoffs (rcut-ab {}, rcut-bc {}) and the window [{}, {}] in any frame",
            params.rcut_ab, params.rcut_bc, params.angle_min, params.angle_max)));
    }

    // 角度轴（bin 中心）
    let angle: Vec<f64> = (0..n_bins)
        .map(|i| params.angle_min + (i as f64 + 0.5) * params.d_angle)
        .collect();

    Ok(AngleResult {
        angle, hist: total_hist, n_frames, n_atoms: first_frame.n_atoms(),
        params: params.clone(), elements,
    })
}

// ─── 输出函数 ────────────────────────────────────────────────────────────────

impl AngleResult {
    /// Projects the histogram into the long-format table the writers consume.
    ///
    /// One row per `(angle, triplet)`: columns `angle, end_a, center, end_c, count, p`.
    /// Same reasoning as `GrResult::to_tables` — the triplet becomes data, not column
    /// names, so trajectories with different compositions stack without alignment.
    ///
    /// Both a raw `count` and a normalised `p` are emitted. `count` is kept because the
    /// integer histogram is what `scripts/compare_angle.py` checks against
    /// dump2analysis bin for bin; `p` is what any plot actually wants.
    pub fn to_tables(&self) -> Vec<(String, Table)> {
        let keys = sort_triplet_keys(&self.hist);
        let n = self.angle.len();
        let rows = n * keys.len();

        let mut angle_col = Vec::with_capacity(rows);
        let mut a_col     = Vec::with_capacity(rows);
        let mut b_col     = Vec::with_capacity(rows);
        let mut c_col     = Vec::with_capacity(rows);
        let mut cnt_col   = Vec::with_capacity(rows);
        let mut p_col     = Vec::with_capacity(rows);

        for key in &keys {
            let (ea, centre, ec) = split_triplet(key);
            // A key is entered by its first count, so the total is at least 1
            let h = &self.hist[key];
            let total = h.iter().sum::<u64>() as f64;
            // One count per bin: h and the angle axis have the same length
            for (&angle, &c) in self.angle.iter().zip(h) {
                angle_col.push(angle);
                a_col.push(ea.to_string());
                b_col.push(centre.to_string());
                c_col.push(ec.to_string());
                cnt_col.push(c.to_string());
                p_col.push(c as f64 / total);
            }
        }

        let mut t = Table::new();
        t.push_num("angle", angle_col)
            .push_text("end_a", a_col)
            .push_text("center", b_col)
            .push_text("end_c", c_col)
            .push_text("count", cnt_col)
            .push_num("p", p_col);
        vec![("angle".to_string(), t)]
    }

    /// Parameter block: only what the whole batch shares. The types present differ per
    /// input, so they are the `species` column of `[inputs]`; in the header the first
    /// input would stand for all. No mean / std per triplet: a distribution with several
    /// coordination states (O-Al-O) has no meaningful single mean.
    pub fn meta_lines(&self) -> Vec<String> {
        let (end_a, end_c) = match &self.params.ends {
            Some((a, c)) => (format!("end A = {a}"), format!("end C = {c}")),
            None => ("low-Z end".to_string(), "high-Z end".to_string()),
        };
        vec![
            format!("rcut_ab  = {} Ang  ({end_a} to center)", self.params.rcut_ab),
            format!("rcut_bc  = {} Ang  ({end_c} to center)", self.params.rcut_bc),
            format!("angle    = {} .. {} deg", self.params.angle_min, self.params.angle_max),
            format!("d_angle  = {} deg", self.params.d_angle),
            "counting : each geometric angle once  \
             (code1/dump2analysis counts A-B-C twice when both ends are the same type)"
                .to_string(),
            format!("grouped by {}", match self.params.group_by {
                GroupBy::Element => "element",
                GroupBy::Label => "label",
            }),
        ]
    }
}

/// Split an `"A-B-C"` triplet key into its three type names: split_once('-') gives
/// (A, "B-C"), a second one gives (B, C). Every key is made by [`canonical_triplet`], so a key
/// that is not a triplet does not occur (review 2026-11-06 A4-6: the helper had two forms, one
/// for the sort and one for the table, each with a fallback for that case).
fn split_triplet(k: &str) -> (&str, &str, &str) {
    let (a, rest) = k.split_once('-').expect("an A-B-C key");
    let (b, c) = rest.split_once('-').expect("an A-B-C key");
    (a, b, c)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ferro_core::{Atom, Cell, Frame, Trajectory};
    use nalgebra::Vector3;

    /// 简单 O-Si-O 三原子分子（非周期），验证角度计算
    /// Si 在原点，两个 O 分别在 (2, 0, 0) 和 (0, 2, 0) → 角度 90°
    fn make_90deg_angle() -> Trajectory {
        // 用大盒子模拟非周期性（cell 存在但 pbc 等同于真空）
        let cell = Cell::from_lengths_angles(20.0, 20.0, 20.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("Si", Vector3::new(0.0, 0.0, 0.0)));
        frame.add_atom(Atom::new("O",  Vector3::new(1.6, 0.0, 0.0)));  // O-Si 键长 1.6 Å
        frame.add_atom(Atom::new("O",  Vector3::new(0.0, 1.6, 0.0)));
        Trajectory::from_frame(frame)
    }

    /// 线形分子：中心原子和两端原子在一条线上 → 角度 180°
    fn make_180deg_angle() -> Trajectory {
        let cell = Cell::from_lengths_angles(20.0, 20.0, 20.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("Si", Vector3::new(0.0, 0.0, 0.0)));
        frame.add_atom(Atom::new("O",  Vector3::new( 1.6, 0.0, 0.0)));
        frame.add_atom(Atom::new("O",  Vector3::new(-1.6, 0.0, 0.0)));
        Trajectory::from_frame(frame)
    }

    /// A range narrower than one step is refused up front, as gr does (review C-11)
    #[test]
    fn test_range_narrower_than_one_bin_is_an_error() {
        let p = AngleParams { angle_min: 100.0, angle_max: 100.5, d_angle: 1.0, ..Default::default() };
        let err = p.validate().unwrap_err().to_string();
        assert!(err.contains("angle range [100, 100.5] is narrower than one d-angle = 1 bin"), "{err}");
    }

    /// The one angle of `key`'s histogram: (bin centre, total count)
    fn single_angle(res: &AngleResult, key: &str) -> (f64, u64) {
        let h = &res.hist[key];
        let i = h.iter().position(|&c| c > 0).expect("a non-empty bin");
        (res.angle[i], h.iter().sum())
    }

    #[test]
    fn test_angle_90deg() {
        let traj = make_90deg_angle();
        let params = AngleParams { rcut_ab: 2.0, rcut_bc: 2.0, d_angle: 1.0, ..Default::default() };
        let res = calc_angle(&traj, &params).unwrap();

        // 键 "O-Si-O"：Z(O)=8 < Z(Si)=14，规范 key 为 "O-Si-O"
        let key = "O-Si-O";
        assert!(res.hist.contains_key(key), "missing key {}", key);

        let (theta, n) = single_angle(&res, key);
        assert!((theta - 90.0).abs() < 1.0, "expected ~90°, got {theta:.2}°");
        assert_eq!(n, 1, "should have exactly 1 angle pair");
        // [inputs] 的 atoms 列读它；旧代码填的是类型数（2），见审查 B-4
        assert_eq!(res.n_atoms, 3, "n_atoms 应为原子数而非类型数");
    }

    /// Review R4-6: a second Si on top of the first is a neighbour at d = 0; a triplet
    /// with that leg has no angle and must not land in bin 0 as NaN.
    #[test]
    fn test_coincident_atom_has_no_angle() {
        let mut traj = make_90deg_angle();
        traj.frames[0].add_atom(Atom::new("Si", Vector3::new(0.0, 0.0, 0.0)));
        let params = AngleParams { rcut_ab: 2.0, rcut_bc: 2.0, d_angle: 1.0, ..Default::default() };
        let res = calc_angle(&traj, &params).unwrap();
        let (theta, n) = single_angle(&res, "O-Si-O");
        assert!((theta - 90.0).abs() < 1.0 && n == 2, "one O-Si-O per Si: {theta} x {n}");
        assert!(!res.hist.keys().any(|k| k.ends_with("-Si-Si") || k.starts_with("Si-Si-")),
                "no triplet with a zero-length leg: {:?}", res.hist.keys().collect::<Vec<_>>());
    }

    #[test]
    fn test_angle_180deg() {
        let traj = make_180deg_angle();
        let params = AngleParams { rcut_ab: 2.0, rcut_bc: 2.0, d_angle: 1.0, ..Default::default() };
        let res = calc_angle(&traj, &params).unwrap();

        let (theta, n) = single_angle(&res, "O-Si-O");
        assert!((theta - 180.0).abs() < 1.0, "expected ~180°, got {theta:.2}°");
        assert_eq!(n, 1);
    }

    #[test]
    fn test_canonical_key_order() {
        // 无论 a, c 哪个先放，规范 key 应以低 Z 在前
        // O(Z=8), Si(Z=14)：canonical = "O-Si-O" 或 "Si-O-Si"，不是 "Si-O-O" 或 "O-Si-Si"
        assert_eq!(canonical_triplet("Si", "O", "Si"), "Si-O-Si");
        assert_eq!(canonical_triplet("Si", "O", "O"), "O-O-Si");  // Z(O)=8 < Z(Si)=14
        assert_eq!(canonical_triplet("O",  "Si", "O"), "O-Si-O");
        assert_eq!(canonical_triplet("P",  "O", "Si"), "Si-O-P"); // Z(Si)=14 < Z(P)=15
    }

    #[test]
    fn test_angle_no_double_counting() {
        // 90° 系统只有 1 个有效 (A, B, C) 三元组（A_idx < C_idx 约束）
        let traj = make_90deg_angle();
        let params = AngleParams::default();
        let res = calc_angle(&traj, &params).unwrap();
        let total: u64 = res.hist["O-Si-O"].iter().sum();
        assert_eq!(total, 1, "should count exactly 1 unordered O-O pair around Si");
    }

    #[test]
    fn test_rcut_filters_distant_atoms() {
        // Si 在原点，一个 O 在 1.6 Å（近），另一个 O 在 4.0 Å（远）
        // 用 rcut=2.3 Å 时，远端 O 不在截断内，不应形成角度
        let cell = Cell::from_lengths_angles(20.0, 20.0, 20.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("Si", Vector3::new(0.0, 0.0, 0.0)));
        frame.add_atom(Atom::new("O",  Vector3::new(1.6, 0.0, 0.0)));
        frame.add_atom(Atom::new("O",  Vector3::new(0.0, 4.0, 0.0))); // 超出截断
        let traj = Trajectory::from_frame(frame);

        let params = AngleParams { rcut_ab: 2.3, rcut_bc: 2.3, d_angle: 1.0, ..Default::default() };
        let res = calc_angle(&traj, &params);

        // 只有 1 个 O 在截断内，无法形成三元组 → 结果为 Err 或 O-Si-O 计数为 0
        let total: u64 = res.as_ref().ok()
            .and_then(|r| r.hist.get("O-Si-O"))
            .map(|h| h.iter().sum())
            .unwrap_or(0);
        assert_eq!(total, 0, "far O should be excluded by rcut");
    }

    #[test]
    fn test_sort_triplet_keys_order() {
        // 排序应以 (Z_center, Z_left, Z_right) 为键
        // O-O-O (Z_center=8), O-O-Si (Z_center=8), O-Si-O (Z_center=14)
        let mut map: BTreeMap<String, Vec<u64>> = BTreeMap::new();
        map.insert("O-Si-O".to_string(), vec![0]);
        map.insert("O-O-O".to_string(),  vec![0]);
        map.insert("O-O-Si".to_string(), vec![0]);
        let keys = sort_triplet_keys(&map);
        // 期望：O-O-O, O-O-Si (Z_center=8), O-Si-O (Z_center=14)
        assert_eq!(keys[0].as_str(), "O-O-O");
        assert_eq!(keys[1].as_str(), "O-O-Si");
        assert_eq!(keys[2].as_str(), "O-Si-O");
    }

    #[test]
    fn test_to_tables_long_format_splits_triplet() {
        let traj = make_90deg_angle();
        let res = calc_angle(&traj, &AngleParams::default()).unwrap();
        let (name, t) = res.to_tables().remove(0);
        assert_eq!(name, "angle");
        assert_eq!(t.names(), vec!["angle", "end_a", "center", "end_c", "count", "p"]);
        assert_eq!(t.n_rows(), res.angle.len() * res.hist.len());
        assert!(t.validate().is_ok());
    }

    #[test]
    fn test_to_tables_probability_normalises_per_triplet() {
        let traj = make_90deg_angle();
        let res = calc_angle(&traj, &AngleParams::default()).unwrap();
        let (_, t) = res.to_tables().remove(0);
        let (counts, ps) = match (t.column("count").unwrap(), t.column("p").unwrap()) {
            // count is an integer column, written `3` not `3.000000e0` (review 2026-11-13 C5-13)
            (ferro_core::Column::Text(c), ferro_core::Column::Num(p)) => {
                (c.iter().map(|v| v.parse::<u64>().unwrap() as f64).collect::<Vec<_>>(), p.clone())
            }
            _ => panic!("count must be integer text, p numeric"),
        };
        // 每个三元组段内 p 之和为 1（有计数时）
        let n = res.angle.len();
        for chunk in 0..res.hist.len() {
            let lo = chunk * n;
            let total: f64 = counts[lo..lo + n].iter().sum();
            if total > 0.0 {
                let psum: f64 = ps[lo..lo + n].iter().sum();
                assert!((psum - 1.0).abs() < 1e-12, "p 未按三元组归一: {psum}");
            }
        }
    }

    #[test]
    fn test_meta_lines_hold_only_batch_shared_values() {
        let traj = make_90deg_angle();
        let res = calc_angle(&traj, &AngleParams::default()).unwrap();
        let meta = res.meta_lines().join("\n");
        assert!(meta.contains("each geometric angle once"), "the counting convention must stay in the header");
        // Per-input values in the shared header would let the first input stand for the batch
        for t in &res.elements {
            assert!(!meta.lines().any(|l| l.trim() == t), "type {t} listed in the shared header:\n{meta}");
        }
    }

    #[test]
    fn a_later_frame_is_checked_for_dashed_labels_and_adds_its_types() {
        let cell = Cell::from_lengths_angles(20.0, 20.0, 20.0, 90.0, 90.0, 90.0).unwrap();
        let frame = |o_label: &str| {
            let mut f = Frame::with_cell(cell.clone(), [true; 3]);
            for (e, l, x, y) in [("P", "P_0", 0.0, 0.0), ("O", "O_f", 1.6, 0.0), ("O", o_label, 0.0, 1.6)] {
                let mut a = Atom::new(e, Vector3::new(x, y, 0.0));
                a.label = Some(l.to_string());
                f.add_atom(a);
            }
            f
        };
        let p = AngleParams { group_by: GroupBy::Label, ..Default::default() };
        let mut t = Trajectory::from_frame(frame("O_f"));
        t.add_frame(frame("O_b"));
        assert_eq!(calc_angle(&t, &p).unwrap().elements, ["O_b", "O_f", "P_0"]);
        let mut t = Trajectory::from_frame(frame("O_f"));
        t.add_frame(frame("O-b"));
        let err = calc_angle(&t, &p).unwrap_err().to_string();
        assert!(err.contains("'O-b'"), "{err}");
    }

    #[test]
    fn test_angle_group_by_label_resolves_sites() {
        // 同一元素的两个位点标签应产生独立的三元组 key
        let cell = Cell::from_lengths_angles(20.0, 20.0, 20.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        let mut push = |elem: &str, label: Option<&str>, x: f64, y: f64| {
            let mut a = Atom::new(elem, Vector3::new(x, y, 0.0));
            a.label = label.map(|s| s.to_string());
            frame.add_atom(a);
        };
        // O_f — P — O_b_P_P，两条键都在 2.3 Å 内
        push("P", Some("P_0"), 0.0, 0.0);
        push("O", Some("O_f"), 1.6, 0.0);
        push("O", Some("O_b_P_P"), 0.0, 1.6);
        let traj = Trajectory::from_frame(frame);

        let by_elem = calc_angle(&traj, &AngleParams {
            group_by: GroupBy::Element, ..Default::default()
        }).unwrap();
        assert!(by_elem.hist.contains_key("O-P-O"), "element mode key");

        let by_label = calc_angle(&traj, &AngleParams {
            group_by: GroupBy::Label, ..Default::default()
        }).unwrap();
        assert!(
            by_label.hist.contains_key("O_b_P_P-P_0-O_f"),
            "label mode keys: {:?}", by_label.hist.keys().collect::<Vec<_>>()
        );
        assert_eq!(by_label.elements, vec!["O_b_P_P", "O_f", "P_0"]);
    }

    #[test]
    fn test_angle_same_z_label_order_is_deterministic() {
        // 同 Z 的多个标签必须每次给出相同的类型顺序与三元组 key
        let cell = Cell::from_lengths_angles(20.0, 20.0, 20.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        let mut push = |elem: &str, label: &str, x: f64, y: f64| {
            let mut a = Atom::new(elem, Vector3::new(x, y, 0.0));
            a.label = Some(label.to_string());
            frame.add_atom(a);
        };
        push("P", "P_0", 0.0, 0.0);
        push("O", "O_x", 1.6, 0.0);
        push("O", "O_f", 0.0, 1.6);
        push("O", "O_b_P_P", -1.6, 0.0);
        let traj = Trajectory::from_frame(frame);
        let params = AngleParams { group_by: GroupBy::Label, ..Default::default() };

        let expected_types = vec!["O_b_P_P", "O_f", "O_x", "P_0"];
        let first = calc_angle(&traj, &params).unwrap();
        let expected_keys: Vec<String> = first.hist.keys().cloned().collect();
        for _ in 0..8 {
            let res = calc_angle(&traj, &params).unwrap();
            assert_eq!(res.elements, expected_types);
            assert_eq!(res.hist.keys().cloned().collect::<Vec<_>>(), expected_keys);
        }
    }

    #[test]
    fn test_label_with_a_hyphen_is_refused() {
        let cell = Cell::from_lengths_angles(20.0, 20.0, 20.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        for (e, l, x, y) in [("P", "P", 0.0, 0.0), ("O", "O-b", 1.6, 0.0), ("O", "O", 0.0, 1.6)] {
            let mut a = Atom::new(e, Vector3::new(x, y, 0.0));
            a.label = Some(l.to_string());
            frame.add_atom(a);
        }
        let traj = Trajectory::from_frame(frame);
        let params = AngleParams { group_by: GroupBy::Label, ..Default::default() };
        let err = calc_angle(&traj, &params).unwrap_err().to_string();
        assert!(err.contains("'O-b'"), "{err}");
    }

    // -- Q6: cutoffs follow the end order the caller gave ---------------------------

    /// Zn-O-P: centre O, Zn at 2.4 A, P at 2.0 A.
    ///
    /// Z(P)=15 < Z(Zn)=30, so in canonical order P is the lo end and Zn the hi end -- the
    /// reverse of the user's `-a Zn -c P`. With rcut_ab=2.5 / rcut_bc=2.2 the two assignments
    /// give entirely different results, enough to pin this behaviour down.
    fn make_zn_o_p() -> Trajectory {
        let cell = Cell::from_lengths_angles(20.0, 20.0, 20.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("O",  Vector3::new(0.0, 0.0, 0.0)));
        frame.add_atom(Atom::new("Zn", Vector3::new(2.4, 0.0, 0.0)));
        frame.add_atom(Atom::new("P",  Vector3::new(0.0, 2.0, 0.0)));
        Trajectory::from_frame(frame)
    }

    #[test]
    fn test_cutoff_follows_caller_end_order() {
        let traj = make_zn_o_p();
        let base = AngleParams { rcut_ab: 2.5, rcut_bc: 2.2, d_angle: 1.0, ..Default::default() };

        // 用户写 -a Zn -c P：Zn 拿 2.5（2.4 < 2.5 ✓），P 拿 2.2（2.0 < 2.2 ✓）→ 计入
        let named = AngleParams {
            ends: Some(("Zn".to_string(), "P".to_string())), ..base.clone()
        };
        let res = calc_angle(&traj, &named).unwrap();
        assert_eq!(single_angle(&res, "P-O-Zn").1, 1, "端原子顺序应由 ends 决定");

        // 反过来写 -a P -c Zn：P 拿 2.5（✓），Zn 拿 2.2（2.4 > 2.2 ✗）→ 落选
        let flipped = AngleParams {
            ends: Some(("P".to_string(), "Zn".to_string())), ..base.clone()
        };
        assert!(calc_angle(&traj, &flipped).is_err(),
            "调换 -a/-c 应当改变 cutoff 归属");

        // 未点名三元组时退回规范 (Z, 符号) 顺序：lo=P 拿 2.5，hi=Zn 拿 2.2 → 落选
        assert!(calc_angle(&traj, &base).is_err(),
            "ends=None 时应沿用规范顺序");
    }

    #[test]
    fn test_symmetric_ends_ignore_order() {
        // With both ends of one type, ends has no effect and min(rcut_ab, rcut_bc) is always
        // used: which one becomes the lo end depends on neighbour order, so it would not reproduce
        let traj = make_90deg_angle();
        let p = AngleParams {
            rcut_ab: 2.0, rcut_bc: 1.5, d_angle: 1.0,
            ends: Some(("O".to_string(), "O".to_string())), ..Default::default()
        };
        // 两个 O 都在 1.6 Å，min(2.0, 1.5) = 1.5 → 全部落选
        assert!(calc_angle(&traj, &p).is_err());
    }

    // ── Q3: 直方图上下界可调 ─────────────────────────────────────────────────

    #[test]
    fn test_angle_window_is_configurable() {
        let traj = make_90deg_angle();   // 唯一一个角是 90°

        // 收窄到 [80, 100)：角度轴从 80 起、bin 中心带 angle_min 偏移
        let inside = AngleParams {
            angle_min: 80.0, angle_max: 100.0, d_angle: 1.0,
            rcut_ab: 2.0, rcut_bc: 2.0, ..Default::default()
        };
        let res = calc_angle(&traj, &inside).unwrap();
        assert_eq!(res.angle.len(), 20);
        assert!((res.angle[0] - 80.5).abs() < 1e-12, "bin 中心应为 angle_min + (i+0.5)*d");
        let (theta, n) = single_angle(&res, "O-Si-O");
        assert_eq!(n, 1);
        assert!((theta - 90.0).abs() < 1.0);

        // 窗口挪开后该角被丢弃，没有任何三元组留下
        let outside = AngleParams {
            angle_min: 100.0, angle_max: 180.0, d_angle: 1.0,
            rcut_ab: 2.0, rcut_bc: 2.0, ..Default::default()
        };
        assert!(calc_angle(&traj, &outside).is_err());
    }

    #[test]
    fn test_180deg_stays_in_last_bin() {
        // acos(-1) 恰好是 180.0；上界若按半开区间处理会把共线三元组整个丢掉
        let traj = make_180deg_angle();
        let p = AngleParams { rcut_ab: 2.0, rcut_bc: 2.0, d_angle: 1.0, ..Default::default() };
        let res = calc_angle(&traj, &p).unwrap();
        let bins = &res.hist["O-Si-O"];
        assert_eq!(bins[bins.len() - 1], 1, "180° 应落在最后一个 bin");
    }

    #[test]
    fn test_invalid_window_rejected() {
        let traj = make_90deg_angle();
        for p in [
            AngleParams { angle_min: 100.0, angle_max: 100.0, ..Default::default() },
            AngleParams { angle_min: 100.0, angle_max: 50.0, ..Default::default() },
            AngleParams { d_angle: 0.0, ..Default::default() },
        ] {
            assert!(calc_angle(&traj, &p).is_err());
        }
    }
}
