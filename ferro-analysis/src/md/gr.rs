//! Radial distribution function g(r) calculation and output.
//!
//! Design reference:
//!   - Parameter style follows code1/gr.c (GrParams fields map to DR/RMAX/RMIN macros)
//!   - Multi-component partial g(r) and directed CN follow code2/dump2sq.c CalcCn_pp + CalcGr
//!
//! Column ordering: sorted by (atomic number, label string), i.e. periodic-table order
//! with a deterministic tie-break for site labels sharing an element.
//!
//! Two key semantics, both keyed by the **ordered** pair `"A-B"`:
//!   - `gr` — symmetric: `"A-B"` and `"B-A"` hold pointwise identical values
//!   - `cn` — directed: `"A-B"` is the average number of B around each A, so
//!     `"A-B"` and `"B-A"` generally differ

use crate::check;
use ferro_core::data::elements::canonical_cmp;
use crate::neighbor::NeighborList;
use ferro_core::{Frame, PeriodicCell, Table, Trajectory};
use ferro_core::ChemError;
use std::collections::{BTreeMap, HashMap};
use super::util::par_map_in_order;

// ─── 内部辅助 ────────────────────────────────────────────────────────────────

/// How atoms are grouped into the "types" that partial g(r) / CN are resolved over.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum GroupBy {
    /// Group by `Atom::element` — the chemical element (default).
    #[default]
    Element,
    /// Group by `Atom::label` (site type), falling back to `element` where no label is set.
    Label,
}

/// The grouping key of a single atom under the selected mode.
pub(super) fn group_key(atom: ferro_core::AtomRef<'_>, by: GroupBy) -> &str {
    match by {
        GroupBy::Element => atom.element,
        GroupBy::Label => atom.label.unwrap_or(atom.element),
    }
}

/// Collect the distinct grouping keys of a frame, ordered by (Z, string).
///
/// The string tie-break is what makes column order reproducible: site labels sharing an
/// element (`O_f` / `O_b_P_P`, `P_0` … `P_3`) all map to the same Z, so sorting by Z alone
/// would leave their relative order at the mercy of hash iteration order.
///
/// Refuses a key holding `-`: pair and triplet keys are joined with `-` and split back on the
/// first one, so `O-b` + `Si` would come out as `O` / `b-Si`, and `A-B` + `C` would merge
/// with `A` + `B-C`. Element symbols never hold one; only site labels can.
pub fn sorted_types(frame: &ferro_core::Frame, by: GroupBy) -> ferro_core::Result<Vec<String>> {
    // Deduplicated as the frame's own &str; only the distinct types become Strings, not one
    // per atom (review 2026-12-09 E4-12)
    let set: std::collections::HashSet<&str> = frame.atoms().map(|a| group_key(a, by)).collect();
    let mut types: Vec<&str> = set.into_iter().collect();
    types.sort_by(|a, b| canonical_cmp(a, b));
    if let Some(t) = types.iter().find(|t| t.contains('-')) {
        return Err(ChemError(format!(
            "site label '{t}' holds a '-', which separates the pair / triplet names; rename the label"
        )));
    }
    Ok(types.into_iter().map(str::to_string).collect())
}

/// Split a `"A-B"` key into `(A, B)`.
fn split_pair(key: &str) -> (&str, &str) {
    key.split_once('-').unwrap_or((key, ""))
}

/// Sort pair keys by (Z(left), left, Z(right), right).
///
/// Ordering by the left member first groups all columns sharing a centre type together.
pub fn sorted_keys(map: &BTreeMap<String, Vec<f64>>) -> Vec<String> {
    let mut keys: Vec<String> = map.keys().cloned().collect();
    keys.sort_by(|ka, kb| {
        let (a1, b1) = split_pair(ka);
        let (a2, b2) = split_pair(kb);
        canonical_cmp(a1, a2).then_with(|| canonical_cmp(b1, b2))
    });
    keys
}

// ─── 参数 ────────────────────────────────────────────────────────────────────

/// Parameters for g(r) calculation.
#[derive(Debug, Clone)]
pub struct GrParams {
    /// Minimum distance \[Å\] (default: 0.001)
    pub r_min: f64,
    /// Maximum distance \[Å\]. Clamped internally to half the smallest interplanar
    /// spacing across all frames — the minimum-image upper bound (default: 10.005)
    pub r_max: f64,
    /// Distance bin width \[Å\] (default: 0.002)
    pub dr: f64,
    /// Whether partials are resolved over elements or site labels (default: `Element`)
    pub group_by: GroupBy,
}

impl GrParams {
    /// Value ranges that do not depend on the trajectory; the CLI calls this
    /// before reading the first file, and the `calc_*` entry calls it again.
    pub fn validate(&self) -> ferro_core::Result<()> {
        check::non_negative("r-min", self.r_min)?;
        check::positive("dr", self.dr)?;
        check::ordered("r-min", self.r_min, "r-max", self.r_max)?;
        check::holds_a_bin("r range", self.r_min, self.r_max, "dr", self.dr)
    }
}

impl Default for GrParams {
    fn default() -> Self {
        GrParams { r_min: 0.001, r_max: 10.005, dr: 0.002, group_by: GroupBy::default() }
    }
}

// ─── 结果结构体 ──────────────────────────────────────────────────────────────

/// Result of a g(r) / CN(r) calculation.
///
/// Both maps are keyed by the **ordered** pair `"A-B"` and contain all n² pairs.
/// - `gr` — symmetric, so `gr["A-B"]` and `gr["B-A"]` are pointwise identical.
/// - `cn` — directed: `cn["A-B"]` is the cumulative average number of B atoms within r
///   of each A atom, so `cn["A-B"]` and `cn["B-A"]` differ whenever N_A ≠ N_B.
#[derive(Debug, Clone)]
pub struct GrResult {
    /// Bin-centre r values \[Å\]
    pub r: Vec<f64>,
    /// Partial g(r), key `"A-B"` (all n² ordered pairs)
    pub gr: BTreeMap<String, Vec<f64>>,
    /// Directed cumulative CN(r), key `"centre-neighbour"` (all n² ordered pairs)
    pub cn: BTreeMap<String, Vec<f64>>,
    /// Per-frame average of `ρ_f · g_f(r)`, key `"A-B"` (all n² ordered pairs).
    ///
    /// This is the quantity S(q) actually needs, and it is *not* `rho * gr` under NPT:
    /// `g_f ∝ V_f` while `ρ_f ∝ 1/V_f`, so the box volume cancels out of the product and
    /// `⟨ρ_f·g_f⟩` reduces to a plain (volume-free) pair count. Keeping it separate is what
    /// lets `calc_sq_from_gr` reproduce a strictly per-frame transform from time-averaged
    /// data alone. Under NVT it degenerates to exactly `rho * gr`.
    pub rho_g: BTreeMap<String, Vec<f64>>,
    /// Grouping keys present (elements or site labels), sorted by (Z, string)
    pub elements: Vec<String>,
    /// Atom count per grouping key (from the first frame)
    pub element_counts: BTreeMap<String, usize>,
    /// The element of each grouping key, read from the atoms (first frame); the identity
    /// map under `Element`. A label shared by atoms of different elements maps to `""`.
    /// Consumers needing per-element data (S(q) scattering factors) read this, never the
    /// key string: a label such as `Os` ("surface O") spells osmium.
    pub key_element: BTreeMap<String, String>,
    /// How `elements` was derived
    pub group_by: GroupBy,
    pub n_frames: usize,
    /// Mean box volume ⟨V⟩ \[Å³\] — reported only; normalisation is per-frame
    pub avg_volume: f64,
    /// Population standard deviation of the box volume \[Å³\] (0 for NVT)
    pub volume_std: f64,
    /// Mean number density ⟨ρ_f⟩ = N·⟨1/V⟩ \[Å⁻³\].
    ///
    /// Note this is the average of the per-frame densities, **not** `N/⟨V⟩` — the two
    /// differ by an O(σ_V²/⟨V⟩²) term whenever the box fluctuates.
    pub rho: f64,
    /// `r_max` after the minimum-image clamp: the range actually covered, per input
    pub r_max_used: f64,
    /// The bin width actually used, per input: the requested `dr` narrowed so whole
    /// bins end at `r_max_used` (`md/util.rs::bins`)
    pub dr_used: f64,
    /// Parameters as requested; the per-input values are `r_max_used` and `dr_used`
    pub params: GrParams,
}

// ─── 计算函数 ────────────────────────────────────────────────────────────────

/// The two histograms [`GrAccumulator`] sums over frames.
struct Acc {
    /// `Σ_f count` — volume-free counts, feeding CN(r) and `⟨ρ_f·g_f⟩`
    plain: Vec<Vec<f64>>,
    /// `Σ_f count · V_f` — volume-weighted counts, feeding g(r)
    vol_w: Vec<Vec<f64>>,
}

/// Compute partial g(r) and directed CN(r) for every ordered pair of types.
///
/// Requires periodic cells in every frame; uses the minimum-image convention.
/// Returns `Err` when the parameters are refused ([`GrParams::validate`]), the trajectory is
/// empty, a frame has no cell or is not periodic on all three axes, the r range clamped to the
/// minimum-image bound holds less than one bin, a site label holds a `-`, or the atom count
/// or the per-type counts change between frames (review 2026-12-09 E4-17).
///
/// The whole trajectory is at hand, so the tightest frame's bound is known before the first
/// frame is counted and [`GrAccumulator`] makes one pass.
pub fn calc_gr(traj: &Trajectory, params: &GrParams) -> ferro_core::Result<GrResult> {
    params.validate()?;
    // An empty trajectory is refused here too (check.rs)
    let cells = check::all_periodic_cells(traj, None)?;
    let bound = cells.iter().map(PeriodicCell::mic_bound).fold(f64::INFINITY, f64::min);
    let mut acc = GrAccumulator::new(params, Some(bound))?;
    acc.push(&traj.frames)?;
    acc.finish()
}

/// [`calc_gr`] for frames that come one chunk at a time, such as a trajectory read frame by
/// frame: `new`, then `push` every frame in order, then `finish`. Each chunk is counted in
/// parallel, so a chunk of a few frames per thread keeps every thread busy.
///
/// `r_max` is the request clamped to the minimum-image bound of the tightest frame, which a
/// stream only knows at its end. Given `bound`, the tightest frame's bound found beforehand, it
/// clamps with that. Without, it clamps with frame 0's bound; a later frame below the `r_max` so
/// clamped stops the counting, and [`Self::shrunk_to`] gives the tightest bound of all the
/// frames pushed, for a second pass that passes it as `bound`. The result is that of
/// [`calc_gr`] to the bit either way: when no frame falls below it, frame 0's clamp is the one
/// the tightest frame gives (review 2026-12-10 F8-1, D2 step 2).
pub struct GrAccumulator {
    params: GrParams,
    bound: Option<f64>,
    /// Frames pushed so far: the number the next frame's errors name
    n_frames: usize,
    /// Every frame's box volume, for the two-pass `volume_std` (8 bytes a frame)
    volumes: Vec<f64>,
    shrunk_to: Option<f64>,
    /// Set from the first frame
    state: Option<GrState>,
}

/// What a [`GrAccumulator`] takes from its first frame, and its sums.
struct GrState {
    layout: GrLayout,
    acc: Acc,
}

/// The bins and types of a [`GrAccumulator`], fixed by its first frame.
struct GrLayout {
    r_max: f64,
    n_bins: usize,
    dr: f64,
    types: Vec<String>,
    type_idx: HashMap<String, usize>,
    /// Atoms of each type in frame 0, the same in every frame
    counts: Vec<usize>,
    key_element: BTreeMap<String, String>,
    n_atoms: usize,
    pair_lookup: Vec<Vec<usize>>,
}

impl GrAccumulator {
    /// `bound`: the minimum-image bound of the tightest frame, when it is known before the
    /// first frame is pushed (see the type's documentation).
    pub fn new(params: &GrParams, bound: Option<f64>) -> ferro_core::Result<Self> {
        params.validate()?;
        Ok(Self { params: params.clone(), bound, n_frames: 0, volumes: Vec::new(), shrunk_to: None, state: None })
    }

    /// Counts `frames`, the next ones in order. Each frame is checked as [`calc_gr`] checks
    /// it, with its number in the whole stream.
    /// An error leaves the accumulator part-way through `frames`: drop it, push and finish no more.
    pub fn push(&mut self, frames: &[Frame]) -> ferro_core::Result<()> {
        // Nothing to count, and before the first frame no layout to count into
        if frames.is_empty() {
            return Ok(());
        }
        let first = self.n_frames;
        let mut cells = Vec::with_capacity(frames.len());
        for frame in frames {
            let k = self.n_frames;
            let pc = check::periodic_cell_at(k, frame)?;
            let bound = pc.mic_bound();
            let layout = match &mut self.state {
                Some(st) => &st.layout,
                None => {
                    let layout = GrLayout::new(&self.params, frame, self.bound.unwrap_or(bound))?;
                    let n_upairs = layout.types.len() * (layout.types.len() + 1) / 2;
                    let acc = Acc {
                        plain: vec![vec![0.0f64; layout.n_bins]; n_upairs],
                        vol_w: vec![vec![0.0f64; layout.n_bins]; n_upairs],
                    };
                    &self.state.insert(GrState { layout, acc }).layout
                }
            };
            layout.check_counts(k, frame, self.params.group_by)?;
            if bound < layout.r_max {
                self.shrunk_to = Some(self.shrunk_to.map_or(bound, |s| s.min(bound)));
            }
            self.volumes.push(frame.cell.as_ref().expect("periodic_cell_at: the frame has a cell").volume());
            cells.push(pc);
            self.n_frames += 1;
        }
        // A pass that has shrunk is redone whole: what it would count now is thrown away
        if self.shrunk_to.is_some() {
            return Ok(());
        }
        let GrState { layout, acc } = self.state.as_mut().expect("set by the first frame");
        let (r_min, by) = (self.params.r_min, self.params.group_by);
        let (n_bins, dr) = (layout.n_bins, layout.dr);
        let n_upairs = acc.plain.len();

        // Frames are counted in parallel and summed in frame order (`par_map_in_order`): a
        // rayon fold kept one accumulator per split task, three pair x bin tables each, and
        // its reduce grouped the volume-weighted sums by the thread schedule.
        // The linked-cell list takes the in-frame pair loop from O(N^2) to O(N)
        //
        // 为什么是两份直方图：g(r) 要的是 ⟨hist·V_f⟩（逐帧归一化后再时间平均，见 code1/gr.c
        // 的「1ステップ毎にgrの計算」），而 CN(r) 与 ⟨ρ_f·g_f⟩ 要的是不带体积权重的纯计数。
        // NVT 下两者互为常数倍，NPT 下则相差一个 Cov(hist, V) 项。
        let items: Vec<_> = frames.iter().zip(&cells).zip(&self.volumes[first..]).collect();
        par_map_in_order(&items, |&((frame, pc), &vol)| {
            let n_atoms = frame.n_atoms();
            let cl = NeighborList::build(frame.positions(), pc, layout.r_max)
                .expect("r_max is clamped to every frame's minimum-image bound");
            // One frame's plain counts (code1's cr / code2's cn_), weighted and merged once
            // per frame — far cheaper than adding to two histograms at every hit (hits >> bins)
            let mut frame_counts = vec![vec![0.0f64; n_bins]; n_upairs];
            // Each atom's type index, once per frame rather than a string lookup per pair (as
            // angle, review R3-4). Every type is the first frame's: the composition check above
            // saw the same atom count and per-type counts in every frame (review 2026-11-06 A4-2)
            let ti: Vec<usize> = frame.atoms().map(|a| layout.type_idx[group_key(a, by)]).collect();
            let mut found = Vec::new();
            for i in 0..n_atoms {
                cl.neighbors_into(i, &mut found);
                for &(j, r_val, _) in &found {
                    if j <= i { continue; }
                    if r_val < r_min { continue; }
                    let bin = ((r_val - r_min) / dr) as usize;
                    if bin >= n_bins { continue; }
                    frame_counts[layout.pair_lookup[ti[i]][ti[j]]][bin] += 1.0;
                }
            }
            (frame_counts, vol)
        }, |(frame_counts, vol)| {
            for ((row, plain), vol_w) in frame_counts.iter().zip(&mut acc.plain).zip(&mut acc.vol_w) {
                for ((&c, pl), vw) in row.iter().zip(plain.iter_mut()).zip(vol_w.iter_mut()) {
                    if c != 0.0 {
                        *pl += c;
                        *vw += c * vol;
                    }
                }
            }
        });
        Ok(())
    }

    /// The tightest minimum-image bound of the frames pushed, when one of them fell below the
    /// `r_max` the first frame clamped to: push every frame again into a `new(params,
    /// Some(bound))` with it. `None`: the counts stand, `finish`.
    pub fn shrunk_to(&self) -> Option<f64> {
        self.shrunk_to
    }

    /// The g(r) of the frames pushed. Panics when [`Self::shrunk_to`] says they must be pushed
    /// again.
    pub fn finish(self) -> ferro_core::Result<GrResult> {
        assert!(self.shrunk_to.is_none(), "a frame fell below the clamped r_max: push the frames again with shrunk_to()");
        let Some(GrState { layout, acc }) = self.state else {
            return Err(ChemError("trajectory is empty".into()));
        };
        let GrLayout { r_max, n_bins, dr, types, counts, key_element, n_atoms, pair_lookup, .. } = layout;
        let volumes = self.volumes;

        // ── normalisation ───────────────────────────────────────────────────────
        let n_frames = self.n_frames;
        let nf = n_frames as f64;
        // Positive: PeriodicCell::new (Cell::check) refused any volume below 1e-12
        let avg_volume = volumes.iter().sum::<f64>() / nf;
        // 两遍算法：⟨V²⟩−⟨V⟩² 在 V≈6e4 时抵消误差会放大到 1e-3 量级，定容轨迹也报不出 0
        let volume_std = (volumes.iter().map(|v| (v - avg_volume).powi(2)).sum::<f64>() / nf).sqrt();
        // ⟨ρ_f⟩ = N·⟨1/V⟩ —— 逐帧密度的平均，不是 N/⟨V⟩
        let rho = n_atoms as f64 * volumes.iter().map(|v| 1.0 / v).sum::<f64>() / nf;

        let r_centers: Vec<f64> = (0..n_bins)
            .map(|i| self.params.r_min + (i as f64 + 0.5) * dr)
            .collect();

        let [gr_map, cn_map, rho_g_map] = normalise(&acc, &types, &counts, &pair_lookup, &r_centers, dr, n_frames);
        let element_counts: BTreeMap<String, usize> = types
            .iter().cloned().zip(counts.iter().copied())
            .collect(); // every type comes from the first frame, so each count is at least 1

        Ok(GrResult {
            r: r_centers,
            gr: gr_map,
            cn: cn_map,
            rho_g: rho_g_map,
            elements: types,
            element_counts,
            key_element,
            group_by: self.params.group_by,
            n_frames,
            avg_volume,
            volume_std,
            rho,
            r_max_used: r_max,
            dr_used: dr,
            params: self.params,
        })
    }
}

impl GrLayout {
    /// The bins of `r_max` clamped to `bound` and the types of `first`.
    fn new(params: &GrParams, first: &Frame, bound: f64) -> ferro_core::Result<Self> {
        // The minimum-image bound is half the smallest interplanar spacing over all frames.
        // Beyond it the minimum image no longer finds every neighbour and the g(r) tail is
        // pushed towards 0. Use spacings, not edge lengths: d < L in a non-orthogonal cell,
        // so edge lengths would overstate the usable cutoff.
        let r_max = params.r_max.min(bound);
        // validate checked the requested range; the clamp can leave less than one bin, which
        // `bins` would turn into a single bin narrower than asked
        if r_max < params.r_max {
            check::holds_a_bin(
                "r range (r-max clamped to the minimum-image bound)", params.r_min, r_max, "dr", params.dr,
            )?;
        }

        // At least one bin: validate (and holds_a_bin above, after the clamp) as in vanhove
        let (n_bins, dr) = super::util::bins(params.r_min, r_max, params.dr);
        // Everything downstream (histogram, normalisation, the S(q) integral) uses `dr`, the
        // width actually used, never `params.dr`, the request

        // ── 分组类型列表（元素或位点标签），按 (Z, 字符串) 升序 ──────────────
        let by = params.group_by;
        let types = sorted_types(first, by)?;
        let n_types = types.len();
        let type_idx: HashMap<String, usize> = types
            .iter().enumerate().map(|(i, e)| (e.clone(), i)).collect();

        // ── 无序对列表 (ti ≤ tj)，直方图按无序对累加，输出时展开为 n² 个有序对 ──
        // O(1) 无序对索引查表
        let mut pair_lookup = vec![vec![0usize; n_types]; n_types];
        let mut pidx = 0;
        for i in 0..n_types {
            for j in i..n_types {
                pair_lookup[i][j] = pidx;
                pair_lookup[j][i] = pidx;
                pidx += 1;
            }
        }

        let mut key_element: BTreeMap<String, String> = BTreeMap::new();
        for atom in first.atoms() {
            let e = key_element.entry(group_key(atom, by).to_string())
                .or_insert_with(|| atom.element.to_string());
            if e != atom.element { e.clear(); }
        }
        let mut layout = GrLayout {
            r_max, n_bins, dr, types, type_idx, counts: Vec::new(), key_element,
            n_atoms: first.n_atoms(), pair_lookup,
        };
        layout.counts = layout.count_types(first, by);
        Ok(layout)
    }

    fn count_types(&self, frame: &Frame, by: GroupBy) -> Vec<usize> {
        let mut c = vec![0usize; self.types.len()];
        for atom in frame.atoms() {
            if let Some(&ti) = self.type_idx.get(group_key(atom, by)) { c[ti] += 1; }
        }
        c
    }

    /// Frame `k` has frame 0's atom count and per-type counts, or an error naming it.
    ///
    /// The normalisation takes N_A / N_B / N out of the sum as constants, which holds only
    /// when the particle numbers are the same in every frame. Unchecked, a trajectory joined
    /// from two systems computes garbage silently. It is also what lets the main loop index
    /// every atom's type by the first frame's types.
    fn check_counts(&self, k: usize, frame: &Frame, by: GroupBy) -> ferro_core::Result<()> {
        if k == 0 {
            return Ok(());
        }
        if frame.n_atoms() != self.n_atoms {
            return Err(ChemError(format!(
                "atom count changes across the trajectory (frame 0 has {}, frame {} has {}); \
                 g(r) is normalised by a fixed particle number: analyse a stretch of frames \
                 that keeps one",
                self.n_atoms, k, frame.n_atoms()
            )));
        }
        if self.count_types(frame, by) != self.counts {
            let way_out = match by {
                GroupBy::Label => "site labels that change between frames (Q^n labels) hold for \
                                   one frame at a time; select by element for several",
                GroupBy::Element => "analyse a stretch of frames that keeps one composition",
            };
            return Err(ChemError(format!(
                "per-type atom counts change at frame {k}; g(r) is normalised by a fixed \
                 particle number per type: {way_out}"
            )));
        }
        Ok(())
    }
}

/// g(r), CN(r) and ⟨ρ_f·g_f⟩ of every ordered pair of types, from the summed histograms
/// (`acc`), the per-type atom counts and the frame count.
fn normalise(
    acc: &Acc,
    types: &[String],
    counts: &[usize],
    pair_lookup: &[Vec<usize>],
    r_centers: &[f64],
    dr: f64,
    n_frames: usize,
) -> [BTreeMap<String, Vec<f64>>; 3] {
    let nf = n_frames as f64;
    let n_total = counts.iter().sum::<usize>() as f64;
    let n_bins = r_centers.len();
    let pi4 = 4.0 * std::f64::consts::PI;
    let mut gr_map: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    let mut cn_map: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    let mut rho_g_map: BTreeMap<String, Vec<f64>> = BTreeMap::new();

    // ── 展开为 n² 个有序对 ───────────────────────────────────────────────
    // Normalised per frame, then averaged over time (code1/gr.c:139-146, code2/dump2sq.c CalcGr),
    // c_f the frame's pair counts (`frame_counts`):
    //   same type (A=A):  g_f = 2·c_f·V_f / (4πr²Δr·N_A·(N_A−1))
    //   unlike (A-B):     g_f =   c_f·V_f / (4πr²Δr·N_A·N_B)     — symmetric in A, B
    //   g = ⟨g_f⟩ — under NPT ≠ ⟨c⟩·⟨V⟩/…, which differs by a Cov(c, V) term
    // Directed CN (volume-free):
    //   CN(A→B) = Σ_bins pair_mult·⟨count_AB⟩ / N_A, pair_mult = 2 for one type, 1 for two
    //   (each A-A pair is counted once, but is a neighbour of both its atoms)
    // S(q) 用的 ⟨ρ_f·g_f⟩：ρ_f = N/V_f 与 g_f ∝ V_f 相乘后体积消去，只剩纯计数
    let n_types = types.len();
    for ti in 0..n_types {
        for tj in 0..n_types {
            let n_a = counts[ti] as f64;
            let n_b = counts[tj] as f64; // both at least 1: the types come from the first frame

            let pidx = pair_lookup[ti][tj];
            let same_type = ti == tj;
            let (pair_mult, n_neighbor) = if same_type { (2.0f64, n_a - 1.0) } else { (1.0f64, n_b) };
            let key = format!("{}-{}", types[ti], types[tj]);

            let mut gr_vec = vec![0.0f64; n_bins];
            let mut cn_vec = vec![0.0f64; n_bins];
            let mut rho_g_vec = vec![0.0f64; n_bins];
            let mut running = 0.0f64;
            for (i, &r_c) in r_centers.iter().enumerate() {
                // The geometric and count factors, without the volume. Names from code1
                // (bunbo, ni, cr) replaced (review 2026-12-09 E4-15)
                let denom = pi4 * r_c * r_c * dr * n_neighbor * n_a;
                if denom > 0.0 {
                    gr_vec[i] = pair_mult * acc.vol_w[pidx][i] / (denom * nf);
                    rho_g_vec[i] = pair_mult * n_total * acc.plain[pidx][i] / (denom * nf);
                }
                running += pair_mult * acc.plain[pidx][i] / (n_a * nf);
                cn_vec[i] = running;
            }
            // 同种且只有 1 个原子：没有 A–A 对，归一化分母 N_A(N_A−1) = 0，g_AA 无定义 ——
            // 写 NaN（渲染为空），不写 0：0 是「测到了没有近邻」。CN 保持 0，那是真的计数
            if n_neighbor == 0.0 {
                gr_vec.fill(f64::NAN);
                rho_g_vec.fill(f64::NAN);
            }
            gr_map.insert(key.clone(), gr_vec);
            cn_map.insert(key.clone(), cn_vec);
            rho_g_map.insert(key, rho_g_vec);
        }
    }

    [gr_map, cn_map, rho_g_map]
}

// ─── 输出函数 ────────────────────────────────────────────────────────────────

impl GrResult {
    /// Projects the result into the long-format table the writers consume.
    ///
    /// One row per `(r, pair)`: columns `r, center, neighbor, gr, cn`.
    ///
    /// Long rather than wide because **different trajectories can have different
    /// element sets** — a Zn-P-O run and an Al-P-O run stack without any column
    /// alignment, whereas a pair-per-column layout would need a column union with
    /// holes. Splitting the pair into `center`/`neighbor` also writes CN's
    /// directedness into the table structure instead of leaving it to a doc comment.
    ///
    /// `pair = Some((a, b))` restricts the output to that ordered pair.
    /// The caller adds the `file` column when stacking several inputs
    /// (see `ferro_core::Table::concat_union`).
    pub fn to_tables(&self, pair: Option<(&str, &str)>) -> Result<Vec<(String, Table)>, ChemError> {
        let keys: Vec<String> = match pair {
            Some((a, b)) => {
                let key = format!("{a}-{b}");
                // For library callers: the CLI checks the pair per input before calc_gr
                // (ferro-cli cmd/traj.rs run_gr) and so never reaches this
                if !self.gr.contains_key(&key) {
                    return Err(ChemError(format!(
                        "pair '{key}' not present in the trajectory"
                    )));
                }
                vec![key]
            }
            None => sorted_keys(&self.gr),
        };

        let n = self.r.len();
        let rows = n * keys.len();
        let mut r_col        = Vec::with_capacity(rows);
        let mut centre_col   = Vec::with_capacity(rows);
        let mut neighbour_col = Vec::with_capacity(rows);
        let mut gr_col       = Vec::with_capacity(rows);
        let mut cn_col       = Vec::with_capacity(rows);

        for key in &keys {
            let (centre, neighbour) = split_pair(key);
            // gr and cn are filled with the same keys (calc_gr)
            let (g, c) = (&self.gr[key], &self.cn[key]);
            for i in 0..n {
                r_col.push(self.r[i]);
                centre_col.push(centre.to_string());
                neighbour_col.push(neighbour.to_string());
                gr_col.push(g[i]);
                cn_col.push(c[i]);
            }
        }

        let mut t = Table::new();
        t.push_num("r", r_col)
            .push_text("center", centre_col)
            .push_text("neighbor", neighbour_col)
            .push_num("gr", gr_col)
            .push_num("cn", cn_col);
        Ok(vec![("gr".to_string(), t)])
    }

    /// The analysis parameters, as `key = value` strings for the comment block.
    ///
    /// **Shared across a batch only.** Anything that varies per input — the composition,
    /// the clamped `r_max`, the bin width actually used — belongs in the per-input summary instead, where it cannot
    /// be mistaken for a global fact. Deliberately not machine-readable; anything a
    /// script must parse belongs in a column.
    pub fn meta_lines(&self) -> Vec<String> {
        let what = match self.group_by {
            GroupBy::Element => "element",
            GroupBy::Label => "label",
        };
        vec![
            format!("r_min   = {} Ang", self.params.r_min),
            format!("r_max   = {} Ang (requested; clamped per input, see [inputs])", self.params.r_max),
            format!("dr      = {} Ang (requested; actual per input, see [inputs])", self.params.dr),
            format!("grouped by {what}"),
            "gr is symmetric; cn is directed (center -> neighbor)".to_string(),
        ]
    }

    /// Per-input composition, e.g. `O:1314 P:372 Zn:186` — a summary column, not a
    /// header line, because it differs from input to input.
    pub fn composition(&self) -> String {
        self.elements
            .iter()
            // element_counts is built from `elements` (calc_gr)
            .map(|e| format!("{e}:{}", self.element_counts[e]))
            .collect::<Vec<_>>()
            .join(" ")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::util::sc_crystal;
    use ferro_core::{Atom, Cell, Frame, Trajectory};
    use nalgebra::Vector3;

    /// 构造合成 NPT 轨迹：同一 O/Si 晶体逐帧按 `scales` 缩放，晶胞与坐标同比变化，
    /// 故每帧都是合法晶体而体积逐帧不同。用于检验体积归一化口径。
    ///
    /// sq.rs's tests have a `make_npt_traj` of their own, with the elements as a parameter;
    /// test helpers are not shared across modules (R6, review 2026-11-06 A8-18).
    fn make_npt_traj(n: usize, scales: &[f64]) -> Trajectory {
        let base = sc_crystal(n, 3.0, &["O", "Si"]);
        let base_cell = base.cell.as_ref().unwrap().matrix;
        let mut traj = Trajectory::new();
        for &s in scales {
            let mut f = Frame::with_cell(Cell::from_matrix(base_cell * s), [true; 3]);
            for a in base.atoms() {
                f.add_atom(Atom::new(a.element, a.position * s));
            }
            traj.add_frame(f);
        }
        traj
    }

    /// 逐帧归一化后时间平均 —— 即 code1/code2 字面意义上的做法，作为对拍基准。
    ///
    /// 单帧调用 `calc_gr` 恰好就是「用该帧体积归一化」，所以对每帧各算一次再取
    /// 算术平均，就是参考实现的逐帧循环。
    fn literal_per_frame(traj: &Trajectory, gp: &GrParams) -> BTreeMap<String, Vec<f64>> {
        let mut acc: BTreeMap<String, Vec<f64>> = BTreeMap::new();
        for frame in &traj.frames {
            let single = Trajectory::from_frame(frame.clone());
            let g = calc_gr(&single, gp).unwrap();
            for (k, v) in &g.gr {
                let e = acc.entry(k.clone()).or_insert_with(|| vec![0.0; v.len()]);
                for (a, b) in e.iter_mut().zip(v.iter()) { *a += b; }
            }
        }
        let nf = traj.frames.len() as f64;
        for v in acc.values_mut() { for x in v.iter_mut() { *x /= nf; } }
        acc
    }

    #[test]
    fn test_gr_matches_literal_per_frame_normalisation() {
        // g(r) 必须等于「逐帧归一化再平均」，而不是「先平均计数再乘 ⟨V⟩」。
        // r_max 取得足够小，使各帧都不触发最小镜像 clamp，否则单帧与全轨迹的
        // bin 数会不一致而无法逐点比较。
        let traj = make_npt_traj(4, &[1.0, 1.08, 0.94, 1.12, 0.90]);
        let gp = GrParams { r_min: 0.1, r_max: 5.0, dr: 0.02, ..Default::default() };

        let folded = calc_gr(&traj, &gp).unwrap();
        let literal = literal_per_frame(&traj, &gp);

        assert_eq!(folded.gr.len(), literal.len());
        for (k, v) in &folded.gr {
            let l = &literal[k];
            let d = v.iter().zip(l.iter())
                .map(|(a, b)| (a - b).abs())
                .fold(0.0_f64, f64::max);
            assert!(d < 1e-12, "pair {k}: folded vs literal per-frame differs by {d:.3e}");
        }
    }

    #[test]
    fn test_gr_differs_from_average_volume_normalisation_under_npt() {
        // 反向断言：若仍用 ⟨hist⟩·⟨V⟩ 归一化，结果与逐帧法**不同**。
        // 没有这条，上面的对拍测试在两种实现恰好等价时也会通过，失去意义。
        let traj = make_npt_traj(4, &[1.0, 1.08, 0.94, 1.12, 0.90]);
        let gp = GrParams { r_min: 0.1, r_max: 5.0, dr: 0.02, ..Default::default() };
        let folded = calc_gr(&traj, &gp).unwrap();

        // 用平均体积重算（旧口径）：g_old = g_new · ⟨V⟩·Σhist / Σ(hist·V)
        // 直接从 rho_g 反推 Σhist 的比例即可 —— rho_g ∝ Σhist、gr ∝ Σ(hist·V)
        let key = folded.gr.keys().next().unwrap().clone();
        let gr_v = &folded.gr[key.as_str()];
        let rg_v = &folded.rho_g[key.as_str()];
        // 若体积恒定则 gr/rho_g 处处为常数 1/rho；NPT 下该比值随 bin 漂移
        let ratios: Vec<f64> = gr_v.iter().zip(rg_v.iter())
            .filter(|(g, r)| **g > 1e-9 && **r > 1e-9)
            .map(|(g, r)| g / r)
            .collect();
        assert!(ratios.len() > 2, "need several populated bins for this check");
        let spread = ratios.iter().cloned().fold(f64::MIN, f64::max)
            / ratios.iter().cloned().fold(f64::MAX, f64::min) - 1.0;
        assert!(spread > 1e-6,
            "under NPT g(r) and <rho*g> must not stay proportional (spread {spread:.3e}); \
             if they do, the volume weighting was lost");
    }

    #[test]
    fn test_rho_g_degenerates_to_rho_times_gr_under_nvt() {
        // NVT（体积恒定）下 ⟨ρ_f·g_f⟩ 必须精确等于 ρ·g —— 这正是本次改动
        // 在定容轨迹上零影响的原因。
        let traj = make_npt_traj(4, &[1.0, 1.0, 1.0]);
        let gp = GrParams { r_min: 0.1, r_max: 5.0, dr: 0.02, ..Default::default() };
        let g = calc_gr(&traj, &gp).unwrap();
        assert!(g.volume_std / g.avg_volume < 1e-14,
            "constant-volume trajectory must report a negligible spread");
        for (k, v) in &g.gr {
            for (i, &gv) in v.iter().enumerate() {
                let expect = g.rho * gv;
                assert!((g.rho_g[k][i] - expect).abs() <= 1e-9 * (1.0 + expect.abs()),
                    "pair {k} bin {i}: rho_g {} != rho*gr {}", g.rho_g[k][i], expect);
            }
        }
    }

    #[test]
    fn test_volume_statistics_reported() {
        let traj = make_npt_traj(3, &[1.0, 2.0]);
        let gp = GrParams { r_min: 0.1, r_max: 4.0, dr: 0.05, ..Default::default() };
        let g = calc_gr(&traj, &gp).unwrap();
        let v1 = 9.0_f64.powi(3);
        let v2 = 18.0_f64.powi(3);
        assert!((g.avg_volume - (v1 + v2) / 2.0).abs() < 1e-6);
        assert!((g.volume_std - (v2 - v1) / 2.0).abs() < 1e-6);
        // rho = N·⟨1/V⟩，不是 N/⟨V⟩
        let n = 27.0_f64;
        assert!((g.rho - n * (1.0 / v1 + 1.0 / v2) / 2.0).abs() < 1e-12);
        assert!((g.rho - n / g.avg_volume).abs() > 1e-9, "rho must not be N/<V>");
    }

    #[test]
    fn test_changing_atom_count_is_rejected() {
        let f1 = sc_crystal(3, 3.0, &["O", "Si"]);
        let mut f2 = f1.clone();
        f2.add_atom(Atom::new("O", Vector3::new(1.5, 1.5, 1.5)));
        let mut traj = Trajectory::from_frame(f1);
        traj.add_frame(f2);
        let err = calc_gr(&traj, &GrParams::default()).unwrap_err();
        assert!(format!("{err}").contains("atom count changes"), "got: {err}");
    }

    #[test]
    fn test_changing_per_type_counts_is_rejected() {
        // The atom count holds but the composition changes: the join most easily taken silently
        let f1 = sc_crystal(3, 3.0, &["O", "Si"]);
        let mut f2 = f1.clone();
        f2.sites_mut()[0].element = "Si".to_string();
        let mut traj = Trajectory::from_frame(f1);
        traj.add_frame(f2);
        let err = calc_gr(&traj, &GrParams::default()).unwrap_err();
        assert!(format!("{err}").contains("per-type atom counts change"), "got: {err}");
        // Already by element: the way out is a stretch of one composition, not "select by
        // element" (review of 0e453ec)
        assert!(format!("{err}").ends_with("analyse a stretch of frames that keeps one composition"), "got: {err}");
        let by_label = GrParams { group_by: GroupBy::Label, ..GrParams::default() };
        let err = calc_gr(&traj, &by_label).unwrap_err();
        assert!(format!("{err}").ends_with("select by element for several"), "got: {err}");
    }

    #[test]
    fn test_elements_sorted_by_z() {
        // Si(Z=14) 出现在第一帧第一个，O(Z=8) 在第二个；排序后应为 [O, Si]
        let cell = Cell::from_lengths_angles(9.0, 9.0, 9.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("Si", Vector3::new(0.0, 0.0, 0.0)));
        frame.add_atom(Atom::new("O",  Vector3::new(1.5, 0.0, 0.0)));
        frame.add_atom(Atom::new("O",  Vector3::new(3.0, 0.0, 0.0)));
        let traj = Trajectory::from_frame(frame);
        let params = GrParams { r_min: 0.1, r_max: 3.5, dr: 0.01, ..Default::default() };
        let res = calc_gr(&traj, &params).unwrap();
        assert_eq!(res.elements, vec!["O".to_string(), "Si".to_string()]);
    }

    #[test]
    fn test_all_ordered_pairs_present() {
        // n 个类型 → n² 个有序对，gr 与 cn 键集合完全一致
        let traj = Trajectory::from_frame(sc_crystal(3, 3.0, &["O", "Si"]));
        let params = GrParams { r_min: 0.1, r_max: 3.9, dr: 0.01, ..Default::default() };
        let res = calc_gr(&traj, &params).unwrap();

        let n = res.elements.len();
        assert_eq!(res.gr.len(), n * n, "gr should hold n² ordered pairs");
        assert_eq!(res.cn.len(), n * n, "cn should hold n² ordered pairs");
        for a in &res.elements {
            for b in &res.elements {
                let k = format!("{a}-{b}");
                assert!(res.gr.contains_key(&k), "gr missing {k}");
                assert!(res.cn.contains_key(&k), "cn missing {k}");
            }
        }
        assert!(!res.gr.contains_key("total"), "total must not be emitted");
    }

    #[test]
    fn test_gr_is_symmetric_across_mirror_keys() {
        // g(r) 无方向：A-B 与 B-A 应逐点相同
        let traj = Trajectory::from_frame(sc_crystal(3, 3.0, &["O", "Si"]));
        let params = GrParams { r_min: 0.1, r_max: 3.9, dr: 0.01, ..Default::default() };
        let res = calc_gr(&traj, &params).unwrap();
        for (x, y) in res.gr["O-Si"].iter().zip(res.gr["Si-O"].iter()) {
            assert!((x - y).abs() < 1e-12, "g(O-Si) != g(Si-O): {x} vs {y}");
        }
    }

    #[test]
    fn test_cn_directed_ratio_matches_count_ratio() {
        // P(Z=15) 1 个、O(Z=8) 4 个 → CN(P→O)/CN(O→P) == N_O/N_P == 4
        let cell = Cell::from_lengths_angles(15.0, 15.0, 15.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("P", Vector3::new(0.0, 0.0, 0.0)));
        for i in 1..=4 {
            frame.add_atom(Atom::new("O", Vector3::new(i as f64 * 3.0, 0.0, 0.0)));
        }
        let traj = Trajectory::from_frame(frame);
        let params = GrParams { r_min: 0.1, r_max: 7.0, dr: 0.05, ..Default::default() };
        let res = calc_gr(&traj, &params).unwrap();

        let cn_op = *res.cn["O-P"].last().unwrap(); // 每个 O 周围的 P 数
        let cn_po = *res.cn["P-O"].last().unwrap(); // 每个 P 周围的 O 数
        assert!(cn_op > 0.0, "CN(O→P) should be non-zero");
        assert!(
            (cn_po / cn_op - 4.0).abs() < 1e-9,
            "CN(P→O)/CN(O→P) = {:.4}, expected N_O/N_P = 4",
            cn_po / cn_op
        );
    }

    #[test]
    fn test_gr_first_peak_sc_fe() {
        let traj = Trajectory::from_frame(sc_crystal(3, 2.87, &["Fe"]));
        let params = GrParams { r_min: 0.1, r_max: 3.9, dr: 0.01, ..Default::default() };
        let res = calc_gr(&traj, &params).unwrap();

        let fe_gr = &res.gr["Fe-Fe"];
        let (peak_bin, _) = fe_gr.iter().enumerate()
            .max_by(|(_, a), (_, b)| a.partial_cmp(b).unwrap())
            .unwrap();
        let peak_r = res.r[peak_bin];
        assert!(
            (peak_r - 2.87).abs() < 0.02,
            "first peak at {peak_r:.3} Å, expected ~2.87 Å"
        );
    }

    #[test]
    fn test_cn_sc_fe_first_shell() {
        let traj = Trajectory::from_frame(sc_crystal(3, 2.87, &["Fe"]));
        let params = GrParams { r_min: 0.1, r_max: 3.9, dr: 0.01, ..Default::default() };
        let res = calc_gr(&traj, &params).unwrap();
        let cn_last = *res.cn["Fe-Fe"].last().unwrap();
        assert!((cn_last - 6.0).abs() < 0.3, "CN(3.9) = {cn_last:.2}, expected ~6");
    }

    #[test]
    fn test_sorted_keys_group_by_centre() {
        // 列顺序按 (Z_centre, centre, Z_neighbour, neighbour)，同一中心的列连在一起
        let traj = Trajectory::from_frame(sc_crystal(3, 3.0, &["O", "Si"]));
        let params = GrParams { r_min: 0.1, r_max: 3.9, dr: 0.01, ..Default::default() };
        let res = calc_gr(&traj, &params).unwrap();
        assert_eq!(
            sorted_keys(&res.gr),
            vec!["O-O", "O-Si", "Si-O", "Si-Si"]
        );
    }

    #[test]
    fn test_to_tables_pair_long_format() {
        let traj = Trajectory::from_frame(sc_crystal(3, 3.0, &["O", "Si"]));
        let params = GrParams { r_min: 0.1, r_max: 3.9, dr: 0.1, ..Default::default() };
        let res = calc_gr(&traj, &params).unwrap();

        let tables = res.to_tables(Some(("Si", "O"))).unwrap();
        assert_eq!(tables.len(), 1);
        let (name, t) = &tables[0];
        assert_eq!(name, "gr");
        assert_eq!(t.names(), vec!["r", "center", "neighbor", "gr", "cn"]);
        assert_eq!(t.n_rows(), res.r.len(), "点名一对 → 行数 = r 网格长度");
        assert!(t.validate().is_ok());

        // center/neighbor 按调用方给的顺序写死,不按 Z 重排
        match t.column("center").unwrap() {
            ferro_core::Column::Text(v) => assert!(v.iter().all(|x| x == "Si")),
            _ => panic!("center must be text"),
        }
    }

    #[test]
    fn test_to_tables_all_pairs_stacks_rows_not_columns() {
        let traj = Trajectory::from_frame(sc_crystal(3, 3.0, &["O", "Si"]));
        let params = GrParams { r_min: 0.1, r_max: 3.9, dr: 0.1, ..Default::default() };
        let res = calc_gr(&traj, &params).unwrap();

        let tables = res.to_tables(None).unwrap();
        let (_, t) = &tables[0];
        // 2 个类型 → 4 个有序对;长表下列数恒为 5,行数才随配对数增长
        assert_eq!(t.names().len(), 5, "长表列数与体系组成无关");
        assert_eq!(t.n_rows(), 4 * res.r.len());
        assert!(t.validate().is_ok());
    }

    #[test]
    fn test_to_tables_unknown_pair_errors() {
        let traj = Trajectory::from_frame(sc_crystal(2, 2.87, &["Fe"]));
        let params = GrParams { r_min: 0.1, r_max: 3.9, dr: 0.1, ..Default::default() };
        let res = calc_gr(&traj, &params).unwrap();
        assert!(
            res.to_tables(Some(("Zn", "O"))).is_err(),
            "unknown pair should be rejected, not silently zero-filled"
        );
    }

    #[test]
    fn test_meta_lines_report_requested_rmax_and_composition() {
        // 9 Å 立方胞 → 截断到 4.5；头部是批内共享的请求值，截断值逐文件进 [inputs]
        // （审查 B-7：旧代码头部写截断值却标 requested，第一个文件的值冒充全批）
        let traj = Trajectory::from_frame(sc_crystal(3, 3.0, &["O", "Si"]));
        let params = GrParams { r_min: 0.1, r_max: 10.0, dr: 0.1, ..Default::default() };
        let res = calc_gr(&traj, &params).unwrap();
        assert!(res.r_max_used < 10.0, "该胞应触发截断");
        let meta = res.meta_lines().join("\n");
        assert!(meta.contains("r_max   = 10 Ang (requested"), "头部应写请求值 10：{meta}");
        assert!(meta.contains("clamped per input"), "r_max 是逐文件 clamp 的,头里要说清");
        assert!(!meta.contains("Si:"), "逐文件的组成不能混进共享参数块");
        assert!(res.composition().contains("Si:"), "组成走 composition()");
        assert!(!meta.contains("total"), "no total anywhere");
    }

    #[test]
    fn test_symbol_to_z_on_site_labels() {
        // The site labels gr groups by (--group-by label) resolve to their element
        let elem_z = ferro_core::data::elements::symbol_to_z;
        assert_eq!(elem_z("O"), 8, "exact match");
        assert_eq!(elem_z("O_f"), 8, "free oxygen label");
        assert_eq!(elem_z("O_b_P_P"), 8, "bridging oxygen label");
        assert_eq!(elem_z("P"), 15, "exact match");
        assert_eq!(elem_z("P_0"), 15, "P with 0 BO");
        assert_eq!(elem_z("Zn_f"), 30, "two-letter symbol prefix");
        assert_eq!(elem_z("??"), 255, "totally unknown");
    }

    #[test]
    fn test_gr_rmax_clamped_to_minimum_image_cutoff() {
        // A 6 Å box has a minimum-image bound of 3.0. Without the clamp, r_max = 10 would
        // break the minimum image above r = 3 and push the g(r) tail towards 0.
        let cell = Cell::from_lengths_angles(6.0, 6.0, 6.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("Fe", Vector3::new(0.0, 0.0, 0.0)));
        frame.add_atom(Atom::new("Fe", Vector3::new(3.0, 0.0, 0.0)));
        let traj = Trajectory::from_frame(frame);
        let params = GrParams { r_min: 0.1, r_max: 10.0, dr: 0.01, ..Default::default() };
        let res = calc_gr(&traj, &params).unwrap();

        assert!(res.r.last().copied().unwrap() <= 3.0 + 1e-9);
        assert!(res.r_max_used <= 3.0 + 1e-9);
        assert_eq!(res.params.r_max, 10.0, "params 保留请求值，截断值走 r_max_used");
    }

    /// Pushes `traj` one frame per chunk with no bound known, as a stream does, and a second
    /// time with the tightest bound when the first pass says so: the g(r) and the pass count.
    fn streamed(traj: &Trajectory, params: &GrParams) -> (GrResult, usize) {
        let mut bound = None;
        for pass in 1.. {
            let mut acc = GrAccumulator::new(params, bound).unwrap();
            for f in &traj.frames {
                acc.push(std::slice::from_ref(f)).unwrap();
            }
            match acc.shrunk_to() {
                Some(b) => bound = Some(b),
                None => return (acc.finish().unwrap(), pass),
            }
        }
        unreachable!()
    }

    fn assert_same_gr(a: &GrResult, b: &GrResult) {
        assert_eq!((&a.r, &a.gr, &a.cn, &a.rho_g), (&b.r, &b.gr, &b.cn, &b.rho_g));
        assert_eq!((a.r_max_used, a.dr_used, a.avg_volume, a.volume_std, a.rho, a.n_frames),
                   (b.r_max_used, b.dr_used, b.avg_volume, b.volume_std, b.rho, b.n_frames));
    }

    /// An NPT box that shrinks below frame 0's minimum-image bound: the first pass stops
    /// counting and names the tightest bound, the second clamps with it, and the result is
    /// calc_gr's to the bit (review 2026-12-10 F8-1, D2 step 2)
    #[test]
    fn test_stream_redoes_a_pass_when_a_later_box_is_tighter() {
        // A 4 x 3 Å crystal: bound 6 Å at scale 1, below r_max 10.005 at every scale
        let traj = make_npt_traj(4, &[1.0, 0.95, 1.02, 0.9]);
        let params = GrParams::default();
        let (got, passes) = streamed(&traj, &params);
        assert_eq!(passes, 2, "frame 3 is tighter than frame 0");
        assert!((got.r_max_used - 0.9 * 6.0).abs() < 1e-9, "clamped to the tightest frame: {}", got.r_max_used);
        assert_same_gr(&got, &calc_gr(&traj, &params).unwrap());
    }

    /// Frame 0 the tightest: one pass, calc_gr's result to the bit
    #[test]
    fn test_stream_makes_one_pass_when_frame_0_is_tightest() {
        let traj = make_npt_traj(4, &[0.9, 1.0, 0.95]);
        let (got, passes) = streamed(&traj, &GrParams::default());
        assert_eq!(passes, 1);
        assert_same_gr(&got, &calc_gr(&traj, &GrParams::default()).unwrap());
        // r_max below every bound: no clamp, and no frame can fall below it
        let small = GrParams { r_max: 4.0, ..Default::default() };
        let (got, passes) = streamed(&make_npt_traj(4, &[1.0, 0.9]), &small);
        assert_eq!((passes, got.r_max_used), (1, 4.0));
    }

    /// The errors of a frame pushed later name it by its number in the stream, not in its chunk
    #[test]
    fn test_stream_errors_name_the_frame_in_the_stream() {
        let traj = make_npt_traj(2, &[1.0, 1.0, 1.0]);
        let mut acc = GrAccumulator::new(&GrParams::default(), None).unwrap();
        acc.push(&[]).unwrap(); // an empty chunk, even the first, counts nothing (review of c750ccc)
        acc.push(&traj.frames[..2]).unwrap();
        let mut short = traj.frames[2].clone();
        let kept: Vec<Atom> = short.atoms().take(3).map(|a| Atom::new(a.element, a.position)).collect();
        short.set_atoms(kept);
        let err = acc.push(&[short]).unwrap_err().to_string();
        assert!(err.contains("frame 0 has 8, frame 2 has 3"), "{err}");
        let mut acc = GrAccumulator::new(&GrParams::default(), None).unwrap();
        acc.push(&traj.frames[..1]).unwrap();
        let err = acc.push(&[Frame::new()]).unwrap_err().to_string();
        assert!(err.contains("frame 0 has a cell and frame 1 has none"), "{err}");
        let err = GrAccumulator::new(&GrParams::default(), None).unwrap().finish().unwrap_err().to_string();
        assert!(err.contains("trajectory is empty"), "{err}");
    }

    /// The minimum-image clamp can leave less than one bin: an error naming the clamp,
    /// as validate gives for a requested range that small (review C-11)
    #[test]
    fn test_clamped_range_narrower_than_one_bin_is_an_error() {
        let cell = Cell::from_lengths_angles(6.0, 6.0, 6.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("Fe", Vector3::new(0.0, 0.0, 0.0)));
        let params = GrParams { r_min: 2.5, r_max: 10.0, dr: 1.0, ..Default::default() };
        let err = calc_gr(&Trajectory::from_frame(frame), &params).unwrap_err().to_string();
        assert!(err.contains("r range (r-max clamped to the minimum-image bound) [2.5, 3]"), "{err}");
    }

    /// The width actually used depends on the clamped range, so it differs between
    /// inputs; `params.dr` keeps the request for the shared header (review C-1)
    #[test]
    fn test_dr_used_is_per_input_and_params_keep_the_request() {
        let res_in = |l: f64| {
            let cell = Cell::from_lengths_angles(l, l, l, 90.0, 90.0, 90.0).unwrap();
            let mut frame = Frame::with_cell(cell, [true; 3]);
            frame.add_atom(Atom::new("Fe", Vector3::new(0.0, 0.0, 0.0)));
            frame.add_atom(Atom::new("Fe", Vector3::new(1.5, 0.0, 0.0)));
            let params = GrParams { r_min: 0.1, r_max: 10.0, dr: 0.007, ..Default::default() };
            calc_gr(&Trajectory::from_frame(frame), &params).unwrap()
        };
        let (a, b) = (res_in(6.0), res_in(7.0));
        assert_eq!((a.params.dr, b.params.dr), (0.007, 0.007));
        assert!((a.dr_used - 2.9 / 415.0).abs() < 1e-15, "dr_used {}", a.dr_used);
        assert!((b.dr_used - 3.4 / 486.0).abs() < 1e-15, "dr_used {}", b.dr_used);
        assert!((a.r[1] - a.r[0] - a.dr_used).abs() < 1e-12, "r grid follows dr_used");
        assert!(a.meta_lines().iter().any(|l| l.starts_with("dr      = 0.007 Ang (requested")));
    }

    #[test]
    fn test_gr_rmax_clamp_uses_spacing_not_length_for_skewed_cell() {
        // 三斜晶胞：面间距 < 边长，clamp 必须用面间距。
        // 用边长会得到 min(L)/2 = 5.0，用面间距则明显更小。
        let cell = Cell::from_lengths_angles(10.0, 10.0, 10.0, 60.0, 70.0, 80.0).unwrap();
        let mic = ferro_core::PeriodicCell::new(&cell, [true; 3]).unwrap().mic_bound();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("Fe", Vector3::new(0.0, 0.0, 0.0)));
        frame.add_atom(Atom::new("Fe", Vector3::new(2.5, 0.0, 0.0)));
        let traj = Trajectory::from_frame(frame);
        let params = GrParams { r_min: 0.1, r_max: 10.0, dr: 0.01, ..Default::default() };
        let res = calc_gr(&traj, &params).unwrap();

        assert!(mic < 5.0, "sanity: skewed cell spacing/2 = {mic:.4} should be < min(L)/2 = 5");
        assert!(
            (res.r_max_used - mic).abs() < 1e-9,
            "r_max clamped to {:.6}, expected interplanar bound {mic:.6}",
            res.r_max_used
        );
    }

    #[test]
    fn test_gr_rmax_not_clamped_when_within_bound() {
        let traj = Trajectory::from_frame(sc_crystal(3, 2.87, &["Fe"]));
        let params = GrParams { r_min: 0.1, r_max: 3.9, dr: 0.01, ..Default::default() };
        let res = calc_gr(&traj, &params).unwrap();
        assert!((res.r_max_used - 3.9).abs() < 1e-12);
    }

    #[test]
    fn test_group_by_label_resolves_sites() {
        // 同一元素的两个位点标签应分成独立类型；未设 label 的原子回退到 element
        let cell = Cell::from_lengths_angles(12.0, 12.0, 12.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        let mut push = |elem: &str, label: Option<&str>, x: f64| {
            let mut a = Atom::new(elem, Vector3::new(x, 0.0, 0.0));
            a.label = label.map(|s| s.to_string());
            frame.add_atom(a);
        };
        push("P", Some("P_0"), 0.0);
        push("O", Some("O_f"), 1.6);
        push("O", Some("O_b_P_P"), 3.2);
        push("Zn", None, 4.8);
        let traj = Trajectory::from_frame(frame);

        let by_elem = calc_gr(&traj, &GrParams {
            r_min: 0.1, r_max: 5.9, dr: 0.05, group_by: GroupBy::Element,
        }).unwrap();
        assert_eq!(by_elem.elements, vec!["O", "P", "Zn"]);

        let by_label = calc_gr(&traj, &GrParams {
            r_min: 0.1, r_max: 5.9, dr: 0.05, group_by: GroupBy::Label,
        }).unwrap();
        // (Z, 字符串) 排序：O(8) 的两个标签在前（"O_b_P_P" < "O_f"），P(15)，Zn(30)
        assert_eq!(by_label.elements, vec!["O_b_P_P", "O_f", "P_0", "Zn"]);
        assert!(by_label.gr.contains_key("P_0-O_b_P_P"));
        assert_eq!(by_label.gr.len(), 16);
    }

    #[test]
    fn test_same_z_label_order_is_deterministic() {
        // 同 Z 的多个标签必须每次给出相同顺序（否则下游按列位置取数会错位）
        let cell = Cell::from_lengths_angles(20.0, 20.0, 20.0, 90.0, 90.0, 90.0).unwrap();
        let labels = ["O_f", "O_n_P", "O_b_P_P", "O_x"];
        let mut frame = Frame::with_cell(cell, [true; 3]);
        for (i, l) in labels.iter().enumerate() {
            let mut a = Atom::new("O", Vector3::new(i as f64 * 2.0, 0.0, 0.0));
            a.label = Some(l.to_string());
            frame.add_atom(a);
        }
        let traj = Trajectory::from_frame(frame);
        let params = GrParams {
            r_min: 0.1, r_max: 9.5, dr: 0.05, group_by: GroupBy::Label,
        };
        let expected = vec!["O_b_P_P", "O_f", "O_n_P", "O_x"];
        for _ in 0..8 {
            let res = calc_gr(&traj, &params).unwrap();
            assert_eq!(res.elements, expected, "label ordering must be reproducible");
        }
    }

    #[test]
    fn test_label_with_a_hyphen_is_refused() {
        // "O-b" + "Si" joins to "O-b-Si", which splits back as ("O", "b-Si")
        let cell = Cell::from_lengths_angles(20.0, 20.0, 20.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        for (i, (e, l)) in [("O", "O-b"), ("Si", "Si")].iter().enumerate() {
            let mut a = Atom::new(*e, Vector3::new(i as f64 * 1.6, 0.0, 0.0));
            a.label = Some(l.to_string());
            frame.add_atom(a);
        }
        let traj = Trajectory::from_frame(frame);
        let params = GrParams { r_min: 0.1, r_max: 5.9, dr: 0.05, group_by: GroupBy::Label };
        let err = calc_gr(&traj, &params).unwrap_err().to_string();
        assert!(err.contains("'O-b'"), "{err}");
        // element grouping never sees the label
        assert!(calc_gr(&traj, &GrParams { group_by: GroupBy::Element, ..params }).is_ok());
    }
}
