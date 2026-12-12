//! Glass network trajectory statistics: bridging-ligand speciation (Qn for P),
//! ligand type distribution, coordination numbers.
//!
//! Atom-level classification is delegated to `classify_with_cell` (`classify.rs`), with
//! one `PeriodicCell` per frame.
//! This module accumulates per-frame [`AtomType`]s into time-averaged distributions.
//!
//! # What "fraction ± sd" means
//!
//! Every distribution row reports the **mean over frames of that frame's fraction**,
//! and `sd` is the sample standard deviation (ddof = 1) of the same per-frame
//! fraction.  A bin absent from a frame contributes 0 to both, not a gap.
//!
//! `sd` is a spread, **not a standard error**: consecutive MD frames are strongly
//! correlated, so it neither shrinks like `1/√N` nor estimates a physical
//! fluctuation.  Read it as "how much this number moved between snapshots".
//!
//! # Usage
//! ```ignore
//! use ferro_analysis::{calc_network, TypeParams};
//! use std::collections::BTreeMap;
//!
//! let mut cutoffs = BTreeMap::new();
//! cutoffs.insert(("P".into(), "O".into()), 2.3);
//! let params = TypeParams::new(cutoffs, BTreeMap::new());
//! let result = calc_network(&traj, &params).unwrap();
//! ```

mod classify;
mod graph;
mod qn_elements;

pub use classify::{
    AtomType, CutoffTable, FrameTypes, TypeParams,
};
pub(crate) use classify::classify_with_cell;
pub use graph::{build_network_graph, LigandKind, NetworkGraph};

use crate::check;
use ferro_core::data::elements::{canonical_cmp, symbol_to_z};
use ferro_core::ChemError;
use ferro_core::{Frame, PeriodicCell, Table, Trajectory};
use std::collections::{BTreeMap, HashMap};

/// Qn partner key: the Qn value, plus how many of those bridges lead to each partner
/// element.  `(2, {Al: 1, P: 1})` is the Q²(1Al) of the NMR literature.
///
/// Keeping the decomposition per *atom* rather than per bridge is what makes it
/// irrecoverable from the linkage table: two P–O–Al bridges could come from one P
/// with `m_Al = 2` or from two P atoms with `m_Al = 1` each.
pub type BridgeKey = (u32, BTreeMap<String, u32>);

/// One end of a bridge: `(element, homonuclear connection count, coordination number)`.
///
/// Both numbers are kept for both ends.  The reference Python stores one number per
/// element — Qn for P, CN for Al — which answers "what Qn of P does a 4-coordinate Al
/// bond to" but not "what is the bridging count of that 4-coordinate Al".
pub type SiteState = (String, u32, u32);

/// Linkage key: the two ends in canonical order, the **bridging ligand's element**,
/// and how many formers that ligand joins (2 for a true bridge, ≥3 for a tricluster).
///
/// The ligand element is part of the key because a system with two ligand species
/// (`--Al-O=2.4 --Al-F=2.1`) has genuinely different bridges: merging Al–O–P with
/// Al–F–P would report a count no experiment could reproduce.
pub type LinkKey = (SiteState, SiteState, String, usize);

/// Ligand distribution key: `(element, sort rank, label, partner elements)`.
///
/// Element first so a two-ligand system groups by species; the rank then comes from
/// [`AtomType::class_rank`], so a `BTreeMap` keyed on this is sorted by construction —
/// no post-hoc `sort_by` that re-derives the order from the label text.  Partners are
/// kept only for the 0/1/2-former cases; a tricluster collapses to one row per label,
/// its pairs being reported by the linkage table.
type OxyKey = (String, u8, String, Vec<String>);

/// Ligand type key: `(class rank, label)`.  The rank leads so a `BTreeMap` orders
/// `_f` < `_n` < `_b` < `_t` by construction rather than alphabetically by label.
type LigandKey = (u8, String);

/// Per-frame ligand histogram: ligand element → (type histogram, that element's atom
/// count).  The count is the denominator, and it is **per element** — see
/// [`NetworkResult::ligand_dist`].
type LigandHist = HashMap<String, (HashMap<LigandKey, usize>, usize)>;

/// An element's sort key in Z order ([`canonical_cmp`] as a key).
fn z_key(e: &str) -> (u8, String) {
    (symbol_to_z(e), e.to_string())
}

/// A site state's sort key: element in Z order, then homopolar count and coordination.
fn site_key(s: &SiteState) -> ((u8, String), u32, u32) {
    (z_key(&s.0), s.1, s.2)
}

/// `label` is `t.label()`, which the caller has already built.
fn oxy_key(t: &AtomType, label: String) -> OxyKey {
    let partners = match t {
        AtomType::Ligand { partners, .. } if partners.len() <= 2 => partners.clone(),
        _ => Vec::new(),
    };
    (t.element().to_string(), t.class_rank(), label, partners)
}

// ─── 两套标签词汇 ─────────────────────────────────────────────────────────────
//
// **原子词汇** `P_2` / `Al_4`：指一个原子。用于导出轨迹（必须能被 dump reader 按首个
// 下划线拆回 element）与 `linkage` 表（它描述的是原子之间的连接）。
//
// **单元词汇** `P-Q2` / `Al_4`：指一类结构单元。用于 `qn` / `qn_partner` /
// `composition` 三张分布表——它们数的是「有多少个 Q2 单元」，不是「哪个原子连着哪个」。
//
// 两者对非 Qn 形成子恰好相同（都是 `Al_4`），因为 Al 没有单元记号可用。

/// Atom vocabulary: routed through [`AtomType::label`] so the tables and the exported
/// trajectory cannot disagree about what `Al_4` means. `label` reads only `elem`, `qn` and
/// `cn`; the other fields are placeholders, not measurements (review 2026-11-06 A5-2).
fn former_label(elem: &str, qn: Option<u32>, cn: u32) -> String {
    AtomType::Former {
        elem: elem.to_string(),
        qn,
        n_bo: 0,
        cn,
        bridges_to: BTreeMap::new(),
    }
    .label()
}

/// Unit vocabulary: `P-Q2` for a Qn former, the atom label otherwise.
///
/// The element is kept in front because `Q2` alone is ambiguous the moment a run has
/// two Qn formers (B + P, Si + Al): the rows would collide and no adjacent column
/// could separate two *different* elements sharing a Qn.
fn species_label(elem: &str, qn: Option<u32>, cn: u32) -> String {
    match qn {
        Some(n) => format!("{elem}-Q{n}"),
        None => former_label(elem, None, cn),
    }
}

/// Label of one bridge end, given the run's Qn convention.  Atom vocabulary — a bridge
/// joins two *atoms*, whereas Qn names a unit that contains several.
fn site_label(params: &TypeParams, (elem, n, cn): &SiteState) -> String {
    former_label(elem, params.is_qn_former(elem).then_some(*n), *cn)
}

/// Ligand row label: the formers it joins, with the ligand's own type in the middle.
///
/// `Al-O_b-P`, `P-O_n`, `O_f`, `O_t`.  Missing ends are left off rather than filled
/// with a placeholder — a free ligand has no formers, and a tricluster has no single
/// pair (its pairs are in the linkage table).
fn ligand_row_label(ty: &str, partners: &[String]) -> String {
    match partners {
        [a, b] => format!("{a}-{ty}-{b}"),
        [a] => format!("{a}-{ty}"),
        _ => ty.to_string(),
    }
}

// ─── 逐帧比例的一阶与二阶矩 ────────────────────────────────────────────────────

/// Pooled count plus a running mean/variance of the per-frame fraction.
///
/// Memory is O(number of bins), not O(bins × frames): no frame's histogram is kept.
/// Welford rather than `Σf` / `Σf²` — the textbook two-sum form computes the variance
/// of a constant series as the difference of two nearly equal numbers, which reports
/// `2e-10` where the answer is exactly `0`, and a spurious wobble in an `sd` column
/// is exactly the kind of thing a reader would take for physics.
///
/// Frames where the bin does not occur contribute `f = 0`.  They are **not** pushed
/// (the bin may not exist yet); [`Moments::finish`] folds them in once the total frame
/// count is known.
#[derive(Debug, Clone, Copy, Default)]
struct Moments {
    /// 逐帧计数之和（整数，精确）
    count: usize,
    /// 该 bin 出现过的帧数
    seen: usize,
    /// 逐帧比例的均值
    mean: f64,
    /// Σ(f − mean)²
    m2: f64,
}

impl Moments {
    fn push(&mut self, count: usize, frac: f64) {
        self.count += count;
        self.seen += 1;
        let delta = frac - self.mean;
        self.mean += delta / self.seen as f64;
        self.m2 += delta * (frac - self.mean);
    }

    /// Folds in the frames where this bin did not occur (each contributing `f = 0`),
    /// then reports the mean and sample standard deviation over **all** frames.
    /// `n_frames >= 1`: calc_network refuses an empty trajectory.
    fn finish(&self, n_frames: usize) -> Bin {
        let (mut mean, mut m2) = (self.mean, self.m2);
        // seen counts frames out of n_frames, so this never underflows
        let missing = n_frames - self.seen;
        if missing > 0 {
            // 缺席组：均值 0、m2 0，套用同一条合并公式
            let (na, nb) = (self.seen as f64, missing as f64);
            let n = na + nb;
            let delta = -mean;
            m2 += delta * delta * na * nb / n;
            mean += delta * nb / n;
        }
        let sd = if n_frames < 2 {
            f64::NAN
        } else {
            // m2 >= 0 exactly: each Welford / merge term is a product of two same-sign numbers
            (m2 / (n_frames as f64 - 1.0)).sqrt()
        };
        Bin { count: self.count, fraction: mean, sd }
    }
}

/// One row of a distribution.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bin {
    /// Occurrences summed over every frame.
    pub count: usize,
    /// Mean over frames of the per-frame fraction.
    pub fraction: f64,
    /// Sample standard deviation (ddof = 1) of the per-frame fraction; `NaN` for a
    /// single frame.  A spread between snapshots, not a standard error.
    pub sd: f64,
}

// ─── 结果结构体 ───────────────────────────────────────────────────────────────

/// 网络分析时间平均结果。
#[derive(Debug, Clone)]
pub struct NetworkResult {
    /// former_elem → Qn 分布，按数值升序。**边际分布** —— 主产物，
    /// 一行一个 (形成子, Qn)。
    ///
    /// 只含 [`TypeParams::qn_formers`] 里的元素。Al 之类由配位数刻画的形成子
    /// 不在此表：Qn 是四面体形成子的记号，给 Al 报一个 Qn 等于发明一个
    /// 文献里不存在的量
    pub qn_dist: HashMap<String, Vec<(u32, Bin)>>,
    /// former_elem → Qn × 伙伴元素的**联合分布**（Q^n(mAl) 记号）。
    /// 与 `qn_dist` 是两个粒度：后者是前者对伙伴维度的边际
    pub qn_partner_dist: HashMap<String, Vec<(BridgeKey, Bin)>>,
    /// former_elem → 平均 Qn（同样只含 Qn 形成子）
    pub mean_qn: HashMap<String, f64>,
    /// 元素 → 总配位数分布（所有配体类型之和）。**含修饰子** ——
    /// 修饰子没有桥接数，配位数就是描述它的全部
    pub cn_dist: HashMap<String, Vec<(u32, Bin)>>,
    /// 元素 → 平均总配位数（含修饰子）
    pub mean_cn: HashMap<String, f64>,
    /// Former element → mean number of **bridging oxygens** per atom.
    ///
    /// A third quantity next to `mean_qn` (homonuclear connections) and `mean_cn`
    /// (all ligands): it counts bridging ligands, so a tricluster adds one here but
    /// two to `qn + Σm`.  Reported alongside `mean_qn` because the two coincide in
    /// a corner-sharing, tricluster-free network and diverge exactly where the
    /// literature's conventional Qn analysis stops applying.
    pub mean_n_bo: HashMap<String, f64>,
    /// Former pairs sharing **two or more** ligands, summed over frames.
    ///
    /// Zero for a corner-sharing network, which is what the conventional Qn
    /// analysis assumes.  Non-zero means one neighbour contributes two bridging
    /// oxygens, so `qn` and "how many neighbours" stop being the same number.
    /// In phosphates this is vanishingly rare, so a non-zero value more often
    /// means the cutoff is too large than that the structure really shares edges.
    pub n_edge_sharing: usize,
    /// 配体类型分布：`(label, partner_elements, bin)`，按 (元素, `class_rank`) 排序。
    /// `fraction` 的分母是**该配体元素**的原子数
    pub oxy_dist: Vec<(String, Vec<String>, Bin)>,
    /// 配体元素 → 类型分布（`O_f`/`O_n`/`O_b`/`O_t`），已对伙伴维度聚合。
    /// 与 `oxy_dist` 是两个粒度，`sd` 各自累加
    pub ligand_dist: HashMap<String, Vec<(String, Bin)>>,
    /// 桥联统计：每个桥联配体贡献一条「两端位点状态」的观测，
    /// 只存规范半边（两端按 `SiteState` 排序，小的在前）
    pub linkage: Vec<(LinkKey, Bin)>,
    /// 参与统计的帧数
    pub n_frames: usize,
    /// 每帧原子数
    pub n_atoms: usize,
    /// 本次分析的参数（截断表 / 修饰子），供 `meta_lines` 使用
    pub params: TypeParams,
}

impl NetworkResult {
    /// Batch-wide parameters for the `#` comment block.
    ///
    /// Only what is shared by every input goes here — the cutoff table and the
    /// modifier list.  Per-input quantities (frames, atoms, composition) belong in
    /// the CLI's `[inputs]` summary, or they masquerade as global facts.
    ///
    /// `per_input` names the pairs whose cutoff was derived from each input's own g(r):
    /// they render as `P-O=auto`, because this header is shared by the whole batch and
    /// `self` holds only the first input's value. The per-input values go to `[inputs]`.
    pub fn meta_lines(&self, per_input: &[(String, String)]) -> Vec<String> {
        let fmt = |t: &CutoffTable| -> String {
            t.iter()
                .map(|((a, b), c)| {
                    if per_input.iter().any(|(x, y)| x == a && y == b) {
                        format!("{a}-{b}=auto")
                    } else {
                        format!("{a}-{b}={c}")
                    }
                })
                .collect::<Vec<_>>()
                .join("  ")
        };
        let mut v = vec![format!("cutoffs   : {}", fmt(&self.params.cutoffs))];
        if !self.params.modifier_cutoffs.is_empty() {
            v.push(format!("modifiers : {}", fmt(&self.params.modifier_cutoffs)));
        }
        if !per_input.is_empty() {
            v.push("auto      : first minimum of g(r) behind its first peak, per input;".to_string());
            v.push("            the values are in the cutoff column of [inputs]".to_string());
        }
        v.push("fraction  : mean over frames; sd = sample std (ddof=1) of the".to_string());
        v.push("            per-frame fraction — a spread, not a standard error".to_string());
        v
    }

    /// Long-format projections, one per product granularity.
    ///
    /// | table | one row per | key columns |
    /// |---|---|---|
    /// | `qn` | Qn former × Qn | `label, former, qn` |
    /// | `qn_partner` | Qn former × Qn × partner split | `label, former, qn, m_<X>…` |
    /// | `ligand_type` | ligand type × partner pair | `label, type, former_a, former_b` |
    /// | `coordination` | element × coordination number | `element, cn` |
    /// | `composition` | species | `label, element` |
    /// | `linkage` | bridge × both site states | `linkage, ligand, elem_a, qn_a, cn_a, …` |
    ///
    /// Every distribution table then carries `count, fraction, sd`.
    ///
    /// **Why six tables.**  `qn` is the marginal of `qn_partner` over the partner
    /// dimension, and is a separate table rather than a `groupby` because the plain
    /// Qn distribution is a primary product: it has to be readable by opening the
    /// file.  `sd` genuinely has to be re-accumulated rather than summed across
    /// partner rows — the variance of a sum is not the sum of variances when the
    /// terms are correlated.  The three distributions have different value-column
    /// semantics, so merging them would make a `groupby` on the value column
    /// meaningless, and `composition` is one row per species rather than per value,
    /// a different granularity again.
    ///
    /// **`qn` and `coordination` are different quantities.**  `qn` counts only the
    /// homonuclear connections (P–O–P for a P) and exists only for [`TypeParams::qn_formers`];
    /// `coordination` counts every ligand inside the cutoff and exists for every
    /// former and modifier.  A former with no non-bridging ligand makes them equal,
    /// which is a fact about that system, not a definition.
    ///
    /// The `qn` and `qn_partner` tables are **omitted entirely** when no former is a
    /// Qn element: a header-only file reads as "measured, and it was zero".
    pub fn to_tables(&self) -> Vec<(String, Table)> {
        // (Z, symbol) order, as md and the writers (review 2026-11-06 D5)
        let mut formers: Vec<&String> = self.qn_dist.keys().collect();
        formers.sort_by(|a, b| canonical_cmp(a, b));
        let mut elems: Vec<&String> = self.cn_dist.keys().collect();
        elems.sort_by(|a, b| canonical_cmp(a, b));

        let mut out = Vec::with_capacity(6);
        out.extend(self.qn_table(&formers));
        out.extend(self.qn_partner_table());
        out.push(self.ligand_type_table());
        out.push(self.coordination_table(&elems));
        out.push(self.composition_table(&formers, &elems));
        out.push(self.linkage_table());
        out
    }

    /// `qn` — the **marginal** Qn distribution.  `None` when no former is a Qn element.
    fn qn_table(&self, formers: &[&String]) -> Option<(String, Table)> {
        if formers.is_empty() {
            return None;
        }
        let (mut l_col, mut f_col, mut v_col) = (Vec::new(), Vec::new(), Vec::new());
        let mut bins = Vec::new();
        for former in formers {
            for (n, b) in &self.qn_dist[*former] {
                l_col.push(species_label(former, Some(*n), 0));
                f_col.push((*former).clone());
                v_col.push(n.to_string());
                bins.push(*b);
            }
        }
        let mut t = Table::new();
        t.push_text("label", l_col).push_text("former", f_col).push_text("qn", v_col);
        push_bins(&mut t, &bins);
        for line in [
            "table   : Qn speciation — one row per (former, Qn).",
            "          n = HOMONUCLEAR connections only (P-O-P for a P), following",
            "          the literature's Q^n_m / P^n_(mAl,xB): the heteronuclear ones",
            "          are the m values in network_qn_partner.csv, and the TOTAL",
            "          bridge count is n + Sum(m), not n.  A P-Q1 row therefore",
            "          still contains phosphorus with any number of P-O-Al bridges",
            "label   : structural unit, <element>-Q<n>.  NOTE this is the UNIT",
            "          vocabulary; the exported trajectory labels the same site as",
            "          P_2 (atom vocabulary), which is what -x/-y select on",
            "former  : network former element",
            "qn      : homonuclear connections on the site (the literature's n)",
            "count   : occurrences summed over all frames",
            "fraction: mean over frames of that frame's fraction of this former",
            "sd      : sample std (ddof=1) of the per-frame fraction; a spread",
            "          between snapshots, NOT a standard error — MD frames correlate",
            "note    : formers described by coordination number instead (Al, …) are",
            "          absent here by design; read network_coordination.csv for them",
        ] { t.meta_line(line); }
        Some(("qn".to_string(), t))
    }

    /// `qn_partner` — the **joint** Qn × partner-element distribution, the literature's Q^n(mAl).
    fn qn_partner_table(&self) -> Option<(String, Table)> {
        if self.qn_partner_dist.is_empty() {
            return None;
        }
        let partner_elems: Vec<String> = {
            let mut s: Vec<String> = self.qn_partner_dist.values()
                .flat_map(|rows| rows.iter().flat_map(|((_, to), _)| to.keys().cloned()))
                .collect();
            s.sort_by(|a, b| canonical_cmp(a, b));
            s.dedup();
            s
        };
        let mut pf: Vec<&String> = self.qn_partner_dist.keys().collect();
        pf.sort_by(|a, b| canonical_cmp(a, b));
        let (mut l_col, mut f_col, mut v_col) = (Vec::new(), Vec::new(), Vec::new());
        let mut m_cols: Vec<Vec<String>> = vec![Vec::new(); partner_elems.len()];
        let mut bins = Vec::new();
        for former in &pf {
            for ((n, to), b) in &self.qn_partner_dist[*former] {
                l_col.push(species_label(former, Some(*n), 0));
                f_col.push((*former).clone());
                v_col.push(n.to_string());
                for (i, p) in partner_elems.iter().enumerate() {
                    // With two Qn formers (`--qn P,Al`, or B and P under the default) the former's
                    // own column exists for the other's rows; on its own rows it is 0 by
                    // definition (never its own heteronuclear partner), a count, not a gap, so
                    // `qn + Sum(m_)` holds on every row (review 2026-11-22 D5-3)
                    m_cols[i].push(to.get(p).copied().unwrap_or(0).to_string());
                }
                bins.push(*b);
            }
        }
        let mut t = Table::new();
        t.push_text("label", l_col).push_text("former", f_col).push_text("qn", v_col);
        for (p, col) in partner_elems.iter().zip(m_cols) {
            t.push_text(format!("m_{p}"), col);
        }
        push_bins(&mut t, &bins);
        for line in [
            "table   : Q^n_m — the Qn distribution split by partner element.",
            "          network_qn.csv is this table's marginal over the m_ columns.",
            "label   : structural unit, <element>-Q<n>; repeats across the rows",
            "          that share a Qn.  The partner split is kept in columns",
            "          rather than folded into the label: with two heteronuclear",
            "          partners the label would grow to P-Q1(2Al,1B), and these",
            "          columns are what you filter on anyway",
            "qn      : homonuclear connections on the site (the literature's n)",
            "m_<X>   : HETERONUCLEAR connections to element X (the literature's m).",
            "          Same-element links are qn, never m_: with two Qn formers",
            "          the column m_<own element> is 0 on that former's own rows.",
            "          Total bridging connections = qn + Sum(m_).",
            "          A ligand shared by 3 formers connects this site to TWO",
            "          partners and contributes 2, so qn + Sum(m_) can exceed the",
            "          number of bridging oxygens — see n_bo in the composition",
            "          table for that count",
            "count/fraction/sd: as in network_qn.csv, but re-accumulated at this",
            "          granularity — sd cannot be summed across partner rows,",
            "          the terms are correlated",
        ] { t.meta_line(line); }
        Some(("qn_partner".to_string(), t))
    }

    /// `ligand_type` — partner elements as data columns, not encoded into the label.
    fn ligand_type_table(&self) -> (String, Table) {
        let (mut lbl, mut ty) = (Vec::new(), Vec::new());
        let (mut fa, mut fb) = (Vec::new(), Vec::new());
        let mut bins = Vec::new();
        for (label, partners, b) in &self.oxy_dist {
            lbl.push(ligand_row_label(label, partners));
            ty.push(label.clone());
            fa.push(partners.first().cloned().unwrap_or_default());
            fb.push(partners.get(1).cloned().unwrap_or_default());
            bins.push(*b);
        }
        let mut t = Table::new();
        t.push_text("label", lbl).push_text("type", ty)
            .push_text("former_a", fa).push_text("former_b", fb);
        push_bins(&mut t, &bins);
        for line in [
            "table   : ligand speciation — how many formers each ligand atom touches.",
            "label   : the whole row read as one string, <former_a>-<type>-<former_b>.",
            "          Missing ends are left off, not padded: O_f, P-O_n, Al-O_b-P, O_t",
            "type    : <element>_f free (0 formers)   <element>_n non-bridging (1)",
            "          <element>_b bridging (2)       <element>_t tricluster (3+)",
            "former_a: the formers it bridges, kept as their own columns so",
            "former_b: former_a=='Al' and former_b=='Al' stays a plain query.",
            "          Both empty for _f, only former_a set for _n.  A tricluster",
            "          leaves both empty: it has no single pair, its pairs are",
            "          enumerated in network_linkage.csv",
            "fraction: denominator is that LIGAND ELEMENT's atom count — the",
            "          literature's BO-fraction convention.  In a two-ligand system",
            "          (--Al-O and --Al-F) O_b is a fraction of O, not of O+F",
        ] { t.meta_line(line); }
        ("ligand_type".to_string(), t)
    }

    /// `coordination` — formers and modifiers share one table.
    fn coordination_table(&self, elems: &[&String]) -> (String, Table) {
        let (mut e_col, mut v_col) = (Vec::new(), Vec::new());
        let mut bins = Vec::new();
        for elem in elems {
            for (v, b) in &self.cn_dist[*elem] {
                e_col.push((*elem).clone());
                v_col.push(v.to_string());
                bins.push(*b);
            }
        }
        let mut t = Table::new();
        t.push_text("element", e_col).push_text("cn", v_col);
        push_bins(&mut t, &bins);
        for line in [
            "table   : coordination number distribution, one row per (element, cn).",
            "element : every former AND every modifier — a modifier has no Qn, so",
            "          this table is the whole of what describes it",
            "cn      : ligands within the cutoff, counting bridging and non-bridging",
            "          alike.  NOT the same quantity as network_qn.csv's qn, which",
            "          counts homonuclear connections only (P-O-P for a P)",
            "fraction: denominator is that element's atom count, so it sums to 1",
            "          within each element",
        ] { t.meta_line(line); }
        ("coordination".to_string(), t)
    }

    /// `composition` — one row per species, the denominator always *that element*'s atom count.
    fn composition_table(&self, formers: &[&String], elems: &[&String]) -> (String, Table) {
        // Each element is described one way only: Qn formers by Qn, the other formers and
        // the modifiers by coordination number, ligands by type. So "the fractions of each
        // element sum to 1" is an identity that can be checked
        let (mut l_col, mut e_col) = (Vec::new(), Vec::new());
        let mut bins = Vec::new();
        for former in formers {
            for (n, b) in &self.qn_dist[*former] {
                l_col.push(species_label(former, Some(*n), 0));
                e_col.push((*former).clone());
                bins.push(*b);
            }
        }
        for elem in elems {
            // Qn 形成子已由上一段给出,不再按配位数重复一遍
            if self.qn_dist.contains_key(*elem) { continue; }
            for (v, b) in &self.cn_dist[*elem] {
                l_col.push(species_label(elem, None, *v));
                e_col.push((*elem).clone());
                bins.push(*b);
            }
        }
        let mut ligs: Vec<&String> = self.ligand_dist.keys().collect();
        ligs.sort_by(|a, b| canonical_cmp(a, b));
        for elem in ligs {
            for (label, b) in &self.ligand_dist[elem] {
                l_col.push(label.clone());
                e_col.push(elem.clone());
                bins.push(*b);
            }
        }
        let mut t = Table::new();
        t.push_text("label", l_col).push_text("element", e_col);
        push_bins(&mut t, &bins);
        for line in [
            "table   : structural composition — one row per species, at a glance.",
            "          A digest of the other tables, not a new measurement.",
            "label   : P-Q2 (Qn unit)  Al_4 (4-coordinate former)  O_b (bridging",
            "          ligand)  Zn_4 (4-coordinate modifier)",
            "element : the element the species belongs to; group on it",
            "fraction: denominator is that ELEMENT's atom count.  Q2 as a fraction of",
            "          all P, Al_4 as a fraction of all Al, O_b as a fraction of all O",
            "          — so each element's rows sum to 1, which is worth checking",
            "note    : every element is characterised ONE way — Qn formers by Qn,",
            "          other formers and modifiers by coordination number, ligands by",
            "          type.  P therefore has no cn rows here; see",
            "          network_coordination.csv for those",
            "sd      : re-accumulated per frame at THIS granularity, never summed from",
            "          the source tables — O_b aggregates three partner rows, and the",
            "          variance of a sum is not the sum of variances",
            "means   : mean Qn and mean CN are in the [inputs] block above, one line",
            "          per input; they are per-input scalars, not rows",
        ] { t.meta_line(line); }
        ("composition".to_string(), t)
    }

    /// `linkage` — one row per (ligand × the state of both ends) combination.
    fn linkage_table(&self) -> (String, Table) {
        // linkage: one row per combination of ligand x the site state of each end
        let mut txt: [Vec<String>; 4] = Default::default();
        let mut nums: [Vec<String>; 5] = Default::default();
        let mut bins = Vec::new();
        for ((a, b_site, ligand, n_formers), bin) in &self.linkage {
            // the display column goes through AtomType::label, the vocabulary of the exported trajectory
            txt[0].push(format!("{}-{ligand}-{}",
                                site_label(&self.params, a), site_label(&self.params, b_site)));
            txt[1].push(ligand.clone());
            txt[2].push(a.0.clone());
            txt[3].push(b_site.0.clone());
            nums[0].push(a.1.to_string());
            nums[1].push(a.2.to_string());
            nums[2].push(b_site.1.to_string());
            nums[3].push(b_site.2.to_string());
            nums[4].push(n_formers.to_string());
            bins.push(*bin);
        }
        let [c_link, c_lig, c_a, c_b] = txt;
        let [n_a, cn_a, n_b, cn_b, nf] = nums;
        let mut t = Table::new();
        t.push_text("linkage", c_link)
            .push_text("ligand", c_lig)
            .push_text("elem_a", c_a)
            .push_text("qn_a", n_a)
            .push_text("cn_a", cn_a)
            .push_text("elem_b", c_b)
            .push_text("qn_b", n_b)
            .push_text("cn_b", cn_b)
            .push_text("n_formers", nf);
        push_bins(&mut t, &bins);
        for line in [
            "table   : bridge connectivity — one row per (ligand, state of each end).",
            "linkage : human-readable form, <label>-<ligand>-<label>.  The digit is",
            "          the Qn for a Qn former and the COORDINATION NUMBER for any",
            "          other former, which is the literature's own convention",
            "          (Q2 vs Al[4]).  Filter on the numeric columns, not this text",
            "ligand  : element of the bridging atom.  Al-O-P and Al-F-P are different",
            "          bridges and never share a row",
            "qn_*    : HOMONUCLEAR connections on that end (P-O-P for a P), the n of",
            "          the literature's Q^n_m.  Defined for every former, including",
            "          those not reported with a Qn speciation (Al-O-Al for an Al)",
            "cn_*    : coordination number of that end",
            "n_formers: 2 for a true bridge.  A ligand shared by n formers is a",
            "          tricluster and contributes C(n,2) rows, all tagged with its n",
            "note    : each pair is stored ONCE, canonically ordered, because a bridge",
            "          has no direction — so a row sum is not a site's total",
            "          involvement.  Both ends carry both numbers, so \"what is the",
            "          homonuclear count of that 4-coordinate Al\" is answerable",
        ] { t.meta_line(line); }
        ("linkage".to_string(), t)
    }
}

fn push_bins(t: &mut Table, bins: &[Bin]) {
    t.push_text("count", bins.iter().map(|b| b.count.to_string()).collect())
        .push_num("fraction", bins.iter().map(|b| b.fraction).collect())
        .push_num("sd", bins.iter().map(|b| b.sd).collect());
}

// ─── 逐帧中间数据 ─────────────────────────────────────────────────────────────

/// One frame's histograms with the denominators that turn them into fractions.
struct FrameData {
    /// Qn 元素 → (Qn 直方图, 该元素原子数) —— 边际。非 Qn 形成子不在内
    qn: HashMap<String, (HashMap<u32, usize>, usize)>,
    /// Qn 元素 → (Qn×伙伴分解直方图, 该元素原子数) —— 联合
    qn_partner: HashMap<String, (HashMap<BridgeKey, usize>, usize)>,
    /// 元素 → (配位数直方图, 该元素原子数)，形成子与修饰子共用
    cn: HashMap<String, (HashMap<u32, usize>, usize)>,
    /// 配体类型 → 计数
    oxy: HashMap<OxyKey, usize>,
    /// 配体元素 → (类型直方图, 该元素原子数) —— composition 的配体部分,
    /// 且是 oxy 的分母来源。逐元素而非全体配体:「桥氧占全部氧的比例」是文献的
    /// BO fraction 口径,「桥氧占 O+F 的比例」不对应任何常用量
    ligand: LigandHist,
    /// Element → (bridging oxygens summed over its formers, formers), only for the pooled
    /// mean_n_bo: a histogram per frame used to be built only to be summed (review
    /// 2026-12-10 F5-6)
    n_bo: HashMap<String, (usize, usize)>,
    /// 共享 ≥2 个配体的形成子对数（共边多面体）
    n_edge_sharing: usize,
    /// 桥联组合 → 计数
    linkage: HashMap<LinkKey, usize>,
    /// 本帧的桥联观测总数（linkage 的分母）
    n_links: usize,
}

// ─── 顶层入口 ─────────────────────────────────────────────────────────────────

/// Network statistics over a whole trajectory. Every frame needs a 3-D periodic cell.
///
/// An error for an empty trajectory, no former-ligand cutoff, a frame without a
/// cell, or a cutoff past the minimum-image bound.
pub fn calc_network(traj: &Trajectory, params: &TypeParams) -> ferro_core::Result<NetworkResult> {
    calc_network_typed(traj, params, |_, _| {})
}

/// [`calc_network`], also handing every frame with its atom types to `on_types`, in
/// frame order — what `ferro net --export-traj` writes, taken from the same
/// classification as the statistics rather than a second pass (review A-6). Each frame's
/// types go to the caller as soon as they are classified, not kept for the whole
/// trajectory (review 2026-12-10 F5-1).
pub fn calc_network_typed(
    traj: &Trajectory,
    params: &TypeParams,
    on_types: impl FnMut(&Frame, Vec<AtomType>),
) -> ferro_core::Result<NetworkResult> {
    // Named first, as before the statistics were summed frame by frame
    if traj.frames.is_empty() { return Err(ChemError("trajectory is empty".into())); }
    let mut acc = NetworkAccumulator::new(params)?;
    acc.push(&traj.frames, on_types)?;
    acc.finish()
}

/// [`calc_network_typed`] for frames that come one chunk at a time, such as a trajectory
/// read frame by frame: `new`, then `push` every frame in order, then `finish`, which gives
/// `calc_network`'s result to the bit (review 2026-12-10 F8-1, D2 step 2).
pub struct NetworkAccumulator {
    params: TypeParams,
    n_frames: usize,
    /// Frame 0's composition, which every frame must have; its atom count is `n_atoms`
    first: Option<BTreeMap<String, usize>>,
    n_atoms: usize,
    /// The largest cutoff of a pair present in frame 0, with its name
    bound: Option<(String, f64)>,
    /// The tightest frame and its bound, once a frame's minimum-image bound is below the
    /// largest cutoff: the classification stops, and `finish` names it
    exceeded: Option<(usize, f64)>,
    acc: Accumulator,
}

impl NetworkAccumulator {
    pub fn new(params: &TypeParams) -> ferro_core::Result<Self> {
        if params.cutoffs.is_empty() { return Err(ChemError("no former-ligand cutoff given".into())); }
        params.validate()?;
        Ok(Self {
            params: params.clone(), n_frames: 0, first: None, n_atoms: 0, bound: None, exceeded: None,
            acc: Accumulator::default(),
        })
    }

    /// Classifies `frames`, the next ones in order, handing each frame with its atom types to
    /// `on_types` as [`calc_network_typed`] does. Each frame is checked as it comes, its errors
    /// naming it by its number in the whole stream.
    /// An error leaves the accumulator part-way through `frames`: drop it, push and finish no more.
    /// Unlike [`calc_network_typed`], an error in a later push or in `finish` comes after
    /// `on_types` has had the frames of the earlier pushes: a caller writing them out holds
    /// them until `finish` succeeds.
    pub fn push(&mut self, frames: &[Frame], mut on_types: impl FnMut(&Frame, Vec<AtomType>)) -> ferro_core::Result<()> {
        // Fractions average over every frame, an absent element counting 0, and n_atoms comes
        // from frame 0: a frame of another composition would dilute both silently
        fn composition(f: &Frame) -> BTreeMap<String, usize> {
            let mut c = BTreeMap::new();
            for a in f.atoms() { *c.entry(a.element.to_string()).or_default() += 1; }
            c
        }
        let mut cells = Vec::with_capacity(frames.len());
        for frame in frames {
            let k = self.n_frames;
            let comp = composition(frame);
            match &self.first {
                None => {
                    // Coordination goes by the minimum image: past the bound of the largest cutoff,
                    // ligands in farther images are missed. A frame without a cell is an error, as
                    // in every other analysis, not skipped (review A-6). Only pairs present in the
                    // composition count, as in classify_with_cell: an absent pair's cutoff is never
                    // used (review 2026-12-10 F5-G2)
                    self.bound = self.params.cutoffs.iter().chain(&self.params.modifier_cutoffs)
                        .filter(|((a, b), _)| comp.contains_key(a.as_str()) && comp.contains_key(b.as_str()))
                        .max_by(|x, y| x.1.total_cmp(y.1))
                        .map(|((a, b), &rcut)| (format!("{a}-{b} cutoff"), rcut));
                    self.n_atoms = frame.n_atoms();
                    self.first = Some(comp);
                }
                Some(first) if *first != comp => return Err(ChemError(format!(
                    "frame {k} has another composition than frame 0; network statistics need a fixed one"
                ))),
                Some(_) => {}
            }
            let pc = check::periodic_cell_at(k, frame)?;
            let tight = pc.mic_bound();
            if let Some((_, rcut)) = &self.bound
                && *rcut > tight && self.exceeded.is_none_or(|(_, b)| tight < b) {
                self.exceeded = Some((k, tight));
            }
            cells.push(pc);
            self.n_frames += 1;
        }
        // Past the bound the classification is wrong, and finish refuses it
        if self.exceeded.is_some() {
            return Ok(());
        }

        // Frames are classified in parallel but pushed in frame order, so the Welford moments
        // are bit-identical whatever the thread count; a rayon fold/reduce merged them in an
        // order set by the schedule (review 2026-10-30 A2-M1, as R3-1 did for md)
        let params = &self.params;
        let acc = &mut self.acc;
        let pairs: Vec<(&Frame, &PeriodicCell)> = frames.iter().zip(&cells).collect();
        crate::md::util::par_map_in_order(&pairs, |&(frame, cell)| {
            let ft = classify::classify_with_cell(frame, cell, params)
                .expect("checked at the entry by validate and above against the minimum-image bound");
            let fd = compute_frame(&ft, frame);
            (fd, frame, ft.types)
        }, |(fd, frame, types)| {
            acc.push(&fd);
            on_types(frame, types);
        });
        Ok(())
    }

    /// The statistics of the frames pushed.
    pub fn finish(self) -> ferro_core::Result<NetworkResult> {
        if self.n_frames == 0 { return Err(ChemError("trajectory is empty".into())); }
        if let (Some((i, bound)), Some((name, rcut))) = (self.exceeded, &self.bound) {
            // check::within_mic_bound's words, for the tightest frame as it names it
            return Err(ChemError(format!(
                "{name} {rcut:.3} Å exceeds the minimum-image bound {bound:.3} Å of the cell (frame {i})"
            )));
        }
        Ok(self.acc.finalize(self.n_frames, self.n_atoms, self.params))
    }
}

// ─── 单帧计算 ─────────────────────────────────────────────────────────────────

fn compute_frame(ft: &FrameTypes, frame: &Frame) -> FrameData {
    let types = &ft.types;

    let mut bridge: HashMap<String, (HashMap<u32, usize>, usize)> = HashMap::new();
    let mut partner: HashMap<String, (HashMap<BridgeKey, usize>, usize)> = HashMap::new();
    let mut cn: HashMap<String, (HashMap<u32, usize>, usize)> = HashMap::new();
    let mut oxy: HashMap<OxyKey, usize> = HashMap::new();
    let mut ligand: LigandHist = HashMap::new();
    let mut n_bo: HashMap<String, (usize, usize)> = HashMap::new();

    for t in types {
        match t {
            // A Q^n distribution exists only when `qn` is Some; a former without one (Al) goes
            // into the coordination table only. The rule is read off the type, not looked up
            // in params again: the type carries the convention it was classified by
            AtomType::Former { elem, qn: q, cn: c, bridges_to, n_bo: b } => {
                let nb = slot(&mut n_bo, elem);
                nb.0 += *b as usize;
                nb.1 += 1;
                if let Some(n) = q {
                    tally(&mut bridge, elem, *n);
                    // Only links to other elements: the same-element column always equals n,
                    // repeated information, and the literature's Q^n_mAl,xB has no index for it
                    let mut hetero = bridges_to.clone();
                    hetero.remove(elem);
                    tally(&mut partner, elem, (*n, hetero));
                }
                tally(&mut cn, elem, *c);
            }
            AtomType::Modifier { elem, cn: c } => tally(&mut cn, elem, *c),
            AtomType::Ligand { elem, .. } => {
                let label = t.label();
                tally(&mut ligand, elem, (t.class_rank(), label.clone()));
                *oxy.entry(oxy_key(t, label)).or_insert(0) += 1;
            }
            // A ligand element's atom taken by another role (an element both ligand and former)
            // is counted above; classify never leaves a ligand atom as Other (review 2026-11-06
            // A5-9: a per-frame ligand list fed only a debug_assert of that)
            AtomType::Other { .. } => {}
        }
    }
    let (linkage, n_links, n_edge_sharing) = bridge_stats(ft, frame);

    FrameData { qn: bridge, qn_partner: partner, cn, oxy, ligand, n_bo, n_edge_sharing, linkage, n_links }
}

/// Counts one atom of `elem` under `key`: into the element's histogram and its atom count
/// (review 2026-12-10 F5-5: written out five times).
fn tally<K: std::hash::Hash + Eq>(map: &mut HashMap<String, (HashMap<K, usize>, usize)>, elem: &str, key: K) {
    let (hist, atoms) = slot(map, elem);
    *hist.entry(key).or_insert(0) += 1;
    *atoms += 1;
}

/// The frame's bridges: (linkage counts, bridge observations, edge-sharing former pairs).
///
/// Every ligand bonded to two or more formers records the site states of its formers pair
/// by pair. A three-coordinated ligand gives C(3,2) = 3 records, told apart by the
/// n_formers column rather than dropped.
fn bridge_stats(ft: &FrameTypes, frame: &Frame) -> (HashMap<LinkKey, usize>, usize, usize) {
    let types = &ft.types;
    let site = |i: usize| -> Option<SiteState> {
        match &types[i] {
            AtomType::Former { elem, cn, bridges_to, .. } => {
                // Same-element links are the literature's n. Defined for a former without
                // Q^n (Al) too (its Al-O-Al count), so both ends of a linkage give it
                let n = bridges_to.get(elem).copied().unwrap_or(0);
                Some((elem.clone(), n, *cn))
            }
            _ => None,
        }
    };
    let mut linkage: HashMap<LinkKey, usize> = HashMap::new();
    let mut n_links = 0usize;
    // How many ligands each pair of formers shares. One is corner sharing (the usual in
    // phosphates), two or more edge sharing. Traditional Q^n analysis assumes corners only:
    // with an edge shared, one pair of neighbours gives two bridging oxygens, and Q^n is no
    // longer the number of neighbours linked
    let mut shared: HashMap<(usize, usize), usize> = HashMap::new();
    for (&lig_idx, formers) in &ft.ligand_formers {
        if formers.len() < 2 { continue; }
        let n_formers = formers.len();
        // The element in the middle of the bridge. With several ligands, Al-O-P and Al-F-P
        // are two bridges; counted together they give a number no experiment reproduces
        let ligand_elem = frame.element(lig_idx).to_string();
        for i in 0..n_formers {
            for j in (i + 1)..n_formers {
                let (Some(a), Some(b)) = (site(formers[i]), site(formers[j])) else { continue };
                // The canonical half: a bridge has no direction, A-O-B and B-O-A are one observation
                let (a, b) = if site_key(&a) <= site_key(&b) { (a, b) } else { (b, a) };
                *linkage.entry((a, b, ligand_elem.clone(), n_formers)).or_insert(0) += 1;
                n_links += 1;
                // `formers` is sorted, so (i, j) is already in canonical order
                *shared.entry((formers[i], formers[j])).or_insert(0) += 1;
            }
        }
    }
    let n_edge_sharing = shared.values().filter(|&&c| c >= 2).count();
    (linkage, n_links, n_edge_sharing)
}

/// `map[key]`, inserted as the default the first time: an atom of an element already
/// seen in the frame allocates no String key (review 2026-12-09 E5-3).
fn slot<'m, V: Default>(map: &'m mut HashMap<String, V>, key: &str) -> &'m mut V {
    if !map.contains_key(key) {
        map.insert(key.to_string(), V::default());
    }
    map.get_mut(key).expect("inserted above")
}

// ─── 跨帧累加器 ───────────────────────────────────────────────────────────────

#[derive(Default)]
struct Accumulator {
    /// Qn 元素 → { Qn → 矩 }（边际）
    qn: HashMap<String, BTreeMap<u32, Moments>>,
    /// Qn 元素 → { (Qn, 伙伴分解) → 矩 }（联合）。
    /// 必须与边际分开累加：和的方差不等于方差的和
    qn_partner: HashMap<String, BTreeMap<BridgeKey, Moments>>,
    /// 元素 → { 配位数 → 矩 }
    cn: HashMap<String, BTreeMap<u32, Moments>>,
    /// 配体类型 × 伙伴对 → 矩（键含元素与 rank，天然有序）
    oxy: BTreeMap<OxyKey, Moments>,
    /// 配体元素 → { 类型标签 → 矩 }。**独立累加**,不是把 oxy 的行相加 ——
    /// 相关项之和的方差不等于方差之和,`O_b` 的 sd 只能逐帧重算
    ligand: HashMap<String, BTreeMap<LigandKey, Moments>>,
    /// 桥联组合 → 矩
    linkage: BTreeMap<LinkKey, Moments>,
    /// Element → (Σ value·count, Σ count) of the bridging-oxygen count, for its pooled
    /// mean. Not the pooled Qn: qn counts same-element links, n_bo counts bridging
    /// oxygens, and with three-coordinated oxygens n_bo < qn + Σm. (The pooled Qn and
    /// CN means come from `Moments::count` of their histograms.)
    n_bo_sum: HashMap<String, (f64, usize)>,
    /// 全轨迹累计的共边形成子对数
    n_edge_sharing: usize,
}

/// Folds one frame's histogram into `dst`, converting counts to fractions with
/// `total` as the denominator.
fn push_hist<K: Ord + Clone>(
    dst: &mut HashMap<String, BTreeMap<K, Moments>>,
    elem: &str,
    hist: &HashMap<K, usize>,
    total: usize,
) {
    // total >= 1: compute_frame creates an entry by counting its first atom
    let slot = dst.entry(elem.to_string()).or_default();
    for (k, &c) in hist {
        slot.entry(k.clone()).or_default().push(c, c as f64 / total as f64);
    }
}

impl Accumulator {
    fn push(&mut self, fd: &FrameData) {
        for (elem, (hist, total)) in &fd.qn {
            push_hist(&mut self.qn, elem, hist, *total);
        }
        for (elem, (hist, total)) in &fd.qn_partner {
            push_hist(&mut self.qn_partner, elem, hist, *total);
        }
        for (elem, (hist, total)) in &fd.cn {
            push_hist(&mut self.cn, elem, hist, *total);
        }
        for (elem, (hist, total)) in &fd.ligand {
            push_hist(&mut self.ligand, elem, hist, *total);
        }
        // oxy 的分母是该配体元素的原子数,与 ligand 一致
        // Every ligand atom counts into both oxy and ligand, so its element has a total >= 1
        for (key, &c) in &fd.oxy {
            let total = fd.ligand[&key.0].1;
            self.oxy.entry(key.clone()).or_default().push(c, c as f64 / total as f64);
        }
        self.n_edge_sharing += fd.n_edge_sharing;
        // Whole numbers, exact as f64: the same sums the histograms gave, in any order
        for (elem, &(sum, formers)) in &fd.n_bo {
            let e = self.n_bo_sum.entry(elem.clone()).or_insert((0.0, 0));
            e.0 += sum as f64;
            e.1 += formers;
        }
        // No link leaves linkage empty: the division is never by 0
        for (key, &c) in &fd.linkage {
            self.linkage.entry(key.clone()).or_default()
                .push(c, c as f64 / fd.n_links as f64);
        }
    }

    fn finalize(self, n_frames: usize, n_atoms: usize, params: TypeParams) -> NetworkResult {
        let to_dist = |m: &BTreeMap<u32, Moments>| -> Vec<(u32, Bin)> {
            m.iter().map(|(&v, mo)| (v, mo.finish(n_frames))).collect()
        };
        // Pooled mean of a histogram: Σ value·count / Σ count over every frame. The
        // products and sums are integers held exactly in f64, so the order is immaterial.
        // Every key was made by counting at least one atom, so n > 0
        let pooled = |m: &BTreeMap<u32, Moments>| -> f64 {
            let (s, n) = m.iter()
                .fold((0.0, 0usize), |(s, n), (&v, mo)| (s + v as f64 * mo.count as f64, n + mo.count));
            s / n as f64
        };
        // The accumulator is consumed: its maps move into the result, their keys are not
        // cloned; qn and cn give their distribution and mean in one pass (review 2026-12-09 E5-9)
        let dist_and_mean = |map: HashMap<String, BTreeMap<u32, Moments>>| -> (HashMap<_, _>, HashMap<_, _>) {
            map.into_iter().map(|(e, m)| ((e.clone(), to_dist(&m)), (e, pooled(&m)))).unzip()
        };

        // Only elements the trajectory really holds are kept. One named in the parameters but
        // absent would get a mean of 0.0, passing "absent" off as "averages zero"; in the long
        // tables absence is simply no row
        let (qn_dist, mean_qn) = dist_and_mean(self.qn);
        let qn_partner_dist: HashMap<_, _> = self.qn_partner.into_iter()
            .map(|(e, m)| {
                let rows = m.into_iter().map(|(k, mo)| (k, mo.finish(n_frames))).collect();
                (e, rows)
            })
            .collect();
        let (cn_dist, mean_cn) = dist_and_mean(self.cn);
        // Keyed by n_bo_sum, not qn: a former without Q^n (Al) has bridging oxygens too.
        // Every key counted at least one former
        let mean_n_bo: HashMap<_, _> = self.n_bo_sum.into_iter()
            .map(|(e, (s, n))| (e, s / n as f64)).collect();

        let ligand_dist: HashMap<_, _> = self.ligand.into_iter()
            .map(|(e, m)| {
                let rows: Vec<(String, Bin)> = m.into_iter()
                    .map(|((_, lbl), mo)| (lbl, mo.finish(n_frames)))
                    .collect();
                (e, rows)
            })
            .collect();

        // The maps order by string; the rows go in Z order, as every element list of net (D5)
        let mut oxy: Vec<_> = self.oxy.into_iter().collect();
        oxy.sort_by_cached_key(|((e, rank, lbl, partners), _)| {
            (z_key(e), *rank, lbl.clone(), partners.iter().map(|p| z_key(p)).collect::<Vec<_>>())
        });
        let oxy_dist: Vec<(String, Vec<String>, Bin)> = oxy.into_iter()
            .map(|((_, _, lbl, partners), mo)| (lbl, partners, mo.finish(n_frames)))
            .collect();

        let mut linkage: Vec<(LinkKey, Bin)> = self.linkage.into_iter()
            .map(|(k, mo)| (k, mo.finish(n_frames)))
            .collect();
        linkage.sort_by_cached_key(|((a, b, lig, n), _)| (site_key(a), site_key(b), z_key(lig), *n));

        NetworkResult {
            qn_dist, qn_partner_dist, mean_qn, cn_dist, mean_cn, mean_n_bo,
            n_edge_sharing: self.n_edge_sharing, oxy_dist, ligand_dist,
            linkage, n_frames, n_atoms, params,
        }
    }
}

// ─── 测试 ─────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use ferro_core::{Atom, Cell, Frame, Trajectory};
    use nalgebra::{Matrix3, Vector3};
    use std::collections::BTreeMap;

    fn atom(elem: &str, x: f64, y: f64, z: f64) -> Atom {
        Atom { element: elem.to_string(), position: Vector3::new(x, y, z),
               label: None, mass: None, magmom: None, charge: None }
    }

    fn cube(atoms: Vec<Atom>) -> Frame {
        let cell = Cell::from_matrix(Matrix3::from_diagonal(&Vector3::new(20.0, 20.0, 20.0)));
        { let mut f = Frame::with_cell(cell, [true; 3]); f.set_atoms(atoms); f }
    }

    fn traj_of(frames: Vec<Frame>) -> Trajectory {
        Trajectory { frames, metadata: Default::default() }
    }

    fn make_params(p_o: f64) -> TypeParams {
        let mut c = BTreeMap::new();
        c.insert(("P".into(), "O".into()), p_o);
        TypeParams::new(c, BTreeMap::new())
    }

    /// Frames are pushed in frame order, so fraction and sd do not depend on the thread
    /// count; a rayon fold/reduce merged the Welford moments by the schedule (A2-M1).
    #[test]
    fn test_result_is_bit_identical_across_thread_counts() {
        // P on a 3 Å line, an O between each pair, jittered per frame so bonds come and go
        let frames = (0..40u64).map(|k| {
            let mut atoms = Vec::new();
            for i in 0..8 {
                let x = 3.0 * i as f64;
                atoms.push(atom("P", x, 0.0, 0.0));
                let jitter = ((k * 7 + i as u64 * 13) % 11) as f64 * 0.06;
                atoms.push(atom("O", x + 1.5, jitter, 0.0));
            }
            cube(atoms)
        }).collect();
        let traj = traj_of(frames);
        let run = |threads: usize| rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap()
            .install(|| calc_network(&traj, &make_params(1.8)).unwrap());
        let bits = |r: &NetworkResult| -> Vec<u64> {
            let mut v: Vec<u64> = Vec::new();
            for dist in [&r.qn_dist, &r.cn_dist] {
                let mut keys: Vec<&String> = dist.keys().collect();
                keys.sort();
                for k in keys {
                    for (_, b) in &dist[k] { v.extend([b.fraction.to_bits(), b.sd.to_bits()]); }
                }
            }
            v
        };
        let one = bits(&run(1));
        assert!(one.len() > 4, "the fixture must give several bins");
        for _ in 0..5 {
            assert_eq!(bits(&run(8)), one);
        }
        // Pushed in chunks of 3, the frames' order the only one kept (review 2026-12-10 D2 step 2)
        let mut acc = NetworkAccumulator::new(&make_params(1.8)).unwrap();
        let mut order = Vec::new();
        for chunk in traj.frames.chunks(3) {
            acc.push(chunk, |f, _| order.push(f as *const Frame)).unwrap();
        }
        assert_eq!(bits(&acc.finish().unwrap()), one);
        assert_eq!(order, traj.frames.iter().map(|f| f as *const Frame).collect::<Vec<_>>());
    }

    /// Pushed frame by frame, a frame's errors name it by its number in the stream, and a cutoff
    /// past the bound names the tightest frame
    #[test]
    fn stream_errors_name_the_frame_in_the_stream() {
        let a = cube(vec![atom("P", 0.0, 0.0, 0.0), atom("O", 1.6, 0.0, 0.0)]);
        let b = cube(vec![atom("P", 0.0, 0.0, 0.0), atom("Si", 1.6, 0.0, 0.0)]);
        let mut acc = NetworkAccumulator::new(&make_params(2.3)).unwrap();
        acc.push(std::slice::from_ref(&a), |_, _| {}).unwrap();
        let err = acc.push(&[b], |_, _| {}).unwrap_err().to_string();
        assert!(err.contains("frame 1 has another composition"), "{err}");

        let sized = |side: f64| {
            let mut f = a.clone();
            f.cell = Some(Cell::from_matrix(Matrix3::from_diagonal(&Vector3::new(side, side, side))));
            f
        };
        let mut acc = NetworkAccumulator::new(&make_params(2.3)).unwrap();
        let mut handed_on = 0;
        for side in [20.0, 4.4, 4.0, 4.2] {
            acc.push(&[sized(side)], |_, _| handed_on += 1).unwrap();
        }
        assert_eq!(handed_on, 1, "no frame is classified from the first one past the bound on");
        let err = acc.finish().unwrap_err().to_string();
        assert!(err.contains("P-O cutoff 2.300 Å exceeds the minimum-image bound 2.000 Å of the cell (frame 2)"), "{err}");
        let err = NetworkAccumulator::new(&make_params(2.3)).unwrap().finish().unwrap_err().to_string();
        assert!(err.contains("trajectory is empty"), "{err}");
    }

    /// 取配体类型的 label → count 映射
    fn oxy_counts(res: &NetworkResult) -> HashMap<&str, usize> {
        let mut m: HashMap<&str, usize> = HashMap::new();
        for (l, _, b) in &res.oxy_dist { *m.entry(l.as_str()).or_insert(0) += b.count; }
        m
    }

    /// P–O–P 体系：两个 Q1 的 P，一个桥氧
    #[test]
    fn test_q1_system() {
        let frame = cube(vec![
            atom("P",  0.0, 0.0, 0.0),
            atom("O",  1.6, 0.0, 0.0), // 桥氧
            atom("P",  3.2, 0.0, 0.0),
            atom("O", -1.6, 0.0, 0.0), // NBO(P1)
            atom("O",  4.8, 0.0, 0.0), // NBO(P2)
        ]);
        let res = calc_network(&traj_of(vec![frame]), &make_params(2.3)).unwrap();

        let bp = &res.qn_dist["P"];
        assert_eq!(bp.len(), 1);
        assert_eq!(bp[0].0, 1);                       // 桥接数 = 1
        assert_eq!(bp[0].1.count, 2);                 // 两个 P
        // 联合分布另成一表。该桥通向 P，是**同元素**连接，已计入 n；
        // m 只装异核伙伴，故这里为空（P 自己没有 m_P 列）
        let pp = &res.qn_partner_dist["P"];
        assert_eq!(pp[0].0.0, 1);
        assert!(pp[0].0.1.is_empty(), "同元素连接进 n，不再重复成 m_P 列: {:?}", pp[0].0.1);

        let oxy = oxy_counts(&res);
        assert_eq!(oxy["O_b"], 1);
        assert_eq!(oxy["O_n"], 2);
    }

    /// The types `calc_network_typed` hands over are the ones classifying each frame on
    /// its own gives, with that frame, in frame order (review A-6), and the statistics
    /// are unchanged.
    #[test]
    fn typed_returns_each_frames_own_types_in_order() {
        let a = cube(vec![atom("P", 0.0, 0.0, 0.0), atom("O", 1.6, 0.0, 0.0), atom("P", 3.2, 0.0, 0.0)]);
        let b = cube(vec![atom("P", 0.0, 0.0, 0.0), atom("O", 1.6, 0.0, 0.0), atom("P", 9.0, 0.0, 0.0)]);
        let traj = traj_of(vec![a.clone(), b.clone(), a.clone(), b.clone(), a]);
        let p = make_params(2.3);
        let mut types = Vec::new();
        let res = calc_network_typed(&traj, &p, |f, t| types.push((f as *const Frame, t))).unwrap();
        assert_eq!(types.len(), 5);
        for (k, (f, (got_frame, t))) in traj.frames.iter().zip(&types).enumerate() {
            assert!(std::ptr::eq(f, *got_frame), "frame {k} handed over with another frame");
            let own = classify_with_cell(f, &PeriodicCell::of(f).unwrap(), &p).unwrap().types;
            assert_eq!(t, &own, "frame {k}");
        }
        assert_eq!(oxy_counts(&res), oxy_counts(&calc_network(&traj, &p).unwrap()));
    }

    /// A frame without a cell is an error, not silently left out of the statistics.
    #[test]
    fn a_frame_without_a_cell_is_an_error() {
        let a = cube(vec![atom("P", 0.0, 0.0, 0.0), atom("O", 1.6, 0.0, 0.0)]);
        let mut b = a.clone();
        b.cell = None;
        assert!(calc_network(&traj_of(vec![a, b]), &make_params(2.3)).is_err());
    }

    /// Review 2026-12-10 F5-G2: the minimum-image bound (10 Å in the 20 Å box) holds the cutoffs
    /// of the pairs present, not one of an element the input does not have
    #[test]
    fn an_absent_pairs_cutoff_is_not_held_to_the_bound() {
        let frame = cube(vec![atom("P", 0.0, 0.0, 0.0), atom("O", 1.6, 0.0, 0.0)]);
        let mut p = make_params(2.3);
        p.modifier_cutoffs.insert(("Zn".into(), "O".into()), 12.0);
        calc_network(&traj_of(vec![frame.clone()]), &p).unwrap();
        let err = calc_network(&traj_of(vec![frame]), &make_params(12.0)).unwrap_err().to_string();
        assert!(err.contains("P-O cutoff"), "{err}");
    }

    /// A bad cutoff is a validation error at the entry, not a panic inside the parallel loop.
    #[test]
    fn a_negative_cutoff_is_an_error_not_a_panic() {
        let frame = cube(vec![atom("P", 0.0, 0.0, 0.0), atom("O", 1.6, 0.0, 0.0)]);
        let mut p = make_params(2.3);
        p.modifier_cutoffs.insert(("Na".into(), "O".into()), -1.0);
        let err = calc_network(&traj_of(vec![frame]), &p).unwrap_err().to_string();
        assert!(err.contains("Na-O cutoff"), "{err}");
    }

    /// Fractions average over every frame, counting an absent element as 0, so a frame
    /// with another composition would dilute them. It is refused, naming the frame.
    #[test]
    fn a_frame_with_another_composition_is_an_error() {
        let a = cube(vec![atom("P", 0.0, 0.0, 0.0), atom("O", 1.6, 0.0, 0.0)]);
        let b = cube(vec![atom("P", 0.0, 0.0, 0.0), atom("Si", 1.6, 0.0, 0.0)]);
        let err = calc_network(&traj_of(vec![a.clone(), a, b]), &make_params(2.3))
            .unwrap_err().to_string();
        assert!(err.contains("frame 2"), "{err}");
    }

    /// 孤立 PO4（Q0）
    #[test]
    fn test_q0_system() {
        let frame = cube(vec![
            atom("P",  0.0, 0.0, 0.0),
            atom("O",  1.6, 0.0, 0.0),
            atom("O", -1.6, 0.0, 0.0),
            atom("O",  0.0, 1.6, 0.0),
            atom("O",  0.0,-1.6, 0.0),
        ]);
        let res = calc_network(&traj_of(vec![frame]), &make_params(2.3)).unwrap();
        assert_eq!(res.qn_dist["P"][0].0, 0);
        assert!(res.qn_partner_dist["P"][0].0.1.is_empty(), "Q0 没有任何桥");
        assert!(res.oxy_dist.iter().all(|(l, _, _)| l == "O_n"));
    }

    /// 异质桥（P–O–Al）与同质桥（P–O–P）共用标签 `O_b`，但伙伴元素以
    /// **数据列**区分 —— 标签合并，信息不丢。
    #[test]
    fn test_bridge_partners_are_data_not_label() {
        let frame = cube(vec![
            atom("P",  0.0, 0.0, 0.0),
            atom("O",  1.6, 0.0, 0.0), // P–O–Al
            atom("Al", 3.2, 0.0, 0.0),
            atom("P",  0.0, 5.0, 0.0),
            atom("O",  1.6, 5.0, 0.0), // P–O–P
            atom("P",  3.2, 5.0, 0.0),
        ]);
        let mut cutoffs = BTreeMap::new();
        cutoffs.insert(("P".to_string(), "O".to_string()), 2.3);
        cutoffs.insert(("Al".to_string(), "O".to_string()), 2.3);
        let params = TypeParams::new(cutoffs, BTreeMap::new());
        let res = calc_network(&traj_of(vec![frame]), &params).unwrap();

        // 标签都是 O_b
        assert!(res.oxy_dist.iter().all(|(l, _, _)| l == "O_b"));
        // 但按伙伴分成两行
        let mut rows: Vec<(&Vec<String>, usize)> =
            res.oxy_dist.iter().map(|(_, p, b)| (p, b.count)).collect();
        rows.sort();
        assert_eq!(rows.len(), 2, "P-O-Al 与 P-O-P 必须是两行: {rows:?}");
        assert_eq!(rows[0].0, &vec!["Al".to_string(), "P".to_string()]);
        assert_eq!(rows[1].0, &vec!["P".to_string(), "P".to_string()]);
    }

    /// Elements of a pair and the rows of both tables are in Z order, as everywhere in net
    /// (review 2026-11-06 D5). Si (14) before P (15) is the reverse of alphabetical, which is
    /// what the bridge partners and the linkage ends used to follow (review 2026-11-10 B5-7)
    #[test]
    fn bridge_partners_and_linkage_ends_are_in_z_order() {
        let frame = cube(vec![
            atom("P",  0.0, 0.0, 0.0),
            atom("O",  1.6, 0.0, 0.0), // P-O-Si
            atom("Si", 3.2, 0.0, 0.0),
            atom("O",  4.8, 0.0, 0.0), // Si-O-Si
            atom("Si", 6.4, 0.0, 0.0),
            atom("P",  0.0, 5.0, 0.0),
            atom("O",  1.6, 5.0, 0.0), // P-O-P
            atom("P",  3.2, 5.0, 0.0),
        ]);
        let mut cutoffs = BTreeMap::new();
        cutoffs.insert(("P".to_string(), "O".to_string()), 2.3);
        cutoffs.insert(("Si".to_string(), "O".to_string()), 2.3);
        let res = calc_network(&traj_of(vec![frame]), &TypeParams::new(cutoffs, BTreeMap::new())).unwrap();
        let s = |v: &[&str]| v.iter().map(|e| e.to_string()).collect::<Vec<_>>();
        let partners: Vec<&Vec<String>> = res.oxy_dist.iter().filter(|(l, _, _)| l == "O_b").map(|(_, p, _)| p).collect();
        assert_eq!(partners, [&s(&["Si", "Si"]), &s(&["Si", "P"]), &s(&["P", "P"])]);
        let ends: Vec<(&str, &str)> = res.linkage.iter().map(|((a, b, _, _), _)| (a.0.as_str(), b.0.as_str())).collect();
        assert_eq!(ends.first(), Some(&("Si", "Si")), "{ends:?}");
        assert!(ends.contains(&("Si", "P")) && !ends.contains(&("P", "Si")), "{ends:?}");
        assert_eq!(ends.last(), Some(&("P", "P")), "{ends:?}");
    }

    /// 修饰子只进 CN 表，且**不影响配体分类** —— 挨着修饰子的非桥氧仍是 `O_n`。
    /// 这正是 `--modifier` 存在的理由。
    #[test]
    fn test_modifier_counts_cn_only() {
        let frame = cube(vec![
            atom("P",   0.0, 0.0, 0.0),
            atom("O",   1.6, 0.0, 0.0),
            atom("O",  -1.6, 0.0, 0.0),
            atom("Zn",  1.6, 2.0, 0.0), // 距一个 O 2.0 Å，距另一个 3.8 Å
        ]);
        let mut cutoffs = BTreeMap::new();
        cutoffs.insert(("P".to_string(), "O".to_string()), 2.3);
        let mut modifier_cutoffs = BTreeMap::new();
        modifier_cutoffs.insert(("Zn".to_string(), "O".to_string()), 2.6);
        let params = TypeParams::new(cutoffs, modifier_cutoffs);
        let res = calc_network(&traj_of(vec![frame]), &params).unwrap();

        assert_eq!(res.cn_dist["Zn"][0].0, 1, "Zn 配位数 1");
        assert_eq!(res.cn_dist["Zn"][0].1.count, 1);
        assert!(!res.qn_dist.contains_key("Zn"), "修饰子没有桥接数");
        assert!(res.oxy_dist.iter().all(|(l, _, _)| l == "O_n"),
                "Zn 不能把非桥氧变成桥氧");
    }

    /// 参数里点名但轨迹里没有的元素不能出现在结果里 —— 否则均值会算成 0.0，
    /// 把「这个体系没有 Al」写成「Al 的平均配位数是 0」。
    #[test]
    fn test_absent_element_produces_no_rows() {
        let frame = cube(vec![
            atom("P",  0.0, 0.0, 0.0),
            atom("O",  1.6, 0.0, 0.0),
            atom("O", -1.6, 0.0, 0.0),
        ]);
        let mut cutoffs = BTreeMap::new();
        cutoffs.insert(("P".to_string(), "O".to_string()), 2.3);
        cutoffs.insert(("Al".to_string(), "O".to_string()), 2.3);
        let mut modifier_cutoffs = BTreeMap::new();
        modifier_cutoffs.insert(("Zn".to_string(), "O".to_string()), 2.6);
        let params = TypeParams::new(cutoffs, modifier_cutoffs);
        let res = calc_network(&traj_of(vec![frame]), &params).unwrap();

        for absent in ["Al", "Zn"] {
            assert!(!res.qn_dist.contains_key(absent));
            assert!(!res.cn_dist.contains_key(absent));
            assert!(!res.mean_qn.contains_key(absent));
            assert!(!res.mean_cn.contains_key(absent));
        }
        let tables = res.to_tables();
        let comp = &tables.iter().find(|(n, _)| n == "composition").unwrap().1;
        let c = comp.column("element").unwrap();
        let elems: Vec<String> = (0..c.len()).map(|i| c.cell(i)).collect();
        assert!(!elems.contains(&"Al".to_string()) && !elems.contains(&"Zn".to_string()),
                "参数里点名但轨迹里没有的元素不该出行: {elems:?}");
    }

    /// 恒定体系的 sd 必须恰好为 0，单帧必须是 NaN。
    #[test]
    fn test_sd_is_zero_for_a_constant_system() {
        let make = || cube(vec![
            atom("P",  0.0, 0.0, 0.0),
            atom("O",  1.6, 0.0, 0.0),
            atom("O", -1.6, 0.0, 0.0),
        ]);
        let params = make_params(2.3);

        let one = calc_network(&traj_of(vec![make()]), &params).unwrap();
        assert!(one.oxy_dist[0].2.sd.is_nan(), "单帧无法给出样本标准差");

        let three = calc_network(&traj_of(vec![make(), make(), make()]), &params).unwrap();
        let bin = three.oxy_dist[0].2;
        assert_eq!(bin.count, 6, "3 帧 × 2 个 O");
        assert!((bin.fraction - 1.0).abs() < 1e-12);
        assert!(bin.sd < 1e-12, "三帧完全相同,sd 必须为 0,实得 {}", bin.sd);
    }

    /// 逐帧比例在变时，fraction 是逐帧比例的平均，sd 是它们的样本标准差。
    /// 手算对照：两帧的 O_b 比例分别是 1/3 与 0 → mean 1/6，sd = 1/(3√2)。
    #[test]
    fn test_fraction_and_sd_are_per_frame_statistics() {
        // 帧 1：P–O–P 桥 + 两个 NBO  → 3 个 O，其中 1 个桥氧
        let f1 = cube(vec![
            atom("P",  0.0, 0.0, 0.0),
            atom("O",  1.6, 0.0, 0.0),
            atom("P",  3.2, 0.0, 0.0),
            atom("O", -1.6, 0.0, 0.0),
            atom("O",  4.8, 0.0, 0.0),
        ]);
        // 帧 2：桥氧被拉开 → 3 个 O 全是 NBO
        let f2 = cube(vec![
            atom("P",  0.0, 0.0, 0.0),
            atom("O",  1.6, 0.0, 0.0),
            atom("P",  6.0, 0.0, 0.0),
            atom("O", -1.6, 0.0, 0.0),
            atom("O",  7.6, 0.0, 0.0),
        ]);
        let res = calc_network(&traj_of(vec![f1, f2]), &make_params(2.3)).unwrap();

        let ob = res.oxy_dist.iter().find(|(l, _, _)| l == "O_b").unwrap().2;
        assert_eq!(ob.count, 1, "只有帧 1 有一个桥氧");
        assert!((ob.fraction - 1.0 / 6.0).abs() < 1e-12,
                "(1/3 + 0)/2 = 1/6，实得 {}", ob.fraction);
        let expect_sd = (1.0 / 3.0f64) / 2.0f64.sqrt();
        assert!((ob.sd - expect_sd).abs() < 1e-12,
                "ddof=1 的样本标准差应为 1/(3√2)={expect_sd}，实得 {}", ob.sd);
    }

    /// Welford 对恒定序列必须给出**精确** 0。两遍求和的 `Σf² − N·mean²`
    /// 在这里会返回 ~2e-10 的抵消噪声，而 sd 列里的假抖动会被当成物理。
    #[test]
    fn test_sd_of_a_constant_bin_is_exactly_zero() {
        let mut m = Moments::default();
        // 比例恒为 25/1860 —— 取自参考轨迹里 P 的 Q0 档
        let frac = 25.0 / 1860.0;
        for _ in 0..5 { m.push(25, frac); }
        let bin = m.finish(5);
        assert_eq!(bin.sd, 0.0, "恒定序列的样本标准差必须精确为 0,实得 {}", bin.sd);
        assert_eq!(bin.count, 125);
    }

    /// 桥联表：两端各带元素 / 桥接数 / 配位数，且只存规范半边。
    #[test]
    fn test_linkage_records_both_ends_once() {
        // Al–O–P 一座桥，两端各带一个非桥氧
        let frame = cube(vec![
            atom("Al", 0.0, 0.0, 0.0),
            atom("O",  1.6, 0.0, 0.0), // 桥
            atom("P",  3.2, 0.0, 0.0),
            atom("O",  0.0, 1.6, 0.0), // Al 的非桥氧
            atom("O",  3.2, 1.6, 0.0), // P 的非桥氧
        ]);
        let mut cutoffs = BTreeMap::new();
        cutoffs.insert(("P".to_string(), "O".to_string()), 2.3);
        cutoffs.insert(("Al".to_string(), "O".to_string()), 2.3);
        let params = TypeParams::new(cutoffs, BTreeMap::new());
        let res = calc_network(&traj_of(vec![frame]), &params).unwrap();

        assert_eq!(res.linkage.len(), 1, "一座桥只存一行: {:?}", res.linkage);
        let ((a, b, ligand, n_formers), bin) = &res.linkage[0];
        assert_eq!(*n_formers, 2, "普通桥氧连两个形成子");
        assert_eq!(ligand, "O", "桥中间那个原子的元素进键");
        assert_eq!(bin.count, 1);
        // 规范半边：Al < P，故 Al 在前。两端都带 (元素, 同元素连接数, 配位数)。
        // 这座桥是 Al-O-P：两端各自的同元素连接数都是 0（没有 Al-O-Al，
        // 也没有 P-O-P），配位数都是 2
        assert_eq!(*a, ("Al".to_string(), 0, 2));
        assert_eq!(*b, ("P".to_string(), 0, 2));
    }

    /// 三配位氧不是一对，展开成 C(3,2)=3 条记录，靠 `n_formers` 列区分。
    /// 参考 Python 把它们整体丢进一个计数器，Al 连的是谁就此丢失。
    #[test]
    fn test_tricluster_expands_into_three_pairs() {
        // 一个 O 同时被 3 个 P 包围（正三角形中心）
        let r = 1.8;
        let frame = cube(vec![
            atom("O", 0.0, 0.0, 0.0),
            atom("P", r, 0.0, 0.0),
            atom("P", -r / 2.0,  r * 0.8660254, 0.0),
            atom("P", -r / 2.0, -r * 0.8660254, 0.0),
        ]);
        let mut cutoffs = BTreeMap::new();
        cutoffs.insert(("P".to_string(), "O".to_string()), 2.3);
        let params = TypeParams::new(cutoffs, BTreeMap::new());
        let res = calc_network(&traj_of(vec![frame]), &params).unwrap();

        assert_eq!(res.oxy_dist.len(), 1);
        assert_eq!(res.oxy_dist[0].0, "O_t");
        // 三个 Al 位点状态完全相同 → 三条记录合成一行,计数 3
        let total: usize = res.linkage.iter().map(|(_, b)| b.count).sum();
        assert_eq!(total, 3, "C(3,2) = 3 对: {:?}", res.linkage);
        assert!(res.linkage.iter().all(|((_, _, _, n), _)| *n == 3),
                "n_formers 必须标出这是三配位配体");

        // 三簇配体贡献的是**连接**：该 P 通过这一个氧连上了 2 个 P，故 n = 2,
        // 而桥氧只有 1 个。这正是 n 与 n_bo 分叉的地方 —— 传统 Qn 分析假设
        // 「无三键氧」,分叉一出现该假设就不成立了
        let bp = &res.qn_dist["P"];
        assert_eq!(bp.len(), 1);
        assert_eq!(bp[0].0, 2, "三簇氧把该 P 连上了 2 个 P，n = 2");
        assert_eq!(res.mean_n_bo["P"], 1.0, "但桥氧只有 1 个：一个氧、两个连接");
        let (key, _) = &res.qn_partner_dist["P"][0];
        assert!(key.1.is_empty(), "全是同元素连接，无异核伙伴: {key:?}");
    }

    /// 简单 Qn 分布必须**直接可读**，而不是要靠 groupby 从伙伴分解里聚出来。
    /// 0.2.1 曾把两者合成一张表（理由是「groupby 能退回去」），结果是打开
    /// 文件根本看不到 P 的 Qn 占比 —— 它散在 14 行里。
    #[test]
    fn test_qn_table_is_the_plain_distribution() {
        // 两个 P 各连 1 个桥氧，一个通向 P、一个通向 Al
        let frame = cube(vec![
            atom("P",  0.0, 0.0, 0.0),
            atom("O",  1.6, 0.0, 0.0),
            atom("Al", 3.2, 0.0, 0.0),
            atom("P",  0.0, 5.0, 0.0),
            atom("O",  1.6, 5.0, 0.0),
            atom("P",  3.2, 5.0, 0.0),
        ]);
        let mut cutoffs = BTreeMap::new();
        cutoffs.insert(("P".to_string(), "O".to_string()), 2.3);
        cutoffs.insert(("Al".to_string(), "O".to_string()), 2.3);
        let params = TypeParams::new(cutoffs, BTreeMap::new());
        let res = calc_network(&traj_of(vec![frame]), &params).unwrap();

        // 边际：三个 P 各有 1 个桥氧，但 n 只数同元素连接 —— 连向 Al 的那个
        // P 是 Q0，互相连的两个 P 是 Q1。这正是新旧口径的分界：旧口径三个
        // 都是「1 个桥」合成一行，文献口径分成两行
        let bp = &res.qn_dist["P"];
        assert_eq!(bp.len(), 2, "n=0 与 n=1 各一行: {bp:?}");
        assert_eq!((bp[0].0, bp[0].1.count), (0, 1), "连向 Al 的那个 P 是 Q0");
        assert_eq!((bp[1].0, bp[1].1.count), (1, 2), "互连的两个 P 是 Q1");

        // 联合：Q0 那个带 m_Al=1，两个 Q1 无异核伙伴
        let pp = &res.qn_partner_dist["P"];
        assert_eq!(pp.len(), 2, "联合分布按伙伴拆开: {pp:?}");
        assert_eq!(pp.iter().map(|(_, b)| b.count).sum::<usize>(), 3);
        assert_eq!(pp[0].0.1.get("Al"), Some(&1), "Q0 的那个 P 连着一个 Al: {pp:?}");

        // 两张表在 count 上必须闭合
        let tables = res.to_tables();
        let names: Vec<&str> = tables.iter().map(|(n, _)| n.as_str()).collect();
        assert!(names.contains(&"qn") && names.contains(&"qn_partner"),
                "两张表都要出: {names:?}");
    }

    /// With two Qn formers (`--qn P,Al`) each former's own `m_` column exists for the other's
    /// rows and is 0 on its own: a count, so `qn + Sum(m_)` holds on every row (review 2026-11-22 D5-3)
    #[test]
    fn test_own_element_partner_column_is_zero_on_own_rows() {
        let frame = cube(vec![
            atom("P",  0.0, 0.0, 0.0),
            atom("O",  1.6, 0.0, 0.0),
            atom("Al", 3.2, 0.0, 0.0),
        ]);
        let mut cutoffs = BTreeMap::new();
        cutoffs.insert(("P".to_string(), "O".to_string()), 2.3);
        cutoffs.insert(("Al".to_string(), "O".to_string()), 2.3);
        let params = TypeParams::new(cutoffs, BTreeMap::new())
            .with_qn_elements(["P".to_string(), "Al".to_string()]);
        let res = calc_network(&traj_of(vec![frame]), &params).unwrap();
        let tables = res.to_tables();
        let t = &tables.iter().find(|(n, _)| n == "qn_partner").unwrap().1;
        let (former, m_al, m_p) = (t.column("former").unwrap(), t.column("m_Al").unwrap(), t.column("m_P").unwrap());
        let rows: Vec<(String, String, String)> = (0..former.len())
            .map(|i| (former.cell(i), m_al.cell(i), m_p.cell(i))).collect();
        // Both formers present (a missing row would fail here), each bridging to the other once
        assert_eq!(rows, vec![
            ("Al".to_string(), "0".to_string(), "1".to_string()),
            ("P".to_string(), "1".to_string(), "0".to_string()),
        ]);
    }

    // ─── Qn 元素的收窄 ────────────────────────────────────────────────────────

    /// Al 由配位数刻画，不由 Qn。它必须从 qn / qn_partner 两张表里**整体消失**，
    /// 同时保留在 coordination / ligand_type / linkage —— 否则 Al-O-Al 无从统计。
    /// Elements run in (Z, symbol) order, as in md and the writers (review 2026-11-06 D5):
    /// Mg (Z 12) before Al (Z 13), where the alphabet put Al first
    #[test]
    fn test_tables_list_elements_by_atomic_number() {
        let frame = cube(vec![
            atom("Al", 0.0, 0.0, 0.0),
            atom("O",  1.8, 0.0, 0.0),
            atom("Mg", 3.6, 0.0, 0.0),
        ]);
        let mut cutoffs = BTreeMap::new();
        cutoffs.insert(("Al".to_string(), "O".to_string()), 2.3);
        cutoffs.insert(("Mg".to_string(), "O".to_string()), 2.3);
        let res = calc_network(&traj_of(vec![frame]), &TypeParams::new(cutoffs, BTreeMap::new())).unwrap();
        let tables = res.to_tables();
        let t = &tables.iter().find(|(n, _)| n == "coordination").unwrap().1;
        let c = t.column("element").unwrap();
        let mut elems: Vec<String> = (0..c.len()).map(|i| c.cell(i)).collect();
        elems.dedup();
        assert_eq!(elems, ["Mg", "Al"], "{elems:?}");
    }

    #[test]
    fn test_non_qn_former_leaves_the_qn_tables_but_stays_elsewhere() {
        let frame = cube(vec![
            atom("P",  0.0, 0.0, 0.0),
            atom("O",  1.6, 0.0, 0.0),
            atom("Al", 3.2, 0.0, 0.0),
        ]);
        let mut cutoffs = BTreeMap::new();
        cutoffs.insert(("P".to_string(), "O".to_string()), 2.3);
        cutoffs.insert(("Al".to_string(), "O".to_string()), 2.3);
        let params = TypeParams::new(cutoffs, BTreeMap::new());
        let res = calc_network(&traj_of(vec![frame]), &params).unwrap();

        assert!(!res.qn_dist.contains_key("Al"), "Al 不该有 Qn 分布");
        assert!(!res.qn_partner_dist.contains_key("Al"));
        assert!(!res.mean_qn.contains_key("Al"));
        assert!(res.qn_dist.contains_key("P"));
        // 但配位数、桥联、氧分类照旧含 Al
        assert!(res.cn_dist.contains_key("Al"));
        assert!(res.mean_cn.contains_key("Al"));
        assert_eq!(res.linkage.len(), 1, "P-O-Al 这座桥必须还在");
        assert_eq!(res.oxy_dist[0].1, vec!["Al".to_string(), "P".to_string()]);

        let tables = res.to_tables();
        let col = |name: &str, c: &str| -> Vec<String> {
            let t = &tables.iter().find(|(n, _)| n == name).unwrap().1;
            let c = t.column(c).unwrap();
            (0..c.len()).map(|i| c.cell(i)).collect()
        };
        assert!(!col("qn", "former").contains(&"Al".to_string()));
        assert!(col("coordination", "element").contains(&"Al".to_string()));

        // composition:P 走单元词汇,Al 走原子词汇 Al_1,两者并存一表。
        // 这个 P 的唯一桥氧通向 Al,是异核连接,故 n=0 → P-Q0
        let labels = col("composition", "label");
        assert!(labels.contains(&"P-Q0".to_string()), "{labels:?}");
        assert!(labels.contains(&"Al_1".to_string()), "{labels:?}");
        // 每个元素只出现一种刻画:P 不该再有配位数行
        assert_eq!(labels.iter().filter(|l| l.starts_with("P")).count(), 1,
                   "P 只应有 Qn 行,不该按配位数再来一遍: {labels:?}");

        // ligand_type 的 label 合并成一行可读的连接式
        assert_eq!(col("ligand_type", "label"), vec!["Al-O_b-P".to_string()]);
        assert_eq!(col("ligand_type", "type"), vec!["O_b".to_string()]);
    }

    /// Counts and site numbers are integers and read as such (`465`, not `4.650000e2`),
    /// as the dataset tables already write them (dev/issues.md; review 2026-11-10 M6)
    #[test]
    fn integer_columns_render_as_integers() {
        let frame = cube(vec![
            atom("P",  0.0, 0.0, 0.0),
            atom("O",  1.6, 0.0, 0.0),
            atom("Al", 3.2, 0.0, 0.0),
        ]);
        let mut cutoffs = BTreeMap::new();
        cutoffs.insert(("P".to_string(), "O".to_string()), 2.3);
        cutoffs.insert(("Al".to_string(), "O".to_string()), 2.3);
        let res = calc_network(&traj_of(vec![frame]), &TypeParams::new(cutoffs, BTreeMap::new())).unwrap();
        let tables = res.to_tables();
        let cell = |name: &str, c: &str| {
            let t = &tables.iter().find(|(n, _)| n == name).unwrap().1;
            t.column(c).unwrap_or_else(|| panic!("{name}.{c}")).cell(0)
        };
        for (table, cols) in [
            ("qn", &["qn", "count"][..]),
            ("qn_partner", &["qn", "m_Al", "count"]),
            ("coordination", &["cn", "count"]),
            ("composition", &["count"]),
            ("ligand_type", &["count"]),
            ("linkage", &["qn_a", "cn_a", "qn_b", "cn_b", "n_formers", "count"]),
        ] {
            for c in cols {
                let v = cell(table, c);
                assert!(v.parse::<u64>().is_ok(), "{table}.{c} = {v:?}");
            }
        }
    }

    /// 没有任何 Qn 形成子时，两张 Qn 表**整个不出**。只有表头的文件读起来
    /// 像「测了，Qn 是零」，而实情是压根没测。
    #[test]
    fn test_qn_tables_are_omitted_when_no_former_has_a_qn() {
        let frame = cube(vec![
            atom("Al", 0.0, 0.0, 0.0),
            atom("O",  1.6, 0.0, 0.0),
            atom("Al", 3.2, 0.0, 0.0),
        ]);
        let mut cutoffs = BTreeMap::new();
        cutoffs.insert(("Al".to_string(), "O".to_string()), 2.3);
        let res = calc_network(&traj_of(vec![frame]),
                               &TypeParams::new(cutoffs, BTreeMap::new())).unwrap();

        let tables = res.to_tables();
        let names: Vec<&str> = tables.iter().map(|(n, _)| n.as_str()).collect();
        assert!(!names.contains(&"qn"), "不该出空的 qn 表: {names:?}");
        assert!(!names.contains(&"qn_partner"));
        assert!(names.contains(&"coordination") && names.contains(&"linkage"));
    }

    /// `--qn` 覆盖默认列表：同一构型,Al 进 Qn 表而 P 退出。
    #[test]
    fn test_qn_override_moves_which_element_gets_a_qn_table() {
        let frame = cube(vec![
            atom("P",  0.0, 0.0, 0.0),
            atom("O",  1.6, 0.0, 0.0),
            atom("Al", 3.2, 0.0, 0.0),
        ]);
        let mut cutoffs = BTreeMap::new();
        cutoffs.insert(("P".to_string(), "O".to_string()), 2.3);
        cutoffs.insert(("Al".to_string(), "O".to_string()), 2.3);
        let params = TypeParams::new(cutoffs, BTreeMap::new())
            .with_qn_elements(["Al".to_string()]);
        let res = calc_network(&traj_of(vec![frame]), &params).unwrap();

        assert!(res.qn_dist.contains_key("Al"));
        assert!(!res.qn_dist.contains_key("P"));
    }

    /// 配体元素进 linkage 的键：Al-O-P 与 Al-F-P 是两种桥，合并会报出一个
    /// 实验无法复现的数。这份体系只有 O，所以这条只能靠构造双配体来验。
    #[test]
    fn test_two_ligand_species_do_not_share_a_linkage_row() {
        let frame = cube(vec![
            atom("P",  0.0, 0.0, 0.0),
            atom("O",  1.6, 0.0, 0.0),
            atom("Al", 3.2, 0.0, 0.0),
            atom("P",  0.0, 6.0, 0.0),
            atom("F",  1.6, 6.0, 0.0),
            atom("Al", 3.2, 6.0, 0.0),
        ]);
        let mut cutoffs = BTreeMap::new();
        for (f, l) in [("P", "O"), ("Al", "O"), ("P", "F"), ("Al", "F")] {
            cutoffs.insert((f.to_string(), l.to_string()), 2.3);
        }
        let res = calc_network(&traj_of(vec![frame]),
                               &TypeParams::new(cutoffs, BTreeMap::new())).unwrap();

        assert_eq!(res.linkage.len(), 2, "两种配体两行: {:?}", res.linkage);
        let mut ligands: Vec<&str> = res.linkage.iter()
            .map(|((_, _, l, _), _)| l.as_str()).collect();
        ligands.sort_unstable();
        assert_eq!(ligands, vec!["F", "O"]);

        // 展示列把配体摆在中间,且两端数字按各自约定:P 报 Qn,Al 报配位数
        let tables = res.to_tables();
        let t = &tables.iter().find(|(n, _)| n == "linkage").unwrap().1;
        let c = t.column("linkage").unwrap();
        let mut rows: Vec<String> = (0..c.len()).map(|i| c.cell(i)).collect();
        rows.sort();
        // P 的数字是同元素连接数：这两座桥都通向 Al，故 P 是 Q0
        assert_eq!(rows, vec!["Al_1-F-P_0".to_string(), "Al_1-O-P_0".to_string()]);
    }

    // ─── composition 表与配体分母 ──────────────────────────────────────────────

    /// composition 表的核心恒等式：**每个元素的 fraction 求和为 1**。
    /// 分母恒为该元素的原子数——Q2 占全部 P，Al_4 占全部 Al，O_b 占全部 O。
    #[test]
    fn test_composition_fractions_sum_to_one_within_each_element() {
        let frame = cube(vec![
            atom("P",  0.0, 0.0, 0.0),
            atom("O",  1.6, 0.0, 0.0),
            atom("Al", 3.2, 0.0, 0.0),
            atom("O",  0.0, 1.6, 0.0),   // 只连 P 的非桥氧
            atom("O",  6.0, 6.0, 6.0),   // 游离氧
            atom("Zn", 9.0, 9.0, 9.0),
        ]);
        let mut cutoffs = BTreeMap::new();
        cutoffs.insert(("P".to_string(), "O".to_string()), 2.3);
        cutoffs.insert(("Al".to_string(), "O".to_string()), 2.3);
        let mut modifier_cutoffs = BTreeMap::new();
        modifier_cutoffs.insert(("Zn".to_string(), "O".to_string()), 2.6);
        let res = calc_network(&traj_of(vec![frame]),
                               &TypeParams::new(cutoffs, modifier_cutoffs)).unwrap();

        let tables = res.to_tables();
        let t = &tables.iter().find(|(n, _)| n == "composition").unwrap().1;
        let (e, f) = (t.column("element").unwrap(), t.column("fraction").unwrap());
        let mut sums: std::collections::HashMap<String, f64> = HashMap::new();
        for i in 0..e.len() {
            *sums.entry(e.cell(i)).or_insert(0.0) += f.cell(i).parse::<f64>().unwrap();
        }
        assert!(sums.contains_key("P") && sums.contains_key("Al")
                    && sums.contains_key("O") && sums.contains_key("Zn"),
                "formers, ligands and modifiers must all be in the table: {sums:?}");
        // The tolerance is the CSV's own precision: `Column::cell` renders {:.10e}, so 1/3
        // is 3.3333333333e-1 and three of them add to 0.9999999999. The identity is exact
        // in f64, checked right below
        for (elem, sum) in &sums {
            assert!((sum - 1.0).abs() < 1e-9, "{elem} fractions sum to {sum}, expected 1");
        }
        for (elem, rows) in &res.ligand_dist {
            let s: f64 = rows.iter().map(|(_, b)| b.fraction).sum();
            assert!((s - 1.0).abs() < 1e-12, "{elem} must sum to exactly 1 in f64, got {s}");
        }
    }

    /// 配体 `fraction` 的分母是**该配体元素**的原子数，不是全体配体原子。
    /// 「桥氧占全部氧的比例」是文献的 BO fraction；「占 O+F 的比例」不对应任何常用量。
    #[test]
    fn test_ligand_fraction_denominator_is_per_element() {
        // 2 个 O（1 桥 1 非桥）+ 2 个 F（都非桥）。若分母取全体配体，
        // O_b 会是 1/4 = 0.25；正确答案是 1/2 = 0.5
        let frame = cube(vec![
            atom("P",  0.0, 0.0, 0.0),
            atom("O",  1.6, 0.0, 0.0),
            atom("Al", 3.2, 0.0, 0.0),
            atom("O",  0.0, 1.6, 0.0),
            atom("F", -1.6, 0.0, 0.0),
            atom("F",  0.0, -1.6, 0.0),
        ]);
        let mut cutoffs = BTreeMap::new();
        for (fm, l) in [("P", "O"), ("Al", "O"), ("P", "F"), ("Al", "F")] {
            cutoffs.insert((fm.to_string(), l.to_string()), 2.3);
        }
        let res = calc_network(&traj_of(vec![frame]),
                               &TypeParams::new(cutoffs, BTreeMap::new())).unwrap();

        let ob = res.oxy_dist.iter().find(|(l, _, _)| l == "O_b").unwrap();
        assert!((ob.2.fraction - 0.5).abs() < 1e-12,
                "O_b 应占全部 O 的 1/2, 实得 {} (取全体配体分母会给 0.25)", ob.2.fraction);
        let fn_ = res.oxy_dist.iter().find(|(l, _, _)| l == "F_n").unwrap();
        assert!((fn_.2.fraction - 1.0).abs() < 1e-12,
                "两个 F 都是非桥, 应为 1.0, 实得 {}", fn_.2.fraction);
    }

    /// 缺席帧按 f = 0 计入，而不是被当作缺失值跳过。
    #[test]
    fn test_absent_frames_count_as_zero() {
        let mut m = Moments::default();
        m.push(1, 1.0);           // 4 帧里只有 1 帧出现,比例 1.0
        let bin = m.finish(4);
        assert!((bin.fraction - 0.25).abs() < 1e-15, "(1+0+0+0)/4 = 0.25");
        // 样本标准差: 值为 [1,0,0,0], mean=0.25, Σ(x-μ)²=0.75, /3 → 0.25 → sd=0.5
        assert!((bin.sd - 0.5).abs() < 1e-15, "实得 {}", bin.sd);
    }

    // ─── 共边检测 ─────────────────────────────────────────────────────────────

    /// 两个形成子共享**两个**配体 = 共边多面体。传统 Qn 分析假设全部共角，
    /// 共边一出现，一个邻居就贡献两个桥氧，Qn 与「连了几个邻居」分道扬镳。
    #[test]
    fn test_edge_sharing_is_detected() {
        // P1、P2 共享 O1 与 O2：P-O = sqrt(1.3^2+1^2) = 1.64 < 2.3
        let frame = cube(vec![
            atom("P", 0.0, 0.0, 0.0),
            atom("P", 2.6, 0.0, 0.0),
            atom("O", 1.3, 1.0, 0.0),
            atom("O", 1.3, -1.0, 0.0),
        ]);
        let res = calc_network(&traj_of(vec![frame]), &make_params(2.3)).unwrap();
        assert_eq!(res.n_edge_sharing, 1, "一对 P 共享两个氧,应报 1 对共边");
        // 该 P 的 n = 2（两个桥氧各连向对方），但邻居只有一个
        assert_eq!(res.qn_dist["P"][0].0, 2, "共边下 n 数的是桥氧,不是邻居数");
    }

    /// 共角是常态,不能误报。
    #[test]
    fn test_corner_sharing_reports_no_edge_sharing() {
        let frame = cube(vec![
            atom("P", 0.0, 0.0, 0.0),
            atom("O", 1.6, 0.0, 0.0),
            atom("P", 3.2, 0.0, 0.0),
        ]);
        let res = calc_network(&traj_of(vec![frame]), &make_params(2.3)).unwrap();
        assert_eq!(res.n_edge_sharing, 0);
    }

    /// 三簇氧不是共边:三个形成子共享**一个**配体,每对只共享它一个。
    #[test]
    fn test_tricluster_is_not_edge_sharing() {
        let r = 1.8;
        let frame = cube(vec![
            atom("O", 0.0, 0.0, 0.0),
            atom("P", r, 0.0, 0.0),
            atom("P", -r / 2.0,  r * 0.8660254, 0.0),
            atom("P", -r / 2.0, -r * 0.8660254, 0.0),
        ]);
        let res = calc_network(&traj_of(vec![frame]), &make_params(2.3)).unwrap();
        assert_eq!(res.n_edge_sharing, 0, "三簇氧是一个配体连三个形成子,不是共边");
    }
}
