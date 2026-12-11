//! Mixed-compound box construction: estimate size, random placement, soft-core relaxation.

use std::collections::BTreeMap;

use nalgebra::Vector3;
use rand::{RngExt, SeedableRng};

use ferro_core::Atom;
use ferro_core::Cell;
use crate::compounds;
use ferro_core::data::elements;
use ferro_core::{ChemError, Result};
use ferro_core::Frame;
use ferro_core::units::AMU_ANG3_TO_G_CM3;

/// A component in a mixed-compound system.
#[derive(Clone, Debug)]
pub struct Component {
    /// Compound name or formula, looked up in the COMPOUNDS database first; anything
    /// not there is parsed as a chemical formula (`Ca3(PO4)2`) and its molar mass summed
    /// from atomic weights (see `resolve_component`).
    pub compound: String,
    /// Number of molecules of this compound.
    pub n_molecules: usize,
}

/// Read an optional multiplicity at `*i`, advancing past it. Absent digits mean 1.
///
/// Rejects an explicit zero: `Ca0` and `(PO4)0` are almost certainly typos, and silently
/// dropping the group would leave the caller with a box missing a whole component.
fn read_count(bytes: &[u8], i: &mut usize, formula: &str) -> Result<usize> {
    let start = *i;
    while *i < bytes.len() && bytes[*i].is_ascii_digit() {
        *i += 1;
    }
    if start == *i {
        return Ok(1);
    }
    let text = &formula[start..*i];
    let count: usize = text.parse().map_err(|_| {
        ChemError(format!("invalid count '{}' in '{}'", text, formula))
    })?;
    if count == 0 {
        return Err(ChemError(format!(
            "zero multiplicity at position {} in '{}'",
            start, formula
        )));
    }
    Ok(count)
}

/// An atom count past `usize`: in a release build the product used to wrap silently into a
/// wrong, small count (review 2026-11-10 B1-5).
fn overflow(what: &str) -> ChemError {
    ChemError(format!("the atom count of '{what}' overflows"))
}

/// Parse a chemical formula into element counts.
///
/// Supports nested groups in round or square brackets, which must be balanced and
/// correctly paired: `Ca3(PO4)2`, `(NH4)2SO4`, `K4[Fe(CN)6]`, `Mg[Al(OH)4]2`.
/// Elements are one uppercase letter optionally followed by lowercase letters; a count
/// following an element or a closing bracket defaults to 1 when omitted.
///
/// Hydrate dot notation (`CuSO4·5H2O`) is *not* accepted — write it out as `CuSO9H10`
/// only if that is genuinely what you mean, or list the water as a separate component,
/// which is what the box builder wants anyway.
pub(crate) fn parse_formula(formula: &str) -> Result<BTreeMap<String, usize>> {
    if formula.is_empty() {
        return Err(ChemError("empty formula".into()));
    }
    let bytes = formula.as_bytes();
    let n = bytes.len();
    let mut i = 0;

    // 每层一个计数表；栈底是整个式子，每遇到左括号压入一层
    let mut stack: Vec<BTreeMap<String, usize>> = vec![BTreeMap::new()];
    // 与 stack 平行，记录每层是被哪个字符打开的，用来拒绝 `[..)` 这类错配
    let mut open: Vec<(u8, usize)> = Vec::new();

    while i < n {
        let b = bytes[i];
        if b == b'(' || b == b'[' {
            open.push((b, i));
            stack.push(BTreeMap::new());
            i += 1;
        } else if b == b')' || b == b']' {
            let Some((opener, open_pos)) = open.pop() else {
                return Err(ChemError(format!(
                    "unmatched '{}' at position {} in '{}'",
                    b as char, i, formula
                )));
            };
            let expected = if opener == b'(' { b')' } else { b']' };
            if b != expected {
                return Err(ChemError(format!(
                    "'{}' at position {} closed by '{}' at position {} in '{}'",
                    opener as char, open_pos, b as char, i, formula
                )));
            }
            let group = stack.pop().expect("stack depth tracks open brackets");
            if group.is_empty() {
                return Err(ChemError(format!(
                    "empty group at position {} in '{}'",
                    open_pos, formula
                )));
            }
            i += 1;
            let mult = read_count(bytes, &mut i, formula)?;
            let outer = stack.last_mut().expect("bottom frame is never popped");
            for (elem, c) in group {
                let e = outer.entry(elem).or_insert(0);
                *e = c.checked_mul(mult).and_then(|v| v.checked_add(*e)).ok_or_else(|| overflow(formula))?;
            }
        } else if b.is_ascii_uppercase() {
            let start = i;
            i += 1;
            while i < n && bytes[i].is_ascii_lowercase() {
                i += 1;
            }
            let elem = formula[start..i].to_string();
            let count = read_count(bytes, &mut i, formula)?;
            let e = stack.last_mut().expect("bottom frame is never popped").entry(elem).or_insert(0);
            *e = e.checked_add(count).ok_or_else(|| overflow(formula))?;
        } else {
            // the whole char, not its first byte; every byte before it is ASCII, so `i` is
            // also its character position
            let c = formula[i..].chars().next().expect("i is inside the formula");
            return Err(ChemError(format!(
                "unexpected character '{}' at position {} in '{}'",
                c, i, formula
            )));
        }
    }

    if let Some((opener, pos)) = open.pop() {
        return Err(ChemError(format!(
            "unclosed '{}' at position {} in '{}'",
            opener as char, pos, formula
        )));
    }
    let counts = stack.pop().expect("bottom frame is never popped");
    if counts.is_empty() {
        return Err(ChemError(format!("no elements in '{}'", formula)));
    }
    Ok(counts)
}

/// Resolve a component spec into its element counts and molar mass (g/mol).
///
/// The COMPOUNDS database is tried first, by name or formula, so the curated
/// `molecular_mass` values keep being used verbatim for known compounds. Anything not in
/// the database is parsed as a chemical formula and its mass summed from atomic weights —
/// that fallback is what lets callers ask for `Ca3(PO4)2` without the database knowing it.
fn resolve_component(spec: &str) -> Result<(BTreeMap<String, usize>, f64)> {
    if let Some(cd) = compounds::find(spec) {
        return Ok((parse_formula(cd.formula)?, cd.molecular_mass));
    }
    let counts = parse_formula(spec).map_err(|e| {
        ChemError(format!(
            "'{}' is neither a known compound nor a valid formula ({})",
            spec, e
        ))
    })?;
    let mut mass = 0.0_f64;
    for (elem, count) in &counts {
        let ed = elements::by_symbol(elem).ok_or_else(|| {
            ChemError(format!("unknown element '{}' in formula '{}'", elem, spec))
        })?;
        mass += ed.atomic_mass * *count as f64;
    }
    Ok((counts, mass))
}

/// Estimate the cubic box edge length (Å) for a mixed-compound system.
///
/// - `components`: list of (compound, n_molecules).
/// - `density`: target total density in g/cm³.
///
/// V = Σ(n_i × M_i) / (ρ × N_A), L = V^(1/3).
///
/// Test-only: nothing outside the tests called it, and `build_box` sums the masses in
/// its own parse. Kept as the tests' entry to `box_length` rather than exported
/// (review 2026-10-30 A4-L3).
#[cfg(test)]
fn estimate_box_length(components: &[Component], density: f64) -> Result<f64> {
    let mut total_mass = 0.0_f64; // g/mol
    for comp in components {
        if comp.n_molecules == 0 {
            continue;
        }
        let (_, molar_mass) = resolve_component(&comp.compound)?;
        total_mass += comp.n_molecules as f64 * molar_mass;
    }
    box_length(total_mass, density)
}

/// The cubic box side holding `total_mass` (g/mol) at `density` (g/cm³). Shared with
/// `build_box`, which sums the masses in its own parse instead of parsing every
/// component a second time (review R6-8).
fn box_length(total_mass: f64, density: f64) -> Result<f64> {
    // Written so that NaN fails too; an infinite density would give a zero box.
    if !(density > 0.0 && density.is_finite()) {
        return Err(ChemError(format!(
            "density must be a finite number > 0, got {}",
            density
        )));
    }

    // A molar mass in g/mol is the molecule's mass in amu, and density = m / V ×
    // AMU_ANG3_TO_G_CM3, so V (Å³) = m / density × AMU_ANG3_TO_G_CM3 (review A-7: the
    // constant was spelled out here as 1e24 / N_A)
    let volume_ang3 = total_mass / density * AMU_ANG3_TO_G_CM3;
    Ok(volume_ang3.cbrt())
}

/// What [`build_box`] made: the box, and how many atom pairs are still closer than
/// `min_dist`. Only a box with `close == 0` may be used.
#[derive(Debug)]
#[must_use = "a box with close > 0 must be refused"]
pub struct PackedBox {
    pub frame: Frame,
    /// Atom pairs still closer than `min_dist` after the relaxation.
    pub close: usize,
}

/// Default `min_dist` of `ferro build box` and `ferro.build_box` [Å]
pub const DEFAULT_MIN_DIST: f64 = 1.5;
/// Default `relax_steps` of `ferro build box` and `ferro.build_box`
pub const DEFAULT_RELAX_STEPS: usize = 500;

/// Build a mixed-compound box.
///
/// 1. Parse compound formulas to get element stoichiometry.
/// 2. Estimate cubic box size from density.
/// 3. Place atoms randomly.
/// 4. Soft-core relaxation to remove overlaps.
///
/// - `min_dist`: minimum allowed distance between atoms (Å). Suggested: [`DEFAULT_MIN_DIST`].
/// - `relax_steps`: number of relaxation steps. Suggested: [`DEFAULT_RELAX_STEPS`] (measured on water and
///   `Ca3(PO4)2` boxes of 15-1500 atoms: 100 steps can leave pairs short of `min_dist`).
/// - `seed`: the same seed gives the same box, atom for atom.
///
/// A box with pairs left closer than `min_dist` comes back with `close > 0`, and the caller
/// must refuse it (review A-11: such a box used to be returned without a word); the caller
/// does it so the message can use the names its user typed, `--relax-steps` or `relax_steps`
/// (review 2026-11-13 C5-15).
pub fn build_box(
    components: &[Component],
    density: f64,
    min_dist: f64,
    relax_steps: usize,
    seed: u64,
) -> Result<PackedBox> {
    // Written so that NaN fails too: a NaN box length panics in the RNG's range.
    if !(min_dist > 0.0 && min_dist.is_finite()) {
        return Err(ChemError(format!(
            "min_dist must be a finite number > 0, got {}",
            min_dist
        )));
    }

    // ── Step 1: parse the formulas, count the atoms of each element ──────────
    // Ordered by element: a HashMap's order changes from run to run, and with it
    // which random draw each atom gets.
    let mut element_counts: BTreeMap<String, usize> = BTreeMap::new();
    let mut total_mass = 0.0_f64; // g/mol, summed in the same order as estimate_box_length
    for comp in components {
        if comp.n_molecules == 0 {
            continue;
        }
        let (formula_counts, molar_mass) = resolve_component(&comp.compound)?;
        total_mass += comp.n_molecules as f64 * molar_mass;
        for (elem, count) in formula_counts {
            let e = element_counts.entry(elem).or_insert(0);
            *e = count.checked_mul(comp.n_molecules).and_then(|v| v.checked_add(*e))
                .ok_or_else(|| overflow(&comp.compound))?;
        }
    }

    if element_counts.is_empty() {
        return Err(ChemError(
            "no atoms to place".into(),
        ));
    }
    // Atoms go in canonical element order (by Z), the order collect / merge write and
    // the partial g(r) columns follow; the map's own order is alphabetical, which put
    // Cl before Na (review A-8)
    let mut element_counts: Vec<(String, usize)> = element_counts.into_iter().collect();
    element_counts.sort_by(|a, b| elements::canonical_cmp(&a.0, &b.0));

    // ── Step 2: estimate the box size ────────────────────────────────────────
    let box_len = box_length(total_mass, density)?;
    let cell = Cell::from_lengths_angles(box_len, box_len, box_len, 90.0, 90.0, 90.0)?;

    // ── Step 3: place the atoms at random ────────────────────────────────────
    // ChaCha12, not StdRng: rand may change StdRng's algorithm between versions (as ml/merge).
    let mut rng = chacha20::ChaCha12Rng::seed_from_u64(seed);
    let mut atoms: Vec<Atom> = Vec::new();
    for (elem, count) in &element_counts {
        for _ in 0..*count {
            let pos = Vector3::new(
                rng.random_range(0.0..box_len),
                rng.random_range(0.0..box_len),
                rng.random_range(0.0..box_len),
            );
            atoms.push(Atom::new(elem, pos));
        }
    }

    // ── Step 4: soft-core relaxation ─────────────────────────────────────────
    let close = relax(&mut atoms, box_len, min_dist, relax_steps);

    let mut frame = Frame::with_cell(cell, [true; 3]);
    frame.set_atoms(atoms);
    Ok(PackedBox { frame, close })
}

/// Cell list for the packing relaxation: space split into bins to speed up the neighbour search.
///
/// Deliberately not `ferro_analysis`'s `NeighborList`: this one serves a cubic box only, is rebuilt
/// every relaxation step while the atoms move, and the force sums depend on its visiting order;
/// that list validates a general cell once per frame. They change for different reasons.
struct CellList {
    n_bins: usize,
    inv_bin_size: f64,
    bins: Vec<Vec<usize>>,
    /// Per-axis bin shifts to visit (-1, 0, +1 as `n_bins - 1, 0, 1`), with shifts that
    /// fold onto the same bin dropped. With `n_bins <= 2` the wrap maps two shifts to one
    /// bin, and visiting it twice would count its atoms twice (the repulsion multiplied).
    shifts: Vec<usize>,
}

impl CellList {
    fn new(box_len: f64, cutoff: f64, n_atoms: usize) -> Self {
        // 每个 bin 至少为 cutoff 大小
        let mut nf = (box_len / cutoff).floor().max(1.0);
        // More bins than atoms only adds empty ones; a tiny min_dist asked for (L / cutoff)^3
        // of them (review R6-4). Same cap as ferro-analysis's NeighborList; bins only get wider
        let cap = n_atoms.max(27) as f64;
        if nf * nf * nf > cap {
            nf = cap.cbrt().floor().max(1.0);
        }
        let n_bins = nf as usize;
        let inv_bin_size = n_bins as f64 / box_len;
        let total = n_bins * n_bins * n_bins;
        let mut shifts: Vec<usize> = Vec::with_capacity(3);
        for d in [n_bins - 1, 0, 1] {
            if !shifts.iter().any(|&s| s % n_bins == d % n_bins) {
                shifts.push(d);
            }
        }
        Self {
            n_bins,
            inv_bin_size,
            bins: vec![Vec::new(); total],
            shifts,
        }
    }

    fn bin_index(&self, pos: &Vector3<f64>) -> (usize, usize, usize) {
        let ix = ((pos.x * self.inv_bin_size).floor() as usize).min(self.n_bins - 1);
        let iy = ((pos.y * self.inv_bin_size).floor() as usize).min(self.n_bins - 1);
        let iz = ((pos.z * self.inv_bin_size).floor() as usize).min(self.n_bins - 1);
        (ix, iy, iz)
    }

    fn flat_index(&self, ix: usize, iy: usize, iz: usize) -> usize {
        ix * self.n_bins * self.n_bins + iy * self.n_bins + iz
    }

    fn rebuild(&mut self, atoms: &[Atom]) {
        for bin in &mut self.bins {
            bin.clear();
        }
        for (i, atom) in atoms.iter().enumerate() {
            let (ix, iy, iz) = self.bin_index(&atom.position);
            let idx = self.flat_index(ix, iy, iz);
            self.bins[idx].push(i);
        }
    }

    /// Fills `result` with the indices of atom i's neighbours (itself excluded); the
    /// caller reuses one buffer across atoms and steps.
    fn neighbors(&self, atoms: &[Atom], i: usize, result: &mut Vec<usize>) {
        let (ix, iy, iz) = self.bin_index(&atoms[i].position);
        result.clear();
        // The up-to-27 neighbouring bins, each once (see `shifts`).
        for &dx in &self.shifts {
            for &dy in &self.shifts {
                for &dz in &self.shifts {
                    let nx = (ix + dx) % self.n_bins;
                    let ny = (iy + dy) % self.n_bins;
                    let nz = (iz + dz) % self.n_bins;
                    let idx = self.flat_index(nx, ny, nz);
                    for &j in &self.bins[idx] {
                        if j != i {
                            result.push(j);
                        }
                    }
                }
            }
        }
    }
}

/// Minimum-image displacement in a cubic box.
///
/// Not `PeriodicCell::minimum_image` (nor `Cell::minimum_image`): this runs in the relax
/// inner loop, and switching would change the rounding, so the same seed would build a
/// different box (slim scan A-11).
fn minimum_image_ortho(diff: &Vector3<f64>, box_len: f64) -> Vector3<f64> {
    Vector3::new(
        diff.x - box_len * (diff.x / box_len).round(),
        diff.y - box_len * (diff.y / box_len).round(),
        diff.z - box_len * (diff.z / box_len).round(),
    )
}

/// `x` folded into `[0, l)`. `rem_euclid` alone returns `l` itself for a tiny negative
/// `x` such as -1e-17 (the sum rounds up), which is outside the box (review A-12).
fn wrap_into(x: f64, l: f64) -> f64 {
    let w = x.rem_euclid(l);
    if w < l { w } else { 0.0 }
}

/// Soft-core relaxation: steepest descent removes overlaps. Returns the number of
/// pairs still closer than `min_dist` at the end.
fn relax(atoms: &mut [Atom], box_len: f64, min_dist: f64, max_steps: usize) -> usize {
    let cutoff = min_dist * 1.5; // the cell list's cutoff, a little above min_dist
    let step_size = min_dist * 0.05;
    let n = atoms.len();

    let mut cl = CellList::new(box_len, cutoff, n);
    let mut forces = vec![Vector3::zeros(); n];
    let mut nbrs = Vec::new();

    for _step in 0..max_steps {
        cl.rebuild(atoms);

        // The repulsion on each atom
        forces.fill(Vector3::zeros());
        for i in 0..n {
            cl.neighbors(atoms, i, &mut nbrs);
            for &j in &nbrs {
                if j <= i {
                    continue; // each pair once
                }
                let diff = minimum_image_ortho(&(atoms[j].position - atoms[i].position), box_len);
                let dist = diff.norm();
                if dist > 0.0 && dist < min_dist {
                    let mag = 1.0 - dist / min_dist;
                    let dir = diff / dist;
                    forces[i] -= dir * mag;
                    forces[j] += dir * mag;
                }
            }
        }

        // Move the atoms
        let mut max_disp = 0.0_f64;
        for i in 0..n {
            let disp = forces[i] * step_size;
            let d = disp.norm();
            if d > max_disp {
                max_disp = d;
            }
            atoms[i].position += disp;
            atoms[i].position = atoms[i].position.map(|x| wrap_into(x, box_len));
        }

        // Early stop: the moves are small enough
        if max_disp < 1e-6 {
            break;
        }
    }

    // Pairs still too close. The early stop leaves pairs a hair inside min_dist (the
    // repulsion vanishes at min_dist: a step under 1e-6 Å means d > min_dist - 2e-5 Å),
    // so "too close" allows 1e-3 relative
    cl.rebuild(atoms);
    let limit = min_dist * (1.0 - 1e-3);
    (0..n)
        .map(|i| {
            cl.neighbors(atoms, i, &mut nbrs);
            nbrs.iter().filter(|&&j| {
                j > i && minimum_image_ortho(&(atoms[j].position - atoms[i].position), box_len).norm() < limit
            }).count()
        })
        .sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Plain formulas, compared as whole maps so an extra parsed element fails too.
    #[test]
    fn test_parse_formula_plain() {
        let cases: [(&str, &[(&str, usize)]); 6] = [
            ("H2O", &[("H", 2), ("O", 1)]),
            ("P2O5", &[("P", 2), ("O", 5)]),
            ("ZnO", &[("Zn", 1), ("O", 1)]),
            ("CH3OH", &[("C", 1), ("H", 4), ("O", 1)]), // H: 3 + 1
            ("CCl4", &[("C", 1), ("Cl", 4)]),
            ("Fe", &[("Fe", 1)]),
        ];
        for (formula, expect) in cases {
            let expect: BTreeMap<String, usize> =
                expect.iter().map(|&(e, n)| (e.to_string(), n)).collect();
            assert_eq!(parse_formula(formula).unwrap(), expect, "{formula}");
        }
    }

    #[test]
    fn an_atom_count_past_usize_is_an_error() {
        assert!(parse_formula("(H9999999999)9999999999").unwrap_err().to_string().contains("overflows"));
        let c = Component { compound: "H2O".into(), n_molecules: usize::MAX / 2 + 1 };
        assert!(build_box(&[c], 1.0, 1.5, 0, 7).unwrap_err().to_string().contains("overflows"));
    }

    #[test]
    fn test_parse_formula_empty() {
        // 空串不是合法化学式。旧实现返回 Ok(空表)，把报错推迟到 build_box 的
        // "no atoms to place"，错误信息离病因更远。
        assert!(parse_formula("").is_err());
    }

    // ── 括号 ────────────────────────────────────────────────────────────────

    #[test]
    fn test_parse_formula_parenthesised_group() {
        let counts = parse_formula("Ca3(PO4)2").unwrap();
        assert_eq!(counts["Ca"], 3);
        assert_eq!(counts["P"], 2);
        assert_eq!(counts["O"], 8);
        assert_eq!(counts.len(), 3);
    }

    #[test]
    fn test_parse_formula_leading_group() {
        let counts = parse_formula("(NH4)2SO4").unwrap();
        assert_eq!(counts["N"], 2);
        assert_eq!(counts["H"], 8);
        assert_eq!(counts["S"], 1);
        assert_eq!(counts["O"], 4);
    }

    #[test]
    fn test_parse_formula_nested_groups() {
        // 嵌套：内层 (CN)6 先归并进 [Fe...] 层，再整体乘 1
        let counts = parse_formula("K4[Fe(CN)6]").unwrap();
        assert_eq!(counts["K"], 4);
        assert_eq!(counts["Fe"], 1);
        assert_eq!(counts["C"], 6);
        assert_eq!(counts["N"], 6);
    }

    #[test]
    fn test_parse_formula_nested_with_outer_multiplier() {
        // 外层乘数必须传播到内层：Al 2、O 8、H 8
        let counts = parse_formula("Mg[Al(OH)4]2").unwrap();
        assert_eq!(counts["Mg"], 1);
        assert_eq!(counts["Al"], 2);
        assert_eq!(counts["O"], 8);
        assert_eq!(counts["H"], 8);
    }

    #[test]
    fn test_parse_formula_group_merges_with_outer_element() {
        // 同一元素既在组内又在组外时必须累加，而不是相互覆盖
        let counts = parse_formula("O(O2)3").unwrap();
        assert_eq!(counts["O"], 7);
        assert_eq!(counts.len(), 1);
    }

    #[test]
    fn test_parse_formula_bracket_errors() {
        for bad in ["Ca3(PO4", "Ca3PO4)2", "Ca3(PO4]2", "Ca3()2", "Ca0", "(PO4)0", "ca3"] {
            assert!(parse_formula(bad).is_err(), "'{bad}' should be rejected");
        }
    }

    /// A non-ASCII character is shown whole, not as its first byte (a subscript two
    /// used to show as 'â').
    #[test]
    fn a_non_ascii_character_is_named_whole() {
        let err = parse_formula("H\u{2082}O").unwrap_err().to_string();
        assert!(err.contains("unexpected character '\u{2082}' at position 1"), "{err}");
    }

    // ── 数据库外公式回退 ─────────────────────────────────────────────────────

    #[test]
    fn test_resolve_known_compound_uses_curated_mass() {
        let (counts, mass) = resolve_component("water").unwrap();
        assert_eq!(counts["H"], 2);
        assert_eq!(counts["O"], 1);
        assert_eq!(mass, compounds::find("water").unwrap().molecular_mass);
    }

    #[test]
    fn test_resolve_unknown_formula_sums_atomic_masses() {
        // Ca3(PO4)2 不在化合物库中，走公式回退；分子量 310.18 g/mol
        let (counts, mass) = resolve_component("Ca3(PO4)2").unwrap();
        assert_eq!(counts["Ca"], 3);
        assert_eq!(counts["O"], 8);
        assert!((mass - 310.18).abs() < 0.5, "molar mass {mass} off expected 310.18");
    }

    /// The fallback mass is summed in element order, so it is the same in every process: a
    /// last-bit difference changes the box edge and with it every position of a seeded box
    /// (review 2026-12-10 F1-1: a HashMap gave Ca3(PO4)2 two different masses across runs).
    #[test]
    fn the_fallback_mass_is_summed_in_element_order() {
        let (_, mass) = resolve_component("Ca3(PO4)2").unwrap();
        let weight = |sym: &str| elements::by_symbol(sym).unwrap().atomic_mass;
        let mut expect = 0.0_f64;
        for (sym, n) in [("Ca", 3.0), ("O", 8.0), ("P", 2.0)] {
            expect += weight(sym) * n;
        }
        assert_eq!(mass.to_bits(), expect.to_bits());
    }

    #[test]
    fn test_resolve_rejects_unknown_element() {
        let err = resolve_component("Xx2O3").unwrap_err();
        assert!(format!("{err}").contains("unknown element"), "got: {err}");
    }

    /// The box of a test that expects a clean one: a regression in `relax` that leaves close
    /// pairs must fail it, as `build_box` itself did before the count was returned.
    fn clean(packed: PackedBox) -> Frame {
        assert_eq!(packed.close, 0, "pairs left closer than min_dist");
        packed.frame
    }

    #[test]
    fn test_build_box_accepts_formula_outside_database() {
        // End to end: a formula with parentheses outside the database reaches the box
        let comps = vec![Component { compound: "Ca3(PO4)2".to_string(), n_molecules: 8 }];
        let frame = clean(build_box(&comps, 3.0, 1.5, 500, 7).unwrap());
        assert_eq!(frame.atoms().filter(|a| a.element == "Ca").count(), 24);
        assert_eq!(frame.atoms().filter(|a| a.element == "P").count(), 16);
        assert_eq!(frame.atoms().filter(|a| a.element == "O").count(), 64);
    }

    #[test]
    fn test_estimate_box_length_water() {
        // 1000 个水分子，密度 1.0 g/cm³
        let comps = vec![Component {
            compound: "water".into(),
            n_molecules: 1000,
        }];
        let box_len = estimate_box_length(&comps, 1.0).unwrap();
        // 1000 × 18.015 / (1.0 × 6.022e23) = 2.992e-20 cm³ = 29920 Å³
        // L = 29920^(1/3) ≈ 31.04 Å
        assert!(box_len > 30.0 && box_len < 32.0, "box_len = {}", box_len);
        // Review A-7: the shared constant gives the box the hand-written 1e24 / N_A gave
        let old = (1000.0 * 18.015 / (1.0 * ferro_core::units::AVOGADRO) * 1e24).cbrt();
        assert!((box_len - old).abs() < 1e-12 * old, "{box_len} vs {old}");
    }

    #[test]
    fn test_estimate_box_length_multi_component() {
        let comps = vec![
            Component {
                compound: "water".into(),
                n_molecules: 500,
            },
            Component {
                compound: "ethanol".into(),
                n_molecules: 500,
            },
        ];
        let box_len = estimate_box_length(&comps, 0.9).unwrap();
        // 总质量 = 500×18.015 + 500×46.069 = 32042 g/mol
        // V = 32042 / (0.9 × 6.022e23) = 5.91e-20 cm³ = 59100 Å³
        // L ≈ 38.97 Å
        assert!(box_len > 38.0 && box_len < 40.0, "box_len = {}", box_len);
    }

    #[test]
    fn test_estimate_box_length_zero_density() {
        let comps = vec![Component {
            compound: "water".into(),
            n_molecules: 100,
        }];
        assert!(estimate_box_length(&comps, 0.0).is_err());
    }

    #[test]
    fn a_density_or_min_dist_that_is_not_finite_is_an_error() {
        let comps = vec![Component {
            compound: "water".into(),
            n_molecules: 4,
        }];
        for bad in [f64::NAN, f64::INFINITY] {
            assert!(estimate_box_length(&comps, bad).is_err(), "density {bad}");
            assert!(build_box(&comps, bad, 1.5, 0, 7).is_err(), "density {bad}");
            assert!(build_box(&comps, 1.0, bad, 0, 7).is_err(), "min_dist {bad}");
        }
    }

    #[test]
    fn test_estimate_box_length_unknown_compound() {
        let comps = vec![Component {
            compound: "unknown_xyz".into(),
            n_molecules: 100,
        }];
        assert!(estimate_box_length(&comps, 1.0).is_err());
    }

    #[test]
    fn test_build_box_atom_count() {
        let comps = vec![Component {
            compound: "water".into(),
            n_molecules: 10,
        }];
        let frame = clean(build_box(&comps, 1.0, 1.5, 500, 7).unwrap());
        // 10 H2O = 30 atoms
        assert_eq!(frame.n_atoms(), 30);
    }

    #[test]
    fn test_build_box_element_counts() {
        let comps = vec![Component {
            compound: "water".into(),
            n_molecules: 5,
        }];
        let frame = clean(build_box(&comps, 1.0, 1.5, 500, 7).unwrap());
        assert_eq!(frame.count_element("H"), 10);
        assert_eq!(frame.count_element("O"), 5);
    }

    #[test]
    fn test_build_box_periodic() {
        let comps = vec![Component {
            compound: "water".into(),
            n_molecules: 5,
        }];
        let frame = clean(build_box(&comps, 1.0, 1.5, 500, 7).unwrap());
        assert_eq!(frame.pbc, [true; 3]);
    }

    #[test]
    fn test_build_box_atoms_within_cell() {
        let comps = vec![Component {
            compound: "water".into(),
            n_molecules: 20,
        }];
        let frame = clean(build_box(&comps, 1.0, 1.5, 500, 7).unwrap());
        let box_len = frame.cell.as_ref().unwrap().lengths()[0];
        for atom in frame.atoms() {
            assert!(atom.position.x >= 0.0 && atom.position.x < box_len);
            assert!(atom.position.y >= 0.0 && atom.position.y < box_len);
            assert!(atom.position.z >= 0.0 && atom.position.z < box_len);
        }
    }

    #[test]
    fn test_build_box_no_overlaps_after_relax() {
        let comps = vec![Component {
            compound: "water".into(),
            n_molecules: 20,
        }];
        let min_dist = 1.5;
        let frame = clean(build_box(&comps, 0.5, min_dist, 500, 7).unwrap());
        let box_len = frame.cell.as_ref().unwrap().lengths()[0];
        let n = frame.n_atoms();
        // 检查所有原子对的最小距离
        for i in 0..n {
            for j in (i + 1)..n {
                let diff = frame.positions()[j] - frame.positions()[i];
                let mic = minimum_image_ortho(&diff, box_len);
                let dist = mic.norm();
                // 允许小量误差
                assert!(
                    dist > min_dist * 0.9,
                    "atoms {} and {} too close: {:.3} Å",
                    i,
                    j,
                    dist
                );
            }
        }
    }

    #[test]
    fn test_build_box_multi_component() {
        let comps = vec![
            Component {
                compound: "water".into(),
                n_molecules: 5,
            },
            Component {
                compound: "methanol".into(),
                n_molecules: 3,
            },
        ];
        let frame = clean(build_box(&comps, 0.8, 1.5, 500, 7).unwrap());
        // 5×3 + 3×6 = 33 atoms
        assert_eq!(frame.n_atoms(), 33);
    }

    #[test]
    fn the_same_seed_gives_the_same_box() {
        let comps = vec![
            Component { compound: "water".into(), n_molecules: 5 },
            Component { compound: "methanol".into(), n_molecules: 3 },
        ];
        let atoms = |seed| -> Vec<(String, [f64; 3])> {
            let frame = clean(build_box(&comps, 0.8, 1.5, 500, seed).unwrap());
            frame.atoms().map(|a| (a.element.to_string(), a.position.into())).collect()
        };
        assert_eq!(atoms(7), atoms(7));
        assert_ne!(atoms(7), atoms(8));
    }

    #[test]
    fn test_celllist_neighbors_no_duplicates_small_box() {
        // 小盒子使每轴 cell 数退化为 2：旧实现的 27-bin 遍历缺去重，
        // 同一 bin 被多次访问会把近邻原子重复计入（弛豫斥力被成倍累加）。
        let box_len = 4.0;
        let cutoff = 2.0; // n_bins = floor(4 / 2) = 2
        let mut cl = CellList::new(box_len, cutoff, 3);
        assert_eq!(cl.n_bins, 2, "test requires n_bins == 2 to exercise the wrap-around path");

        let atoms = vec![
            Atom::new("Ar", Vector3::new(0.5, 0.5, 0.5)), // bin (0,0,0)
            Atom::new("Ar", Vector3::new(3.5, 3.5, 3.5)), // bin (1,1,1)
            Atom::new("Ar", Vector3::new(1.0, 1.0, 1.0)), // bin (0,0,0)
        ];
        cl.rebuild(&atoms);

        let mut nbrs = Vec::new();
        cl.neighbors(&atoms, 0, &mut nbrs);
        let mut deduped = nbrs.clone();
        deduped.sort_unstable();
        deduped.dedup();
        assert_eq!(
            nbrs.len(), deduped.len(),
            "neighbors must not contain duplicate atom indices, got {nbrs:?}"
        );
    }

    /// A tiny min_dist used to ask for (L / cutoff)^3 bins: about 2e21 here. The count is
    /// capped by the atom count (at least 27), and the wider bins still find the pair.
    #[test]
    fn a_tiny_cutoff_does_not_blow_up_the_bin_count() {
        let mut cl = CellList::new(20.0, 1.5e-6, 3);
        assert!(cl.bins.len() <= 27, "{} bins", cl.bins.len());
        let atoms = vec![
            Atom::new("Ar", Vector3::new(1.0, 1.0, 1.0)),
            Atom::new("Ar", Vector3::new(1.0 + 5e-7, 1.0, 1.0)),
            Atom::new("Ar", Vector3::new(9.0, 9.0, 9.0)),
        ];
        cl.rebuild(&atoms);
        let mut nbrs = Vec::new();
        cl.neighbors(&atoms, 0, &mut nbrs);
        assert!(nbrs.contains(&1));
    }

    #[test]
    fn test_relax_empty() {
        let mut atoms: Vec<Atom> = Vec::new();
        relax(&mut atoms, 10.0, 1.5, 100);
        assert!(atoms.is_empty());
    }

    // Review A-8: alphabetical order put Cl before Na
    #[test]
    fn test_atoms_come_in_canonical_element_order() {
        let comps = vec![Component { compound: "NaCl".into(), n_molecules: 4 }];
        let frame = clean(build_box(&comps, 2.0, 1.0, 500, 7).unwrap());
        let order: Vec<&str> = frame.atoms().map(|a| a.element).collect();
        assert_eq!(order, ["Na", "Na", "Na", "Na", "Cl", "Cl", "Cl", "Cl"]);
    }

    // Review A-11: 20 steps left 57 pairs under 1.35 A and the box came back as if fine
    #[test]
    fn test_pairs_left_too_close_are_counted() {
        let comps = vec![Component { compound: "water".into(), n_molecules: 50 }];
        assert!(build_box(&comps, 1.0, 1.5, 0, 7).unwrap().close > 0);
        assert_eq!(build_box(&comps, 1.0, 1.5, 500, 7).unwrap().close, 0);
    }

    // Review A-12: rem_euclid(-1e-17, L) is L, outside [0, L)
    #[test]
    fn test_wrap_into_stays_in_half_open_box() {
        assert_eq!((-1e-17_f64).rem_euclid(10.0), 10.0, "the case this guards against");
        assert_eq!(wrap_into(-1e-17, 10.0), 0.0);
        assert_eq!(wrap_into(10.0, 10.0), 0.0);
        assert_eq!(wrap_into(-0.5, 10.0), 9.5);
        assert_eq!(wrap_into(3.25, 10.0), 3.25);
    }
}
