//! Single-frame structure (analogous to ASE's `Atoms` object).

use std::sync::Arc;

use nalgebra::{Matrix3, Vector3};

use crate::atom::{Atom, AtomRef, Site};
use crate::cell::Cell;
use crate::error::{ChemError, Result};

/// One structure: the core unit of ferro.
///
/// - Non-periodic (molecule): `cell = None`, `pbc = [false; 3]`
/// - 3-D periodic (crystal): `cell = Some(…)`, `pbc = [true; 3]`
/// - 2-D periodic (surface): `cell = Some(…)`, `pbc = [true, true, false]`
///
/// An NPT trajectory has a different box in every frame; each frame of a
/// [`crate::trajectory::Trajectory`] holding its own `cell` handles that without
/// anything special.
///
/// **Storage** (review B15). What an atom is — element, label, mass, magnetic
/// moment — sits in a table of [`Site`]s behind an `Arc`, which consecutive frames
/// of one system share ([`crate::Trajectory::add_frame`] links them); what changes
/// from frame to frame — positions, charges, forces, velocities — sits in arrays of
/// the frame's own. A frame costs 24 bytes per atom for its positions instead of a
/// whole `Atom` with two strings. The per-atom arrays are private so their lengths
/// cannot drift from the atom count (review B5): [`Frame::set_forces`] and
/// [`Frame::set_velocities`] refuse a wrong length.
#[derive(Debug, Clone, Default)]
pub struct Frame {
    sites: Arc<Vec<Site>>,
    positions: Vec<Vector3<f64>>,
    /// Per-atom charge \[e\]; `None` when no atom has one
    charges: Option<Vec<Option<f64>>>,
    /// Per-atom force \[eV/Å\], in atom order
    forces: Option<Vec<Vector3<f64>>>,
    /// Per-atom velocity \[Å/fs\], in atom order
    velocities: Option<Vec<Vector3<f64>>>,
    /// Lattice; `None` for a non-periodic system
    pub cell: Option<Cell>,
    /// Whether each direction is periodic
    pub pbc: [bool; 3],

    // ── Results ──────────────────────────────────────────────────────────────
    /// Total energy \[eV\]
    pub energy: Option<f64>,
    /// Stress tensor (eV/Å³), row `i` = tensor row `i` (stored column-major by nalgebra;
    /// see `array_order.rs`, review 2026-10-30 A4-L10), **positive = compression**.
    ///
    /// This is the sign CP2K, VASP and QE print, and the opposite of ASE's
    /// (positive = tension); readers of ASE-flavoured formats negate on the way
    /// in. The virial follows from it without a sign change: `virial = stress *
    /// V` (eV), which is what DeePMD, QUIP and GPUMD call `virial`.
    ///
    /// Voigt order is left to the caller — nothing in this crate flattens it.
    pub stress: Option<Matrix3<f64>>,
    /// Instantaneous ionic temperature (K), as an MD engine reports it per step.
    ///
    /// `None` for everything that is not an MD frame — a relaxation, a POSCAR, a
    /// CIF. It lives here rather than in a parallel array because it is a
    /// per-frame quantity: `select`/`stride` must carry it along, and a side
    /// channel would silently shift out of step with the frames.
    ///
    /// CP2K and VASP OUTCAR print it directly; vasprun.xml does not, so that
    /// reader derives it from the ionic kinetic energy and says so.
    pub temperature: Option<f64>,
    /// The MD step number the engine gave this frame, when it prints one.
    ///
    /// Kept because `collect` stitches restart segments without de-duplicating
    /// them: overlapping frames are genuinely identical, and the step number is
    /// what makes that overlap visible instead of silently doubling a run.
    /// CP2K and VASP OUTCAR number their ionic steps; vasprun.xml does not.
    pub step: Option<i64>,
}

impl Frame {
    /// An empty, non-periodic frame.
    pub fn new() -> Self {
        Self::default()
    }

    /// A periodic frame (the usual entry for crystals and surfaces).
    pub fn with_cell(cell: Cell, pbc: [bool; 3]) -> Self {
        Self {
            cell: Some(cell),
            pbc,
            ..Self::new()
        }
    }

    // ── Atoms ────────────────────────────────────────────────────────────────

    pub fn n_atoms(&self) -> usize {
        self.positions.len()
    }

    /// Atom `index`, read out of the site table and the arrays.
    pub fn atom(&self, index: usize) -> AtomRef<'_> {
        let s = &self.sites[index];
        AtomRef {
            element: &s.element,
            position: self.positions[index],
            label: s.label.as_deref(),
            mass: s.mass,
            magmom: s.magmom,
            charge: self.charges.as_ref().and_then(|c| c[index]),
        }
    }

    /// Atom `index`, or `None` past the last one.
    pub fn get_atom(&self, index: usize) -> Option<AtomRef<'_>> {
        (index < self.n_atoms()).then(|| self.atom(index))
    }

    /// Every atom, in index order.
    pub fn atoms(&self) -> impl ExactSizeIterator<Item = AtomRef<'_>> + DoubleEndedIterator + Clone + '_ {
        (0..self.n_atoms()).map(move |i| self.atom(i))
    }

    /// Appends an atom.
    ///
    /// # Panics
    /// When the frame already carries forces or velocities: they would be one short.
    /// Add the atoms first, then set them.
    pub fn add_atom(&mut self, atom: Atom) {
        assert!(
            self.forces.is_none() && self.velocities.is_none(),
            "add_atom after set_forces / set_velocities would leave them one atom short"
        );
        let Atom { element, position, label, mass, magmom, charge } = atom;
        if charge.is_some() && self.charges.is_none() {
            self.charges = Some(vec![None; self.n_atoms()]);
        }
        if let Some(c) = &mut self.charges {
            c.push(charge);
        }
        Arc::make_mut(&mut self.sites).push(Site { element, label, mass, magmom });
        self.positions.push(position);
    }

    /// Replaces every atom; forces and velocities are dropped with the old atoms.
    pub fn set_atoms(&mut self, atoms: impl IntoIterator<Item = Atom>) {
        self.sites = Arc::new(Vec::new());
        self.positions.clear();
        self.charges = None;
        self.forces = None;
        self.velocities = None;
        for a in atoms {
            self.add_atom(a);
        }
    }

    /// The site table: element, label, mass and magnetic moment of every atom.
    pub fn sites(&self) -> &[Site] {
        &self.sites
    }

    /// The site table, for changing an element or a label. The table is copied
    /// first when other frames share it.
    pub fn sites_mut(&mut self) -> &mut [Site] {
        Arc::make_mut(&mut self.sites).as_mut_slice()
    }

    /// Sets every atom's label, one per atom, or an error rather than a silent partial
    /// labelling. `Site::element` is left alone: a frame whose element field is not an
    /// element cannot be used for anything else (its mass, its scattering factor, `-a`/`-b`
    /// selection all break). Formats that have nowhere to put a second per-atom string fold
    /// the label into their element column at **write** time; see `ferro_io::dump_name`.
    ///
    /// `ferro net --export-traj` writes the network types this way. Moved here from
    /// ferro-structure's `apply_type_labels`, which was no structure operation and copied
    /// each label it borrowed (review 2026-12-10 F8-8, F1-7).
    pub fn set_labels(&mut self, labels: Vec<String>) -> Result<()> {
        if labels.len() != self.n_atoms() {
            return Err(ChemError(format!("{} labels for {} atoms", labels.len(), self.n_atoms())));
        }
        for (site, label) in self.sites_mut().iter_mut().zip(labels) {
            site.label = Some(label);
        }
        Ok(())
    }

    /// A frame of `positions` on `other`'s site table, shared rather than copied; every
    /// other field is empty (no cell, pbc off, no forces). One position per site, or an
    /// error.
    ///
    /// With [`Self::has_sites`], a reader whose next frame holds the same atoms as the one
    /// before builds no site table for it: building one (a `String` per atom) only for
    /// [`crate::Trajectory::add_frame`] to drop it was a third of the parse time of a
    /// multi-frame file (review 2026-12-10 F2-1).
    pub fn on_sites_of(other: &Frame, positions: Vec<Vector3<f64>>) -> Result<Frame> {
        if positions.len() != other.n_atoms() {
            return Err(ChemError(format!("{} positions for {} sites", positions.len(), other.n_atoms())));
        }
        Ok(Frame { sites: Arc::clone(&other.sites), positions, ..Frame::new() })
    }

    /// Whether the site table is exactly `atoms` as `(element, label)`, in order, none with
    /// a mass or a magnetic moment: the table `Atom::new` and a label would build.
    pub fn has_sites<'a>(&self, atoms: impl ExactSizeIterator<Item = (&'a str, Option<&'a str>)>) -> bool {
        atoms.len() == self.n_atoms()
            && self.sites.iter().zip(atoms).all(|(s, (element, label))| {
                s.element == element && s.label.as_deref() == label && s.mass.is_none() && s.magmom.is_none()
            })
    }

    /// Makes this frame use `other`'s site table whatever the two hold; the caller
    /// knows they describe the same atoms. Public for ferro-io's frame-by-frame read, which
    /// hands on one renamed table (a LAMMPS type map) to every frame that shares the raw one.
    pub fn adopt_sites_of(&mut self, other: &Frame) {
        assert_eq!(self.n_atoms(), other.n_atoms(), "adopt_sites_of: the two frames hold different atom counts");
        self.sites = Arc::clone(&other.sites);
    }

    /// Whether two frames share one site table (so their atoms are the same by construction).
    pub fn shares_sites_with(&self, other: &Frame) -> bool {
        Arc::ptr_eq(&self.sites, &other.sites)
    }

    /// [`crate::Trajectory::check_same_atoms`] for one frame: this frame, frame `k` of a
    /// trajectory, holds the atoms of `first`, its frame 0 — same count, same element at
    /// every index. For a caller that sees the frames one at a time.
    pub fn check_same_atoms_as(&self, first: &Frame, k: usize) -> Result<()> {
        if self.n_atoms() != first.n_atoms() {
            return Err(ChemError(format!(
                "frame {k} has {} atoms but frame 0 has {}",
                self.n_atoms(), first.n_atoms()
            )));
        }
        if self.shares_sites_with(first) {
            return Ok(());
        }
        // Elements only, not labels: in a trajectory `net` exported, labels change
        // from frame to frame while the atoms stay the same
        if let Some(j) = (0..first.n_atoms()).find(|&j| self.element(j) != first.element(j)) {
            return Err(ChemError(format!(
                "atom {j} is {} in frame {k} but {} in frame 0",
                self.element(j), first.element(j)
            )));
        }
        Ok(())
    }

    /// Makes this frame use `other`'s site table when the two are equal, so a
    /// trajectory stores it once.
    pub fn share_sites_with(&mut self, other: &Frame) {
        if !self.shares_sites_with(other) && self.sites == other.sites {
            self.sites = Arc::clone(&other.sites);
        }
    }

    /// Cartesian positions of all atoms, in index order.
    pub fn positions(&self) -> &[Vector3<f64>] {
        &self.positions
    }

    pub fn positions_mut(&mut self) -> &mut [Vector3<f64>] {
        &mut self.positions
    }

    /// Element symbol of atom `index`.
    pub fn element(&self, index: usize) -> &str {
        &self.sites[index].element
    }

    /// Sets the charge of atom `index`.
    pub fn set_charge(&mut self, index: usize, charge: Option<f64>) {
        let n = self.n_atoms();
        self.charges.get_or_insert_with(|| vec![None; n])[index] = charge;
    }

    /// Per-atom forces \[eV/Å\], in atom order.
    pub fn forces(&self) -> Option<&[Vector3<f64>]> {
        self.forces.as_deref()
    }

    pub fn forces_mut(&mut self) -> Option<&mut [Vector3<f64>]> {
        self.forces.as_deref_mut()
    }

    /// Sets the forces; one per atom, or an error.
    pub fn set_forces(&mut self, forces: Option<Vec<Vector3<f64>>>) -> Result<()> {
        self.check_len("forces", forces.as_ref())?;
        self.forces = forces;
        Ok(())
    }

    /// Per-atom velocities \[Å/fs\], in atom order.
    pub fn velocities(&self) -> Option<&[Vector3<f64>]> {
        self.velocities.as_deref()
    }

    /// Sets the velocities; one per atom, or an error.
    pub fn set_velocities(&mut self, velocities: Option<Vec<Vector3<f64>>>) -> Result<()> {
        self.check_len("velocities", velocities.as_ref())?;
        self.velocities = velocities;
        Ok(())
    }

    fn check_len(&self, what: &str, v: Option<&Vec<Vector3<f64>>>) -> Result<()> {
        match v {
            Some(v) if v.len() != self.n_atoms() => Err(ChemError(format!(
                "{} {what} for {} atoms", v.len(), self.n_atoms()
            ))),
            _ => Ok(()),
        }
    }

    /// The frame with its atoms in the order `order` gives: new atom `k` is old atom
    /// `order[k]`. Every per-atom array moves with its atoms.
    ///
    /// # Panics
    /// When `order` is not a permutation of `0..n_atoms`.
    pub fn permuted(&self, order: &[usize]) -> Frame {
        self.permuted_onto(order, None)
    }

    /// [`Frame::permuted`] that puts the result on `table_of`'s site table instead of
    /// building one, for a caller that knows the permuted table equals it:
    /// `Trajectory::canonically_sorted` on a frame that shared its predecessor's table
    /// (review 2026-12-09 E1-12). `None` builds the table, as `permuted` does.
    pub(crate) fn permuted_onto(&self, order: &[usize], table_of: Option<&Frame>) -> Frame {
        let n = self.n_atoms();
        let mut seen = vec![false; n];
        assert!(
            order.len() == n && order.iter().all(|&i| i < n && !std::mem::replace(&mut seen[i], true)),
            "permuted: the order is not a permutation of 0..{n}"
        );
        let pick = |v: &[Vector3<f64>]| order.iter().map(|&i| v[i]).collect::<Vec<_>>();
        let sites = match table_of {
            Some(g) => {
                debug_assert!(order.iter().zip(g.sites.iter()).all(|(&i, s)| self.sites[i] == *s),
                              "permuted_onto: the permuted table differs from the one given");
                Arc::clone(&g.sites)
            }
            None => Arc::new(order.iter().map(|&i| self.sites[i].clone()).collect()),
        };
        Frame {
            sites,
            positions: pick(&self.positions),
            charges: self.charges.as_ref().map(|c| order.iter().map(|&i| c[i]).collect()),
            forces: self.forces.as_deref().map(pick),
            velocities: self.velocities.as_deref().map(pick),
            cell: self.cell.clone(),
            pbc: self.pbc,
            energy: self.energy,
            stress: self.stress,
            temperature: self.temperature,
            step: self.step,
        }
    }

    /// Keeps the first `n` atoms (and their forces, velocities and charges).
    pub fn truncate_atoms(&mut self, n: usize) {
        if n >= self.n_atoms() {
            return;
        }
        Arc::make_mut(&mut self.sites).truncate(n);
        self.positions.truncate(n);
        for v in [&mut self.forces, &mut self.velocities].into_iter().flatten() {
            v.truncate(n);
        }
        if let Some(c) = &mut self.charges {
            c.truncate(n);
        }
    }

    /// The virial (eV): `stress * V`, no sign change (see [`Frame::stress`]); `None`
    /// without a stress. A stress without a cell, or with a zero-volume one, has no
    /// virial and is an error. The inverse is [`Cell::stress_from_virial`].
    pub fn virial(&self) -> Result<Option<Matrix3<f64>>> {
        let Some(s) = &self.stress else { return Ok(None) };
        let cell = self.cell.as_ref().ok_or_else(|| ChemError(
            "a stress without a cell has no virial: the virial needs the volume".into(),
        ))?;
        Ok(Some(s * cell.nonzero_volume()?))
    }

    /// Element symbols of all atoms, in index order.
    pub fn symbols(&self) -> Vec<&str> {
        self.sites.iter().map(|s| s.element.as_str()).collect()
    }

    /// Distinct element symbols in order of first appearance (KIND / type ids / the POSCAR element line).
    pub fn unique_elements(&self) -> Vec<String> {
        let mut seen = std::collections::HashSet::new();
        let mut out = Vec::new();
        for s in self.sites.iter() {
            if seen.insert(s.element.as_str()) {
                out.push(s.element.clone());
            }
        }
        out
    }

    /// Number of atoms of `element` in this frame.
    pub fn count_element(&self, element: &str) -> usize {
        self.sites.iter().filter(|s| s.element == element).count()
    }

    // ── Geometry ─────────────────────────────────────────────────────────────

    /// Total mass \[amu\]; `Err` for an atom without a mass ([`Site::effective_mass`]).
    pub fn total_mass(&self) -> Result<f64> {
        self.sites.iter().map(|s| s.effective_mass()).sum()
    }

    // ── Transformations ──────────────────────────────────────────────────────

    /// Moves every atom by `disp`.
    pub fn translate(&mut self, disp: Vector3<f64>) {
        for p in &mut self.positions {
            *p += disp;
        }
    }

    // ── Periodicity ──────────────────────────────────────────────────────────

    /// Folds atoms outside the box back into `[0, 1)` along the periodic directions;
    /// atoms inside, and the non-periodic directions, are left alone.
    ///
    /// An atom outside moves by a whole number of lattice vectors, without a
    /// fractional -> Cartesian round trip: the round trip would leave a 1e-15
    /// rounding on every atom, inside ones included. "Outside" allows `WRAP_TOL`, so
    /// an atom at exactly 0 whose fraction comes out -1e-17 is not sent to the far
    /// side. Does nothing without a cell; panics on a singular one, which its caller has
    /// refused at the entry (it used to return silently, review 2026-10-30 A4-L6).
    ///
    /// Folds about 0, not `Cell::origin`, on purpose: its one caller is the cube
    /// reference frame, whose grid starts at 0. Not merged with [`Cell::wrap_position`]
    /// or `merge_frames`' fold, which differ in pbc / origin handling (see there; review A-16).
    pub fn wrap_all(&mut self) {
        const WRAP_TOL: f64 = 1e-10;
        let Some(cell) = self.cell.as_ref() else { return };
        let pbc = self.pbc;
        let inv = cell.to_fractional_matrix().expect("wrap_all: the cell is singular");
        for p in &mut self.positions {
            let f = inv * *p;
            let shift = Vector3::from_fn(|i, _| {
                let out = f[i] < -WRAP_TOL || f[i] >= 1.0 + WRAP_TOL;
                if pbc[i] && out { -f[i].floor() } else { 0.0 }
            });
            if shift != Vector3::zeros() {
                *p += cell.fractional_to_cartesian(shift);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cell::Cell;

    fn three_atoms() -> Frame {
        let mut f = Frame::new();
        for (e, x) in [("O", 0.0), ("H", 1.0), ("Fe", 2.0)] {
            let mut a = Atom::new(e, Vector3::new(x, 0.0, 0.0));
            a.label = Some(format!("{e}_x"));
            f.add_atom(a);
        }
        f
    }

    /// Moved with `set_labels` from ferro-structure's typing tests.
    #[test]
    fn set_labels_writes_the_label_and_leaves_the_element_alone() {
        let mut f = three_atoms();
        let shared = f.clone();
        f.set_labels(vec!["O_b".into(), "H_1".into(), "Fe_6".into()]).unwrap();
        assert_eq!((f.element(0), f.atom(0).label), ("O", Some("O_b")));
        assert_eq!((f.element(2), f.atom(2).label), ("Fe", Some("Fe_6")));
        assert_eq!(shared.atom(0).label, Some("O_x"), "a frame sharing the site table keeps its labels");
    }

    #[test]
    fn on_sites_of_shares_the_table_and_sets_nothing_else() {
        let mut f = three_atoms();
        f.energy = Some(-1.0);
        f.set_forces(Some(vec![Vector3::zeros(); 3])).unwrap();
        let p = vec![Vector3::new(9.0, 0.0, 0.0); 3];
        let g = Frame::on_sites_of(&f, p.clone()).unwrap();
        assert!(g.shares_sites_with(&f));
        assert_eq!(g.positions(), p.as_slice());
        assert!(g.energy.is_none() && g.forces().is_none() && g.cell.is_none());
        let e = Frame::on_sites_of(&f, vec![Vector3::zeros(); 2]).unwrap_err().to_string();
        assert!(e.contains("2 positions for 3 sites"), "{e}");
    }

    #[test]
    fn has_sites_compares_element_label_mass_and_magmom() {
        let f = three_atoms();
        let same = [("O", Some("O_x")), ("H", Some("H_x")), ("Fe", Some("Fe_x"))];
        assert!(f.has_sites(same.into_iter()));
        assert!(!f.has_sites(same[..2].iter().copied()), "one atom short");
        assert!(!f.has_sites([("O", Some("O_x")), ("H", None), ("Fe", Some("Fe_x"))].into_iter()), "label");
        assert!(!f.has_sites([("O", Some("O_x")), ("He", Some("H_x")), ("Fe", Some("Fe_x"))].into_iter()), "element");
        let mut heavy = f.clone();
        heavy.sites_mut()[1].mass = Some(2.0);
        assert!(!heavy.has_sites(same.into_iter()), "a site with a mass is not what Atom::new builds");
        let mut spin = f.clone();
        spin.sites_mut()[2].magmom = Some(2.0);
        assert!(!spin.has_sites(same.into_iter()), "magmom");
    }

    /// Review R6-5: `zip` used to stop at the shorter side, labelling only some atoms.
    #[test]
    fn set_labels_takes_one_label_per_atom() {
        for n in [0, 2, 4] {
            let mut f = three_atoms();
            let e = f.set_labels(vec!["X".to_string(); n]).unwrap_err().to_string();
            assert!(e.contains(&format!("{n} labels for 3 atoms")), "{e}");
            assert_eq!(f.atom(0).label, Some("O_x"), "a refused labelling changes nothing");
        }
    }

    /// Per-atom arrays cannot drift from the atom count (review B5).
    #[test]
    fn forces_and_velocities_of_the_wrong_length_are_refused() {
        let mut f = three_atoms();
        let err = f.set_forces(Some(vec![Vector3::zeros(); 2])).unwrap_err().to_string();
        assert!(err.contains("2 forces for 3 atoms"), "{err}");
        assert!(f.forces().is_none());
        f.set_velocities(Some(vec![Vector3::zeros(); 3])).unwrap();
        assert_eq!(f.velocities().unwrap().len(), 3);
    }

    /// A permutation moves every per-atom quantity with its atom.
    #[test]
    fn permuted_moves_everything_with_its_atom() {
        let mut f = three_atoms();
        f.set_charge(1, Some(0.5));
        f.set_forces(Some((0..3).map(|i| Vector3::new(i as f64, 0.0, 0.0)).collect())).unwrap();
        let g = f.permuted(&[2, 0, 1]);
        assert_eq!(g.symbols(), ["Fe", "O", "H"]);
        assert_eq!(g.atom(2).label, Some("H_x"));
        assert_eq!(g.atom(2).charge, Some(0.5));
        assert_eq!(g.atom(0).charge, None);
        assert_eq!(g.forces().unwrap()[0].x, 2.0);
        assert_eq!(g.positions()[1].x, 0.0);
    }

    /// Stress and virial convert into each other, and a zero volume is refused both ways.
    #[test]
    fn virial_and_stress_round_trip_and_refuse_a_zero_volume() {
        let cell = Cell::from_lengths_angles(2.0, 3.0, 4.0, 90.0, 90.0, 90.0).unwrap();
        let mut f = Frame::with_cell(cell.clone(), [true; 3]);
        assert_eq!(f.virial().unwrap(), None);
        let s = Matrix3::new(1.0, 0.5, 0.0, 0.5, -2.0, 0.0, 0.0, 0.0, 3.0);
        f.stress = Some(s);
        let v = f.virial().unwrap().unwrap();
        assert_eq!(v, s * 24.0);
        assert_eq!(cell.stress_from_virial(&v).unwrap(), s);

        let flat = Cell::from_matrix(Matrix3::new(2.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.0, 0.0));
        assert!(flat.stress_from_virial(&v).unwrap_err().to_string().contains("singular (volume 0"));
        f.cell = Some(flat);
        assert!(f.virial().is_err());
        f.cell = None;
        assert!(f.virial().unwrap_err().to_string().contains("without a cell"));
    }

    /// Equal site tables are shared, and changing one frame's sites leaves the other's.
    #[test]
    fn site_tables_are_shared_and_copied_on_write() {
        let a = three_atoms();
        let mut b = three_atoms();
        assert!(!b.shares_sites_with(&a));
        b.share_sites_with(&a);
        assert!(b.shares_sites_with(&a));
        b.sites_mut()[0].element = "N".into();
        assert!(!b.shares_sites_with(&a));
        assert_eq!((a.element(0), b.element(0)), ("O", "N"));
    }

    #[test]
    fn test_new_frame() {
        let f = Frame::new();
        assert_eq!(f.n_atoms(), 0);
        assert_eq!(f.pbc, [false; 3]);
    }

    #[test]
    fn test_add_and_count() {
        let mut f = Frame::new();
        f.add_atom(Atom::new("Fe", Vector3::new(0.0, 0.0, 0.0)));
        f.add_atom(Atom::new("O",  Vector3::new(2.0, 0.0, 0.0)));
        f.add_atom(Atom::new("O",  Vector3::new(0.0, 2.0, 0.0)));
        assert_eq!(f.n_atoms(), 3);
        assert_eq!(f.count_element("O"), 2);
    }

    #[test]
    fn test_unique_elements_first_appearance() {
        let mut f = Frame::new();
        for e in ["O", "H", "O", "Fe", "H", "O"] {
            f.add_atom(Atom::new(e, Vector3::zeros()));
        }
        // 去重并保持首次出现顺序
        assert_eq!(f.unique_elements(), vec!["O", "H", "Fe"]);
        assert!(Frame::new().unique_elements().is_empty());
    }

    #[test]
    fn test_total_mass() {
        let mut f = Frame::new();
        f.add_atom(Atom::new("C", Vector3::new(0.0, 0.0, 0.0)));
        f.add_atom(Atom::new("C", Vector3::new(2.0, 0.0, 0.0)));
        assert!((f.total_mass().unwrap() - 2.0 * 12.011).abs() < 1e-2);
        // Review A-3: no 1 amu stand-in for an element with no mass
        f.add_atom(Atom::new("Xx", Vector3::new(4.0, 0.0, 0.0)));
        assert!(f.total_mass().is_err());
    }

    #[test]
    fn test_periodic_frame() {
        let cell = Cell::from_lengths_angles(10.0, 10.0, 10.0, 90.0, 90.0, 90.0).unwrap();
        let f = Frame::with_cell(cell, [true; 3]);
        assert_eq!(f.pbc, [true; 3]);
        assert!(f.cell.is_some());
    }

    #[test]
    fn test_wrap_all() {
        let cell = Cell::from_lengths_angles(10.0, 10.0, 10.0, 90.0, 90.0, 90.0).unwrap();
        let mut f = Frame::with_cell(cell, [true; 3]);
        f.add_atom(Atom::new("Fe", Vector3::new(11.0, -1.0, 5.0)));
        f.wrap_all();
        let pos = f.atom(0).position;
        assert!(pos.x >= 0.0 && pos.x < 10.0);
        assert!(pos.y >= 0.0 && pos.y < 10.0);
    }

    #[test]
    fn test_wrap_all_respects_pbc_per_axis_and_leaves_inside_atoms_untouched() {
        // 三斜，z 非周期（slab）
        let cell = Cell::from_lengths_angles(9.0, 11.0, 8.0, 80.0, 105.0, 70.0).unwrap();
        let mut f = Frame::with_cell(cell.clone(), [true, true, false]);
        let inside = cell.fractional_to_cartesian(Vector3::new(0.3, 0.7, 0.2)) + Vector3::new(1e-13, 0.0, 0.0);
        let at_zero = Vector3::new(0.0, 0.0, 0.0);
        let out = cell.fractional_to_cartesian(Vector3::new(1.25, -0.4, 1.6));
        for p in [inside, at_zero, out] { f.add_atom(Atom::new("Si", p)); }
        f.wrap_all();
        // 盒内原子逐位不动（不做分数往返）
        assert_eq!(f.atom(0).position, inside);
        assert_eq!(f.atom(1).position, at_zero);
        // 越界原子：x、y 折回，z 非周期保持 1.6
        let g = cell.cartesian_to_fractional(f.atom(2).position).unwrap();
        for (k, w) in [0.25, 0.6, 1.6].iter().enumerate() {
            assert!((g[k] - w).abs() < 1e-12, "第 {k} 轴分数坐标 {}，应为 {w}", g[k]);
        }
        // 位移恰为整数个晶格矢量
        let d = cell.cartesian_to_fractional(f.atom(2).position - out).unwrap();
        assert!((d - Vector3::new(-1.0, 1.0, 0.0)).norm() < 1e-12, "{d:?}");
    }
}
