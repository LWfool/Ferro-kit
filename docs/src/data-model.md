# Core Data Model

## Type Hierarchy

Every ferro API accepts and returns `Trajectory`, even for single-frame files.

```
Trajectory
  └── Vec<Frame>
        ├── Arc<Vec<Site>>      — what each atom is: element, label, mass, magmom
        │                         (one table shared by consecutive frames)
        ├── positions, charges  — per atom, per frame
        ├── Option<Cell>        — None = non-periodic
        ├── [bool; 3]           — pbc flags per axis
        └── Optional results    — energy, forces, stress, velocities,
                                  temperature, step
```

## Atoms: what an atom is, and where it is

A frame does not store a list of atom objects.  What stays the same from frame to frame — the
element, the site label, a mass override, the initial magnetic moment — is a `Site`, kept in one
table that consecutive frames of a system **share**.  What changes — positions, charges, forces,
velocities — is an array of the frame's own.  A frame therefore costs 24 bytes per atom for its
positions, not a whole atom record with two strings: reading a 200-frame, 2004-atom dump went from
80 MB to 19 MB.  A trajectory whose atoms change (GCMC, reactive MD) simply has frames with their own
site tables.

```rust
pub struct Site {
    pub element: String,
    pub label: Option<String>,   // e.g. "Fe1", "P_3"
    pub mass: Option<f64>,       // None → look up from element table
    pub magmom: Option<f64>,     // initial magnetic moment (DFT input)
}
```

Charges are per frame, not per site: a LAMMPS dump's `q` column and a Bader result both change from
frame to frame.

Code reads an atom as `frame.atom(i)` (an `AtomRef` with `element`, `position`, `label`, `mass`,
`magmom`, `charge`) or all of them as `frame.atoms()`; `frame.positions()` is the coordinate array
itself.  `Atom` is the owned record a frame is **built** from (`add_atom`, `set_atoms`).

The atom **index is implicit** (its position in the frame); no `index` field is stored to prevent
inconsistency.

## Frame

```rust
pub struct Frame {
    // private: sites, positions, charges, forces, velocities
    pub cell: Option<Cell>,              // None = non-periodic
    pub pbc: [bool; 3],
    pub energy: Option<f64>,             // eV
    pub stress: Option<Matrix3<f64>>,    // eV/Å³
    pub temperature: Option<f64>,        // K, instantaneous ionic temperature
    pub step: Option<i64>,               // MD step number, when the engine prints one
}
```

`pbc` records what the file says (`[false,false,false]` for a molecule, `[true,true,false]` for a
slab), but the analyses know only `[true,true,true]`.  A frame that has a cell but any `pbc` flag
`false` is an error in every analysis that measures distances — it is never measured as a bulk.  An
analysis that accepts non-periodic input (`msd`, `rotcorr`, `bondlife`, `vanhove`) wants such a frame
with **no** cell.

Forces (eV/Å) and velocities (Å/fs, the internal standard) are read with `forces()` /
`velocities()` and set with `set_forces` / `set_velocities`, which **refuse an array whose length is
not the atom count** — the per-atom arrays are private so their lengths cannot drift from the atoms.
`permuted(order)` reorders the atoms and moves every per-atom quantity with them.

The virial is not stored: `virial()` gives `stress × V` (eV, no sign change) and
`Cell::stress_from_virial` the other way, the one place the two are converted; a zero-volume cell
is an error in both directions.

A frame has no total charge or spin multiplicity: no file format ferro reads records them per
frame, and a job generator takes them as its own options (`ferro-py job --charge`).

`temperature` and `step` are filled by the readers in the table below and are `None` for
everything else (a POSCAR, a CIF). Those readers fill `step` whatever the run: a relaxation
read from an OUTCAR or a dump has its ionic step or timestep too. They live on the frame rather
than in arrays beside the trajectory because they are per-frame quantities:
`select` / `--stride` must carry them along, and a parallel array would shift out
of step with the frames without any error.

What fills them:

| reader | `temperature` | `step` |
|---|---|---|
| CP2K out | `MD\| Temperature [K]`, the instantaneous column | `MD\| Step number` |
| VASP OUTCAR | the value in `(temperature X K)` — despite the label it is the *ionic* temperature | ionic iteration |
| QE pw.x out (`md`, `vc-md`) | — | pw.x's own `Entering Dynamics` number minus 1, so the first step of a run is 0 and a restarted md goes on from where the last one stopped; `None` before the first number printed |
| LAMMPS dump | — | `ITEM: TIMESTEP` |
| vasprun.xml | **derived**: `T = 2·E_kin/(3N·k_B)` from `<i name="kinetic">`, because the format does not print it | — |
| extxyz | `Temperature=` when present (read only; the writer never emits it) | — |

### Sign of the stress

`stress` is always **positive = compression** (the sign CP2K / VASP / QE print), kept as a full 3×3 matrix (row = tensor row); a writer takes its nine numbers row by row.
The virial follows from it directly and **without a sign flip**: `virial = stress × V` (eV),
which is exactly what DeePMD, QUIP and GPUMD call `virial`.

**ASE is the opposite** (positive = tension), so ferro flips the sign at the boundary when reading or writing ASE-family formats:

| Format and key | What is in the file | What ferro does |
|---|---|---|
| extxyz `stress=` | eV/Å³, positive = tension | **sign flipped** on both read and write |
| extxyz `virial=` | eV, positive = compression | divided by `\|det(box)\|`, **no sign flip**; errors out when there is no `Lattice` |
| DeePMD `virial.npy` | eV, positive = compression | `stress × V`, no sign flip |
| VASP `in kB` line | kBar, positive = compression, Voigt order `XX YY ZZ XY YZ ZX` | unit conversion only, **no sign flip** |

When an extxyz frame carries both `stress=` and `virial=`, the two must agree (`virial ≈ stress × V`),
otherwise ferro errors out — it will not pick one for you.  The tensor must also be **symmetric**
(the extxyz specification requires it), and the **6-component Voigt form is rejected**: its component
order is not consistent across programs (the specification and ASE use `xx yy zz yz xz xy`, VASP's
`in kB` and GPUMD's `stress_*.out` use `xx yy zz xy yz zx`), and nothing in the file says which one wrote it.  Rewrite it as 9 numbers.

## Cell

```rust
pub struct Cell {
    pub matrix: Matrix3<f64>,  // row vectors a, b, c  [Å]
    pub origin: Vector3<f64>,  // box origin [Å]; 0 unless read from LAMMPS
}
```

`origin` is the corner of the box — LAMMPS's `xlo ylo zlo`, which need not be 0. The LAMMPS dump
and data readers fill it and their writers write it back, so a `convert` round trip keeps the
box where the atoms are. It is metadata only, like ASE's `celldisp`: fractional coordinates,
wrapping, the minimum image and every analysis ignore it. POSCAR, CIF, QE and CP2K input have no
place for it and start the cell at 0, so their writers give positions relative to it (the atoms
keep their place in the cell, the origin reads back as 0); the other formats neither read nor
write it. `make_supercell` and `add_vacuum` keep it; every other constructor sets it to 0.

| Method | Description |
|---|---|
| `from_lengths_angles(a,b,c,α,β,γ)` | Construct from lattice parameters |
| `lengths() -> [f64; 3]` | \|a\|, \|b\|, \|c\| |
| `angles() -> [f64; 3]` | α, β, γ in degrees |
| `volume() -> f64` | Cell volume [Å³] |
| `fractional_to_cartesian(f)` | f·M |
| `cartesian_to_fractional(c)` | c·M^{-1} |
| `wrap_position(c)` | Fold Cartesian position into the cell: fractional coordinates in [0, 1] (ignores `pbc` and `origin`) |
| `minimum_image(v)` | Apply minimum-image convention to vector v |

### Coordinate Conventions

The cell matrix stores row vectors:

$$\mathbf{M} = \begin{pmatrix} \mathbf{a} \\ \mathbf{b} \\ \mathbf{c} \end{pmatrix}$$

Fractional → Cartesian: $\mathbf{r} = \mathbf{f} \cdot \mathbf{M}$

Cartesian → Fractional: $\mathbf{f} = \mathbf{r} \cdot \mathbf{M}^{-1}$

For a triclinic cell:

$$\mathbf{M} = \begin{pmatrix}
a & 0 & 0 \\
b\cos\gamma & b\sin\gamma & 0 \\
c\cos\beta & c(\cos\alpha - \cos\beta\cos\gamma)/\sin\gamma & c\sqrt{1 - \cos^2\alpha - \cos^2\beta - \cos^2\gamma + 2\cos\alpha\cos\beta\cos\gamma}/\sin\gamma
\end{pmatrix}$$

## Trajectory

```rust
pub struct Trajectory {
    pub frames: Vec<Frame>,
    pub metadata: TrajectoryMetadata,
}

pub struct TrajectoryMetadata {
    pub title: Option<String>,    // the file's own title: a POSCAR / xyz comment, a CIF block name
    pub program: Option<String>,  // the program that wrote an output, e.g. "CP2K 2024.1 out"
}
```

Writers put back only the `title`: converting a CP2K log to xyz leaves the comment line empty rather
than calling the structure "CP2K 2024.1 out".

NPT trajectories (variable box per frame) are handled naturally: each `Frame` carries its own `Cell`.

## Element vs. Label

`Atom::element` is the **chemical element**; `Atom::label` is an optional **site type**.  They are stored
separately, so an atom can be selected by element or by site without having to choose one or the other:

```rust
Atom { element: "P".into(), label: Some("P_3".into()), .. }
```

The two groups of selection flags on the analysis commands are mutually exclusive: `-a/-b/-c` select by `element`, `-x/-y/-z` by `label`.

**An element is written in symbol case.**  The xyz / extxyz species column, the POSCAR element line,
the LAMMPS dump `element` column and DeePMD `type_map.raw` keep the element as written,
so `FE` next to `Fe` would be two elements; their leading letters must therefore be one capital and
lower case (`Fe`, `Ow`, `Fe1`, `O_b`), and `FE` / `fe` / `OW` are an error naming the expected
spelling.  The element is not looked up in the table here, so a label such as `Ow` is kept.  A dump's
`typelabel` column holds force-field types (`c3`, `CT`) and reads as written; DeePMD checks only the
types `type.raw` uses.  PDB, LAMMPS data, CP2K, QE and CIF bring their names into symbol case
themselves (`FE` reads as `Fe`).  The writers of xyz, extxyz, POSCAR, LAMMPS dump and DeePMD write
the leading letters in symbol case (`fe2` is written `Fe2`), so `fe` and `Fe` become one element.

### Label convention

A site label always has the form `<element>_<suffix>` and is split at the **first underscore**.  Further
underscores in the suffix do not matter (`Fe_site_A` still has element `Fe`) — this holds for labels from
any source, not only the ones `ferro net` writes.

| Label | Meaning |
|---|---|
| `P_0` … `P_4` | $Q^n$ network former; the number is the count of **same-element** connections n (P–O–P), see `network.md` |
| `Al_4` `Al_5` `Al_6` | non-Qn network former; the number is the **coordination number** |
| `O_f` | free ligand (bonded to no network former) |
| `O_n` | non-bridging ligand (bonded to one) |
| `O_b` | bridging ligand (bonded to two) |
| `O_t` | three-coordinate ligand (bonded to ≥3, tricluster) |
| `Zn`, `Na`… | modifier; bare element symbol, no role suffix |

### What fills `label`

| Source | Notes |
|---|---|
| LAMMPS dump reader | an `element` column (without one, a `typelabel` column) written as `P_3` is split into `element="P"` + `label="P_3"`; the mapping is reported once as a `FerroNote` |
| extxyz reader | its own `label:S:1` column |
| CIF / CP2K inp / QE reader | their own site names (`O1`, `Fe1`) — note these do **not** follow the `<element>_<suffix>` convention.  The CP2K and QE inputs fill it only when the kind / species name differs from the element, as their output readers do |
| CP2K single-point out reader | the `&KIND` name (from the `ATOMIC KIND INFORMATION` block), filled **only when it differs from the element**.  Several kinds per element is common practice (`Fe1`/`Fe2` carrying two magnetic-moment guesses), and substituted systems have been seen where the kind name is simply another element symbol — so `element` always takes the real element from the coordinate table, and the kind name goes into `label` only |
| `ferro net --export-traj` | the classification goes into `label`, `element` stays the element |

### What writes `label` out

**Only the LAMMPS dump writer folds `label` into the element column**, and only a label of the form
`<element>_<suffix>` (`P_3`, `O_b`; the dump reader splits it back apart, so the round trip is exact).
`Fe1`-style site names are not folded, and every other writer writes clean element symbols.  A dump
has just one name column to put a second name in; extxyz uses its own `label:S:1` column, lossless in both directions.

The fold has a guard: a label not of the form `<element>_…` is not folded: the atom is written by its
element, the label is dropped, and the write names those labels in a note.  A CIF `O1` folded in and
read back would be a non-existent element `O1`.
