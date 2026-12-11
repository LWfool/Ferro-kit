# Python Bindings

`ferro` ships first-class Python bindings (PyO3) covering the core workflow:
**read → transform → analyze**.  The pure-Rust crates have zero Python
awareness; the bindings live in the separate `ferro-python` crate, which is its
own Cargo workspace and is built with [maturin](https://www.maturin.rs/) rather
than `cargo build`.

## Install

The package is one wheel per platform (abi3: any CPython ≥ 3.11) with the Rust
code compiled in and nothing else to install, so it runs on an offline cluster.
GitHub Actions builds `manylinux2014` x86_64 (CentOS 7 and later) and macOS arm64
wheels on `v*` tags or a manual run (artifacts kept 7 days); download the artifact and

```bash
pip install --no-index ferro-*.whl      # `import ferro` and the ferro-py command
```

To build a wheel yourself, see the Installation page of the ferro manual (`ferro doc installation`).

The command-line side — `ferro-py job`, `conv`, `config`, `plot` — has its own pages:
run `ferro-py doc` for the list.

## Quick start

```python
import ferro

t = ferro.read("traj.lammpstrj", units="metal")   # -> Trajectory
print(len(t), t.n_atoms(), t.elements())

sc = ferro.supercell(t.subset([0]), 2, 2, 1)   # one structure: a trajectory is refused
ferro.write(sc, "POSCAR", format="vasp")

g = ferro.gr_pair(t, "P", "O", r_max=10.0, dr=0.02)   # dict[str, list[float]]
d = ferro.msd(t, dt=2.0, elements=["Li"])
```

## `Trajectory`

Returned by `ferro.read`; wraps the Rust `Trajectory` (single-frame files use
this type too).

| Method | Returns | Description |
|---|---|---|
| `n_frames()` | `int` | Number of frames |
| `n_atoms()` | `int \| None` | Atom count (None if empty) |
| `elements()` | `list[str]` | First-frame elements, first-appearance order |
| `positions(frame)` | `list[(float,float,float)]` | Cartesian coords [Å] |
| `symbols(frame)` | `list[str]` | Element symbols (matches `positions`) |
| `cell(frame)` | `list[list[float]] \| None` | 3×3 cell rows [Å]; None if non-periodic |
| `tail(n)` | `Trajectory` | New trajectory with the last `n` frames |
| `pbc(frame)` | `(bool,bool,bool)` | Periodicity along a, b, c |
| `energy(frame)` | `float \| None` | Total energy [eV]; None for structure files |
| `forces(frame)` | `list[(float,float,float)] \| None` | Forces [eV/Å], same order as `positions` |
| `stress(frame)` | `list[list[float]] \| None` | Stress tensor [eV/Å³], row-major, **positive = compression** (the sign CP2K, VASP and QE print) |
| `subset(indices)` | `Trajectory` | New trajectory with the given frames, in the given order |
| `frame_indices(start=None, end=None, stride=None, number=None)` | `list[int]` | The frame choice of `ferro convert`: 0-based, `end` inclusive, all frames by default |
| `len(t)` | `int` | = `n_frames()` |

Frame indices are 0-based; out-of-range raises `IndexError`.

## I/O

### `read(path, units=None, atom_style=None, type_map=None, format=None) -> Trajectory`

Without `format`, the format comes from the extension (any case); a `POSCAR` / `CONTCAR` prefix
counts only when the extension says nothing (`"POSCAR_left.cif"` is CIF); a name that says nothing
at all is read by its program banner; anything else is an error.  The same rules and table as
`ferro convert`:

| Extension / name | Format |
|---|---|
| `.xyz` / `.extxyz` | XYZ / extended XYZ; a `.xyz` holding extended XYZ is read as plain XYZ (cell and properties dropped), with a `FerroNote` naming `format="extxyz"` |
| `.pdb` / `.cif` | PDB / CIF |
| `.vasp` / `.poscar` / `.pos`, or `POSCAR*` / `CONTCAR*` when the extension says nothing | VASP |
| `.in` / `.qe` / `.qein` | Quantum ESPRESSO input |
| `.inp` / `.restart` | CP2K input / restart |
| `.lammpstrj` / `.dump` | LAMMPS dump; **`units` (`"real"` or `"metal"`) is required when it has velocity/force columns**, since a dump does not record its unit system — unless it carries `ITEM: UNITS` (`dump_modify units yes`), which is used and must agree with `units` |
| `.data` / `.lmp` / `.lammps` | LAMMPS data; **`atom_style` (`"atomic"`, `"charge"` or `"full"`) is required**, never guessed from the `Atoms` comment or the column count |
| `OUTCAR`, `vasprun.xml`, CP2K / pw.x `.out` | recognised by the program banner, read as `read_output` reads it (unconverged frames dropped) |
| a directory holding `type.raw` | DeePMD system |

`format` reads the file as that format whatever its name and content, with the names of
`ferro convert --format-in` (`"qe/in"`, `"vasp/outcar"`, `"lammps/dump"`, …; `ferro convert` lists
them): `ferro.read("pw.txt", format="qe/in")`.

What the reader noticed on the way — a dropped incomplete last frame, a dump's element column
split into element and site label, frames dropped from a program output — arrives as a Python
warning of category `ferro.FerroWarning` (may be wrong) or `ferro.FerroNote` (worth knowing), both
subclasses of `UserWarning`; filter or capture them with the `warnings` module, nothing is printed.
The text starts with the path and, when there is one, the line (`traj.pdb:57: last MODEL (frame 2) has
no ENDMDL; kept`), so the same message from two files is two warnings; the instance also carries
`source`, `line` (an int or `None`) and `detail` (the message alone).

A dump without an `element` or `typelabel` column reads its atoms as `X1`, `X2`, …; `type_map={1: "Zr", 2: "O"}`
names them, exactly as `--type-map` on the command line.  A type missing from the map, an
unknown symbol, or `type_map` on anything but a dump is an error.

### `write(traj, path, format=None, units=None, drop_partial=False)`

Writes in `format`, an extension as for `ferro convert --format-out` (case and a leading dot do not
matter): `xyz`, `extxyz`, `pdb`, `cif`, `vasp`/`poscar`/`pos` (POSCAR format),
`data`/`lmp`/`lammps`, `lammpstrj`/`dump`.  Given, `format` wins over whatever `path` says
(`"b.cif"` with `format="vasp"` is a POSCAR).  Without it the format comes from `path`: the extension
first, then a `POSCAR` / `CONTCAR` prefix for a name whose extension says nothing (`"POSCAR_x.cif"` is
CIF, `"POSCAR"` a POSCAR); a path that names no writable format is an error — no program banner here,
unlike `read`.  QE (`in`/`qe`/`qein`) and CP2K (`inp`/`restart`) inputs,
the program outputs and DeePMD directories are read-only.  Writing velocities or forces to a dump requires `units`.

`xyz`, `extxyz`, `pdb` and the dump hold a whole trajectory in one file. CIF, POSCAR and
LAMMPS data hold one structure: a trajectory of several frames is written one file per frame,
numbered by frame — `conf.cif` gives `conf_0000.cif`, `conf_0001.cif`, …,
and `POSCAR` gives `POSCAR_0000`, … (indices padded to at least four digits).
`xyz` stores no cell: a frame with a periodic cell written to it gets a `FerroNote` that the
cell is dropped.
`cif`, `vasp`, `pdb` and `data` store a cell but no `pbc` and read back periodic along all
three axes: a frame that is not (a slab, a molecule in a box) gets a `FerroNote` when written to
them; `extxyz` and the dump keep `pbc`. A 1 × 1 × 1 Å cubic cell written to `pdb` is
`CRYST1 1 1 1 90 90 90`, which reads back as no cell: a frame with one gets its own `FerroNote`, whatever its
`pbc`.

A charge or magnetic-moment column that only some atoms of a frame carry (a structure merged
from a charged and an uncharged one) is an error: the missing values are never written as 0.
`drop_partial=True` leaves the column out instead; LAMMPS data, whose charge column every atom
must have, then writes every charge as 0.

### `read_output(path) -> (Trajectory, dict)`

Reads a calculation output — VASP `OUTCAR` / `vasprun.xml`, CP2K single-point or MD output, pw.x output —
recognised by its content, as `ferro dataset collect` does.  Frames carry energy, forces and
stress.  Frames that were dropped (SCF not converged, incomplete) are not in the trajectory; the
dict counts them (`scf_failed`, `incomplete`, `no_cell`, …) next to `format`, `steps` (the
number of steps the file claims), `kept` and `version`.  `version_note` says why the program
version deserves a second look (`None` when it does not), `step_range` is the `(first, last)`
step number the file claims, and `layout_drift` / `restarts` are CP2K's block-layout drift and
in-place restart counts.

### `write_table(path, columns, meta=[])`

Writes a CSV in the layout of every other ferro product: `# `-prefixed `meta` lines, a header,
the data; NaN becomes an empty field.  `columns` is a list of `(name, values)`, each column all
numbers or all strings, all of the same length.  A column of booleans (Python's or numpy's) is
refused rather than written as 1 / 0.

### Building blocks for input generation

These return text for a calculation input; atoms are written in the order they are in, so call
`sort_atoms` first to get the (Z, symbol) order that `ferro convert` writes.

| Function | Description |
|---|---|
| `sort_atoms(traj)` | Per frame, atoms in (Z, symbol) order → new `Trajectory` |
| `poscar_string(traj, frame=0, comment="ferro")` | POSCAR text of one frame; positions relative to the cell origin |
| `qe_structure_cards(traj, pseudos, frame=0)` | pw.x `ATOMIC_SPECIES` / `CELL_PARAMETERS` / `ATOMIC_POSITIONS` as `[(card name, text)]`, each text from the card's first line; `pseudos` maps every element to a pseudopotential file name.  Positions are relative to the cell origin.  A frame without a cell is an error |
| `cp2k_structure_sections(traj, frame=0)` | CP2K `&CELL` + `&COORD`, coordinates relative to the cell origin (CP2K's cell starts at 0); a frame without a cell is an error |
| `parse_qe_input_parts(text)` | pw.x input → `([(namelist, [(key, raw value)])], cards text)`; the same parser `read` uses.  An array's values come as one value joined by `, ` (`celldm = 10.26 1.0` → `10.26, 1.0`), a null one left empty (`10.26, , 1.633`) |
| `write_namelists(namelists)` | The inverse: namelists back to text |
| `interplanar_spacings(cell)` | `(d_a, d_b, d_c)` [Å] of a cell given as rows a, b, c: the spacing of the lattice planes normal to each reciprocal vector, `1 / \|b_i\|` with 2π not included.  The k-point mesh of `ferro-py job` is ⌈2π / (d_i · kspacing)⌉.  A singular cell is an error |
| `EV_ANG3_TO_KBAR` | 1 eV/Å³ in kbar (1602.176634, CODATA 2018), the constant ferro's own pressure columns use |
| `ANG2_FS_TO_CM2_S` | 1 Å²/fs in cm²/s (0.1), the factor of ferro's diffusion coefficients |

## Structure operations

| Function | Description |
|---|---|
| `supercell(traj, nx, ny, nz)` | Supercell of a one-frame `traj` → one-frame `Trajectory`.  More frames is a `ValueError` (take one with `.subset([i])`); more than $10^8$ atoms is a `FerroError` |
| `add_vacuum_layer(traj, axis, thickness)` | One-frame `traj` only, as `supercell`. Add vacuum along the `"x"`/`"y"`/`"z"` lattice vector; `thickness` is the **perpendicular** gap (a tilted axis is lengthened by thickness / cos θ, as in ASE).  Atoms are not moved or centred.  A singular cell (c = 0 for a 2D material) or a non-finite thickness is an error |
| `merge(a, b, axis, gap)` | Stack two one-frame trajectories along `axis` (one of several frames is an error: take a frame with `subset([i])` first): neither is strained, both are centred in the interface plane, `gap` is measured along the interface normal (as in `add_vacuum`), and is put above `b` as well when `a` is periodic along `axis` (`b`'s top faces `a`'s periodic image there); the interfaces must be parallel. Atoms are folded into their own cell first; one outside it along a non-periodic axis is an error |
| `build_box(components, density, min_dist=1.5, relax_steps=500, seed=666)` | Pack `[(name or formula, count), ...]` at random into a cubic box of `density` g/cm³ → one-frame `Trajectory`; the same seed gives the same box.  Atoms are placed one by one, not as whole molecules.  Pairs still closer than `min_dist` after `relax_steps` are an error.  Same as `ferro build box`, see `ferro doc build box` |

## Analysis

Analysis functions return `dict[str, list[float]]` (no NumPy dependency) with a fixed
key order, so `pd.DataFrame(d)` gets the same columns every run: the abscissa first
(`"r"` or `"time"`), then the curves in the order listed below; `gr_all` gives each pair's
`_gr` and `_cn` together, pairs in the column order of `ferro traj gr` (by atomic number, then
symbol, of the centre and then the neighbour: `O-O`, `O-Ca`, `Ca-O`, `Ca-Ca`).

### `gr_pair(traj, a, b, by="element", r_max=10.005, dr=0.002, r_min=0.001)`
### `gr_all(traj, by="element", r_max=10.005, dr=0.002, r_min=0.001)`

Radial distribution function and coordination number.  `gr_pair` computes one
named pair, `gr_all` every ordered pair in a single pass.  The defaults are those of
`ferro traj gr` (`--r-max 10.005`, `--dr 0.002`, `--r-min 0.001`), so the two give the same
grid; as on the CLI, `r_max` is clamped to the minimum-image bound of the box (half the
smallest **interplanar spacing**, not the shortest cell vector — the two differ for
non-orthogonal cells).

`by="element"` groups on `Atom::element`, `by="label"` on `Atom::label`.

Returned keys:

- `"r"` — bin-centre radii [Å]
- `"<A>-<B>_gr"` — partial g(r); symmetric, `A-B` equals `B-A`
- `"<A>-<B>_cn"` — directed cumulative CN(A→B)

`gr_all` gives $n^2$ ordered pairs for n types.  There is **no total**: an unweighted
total is the degenerate `f_i ≡ 1` case and corresponds to no experimental probe.

```python
g = ferro.gr_pair(t, "P", "O", r_max=8.0, dr=0.05)
import matplotlib.pyplot as plt
plt.plot(g["r"], g["P-O_gr"])

# group by site label (labelled trajectory)
g = ferro.gr_pair(t, "P_3", "O_b", by="label", r_max=5.0)
```

### `msd(traj, dt, max_lag=None, elements=None)`

Mean squared displacement: every lag averaged over all time origins (FFT), periodic systems unwrapped
with the TOR scheme.  `dt` is the time between stored frames in fs (MD timestep × dump interval) and
is required, as `--dt` is on the command line: a guessed default rescales the whole time axis
silently.  A trajectory that carries step numbers must be evenly spaced with no repeated frames,
otherwise a `FerroError` names the offending pair.  `max_lag` in frames, default half the trajectory.  Details in
[MSD](../analysis/msd.md).

Returned keys: `"time"` [fs], `"msd"` (total), `"msd_x"`, `"msd_y"`, `"msd_z"` (Cartesian components,
which add up to the total).

There is no diffusion coefficient: the binding has no `--fit-range`, so it fits nothing. Fit the
returned curve yourself, or run `ferro traj msd --fit-range` and read $D$ from the `[inputs]` block
of its csv (`ferro.plot.msd` draws the fitted line from it).

```python
d = ferro.msd(t, dt=2.0, elements=["Li"])
```

## Errors

What ferro reports is raised as `ferro.FerroError`, with the whole message: its Rust
libraries (a file that cannot be read, a missing cell, a bad `units=` value, frames that are
not evenly spaced) and its own Python modules (`ferro.plot`: a column missing from a csv,
a `labels.csv` that hides every row).  It is a subclass of `RuntimeError`, so code written as `except RuntimeError`
still catches it; `except ferro.FerroError` catches ferro's errors without Python's own.

The line between the two is where the value is checked. A value the binding itself reads
(`by=`, a frame index) raises Python's usual class; a value it passes on to the Rust library
(`axis=`, `units=`, a cutoff) is refused there and raises `FerroError`, whatever kind of
mistake it is. So a misspelt `axis="w"` is a `FerroError`, a misspelt `by="lbl"` a `ValueError`.
The binding's own argument errors are:

| Exception | When |
|---|---|
| `IndexError` | a frame number past the end of the trajectory, or negative (frames are numbered from 0; `-1` is not the last frame) |
| `OverflowError` | a frame number outside the 64-bit range; a negative count or bound to `tail` / `frame_indices` |
| `ValueError` | `by=` other than `"element"` / `"label"`; `supercell` / `add_vacuum_layer` / `merge` of a trajectory that does not hold exactly one frame |
| `KeyError` | `gr_pair` asked for a pair the trajectory does not hold |
