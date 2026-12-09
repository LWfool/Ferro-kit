# Collecting AIMD Output

`ferro dataset collect` turns *ab initio* MD output into
[DeePMD-kit](https://docs.deepmodeling.com/projects/deepmd/) system
directories — the starting point for training a machine-learning potential.

```bash
ferro dataset collect -i 'run*/*.out' -o data      # -> data/run1.db/, data/run2.db/
ferro dataset collect -i 'md/*.out' -o sys         # -> sys/md.db/   (one directory in)
```

Five sources are read: **CP2K MD output**, **CP2K single-point output**
(`ENERGY` / `ENERGY_FORCE`), **VASP `OUTCAR`**, **VASP `vasprun.xml`** and
**Quantum ESPRESSO pw.x output** (`scf`, `md`, `vc-md`; see
[Quantum ESPRESSO output](#quantum-espresso-output)).

On a terminal the run shows one progress bar counting input files; redirected, it
shows nothing. A system written cleanly prints nothing at all. Whatever needs a look —
dropped frames, a note, a warning — is one line on stderr: on a terminal printed after
the bar is done, redirected as it comes, so a job killed at walltime leaves those of
the systems already written in its log. The inputs that went into no system are listed last.

### Which reader gets the file

By **content**, not by name. The first lines of the file carry an unambiguous
banner — `CP2K|`, `vasp.6.4.2`, `Program PWSCF`, or an `<?xml` declaration —
and naming cannot
be trusted to do this job: VASP writes `OUTCAR` with no extension at all,
people rename it to `run.outcar`, and `.out` is too generic to belong to any
one program. An unrecognised file is an error that names what *is* recognised.

CP2K writes **two completely different layouts** under that one banner, so a
second line decides between them: `GLOBAL| Run type`. `ENERGY` and
`ENERGY_FORCE` go to the single-point reader, anything else to the MD reader.
The two share no anchor and no block — see [Single-point
output](#single-point-output). A CP2K file with **no** run type line is an
error rather than a guess: a log truncated above that line would otherwise be
read as MD and fail with "no `MD| Step number` found", an error about the
wrong thing entirely.

### Saying the format yourself

`--format-in` overrides the banner:

```bash
ferro dataset collect -i 'sp/*.log' --format-in cp2k/sp
```

| value | reader |
|---|---|
| `cp2k/md` | CP2K MD output |
| `cp2k/sp` | CP2K single point (`ENERGY` / `ENERGY_FORCE`) |
| `vasp/outcar` | VASP `OUTCAR` |
| `vasp/xml` | VASP `vasprun.xml` |
| `qe/pw` | Quantum ESPRESSO pw.x output (`scf`, `md`, `vc-md`) |

VASP is two values rather than one `vasp/md`: the two files record the same
frames but [decide convergence differently](#cp2k-vs-vasp-what-differs), so
they drop a different number of them.

Reach for it when the banner cannot answer — a log that was trimmed from the
top, a layout ferro has not seen, a file whose head was rewritten by a job
scheduler. **The banner is still read**, for two things: a one-line `FerroNote`
when it disagrees with what you asked (silence would make a typo and a
deliberate override look identical), and the one-format-per-directory check
below, which has nothing else to compare once `--format-in` fixes every file to
the same value.

### Which CP2K releases

Two generations are implemented, differing in two blocks:

| | **2023 – 2024** | **2025 – 2026** |
|---|---|---|
| energy | `energy [a.u.]:` | `energy [hartree]` |
| forces | `ATOMIC FORCES in [a.u.]` | `FORCES\| Atomic forces [hartree/bohr]` |
| stress | `STRESS\| Analytical …` | same |
| coordinates, kind block, `CELL\|` | identical | identical |

**2025 – 2026 is read silently**; 2026 carried the 2025 layout forward
unchanged. **2024 and earlier gets a `FerroNote` line** naming its version and is
then read anyway — the note is a prompt to spot-check one frame, not a refusal.

Releases before 8.1 wrote `energy (a.u.):` in round brackets and a stress block
with no `STRESS|` prefix. Both are still handled — there is a real 6.1 output in
the test suite — but they are old enough to be out of consideration rather than
supported.

The unit is always read from the text, never from the version: `STRESS_UNIT` and
`FORCE_UNIT` are CP2K *input* keywords, so the same release can print bar or GPa,
Hartree/Bohr or eV/Å. Forces in `hartree/bohr` (`a.u.` before 2025) and
`eV/angstrom` are read; any other force unit is an error.

> **One format per directory.** A real VASP run directory holds `OUTCAR` *and*
> `vasprun.xml`, and they record the same frames. Since `collect` treats the
> files of one directory as segments of one run, feeding it both would
> concatenate the same frames twice and silently double the dataset — the
> composition matches and both files parse, so nothing else would look wrong.
> Mixing formats within one directory is refused; narrow `-i` to one of them.

### CP2K vs VASP: what differs

CP2K here is the MD path; the single-point one is described
[below](#single-point-output).

| | CP2K MD | VASP OUTCAR | vasprun.xml |
|---|---|---|---|
| energy | `ENERGY\| Total FORCE_EVAL` | `free  energy   TOTEN` | last `e_fr_energy` of the calculation |
| convergence | `SCF run converged` | VASP's own `EDIFF is reached` | inferred: SCF steps < `NELM` |
| species | element column of the xyz block | `VRHFIN` × `ions per type` | `<atominfo>` |
| restarts | `MD_INI` blocks | ionic step counter going backwards | not detected |

The two VASP paths do **not** use the same convergence rule, so the same run
can drop a different number of frames depending on which file you point at.
The rule that applied is named in the warning of every file that dropped frames,
rather than left for you to guess.

The stress from vasprun.xml is symmetrised, $(\sigma+\sigma^T)/2$. VASP 6.5.1
writes a slightly asymmetric 3×3 there (relative asymmetry up to about
$4\times10^{-5}$, i.e. a few meV in the virial of a 300-atom cell), while OUTCAR
prints only six components. Kept as written, the tensor would be exported as an
asymmetric `virial=` that extxyz readers, ferro's own included, reject. dpdata
keeps the nine numbers, so its `virial.npy` from vasprun.xml differs from
ferro's by that asymmetry; from OUTCAR the two agree.

`energy(sigma->0)` is deliberately *not* used: the forces VASP prints are the
derivatives of the free energy, so pairing them with the extrapolated energy
would give a model two halves of different functionals. dpdata makes the same
choice, which keeps datasets converted by either tool comparable.

An extxyz file is read for its `energy=` key only, as dpdata reads it; `free_energy=` is
ignored. ASE's VASP calculator writes `energy(sigma->0)` as `energy=` and `TOTEN` as
`free_energy=`, so an extxyz file written that way gives the extrapolated energy, not the
`TOTEN` the same run's OUTCAR gives.

## Parameters

| Flag | Description |
|---|---|
| `-i <FILE>...` | CP2K MD log / CP2K single-point output / VASP OUTCAR / vasprun.xml; globs are supported; PJM job logs `x<N>-<job>.<id>.out` are left out before grouping |
| `-o <DIR>` | output root directory, **optional**; without it the output lands next to each input directory |
| `--type <WHAT>` | `deepmd` (a DeePMD system) \| `inspect` (diagnostics only, no dataset) [deepmd] |
| `--format-in <FMT>` | read every input as this format instead of trusting its banner: `cp2k/md` \| `cp2k/sp` \| `vasp/outcar` \| `vasp/xml` \| `qe/pw` |
| `--mkdir` | create `-o` without asking (required when there is no terminal) |
| `--overwrite` | allow writing into an existing non-empty directory |

## What a CP2K MD run must print

The run log must be self-contained — coordinates, forces and the stress tensor
all going to `__STD_OUT__` rather than to sibling files:

```
&MOTION
  &PRINT
    &TRAJECTORY
      &EACH
        MD 1
      &END EACH
      FILENAME __STD_OUT__
    &END TRAJECTORY
    &FORCES
      FILENAME __STD_OUT__
    &END FORCES
    &CELL
      &EACH
        MD 1
      &END EACH
      FILENAME __STD_OUT__
    &END CELL
  &END PRINT
&END MOTION

&FORCE_EVAL
  STRESS_TENSOR ANALYTICAL
  &PRINT
    &STRESS_TENSOR
    &END STRESS_TENSOR
  &END PRINT
&END FORCE_EVAL
```

Each frame is read as: coordinate block, force block, then the cell line. Without
`&CELL` the frames are dropped and the warning counts them under **no cell line**;
so are lines whose last field (the volume) is not $|\det|$ of the nine
before it, which is how the `&STRESS` line in its place is told apart.
Do not send `&VELOCITIES` to `__STD_OUT__`: it is a third block of the same shape,
and since CP2K may print it before the forces, ferro cannot tell which block holds
the forces — such a file is refused rather than read with velocities as forces.

A restarted run whose logs were concatenated into one file is fine — restarts
are detected and the segments joined without a word, and CP2K does not reprint the
initial configuration on restart, so no duplicate frames arise. The `step` column of
`--type inspect` shows where a restart begins.

Restart segments left as **separate files in one directory** are also fine; see
[One system per directory](#one-system-per-directory).

## Single-point output

A batch of FP calculations — one `ENERGY_FORCE` run per structure — collects
the same way. Put the outputs of one composition in one directory and each file
contributes its frame:

```
scf/0001/  a.out  b.out  c.out     ->  scf/0001.db/   3 frames
scf/0002/  a.out  b.out            ->  scf/0002.db/   2 frames
```

Files within a directory are ordered by **name**, since a single point has no
step number to sort on.

Concatenating the outputs into one file also works — the frame anchor is the
`ENERGY| Total FORCE_EVAL` line, so N energies read as N frames. Keeping them
separate is still better: the warning then says which *file* a dropped frame
came from, and that is exactly what you want when three jobs out of two hundred
failed to converge.

### What a single point must print

Less than an MD run: no `&MOTION` block at all, because coordinates and forces
come from the tables CP2K prints at `MEDIUM` print level anyway.

```
&GLOBAL
  PRINT_LEVEL MEDIUM      ! LOW omits the coordinate table
  RUN_TYPE ENERGY_FORCE   ! ENERGY works too, but prints no forces
&END GLOBAL

&FORCE_EVAL
  STRESS_TENSOR ANALYTICAL    ! optional — no stress just means no virial
  &PRINT
    &FORCES
    &END FORCES
    &STRESS_TENSOR
    &END STRESS_TENSOR
  &END PRINT
&END FORCE_EVAL
```

`RUN_TYPE ENERGY` prints no forces, and a frame without forces cannot enter a
DeePMD system — `force.npy` is not optional there. Such frames are dropped and
counted, not written with zeros.

### Kind names

CP2K lets one element carry several *kinds* — `&KIND Fe1` and `&KIND Fe2` with
different magnetisation guesses, or a kind whose name is a different element
symbol entirely after a substitution. ferro keeps both readings:
[`Atom::element`](../data-model.md#atoms-what-an-atom-is-and-where-it-is) is the real element from the
coordinate table, [`Atom::label`](../data-model.md#element-vs-label) is the kind
name, filled only when the two differ.

`type_map.raw` is built from the **element**, so `Fe1` and `Fe2` become one
training type. That is the right default — a DeePMD model is parameterised per
element — but it does discard a distinction you made on purpose, so `collect`
notes the mapping once per system, against its AIMD directory, rather than leaving
you to find it:

```
run1: FerroNote: kind names kept as labels, type_map uses the element: Fe1 -> Fe (6)  Fe2 -> Fe (6)
```

> dpdata's CP2K plugin defaults the other way (`true_symbols=False` writes the
> *kind* names into `atom_names`), so a dataset built there and one built here
> can differ in their type map from the same output.

## Quantum ESPRESSO output

One reader takes pw.x output from `calculation = 'scf'`, `'md'` and `'vc-md'`;
a directory of scf outputs collects like CP2K single points, one frame per
file. Other Quantum ESPRESSO programs (GIPAW, `pp.x`, …) print the same kind
of banner and are refused by name. So are `relax` / `vc-relax` outputs, and a
file holding several runs (two `Program PWSCF` banners): split it, one run per
file.

Every ionic step opens with `Self-consistent Calculation`. A step's energy,
forces and stress follow inside it; its **structure does not**: step 0 uses the
cell and positions of the output header, every later step the
`CELL_PARAMETERS` / `ATOMIC_POSITIONS` cards printed at the end of the step
before. The cards printed after the last step describe a step that never ran
and are ignored, so an N-step run gives N frames.

**Forces.** With `verbosity = 'high'`, the total forces are followed by seven
component groups (non-local, ionic, local, core correction, Hubbard, SCF
correction, DFT-D3) in exactly the same layout. Only the first group after
`Forces acting on atoms` is read.

### What a pw.x run must print

```
&CONTROL
  tprnfor = .true.    ! forces: required (an scf prints none without it)
  tstress = .true.    ! optional, no stress just means no virial
/
```

md and vc-md print forces by themselves. A step without forces is dropped, as
in CP2K; a file that never prints them gives no frame, and the message says
`set tprnfor = .true.`.

### Units, precision and checks

Ry, Ry/bohr and Ry/bohr³ become eV, eV/Å and eV/Å³ with pw.x's own CODATA 2018
constants. The stress is read from the Ry/bohr³ columns (eight decimals), not
the kbar ones (two), and keeps pw.x's sign — positive = compression, so
`virial = stress × V` as for CP2K.

The header prints the cell and positions of step 0 with six and seven decimals
in units of `celldm(1)`: frame 0 is good to a few µÅ, later frames to the nine
or ten decimals of the cards.

Checked on five QE 7.5 runs (a 6-atom $AlPO_4$ cell; scf, spin-polarised scf,
an unconverged scf, 5-step md and 5-step vc-md):

- energy and forces agree with dpdata's `qe/pw/scf` to $10^{-10}$; its virial
  differs by $10^{-4}$ eV only because dpdata reads the kbar columns;
- every frame of md and vc-md agrees with ASE's `read_espresso_out` in cell,
  positions, forces and stress (sign flipped, as ASE stores tension positive)
  to $10^{-7}$. ASE's energies are $1.2 \times 10^{-6}$ low in relative terms:
  its reader converts with CODATA 2006, while pw.x 7.5 prints CODATA 2018 Ry.

## Output layout

One system directory per input **directory**, named `<name>.db`:

```
<outdir>/<name>.db/
├── type.raw          one 0-based integer per atom, indexing type_map.raw
├── type_map.raw      one element symbol per line, sorted by (Z, symbol)
└── set.000/
    ├── coord.npy     (nframes, natoms*3)   Å
    ├── box.npy       (nframes, 9)          Å, row-major lattice vectors
    ├── energy.npy    (nframes, 1)          eV
    ├── force.npy     (nframes, natoms*3)   eV/Å
    └── virial.npy    (nframes, 9)          eV
```

Every array on disk is **two-dimensional**: dpdata flattens with
`reshape([nframes, -1])` before saving, so the documented `nframes × natoms × 3`
is a logical shape, not the stored one. ferro follows the same convention, and
the files load unchanged with `numpy.load` or `dpdata.LabeledSystem`.

`<name>` is the path of the input directory **below the ancestor every input
shares**, kept nested rather than flattened with separators. A shared prefix
carries no distinguishing information by definition, so what is left after
stripping it is exactly what tells the systems apart:

| `-i` | products |
|---|---|
| `/data/md/*.out` (no `-o`) | `/data/md.db/` |
| `run*/*.out -o sets` | `sets/run1.db/`, `sets/run2.db/` |
| `/s/a/md/x.out /s/b/md/x.out -o sets` | `sets/a/md.db/`, `sets/b/md.db/` |
| `*.out -o sys`, run in `md/` (one directory) | `sys/md.db/` |
| `a/total.out b/md/total.out -o sets` | `sets/a.db/`, `sets/b/md.db/` |
| `md/x.out md/sub/y.out -o sets` | `sets/md.db/`, `sets/md/sub.db/` |
| `total.out run1/a.out -o sets`, run in `md/` | `sets/md.db/`, `sets/md/run1.db/` |

The file stem never enters the name — `total.out` and `PZA.out` in the same
directory produce the same system. With only one input directory the shared
ancestor is the whole path and nothing is left to strip, so the system is named
after its own directory: `-o` is the folder the systems go into, one or many.
With several, an input directory
that *is* the shared ancestor would get an empty name and land in `sets.db/`,
outside the `sets/` holding its siblings; the ancestor is taken one level up
instead, so every system keeps a name and all of them nest under `-o`. A bare
file name such as `total.out` belongs to the current directory.

`-o` is **optional**. Without it the system lands **beside** the AIMD directory
it came from, which keeps a collected dataset next to the run that produced it. Writing into an existing non-empty directory needs
`--overwrite`.

### The `.db` suffix

Every `collect` product carries `.db`, with or without `-o`. It marks raw
collected data — what came off the run, before any filtering.

It is deliberately **not** one of the split suffixes (`.train` / `.valid` /
`.test`): those say which part of a split a system is, `.db` says where it came
from. Keeping it out of that set matters, because the guard that refuses to
re-split a held-out `.valid` set reads the same list, and would otherwise refuse
`.db` inputs too.

`filter` and `merge` strip it before naming their own products, so a collected
`md.db` filters to `md.train`, not `md.db.train`. Two stacked suffixes would
also break `merge`'s shared-suffix check, which reads only the trailing segment.

## Inspecting a run instead of collecting it

`--type inspect` writes diagnostics and **no dataset**. The three files go into
a `ferro_inspect/` folder inside the AIMD directory itself, so each run keeps its
own diagnostics next to the output that produced them — CP2K logs are very often
all called `total.out` and are told apart only by their directory.

```
<AIMD dir>/ferro_inspect/
├── <dir>.lammpstrj   every frame, for viewing
├── <dir>.data        the LAST frame, to carry on from
└── <dir>_info.csv    one row per frame + a `#` summary header
```

The last frame rather than the first: frame 0 is the structure you fed CP2K, and
you already have it; the last one is what this run produced.

`_info.csv` is a normal ferro table — `pandas.read_csv(path, comment="#")`:

| column | meaning |
|---|---|
| `frame` | index within the collected system |
| `step` | the MD step number the engine printed (empty for vasprun.xml) |
| `temperature` | K; vasprun.xml does not print it, so it is back-calculated from the ionic kinetic energy, $T = 2E_\text{kin}/(3Nk_B)$, as the `#` header notes |
| `energy` | eV |
| `volume` | Å³, from `abs(det(cell))` |
| `density` | g/cm³ |
| `source` | which input file this frame came from |

`step` and `source` together are what make a restart seam visible. `collect`
deliberately does not de-duplicate the overlapping frames a restart produces, and
these two columns are how you see that overlap rather than silently doubling a
run.

The `#` header carries the run summary: atom count and composition, frame count,
the frame-0 cell, and mean ± sd for temperature and density. A quantity no frame
carries is left out of the header rather than reported as zero, and missing
values in the table render as **empty fields**, never `0`. An atom with no mass (an
element missing from the table, no mass in the file) leaves `density` empty, is reported
as a `FerroError`, and makes the exit code 1, as in `ferro info`; the three files are
still written.

`-o` is refused with `--type inspect`: it means "where the dataset goes", and
there is no dataset on this path. Silently ignoring it would send you looking for
a dataset in a directory that never received one.

The products land inside the AIMD directory (`ferro_inspect/`) or next to it
(`.db`), so a broad glob such as `-i 'data/**/*'` picks the previous run's
products up as inputs on a re-run. They carry no recognisable banner and fail
loudly — skipped, exit code 1 — rather than polluting anything, but a specific
pattern (`*.out`, `OUTCAR`) avoids the noise.

## One system per directory

The `.out` files sitting in one directory are the restart segments of one run,
so `collect` puts them back together into **one** system rather than one each.
That is the line between the two commands: `collect` reassembles the pieces of
**one** run, [`merge`](merge.md) combines **different** runs of the same
composition.

Files are ordered by their first step number (CP2K's `MD| Step number`, pw.x's `Entering
Dynamics` iteration, which a restarted md continues), and each keeps its own
internal order. A file with no step number (a pw.x restart killed before it printed
one) goes after the numbered ones. Sorting every frame globally would look more thorough, but a run
restarted without a checkpoint numbers its steps from zero again, and a global
sort would then interleave two real trajectories. The worst case here degrades
to "concatenate in file order", which is no worse than not sorting at all.

Overlapping frames are **not** removed. A restart re-runs at most the few steps
since the last checkpoint, and identical positions and velocities give identical
energies and forces, so the repeat neither biases nor dilutes the set. To check
that premise on a run, `--type inspect` writes the source file and step of every
frame (see [Inspecting a run](#inspecting-a-run-instead-of-collecting-it)); a clean
collect prints no step spans.

Two files with the same span, the same number of frames and the same first frame (energy
and positions) are one run collected twice (a copied or renamed log). Their frames are
still both kept, and a `FerroWarning` on the second names the first, so you can leave one
out. The span alone does not decide it: vasprun.xml steps are numbered by ferro from 1, and
an OUTCAR, a pw.x md or a CP2K run restarted without a checkpoint counts from the start
again, so two restarts of equal length share a span with different frames.

Two files of **different composition** in one directory are an error naming both
files, not a frame-dropping event: a `type.raw` is written once per directory, so
the atom sequence must match throughout. Putting two systems in one directory is
a mistake of the person, not a problem with the data, and the two call for
completely different responses.

A file that fails to parse is skipped, the rest still become a system, and the
skipped files are listed once, at the end of the run, each with its reason, under
`<N> input(s) skipped, NOT in any system`; the exit code is 1. `N` counts input
files: a directory whose only file is unusable is one failure, not two. The list
matters even when the system was written: the system directory looks perfectly
normal while holding fewer frames than you think.

### PJM job logs are left out

On clusters run by the PJM scheduler, `-i '*.out'` also matches the job's
stdout/stderr files, named `x0-<jobname>.<jobid>.out` and `x1-…`. They are
empty or hold scheduler messages, so each would be skipped as unreadable and
count towards exit code 1 — burying the files that are really broken. `collect`
therefore removes them **before** grouping and says so in one line:

```
ferro: FerroNote: excluded 2 PJM job log(s) matching x<N>-<job>.<id>.out
```

The match is strict: `x`, digits, `-`, a non-empty job name (which may itself
contain `.` and `-`), `.`, an all-digit job id, `.out`. A file of your own named
`x1-run.out` has no job id and is read as usual. A directory holding only PJM
logs forms no system, and if every input is a PJM log, `collect` stops before
reading anything. There is no switch to turn this off; rename a file that
happens to fit the pattern.

### float64, not float32

ferro writes `float64`, as dpdata's `deepmd/npy` writer does unless it is given
`prec=np.float32`. This directory is the head of the pipeline — `filter` and
`merge` read it back — and precision lost here cannot be recovered downstream.
Narrow to `float32`, if at all, at the step that feeds the training framework,
not before. The cost is a factor of two in disk: for a
2000-frame, 112-atom run, 11 MB instead of 5.5 MB.

### One set, never split

`collect` always writes a single `set.000`. Splitting into `set.000`,
`set.001`… exists to give `merge --mode shuffle` its boundaries; nothing is shuffled
at collection time, and splitting early only makes `filter` read many small
files.

## Units and signs

| Quantity | In CP2K output | Stored |
|---|---|---|
| energy | `ENERGY\| Total FORCE_EVAL ( QS ) energy [hartree]` | eV |
| force | xyz block, **no unit printed** → atomic units | eV/Å |
| stress | `STRESS\| Analytical stress tensor [bar]` (or `Numerical`) | eV/Å³ (→ virial in eV) |
| cell | the 12-field line after the force block | Å |

**Units are read from the text, not inferred from the version.** CP2K's
`STRESS_UNIT` is an *input* keyword, so one and the same binary can print bar,
GPa or atm. An unrecognised unit is an error — never a silent default. (dpdata
hard-codes GPa here; on a `bar` output that is wrong by five orders of
magnitude.) Forces in the MD xyz block are the one quantity printed with no unit
at all, and are taken as Hartree/Bohr; a single point's force table names its unit
and is read by it (see above).

**Sign**: the stress keeps the sign CP2K prints — *positive = compression* —
which is also the orientation DeePMD's virial uses, so `virial = stress × V`
with no flip. In ASE terms both equal `−V·σ_ASE`. VASP and Quantum ESPRESSO
print the same orientation as CP2K (ASE flips the sign when reading either).
GPUMD's `stress=` keyword, by contrast, uses the ASE convention and needs a
flip; its `virial=` keyword does not.

**The stress is the potential part only.** `MD| Pressure` additionally contains
the kinetic term and must not be used for a training set — it would bake kinetic
energy into the potential and give systematically wrong pressures at other
temperatures. For the reference run, frame 1:

$$P_\text{total} = \frac{2}{3}\frac{E_\text{kin}}{V} + \frac{1}{3}\mathrm{Tr}\,\sigma
= 14134 + 2345 = 16479\ \text{bar}$$

against `MD| Pressure = 16480.9 bar` — the 1.6 bar residual is rounding in the
printed values.

## Checked against dpdata

Compared number by number against [cp2kdata](https://github.com/robinzyb/cp2kdata) 0.7.4, the CP2K
support of [dpdata](https://github.com/deepmodeling/dpdata), and against dpdata's own VASP reader,
reading the same files (CP2K 2025.2):

| Input | Largest difference |
|---|---|
| CP2K single point, 457 atoms | energy 1.4e-15, forces 5.7e-12 relative (a digit of the Bohr constant, not parsing); cell and coordinates 0 |
| CP2K AIMD, 2000 frames × 112 atoms | energies, coordinates and forces 0; stress 1.2e-15 relative; no duplicate frames at a restart seam |
| VASP `OUTCAR` | energies, coordinates, forces and cells identical; virial trace agrees in sign and size |

Two things to know:

- **The initial configuration of a CP2K MD segment is not collected.** Frames are anchored on
  `MD| Step number`, and CP2K writes the starting structure before the first one (1 frame of 2001 in
  the reference run).
- **The cell is read at full precision**, from the line after the force block. cp2kdata takes
  `CELL| Vector`, which CP2K rounds to three decimals, so its volumes and virials carry a ~1e-4
  relative offset that ferro's do not.

## Dropped frames

Four kinds of frame are discarded. A file that dropped any is never silent: one
`FerroWarning` gives the counts of each kind and the convergence rule that applied.

| Reason | Why |
|---|---|
| SCF not converged | the forces are garbage; a gap is better than bad labels |
| incomplete block | a job killed mid-step leaves a truncated frame |
| composition changed | guards against block misalignment, see below |
| not finite | a `nan` / `inf` coordinate, e.g. the last step of a run that blew up |

For VASP a frame is also dropped when it has **no cell block of its own**. The
cell is never inherited from the previous frame: in a fixed-cell run the two are
identical so the bug would be invisible, and it would then produce silently
wrong data the first time someone ran a variable-cell job.

The composition check is not really about the system changing. The two xyz
blocks CP2K prints per step — coordinates then forces — are *byte-for-byte
indistinguishable*: same atom count, same `i = …, time = …, E = …` comment
line, same element column. Only their order tells them apart. If some warning
is printed inside a block, the element column stops holding element symbols and
the composition check catches it.

If a large fraction of frames is dropped, that is a signal about the run, not
about ferro — a 5000-frame trajectory reduced to 2000 usually means the SCF
settings need attention.

A `FerroWarning: … frame(s) print their blocks at a different offset than the first`
means extra output is interleaved between the blocks. Nothing was necessarily
lost — the scan is offset-independent — but it is worth checking a few frames by
hand.

## What is not done here

- **No filtering.** Removing frames by force/stress magnitude or by geometry is
  [`ferro dataset filter`](filter.md).
- **No cross-run merging or shuffling.** Combining datasets from *different*
  runs and resizing sets is [`ferro dataset merge`](merge.md). The files of one
  directory are a different case — they are one run, and `collect` reassembles
  them.
- **No extxyz / NEP output.** The pipeline's intermediate format is the DeePMD
  directory; GPUMD's `train.xyz` is an export at the end of the chain, not at
  the start.
- **No ML force-field OUTCARs.** A VASP run driven by its machine-learned force
  field prints `free  energy ML TOTEN` and `ML FORCE` instead, and its block
  layout differs by more than the names. Without a sample to check against,
  guessing would be worse than declining.
