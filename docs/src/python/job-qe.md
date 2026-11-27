# ferro-py job: Quantum ESPRESSO

```bash
ferro-py job -s qe -t sp   -i POSCAR -o sp/
ferro-py job -s qe -t opt  -i 'cifs/*.cif' --vary-cell --template my_relax.in -o relax/
ferro-py job -s qe -t aimd -i POSCAR --temperature 1000 --timestep 1 -o md/
```

Each job directory holds one `pw.in` for `pw.x`. What is common to the three
programs — templates, charge and multiplicity, frames, the output layout — is in
`ferro-py doc job`.

The header comment of the template is not copied into `pw.in` (it is written for
whoever edits the template), and neither are comments inside the namelists;
comments between the cards are kept.

## Pseudopotentials

ferro-py reads every `*.upf` file in `[qe] pseudo_dir` (`ferro-py doc config`)
and takes from each file's `PP_HEADER` (UPF v1 or v2) the element, the number of
valence electrons and the suggested cutoffs. Then, per element:

- the file named in `[qe.pseudos]`, if any;
- otherwise the one file of that element in the directory;
- several files and no `[qe.pseudos]` entry is an error listing them; none is an
  error too.

The functional is the one of the UPF files: the template does not set
`input_dft`. `pseudo_dir` is written into `&CONTROL` as an absolute path.

## What is written

| Where | Key / card | When | Value |
|---|---|---|---|
| `&CONTROL` | `pseudo_dir` | always | `[qe] pseudo_dir` |
| `&SYSTEM` | `nat`, `ntyp` | always | from the structure |
| `&SYSTEM` | `ibrav` | always | 0; `celldm(1..6)`, `A`, `B`, `C`, `cosAB`, `cosAC`, `cosBC` are removed |
| `&SYSTEM` | `ecutwfc`, `ecutrho` | the template does not set it | the largest suggestion among the UPF files, each key on its own; `ecutrho` at least 4 × `ecutwfc`, and 4 × `ecutwfc` when no UPF suggests one; in a `ferro-py conv` scan of `ecutwfc`, `ecutrho` follows it at a fixed dual instead |
| `&SYSTEM` | `tot_charge` | always | `--charge` |
| `&SYSTEM` | `nspin`, `tot_magnetization` | multiplicity above 1 | 2, multiplicity − 1 |
| `&SYSTEM` | `tot_magnetization` | `--multiplicity 1` given and the template has `nspin = 2` | 0 |
| `&SYSTEM` | `tot_magnetization` | multiplicity 1, `--multiplicity` not given, and the template sets it | removed, with a note naming the old value: it belongs to the system the template was tested on |
| cards | `ATOMIC_SPECIES` | always | element, mass, UPF file |
| `&SYSTEM`, `&IONS`, `&RISM` | species-indexed keys (`starting_magnetization(i)`, …) | the template sets them | renumbered to the species order written (see below) |
| cards | `CELL_PARAMETERS {angstrom}` | always | the cell |
| cards | `ATOMIC_POSITIONS {angstrom}` | always | Cartesian positions |
| cards | `K_POINTS automatic` | `--kspacing`, or the template has no `K_POINTS` | `N1 N2 N3  0 0 0` (Γ-centred) |
| `&CONTROL` | `calculation` | `opt --vary-cell` | `'vc-relax'` |
| `&CELL` | `cell_dynamics`, `press_conv_thr` | `opt --vary-cell` and the template has no `&CELL` | `'bfgs'`, 0.5 kbar |
| `&IONS` | `tempw` | `aimd --temperature` | K |
| `&CONTROL` | `nstep` | `aimd --steps` | steps |
| `&CONTROL` | `dt` | `aimd --timestep` | fs ÷ 0.0483776865 (the Rydberg atomic time unit of QE's `constants.f90`: 1 fs = 20.6707) |

A result with `nspin = 2` but neither `tot_magnetization` nor any
`starting_magnetization(i)` is refused (unless `occupations = 'from_input'`): pw.x
stops on it with "some starting_magnetization MUST be set" (`PW/src/input.f90`).
Give `--multiplicity` (1 fixes the moment at 0), or set `starting_magnetization`
in the template.

The species are written one per element, sorted by atomic number, so keys that
count the species of `ATOMIC_SPECIES` are renumbered: `starting_charge`,
`starting_magnetization`, `Hubbard_occ`, `Hubbard_beta`, `starting_ns_eigenvalue`,
`angle1`, `angle2`, `london_c6`, `london_rvdw` in `&SYSTEM`, `nhgrp` and `fnhscl` in
`&IONS`, and `solute_lj`, `solute_epsilon` and `solute_sigma` in `&RISM` (pw.x 7.5).
ferro-py reads the old order from the template's own `ATOMIC_SPECIES` card, whose
labels it reads case-insensitively as pw.x does (`zn` is Zn). For
example, `starting_magnetization(1)` with `Zn` as the first species of the card
becomes `starting_magnetization(3)` when O, P and Zn are written. Left as written,
the moment would fall on O. A note lists the keys whose index changed. The generation is refused when:

- the template has such a key but no `ATOMIC_SPECIES` card;
- the indexed species is a label that is not an element symbol, such as `Fe1` /
  `Fe2` for two magnetic sublattices: ferro-py writes one species per element;
- the index is past the end of the card, or the subscripts are not whole numbers
  in the documented count;
- one key gives several species at once (`angle1(1) = 0, 90`, `2*0.5`, or no index);
- two keys become the same entry (`starting_magnetization(1)` and `(01)`).

A key for an element this structure does not have (Fe in the card of an Fe-free
glass) is removed with a note. An element missing from the template's card keeps
pw.x's defaults for these keys, and a note names it. The `HUBBARD` card names species by label and is kept as
written.

The cell always comes from `CELL_PARAMETERS`, which is why `ibrav` is forced to
0: with any other `ibrav`, pw.x builds the cell from `celldm` and ignores the
card, so a template with `ibrav = 2` would silently compute a different cell.

A `K_POINTS` card written in the template (`gamma`, an explicit list, a shifted
mesh) is kept unless `--kspacing` is given.

With multiplicity 1, `nspin` stays as the template has it. A template with
`nspin = 2` and no `--multiplicity` keeps the magnetisation free (an
antiferromagnet, say); an explicit `--multiplicity 1` fixes it at 0.

## Cutoffs: test `ecutwfc`

A template without `ecutwfc` / `ecutrho` gets the largest value suggested in the
UPF headers, and the job prints which. The suggestion is a starting point, not a
converged value:

- **`ecutwfc` must be tested** for your system;
- `ecutrho` converges easily; the largest UPF suggestion is normally enough.

The charge density $\lvert\psi\rvert^2$ needs 4 × `ecutwfc`. When `ecutrho` comes
from the UPF headers and their suggestion is below 4 × `ecutwfc`, the job writes
4 × `ecutwfc` (pw.x's own default when `ecutrho` is not given) and says so; the
same when no UPF header suggests an `ecutrho` at all. An
`ecutrho` written in the template is kept: below 4 × `ecutwfc` the job prints a
note (pw.x only warns), at or below `ecutwfc` it is an error (pw.x stops).

Test `ecutwfc` with `ferro-py conv -s qe --scan ecutwfc=…` (`ferro-py doc conv`)
and write the tested values into your template. In that scan the UPF suggestions
are not used: a template without `ecutrho` gets 4 × `ecutwfc` when every UPF is
norm-conserving and 8 × `ecutwfc` otherwise, so each step moves both cutoffs by
the same factor.

**`opt --vary-cell` (vc-relax) needs `ecutwfc` in the template**; without it the
job is an error. The cell relaxes with a fixed set of plane waves, so too low a
cutoff gives Pulay stress and a cell that comes out too small; the UPF suggestion
is not a tested value. `ecutrho` may still be left out and is filled in as above.

## MD

`aimd` is **NVT only**: `vc-md` has no thermostat, so `--ensemble npt_i|npt_f`
is an error (it is a CP2K option). The built-in template uses `verlet` with the
stochastic velocity-rescaling thermostat (`ion_temperature = 'svr'`,
`nraise = 150`) and `nosym = .true.`.

`nosym` is required for MD: the thermostat's random velocities break the
symmetry of the initial structure, and pw.x stops at the second step
(`checkallsym: some of the original symmetry operations not satisfied`). Keep it
in your own aimd template.

`nraise` counts **steps**, not fs: 150 steps are 150 fs at the template's 1 fs
time step, and become 300 fs with `--timestep 2`. Adjust `nraise` in the template
when you change the time step and want the same thermostat time constant.

## `--fine-grid`

Ignored, with a note: pw.x has no separate fine grid — the dense grid follows
`ecutrho`.

## The built-in templates

All three: `ibrav = 0`, D3(BJ) two-body only (`vdw_corr = 'dft-d3'`, `dftd3_version = 4`,
`dftd3_threebody = .false.`: pw.x adds the three-body term by default, VASP `IVDW = 12` and
CP2K `DFTD3(BJ)` do not),
`tstress` and `tprnfor` on, `outdir = './tmp/'`, `disk_io = 'low'`,
`diagonalization = 'david'`, `electron_maxstep = 200`, no cutoffs (taken from the
UPF files, see above).

| Task | Specific settings |
|---|---|
| `sp` | `calculation = 'scf'`, `conv_thr = 1e-10` |
| `opt` | `calculation = 'relax'` (`'vc-relax'` with `--vary-cell`), `nstep = 200`, `etot_conv_thr = 1e-4`, `forc_conv_thr = 1e-3`, `ion_dynamics = 'bfgs'`, `conv_thr = 1e-10` |
| `aimd` | `calculation = 'md'`, `nstep = 2000`, `dt = 20.67` (1 fs), `ion_dynamics = 'verlet'`, `ion_temperature = 'svr'`, `tempw = 300`, `nraise = 150`, `nosym = .true.`, `conv_thr = 1e-8` |

No parallel settings are written: they belong on the `pw.x` command line
(`-nk`, `-nd`, …) of your job script.
