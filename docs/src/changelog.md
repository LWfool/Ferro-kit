# Changelog

What changed for *you* — the command lines you have to edit, the products you
have to regenerate. The reasoning behind each decision lives in the development notes,
not here.

Versions from `v0.3.0` onwards are listed. Anything produced by `0.2.x` or
earlier is incompatible with today's ferro in file names, column structure and
command line alike; regenerate it rather than migrating it.

---

## Unreleased

### `ferro build box`: a component is a formula

- **Edit your command lines:** `-c` (and ferro-py `build_box`) takes a chemical formula only:
  `-c H2O:100`, not `-c water:100`. The table of 25 solvent names is gone; its masses were the
  formula sums, and its `thf` took the formula `ThF` (thorium fluoride) for tetrahydrofuran,
  $C_4H_8O$. A box built from a formula the table knew (`H2O`) may differ in the last bit of its
  side, and so in every position, from one built before with the same seed.

### Options without an input: exit code 2

- **Check your scripts:** a command given options but no input (`ferro traj gr --dr 0.1`,
  `ferro net --P-O=2.3`, `ferro convert -o out`) is clap's usage error, "the following required
  arguments were not provided: --input", with exit code 2; it was exit code 1 and ferro's own
  message. The command typed alone still prints its page, and `-h` its short table, whose usage
  line now shows `--input <FILE>...` as required.
- `ferro traj` / `map` / `build` / `dataset` alone list their commands with the one-line
  descriptions `-h` shows (`P(θ)`, `Å³` rather than `P(theta)`, `A^3`); they kept a copy of their
  own, which had drifted.

### Renamed: `--r-cut` is `--rcut`

- **Edit your command lines:** `ferro traj rotcorr --r-cut` is `--rcut`, and `ferro traj angle
  --r-cut-ab` / `--r-cut-bc` are `--rcut-ab` / `--rcut-bc`; the old names are an error (clap
  suggests the new one). File headers read `# rcut`, `# rcut_ab`, `# rcut_bc`.

### Renamed: ferro-py `frame_index=` is `frame=`

- **Edit your scripts:** `poscar_string`, `qe_structure_cards` and `cp2k_structure_sections`
  take the frame number as `frame=`, like `Trajectory`'s accessors; `frame_index=` is a
  TypeError. Positional calls are unchanged.

### Input format: the extension first, nothing guessed from the content

- **Edit your command lines:** a `.xyz` holding extended XYZ (ASE, GPUMD's `train.xyz`, ferro's own
  `dataset --type nep|extxyz`) is read as plain XYZ: atoms and positions only, the cell, energy, forces
  and every other column dropped, with a note. Give `--format-in extxyz` (Python `format="extxyz"`),
  or name the file `.extxyz`. It used to be recognised by its line 2.
- The extension comes before a `POSCAR` / `CONTCAR` prefix: `POSCAR_left.cif` is read as a CIF,
  `POSCAR.data` as a LAMMPS data file (it needs `--atom-style`). The prefix decides only a name whose
  extension says nothing (`POSCAR`, `CONTCAR_relaxed`, `POSCAR.0001`). The `--format-in` hint the
  error of a misread `POSCAR_*.cif` carried is gone with the misreading.
- `ferro dataset filter` / `merge --type extxyz` write `<name>.extxyz`, not `<name>.xyz`, so ferro
  reads its own product back whole. `--type nep` keeps `.xyz`, GPUMD's name; read it back with
  `--format-in extxyz`.
- Unchanged: `--format-in` wins over everything; an `OUTCAR`, `vasprun.xml` or `.out` is recognised by
  its program banner; a directory holding `type.raw` is a DeePMD system; any other name is an error.

### ferro-py `write`: `format` may be left out

- `write(traj, path, format=None)`: without `format` the format comes from `path`, the extension
  first, then a `POSCAR` / `CONTCAR` prefix for a name whose extension says nothing
  (`ferro.write(t, "POSCAR_x.cif")` writes a CIF); a path naming no writable format is an error
  (`OUTCAR` and `.out` are read by their banner, never written). Given, `format` still wins over
  the path. `ferro convert` still requires `--format-out`: its `-o` is a directory.

### Output that changed

- `ferro dataset collect` shows one progress bar over the input files on a terminal and prints
  nothing for a system written cleanly: the per-system report (step spans, `kept, 0 dropped`,
  `--type inspect`'s `->` lines) is gone. Dropped frames are one `FerroWarning` per file with the
  counts and the convergence rule; that, the kind-name mapping (now a `FerroNote` on stderr) and
  every other note and warning come after the bar (redirected, as they come), with the skipped
  inputs listed last. The step
  span of every frame is in `--type inspect`'s `_info.csv`.
- `ferro dataset merge --mode shuffle --dir-suffix EXT` names its set with `EXT` as given, as
  `--mode by-source` and the screen line do: `--dir-suffix .foo` used to write `<name>.foo.train`,
  and `--dir-suffix .db` `<name>.train`.
- `ferro-py job` and `ferro-py conv` refuse a job directory that already holds files they do not
  write (an earlier run's `OUTCAR` or `pw.out`; dotfiles such as `.DS_Store` aside), or a file where a
  job directory goes, before writing anything; they used to write the new
  inputs beside it, and `conv analyze` read the old output as the new result.
- A closed stdout or stderr (`ferro info x.xyz | head -1`, `ferro traj gr ... 2>&1 | head`) no longer
  stops the run with a panic and exit code 101 before the products are written: the rest of the
  screen output is lost, the products are written, the exit code is as usual. So does a terminal
  hung up under a run left going after its ssh session closed (Unix). Any other write error on the screen
  (a full disk under `> info.txt`) still stops the run.
- `--<Former>-<Ligand>=auto` (`ferro net`) and bare `--al6` (`dataset filter`) take the lowest point
  between the first and the second peak of g(r), the second starting where g is back at 1. They used
  to take the lowest point within 3 Å of the peak: while g was still falling that was the last bin
  searched (silently when g there was below 0.5), and a lower point past a real trough won over it.
  **A g(r) that never comes back to 1 is now an error**: give the cutoff as a number. On the test
  systems the cutoffs are unchanged.
- Every LAMMPS dump write (`convert`, `build`, `net --export-traj`, `dataset collect`, ferro-py
  `write`) names, in a note, the site labels it drops: those not of the form `<element>_<suffix>`
  (a CIF `O1`), which the dump writes by element; past five, the rest are counted. Only `ferro net`
  used to say anything, and only how many: its count note is gone.
- Writing a frame that is not periodic along all three axes (a slab, a molecule in a box) to POSCAR,
  CIF, PDB or LAMMPS data gives a note: they store no `pbc` and read back periodic along all three.
  `dataset collect` gives it too for the `.data` it writes, and a dump label note for its
  `.lammpstrj`. A slab written to XYZ is pointed at extxyz alone, no longer at POSCAR. A frame
  with a 1 × 1 × 1 Å cubic cell written to PDB, periodic or not, gets a note that it reads back with no cell
  (`CRYST1 1 1 1 90 90 90` is the placeholder for none).
- `ferro build merge` (and ferro-py `merge`) puts `--gap` above B as well when A is periodic along
  `--axis`: B's top used to touch A's periodic image (0.12 Å seen). The merged cell is one gap
  taller than before; a non-periodic axis keeps one gap.
- `ferro dataset filter --ratio` and `merge --ratio` draw each system's split from `--seed`
  mixed with the system's path under `-o` (without `.db` / `.train`), so systems of equal frame
  count, nested ones of one name included, no longer get the same frame numbers in valid / test. **A split made before this changes with the same `--seed`**; keep the
  old split files rather than regenerating them if they must stay the same.
- Integer columns are written as integers: `frame` / `step` of `ferro dataset inspect`'s
  `_info.csv`, `count` of `ferro traj angle`, `n_bonds` / `formed` / `broken` of the `bondlife`
  events table (`465` where they wrote `4.6500000000e2`); an empty field still means missing.
- A `nan` / `inf` coordinate is refused, naming the frame and atom (both 0-based), as such a
  cell is; LAMMPS and QE inputs used to read it. A program output (OUTCAR, vasprun.xml, CP2K,
  pw.x) instead drops that frame and counts it as **not finite**, beside the unconverged ones,
  in `ferro dataset collect`'s report and the `not_finite` key of ferro-py's `read_output` stats.
- LAMMPS data / dump output keeps a tilt of exactly half the edge: a hexagonal cell stays
  $\gamma = 120^\circ$ where it was written as the same lattice with $\gamma = 60^\circ$.
- POSCAR, QE input and CP2K `&COORD` written by ferro (`ferro convert`, `ferro-py job`,
  `poscar_string`, `qe_structure_cards`, `cp2k_structure_sections`) give positions relative to the
  cell origin: a structure read from a LAMMPS dump / data with a nonzero `lo` lands inside the cell,
  which these programs start at 0, and the three agree. Coordinates of a structure whose origin is
  0 are unchanged.
- LAMMPS dump output has a `mass` column when any atom carries an explicit mass (an isotope),
  so `.dump` to `.dump` keeps it; it was dropped.  Reading a dump, a `mass` value equal to the
  element's own mass is no explicit mass (as for QE input), so such a column no longer adds a
  `masses` column to `.extxyz` output.
- A QE `ATOMIC_SPECIES` mass or a LAMMPS dump `mass` value that is `NaN` / `inf` is an error; it was
  read as the element's table mass. The QE and LAMMPS data writers refuse such a mass, and one
  element's masses spread over more than $10^{-6}$ amu even when each is that close to the first.
- `ferro doc`: a link to another manual page prints its text only, without the `.md` path.
- `ferro dataset filter`: the report header also names `range`, `stride` (or `number`), `ratio`
  with its seed, and the output `type`, so a filtering can be repeated from its report.
- The numeric data columns of every csv / table product carry 11 significant digits (`{:.10e}`,
  `2.5000000000e-1` where they wrote `2.500000e-1`); the format is otherwise unchanged and an empty
  field still means missing. The `#` header and the `[inputs]` block keep their own short formats. Seven digits left an AIMD energy of $10^4$–$10^5$ eV in `_info.csv` with
  0.01–0.1 eV resolution.
- The `[inputs]` block keeps at least four significant digits for values between $10^{-3}$ and 1
  (`0.001234` where it wrote `0.0012`); larger values keep their four decimals. A `msd` slope or
  intercept in that range had one or two digits left, and the `ferro-py plot msd` fit line drawn
  from them was off by up to 5 %. D was not affected (it is printed in scientific notation).
- `ferro traj bondlife`: the integral lifetimes `tau_int_integral` / `tau_cont_integral` are the
  integral up to the last lag with a value, and the new `[inputs]` column `integral_to` gives
  that lag [frames]. When the longest lags had no origin with the bond, both
  integrals used to be empty.
- `ferro traj gr -a X -b Y`: an input without that pair is skipped and named (exit code 1), the
  others are written, as `angle` does; the whole batch used to stop with no product and no file name.
- `ferro net --X-Y=auto` and `ferro dataset filter --al6`: the first peak is the maximum of the
  0.10 Å moving average of g(r), where it was the first maximum after g(r) passed 1. A single-bin
  spike from an isolated short contact no longer passes for the shell and pulls the cutoff in
  front of it. The printed peak position and height come from the moving average, so they move by
  a bin or so; on the test trajectories every cutoff and every table is unchanged.
- `ferro dataset filter -o`: a system whose frames are all dropped, or whose product cannot be
  written, keeps its statistics in the report with the reason in `status` (exit code 1 as
  before; `frames_out` is empty when the write failed); its row used to be emptied, though a
  read-only run showed the same numbers.
- `ferro info` and the `ferro net` tables list elements by atomic number, as every other command
  does: `O, Al, P` where they said `Al, O, P`.
- `ferro net` tables write counts and site numbers (`count`, `qn`, `m_*`, `cn`, `qn_a`, `cn_a`,
  `qn_b`, `cn_b`, `n_formers`) as integers, `465` where they wrote `4.650000e2`, as the manual and
  the `dataset` tables do.
- `ferro net` table headers and the label help describe `qn` as homonuclear connections (P–O–P
  for a P) and `m_*` as heteronuclear ones, the manual's terms; the `coordination` header said `qn`
  counted bridging ligands, which is `mean_n_bo`.
- xyz and CIF files carry 10 decimals (coordinates; for CIF also the cell lengths and angles),
  as the other formats do, so a conversion no longer rounds to 1e-6 Å.
- `ferro dataset filter` report headers write `Ang` (`f_max = 20 eV/Ang`), as every other file
  header; terminal messages and errors write `Å`. Library errors lose their `Validation error:` /
  `Parse error:` prefix: `ferro: FerroError: <message>`.
- `--al6 abc` and `--dims 0 ...` are usage errors from the command line parser (exit code 2).
- `ferro convert`, `info` and `bader` take one input file, and `build merge` two: given more (as
  `-i *.lammpstrj` becomes once the shell expands it) they report a `FerroError` naming every file
  and showing how to loop over them, where they used to stop at clap's "unexpected argument".
- Python `ferro.gr_pair` / `ferro.gr_all` default to `r_max=10.005`, clamped to the box, as
  `ferro traj gr`: on a box past 20 Å they used to run to the minimum-image bound instead.

### `ferro build`: one input, one structure

- **Edit your scripts:** `ferro build supercell` / `vacuum`, and Python's `ferro.supercell` /
  `ferro.add_vacuum_layer`, take one structure. An input of several frames is an error, as it already
  was for `merge`; take the frame you want first with `ferro convert --start K --end K`, or
  `.subset([i])` in Python. They used to work every frame of a trajectory.
- **Edit your scripts:** `ferro build supercell` / `vacuum` take one input file, as `convert` does
  (`merge` takes two). `-i 'cifs/*.cif'` and several files are an error before anything is read;
  loop in the shell instead: `for f in cifs/*.cif; do ferro build supercell -i "$f" ...; done`.
  They used to run as a batch, skipping a failed input with exit code 1; a failure is now the
  run's error. The printed line loses its `[1/1] <input>` header.

### `ferro map`: the selection is part of the product name

- **Edit your scripts:** `map density` / `velocity` / `force` / `radius` products carry the `--elements`
  selection, sorted, before the input name, and `all` without one: `density_traj.cube` becomes
  `density_all_traj.cube`, and `--elements Li` gives `density_Li_traj.cube`. `map sdf` products carry
  `Q<n>`: `sdf_P3_prod.cube` becomes `sdf_P3_Q3_prod.cube`. A rerun with another selection used to
  overwrite the previous cube silently.

### Input format by name: `--format-in`; `--format` becomes `--format-out`

- **Edit your command lines:** `ferro convert` and `ferro build` take `--format-out EXT` where they took
  `--format EXT`, and `ferro dataset collect` takes `--format-in FMT` where it took `--format FMT`.
  The old `--format` is an error.
- `--format-in FMT` on every command that reads a structure file, and `format=` on Python's
  `ferro.read`, read the input as FMT whatever its name and content. The names are
  `program/kind`, as `collect` already used: `qe/in`, `qe/pw`, `vasp/poscar`, `vasp/outcar`,
  `vasp/xml`, `cp2k/inp`, `cp2k/restart`, `cp2k/md`, `cp2k/sp`, `lammps/data`, `lammps/dump`,
  `deepmd/npy`, and `xyz`, `extxyz`, `pdb`, `cif`. `ferro convert` lists them in its format table.
- A QE input named `.qein` is recognised, as `.in` and `.qe` are.
- `ferro-py job` and `ferro-py conv` take `--format-in FMT` too, with the same names.

### Code review fixes (2026-12-10)

- `ferro build box` with a formula not in the compound database (`Ca3(PO4)2`) gives the same box
  for the same `--seed` on every run; its molar mass could differ in the last bit from run to run,
  and with it every position. A box built that way before may differ from today's with the same seed.
- `ferro dataset merge --mode by-source` refuses an `x.valid` / `x.test` left in `-o` by an earlier
  split beside the `x.train` it writes, whatever `--overwrite` says, as `--mode shuffle` does: they
  held frames of the new train.
- An argument that is not UTF-8 (a Latin-1 file name on Linux) is an input like any other: it used
  to stop ferro with a panic and exit code 101.
- Writing a cube file (every `ferro map` command) reports an error of its last write (a full disk);
  it used to leave a truncated file with exit code 0.
- CP2K MD output: a stress block cut short is an incomplete step whatever follows it; the
  coordinate row of an yttrium atom (`Y ...`) was read as its missing third row.
- A VASP OUTCAR concatenated after an interrupted run: the step after the half-written step at
  the splice is read; it could lose its first lines to the cut block and be dropped as unconverged.
- `ferro traj rotcorr --vector bond` with centre and neighbour of one element (`-c O -n O`) counts
  each bond once: `units` in `[inputs]` was twice the number of bonds. The curve is unchanged.
- ferro-py `gr_pair`, `gr_all` and `msd` return their keys in one fixed order (`gr_all`: pairs in
  the column order of `ferro traj gr`), so `pd.DataFrame(...)` gets the same columns every run.
- ferro-py `read`, `write`, `read_output` and `write_table` take a `pathlib.Path` (any
  `os.PathLike`); they took `str` only.
- ferro-py `Trajectory` belongs to the `ferro` module (`type(t).__module__ == "ferro"`); it was
  `builtins`.
- CP2K MD output: a frame whose force block lists the atoms in another order than its coordinate
  block is dropped as a composition mismatch; compared sorted, it passed and each force went to
  another atom.
- CP2K input: the refusal of `FORCE_EVAL_ORDER` starts `parsing <path>:`, as the reader's other
  errors do.
- `--ncore 0` is a usage error (exit code 2); it ran on every core. `--last-n 0` says
  ``expects a whole number >= 1, got `0` ``.
- LAMMPS dump: a line with both a wrongly cased element and a number that does not parse reports
  the number.
- ferro-py `read_output`'s stats dict lists its keys by meaning (`format`, `version`,
  `version_note`, `step_range`, `steps`, `kept`, then the drops); they were alphabetical.
- `ferro build supercell --min-atoms N` on a frame without atoms is an error; it returned the
  frame as if N were met. `ferro doc` keeps table borders aligned in a narrow terminal when a code
  span has punctuation glued to it.
- LAMMPS dump: a triclinic header (`xy xz yz`) whose bounds line lacks its tilt is an error; the
  tilt was taken as 0.
- PDB: a `MODEL` with no `ENDMDL` before the next `MODEL`, a `CRYST1` or the end of the file is
  its own frame, kept with a warning when its atom count matches the frame before, dropped as cut
  otherwise; its atoms used to merge into the next model.
- QE input: a namelist closed right after its name (`&ELECTRONS/`) is an empty namelist.
- DeePMD: an empty `set.*` no longer decides that the system has no box.
- VASP OUTCAR: a run appended with other species, or a header whose VRHFIN lines do not make whole
  species lists, is an error; the later run's frames took the first run's elements.
- CIF: a `;` text field keeps the rest of its opening line (`;P 21/c`); it read as empty.
- XYZ / extended XYZ: an integer species or `Z` past 255 or negative is "no element has atomic
  number ..."; in a species column it passed as an element of that name, and a wide `Z` in the
  last field of the last line silently dropped the frame.
- CP2K output: a `GLOBAL| Run type` line cut before its value names no run type.
- Extended XYZ: a run killed inside its last comment line drops that frame, as for a cut atom
  line; it failed the whole file. A bad field before the last one of the file's last line is an
  error, not a cut frame.
- Extended XYZ: `Properties` columns and comment-line keys ferro does not read (`REF_forces`,
  `REF_energy`, `weight`, a `force` column beside `forces`, every frame's `config_type` after the first) are
  named in one note; they were dropped without a word.
- An XDATCAR of more than one frame read with `--format-in vasp/poscar` (ferro-py `read(...,
  format="vasp/poscar")`) is an error saying it is an XDATCAR (one frame still reads, as VASP takes
  it); one with a header per frame kept only its first frame with exit code 0,
  and a fixed-cell one was refused for a "velocity block in direct coordinates".
- POSCAR: `Selective dynamics` holding atoms fixed reads with a warning counting them; ferro keeps no
  T/F flags, and a structure written from the frame (`ferro build`, `ferro-py job`) frees them. It
  was said nowhere.
- Writers: a frame without a cell is written to a LAMMPS dump as `ff ff ff`; the CP2K and QE
  writers refuse a singular or non-finite cell; a title or POSCAR comment holding a line break is
  refused before the file is created (XYZ, POSCAR, LAMMPS data, PDB); a LAMMPS dump refuses an
  atom name that is not one word; CIF treats an empty label as no label; PDB refuses a coordinate
  whose formatted field is wider than 8 columns (`-999.9995`, NaN).
- `ferro traj msd`: the diffusion fit works on a very fine time axis (`--dt 1e-9`); it called it
  degenerate. `ferro traj bondlife --r-break inf` is an error, "must be finite and >= r-bond".
- `ferro net`: the minimum-image bound is checked only for the cutoffs of element pairs present in
  the input; a cutoff for an absent element failed the input.
- `ferro dataset` frame table: a singular cell (zero or coplanar) leaves the density empty; it
  was inf or a huge number counted in the summary.
- `ferro dataset collect`: two input directories that land in one system (`foo/` and `foo.db/`,
  or names differing only in case) are an error before anything is read; with `--overwrite` the
  later one replaced the earlier.
- `ferro-py job` (VASP): a template `ENCUT` or `KSPACING` that is not a positive number is an
  error; `ENCUT = 0` or a tiny ENCUT hung, `KSPACING = 0` raised `ZeroDivisionError`, a negative
  or infinite `KSPACING` gave a 1 x 1 x 1 mesh. ferro-py `write_table` names a `str` or iterator
  column: "give a list, tuple or array of values".
- Less memory, the same output: `ferro map density` / `velocity` / `force` / `radius` hold one
  grid fewer (`velocity` / `force` peak two grids, was three); `ferro traj msd` / `vanhove` no
  longer hold an unwrapped copy of every selected atom's coordinates (peak about halved for all
  atoms); `ferro net --export-traj`
  labels each frame as it is classified (peak about halved); `ferro traj bondlife` keeps the
  distinct candidate pairs, not every frame's; the DeePMD writer (`ferro dataset`) builds one
  array of one set at a time; multi-frame readers (LAMMPS dump, CP2K, QE, OUTCAR, vasprun,
  DeePMD) share the previous frame's atom table instead of building one per frame.
- Rust library: ferro-structure's `apply_type_labels` is `ferro_core::Frame::set_labels`, taking
  the labels by value; `ferro_analysis::calc_network_typed` hands each frame and its types to a
  callback and returns only the `NetworkResult`; `ferro_io::write_numbered` takes its numbers as
  `Option<&[usize]>`, `None` numbering the files by position. `ferro_io::ReadOptionMisfit` names a read
  option that does not fit the format (a type map off a LAMMPS dump, a LAMMPS data file without
  its atom style). `ferro_io::read_lammps_dump`, `read_qe_out`, `write_lammps_data`,
  `write_lammps_dump` and `dump_name` are no longer exported: read with `read_as(path,
  Format::LammpsDump, &opts)` / `read_aimd_as(path, AimdFormat::QeOut)`, write with `write`.
- `ferro info` reads an XYZ, extended XYZ or LAMMPS dump trajectory frame by frame and holds two
  frames, whatever the length of the file (5003 atoms × 400 frames: peak memory 59 MB → 7 MB); the
  output is unchanged. Rust library: `ferro_io::read_each(path, format, &opts, |k, frame| ...)`
  hands each frame to a callback, with the checks and type map of `read_as`, and returns a
  `ReadEach` (frame count, metadata, notices).
- `ferro traj gr` and `sq` read their input frame by frame too, holding a few frames per thread
  rather than the trajectory (5003 atoms × 400 frames: peak memory 73 MB → 27 MB, and 27 MB at
  800 frames, where it was 128 MB); the products are unchanged to the bit. Two cases read the file
  twice: `--last-n`, which counts the frames first, and an NPT box that shrinks below the first
  frame's minimum-image bound when that bound clamps `r_max`. A reader's note on an input
  that then fails, such as "a .xyz is read as plain XYZ", may come as part of the error instead.
  Rust library: `ferro_analysis::GrAccumulator` sums a g(r) chunk by chunk (`new`, `push`,
  `shrunk_to`, `finish`); `calc_gr` is unchanged.
- `ferro traj angle` reads frame by frame as well (same 400 frames: 73 MB → 17 MB); the products
  are unchanged to the bit. A label that holds a `-` or a frame without a cell is reported when
  its frame is read, so a file with both reports whichever comes first. Rust library:
  `ferro_analysis::AngleAccumulator` (`new`, `push`, `finish`); `calc_angle` is unchanged.
- `ferro net` reads frame by frame as well (same 400 frames: 85 MB → 42 MB, and 42 MB at 800
  frames); the products are unchanged to the bit. An `auto` cutoff reads the file once for its
  g(r) and once more for the network. `--export-traj` still holds the labelled frames until it
  writes them (327 MB for these 400 frames, 375 MB before). Rust library:
  `ferro_analysis::NetworkAccumulator` (`new`, `push`, `finish`); `shell_cutoffs` locates the
  first shells on a g(r) computed with `SHELL_GR_PARAMS`, what `first_shell_cutoffs` does in one call.
- `ferro map density`, `velocity`, `force` and `radius` read frame by frame as well (same 400
  frames: density 70 MB → 20 MB, radius 60 MB → 11 MB; the grid itself is still held); the cube
  files are unchanged to the bit. `map sdf` still reads its input whole. Rust library:
  `ferro_analysis::CubeDensityAccumulator` and `CubeRadiusAccumulator` (`new`, `push`, `finish`).
- `ferro traj msd`, `vacf`, `vanhove`, `rotcorr` and `bondlife` read frame by frame as well and
  keep, of every frame, only the atoms they analyse (`--elements`, or `--center` and `--neighbor`)
  with their positions, and the velocities for `vacf`; forces, charges and labels are not held.
  These analyses follow each atom over the whole run, so the kept series grows with the frame
  count. Same 400 frames, with velocities in the file: msd 114 MB → 64 MB for all atoms and 25 MB
  for `--elements Zn`, vanhove (Zn) 114 MB → 25 MB, rotcorr (P–O) 128 MB → 64 MB, bondlife (Zn–O)
  132 MB → 76 MB, vacf (Zn) 114 MB → 35 MB; vacf over all atoms stays at 115 MB. A format that is
  read whole anyway (OUTCAR, vasprun, QE, CP2K, DeePMD…) is analysed whole, as before, with the
  same peak: its trajectory is in memory regardless. The products and messages, and which error comes first when an input has
  several, are unchanged to the bit. Rust library: `ferro_analysis::TrackedFrames` (`new`, `push`,
  `finish`) collects such a trajectory; `ferro_core::Frame::check_same_atoms_as` is
  `Trajectory::check_same_atoms` for one frame. `calc_msd` and the others are unchanged.
- `ferro net --export-traj` no longer holds the labelled frames: each frame's types are kept as
  numbers, and once the statistics succeed the input is read again and the labelled trajectory
  written frame by frame (same 400 frames: 362 MB → 49 MB, 44 MB without the export; 1.6 s →
  2.0 s for the second read). The files, notes and refusals are unchanged to the bit; a refused
  export still leaves no file. Frames a running simulation appends to the input between the two
  reads are left out of the export, as the statistics never saw them; an input that lost frames
  or changed in between (another step, other elements) fails the input with a message and leaves
  no file. Rust library: `ferro_io::WritePlan` (`new`, `see`, `open`) and
  `FrameWriter` (`write`, `finish`) write a LAMMPS dump or extxyz one frame at a time, every frame
  seen first so the refusals and notes are those of `write_numbered`; a frame more or fewer than
  seen is an error.
- Building ferro (and ferro-py) needs Rust 1.100 or newer; it needed 1.89. The code is edition 2024.

### Code review fixes (2026-11-22)

- `ferro traj bondlife`: `c_int` is tail-corrected as in `gmx hbond -ac`,
  $(C_I - C_\infty)/(1 - C_\infty)$ with $C_\infty$ the mean over the second half of the lag axis.
  The uncorrected function, which levels off above 0 and whose integral grew with `--max-lag`,
  is the new column `c_int_raw`; `[inputs]` gains `c_int_tail` ($C_\infty$), and `tau_int_*` are
  now taken from the corrected `c_int`. **Regenerate** bondlife results: `tau_int_integral` used
  to be too large by roughly $C_\infty \times$ `max_lag`. A tail that has not levelled off (spread
  above $10^{-3}$) is a warning; when no bond decorrelates, or the second half of the lag axis has
  fewer than 4 lags with a value, `c_int` and `tau_int_*` are empty, with a warning. In a glass, `c_int` now relaxes within a few frames: `tau_int_*` then time the flicker at
  the threshold, not the bonds.
- The element table runs to Cf (it stopped at Rn), as far as the scattering tables go.
  `ferro traj sq` read Pu, Np, Cm, Pa, Fr and Cf through their first letter and weighted
  $PuO_2$ as $PO_2$, with exit code 0; regenerate S(q) of systems with elements past Rn. Th, Pa
  and U now have their standard atomic weights (they used to be an error where a mass is
  needed), the other elements past Rn the mass number of their longest-lived isotope; these
  elements also sort by their own atomic number in partial column order and DeePMD `type_map`.
- LAMMPS data: a Masses mass shared by two elements (Cm and Bk at 247) is an error asking for
  the element in a comment; a comment word that spells an element past Rn (`# am`) counts only
  when the mass is that element's, otherwise the mass decides, with a warning. PDB: a two-letter
  atom name still names an element only up to Rn (`PA` is a phosphorus).
- `ferro convert`: on a case-insensitive file system (macOS, Windows), `-i T.EXTXYZ -o .
  --format-out extxyz` wrote over its own input, since `T.extxyz` and `T.EXTXYZ` are one file
  there; it is now refused as `input and output paths are identical`, like `-o .` for
  `-i T.extxyz`. A product overwriting an existing file spelt in another case is now reported
  as overwritten.
- DeePMD: a `nopbc` system whose `box.npy` is all zeros (how dpdata writes a cluster) reads as
  having no cell. It used to read as a zero-matrix cell: `info` printed NaN, `convert` refused a
  singular cell and extxyz wrote `Lattice="0 0 0 ..."`. Written back, it has `nopbc` and no
  `box.npy`. The zero box has to hold for every frame of the system or none; an all-zero box
  without `nopbc` is an error. A `virial.npy` next to it is dropped with a warning when all
  zeros, and an error otherwise, as there is no volume to divide by.
- **An element out of symbol case is an error** in xyz, extxyz, POSCAR / CONTCAR, LAMMPS dump and
  DeePMD `type_map.raw`: `FE`, `fe` and `OW` used to read as elements of their own, so `FE` and
  `Fe` were two elements and `info` did not say so. A file that read before may now be refused;
  write `Fe`. Labels in symbol case (`Ow`, `Fe1`, `O_b`) read as before, and so does a dump's
  `typelabel` column (force-field types such as `c3`). DeePMD checks only the types `type.raw` uses,
  and names dpdata's `TYPE_0` placeholder. The writers of these formats write the element in symbol
  case (`fe` as `Fe`), so ferro reads back what it writes.
- `ferro dataset filter -o` / `merge`: a DeePMD system whose `set.*` directories differ in a label
  (a `virial.npy` in `set.000` but not in `set.001`) is refused as it is read, naming it; `filter`
  used to filter it first and fail at the write, `merge` to let it through to the writer when it
  was alone in its group. A read-only `filter` still reads it, and its note says on how many
  frames the label is missing.
- `ferro build supercell --dry-run` checks a `--format-out` that is given.
- Clearer errors: a CP2K input that takes its cell or coordinates from another file
  (`CELL_FILE_NAME`, `COORD_FILE_NAME`) names it; LAMMPS data with type labels says they are not
  supported; `traj rotcorr` with a `--neighbor` element not in the frame says so (it said the
  bonds cancel); `build box` shows a non-ASCII character of the formula whole; ferro-py
  `elements=[]` is refused as an empty list. In the Rust library, a `TypeParams` naming an
  element both as a former and as a modifier is an error.
- A right angle gives exact zeros in a cell built from lengths and angles: POSCAR / CIF of a
  cubic cell no longer carry off-diagonal terms such as `3.7e-13`.
- CIF output takes the box origin (a LAMMPS `xlo ylo zlo`) off the positions, as POSCAR, QE and
  CP2K input already did; a dump with a non-zero origin used to give fractional coordinates
  shifted by it.
- One file per frame (`convert` to POSCAR, CIF, LAMMPS data): when a frame is refused, the files
  of an earlier run with the same names are kept; they used to be deleted with this run's.
- `ferro traj msd`: the `fit` header line gives the window as given (`[0.125, 0.9]`, not
  `[0.12, 0.90]`), so it can be copied into a rerun.
- `ferro dataset collect` without `-o` refuses a run directory already named `*.db`, which
  would be its own destination (with `--overwrite`, the system was written in among the `.out`
  files).
- `ferro net`: the edge-sharing warning says its count is summed over frames.
- Analysis tables: a `\r` in a header line starts a new `#` line, as `\n` does.
- QE pw.x md / vc-md output: `step` is pw.x's own step (its `Entering Dynamics` number minus 1).
  A restarted md continues pw.x's numbering, so `dataset collect` now orders restart segments by
  it; they used to all start at 0 and fell back to file order. A step before the first number
  pw.x prints (a run killed that early) has no step, and `collect` puts a file with no step
  number after the numbered ones.
- QE and CP2K input: a species / kind named as its element (`O`, `Fe`) no longer becomes a site
  label, as the pw.x and CP2K output readers already read it; `Fe1` / `O_b` still do. A CIF written
  from such an input names its sites `O1`, `O2`, … instead of `O`, `O_2`, ….
- `-o` that does not exist yet and looks like a file (`result.csv`, `out.extxyz`, `POSCAR`) is
  refused by every command, `--mkdir` or not; only `convert` refused it, the others made a
  directory of that name. End it with `/` (`-o train.data/`) to have a directory of that name.

### Code review fixes (2026-11-13)

- CP2K single point: the force unit is read from the force table header. A run with
  `FORCE_UNIT eV/angstrom` used to have its forces converted from Hartree/Bohr anyway, 51.4×
  too large, with exit code 0; regenerate datasets collected from such runs. A force unit other
  than Hartree/Bohr or eV/Å is an error.
- CP2K MD: with `&STRESS` but not `&CELL` printed to stdout, the stress line after the force
  block was read as the cell (`a` of some 3000 Å), with exit code 0. Those frames now count as
  **no cell line**, as any line whose volume is not $|\det|$ of its nine components does.
- `ferro dataset filter`: systems that would write the same product (`a`, `a.db` and `a.train`
  in one directory all become `a.train`) are an error before anything is read. Under
  `--overwrite` they used to replace each other, leaving only the last, with exit code 0.
- `ferro net`: a pair that is not two names joined by one `-` (`--P-O-Al=2.4`) or that puts one
  element in both roles (`--O-O`, `--P-O` with `--O-P`) is an error; `--P-O-Al=2.4` used to run
  with every P as Q0. An input lacking an element a numeric pair names gets a warning.
- CP2K: a `Numerical stress tensor` block (`STRESS_TENSOR NUMERICAL`) is read like the
  analytical one; those frames used to come out with no virial, with exit code 0.
- CP2K MD: two logs of fresh runs concatenated into one file are read; the second run's initial
  configuration used to be taken for VELOCITIES printed to stdout, failing the file.
- QE input: `celldm = 10.26` without a subscript is read as `celldm(1)`, as Fortran does; the
  cell used to fall back to Bohr. `celldm (1)`, `celldm(01)` and `celldm(1:1)` are read the same way; a
  subscript range over element 1 such as `celldm(1:2)` is an error. `ferro-py` QE jobs remove
  every `celldm` key from the template, not only `celldm(n)`.
- CP2K input: `&CELL SYMMETRY` is checked. CP2K rebuilds the cell in that shape (`HEXAGONAL`
  sets $\gamma = 60°$), so a cell already in the shape is read as written and any other is an
  error; `ABC 3 3 5` with `SYMMETRY HEXAGONAL` used to be read as an orthogonal cell.
- CP2K input: a `&SUBSYS/&PRINT/&CELL` print key written before the real `&CELL` is no longer
  taken for the cell; such inputs used to be refused with an error about the cell.
- CP2K input: `&KIND` takes `ELEMENT_SYMBOL` (the alias of `ELEMENT`), and the element is
  capitalised as a symbol: `ELEMENT fe` used to give element `fe`.
- QE / CP2K input: a coordinate or cell value written as an expression (`1/3`, `sqrt(3)/2`) is
  an error saying expressions are not supported and to write a decimal. CP2K input reads a
  Fortran `D` exponent (`1.435D0`); it used to be refused.
- CP2K input: several `&SUBSYS` sections (a MIXED run with `MULTIPLE_SUBSYS T`) get a note
  that the structure is read from the first; the others used to be passed over silently. A
  master `&FORCE_EVAL` other than the first is an error: CP2K takes that master's structure,
  which ferro used to read wrong. The master is found as CP2K finds it: the first of a
  `FORCE_EVAL_ORDER` that lists every `&FORCE_EVAL`, else the one an order one short leaves out
  (`2 3` makes the first the master), and with no order, of two `&FORCE_EVAL`, the second.
- LAMMPS dump: `ITEM: UNITS` (`dump_modify units yes`) is read. A `real` / `metal` dump is read
  without `--units` (writing one still needs it); a `--units` that contradicts it, or a
  concatenated dump whose units change, is an error. It used to be skipped.
- `ferro-py plot`: an input named like a number (`300`) or like a missing value (`NA`, `null`)
  keeps its name. `plot msd` used to drop its fit line and D silently, and a second run failed
  with a TypeError after appending duplicate rows to `labels.csv`.
- `ferro map density|velocity|force|radius`: a grid of more than $10^8$ voxels
  (`--nx × --ny × --nz`) is an error before any input is read; `--nx 100000` used to abort the
  process on allocation. The density, velocity and force maps also need far less memory: no
  longer two full grids per frame in flight (2 × the thread count of them), so peak memory no
  longer grows with the core count; the products are unchanged.
- `ferro-py plot net`: two csv that give one group name (`a/network_qn.csv` and
  `b/network_qn.csv`, or two with the same `-s`) are an error naming them and how to tell them
  apart; they used to be two groups of the same name, indistinguishable in the figure and in
  `labels.csv`. The same file given twice is read once.
- ferro-py: a negative frame number (`positions(-1)`, `subset([-1])`, `frame=-1`) is an
  `IndexError`, as one past the end is; it was an `OverflowError`.
- `ferro net`: a cutoff of 0 is an error again (`P-O cutoff must be a finite number > 0`); it
  meant "never bonds" and only gave a run with every former $Q^0$. Leave the pair out instead.
  `--P-O 2.4` (no `=`) names `--P-O=2.4` instead of clap's "unexpected argument", and the
  label legend gives this run's bridges (`Si-O-Si`) instead of a fixed `P-O-P`.
- `ferro build box` left with close pairs names `--relax-steps` / `--density` / `--min-dist`
  (ferro-py `build_box`: `relax_steps` / `density` / `min_dist`); `build supercell` / `vacuum`
  on a structure without a cell name the formats that store one instead of `make_supercell` /
  `add_vacuum`, and a slab replicated along its vacuum no longer names a CLI option in ferro-py.
- `ferro traj gr` on a trajectory whose particle numbers change says how to proceed: a stretch
  of frames with one atom count or composition, or, for site labels, one frame or elements.
- `ferro dataset merge`: a composition whose systems differ in energy, forces, virial or a
  periodic box (DeePMD output), or in energy or forces (`--type nep`), is refused naming the
  systems that lack it; the DeePMD error used to name no system, and NEP output was written
  with `energy=` missing on some frames. Non-periodic systems of which only some have a box are
  merged without box.npy, with a note on each system whose box is dropped.
- Every command notes the existing files it overwrote, once per run (`overwrote N existing
  file(s), <first> first`); only `ferro convert` used to, the others replaced them silently.
  `ferro dataset filter --overwrite` stays silent about its reports.
- `ferro dataset filter --al6`: a system without Al or without O keeps its frames, with a note; a given
  cutoff used to drop all of them (exit code 0), a derived one failed the system.
- `ferro traj sq --weighting xrd | neutron | none`: the header's `partials:` line names only the
  weighted columns written; it described `_xrd` and `_neutron` whatever the weighting.
- `ferro dataset collect`: two files of one system with the same step span, frame count and
  first frame (one run collected twice) get a warning naming the first; their frames are
  still both kept.
- Writing a structure with a periodic cell to plain XYZ (`ferro convert`, `ferro build
  supercell` / `vacuum`, ferro-py `write`) notes that the cell is dropped and to write extxyz
  (or POSCAR, for one structure) to keep it; a supercell or slab used to lose its periodicity
  without a word.
- `ferro-py conv analyze`: a job directory where the output read is not the only candidate gets a
  `FerroNote` naming it: an earlier file was unreadable (a fresh `cp2k.out` that failed beside a
  stale `old.out`), or, for CP2K and QE, a later one is readable too. The first readable file
  was taken silently.
- ferro-py CP2K jobs: a basis or potential whose name starts with a digit (`6-31G*`) is read
  from the data file; it used to be skipped, and the job failed as if the element had no entry.
  Under GPW such a name has no `-qN` to pair a potential by: give it in `[cp2k.kinds]` with
  its potential, as `basis_family` it is refused saying so.

### Code review fixes (2026-11-10)

- OUTCAR: a lattice component of -10 Å or less, which VASP writes run into the number before it
  (`15.448966064-12.000000000`), is read; the row used to be filled from the reciprocal vectors, with
  exit code 0. Regenerate anything read from such an OUTCAR (hexagonal cells with a > 11.5 Å are the
  common case). A lattice row that still does not read makes the step incomplete.
- OUTCAR: from ionic step 1 000 000 VASP writes the step number as `******`; each such step is a
  frame numbered after the one before. Every step from there on used to be read into a single frame.
- `dataset filter`: a product that would land on one of its inputs is an error before anything is
  read, `--overwrite` or not. `-i d/x.train -o d --overwrite` used to replace the input `d/x.train`
  with the filtered frames.
- `dataset merge`: a merged set named like one of its inputs (merging again into the root of an
  earlier merge) is an error for that group, `--overwrite` or not; it used to replace that input.
- Python: the built-in QE templates set `dftd3_threebody = .false.`. pw.x adds the three-body D3
  term by default, which the VASP and CP2K templates do not compute, so one structure got different
  energies, forces and stresses from the three programs. Regenerate QE inputs made from them.
- `build supercell --min-length` a whole number of cell lengths takes that many cells; a rounding
  error in the ratio used to add one (`a = 5.65`, `--min-length 16.95` gave 4 instead of 3).
- `build supercell --dry-run` needs neither the `-o` directory (nor `--mkdir`) nor `--format-out`;
  it writes nothing, but used to create the directory and ask for an output format.
- `dataset filter` / `merge` `--ratio` with no training share (`0:1:1`) fails before any input is
  read; it used to fail on each system after reading it.
- CIF: quotes and comments are read as CIF 1.1 says. A primed atom label (`C1'`, nucleotides)
  followed by a `# comment` used to push the comment's words into the loop's columns; `'O'Brien'`
  is one value. Re-read molecular CIFs with primed labels.
- Python: `ferro-py conv -s qe --scan ecutwfc=...` moves `ecutrho` with `ecutwfc` at a fixed
  dual, 4 × for norm-conserving UPFs and 8 × once any is ultrasoft, PAW or unlabelled, unless the
  template writes `ecutrho`. The low values used to sit at the UPF suggestion and only the high
  ones moved, so the reference value changed two cutoffs at once. Rerun such scans.
- Writing LAMMPS data or dump from a left-handed cell warns that the box is right-handed and the
  structure is written as its mirror image (as ASE does, silently).
- LAMMPS data and dump write charges with 10 decimals, as every other number.
- `traj msd` fit: `r2` is empty (NaN) when the MSD is flat over the window, and computed on an
  MSD in small numbers, where it used to be reported as 1.
- `ferro net`: pair columns (`former_a` / `former_b`, `elem_a` / `elem_b`) and the rows of
  `ligand_type` and `linkage` are in atomic-number order; they were alphabetical, which differs
  for pairs such as Si–P or B–Al.
- `build merge --type-map` goes to the LAMMPS dump among the two inputs, so a dump without
  element names merges with a POSCAR; the POSCAR used to refuse the flag.
- `build box`: the molar masses of the built-in compounds with S or Cl use the element table's
  atomic weights (CIAAW 2024; relative change at most 1e-4), as a formula does.

### Code review fixes (2026-11-06): broken files, empty fields, names

- `build box`: a formula is matched case-sensitively (names still are not): `C2H6Os` is osmium and no longer
  takes dmso's mass with sulfur; `h2o` is an error, write `H2O` or `water`.
- LAMMPS dump: a complete last frame whose `TIMESTEP`, `NUMBER OF ATOMS` or `BOX BOUNDS` value does not parse
  is an error; it used to be dropped as cut off, with exit code 0. A frame cut off at the end of the file is
  still dropped with a warning.
- CP2K MD output: a step without its `ENERGY|` line is counted incomplete and dropped, as the other output
  readers do; it used to be kept with no energy.
- OUTCAR / vasprun.xml: a stress VASP overflowed (`*****` in the `in kB` line) or a short stress block makes
  the step incomplete; the frame used to be kept without stress.
- OUTCAR: a count in `ions per type` that is not a number is an error naming the line; it used to be skipped
  and the error came later with a wrong reason.
- Extended XYZ: every error names `frame k, line n` of the file; an atom line used to be named by its index
  within the frame.
- LAMMPS data: `Velocities`, `Bonds` and the other per-atom or topology sections the reader does not keep are
  named in a `FerroNote`.
- CP2K input: an unclosed `&KIND` is an error. QE input: an `ATOMIC_SPECIES` line without a mass is an error
  naming the line. CIF: an unclosed `;` text field or quote is an error naming its line; it used to swallow
  the rest of the file or line.
- DeePMD: a directory entry that cannot be read, or a stale `nopbc` that cannot be removed, is an error.
  Frames without a cell next to frames with a non-periodic cell are written as one `nopbc` system; they used
  to be refused.
- `traj sq --weighting xrd|neutron|both` without element information (every scattering factor 0): the
  weighted columns are empty fields; they were 0.
- `dataset` summaries: a temperature or density from one frame reads `= 300.0000 K`, not `+/- 0.0000`.
- A DeePMD directory input is labelled by its whole name (`data.000`, not `data`) in the `file` column and
  product names, and `-i .` / `-i ./` by the directory it stands for, as `convert` already did.
- `ferro-py`: an existing `-i` name with `[ ]` is that file, not a pattern, and a file given twice is read
  once with a note, as in `ferro`.
- `dataset filter` prints `[k/N] <system>` before each system, as the other batch commands do.
- Writing an empty trajectory is an error for every format; some formats used to write an empty file.
- Error messages: XYZ names `frame k, line n` for a bad atom count; a PDB frame dropped as cut off is named
  by the line it starts on, as in XYZ and LAMMPS dump; `traj bondlife` / `rotcorr` spell the parameter
  `r-bond` / `r-cut` as on the command line; `map velocity` / `force` name the map, not `mode Velocity`;
  a QE input whose atoms of one element carry two masses names both; the DeePMD writer names the file a
  write failed on. A cube atom line is counted from 1 out of the total (`atom line 2 of 2`), as in
  LAMMPS dump. Error messages start in lower case throughout (`unsupported output format`,
  `no pair cutoffs specified`, ...).
- `ferro doc <unknown>`: the topic list comes first and the error line last, as for every other command.
- Python: `ferro.jobs.qe.QeInput.from_str` lets the parser's `ferro.FerroError` through, as every other
  call into ferro does; it used to raise `QeInputError` (a `ValueError`) for it.

### Code review fixes: smaller consistency changes

- `traj msd` / `vacf` / `vanhove`: the `species` line of the summary lists the elements by atomic number,
  as `gr` and `angle` already did (`Na Cl`, not `Cl Na`).
- `traj sq`: a site label shared by atoms of two elements is reported as such, not as missing element
  symbols; with `--weighting neutron` / `both`, an element without a published coherent scattering length
  (counted as 0) is named in a warning.
- `build supercell` (and Python `supercell`): more than one copy along an axis whose `pbc` is false is an
  error; a slab used to be stacked into several slabs through its vacuum.
- `ferro net`: a pair given twice (`--P-O=2.3 --P-O=2.5`) is an error; the second used to replace the first.
- `ferro-py plot net`: `--element` with a table other than `cn` is an error; `qn`, `bridge` and `linkmap`
  used to ignore it.
- `ferro doc merge` no longer opens the `dataset merge` page: `build merge` exists too. Name the one you
  mean (`ferro doc dataset merge`, `ferro doc build merge`); a bare `merge` lists the topics.
- The closing line of a run with failures reads `ferro: FerroError: N failure(s); see the messages above`.
  It said `N input(s) failed`, but `dataset inspect` counts a system without masses, not an input file.

### Code review fixes: readers that misread a broken file

- Extended XYZ: `pbc=` must hold three of T / F (True / False / 1 / 0 also, any case). An unrecognised word
  (`pbc="T, T, T"`) used to read as F and a short list was padded with F, giving a slab with exit code 0.
- QE input: the `ATOMIC_SPECIES` mass is kept on the atoms when it is not the element table's (more than
  $10^{-6}$ amu apart), so a deuterated input keeps 2.014 for H and writes it back; it used to be dropped.
  A blank line inside `ATOMIC_SPECIES` no longer ends the card, and a card name glued to its option
  (`CELL_PARAMETERS{angstrom}`, which pw.x accepts) is found.
- CIF, LAMMPS data and LAMMPS dump writers refuse a singular cell before creating the file; the error used
  to come halfway through the atoms and leave a partial file behind.
- CP2K MD output: the first frame's force block is checked against its coordinates, as every later frame's
  already was; a mismatch there used to become the reference composition.
- CP2K MD and single-point output: a stress block cut short of its three rows counts the frame as
  incomplete; the frame used to be kept without stress, and `dataset` only reported "frame(s) lack stress".
- Extended XYZ: a `Properties=` column with the wrong width for its name is an error naming the column.
  `forces:R:1` used to crash ferro, and `pos:R:2` read the first force component as z with exit code 0.
  Each of `pos`, `forces` / `force`, `velocities` / `vel` / `velo` and `momenta` takes 3 values; `species`,
  `Z`, the charge columns, `masses`, `magmoms` and `label` take 1, so non-collinear `magmoms:R:3` is refused.
- CP2K single-point output: `*** SCF run terminated by external request ***` counts as not converged
  and the frame is dropped, as the MD reader already did; it used to be kept as converged.
- LAMMPS dump: an `ITEM: ATOMS` line with none of `type`, `element` and `typelabel` is an error. Every
  atom used to be read as type 1, so `--type-map` made them all one element with exit code 0.
- LAMMPS data: a file missing any of `xlo xhi`, `ylo yhi`, `zlo zhi`, or with a hi not above its lo, is an
  error. It used to be read as a zero-volume cell (lengths 0, angles NaN) with exit code 0.
- CIF: a loop whose last row is short of values is an error naming the loop; the row used to be dropped,
  so an atom went missing with exit code 0. A tag with no value is an error too; it used to be skipped.
- A file that holds no frame is an error, `no frame found in <path>`, for every format. An empty `.xyz` /
  `.extxyz`, a `.pdb` with no ATOM record and a dump with no `ITEM: TIMESTEP` used to read as
  `Frames: 0` with exit code 0.
- An atom whose element cannot be told is an error naming it, instead of a made-up `X…` element: a LAMMPS
  data atom type with no `Masses` entry (was `X1`), or a mass within 0.5 amu of no element and no element
  in its comment (was `X`); a cube atomic number outside the element table (was `X<z>`; 300 used to wrap
  to 44). Writing a cube with such an element is an error too; it used to be written as Z = 0.
- CIF: `?` or `.` in `_atom_site_type_symbol` takes the element from `_atom_site_label`, as a missing
  column does; it used to give `X`. With no usable label either, it is an error.
- CIF: the atom positions are read from the loop with `_atom_site_fract_x` or `_atom_site_cartn_x`. A
  magCIF `_atom_site_moment_*` loop or a Fourier loop of a modulated structure written before it used
  to be taken for it, and the file failed with "no position columns".
- A plain `.xyz` whose comment mentions a lattice constant (`lattice = 4.05 Angstrom`) reads as plain XYZ;
  it used to be taken for extended XYZ and refused ("Lattice must have 9 values").
- CP2K single-point output: an `ATOMIC COORDINATES IN bohr` table is converted to Å. Every such frame
  used to be dropped as incomplete.
- vasprun.xml: a byte that is not UTF-8, and a value ferro reads (NELM, `e_fr_energy`, `kinetic`, a cell /
  position / force / stress row) that is not a number or a row short of 3 values, are errors giving the
  byte position. The byte used to be replaced and the number skipped, so the frame was quietly counted
  as incomplete, or with NELM unread no frame was ever judged unconverged.
- `ferro-py job -s qe`: `ATOMIC_SPECIES` writes the mass in full (`57.93527425`), as LAMMPS data already
  does; it was cut to 4 decimals. Masses of one element within $10^{-6}$ amu count as one.
- `ferro build`: without `--format-out` the product takes the format the input was **read** as. An
  extended XYZ named `.xyz` gives `<op>_<input>.extxyz`; it used to be written as plain XYZ, losing
  the cell, energy and forces. `--format-in` is followed too: `-i conf.txt --format-in extxyz` gives
  `.extxyz` instead of asking for `--format-out`, and `-i x.lmp --format-in xyz` gives `.xyz`
  instead of a LAMMPS data file.
- `ferro-py job -s qe`: a template's `tot_magnetization` is removed, with a note, when the multiplicity
  is 1 and `--multiplicity` is not given; it used to stay and fix another multiplicity than the note
  reported. A `pw.in` with `nspin = 2` and neither `tot_magnetization` nor `starting_magnetization` is
  refused, since pw.x stops on it; a `nspin = 2` template without `--multiplicity` used to generate one.
- `ferro-py job -s vasp`: `--multiplicity 1` on an `ISPIN = 2` template notes the `NUPDOWN = 0` it writes.
- Element masses follow CIAAW's abridged standard atomic weights 2024 throughout. Six were older values:
  Li 6.94, B 10.81, Si 28.085, Ar 39.95, Zr 91.222, Yb 173.05. Masses, densities and the masses written to
  LAMMPS data / QE inputs change slightly (≤ 2e-4 relative) for structures holding these elements.
- Python `ferro.merge(a, b, ...)`: a trajectory of several frames is a `ValueError`, as `ferro build merge`
  refuses it; it used to take frame 0 silently. Take the frame you mean first: `traj.subset([i])`.
- `ferro build supercell` / `vacuum` / `merge`: a reader option missing or misplaced for any input
  (`--atom-style` for a LAMMPS data file, `--type-map` on a non-dump) is an error before anything is read
  or written, as in `traj` / `map` / `net`; the inputs before it used to be written first.
- `ferro dataset collect --type inspect`: an atom with no mass makes the exit code 1, as in `ferro info`;
  the `FerroError` was printed with exit code 0.
- `ferro map chg-sdf --cubes` takes glob patterns, drops a file named twice and refuses a pattern that
  matches nothing, as `-i` does. A file named twice used to be read twice and weigh double in the average.
- `ferro doc`: a `|` inside a code span in a table shows as `|`; it showed as `\|` (`MD\| Step number`,
  `int \| None`).
- `dataset filter --oo-min`: a frame with a NaN coordinate is dropped, as a NaN force or stress already
  was; the NaN distance compared false and the frame went into the training set.
- Manual: `ferro bader`, `ferro map sdf` and `ferro map chg-sdf` gain a **Known issues** section listing the
  results known to be wrong until they are rewritten (`offgrid` and `weight` Bader, the default near-grid
  matching on-grid, the SDF rotation). If you used `chg-sdf` values, the old advice to divide by the voxel
  volume was off by $N_1 N_2 N_3$: divide by the source cell's volume.

### Code review fixes: four silent wrong results

- CP2K MD output: frames whose SCF did not converge are dropped, as documented. The verdict lines
  CP2K 2025 / 2026 writes (`*** SCF run converged in N steps ***`, `*** WARNING in qs_scf.F:630 ::
  SCF run NOT converged ***`) were never recognised, so every frame counted as converged.
  `*** SCF run terminated by external request ***` counts as not converged, and a step without a
  verdict line of its own no longer inherits the previous step's.
- A `.xyz` whose comment line writes `Lattice = "..."` or `Properties = ...` (spaces around `=`,
  accepted by ASE) is read as extended XYZ; it went to the plain reader, which dropped the cell,
  energy and forces with exit code 0.
- QE structure cards (`ferro-py job -s qe`, `conv -s qe`): `ATOMIC_SPECIES` takes the atoms' mass, an
  explicit one before the element table's. An element with no mass is an error instead of 1 amu, and
  so is one element whose atoms carry two masses (QE has one species per element).
- `ferro-py job -s vasp`: a template's `NELECT` is commented out (`# NELECT = 96`) for a neutral
  structure, and its `NUPDOWN` when the multiplicity is 1 and `--multiplicity` is not given, each with
  a note. They used to stay and override the electron count and multiplicity the note reports.

### `ferro convert`: `-o` is a directory

- `-o` is now the output **directory** and `--format-out EXT` is required: `ferro convert -i a.dump -o b.xyz`
  becomes `ferro convert -i a.dump -o . --format-out xyz`. A `-o` that does not exist yet and ends in a format
  extension (`-o b.xyz`) is refused rather than made into a directory.
- Products are named after the input: `DIR/<input>.<EXT>`, and per-frame files are `<input>_NNNN.<EXT>`
  instead of `frame_NNNN.<EXT>`. A DeePMD directory keeps its whole name (`data.000` gives
  `data.000.extxyz`). `-s SUFFIX` tags the product, `<input>_<SUFFIX>.<EXT>`; an existing product is
  overwritten, with a note.

### Python: `ferro.write` takes the format explicitly

- `ferro.write(traj, path, format, ...)`: `format` is required, as for `convert --format-out`
  (`ferro.write(t, "POSCAR")` becomes `ferro.write(t, "POSCAR", format="vasp")`). The path is no longer
  consulted: `ferro.write(t, "POSCAR_x.cif")` used to write a POSCAR, because of the name's prefix.

### `ferro build`: supercell, vacuum, merge, box

- New commands: `ferro build supercell` (replicate by `--dims`, or size by `--min-atoms` /
  `--min-length`), `vacuum`, `merge` and `box`, which before were reachable only from Python or
  not at all. `-o` is the output directory, `-s` the batch tag; the product is
  `<op>_<input>[_<suffix>].<ext>` in the input's format unless `--format-out` says otherwise.
  See `ferro doc build`.
- `--min-length` is the interplanar spacing, not the lattice vector length: on a tilted cell
  a script that sized by vector length gives a thinner supercell than ferro does.
- Python: `ferro.build_box(components, density, ...)`, the same box as `ferro build box`.

### `ferro-py plot` replaces `scripts/plot_*.py`

- Publication figures are drawn by `ferro-py plot gr | sq | angle | msd | net` and
  `ferro.plot.<figure>.plot(...)`, after `pip install 'ferro[plot]'` (plus LaTeX).
  `scripts/ferroplot.py` and `scripts/plot_*.py` are gone.
- Command lines: the csv files go to `-i`; `--outdir DIR` is `-o DIR`; the old `-o STEM` is `-s TAG`,
  which ends the name (`-s rdf` → `gr_rdf.pdf`); `plot_net.py qn …` is `ferro-py plot net qn -i …`.
  Figures, `labels.csv` and `<name>_data.csv` are as before; messages follow the `ferro-py` layout.

### `ferro-py job`: PREC and variable-cell cutoffs

- VASP `PREC` must be `Normal` or `Accurate`; the other values are errors.
- A varying cell needs a tested cutoff: QE `opt --vary-cell` needs `ecutwfc` in the template; CP2K
  `--vary-cell` and `--ensemble npt_i|npt_f` need your own template with `&MGRID CUTOFF`.
- An atom read as a bare `X` (a CIF label with no leading letter) is named as having no element.

### Python `gr_pair` / `gr_all`: the defaults of `ferro traj gr`

- `dr` = 0.002 Å and `r_min` = 0.001 Å, as on the command line (they were 0.01 / 0.005). Pass
  `dr=0.01, r_min=0.005` to keep the old grid.

### Analyses

- New errors, where a result used to be computed without a word:
  - `traj vanhove --tau` of the frame count or more (it was cut to the last frame);
  - `traj vanhove` / `angle` / `gr` with a range narrower than one bin;
  - a cell in some frames and none in others, in every analysis that checks cells;
  - `map velocity` / `force` with velocities / forces in some frames only (the rest were skipped);
  - a `map` `--elements` filter that matches no atom (it wrote a grid of zeros);
  - `dataset filter --stride 0`, `-N 0`, or `--start` past `--end`, before any input is read.
- `traj gr` / `sq`: the `dr` header line is the requested `--dr`; the width actually used, which
  differs between inputs when the minimum-image bound clamps $r_\max$, is a `dr` column of `[inputs]`.
- `traj sq` ends the $q$ grid at `--q-max` whenever the range is a whole number of `--dq`.
- `traj vanhove` unwraps periodic trajectories with TOR, as `msd` does. NVT output is unchanged; NPT
  output changes (the lattice view turned box rescaling into displacement): regenerate it.
- `traj angle` / `vanhove`: the `#` header keeps only the parameters the batch shares; with several
  inputs it used to show the first input's values as if for all.
  - `angle`'s per-triplet mean / std / count (the `[statistics]` block) is gone, with no
    replacement: a multi-state distribution has no meaningful single mean. The total count is the
    sum of the `count` column. The type list is the `species` column of `[inputs]`.
  - `vanhove`'s τ, time, atoms, origins and elements are in `[inputs]` (`species` is new there).
- `traj msd` writes exactly 0 at lag 0; `traj rotcorr --legendre 1` names `c1` in its header.
- The automatic first-shell cutoff (`net --A-B=auto`, `filter --al6`) smooths $g(r)$ over the
  documented 0.10 Å (it was 0.14 Å): a cutoff on a shallow minimum moves by a bin or two (test glasses:
  Zn-O 2.631 → 2.651 Å, Al-O 2.591 → 2.571 Å).
- `dataset filter`'s cutoff scan samples at most 200 frames, so its report can differ.
- `dataset merge --mode by-source` shuffles each system with `--seed` before cutting its sets: which
  frames land in which set changes. Regenerate if a split depends on it.
- `dataset collect` places systems by one rule: `-o sys` with one input directory writes
  `sys/<dir>.db/` (it wrote `sys.db/`); `-i a.out` in the current directory writes `../<dir>.db`;
  a group whose directory holds the others is nested like them (`-i md/x.out md/sub/y.out -o out` →
  `out/md.db`, `out/md/sub.db`). Point the next `filter -i` at the new paths.

### Command line

- A command given options but no input (`ferro traj gr --dr 0.1`) is an error, exit 1; it printed
  the help page and exited 0. The bare command still prints the page.
- `--last-n 0` is refused before anything is read.
- `bader -m` with an unknown method is a usage error, exit 2 (it was exit 1).
- `ferro net --P-O=0` and `dataset filter --oo-min 0` are accepted (both were errors): a zero
  cutoff means the pair never bonds, a zero `--oo-min` switches the criterion off as `-f 0` does.
  Out-of-range values are still refused before anything is read, worded as
  `P-O cutoff must be a finite number >= 0, got -2.3`; `--s-max` reports its value in eV/Å³.

### Messages: one layout, on stderr

- Every note, warning and error is one stderr line, `<source>[:<line>]: <category>: <message>`, with
  the categories `FerroNote`, `FerroWarning` and `FerroError` (see "Messages" in the CLI reference).
  The old prefixes (`[ferro]`, `warning:`, `NOTE:`, `SKIP`, `skipped:` …) are gone: change scripts
  that grep them.
- Notes and warnings that were on stdout are on stderr; stdout keeps results and progress only.
- A fatal error is `ferro: FerroError: <error: cause: ...>` on one line instead of an `Error:` /
  `Caused by:` block. Exit codes are unchanged.
- `dataset collect` lists the files that are in no system at the end, one `FerroError` line each.
- Python: reader notices are raised as `ferro.FerroWarning` / `ferro.FerroNote` (subclasses of
  `UserWarning`), one per file, carrying `source`, `line` and `detail`.

### Histogram bins: one rule for `gr`, `sq`, `vanhove` and `angle`

- The bin count is the range over the step rounded **up**, and the width used is the range over that
  count: the last bin ends at the upper bound and no bin is wider than asked. The header reports
  the width used.
- Unchanged when the range holds a whole number of steps (the default `gr`). Changed: `sq` with its
  defaults (5003 bins of 0.0019998 Å up to 10.005 Å; the totals move by at most $3 \times 10^{-4}$ for
  $q \ge 0.63$ Å⁻¹), a `gr` clamped to a small cell, and the last bin of `vanhove` / `angle`, which
  was normalised as a full bin.

### Units

- kcal/mol uses CODATA 2018 (1 eV = 23.06054783 kcal/mol): LAMMPS `real` forces change in the eighth
  digit. QE input in `bohr` / `alat` and CP2K input in bohr use the CODATA 2018 Bohr radius (ninth digit).

### Masses: no 1 amu stand-in

- An element not in the element table, with no mass in the file, has no mass; it counted as 1 amu.
  Where a mass is needed this is an error naming the element: extended XYZ `momenta` on reading,
  its `masses` / `momenta` columns and the LAMMPS data `Masses` section on writing. `ferro info`
  leaves out the density row and exits 1; `collect --type inspect` leaves the density empty. No
  mass is guessed from a prefix (`Fe1` is not Fe).

### Writers: fewer silent results

- Errors, all checked before the disk is touched (a refused write no longer leaves a half-written
  file, nor a DeePMD system with its sets cleared):
  - DeePMD output of a frame periodic along some axes only (a slab), or a stress in a zero-volume cell;
  - a charge or magnetic-moment column that only some atoms carry (extended XYZ, LAMMPS dump / data;
    they were written as 0) — `convert --drop-partial` / `ferro.write(..., drop_partial=True)` leaves
    the column out, LAMMPS data then writes every charge as 0;
  - PDB coordinates outside −999.999 … 9999.999 Å;
  - LAMMPS data with different masses for atoms of one element.
- Cube files start each z column on a new line, six values a line (values unchanged).
- PDB serial numbers wrap past 99999 as ASE writes them; writer errors number frames from 0.
- Extended XYZ writes a `masses` column whenever an atom carries an explicit mass, so LAMMPS data →
  extended XYZ keeps the masses.
- The LAMMPS dump writer puts `<element>_<suffix>` site labels (`P_3`, `O_b`) into the element column,
  so a labelled dump or extended XYZ keeps its labels through `convert` / `ferro.write`.

### Readers: fewer silent results

- A file in which no frame is found is an error, as is one whose only frame is cut off.
- XYZ, extended XYZ and PDB treat a cut-off end as LAMMPS dumps do: the last frame (a last `MODEL`
  without `ENDMDL`, a last block without `END`) is kept with a warning when its atom count matches the
  frame before and dropped with a warning otherwise; a bad number anywhere else is an error naming the line.
- PDB: blocks closed by `END` without `MODEL` records (CP2K, VMD) are one frame each (they merged into
  one); `CRYST1 1 1 1 90 90 90` is read as no cell, with a warning; a `CRYST1` that gives no cell is an error.
- XYZ and extended XYZ read an atomic number in the species column as the element (`8` → O).
- Extended XYZ: charges are also read from `charge` / `initial_charges`; a bad `Properties` count, or
  no `pos` column, is an error; without a `species` column the `Z` column gives the element.
- CIF: a symmetry-operation term ferro does not recognise (`2x`, `y*1`) is an error naming it.
- LAMMPS data: the `Masses` section gives the atoms' masses (isotopes and coarse-grained masses survive);
  a `Masses` comment that is not an element symbol gives the element from the mass, with a warning;
  a charge of 0 stays 0, so extended XYZ output then writes the `charges` column.
- LAMMPS dump: general triclinic boxes (`ITEM: BOX BOUNDS abc origin`) are read; without an `element`
  column, a `typelabel` column names the atoms.
- CP2K input: `MULTIPLE_UNIT_CELL` is honoured as CP2K does; a `${VAR}` value is an error. A CP2K
  single point with no `SCF run` line is read. FIST (force-field) output is not: only the Quickstep
  coordinate table is recognised.
- **VASP 4 POSCAR / CHGCAR are no longer read** (no element line above the counts): add the element line.
- vasprun.xml: an empty `<i>` no longer shifts the next value into the energy.
- QE input: `starting_magnetization` is not read as a magnetic moment.
- Text that is not UTF-8 is an error naming the file, line, column and byte.

### Only 3-D periodic cells

- A frame with a cell but `pbc` other than `T T T` (extended XYZ `pbc="F F F"` / `"T T F"`, a LAMMPS
  `f` / `s` boundary, CP2K `PERIODIC XY` / `NONE`, DeePMD `nopbc`) fails in `traj`, `map`, `net` and the
  geometric criteria of `dataset filter` with `only 3-D periodic cells are supported`. Fully periodic
  results are unchanged byte for byte.
- `dataset filter --al6` diagnostics and `map sdf --cutoff-fl` / `--cutoff-ml` are checked against the
  minimum-image bound.

### Python

- Errors from ferro's libraries are `ferro.FerroError`, a subclass of `RuntimeError`. `read`,
  `write`, `read_output`, `gr_pair`, `gr_all` and `msd` release the GIL.
- `read` / `write` use the format table of `ferro convert`; `write` of several frames to CIF,
  POSCAR or LAMMPS data writes one file per frame (`conf_0000.cif`, …).
- `read_output` also returns `version_note`, `step_range`, `layout_drift` and `restarts`.
- `qe_structure_cards` returns `[(card name, text)]`. New: `ferro.interplanar_spacings(cell)`,
  `ferro.EV_ANG3_TO_KBAR`. Gone: `Trajectory.charge(frame)` / `multiplicity(frame)`.
- `ferro-py job` / `conv` check the frame selection, `--units` and `--atom-style` before reading, make
  `-o` only once every input is generated, and treat negative selection values as usage errors.
- `ferro-py job -s qe --timestep` uses QE's Rydberg time unit (2 fs → `dt` 41.3414, was 41.3411); the
  VASP fine grid is predicted with VASP's own $\hbar^2/2m_e$; a UPF whose element cannot be told is
  skipped and named; a non-integer `nraise` is named.

### One naming rule for every product

Every product is `<command>[_<table>][_<selection>][_<input>][_<suffix>].<ext>`; a per-input product
carries its input name even for one input:

| Command | Before | Now |
|---|---|---|
| `map density` (also velocity, force, radius) | `density.cube`, `density_<s>.cube`, `density_<s>_<input>.cube` | `density_<input>[_<s>].cube` |
| `map sdf` | `sdf_<type>.cube`, `<s>_<type>.cube`, `<s>_<input>_fam<N>_<type>.cube` | `sdf[_fam<N>]_<type>_<input>[_<s>].cube` |
| `map chg-sdf` | `chg_sdf[_<s>][_fam<N>]_Q<n>.cube` | `chg_sdf[_fam<N>]_Q<n>[_<s>].cube` |
| `net --export-traj` | `<input>_types[_<s>].<ext>` | `network_types_<input>[_<s>].<ext>` |
| `bader` | `<input>_ACF[_<s>].dat` | `bader_ACF_<input>[_<s>].dat` (also BCF, AVF) |

- `dataset filter -s` is gone; write `--s-max` (`filter -s 5` meant 5 GPa). `dataset merge --suffix`
  is `--dir-suffix`, and must be `.` followed by letters, digits, `_`, `+` or `-`.
- `map` with every input failing is an error; `[inputs]` lists a failed input in its place.
- `ferro net` prints its label scheme before `Inputs:`. The help pages share one layout; the
  `map chg-sdf` page showed `--qn` defaulting to 2, it is 3.
- A plain file where a system directory should go is refused with the usual `--overwrite` message.

### `net`, `convert` and `dataset collect`: corrections

- `ferro net` refuses a trajectory in which a frame has no cell.
- Converting a program output no longer writes the program name as the title / comment line.
- `collect --type inspect` on vasprun.xml notes that its temperature comes from the kinetic energy.
- `collect`: a VASP output with no usable frame is skipped (`no usable frame`), not joined to its
  directory. `filter` / `merge` `--ratio` errors begin with `Validation error:`.
- `collect` lists skipped inputs once, at the end, each with its reason; a directory whose only file
  is unusable counts as one failure, not two.

### `convert`, `info` and `traj` read program outputs and DeePMD systems

- OUTCAR, vasprun.xml, CP2K and pw.x logs (recognised by their banner) and DeePMD system directories
  are read by every command that reads a structure, as `collect` reads them. Extensions are compared
  case-insensitively.

### Less memory

- A 200-frame, 2004-atom dump reads in 19 MB (was 80 MB); `map density` on it 468 → 71 MB, `traj gr`
  227 → 57 MB. Every result is unchanged, byte for byte.

### Quantum ESPRESSO

- `ferro dataset collect` reads pw.x `scf`, `md` and `vc-md` output (`Program PWSCF` banner, or
  `--format qe/pw`); an scf needs `tprnfor = .true.`.
- `ferro-py conv -s qe --scan ecutwfc=…`; `conv analyze` reads pw.x outputs.
- `ferro-py job -s qe`: `ecutrho` is at least 4 × `ecutwfc`, and 4 × `ecutwfc` when no UPF suggests
  one. Regenerate QE inputs whose template sets a high `ecutwfc` but no `ecutrho`. An `ecutrho` at
  or below `ecutwfc` in the template is an error.

## `v0.4.0` — 2026-10-17

### `dataset filter` / `merge` kept non-periodic systems periodic

A non-periodic DeePMD system (a `nopbc` marker) that also carries `box.npy` — dpdata writes one
for every cluster — lost its `nopbc` marker when `filter` or `merge` wrote it back, so DeePMD-kit
trained it as a periodic system in that box. The marker is now written whenever no frame is
periodic. Regenerate filtered or merged cluster datasets.

### `ferro job` is removed; use `ferro-py job`

`ferro job` and the `ferro-workflow` crate behind it are gone. Calculation inputs come from
`ferro-py job` (VASP, Quantum ESPRESSO and CP2K; single point, optimisation, AIMD), see
`ferro-py doc job`. What `ferro job` did and `ferro-py job` does not: Gaussian input, CP2K
`--task freq`, QE `nscf` / `bands`, CP2K `--atom-charge` / `--cube` / `--molden`, and the
multiplicity guess (`--auto-spin`). `ferro doc job` and `ferro doc spin` are gone with them.

### `convert` no longer writes QE input

`ferro convert -o x.in` (and `.qe`, and `ferro.write(traj, "x.in")` in Python) wrote a pw.x
input with placeholder `&CONTROL` / `&SYSTEM` / `&ELECTRONS`, a `prefix` copied from the
source file name and `K_POINTS gamma` — a file that looked runnable but was not a calculation
setup. QE input is now read-only, like CP2K input: `.in` / `.qe` is refused on write. Generate a
pw.x input with `ferro-py job -s qe`.

### Python: file names mean what they mean on the command line

`ferro.read("x.lammps")` read the file as a dump, while the command line reads `.lammps` as a
LAMMPS data file. Python now follows the command line: `.lammps` is read as data (and needs
`atom_style`) and can be written as data. Likewise `.vasp` / `.pos` are now read and written as POSCAR, and
a `CONTCAR*` name can be written (POSCAR content), as on the command line.

### `.poscar` is a VASP structure

Both the command line and Python now read and write `x.poscar` as POSCAR, alongside `.vasp`,
`.pos` and the `POSCAR*` / `CONTCAR*` names.

### `--type-map` for LAMMPS dumps without an element column

A dump with only `id type x y z` columns read its atoms as `X1`, `X2`, … with no way to name
them. `--type-map 1=Zr,2=P,3=O` (on every command that reads a structure) maps type numbers to
elements. A type missing from the map, an unknown symbol, or a dump that already has an element
column is an error.

### QE input read: one-line namelists, undeclared labels

A namelist written on one line (`&SYSTEM ibrav=0, celldm(1)=10.26, nat=2, ntyp=1 /`, valid
Fortran that pw.x accepts) was ignored as a whole: `celldm(1)` was lost and a `CELL_PARAMETERS`
without an option fell back to Bohr, giving a cell over 10× too small with exit code 0. It is now
read. A missing `&SYSTEM` or `ibrav`, and an `ATOMIC_POSITIONS` label not declared in
`ATOMIC_SPECIES`, are errors.

---

## `v0.3.6` — 2026-10-15

### CIF symmetry expansion: duplicates judged as in ASE

Symmetry images were merged when closer than 0.01 in fractional distance, against every atom of
the same element. Two distinct sites closer than that lost one of them without notice, and images
0.001–0.01 apart were taken for one atom. The rule is now ASE's: images of the **same** site merge
when every fractional coordinate agrees within $10^{-3}$, and two sites landing on one position is an
error naming both.

### `dataset collect` (CP2K MD): the manual's input template prints the cell; missing cells are named

The CP2K MD template in the manual left out `&MOTION/&PRINT/&CELL`, so a run set up from it had
every frame dropped as "incomplete" without saying what was missing. The template now prints the
cell, and frames without a cell line are counted separately ("no cell line") with a pointer to
the fix. A log that also prints `&VELOCITIES` to `__STD_OUT__` is refused: its third block of the
same shape could be taken for the forces.

### `dataset filter`: a system without virial no longer fails at the default settings

`-s` defaults to 10 GPa, so a dataset without `virial.npy` failed under the default
settings, with an error saying a stress threshold had been given. At its default the
criterion is now switched off for such a system, with a `Note`; `-f` likewise for a
system without forces. An explicit `-s` / `-f` still makes a missing label an error.

### Python `add_vacuum_layer`: NaN thickness and singular cells are errors

A `NaN` thickness, or a cell with a zero lattice vector (ASE's $c = 0$ convention for 2D
materials), returned a frame whose cell was all `NaN`. Both are now errors; give a 2D
structure a full 3-D cell first.

### Extended XYZ velocities: GPUMD and ASE files read correctly; written for ASE (breaking)

Reading dropped the velocities of a GPUMD file (`vel`) or a QUIP file (`velo`) without notice,
and took ASE's `momenta` — mass × velocity in ASE's time unit — as a velocity in Å/fs, off by
the mass and a factor of about 10. `vel` and `velo` are now velocities in Å/fs, and `momenta`
is divided by the `masses` column (or the element mass) and converted. Writing used a
`velocities` column that neither ASE nor GPUMD recognises; velocities are now written as
`momenta` with a `masses` column, so ASE's `get_velocities()` returns them, and ferro reads
them back unchanged.

### Inputs whose names differ only in case no longer overwrite each other

Two inputs named `Prod.lammpstrj` and `prod.lammpstrj` (in different directories) kept their
stems, so on macOS and Windows their `map` cubes and `net --export-traj` files overwrote each
other. Stems are now compared ignoring case; the second becomes `prod_2`, with a `Note`.

### Python `merge`: atoms outside their cell no longer land in the other block

Each block is placed by its cell, but atoms were moved as they were: one outside its cell
(a LAMMPS box with `xlo ≠ 0`, or unwrapped coordinates) followed the block into the other
one — with a 2 Å gap two atoms ended up 0.18 Å apart. Atoms are now folded into their own
cell first, the box origin is respected, and an atom outside its cell along a non-periodic
axis is an error.

### LAMMPS data: every section is recognised; bad `Masses` lines are errors

The reader knew ten section names. Any other section after `Masses` (`PairIJ Coeffs`,
`Dihedral Coeffs`, …) was read as more masses: its lines became new atom types, and on a
water file both O and H turned into `X` with no error. All section names of LAMMPS
`read_data` are now recognised, sections are found in any order (a `Masses` written after
`Atoms` used to be skipped), and a `Masses` line that is not exactly `type mass`, or a type
given twice, is an error naming the line.

### `map` cube files: the grid is no longer shifted by half a voxel

Each cube value is a voxel average (or, for `map radius`, a test at the voxel centre), but the
header origin was written as the voxel corner, so a viewer drew the whole grid half a voxel off —
about 0.4 Å per axis at the default 50³ grid on a 40 Å box. The origin is now half a voxel in,
which puts every point at its voxel centre. Applies to `map density/velocity/force/radius/sdf`
and the library's jump map; the grid values themselves are unchanged.

### LAMMPS dump / data keep the box origin

A box whose `xlo ylo zlo` is not 0 used to lose its origin on reading: the writers put the box at
0 while the coordinates kept their values, so after `ferro convert` hundreds of atoms sat outside
the box (225 of 5003 on a sample trajectory with `lo = 1.82` Å). `Cell` now carries an `origin`,
which the LAMMPS readers fill and the LAMMPS writers write back; supercells and added vacuum keep
it. Analyses do not use it, so their results are unchanged.

### `traj sq`: `--r-min` removed; the transform starts at $r = 0$ (breaking)

The Fourier transform integrated only over the $g(r)$ bins, so with `--r-min` above 0 it
dropped the $-\rho$ contribution of $[0, r_{min}]$ and shifted the whole $S(q)$ without any
warning (`--r-min 1.2` moved the neutron-weighted $S(0.7)$ of a ZnO–$P_2O_5$ glass from 0.09
to 0.64). `traj sq` no longer takes `--r-min`, and the library's `calc_sq_from_gr` rejects a
$g(r)$ whose `r_min` is not 0. At the old default of 0.001 Å the change is below
$10^{-3}$. `traj gr` keeps `--r-min`.

### `convert`: CIF is written one frame per file; `-o` can be a directory (breaking)

- Several frames written to `.cif` now give `conf_0000.cif`, `conf_0001.cif`, …
  like POSCAR, instead of one file with several `data_` blocks, which VESTA and
  Materials Studio read as its first frame only.
- `--format EXT` makes `-o` a directory: `-o cifs/ --format cif` writes
  `cifs/frame_0000.cif` …
- `--mkdir` is removed from `convert`; a missing output directory is created
  without asking. The other commands keep `--mkdir`.
- Every format is now written with its atoms sorted by atomic number (Zn, Al,
  P, O → O, Al, P, Zn). Positions are unchanged; only the order is. LAMMPS atom
  ids and type numbers follow the new order, so scripts that pick atoms by id
  or type need checking.

### Smaller changes

- `dataset collect` skips PJM job logs (`x<N>-<job>.<id>.out`) before grouping,
  with one `NOTE` line. They used to count as failed inputs and set exit code 1.
- `ferro --version` also prints the commit, build date, profile, target, rustc
  version and enabled features.
- `traj msd` / `vacf` / `rotcorr` / `vanhove` / `bondlife` without `-i` show the
  help page again, instead of a "missing `--dt`" error.
- `ferro doc` renders display formulas (`$$ … $$`) in the terminal.
- `dataset` help pages no longer print some defaults twice.
- `dataset collect` symmetrises the stress read from vasprun.xml. VASP 6.5.1
  writes it slightly asymmetric, and `filter` / `merge --type nep` then wrote
  a `virial=` that ferro itself refused to read back. Off-diagonal virials
  move by up to about 1 meV.

### Python `merge`: placement fixed for unequal and tilted cells (breaking)

- The narrower block is now centred in the interface plane whichever it is;
  before, only the second one was.
- The second block used to be shifted along its own lattice vectors inside a
  cell built from the first one's. When the two tilts differed, its bottom face
  missed the first block's top face. It now sits exactly `gap` above it.
- `gap` is measured along the interface normal, as in `add_vacuum`. Along a
  tilted join axis it used to be measured along the lattice vector, so the real
  gap came out smaller.
- Interfaces that are not parallel (more than 1° apart) are now an error, and so
  is a non-finite `gap`.

Orthogonal cells of equal in-plane size give the same result as before.

### Python `msd`: `dt` is required (breaking)

`ferro.msd(traj)` used to assume 1 fs between frames and skip the frame-spacing
check that `traj msd` makes. `dt` now has no default, and a trajectory with
repeated or unevenly spaced steps is rejected, as on the command line.

### `dataset filter`: per-system statistics move to `[inputs]` (breaking)

With several systems, the stacked report kept only the first system's header, so
its minimum O–O quantiles and its Al–O cutoff read as if they held for the whole
batch. `filter_min_oo.csv` and `filter_al_cn.csv` no longer carry those lines.
Instead `[inputs]` has one value per system: `min_oo_min`, `min_oo_p1`,
`min_oo_p50`, `min_oo_p99`, `min_oo_max` and `min_oo_mean` with `--oo-min`, and
`al6_rcut` (the cutoff actually used) with `--al6`. The quantile line is now also
printed in read-only mode.

### `convert`: bad arguments no longer leave an empty directory

`--stride 0`, `--number 0`, `--start` past `--end` and an unknown output extension
are now reported before `-o`'s directory is created and before the input is read.
The unknown extension used to be reported only after the whole input was read.

### `-s` accepts only letters, digits, `_`, `+` and `-`

The batch tag goes into the output file name, and `-s 'a/../../x'` used to write
outside `-o`. Other characters are now an error before any input is read, as they
already were for `-a` / `-b` / `--elements`. Applies to `traj`, `map`, `net`,
`map chg-sdf` and `bader`.

### Element-pair cutoffs: `nan` rejected, and only `ferro net` takes them

`--P-O=nan` was accepted and every pair counted as bonded; it is now an error, as
`inf` and non-positive values are. A `--X-Y=value` given to any other subcommand
(`ferro traj gr --P-O=2.3`) was dropped silently; clap now reports it as an
unexpected argument.

### `dataset filter`: frames with NaN forces or stresses

A frame whose forces or stress contain NaN passed the `-f` / `-s` criteria and went
into the training set. With the criterion on, such a frame is now dropped (inf
already was). `-f`, `-s`, `--oo-min` and `--al6` given `nan` or `inf` are now an
error before any input is read; `nan` used to switch the criterion off silently.

### `traj vanhove`: `--tau` defaults to half the trajectory

Without `--tau`, the lag was the last frame, so frame 0 was the only time origin. It is
now $N/2$ frames ($N/2$ origins with the default `--shift 1`), as `--max-lag` in msd /
vacf / rotcorr / bondlife and `gmx velacc -acflen`. Runs without `--tau` give different
numbers; to reproduce an old product pass `--tau` = frames − 1. Runs with `--tau` are
unchanged.

### `traj vanhove` / `traj angle`: `[inputs]` frames and atoms

`[inputs]` listed the number of `r` bins as `frames` (vanhove) and the number of
element types as `atoms` (angle). They are now the frame and atom counts that
`ferro info` reports. Data columns are unchanged.

### `traj gr` / `traj sq`: the header's requested `r_max`

When `--r-max` was clamped to half the smallest interplanar spacing, the header line
`r_max = … (requested; …)` showed the clamped value of the first input instead of the
request. It now shows the request; the clamped value per input stays in `[inputs]`.
Data are unchanged.

### Reading VASP 6.4.2 element lines, CIF, PDB, CP2K and QE input

- POSCAR / CONTCAR / CHGCAR element lines written by VASP 6.4.2 built with HDF5
  (`Na_pv/6a2f546d`, `Cs/`) were taken verbatim as element names. The element is
  now the part before `/` and `_`, as ASE reads it; plain symbols (VASP 5.4.4)
  and count-only lines (VASP 4) read as before.
- A CHGCAR whose coordinate line is not `Direct` (e.g. `Fractional`) was read as
  Cartesian; it now follows VASP's rule (only `C`/`K` mean Cartesian), as POSCAR
  already did.
- A CIF with a block that has no atom sites (`data_global`) failed as a whole;
  such blocks are now skipped.
- PDB: an element in columns 77–78 written in capitals (`FE`, as RCSB files do)
  was taken as the element name `FE`; it is now `Fe`. Blank columns 77–78 gave an
  empty element; the element now comes from the atom name, following the PDB
  column alignment (` CA ` is carbon, `CA  ` is calcium). An `ATOM`/`HETATM` line
  with a bad or missing coordinate was dropped silently; it is now an error naming
  the line. A non-ASCII title no longer crashes the reader.
- CP2K input: section names were matched by prefix, so a `&COLVAR` holding
  `&COORDINATION` before `&COORD` made the read fail (CP2K's own
  `H2O-meta.inp`). An `ABC` inside `&CELL_REF` replaced the `&CELL` one; it is
  now ignored.
- QE input: a namelist written with blanks between assignments
  (`ibrav=0 nat=3 ntyp=1`, legal Fortran) was read as one value, so the `nat`
  check was skipped, a non-zero `ibrav` got through and `starting_magnetization`
  was lost. Blanks and commas now both separate; an `ibrav` or `nat` that does
  not parse is an error.
- **Writing a frame without a cell to `.cif` is now an error** (write `.xyz` or
  `.extxyz`). It used to produce a block ferro itself could not read back.

### `ferro net --export-traj lammpstrj` honours `--units`

The exported dump always wrote velocities and forces in LAMMPS `real` units,
whatever `--units` said: a `metal` dump with `vx = 1.0` came back as `0.001`. The
export now uses the `--units` it was read with, as `convert` does; a trajectory
with velocities or forces and no `--units` is an error naming the flag.
Coordinate-only exports are unchanged.

### `ferro job -s cp2k`: MD ensembles, the CSVR keyword, HSE06

- `--task md` with the default CSVR thermostat wrote `TIMECON_CSVR`, a keyword
  CP2K does not have (it is `TIMECON`), so the input stopped at parsing.
- `--thermostat none` wrote `ENSEMBLE NVT`, which CP2K runs with its default
  Nosé–Hoover thermostat. It now writes `NVE` (`NPE_F` with `--pressure`).
- `--thermostat langevin` put `LANGEVIN` into `&THERMOSTAT TYPE`, which CP2K
  rejects. It now writes `ENSEMBLE LANGEVIN` with `&LANGEVIN GAMMA`. CP2K's
  Langevin ensemble has no barostat, so combining it with `--pressure` is an error.
- `--functional hse06` used the full-range Coulomb operator for its 25% exact
  exchange, a functional that is not HSE06. It now writes
  `&INTERACTION_POTENTIAL` with `POTENTIAL_TYPE SHORTRANGE` and `OMEGA 0.11`.

Regenerate MD and HSE06 inputs made by earlier versions.

### `ferro job -s cp2k`: `--barostat` is replaced by `--pressure`

`--barostat` wrote `PRESSURE 1.01325E+05`, but CP2K reads that keyword in bar:
the run was set to about 10 GPa, not 1 atm. The flag is gone; `--pressure P` gives
the pressure in bar and switches MD to NPT with a flexible cell (`--pressure 1.01325`
is 1 atm). Without it MD stays NVT. Regenerate any NPT input made with
`--barostat`.

### `ferro job` auto-spin: lanthanides and 4d/5d metals

The estimated multiplicity changes for compounds of La–Lu and of the 4d/5d
transition metals. Lanthanides were treated as main-group elements (fluorite
$CeO_2$ came out as multiplicity 9 with `UKS`); they now fill 4f by Hund's rule
($CeO_2$ 1, $Ce_2O_3$ 3, $Gd_2O_3$ 15, $EuO$ 8). 4d/5d ions were estimated
high-spin like 3d ions; they are now low-spin, with $d^8$ square-planar ($K_2PtCl_4$
3 → 1, $RuO_2$ 5 → 3). CP2K and QE inputs generated without `--multiplicity` for
such systems should be regenerated. A new warning names the 4f-in-core case, and
a compound whose oxidation states cannot be balanced (mixed valence such as
$Fe_3O_4$) now says so instead of reporting it as non-ionic.

### `ferro net` cutoffs can be `auto`

`--P-O=auto` takes the cutoff from each input's own g(r) (first minimum behind the
first peak). New; command lines with numbers are unaffected. With `auto` the
`[inputs]` block gains `cutoff` and `g_min` columns and the shared header shows
`P-O=auto`.

### `dataset filter --al6` (bare): the derived cutoff changes

The first-minimum search now works on a 0.10 Å moving average and, inside an empty
gap, takes the gap's midpoint instead of its first bin. The old search could land on
an isolated empty bin in the tail of the peak (2.05 Å instead of 2.57 Å on the
CP2K test trajectory). Datasets filtered with bare `--al6` may keep or drop
different frames; rerun the filter if that matters.

### A CIF without symmetry operations is expanded from its space group

A CIF that named its space group (`_symmetry_space_group_name_H-M 'F m -3 m'`,
an IT number or a Hall symbol) but listed no operations was read as P1: the
asymmetric unit only, e.g. 2 atoms of NaCl instead of 8, with exit code 0. The
symbol is now looked up and expanded. An ambiguous symbol (an origin choice such
as `F d -3 m`) is an error asking for `:1`/`:2`, the Hall symbol, or the
operations. A malformed symmetry operation used to be dropped silently; it is
now an error naming it.

### `traj sq`: no $q = 0$, and a warning below $2\pi/r_{max}$

`--q-min 0` used to give $S(0) = 1$ by fiat, a value disconnected from the
neighbouring points. The transform of a finite box's $g(r)$ has no physical meaning
at $q = 0$, so `--q-min` must now be greater than 0. The `[inputs]` block gains a
`q_trunc` column, $2\pi/r_{max}$, below which the truncation of $g(r)$ dominates
$S(q)$, and a warning is printed when `--q-min` lies below it. With the default
`--r-max 10` and `--q-min 0.1` that warning appears on every run; the data rows are
unchanged.

### `inf` is refused as a range bound; singular cells no longer crash `vanhove` / `map sdf`

`--q-max inf`, `--r-max inf`, `--sigma inf`, `--padding inf` and the like slipped
past the range checks: `traj sq` crashed or wrote a file with only a header and exit
code 0. They are now parameter errors, reported before any file is read, as the
reference already said. A frame whose cell is singular (ASE's convention for 2-D
materials, $c = 0$) crashed `traj vanhove` and `map sdf` with exit code 101 and
aborted the whole batch; it is now an error that skips that input, like every other
command already did.

### Mixed-type DeePMD systems are refused

A system in dpdata's mixed-type layout (`real_atom_types.npy` in its sets) was read
with its placeholder `type.raw`, so every atom became the first element of
`type_map.raw` and `dataset filter` / `merge` wrote that out with exit code 0. Such
a system is now an error naming the set. Convert it to the standard `deepmd/npy`
layout first.

### LAMMPS output: boxes for cell-less structures, orthogonal boxes, boundary flags

Three fixes to the dump and data writers. A structure without a cell used to get a
box of the bounding box's size placed at the origin while the coordinates stayed
put, so atoms sat outside it (and a planar molecule got a box of zero thickness).
The box is now the bounding box widened by 1 Å on every side, around the unchanged
coordinates. An orthogonal cell built from angles was written as triclinic because
$\cos 90^\circ$ is not exactly 0 in floating point; tilts below $10^{-10}$ of the
longest edge are now written as 0, which drops the tilt line from such boxes and
leaves atom lines unchanged. A dump's boundary flags were always `pp pp pp`; they
now follow the frame's periodicity, so a slab reads back as a slab.

### extxyz comment lines are split the way ASE splits them

A bare key without `=` (ASE reads it as `True`) used to glue itself to the key after
it, so a comment line such as `energy=-1.5 is_relaxed Lattice="…" Properties=…`
silently lost its `Lattice` and `Properties`. Bare keys are now read as `T`. Values
in `[…]` or `{…}` and backslash-escaped quotes are understood as well. An
unclosed quote or bracket used to crash ferro and is now an error naming the
frame and line.

### PDB output: one `CRYST1` per model, coordinates in the cell's standard orientation

A multi-frame `.pdb` carried only the first frame's cell, so every frame of an NPT
trajectory read back with frame 0's box. Each `MODEL` is now preceded by its own
`CRYST1`. Because `CRYST1` holds only $a, b, c, \alpha, \beta, \gamma$, a reader
rebuilds the cell with $a$ along $x$ and $b$ in the $xy$ plane; coordinates of a cell
in any other orientation (a POSCAR, for instance) used to be written unrotated and
no longer matched the cell. They are now rotated into that orientation, as ASE does.
LAMMPS cells are already in it, so their coordinates are unchanged. Regenerate
`.pdb` files written from NPT trajectories or non-LAMMPS cells.

## `v0.3.4` — 2026-10-03

This release carries everything since `v0.3.1`: the `0.3.2` and `0.3.3` batches,
which were never released on their own, and the fixes of 2026-10-03. All three
contain breaking changes; read the whole section before upgrading scripts.

### `--metal-units` → `--units real|metal`, required for dumps with velocities/forces

A LAMMPS dump does not record its `units`, and real and metal differ by $10^3$ in
velocity and ~23 in force. The old default (real) silently mis-scaled every
metal-unit dump read without `--metal-units` — which is every DeePMD run.
`--metal-units` is gone; a dump with `vx`/`fx`-type columns now needs
`--units real` or `--units metal`, on every command, or the read fails. Dumps with
positions only are unaffected. Python: `metal_units=True` → `units="metal"`.

| before | now |
|---|---|
| `ferro traj vacf -i t.dump --metal-units` | `ferro traj vacf -i t.dump --units metal` |
| `ferro traj gr -i t.dump …` (dump has `vx vy vz`) | add `--units real` or `--units metal` |

### `--dt` is required for the time-correlation commands; uneven frames are refused

`traj msd`, `vacf`, `rotcorr`, `bondlife` and `vanhove` no longer default `--dt`
to 1.0 fs. It is the time between **stored** frames (MD time step × dump
interval); a forgotten `--dt` used to rescale the time axis and $D$ silently by
the dump interval. LAMMPS dumps now keep their `TIMESTEP`, and when step numbers
are present (dump, CP2K, OUTCAR) a file with a duplicated frame (a restart
written twice) or a changed dump interval is skipped with a message naming the
frames. `convert` to a dump writes the original step numbers.

### A CIF with partial occupancy is an error

`_atom_site_occupancy` was ignored: a mixed site became two atoms at the same
position, silently. Such a file is now refused, naming every partial site.
An unknown (`?`) or malformed coordinate used to put the atom at the origin;
it is now an error naming the site.

### Malformed cube headers are errors

A negative voxel count (Å units) used to give an empty grid and a Bader total of
0 e with exit code 0; an orbital cube's orbital list shifted the whole grid;
surplus data was cut off. All three now fail with a message, except a
single-orbital cube, which is read correctly.

### `traj vanhove`: the `gs` column is now `p_r`, a density in Å⁻¹

The old `gs` was the probability per bin, so its values scaled with `--dr`, and
displacements beyond `--r-max` were dropped while the total still claimed to be
1. The column is now `p_r` $= 4\pi r^2 G_s =$ old `gs` / `dr`, directly comparable
with the Gaussian reference, and `[inputs]` gains `outside_fraction` (the
share beyond `--r-max`, warned above 1 %).

### Neutron scattering lengths: Te, Eu, Hf corrected

Checked entry by entry against the NIST table: Te 5.68 → 5.80 fm, Eu 5.30 →
7.22 fm, Hf 7.77 → 7.7 fm. `total_neutron` changes for systems containing them.
B stays at the $^{11}B$ value (6.65 fm) on purpose, now stated in the manual and
the csv header.

### Single-atom species: self-pair $g(r)$ and $S(q)$ are empty, not 0

With one atom of a species, `gr` for its self-pair was 0 everywhere and $S_{AA}(q)$
oscillated wildly. Both are now empty (NaN); the weighted totals treat that pair
as $S_{AA} = 1$.

### CHGCAR: an unreadable density value is an error

A malformed number inside the density grid used to become 0. It now fails with
its position. Fortran's `0.1234-100` (exponent without `E`) is read correctly.

### `add_vacuum_layer`: thickness is the perpendicular gap

On a tilted axis the vacuum used to be added to the vector length, leaving a real
gap of thickness·cos θ. The gap is now exactly `thickness`, as in ASE.

### `map radius`: radius beyond the minimum-image bound is refused

A `--radius` larger than half the cell's smallest interplanar spacing used to
under-count (only the nearest image); it is now an error naming the frame. The
search window follows each frame's cell, so a shrinking NPT box is fully
covered.

### `-o` is always a path

`--outdir` is gone. `-o` names a **directory** for every command whose run
writes several products (the 13 analysis commands, `map chg-sdf`, `bader`,
`dataset`), and the **output file** for `convert` and `job`, which write
exactly one. A batch tag goes to `-s` / `--suffix`.

| before | now |
|---|---|
| `ferro traj gr -i t.dump -a P -b O -o cmp` | `ferro traj gr -i t.dump -a P -b O -s cmp` |
| `ferro traj gr … --outdir scan` | `ferro traj gr … -o scan` |
| `ferro dataset filter -i raw --outdir clean` | `ferro dataset filter -i raw -o clean` |

`-o cmp` does not fail — it now means *write into the directory `cmp/`*. Check
every script that passed a tag to `-o`.

A missing directory is offered for creation on stderr; **a non-interactive run
(script, CI) must pass `--mkdir`** or it exits with an error.

### `ferro bader` writes beside its input

The three reports default to the **input file's own directory**, not the
current one, and are named after the input stem: `run1/CHGCAR` gives
`run1/CHGCAR_ACF.dat`. VASP calls every charge density `CHGCAR`, so the old
default made two runs overwrite each other. `-o` collects them elsewhere, `-s`
tags them.

### `dataset` product names

`collect` products carry `.db`, `filter` and `merge` products carry `.train`
unless `--ratio` splits them into `.train` / `.valid` / `.test`.

| before | now |
|---|---|
| `sets/run1/` | `sets/run1.db/` |
| `clean/md/` | `clean/md.train/` |

`merge` refuses a mix of split suffixes, and `.valid` / `.test` cannot be split
again. `collect`'s `--outdir` became `--output` (`-o` unchanged), and its `-o`
is optional: without it, products land **beside** each AIMD directory.

### One system per directory

`collect` groups by **directory**, not by file: the `.out` files of one
directory are the restart segments of one run and are reassembled into one
system. Two compositions in one directory is an error, not a dropped frame.

Atom order is **no longer** one of those differences. Every file is sorted into
canonical `(Z, symbol)` order as it is read, so two single points of one
material that merely list their atoms differently now collect into one system.
Products therefore have a different atom order than `0.3.1` produced — training
is unaffected (`type_map.raw` is self-describing, and DeePMD-kit re-sorts by
type on load anyway), but the files are not byte-identical.

### `collect --format`

```bash
ferro dataset collect -i 'sp/*.log' --format cp2k/sp
```

`cp2k/md` | `cp2k/sp` | `vasp/outcar` | `vasp/xml`. The banner is still read;
`--format` overrides it and a mismatch prints one `NOTE:` line. A CP2K file
with no `GLOBAL| Run type` line is now an error naming this flag, where it used
to be read as MD.

### LAMMPS triclinic dump boxes

The three box lines of a **triclinic** dump are written as the bounding box
(`xlo_bound`/`xhi_bound`), which is what the format specifies. Orthogonal cells
are byte-identical to before; triclinic ones were written too small, so OVITO,
ASE and LAMMPS `read_dump` all read the wrong cell. **Regenerate triclinic
dumps written by an earlier ferro.**

### extxyz stress sign

`stress=` follows the ASE convention (positive = tension). The nine numbers are
the negative of what `0.3.1` wrote. `virial=` is unchanged (eV, positive =
compression). A file carrying both is cross-checked and rejected if they
disagree; a 6-component Voigt vector is refused.

### `--plot` is gone

`traj gr`, `sq`, `msd` and `angle` no longer take `--plot`; passing it is now an
`unexpected argument` error. Drop the flag and plot the csv with the scripts in
`scripts/` or your own Python — see [Plotting](plotting.md). The csv products are
unchanged byte for byte.

| before | now |
|---|---|
| `ferro traj msd -i t.dump --dt 1.0 --plot` | `ferro traj msd -i t.dump --dt 1.0` |

### `scripts/plot_net.py --partner` is gone

The two-level stacked bars (Qn hue, $m_X$ shading) were hard to read and have been
removed; `plot_net.py qn` now draws the plain Qn distribution only. `ferro net`
still writes `network_qn_partner.csv`, so filter $Q^n(m\mathrm{Al})$ in pandas.

| before | now |
|---|---|
| `python plot_net.py qn network_qn_partner.csv --partner` | `python plot_net.py qn network_qn.csv` |

### `traj vacf` / `rotcorr` average every origin; trapezoidal integrals

Same cause as `msd` below: `--tau` defaulted to the whole trajectory, so only one time origin was used.

| before | now |
|---|---|
| `--shift N`, `--tau N` | `--shift` removed; `--max-lag N` (default half the trajectory) |
| `diffusion` / `integral`: rectangular sum, too large by $C(0)\,dt/6$ (vacf) and $dt/2$ (rotcorr) | trapezoidal, as GROMACS and MDAnalysis |
| rotcorr: frames without a neighbour still counted in the denominator | only pairs valid at both ends are averaged; lags without any are empty |
| — | new column `vacf_norm` = $C_v/C_v(0)$ |
| `[inputs]` `origins` | `max_lag`, `min_origins`; vacf adds `diffusion_end`, `species`; rotcorr adds `valid_fraction` |

`vanhove` keeps `--tau` and `--shift` for now.

### `traj rotcorr --vector bond`, `--legendre 1|2`

New, nothing to migrate: `--vector bond` follows each centre–neighbour bond of the first frame
(`gmx rotacf -d`) — the way to see tetrahedra ($PO_4$, $SiO_4$) rotate, whose summed bonds cancel.
`--legendre 1` gives $C_1$ (column `c1`).  In the default `sum` mode, bonds that cancel exactly are now
treated as no orientation instead of a vector made of rounding noise.

### `traj msd` averages every origin; `--shift` → `--max-lag`; `msd_x/y/z`

MSD numbers change for every input.  Earlier versions averaged a **single** time origin (the CLI had
no `--tau`, so the window was the whole trajectory) and unwrapped NPT boxes in the lattice view.  Now
every lag averages all origins (FFT) and periodic inputs are unwrapped with the TOR scheme; see
[MSD](analysis/msd.md) for every detail.

| before | now |
|---|---|
| `--shift N` | removed — every frame is an origin |
| lag axis = the whole trajectory | `--max-lag`, default half the trajectory |
| `--fit-range` fractions of the whole trajectory | fractions of the lag axis — the same numbers cover half the time span by default |
| columns `msd_a, msd_b, msd_c` (crystal axes, did not sum to the total in a triclinic box) | `msd_x, msd_y, msd_z` (Cartesian, sum to the total) |
| `[inputs]` `origins` | `max_lag`, `min_origins`; `frames` is now the real frame count |
| Python `ferro.msd(t, shift=, tau=)` | `ferro.msd(t, max_lag=)` |

### MSD fit results moved to `[inputs]`

With several inputs the `msd` header used to show the **first** file's atom count, origins, slope, $D$
and $R^2$ as if they held for the whole batch. The header now keeps only shared parameters; per-input
values are columns of the `[inputs]` list, which also gains `t_lo`, `t_hi`, `points`, `slope`,
`intercept` and the new error `d_err`. Data columns are unchanged. Scripts that grepped `D (total)`
from the header must read the `d_ang2_per_fs` column of `[inputs]` instead.

### New, nothing to migrate

`ferro doc <topic>` (the manual, compiled into the binary; rendered with tables and
formulas on a terminal, the plain source when redirected) · VASP `OUTCAR` and
`vasprun.xml` reading · CP2K single-point reading · `dataset collect --type
inspect` (diagnostics, no dataset) · `--type nep|extxyz` and `--ratio 8:1:1`
on `filter` and `merge` · `--qn` on `net` · `scripts/plot_msd.py` · `traj bondlife` (bond lifetimes and bond formation / breaking events) · `plot_net.py bridge` and `linkmap` · `labels.csv` display names and the `<stem>_data.csv` export in every plotting script.

### Help pages are shorter

Every page is now five sections: what it does, the full parameter table, the
output layout, examples, and a pointer to the manual. Everything else moved
here into the manual. No command line changed.

---

## `v0.3.1` — machine-learning datasets (2026-08-26)

`ferro dataset collect | filter | merge`, DeePMD npy reading and writing, and
the CP2K MD reader. **Purely additive** — no existing behaviour changed.

---

## `v0.3.0` — glass network rework (2026-08-20)

Three rounds of breaking changes released together.

### `ferro net`: six tables, renamed and restructured

| before | now |
|---|---|
| `bridge` | `qn` |
| `partner` | `qn_partner` |
| `oxy` | `ligand_type` |
| `cn` | `coordination` |
| `mean` | removed |
| — | `composition` (new) |

`net qn` and `net type` are gone; `net` is a single leaf command. The number in
a non-Qn former's label is now its **coordination** number (`Al_4` = four
coordinated), not its bridge count.

### `ferro net`: `n` counts homopolar bridges only

The Qn convention follows the literature's $Q^n_m$: **`n` counts P–O–P bridges
only**, heteropolar ones go to the `m_<X>` columns of `qn_partner`, and the
total is `n + sum(m)`. **Every number in the `qn` table changed** — one
reference run moved from 40.4 % `P-Q3` to 0.27 %, and `mean_qn` from 2.40 to
0.95. Plots and comparisons built on the old numbers have to be redone.

### `ferro traj`: product names carry the selection

`gr.csv` became `gr_P-O.csv`, and `gr_all.csv` when nothing is selected. All
six commands changed, including the unselected case.

`traj sq` lost `-a` / `-b` / `-x` / `-y`: every pair is always written, because
the partials sum back to the weighted totals and keeping one pair would hide
exactly that. Filter columns in pandas instead.
