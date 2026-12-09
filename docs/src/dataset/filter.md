# Filtering a Dataset

`ferro dataset filter` drops low-quality frames from DeePMD system directories
and writes the survivors as a new dataset. **The input is never modified.**

```bash
ferro dataset filter -i raw                      # look, write nothing
ferro dataset filter -i raw -o clean
ferro dataset filter -i raw -o clean -f 15 --s-max 8
ferro dataset filter -i raw -o clean -N 500 --set-size 250
```

`-i` takes system directories or a directory holding them — a directory
containing `type.raw` is taken as a system and not descended into. `-o` is the
output **root**; each system is rebuilt under its path relative to `-i`, so
`raw/500K/a.train` becomes `clean/500K/a.train` and two systems with the same
name under different parents cannot overwrite each other. With several `-i` the
path is taken relative to their deepest common parent: `-i runs/a/md runs/b/md`
gives `clean/a/md.train` and `clean/b/md.train`, not two `md`. A system reached
through more than one `-i` (`-i raw raw/500K`) is filtered once.

A `.db` suffix — what `collect` puts on raw collected data — is **stripped**
before the output is named, so `raw/500K/a.db` becomes `clean/500K/a.train`
rather than `clean/500K/a.db.train`. `.db` says where the data came from, not
which part of a split it is, so it never stacks with `.train` / `.valid` /
`.test`.

**Omitting `-o` is the read-only mode.** It reports and writes nothing, which is
how you choose the thresholds before committing to them.

## Parameters

| Flag | Default | Description |
|---|---|---|
| `-i <DIR>...` | | system directories, or a directory containing them (`type.raw` is searched for recursively) |
| `-o <DIR>` | | output root directory, rebuilt along the path relative to `-i` (several `-i`: their common parent); **omitting it means read-only** |
| `--mkdir` | | create `-o` without asking (required when there is no terminal) |
| `-f, --f-max <EV_PER_A>` | 20.0 | drop the frame when the largest force **vector magnitude** in it exceeds this; 0 disables |
| `--s-max <GPA>` | 10.0 | drop the frame when the largest absolute value among its 9 stress components exceeds this; 0 disables |
| `--oo-min [<DMIN>]` | off / 2.0 when bare | drop the frame when its smallest O–O distance falls below this; 0 disables |
| `--al6 [<RCUT>]` | off / automatic when bare | keep only frames containing a 6-coordinate Al; given bare, the cutoff is the outer edge of the first Al–O RDF shell |
| `--start <N>` | 0 | start of the range (the index among the **surviving frames**, 0-based and inclusive) |
| `--end <N>` | last frame | end of the range (0-based, **inclusive**) |
| `--stride <N>` | 1 | take one out of every N surviving frames |
| `-N, --number <N>` | | take this many frames at even intervals, both ends included; mutually exclusive with `--stride` |
| `--shuffle` | off | shuffle before writing, **after every criterion and after the frame sampling** |
| `--seed <N>` | 666 | the seed for `--shuffle` and for the `--ratio` split; giving it with neither errors out |
| `--set-size <N>` | 400 | frames per output set; 0 means no splitting |
| `--type <WHAT>` | deepmd | `deepmd` (system directory) \| `nep` (one `.xyz` per system, stress as `virial=`) \| `extxyz` (one `.extxyz`, stress as `stress=`) |
| `--ratio <A:B:C>` | | split each system train:valid:test (`8:1:1`) or train:test (`9:1`); weights, not fractions |
| `--overwrite` | | allow writing into an existing non-empty directory |

## The funnel

```
all frames -> |F|max -> |σ|max -> min d(O-O) -> Al6 -> [start:end:stride|number] -> shuffle
```

| Criterion | Flag | Default | Quantity |
|---|---|---|---|
| force | `-f`, `--f-max` | 20 eV/Å | largest force **vector magnitude** over the atoms of a frame |
| stress | `--s-max` | 10 GPa | largest **absolute value among the 9 stress components** |

A threshold of `0` switches that criterion off. An explicit zero says "do not
judge", which no small positive number can express.

The stress criterion catches both diagonal and shear outliers, and in practice
it flags different frames than the force one — they are two independent checks,
not one plus a redundancy. Whether that holds for *your* data is exactly what
the report answers.

Stress is recovered as `virial / volume` with the volume from `|det(box)|`; a
DeePMD system carries no `volume.npy`. `--s-max` is given in GPa for convenience and
converted internally to eV/Å³.

A system without `virial.npy` (common for cluster or non-periodic data) cannot be
judged on stress. Left at its default, the stress criterion is then switched off
for that system alone, with a `FerroNote`; the same goes for `-f` and a system without
forces. Giving `--s-max` or `-f` explicitly means "judge this", so a system lacking the
label is then an error.

## The range counts survivors

`--start` / `--end` / `--stride` / `-N` operate on the frames that **passed the
quality criteria**, not on original frame numbers. `--start 10` means "the 10th
surviving frame" — the only reading that stays meaningful after an unknown
number of frames were dropped.

`--end` is 0-based and **inclusive**, matching `ferro convert`. `--stride` is a
spacing, `-N` is a total; they are mutually exclusive, and `-N` always takes
both endpoints.

## Reading the report

Three tables account for the selection itself:

| Table | What it says |
|---|---|
| `[funnel]` | how many frames each step left, in execution order |
| `[criteria]` | per criterion: frames flagged, and how many of those **no other criterion flagged** |
| `[overlap]` | frames flagged by both members of each criterion pair |

**The exclusive count is the one that matters.** The funnel alone cannot tell a
useful criterion from a redundant one, because each step only reports on what
the previous step left — a criterion that merely re-catches another one's frames
still looks productive there. An exclusive count near zero means the criterion
is not earning its place.

A real example, on a 2000-frame AIMD dataset with `-f 3 --s-max 0.2`:

```
[criteria]
  criterion  flagged  exclusive
  force      1978     0
  stress     2000     22
[overlap]
  a      b       both
  force  stress  1978
```

Every frame `force` flagged was also flagged by `stress`. At these thresholds
the force criterion contributes nothing, and the funnel — which would show
`2000 → 22 → 0` — hides that completely.

## Frame order

Kept frames stay in **trajectory order** unless `--shuffle` is given, and the
shuffle runs **last** — after every criterion and after `--stride` / `--number`.

That order is not arbitrary. "Take every 3rd frame" says nothing about a
shuffled sequence, so sampling has to see time order; and once shuffled, time
order cannot be recovered. Sorting the kept frames of a `-N 500 --shuffle` run
back into order gives exactly the same `[0, 4, 8, … 1999]` as the run without
it — the shuffle changes the write order, not which frames were chosen.

`--seed` (default 666) makes it reproducible. It is rejected when neither
`--shuffle` nor a split ratio is given, rather than silently ignored.

Shuffling here and shuffling in `ferro dataset merge` are **alternatives, not a
sequence**: shuffle in `merge` when sets should mix several sources, shuffle
here when this dataset goes to a trainer as it is.

## Output

Survivors are split into sets of `--set-size` frames (default 400, `0` keeps one set). The remainder is
spread across the sets rather than left as a stub: 410 frames at `--set-size
400` give 205 + 205, not 400 + 10, because a set of ten frames is useless as a
validation split.

Writing into an existing non-empty directory requires `--overwrite`. Two systems
that would write the same product — `a`, `a.db` and `a.train` side by side all
become `a.train` — are an error before anything is read, `--overwrite` or not.

A split is never left mixed with an earlier one, since a valid / test part from another draw shares frames
with the new train:

- With `--ratio`, every part counts, including one this split leaves empty. Without `--overwrite`,
  an old `a.valid` refuses `--ratio 9:1`. With `--overwrite`, the old `a.valid` is removed.
- Without `--ratio`, an old `a.valid` or `a.test` beside `a.train` is an error,
  `--overwrite` or not: remove it, or give another `-o`.
- If one part fails to write, the parts already written for that system are removed with it.

`merge --mode shuffle` follows the same rules.

### What gets written: `--type`

| `--type` | product | stress carried as |
|---|---|---|
| `deepmd` (default) | one **system directory** per input | `virial.npy`, eV |
| `nep` | one **`.xyz` file** per input | `virial=`, eV |
| `extxyz` | one **`.extxyz` file** per input | `stress=`, eV/Å³, ASE sign |

`nep` and `extxyz` differ only in that key. GPUMD reads either but prefers
`virial` when a file carries both, so the NEP path writes that one; `extxyz` is
the neutral choice for anything ASE-flavoured. `--set-size` does not reach
either of them — an extxyz file has no sets. The NEP file is named `.xyz`, as GPUMD's
`train.xyz` is; ferro itself reads a `.xyz` as plain XYZ, so read it back with
`--format-in extxyz`. The `extxyz` file is named `.extxyz` and reads back whole.

A NEP run wants a single `train.xyz`, while this writes one file per system.
Concatenating them is a `cat`, and keeping them apart until then is what lets
you drop one source without re-running:

```bash
ferro dataset filter -i raw -o nep --type nep --ratio 8:1:1
cat nep/*.train.xyz > train.xyz
cat nep/*.test.xyz  > test.xyz
```

### Splitting: `--ratio`

`--ratio 8:1:1` is train:valid:test. Two fields mean **train:test** — `9:1`
holds out a tenth for testing and no validation set, which is the pair a NEP
run asks for. The numbers are **weights, not fractions**: `8:1:1` and
`80:10:10` are the same split, and nothing has to sum to one.

Without `--ratio` nothing is split. The suffix goes on the output name, which
is dpgen's and dpdata's convention:

```
clean/
├── sysA.train/     ┐ --type deepmd
├── sysA.valid/     │
├── sysA.test/      ┘
└── sysB.train.xyz    --type nep
```

Membership is drawn from a **shuffled** order. Taking the tail instead would
hand the test set one contiguous stretch of a single state — the end of the
run. Each part is then written back in frame order, so the same `--seed`
reproduces the same files byte for byte. The order of each system is drawn from
`--seed` mixed with the system's path under `-o` (`a/md` for `sets/a/md.db`,
without `.db` / `.train`), so two systems of equal frame count do not get the
same frame numbers, not even `a/md` and `b/md`, and a system keeps its split
whatever `-o`, its input suffix or the other inputs are. `--shuffle` is not
seeded per system: systems of equal kept frame count get the same permutation.

A share too small to reach one frame still gets one: asking for a validation
set and receiving an empty one is worse than a rounding surprise. A split that
would leave no training frames is an error naming the system.

`--ratio` on an input that is already the `.valid` or `.test` part of a split
is refused before the first system is read: splitting it again would carve a
training set out of held-out data. A `.train` input is split like any other.

Every run prints the three parts by name with their frame counts, so a `9:1`
read the wrong way round shows up on the first line of output rather than in a
mislabelled dataset.

> **What a frame-level split cannot fix.** Neighbouring frames of one MD run are
> highly correlated, so a held-out frame usually has a near-twin in the training
> set and the score reads optimistic. The honest estimate holds out **whole
> systems** — separate runs, separate conditions. Do that by filtering the
> sources separately and keeping one aside.

### The report files

With `-o`, all seven tables are also written as CSV, flat in the output root:

```
clean/
├── 49Z49P02A_0.950_0300K.train/   the filtered systems, one per input
├── 49Z49P02A_0.950_1000K.train/
├── filter_funnel.csv          ┐
├── filter_criteria.csv        │ the selection
├── filter_overlap.csv         ┘
├── filter_min_oo.csv          ┐
├── filter_al6.csv             │ the diagnostics
├── filter_al_cn.csv           │
└── filter_rcut_scan.csv       ┘
```

They go through the same writer as every other ferro product, so each carries a
`#` header with the shared parameters and an `[inputs]` list of the systems, and
`pandas.read_csv(comment="#")` reads them directly. Several systems stack into
one file with a `system` column holding the path **relative to `-i`** — nested
systems `a/md` and `b/md` share a leaf name and would otherwise be
indistinguishable once stacked.

Statistics that differ from system to system go in `[inputs]` as columns, one
row per system, rather than in a table's header, where only the first system's
values would survive stacking. These are the quantiles of the per-frame minimum
O–O distance (`min_oo_min`, `min_oo_p1`, `min_oo_p50`, `min_oo_p99`,
`min_oo_max`, `min_oo_mean`; with `--oo-min`) and the Al–O cutoff actually used
(`al6_rcut`; with `--al6`).

They sit flat in the root rather than in a `report/` subdirectory on purpose: a
later `ferro dataset merge -i clean/*` keeps only directories, so the CSVs are
filtered out by themselves, while a `report/` directory would be picked up as a
system candidate.

**Without `-o` nothing is written at all** — every table is printed instead, the
four diagnostics included. With `-o` the diagnostics are written but not printed,
since a few dozen lines of them would scroll the destination path away.

## The two geometric criteria

Force and stress are the first-line rules, on by default. These two are optional
and independent — both, either, or neither.

### `--al6` — keep frames containing a 6-coordinated Al

"Keep frames containing at least one $Al^6$" and "drop frames containing none" are
the same rule; ferro expresses it as the latter so all four criteria share one
sense and the cross-tabulation stays a single table.

Coordination comes from the **same classifier `ferro net` uses**
(`classify_with_cell`), so the number means the same thing in both commands. Only
the Al–O cutoff is needed: Al is not in the default $Q^n$ element set `{B,P,Si}`,
so it takes the "non-Qn former" branch where the label's digit *is* the
coordination number.

The cutoff can be derived. Bare `--al6` takes **the first minimum of the Al–O
g(r) past its first peak** — the outer edge of the first coordination shell —
computed per system, because compositions differ and so do shell positions. The
search is the one `ferro net --Al-O=auto` uses (the peak is the highest point of a
0.10 Å moving average, the minimum is searched on the same average; inside an
empty gap, its midpoint), see
[network analysis](../analysis/network.md#automatic-cutoffs-auto). On
the reference system that gives 2.45 Å against the 2.4 Å normally used by hand.
A system whose Al–O g(r) never comes back to 1 behind the first shell has no trough
to cut at: it is an error for that system, and `--al6` needs a number.
The value is always printed, and the mean over systems reported at the end: a
cutoff that decides which frames die must not be an invisible number.
Check the printed peak position on data with collapsed frames: an Al–O contact
well below 1 Å makes a spike that stays the highest point even after averaging,
and the cutoff then lands right behind it. Give `--al6` a number for such data.

A system without Al or without O has no Al–O pair to judge: `--al6`, bare or with a
number, is switched off for that system alone, with a `FerroNote`, and its frames stay;
its `al6_rcut` in `[inputs]` is empty, and the report header says so. This is how
`ferro net` treats an input lacking a pair.

### `--oo-min` — drop frames with a too-short O–O contact

**This one has no automatic form and always needs an explicit value** (bare
`--oo-min` uses 2.0 Å). The reason is structural, not an omission:

| pair | first peak | first minimum past it | depth there |
|---|---|---|---|
| Al–O | 1.81 Å | **2.41 Å** | 0.23 |
| P–O | 1.51 Å | 2.25 Å | 0.08 |
| O–O | 2.55 Å | 3.77 Å | **0.72** |

The peaks were measured with the earlier rule (first maximum after g(r) passes 1);
the current one moves them by about a bin.

O–O does not bond, so its g(r) has no coordination shell — the "first minimum"
is a shallow feature almost 4 Å out. And healthy frames have their smallest O–O
distance *below* the first O–O peak (1.77–2.14 Å against a peak at 2.55 Å). The
threshold you actually want comes from the RDF of **broken** data: the trough
between the collapse peak and the normal one. That trough does not exist in data
that is still good, which is why no amount of analysis of a healthy dataset can
produce it.

## The diagnostics

Four more tables help pick those two values. They are always computed: on
1110 frames of 302 atoms they cost no measurable wall time (0.23 s with them
against 0.28 s without — the work is spread over every core), and a table that
exists only in read-only mode is a table that never reaches an archive.

**The cutoff scan is the important one.** It counts Al6 at seven cutoffs, the
`--al6` one ± 0.3 Å in 0.1 Å steps (those past the minimum-image bound are
left out), on at most 200 evenly spaced frames. On one reference system its
first, middle and last rows read

```
rcut  frames_pct  per_frame
2.15  0.9         0.01
2.45  13.1        0.14
2.75  41.4        0.46
```

and on another it is a flat 100% from 2.1 to 2.6 Å. A steep column means the
selection is decided by the cutoff rather than by the structure. **The same
table says opposite things about the two systems** — which is exactly why it is
worth printing rather than baking a number into the code.

The `min d(O-O)` table reports the **distribution** — quantiles and a histogram
— rather than a count below the threshold. A count cannot tell an outlier tail
from a smooth spread, and only the first is worth filtering away. Note also that
this quantity is an *extreme-value* statistic: its location shifts with the
number of O atoms in the cell (64 O gave a mean of 2.40 Å, 201 O gave 2.00 Å for
the same kind of glass), so a threshold carried over from another system means
very little.

## Limits

- Cutoffs beyond the minimum-image bound of the tightest frame (NPT boxes shrink) are rejected; further
  image shells are not scanned.
- Extra keys such as `atom_ener.npy` are reported on read and not written.
- Mixed-type systems (dpdata `deepmd/npy/mixed`: a set holding `real_atom_types.npy`) are refused by
  `filter` and `merge`; convert to the standard `deepmd/npy` layout first.
