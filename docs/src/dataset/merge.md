# Merging Datasets

`ferro dataset merge` combines DeePMD systems of the same composition into one,
shuffles them, and cuts the result into sets.

```bash
ferro dataset merge -i data/*.train -o merged
ferro dataset merge -i data/*.train -o merged --seed 42
ferro dataset merge -i data/*.train -o merged --mode by-source
ferro dataset merge -i clean/* -o merged --set-size 250 --dir-suffix .train
```

## Parameters

| Flag | Default | Description |
|---|---|---|
| `-i <DIR>...` | | the system directories to combine; globs are supported |
| `-o <DIR>` | | output root directory, one subdirectory per composition |
| `--mkdir` | | create `-o` without asking (required when there is no terminal) |
| `--mode <MODE>` | shuffle | `shuffle` \| `by-source` |
| `--seed <N>` | 666 | the shuffle seed, in both modes |
| `--set-size <N>` | 400 | frames per output set; 0 means no splitting |
| `--dir-suffix <EXT>` | see right | force the output directory suffix, used as given in both modes (`.db` included, no `.train` appended): `.` followed by letters, digits, `_`, `+` or `-` (`.train`).  By default: inherit the suffix when the group shares one, use `.train` when none has one; **a mixture of different parts errors out** rather than labelling test data as a training set |
| `--type <WHAT>` | deepmd | as in `filter`; `nep` and `extxyz` are refused with `--mode by-source` |
| `--ratio <A:B:C>` | | as in `filter`, per group; refused with `--mode by-source`, with `--dir-suffix`, and on inputs already split |
| `--overwrite` | | allow writing into an existing non-empty directory |

## Grouping is by content, not by name

`init.011` tells you nothing reliable about what is inside it. Systems are
grouped by their **per-atom element sequence**, so two of them merge exactly
when they hold the same atoms — and systems of different composition separate
automatically, however they are named.

The output directory is `<natoms>_<formula>`:

```
Al2ZnO4_1.000_0300K.train  ┐
init.011                   ├─→  7_Al2O4Zn.train
whatever                   ┘
```

Subscripts are **actual counts, not reduced** — `Al96O192Zn48` is 336 atoms —
and the atom-count prefix makes `ls` group systems of equal size together.

The suffix is inherited when every input in the group shares one of `.train`,
`.test`, `.valid`, and `--dir-suffix` overrides it. Otherwise:

| the group's inputs | the merged name gets |
|---|---|
| all share one split suffix | that suffix |
| none carries one — including a group of `.db` systems straight from `collect` | `.train` |
| mixes two different split suffixes | **an error** |

A group of `.db` inputs counts as "none": `.db` marks where the data came from,
not which part of a split it is, so it is stripped and the merged set is named
`.train` like any other unsplit product. Mixing `.train` with `.test` is refused
rather than defaulted, because the merged set would belong to neither and
silently calling it training data is the expensive mistake.

## Atom order is canonicalised

Systems of one composition may still list their atoms in different orders and
carry different `type_map` orders. Merging sorts every system into one canonical
order — **(Z, symbol)** — and permutes the per-atom arrays along with them:

| Data | On reorder |
|---|---|
| `coord`, `force` | permuted with the atoms |
| `box`, `energy`, `virial` | untouched — independent of atom numbering |

A DP model is invariant under atom renumbering, so this changes notation rather
than physics; it is the same thing dpdata does with `sort_atom_names` plus
`sort_atom_types`. `type.raw` and `type_map.raw` are rewritten to match.

**ferro sorts by (Z, symbol) where dpdata sorts alphabetically.** Both are
self-describing through `type_map.raw`, and (Z, symbol) is what `collect` writes
and what `ferro traj gr` groups by — internal consistency wins over matching
dpdata's choice.

## The two modes

### `--mode shuffle` (default)

Everything of one composition is concatenated, shuffled with `--seed` (default
666, so a run without the flag is still reproducible), then cut into sets. Every
set holds a mix of whatever went in — temperatures, compressions, sources.

### `--mode by-source`

No mixing across systems. Each system is shuffled with `--seed` and cut into
sets **on its own**, so a set never straddles two systems and every `set.NNN`
stays traceable to one condition. The shuffle stays inside the system: without
it a set would be a run of consecutive MD frames, and a held-out set would be
one stretch of the trajectory rather than a sample of it. The mapping is written
to `sets_source.txt`:

```
# set  frames  source
set.000  400  data/run300K.train
...
set.004  400  data/run300K.train
set.005  250  data/run500K.train
set.006  250  data/run500K.train
```

Merging a 2000-frame and a 500-frame system at `--set-size 400` gives 5 + 2
sets. The point is that each set stays identifiable: if every input is one
condition — a temperature, a compression — then every set remains a clean
hold-out of that condition, and picking a validation split means picking a set.

Pick `shuffle` instead when you want every set to be statistically like every
other.

`filter --shuffle` and `merge --mode shuffle` are one or the other, not a sequence: shuffle in `merge` to
get sets that mix several sources, in `filter` when the dataset goes straight to the trainer.

## The remainder is spread, in both modes

500 frames at `--set-size 400` give **250 + 250, not 400 + 100**. A lopsided
pair is worse both for training balance and for using a set as a validation
split — and a trailing set of a dozen frames is useless as either.

## What gets written: `--type`

Same three values as `ferro dataset filter`: `deepmd` (default, a system
directory), `nep` (one `.xyz` per composition, stress as `virial=`) and
`extxyz` (one `.extxyz`, stress as `stress=`). `--type nep` and `--type extxyz`
are refused together with `--mode by-source` — that mode's whole product is set boundaries, and an
extxyz file has no sets to put them on.

## Splitting: `--ratio`

`--ratio 8:1:1` is train:valid:test and `9:1` is train:test, exactly as in
`ferro dataset filter`: the numbers are weights rather than fractions,
membership comes from the shuffled order (seeded per group by its output name, without `.train`), each part
is written in frame order, and the suffix `.train` / `.valid` / `.test` goes on the output name.

Three combinations are refused before the first system is read:

| refused | why |
|---|---|
| `--mode by-source` + `--ratio` | that mode exists to keep set boundaries on system edges; a frame-level split breaks exactly that |
| `--dir-suffix` + `--ratio` | both name the output suffix |
| inputs already ending in `.valid` / `.test` | carving a training set out of held-out data destroys what it was held out for |

`.train` inputs are accepted: re-splitting a training set is a normal thing to
want, and the suffix is replaced rather than stacked, so no product is named
`X.train.test`. The common accident the last row
catches is `merge -i 'data/*.test' --ratio 9:1`.

## The pipeline

```
ferro dataset collect  -i md.out    -o raw      # AIMD  -> dataset
ferro dataset filter   -i raw       -o clean    # drop bad frames
ferro dataset merge    -i clean/*   -o merged   # combine + shuffle + resize
ferro dataset merge    -i clean/*   -o nep --type nep --ratio 9:1
```

The first three steps read and write the same DeePMD directory format and never
modify their input; the last one leaves that format for GPUMD/NEP, which is the
end of the chain rather than a step in it.
