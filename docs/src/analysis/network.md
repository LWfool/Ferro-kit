# Glass Network Analysis (`ferro net`)

`ferro net` builds the glass network topology frame by frame over an MD trajectory, assigns every
atom a **structured type**, and accumulates the distributions over the whole trajectory.  The output is six long tables plus an optional labelled trajectory.

| Quantity | Table | Meaning |
|---|---|---|
| **Structural composition** | `composition` | one species per row: `P-Q2` `Al_4` `O_b` `Zn_4`, each as a fraction of its own element |
| $Q^n$ distribution | `qn` | the **homonuclear** connection count $n$ of a $Q^n$ network former (P–O–P), the $n$ of the literature's $Q^n_m$ |
| Heteronuclear bridge decomposition | `qn_partner` | the table above split one dimension further by partner element, i.e. $Q^n(m\mathrm{Al})$ |
| Ligand classification | `ligand_type` | `O_f` / `O_n` / `O_b` / `O_t`, with the partner elements given as data columns |
| Coordination number | `coordination` | the total coordination-number distribution of network formers and modifiers |
| Linkage statistics | `linkage` | the ligand element of every bridge and the site state at both of its ends |

`composition` is a **summary of the other tables**, not a new measurement: read it to take in the structural
composition of the glass at a glance, and go to the source tables when the partner decomposition or the state at both ends is needed.

> **$Q^n$ is reported only for $Q^n$ elements.** $Q^n$ is the notation for tetrahedral network formers, so by
> default only `B` / `P` / `Si` appear in the `qn` and `qn_partner` tables; **network formers such as Al
> are characterised by coordination number** (written Al[4] / Al[5] / Al[6] in the literature).  They still
> take part in the bridging-oxygen decision, in `ligand_type` and in `linkage` — what they leave is only the *rows* of those two tables.  `--qn` replaces this list as a whole.

---

## Theory

### Deciding which atoms are bonded

A cutoff radius is the bonding criterion: two atoms are bonded when the distance between them is below
the cutoff.  Distances use the minimum-image convention, which supports orthorhombic and triclinic cells:

$$d_{ij} = \bigl|\mathbf{r}_{ij} - \mathbf{M}^\mathsf{T} \cdot \text{round}\!\left((\mathbf{M}^\mathsf{T})^{-1}\mathbf{r}_{ij}\right)\bigr|$$

with the lattice vectors as the rows of $\mathbf{M}$ and $\mathbf{r}_{ij}$ a column vector.

The minimum image is exact only for distances up to half the smallest interplanar spacing of the cell; a cutoff (the largest one given) beyond that bound in **any** frame (NPT boxes shrink) is rejected with the frame named, rather than silently missing neighbours in further images.

The analysis requires a cell (PBC) on every frame and the same composition on every frame; an input that breaks either errors out and is skipped. Fractions average over all frames, so a frame with fewer atoms of an element would dilute them.

### The three roles

The parameters split the elements into three classes, and everything below rests on that split:

| Role | Where it comes from | Takes part in |
|---|---|---|
| **network former** | the left-hand side of `--<F>-<L>=<Å>` | number of bridges, coordination number, ligand classification, linkage statistics |
| **ligand** | the right-hand side of `--<F>-<L>=<Å>` | ligand classification |
| **modifier** | declared with `--modifier`; its cutoffs also use `--<M>-<L>=<Å>` | coordination number **only** |

Keeping modifiers out of the ligand classification is the entire reason this parameter exists: a Zn sitting
next to a non-bridging oxygen must not turn that oxygen into a bridging one.  Declaring a modifier without
giving it a cutoff errors out at once — letting it pass silently would make it count as a network former, and the whole oxygen classification would shift with it.

### Ligand classification

For every ligand atom $k$, count its network-former neighbours $n_k$:

| $n_k$ | Label | Meaning |
|---|---|---|
| 0 | `O_f` | Free — bonded to no network former |
| 1 | `O_n` | Non-bridging ligand |
| 2 | `O_b` | Bridging ligand |
| ≥3 | `O_t` | Tricluster — a three-coordinate ligand, common in Al-bearing glasses |

**The label carries no partner element.** Both `P–O–P` and `P–O–Al` are labelled `O_b`; the two are told
apart by the `former_a` / `former_b` **data columns** of the `ligand_type` table.  The label stays plain and the
statistics stay complete, which decouples the two: the label is for structure files, the partner decomposition is for analysis.

### Two quantities that must be kept apart: number of bridges and coordination number

For every network-former atom $i$:

$$n_i^\text{bridge} = \bigl|\{k \in \text{neighbors}(i) : n_k \ge 2\}\bigr|,
\qquad
\mathrm{CN}_i = \bigl|\text{neighbors}(i)\bigr|$$

**The number of bridges counts bridging ligands only; the coordination number counts every ligand inside
the cutoff**, non-bridging ones included.  A three-coordinate ligand does count towards the number of
bridges (it does connect that former into the network), at the price of $\sum(\text{bridges}) \neq 2 \times |\text{O\_b}|$ — one `O_t` is counted once by each of its three sides.
Its per-element mean is the `mean_n_bo` column of `[inputs]`, next to `mean_cn`.  Neither is $Q^n$:
$n$ in the `qn` table counts homonuclear connections only (see below).

> **Their being equal is a property of the system, not a definition.** A network former with no
> non-bridging ligand makes $n^\text{bridge} = \mathrm{CN}$ hold everywhere.  That is exactly the case for
> Al in the reference trajectory (the `ligand_type` table has no `O_n, Al` row at all), so its
> `mean_n_bo` and `mean_cn` are equal (`Al=4.12` both).  Switch to a system where Al carries non-bridging oxygens and the two part ways at once.  Whenever you read "the coordination number of Al", take it from `coordination`.

### $Q^n$ is only for $Q^n$ network formers

$Q^n$ is the notation for tetrahedral network formers: on a site whose coordination number is essentially
fixed, one number says everything about how it is connected.  Al does not meet that premise — its coordination number is itself one of the quantities to be reported.  Hence:

| | Appears in `qn` / `qn_partner` | Number in the label | Characterised by |
|---|---|---|---|
| $Q^n$ network former (B, P, Si by default) | yes | $n$ (homonuclear connection count) | the $Q^n$ distribution |
| other network formers (Al, …) | **no** | **coordination number** | the `coordination` table |
| modifiers (Zn, …) | no | no suffix | the `coordination` table |

B is in the default list although its coordination is not fixed (B[3] / B[4]): borate $Q^n$ is still the usual
notation, and B's coordination number is in the `coordination` table and the `cn_*` columns of `linkage`
all the same.  Leave B out of `--qn` to have it labelled by its coordination number, as Al is.

The list is a **default**: `--qn Si,Al` replaces it as a whole rather than adding to it — whether an element
counts as a $Q^n$ network former is a property of the system: in aluminosilicates people do report $Q^n(m\mathrm{Si})$ for Al.

### $n$ counts homonuclear bridges only — the statement used in the literature

This is **the column most easily misread**; please finish this section before using `qn`.

In the extended notation $Q^n_m$ of the literature (written $Q^n(m\mathrm{Al})$ for aluminophosphates,
$Q^n(m\mathrm{B})$ for borophosphates, and $P^n_{m\mathrm{Al},x\mathrm{B}}$ with several heteronuclear partners):

| Symbol | What it counts |
|---|---|
| $n$ | **homonuclear** bridging connections: P–O–P |
| $m_X$ | **heteronuclear** bridging connections: P–O–Al, P–O–B … |
| total bridging connections | $n + \sum_X m_X$ — **not** $n$ |

> arXiv 2510.13545: *"'n' denotes the total number of bridging oxygen connections involving P–O–P and
> P–O–Si bonds, and 'm' and 'x' specify the number of aluminum and boron connections with phosphate."*
> Reading $n$ as the total bridge count is a known misconception: $n$ and $m$ come from two different NMR
> experiments, and species with $m>n$ such as $Q^0(3\mathrm{B})$ and $Q^1(2\mathrm{Al})$ are common.

**The total bridging-oxygen count is still available**: the `[inputs]` block gives `mean_n_bo` next to `mean_qn`.

> **Si and B follow the same rule — and here it departs from the usual silicate / borate $Q^n$.**
> For every element on the `--qn` list, $n$ counts homonuclear bridges only: Si–O–Si for Si, B–O–B
> for B. In most silicate and borate work $Q^n$ means the total number of bridging oxygens on the
> tetrahedron, whatever sits on the other side. The two agree only when the system has no other
> network former; in an aluminosilicate or a borosilicate ferro's Si $n$ is smaller. To compare with
> such a paper, add the heteronuclear connections: total $= n + \sum_X m_X$ from `qn_partner` (or
> read `mean_n_bo` for the average).

- `qn=1, m_Al=2` → $Q^1(2\mathrm{Al})$, three bridges in total
- `qn` is the **marginal** of `qn_partner` over the `m_` columns (count and fraction close exactly)

**The partner decomposition is not encoded into `label`.** With several network formers the label would
grow into `P-Q1(2Al,1B)`, whereas the `qn` table exists precisely to be scanned at a glance; the `m_<X>`
columns are what filtering and plotting are for.  The literature itself uses subscript positions in $P^n_{m\mathrm{Al},x\mathrm{B}}$ rather than a string of parentheses.

**A former's same-element links are `qn`, never `m_`**: `m_P` on a P row would be identically
equal to `qn`, a duplicate.  It is fully determined by `qn` and is not an independent grouping dimension, so leaving it out keeps the closure above intact.

With the default `--qn`, Al is a **partner here, not a subject**: it has no row of its own, but the `m_Al` column is there as usual.
With two Qn formers present (`--qn P,Al`, or B and P under the default), each one's column exists
for the other's rows, and on its own rows it is 0: a count, so $n + \sum_X m_X$ holds on every row.

Do not rebuild a `qn` row's `sd` by summing `qn_partner` rows: the variance of a sum of correlated terms is
not the sum of the variances, and summing gives a fluctuation where there is none.

**A tricluster ligand is counted by connections.** A ligand bonded to three network formers connects the
site in question to **two** partners, so it contributes 2 rather than 1 — the literature counts *connections*,
not bridging oxygens.  As a result $n + \sum_X m_X$ can **exceed** the bridging-oxygen count (`mean_n_bo`),
and the excess is exactly the tricluster bridges.  This is also what lets $Q^n_m$ work as an unambiguous label: counting by bridging oxygens would leave $\sum m$ short.

This decomposition **cannot be recovered from the `linkage` table**: two P–O–Al bridges may come from one
P with $m_\mathrm{Al}=2$, or from two P with $m_\mathrm{Al}=1$.  `linkage` counts bridges, `qn` counts atoms.

### Linkage statistics

Every ligand bonded to ≥2 network formers records one entry:

$$(\underbrace{\text{element},\; n_\text{homo},\; \text{CN}}_{\text{A end}}),\;
  (\underbrace{\text{element},\; n_\text{homo},\; \text{CN}}_{\text{B end}}),\;
  \text{ligand element},\; n_\text{formers}$$

**Both** ends carry all three fields.  This differs from common implementations, which store a single
number per element ($Q^n$ for P, CN for Al) and therefore cannot answer "how many Al–O–Al connections does a four-coordinate Al have".
$n_\text{homo}$ is the `qn_a` / `qn_b` column: homonuclear connections, as in the `qn` table.

- **The `linkage` display column**: a human-readable form such as `Al_4-O-P_2`, where the number follows
  each one's own convention ($Q^n$ for $Q^n$ network formers, coordination number for the rest), in the same
  vocabulary as the labels of the exported trajectory.  **Filter on the numeric columns**; do not take this one apart with a regex.
  The display name is **not unique**: each end shows one number, so `Al_4-O-P_0` may head two rows
  whose Al ends differ in `qn_a` (its Al–O–Al count), and a $Q^n$ end such as `P_0` shows only its $Q^n$,
  so two rows may differ in `cn_b` alone. Rows are sorted by the numeric fields, so such rows need not be adjacent.
- **The `ligand` column**: the element of the atom in the middle of the bridge.  With several ligand species
  `Al-O-P` and `Al-F-P` are two different bridges and never share a row — merging their counts would report a number no experiment can correspond to.
- **Canonical half**: a linkage has no direction, so the two ends are sorted by `(element, homonuclear connection count, CN)` with the smaller first, and each pair is stored once.
  A **row sum is therefore not that site's total participation**; to get participation, count both the `_a` and the `_b` columns.
- **The `n_formers` column**: 2 for an ordinary bridging oxygen; a three-coordinate ligand expands into $C(3,2)=3$ rows, each marked 3.
  They are not discarded, because "what a three-coordinate oxygen connects to" is exactly what one wants to study in Al-bearing systems.
- **`qn_a/b` are homonuclear connection counts**, defined for every network former — non-Qn ones included
  (the `qn_a` of Al is its Al–O–Al count).  They have the **same origin** as the number in the `linkage`
  display column: the 2 of `P_2` is read from `qn_a`, the 4 of `Al_4` from `cn_a`, so the label and the numeric columns can never contradict each other.

### Statistical statement: `fraction` and `sd`

- `count`: the sum of the counts over the whole trajectory (integer, exact)
- `fraction`: the **mean of the per-frame fractions**.  A frame without that bin counts as 0, not as a missing value
- `sd`: the **sample standard deviation** of the same series (ddof = 1), empty for a single frame

> **`sd` is not a standard error.** Neighbouring MD frames are strongly correlated, so it neither shrinks as
> $1/\sqrt{N}$ nor estimates the physical fluctuation.  Read it as "how much this number swings between
> snapshots".  Real error bars call for block averaging, which this analysis does not provide.

---

## Quick start

```bash
# P2O5 glass, P-O cutoff 2.4 Å
ferro net -i traj.lammpstrj --P-O=2.4

# aluminophosphate + Zn modifier
ferro net -i traj.lammpstrj --P-O=2.4 --Al-O=2.4 --Zn-O=2.6 --modifier Zn

# batch: several trajectories in one run, stacked into one csv with a file column
ferro net -i 'runs/*/prod.lammpstrj' --P-O=2.4 -o scan

# last 500 frames only, 8 threads
ferro net -i traj.lammpstrj --P-O=2.4 --last-n 500 --ncore 8

# also export the labelled trajectory
ferro net -i traj.lammpstrj --P-O=2.4 --export-traj
ferro net -i traj.lammpstrj --P-O=2.4 --export-traj extxyz
```

---

## Command-line parameters

### Required

At least one pair parameter of the form `--<Former>-<Ligand>=<cutoff>` (element symbols capitalised):

```
--P-O=2.4        cutoff 2.4 Å between P (network former) and O (ligand)
--Si-O=1.8       Si-O cutoff 1.8 Å
--Al-O=2.4       Al-O cutoff 2.4 Å
--Al-F=2.1       one network former may have several ligand species
--P-O=auto       the first minimum of the P-O g(r), taken from each input separately
```

`auto` and numbers can be mixed (`--P-O=auto --Zn-O=2.6`); see [Automatic cutoffs](#automatic-cutoffs-auto).
A cutoff must be a finite number > 0: a pair named is a pair that bonds, and a pair left
out is not considered. The `=` is required: `--P-O 2.4` is an error that names `--P-O=2.4`.
A pair is two names joined by one `-` (`--P-O-Al=2.4` is an error), and an element is
either a former / modifier or a ligand, not both (`--O-O`, or `--P-O` with `--O-P`, is an
error). The names are the ones in the input, not checked against the periodic table (an
extxyz species such as `Ow` works): an input lacking a name a numeric pair gives is
analysed as usual, with a warning that those pairs count nothing in it, which is also
how a misspelt name shows up.

### Optional

| Parameter | Default | Notes |
|---|---|---|
| `-i <FILE>...` | — | input trajectories; takes several values and expands globs itself (quote them).  Prints the help when omitted |
| `-o <DIR>` | current directory | the six tables and the `--export-traj` trajectory all go here.  Asks first when the directory does not exist; `--mkdir` skips the question |
| `-s <SUFFIX>` | — | batch marker: `network_<table>_<suffix>.csv` |
| `--mkdir` | off | create the `-o` directory without asking (required in non-interactive environments) |
| `--last-n N` | all frames | use only the last N frames |
| `--ncore N` | all cores | number of parallel threads |
| `--units <UNITS>` | — | `real` or `metal`: LAMMPS units of dump velocities/forces.  The statistics read neither, but a dump that carries them is refused without it; the values then reach `--export-traj extxyz` |
| `--type-map <MAP>` | — | LAMMPS dump without an `element` or `typelabel` column: type number → element, e.g. `1=Zr,2=P,3=O`.  Without it such atoms read as `X1`, `X2`, …; a dump that names its elements in either column refuses it |
| `--atom-style <STYLE>` | — | `atomic`, `charge` or `full`: column layout of a LAMMPS data file's `Atoms` section (required for `.data` / `.lmp` / `.lammps` input) |
| `--format-in <FMT>` | from the name | read the input as this format (`qe/in`, `vasp/outcar`, ...; see the format table in the CLI reference) |
| `--modifier E,E` | — | comma-separated elements that count towards coordination number only.  Their cutoffs must be given as well |
| `--qn E,E` | `B,P,Si` | comma-separated network formers to report $Q^n$ for.  **Replaces** the default list rather than adding to it |
| `--export-traj [FMT]` | — | also write a labelled trajectory, `lammpstrj` (default) or `extxyz` |

---

## Output

Six CSVs, each with a `file` column.  The `#` comment block of every file holds the shared parameters, the
`[inputs]` list **and that table's own column-by-column description** (`pandas.read_csv(comment="#")` drops
the whole block automatically).  The table below therefore only says which file holds what; the meaning of the columns is in the file itself.

| File | One row per | Columns |
|---|---|---|
| `network_composition.csv` | species | `label, element, count, fraction, sd` |
| `network_qn.csv` | (network former, $Q^n$) | `label, former, qn, count, fraction, sd` |
| `network_qn_partner.csv` | (network former, $Q^n$, partner decomposition) | `label, former, qn, m_<X>…, count, fraction, sd` |
| `network_ligand_type.csv` | (ligand type, partner pair) | `label, type, former_a, former_b, count, fraction, sd` |
| `network_coordination.csv` | (element, coordination number) | `element, cn, count, fraction, sd` |
| `network_linkage.csv` | (ligand, state at both ends) | `linkage, ligand, elem_a, qn_a, cn_a, elem_b, qn_b, cn_b, n_formers, count, fraction, sd` |

The `label` column is the human-readable anchor; the numeric columns `former` / `qn` / `cn` are what
filtering and plotting use — both are kept rather than one or the other, otherwise "select $Q^n$ ≥ 3" would mean slicing strings.

The value columns of the distribution tables mean different things ($Q^n$ / type label / coordination number),
so merging them would make `groupby` meaningless and each gets its own table.  `qn` vs `qn_partner`, and `composition`, are all cases of **a different granularity deserving a separate table**.

**When there is no $Q^n$ network former the first two files are not written at all**, and the reason is printed
to the screen.  A CSV with nothing but a header reads as "measured, and the result was zero", while in fact nothing was measured.

In batch mode, inputs with different element sets take the **union of the columns; what is missing stays
empty (NaN), never padded with zeros, never interpolated** — a system without Al has an empty `m_Al` column, not 0.

### Example: `network_composition.csv`

The examples below come from one run on the 5-frame `43Z43P15A` trajectory:
`ferro net -i 43Z43P15A.lammpstrj --P-O=2.4 --Al-O=2.4 --Zn-O=2.8 --modifier Zn`.

```csv
file,label,element,count,fraction,sd
43Z43P15A,P-Q0,P,465,2.5000000000e-1,0.0000000000e0
43Z43P15A,P-Q1,P,1035,5.5645161290e-1,0.0000000000e0
43Z43P15A,P-Q2,P,355,1.9086021505e-1,0.0000000000e0
43Z43P15A,P-Q3,P,5,2.6881720430e-3,0.0000000000e0
43Z43P15A,Al_4,Al,590,8.9393939394e-1,1.4172944647e-2
43Z43P15A,Al_5,Al,63,9.5454545455e-2,1.5709425268e-2
43Z43P15A,Al_6,Al,7,1.0606060606e-2,4.1494133144e-3
43Z43P15A,Zn_3,Zn,87,9.3548387097e-2,4.9069265416e-2
43Z43P15A,Zn_4,Zn,675,7.2580645161e-1,2.4342433167e-2
43Z43P15A,Zn_5,Zn,159,1.7096774194e-1,3.9214155976e-2
43Z43P15A,Zn_6,Zn,8,8.6021505376e-3,2.9447449328e-3
43Z43P15A,Zn_7,Zn,1,1.0752688172e-3,2.4043741694e-3
43Z43P15A,O_n,O,2985,4.5433789954e-1,1.2033020016e-3
43Z43P15A,O_b,O,3583,5.4535768645e-1,1.1541667343e-3
43Z43P15A,O_t,O,2,3.0441400304e-4,4.1683604072e-4
```

> The `sd` of 0 on the four P rows is not a defect: the topology of the P–O–P backbone does not change
> across these 5 frames.  All the fluctuation sits on the P–O–Al and coordination-number side (look at the
> `sd` of `Al_*` and `Zn_*`).

**The denominator is always the atom count of that element**: Q2 out of all P, `Al_4` out of all Al, `O_b`
out of all O.  So **the `fraction` of each element sums to 1** — an identity that can be checked the moment the file is opened.

Each element appears under **one characterisation only**: $Q^n$ for $Q^n$ network formers, coordination number
for the other formers and the modifiers, type for ligands.  P has no coordination row here (that is in `network_coordination.csv`).

The `O_b` row is aggregated from three rows of `ligand_type` (Al-Al / Al-P / P-P), and its `sd` is
**re-accumulated frame by frame** rather than summed over the three — the variance of a sum of correlated terms is not the sum of the variances.

The means are in the `[inputs]` block of every file
(`mean_qn P=0.95  mean_n_bo Al=4.12 P=2.40  mean_cn Al=4.12 P=4.00 Zn=4.10`),
and can also be recomputed exactly from this table: $\sum_n n \cdot f_n = 0.946$.  Note that `mean_qn`
(homonuclear connections) and `mean_n_bo` (bridging-oxygen count) are two different quantities; they are given side by side precisely to make the statement obvious.

### Example: `network_qn.csv`

```csv
file,label,former,qn,count,fraction,sd
43Z43P15A,P-Q0,P,0,465,2.5000000000e-1,0.0000000000e0
43Z43P15A,P-Q1,P,1,1035,5.5645161290e-1,0.0000000000e0
43Z43P15A,P-Q2,P,2,355,1.9086021505e-1,0.0000000000e0
43Z43P15A,P-Q3,P,3,5,2.6881720430e-3,0.0000000000e0
```

Al is not among them — in the same run it appears in `network_coordination.csv` on the `cn` 4/5/6 rows.

### Example: `network_ligand_type.csv`

```csv
file,label,type,former_a,former_b,count,fraction,sd
43Z43P15A,P-O_n,O_n,P,,2985,4.5433789954e-1,1.2033020016e-3
43Z43P15A,Al-O_b-Al,O_b,Al,Al,10,1.5220700152e-3,0.0000000000e0
43Z43P15A,Al-O_b-P,O_b,Al,P,2693,4.0989345510e-1,1.1541667343e-3
43Z43P15A,P-O_b-P,O_b,P,P,880,1.3394216134e-1,0.0000000000e0
43Z43P15A,O_t,O_t,,,2,3.0441400304e-4,4.1683604072e-4
```

`label` reads the whole row as one phrase `<former_a>-<type>-<former_b>`; missing positions get **no
placeholder**, so a free oxygen is just `O_f`, a non-bridging one is `P-O_n` and a tricluster is `O_t`.
`former_a` / `former_b` remain separate columns, so querying Al-O-Al is still
`query("former_a=='Al' and former_b=='Al'")` without slicing strings.

The partner columns of `O_t` are left empty — it is not a pair, and its pairings are given by the
`n_formers=3` rows of the `linkage` table.  Note there is **no `Al-O_n` row** here: the Al in this system
carries no non-bridging oxygen, which is exactly why its number of bridges and its coordination number agree everywhere.

> **The denominator of `fraction` is the atom count of that ligand element**, not of all ligand atoms.  This
> is the statement behind the BO fraction in the literature; "bridging oxygens as a fraction of O+F"
> corresponds to no commonly used quantity.  The two coincide with a single ligand species, and differ only in systems like `--Al-O` + `--Al-F`.

### Example: `network_linkage.csv`

```csv
file,linkage,ligand,elem_a,qn_a,cn_a,elem_b,qn_b,cn_b,n_formers,count,...
43Z43P15A,Al_4-O-P_0,O,Al,0,4,P,0,4,2,844,...
43Z43P15A,Al_4-O-P_1,O,Al,0,4,P,1,4,2,1210,...
43Z43P15A,Al_4-O-P_2,O,Al,0,4,P,2,4,2,213,...
```

The 4 in `Al_4` is the **coordination number** (read `cn_a`), the 1 in `P_1` is **$n$, the P–O–P count of
that P** (read `qn_b`) — this is the literature's own convention (Al[4] against $Q^n$), and the `#` header
of each file says so.  Rows like `Al_4-O-P_0` are common: that P is connected to an Al through this bridge,
but has no P–O–P of its own and is therefore $Q^0$.  A `qn_a=0` on the Al end means there is no Al–O–Al.

The **atom vocabulary** is used here (`P_3`, not `P-Q3`): a linkage describes the connection between two
atoms, while $Q^n$ names a structural unit containing several atoms.  This matches the labels of the exported trajectory.

### Analysing `linkage` with pandas

```python
import pandas as pd
d = pd.read_csv("network_linkage.csv", comment="#")

# aggregate by element pair
d.groupby(["elem_a", "elem_b"])["count"].sum()

# which Al coordinations Al-O-Al occurs between — directly comparable to Al[4]/Al[5]/Al[6] in NMR
al = d.query("elem_a == 'Al' and elem_b == 'Al' and n_formers == 2")
al.pivot_table(index="cn_a", columns="cn_b", values="count", aggfunc="sum")

# Qn-Qn connection matrix of P-O-P
d.query("elem_a == 'P' and elem_b == 'P'").pivot_table(
    index="qn_a", columns="qn_b", values="count", aggfunc="sum")

# which Qn of P an Al of a given coordination prefers — compare with 27Al Al[4]/[5]/[6] x 31P Qn
d.query("elem_a == 'Al' and elem_b == 'P'").pivot_table(
    index="cn_a", columns="qn_b", values="count", aggfunc="sum")

# true bridges only, excluding three-coordinate ligands
d.query("n_formers == 2")

# several ligand species: keep O bridges and F bridges apart
d.groupby("ligand")["count"].sum()
```

> **Cross-checks.** The `n_formers=2` count of `Al-O-Al` in `linkage` should equal the `O_b, Al, Al` row of
> the `ligand_type` table; the difference comes from three-coordinate oxygens.
> $\sum(m_\mathrm{Al} \times \text{count})$ (from `qn_partner`) should equal the `Al-O-P` count in
> `linkage` summed over **every** `n_formers`: $m_\mathrm{Al}$ counts each P–Al pair joined through a
> three-coordinate oxygen too.  When neither holds, check first whether a cutoff was left out.

---

## Labelled trajectory (`--export-traj`)

One file per input: `network_types_<input stem>[_<suffix>].<ext>`.  The input stem has to be part of the name,
otherwise in batch mode the second input would overwrite the first (the same reason as for the cubes of `ferro map`).

### Labels

| Role | Label | The number is |
|---|---|---|
| $Q^n$ network former | `P_0` `P_1` … `Si_4` | **n** (same-element connection count, P–O–P; heteronuclear connections excluded) |
| other network formers | `Al_4` `Al_5` `Al_6` | **coordination number** |
| free ligand | `O_f` | — |
| non-bridging ligand | `O_n` | — |
| bridging ligand | `O_b` | — |
| three-coordinate ligand | `O_t` | — |
| modifier | `Zn` | no suffix |

`ferro net` prints this table once per run with the actual elements filled in, because which element
reports $Q^n$ and which reports coordination number depends on `--qn` and on which cutoffs were given.

### Two vocabularies: unit and atom

| Vocabulary | Looks like | Used in | Why |
|---|---|---|---|
| **unit** | `P-Q2`, `Al_4` | `composition` / `qn` / `qn_partner` | these three tables count "how many Q2 units there are", and $Q^n$ is by origin the notation for a structural unit |
| **atom** | `P_2`, `Al_4` | `linkage`, the exported trajectory | a linkage describes a connection **between atoms**, while one $Q^n$ unit contains several atoms |

For non-Qn network formers the two vocabularies happen to coincide (both `Al_4`), because Al has no unit notation available.

> **Downstream type selection uses the atom vocabulary.** In the exported trajectory that P is called
> `P_2`, not `P-Q2` — a trajectory label has to be splittable back into an element by the dump reader at
> the first underscore, and the `Q` of `Q2` is not an element.  So it is `traj gr -x P_2`, not `-x P-Q2`.

The element prefix (`P-Q2` rather than `Q2`) is there because in systems with two $Q^n$ network formers
(B+P in borophosphates, Si+Al in aluminosilicates) `Q0`…`Q4` would each appear twice, and **no neighbouring column can resolve a name collision across elements**.

All of them follow the `<element>_<suffix>` convention and are split at the **first underscore**.  Modifiers
carry no role suffix: the old scheme binned them by non-bridging-ligand count 0/1/2/≥3, while the actual
coordination number of a modifier is 3–6, and measured on the reference trajectory 97% fell into the fallback bin — no resolving power at all.

> **The same-looking number means different things per element.** This is the literature's own reading
> ($Q^2$ and Al[4] are never confused), at the price that in a system where Al carries no non-bridging
> oxygen the two statements give the same number and a mistake would be invisible — which is why the convention is written into the type at classification time rather than looked up at rendering time: change the list with `--qn` and the labels change with it.

### How the two formats differ

| | `lammpstrj` (default) | `extxyz` |
|---|---|---|
| where the label lives | folded into the `element` column | its own `label:S:1` column |
| `species` / `element` | the label (`P_2`) | the bare element (`P`) |
| reading back | the reader splits it at the first underscore into element + label | read straight from separate columns, no guessing |
| downstream compatibility | no new column, existing tools parse it as before | one new column |

The dump folds because it has only one name column to put a second name in; the columns of extxyz are
self-describing and need no such compromise.  The fold is the dump writer's, so every dump write does it
(`ferro convert` of an extxyz carrying `P_3` labels too).  It has a guard: a label not of the form
`<element>_…` is not folded, and one note names those labels (a CIF `O1` or a CP2K `Fe1` folded in and read back would be a non-existent element `O1`).

### Downstream type selection

```bash
# select by element — works with any number of frames
ferro traj gr -i network_types_run.lammpstrj -a P -b O

# select by label — requires a single frame
ferro traj gr -i network_types_run.lammpstrj -x P_3 -y O_b --last-n 1

# bridging oxygens around five-coordinate Al — the entry point for locating Al-O-Al
ferro traj gr -i network_types_run.lammpstrj -x Al_5 -y O_b --last-n 1
```

> **Selecting by label only holds for a single frame.** `g(r)` requires the per-type particle count to be
> conserved, but labels are dynamic — a P changes its own $Q^n$ as the trajectory advances (measured on the
> reference trajectory, `P_3` is 149 / 152 / 150 / 150 / 150 frame by frame).  Selecting by label on a
> multi-frame labelled trajectory is rejected with a "per-type atom counts change" error; that is a guard, not a defect.  Select by element for multiple frames.

The labelled trajectory and the statistics tables are independent outputs and can verify each other:

- the first-shell CN of `traj gr -x P_3 -y O_b --last-n 1` should be **exactly 3** — the classification layer
  says "this P has 3 bridging oxygens", and the independent CN integration path should count 3 back.
- `traj gr -x Al_5 -y O_b --last-n 1` measures 4.933 rather than 5.000 on the reference trajectory: the
  missing 0.067 is one three-coordinate oxygen, labelled `O_t` and not `O_b`.  It adds up, which confirms that the number in the label really is the coordination number.

---

## Typical parameters for reference

| System | Network former | Modifier | Reference cutoff |
|---|---|---|---|
| $P_2O_5$ glass | P | — | P-O: 2.3–2.4 Å |
| $SiO_2$ glass | Si | — | Si-O: 1.8 Å |
| $Al_2O_3$ | Al | — | Al-O: 2.1–2.4 Å |
| $GeO_2$ glass | Ge | — | Ge-O: 2.0 Å |
| ZnO–$P_2O_5$ glass | P | Zn | P-O: 2.4 Å, Zn-O: 2.6 Å |
| ZnO–$Al_2O_3$–$P_2O_5$ | P, Al | Zn | P-O: 2.4, Al-O: 2.4, Zn-O: 2.6 Å |

Cutoffs should be chosen from the position of the first minimum in g(r):

```bash
ferro traj gr -i traj.lammpstrj -a P -b O --r-max 5
```

`--P-O=auto` does this for you, per input — see the next section.

---

## Automatic cutoffs (`auto`)

`--<Former>-<Ligand>=auto` takes the cutoff from **each input's own g(r)**: the first minimum behind the
first peak, i.e. the outer edge of the first coordination shell.  The shell edge moves with composition, so
one hard cutoff shared by a composition series cuts into the shell of some inputs and reaches past it in
others, and the coordination fractions shift with it.  Per-input cutoffs avoid that; the price is that the
value differs between inputs, so it is reported for every input.

How the minimum is found:

1. g(r) of the pair on 0.02 Å bins out to 6 Å (or the minimum-image bound, if smaller), over the same
   frames the analysis uses (`--last-n` applies).
2. The first peak is the highest point of a 0.10 Å moving average of g(r), as in ASAP3 and nanoCAT; if
   g(r) itself never rises above 1, the pair has no shell.  For a bonded pair the first shell is the tallest
   feature, and the average spreads a single-bin spike from an isolated short contact so it does not pass
   for the shell.  A spike tall enough to survive the average still wins, and so does a second shell
   taller than the first (a low-coordination first shell, a single crystalline frame): check the printed
   peak position.
3. The cutoff is the lowest point between the first peak and the second, on the same moving average
   (MDSuite takes the minimum between two peaks of its smoothed g(r) the same way).  The second peak
   starts where g, having fallen below 1 behind the first, is back at 1, the uncorrelated level: a first
   shell split into two humps by the noise of a few frames dips without falling below 1, and is not cut
   in its dip.  If g(r) never comes back to 1 (still falling, or flat, where it ends: a small box, or a
   hot liquid whose second shell stays below 1), there is no trough and `auto` is an error: give the
   cutoff as a number.  An empty gap reaching the end of g(r) is the one exception: it is a clean gap.
   When the minimum is an empty gap (g = 0 over a range), the cutoff is the **midpoint of the longest such gap**.
   Inside a true gap every cutoff gives the same coordination numbers; the midpoint keeps away from both
   shells.

What you see:

- one line per pair and input on screen: the cutoff, the first-peak position and g(min);
- the shared `#` header says `P-O=auto`, because one number cannot describe the batch;
- the `[inputs]` block gains a `cutoff` column (e.g. `Al-O=2.571 P-O=2.111`) and a `g_min` column.  The
  cutoff is printed to 3 decimals: passing that number back by hand reproduces the tables exactly.

**Read `g_min` before trusting the fractions.**  $g_{min} \approx 0$ means a clean gap: the coordination
numbers do not depend on the exact cutoff.  A non-zero `g_min` means atoms sit in the trough, and the
coordination numbers move with the cutoff.  On the 5-frame `43Z43P15A` test trajectory, Al-O has
`g_min` = 0.027 and the mean Al coordination climbs steadily through the trough: 4.08 at 2.2 Å, 4.12 at
2.4 Å, 4.15 at 2.6 Å.  P-O on the same trajectory has `g_min` = 0 and a coordination of exactly 4 anywhere
in its gap.  Above `g_min` = 0.5 a warning is printed: there is no gap left to speak of.

Special cases:

| Case | What happens |
|---|---|
| The pair does not occur in an input (e.g. `--Al-O=auto` on an Al-free composition) | that input is analysed as usual; the pair shows as `Al-O=-` in `[inputs]` |
| Both elements occur but g(r) never rises above 1 | that input fails (skipped, exit code 1): give the cutoff as a number |

An automatic cutoff that reaches further than the usual hand-picked value can make formers share two
ligands, and the warning `former pairs share 2+ ligands (edge-sharing) N time(s), summed over frames`
then fires (a pair that shares an edge in every frame counts once per frame): on `43Z43P15A`,
Al-O = 2.571 Å gives 3 where 2.4 Å gives none.  Look at the g(r) before reading it as structure.

## Comparing with experiment

When the numbers disagree with NMR or diffraction, look first at two modelling choices.  Neither is a
fault in the code: both are decisions the command line makes, and either can move a result by an order
of magnitude.

### Intermediate oxides: former or modifier is your choice

ZnO is a network **intermediate**: depending on its coordination it can sit in the network or modify it,
and the glass draws no strict line between the two roles — the same sample holds Zn of both kinds.
`ferro net` needs one role per element, so assigning Zn to formers or modifiers is a modelling choice made
with `--modifier`; it is not something the program can decide, and neither answer is "correct".

The choice reshapes the whole network.  On one ZnO–$P_2O_5$–$Al_2O_3$ trajectory (`43Z43P15A`, 72.6% of
the Zn four-coordinate):

| | `--modifier Zn` | Zn as a former (`--Zn-O=2.8`, no `--modifier`) |
|---|---|---|
| bridging oxygens per P (`mean_n_bo`) | 2.40 | 3.96 |
| `O_n` (non-bridging) | 2985 | 70 |
| `O_b` (bridging) | 3583 | 5607 |
| `O_t` (tricluster) | 2 | 893 |

97.7% of the oxygens labelled `O_n` under the first reading are bonded to Zn, so this one flag
effectively redefines the network.  Treating Zn as a modifier matches how $^{31}\mathrm{P}$ NMR counts $Q^n$
(P–O–P connections only; Zn–O–P does not count), which makes it the reading to compare with
$^{31}\mathrm{P}$ spectra.
Say which reading you used when reporting, and when a comparison is far off, run both.

### Which formers count towards $n$

Here $n$ counts homonuclear bridges only (see above).  Some papers fold a second framework former into
$n$ — arXiv 2510.13545 counts P–O–Si — whereas the borophosphate literature keeps B in $m$
($Q^n(m\mathrm{B})$).  Against a paper of the first kind ferro's $n$ is systematically lower, by exactly
the `m_<X>` column of that element: nothing is lost, add it back.  Check which elements the other side's
$n$ includes before comparing.
