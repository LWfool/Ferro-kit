# Radial Distribution Function g(r)

## Theory

The radial distribution function (RDF) $g_{\alpha\beta}(r)$ describes the probability of finding a particle of type $\beta$ at distance $r$ from a particle of type $\alpha$, relative to an ideal gas at the same number density.

### Partial g(r)

For a system with $N_\alpha$ atoms of type $\alpha$ and $N_\beta$ atoms of type $\beta$ in a volume $V$:

$$g_{\alpha\beta}(r) = \frac{V}{N_\alpha N_\beta} \frac{\langle n_{\alpha\beta}(r, r+\Delta r)\rangle}{4\pi r^2 \Delta r}$$

where $n_{\alpha\beta}(r, r+\Delta r)$ is the number of $\beta$ atoms in the shell $[r, r+\Delta r)$ around any $\alpha$ atom.

In practice, the histogram count $C_{\alpha\beta}$ is accumulated and normalised as follows:

**Same species** ($\alpha = \beta$):
$$g_{\alpha\alpha}(r_i) = \frac{2 \, C_{\alpha\alpha}(r_i)}{4\pi r_i^2 \Delta r \cdot \frac{N_\alpha - 1}{V} \cdot N_\alpha \cdot N_\text{frames}}$$

**Different species** ($\alpha \neq \beta$):
$$g_{\alpha\beta}(r_i) = \frac{C_{\alpha\beta}(r_i)}{4\pi r_i^2 \Delta r \cdot \frac{N_\beta}{V} \cdot N_\alpha \cdot N_\text{frames}}$$

The bin centre is $r_i = r_\text{min} + (i + 0.5) \Delta r$.

**Variable cell (NPT).** $V$ is taken per frame: each frame's histogram $C_f$ is normalised with
its own volume $V_f$ and the per-frame $g_f(r)$ are averaged, $g(r) = \frac{1}{N_\text{frames}}\sum_f g_f(r)$.
Normalising the summed histogram by the mean volume instead would leave a covariance term between
the counts and $V_f$; for a fixed cell the two are identical. CN(r) counts neighbours and needs no
volume.

### Coordination Number CN(r)

The cumulative coordination number gives the average number of neighbours within distance $r$.

**Directed CN** (`"A-B"` = average B atoms within $r$ around each A):

$$\text{CN}_{A \to B}(r) = \sum_{r_i \leq r} \frac{m \cdot C_{AB}(r_i)}{N_A \cdot N_\text{frames}}$$

where $m = 2$ for same-species pairs and $m = 1$ for cross-species pairs.  
For $A \neq B$: the reverse direction `"B-A"` is also computed with $N_B$ as the denominator.

### Minimum-Image Convention

All pair distances use the minimum-image convention:

$$\mathbf{r}_{ij}^\text{min} = \mathbf{r}_{ij} - \mathbf{M}^\mathsf{T} \cdot \text{round}\!\left((\mathbf{M}^\mathsf{T})^{-1} \mathbf{r}_{ij}\right)$$

with the lattice vectors as the rows of $\mathbf{M}$ and $\mathbf{r}_{ij}$ a column vector.
This is correct for orthorhombic and triclinic cells as long as $r_\text{max} \le d_\text{min}/2$,
half the smallest interplanar spacing. $d_\text{min}$ is at most the shortest cell edge, and
can be smaller in a cell whose edges are not perpendicular.

### Only 3-D periodic cells

A frame whose cell is not periodic in all three directions is an error, here and in every other analysis
that measures distances in a box: extxyz `pbc="T T F"` or `"F F F"`, a LAMMPS `f`/`s` boundary, CP2K
`PERIODIC XY` / `NONE`, a DeePMD system with `nopbc`.  The density $N/V$ has no meaning for such a frame,
and the minimum image would find neighbours through images that do not exist.

A slab stored as **fully periodic** (every POSCAR is, and so is any file that says `T T T`) is measured as a
bulk: the density is $N/V$ of the whole cell, vacuum included.  That has two consequences:

- the density includes the vacuum, so $g(r)$ tends to the filling fraction $V_\text{slab}/V_\text{cell}$ at
  large $r$ instead of 1 — the peak positions are right, the heights are scaled;
- pairs across the vacuum gap are found through the periodic image if the gap is narrower than
  $r_\text{max}$, so keep the gap wider than the cutoff.

For bulk-like statistics of a slab, cut the bulk region out first, or rescale $g(r)$ by
$V_\text{cell}/V_\text{slab}$.

## Parameters

```rust
pub struct GrParams {
    pub r_min: f64,       // default: 0.001 Å
    pub r_max: f64,       // default: 10.005 Å; clamped to the minimum-image bound
    pub dr: f64,          // default: 0.002 Å
    pub group_by: GroupBy, // resolve partials over elements or site labels
}
```

| CLI flag | Field | Default |
|---|---|---|
| `--r-min` | `r_min` | 0.001 |
| `--r-max` | `r_max` | 10.005 |
| `--dr` | `dr` | 0.002 |
| `-a`/`-b` (element) or `-x`/`-y` (label) | `group_by` | all pairs |

A larger `r_max` is not an error: it is clamped internally to half the
smallest interplanar spacing seen across all frames.

Bin $i$ covers $[r_\text{min} + i\,\Delta r,\ r_\text{min} + (i{+}1)\Delta r)$ and is labelled
at its centre, $r_i = r_\text{min} + (i + \tfrac{1}{2})\Delta r$.

The `[inputs]` block also carries `volume` / `volume_std`, the mean cell volume and its standard
deviation over the frames analysed (zero to rounding for a fixed cell, about $10^{-15}$ of the
volume, so an NPT run shows at a glance).

$\Delta r$ is the width actually used, reported per input as the `dr` column of the `[inputs]`
block (the `dr` header line is the request; the clamp makes the width differ between inputs): `--dr` itself when
$[r_\text{min}, r_\text{max}]$ holds a whole number of bins, otherwise
$(r_\text{max} - r_\text{min}) / \lceil (r_\text{max} - r_\text{min}) / \texttt{dr} \rceil$, slightly
narrower, so the last bin ends exactly at $r_\text{max}$ (after the minimum-image clamp). No bin is
wider than asked and none is cut short. `traj vanhove` and `traj angle` bin the same way.

To land on the same grid as `code1/gr.c` and `code2/dump2sq.c`, pass the same values on both
sides — e.g. `--r-min 0.005 --dr 0.01` here against `--rmin 0.005 --dr 0.01` there puts bin
centres at 0.01, 0.02, … for both.  The defaults are deliberately finer than that.

## Output

`gr_<pair>[_<suffix>].csv` (`gr_all…` when no pair is named), **long table**:

| Column | Meaning |
|---|---|
| `file` | Input file stem |
| `r` | Radius [Å] |
| `center` / `neighbor` | Which ordered pair the row belongs to |
| `gr` | $g(r)$ |
| `cn` | $CN(r)$ |

Types go into **data columns** rather than column names: trajectories with different element sets stack
directly without aligning columns, and omitting `-a/-b` adds rows rather than columns.  `gr` is symmetric
(`A-B` and `B-A` are identical point by point), `cn` is directed (`CN(A→B) = Σ hist/(N_A·steps)`) — that distinction is written into the table structure, not into a footnote.

A species with a **single atom** has no $A$–$A$ pairs: the normalisation $N_A(N_A-1)$ is zero, so its
self-pair `gr` is written **empty (NaN)**, not 0 — 0 would claim "measured, no neighbours".  Its `cn` stays 0,
which is a real count.  In `traj sq` the matching $S_{AA}(q)$ is empty too, and the weighted totals count that
pair as $S_{AA} = 1$ (no structural contribution; its weight $\propto c_A^2$ is a finite-size term), so one
dopant atom does not blank the total.

One csv for all inputs, stacked with a `file` column; see [Output format conventions](../cli-reference.md#output-format-conventions).  Figures: [Plotting](../plotting.md).

## Usage

```bash
ferro traj gr -i traj.dump -s run1

# one pair, narrowed range
ferro traj gr -a P -b O -i traj.dump --r-min 0.001 --r-max 15.0 --dr 0.002 -s po
```

```rust
use ferro_analysis::{GrParams, calc_gr};
use ferro_io::{write_table, TableFormat};
use std::path::Path;

let params = GrParams::default();
let result = calc_gr(&traj, &params).unwrap();
for (name, table) in result.to_tables(None).unwrap() {
    write_table(&table, Path::new(&format!("output_{name}.csv")), TableFormat::Csv).unwrap();
}
```

## Selecting by site label holds over a single frame only

`-x`/`-y` resolve partials over `Atom::label` instead of the element. That works
on one frame and is rejected on a labelled trajectory: `calc_gr` guards the
per-type particle count frame by frame, and labels shift as the run evolves — on
the reference trajectory `P_3` goes 149 / 152 / 150 / 150 / 150 over five frames.

The guard is not a limitation of the implementation but of the quantity: a
partial g(r) normalises by $N_A N_B$, and a count that changes between frames
has no single value to normalise by. Use `--last-n 1` for one frame, or select
by element with `-a`/`-b`.

A label holding `-` (a CP2K kind `O-1`, say) is refused: pair names are joined
with `-`, so `O-1` + `Si` would read back as `O` / `1-Si`. The same holds for
`traj sq` and `traj angle`. Rename the label first.
