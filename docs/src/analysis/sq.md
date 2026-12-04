# Structure Factor S(q)

## Theory

The static structure factor $S(q)$ is computed from the radial distribution function $g(r)$ via a Fourier sine transform (Faber-Ziman formalism).

### Partial S(q)

$$S_{\alpha\beta}(q) = 1 + \frac{4\pi\rho}{q} \int_0^\infty r\left[g_{\alpha\beta}(r) - 1\right] \sin(qr) \, dr$$

In discretised form:

$$S_{\alpha\beta}(q) = 1 + \frac{4\pi\rho}{q} \sum_{r_i} r_i \left[g_{\alpha\beta}(r_i) - 1\right] \sin(q r_i) \, \Delta r$$

where $\rho = N/V$ is the total number density.

The sum takes each $g(r)$ bin at its centre, so a coarse `--dr` biases $S(q)$ without any warning;
keep the default unless the run is only a quick look.  Measured on `70Z30P00A_NVT_5` (X-ray total,
$q$ from 1 to 25 Å⁻¹) against `--dr 0.002`, the largest difference is about $5\times10^{-4}$ at
`--dr 0.02`, $2\times10^{-3}$ at `0.05` and $6\times10^{-3}$ at `0.1`.

**Variable cell (NPT).** The transform is taken per frame and averaged: $\rho\,[g(r) - 1]$ above
stands for $\langle \rho_f\,[g_f(r) - 1] \rangle$ over the frames, with $\rho_f = N/V_f$ and $g_f$
normalised by the same $V_f$ (see [g(r)](gr.md)). The volume cancels in $\rho_f\,g_f$, so this is
evaluated exactly from two averages, $\langle \rho_f g_f \rangle$ (pure counts) and
$\langle \rho_f \rangle = N\langle 1/V_f \rangle$, without one transform per frame. Transforming
the averaged $g(r)$ with the mean density would leave covariance terms; for a fixed cell the two
are identical.

### Weighted Total S(q)

For experimental comparison, the total S(q) can be weighted by scattering factors.

**Faber-Ziman weights:**

$$S_\text{weighted}(q) = \sum_{\alpha \leq \beta} w_{\alpha\beta}(q) \cdot S_{\alpha\beta}(q)$$

$$w_{\alpha\beta}(q) = \frac{(2 - \delta_{\alpha\beta}) \, c_\alpha c_\beta f_\alpha(q) f_\beta(q)}{\left[\sum_\gamma c_\gamma f_\gamma(q)\right]^2}$$

where $c_\alpha = N_\alpha / N$ is the mole fraction of species $\alpha$, and $f_\alpha(q)$ is the scattering factor.

- **X-ray** (`Xrd`): $f_\alpha(q)$ are the $q$-dependent atomic form factors of **neutral atoms**
  (Waasmaier–Kirfel, 5-Gaussian fit).  In an ionic system the real scatterers are ions ($O^{2-}$,
  $Zn^{2+}$, …): the difference is carried by the outer electrons, so it is largest at low $q$
  (including the FSDP region) and vanishes at high $q$, where the core electrons dominate.  Expect
  peak heights near the FSDP to differ from an experiment analysed with ionic form factors; positions
  are unaffected.
- **Neutron** (`Neutron`): $f_\alpha$ is replaced by the $q$-independent coherent scattering length $b_\alpha^\text{coh}$.  Values are the NIST table (Sears, *Neutron News* 3(3), 1992), real part for the complex ones, with
  one deliberate exception: **B is $^{11}B$ (6.65 fm), not natural B (5.30 fm)**, because neutron
  diffraction on borate glasses uses $^{11}B$-enriched samples ($^{10}B$ absorbs strongly).  For a
  natural-boron sample, every B-containing neutron weight is too large by $(6.65/5.30)^2 \approx 1.57$
  for B–B and $6.65/5.30$ for B–X.  The `#` header says this whenever neutron weighting is written.
  Pu and Cm have no natural value; the table carries $^{238}Pu$ and $^{244}Cm$.

### Physical Interpretation

$S(q)$ is built from $g(r)$ and inherits its periodicity assumption: a slab's vacuum enters the density
(see [g(r): only 3-D periodic cells](gr.md#only-3-d-periodic-cells)).

$S(q)$ characterises structural correlations at length scale $2\pi/q$. Key features:

| Feature | Interpretation |
|---|---|
| First sharp diffraction peak (FSDP) at $q \approx 1$–2 Å⁻¹ | Medium-range order (network periodicity ~3–5 Å) |
| Principal peak at $q \approx 2$–3 Å⁻¹ | Nearest-neighbour distance |
| $S(q) \to 1$ as $q \to \infty$ | Loss of structural correlations at short wavelengths |

### The low-$q$ limit

**$S(q)$ is not computed at $q = 0$**, and `--q-min` must be greater than 0. For a bulk liquid $S(0)$ is
the compressibility limit, but the value transformed from the $g(r)$ of a finite periodic box depends only
on the box size and the cutoff $r_{max}$, not on the material.

Two bounds limit the low-$q$ end:

- **Box periodicity.** Periodic boundaries make any period longer than the box length $L$ meaningless,
  so the smallest wavevector a simulation resolves is about $2\pi/L$.
- **Truncation of $g(r)$.** The transform stops at $r_{max}$ (at most half the smallest interplanar spacing,
  the minimum-image bound). Below roughly
  $2\pi/r_{max}$ the truncation dominates and produces ripples and even negative values.

ferro reports the second bound per input as `q_trunc` $= 2\pi/r_{max}$ in the `[inputs]` block and
prints a warning when `--q-min` lies below it. With the default `--r-max 10` that is $0.63$ Å⁻¹, so
the default `--q-min 0.1` always warns; raise `--r-max` (up to half the smallest interplanar spacing) to push the bound down.
For comparison, neutron diffractometers for glasses start around $0.3$ Å⁻¹ (ILL D4c: $0.3$–$23.6$ Å⁻¹
at $\lambda = 0.5$ Å). Published MD work on glasses also damps the truncation with a Lorch-type window
$\sin(\pi r/R)/(\pi r/R)$, $R = L/2$; ferro does not apply a window.

## Parameters

```rust
pub struct SqParams {
    pub q_min: f64,              // default: 0.1 Å⁻¹
    pub q_max: f64,              // default: 25.0 Å⁻¹
    pub dq: f64,                 // default: 0.02 Å⁻¹
    pub weighting: SqWeighting,  // default: Both
}

pub enum SqWeighting {
    None,     // equal weights (Faber-Ziman, no form factors)
    Xrd,      // X-ray atomic form factors
    Neutron,  // neutron coherent scattering lengths
    Both,     // compute both simultaneously
}
```

| CLI flag | Field | Default |
|---|---|---|
| `--q-min` | `q_min` | 0.1 |
| `--q-max` | `q_max` | 25.0 |
| `--dq` | `dq` | 0.02 |
| `--weighting` | `weighting` | `both` |
| `--r-max` | — | 10.005 |
| `--dr` | — | 0.002 |

`--r-max` and `--dr` set the $g(r)$ that feeds the transform, and hence the truncation ripple.
There is no `--r-min`: the integral starts at $r = 0$. Below the closest contact $g = 0$, and that
stretch still contributes the $-\rho$ term of $r[g(r)-1]$; starting at some $r_{min} > 0$ drops it
and shifts the whole curve (with $r_{min} = 1.2$ Å on a ZnO–$P_2O_5$ glass, the neutron-weighted $S(0.7)$ moved from
0.09 to 0.64). The library enforces the same rule: `calc_sq_from_gr` rejects a `GrResult` whose
`r_min` is not 0.

## Comparison with `code2/dump2sq`

ferro follows `dump2sq`'s formula, with one deliberate difference and one caveat about its
input.

**The `+1`.** `dump2sq`'s `CalcSq` computes only
$\frac{4\pi\rho}{q}\sum_r r[g(r)-1]\sin(qr)\,\Delta r$ and omits the leading $1$ of the
definition, so its curves sit one unit low and do not approach 1 at large $q$. ferro writes
the standard form. Measured on a full trajectory, the residual is a pure constant:
1.00031 (XRD) / 1.00018 (neutron) for $q > 15$, with standard deviations 0.014 / 0.002.

**Atom ordering in the input dump.** `dump2sq.c:InitializeType` writes `data[i].type_new` on
frame 0 only; `ReadDataLammpstrj` never refreshes it, so atoms are classified by **array
index** rather than by element. If the dump was written without `dump_modify sort id`, its
partials — and both weighted totals — are meaningless from frame 1 onwards. Symptoms: all
partials collapse onto one another (mean pairwise correlation 0.959 on a 2004-atom test
case) and the XRD and neutron totals become nearly identical (correlation 0.9986), because
the Faber-Ziman weighting is washed out and both totals degenerate into the Fourier
transform of the *total* $g(r)$.

On an id-sorted dump the two programs agree closely. Measured on a 5003-atom,
50-frame NVT trajectory with identical parameters:

| | max&#124;Δ&#124; vs `dump2sq` | rms vs experiment |
|---|---|---|
| Neutron | 0.0027 | 0.0194 (both) |
| X-ray | 0.0008 | 0.0277 (both) |

`scripts/compare_sq.py` and `scripts/compare_sq_experiment.py` run this check automatically
and refuse to let an unsorted dump be read as evidence against ferro; the shared logic lives
in `scripts/trajcheck.py`.

## Output

`sq[_<suffix>].csv` (**no label segment** — this command has no type selection), **wide table**: under the default `--weighting both`, `file, q, total_xrd, total_neutron`, then three
columns per pair (`<pair>_sq` / `_xrd` / `_neutron`, canonical half only — $S(q)$ has no directed
counterpart). The other weightings keep only the weighted columns they name: `xrd` drops
`total_neutron` and every `_neutron`, `neutron` drops `total_xrd` and every `_xrd`, `none` leaves
`file, q` and the `_sq` columns; the header's `partials:` line names the same.

The primary output is the totals (one $q$ per row); the weighted partials $w_{ij}(q)\,S_{ij}(q)$ are a
diagnostic decomposition that sums point by point back to its total. Under `none` there is no
total, only the unweighted partials.  Inputs with different element sets take the union of columns; **gaps stay empty (NaN), never interpolated, never padded with zeros**.

The `[inputs]` block carries `r_max` (after clamping to the minimum-image bound), `dr` (the
$g(r)$ bin width actually used, see [g(r)](gr.md)) and
`q_trunc` $= 2\pi/r_{max}$, the low-$q$ bound described in [The low-$q$ limit](#the-low-q-limit),
and `volume` / `volume_std` over the frames analysed, as in [g(r)](gr.md).

`sq` does not write $g(r)$; run `ferro traj gr` for it.

One csv for all inputs, stacked with a `file` column; see [Output format conventions](../cli-reference.md#output-format-conventions).

### No type selection

**Every pair is always written in full** (no `-a/-b`, no `-x/-y`).  The reason is that the
primary output is those two totals, and the whole value of the partials lies in the closure $\sum_{i\le j} w_{ij}(q)S_{ij}(q) = \mathrm{total}$ —
keeping only one pair hides exactly that.  To look at one pair, select the columns in pandas; the file is small anyway.  Site labels are not offered either: the atom count behind a single label is usually too small for its
partial to show any signal.

Figures: [Plotting](../plotting.md).

## Usage

```rust
use ferro_analysis::{GrParams, SqParams, SqWeighting, calc_gr, calc_sq_from_gr};
use ferro_io::{write_table, TableFormat};
use std::path::Path;

let gr = calc_gr(&traj, &GrParams::default()).unwrap();
let sq = calc_sq_from_gr(&gr, &SqParams {
    q_min: 0.5, q_max: 20.0, dq: 0.02,
    weighting: SqWeighting::Neutron,
}).unwrap();
for (name, table) in sq.to_tables() {
    write_table(&table, Path::new(&format!("output_{name}.csv")), TableFormat::Csv).unwrap();
}
```
