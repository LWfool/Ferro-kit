# Bond Lifetimes and Bond Events (`ferro traj bondlife`)

How long bonds between two elements live, and when they form and break.  Built for questions such as
"how long does an Si–O bond to a water oxygen last" or "when do Al–O bonds form at the glass–water
interface".  Bonds are defined by distance only (a contact criterion); there is no angle criterion,
so this is not a hydrogen-bond analysis.

## Which pairs are followed

A **candidate** is a (centre, neighbour) pair — centre of element `--center`, neighbour of element
`--neighbor` — that comes within `--r-bond` in **at least one frame**.  Distances use the minimum image
in each frame's own cell.  With `--center` equal to `--neighbor` (e.g. O–O), each pair is counted once.
The minimum image is exact only for distances up to half the smallest interplanar spacing of the cell; a `--r-break` (or `--r-bond` when `--r-break` is absent) beyond that bound in **any** frame (NPT boxes shrink) is rejected with the frame named, rather than silently missing neighbours in further images.

Pairs that never come within `--r-bond` never bond and do not matter to any quantity below; leaving them
out only saves work.

## When a pair counts as bonded: the existence function

Each candidate gets an existence function $h(t) \in \{0, 1\}$ per frame, with **hysteresis**:

$$h(t) = \begin{cases} [\,r(t) \le r_\text{bond}\,] & h(t-1) = 0 \text{ (free: must come close to bond)} \\ [\,r(t) \le r_\text{break}\,] & h(t-1) = 1 \text{ (bonded: stays bonded until it moves beyond } r_\text{break}) \end{cases}$$

and $h(0) = [\,r(0) \le r_\text{bond}\,]$.

- `--r-break` defaults to `--r-bond`, which makes it a single threshold — the contact criterion of
  `gmx hbond -contact`.
- With `--r-break` > `--r-bond`, a bond whose length vibrates around one threshold is not counted as
  breaking and re-forming on every vibration.  This is the two-threshold idea of Yamamoto and Onuki
  (1998): a pair is bonded at $r \le A_1\sigma$ and broken at $r > A_2\sigma$.
- **Choosing the thresholds.**  `--r-bond` at the first minimum of the centre–neighbour g(r); `--r-break`
  a little further, but below the second peak.  Yamamoto and Onuki found the result insensitive to both
  as long as they lie between the first and second peaks — check that yours is too by moving them.

## Two correlation functions

Both average over **all** pairs and **all** time origins, lag $m = 0 \ldots m_\max$
(`--max-lag`, default $N/2$; see [MSD](msd.md#time-origins-and-the-lag-axis) for the lag conventions).

### Intermittent: $C_I(t)$ — `c_int`, `c_int_raw`

$$C_I^\text{raw}(m) = \frac{\sum_\text{pairs} \sum_{t=0}^{N-1-m} h(t)\,h(t+m)}{\sum_\text{pairs} \sum_{t=0}^{N-1-m} h(t)}$$

The fraction of bonds present at $t$ that are present again at $t+m$ — **whether or not they broke in
between**.  This is the hydrogen-bond correlation of Luzar and Chandler (1996) and the `gmx hbond -ac`
function ("autocorrelations of the existence functions").  It decays when partners separate for good,
so it measures how long a pair stays a pair.  Computed by FFT autocorrelation of $h$; this is the
`c_int_raw` column.

It does not decay to 0: a pair bonded a fraction $p$ of the time keeps $C_I^\text{raw} \to
\sum p^2 / \sum p$ at long lags, so its integral grows with `--max-lag`.  `c_int` takes that plateau
off, as `gmx hbond -ac` does:

$$C_I(m) = \frac{C_I^\text{raw}(m) - C_\infty}{1 - C_\infty}$$

with $C_\infty$ the mean of $C_I^\text{raw}$ over the second half of the lag axis ($m_\max/2 \ldots
m_\max$), reported per input as `c_int_tail`.  A spread there above $10^{-3}$ (GROMACS's tolerance) is
a warning: the lag axis has not reached the plateau, and `c_int` and its lifetimes depend on
`--max-lag`.  When $C_\infty = 1$ (no bond decorrelates), or fewer than 4 lags of the second half have
a bonded origin, `c_int` is empty, with a warning.

Bonds that never break for good — a glass at room temperature — flicker at the threshold: the raw
function drops within a few frames to a plateau near 1, and `c_int` relaxes in those few frames.
`tau_int_*` is then the relaxation time of the flicker, not a bond lifetime; read `c_int_raw` and
`s_cont` there.

### Continuous: $S_C(t)$ — `s_cont`

$$S_C(m) = \frac{\#\{(\text{pair}, t):\ h_\text{fill} = 1 \text{ at every frame of } [t,\ t+m]\}}{\sum_\text{pairs} \sum_{t=0}^{N-1-m} h_\text{fill}(t)}$$

The fraction of bonds present at $t$ that stay present **without a break** through $t+m$ — Rapaport's
(1983) continuous lifetime, and MDAnalysis' survival-probability `autocorrelation`.  It measures how long
one uninterrupted bonding episode lasts.  $h_\text{fill}$ is $h$ with the short breaks of `--intermittency`
filled (below), numerator and denominator alike.  With `--intermittency 0` it is $h$, and $S_C$ is always
$\le C_I^\text{raw}$; with `--intermittency k > 0` only $S_C$ has its short breaks filled, so it can exceed
$C_I^\text{raw}$ (the series
`1 1 0 1 1 0 1 1 1` with $k = 1$ gives $C_I^\text{raw} = 0.67$ at lag 1 and $0.60$ at lag 2, and $S_C = 1$ at every
lag).

The averaging differs from MDAnalysis: it takes the mean over origins of each origin's surviving fraction,
ferro divides the sums over all pairs and origins, so an origin counts by its number of bonds.  The two
agree when that number stays constant.

Computed exactly from the lengths of the bonded stretches: a stretch of $L$ frames supplies $L - m$
origins to lag $m$ (none when $L \le m$).

**The continuous function depends on the frame interval.**  A break shorter than the dump interval is not
seen, one just longer ends the stretch.  That is what `--intermittency` is for.

### `--intermittency k`

Breaks of at most $k$ frames **between two bonded stretches** are filled before $S_C$ and the events are
computed — the `intermittency` parameter of MDAnalysis (Gowers and Carbone 2015), and Rapaport's
tolerance time.  A break that runs into the start or end of the trajectory is never filled: whether it
would close is unknown.  $C_I$ is computed on the unfilled $h$, since it tolerates breaks by definition.

Hysteresis handles flicker in distance, intermittency handles flicker in time; they can be combined.

### Which one to read

| | $C_I$ | $S_C$ |
|---|---|---|
| a bond breaks and re-forms with the same partner | still alive | ended |
| typical time scale | long: partner exchange | short: one episode |
| sensitive to dump interval | little | yes — use `--intermittency` |
| water H-bond literature reports | both, usually side by side | |

For bond formation and breaking between water and a glass surface, $C_I$ tells how long a given
Si–O(water) pair persists; $S_C$ how long each bonding episode lasts; with `--intermittency 0` the gap
between them is the amount of breaking and re-forming with the same partner.  With gaps filled the two
are no longer on the same footing, and their difference should not be read that way.

## Lifetimes

Each input's `[inputs]` row carries two estimates for each function, and the lag the integrals reach:

| Column | Definition |
|---|---|
| `tau_int_integral`, `tau_cont_integral` | trapezoidal integral of `c_int` (tail-corrected) and `s_cont` up to `integral_to` — the integral lifetime $\langle\tau\rangle = \int_0^\infty C\,dt$ used for H-bond lifetimes |
| `integral_to` | the longest lag with a value [frames, as `max_lag`], where both integrals end. A lag where no origin has the bond is empty in the csv (in both functions at once) and skipped; when the last lags are empty, `integral_to` is below `max_lag` |
| `tau_int_1e`, `tau_cont_1e` | first lag at which the function falls below $1/e$, linearly interpolated — the $\tau_b$ of Yamamoto and Onuki, $N_\text{bond}(\tau_b) = N_\text{bond}(0)/e$ |
| `c_int_tail` | $C_\infty$, the plateau taken off `c_int_raw` (above) |

The lifetimes are in fs (via `--dt`).  **Read them with care:**

- If `s_cont` has not decayed by `integral_to`, its integral is only a lower bound, and the $1/e$
  lifetime is **empty** — not extrapolated.  In a glass at room temperature this is the normal case:
  bonds outlive the trajectory.
- `c_int` averages 0 over the second half of the lag axis by construction.  While that half is still
  decaying it crosses 0 and goes negative there, and the negative area enters `tau_int_integral`; in a
  glass its lifetimes time the flicker (above).
- The plateau warning reads the spread of $C_I^\text{raw}$ over the second half against $10^{-3}$, as
  GROMACS does.  That spread includes statistical noise: with few pairs or long lags it exceeds
  $10^{-3}$ on a plateau already reached (40 two-state pairs over 6000 frames: 2e-3 to 7e-3).  Near
  $C_\infty = 1$ the reverse: a drift below $10^{-3}$ is magnified by $1/(1 - C_\infty)$ in `c_int`
  and passes unwarned.  Compare `tau_int_*` across two `--max-lag` values when it matters.
- Decay is often not exponential (Yamamoto and Onuki fit a stretched exponential
  $\exp[-(t/\tau_b)^{a'}]$ at low temperature); then the integral and the $1/e$ time differ, and neither
  is "the" lifetime.  Fit the `c_int` / `s_cont` columns yourself if you need a model.

## Bond events

`bondlife_events_<C>-<N>.csv` has one row per **frame** (not per lag):

| Column | Meaning |
|---|---|
| `time` | frame time [fs] |
| `n_bonds` | bonds present |
| `formed` | bonds present now but not in the previous frame |
| `broken` | bonds present in the previous frame but not now |

They use the same existence function, with gap filling, so $n(t) = n(t-1) + \text{formed}(t) -
\text{broken}(t)$ exactly.  `formed` and `broken` are **empty** at the first frame, which has no previous
frame.  A burst of `formed` marks when bonding happens; `mean_bonds` in `[inputs]` is the average of
`n_bonds`.

## Parameters

```rust
pub struct BondLifeParams {
    pub center: String,          // e.g. "Si"; required (Default is empty)
    pub neighbor: String,        // e.g. "O"; may equal center; required (Default is empty)
    pub r_bond: f64,             // a free pair bonds at r <= r_bond [Å]; required (Default is NaN)
    pub r_break: Option<f64>,    // a bond survives while r <= r_break [Å]; None = r_bond
    pub intermittency: usize,    // fill breaks of <= k frames (S_C and events); 0 = off
    pub max_lag: Option<usize>,  // longest lag [frames], 1..=N-1; None = N/2
    pub dt: f64,                 // time between stored frames [fs]; required (Default is NaN)
}
```

| CLI flag | Default | Meaning |
|---|---|---|
| `--center` | required | centre element |
| `--neighbor` | required | neighbour element (may equal `--center`) |
| `--r-bond` | required | bond-forming distance [Å] |
| `--r-break` | `--r-bond` | bond-breaking distance [Å], must be ≥ `--r-bond` |
| `--intermittency` | 0 | breaks of at most this many frames are filled |
| `--dt` | **required** | time between stored frames [fs] = MD time step × dump interval.  When the trajectory carries step numbers (LAMMPS dump, CP2K, OUTCAR), duplicated or unevenly spaced frames are refused |
| `--max-lag` | $N/2$ | longest lag [frames] |

## Output

- `bondlife_<C>-<N>[_<suffix>].csv`: `file, time, c_int, c_int_raw, s_cont`
- `bondlife_events_<C>-<N>[_<suffix>].csv`: `file, time, n_bonds, formed, broken`
- `[inputs]`: `frames`, `atoms` (centres), `candidates`, `mean_bonds`, `max_lag`, `min_origins`,
  `integral_to`, `c_int_tail`, and the four lifetimes above.

Empty fields (NaN) mean "not defined", never zero: a lag with no bonded origin, a lifetime that did not
occur within the lag axis, the events of the first frame.

## Usage

```bash
# Si–O bonds in a glass–water system; first g(r) minimum at 2.2 Å
ferro traj bondlife -i glass_water.dump --center Si --neighbor O --r-bond 2.2 --dt 1000

# O–H with a hysteresis band and 2-frame tolerance
ferro traj bondlife -i run.dump --center O --neighbor H --r-bond 1.25 --r-break 1.4 --intermittency 2 --dt 10
```

## Verification

Checked against counting every origin directly (to $10^{-12}$), and on an example glass (Zn–O, single
threshold and hysteresis with intermittency) against an independent numpy implementation ($5\times10^{-8}$,
the csv precision of the time; events identical frame by frame).  The tail correction is checked on two-state
Markov bonds, whose corrected $C_I$ is $\lambda^m$: `tau_int_integral` stays within 25% of
$(1 + \lambda) / (2(1 - \lambda))$ for `--max-lag` 200, 1000 and 2000 (19.7, 20.3, 17.4 frames against 19.5), where the raw integral grew
from 92 to 820 frames.

The numpy reference, for distances `D` of shape (frames, candidate pairs):

```python
import numpy as np
N, P = D.shape
h = np.zeros_like(D, bool); on = np.zeros(P, bool)
for t in range(N):                                  # hysteresis
    on = np.where(on, D[t] <= r_break, D[t] <= r_bond); h[t] = on
c_int_raw = np.array([(h[:N-m] & h[m:]).sum() / h[:N-m].sum() for m in range(N // 2 + 1)])
tail = np.nanmean(c_int_raw[len(c_int_raw) // 2:])
c_int = (c_int_raw - tail) / (1 - tail)
hf = h.copy()                                       # fill gaps here for --intermittency > 0
s_cont = []
for m in range(N // 2 + 1):
    cont = np.ones((N - m, P), bool)
    for u in range(m + 1): cont &= hf[u:N - m + u]
    s_cont.append(cont.sum() / hf[:N - m].sum())
```

## Troubleshooting

| Symptom | First thing to check |
|---|---|
| `no X-Y pair within r-bond = R Å in any frame` | `--r-bond` below the bond length, or the element names |
| `c_int_raw` ≈ 1 throughout, `s_cont` lifetimes empty | bonds outlive the trajectory (normal for a glass); the `s_cont` integral is a lower bound, and `c_int` times the flicker |
| warning `C_I has no plateau` | the lag axis is too short for $C_I^\text{raw}$ to level off: raise `--max-lag` (up to $N-1$) or run longer |
| `s_cont` falls much faster than `c_int_raw` | frequent breaking and re-forming — or flicker at the threshold: raise `--r-break` or `--intermittency` and see whether it persists |
| results move with `--r-bond` | threshold not in the g(r) minimum between the first two peaks |
| very many `candidates` | `--r-bond` reaches into the second shell |
| slow on a large system | a frame without a cell scans every centre–neighbour pair (a periodic frame uses a cell list) |

Not computed: angle (hydrogen-bond) criteria and the Luzar–Chandler rate constants $k$, $k'$.

## References

- D. C. Rapaport, *Mol. Phys.* **50**, 1151 (1983) — continuous vs intermittent lifetimes.
- A. Luzar and D. Chandler, *Nature* **379**, 55 (1996) — $\langle h(0)h(t)\rangle/\langle h\rangle$.
- H. Yamamoto and A. Onuki, *Phys. Rev. E* **58**, 3515 (1998) — bond breakage with two thresholds,
  $\tau_b$ at $1/e$ (eqs 3.9–3.14).
- GROMACS `gmx hbond -ac -contact`; MDAnalysis `lib.correlations.autocorrelation` with `intermittency`.
- GROMACS `do_hbac` (`src/gromacs/gmxana/gmx_hbond.cpp`, release-2023) — the tail correction
  $(C - C_\infty)/(1 - C_\infty)$, $C_\infty$ the mean over the second half of the lag axis.
