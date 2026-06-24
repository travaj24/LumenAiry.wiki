# Function Reference — Through-Focus & Tolerancing

The `lumenairy.through_focus` module is the workhorse for
**image-plane analysis** and **manufacturability tolerancing**.
Given an exit-pupil complex field (typically the output of
`apply_real_lens`), it can:

- Scan along z and report per-plane peak intensity, Strehl ratio,
  spot size (D4σ), encircled energy, and more.
- Find the best-focus plane against any of those metrics.
- Apply a list of surface perturbations (decenter / tilt / form
  error) to a prescription and quantify the Strehl/spot-size hit.
- Run a Monte-Carlo tolerance analysis with statistics.

**What this physically means.** Through-focus analysis is the simulated
version of slowly racking a camera or detector back and forth near the
focal plane and recording, at each position, how sharp and bright the
spot is. Real lenses never focus perfectly — aberrations smear the focus
and *shift* where the **best** image actually forms, which is usually
NOT the textbook paraxial focal length. This module automates that
rack-focus sweep and tells you, quantitatively, where best focus is and
how good it is. The tolerancing half then asks the manufacturing
question: how far can each surface drift — decentered, tilted, or figured
imperfectly — before the design stops meeting spec?

## Quick chooser

| You want… | Use |
|---|---|
| Beam metrics at one z plane | [`single_plane_metrics`](#single_plane_metrics) |
| Strehl-denominator reference (diffraction-limited peak) | [`diffraction_limited_peak`](#diffraction_limited_peak) |
| Per-plane metrics across a z range | [`through_focus_scan`](#through_focus_scan) |
| Best-focus plane for a given metric | [`find_best_focus`](#find_best_focus) |
| Standard 4-panel through-focus plot | [`plot_through_focus`](#plot_through_focus) |
| Container for scan results | [`ThroughFocusResult`](#throughfocusresult) |
| Description of one surface perturbation | [`Perturbation`](#perturbation) |
| Build a perturbed prescription from a list | [`apply_perturbations`](#apply_perturbations) |
| Deterministic sensitivity sweep (one perturbation at a time) | [`tolerancing_sweep`](#tolerancing_sweep) |
| Monte-Carlo tolerancing with statistics | [`monte_carlo_tolerancing`](#monte_carlo_tolerancing) |
| Fast *approximate* MC (quadratic Maréchal model, no per-trial wave run) | [`monte_carlo_tolerancing_linearized`](#monte_carlo_tolerancing_linearized) |
| Format an MC result as a yield/sensitivity report | [`tolerancing_report`](#tolerancing_report) |
| Low-level JAX scan kernel (prefer `backend='jax'`) | [`through_focus_scan_jax`](#through_focus_scan_jax) |
| Low-level JAX MC kernel (prefer `backend='jax'`) | [`monte_carlo_tolerancing_jax`](#monte_carlo_tolerancing_jax) |
| Drop the cached JAX scan kernels | [`clear_through_focus_scan_jax_cache`](#clear_through_focus_scan_jax_cache) |

---

## End-to-end through-focus example

Propagate a Gaussian through a singlet, scan ±5 mm around the
nominal focal plane, find best Strehl, and plot:

```python
import numpy as np
import lumenairy as lm

N, dx, wl = 1024, 5e-6, 1550e-9
f_target = 0.100

# Source + exit-pupil field
E0, _, _ = lm.create_gaussian_beam(N, dx, sigma=1.5e-3, wavelength=wl)
lens  = lm.make_singlet(R1=51.5e-3, R2=np.inf, d=4.1e-3, glass='N-BK7')
E_exit = lm.apply_real_lens(E0, lens, wavelength=wl, dx=dx)

# Diffraction-limited reference, used as the Strehl denominator
ideal_peak = lm.diffraction_limited_peak(E_exit, wl, f_target, dx)

# Scan a 10 mm window around f_target
z_values = np.linspace(f_target - 5e-3, f_target + 5e-3, 51)
scan = lm.through_focus_scan(
    E_exit, dx, wl, z_values,
    ideal_peak=ideal_peak,
    bucket_radius=20e-6,           # encircled energy in 20 µm radius
    verbose=False,
)

z_best, strehl_best = lm.find_best_focus(scan, metric='strehl')
print(f'Best focus at z = {z_best*1e3:.3f} mm, Strehl = {strehl_best:.4f}')

lm.plot_through_focus(scan, best_z=z_best, show=True)
```

---

## Single-plane metrics

### `single_plane_metrics`

```python
single_plane_metrics(E, dx, wavelength, dy=None,
                     bucket_radius=None, ideal_peak=None) -> dict
```

Beam diagnostics at one z plane.  Returns a dict:

```python
{
    'peak_I',          # peak |E|²
    'total_power',     # ∫ |E|² dA
    'centroid_x', 'centroid_y',
    'd4sigma_x', 'd4sigma_y',
    'rms_radius',      # √(σx² + σy²) where σ = D4σ/4
    'power_in_bucket', # only if bucket_radius given
    'strehl',          # only if ideal_peak given
}
```

Use it to instrument a custom z-scan loop, or as a cheap "did it
focus" sanity check.

**What `d4sigma` / `rms_radius` mean.** `d4sigma_x` is the "D-four-sigma"
beam diameter — literally four times the intensity-weighted standard
deviation of the spot along x (and likewise `d4sigma_y`). It is the
ISO-standard, fit-free way to say "how wide is the blob," and unlike
FWHM it degrades gracefully on non-Gaussian, aberrated spots that have no
single clean peak. The `rms_radius` field is

$$
r_\text{rms} = \sqrt{\sigma_x^2 + \sigma_y^2}, \qquad \sigma = D4\sigma/4,
$$

which collapses the two axes into a single radial width. As a focus metric,
reach for **`rms`/`spot`** (these widths) when you care about
blur/resolution, **`power_in_bucket`** when a fixed downstream stop or
pixel defines an acceptance radius, and **`strehl`** (below) when on-axis
brightness is what matters.

### `diffraction_limited_peak`

```python
diffraction_limited_peak(E_exit, wavelength, f, dx, bandlimit=True) -> float
```

Compute the peak intensity of the **ideal** focus produced by the
exit pupil's amplitude (phase stripped, replaced with a perfect
converging wavefront of focal length `f`), propagated by the same
ASM the through-focus scan uses.  Numerical factors cancel
exactly, so the resulting Strehl ratio is directly comparable.

This is what you pass as `ideal_peak` to `through_focus_scan` and
to the merit terms in `lumenairy.optimize`.

**The physical "why."** The Strehl ratio is

$$
S = \frac{\text{actual peak brightness}}{\text{peak brightness of a perfect lens of the same aperture}}.
$$

A Strehl of $1.0$ is diffraction-limited; the engineering rule of thumb
is $S \ge 0.8 \approx$ "effectively perfect" (the **Maréchal criterion**,
corresponding to an RMS wavefront error of about $\lambda/14$). This
function builds the perfect-lens reference by keeping your pupil's
*amplitude* but throwing away its (aberrated) *phase* and substituting an
ideal converging wavefront, then focusing it the **same** way the scan
does so the two numbers divide cleanly and all numerical prefactors
cancel. That phase-stripping is the whole trick — it isolates exactly how
much the aberrations alone cost you, independent of apodization or grid
conventions.

---

## The scan

### `ThroughFocusResult`

```python
@dataclass
class ThroughFocusResult:
    z: ndarray              # axial positions [m]
    peak_I: ndarray         # per-plane peak intensity
    strehl: ndarray         # NaN if ideal_peak not provided
    d4sigma_x: ndarray
    d4sigma_y: ndarray
    rms_radius: ndarray
    power_in_bucket: ndarray  # NaN if bucket_radius not provided

    # Provenance fields (preserved through pickling / re-plotting)
    wavelength: float
    dx: float
    bucket_radius: float
    ideal_peak: float
    best_focus_strehl: float
    best_focus_spot: float
```

A pickle-friendly container.  Save it with `joblib.dump` if you
want to compare multiple designs without re-running the scan.

The two `best_focus_*` summary fields are **populated automatically**
by the scan (the NumPy path since v5.4.6; the JAX path always did), so
you usually don't need a separate `find_best_focus` call just for a
quick headline number:

- `best_focus_strehl` = the maximum Strehl over the scan (`NaN` if no
  `ideal_peak` was supplied).
- `best_focus_spot` = the minimum `rms_radius` over the scan.

Use [`find_best_focus`](#find_best_focus) when you also need the *z* of
the optimum or want to optimize a different metric (e.g. `'bucket'`).

### `through_focus_scan`

```python
through_focus_scan(E_exit, dx, wavelength, z_values,
                   bucket_radius=None, ideal_peak=None,
                   bandlimit=True, verbose=False, progress=None,
                   *, backend='numpy')
    -> ThroughFocusResult
```

Propagate `E_exit` to each z in `z_values` and collect metrics.

- **`E_exit`** — exit-pupil field (output of `apply_real_lens`,
  applied to a collimated source for canonical Strehl).
- **`z_values`** — axial distances past the exit plane.  Typically
  a `linspace` bracketing the expected focal plane.  May include
  negative values.
- **`bucket_radius`** *(float, m, optional)* — radius for the
  encircled-energy column.  Omit to skip.
- **`ideal_peak`** *(float, optional)* — required for Strehl;
  see `diffraction_limited_peak`.
- **`bandlimit`** — passed to `angular_spectrum_propagate`.
- **`progress`** — optional progress callback (takes
  `(phase, fraction, elapsed_s, note)`).
- **`backend`** *(keyword-only, `'numpy'` | `'jax'`, default
  `'numpy'`)* — pass `backend='jax'` to dispatch the whole scan to the
  JAX-traced kernel. The docstring calls this **the canonical 4.7+ way
  to opt into the JAX path**; the standalone
  [`through_focus_scan_jax`](#through_focus_scan_jax) remains importable
  but is no longer the preferred entry point. (The JAX path ignores
  `verbose`/`progress`, since the scan runs as one fused call.)

Each call propagates from the **exit plane** to the target z (not
incrementally), so the cost is `n_z × ASM`.  The ASM transfer-
function cache makes repeated identical-distance propagations
cheap; varying-distance scans rebuild `H` once per plane.

### `find_best_focus`

```python
find_best_focus(scan, metric='strehl') -> (z_best, value_best)
```

Locate the z that optimises the chosen metric.  Available
metrics:

| `metric` | Optimum |
|---|---|
| `'strehl'`  | maximum Strehl |
| `'peak_I'`  | maximum peak intensity |
| `'spot'`    | minimum mean D4σ ($(d4\sigma_x + d4\sigma_y)/2$) |
| `'rms'`     | minimum RMS radius |
| `'bucket'`  | maximum encircled energy |

Returns the z and the metric value at that z.

**Best focus is metric-dependent.** The *z* that maximizes peak Strehl
is generally **not** the *z* that minimizes spot diameter or maximizes
power-in-a-bucket — aberrations trade peak height against wing energy, so
the brightest plane and the tightest plane sit at different depths. Pick
the metric that matches your downstream use:

- **`'strehl'` / `'peak_I'`** when on-axis brightness matters — coupling
  into a single-mode fiber, or hitting a detector pixel hard.
- **`'spot'` / `'rms'`** when you care about resolution or blur (imaging,
  spot-size budgets).
- **`'bucket'`** when a fixed acceptance radius (a stop, a pixel, a fiber
  core) defines success, so wing energy inside that radius is what counts.

### `plot_through_focus`

```python
plot_through_focus(scan, best_z=None, path=None, show=False)
    -> (fig, axes)
```

Standard 4-panel plot: peak intensity, Strehl, spot diameter
(D4σ_x, D4σ_y, and 2·RMS overlaid), encircled energy.  All vs z
in millimetres.

- **`best_z`** *(float, optional, m)* — vertical line marking
  best focus.
- **`path`** — save to file (`.png`, `.pdf`).
- **`show`** — call `plt.show()` before returning.

---

## Tolerancing

**What tolerancing is for.** Tolerancing answers the manufacturing
question: how much can each surface be *off* — decentered, tilted, or
figured imperfectly — before the design stops working? A **decenter** is
the surface slid sideways; a **tilt** is the surface rotated; a
**form_error** is the surface not being its ideal shape (a measured or
random figure-error map). There are two complementary workflows:

- The **deterministic sweep** ([`tolerancing_sweep`](#tolerancing_sweep))
  perturbs one thing at a time to **rank** sensitivities — "which
  alignment is the killer?"
- The **Monte-Carlo run**
  ([`monte_carlo_tolerancing`](#monte_carlo_tolerancing)) rolls all of
  them randomly together to predict **yield** — "what fraction of built
  units will pass?"

A useful mental model: each tolerance is a *spring* that pulls Strehl
down a little, and there are hard *walls* (the acceptance threshold) you
must not cross. The sweep tells you which springs are stiffest; the MC
tells you how often the random pile-up of all springs pushes a unit past
the wall.

### `Perturbation`

```python
@dataclass
class Perturbation:
    surface_index: int
    decenter: (float, float) = (0.0, 0.0)   # lateral shift [m]
    tilt:     (float, float) = (0.0, 0.0)   # small-angle tilt [rad]
    form_error: ndarray | None = None       # additive sag map [m]
    form_error_rms: float = 0.0             # generate random map at eval
    random_seed: int | None = None
    name: str = ''
```

Description of one surface perturbation:

- `decenter` and `tilt` map directly onto the per-surface
  `'decenter'` / `'tilt'` keys in the prescription dict (same
  format `apply_real_lens` already understands).
- `form_error` is an explicit ndarray-of-sag (must match the
  simulation grid).  Use this when you have a measured figure-error
  map.
- `form_error_rms` is an alternative — generate a *fresh* gaussian-
  smoothed random map at evaluation time, scaled to the requested
  RMS.  Reproducible via `random_seed`.

### `apply_perturbations`

```python
apply_perturbations(prescription, perturbations, N=None, dx=None) -> dict
```

Return a deep-copied prescription with each perturbation applied.
The original is **not** mutated.

`N` and `dx` are required only when any perturbation specifies
`form_error_rms` (to allocate the random map on the right grid).
Pass them whenever you might be generating maps; they are ignored
for explicit-`form_error` and pure decenter/tilt perturbations.

### `tolerancing_sweep`

```python
tolerancing_sweep(prescription, wavelength, N, dx, E_source,
                  perturbations,
                  focal_length, aperture,
                  z_scan_range=None, z_scan_n=21,
                  bucket_radius=None, verbose=True, progress=None)
    -> list[dict]
```

Deterministic sensitivity sweep: for each `Perturbation` in the
list, build the perturbed prescription, run `apply_real_lens` +
`through_focus_scan`, and record:

```python
{
    'name', 'z_best',
    'strehl_peak', 'd4sigma_min', 'rms_min',
    'delta_strehl',  # vs nominal (negative = penalty) — perturbation entries only
    'delta_spot',    # vs nominal                       — perturbation entries only
    'scan',          # full ThroughFocusResult
}
```

The result list starts with a `'nominal'` entry (no perturbations) so
the per-perturbation deltas are well-defined.  Use it to **rank** which
degrees of freedom dominate the design's sensitivity.

> **The leading `'nominal'` entry has no `delta_strehl` / `delta_spot`
> keys.**  The source sets those keys only inside the per-perturbation
> loop, so they are present on `results[1:]` but **absent** on
> `results[0]`.  Don't index `results[0]['delta_strehl']` — it raises
> `KeyError`.  (The nominal entry is the *reference* the deltas are
> measured against, so by construction its own deltas would be zero.)

- **`focal_length`** *(float, m)* — used to set the default scan
  bracket and to compute the diffraction-limited reference.
- **`aperture`** — accepted for API symmetry with the Monte-Carlo
  helpers, but currently **unused** in the diffraction-limited reference
  path: the reference is built from `focal_length` alone via
  [`diffraction_limited_peak`](#diffraction_limited_peak) (the exit
  pupil already carries the aperture). Pass your clear-aperture diameter
  [m] anyway for forward-compatibility.
- **`z_scan_range`** *(`(z_lo, z_hi)`, optional)* — relative to
  `focal_length`.  Default `±focal_length / 20`.
- **`z_scan_n`** — samples in the through-focus scan.

### `monte_carlo_tolerancing`

```python
monte_carlo_tolerancing(prescription, wavelength, N, dx, E_source,
                        perturbation_spec, focal_length, aperture,
                        n_trials=100, seed=0,
                        z_scan_range=None, z_scan_n=21,
                        bucket_radius=None, verbose=True, progress=None,
                        *, backend='numpy')
    -> dict
```

Random tolerance analysis.  Each of `n_trials` trials draws an
independent perturbation from `perturbation_spec` and runs the
same wave + through-focus pipeline.

Pass the keyword-only **`backend='jax'`** to dispatch to
[`monte_carlo_tolerancing_jax`](#monte_carlo_tolerancing_jax) — the same
canonical-dispatch story as `through_focus_scan`. The standalone `_jax`
function stays importable but the kwarg is the preferred entry point.

`perturbation_spec` is a list of dicts, one per surface
perturbation:

```python
[
    {'surface_index': 0,
     'decenter_std':   50e-6,    # 1σ isotropic lateral [m]
     'tilt_std':        0.5e-3,  # 1σ isotropic tilt [rad]
     'form_error_rms':  20e-9},  # RMS sag, fresh draw per trial
    # ... additional surfaces ...
]
```

Trial `i` uses `seed + i` so re-running with the same `seed` is
bit-for-bit reproducible.

Returns aggregate statistics:

```python
{
    'strehl_peak_mean',
    'strehl_peak_std',
    'strehl_peak_p05',   # 5th percentile
    'strehl_peak_p50',   # median
    'strehl_peak_p95',   # 95th percentile
    'strehl_array',      # ndarray of per-trial Strehl
    'trial_results',     # list of per-trial dicts (z_best, strehl_peak)
}
```

For tolerance budgeting use the **p05** as the "yield-cutoff"
Strehl: only the worst 5% of manufactured systems fall below it.

**Think of p05 as the spec you can promise.** If you build 100 units
with these tolerances, 95 of them will have Strehl at or above the p05
value — so p05 is the natural number to put on a datasheet or to compare
against a customer's acceptance threshold. The **mean** tells you the
*typical* unit; **p05** tells you the *bad-but-shippable* unit. If p05
already clears your acceptance Strehl, your tolerance budget is safe; if
it doesn't, tighten the knobs the sensitivity ranking
([`tolerancing_report`](#tolerancing_report)) flags as worst.

> **Per-surface draws are independent.**  Each surface's
> `decenter_std`, `tilt_std`, and `form_error_rms` are sampled
> **independently** of every other surface — there is no cross-surface
> coupling-matrix argument in v5.14.3.  Real manufacturing tolerances
> often correlate (a tilted mount tilts both barrel surfaces together; a
> thermal soak shifts every air gap in the same sign).  If you need
> correlated draws, build the coupled perturbation set externally
> (sample once from a multivariate normal, materialise *N* per-surface
> `Perturbation` lists) and feed them in via the deterministic
> [`tolerancing_sweep`](#tolerancing_sweep) API — one sweep call per
> drawn realization.

### `monte_carlo_tolerancing_linearized`

```python
monte_carlo_tolerancing_linearized(
    prescription, wavelength, N, dx, E_source,
    perturbation_spec, focal_length, aperture,
    n_trials=100, seed=0, z_scan_n=11,
    bucket_radius=None, verbose=True,
) -> dict
```

A **fast, approximate** drop-in for `monte_carlo_tolerancing` (pure
NumPy — not a JAX function). Instead of running a full wave +
through-focus pipeline for every one of `n_trials` trials, it does a
*single* small finite-difference sweep — one $+1\sigma$ probe per knob
($\text{decenter}\_x, \text{decenter}\_y, \text{tilt}\_x, \text{tilt}\_y, \delta\_\mathrm{form}$
per surface) — and then synthesizes all the trials analytically from
those few probes. Returns the same statistics dict as
`monte_carlo_tolerancing` (so it drops into
[`tolerancing_report`](#tolerancing_report) unchanged), plus
`'method': 'linearized'`, `'nominal_strehl'`, and `'sensitivities'`.

Cost is **1 nominal eval + ~5 probes per surface**, *independent of*
`n_trials`; roughly 3–6× faster than the brute-force MC for 100 trials
(more as you raise `n_trials`).

**The model is quadratic, not linear (Maréchal).** Strehl is flat to
first order around the nominal — the Maréchal approximation reads

$$
S \approx \exp(-\sigma_\phi^2) \approx 1 - \sigma_\phi^2 ,
$$

which is quadratic in the wavefront error, so the *linear* sensitivity
$dS/dk$ is essentially zero and a naive linear superposition produces a
wrong, mean-zero distribution centered on $S_\text{nom}$ (this was the
pre-4.10.2 behavior and was removed as unphysical). Instead, for each
knob $k$ the routine fits a per-knob quadratic coefficient

$$
a_k = \frac{S_\text{nom} - S(+1\sigma_k)}{\sigma_k^2},
\qquad a_k \ge 0
$$

(the $a_k \ge 0$ clip enforces the Maréchal invariant
$S_\text{perturbed} \le S_\text{nom}$ — any perturbation can only *cost*
Strehl, so an FD probe that noise-flips $S(+1\sigma) > S_\text{nom}$ is
clamped to "zero effect" rather than allowed to *improve* Strehl). Each
trial then draws independent Gaussian knob values $\xi_k \sim N(0,\sigma_k)$
and composes

$$
S_\text{pred} = S_\text{nom} - \sum_k a_k \xi_k^2 ,
$$

the variance of each independent aberration mode adding into the total
phase variance. The result is clamped to $[0, 1]$.

> **What counts as "small"?**  Because the model already retains the
> quadratic Maréchal term, the leading residual is the *next*
> (truncated, quartic) term: the error scales with the **fourth power**
> of each perturbation, not the square. The source's own guidance for
> the approximation to hold is **decenter ~5 µm, tilt ~1 mrad,
> form-error RMS ~10 nm**; well past those magnitudes the quartic
> truncation dominates and only the full MC is faithful. Quick check:
> rerun a handful of trials with both methods at the magnitudes you care
> about, and trust the linearised path only if the per-trial Strehl
> values agree to ~0.01. Use the full MC for final tolerance-budget
> sign-off.

### `tolerancing_report`

```python
tolerancing_report(stats, *,
                   perturbation_spec=None,
                   trial_perturbations=None,
                   strehl_thresholds=(0.5, 0.7, 0.8, 0.9, 0.95),
                   n_yield_curve_points=51,
                   format='text')
    -> str | dict
```

Turn the dict returned by `monte_carlo_tolerancing` /
`monte_carlo_tolerancing_jax` / `monte_carlo_tolerancing_linearized`
(any of them — they share the result schema) into a human-readable
**yield budget**. The input `stats` **must** have `strehl_array`
populated (all three MC variants return it); a missing key raises
`ValueError`.

It computes:

1. **Summary statistics** — `mean`, `std`, `p05`/`p50`/`p95`, `min`,
   `max` over the *finite* trials.
2. **Yield at thresholds** — $P(S_\text{peak} > T)$ for each `T` in
   `strehl_thresholds`. This is the shippable-fraction table: e.g.
   $P(S_\text{peak} > 0.8) = 92$% means 92% of built units clear the
   Maréchal "effectively perfect" line.
3. **Yield curve** — a `(threshold, yield)` CDF sampled at
   `n_yield_curve_points` points, ready to plot as a yield-vs-spec curve.
4. **Per-knob sensitivity ranking** *(optional)* — supply the original
   `perturbation_spec` **and** `trial_perturbations` (one `Perturbation`
   list per trial, in spec order) and it ranks each knob
   (`s{i}_decenter_x`, `s{i}_tilt_y`, `s{i}_form_error`, …) by the
   absolute correlation of $|\text{perturbation}|$ with Strehl loss
   $(1-S)$. This is the "which alignment is the killer?" answer derived
   directly from the random run. Supplying `perturbation_spec` *without*
   `trial_perturbations` skips the ranking and records a
   `sensitivity_note` explaining why.

`format='text'` (default) returns a printable ASCII string;
`format='dict'` returns the structured report dict with keys
`n_trials`, `n_valid_trials`, `strehl_summary`, `yields`, `yield_curve`,
`sensitivity_ranking`, and `sensitivity_note`. (There is **no**
`'markdown'` or `'json'` format — the dict is already plain Python plus
NumPy arrays, so `json.dumps` it after a `.tolist()` on the array
fields if you need JSON.)

---

## Tolerance-aware optimisation

`ToleranceAwareMerit` in `lumenairy.optimize` wraps a child merit
term so the optimizer minimises the **mean over perturbations**
rather than the nominal value.  Result: designs that are robust to
the perturbation spec, not just optimal-on-paper.  See
[[Function Reference Optimization]] for details.

---

## JAX backend — the `backend='jax'` path (recommended) and the low-level kernels

For large parameter sweeps and tolerancing runs, Lumenairy ships
JAX-vmapped implementations of the through-focus and Monte-Carlo
pipelines. **The canonical (post-4.7) way to use them is the
`backend='jax'` keyword on the NumPy entry points** —
[`through_focus_scan(..., backend='jax')`](#through_focus_scan) and
[`monte_carlo_tolerancing(..., backend='jax')`](#monte_carlo_tolerancing).
Those dispatch to the kernels below and keep the same return contract,
so JAX is opt-in without changing your call sites.

The two standalone `_jax` functions below remain importable but are the
**low-level entry points** — reach for them directly only if you want to
bypass the NumPy wrapper (e.g. to pass `monte_carlo_tolerancing_jax`'s
`wave_propagator` knob, which the dispatcher does not forward).

### `through_focus_scan_jax`

```python
through_focus_scan_jax(
    E_exit, dx, wavelength, z_values,
    bucket_radius=None, ideal_peak=None,
    bandlimit=True,
) -> ThroughFocusResult
```

Functional / immutable JAX implementation that propagates every
z-plane in a single fused kernel via `jax.vmap`.  5-15× faster
than the NumPy loop for 30+ point scans on CPU; larger speedup
on GPU / TPU.  No `verbose` / `progress` callbacks — the whole scan
is one fused call.

The inner ASM kernel is **jit-compiled once per
`(shape, dtype, dx, wavelength, bandlimit)`** and cached at module
scope, so repeated calls on the same configuration reuse the compiled
XLA binary (a large first-call-vs-warm-call speedup). Use
[`clear_through_focus_scan_jax_cache()`](#clear_through_focus_scan_jax_cache)
to drop those cached kernels.

### `clear_through_focus_scan_jax_cache`

```python
clear_through_focus_scan_jax_cache() -> None
```

Drop every cached jit'd `through_focus_scan_jax` kernel, forcing the
next call to re-trace and re-cache from scratch. The escape hatch for
unit tests that pin cache mechanics, or long-running pipelines that want
to release compiled XLA executables between configurations. (It is also
registered with the central cache registry, so `clear_asm_caches()`
clears it too.)

### `monte_carlo_tolerancing_jax`

```python
monte_carlo_tolerancing_jax(
    prescription, wavelength, N, dx, E_source,
    perturbation_spec, focal_length, aperture,
    n_trials=100, seed=0,
    z_scan_range=None, z_scan_n=21,
    bucket_radius=None,
    wave_propagator='real_lens_traced_jax',
    verbose=True, progress=None,
) -> dict
```

JAX equivalent of `monte_carlo_tolerancing`. The trial loop is
**sequential** (perturbation generation runs on a Python prescription
dict and can't be vmap'd); the speedup comes from each trial's
through-focus scan running as one fused
[`through_focus_scan_jax`](#through_focus_scan_jax) kernel. Same return
contract as `monte_carlo_tolerancing` (including `strehl_array`).

- **`wave_propagator`** *(`'real_lens_traced_jax'` | `'real_lens'`,
  default `'real_lens_traced_jax'`)* — chooses the wave leg.
  `'real_lens_traced_jax'` is the differentiable, ray-traced OPD-screen
  propagator (`apply_real_lens_traced_jax`) — fast and AD-friendly.
  `'real_lens'` falls back to the analytic NumPy `apply_real_lens` if you
  need its full diffraction-amplitude treatment rather than the
  ray-traced OPD screen. This knob is only reachable by calling
  `monte_carlo_tolerancing_jax` directly — the `backend='jax'`
  dispatcher uses the default.

> **`z_scan_n` defaults, reconciled.** The JAX Monte-Carlo variant
> defaults to **`z_scan_n=21`** — the *same* as its NumPy twin
> `monte_carlo_tolerancing` (an earlier doc claimed `11`; that was
> wrong). The `z_scan_n=11` default belongs to
> [`monte_carlo_tolerancing_linearized`](#monte_carlo_tolerancing_linearized),
> not the JAX MC. For reference, the related scan-density defaults
> across the module are: `monte_carlo_tolerancing` = 21,
> `monte_carlo_tolerancing_jax` = 21, `tolerancing_sweep` = 21,
> `monte_carlo_tolerancing_linearized` = 11, and `design_optimize`'s
> internal through-focus scan = 31. (`through_focus_scan` itself takes an
> explicit `z_values` array, so it has no `z_scan_n` default.)

---

## See also

- [[Function Reference Lenses]] — `apply_real_lens` (with the
  per-surface `decenter`, `tilt`, `form_error` keys this module
  drives).
- [[Function Reference Optimization]] — `ToleranceAwareMerit`,
  `MultiFieldMerit`, etc.
- [[Function-Reference-Constraints-and-Multi-Objective]] — driving the
  tolerancing yield into a multi-objective design loop.
- [[Function Reference Analysis]] — the lower-level metrics
  (`beam_d4sigma`, `radial_power_bands`) that
  `single_plane_metrics` aggregates.
- [[Function-Reference-Materials-and-Coatings]] — the glass/material
  definitions the perturbed prescriptions reference.
- `validation/test_through_focus.py` and
  `validation/test_tolerancing.py` in the repo for round-trip
  tests and worked examples.
