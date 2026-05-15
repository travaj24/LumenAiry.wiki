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

### `through_focus_scan`

```python
through_focus_scan(E_exit, dx, wavelength, z_values,
                   bucket_radius=None, ideal_peak=None,
                   bandlimit=True, verbose=False, progress=None)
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
| `'spot'`    | minimum mean D4σ (`(d4σ_x + d4σ_y) / 2`) |
| `'rms'`     | minimum RMS radius |
| `'bucket'`  | maximum encircled energy |

Returns the z and the metric value at that z.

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
    'delta_strehl',  # vs nominal (negative = penalty)
    'delta_spot',    # vs nominal
    'scan',          # full ThroughFocusResult
}
```

The result list starts with a `'nominal'` entry (no perturbations)
so deltas are well-defined.  Use it to **rank** which degrees of
freedom dominate the design's sensitivity.

- **`focal_length`** *(float, m)* — used to set the default scan
  bracket and to compute the diffraction-limited reference.
- **`aperture`** — clear aperture diameter [m] for the reference
  spot.
- **`z_scan_range`** *(`(z_lo, z_hi)`, optional)* — relative to
  `focal_length`.  Default `±focal_length / 20`.
- **`z_scan_n`** — samples in the through-focus scan.

### `monte_carlo_tolerancing`

```python
monte_carlo_tolerancing(prescription, wavelength, N, dx, E_source,
                        perturbation_spec, focal_length, aperture,
                        n_trials=100, seed=0,
                        z_scan_range=None, z_scan_n=21,
                        bucket_radius=None, verbose=True, progress=None)
    -> dict
```

Random tolerance analysis.  Each of `n_trials` trials draws an
independent perturbation from `perturbation_spec` and runs the
same wave + through-focus pipeline.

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

> **Per-surface draws are independent.**  Each surface's
> `decenter_std`, `tilt_std`, and `form_error_rms` are sampled
> **independently** of every other surface — no cross-surface
> coupling matrix is supported in 4.8.  Real manufacturing
> tolerances often correlate (a tilted mount tilts both barrel
> surfaces together; a thermal soak shifts every air gap in the
> same sign).  If you need correlated draws today, build the
> coupled perturbation set externally (sample once from a
> multivariate normal, materialise N per-surface dicts) and feed
> them in via the deterministic `tolerancing_sweep` API.  A
> covariance-aware `monte_carlo_tolerancing(perturbation_cov=...)`
> argument is on the roadmap.

---

## Tolerance-aware optimisation

`ToleranceAwareMerit` in `lumenairy.optimize` wraps a child merit
term so the optimizer minimises the **mean over perturbations**
rather than the nominal value.  Result: designs that are robust to
the perturbation spec, not just optimal-on-paper.  See
[[Function Reference Optimization]] for details.

---

## JAX-accelerated variants

For large parameter sweeps and tolerancing runs, Lumenairy
ships JAX-vmapped versions of the through-focus and
Monte-Carlo helpers.  All accept the same arguments as their
NumPy twins:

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
on GPU / TPU.

### `monte_carlo_tolerancing_jax`

```python
monte_carlo_tolerancing_jax(
    prescription, wavelength, N, dx, E_source,
    perturbation_spec, focal_length, aperture,
    n_trials=100, seed=0, z_scan_n=11,
    bucket_radius=None, verbose=True,
) -> dict
```

JAX equivalent of `monte_carlo_tolerancing`.  Trials are
vectorised via `jax.vmap` over the random perturbation seeds;
the per-trial Strehl evaluation runs as one JIT-compiled
kernel.

> **z_scan_n default differs between NumPy and JAX variants** —
> NumPy `monte_carlo_tolerancing` defaults to `z_scan_n=21`, the
> JAX variant defaults to `z_scan_n=11`.  The JAX-vmap version
> trades per-trial scan density for trial-count parallelism;
> bump to `z_scan_n=21` to match the NumPy variant exactly,
> or to `31` to match `design_optimize`'s internal scan
> resolution.  Other related defaults: `through_focus_scan`
> uses 21, `tolerancing_sweep` uses 21, `design_optimize` uses 31.

### `monte_carlo_tolerancing_linearized`

```python
monte_carlo_tolerancing_linearized(
    prescription, wavelength, N, dx, E_source,
    perturbation_spec, focal_length, aperture,
    n_trials=100, seed=0, z_scan_n=11,
    bucket_radius=None, verbose=True,
) -> dict
```

Fast approximation: compute the Strehl sensitivity to each
perturbation via a small finite-difference sweep, then
**compose** predictions for each trial as a linear sum.
Returns the same statistics dict as `monte_carlo_tolerancing`
at 10-50× the speed of the brute-force MC.  Good for
early-stage design tolerancing where the perturbations are
small and the linearisation is accurate; switch back to the
full MC for the final budget.

> **What counts as "small"?**  Linearisation error scales as the
> *square* of each perturbation in units of the local sensitivity
> bandwidth.  Practical thresholds for the linearised approximation
> to stay within ~5% of the full MC: decenters ≤ 50 µm (≈ λ·f/D
> for an f/4 lens), tilts ≤ 1 mrad, form-error RMS ≤ λ/10.  Past
> roughly twice these limits the residual is dominated by the
> truncated second-order term and the brute-force MC is the only
> faithful answer.  Quick check: rerun a handful of trials with
> both methods at the perturbation magnitudes you care about, and
> trust the linearised path only if the per-trial Strehl values
> agree to ~0.01.

### `tolerancing_report`

```python
tolerancing_report(result_dict, *, format='text') -> str
```

Pretty-print a `monte_carlo_tolerancing*` result dict as a
human-readable yield budget (mean / std / 5th-95th-percentile
Strehl, per-perturbation sensitivity ranking, suggested
loosen / tighten actions).  `format='markdown'` for embedding
in design notes; `format='text'` is plain ASCII.  A `'json'`
output format is on the roadmap — for now, the result dict is
already JSON-serialisable (modulo `'strehl_array'` and
`'trial_results'`, which need `tolist()` first), so
`json.dumps({k: v.tolist() if hasattr(v, 'tolist') else v for k, v
in result_dict.items()})` is the canonical interim route.

---

## See also

- [[Function Reference Lenses]] — `apply_real_lens` (with the
  per-surface `decenter`, `tilt`, `form_error` keys this module
  drives).
- [[Function Reference Optimization]] — `ToleranceAwareMerit`,
  `MultiFieldMerit`, etc.
- [[Function Reference Analysis]] — the lower-level metrics
  (`beam_d4sigma`, `radial_power_bands`) that
  `single_plane_metrics` aggregates.
- `validation/test_through_focus.py` and
  `validation/test_tolerancing.py` in the repo for round-trip
  tests and worked examples.
