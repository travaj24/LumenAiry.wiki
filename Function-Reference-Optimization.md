# Function Reference — Design Optimization

The `lumenairy.optimize` module is a hybrid wave/ray lens-design
optimizer.  You give it (a) a *parameterization* — which fields of
a prescription dict are free, with bounds — and (b) a *merit
function* assembled from composable term classes.  It runs
`scipy.optimize.minimize` (or `least_squares`) under the hood and
returns the optimized prescription plus diagnostics.

The design is intentionally lower-level than Zemax's "merit
function editor".  Every iteration:

1. Builds the current prescription from the parameter vector.
2. Runs the **fast geometric leg** — paraxial ray trace, ABCD
   matrix, focal lengths, Seidel coefficients.
3. Optionally runs the **wave-optics leg** — `apply_real_lens` (or
   `_traced`), exit-pupil OPD extraction, through-focus Strehl.
4. Sums each merit term's contribution into a scalar.

Wave-leg merits are skipped automatically if no merit term needs
them.  This is the lever for fast-then-thorough workflows: tune
focal length geometrically first, then enable wave merits for
final polish.

## Quick chooser

| You want… | Use |
|---|---|
| Free variables on **one** prescription | [`DesignParameterization`](#designparameterization) |
| Free variables across **multiple** prescriptions jointly | [`MultiPrescriptionParameterization`](#multiprescriptionparameterization) |
| Run the optimizer | [`design_optimize`](#design_optimize) |
| Pin focal length / BFL | [`FocalLengthMerit`](#focallengthmerit), [`BackFocalLengthMerit`](#backfocallengthmerit) |
| Hit a Strehl target | [`StrehlMerit`](#strehlmerit) |
| Hit an RMS-wavefront target (waves) | [`RMSWavefrontMerit`](#rmswavefrontmerit) |
| Match an ideal thin lens (single element) | [`MatchIdealThinLensMerit`](#matchidealthinlensmerit) |
| Match an ideal multi-element architecture | [`MatchIdealSystemMerit`](#matchidealsystemmerit) |
| Match a measured / target wavefront | [`MatchTargetOPDMerit`](#matchtargetopdmerit) |
| Pin specific Zernike coefficients | [`ZernikeCoefficientMerit`](#zernikecoefficientmerit) |
| Penalise spherical aberration (Seidel `S_I`) | [`SphericalSeidelMerit`](#sphericalseidelmerit) |
| Penalise spot-RMS at best focus | [`SpotSizeMerit`](#spotsizemerit) |
| Achromatise (minimise focal-shift across wavelengths) | [`ChromaticFocalShiftMerit`](#chromaticfocalshiftmerit) |
| Run a child merit at multiple wavelengths | [`MultiWavelengthMerit`](#multiwavelengthmerit) |
| Run a child merit at multiple field angles | [`MultiFieldMerit`](#multifieldmerit) |
| Manufacturability (min/max thickness, min BFL, max f/#) | [`MinThicknessMerit`](#minthicknessmerit), [`MaxThicknessMerit`](#maxthicknessmerit), [`MinBackFocalLengthMerit`](#minbackfocallengthmerit), [`MaxFNumberMerit`](#maxfnumbermerit) |
| Optimise the *robust* mean over tolerance perturbations | [`ToleranceAwareMerit`](#toleranceawaremerit) |
| Combine merits / inject a Python callable | [`CompositeMerit`](#compositemerit), [`CallableMerit`](#callablemerit) |

Every merit-term class subclasses `MeritTerm`.  All take a
`weight` keyword (default `1.0`); the optimizer minimises the sum
of `weight × term_value`.  Most terms are **squared residuals** so
weights compose naturally.

---

## Worked example

Optimize a Thorlabs AC254-100-C achromat to maximise on-axis Strehl
while pinning EFL ≈ 100 mm and respecting manufacturability:

```python
import lumenairy as lm

# 1. Start from a real catalog prescription as the template.
# AC254-100-C is the 25.4 mm NIR2 achromat (1050-1700 nm coating);
# we deliberately clip to a 10 mm sub-aperture (f/10 instead of
# the lens's native f/4) so the wave leg fits a 512 grid at the
# 20 µm pitch below.  For a full f/4 simulation pass aperture
# 25e-3 and N >= 2048 dx <= 5e-6.
template = lm.thorlabs_lens('AC254-100-C')
template['aperture_diameter'] = 10e-3

# 2. Free-up the first three radii and the cement gap
param = lm.DesignParameterization(
    template,
    free_vars=[
        ('surfaces', 0, 'radius'),
        ('surfaces', 1, 'radius'),
        ('surfaces', 2, 'radius'),
        ('thicknesses', 0),
    ],
    bounds=[
        ( 50e-3,  80e-3),
        (-60e-3, -30e-3),
        (-250e-3, -150e-3),
        (  4e-3,   8e-3),
    ],
)

# 3. Build the merit function.
# Note: StrehlMerit(min_strehl=0.95) corresponds via Marechal
# (S ~ exp(-(2π σ)²)) to sigma ~ 36 mwaves -- *tighter* than the
# RMSWavefrontMerit(max_rms_waves=0.05) below.  Once Strehl
# saturates, the RMS term is automatically satisfied.  This is a
# deliberate choice for the demo (showing two merit families in
# one example); for a real design either tighten the RMS bound
# (e.g. max_rms_waves=0.03 to add a meaningful constraint) or
# substitute SphericalSeidelMerit / MaxFNumberMerit / similar.
merit = [
    lm.FocalLengthMerit(target=100e-3,           weight=1.0),
    lm.StrehlMerit(min_strehl=0.95,              weight=10.0),
    lm.RMSWavefrontMerit(max_rms_waves=0.05,     weight=50.0),
    lm.MinThicknessMerit(min_thickness=2e-3,     weight=100.0),
]

# 4. Run
result = lm.design_optimize(
    param, merit,
    wavelength=1.31e-6,
    N=512, dx=20e-6,
    method='L-BFGS-B',
    max_iter=80,
    verbose=True,
)

print(f'Final merit       : {result.merit:.6e}')
print(f'EFL (final)       : {result.context_final.efl*1e3:.3f} mm')
print(f'Strehl best-focus : {result.context_final.strehl_best:.4f}')
print(f'RMS wavefront     : {result.context_final.rms_wavefront_waves():.4f} waves')

# `result.prescription` is a dict ready for apply_real_lens / propagate_through_system
```

---

## Parameterization

### `DesignParameterization`

```python
DesignParameterization(template, free_vars, bounds=None)
```

Maps a flat parameter vector to a prescription dict.

- **`template`** *(dict)* — base prescription.  Deep-copied each
  call; nothing in the template is mutated.
- **`free_vars`** *(list of tuples)* — each tuple is a **path**
  into the prescription dict.  Three forms:
  - `('surfaces', i, key)` — surface-i field (`'radius'`,
    `'conic'`, `'radius_y'`, …).
  - `('thicknesses', i)` — `thicknesses[i]`.
  - `('aperture_diameter',)` — top-level field.
- **`bounds`** *(list of `(lo, hi)` or None)* — same length as
  `free_vars`; pass `None` for an entry to leave that parameter
  unbounded.  Used only by bounded scipy methods (`'L-BFGS-B'`,
  `'TNC'`, `'SLSQP'`).

**Methods:**
- `n_params` — number of free variables.
- `initial_values()` — read the template values into a starting
  `x0` vector.
- `build(x)` — return a deep copy of `template` with free vars
  set to `x`.

### `MultiPrescriptionParameterization`

```python
MultiPrescriptionParameterization(templates, free_vars, bounds=None)
```

Joint optimisation across multiple prescriptions.  Each
`free_vars` entry starts with an integer prescription index, then
the same path tuple format as `DesignParameterization`:

```python
param = lm.MultiPrescriptionParameterization(
    templates=[obj_template, eye_template],
    free_vars=[
        (0, 'surfaces', 0, 'radius'),    # objective R1
        (0, 'surfaces', 2, 'radius'),    # objective R3
        (1, 'surfaces', 0, 'radius'),    # eyepiece R1
        (1, 'thicknesses', 1),           # eyepiece inner thickness
    ],
    bounds=[(100e-3, 300e-3), (-300e-3, -50e-3),
            (20e-3, 100e-3),  (1e-3,    5e-3)],
)
```

`build(x)` returns a *list* of concrete prescriptions.  Use with
`MatchIdealSystemMerit` and the `_prescription_` placeholder
(see below) to wire each prescription into a multi-element
architecture.

---

## The merit-term zoo

All merit-term classes share:

```python
class MyMerit(MeritTerm):
    weight: float
    needs_wave: bool   # if True the optimizer runs the wave leg
    name: str
    def evaluate(self, ctx) -> float: ...
```

`needs_wave = True` triggers the (expensive) wave-optics leg —
`apply_real_lens` + through-focus scan + OPD decomposition.

### Geometric (fast) terms

#### `FocalLengthMerit`

```python
FocalLengthMerit(target, weight=1.0)
```

`weight × ((efl - target) / target)²`.  When `target = 0`
(collimator / afocal), falls back to `weight × efl²` so pushing
EFL toward infinity drives the merit to zero.

#### `BackFocalLengthMerit`

```python
BackFocalLengthMerit(target, weight=1.0)
```

Same form but on the back-focal length (vertex-to-image distance).
Same zero-target fallback.

#### `SphericalSeidelMerit`

```python
SphericalSeidelMerit(weight=1.0)
```

`weight × S_I²` — pulls third-order spherical aberration toward
zero.  Cheap; useful as a starting nudge before wave-merit
polish.

#### `MinThicknessMerit`, `MaxThicknessMerit`

```python
MinThicknessMerit(min_thickness=1e-3, weight=1.0)
MaxThicknessMerit(max_thickness=20e-3, weight=1.0)
```

Penalise glass / air-gap thicknesses outside the manufacturable
range.  `weight × Σ max(0, deficit_or_excess)²`.

#### `MinBackFocalLengthMerit`

```python
MinBackFocalLengthMerit(min_bfl=5e-3, weight=1.0)
```

Keeps clearance for a sensor package / housing.

#### `MaxFNumberMerit`

```python
MaxFNumberMerit(max_f_number=8.0, weight=1.0)
```

Push the f/# below a target — drives the optimizer toward a
faster lens for a given EFL.

#### `ChromaticFocalShiftMerit`

```python
ChromaticFocalShiftMerit(weight=1.0)
```

Penalises the peak-to-valley spread of EFL across wavelengths.
Wrap with [`MultiWavelengthMerit`](#multiwavelengthmerit) to
populate the per-wavelength EFL list.

### Wave-optics terms

#### `StrehlMerit`

```python
StrehlMerit(min_strehl=0.8, weight=1.0)
```

`weight × max(0, min_strehl - best_strehl)²`.  Asymmetric — once
Strehl exceeds the target, this term contributes zero (so it
won't fight other terms).

#### `RMSWavefrontMerit`

```python
RMSWavefrontMerit(max_rms_waves=0.07, n_modes=21,
                  exclude_low_order=4, weight=1.0)
```

`weight × max(0, rms_waves - target)²`.  Decomposes the exit-pupil
OPD onto the first `n_modes` Zernikes (OSA/ANSI single-index
convention -- `j=0` is piston, `j=1` is Y-tilt, `j=2` is X-tilt,
`j=3` is defocus, `j=4` is astigmatism, ...) and computes the RMS
of modes from index `exclude_low_order` onwards:

- `exclude_low_order=1` keeps tilt + defocus in the metric (most
  conservative).
- `exclude_low_order=3` excludes piston + 2 tilts (matches
  "image-quality" RMS that ignores residual pointing).
- `exclude_low_order=4` (**default**) also excludes defocus —
  the "after-best-focus" convention.

> Indexing follows **OSA / ANSI** convention, not Noll.  If you're
> coming from POPPy or an AO-community library that uses Noll
> ordering ($j=1$ is piston), remap the per-mode coefficients
> before comparing.

#### `SpotSizeMerit`

```python
SpotSizeMerit(max_rms_radius, weight=1.0)
```

`weight × max(0, rms_radius_best - target)²` where
`rms_radius_best` comes from the through-focus scan at best
Strehl.

#### `MatchIdealThinLensMerit`

```python
MatchIdealThinLensMerit(target_focal_length, weight=1.0,
                        exclude_low_order=1, n_modes=21)
```

Compare the actual exit-pupil OPD to an *ideal* thin-lens
wavefront `OPD_ideal(r) = -r²/(2f)` of the same focal length.
Decompose the difference into Zernikes, compute the
high-order RMS, return `weight × (rms / λ)²` (waves²).

#### `MatchIdealSystemMerit`

```python
MatchIdealSystemMerit(
    ideal_elements,
    real_elements=None,
    source_fn=None,
    match='field_overlap',
    aperture_mask=None,
    use_traced_lens=False, ray_subsample=4,
    focus_search=False, focus_search_range=None, focus_search_n=9,
    wavelengths=None, field_angles=None,
    weight=1.0,
)
```

The most powerful wave merit.  Propagates a reference field through
two element lists and compares the resulting **complex output
fields**.  Use it to:

- Replace a paraxial thin lens with a singlet/doublet/asphere
  while preserving radiation pattern + relative phase.
- Replace a Keplerian / Galilean telescope's thin-lens pair with
  achromats.
- Optimise a 4f imaging system jointly.

**Architecture wiring.**  Both `ideal_elements` and `real_elements`
are lists in the same format as `propagate_through_system`:

```python
ideal_elements = [
    {'type': 'lens', 'f': 200e-3},
    {'type': 'propagate', 'z': 250e-3},
    {'type': 'lens', 'f':  50e-3},
    {'type': 'propagate', 'z':  50e-3},
]

real_elements = [
    {'type': '_prescription_', 'index': 0},   # objective placeholder
    {'type': 'propagate', 'z': 250e-3},
    {'type': '_prescription_', 'index': 1},   # eyepiece placeholder
    {'type': 'propagate', 'z':  50e-3},
]
```

The `_prescription_` placeholder is replaced at evaluation time by
the current prescription from the parameterization (the
`'index'` key picks which one when using
`MultiPrescriptionParameterization`).

**Match metrics.**

- `'field_overlap'` (**default**) — coupling efficiency
  `|⟨E_ideal|E_real⟩|² / (‖E_ideal‖² ‖E_real‖²)`.  Bounded `[0, 1]`,
  invariant to global phase and overall amplitude.  Merit =
  `weight × (1 − overlap)`.  The right choice when "match
  radiation pattern + relative phase" is the goal.
- `'field_mse'` — power-normalised, phase-aligned MSE of the
  difference.  More sensitive to absolute phase shape.
- `'intensity_mse'` — MSE of `|E|²`.  Phase-blind; use for
  irradiance shaping.
- `'intensity_overlap'` — correlation of `|E|²`.  Phase-blind.

**Other knobs.**

- `focus_search=True` scans a small range of axial offsets and
  reports the best match.  Decouples "correct focal plane" from
  "aberration quality" so a small BFL shift from real-lens
  thickness doesn't dominate the penalty.  Requires
  `match ≠ 'intensity_mse'` (no unique optimum under translation).
- `wavelengths`, `field_angles` — built-in sweeps.  The merit is
  the arithmetic mean across all `(λ, field-angle)` combinations.
- `use_traced_lens=True` swaps `apply_real_lens` for
  `apply_real_lens_traced` (sub-nm OPD agreement with the ray
  trace, 10–30× slower).
- `aperture_mask` — boolean / real mask applied to both fields
  before the comparison.  Use it to focus the merit on the
  intended image area and avoid letting low-intensity grid edges
  dominate.

#### `MatchTargetOPDMerit`

```python
MatchTargetOPDMerit(target_opd, weight=1.0,
                    exclude_low_order=1, n_modes=21)
```

Match the exit-pupil OPD to a user-supplied target (an array, or
a callable `target_opd(X, Y, prescription) → ndarray`).  Useful
for matching a measured wavefront, copying an existing well-
corrected design, or enforcing a non-spherical target phase.

#### `ZernikeCoefficientMerit`

```python
ZernikeCoefficientMerit(targets, weight=1.0, n_modes=21)
```

Constrain individual Zernike coefficients of the exit-pupil OPD.
`targets` is `{j: target_value_in_metres}`; modes not in the dict
are unconstrained.

```python
# Eliminate spherical aberration; allow defocus, no coma:
merit = lm.ZernikeCoefficientMerit({
    7:  0.0,    # vertical coma
    8:  0.0,    # horizontal coma
    12: 0.0,    # primary spherical
})
```

### Wrappers and constructors

#### `MultiWavelengthMerit`

```python
MultiWavelengthMerit(wavelengths, sub_merit, weight=1.0)
```

Evaluate `sub_merit` at each wavelength and sum.  Also populates
`ctx.efls_per_wavelength` so `ChromaticFocalShiftMerit` becomes
useful.

**Canonical achromatising composition** (e.g. doublet design):

```python
import lumenairy as la
merit = [
    la.FocalLengthMerit(target=100e-3, weight=1.0),
    la.MultiWavelengthMerit(
        wavelengths=[486e-9, 587e-9, 656e-9],
        sub_merit=la.StrehlMerit(min_strehl=0.9), weight=1.0),
    la.ChromaticFocalShiftMerit(weight=10.0),   # reads the EFL list
]                                                  # MultiWavelengthMerit populated
```

`MultiWavelengthMerit` runs the wave leg at each wavelength and
populates `ctx.efls_per_wavelength`; `ChromaticFocalShiftMerit`
then minimises the spread.  Wrapping `ChromaticFocalShiftMerit`
*inside* `MultiWavelengthMerit` would be circular (the child
already reads the per-wavelength array the parent populates) --
keep them as sibling entries in the merit list.

#### `MultiFieldMerit`

```python
MultiFieldMerit(field_angles, sub_merit, weight=1.0)
```

For each field angle, build a tilted plane wave, propagate, and
evaluate `sub_merit`.  The angles are in radians (half-angle from
the optical axis); tilt is applied in the y-direction
(tangential) only.

For axisymmetric refractive systems this captures the on-axis +
off-axis aberration content adequately.  For anamorphic,
cylindrical, or off-axis-segment systems (where x- and y-field
dependences are decoupled), pass separate per-axis field angles
as tuples `(theta_x, theta_y)` via `field_angles=[(0, 5e-3),
(5e-3, 0), ...]` — `field_angles` accepts either scalars
(y-axis-only sweep) or `(theta_x, theta_y)` tuples for explicit
2-D field-point control.

#### `CompositeMerit`

```python
CompositeMerit(sub_merits, weight=1.0)
```

Weighted sum of child merits.  `needs_wave` is auto-set to the OR
of children.  Useful for grouping merits that share the same
expensive intermediate (the optimizer will compute the OPD map
once and feed all OPD-using terms from it).

#### `CallableMerit`

```python
CallableMerit(fn, weight=1.0, needs_wave=False, name=None)
```

Wraps a Python callable.  `fn(ctx) → float`.  The context exposes
`prescription`, `wavelength`, `N`, `dx`, `efl`, `bfl`, `seidel`,
`E_exit`, `opd_map`, `strehl_best`, `rms_radius_best`, `z_best`.

#### `ToleranceAwareMerit`

```python
ToleranceAwareMerit(sub_merit, perturbation_spec,
                    n_trials=5, seed=42, weight=1.0)
```

Optimise the **mean** of `sub_merit` over `n_trials` random
perturbation draws — produces designs robust to manufacturing
tolerances rather than fragile-but-good-on-paper.

> **Default `n_trials=5` is for prototyping only.**  Monte-Carlo
> gradient variance scales as $1/n_\mathrm{trials}$; with only
> 5 trials per evaluation the gradient estimator has stdev
> roughly $\sigma_\mathrm{true}/\sqrt{5} \approx 45\%$ of the
> true gradient — enough noise to confuse L-BFGS-B's curvature
> estimation and slow convergence dramatically.  For meaningful
> tolerance-aware optimisation use `n_trials=20`-`50` (cost
> scales linearly), and consider `method='Nelder-Mead'` (more
> robust to noisy gradients than L-BFGS-B) when `n_trials` is
> low.

`perturbation_spec` is a list of dicts:

```python
[
    {'surface_index': 0,
     'decenter_std': 50e-6,    # 50 µm RMS lateral
     'tilt_std':     0.5e-3,   # 0.5 mrad RMS
     'form_error_rms': 20e-9}, # 20 nm figure error
    # ... per-surface ...
]
```

Each evaluation runs `n_trials` perturbed copies through
`apply_real_lens` + a per-trial through-focus scan around the
*perturbed* BFL (not the nominal — that would penalise
healthy-but-shifted designs).  Reproducibility is anchored on
`seed`.

---

## `EvaluationContext`

```python
@dataclass
class EvaluationContext:
    prescription: dict
    wavelength: float
    N: int
    dx: float
    efl: float
    bfl: float
    seidel: ndarray            # 5-element vector
    E_exit: ndarray | None     # wave-leg exit field
    strehl_best: float
    rms_radius_best: float
    z_best: float              # best-focus offset
    opd_map: ndarray | None
    efls_per_wavelength: ndarray | None
    prescriptions: list[dict] | None  # for MultiPrescriptionParameterization
```

Plus:

```python
ctx.rms_wavefront_waves(n_modes=21, exclude_low_order=3) -> float
```

The optimizer fills `ctx` once per iteration; `MeritTerm.evaluate`
reads from it.  Extending the system with new merits is usually
just "subclass `MeritTerm` and read the field you need".

---

## `design_optimize`

```python
design_optimize(
    parameterization,
    merit_terms,
    wavelength,
    N=512, dx=20e-6,
    E_in=None,
    method='L-BFGS-B',
    max_iter=100,
    wave_traced=False,
    ray_subsample=4,
    z_scan_range=None, z_scan_n=31,
    verbose=True, progress=None,
) -> DesignResult
```

Run the optimizer.

- **`parameterization`** — `DesignParameterization` or
  `MultiPrescriptionParameterization`.
- **`merit_terms`** — sequence of `MeritTerm`.
- **`wavelength`** *(float, m)* — design wavelength.  Per-merit
  wavelength sweeps (via `MultiWavelengthMerit` /
  `MatchIdealSystemMerit`) override this for their inner
  evaluations.
- **`N`, `dx`** — simulation grid for the wave leg.  Pick large
  enough that the system's geometric cone fits and best-focus
  spot is sampled by ≥ a few pixels.
- **`E_in`** *(ndarray, optional)* — input field for the wave
  leg.  Default: a unit plane wave clipped to the prescription's
  aperture.
- **`method`** — any `scipy.optimize.minimize` method.
  Recommended: `'L-BFGS-B'` for bounded smooth problems,
  `'Nelder-Mead'` for noisy / discontinuous merits.
- **`max_iter`** *(int)* — outer iteration cap.
- **`wave_traced`** *(bool)* — use `apply_real_lens_traced` instead
  of `apply_real_lens` for the wave leg.  Slow but eliminates the
  uniform-glass-slab approximation; needed for high-NA / off-axis
  designs where the analytic phase-screen model isn't accurate
  enough to drive the optimizer correctly.
- **`ray_subsample`** *(int, default 4)* — passed to
  `apply_real_lens_traced` when `wave_traced=True`.
- **`z_scan_range`** *(`(z_lo, z_hi)`, optional)* — custom
  through-focus scan range (relative to nominal BFL); default is
  `±BFL/20`.
- **`z_scan_n`** — samples in the through-focus scan.
- **`verbose`** *(bool)* — print per-iteration merit, free vars,
  and elapsed time.
- **`progress`** — optional progress callback (takes
  `(phase, fraction, elapsed_s, note)`); use to drive a UI
  progress bar from a long optimization.

### Returns: `DesignResult`

```python
@dataclass
class DesignResult:
    x: ndarray                  # final parameter vector
    prescription: dict          # prescription at x
    merit: float                # final merit value
    converged: bool
    iterations: int
    time_sec: float
    context_final: EvaluationContext   # for inspecting derived metrics
    scipy_result: Any                  # raw scipy OptimizeResult
    prescriptions: list[dict] | None   # list version for multi-prescription
```

`prescription` (or `prescriptions` for the multi case) is the
artefact you carry forward into `apply_real_lens`,
`propagate_through_system`, or an export to Zemax/CodeV via
`export_zemax_zmx` / `export_codev_seq`.

---

## JAX-native merit terms

The merit-term zoo described above is NumPy-based: each
`MeritTerm` subclass implements `evaluate(self, ctx)`.  For
autodiff-driven optimisation, Lumenairy also ships JAX-native
variants that carry a `build_args(x)` callable so `design_optimize`
can pull an analytic Jacobian out via `jax.grad`.

### `JaxMeritTerm`

```python
class JaxMeritTerm(MeritTerm):
    def __init__(self, fn, weight=1.0, name='JaxMerit',
                 *, build_args=None, real_part=True): ...
    def evaluate(self, ctx) -> float: ...
    def gradient_at_x(self, x: np.ndarray) -> np.ndarray: ...
```

Differentiable merit term backed by a JAX-traceable callable
`fn(*args) -> jax.Array`.  Two construction patterns:

- **With `build_args(x)`** (preferred for autodiff): the optimiser
  walks the parameter vector `x` directly into `fn`, and analytic
  gradients fall out via `jax.grad`.  Set this for any term where
  the dependence on `x` can be expressed in pure JAX.
- **Without `build_args`** (fallback): `evaluate(ctx)` calls
  `fn(ctx)` like a regular `MeritTerm`; finite-difference Jacobian
  is used for that term.

`design_optimize(..., jac='auto')` (the default) detects every
`JaxMeritTerm` with `build_args` set, assembles their analytic
Jacobian via `jax.grad`, and combines with finite differences for
any non-JAX terms in the same composite merit.  There is no
`backend=` keyword — JAX routing is fully controlled by the
merit-term class and the `jac=` argument.

### `make_lg_aberration_merit_jax`

```python
make_lg_aberration_merit_jax(
    n_modes: int, target_modes=None, weight: float = 1.0,
) -> JaxMeritTerm
```

Decompose the exit-pupil field onto Laguerre-Gaussian modes and
penalise content outside the `target_modes` set.  Useful for
beam-shaping designs that target a specific spatial mode
(e.g., a vortex beam with a specific OAM number).  See
[[Function Reference Asymptotic]] for the underlying LG basis +
aberration-tensor machinery.

### Custom propagator plug-in

```python
register_wave_propagator(name: str, callable_) -> None
unregister_wave_propagator(name: str) -> None
```

Hook for adding user-defined propagators to the optimisation
loop.  After registering, set `EvaluationContext.method=<name>`
and your callable will be used in place of the built-in
propagators.  Useful for experimenting with custom physics
(e.g., a non-paraxial propagator for THz designs) without
forking the library.

---

## See also

- [[Function Reference Lenses]] — the wave-leg engine
  (`apply_real_lens`, `apply_real_lens_traced`).
- [[Function Reference Through-Focus|Function-Reference-Through-Focus]] — the through-focus scan
  and tolerancing helpers used inside the optimizer.
- [[Function Reference Prescriptions]] — building the template
  (Zemax/CodeV import, Thorlabs catalog, `make_singlet`/
  `make_doublet`).
- `validation/test_optimize.py` and the experiment scripts under
  `Reverse_Symmetric_ASM/output_tx_design/` in the development
  tree for end-to-end optimization workflows.
