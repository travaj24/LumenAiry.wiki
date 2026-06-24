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

**Why two legs?**  The geometric leg is like checking a lens with a
ruler and the lensmaker's equation: it is essentially instantaneous
and tells you the focal length, back-focal distance, and the gross
third-order aberrations — enough to rough-in the geometry.  The wave
leg is like actually shining a laser through the lens and
photographing the focal spot: it is slow (an FFT-based propagation
plus a through-focus scan per evaluation), but it is the *only* leg
that reports the true diffraction-limited image quality — Strehl
ratio, the real point-spread function, the residual wavefront error.
The design pattern the optimizer is built around is therefore "shape
the geometry cheaply with ray merits, then pay for the wave
simulation only when you need to polish image quality."  Which leg
runs is decided per merit term by two flags: `needs_ray` (default
`True`, the ABCD/EFL/BFL/Seidel ray leg) and `needs_wave` (default
`False`, the expensive wave leg).  The optimizer runs each leg only
if *at least one* merit term in the list asks for it — so a
pure-`FocalLengthMerit` run never touches an FFT, while adding a
single `StrehlMerit` switches the wave leg on for every iteration.

## Quick chooser

| You want… | Use |
|---|---|
| Free variables on **one** prescription | [`DesignParameterization`](#designparameterization) |
| Free variables across **multiple** prescriptions jointly | [`MultiPrescriptionParameterization`](#multiprescriptionparameterization) |
| Optimise a metasurface / coating / RCWA stack with **no** lens template | [`RawParameterization`](#rawparameterization) |
| Run the optimizer | [`design_optimize`](#design_optimize) |
| Pin focal length / BFL | [`FocalLengthMerit`](#focallengthmerit), [`BackFocalLengthMerit`](#backfocallengthmerit) |
| Hit a Strehl target | [`StrehlMerit`](#strehlmerit) |
| Hit an RMS-wavefront target (waves) | [`RMSWavefrontMerit`](#rmswavefrontmerit) |
| Match an ideal thin lens (single element) | [`MatchIdealThinLensMerit`](#matchidealthinlensmerit) |
| Match an ideal multi-element architecture | [`MatchIdealSystemMerit`](#matchidealsystemmerit) |
| Match a measured / target wavefront | [`MatchTargetOPDMerit`](#matchtargetopdmerit) |
| Pin specific Zernike coefficients | [`ZernikeCoefficientMerit`](#zernikecoefficientmerit) |
| Penalise spherical aberration (Seidel `S_I`) | [`SphericalSeidelMerit`](#sphericalseidelmerit) |
| Suppress specific aberration channels at high NA (non-paraxial) | [`LGAberrationMerit`](#lgaberrationmerit) |
| Penalise spot-RMS at best focus | [`SpotSizeMerit`](#spotsizemerit) |
| Achromatise (minimise focal-shift across wavelengths) | [`ChromaticFocalShiftMerit`](#chromaticfocalshiftmerit) |
| Run a child merit at multiple wavelengths | [`MultiWavelengthMerit`](#multiwavelengthmerit) |
| Run a child merit at multiple field angles | [`MultiFieldMerit`](#multifieldmerit) |
| Manufacturability (min/max thickness, min BFL, max f/#) | [`MinThicknessMerit`](#minthicknessmerit-maxthicknessmerit), [`MaxThicknessMerit`](#minthicknessmerit-maxthicknessmerit), [`MinBackFocalLengthMerit`](#minbackfocallengthmerit), [`MaxFNumberMerit`](#maxfnumbermerit) |
| Optimise the *robust* mean over tolerance perturbations | [`ToleranceAwareMerit`](#toleranceawaremerit) |
| Combine merits / inject a Python callable | [`CompositeMerit`](#compositemerit), [`CallableMerit`](#callablemerit) |
| Enforce a **hard** bound `lb ≤ f(x) ≤ ub` (not a soft penalty) | [`Constraint`](#hard-constraints-constraint) + `constraints=` |
| Trade off competing objectives (Pareto front, not one optimum) | [`design_optimize_multi_objective`](#multi-objective-pareto-optimisation) |
| Design a zoom / telescope / beam-expander across configurations | [Multi-configuration & afocal](#multi-configuration--afocal-systems) |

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
# Note: StrehlMerit(min_strehl=0.95) is *tighter* than the
# RMSWavefrontMerit(max_rms_waves=0.05) below (see the Marechal
# relation note under the example).  Once Strehl saturates, the
# RMS term is automatically satisfied.  This is a deliberate choice
# for the demo (showing two merit families in one example); for a
# real design either tighten the RMS bound (e.g. max_rms_waves=0.03
# to add a meaningful constraint) or substitute SphericalSeidelMerit
# / MaxFNumberMerit / similar.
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

> **Why `min_strehl=0.95` is tighter than `max_rms_waves=0.05`.**
> The Marechal approximation links Strehl ratio $S$ to RMS
> wavefront error $\sigma$ (in **waves**):
>
> $S \approx \exp\left(-(2\pi\sigma)^2\right)$.
>
> Inverting at $S = 0.95$ gives
> $\sigma = \sqrt{-\ln 0.95} / (2\pi) \approx 0.036$ waves
> ($36$ m-waves) — below the $0.05$-wave bound the RMS term
> enforces.  So once the Strehl target is met, the RMS term is
> already satisfied and contributes zero; this is why the two terms
> do not fight.  (Read the exponent as $(2\pi\sigma)^2$, not
> $2\pi\sigma^2$.)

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

### `RawParameterization`

```python
RawParameterization(x0, bounds=None, scale_floor=None)
```

A flat parameter vector with **no lens-prescription template** — the
parameterization for *wave-only / rigorous-element* design: an RCWA
stack, a thin-film coating, a metasurface unit cell.  There is no
lens here, so there are no surface/thickness paths to resolve; you
just supply the starting vector `x0` and (optionally) per-parameter
`bounds` / `scale_floor`.

Physically, think of it as "the dials are abstract design knobs —
grating duty cycle, layer thicknesses, a metasurface phase
coefficient — and the merit reads them directly rather than through
a ray-traced lens."  `build(x)` returns the minimal prescription
`{'_raw_params': x, 'aperture_diameter': None}` (no `'surfaces'`
key), so the wave leg's `pres.get('aperture_diameter')` falls back
to the grid default and your merit reads the raw vector off
`ctx.x`.

Pair it with a merit that sets `needs_ray=False` (e.g. a
[`JaxMeritTerm`](#jaxmeritterm) wrapping an RCWA reflectance
target).  The geometric ray leg has no meaning without a lens, and
`design_optimize` raises a clear error if a `needs_ray=True` merit
is paired with a template-free build.

- **`x0`** *(array-like)* — starting parameter vector (also defines
  `n_params`).
- **`bounds`** *(list of `(lo, hi)` or None)* — per-parameter
  bounds for bounded scipy solvers.
- **`scale_floor`** *(None | scalar | array)* — per-parameter
  absolute finite-difference step floor (default `1e-6`
  everywhere).

**Methods** mirror the other parameterizations: `n_params`,
`initial_values()`, `build(x)`.

> See [[Function Reference RCWA]] and
> [[Function Reference Materials and Coatings]] for the
> rigorous-element forward models you would drive from a
> `RawParameterization` merit.

---

## The merit-term zoo

All merit-term classes share:

```python
class MyMerit(MeritTerm):
    weight: float
    needs_wave: bool = False   # if True the optimizer runs the wave leg
    needs_ray: bool = True     # if False the optimizer can skip the ray leg
    name: str
    def evaluate(self, ctx) -> float: ...
```

`needs_wave = True` triggers the (expensive) wave-optics leg —
`apply_real_lens` + through-focus scan + OPD decomposition.

`needs_ray = False` is the complementary opt-out: it tells the
optimizer this term reads neither `ctx.efl/bfl` nor `ctx.seidel`, so
the geometric ray leg (system ABCD / EFL / BFL / Seidel) can be
skipped.  This is what unblocks optimizing a prescription that has
*no sensible ABCD* — a metasurface, a coating, an RCWA stack driven
from a [`RawParameterization`](#rawparameterization) — and it pairs
naturally with a `needs_ray=False` [`JaxMeritTerm`](#jaxmeritterm).
As with `needs_wave`, a leg runs only if *at least one* term in the
list requests it; set both flags `False` on every term and the
optimizer drives a pure function of `ctx.x`.

### Geometric (fast) terms

#### `FocalLengthMerit`

```python
FocalLengthMerit(target, weight=1.0)
```

The merit is

$$\mathrm{weight}\times\big((\mathrm{efl}-\mathrm{target})/\mathrm{target}\big)^2 .$$

The residual is *relative* (fractional focal-length error), so a
single `weight` behaves the same whether you are pinning a 10 mm or
a 1 m focal length.  When `target = 0` (collimator / afocal), it
falls back to the squared optical power
$\mathrm{weight}\times(1/\mathrm{efl})^2$ (dioptres²) so pushing EFL
toward infinity drives the merit to zero.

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

$\mathrm{weight}\times S_I^2$ — pulls the third-order spherical
aberration Seidel coefficient toward zero.  Cheap (ray leg only);
useful as a starting nudge before wave-merit polish.  This is the
*paraxial* spherical-aberration term; for high-NA / non-paraxial
work where third-order theory breaks down, prefer the asymptotic
[`LGAberrationMerit`](#lgaberrationmerit) `(2,0)` channel instead.

#### `LGAberrationMerit`

```python
LGAberrationMerit(targets, field_points=None, image_points=None,
                  w_s=50e-6, w_p=0.05, w_o=None,
                  fit_kwargs=None, weight=1.0, name=None)
```

Geometric / asymptotic, **no wave leg** (`needs_wave = False`).
Penalises specified Laguerre-Gaussian *aberration-tensor* channels
via the closed-form modal asymptotic propagator (see
[[Function Reference Asymptotic]]).  Each tensor entry
$L_{(p,\ell),0}(s_2^\mathrm{img})$ is the projection of the
system's leading-order asymptotic image-plane field onto a named
classical aberration channel:

| $(p,\ell)$ | Aberration |
|---|---|
| $(0,0)$ | piston / Strehl |
| $(1,0)$ | defocus |
| $(2,0)$ | primary spherical |
| $(0,\pm1)$ | tilt |
| $(1,\pm1)$ | coma |
| $(0,\pm2)$ | astigmatism |
| $(0,\pm3)$ | trefoil |

Driving a given $|L_{(p,\ell),0}|^2$ to zero suppresses that
aberration in the merit loop *without* invoking the (expensive)
wave leg.  Intuitively this is the **non-paraxial generalisation of
`SphericalSeidelMerit`**: Seidel coefficients are third-order
(paraxial) approximations, whereas the LG aberration tensor comes
from a Chebyshev fit of the prescription's exact canonical map, so
it stays accurate at high NA where Seidel theory drifts.  A single
fit drives all targeted channels at all chosen field points (the
fit is cached per merit evaluation across `LGAberrationMerit`
terms that share `fit_kwargs`).

- **`targets`** *(dict)* — map from output LG index `(p, ell)` to a
  float weight; each listed channel contributes
  $|L_{(p,\ell),0}|^2$ times its weight.  E.g.
  `{(2,0):1.0, (1,1):1.0, (1,-1):1.0, (0,2):1.0, (0,-2):1.0}`
  suppresses primary spherical, both coma orientations, and both
  astigmatism orientations.
- **`field_points`** *(list of `(x, y)` m, optional)* — source-plane
  points at which to evaluate the tensor.  Default on-axis
  `[(0.0, 0.0)]`; each point's contribution is summed.
- **`image_points`** *(list, optional)* — image-plane evaluation
  points (one per field point); default is the chief-ray landing of
  each source point (found via Newton).
- **`w_s`, `w_p`** — source-plane and pupil-plane Gaussian waists
  (`w_s=50e-6` m, `w_p=0.05` direction cosine).
- **`fit_kwargs`** *(dict, optional)* — passed to
  `fit_canonical_polynomials` (`poly_order`, `source_box_half`,
  `pupil_box_half`, `n_field`, `n_pupil`, `object_distance`, …).

> A JAX-differentiable twin,
> [`make_lg_aberration_merit_jax`](#make_lg_aberration_merit_jax),
> wraps the same machinery for analytic gradients — but the JAX
> path currently supports only the `(0,0)` piston/Strehl channel
> (see its caveat below).  For general `(p, ell)` targets use this
> NumPy class.

#### `MinThicknessMerit`, `MaxThicknessMerit`

```python
MinThicknessMerit(min_thickness=1e-3, weight=1.0)
MaxThicknessMerit(max_thickness=20e-3, weight=1.0)
```

Penalise glass / air-gap thicknesses outside the manufacturable
range.  The merit is

$$\mathrm{weight}\times\sum \max(0, \text{deficit or excess})^2 .$$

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

The merit is

$$\mathrm{weight}\times\max(0, S_\mathrm{min}-S_\mathrm{best})^2 .$$

Asymmetric — once Strehl exceeds the target, this term contributes
zero (so it won't fight other terms).  Strehl is the most
intuitive image-quality figure of merit: it is the fraction of the
peak intensity a real focal spot reaches relative to a perfect
(diffraction-limited) one, so `min_strehl=0.8` is the classic
"diffraction-limited" Marechal threshold and `0.95` is a tight
near-perfect target.

#### `RMSWavefrontMerit`

```python
RMSWavefrontMerit(max_rms_waves=0.07, n_modes=21,
                  exclude_low_order=4, weight=1.0)
```

The merit is

$$\mathrm{weight}\times\max(0, \mathrm{RMS}_\lambda-\mathrm{target})^2 .$$

Decomposes the exit-pupil OPD onto the first `n_modes` Zernikes in
the **OSA / ANSI** single-index convention and computes the RMS of
all modes from index `exclude_low_order` onwards.  In OSA/ANSI
ordering the low modes are:

| $j$ | Zernike $(n,m)$ | Name |
|---|---|---|
| 0 | $(0,0)$ | piston |
| 1 | $(1,-1)$ | tilt-Y |
| 2 | $(1,+1)$ | tilt-X |
| 3 | $(2,-2)$ | oblique astigmatism |
| 4 | $(2,0)$ | defocus |
| 5 | $(2,+2)$ | vertical astigmatism |

`exclude_low_order` is a **leading-OSA-index count**, not a
"piston / tilt / defocus" selector: it slices `coeffs[exclude_low_order:]`,
keeping everything from that index on.  So:

- `exclude_low_order=1` keeps tilt + everything above (most
  conservative — only piston is dropped).
- `exclude_low_order=3` excludes piston + both tilts (matches
  "image-quality" RMS that ignores residual pointing).
- `exclude_low_order=4` (**default**) drops `[piston, tilt-Y,
  tilt-X, oblique astigmatism]` and **keeps defocus** (OSA index 4)
  and everything above.

> **Defocus cannot be sliced out by a leading count.**  Because
> defocus (OSA index 4) sits *between* the two astigmatism
> orientations (index 3 oblique, index 5 vertical), no contiguous
> `coeffs[N:]` slice can remove defocus while keeping both
> astigmatism modes — raising the cut to 5 to drop defocus would
> also drop oblique astigmatism, and dropping both astigmatism
> orientations needs index 6.  A genuinely defocus-insensitive
> (yet astigmatism-sensitive) RMS therefore requires an explicit
> $(n,m)$ mode exclusion, not a leading-index slice (see the
> v5.4.6 audit note in `merit_terms.py`).

> Indexing follows **OSA / ANSI** convention, not Noll.  If you're
> coming from POPPy or an AO-community library that uses Noll
> ordering ($j=1$ is piston), remap the per-mode coefficients
> before comparing.

#### `SpotSizeMerit`

```python
SpotSizeMerit(max_rms_radius, weight=1.0)
```

The merit is

$$\mathrm{weight}\times\max(0, r_\mathrm{rms}-\mathrm{target})^2 ,$$

where `rms_radius_best` comes from the through-focus scan at best
Strehl.

#### `MatchIdealThinLensMerit`

```python
MatchIdealThinLensMerit(target_focal_length, weight=1.0,
                        exclude_low_order=1, n_modes=21)
```

Compare the actual exit-pupil OPD to an *ideal* thin-lens
wavefront $\mathrm{OPD}_\mathrm{ideal}(r) = -r^2/(2f)$ of the same
focal length.  Decompose the difference into Zernikes, compute the
high-order RMS, return $\mathrm{weight}\times(\mathrm{rms}/\lambda)^2$
(waves²).

Physically, "matching an ideal thin lens" means "make the
wavefront leaving the lens as close as possible to a perfect
*converging sphere*."  A perfect spherical wavefront collapses to
the diffraction limit, so every bit of deviation from that sphere
*is* aberration — minimizing the deviation is, by definition,
minimizing aberration.  The $-r^2/(2f)$ formula is just the
parabolic sag of that ideal converging wavefront (the paraxial
approximation to the sphere); the merit penalizes how far the real
wavefront strays from it, after removing the low-order modes you
choose to tolerate (see `exclude_low_order` below).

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

**Match metrics.**  Each answers a different question about "what
does it mean for the real field to match the ideal one?"

- `'field_overlap'` (**default**) — coupling efficiency
  $|\langle E_\mathrm{ideal}|E_\mathrm{real}\rangle|^2 / (\lVert E_\mathrm{ideal}\rVert^2 \lVert E_\mathrm{real}\rVert^2)$.
  Bounded $[0, 1]$, invariant to global phase and overall
  amplitude.  Merit $= \mathrm{weight}\times(1 - \text{overlap})$.
  Physically this is *"how well would this field couple into the
  same fiber / mode as the ideal system?"* — it cares about the
  pattern **and** the relative phase, but not absolute piston or
  brightness.  The number is meaningful in itself: `overlap = 0.99`
  is nearly perfect coupling, `0.5` means half the light landed in
  the wrong mode.  Reach for it when matching radiation pattern +
  relative phase is the goal.
- `'field_mse'` — power-normalised, phase-aligned MSE of the
  difference.  Penalizes the actual *shape* of the residual phase
  error point-by-point, so it is harsher than overlap and more
  sensitive to absolute phase shape; use it when you want to
  squeeze down the wavefront error itself rather than just the
  modal coupling.
- `'intensity_mse'` — MSE of $|E|^2$.  Phase-blind — *"I only care
  what the camera sees (the brightness pattern); phase is
  irrelevant."*  Use for irradiance / illumination shaping.
- `'intensity_overlap'` — correlation of $|E|^2$.  Phase-blind, but
  scale-invariant (matches the shape of the irradiance pattern
  without penalizing an overall brightness factor).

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
`E_exit`, `opd_map`, `strehl_best`, `rms_radius_best`, `z_best`,
and `x` (the current parameter vector — see
[`EvaluationContext`](#evaluationcontext)).  Set
`needs_ray=False` on the term (or via a subclass) if your callable
reads none of `efl/bfl/seidel`, so the optimizer can skip the ray
leg.

#### `ToleranceAwareMerit`

```python
ToleranceAwareMerit(sub_merit, perturbation_spec,
                    n_trials=5, seed=42, weight=1.0)
```

Optimise the **mean** of `sub_merit` over `n_trials` random
perturbation draws — produces designs robust to manufacturing
tolerances rather than fragile-but-good-on-paper.

**Why you want this.**  A design can look flawless on paper and
then fall apart the moment a real factory builds it, because every
surface ends up with a little tilt, decenter, and figure error.
A naive optimizer happily walks to a *knife-edge optimum*: a
parameter point that is superb at the exact nominal prescription
but degrades sharply the instant anything shifts.
`ToleranceAwareMerit` instead optimizes the average performance
over a *cloud* of randomly perturbed copies, so you converge to a
design that is "good even when built slightly wrong" — a broad,
shallow basin rather than a tall, narrow spike.  The
`perturbation_spec` is your tolerance budget (how badly the
factory might miss each surface), and the merit is the expected
performance across that budget.

> **Default `n_trials=5` is for prototyping only.**  `n_trials` is
> the number of random "built copies" you average over each
> evaluation — too few and your estimate of the *average*
> performance is itself noisy, which confuses the optimizer.
> Quantitatively, the Monte-Carlo gradient variance scales as
> $1/n_\mathrm{trials}$; with only 5 trials per evaluation the
> gradient estimator has stdev roughly
> $\sigma_\mathrm{true}/\sqrt{5} \approx 45$% of the true
> gradient — enough noise to confuse L-BFGS-B's curvature
> estimation and slow convergence dramatically.  For meaningful
> tolerance-aware optimisation use `n_trials=20`-`50` (cost scales
> linearly), and consider `method='Nelder-Mead'` (more robust to
> noisy gradients than L-BFGS-B) when `n_trials` is low.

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
    efl: float = 0.0
    bfl: float = 0.0
    seidel: ndarray = zeros(5)   # 5-element vector
    E_exit: ndarray | None = None    # wave-leg exit field
    strehl_best: float = 0.0
    rms_radius_best: float = inf
    z_best: float = 0.0              # best-focus offset
    opd_map: ndarray | None = None
    efls_per_wavelength: ndarray | None = None
    prescriptions: list[dict] | None = None  # for MultiPrescriptionParameterization
    x: ndarray | None = None         # current parameter vector
```

The **`x`** field holds the current parameter vector the optimizer
is evaluating.  It is what makes custom JAX merits work: a
[`JaxMeritTerm`](#jaxmeritterm) with `build_args` set routes
through `build_args(ctx.x)` for analytic gradients, and a
[`RawParameterization`](#rawparameterization) merit reads its raw
design knobs straight off `ctx.x`.  Standalone (non-optimizer)
evaluations may leave `x` as `None`, so a merit that reads it
should fall back gracefully.

> `MultiWavelengthMerit` additionally sets `strehls_per_wavelength`
> and `rms_per_wavelength` on the context at runtime, and an
> internal `_canonical_fit_cache` lives on the context for the
> lifetime of a single merit evaluation (shared by
> `LGAberrationMerit` terms with matching `fit_kwargs`).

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
    wave_propagator='real_lens',
    wave_propagator_kwargs=None,
    ray_subsample=4,
    z_scan_range=None, z_scan_n=31,
    jac='auto',
    hess=None,
    precision='double',
    plane_logger=None,
    verbose=True, progress=None,
    constraints=None,
    state_file=None, state_save_every=1,
) -> DesignResult
```

Run the optimizer.

- **`parameterization`** — `DesignParameterization`,
  `MultiPrescriptionParameterization`, or `RawParameterization`.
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
- **`method`** — solver name.  See the **solver table** below; the
  driver supports far more than the two scipy local methods the
  docs used to list.
- **`max_iter`** *(int)* — outer iteration cap.
- **`wave_traced`** *(bool)* — use `apply_real_lens_traced` instead
  of `apply_real_lens` for the wave leg.  Slow but eliminates the
  uniform-glass-slab approximation; needed for high-NA / off-axis
  designs where the analytic phase-screen model isn't accurate
  enough to drive the optimizer correctly.
- **`wave_propagator`** *(str, default `'real_lens'`)* — selects the
  wave-leg propagator by name from `WAVE_PROPAGATOR_REGISTRY`.
  Built-ins: `'real_lens'`, `'gbd'` (Gaussian-beam decomposition),
  `'hf'` (Huygens–Fresnel), `'hfpi'`, `'asymptotic'`.  Register
  your own with `register_wave_propagator(name, fn)` (see
  [Custom wave-leg propagators](#custom-wave-leg-propagators)) and then
  pass its name here.  *This is how a custom propagator is
  selected — not via any `EvaluationContext.method` field.*
- **`wave_propagator_kwargs`** *(dict, optional)* — extra keyword
  arguments forwarded to the chosen propagator.
- **`ray_subsample`** *(int, default 4)* — passed to
  `apply_real_lens_traced` when `wave_traced=True`.
- **`z_scan_range`** *(`(z_lo, z_hi)`, optional)* — custom
  through-focus scan range (relative to nominal BFL); default is
  `±BFL/20`.
- **`z_scan_n`** — samples in the through-focus scan.
- **`jac`** *(default `'auto'`)* — Jacobian strategy.  `'auto'`
  detects every [`JaxMeritTerm`](#jaxmeritterm) that has
  `build_args` set, assembles its analytic gradient via
  `jax.grad`, and combines it with finite differences for the
  remaining (non-JAX) terms.  Pass a callable to supply your own
  gradient, or `None` to force pure finite differences.
- **`hess`** *(default `None`)* — optional Hessian (callable or
  scipy strategy), honoured by the Newton-family methods.
- **`precision`** *(`'double'` | `'single'`, default `'double'`)* —
  complex working precision for the wave leg.  `'single'`
  (complex64) roughly halves FFT time and memory at the cost of a
  reduced dynamic-range floor; the original dtype is restored on
  every exit path (including `KeyboardInterrupt`).  Handy for fast
  exploratory sweeps on large grids.
- **`plane_logger`** *(callable, optional)* — per-plane field
  logging hook for diagnostics.
- **`verbose`** *(bool)* — print per-iteration merit, free vars,
  and elapsed time.
- **`progress`** — optional progress callback (takes
  `(phase, fraction, elapsed_s, note)`); use to drive a UI
  progress bar from a long optimization.
- **`constraints`** *(sequence of `Constraint`, optional)* — hard
  nonlinear constraints `lb ≤ f(x) ≤ ub`.  Honoured only by
  `method='SLSQP'` / `'trust-constr'`; any other method raises a
  clear `ValueError`.  See
  [Hard constraints](#hard-constraints-constraint).
- **`state_file`** *(str, optional)* — JSON checkpoint path for
  crash-resume.  On start, if the file exists with a valid
  `(x_best, merit_best, …)` payload the run resumes from it;
  otherwise it is created on the first evaluation.  Designed for
  multi-hour runs you don't want to lose to a crash.
- **`state_save_every`** *(int, default 1)* — write the checkpoint
  every *N* improving evaluations (raise it to cut disk I/O on
  fast merits).

### Solver table (`method`)

`design_optimize` dispatches `method` to the appropriate SciPy
backend.  Supported families:

| `method` | Backend / kind | When to reach for it |
|---|---|---|
| `'L-BFGS-B'` (default) | bounded quasi-Newton | smooth merits with bounds — the workhorse |
| `'Nelder-Mead'` | derivative-free simplex | noisy / discontinuous merits, low-`n_trials` tolerance runs |
| `'SLSQP'`, `'trust-constr'` | constrained local | the only methods that honour `constraints=` (hard constraints) |
| `'lm'` | Levenberg–Marquardt (`least_squares`) | least-squares residual problems; with bounds it auto-overrides to `'trf'` (warns) |
| `'differential_evolution'` / `'de'` / `'global'` | global stochastic | rugged, multi-basin landscapes — **requires bounds on every variable** |
| `'dual_annealing'` | global stochastic | as above, smoother annealing schedule — **requires bounds** |
| `'basin_hopping'` | global + local refine | escape local minima while still polishing with a local step |
| `'newton'` | FD-Hessian `trust-ncg` | well-conditioned smooth problems where a curvature step pays off |

(Any other `scipy.optimize.minimize` method name is also accepted
and passed through.)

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

## Hard constraints (`Constraint`)

```python
Constraint(fun, lb=None, ub=None, label='', jac=None)
```

A merit term is a *soft* penalty: a thickness below the minimum
makes the merit larger, but the optimizer can still trade that
penalty off against everything else and accept a slightly-too-thin
lens if it helps elsewhere.  A `Constraint` is a *hard* bound: the
optimizer is forbidden from ever returning a design with
`fun(x) < lb` or `fun(x) > ub`.

Think of it as the difference between "try to keep the back-focal
distance above 5 mm" (a `MinBackFocalLengthMerit`, which can be
overridden) and "the sensor package physically will not fit unless
BFL ≥ 5 mm, full stop" (a `Constraint`).  Use a constraint when the
bound is a manufacturing or packaging *requirement*, not a
preference.

Each `Constraint` wraps a **scalar** callable `fun(x) -> float`
plus inclusive bounds `(lb, ub)` (use `None` for an open side), and
is translated to a `scipy.optimize.NonlinearConstraint`.

- **Method support.**  Hard constraints are honoured *only* by
  `method='SLSQP'` and `method='trust-constr'`.  Passing
  `constraints=` with any other method (`L-BFGS-B`, Nelder-Mead, or
  the global methods) raises a clear `ValueError` rather than
  silently dropping them.
- **Scalar-only contract.**  `fun` must return a scalar (Python
  float / int / 0-d array); a `(K,)`-shaped return is rejected.
  Reduce a vector to one scalar (`np.max(...)`) or split it into
  *K* separate `Constraint` objects.  Call the opt-in
  `Constraint.validate()` after construction for a best-effort
  shape check.
- **Picklability.**  For parallel paths
  (`differential_evolution(workers>1)`, joblib FD-gradients) define
  `fun` as a *module-level* function — lambdas and closures are not
  picklable and trigger a `UserWarning` at construction.
  Single-process SLSQP / trust-constr works fine with any callable.

```python
from lumenairy.optimize import Constraint

def bfl_at_least_5mm(x):
    # ... build prescription from x, compute BFL ...
    return float(bfl)

c = Constraint(fun=bfl_at_least_5mm, lb=5e-3, ub=None,
               label='BFL >= 5 mm')
result = lm.design_optimize(param, merit, wavelength=1.31e-6,
                            method='SLSQP', constraints=[c])
```

> Full coverage — constraints **and** the multi-objective Pareto
> subsystem below — lives on
> [[Function Reference Constraints and Multi-Objective]].

---

## Multi-objective (Pareto) optimisation

```python
design_optimize_multi_objective(
    merits, x0, bounds, *,
    n_generations=100, pop_size=50, seed=None,
    constraints=None, progress=None, verbose=False,
) -> ParetoResult
```

`design_optimize` collapses every merit term into **one** scalar
via the weighted sum — you commit to a fixed trade-off (e.g.
"Strehl is worth 10× as much as thickness") up front.  Often you
don't know the right weights, or the objectives genuinely conflict
(higher resolution vs. wider field, brighter vs. more uniform).
`design_optimize_multi_objective` instead returns the **Pareto
front**: the whole family of non-dominated designs, where you can't
improve one objective without sacrificing another.  You pick the
trade-off *after* seeing the front rather than guessing weights
before.

- **`merits`** — a sequence of `m(x) -> float` callables, each
  *minimised* (negate for maximisation).  Must contain ≥ 2 entries.
- **`x0`** — initial vector (used to infer `n_params` and sanity-
  check against `bounds`; NSGA-II actually samples a population).
- **`bounds`** — `(lo, hi)` per parameter, **required**.
- **`n_generations`, `pop_size`** — NSGA-II controls; pymoo
  recommends `pop_size ≥ 4 × n_params`.
- **`constraints`** — sequence of [`Constraint`](#hard-constraints-constraint),
  applied via pymoo's feasibility-first ranking.

Returns a **`ParetoResult`** with `X` (solution vectors, shape
`(n_solutions, n_params)`), `F` (their merit values, shape
`(n_solutions, n_merits)`), `n_evaluations`, `n_generations`,
`pymoo_result`, and `constraint_violations`.

> **Optional dependency.**  This path uses pymoo's NSGA-II.  Install
> with `pip install lumenairy[multi_objective]` (or
> `pip install pymoo>=0.6`).  The module imports unconditionally;
> `design_optimize_multi_objective` raises `ImportError` only when
> *called* without pymoo.  Probe availability via
> `lumenairy.PYMOO_AVAILABLE` (sibling to `JAX_AVAILABLE` /
> `CUPY_AVAILABLE`).

---

## Multi-configuration & afocal systems

`lumenairy.optimize.multiconfig` covers systems that must perform
across *several* configurations (a zoom lens at each focal setting,
an athermal design at each temperature) and the afocal helpers
(telescopes, beam expanders) whose output is collimated rather than
focused.

- **`Configuration(name, prescription, wavelength=1.31e-6,
  field_angle=0.0, weight=1.0)`** — one state of the system.
- **`multi_config_merit(configs, merit_fn, verbose=False)`** —
  evaluate `merit_fn(prescription, wavelength, field_angle)` across
  a list of `Configuration` objects and return the weighted sum
  (plus the per-config list).
- **`create_zoom_configs(prescription_template, zoom_spacings,
  wavelength=1.31e-6, field_angle=0.0)`** — build one
  `Configuration` per zoom position from a list of air-gap spacing
  vectors.
- **`afocal_angular_magnification(prescription, wavelength)`** —
  returns `(M_angular, is_afocal)`.  An afocal system is defined by
  the ABCD `C = 0` (collimated in → collimated out), giving
  `M_angular = D` and `A·D = 1`.
- **`beam_expander_prescription(M, f_objective, *, wavelength,
  glass='N-BK7', aperture=25.4e-3)`** — a Galilean (negative input
  lens) beam expander; solves numerically for the air-gap that
  zeros the ABCD `C` element (the afocal condition) for a true
  collimated output.
- **`keplerian_telescope(f_objective, f_eyepiece, *, wavelength,
  glass='N-BK7', aperture=25.4e-3)`** — two positive lenses with
  the principal-plane-corrected afocal separation.

> A dedicated reference page is planned; until then these live under
> `lumenairy.optimize.multiconfig` and are re-exported from
> `lumenairy.optimize`.

---

## JAX-native merit terms

The merit-term zoo described above is NumPy-based: each
`MeritTerm` subclass implements `evaluate(self, ctx)`.  For
autodiff-driven optimisation, Lumenairy also ships JAX-native
variants that carry a `build_args(x)` callable so `design_optimize`
can pull an analytic Jacobian out via `jax.grad`.

**Why bother with a JAX merit?**  By default the optimizer doesn't
know the *slope* of your merit, so it estimates the gradient by
finite differences: nudge each free variable a little, re-run the
whole simulation, and watch how the merit moved.  That costs roughly
`2 × n_params` full simulations *per optimizer step* — brutal when
you have many variables.  A JAX merit hands the optimizer an
**exact analytic gradient for free** via automatic differentiation
(one backward pass), so with many free variables it converges much
faster and more stably, and without the finite-difference step-size
guesswork.  The catch: the JAX path currently differentiates only
the *box / waist / wavelength* knobs (`wavelength`, source/pupil
box half-widths, object distance, `w_s`, `w_p`), **not** lens radii,
thicknesses, conics, or aspheric coefficients — the ray trace reads
those as static Python floats.  So don't expect AD to flow through
full lens *geometry* yet; for radius/thickness free vars the FD path
still runs (and is fine for O(30–50) variables).

### `JaxMeritTerm`

```python
class JaxMeritTerm(MeritTerm):
    def __init__(self, fn, weight=1.0, needs_wave=False, name=None,
                 real_part=False, build_args=None,
                 needs_ray=True): ...
    def evaluate(self, ctx) -> float: ...
    def gradient_at_x(self, x: np.ndarray) -> np.ndarray: ...
    def supports_jax_grad(self) -> bool: ...   # True iff build_args set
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
    prescription, wavelength, targets, build_args, *,
    field_points=None, image_points=None,
    w_s=50e-6, w_p=0.05, poly_order=4,
    n_field=8, n_pupil=8, weight=1.0,
    name='LGAberrationJax',
) -> JaxMeritTerm
```

The JAX-differentiable twin of [`LGAberrationMerit`](#lgaberrationmerit).
It wraps `fit_canonical_polynomials_jax` + `aberration_tensor_lg00_jax`
into a [`JaxMeritTerm`](#jaxmeritterm) so `design_optimize(jac='auto')`
picks up its analytic gradient automatically.  The merit returns the
weighted sum of $|L_{(p,\ell),(0,0)}|^2$ over the targets and field
points — the same quantity as the NumPy sibling, but differentiable.

- **`prescription`** — static lumenairy prescription (radii, conics,
  thicknesses, glass); treated as a JAX closure constant.
- **`wavelength`** *(float, m)* — can be made differentiable via
  `build_args`.
- **`targets`** *(dict `{(p, ell): weight}`)* — LG channels to
  penalise.
- **`build_args`** *(callable)* — `build_args(x) -> tuple` mapping the
  parameter vector to the differentiable scalars passed positionally
  to the inner JAX function `fn(wavelength, source_box_half,
  pupil_box_half, object_distance, w_s, w_p)`.  Pass `None` in a
  slot to keep that input static.
- **`field_points`, `image_points`, `w_s`, `w_p`, `poly_order`,
  `n_field`, `n_pupil`, `weight`, `name`** — mirror
  `LGAberrationMerit`.

> **`(0,0)`-only restriction.**  The JAX backend currently computes
> only the `(0, 0)` piston/Strehl amplitude
> (`aberration_tensor_lg00_jax`).  Constructing the merit with any
> target other than `(0, 0)` raises `NotImplementedError` at build
> time (a deliberate guard, not a silent no-op).  The differentiable
> inputs are limited to the box/waist/wavelength knobs listed in the
> JAX-merit note above — radii, thicknesses, conics, and aspherics
> are read by `trace_jax` as static floats.  For general
> `(p, ell)` aberration channels, use the NumPy
> [`LGAberrationMerit`](#lgaberrationmerit).

See [[Function Reference Asymptotic]] for the underlying LG basis +
aberration-tensor machinery.

---

## Custom wave-leg propagators

```python
register_wave_propagator(name: str, fn: Callable) -> None
unregister_wave_propagator(name: str) -> None
WAVE_PROPAGATOR_REGISTRY  # dict {name: callable}
```

The wave leg's propagator is pluggable.  The five built-ins
(`'real_lens'`, `'gbd'`, `'hf'`, `'hfpi'`, `'asymptotic'`) live in
`WAVE_PROPAGATOR_REGISTRY`; you can add your own to experiment with
custom physics (e.g. a non-paraxial propagator for THz designs)
without forking the library.

Register a callable with the signature

```python
fn(E0, pres, *, wavelength, dx, N, wp_kwargs, opts) -> E_exit
```

(where `wp_kwargs` is a mutable dict your function may `.pop` from
and `opts` carries `design_optimize`-internal flags such as
`wave_traced` / `ray_subsample`) and then **select it via the
`wave_propagator=` argument to `design_optimize`**:

```python
lm.register_wave_propagator('thz_np', my_propagator)
result = lm.design_optimize(param, merit, wavelength=...,
                            wave_propagator='thz_np',
                            wave_propagator_kwargs={...})
```

> This is unrelated to JAX / autodiff — it is the wave-leg engine
> selector, which is why it is documented next to
> [`design_optimize`'s `wave_propagator=`](#design_optimize)
> rather than under the JAX section.  There is **no**
> `EvaluationContext.method` field; selection is done purely through
> `wave_propagator=`.

---

## See also

- [[Function Reference Lenses]] — the wave-leg engine
  (`apply_real_lens`, `apply_real_lens_traced`).
- [[Function Reference Through-Focus|Function-Reference-Through-Focus]] — the through-focus scan
  and tolerancing helpers used inside the optimizer.
- [[Function Reference Prescriptions]] — building the template
  (Zemax/CodeV import, Thorlabs catalog, `make_singlet`/
  `make_doublet`).
- [[Function Reference Constraints and Multi-Objective]] — full
  reference for `Constraint`, the `constraints=` argument, and the
  pymoo NSGA-II Pareto subsystem.
- [[Function Reference Asymptotic]] — the LG aberration-tensor /
  canonical-polynomial machinery behind `LGAberrationMerit` and
  `make_lg_aberration_merit_jax`.
- [[Function Reference RCWA]] and
  [[Function Reference Materials and Coatings]] — rigorous-element
  forward models to drive from a `RawParameterization` /
  `needs_ray=False` merit.
- `validation/optimize/test_optimize.py` and
  `validation/optimize/test_glass_tolerancing.py` for end-to-end
  optimization / tolerancing workflows; unit tests at
  `tests/unit/test_optimize_merit_terms.py` and
  `tests/unit/test_audit_optimize.py`.  See also the experiment
  scripts under `Reverse_Symmetric_ASM/output_tx_design/` in the
  development tree.
