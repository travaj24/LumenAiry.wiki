# Function Reference: `lumenairy.propagators.asymptotic`

The asymptotic-propagator and Laguerre-Gaussian aberration-tensor
module.  Its public names live in
`lumenairy.propagators.asymptotic` and are **re-exported at the
top level**, so `from lumenairy import aberration_tensor` and
`from lumenairy.propagators.asymptotic import aberration_tensor`
both work.  See the overview at
[Phase-Space Asymptotic Propagator](Phase-Space-Asymptotic-Propagator)
for the mathematical foundation and motivation.

**Why this module exists.**  Evaluating a diffraction integral
inside an optimiser's inner loop is the bottleneck of wave-aware
lens design: a single merit evaluation may demand thousands of
per-pixel quadratures, and the optimiser calls the merit hundreds
of times.  This module replaces that per-pixel quadrature with a
closed-form Gaussian-moment (Wick) contraction over a polynomial
fit of the whole system, running ~$10^3$–$10^4$ times faster — and,
as a bonus, hands the result back already sorted into **named
aberration buckets** (defocus, coma, spherical, …).  You can
therefore penalise "too much coma" *directly* in the merit
function instead of computing a Strehl number from a rasterised
PSF.

## Quick chooser

| You want… | Use |
|---|---|
| Optimisation merit suppressing named aberrations | [`LGAberrationMerit`](#lgaberrationmerit) |
| LG aberration tensor at a chief-ray image point | [`aberration_tensor`](#aberration_tensor) |
| Closed-form image on a 2-D output grid | [`propagate_modal_asymptotic`](#propagate_modal_asymptotic) |
| Build a reusable Chebyshev fit | [`fit_canonical_polynomials`](#fit_canonical_polynomials) |
| Solve the chief-ray Newton equation directly | [`solve_envelope_stationary`](#solve_envelope_stationary) |
| Cartesian polynomial coefficients of LG / HG modes | [`lg_polynomial`](#lg_polynomial), [`hg_polynomial`](#hg_polynomial) |
| Evaluate / decompose LG / HG fields | [`evaluate_lg_mode`](#evaluate_lg_mode-evaluate_hg_mode), [`decompose_lg`](#decompose_lg-decompose_hg), [`evaluate_hg_mode`](#evaluate_lg_mode-evaluate_hg_mode), [`decompose_hg`](#decompose_lg-decompose_hg) |
| Name the classical aberration for an LG index | [`lg_seidel_label`](#lg_seidel_label) |
| 2-D Gaussian Wick moments under complex covariance | [`gaussian_moment_2d`](#gaussian_moment_2d), [`gaussian_moment_table_2d`](#gaussian_moment_table_2d) |
| Direct HF quadrature **without** the saddle-point approximation | [`propagate_hf_chebyshev_quadrature`](#propagate_hf_chebyshev_quadrature), [`fit_hf_polynomials`](#fit_hf_polynomials), [`HFPolyFit`](#hfpolyfit) |
| Differentiable (JAX) LG₀₀ path for gradient-based design | [`fit_canonical_polynomials_jax`](#jax--differentiable-paths), [`aberration_tensor_lg00_jax`](#jax--differentiable-paths), [`propagate_modal_asymptotic_lg00_jax`](#jax--differentiable-paths) |
| Flush the mode caches between large `w` sweeps | [`clear_lg_polynomial_cache`](#caching), [`clear_lg_mode_stack_cache`](#caching) |

---

## Polynomial-fit container

### `CanonicalPolyFit`

Dataclass returned by
[`fit_canonical_polynomials`](#fit_canonical_polynomials).  Holds the
4-variable Chebyshev coefficients of `Phi(s2, v2)` and `s1(s2, v2)`,
their `(s2, v2)` normalisation parameters, residuals, and helper
methods.

**Methods**

```python
fit.eval_s1(s2x, s2y, v2x, v2y) -> (s1x, s1y)
fit.eval_phi(s2x, s2y, v2x, v2y, *, include_linear=True) -> phi   # in waves
fit.eval_s1_with_v2_grad(s2x, s2y, v2x, v2y) ->
    (s1x, s1y, dS1x_dv2x, dS1x_dv2y, dS1y_dv2x, dS1y_dv2y)
fit.eval_phi_with_v2_grad(s2x, s2y, v2x, v2y, *, include_linear=False) ->
    (phi, dphi_dv2x, dphi_dv2y)
fit.to_normalised(s2x, s2y, v2x, v2y) -> (u1, u2, u3, u4)
fit.in_box(s2x, s2y, v2x, v2y) -> bool ndarray
```

> **`include_linear` defaults differ across the two `eval_phi`
> variants** and the difference is load-bearing.  `eval_phi`
> returns the **total physical phase** (linear ramp + Chebyshev
> residual) by default, suitable for evaluating "what the
> wavefront looks like at $(s_2, v_2)$".  `eval_phi_with_v2_grad`
> returns the **Chebyshev residual only** by default — the linear
> ramp's pupil-gradient is just the chief-ray direction cosine
> (a constant), already known from the ray trace and separated
> out for cleaner aberration-content gradients.  Pass
> `include_linear=True` to `eval_phi_with_v2_grad` if you want
> the full physical phase plus its pupil gradient back together;
> pass `include_linear=False` to `eval_phi` for the Chebyshev-
> only residual.

**Fields**

```
poly_order             total-degree truncation of the Chebyshev fit
multi_indices          list of (k1, k2, k3, k4) basis enumeration
coef_phi               coefficients of the Phi polynomial (residual, waves)
coef_s1x, coef_s1y     coefficients of the s1 back-map components (m)
{s2x,s2y,v2x,v2y}_centre/halfrange   normalisation parameters
wavelength             wavelength used for the fit (m)
res_phi_rms_waves      RMS residual on Phi (waves)
res_s1_rms_m           RMS residual on s1 (m)
n_rays                 number of training rays surviving the trace
linear_coeffs_phi      5-parameter linear ramp coefficients (or None)
extract_linear_phase   bool flag for whether linear extraction was done
```

### `HFPolyFit`

Dataclass returned by [`fit_hf_polynomials`](#fit_hf_polynomials).
It is the **endpoint-coordinate** counterpart of `CanonicalPolyFit`:
where `CanonicalPolyFit` parametrises the phase as $\Phi(s_2, v_2)$
(the natural coordinates for the saddle-point evaluation),
`HFPolyFit` holds the 4-variable Chebyshev coefficients of
$\Phi(s_1, s_2)$ as a function of the **two endpoints** of the ray
— exactly what a direct Huygens-Fresnel quadrature needs (no inverse
map from output back to pupil).  Its four normalisation axes are
`(s1x, s1y, s2x, s2y)` instead of `(s2x, s2y, v2x, v2y)`.

**Methods**

```python
fit.to_normalised(s1x, s1y, s2x, s2y) -> (u1, u2, u3, u4)
fit.in_box(s1x, s1y, s2x, s2y) -> bool ndarray
fit.eval_phi(s1x, s1y, s2x, s2y, *, include_linear=True) -> phi   # in waves
fit.eval_van_vleck_density(s1x, s1y, s2x, s2y) -> ndarray
```

`eval_van_vleck_density` returns the **Van Vleck factor**
$\sqrt{\lvert \det \partial^2\Phi / \partial s_1\, \partial s_2 \rvert}$
— the ray-density Jacobian of the HF kernel — computed analytically
from the polynomial's cross-Hessian (no finite differencing).
Physically it is the brightness weighting that conserves energy as
ray tubes expand or contract between the two endpoint planes; it
blows up (correctly) at caustics where a tube focuses to a point.

---

## Top-level evaluators

### `fit_canonical_polynomials`

```python
fit_canonical_polynomials(
    prescription, wavelength, *,
    source_box_half=50e-6, pupil_box_half=0.05,
    n_field=8, n_pupil=8, poly_order=6,
    extract_linear_phase=True,
    object_distance=None,
    surface_diffraction=None,
    endpoint_anchored=False,
    auto_bump_threshold_waves=None,
    max_auto_poly_order=10,
    source_centre=(0.0, 0.0),
) -> CanonicalPolyFit
```

Trace a 4-D Chebyshev-node grid `(s1_x, s1_y, v1_x, v1_y)` through the
prescription and fit `Phi(s2, v2)`, `s1(s2, v2)` as 4-variable
Chebyshev tensor-product polynomials.  The output `(s2, v2)` extents
are read from the actual ray landings and used to define the fit's
normalisation box, so a meaningful evaluation domain is established
automatically.

**Why a 4-D source × pupil grid?**  Sampling the source plane is
required for `s1` to depend non-trivially on `(s2, v2)`:  a single-
source-point sweep gives `s1 ≡ const` and the fit's Jacobian
`J = ds1/dv2` collapses to zero.

> **Intuition — the fit is a smooth lookup table.**  Think of the
> Chebyshev fit as *learning*, from a few thousand traced rays, the
> answer to: "given where a ray lands and which way it points at the
> exit ($s_2$, $v_2$), where did it start ($s_1$) and how far did it
> travel ($\Phi$)?"  You must vary the **starting** point too, not
> just the pupil direction — otherwise the table has no column for
> "how does start position map to landing position," and that map
> (the Jacobian $J = \partial s_1/\partial v_2$) is precisely what
> carries all the aberration information.  Hold the source fixed and
> the table degenerates; the propagator built on top of it then
> returns a sterile, aberration-free image.

**Sub-microwave residual** on a refractive singlet at the default
`poly_order=6` and `n_field=n_pupil=8` (4096 rays), in <1 second
on a single CPU core.

**Linear-phase extraction** (`extract_linear_phase=True`) pre-fits a
5-parameter linear ramp from Phi before the Chebyshev fit; required
for diffractive surfaces at non-zero orders, no-op for refractive.

**`object_distance`** *(float, optional)* — axial distance from the
first surface back to the object (source) plane, in metres.  The
trace launches rays from a fixed source-plane grid at
$z = -\texttt{object\_distance}$.  `None` (default) resolves to
`prescription['object_distance']` if the key is present, else
`0.0` — i.e. the **source plane sits at the first surface**, *not*
at infinity.  A single source point therefore always sits at a
finite distance; collimation versus divergence is governed by how
the **pupil-direction** axes are sampled (`pupil_box_half`), not by
`object_distance`.  Typical use: a VCSEL array 2–10 mm in front of
a meta-collimator sets `object_distance` to that gap.

**`surface_diffraction`** *(dict, optional)* — per-surface
diffractive-order kicks for any DOE / grating element embedded in
the prescription.  Maps a surface index to
`(order_x, order_y, period_x, period_y)`; after refraction at that
surface each ray's direction cosines are shifted by
$m\,\lambda/\Lambda$ and evanescent orders are killed.  Use it to
pin the LG fit to a single diffraction order of a Dammann splitter
or thin grating, so the fit's chief-ray landings span that order's
image-plane footprint.

**`endpoint_anchored`** *(bool, optional, default `False`)* — when
`True`, the Chebyshev sampling nodes are rescaled so the outermost
two nodes per axis land exactly at $\pm\,\texttt{box\_half}$ instead
of just inside (at $\cos(\pi/2N)\cdot\texttt{box\_half}$).  This
grazes the training data right to the box edge; the conditioning
hit is negligible at typical `poly_order` 4–6, but the coefficients
shift slightly, so it is opt-in to preserve bit-compatibility with
older fits.

**`auto_bump_threshold_waves`** *(float, optional)* and
**`max_auto_poly_order`** *(int, default 10)* — opt-in adaptive
refinement.  If the RMS Phi residual exceeds
`auto_bump_threshold_waves`, the fit is re-run with `poly_order + 2`
(repeating up to `max_auto_poly_order`).  Handy for cemented
multi-element systems where the default order 6 under-fits.  Left
`None`, the fit is single-shot.

**`source_centre`** *(tuple, default `(0.0, 0.0)`)* — shifts the
source-sampling box in the object plane.  Used by the
subaperture / patch-decomposition propagator so each patch can fit
a local polynomial centred on its own object-plane footprint rather
than all patches sharing the on-axis box.

### `aberration_tensor`

```python
aberration_tensor(
    fit, s2_image, *,
    source_point=(0.0, 0.0),
    source_modes=None,
    pupil_modes=None,
    output_modes=None,
    pupil_amplitudes=None,
    w_s=50e-6, w_p=0.05, w_o=None,
    v2_centre=(0.0, 0.0),
    sigma_grid_n=None,
    sigma_grid_extent=None,
) -> AberrationTensorResult
```

> The mode-list arguments are keyword-only and default to `None`,
> filled in inside the function body: `source_modes` → `[(0, 0)]`,
> `pupil_modes` → `[(0, 0)]`, `output_modes` → the named Seidel set
> listed below.  Passing the literal `[(0, 0)]` is therefore
> identical to leaving the default.

Compute the LG aberration tensor `T_{k; n, m}` at `s2_image` (the
chief-ray image point of `source_point`).  Returns an
`AberrationTensorResult` whose `.L` field is a `(n_output, n_source)`
complex matrix — the post-pupil-contraction `L_{k, n}` of paper 2
§7.3.

> **What this means physically.**  The returned matrix `L` is a
> **spectrum analyzer for the wavefront error** at one image point.
> Each row is one classical aberration "note" — its amplitude *and*
> sign — so `|L[(2, 0), 0]|²` is literally "how much primary
> spherical is in this image," `|L[(1, ±1), 0]|²` is "how much coma,"
> and so on.  You can read off which aberration dominates a design
> directly from the tensor, without ever rasterising a PSF or
> computing a Strehl integral.

**Output indices** `(p, ell)` correspond to classical
Seidel/Zernike aberrations:  `(0, 0) → piston`, `(1, 0) → defocus`,
`(2, 0) → primary spherical`, `(0, ±1) → tilt`, `(1, ±1) → coma`,
`(0, ±2) → astigmatism`, `(0, ±3) → trefoil`.

**Default output set** is the named primary aberrations through 4th
order:

```python
[(0, 0),                        # piston
 (0, +1), (0, -1),               # tilt (image shift)
 (1, 0), (0, +2), (0, -2),       # defocus + astigmatism
 (1, +1), (1, -1),               # coma
 (0, +3), (0, -3),               # trefoil
 (2, 0)]                         # primary spherical
```

Pass `output_modes=[...]` to override (e.g. include higher-order
spherical `(3, 0)` or secondary coma `(2, ±1)`).

**`sigma_grid_n` / `sigma_grid_extent`** *(optional)* — these drive
a small output-plane integration grid used **only** when a requested
output mode has $\ell \neq 0$ (tilt, coma, astigmatism, trefoil, …).
A vortex mode $(\sigma_x + i\sigma_y)^{|\ell|}\cdot$Laguerre has no
constant term, so its coefficient cannot be read off at the single
chief-ray point the way an $\ell = 0$ (piston / defocus / spherical)
mode can; the code instead samples the propagated field on a
$\texttt{sigma\_grid\_n} \times \texttt{sigma\_grid\_n}$ grid
(default 64, accurate to $(p, |\ell|) \sim (3, 3)$) of half-extent
$\texttt{sigma\_grid\_extent}$ (default $4\,w_o$, capturing
$> 99.9\%$ of the LG tail) and projects numerically.  All-$\ell = 0$
requests use the fast closed-form chief-ray path and ignore both
kwargs.

### `propagate_modal_asymptotic`

```python
propagate_modal_asymptotic(
    fit, *, source_point=(0.0, 0.0),
    source_amplitudes=None, pupil_amplitudes=None,
    w_s=50e-6, w_p=0.05,
    v2_centre=(0.0, 0.0),
    s2_grid_x, s2_grid_y,
    maslov_tracking='row_reset',
) -> ndarray (complex)
```

Closed-form leading-order asymptotic propagator on a 2-D output
grid.  Per output pixel:  Newton-solve the envelope-stationary
equation, build the complex beam matrix, and Wick-contract the LG
mode polynomials over a 2-D Gaussian moment table.

The per-pixel field is a **leading-order amplitude** times a sum of
Wick-contracted mode moments.  The amplitude is

$$
A_{\text{lead}} \;=\;
\det J \;\cdot\; \frac{\pi}{\sqrt{\det M}}
\;\cdot\; G_0
\;\cdot\; e^{\,2\pi i\,\Phi^\star}
\;\cdot\; e^{\,\frac14\, b^{\mathsf T} M^{-1} b} ,
$$

where the quantities are evaluated at the envelope-stationary
$v_2^\star$:

- $M$ is the **complex beam (curvature) matrix** — the Hessian of
  the combined Gaussian-plus-phase exponent in the pupil variable,
  $\tfrac12$-scaled so that $\Sigma = \tfrac12 M^{-1}$ is the
  covariance feeding the Wick moments.  $\sqrt{\det M}$ carries the
  Maslov branch (see `maslov_tracking`).
- $b$ is the **linear (drive) vector** of that same exponent, so
  $\delta^\star = \tfrac12 M^{-1} b$ is the small shift of the
  stationary point and $\tfrac14\,b^{\mathsf T} M^{-1} b$ is the
  Gaussian completing-the-square term.
- $G_0$ is the value of the joint source/pupil Gaussian envelope at
  the saddle, $\det J$ the back-map Jacobian factor, and $\Phi^\star$
  the fitted phase (in waves) at the chief ray.

**~10³–10⁴× faster per pixel** than direct Maslov quadrature for
typical parameters.  Reduces to Collins ABCD in the source-dominated
limit and to Fourier-of-pupil in the pupil-dominated limit;
interpolates smoothly with no caustic pathology.

**`maslov_tracking`** *(str, default `'row_reset'`)* — chooses how
the Keller-Maslov branch index of $\sqrt{\det M}$ is tracked across
the grid.  Accepts `'principal'`, `'1d_raster'`, or `'row_reset'`;
any other value raises `ValueError`.

> **What the Maslov index is, in plain terms.**  Every time a
> wavefront passes through a focus (a caustic), its phase picks up a
> fixed $90^\circ$-per-fold jump — the Maslov / Gouy phase.  A naive
> `sqrt()` of the complex beam matrix flips its sign *arbitrarily*
> across these folds, which would stamp an unphysical $\pi$ jump on
> the field.  `maslov_tracking` controls how the code keeps that
> branch **continuous**:
>
> - `'principal'` — no unwrap (the pre-4.10 behaviour); fast but
>   introduces a spurious $\pi$ jump at every caustic crossing.
> - `'1d_raster'` — unwrap along the raster-ordered pixel stream;
>   correct *within* a row but spuriously flips the counter at each
>   row wrap, because the raster jump from end-of-row to
>   start-of-next is not a continuous path in the real output plane.
> - `'row_reset'` (default) — same unwrap, but the branch bookkeeping
>   is reset at the start of each image row, so those raster-wrap
>   flips can't happen.

**NaN guards**:  pixels where Newton diverges, where the polynomial
fit would be evaluated out of its training box, or where the
covariance is singular are output as zero rather than NaN.

### `solve_envelope_stationary`

```python
solve_envelope_stationary(
    fit, s2, source_point, *,
    w_s, w_p, v2_centre=(0.0, 0.0),
    v2_initial=None, max_iter=12, tol=1e-12,
) -> ((float, float), int, float)
```

Newton-solve the envelope-stationary equation (paper 2 eq. 9) for
the `v_2*` that maximises the joint Gaussian envelope at `s2`.
Returns `(v_star, n_iter, residual_norm)`.  The Gauss-Newton
iteration typically drives the residual below `tol = 1e-12` in
about **3–5 steps**, well inside the `max_iter = 12` cap.

> **What this physically finds.**  Of all the rays that could reach
> the output point `s2`, this returns the single pupil direction —
> the **chief ray** — that contributes most strongly: the
> saddle / stationary point where the joint source-and-pupil Gaussian
> weighting peaks.  Everything else the asymptotic propagator does
> (building the complex beam matrix, contracting the Wick moments) is
> a Taylor expansion of the diffraction integral *around that one
> dominant ray*.  You'd call this function directly only to inspect
> chief-ray geometry — where the bundle is pointing, how far off the
> nominal pupil centre the dominant ray sits — without paying for a
> full propagator pass.

Used internally by [`aberration_tensor`](#aberration_tensor) and
[`propagate_modal_asymptotic`](#propagate_modal_asymptotic); exposed
for users who want to inspect chief-ray geometry without a full
propagator call.

### `LGAberrationMerit`

```python
LGAberrationMerit(
    targets={(p, ell): weight, ...},
    field_points=[(0.0, 0.0)],
    image_points=None,
    w_s=50e-6, w_p=0.05, w_o=None,
    fit_kwargs=None,
    weight=1.0,
    name=None,
)
```

`MeritTerm` subclass that drops into `design_optimize`.  Each entry
of `targets` is `{(p, ell): weight}`, where `(p, ell)` is the LG
output-mode index naming a classical aberration channel and
`weight` is the per-channel multiplier.

- **`image_points`** *(list of `(x, y)` tuples, optional, one per
  field point)* — when set, each listed field point is evaluated at
  the corresponding image-plane point in this list.  Use this when
  the merit should track aberrations at specific named image points
  (e.g. fixed sensor pixels).  When left `None`, **every** field
  point is evaluated at `(fit.s2x_centre, fit.s2y_centre)` — the
  centre of the whole fit's observed ray-landing distribution, a
  single shared chief-ray estimate.  (It is *not* a per-field-point
  paraxial image-plane mapping; pass an explicit `image_points` list
  if you need distinct image locations.)
- **`w_s` / `w_p`** — Chebyshev source / pupil canonical-fit half-
  widths (metres / dimensionless respectively), passed through to
  the underlying `fit_canonical_polynomials` call.  See
  [[Phase-Space-Asymptotic-Propagator]] for the geometric meaning.
- **`w_o`** *(optional)* — overrides the output-plane reference
  waist used to express the LG decomposition; when left `None`
  the merit uses the propagated waist returned by the canonical
  fit.
- **`fit_kwargs`** *(dict, optional)* — splatted straight into the
  internal `fit_canonical_polynomials` call.  The documented keys
  are `poly_order`, `source_box_half`, `pupil_box_half`, `n_field`,
  `n_pupil`, `extract_linear_phase`, and `object_distance`; because
  the dict is forwarded verbatim, the newer fit kwargs
  (`surface_diffraction`, `endpoint_anchored`, `auto_bump_threshold_waves`,
  `max_auto_poly_order`, `source_centre`) are accepted too.
- **`weight`** *(float, default 1.0)* — the overall term weight,
  applied once to the whole summed merit (see formula below).

The merit summed over `field_points` is

$$
\mathcal{M} \;=\; \texttt{weight}\;\sum_{\text{field}}\;
\sum_{\text{targets}}\;
\texttt{target\_weight}\;\bigl|L_{(p,\,\ell),\,0}\bigr|^2 ,
$$

where `target_weight` is the per-channel entry in `targets` and the
outer `weight` is the constructor's overall multiplier applied to
the entire double sum (the source returns `self.weight * total`).

**Example** — suppress primary spherical, both coma orientations,
and both astigmatism orientations, summed over three field points:

```python
merit = op.LGAberrationMerit(
    targets={
        (2, 0): 1.0,        # primary spherical
        (1, 1): 1.0, (1, -1): 1.0,   # coma   (±ell vortex orientations)
        (0, 2): 1.0, (0, -2): 1.0,   # astigmatism (±ell vortex orientations)
    },
    field_points=[(0.0, 0.0), (5e-3, 0.0), (0.0, 5e-3)],
    fit_kwargs=dict(poly_order=6, n_field=8, n_pupil=8),
)
# Note: the ±ell LG modes are circular (OAM eigenstates), not the
# real-Zernike sin / cos basis.  For a merit that sums |L|² the
# distinction is immaterial (|L_{+ell}|² + |L_{-ell}|² is invariant
# under the ± ↔ sin/cos change of basis).  If you instead care about
# the real-Zernike orientation explicitly (e.g. breaking symmetry in
# a metasurface design where coma direction matters), build the
# real-basis combination L_cos = (L_{+ell} + L_{-ell})/√2,
# L_sin = (L_{+ell} − L_{-ell})/(i√2) downstream.
```

**Cost** is dominated by one Chebyshev fit per merit evaluation
(~5-10 ms for a 6th-order fit on 4096 rays), then closed-form
tensor evaluation per field point (~1 ms each).  No wave leg.

**Robustness**: if the fit fails (e.g. the optimiser stepped to a
prescription where most rays are vignetted), the merit returns a
large finite penalty rather than raising — the optimiser steers
away.

---

## Direct Huygens-Fresnel quadrature (HF form)

Everything above evaluates the diffraction integral by the
**saddle-point** (Maslov) approximation — fast, but an asymptotic
expansion around the chief ray.  The HF family is the
complementary path: it evaluates the Huygens-Fresnel integral
**directly**, with no saddle-point approximation, summing every
input-grid point's contribution to every output point.  It is the
slower-but-exact **oracle** the asymptotic propagator is validated
against, and the tool to reach for when the saddle-point expansion
breaks down (multiple comparable saddles, hard apertures, deep
caustics).  See the concept page
[[Huygens-Fresnel-Path-Integration]] for the full derivation.

### `fit_hf_polynomials`

```python
fit_hf_polynomials(
    prescription, wavelength, *,
    source_box_half=50e-6, pupil_box_half=0.05,
    n_field=8, n_pupil=8, poly_order=6,
    extract_linear_phase=True,
    object_distance=None,
    surface_diffraction=None,
    endpoint_anchored=False,
) -> HFPolyFit
```

HF counterpart to [`fit_canonical_polynomials`](#fit_canonical_polynomials).
Traces the same `(s1, v1)` Chebyshev-node grid through the
prescription, but records the **endpoint pair** `(s1, s2)` plus the
optical path and fits $\Phi(s_1, s_2)$ as a 4-variable Chebyshev
tensor-product.  Returns an [`HFPolyFit`](#hfpolyfit).  Shares
`object_distance` semantics with the canonical fit (`None` →
`prescription['object_distance']` else `0.0`).

### `propagate_hf_chebyshev_quadrature`

```python
propagate_hf_chebyshev_quadrature(
    fit, E_in,
    input_grid_x, input_grid_y,
    output_grid_x, output_grid_y, *,
    apply_van_vleck=True,
    chunk_output=64,
    max_chunk_memory_mb=256.0,
) -> ndarray (complex)
```

Direct 2-D HF quadrature using the [`HFPolyFit`](#hfpolyfit).  For
each output point $s_2$ it evaluates

$$
E_{\mathrm{HF}}(s_2) \;=\;
\sum_{s_1}\, E_{\mathrm{in}}(s_1)\,
\sqrt{\bigl\lvert \det \tfrac{\partial^2 \Phi}{\partial s_1\,\partial s_2} \bigr\rvert}\;
e^{\,2\pi i\,\Phi(s_1, s_2)}\; \mathrm{d}x\,\mathrm{d}y ,
$$

with the analytic Phi and Van Vleck factor read straight off the
polynomial fit (`apply_van_vleck=True`).  The result carries the
2-D Maslov phase $i^{-1} = -i$, so it is in phase with the Fresnel
kernel.  `chunk_output` and `max_chunk_memory_mb` bound the
per-chunk broadcast-tensor footprint
($16 \cdot \texttt{chunk} \cdot N_{y,\mathrm{in}} \cdot N_{x,\mathrm{in}}$
bytes); larger chunks are faster until that footprint exceeds the
soft cap, at which point the chunk is shrunk to fit.

> **When to use it.**  Treat `propagate_hf_chebyshev_quadrature` as
> ground truth — slower than [`propagate_modal_asymptotic`](#propagate_modal_asymptotic)
> but free of the saddle-point assumption.  It is what you cross-check
> the asymptotic field against when you suspect the chief-ray
> expansion is missing a second comparable ray bundle.

---

## Mode polynomial coefficients

### `lg_polynomial`

```python
lg_polynomial(p, ell, w) -> {(i, j): complex}
```

Cartesian polynomial coefficients of the Laguerre-Gaussian mode
`LG_{p, ell}`:

```
LG_{p, ell}(x, y) = (sum_{i, j} c_{ij} x^i y^j) * exp(-(x^2 + y^2)/w^2)
```

Total polynomial degree is `|ell| + 2 p`.  Normalised so that
`integral |LG_{p, ell}|^2 dA = 1` (verified in tests to 1e-14).

### `hg_polynomial`

```python
hg_polynomial(m, n, wx, wy=None) -> {(i, j): complex}
```

Cartesian polynomial coefficients of the Hermite-Gaussian mode
`HG_{m, n}`:

```
HG_{m, n}(x, y) = (sum_{i, j} c_{ij} x^i y^j)
                 * exp(-x^2/wx^2 - y^2/wy^2)
```

Total polynomial degree is `m + n`.  Orthonormal under the standard
L^2 inner product on the plane.

### `evaluate_lg_mode`, `evaluate_hg_mode`

```python
evaluate_lg_mode(p, ell, w, x, y, cx=0.0, cy=0.0) -> ndarray (complex)
evaluate_hg_mode(m, n, wx, wy, x, y, cx=0.0, cy=0.0) -> ndarray (complex)
```

Evaluate a single LG or HG mode on a 2-D grid.

### `decompose_lg`, `decompose_hg`

```python
decompose_lg(field, x, y, w, p_max, ell_max, cx=0.0, cy=0.0) -> dict
decompose_hg(field, x, y, wx, wy, m_max, n_max, cx=0.0, cy=0.0) -> dict
```

Project a complex 2-D field onto the LG / HG basis by trapezoidal
overlap integrals.  Returns `{(p, ell): complex}` /
`{(m, n): complex}`.

**Accuracy.**  Verified to round-trip a known mode to **5 × 10⁻²
(5%) relative error** at the default grid (256 × 256, `w` matched
to the mode's natural waist).  This is the trapezoidal-integration
floor on a finite grid with finite tail truncation — *not*
machine precision.  For tighter accuracy:

- Increase `N` (per-axis grid points); the residual scales as
  $1/N^2$ for smooth modes.
- Increase the grid extent to capture more of the mode's
  exponential tail.
- Switch to Gauss-Hermite / Gauss-Laguerre quadrature (not yet
  shipped in the library; manual implementation possible by
  sampling at the quadrature nodes).

For tolerance budgets at the 1% Strehl level, the 5% decomposition
noise floor may dominate; in those cases reach for
`aberration_tensor` (which uses analytic Wick contractions and
returns machine-precision answers) instead of `decompose_lg`.

### `lg_seidel_label`

```python
lg_seidel_label(p, ell) -> str
```

Map an LG output-mode index to its classical Seidel/Zernike name —
the inverse of the index-to-aberration table used throughout this
module, handy for labelling diagnostics by name rather than by
`(p, ℓ)`.  The label depends on `|ell|`, so $\pm\ell$ share a name.
Known entries:

| `(p, |ell|)` | label |
|---|---|
| `(0, 0)` | `piston` |
| `(1, 0)` | `defocus` |
| `(2, 0)` | `spherical` |
| `(3, 0)` | `higher_spherical` |
| `(0, 1)` | `tilt` |
| `(1, 1)` | `coma` |
| `(2, 1)` | `higher_coma` |
| `(0, 2)` | `astigmatism` |
| `(1, 2)` | `higher_astigmatism` |
| `(0, 3)` | `trefoil` |

Any index not in the table falls back to a generic `p{p}_l{ell:+d}`
string (e.g. `(4, 0)` → `p4_l+0`).

---

## Caching

The LG-polynomial and LG/HG mode-stack computations are memoised so
repeated propagator and `decompose_*` calls don't rebuild identical
arrays.  Both cache keys **include the waist `w`**, so a sweep over
many distinct waists will steadily grow the caches until they evict
least-recently-used entries.  Two helpers flush them on demand for
deterministic memory:

```python
clear_lg_polynomial_cache() -> None     # clears the lg_polynomial lru_cache
clear_lg_mode_stack_cache() -> None      # clears the LG + HG mode-stack caches
```

Reach for these when sweeping over a large set of waists (e.g. a
chromatic or beam-size scan) and you want to bound memory; both are
safe to call at any time — subsequent calls simply rebuild and
re-cache.

---

## Wick / Gaussian moments

> **What a Wick moment buys you.**  The leading-order propagator
> needs the integral of a polynomial times a Gaussian over the pupil.
> Doing that numerically is slow and goes unstable near caustics
> (where the Gaussian's covariance nearly diverges).  **Wick's
> theorem** instead gives the integral in closed form as a finite sum
> of products of covariance entries — pair up the indices every way
> possible and add.  That algebraic shortcut is what makes the whole
> asymptotic propagator quadrature-free and caustic-safe: no grid, no
> sampling, no overflow at the focus.

### `gaussian_moment_2d`

```python
gaussian_moment_2d(a, b, sigma) -> complex
```

Closed-form 2-D Gaussian moment
`<eta_x^a eta_y^b>_M = (1/Z) integral eta_x^a eta_y^b exp(-eta^T M eta) d^2 eta`
where `sigma = 0.5 * inv(M)` is the covariance and `Z = pi/sqrt(det M)`.
Vanishes by symmetry for `a + b` odd.

### `gaussian_moment_table_2d`

```python
gaussian_moment_table_2d(M, max_total_order) -> {(a, b): complex}
```

Pre-tabulate `<eta_x^a eta_y^b>` for all `(a, b)` with
`a + b <= max_total_order`.  Used by
[`aberration_tensor`](#aberration_tensor) and
[`propagate_modal_asymptotic`](#propagate_modal_asymptotic) to
amortise moment evaluation across many mode-pair contractions
at the same output pixel.

---

## JAX / differentiable paths

For gradient-based optimisation (Adam, L-BFGS through `jax.grad`,
or end-to-end inverse design) the module ships **JAX-traceable
twins** of the LG₀₀ path.  These mirror the NumPy implementations
numerically but are differentiable w.r.t. the prescription/fit, so
the merit gradient flows straight through the propagator instead of
being estimated by finite differences.  They are restricted to the
LG₀₀ → LG₀₀ → LG₀₀ channel (the dominant Strehl/defocus term) for
tractable, well-conditioned gradients.

```python
fit_canonical_polynomials_jax(prescription, wavelength, *, ...) -> CanonicalPolyFit
solve_envelope_stationary_jax_ift(fit, s2, source_point, *, w_s, w_p,
    v2_centre=(0.0, 0.0), n_iter=15) -> (jax v_star)
aberration_tensor_lg00_jax(fit, s2_image, v_star, *, source_point=(0.0, 0.0),
    w_s=50e-6, w_p=0.05, w_o=None, v2_centre=(0.0, 0.0),
    return_result=False) -> jax scalar | JaxAberrationTensorResult
propagate_modal_asymptotic_lg00_jax(fit, s2_grid_x, s2_grid_y, v_star_grid, *,
    source_point=(0.0, 0.0), w_s=50e-6, w_p=0.05,
    v2_centre=(0.0, 0.0)) -> jax ndarray (complex)
```

Notes that matter when wiring these into an optimiser:

- **The saddle solve is split out.**  `aberration_tensor_lg00_jax`
  and `propagate_modal_asymptotic_lg00_jax` take a **pre-solved**
  `v_star` / `v_star_grid` rather than solving internally, so the
  Newton solve stays outside the differentiated graph.  Use
  `solve_envelope_stationary_jax_ift` to obtain it — it back-props
  through the fixed point via the **implicit function theorem**
  (`custom_vjp`), giving exact gradients without unrolling the
  iteration.
- **`JaxAberrationTensorResult`** is a `NamedTuple` mirror of
  [`AberrationTensorResult`](#aberration_tensor) so the same
  `.L`-indexing pattern works across both backends; its `L` field is
  a `(1, 1)` JAX array carrying the LG₍₀,₀₎ coefficient.  Request it
  with `return_result=True`.

See [[Function-Reference-Optimization]] for the gradient-based
design drivers that consume these.

---

## See also

- [Phase-Space Asymptotic Propagator overview](Phase-Space-Asymptotic-Propagator)
- [[Huygens-Fresnel-Path-Integration]] — concept page for the
  direct-quadrature [`propagate_hf_chebyshev_quadrature`](#propagate_hf_chebyshev_quadrature)
- [Function Reference: Optimization](Function-Reference-Optimization)
- [`apply_real_lens_maslov`](Function-Reference-Lenses#apply_real_lens_maslov)
  — the direct-quadrature counterpart to `propagate_modal_asymptotic`

**Validation.**  The suite lives at
`validation/propagators/test_asymptotic.py` (48 harness `H.run`
checks): Wick-moment identities, the Collins-ABCD and
Fourier-of-pupil reductions, agreement with `apply_real_lens` in the
source- and pupil-dominated limits, the Seidel-aberration
correspondence, and end-to-end `LGAberrationMerit` convergence.
