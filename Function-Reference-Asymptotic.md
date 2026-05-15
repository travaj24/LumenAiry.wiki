# Function Reference: `lumenairy.asymptotic`

The asymptotic-propagator and Laguerre-Gaussian aberration-tensor
module.  See the overview at
[Phase-Space Asymptotic Propagator](Phase-Space-Asymptotic-Propagator)
for the mathematical foundation and motivation.

## Quick chooser

| You want… | Use |
|---|---|
| Optimisation merit suppressing named aberrations | [`LGAberrationMerit`](#lgaberrationmerit) |
| LG aberration tensor at a chief-ray image point | [`aberration_tensor`](#aberration_tensor) |
| Closed-form image on a 2-D output grid | [`propagate_modal_asymptotic`](#propagate_modal_asymptotic) |
| Build a reusable Chebyshev fit | [`fit_canonical_polynomials`](#fit_canonical_polynomials) |
| Solve the chief-ray Newton equation directly | [`solve_envelope_stationary`](#solve_envelope_stationary) |
| Cartesian polynomial coefficients of LG / HG modes | [`lg_polynomial`](#lg_polynomial), [`hg_polynomial`](#hg_polynomial) |
| Evaluate / decompose LG / HG fields | [`evaluate_lg_mode`](#evaluate_lg_mode), [`decompose_lg`](#decompose_lg), [`evaluate_hg_mode`](#evaluate_hg_mode), [`decompose_hg`](#decompose_hg) |
| 2-D Gaussian Wick moments under complex covariance | [`gaussian_moment_2d`](#gaussian_moment_2d), [`gaussian_moment_table_2d`](#gaussian_moment_table_2d) |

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

**Sub-microwave residual** on a refractive singlet at the default
`poly_order=6` and `n_field=n_pupil=8` (4096 rays), in <1 second
on a single CPU core.

**Linear-phase extraction** (`extract_linear_phase=True`) pre-fits a
5-parameter linear ramp from Phi before the Chebyshev fit; required
for diffractive surfaces at non-zero orders, no-op for refractive.

**`object_distance`** *(float, optional)* — axial distance from the
first surface to the object plane, in metres.  `None` (default)
means **collimated input** (object at infinity, all source rays
parallel).  A finite positive value places a point source at that
distance ahead of the first surface (typical use: VCSEL array at
2-10 mm in front of a meta-collimator).  Negative values are
non-physical and rejected.

### `aberration_tensor`

```python
aberration_tensor(
    fit, s2_image, *,
    source_point=(0.0, 0.0),
    source_modes=[(0, 0)],
    pupil_modes=[(0, 0)],
    output_modes=[default Seidel set],
    pupil_amplitudes=None,
    w_s=50e-6, w_p=0.05, w_o=None,
    v2_centre=(0.0, 0.0),
) -> AberrationTensorResult
```

Compute the LG aberration tensor `T_{k; n, m}` at `s2_image` (the
chief-ray image point of `source_point`).  Returns an
`AberrationTensorResult` whose `.L` field is a `(n_output, n_source)`
complex matrix — the post-pupil-contraction `L_{k, n}` of paper 2
§7.3.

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

### `propagate_modal_asymptotic`

```python
propagate_modal_asymptotic(
    fit, *, source_point=(0.0, 0.0),
    source_amplitudes=None, pupil_amplitudes=None,
    w_s=50e-6, w_p=0.05,
    v2_centre=(0.0, 0.0),
    s2_grid_x, s2_grid_y,
) -> ndarray (complex)
```

Closed-form leading-order asymptotic propagator on a 2-D output
grid.  Per output pixel:  Newton-solve the envelope-stationary
equation, build the complex beam matrix, and Wick-contract the LG
mode polynomials over a 2-D Gaussian moment table.

**~10³–10⁴× faster per pixel** than direct Maslov quadrature for
typical parameters.  Reduces to Collins ABCD in the source-dominated
limit and to Fourier-of-pupil in the pupil-dominated limit;
interpolates smoothly with no caustic pathology.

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
Returns `(v_star, n_iter, residual_norm)`.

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

- **`image_points`** *(list of `(x, y)` tuples, optional)* — when
  set, evaluate the LG decomposition at each listed image-plane
  point and *additionally* sum the per-target merit over that
  list.  Use this when the merit should track aberrations at
  specific named image points (e.g. fixed sensor pixels) rather
  than at the field-angle samples in `field_points`.  Default
  `None` reuses `field_points` as image points via the prescription's
  paraxial image-plane mapping.
- **`w_s` / `w_p`** — Chebyshev source / pupil canonical-fit half-
  widths (metres / dimensionless respectively), passed through to
  the underlying `fit_canonical_polynomials` call.  See
  [[Phase-Space-Asymptotic-Propagator]] for the geometric meaning.
- **`w_o`** *(optional)* — overrides the output-plane reference
  waist used to express the LG decomposition; when left `None`
  the merit uses the propagated waist returned by the canonical
  fit.

The merit summed over `field_points` is

```
sum_field sum_targets   target_weight * |L_{(p, ell), 0}|^2
```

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

Map an LG output-mode index to its classical Seidel/Zernike name.

---

## Wick / Gaussian moments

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

## See also

- [Phase-Space Asymptotic Propagator overview](Phase-Space-Asymptotic-Propagator)
- [Function Reference: Optimization](Function-Reference-Optimization)
- [`apply_real_lens_maslov`](Function-Reference-Lenses#apply_real_lens_maslov)
  — the direct-quadrature counterpart to `propagate_modal_asymptotic`
