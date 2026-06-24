# Phase-Space Asymptotic Propagator and LG Aberration Tensor

The `lumenairy.propagators.asymptotic` module (public names are also
re-exported from the top-level `lumenairy` package) is the closed-form
Gaussian-moment evaluation of the phase-space (Maslov) diffraction
integral.  It complements the existing `apply_real_lens_maslov` —
which evaluates the same underlying integral by direct Chebyshev-
quadrature in `v_2` — by replacing the quadrature with a finite
Wick-contracted moment over a complex-symmetric covariance matrix
built from the same Chebyshev polynomial fit.

**What this module physically does (in one paragraph).**
A diffraction integral sums up the contributions of thousands of tiny
wavelets emanating from every point of the pupil — expensive, and you
pay it on every pixel.  But the integrand is overwhelmingly dominated
by the *single* ray path along which the optical-path phase is
stationary: the chief ray.  This module expands the whole system around
that one ray, and because the source and pupil illumination are
Gaussian-shaped, every remaining integral turns into a textbook
Gaussian moment with a closed-form answer (Wick's theorem — the same
"pair up the variables" trick that makes Gaussian integrals in physics
tractable).  So instead of a full quadrature per pixel, you do **one
saddle-point solve plus a finite algebraic moment** — which is why it
runs ~10³–10⁴× faster.  As a bonus, projecting the result onto a
Laguerre-Gauss basis hands you the field already sorted into
*named* classical aberration channels (defocus, spherical, coma,
astigmatism, …), so an optimiser can target them by name.

> The section references "Paper 1 §5" and "Paper 2 §4/§6/§7/§9" point
> to in-preparation manuscripts, summarised under [References](#references)
> at the bottom of this page.

The headline results:

- A **closed-form aberration tensor** whose indices are the named
  classical Seidel/Zernike aberrations.
- A **closed-form modal propagator** that runs ~10³–10⁴× faster per
  pixel than direct quadrature.
- A **drop-in `MeritTerm` subclass** (`LGAberrationMerit`) that lets
  optimisers target named aberration channels directly, without
  invoking the wave leg.

## When to reach for this module

| You want… | Use |
|---|---|
| Suppress *named* aberrations (defocus, spherical, coma, astigmatism, trefoil, …) in a design optimisation | [`LGAberrationMerit`](Function-Reference-Asymptotic#lgaberrationmerit) |
| Compute the LG aberration tensor at one or many image points (diagnostic / report) | [`aberration_tensor`](Function-Reference-Asymptotic#aberration_tensor) |
| Diffraction-limited PSF on a 2-D output grid, much faster than `apply_real_lens_maslov` | [`propagate_modal_asymptotic`](Function-Reference-Asymptotic#propagate_modal_asymptotic) |
| Build the underlying Chebyshev fit yourself (e.g. for repeated evaluations) | [`fit_canonical_polynomials`](Function-Reference-Asymptotic#fit_canonical_polynomials) |
| Just the chief-ray solve for a given source–image pair | [`solve_envelope_stationary`](Function-Reference-Asymptotic#solve_envelope_stationary) |
| Polynomial-coefficient form of an LG / HG mode (for analytic Gaussian-moment work) | [`lg_polynomial`](Function-Reference-Asymptotic#lg_polynomial), [`hg_polynomial`](Function-Reference-Asymptotic#hg_polynomial) |
| Decompose a measured / simulated field onto an LG or HG basis | [`decompose_lg`](Function-Reference-Asymptotic#decompose_lg), [`decompose_hg`](Function-Reference-Asymptotic#decompose_hg) |
| Evaluate an LG / HG basis function on an (x, y) grid (e.g. to plot a mode) | [`evaluate_lg_mode`](Function-Reference-Asymptotic#evaluate_lg_mode), [`evaluate_hg_mode`](Function-Reference-Asymptotic#evaluate_hg_mode) |
| 2-D complex-Gaussian Wick moments under a complex-symmetric covariance | [`gaussian_moment_2d`](Function-Reference-Asymptotic#gaussian_moment_2d), [`gaussian_moment_table_2d`](Function-Reference-Asymptotic#gaussian_moment_table_2d) |
| Wide-field / multi-patch PSF where one global Chebyshev fit cannot cover the whole aperture | [`propagate_subaperture_asymptotic`](Function-Reference-Asymptotic#propagate_subaperture_asymptotic) |
| Differentiable (autodiff) aberration optimisation with gradients | the JAX twins — see [Differentiable / autodiff path (JAX)](#differentiable--autodiff-path-jax) |
| Direct Huygens–Fresnel quadrature with *no* stationary-phase approximation | [`fit_hf_polynomials`](Function-Reference-Asymptotic#fit_hf_polynomials), [`propagate_hf_chebyshev_quadrature`](Function-Reference-Asymptotic#propagate_hf_chebyshev_quadrature) |

The module also exposes `clear_lg_polynomial_cache` and
`clear_lg_mode_stack_cache` (both public).  The LG polynomial and
mode-stack caches are keyed on the mode parameters; clear them
between waist (`w`) sweeps if you need deterministic, cache-free
timing or memory behaviour.

## How it fits with the rest of lumenairy

```
        |  Speed                |  Physics                      |  Recommended use
--------|-----------------------|-------------------------------|------------------
Pure    |  ms / merit eval      |  Paraxial Seidel only;        |  Initial coarse
ray     |  (FocalLengthMerit,   |  blind to wave behaviour      |  optimisation
        |  SphericalSeidelMerit)|                               |
--------|-----------------------|-------------------------------|------------------
LG      |  ~10 ms / merit eval  |  Closed-form non-paraxial     |  PRIMARY merit
abr.    |  (LGAberrationMerit)  |  named aberrations            |  for diffraction-
tensor  |                       |  (defocus, spherical, coma,   |  limited design
        |                       |  astigmatism, ...);           |
        |                       |  caustic-safe                 |
--------|-----------------------|-------------------------------|------------------
Wave    |  seconds / merit eval |  Full ASM diffraction         |  Final validation
leg     |  (StrehlMerit,        |                               |  + occasional
        |  RMSWavefrontMerit)   |                               |  inner-loop
        |                       |                               |  evaluations
```

`LGAberrationMerit` is the missing middle tier: wave-leg-faithful
quantities (the named aberrations the diffraction integral sees) at
ray-leg-only evaluation cost.  It is the recommended primary merit for
diffraction-limited design optimisation that needs to converge quickly
across many parameter sweeps (radii + thicknesses + conics + aspheres
simultaneously).

**Read the table as a ladder you climb during a design.**  In practice
you start at the **ray tier** to get the layout roughly right in
milliseconds; you switch to the **LG-aberration tier** as your primary
optimisation driver, because it sees real diffraction physics at
near-ray cost; and you invoke the **full wave leg** only at the very
end — or sparingly inside the loop — to confirm Strehl and RMS
wavefront error.  The "caustic-safe" cell of the middle row is
explained in [«Caustic-safe» — what that means](#caustic-safe--what-that-means).

## Differentiable / autodiff path (JAX)

Because the leading-order propagator is closed-form (a saddle solve plus
a finite algebraic moment, no quadrature loop), it can be expressed as a
single JAX-traceable graph and differentiated end-to-end.  That turns the
named-aberration channels into a **differentiable objective**: an
optimiser gets exact gradients of, say, primary spherical with respect to
every radius, thickness, and conic in the prescription, instead of
finite-differencing the merit.  This is a major lever for gradient-based
lens design.

The module ships these JAX twins (all in the shell `__all__` and
re-exported from top-level `lumenairy`):

| NumPy function | JAX twin | Notes |
|---|---|---|
| `aberration_tensor` | `aberration_tensor_lg00_jax` | Closed-form, **LG(0,0)→(0,0)→(0,0) only** (the leading Strehl amplitude); takes a pre-solved `v_star` so the graph stays Newton-free and JIT/grad-friendly |
| `propagate_modal_asymptotic` | `propagate_modal_asymptotic_lg00_jax` | LG(0,0) modal field on a grid |
| `solve_envelope_stationary` | `solve_envelope_stationary_jax_ift` | Chief-ray saddle via the implicit-function theorem (differentiable through the Newton solution) |
| `fit_canonical_polynomials` | `fit_canonical_polynomials_jax` | Differentiable Chebyshev fit |
| — | `JaxAberrationTensorResult` | NamedTuple result container for the JAX tensor |

For the optimisation entry point, `make_lg_aberration_merit_jax`
(a `make_*` factory in [`lumenairy.optimize`](Function-Reference-Optimization))
builds a ready-to-use differentiable LG-aberration merit straight from a
prescription.  Note the **closed-form JAX tensor is restricted to the
LG(0,0) channel**; the full multi-mode tensor still goes through the
NumPy path.

## Related propagators (no saddle-point approximation)

When you want the field with *no* stationary-phase approximation at all —
e.g. through-caustic fields, or as an oracle to validate the asymptotic
result — use the direct Huygens–Fresnel quadrature sibling.  Instead of
fitting $\Phi(s_2, v_2)$, `fit_hf_polynomials` fits $\Phi(s_1, s_2)$ over the
endpoint coordinates and returns an `HFPolyFit`;
`propagate_hf_chebyshev_quadrature` then integrates the Huygens–Fresnel
kernel directly, with an analytic Van Vleck–Morette density factor
(the cross-Hessian determinant $\det \partial^2 \Phi / \partial s_1 \partial s_2$) and the $-i$ Maslov
phase.  This is slower than the saddle-point modal propagator but makes
no leading-order assumption.

## Mathematical foundation

The leading-order asymptotic propagator (paper 2 §4) is implemented in
`_compute_M_b` (`asymptotic_aberration_tensor.py`) for the single-point
scalar build and `_compute_M_b_batch` (`asymptotic_maslov.py`) for the
batched per-pixel twin used by `propagate_modal_asymptotic`:

$$
E_0(s_2) = C \lvert\det J^\ast\rvert \frac{\pi}{\sqrt{\det M}} G_0 
e^{ 2\pi i \Phi^\ast} e^{ b^\top M^{-1} b/4}
$$

where

- $J^\ast = \partial s_1 / \partial v_2$ is the Jacobian of the back-map
  at the envelope-stationary $v_2^\ast$,
- $M$ is the complex-symmetric **beam matrix**
  $$M = \tfrac{1}{w_s^2} J^{\ast\top} J^\ast + \tfrac{1}{w_p^2} I - i\pi H^\ast,$$
- $b$ is the linear-coupling term
  $$b = 2\pi i g - \tfrac{2}{w_s^2} J^{\ast\top} r^\ast - \tfrac{2}{w_p^2} (v_2^\ast - v_{2c}),$$
- $G_0$ is the Gaussian amplitude prefactor
  $$G_0 = \exp\big(-|r^\ast|^2/w_s^2 - |v_2^\ast - v_{2c}|^2/w_p^2\big),$$
- $\Phi^\ast, g, H^\ast$ are the OPD value, gradient, and Hessian at $v_2^\ast$,
- $r^\ast = s_1^\ast - s_\mathrm{src}$, $\delta v^\ast = v_2^\ast - v_{2c}$ are the
  source and pupil offsets at the stationary point,
- $w_s, w_p$ are the source-plane and pupil-plane Gaussian waist
  parameters.  $w_s$ has units of length (metres in the LumenAiry
  convention) and is the source-plane $1/e$ amplitude width.  $w_p$ is
  dimensionless because the pupil coordinate $v_2$ is an **input
  direction cosine** (the sine of the launch angle), not a length —
  so `w_p = 0.05` is a pupil-Gaussian $1/e$ width of $0.05$ in
  direction cosine, i.e. ~50 mrad.  (Internally the fit re-normalises
  $v_2$ to $[-1, 1]$ for the Chebyshev basis, but `w_s`, `w_p`, and
  `v2_centre` are all passed in physical units — metres and
  direction cosines respectively.)

**Intuitively**, $M$ is just the *curvature* of the combined phase +
amplitude bump around the stationary ray — how sharply the integrand
falls off in every direction — and $b$ is how far the actual chief ray
is displaced from the Gaussian centre.  Once you know the curvature and
the offset of a Gaussian, every moment of it is fixed in closed form;
that is all the formula above is doing.

Higher-order corrections (paper 2 §6, §9) are captured by the LG
expansion of source and pupil:  the integrand becomes

$$(\text{polynomial in }\eta)\cdot\exp(-\eta^\top M \eta + b^\top\eta)$$

and the integral collapses to a closed-form Wick moment over $M$.  The
aberration tensor (paper 2 §7) projects this onto an output LG basis,
yielding $L_{k, n}(s_2^\mathrm{img})$ whose indices $k = (p, \ell)$
correspond to the classical aberrations listed below.  (In code this
build is `_compute_M_b`; the full tensor projection is
`aberration_tensor`, and the per-pixel field is
`propagate_modal_asymptotic`.)

## Aberration index → name correspondence

The table is from paper 2 §7.5; for code use see
[`lg_seidel_label`](Function-Reference-Asymptotic#lg_seidel_label).

**Why a single image-plane mode names an aberration.**  A perfect lens
lands all of its light in one bright Gaussian spot — that spot *is*
LG(0,0).  Each classical aberration then deforms that spot in a
characteristic, recognisable way: defocus puffs it out into a ring
(LG(1,0)); primary spherical adds a second ring (LG(2,0)); coma smears
it one-sidedly into a comet tail (LG(1,±1)); astigmatism stretches it
into a cross/cigar that rotates as you scan through focus (LG(0,±2)).
So decomposing the point-spread function onto the LG basis is *literally
reading off how much of each named defect is present* — and driving the
corresponding coefficient to zero removes that defect.

The decomposition lives in the **image plane**.  Each LG $(p, \ell)$
indexes a Laguerre-Gauss eigenmode of the image-plane field; the
final column gives the **pupil-plane** Hopkins-Welford WFE
coefficient whose presence makes that image-plane LG amplitude
non-zero.  In the geometric / asymptotic limit the two are dual:
a pupil-plane $\rho^4$ phase (primary spherical, $W_{040}$)
produces an image-plane PSF dominated by LG $(2, 0)$ (axisymmetric
with two radial nodes); a pupil-plane $\rho^2 \cos\phi$ phase
(coma, $W_{131}$) produces LG $(1, \pm 1)$; and so on.  The mapping
is exact in the leading-order asymptotic; higher-order corrections
mix neighbouring LG modes.

| Image-plane LG index `(p, ell)` | Angular behaviour | Classical name | Pupil-plane Seidel/Hopkins coefficient |
|---|---|---|---|
| (0, 0) | axisymmetric, peaked | piston / Strehl | W_000 |
| (1, 0) | axisymmetric, one node | defocus | W_020 |
| (2, 0) | axisymmetric, two nodes | primary spherical | W_040 |
| (3, 0) | axisymmetric, three nodes | secondary spherical | W_060 |
| (0, ±1) | cos φ / sin φ | tilt (image shift) | W_111 |
| (1, ±1) | same, one radial node | coma | W_131 |
| (2, ±1) | same, two radial nodes | secondary coma | W_151 |
| (0, ±2) | cos 2φ / sin 2φ | astigmatism | W_222 |
| (1, ±2) | same, one radial node | secondary astigmatism | W_242 |
| (0, ±3) | cos 3φ / sin 3φ | trefoil | W_333 |

The pupil-plane Hopkins-Welford WFE form uses the *unnormalised*
$W_{abc}$ convention (no σ-explicit factor on the field-height
exponents).  This is the third convention in the wiki for the same
quantity — see [[Function-Reference-Raytrace#seidel_wfe]] for the
canonical mapping between Hopkins-Welford, σ-explicit Welford,
and σ-absorbed forms.

Driving $|L_{(2, 0), 0}|^2$ to zero suppresses primary on-axis
spherical aberration.  Driving $|L_{(1, 1), 0}|^2 + |L_{(1, -1), 0}|^2$
to zero suppresses both coma orientations simultaneously.  Driving
$|L_{(0, 2), 0}|^2 + |L_{(0, -2), 0}|^2$ to zero suppresses
astigmatism.  This is the indexing used by
[`LGAberrationMerit`](Function-Reference-Asymptotic#lgaberrationmerit).

## Linear-phase extraction (paper 1 §5)

The polynomial fit pre-extracts a 5-parameter linear ramp from the
OPD before the Chebyshev fit.  This restores Nyquist sampling for
diffractive surfaces at non-zero orders (where the missing grating-
phase contribution shows up as a multi-hundred-wave linear ramp in
pupil coordinates, which would alias catastrophically on any
reasonable `v_2` quadrature grid).  The extracted linear piece is
*dropped* from the diffraction integrator on the grounds that a pure
linear phase is a rigid image-plane translation already absorbed by
chief-ray output centring; for refractive systems the linear
component is negligible and extraction is a no-op.

The flag `extract_linear_phase=True` is the default and matches the
behaviour of `apply_real_lens_maslov`.

**Pinning the fit to a single diffraction order.**  For a prescription
that contains a DOE / grating, pass `surface_diffraction` to
`fit_canonical_polynomials`: it maps a surface index to
`(order_x, order_y, period_x, period_y)`, kicks each ray's direction
cosines by `m·λ/Λ` after refraction at that surface (flagging
evanescent orders dead), and so anchors the entire LG fit to *one
chosen diffraction order*.  The resulting fit's chief-ray landings span
that order's image-plane footprint, so an `aberration_tensor` evaluation
at that order's frame centre reflects the true diffractive wavefront.
This is what backs the "diffractive surfaces / non-zero orders" use
case; see also
[`apply_doe_phase_traced`](Function-Reference-Raytrace#apply_doe_phase_traced).
For cemented multi-element systems where the default `poly_order=6`
under-fits, `auto_bump_threshold_waves` (with `max_auto_poly_order`,
default 10) lets the fit raise its own order until the residual drops
below the supplied threshold.

## Quadrature-validity bounds

The leading-order formula is the $\epsilon \to 0$ limit of an
asymptotic expansion in the small parameter

$$
\epsilon = \max\left(\frac{w_s}{D_{s_1}}, \frac{w_p}{V_{v_2}}\right)
$$

where $D_{s_1}$ is the back-projected pupil diameter at the source and
$V_{v_2} =$ `pupil_box_half` is the **direction-cosine half-range of
the fit** (default `0.05`).  Both numerator and denominator of the
pupil term are in the same direction-cosine units, so $w_p / V_{v_2}$
is a meaningful dimensionless ratio.  When $\epsilon \sim 1$,
higher-order corrections (paper 2 §9) are needed.

A caveat on the default parameters: with `w_p = 0.05` *and* the default
`pupil_box_half = 0.05`, the pupil ratio $w_p / V_{v_2} \sim 1$, which
places the design at the **edge** of the asymptotic regime rather than
deep inside it.  To buy real safety margin, set `w_p` appreciably
smaller than `pupil_box_half` (i.e. illuminate a soft sub-aperture
inside the fitted box).  The source term `w_s / D_{s_1}` is typically
the comfortably-small one for ordinary lens designs.

## Validation

`validation/propagators/test_asymptotic.py` registers 48 `H.run`
checks (Harness-based, not pytest), organised in 6 layers (LG/HG basis,
Wick moments, polynomial utilities, canonical fit, Newton + tensor, and
the modal propagator + `LGAberrationMerit` end-to-end).  It covers:

- **LG / HG basis orthonormality** (round and elliptical waist) to
  1e-14.
- **Wick moment identities**: unit zeroth moment, second moments
  match Σ_ij to 1e-12, fourth-moment Isserlis identities, hand-
  computed sixth-moment correctness, closed-form vs. numerical
  quadrature agreement to 1e-15.
- **Polynomial multiply, shift, linear substitution** unit tests.
- **LG / HG decomposition round-trip** recovers a known mode.
- **Canonical fit**: sub-microwave Phi residual on N-BK7 singlet,
  round-trip evaluation matches direct ray trace, J = ds1/dv2 has
  non-trivial magnitude (catches single-source-point degeneracy),
  in_box mask correctness, linear-phase round-trip.
- **Newton stationary solver** converges to residual < 1e-8 in well
  under the 12-iteration cap (the check asserts `residual < 1e-8 and
  n_iter < 10`; `solve_envelope_stationary` typically uses 3–5
  iterations) on a clean on-axis singlet test.
- **Modal propagator**: finite-valued field, PSF peaks at the
  on-axis chief-ray image point.
- **Aberration tensor**: evaluates end-to-end with the right shape
  and finite content.
- **LGAberrationMerit**: evaluates without error, responds to a
  curvature change, returns a finite penalty when the prescription
  is degenerate (no exceptions propagated to the optimiser).

## "Caustic-safe" — what that means

**What a caustic is.**  A caustic is a surface where neighbouring rays
pile up so densely that the geometric focus becomes infinitely bright —
the bright cusp at the bottom of a coffee cup, or the shimmering net of
light dancing on a swimming-pool floor.  Mathematically the ray map
folds over on itself there (its Jacobian, and with it $\det M$, hits
zero), so any formula carrying a $1/\sqrt{\det M}$ factor blows up.

The LG aberration-tensor path is called *caustic-safe* in the use
table.  The full stationary-phase Maslov integral breaks down at
caustics where the Hessian $H^\ast$ becomes singular and
$\det M \to 0$.  LumenAiry's `LGAberrationMerit` handles this in
two ways: (a) the chief-ray solve is constrained to pre-caustic
regimes by the parameterisation that the optimiser walks, so the
merit doesn't even try to evaluate past a caustic; (b) when the
Hessian still ill-conditions on the way to a caustic, the
numerical Wick-moment evaluation falls back to a regularised
ridge on $M$ and returns a finite (large) penalty instead of
NaN-poisoning the optimiser's gradient.  The net effect is that
`LGAberrationMerit` does not silently produce bogus numbers near
a caustic — it produces high merit values that push the optimiser
away from the boundary.

By contrast, `apply_real_lens_maslov` (the direct-quadrature
counterpart) *is* caustic-safe in the textbook Maslov sense (the
Chebyshev-fit canonical-map path handles a caustic crossing by
construction).  Use the direct-quadrature path if you actually
need to compute the field *through* a caustic; use the
aberration-tensor path for diffraction-limited *design*
optimisation that should stay well away from caustics.

### Branch tracking: the `maslov_tracking` knob

The $1/\sqrt{\det M}$ factor carries a sign that is set by the
**Keller–Maslov branch index** — a count of how many caustics the ray
has passed through.  Each caustic crossing rotates the phase by a fixed
amount, and tracking that count correctly is what keeps the field
continuous across the output grid.  `propagate_modal_asymptotic`
exposes this through the `maslov_tracking` keyword:

- `'principal'` — no unwrap; uses the principal branch of
  $\sqrt{\det M}$.  Introduces an unphysical π-phase jump at every
  caustic crossing (the pre-4.10 behaviour).
- `'1d_raster'` — unwrap along the raster-ordered pixel stream.
  Correct along a single row, but spuriously flips the branch counter at
  every row wrap, because the raster jump from the end of one row to the
  start of the next is not a continuous path in the real output plane.
- `'row_reset'` — **default** (since 4.11.2): same as `'1d_raster'`
  but resets the unwrap state at the start of each row, so it avoids
  the spurious π-flips at row wraps while still tracking branches
  correctly *within* a row.  Backed by `_maslov_branch_corrected_sqrt`.

## References

- **Paper 1** (Andrew Traverso, in preparation): "Phase-space
  asymptotic propagators for sequential optics."  Treatment of
  the LG modal basis, source/pupil canonical pairs, and the
  Gaussian-integrand reduction used in §5 of this page.
- **Paper 2** (Andrew Traverso, in preparation): "An LG
  aberration tensor for diffraction-limited lens design."  The
  leading-order propagator §4, higher-order corrections §6 and
  §9, and the image-plane-to-Seidel mapping §7 referenced in this
  page's mathematical foundation.

Both papers are unpublished in-house treatments; the formulae in
this page are reproduced from the working manuscripts.  Cite this
wiki page directly for now; the papers will be linked here when
arXived.

## See also

- [Function Reference: lumenairy.propagators.asymptotic](Function-Reference-Asymptotic)
- [Hybrid Wave/Ray Design Optimization](Function-Reference-Optimization)
  — including `make_lg_aberration_merit_jax` and the autodiff merit path
- [`apply_real_lens_maslov`](Function-Reference-Lenses#apply_real_lens_maslov)
  — the direct-quadrature counterpart
