# Phase-Space Asymptotic Propagator and LG Aberration Tensor

The `lumenairy.asymptotic` module is the closed-form
Gaussian-moment evaluation of the phase-space (Maslov) diffraction
integral.  It complements the existing `apply_real_lens_maslov` —
which evaluates the same underlying integral by direct Chebyshev-
quadrature in `v_2` — by replacing the quadrature with a finite
Wick-contracted moment over a complex-symmetric covariance matrix
built from the same Chebyshev polynomial fit.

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
| 2-D complex-Gaussian Wick moments under a complex-symmetric covariance | [`gaussian_moment_2d`](Function-Reference-Asymptotic#gaussian_moment_2d), [`gaussian_moment_table_2d`](Function-Reference-Asymptotic#gaussian_moment_table_2d) |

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

## Mathematical foundation

The leading-order asymptotic propagator (paper 2 §4) is

```
E_0(s_2)  =  C * |det J*| * (pi / sqrt(det M)) * G_0
            * exp(2 pi i Phi*) * exp(b^T M^-1 b / 4)
```

where

- `J* = ds_1 / dv_2` is the Jacobian of the back-map at the
  envelope-stationary `v_2*`,
- `M` is the complex-symmetric beam matrix
  `M = J*^T J* / w_s^2 + I / w_p^2 - i pi H*`,
- `b` is the linear-coupling term
  `b = 2 pi i g - (2 / w_s^2) J*^T r* - (2 / w_p^2) (v_2* - v_2c)`,
- `G_0 = exp(-|r*|^2/w_s^2 - |v_2* - v_2c|^2/w_p^2)`,
- `Phi*, g, H*` are the OPD value, gradient, and Hessian at `v_2*`,
- `w_s, w_p` are the source-plane and pupil-plane Gaussian waist
  parameters.  `w_s` has units of length (metres in the LumenAiry
  convention) and is the source-plane 1/e amplitude width; `w_p` is
  *dimensionless*, in the normalised pupil coordinate $v_2 \in [-1, 1]$
  that the Chebyshev fit is built over -- so `w_p = 0.05` means
  "5 % of the fit's normalised half-aperture".
- `r* = s_1* - s_src`, `delta v* = v_2* - v_2c` are the source and
  pupil offsets at the stationary point.

Higher-order corrections (paper 2 §6, §9) are captured by the LG
expansion of source and pupil:  the integrand becomes
`(polynomial in eta) * exp(-eta^T M eta + b^T eta)` and the integral
collapses to a closed-form Wick moment over `M`.  The aberration
tensor (paper 2 §7) projects this onto an output LG basis,
yielding `L_{k, n}(s_2^img)` whose indices `k = (p, ell)`
correspond to the classical aberrations listed below.

## Aberration index → name correspondence

The table is from paper 2 §7.5; for code use see
[`lg_seidel_label`](Function-Reference-Asymptotic#lg_seidel_label).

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

Driving `|L_{(2, 0), 0}|^2` to zero suppresses primary on-axis
spherical aberration.  Driving `|L_{(1, 1), 0}|^2 + |L_{(1, -1), 0}|^2`
to zero suppresses both coma orientations simultaneously.  Driving
`|L_{(0, 2), 0}|^2 + |L_{(0, -2), 0}|^2` to zero suppresses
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

## Quadrature-validity bounds

The leading-order formula is the `epsilon → 0` limit of an
asymptotic expansion in the small parameter

```
epsilon = max(w_s / D_s1, w_p / V_v2)
```

where `D_s1` is the back-projected pupil diameter at the source and
`V_v2` is the v_2 fit range.  When `epsilon ~ 1`, higher-order
corrections (paper 2 §9) are needed.  The default merit-function
parameters (`w_s = 50 µm`, `w_p = 0.05`) put us deep in the
asymptotic regime for typical 1-Hz-class lens designs.

## Validation

`validation/test_asymptotic.py` covers all 32 identities and
end-to-end paths:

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
- **Newton stationary solver** converges in 1 iteration on a clean
  on-axis singlet test.
- **Modal propagator**: finite-valued field, PSF peaks at the
  on-axis chief-ray image point.
- **Aberration tensor**: evaluates end-to-end with the right shape
  and finite content.
- **LGAberrationMerit**: evaluates without error, responds to a
  curvature change, returns a finite penalty when the prescription
  is degenerate (no exceptions propagated to the optimiser).

## "Caustic-safe" — what that means

The LG aberration-tensor path is called *caustic-safe* in the use
table.  The full stationary-phase Maslov integral breaks down at
caustics where the Hessian $H^*$ becomes singular and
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

- [Function Reference: lumenairy.asymptotic](Function-Reference-Asymptotic)
- [Hybrid Wave/Ray Design Optimization](Function-Reference-Optimization)
- [`apply_real_lens_maslov`](Function-Reference-Lenses#apply_real_lens_maslov)
  — the direct-quadrature counterpart
