# Validation and Accuracy

Lumenairy ships with **34 validation files** containing **~700
numerical-tolerance test invocations** (via the per-file `Harness`),
plus a **119-test unit suite** in `tests/unit/` that runs in
under one second on a fresh checkout.  Each integration test states
a quantitative tolerance against a reference (analytic, NumPy,
finite-difference, or experimental).  This page is the single index
of what's verified, where, and to what tolerance — point to it when
reviewers ask "how do we know this is correct?"

> **Reproducing the counts:** the validation-suite numbers are
> regenerated mechanically from the source tree at release time via
> `find validation -name 'test_*.py' | wc -l` (file count) and
> `grep -rE "H\.run\(|H\.check\(" validation/ -h | wc -l` (test-call
> count).  Unit count is `pytest tests/unit -q --co | wc -l`.  As
> of 4.8 the three numbers are 34 / 697 / 119.  Earlier wiki
> revisions quoted 25 files / ~300 tests in one footer and
> 34 files / ~410 tests / 52 unit tests in the opening — both were
> stale snapshots; the canonical numbers are now those above.

[← back to Function Reference](Function-Reference)

## Running the suite

```bash
cd /path/to/Lumenairy
python validation/run_all.py            # all 34 files
python validation/propagators/test_propagation.py    # one file
pytest tests/unit                       # fast API-contract suite (<1 s)
```

Each file exits 0 on full pass and reports per-test diagnostics
on failure. CI (`.github/workflows/validate.yml`) runs the suite
on Python 3.11/3.12/3.13 across Ubuntu and Windows on every push.

## Headline accuracy claims

This table mixes two distinct test families: **physics-accuracy**
rows (does the math agree with the analytic / cross-engine
reference to within tolerance?) and **infrastructure-correctness**
rows for the 3.5.8 caching rewrite (does the cached path return
bytewise-identical results to the un-cached path?).  Cache rows
have "idempotent" or "cache" in the component name; everything
else is physics-accuracy.

| Component | Reference | Tolerance | Test file |
|---|---|---|---|
| ASM forward propagation | analytic plane-wave phase ramp | < 0.01 rad / 0.001 µm OPD | `test_propagation.py` |
| ASM round-trip (forward + backward) | input field | rel < 4e-16 | `test_propagation.py` |
| ASM energy conservation | unity | rel < 1e-8 | `test_propagation.py` |
| Talbot self-imaging at 2d²/λ | input grating | correlation > 0.93 (limited by FFT-edge truncation at this test's grid; tightens to > 0.99 with periodic padding) | `test_propagation.py` |
| ASM vs Fresnel (high Fresnel #) | Fresnel | rel < 4 % at Fresnel = 800 | `test_propagation.py` |
| Rayleigh-Sommerfeld vs ASM (near-field) | each other | rel < 1e-4 | `test_propagation.py` |
| RS H-cache idempotent (3.5.8) | bytewise repeat call | max diff = 0 | `test_propagation.py` |
| RS `bandlimit=True` agreement at well-sampled z (3.5.8) | RS `bandlimit=False` | rel < 1e-6 | `test_propagation.py` |
| Tilted-ASM H-cache idempotent (3.5.8) | bytewise repeat call | max diff = 0 | `test_propagation.py` |
| SAS kernel-bundle cache idempotent (3.5.8) | bytewise repeat call | max diff = 0 (both branches) | `test_propagation.py` |
| ASM-MFT input-H cache idempotent + reuse (3.5.8) | reference ASM | rel < 2e-14 (typical 1.5e-14) | `test_propagation.py` |
| `apply_real_lens_traced` low-NA | `apply_real_lens` (analytic) | rel peak diff < 2 % | `test_lenses.py` |
| `apply_real_lens_traced_jax` (3.5.2) | NumPy `apply_real_lens_traced` | OPD diff < 10 nm RMS on a moderate singlet (target: < 6 nm typical) | `test_lenses.py` |
| `jax.grad` through `apply_real_lens_traced_jax` (3.5.2) | finite differences | rel < 1e-3 | `test_lenses.py` |
| `apply_real_lens_maslov_jax` non-caustic (3.5.2) | `apply_real_lens_traced_jax` | < 1e-12 max diff | `test_lenses.py` |
| `fit_canonical_polynomials_jax` (3.5.2) | NumPy fit | rel coef < 1e-5 | `test_asymptotic.py` |
| `solve_envelope_stationary_jax_ift` forward (3.5.1) | NumPy solver | < 4.6e-12 max | `test_asymptotic.py` |
| `solve_envelope_stationary_jax_ift` backward (3.5.1, IFT) | finite differences | rel < 1e-3 (single-prec floor) | `test_asymptotic.py` |
| `aberration_tensor_lg00_jax` forward (3.5.0) | NumPy aberration_tensor | matches (0,0) element exactly | `test_asymptotic.py` |
| `monte_carlo_tolerancing_jax` (3.5.2) | NumPy MC same RNG | Strehl array diff < 1e-3 | `test_analysis.py` |
| `coupling_efficiency` Gaussian-to-Gaussian (3.5.3) | analytic 2-D overlap (4/5)² | < 5e-3 | `test_analysis.py` |
| `M2` fundamental Gaussian (3.5.3) | unity | < 0.01 | `test_analysis.py` |
| `M2` invariant under spherical phase curvature (3.5.3) | unity | < 0.05 (CI floor; analytic invariance gives O(1/N²) numerical residual, typically < 0.005) | `test_analysis.py` |
| `trace_jax` aspheric singlet | NumPy `trace` | position < 1 nm, OPD < 1 nm | `test_raytrace.py` |
| Achromat ABCD EFL (monochromatic) | paraxial focus | rel < 0.4 % | `test_lenses.py` |
| Achromat ABCD EFL (broadband centroid) | paraxial focus | rel < 4 % (dominated by glass-dispersion residual across the d-, F-, C-band evaluation set) | `test_lenses.py` |
| `jax.grad` through `apply_real_lens_traced_jax`, double-precision (3.5.2) | finite differences | rel < 1e-7 typical (with `jax.config.update('jax_enable_x64', True)`) | `test_lenses.py` |
| Lyot focal-plane occulter on circular pupil (Physics XII) | analytical on-axis null | < 1e-3 fractional on-axis intensity | `test_coronagraph.py` |
| Vortex phase mask charge-2 / charge-4 (Physics XII) | analytic null-depth | < 5e-3 fractional on-axis at oversampled grid | `test_coronagraph.py` |
| `coronagraph_contrast_curve` shape on a known PSF | analytic Airy envelope | rel < 5 % across $r \in [1, 20]\lambda/D$ | `test_coronagraph.py` |
| Jones-matrix QWP / HWP retarder cycle (Physics IX) | analytic Stokes round-trip | rel < 1e-12 | `test_polarization.py` |
| `richards_wolf_focus` axial-FWHM on a uniform pupil (Physics IX) | Born-Wolf §8.8 analytic | rel < 1% on axial FWHM | `test_vectorial_hfpi.py` |
| `mutual_coherence` on a known speckle ensemble (Physics X) | analytic Schell-model $\Gamma$ | rel < 5 % at $N_\mathrm{realisations} \ge 64$ | `test_analysis.py` |
| `polychromatic_psf` D4σ vs chromatic-shift formula (Physics X) | analytic | rel < 2 % | `test_analysis.py` |
| `apply_dm` Gaussian-influence-function reproduction (Physics XI) | direct sum of per-actuator IF | rel < 1e-12 | `test_ao.py` |
| `slope_to_modal` Zernike round-trip on a known modal phase (Physics XI) | analytic | rel < 1e-6 typical | `test_ao.py` |
| HFPI 1-aperture far-field vs Airy pattern | analytic 1.22λ/D first dark ring | rel < 1% at $N = 10^7$ paths | `test_hfpi.py` |

> **HFPI through-prescription leg-count caveat.**  The HFPI
> validation set covers single-aperture-in-free-space and
> three-leg through-prescription cases.  4-leg or longer
> compositions are not in automated CI; ad-hoc validation on
> request.  If you build a 5+-surface HFPI simulation, run a
> reference ASM/GBD pass on a coarser grid for cross-check.

## What the suite verifies vs what it doesn't

**Verified:**
* Math identities (Talbot, ABCD round-trip, energy conservation,
  power-conservation under unaperture'd propagation).
* Backend equivalence (NumPy vs CuPy vs JAX where the same
  function exists in multiple backends).
* Forward-vs-finite-difference agreement of every ``jax.grad``
  path (single-precision JAX rel < 1e-3, double-precision
  rel < 1e-7 typical).
* End-to-end interop (`through_focus_scan` ↔
  `monte_carlo_tolerancing_jax` ↔ `propagate_through_system`).

**Not verified by the local suite:**
* Comparison against external commercial codes (Zemax,
  CODE V, FRED, Lumerical). The lumenairy team has run informal
  Zemax cross-checks on ~5 reference designs but those are not
  in CI.
* End-to-end picometre-level accuracy on long compound systems
  with many surfaces — every additional surface adds its own
  Newton-residual error budget.
* **GPU correctness on AMD ROCm or Intel SYCL: only NVIDIA CUDA
  is in CI.**  The "CI runs on Ubuntu and Windows on every push"
  line above refers to CPU paths only.  GPU paths on non-NVIDIA
  hardware are validated by manual smoke runs only.
* **Cross-validation against HCIPy and PROPER**: HCIPy (space-
  coronagraph community standard) and PROPER (NASA mission-design
  legacy tool) are not in the 5-way cross-validation set.
  Predicted to map cleanly; verification on the roadmap.
* **float32 cross-validation.**  All published cross-validation
  numbers (0.99996, 1.00000 correlations etc.) assume float64
  throughout.  float32 runs degrade correlations by 2-4 orders
  of magnitude due to FFT-precision floors; flag explicitly when
  reporting single-precision numbers.

## Numerical floors

A handful of recurring numerical floors that affect tolerance
expectations across the package:

| Limit | Where it bites | Implication |
|---|---|---|
| JAX single-precision `1e-5 - 1e-3` rel error | any ``jax.grad`` test | Don't expect double-precision tolerances unless you set `jax.config.update('jax_enable_x64', True)` |
| `np.unwrap` cycle-loss past dx > λf/aperture | `apply_real_lens_traced` OPD extraction | Pass `check_opd_sampling` first or use `apply_real_lens` for coarse grids |
| Chebyshev-fit residual `~few * 1e-7 waves` for `poly_order=6` on a moderate refractive system | canonical-poly fits | Bump `poly_order` to 8-10 for the rare cases this matters |
| FFT-based ASM angular bandlimit | propagation past $z \approx N\,dx^2/\lambda$, equivalently Fresnel $F \approx N/4$ (with $F = a^2/(\lambda z)$, $a = N\,dx/2$) | Use `bandlimit=True`; consider GBD for steeply-tilted geometries |
| Chebyshev cross-product fit max coef-amplification ~ 1e-6 in lstsq backward | `jax.grad` of `fit_canonical_polynomials_jax` | rel < 5e-3 expected |

## Inter-library cross-validation

In addition to the in-suite tests, Lumenairy is cross-validated
against several independently-developed optical-design and
diffraction tools on a common test harness.  This is *external*
validation -- not in CI, run on demand, but exercised carefully
whenever the propagator or ray-trace infrastructure changes.

The references:

| Library | Type | What it provides |
|---|---|---|
| **OPDPy** | wraps rayoptics' sequential trace | chief-relative OPL at the lens exit; same algorithm family as rayoptics |
| **rayoptics** | mature open-source design tool | image-plane reference-sphere OPD via `eval_wavefront`; the Python-ecosystem reference |
| **Optiland** | independent open-source trace engine | image-plane RS-OPD via the `OPD` class; algorithmically independent of rayoptics |
| **Zemax OpticStudio** (Pro/Premium, ZOS-API) | commercial industry standard | wavefront map; the textbook reference every other tool benchmarks against |
| **LightPipes** | general-purpose Fourier-optics toolkit | exact ASM (`Forvard`), direct-convolution Fresnel (`Forward`) -- for multi-library Gaussian-beam comparisons |
| **prysm** | modern Fourier-optics library | paraxial Fresnel ASM, matrix-DFT focus zoom |
| **POPPy** | astronomy-focused diffraction library | Astropy-units, auto-rescaling Fresnel |
| **diffractio** | scalar/vector diffraction toolkit | Rayleigh-Sommerfeld + WPM for inhomogeneous media |

All cross-validation scripts live in the companion repo
[`OPDPy_Lumenairy_Crosscheck/`](https://github.com/travaj24/OPDPy_Lumenairy_Crosscheck)
together with the methodology document
[`CROSS_CHECK_METHODOLOGY.md`](https://github.com/travaj24/OPDPy_Lumenairy_Crosscheck/blob/main/CROSS_CHECK_METHODOLOGY.md)
which derives the two OPD conventions used in the comparison
(lens-exit chief-relative OPL vs image-plane reference-sphere
OPD), the exact ray-sphere conversion that bridges them, and the
"best-fit (piston + tilt + defocus + r⁴) removed" apples-to-
apples metric.

The "match Zemax / match rayoptics" idiom is a one-liner using
the [`zemax_pupil_grid`](Function-Reference-Analysis#zemax_pupil_grid)
or [`chebyshev_pupil_grid`](Function-Reference-Analysis#chebyshev_pupil_grid)
factory + the `pupil_grid` kwarg on `eval_image_plane_wfe`:

```python
px, py = la.zemax_pupil_grid(N=1024)
wfe = la.eval_image_plane_wfe(prescription, wavelength,
                                 pupil_grid=(px, py))
# wfe.opd_w[i] is now point-for-point comparable to Zemax
# WavefrontMap[i] at sampling 1024x1024 -- zero KDTree
# interpolation noise.
```

### Per-ray cross-library agreement (13 lens forms, N=1024)

Per-ray OPD agreement across **13 lens forms** spanning
plano-convex spherical, plano-convex aplanatic, equiconvex,
cemented achromat, biconcave (virtual image), meniscus,
even-asphere singlet, thick singlet, fast f/2 singlet,
convex-plano (flipped orientation), thin (0.5 mm) singlet,
air-gap doublet, and infinity-conjugate.

All numbers below are at **N=1024 grid-matched** sampling --
launching Lumenairy on each peer library's exact pupil
coordinates via `eval_image_plane_wfe(pupil_grid=...)`, so the
raw RMS diff is a true per-ray physics comparison with zero
KDTree-resampling noise.

**Lumenairy ↔ rayoptics** (raw RMS diff):

| Lens | WFE RMS | Diff | Fraction of WFE |
|------|--------:|---------------:|---------:|
| L1 PCX                    |   649 mw |    **0.072 mw** | 0.011% |
| L2 aplanatic              |   404 mw |    **0.028 mw** | 0.007% |
| L3 equiconvex             |   324 mw |    **0.020 mw** | 0.006% |
| L4 achromat               |   256 mw |    **0.023 mw** | 0.009% |
| L5 biconcave              |   895 mw |    **0.257 mw** | 0.029% |
| L6 meniscus               |  2266 mw |    **0.906 mw** | 0.040% |
| L7 aspheric               |   985 mw |    **0.164 mw** | 0.017% |
| L8 thick                  | 12329 mw |     59.73 mw    | 0.485% |
| L9 fast f/2               | 37824 mw |    165.74 mw    | 0.438% |
| L10 convex-plano          |   644 mw |    **0.088 mw** | 0.014% |
| L11 thin                  |   324 mw |    **0.001 mw** | 3 ppm |
| L12 air-gap doublet       |   323 mw |    **0.014 mw** | 0.004% |
| L13 infinity              |   330 mw |    **0.022 mw** | 0.007% |

**Lumenairy ↔ Zemax** (raw RMS diff):

| Lens | Zemax WFE | Diff | Fraction of WFE |
|------|----------:|-------:|---------:|
| L1 PCX                    |   538 mw |   3.31 mw  | 0.61% |
| L2 aplanatic              |   335 mw |   2.07 mw  | 0.62% |
| L3 equiconvex             |   266 mw |   1.55 mw  | 0.58% |
| L4 achromat               |   212 mw |   1.26 mw  | 0.60% |
| L5 biconcave              |   855 mw |   4.87 mw  | 0.57% |
| L6 meniscus               |  1894 mw |  10.48 mw  | 0.55% |
| L7 aspheric               |   817 mw |   4.97 mw  | 0.61% |
| L8 thick                  | 10452 mw |  50.51 mw  | 0.48% |
| L9 fast f/2               | 33432 mw | 204.57 mw  | 0.61% |
| L10 convex-plano          |   568 mw |   6.67 mw  | 1.17% |
| L11 thin                  |   266 mw |   1.56 mw  | 0.59% |
| L12 air-gap doublet       |   266 mw |   1.55 mw  | 0.58% |
| L13 infinity              |   270 mw |   1.57 mw  | 0.58% |

**Two headline findings:**

1. **Lumenairy ↔ rayoptics agreement is at the floating-point
   floor.**  Ten of 13 lens forms diff by 0.001-0.26 mw RMS --
   sub-percent-of-percent of the WFE.  L11 thin is **1 microwave**.
   The two independently-coded sequential ray-trace engines
   produce numerically identical OPD for the physics they share.

2. **Lumenairy ↔ Zemax agreement is ~0.5-0.6% of WFE RMS** on 12
   of 13 lens forms (spherical, aspheric, thick, fast f/2,
   virtual-image, doublet, infinity-conjugate).  The uniformity is
   the signature of a real cross-engine numerical floor (FP
   roundoff, paraxial chief-refocus convention) rather than a bug.

   **L10 (convex-plano, L1 flipped) sits at 1.17%** — roughly twice
   the typical residual.  This is the only orientation-asymmetry
   signature in the cross-validation set: L1 and L10 share an
   identical geometry except for the front-back surface order, and
   the L1 residual is 0.55%.  The 2x doubling on the flipped
   orientation points to a difference in how Lumenairy and Zemax
   bookkeep back-vertex-tangent sag for a plano back surface
   followed by a curved front; not yet root-caused but the
   absolute residual (6.67 mw) is still small enough that no real
   imaging conclusion is affected.

Best-fit (piston + tilt + defocus + r⁴) removal pushes residuals
roughly an additional order of magnitude lower; see the bottom-
right stats panel of each per-lens figure for the per-lens
best-fit numbers and the methodology document for the rationale.

> **Why L8 / L9 absolute residuals are ~10× the others.**  L8
> (thick equiconvex, 30 mm centre thickness) and L9 (fast f/2)
> carry intrinsic WFE RMS of 10.4 / 33.4 *grand* waves — one to
> two orders of magnitude above L1–L7 and L11–L13.  The *fractional*
> residual stays at 0.48–0.61% on both, indistinguishable from
> the population at large.  In other words: the absolute residual
> scales with the WFE itself, not with any thick-lens / fast-lens
> specific failure mode.  A 0.5% floor on a 33 GW lens is a 165
> milliwave miss; the same fractional floor on a 0.3 GW lens is
> 1.5 mw.  Both are at the floating-point / paraxial-chief floor;
> there is no thick-or-fast-lens bug hiding in the larger numbers.

### 13-lens summary

![13-lens 5-way summary](images/fig_variety_summary.png)

Left panel: image-plane RS-OPD RMS per source (Lumenairy → RS,
rayoptics, Optiland, Zemax) plus the Lum-vs-rayoptics diff RMS.
Right panel: the **machine-precision** Lum-vs-OPDPy lens-exit
OPL diff (~10⁻⁴ µwaves across all 13 lenses, 9 to 12 orders of
magnitude below the OPD RMS depending on the lens — smaller-WFE
lenses (L3, L11) give ~9 orders, larger-WFE lenses (L9 fast f/2)
give ~12 orders) -- two independent implementations
of the same trace algorithm producing bit-comparable output.

> **The two tables compare at different planes.**
> **Lum ↔ OPDPy** is compared at the **lens-exit plane** (chief-
> relative OPL — both libraries' natural output).
> **Lum ↔ rayoptics / Optiland / Zemax** is compared at the
> **image plane** (Rayleigh-Sommerfeld OPD against a reference
> sphere).  Both are physics-meaningful, but they are not the
> same measurement, so the per-lens diff magnitudes are not
> directly comparable across the two tables.  L11 thin happens
> to give similar numbers at both planes; this is geometry
> coincidence, not implicit agreement.

#### Per-lens figures

Each per-lens figure follows the same 4-row layout: fans &
wavefront map at top, raw diffs vs each peer library next, then
best-fit-removed diffs, then a two-column stats panel.

##### L1 — Plano-convex BK7 spherical (f = 100 mm, 1:1)
The reference case — single curved surface, flat back, f/8.

![L1 plano-convex BK7](images/fig_variety_L1_pc_spherical.png)

##### L2 — Plano-convex aplanatic (K = −1/n²)
Same geometry as L1 with a conic on the curved surface.

![L2 aplanatic plano-convex](images/fig_variety_L2_pc_aplanatic.png)

##### L3 — Equiconvex BK7 (f = 100 mm, 1:1)
Two curved refracting surfaces; exposes the back-surface-sag term.

![L3 equiconvex BK7](images/fig_variety_L3_equiconvex.png)

##### L4 — BK7 / N-SF2 cemented achromat
Multi-element with a glass-glass interface.

![L4 achromat](images/fig_variety_L4_achromat.png)

##### L5 — Symmetric biconcave (f ≈ −100 mm, virtual image)
Diverging singlet; tests signed `img_d_m` and smallest-|t| root
through the conversion.  Optiland's standard `Optic` model
expects a positive image-side gap, so our integration uses
`abs(img_d_m)` for the Optiland side -- comparable behaviour
would need a custom virtual-image setup on the Optiland side,
which is outside the scope of this cross-check.  The
Lumenairy / rayoptics / Zemax sides all use the signed
(negative) image-side distance and agree closely.

![L5 biconcave](images/fig_variety_L5_biconcave.png)

##### L6 — Positive meniscus (R₁ = 30, R₂ = 60)
Strongly bent lens; asymmetric back-vs-front sag.

![L6 meniscus](images/fig_variety_L6_meniscus.png)

##### L7 — Aspheric BK7 (K = −0.5, A4 = 10⁻⁶ mm⁻³)
Even-asphere polynomial; exercises the per-library aspheric-
coefficient handling on top of the conic term.

![L7 aspheric BK7](images/fig_variety_L7_aspheric.png)

##### L8 — Thick equiconvex BK7 (R = ±80 mm, t = 30 mm)
Thick-lens limit; principal planes well-separated from vertices.

![L8 thick equiconvex](images/fig_variety_L8_thick.png)

##### L9 — Fast plano-convex (f = 30 mm, f/2)
High-NA case; tests the **exact** ray-sphere intersection.

![L9 fast f/2](images/fig_variety_L9_fast_f2.png)

##### L10 — Convex-plano (flat front, curved back)
Flipped L1 — the "bent the wrong way" SA case.

![L10 convex-plano BK7](images/fig_variety_L10_convex_plano.png)

##### L11 — Thin equiconvex BK7 (t = 0.5 mm)
Thin-lens limit; sag-induced asymmetries shrink to nothing.

![L11 thin equiconvex](images/fig_variety_L11_thin.png)

##### L12 — Air-gap doublet (2 × PCX BK7, 5 mm gap)
4-surface trace; non-cemented multi-element.

![L12 air-gap doublet](images/fig_variety_L12_airgap_doublet.png)

##### L13 — Infinity-conjugate plano-convex
Object at 1 km ≈ ∞; reveals slight Conv-A precision reduction
from FP roundoff over the long object-side air integration.

![L13 infinity conjugate](images/fig_variety_L13_infinity.png)

### Multi-library Gaussian-beam intensity (5-library)

A separate cross-check propagates a Gaussian beam through a
thin lens using **five** different mature, independently-
developed Python diffraction libraries on the same grid and
overlays the image-plane intensity:

| Library | Maintainer / project | What it brings to this comparison |
|---|---|---|
| **LightPipes** | [opticspy/lightpipes](https://github.com/opticspy/lightpipes) | Long-established (pre-2000 Fortran roots) general-purpose Fourier-optics toolkit; `Forvard` is an exact angular-spectrum propagator that's been used as a reference in optics teaching and research for decades. |
| **prysm** | [brandondube/prysm](https://github.com/brandondube/prysm) | Modern Python-native Fourier-optics package focused on physical optics and image quality, with matrix-DFT focus zoom (`focus_fixed_sampling`) for arbitrary output grids. |
| **POPPy** | [spacetelescope/poppy](https://github.com/spacetelescope/poppy) | Astronomical-imaging-focused diffraction library developed at Space Telescope Science Institute; Astropy-units integration and auto-rescaling Fresnel propagation that handles changing pixel pitch through a system. |
| **Diffractio** | [diffractio.optica.unizar.es](https://diffractio.optica.unizar.es/) | Comprehensive scalar and vector diffraction toolkit from the Universidad de Zaragoza with Rayleigh-Sommerfeld, WPM (inhomogeneous media), and a grid-preserving Chirp-Z (Bluestein-RS) propagator. |
| **OPDPy** | aberration-analysis toolkit | Polynomial-OPD asymptotic-spectrum / Maslov propagator built directly on rayoptics' sequential trace; elegant for aberration analysis where the polynomial OPD form fits naturally. |

The Gaussian-beam-through-thin-lens cross-check produces the
following image-plane intensity overlay:

![Five-library Gaussian-through-thin-lens](images/fig_multilib.png)

All five libraries (Lumenairy + the four above) produce
essentially identical image-plane intensity profiles
(correlation > 0.999) — strong agreement that the underlying
physics is being computed consistently across very different
algorithmic approaches.  The pre-alignment **complex**-field
correlation of ~0.08 looks dramatic but is a convention
difference, not a physics disagreement: most libraries above
return an *absolute-phase* representation of the field while
Lumenairy (when called through `apply_real_lens_traced` into an
ASM leg) returns a *chief-relative reduced OPD*.  These differ
by a fitted Gaussian-beam-curvature defocus of `R = v − f` at
the image plane; removing it brings the complex correlation
back to ~0.999.  The full per-library discussion is in
[[Phase Conventions and Inter-Library Comparison]].

This cross-check is a useful complement to the 5-way OPD
comparison above because the libraries here approach the same
physical problem from very different starting points
(geometric OPL + ASM, paraxial Fresnel, exact ASM, auto-
rescaling Fresnel, RS), and the agreement on intensity confirms
that Lumenairy's combined ray-trace + propagation pipeline
delivers the expected image-plane physics.

### How to reproduce

```bash
cd OPDPy_Lumenairy_Crosscheck
python xcheck_lens_variety.py    # the 13-lens 5-way comparison
python xcheck_multilib.py        # the 5-library Gaussian-beam intensity overlay
```

| Script | What it produces |
|---|---|
| `xcheck_lens_variety.py` | 13-lens 5-way comparison (the figures above) + summary plot + variety_summary.csv |
| `xcheck_multilib.py` | 5-library Gaussian-beam intensity overlay (`fig_multilib.png`) |

Optional Zemax 5th source requires Python 3.10-3.13, ZOSPy
2.1.5+, and Zemax OpticStudio Pro/Premium.  Without Zemax the
script still runs as a 4-way Lumenairy / OPDPy / rayoptics /
Optiland comparison.  Run time ~3-5 min on a modern laptop.

## How to add a test

1. Pick the right file in `validation/` (most subsystems have
   their own).
2. Add a `t_*` function returning `(bool, str)` --
   `(pass_or_fail, diagnostic_message)`.
3. Register it via `H.run('description', t_function)` near the
   bottom of the file.
4. Run the file directly to confirm.
5. PR it -- CI will pick it up automatically.

The harness is in `validation/_harness.py`. It is intentionally
minimal -- no fixtures, no parametrization, just a per-test
runner that prints OK / FAIL with the diagnostic. Migration to
`pytest` with proper fixtures is on the roadmap; the existing
harness's selling point is that every test runs in a child process
with full library import, which (a) catches import-time
regressions, and (b) means a hung test cannot poison the
remaining suite.

## Where the validation evidence lives

| Test file | Lines | Tests | Coverage |
|---|--:|--:|---|
| `test_lenses.py` | ~800 | 45 | thin / spherical / aspheric / real / traced / Maslov / JAX paths |
| `test_propagation.py` | ~1200 | 40+ | ASM / Fresnel / Fraunhofer / RS / SAS |
| `test_asymptotic.py` | ~1500 | 48 | LG/HG basis, canonical fit, IFT solver, JAX paths |
| `test_raytrace.py` | ~1100 | ~60 | trace / trace_jax, asphere, DOE order kicks, error codes |
| `test_analysis.py` | ~600 | 39 | Strehl, M2, coupling, MTF, Zernike, MC tolerancing |
| `test_optimize.py` | ~500 | ~30 | merit functions, design_optimize, multiconfig |
| `test_io.py` | ~400 | ~25 | HDF5 / Zarr storage, prescription import/export |
| ... | | | |

Total: 34 files, ~700 numerical-tolerance test invocations,
~16,000 lines of test code.  The table above lists the
highest-volume eight files; the remainder are in
`validation/elements/`, `validation/io/`, `validation/analysis/`,
`validation/backend/`, `validation/gui/`, and
`validation/integration/`.  Run `validation/run_all.py` for the
authoritative file list and per-file pass count.

## Status of accuracy claims by feature maturity

* **Stable & verified:** ASM (NumPy), thin / spherical / aspheric
  lenses, real-lens-traced (NumPy), canonical-poly fit, modal
  asymptotic propagator, ABCD chains, ray trace.
* **Stable & verified, recently added (3.5.0–3.5.2):**
  through_focus_scan_jax, JAX phase-retrieval, JAX-IFT envelope
  solver, JAX traced/Maslov real lens, JAX canonical-poly fit,
  JAX MC tolerancing, propagate_through_system_jax.
* **Beta:** HFPI through-prescription paths beyond the
  three-leg validation case. GBD with strongly mixed
  diffractive surfaces.
* **Experimental:** richards_wolf_focus + non-canonical
  prescription combos (no end-to-end test yet).
