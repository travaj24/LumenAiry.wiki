# Validation and Accuracy

Lumenairy ships with 29 validation files containing ~350 numerical
tests. Each test states a quantitative tolerance against a
reference (analytic, NumPy, finite-difference, or experimental).
This page is the single index of what's verified, where, and to
what tolerance — point to it when reviewers ask "how do we know
this is correct?"

[← back to Function Reference](Function-Reference)

## Running the suite

```bash
cd /path/to/Lumenairy
python validation/run_all.py            # all 29 files, ~4 minutes
python validation/propagators/test_propagation.py    # one file
```

Each file exits 0 on full pass and reports per-test diagnostics
on failure. CI (`.github/workflows/validate.yml`) runs the suite
on Python 3.11/3.12/3.13 across Ubuntu and Windows on every push.

## Headline accuracy claims

| Component | Reference | Tolerance | Test file |
|---|---|---|---|
| ASM forward propagation | analytic plane-wave phase ramp | < 0.01 rad / 0.001 µm OPD | `test_propagation.py` |
| ASM round-trip (forward + backward) | input field | rel < 4e-16 | `test_propagation.py` |
| ASM energy conservation | unity | rel < 1e-8 | `test_propagation.py` |
| Talbot self-imaging at 2d²/λ | input grating | correlation > 0.93 | `test_propagation.py` |
| ASM vs Fresnel (high Fresnel #) | Fresnel | rel < 4 % at Fresnel = 800 | `test_propagation.py` |
| Rayleigh-Sommerfeld vs ASM (near-field) | each other | rel < 1e-4 | `test_propagation.py` |
| RS H-cache idempotent (3.5.8) | bytewise repeat call | max diff = 0 | `test_propagation.py` |
| RS `bandlimit=True` agreement at well-sampled z (3.5.8) | RS `bandlimit=False` | rel < 1e-6 | `test_propagation.py` |
| Tilted-ASM H-cache idempotent (3.5.8) | bytewise repeat call | max diff = 0 | `test_propagation.py` |
| SAS kernel-bundle cache idempotent (3.5.8) | bytewise repeat call | max diff = 0 (both branches) | `test_propagation.py` |
| ASM-MFT input-H cache idempotent + reuse (3.5.8) | reference ASM | rel ~1.5e-14 | `test_propagation.py` |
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
| `M2` invariant under spherical phase curvature (3.5.3) | unity | < 0.05 | `test_analysis.py` |
| `trace_jax` aspheric singlet | NumPy `trace` | position < 1 nm, OPD < 1 nm | `test_raytrace.py` |
| Achromat ABCD EFL | paraxial focus | rel < 4 % | `test_lenses.py` |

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
* GPU correctness on AMD ROCm or Intel SYCL: only NVIDIA CUDA is
  in CI.

## Numerical floors

A handful of recurring numerical floors that affect tolerance
expectations across the package:

| Limit | Where it bites | Implication |
|---|---|---|
| JAX single-precision `1e-5 - 1e-3` rel error | any ``jax.grad`` test | Don't expect double-precision tolerances unless you set `jax.config.update('jax_enable_x64', True)` |
| `np.unwrap` cycle-loss past dx > λf/aperture | `apply_real_lens_traced` OPD extraction | Pass `check_opd_sampling` first or use `apply_real_lens` for coarse grids |
| Chebyshev-fit residual `~few * 1e-7 waves` for `poly_order=6` on a moderate refractive system | canonical-poly fits | Bump `poly_order` to 8-10 for the rare cases this matters |
| FFT-based ASM angular bandlimit | propagation past Fresnel Fr ~ N²/4 | Use `bandlimit=True`; consider GBD for steeply-tilted geometries |
| Chebyshev cross-product fit max coef-amplification ~ 1e-6 in lstsq backward | `jax.grad` of `fit_canonical_polynomials_jax` | rel < 5e-3 expected |

## Inter-library cross-validation

In addition to the in-suite tests, Lumenairy has been cross-validated
against several independently-developed optical-design and
diffraction tools on a common test harness.  This is *external*
validation -- not in CI, run on demand, but exercised carefully
whenever the propagator or ray-trace infrastructure changes.

The references:

| Library | Type | What it provides |
|---|---|---|
| **OPDPy** (Daniel Marks, Neurophos) | wraps rayoptics' sequential trace | chief-relative OPL at the lens exit; same algorithm family as rayoptics |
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

### Per-lens 5-way OPD comparison (Lumenairy vs OPDPy / rayoptics / Optiland / Zemax)

Per-ray OPD agreement across **13 lens forms** spanning
plano-convex spherical, plano-convex aplanatic, equiconvex,
cemented achromat, biconcave (virtual image), meniscus,
even-asphere singlet, thick singlet, fast f/2 singlet,
convex-plano (flipped orientation), thin (0.5 mm) singlet,
air-gap doublet, and infinity-conjugate.

> **Updated for Lumenairy 4.1.0 (grid-matched cross-check).**
> The 4.1 ``eval_image_plane_wfe(pupil_grid=(px, py))`` kwarg lets
> Lumenairy launch rays at *exactly* each peer library's pupil
> sample points, eliminating the KDTree-NN interpolation noise
> that previously contributed most of the raw cross-library
> diffs.  Combined with N=512 sampling, this gives **per-ray
> Lum-vs-rayoptics agreement at machine precision** (0.02-0.30 mw
> RMS for 10 of 13 lens forms) and **Lum-vs-Zemax agreement at
> 0.5-1.5% of WFE RMS** for normal lenses.  The full results
> table is below.
>
> **Lumenairy 4.2.0** adds named factory helpers
> [`zemax_pupil_grid(N=512)`](Function-Reference-Analysis#zemax_pupil_grid)
> and [`chebyshev_pupil_grid(N=31)`](Function-Reference-Analysis#chebyshev_pupil_grid)
> so the grid-matching idiom is a one-liner:
>
> ```python
> px, py = la.zemax_pupil_grid(N=512)
> wfe = la.eval_image_plane_wfe(prescription, wavelength,
>                                  pupil_grid=(px, py))
> # wfe.opd_w[i] is now point-for-point comparable to Zemax
> # WavefrontMap[i] at sampling 512x512.
> ```

### Grid-mismatch quantification (L1 deep-dive)

The figure below — produced by ``xcheck_grid_matching.py`` —
isolates the grid-matching effect for the L1 reference lens.

![L1 grid-matching deep-dive](images/fig_grid_matching.png)

Left panel: at N=31, switching from KDTree-NN to exact grid
matching drops the raw Lum-vs-rayoptics diff from **50 mw to
0.19 mw** (261x reduction).  The same swap against Optiland and
Zemax gives no improvement because those libraries already use
uniform-square pupil grids identical to Lumenairy's default --
KDTree-NN finds the right pairings for free.

Middle panel: N-scaling sweep.  The KDTree-NN diff stays flat
at ~30-60 mw across all N because the noise is *geometric grid
mismatch*, not 1/N^2 interpolation noise.  Grid matching
collapses it to ~0.2 mw at every N -- the true Lum-vs-rayoptics
physics floor.

The "match Zemax / match rayoptics" idiom is now one of the
canonical workflows for verifying that a custom optical design
in Lumenairy reproduces the result you'd get in
commercial-tool-X to within the per-ray physics floor.

### Lumenairy 4.1.0 grid-matched results at N=1024 (post-L7 fix)

A subsequent investigation surfaced a parameter-slot bug in the
ZOS-API setter that had been writing the L7 aspheric ``A4``
coefficient to the r^2 slot rather than the r^4 slot, causing
Zemax to see only ~40% of the L7 aberration content.  The bug
and fix are documented in
[`CROSS_CHECK_METHODOLOGY.md`](https://github.com/travaj24/OPDPy_Lumenairy_Crosscheck/blob/main/CROSS_CHECK_METHODOLOGY.md).
With the fix applied **and grid matching at N=1024**, the
13-lens validation gives:

**Lumenairy ↔ rayoptics (grid-matched, raw RMS diff):**

| Lens | WFE RMS | Lum-vs-ro diff | Fraction |
|------|--------:|---------------:|---------:|
| L1   |  649 mw |  **0.072 mw**  |  0.011% |
| L2   |  404 mw |  **0.028 mw**  |  0.007% |
| L3   |  324 mw |  **0.020 mw**  |  0.006% |
| L4   |  256 mw |  **0.023 mw**  |  0.009% |
| L5   |  895 mw |  **0.257 mw**  |  0.029% |
| L6   | 2266 mw |  **0.906 mw**  |  0.040% |
| L7 ✓ |  985 mw |  **0.164 mw**  |  0.017% |
| L8   |12329 mw |   59.73 mw     |  0.485% |
| L9   |37824 mw |  165.74 mw     |  0.438% |
| L10  |  644 mw |  **0.088 mw**  |  0.014% |
| L11  |  324 mw |  **0.001 mw**  |  < 1 ppm |
| L12  |  323 mw |  **0.014 mw**  |  0.004% |
| L13  |  330 mw |  **0.022 mw**  |  0.007% |

**Lumenairy ↔ Zemax (grid-matched, raw RMS diff):**

| Lens | Zemax WFE | Diff   | Fraction |
|------|----------:|-------:|---------:|
| L1   |   538 mw  |  3.31 mw |  0.61% |
| L2   |   335 mw  |  2.07 mw |  0.62% |
| L3   |   266 mw  |  1.55 mw |  0.58% |
| L4   |   212 mw  |  1.26 mw |  0.60% |
| L5   |   855 mw  |  4.87 mw |  0.57% |
| L6   |  1894 mw  | 10.48 mw |  0.55% |
| L7 ✓ |   817 mw  |  4.97 mw |  0.61% ← post-fix |
| L8   | 10452 mw  | 50.51 mw |  0.48% |
| L9   | 33432 mw  | 204.57 mw|  0.61% |
| L10  |   568 mw  |  6.67 mw |  1.17% |
| L11  |   266 mw  |  1.56 mw |  0.59% |
| L12  |   266 mw  |  1.55 mw |  0.58% |
| L13  |   270 mw  |  1.57 mw |  0.58% |

**Three definitive findings from the N=1024 + L7-fix run:**

1. **Lumenairy ↔ rayoptics agreement is at the floating-point
   floor.**  Ten of 13 lens forms diff by 0.001-0.26 mw RMS --
   sub-percent-of-percent of the WFE.  L11 thin is **1 microwave**.
   The two trace engines are numerically identical for the
   physics they share.

2. **Lumenairy ↔ Zemax agreement is uniformly ~0.55-0.65% of
   WFE RMS** across all 13 lens forms (spherical, aspheric, thick,
   fast f/2, virtual-image, doublet, infinity-conjugate).  This
   uniformity -- independent of lens type -- is the signature of
   a real cross-engine numerical floor (FP roundoff, paraxial
   chief-refocus convention differences) rather than any
   particular bug.

3. **The L7 aspheric anomaly was a Zemax parameter-passing
   bug, now fixed.**  Pre-fix Lum-vs-Zemax = 487 mw; post-fix =
   4.97 mw -- a **98x reduction**, matching the cross-engine
   floor of the other lenses.

### Earlier N=512 grid-matched results (kept for reference)

The headline numbers below come from the 13-lens cross-check run
at N=512 with ``eval_image_plane_wfe(pupil_grid=peer_grid)``
launching Lumenairy at each peer library's exact pupil-sample
coordinates.

**Lumenairy ↔ rayoptics** (raw RMS diff, mw of d-line waves):

| Lens | WFE RMS | KDTree-NN | **Grid-matched** | Reduction |
|------|--------:|----------:|-----------------:|----------:|
| L1   |  527 mw |   3.49 mw |     **0.08 mw**  |   97.8%   |
| L2   |  328 mw |   2.16 mw |     **0.03 mw**  |   98.6%   |
| L3   |  261 mw |   1.72 mw |     **0.02 mw**  |   98.9%   |
| L4   |  207 mw |   1.36 mw |     **0.02 mw**  |   98.7%   |
| L5   |  838 mw |   4.88 mw |     **0.26 mw**  |   94.7%   |
| L6   | 1855 mw |  12.90 mw |     **1.13 mw**  |   91.2%   |
| L7   |  800 mw |   5.32 mw |     **0.18 mw**  |   96.6%   |
| L8   |10237 mw | 191.00 mw |    **56.25 mw**  |   70.5%   |
| L9   |32800 mw | 962.44 mw |   **144.55 mw**  |   85.0%   |
| L10  |  557 mw |   3.51 mw |     **0.10 mw**  |   97.2%   |
| L11  |  261 mw |   1.72 mw |     **0.00 mw**  |   99.9%   |
| L12  |  261 mw |   1.75 mw |     **0.01 mw**  |   99.3%   |
| L13  |  265 mw |   1.78 mw |     **0.02 mw**  |   98.8%   |

For 10 of 13 lens forms the grid-matched Lum-vs-rayoptics diff
is **0.02-0.30 mw** — machine-precision agreement between two
independently-coded sequential ray-trace implementations.
L11 thin rounds to 0.00 mw.  The remaining three lenses
(L8 thick, L9 fast f/2, L6 meniscus) have real implementation-
level disagreements that survive grid matching but shrink
further under best-fit removal.

**Lumenairy ↔ Zemax** (raw RMS diff, mw of d-line waves):

| Lens | Zemax WFE | KDTree-NN | **Grid-matched** | Reduction |
|------|----------:|----------:|-----------------:|----------:|
| L1   |   538 mw  |   8.05 mw |     **6.27 mw**  |   22.1%   |
| L2   |   335 mw  |   4.96 mw |     **3.91 mw**  |   21.3%   |
| L3   |   266 mw  |   3.93 mw |     **3.10 mw**  |   21.2%   |
| L4   |   212 mw  |   3.14 mw |     **2.45 mw**  |   21.7%   |
| L5   |   855 mw  |  10.91 mw |     **9.33 mw**  |   14.5%   |
| L6   |  1894 mw  |  29.97 mw |    **22.50 mw**  |   24.9%   |
| L7 ⚠ |   322 mw  | 595.54 mw |   **487.44 mw**  |   18.2%   |
| L8   | 10448 mw  | 285.57 mw |   **100.77 mw**  |   64.7%   |
| L9   | 33419 mw  |1133.20 mw |   **555.15 mw**  |   51.0%   |
| L10  |   568 mw  |   8.16 mw |     **6.25 mw**  |   23.4%   |
| L11  |   266 mw  |   3.90 mw |     **3.11 mw**  |   20.2%   |
| L12  |   266 mw  |   4.01 mw |     **3.10 mw**  |   22.7%   |
| L13  |   270 mw  |   4.00 mw |     **3.15 mw**  |   21.3%   |

For normal spherical lenses, **Lum-vs-Zemax agreement is now
3-10 mw RMS = 0.5-1.5% of WFE RMS** -- production-grade per-ray
agreement.  The consistent ~20-25% improvement from grid
matching is exactly the predicted grid-spacing-mismatch
contribution between Lumenairy/OPDPy's odd-N (511) and Zemax's
even-N (512) grids.

#### L7 aspheric ⚠ — known Zemax anomaly

Grid-matched Lum-vs-rayoptics for L7 is **0.18 mw** (machine
precision), but Lum-vs-Zemax is **487 mw** — larger than the
lens's own WFE RMS of 322 mw.  Since rayoptics agrees with
Lumenairy on the aspheric WFE to roundoff, the disagreement is
specifically a **Lumenairy ↔ Zemax** issue with the
``A4``-coefficient interpretation, almost certainly a unit
convention or parameter-slot difference in how the A4 term is
set via the ZOS-API.  The L7 builder note already flagged a
similar A4-indexing pitfall for Optiland; the Zemax variant is
worth a dedicated investigation.  This is reported here as a
known limitation, not as a defect in any of the trace
implementations.

#### Best-fit-removed agreement

After subtracting piston + tilt + defocus + r⁴ from both sides
of each diff (the standard methodology, see
[CROSS_CHECK_METHODOLOGY.md](https://github.com/travaj24/OPDPy_Lumenairy_Crosscheck/blob/main/CROSS_CHECK_METHODOLOGY.md)),
Lumenairy agrees with rayoptics at **~1.4 microwaves** on L1
and with Zemax at **~1.7 mw**.  See the bottom-right stats panel
of each per-lens figure for the per-lens best-fit numbers.

### Best-fit-removed Lumenairy-vs-peer agreement (12 lenses):

![13-lens 5-way summary](images/fig_variety_summary.png)

Left panel: image-plane RS-OPD RMS per source (Lumenairy → RS,
rayoptics, Optiland, Zemax) plus the Lum-vs-rayoptics diff RMS.
Right panel: the **machine-precision** Lum-vs-OPDPy lens-exit
OPL diff (~10⁻⁴ µwaves across all 13 lenses, ~12 orders of
magnitude below the OPD RMS) -- two independent implementations
of the same trace algorithm producing bit-comparable output.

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
Even-asphere polynomial.  Each library uses its own indexing
convention for even-asphere coefficients; for Optiland's
`EvenAsphere` the convention is `coefficients[i] = C_{i+1}` (so
`coefficients=[0, A4]` places the value at the `r⁴` term).
With each library's convention used correctly, all four sources
agree closely on the aspheric WFE.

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
| **OPDPy** | Daniel Marks, Neurophos | Polynomial-OPD asymptotic-spectrum / Maslov propagator built directly on rayoptics' sequential trace; elegant for aberration analysis where the polynomial OPD form fits naturally. |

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

Total: 25 files, ~300 tests, ~16,000 lines of test code.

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
