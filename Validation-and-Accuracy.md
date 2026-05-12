# Validation and Accuracy

Lumenairy ships with 25 validation files containing ~300 numerical
tests. Each test states a quantitative tolerance against a
reference (analytic, NumPy, finite-difference, or experimental).
This page is the single index of what's verified, where, and to
what tolerance — point to it when reviewers ask "how do we know
this is correct?"

[← back to Function Reference](Function-Reference)

## Running the suite

```bash
cd /path/to/Lumenairy
python validation/run_all.py            # all 25 files, ~3 minutes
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
against five excellent independently-developed propagation libraries on
a common optical-design test harness.  This is *external* validation --
not in CI, run on demand, but exercised carefully whenever the
propagator infrastructure changes.  Each of these libraries is a
mature and trusted reference in its own right, and the agreement we
see across them gives strong confidence in Lumenairy's results.

> **See the dedicated [[OPD Ray-Trace Validation]] page** for the
> per-lens 5-way comparison figures (Lumenairy vs OPDPy, rayoptics,
> Optiland, and **Zemax OpticStudio** via the ZOS-API) across 13
> lens forms -- the most comprehensive cross-check in the repo.

The libraries:

| Library | Approach |
|---|---|
| **OPDPy** (Daniel Marks, Neurophos) | Polynomial-OPD AS / Maslov, ray-trace-rooted -- elegant and fast for aberration analysis |
| **LightPipes** | Mature general-purpose Fourier-optics toolkit; exact ASM (`Forvard`) and direct-convolution Fresnel (`Forward`) |
| **prysm** | Modern Fourier-optics library; paraxial Fresnel ASM and matrix-DFT focus zoom (`focus_fixed_sampling`) |
| **POPPy** | Astronomical-imaging-focused library with Astropy-units integration and auto-rescaling Fresnel propagation |
| **diffractio** | Comprehensive scalar/vector diffraction toolkit including Rayleigh–Sommerfeld and Wave Propagation Method for inhomogeneous media |

### Per-ray ray-trace agreement (Lumenairy vs OPDPy)

100 mm BK7 plano-convex singlet at 1:1 conjugate, 1310 nm, 9×9
Chebyshev pupil samples.  Same input rays driven through both
libraries' ray tracers; OPL compared at the lens-exit plane.

![Per-ray OPD validation: Lumenairy vs OPDPy](images/fig1_per_ray_validation.png)

Result on 1517 alive rays: position and direction agree to **floating-
point precision** (1.7 × 10⁻¹⁸ m and 5.9 × 10⁻¹⁷ rad max), and
chief-relative OPD agrees to **0.53 mwave RMS over a 59-wave PV** —
that's **0.001 % of PV**, well below any practical optical tolerance.

### Field-level agreement (full pipeline)

End-to-end propagation of a Gaussian beam through the same lens system,
comparing complex fields at the image plane.  Lumenairy uses
`apply_real_lens_traced` + ASM legs; OPDPy uses its polynomial AS.

![Field-level cross-validation](images/fig_field_A_on_axis_w1mm.png)

Intensity correlation: **0.9999**.  Complex correlation after removing
the documented chief-OPL-vs-absolute-phase convention difference (a
defocus of `R = v − f`, see [Phase Conventions and Inter-Library
Comparison](Phase-Conventions-and-Inter-Library-Comparison)):
**0.99996** — i.e., the libraries agree on physics; only the phase
reference convention differs and is documented.

### Multi-library convention comparison

A common test setup (1 mm Gaussian → thin lens f = 100 mm → image at
1:1 conjugate, 1310 nm) propagated through four Fresnel/ASM-based
libraries with the SAME thin-lens phase mask.  Tests whether each
library carries the same physical phase at the output.

![Multi-library convention comparison](images/fig_multilib.png)

Lumenairy, LightPipes, prysm, and POPPy all produce the same
concentric-ring Fresnel-curvature phase pattern at the image plane.
Pairwise complex-correlation post-alignment:

| Pair | Complex correlation |
|---|---|
| Lumenairy vs prysm | **1.00000** (exact agreement after fixing units) |
| Lumenairy vs LightPipes | **0.996** (sub-pixel grid offset) |
| Lumenairy vs POPPy | qualitative match (R = 113.9 mm fit; predicted 100 mm) |
| Lumenairy vs OPDPy (after Fresnel-curvature correction) | **0.99996** |

### Classic Zemax-style OPD plots

Cross-validation on four lens variants -- plano-convex spherical,
plano-convex aplanatic conic, equiconvex 1:1, and a BK7/N-SF2 cemented
achromat -- with classic OPD fans, wavefront maps, spot diagrams, and
transverse ray fans for each.  Sample (plano-convex spherical):

![Classic OPD plots: plano-convex spherical](images/fig_classic_L1_pc_spherical.png)

OPD-difference RMS between Lumenairy and OPDPy on every lens: **0.0
mwaves** -- complete agreement at the ray-trace level.

### Cross-validation scripts

The cross-validation scripts live in
[`OPDPy_Lumenairy_Crosscheck/`](https://github.com/travaj24/LumenAiry/tree/main/OPDPy_Lumenairy_Crosscheck)
and are independent of the in-suite ``validation/`` tests.  Run them
to reproduce any of the figures above:

| Script | What it produces |
|---|---|
| ``xcheck_rays_v2.py`` | Per-ray OPD validation (Lumenairy vs OPDPy) |
| ``xcheck_field.py`` | Field-level Gaussian-beam cross-check |
| ``xcheck_multilib.py`` | Multi-library convention comparison |
| ``xcheck_classic_opd.py`` | OPD fans + ray fans + spot diagrams across 4 lens variants |
| ``diag_phase.py`` | Phase-residual diagnostic (defocus identification) |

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
