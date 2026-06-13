# Validation and Accuracy

Lumenairy (published on PyPI — `pip install lumenairy`) ships with
**35 validation files** containing **~707 numerical-tolerance test
invocations** (via the per-file `Harness`), plus a **~5,100-test unit
suite** in `tests/unit/`.  Each integration test states a quantitative
tolerance against a reference (analytic, NumPy, finite-difference,
cross-engine, or experimental).  This page is the single index of
what's verified, where, and to what tolerance — point to it when
reviewers ask "how do we know this is correct?"

There are two complementary bodies of evidence. The **validation/
suite** (`Harness`-based, one file per subsystem) answers *"is the
physics right?"* — every row compares to a closed-form or
independently-coded reference. The **`tests/unit/` suite** answers
*"does the code do what the API promises, byte-for-byte, on every
backend?"* — contracts, shapes, cache idempotency, and NumPy/JAX/CuPy
parity. Reviewers gate on both.

> **Reproducing the counts:** the validation-suite numbers are
> regenerated mechanically from the source tree at release time via
> `find validation -name 'test_*.py' | wc -l` (file count) and
> `grep -rE "H\.run\(|H\.check\(" validation/ -h | wc -l` (test-call
> count).  Unit count is `pytest tests/unit -q --co | tail -1`.
> As of v5.14.3 these are **35 / 707 / 5106**.  Always regenerate
> them from the tree — do not trust a hard-coded figure in prose.

[← back to Function Reference](Function-Reference)

## Running the suite

```bash
cd /path/to/Lumenairy
python validation/run_all.py            # all 35 files
python validation/propagators/test_propagation.py    # one file
pytest tests/unit                       # API-contract + backend-parity suite
```

The validation tree is organised into per-subsystem subdirectories
— `validation/propagators/`, `validation/elements/`,
`validation/analysis/`, `validation/raytrace/`, `validation/io/`,
`validation/optimize/`, `validation/sources/`,
`validation/backend/`, `validation/integration/`, and
`validation/gui/` — so a single-file run takes a nested path as
shown above. Each file exits 0 on full pass and reports per-test
diagnostics on failure.

Two CI workflows gate every push:

* **`.github/workflows/validate.yml`** runs the `validation/` physics
  suite on Python **3.11 / 3.12 / 3.13** across **Ubuntu and Windows**.
* **`.github/workflows/unit-tests.yml`** runs `pytest tests/unit`
  (plus Ruff lint and a mypy-strict whitelist) on Python **3.10 / 3.11
  / 3.12 / 3.13**, **Ubuntu only**. Python 3.10 is the documented floor
  (`requires-python = ">=3.10"`); it is exercised by the unit suite
  even though the full physics matrix starts at 3.11.

## Headline accuracy claims

This table mixes two distinct test families, and it is worth knowing
which you are reading before you interpret a tolerance:

* **Physics-accuracy** rows ask *"is the optics right?"* They compare
  the computed quantity against a closed-form result (Airy, Born-Wolf,
  ABCD) or an independently-coded reference engine. A tolerance here is
  a statement about how close the model is to nature.
* **Infrastructure-correctness** rows ask *"did an internal
  optimisation change the answer?"* The kernel-caching architecture
  stores the propagation operator `H` so repeat calls skip the FFT
  setup; these rows demand that the cached fast path returns
  **bytewise-identical** output to the slow path. Cache rows carry
  "idempotent" or "cache" in the component name.

The distinction matters because the *tightest* tolerances on the page
belong to the cache rows. A `rel < 4e-16` or `max diff = 0` figure is
**not** a physics claim — it does not mean the optics is accurate to
the last bit; it means the fast and slow code paths agree to the last
bit. Physics-accuracy rows are looser (e.g. `< 1e-9` against an
analytic film, `~0.3 %` against a foreign ray-tracer) precisely
because they are measuring a harder thing: agreement with an
independent computation of reality, not with yourself.

| Component | Reference | Tolerance | Test file |
|---|---|---|---|
| ASM forward propagation | analytic plane-wave phase ramp | < 0.01 rad / 0.001 µm OPD | `test_propagation.py` |
| ASM round-trip (forward + backward) | input field | rel < 4e-16 | `test_propagation.py` |
| ASM energy conservation | unity | rel < 1e-8 | `test_propagation.py` |
| Talbot self-imaging at 2d²/λ | input grating | correlation > 0.93 (limited by FFT-edge truncation at this test's grid; tightens to > 0.99 with periodic padding) | `test_propagation.py` |
| ASM vs Fresnel (high Fresnel #) | Fresnel | rel < 4 % at Fresnel = 800 | `test_propagation.py` |
| Rayleigh-Sommerfeld vs ASM (near-field) | each other | rel < 1e-4 | `test_propagation.py` |
| RS H-cache idempotent | bytewise repeat call | max diff = 0 | `test_propagation.py` |
| RS `bandlimit=True` agreement at well-sampled z | RS `bandlimit=False` | rel < 1e-6 | `test_propagation.py` |
| Tilted-ASM H-cache idempotent | bytewise repeat call | max diff = 0 | `test_propagation.py` |
| SAS kernel-bundle cache idempotent | bytewise repeat call | max diff = 0 (both branches) | `test_propagation.py` |
| ASM-MFT input-H cache idempotent + reuse | reference ASM | rel < 2e-14 (typical 1.5e-14) | `test_propagation.py` |
| `apply_real_lens_traced` low-NA | `apply_real_lens` (analytic) | rel peak diff < 2 % | `test_lenses.py` |
| `apply_real_lens_traced_jax` | NumPy `apply_real_lens_traced` | OPD diff < 10 nm RMS on a moderate singlet (target: < 6 nm typical) | `test_lenses.py` |
| `jax.grad` through `apply_real_lens_traced_jax` | finite differences | rel < 1e-3 | `test_lenses.py` |
| `apply_real_lens_maslov_jax` non-caustic | `apply_real_lens_traced_jax` | < 1e-12 max diff | `test_lenses.py` |
| `fit_canonical_polynomials_jax` | NumPy fit | rel coef < 1e-5 | `test_asymptotic.py` |
| `solve_envelope_stationary_jax_ift` forward | NumPy solver | < 4.6e-12 max | `test_asymptotic.py` |
| `solve_envelope_stationary_jax_ift` backward (IFT) | finite differences | rel < 1e-3 (single-prec floor) | `test_asymptotic.py` |
| `aberration_tensor_lg00_jax` forward | NumPy aberration_tensor | matches (0,0) element exactly | `test_asymptotic.py` |
| `monte_carlo_tolerancing_jax` | NumPy MC same RNG | Strehl array diff < 1e-3 | `test_analysis.py` |
| `coupling_efficiency` Gaussian-to-Gaussian | analytic 2-D overlap (4/5)² | < 5e-3 | `test_analysis.py` |
| `M2` fundamental Gaussian | unity | < 0.01 | `test_analysis.py` |
| `M2` invariant under spherical phase curvature | unity | < 0.05 (CI floor; analytic invariance gives O(1/N²) numerical residual, typically < 0.005) | `test_analysis.py` |
| `trace_jax` aspheric singlet | NumPy `trace` | position < 1 nm, OPD < 1 nm | `test_raytrace.py` |
| Achromat ABCD EFL (monochromatic) | paraxial focus | rel < 0.4 % | `test_lenses.py` |
| Achromat ABCD EFL (broadband centroid) | paraxial focus | rel < 4 % (dominated by glass-dispersion residual across the d-, F-, C-band evaluation set) | `test_lenses.py` |
| `jax.grad` through `apply_real_lens_traced_jax`, double-precision | finite differences | rel < 1e-7 typical (with `jax.config.update('jax_enable_x64', True)`) | `test_lenses.py` |
| Lyot focal-plane occulter on circular pupil (Physics XII) | analytical on-axis null | < 1e-3 fractional on-axis intensity | `test_elements.py` |
| Vortex phase mask charge-2 / charge-4 (Physics XII) | analytic null-depth | < 5e-3 fractional on-axis at oversampled grid | `test_elements.py` |
| `coronagraph_contrast_curve` shape on a known PSF | analytic Airy envelope | rel < 5 % across $r \in [1, 20]\lambda/D$ | `test_elements.py` |
| Jones-matrix QWP / HWP retarder cycle (Physics IX) | analytic Stokes round-trip | rel < 1e-12 | `test_polarization.py` |
| `richards_wolf_focus` axial-FWHM on a uniform pupil (Physics IX) | Born-Wolf §8.8 analytic | rel < 1% on axial FWHM | `test_advanced_diffraction.py` |
| `mutual_coherence` on a known speckle ensemble (Physics X) | analytic Schell-model $\Gamma$ | rel < 5 % at $N_\mathrm{realisations} \ge 64$ | `test_coherence.py` |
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

### Rigorous diffraction (RCWA / PMM)

The metasurface / grating stack — rigorous coupled-wave analysis
(RCWA) and the parametric-metasurface-model (PMM) spectral-element
solver — is the largest single subsystem in the v5.x test suite, and
it carries the tightest *physics* tolerances on the whole page. The
reason it can: a uniform (un-patterned) grating layer is, physically,
an ordinary thin film, so its rigorous answer **must** reduce to the
exact Fresnel/Airy result. That gives a closed-form oracle for the
entire solver machinery — eigenproblem, branch selection, all four
S-matrix blocks, the star product, and the efficiency formula — with
no fitting freedom. See [[Function-Reference-RCWA]] and
[[Function-Reference-PMM]] for the full API.

The in-CI rows (`validation/elements/test_rcwa.py`, 9 `H.run`
invocations):

| Component | Reference | Tolerance | Test file |
|---|---|---|---|
| Uniform layer == analytic Airy (TE + TM, normal + oblique) | exact single-film Fresnel/Airy | $\lvert R_\mathrm{rcwa}-R_\mathrm{airy}\rvert < 10^{-9}$ | `test_rcwa.py` |
| Uniform layer == library TMM (`coating_reflectance`) | in-library transfer-matrix | $\lvert R_\mathrm{rcwa}-R_\mathrm{TMM}\rvert < 10^{-9}$ | `test_rcwa.py` |
| Energy conservation, lossless | $\sum R + \sum T = 1$ | $< 10^{-9}$ (angles, both pol, $M$ to 21) | `test_rcwa.py` |
| Metal grating absorptance sign | $A = 1 - \sum R - \sum T > 0$ | $A > 10^{-3}$, all orders finite | `test_rcwa.py` |
| High-order stability + convergence | $R_0(M{=}31)$ vs $R_0(M{=}21)$ | drift $< 10^{-3}$, no blow-up | `test_rcwa.py` |
| Diffraction-order labelling / symmetry | $k_{x,m}=k_{x,0}+m\lambda/\Lambda$ | normal $\pm m$ symm $< 10^{-9}$; oblique asymm $> 10^{-3}$ | `test_rcwa.py` |
| Wavelength sweep == per-call | `rcwa_efficiency_1d` at each $\lambda$ | $< 10^{-12}$ | `test_rcwa.py` |
| API contracts (shapes, bad-input `ValueError`) | — | exact | `test_rcwa.py` |

The metal-grating row is a *sign-convention* test as much as an
energy test: under the $\exp(-i\omega t)$ / $n = n + i\kappa$ loss
convention used throughout the library, a lossy silver grating must
*absorb* (positive `A`), never emit. A flipped imaginary-index sign
would show up here as negative absorptance, so this row pins the
loss-sign bridge between the index convention and the eigenvalue
branch selector. The order-symmetry row likewise pins the
$k_{x,m}=k_{x,0}+m\lambda/\Lambda$ order-sign convention: a symmetric
ridge at normal incidence must diffract $+m$ and $-m$ equally, while
the same ridge at oblique incidence must *break* that symmetry — a
wrong order sign would mirror-flip which side is brighter.

Beyond the in-CI harness rows, the `tests/unit/test_v5_*_rcwa_*` and
`test_v5_*_pmm_*` families (v5.6 through v5.14) carry **cross-engine**
oracles — the independent codes *grcwa*, *inkstone*, and a Berreman
4×4 transfer-matrix reference (`tests/unit/_berreman4x4.py`) — so the
solver is checked not only against closed forms but against entirely
separate implementations of the same physics. These cover 1-D and 2-D
gratings, slanted / oblique / tapered PMM, the dispersive wavelength
sweeps, and the v5.14 audit fixes.

#### Internal-field reconstruction (v5.14.3)

The headline v5.14.3 feature reconstructs the field *inside* the
stack — `PMMStack.internal_field(z, ...)` returns the
$(E_x, E_y, E_z, H_x, H_y, H_z)$ components on the PMM grid at depth
`z`, not just the far-field reflectance/transmittance. Because the PMM
and RCWA solvers are built on the same grid conventions and the same
incident-field carriers, the two reconstructions **co-register
pointwise**, which gives a per-sample oracle that the older
external-field-only tests could never reach:

| Component | Reference | Tolerance | Test file |
|---|---|---|---|
| PMM internal field == RCWA mirror, uniform film | RCWA reconstruction on the same grid | rel $< 10^{-10}$ (1-D + 2-D conical) | `test_v5_14_3_pmm_internal_field.py` |
| Patterned-interior convergence | RCWA → PMM as $M$ grows | $E_x\,2\%$, $E_z\,3\%$, $H_y\,1\%$ | `test_v5_14_3_pmm_internal_field.py` |
| Volumetric vs flux absorptance | $\int \tfrac{\omega}{2}\,\mathrm{Im}(\varepsilon)\lvert E\rvert^2$ vs $1-R-T$ | TE $0.5\%$, TM $2\%$ | `test_v5_14_3_pmm_internal_field.py` |

The volumetric-vs-flux absorptance row is a particularly strong check:
it computes the absorbed power two physically independent ways — once
by integrating the local ohmic loss density over the volume, once by
the energy deficit in the far-field S-matrix — and demands they agree.
Sign errors that energy conservation alone would miss (because they
cancel in the total) show up immediately in the volumetric integral.

## What the suite verifies vs what it doesn't

**Verified:**
* Math identities (Talbot, ABCD round-trip, energy conservation,
  power-conservation under unaperture'd propagation).
* Backend equivalence (NumPy vs CuPy vs JAX where the same
  function exists in multiple backends). This is *machine-enforced*,
  not spot-checked: the **dispatcher-pin** unit tests
  (`tests/unit/test_v4_14_*_dispatcher_pin_*`,
  `test_v4_1[56]_*`) and the **cross-backend parity walker**
  (`test_v5_4_7_walker_v20_cross_backend_parity.py`) crawl the public
  surface and require every NumPy function that has a JAX/CuPy twin to
  be registered as a parity pair — so a fix can never silently land on
  one backend only without the walker flagging the missing sibling.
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
  legacy tool) are not in the current cross-validation set.
  Predicted to map cleanly; not yet exercised.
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

**What each floor physically is:**

* **JAX single precision.** float32 carries ~7 decimal digits; a
  forward-mode value good to `1e-7` cannot yield a gradient good to
  better than that, and reverse-mode accumulation usually loses a digit
  or two more. Set `jax_enable_x64` for float64 and the floor drops to
  the `1e-7` regime.
* **`np.unwrap` cycle-loss.** Phase is only known modulo $2\pi$. The
  unwrapper rebuilds the absolute OPD by assuming neighbouring pixels
  differ by less than half a wave, so it can always tell a $+\pi$ jump
  from a $-\pi$ jump. When the grid is so coarse that adjacent samples
  differ by *more* than half a wave (which happens first on coarse
  grids and at high NA, when $dx > \lambda f/\text{aperture}$), the
  unwrapper guesses the wrong branch and **silently loses a whole
  fringe** — the OPD comes out a full wave off with no error raised.
  `check_opd_sampling` catches this before it bites; on coarse grids
  use the analytic `apply_real_lens` instead.
* **Chebyshev-fit residual.** A finite polynomial basis cannot
  represent an arbitrary wavefront exactly; the un-fit remainder is the
  floor. Raising `poly_order` adds basis functions and pushes the
  remainder down, at the cost of conditioning.
* **FFT-based ASM angular bandlimit.** A grid of pitch $dx$ can only
  hold spatial frequencies up to $1/(2\,dx)$. Those frequencies
  correspond to rays at some maximum tilt. Propagate far enough
  (past $z \approx N\,dx^2/\lambda$) and the steepest rays the grid is
  carrying would have to travel *off the edge* of the array — but the
  FFT is periodic, so instead of leaving they **wrap around and alias**
  back in as spurious energy. `bandlimit=True` simply discards those
  rays (zeroes the transfer-function band that would alias) rather than
  letting them fold back; for steeply-tilted geometries reach for GBD,
  which carries the tilt analytically.
* **lstsq backward coef-amplification.** Differentiating a
  least-squares solve inverts a Gram matrix whose condition number sets
  how much input roundoff is magnified in the gradient — a separate,
  larger floor than the forward fit residual.

## Inter-library cross-validation

In addition to the in-suite tests, Lumenairy is cross-validated
against several independently-developed optical-design and
diffraction tools on a common test harness.  This is *external*
validation -- not in CI, run on demand, but exercised carefully
whenever the propagator or ray-trace infrastructure changes.

**Why bother, when the in-suite analytic tests already pass?** Because
cross-library agreement is *independent replication*. Each peer tool
was written by a different team, with different sign and unit
conventions, and — crucially — a different algorithm (geometric
OPL + ASM, paraxial Fresnel, exact angular spectrum, Rayleigh-
Sommerfeld). An analytic test can only catch a bug the author did not
also bake into the reference. Two unrelated codebases agreeing to the
floating-point floor, on the other hand, is extremely unlikely to be a
*shared* mistake — it is the optical-physics equivalent of two labs
independently measuring the same constant and getting the same answer.
That is a qualitatively stronger statement than any single self-
consistent test.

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
the [`zemax_pupil_grid`](Function-Reference-Analysis#image-plane-wfe-helpers)
or [`chebyshev_pupil_grid`](Function-Reference-Analysis#image-plane-wfe-helpers)
factory + the `pupil_grid` kwarg on `eval_image_plane_wfe`:

```python
px, py = la.zemax_pupil_grid(N=2048)
wfe = la.eval_image_plane_wfe(prescription, wavelength,
                                 pupil_grid=(px, py))
# wfe.opd_w[i] is now point-for-point comparable to Zemax
# WavefrontMap[i] at sampling 2048x2048 -- zero KDTree
# interpolation noise.
```

### Per-ray cross-library agreement (13 lens forms)

Per-ray OPD agreement across **13 lens forms** spanning
plano-convex spherical, plano-convex aplanatic, equiconvex,
cemented achromat, biconcave (virtual image), meniscus,
even-asphere singlet, thick singlet, fast f/2 singlet,
convex-plano (flipped orientation), thin (0.5 mm) singlet,
air-gap doublet, and infinity-conjugate.

All numbers below are at **grid-matched 2048×2048 sampling** --
launching Lumenairy on each peer library's exact pupil
coordinates via `eval_image_plane_wfe(pupil_grid=...)`, so the
raw RMS diff is a true per-ray physics comparison with zero
KDTree-resampling noise.

> **What a "milliwave" (mw) means here.** OPD is quoted in *waves*
> — multiples of the wavelength. One **milliwave** is $1/1000$ of a
> wave, which at the $\lambda = 587.56$ nm d-line works out to
> $\approx 0.59$ nm of optical path. So "sub-1 mw agreement" means the
> two codes place the wavefront within **half a nanometre** of each
> other — the level at which the remaining difference is floating-point
> roundoff and convention, not physics. (For scale, a single
> *grand* wave = 1000 mw = one full wavelength of aberration.)

**Lumenairy ↔ rayoptics** (raw RMS diff):

| Lens | WFE RMS | Diff | Fraction of WFE |
|------|--------:|---------------:|---------:|
| L1 PCX                    |   539 mw |    **0.089 mw** | 0.017% |
| L2 aplanatic              |   335 mw |    **0.034 mw** | 0.010% |
| L3 equiconvex             |   266 mw |    **0.019 mw** | 0.007% |
| L4 achromat               |   212 mw |    **0.021 mw** | 0.010% |
| L5 biconcave              |   856 mw |    **0.252 mw** | 0.029% |
| L6 meniscus               |  1895 mw |    **1.122 mw** | 0.059% |
| L7 aspheric               |   817 mw |    **0.203 mw** | 0.025% |
| L8 thick                  | 10460 mw |     58.80 mw    | 0.562% |
| L9 fast f/2               | 33577 mw |    147.37 mw    | 0.439% |
| L10 convex-plano          |   569 mw |    **0.080 mw** | 0.014% |
| L11 thin                  |   266 mw |    **0.001 mw** | 4 ppm |
| L12 air-gap doublet       |   266 mw |    **0.013 mw** | 0.005% |
| L13 infinity              |   270 mw |    **1.065 mw** | 0.394% |

**Lumenairy ↔ Zemax** (raw RMS diff):

| Lens | Zemax WFE | Diff | Fraction of WFE |
|------|----------:|-------:|---------:|
| L1 PCX                    |   539 mw |   1.67 mw  | 0.31% |
| L2 aplanatic              |   335 mw |   1.03 mw  | 0.31% |
| L3 equiconvex             |   266 mw |   0.82 mw  | 0.31% |
| L4 achromat               |   212 mw |   0.60 mw  | 0.28% |
| L5 biconcave              |   856 mw |   2.23 mw  | 0.26% |
| L6 meniscus               |  1895 mw |   8.58 mw  | 0.45% |
| L7 aspheric               |   817 mw |   2.59 mw  | 0.32% |
| L8 thick                  | 10455 mw |  48.15 mw  | 0.46% |
| L9 fast f/2               | 33442 mw | 216.00 mw  | 0.65% |
| L10 convex-plano          |   569 mw |   1.74 mw  | 0.31% |
| L11 thin                  |   266 mw |   0.83 mw  | 0.31% |
| L12 air-gap doublet       |   266 mw |   0.82 mw  | 0.31% |
| L13 infinity              |   270 mw |   1.12 mw  | 0.42% |

**Two headline findings:**

1. **Lumenairy ↔ rayoptics agreement is at the floating-point
   floor on the well-behaved lens forms.**  Ten of 13 lens forms
   diff by 0.001-0.25 mw RMS -- sub-percent-of-percent of the WFE.
   L11 thin is **1 microwave**.  The two independently-coded
   sequential ray-trace engines produce numerically identical OPD
   for the physics they share.  L13 (infinity-conjugate, ~1 km
   object distance) climbs to ~1 mw — a small FP accumulation
   over the long object-side air integration — and L8 / L9 sit at
   58-147 mw on raw WFE RMS of 10-34 *grand* waves (well under
   1%; see the L8 / L9 note below).  The key intuition: the floor is
   a roughly *fixed fraction* of the wavefront, so a lens that
   already carries a huge aberration shows a proportionally larger
   *absolute* miss for the same underlying agreement — a big
   absolute number on L8/L9 is the expected consequence of their
   big WFE, not a thick-or-fast-lens bug.

2. **Lumenairy ↔ Zemax agreement is uniformly ~0.3% of WFE RMS**
   on 11 of 13 lens forms (spherical, aspheric, virtual-image,
   doublet, flipped orientation, infinity-conjugate).  The
   tight 0.26–0.46% spread is the signature of a real
   cross-engine numerical floor (FP roundoff, paraxial chief-
   refocus convention) rather than a bug.  L9 (fast f/2) sits
   at 0.65%, the natural floor for high-NA exact ray-sphere
   intersection vs Zemax's normalized-pupil sampling
   conventions.  Absolute RMS diff is **sub-1 mwave (under 0.5
   nm at λ=587.56 nm) for 9 of 13 lens forms**.

Best-fit (piston + tilt + defocus + r⁴) removal pushes residuals
roughly an additional order of magnitude lower; see the bottom-
right stats panel of each per-lens figure for the per-lens
best-fit numbers and the methodology document for the rationale.

> **Why L8 / L9 absolute residuals are ~10× the others.**  L8
> (thick equiconvex, 30 mm centre thickness) and L9 (fast f/2)
> carry intrinsic WFE RMS of 10.5 / 33.4 *grand* waves — one to
> two orders of magnitude above L1–L7 and L11–L13.  The *fractional*
> residual stays at 0.46–0.65% on both, indistinguishable from
> the population at large.  In other words: the absolute residual
> scales with the WFE itself, not with any thick-lens / fast-lens
> specific failure mode.  A 0.5–0.6% floor on a 33 GW lens is a
> ~200 milliwave miss; the same fractional floor on a 0.5 GW
> lens is ~1.7 mw.  Both are at the floating-point / paraxial-
> chief floor; there is no thick-or-fast-lens bug hiding in the
> larger numbers.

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
> sphere).
>
> Physically these are two different measurements. The **lens-exit
> OPL** is the optical path each ray has actually clocked up at the
> moment it leaves the last glass surface — a raw bookkeeping of
> "how far has this ray travelled, in waves." The **image-plane
> reference-sphere OPD** is what a wavefront sensor sitting *at focus*
> would read: it propagates those rays from the exit pupil to the
> image and then subtracts a perfect spherical wave converging on the
> ideal image point, reporting only the *departure* from perfect
> focus. The two differ by exactly that pupil-to-image propagation
> plus the reference-sphere subtraction. So the *same lens* legitimately
> shows different diff magnitudes in the two tables — they are
> answering two different physical questions. Both are physics-
> meaningful, but the per-lens diff magnitudes are not directly
> comparable across the two tables. L11 thin happens to give similar
> numbers at both planes; this is geometry coincidence, not implicit
> agreement.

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
   their own, under the matching subdirectory — e.g.
   `validation/elements/test_rcwa.py` for a grating test,
   `validation/propagators/test_propagation.py` for an ASM test).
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

The validation tree is now organised into per-subsystem
subdirectories, so each file lives at the path shown below (not at
the top of `validation/`).

| Test file | Tests | Coverage |
|---|--:|---|
| `propagators/test_asymptotic.py` | 48 | LG/HG basis, canonical fit, IFT solver, JAX paths |
| `raytrace/test_raytrace.py` | 54 | trace / trace_jax, asphere, DOE order kicks, error codes |
| `analysis/test_analysis.py` | 49 | Strehl, M2, coupling, MTF, Zernike, MC tolerancing |
| `propagators/test_propagation.py` | 46 | ASM / Fresnel / Fraunhofer / RS / SAS |
| `elements/test_lenses.py` | 45 | thin / spherical / aspheric / real / traced / Maslov / JAX paths |
| `io/test_io.py` | 31 | HDF5 / Zarr storage, prescription import/export |
| `optimize/test_optimize.py` | 23 | merit functions, design_optimize, multiconfig |
| `elements/test_rcwa.py` | 9 | RCWA: Airy/TMM oracle, energy, convergence, order labelling |
| ... | | |

Total: **35 files, ~707 numerical-tolerance test invocations**
(regenerate with the recipe in the intro — do not trust this figure
once the tree changes).  The table above lists representative
high-volume files; the remainder are spread across
`validation/propagators/`, `validation/elements/`,
`validation/analysis/`, `validation/raytrace/`, `validation/io/`,
`validation/optimize/`, `validation/sources/`,
`validation/backend/`, `validation/integration/`, and
`validation/gui/`.  Run `validation/run_all.py` for the
authoritative file list and per-file pass count.

## Status of accuracy claims by feature maturity

* **Stable & verified — rigorous diffraction (RCWA / PMM):**
  1-D and 2-D RCWA (`rcwa_efficiency_1d` / `rcwa_efficiency_2d`,
  `rcwa_jones_*`, `RCWAStack`, `prepare_rcwa_2d`); 1-D and 2-D PMM
  (`pmm_efficiency_1d` / `pmm_efficiency_2d`, `pmm_jones_1d` /
  `pmm_jones_2d`, `PMMStack`, `PMM2DStack`); slanted, oblique, and
  tapered PMM (`pmm_efficiency_1d_slanted`, segments, graded);
  dispersive wavelength sweeps (`*_vs_wavelength`); and the v5.14.3
  **internal-field reconstruction** (`PMMStack.internal_field`),
  validated against the RCWA mirror to rel $< 10^{-10}$. Oracles:
  analytic Airy/TMM (`< 1e-9`), energy conservation, and cross-engine
  grcwa / inkstone / Berreman. See [[Function-Reference-RCWA]],
  [[Function-Reference-PMM]], and [[Internal-Field-Reconstruction]].
* **Stable & verified — classical optics:** ASM (NumPy), thin /
  spherical / aspheric lenses, real-lens-traced (NumPy),
  canonical-poly fit, modal asymptotic propagator, ABCD chains,
  ray trace, coronagraph elements (Lyot / vortex), Jones polarization.
* **Stable & verified — JAX-differentiable paths:**
  `through_focus_scan_jax`, JAX phase-retrieval, JAX-IFT envelope
  solver, JAX traced / Maslov real lens, JAX canonical-poly fit,
  JAX MC tolerancing, `propagate_through_system_jax`, and the
  differentiable PMM surfaces (`pmm_efficiency_1d_jax`,
  `pmm_jones_*` AD paths) — each with a forward-vs-finite-difference
  gradient check.
* **Beta:** HFPI through-prescription paths beyond the
  three-leg validation case. GBD with strongly mixed
  diffractive surfaces.
* **Experimental:** `richards_wolf_focus` + non-canonical
  prescription combos (no end-to-end test yet).

---

*Counts and API surface verified against Lumenairy **v5.14.3**
(`pip install lumenairy`). Regenerate the suite counts from the tree
with the recipe in the intro before quoting them.*
