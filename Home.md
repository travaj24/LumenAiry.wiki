# LumenAiry

[![PyPI](https://img.shields.io/pypi/v/lumenairy.svg)](https://pypi.org/project/lumenairy/)
[![Validate](https://github.com/travaj24/LumenAiry/actions/workflows/validate.yml/badge.svg)](https://github.com/travaj24/LumenAiry/actions/workflows/validate.yml)
[![Python](https://img.shields.io/pypi/pyversions/lumenairy.svg)](https://pypi.org/project/lumenairy/)

LumenAiry is a Python library for **coherent optical beam propagation,
geometric ray tracing, and real-lens modeling** based on the Angular
Spectrum Method (ASM).  It is designed for physicists and optical
engineers who need a code base that is fast enough to run a full
TX/RX system simulation, transparent enough to debug a numerical
artifact at the FFT level, and flexible enough to mix wave optics
with classical ray-trace prescriptions in the same workflow.

## What's in the box

- **Wave propagation** — exact Angular Spectrum Method (no
  paraxial approximation), Fresnel, Fraunhofer,
  Rayleigh-Sommerfeld, Scalable-ASM, tilted-plane ASM,
  Gaussian Beamlet Decomposition, Huygens-Fresnel Path
  Integration (scalar + vector), sub-aperture patch
  decomposition, multi-Huygens-surface pipelines, and a smart
  `propagate(...)` dispatcher that picks the right method
  automatically.  All propagators run on NumPy by default
  with optional CuPy GPU (CUDA or ROCm) + JAX autodiff
  backends.
- **Real-lens modeling** — `apply_real_lens` (per-surface
  phase screens with in-glass ASM between surfaces),
  `apply_real_lens_traced` (per-pixel ray-launched OPD for
  highly aberrated systems), and Maslov-method variant for
  caustic-region accuracy.  All three have JAX-traceable
  twins (`*_jax`) for gradient-based design optimisation.
- **Geometric ray tracing** — full sequential ray trace with
  Seidel coefficients, ABCD matrices, spot diagrams, ray fans,
  OPD fans, through-focus scans, tolerancing, paraxial
  first-order summary (`first_order_data`), grating
  diffraction-order direction shifts (`apply_doe_phase_traced`),
  and a JAX-traceable trace (`trace_jax`, `JaxRayState`)
  for differentiable design pipelines.
- **Image-plane wavefront analysis (3.8+)** —
  `eval_image_plane_wfe` returns textbook reference-sphere
  OPD with configurable focus (`paraxial` / `best_rms` /
  `best_pv`) and sphere-tangent (`vertex` / `exit_pupil`)
  conventions matching Zemax / rayoptics / Optiland.  Plus
  best-fit low-order aberration removal for apples-to-apples
  cross-library comparison.
- **Hybrid wave/ray design optimisation** — composable merit
  functions (Strehl, RMS wavefront, spot size, focal length,
  Zernike coefficients, LG aberration tensor, chromatic
  shift, tolerance-aware budgets, …) with `design_optimize`;
  custom-propagator plugin registry; JAX-native merit terms
  for autodiff-driven optimisation.
- **Lens prescriptions** — singlet / doublet / biconic /
  cylindrical builders, Thorlabs catalog, Zemax `.zmx` &
  `.txt`, CodeV `.seq`, and Quadoa `.qos` round-trip
  import/export; freeform surfaces (XY-polynomial,
  Zernike-coefficient, Chebyshev-tensor sag); biconic /
  toric / GRIN / axicon elements.
- **Vector & partial-coherence optics** — Richards-Wolf
  high-NA vector focusing, vectorial HFPI (Jones-vector path
  integration through polarising elements), Köhler
  illumination, extended-source partial coherence, mutual
  coherence; full Jones-calculus polarisation
  (`JonesField`, polarisers, waveplates, Stokes / DOP).
- **Specialty modules** — RCWA gratings, BSDF / Harvey-Shack
  surface scatter, ghost / parasitic-reflection enumeration,
  thin-film coatings (multilayer transfer-matrix +
  V-coat / QW-AR / broadband design), interferometry
  (interferogram simulation + N-step phase-shift extraction),
  Shack-Hartmann sensing, phase retrieval (Gerchberg-Saxton,
  error-reduction, HIO, with JAX-accelerated variants),
  multi-configuration / afocal / beam-expander design,
  caustic diagnostics, chromatic-shift analysis.
- **High-contrast imaging** — matrix-Fourier-transform
  propagators (`fresnel_propagate_mft`, `fraunhofer_propagate_mft`,
  `angular_spectrum_propagate_mft`) for arbitrary-output-grid
  focal-plane zoom; coronagraph templates (Lyot focal-plane
  mask, scalar vortex, Lyot stop, entrance-pupil apodizer); end-
  to-end vortex+Lyot pipeline validated to >2 orders of on-axis
  starlight suppression; `coronagraph_contrast_curve` for radial
  contrast plots in λ/D units.
- **Adaptive optics** *(4.0+, relocated to `lumenairy.analysis.ao`
  in 4.3.0; old `lumenairy.ao` import path still works)* —
  Gaussian-influence-function deformable mirror
  (`DeformableMirror`), Zernike slope-to-modal reconstructor
  (`zernike_modal_basis` + `slope_to_modal`), and leaky-integrator
  control law (`LeakyIntegrator`) that compose with the existing
  Shack-Hartmann sensor and turbulence-screen generator into a
  single-conjugate AO closed loop.
- **Diffractive lens factories** *(4.3+)* — `create_diffractive_lens`
  (continuous-phase), `create_kinoform` (multi-level quantized,
  ~95 % efficiency at 8 levels), and `create_fresnel_zone_plate`
  (binary amplitude or Rayleigh-Wood phase FZP) round out the DOE
  toolkit alongside `create_periodic_phase_mask`,
  `create_microlens_array`, and `makedammann2d`.
- **Off-axis Seidel analysis** *(4.3+)* — `seidel_field_sweep`
  evaluates the five Hopkins sums at a grid of field heights in
  one call; `seidel_wfe` reconstructs the third-order wavefront
  `W(rho, theta)` from a Seidel total using the Welford expansion.
  The existing `seidel_coefficients` is unchanged externally.
- **World-frame trace for folded prescriptions** *(4.4+; complete
  in 4.5)* — `world_surfaces_from_prescription` walks a
  prescription's coord-break + optical-surface sequence and emits
  surfaces with `world_origin` / `world_R` populated; pair with
  `trace_world` (now at top level) to ray-trace folded ``.zmx``
  designs from a script without instantiating the GUI's
  `SystemModel`.  4.5 closes the gap with mirror-flag inference on
  `surfaces_from_prescription` and adds
  `paraxial_focus_world(world_surfaces, wavelength)` for
  world-coordinate paraxial image-plane placement on folded
  designs.
- **Field-resolved scriptable analyses** *(4.4+)* — eight analyses
  previously buried in GUI dock bodies are now public API in
  `lumenairy.analysis.field`: `distortion_vs_field`,
  `distortion_grid`, `footprint_per_surface`,
  `spot_diagram_vs_field`, `sensitivity_ranking`,
  `relative_illumination`, `field_aberration_sweep`,
  `petzval_radius`.  Plus `strehl_marechal` /
  `strehl_phase_integral` as alternative Strehl definitions.
- **Atmospheric & broadband imaging** — synthetic Kolmogorov /
  von Kármán turbulence phase screens (`generate_turbulence_screen`,
  outer / inner scale support); polychromatic PSF accumulation
  (`polychromatic_psf`) for broadband-detector simulation with
  chromatic-defocus broadening; spectrally-weighted Strehl
  (`polychromatic_strehl`).
- **Field-dependent image-quality analysis** *(4.0+)* — off-axis
  image-plane wavefront error (`eval_image_plane_wfe` now accepts
  `field=(Hx, Hy)` + `field_max_m`), full field grid
  (`field_grid_wfe(prescription, wavelength, field_max_m, n_field)`)
  for the standard "PV / RMS / Strehl across the field" plot,
  paraxial helpers (`field_of_view`, `f_number`,
  `optical_invariant`, `defocus_waves_to_zernike`,
  `astigmatism_waves_to_zernike`).
- **Realistic detector model** *(4.0+)* — `apply_detector` now
  models hot-pixel maps, cosmic-ray strikes (Poisson count +
  uniform location), and Bayer-pattern colour-filter arrays
  alongside the existing Poisson shot noise and Gaussian read
  noise.
- **Phase-space asymptotic propagator** — LG / HG modal
  basis, canonical-polynomial OPD fits, aberration tensor,
  Wick-moment computation, fast wavefront reconstruction;
  full JAX support for differentiable aberration design.
- **Performance** — pyFFTW plan cache, numexpr fused
  phase-screens, Numba JIT, optional CuPy GPU backend
  (NVIDIA CUDA or AMD ROCm), ASM transfer-function cache,
  memory-aware batching, complex64 / complex128 dtype switch,
  backend-aware dispatcher (`lumenairy.backend`).
- **Persistence** — unified HDF5 / Zarr storage dispatch,
  `append_plane` / `load_planes` for very large
  multi-plane simulations, FITS field I/O, run-replay
  (`replay_run`) with embedded prescription metadata,
  per-prescription code generation
  (prescription → standalone Python script).
- **GUI (beta)** — PySide6 + PyVista desktop application
  with workspace-based tabs (Design / Optimise / Analysis /
  Wave Optics / Tolerancing / Materials), live ASM /
  Fresnel propagation preview, optimiser sliders,
  spot / ray-fan / PSF-MTF analysis, image-plane WFE
  summary panel, multi-configuration switcher, and 3D
  layout viewer.  Optional `[gui]` extra.

## Conventions in one breath

- Time dependence: `exp(-i*omega*t)` throughout
- Units: SI metres for everything spatial, seconds for time
- Wavelengths: metres (e.g. `1550e-9`), not nm or microns
- Grids: `(Ny, Nx)` with `dx`, `dy` spacing; centre at `(N//2, N//2)`
- Sign of focal length: positive = converging, negative = diverging
- Index dispersion: real `n(λ)` from `refractiveindex.info`, complex
  `n + ik` available for absorbing materials

## Where to start

| If you want to... | Read |
|---|---|
| See what landed in the latest release | [[Release Notes]] |
| Drive the library through a desktop GUI (beta) | [[LumenAiry Designer (GUI Beta)]] |
| Install the library | [[Installation]] |
| Run your first propagation in 10 lines | [[Quickstart]] |
| Understand the math conventions | [[Theory and Conventions]] |
| Walk through a real end-to-end design | [[Tutorial: First Propagation]] |
| See end-to-end runnable workflows | the `examples/` folder in the repo |
| Validate your install or a contribution | the `validation/` folder in the repo |
| See accuracy claims + inter-library cross-validation (incl. Zemax / rayoptics / Optiland / OPDPy) | [[Validation and Accuracy]] |
| Contribute a fix or feature | the [CONTRIBUTING.md](https://github.com/travaj24/LumenAiry/blob/main/CONTRIBUTING.md) in the repo |

## Project links

- **Source:** https://github.com/travaj24/LumenAiry
- **Issues:** https://github.com/travaj24/LumenAiry/issues
- **CI:** https://github.com/travaj24/LumenAiry/actions
- **License:** MIT

## Status

Beta.  **34 validation files** (~410 assertions) across the
propagators, ray-trace, lens, sources, analysis, optimization,
prescriptions, storage, asymptotic, DOE, field-resolved analyses,
world-frame trace, and folded-design subsystems, plus a
**52-test unit suite** (`tests/unit/`, runs in <1 s) that catches
API-contract regressions on a fresh checkout with no external
deps; full-matrix CI on Python 3.11 / 3.12 / 3.13
(Ubuntu + Windows).
API is stable but the library continues to evolve — for the
current version and a running list of changes, see
[[Release Notes]] (consolidated in-wiki) or the
[GitHub Releases](https://github.com/travaj24/LumenAiry/releases)
page.

Current PyPI version:
[![PyPI](https://img.shields.io/pypi/v/lumenairy.svg)](https://pypi.org/project/lumenairy/)
