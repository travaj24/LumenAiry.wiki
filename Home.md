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

- **Wave propagation** — exact ASM (no paraxial approximation),
  Fresnel, Fraunhofer, Rayleigh-Sommerfeld, Scalable-ASM, and
  tilted-plane ASM.
- **Real-lens modeling** — `apply_real_lens` (per-surface phase
  screens with in-glass ASM between surfaces), `apply_real_lens_traced`
  (per-pixel ray-launched OPD for highly aberrated systems), and the
  Maslov-method variant for caustic-region accuracy.
- **Geometric ray tracing** — full sequential ray trace with Seidel
  coefficients, ABCD matrices, spot diagrams, ray fans, OPD fans,
  through-focus scans, tolerancing, and grating diffraction-order
  direction shifts (`apply_doe_phase_traced`).
- **Hybrid wave/ray design optimization** — composable merit
  functions (Strehl, RMS wavefront, spot size, focal length, Zernike
  coefficients, chromatic shift, ...) with `design_optimize`.
- **Lens prescriptions** — built-in singlet/doublet/biconic builders,
  Thorlabs catalog, Zemax `.zmx` and `.txt` import/export, CodeV
  `.seq` import/export.
- **Vector and partial-coherence optics** — Richards-Wolf high-NA
  focusing, Köhler illumination, mutual-coherence propagation,
  Jones-calculus polarization fields.
- **Specialty modules** — RCWA gratings, BSDF stray-light, ghost
  analysis, thin-film coatings, interferometry, phase retrieval
  (Gerchberg-Saxton / HIO / ER), Shack-Hartmann sensing.
- **Performance** — pyFFTW plan caching, numexpr fused phase-screens,
  Numba JIT, optional CuPy GPU backend, ASM transfer-function cache,
  memory-aware batching, complex64/complex128 dtype switch.
- **I/O** — unified HDF5 / Zarr storage, FITS field I/O, HDF5 plane
  appending for very large simulations.
- **Optical Designer GUI** — PySide6 + pyvista 3D viewer (optional
  `[gui]` extra).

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
| See what landed in the latest release | [[What's New in 3.8.2]] · [[What's New in 3.8.0]] · [[What's New in 3.7.10]] · [[What's New in 3.7.9]] · [[What's New in 3.7.8]] · [[What's New in 3.7.7]] · [[What's New in 3.7.6]] · [[What's New in 3.6.1]] · [[What's New in 3.6.0]] · [[What's New in 3.5.9]] · [[What's New in 3.5.8]] · [[What's New in 3.5.7]] · [[What's New in 3.5.6]] · [[What's New in 3.5.5]] · [[What's New in 3.5.4]] · [[What's New in 3.5.3]] · [[What's New in 3.5.2]] · [[What's New in 3.5.1]] · [[What's New in 3.5.0]] |
| Drive the library through a desktop GUI (beta) | [[LumenAiry Designer (GUI Beta)]] |
| Install the library | [[Installation]] |
| Run your first propagation in 10 lines | [[Quickstart]] |
| Understand the math conventions | [[Theory and Conventions]] |
| Walk through a real end-to-end design | [[Tutorial: First Propagation]] |
| See end-to-end runnable workflows | the `examples/` folder in the repo |
| Validate your install or a contribution | the `validation/` folder in the repo |
| Compare Lumenairy OPDs against Zemax / rayoptics / Optiland / OPDPy | [[OPD Ray-Trace Validation]] |
| See the in-tree validation index | [[Validation and Accuracy]] |
| Contribute a fix or feature | the [CONTRIBUTING.md](https://github.com/travaj24/LumenAiry/blob/main/CONTRIBUTING.md) in the repo |

## Project links

- **Source:** https://github.com/travaj24/LumenAiry
- **Issues:** https://github.com/travaj24/LumenAiry/issues
- **CI:** https://github.com/travaj24/LumenAiry/actions
- **License:** MIT

## Status

Beta.  ~16 validation files / ~298 assertions, full matrix CI on
Python 3.11/3.12/3.13 (Ubuntu + Windows).  API is stable but the
library is still evolving — for the current version and a running
list of changes, see
[GitHub Releases](https://github.com/travaj24/LumenAiry/releases)
or the
[![PyPI](https://img.shields.io/pypi/v/lumenairy.svg)](https://pypi.org/project/lumenairy/)
badge on the README.
