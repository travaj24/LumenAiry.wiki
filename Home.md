# LumenAiry

[![PyPI](https://img.shields.io/pypi/v/lumenairy.svg)](https://pypi.org/project/lumenairy/)
[![Validate](https://github.com/travaj24/LumenAiry/actions/workflows/validate.yml/badge.svg)](https://github.com/travaj24/LumenAiry/actions/workflows/validate.yml)
[![Python](https://img.shields.io/pypi/pyversions/lumenairy.svg)](https://pypi.org/project/lumenairy/)

## What is LumenAiry?

LumenAiry is a Python library for **coherent optical beam propagation,
geometric ray tracing, real-lens modeling, and rigorous grating /
metamaterial analysis** built around the Angular Spectrum Method.  It
runs end-to-end TX/RX system simulations fast enough for design loops
while staying transparent enough to debug a numerical artifact at the
FFT level.  Wave optics, classical ray-trace prescriptions, and
full-vector periodic-nanostructure solvers (RCWA / PMM) live in the
same workflow, on NumPy by default with optional CuPy GPU
(CUDA / ROCm) and JAX autodiff backends.

Under the hood, free-space propagation is one FFT, a multiply by a
per-spatial-frequency phase, and one inverse FFT: the field is
decomposed into plane waves, each marched forward by the distance `z`,
then recombined.  That is why it is both **exact** (no paraxial
approximation) and **fast**.  Anchoring on that one idea —
*field ⇄ angular spectrum of plane waves* — makes the rest of the
library easy to read.

## Topic map

```mermaid
graph TD
  S[I want to...]
  S --> A{Propagate a field<br/>through free space?}
  S --> B{Apply a lens<br/>to a field?}
  S --> C{Trace rays<br/>through a system?}
  S --> D{Analyse an output<br/>field or wavefront?}
  S --> E{Optimise or tolerance<br/>a design?}
  S --> F{Model a periodic<br/>nanostructure?}
  A -->|Pick a propagator| A1[Physics III - Free-Space tree]
  B -->|Pick a lens function| B1[Physics IV - Lens tree]
  C -->|Including folded designs| C1[Physics V + Guide-Folded-Designs]
  D -->|PSF / MTF / Strehl / Zernike / WFE| D1[Physics VI / Function Reference Analysis]
  E -->|Merit terms + JAX autodiff| E1[Function Reference Optimization]
  F -->|Grating / metasurface / metamaterial cell| F1[Function Reference RCWA / PMM]
```

Each node label above names the same-named wiki page (e.g. the
`Function Reference RCWA / PMM` node points at [[Function Reference RCWA]]
and [[Function Reference PMM]]; `Physics III - Free-Space tree` is the
decision tree inside [[Physics III Free-Space Propagation]]).  The
decision trees inside chapters III and IV are the granular versions of
the top-level branches above.  If your question doesn't fit any of
them, the [[Glossary]] indexes the vocabulary by example.

## Where to start

| If you want to... | Read |
|---|---|
| Install the library | [[Installation]] |
| See what landed in the latest release | [[Release Notes]] |
| Run your first propagation in 10 lines | [[Quickstart]] |
| Walk through a real end-to-end design | [[Tutorial-First-Propagation]] |
| Understand the math conventions | [[Theory and Conventions]] |
| Read the physics chapters (textbook tour) | [[Physics I Foundations]] |
| Look up a specific function | [[Function Reference]] |
| Drive the library through a desktop GUI (beta) | [[LumenAiry Designer (GUI Beta)]] |
| Arrive from POPPy / HCIPy / prysm / Optiland / rayoptics | [[Migration Guide]] |
| Trace a folded `.zmx` design | [[Guide Folded Designs]] |
| Build a diffractive optical element | [[Guide DOE Workflows]] |
| Model a grating / metasurface / metamaterial unit cell (rigorous, full-vector) | [[Function Reference RCWA]] / [[Function Reference PMM]] |
| Reconstruct the in-structure E/H field of a grating stack | [[Internal-Field Reconstruction]] |
| Design a thin-film coating / dielectric stack (TMM) | [[Function Reference Materials and Coatings]] |
| Switch backend (NumPy / CuPy / JAX) or differentiate a design | [[Function Reference Backend]] / [[Function Reference Optimization]] |
| Run field-resolved (distortion / footprint / spot-vs-field) analyses | [[Guide Field-Resolved Analyses]] |
| See accuracy claims + inter-library cross-validation | [[Validation and Accuracy]] |
| Look up a term ("ASM", "MFT", "OPD", "Strehl") | [[Glossary]] |

> **Wave or ray?** Reach for the **wave** propagators when diffraction,
> interference, or PSF / MTF detail matters; reach for the **ray** trace
> for first-order layout, distortion, and footprint where a geometric
> prescription is enough; reach for the **grating solvers** (RCWA / PMM)
> when the structure is periodic and sub-wavelength so individual
> diffraction orders and full polarization response are what you need.
> LumenAiry lets you mix all three in one workflow.

## Tour: the fourteen physics chapters

The Physics chapters are a self-contained textbook on the physics
LumenAiry models.  Read them in order if you are new to coherent
optics; otherwise jump to the chapter that names your problem.

| Chapter | What it covers |
|---|---|
| [[Physics I Foundations]] | Maxwell to the scalar Helmholtz equation; conventions, units, coordinates |
| [[Physics II Sources]] | Plane / Gaussian / Hermite-Gauss / Laguerre-Gauss / fiber-mode / point-source / emitter-array fields |
| [[Physics III Free-Space Propagation]] | ASM exact transfer function, Fresnel and Fraunhofer regimes, MFT focal zoom, scalable / tilted / sub-aperture variants |
| [[Physics IV Lenses and Refraction]] | Thin-lens phase, real multi-surface prescriptions, three-tier fidelity (`apply_real_lens` / `_traced` / `_maslov`) |
| [[Physics V Ray Optics and Paraxial]] | Sequential ray trace, ABCD matrices, paraxial first-order data, world-frame folded designs |
| [[Physics VI Aberrations and WFE]] | Seidel sums, Zernike modes, image-plane reference-sphere WFE, Strehl / PV / RMS |
| [[Physics VII Phase-Space and Asymptotic]] | Wigner distributions, GBD, HFPI, LG aberration tensor, asymptotic ASM |
| [[Physics VIII Diffractive Optical Elements]] | Phase masks, kinoforms, Fresnel zone plates, Dammann patterns, and the rigorous grating / metamaterial subsystem — RCWA (Fourier modal method) and PMM (polynomial / spectral modal method) for 1-D & 2-D cells, full-Jones response, `RCWAStack` / `PMM2DStack` multilayers, internal-field reconstruction, and thin-film coatings (TMM). See [[Function Reference RCWA]] / [[Function Reference PMM]] |
| [[Physics IX Polarization and Vector]] | Jones-vector fields, waveplates / polarisers, Richards-Wolf high-NA focusing, vectorial HFPI |
| [[Physics X Coherence and Polychromatic]] | Köhler illumination, extended-source partial coherence, mutual coherence, polychromatic PSF / Strehl |
| [[Physics XI Adaptive Optics]] | Turbulence screens, Shack-Hartmann sensing, deformable mirrors, modal reconstructors, control loops |
| [[Physics XII Coronagraphy]] | Lyot / vortex coronagraphs, apodised pupils, contrast-curve metrology |
| [[Physics XIII: How RCWA Works\|Physics-XIII-RCWA-Fourier-Modal-Method]] | How the Fourier Modal Method works, intuitively and mathematically: Bloch-Floquet harmonics, the per-layer eigenproblem, Li's inverse rule, the S-matrix cascade, reading off diffraction efficiencies |
| [[Physics XIV: How PMM Works\|Physics-XIV-PMM-Polynomial-Modal-Method]] | How the Polynomial Modal Method works: wall-snapped spectral-element meshes (no Gibbs / no Fourier floor), the nodal eigenproblem, segment stitching, and the slanted-wall coordinate-shear trick |

Companion reading: [[Phase Conventions and Inter-Library Comparison]]
spells out where LumenAiry agrees and where it disagrees with
POPPy / HCIPy / prysm / Optiland / rayoptics / Zemax / OPDPy.

## Conventions in one breath

- Time dependence: `exp(-i*omega*t)` throughout — so forward
  propagation is `exp(+i k z)` and a converging (focusing) wavefront
  carries a **negative** quadratic phase `exp(-i k r²/2f)`.  Fix this
  sign in your head once and every lens/propagator phase falls out
  consistently.
- Units: SI metres for everything spatial, seconds for time.
- Wavelengths: metres (e.g. `1550e-9`), not nm or microns — the single
  most common newcomer bug is passing `1550` (nm) or `1.55` (µm)
  instead of `1550e-9`, which silently rescales every diffraction
  feature by ~10⁹.
- Grids: `(Ny, Nx)` with `dx`, `dy` spacing; centre at `(N//2, N//2)`.
- Sign of focal length: positive = converging, negative = diverging —
  positive `f` pulls rays **toward** the axis, negative `f` pushes them
  apart.
- Refractive index: real `n(λ)` from `refractiveindex.info`, complex
  `n + i k` available for absorbing materials.  By convention
  `Im(n) = k > 0` means **loss** (the wave is attenuated as it
  propagates), consistent with the `exp(-i*omega*t)` time sign.

For the full statement of conventions (including the lens-phase sign,
right-handed coordinate orientation, and Jones-vector handedness) see
[[Theory and Conventions]].

## Validation

Two test layers back the library.  A **physics validation suite**
(~35 `test_*.py` files organised into topic subfolders — analysis,
backend, elements, gui, integration, io, optimize, propagators,
raytrace, sources — carrying **~700 oracle-checked assertions** via the
custom `Harness`) cross-checks numbers against analytic results and
peer libraries.  A separate **unit suite** (`tests/unit/`,
**thousands of tests** — ~3961 at the latest release) catches
API-contract regressions on a fresh checkout with no external deps and
runs in seconds.  CI runs on Python **3.10 / 3.11 / 3.12 / 3.13**
(`requires-python = ">=3.10"`; 3.10 is the documented floor), with the
full physics matrix on Ubuntu + Windows.

The API is stable; the library continues to evolve.  Exact, citable
per-release counts live on [[Validation and Accuracy]] (which also
holds the cross-library numerical agreement matrix — Zemax, rayoptics,
Optiland, OPDPy); see [[Release Notes]] for the running change log.

<sub>Verified against LumenAiry v5.14.3.</sub>

## Project links

- **Source:** https://github.com/travaj24/LumenAiry
- **Issues:** https://github.com/travaj24/LumenAiry/issues
- **CI:** https://github.com/travaj24/LumenAiry/actions
- **License:** MIT
- **Contributing:** [CONTRIBUTING.md](https://github.com/travaj24/LumenAiry/blob/main/CONTRIBUTING.md)

Current PyPI version:
[![PyPI](https://img.shields.io/pypi/v/lumenairy.svg)](https://pypi.org/project/lumenairy/)
