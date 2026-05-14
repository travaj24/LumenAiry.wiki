# LumenAiry

[![PyPI](https://img.shields.io/pypi/v/lumenairy.svg)](https://pypi.org/project/lumenairy/)
[![Validate](https://github.com/travaj24/LumenAiry/actions/workflows/validate.yml/badge.svg)](https://github.com/travaj24/LumenAiry/actions/workflows/validate.yml)
[![Python](https://img.shields.io/pypi/pyversions/lumenairy.svg)](https://pypi.org/project/lumenairy/)

## What is LumenAiry?

LumenAiry is a Python library for **coherent optical beam propagation,
geometric ray tracing, and real-lens modeling** built around the
Angular Spectrum Method.  It runs end-to-end TX/RX system simulations
fast enough for design loops while staying transparent enough to debug
a numerical artifact at the FFT level.  Wave optics and classical
ray-trace prescriptions live in the same workflow, on NumPy by default
with optional CuPy GPU (CUDA / ROCm) and JAX autodiff backends.

## Topic map

```mermaid
graph TD
  S[I want to...]
  S --> A{Propagate a field<br/>through free space?}
  S --> B{Apply a lens<br/>to a field?}
  S --> C{Trace rays<br/>through a system?}
  S --> D{Analyse an output<br/>field or wavefront?}
  S --> E{Optimise or tolerance<br/>a design?}
  A -->|Pick a propagator| A1[Physics III - Free-Space tree]
  B -->|Pick a lens function| B1[Physics IV - Lens tree]
  C -->|Including folded designs| C1[Physics V + Guide-Folded-Designs]
  D -->|PSF / MTF / Strehl / Zernike / WFE| D1[Physics VI / Function Reference Analysis]
  E -->|Merit terms + JAX autodiff| E1[Function Reference Optimization]
```

The decision trees inside chapters III and IV are the granular
versions of the top-level branches above.  If your question doesn't
fit any of them, the [[Glossary]] indexes the vocabulary by example.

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
| Run field-resolved (distortion / footprint / spot-vs-field) analyses | [[Guide Field-Resolved Analyses]] |
| See accuracy claims + inter-library cross-validation | [[Validation and Accuracy]] |
| Look up a term ("ASM", "MFT", "OPD", "Strehl") | [[Glossary]] |

## Tour: the twelve physics chapters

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
| [[Physics VIII Diffractive Optical Elements]] | Phase masks, kinoforms, Fresnel zone plates, gratings, RCWA, Dammann patterns |
| [[Physics IX Polarization and Vector]] | Jones-vector fields, waveplates / polarisers, Richards-Wolf high-NA focusing, vectorial HFPI |
| [[Physics X Coherence and Polychromatic]] | Köhler illumination, extended-source partial coherence, mutual coherence, polychromatic PSF / Strehl |
| [[Physics XI Adaptive Optics]] | Turbulence screens, Shack-Hartmann sensing, deformable mirrors, modal reconstructors, control loops |
| [[Physics XII Coronagraphy]] | Lyot / vortex coronagraphs, apodised pupils, contrast-curve metrology |

Companion reading: [[Phase Conventions and Inter-Library Comparison]]
spells out where LumenAiry agrees and where it disagrees with
POPPy / HCIPy / prysm / Optiland / rayoptics / Zemax / OPDPy.

## Conventions in one breath

- Time dependence: `exp(-i*omega*t)` throughout.
- Units: SI metres for everything spatial, seconds for time.
- Wavelengths: metres (e.g. `1550e-9`), not nm or microns.
- Grids: `(Ny, Nx)` with `dx`, `dy` spacing; centre at `(N//2, N//2)`.
- Sign of focal length: positive = converging, negative = diverging.
- Refractive index: real `n(λ)` from `refractiveindex.info`, complex
  `n + i k` available for absorbing materials.

For the full statement of conventions (including the lens-phase sign,
right-handed coordinate orientation, and Jones-vector handedness) see
[[Theory and Conventions]].

## Validation

Beta.  **34 validation files** (~410 assertions) across the
propagators, ray-trace, lens, sources, analysis, optimization,
prescriptions, storage, asymptotic, DOE, field-resolved analyses,
world-frame trace, adaptive optics, coherence, and folded-design
subsystems, plus a **52-test unit suite** (`tests/unit/`, runs in
<1 s) that catches API-contract regressions on a fresh checkout with
no external deps.  Full-matrix CI on Python 3.11 / 3.12 / 3.13
(Ubuntu + Windows).

The API is stable; the library continues to evolve.  See
[[Release Notes]] for the running change log and
[[Validation and Accuracy]] for the cross-library numerical
agreement matrix (Zemax, rayoptics, Optiland, OPDPy).

## Project links

- **Source:** https://github.com/travaj24/LumenAiry
- **Issues:** https://github.com/travaj24/LumenAiry/issues
- **CI:** https://github.com/travaj24/LumenAiry/actions
- **License:** MIT
- **Contributing:** [CONTRIBUTING.md](https://github.com/travaj24/LumenAiry/blob/main/CONTRIBUTING.md)

Current PyPI version:
[![PyPI](https://img.shields.io/pypi/v/lumenairy.svg)](https://pypi.org/project/lumenairy/)
