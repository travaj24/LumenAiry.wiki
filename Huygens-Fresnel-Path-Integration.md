# Huygens-Fresnel Path Integration (HFPI)

The HFPI module computes diffraction by sampling stochastic
optical paths from source to receiver instead of evaluating
field integrals on a grid. It is the most accurate propagator
in lumenairy when (a) the diffracting aperture is small relative
to the spatial bandwidth of the source, or (b) the geometry has
multiple stops / vignetting features that grid-based ASM has
trouble resolving without an extreme `dx`.

[← back to Function Reference](Function-Reference)

## When to use HFPI

| You want... | HFPI vs alternatives |
|---|---|
| Validation of an aperture-diffraction calculation against a first-principles path integral | **HFPI**, then compare against ASM |
| The exit irradiance from a small aperture deep in the near field | HFPI is exact in the limit of `n_paths → ∞`; ASM may need `N` >> grid extent |
| A clean field through a chain of refractive surfaces with no apertures | ASM (`angular_spectrum_propagate` or `propagate_through_system`) — much faster |
| Caustic-region accuracy past a converging beam | Maslov apply-real-lens or HFPI-with-many-paths |
| Stray-light + ghost analysis | combine HFPI with `enumerate_ghost_paths` |

## Conceptual model

The Huygens-Fresnel principle says the field at a destination
plane is the sum of contributions from infinitely many secondary
wavelets emitted by every point on the source plane. HFPI
discretises the integral by Monte Carlo sampling: draw `n_paths`
random paths through the geometry and sum their contributions
weighted by the appropriate Fresnel amplitude.

Each path is a piecewise-linear ray: source plane → first surface
→ next surface → ... → receiver. At each refractive surface the
path turns by Snell's law (for a refractive element) or accumulates
a phase mask contribution (for a diffractive surface). The
single-aperture validation case
(`propagate_hfpi_freespace_aperture`) is:

```
source → free space (z_to_aperture) → aperture clip → free space (z_aperture_to_output) → receiver
```

## Quickstart

```python
import lumenairy as la
import numpy as np

# Source field: a 70-um 1/e^2 Gaussian on a 4 mm x 4 mm grid.
N, dx, wavelength = 512, 8e-6, 1.31e-6
x = (np.arange(N) - N/2) * dx
X, Y = np.meshgrid(x, x)
w0 = 35e-6
E_in = np.exp(-(X**2 + Y**2) / w0**2).astype(np.complex128)

# Single-aperture diffraction via HFPI: 50 mm to a 1 mm-radius
# circular aperture, then 50 mm to the receiver.
E_out = la.propagate_hfpi(
    E_in, z=50e-3, wavelength=wavelength, dx=dx,
    aperture_radius=1.0e-3,
    z_aperture_to_output=50e-3,
    n_paths=10_000_000,         # production: 1e7 - 1e8
    rng=42,                      # reproducible Monte Carlo
)
```

For pre-3.5.3 code that uses the legacy argument order, the older
`propagate_hfpi_freespace_aperture(E_in, dx, *, z_to_aperture=...,
wavelength=..., ...)` still works.

## Convergence with `n_paths`

Strehl-equivalent error of the irradiance at a fixed receiver point
scales as `~1/sqrt(n_paths)` (standard Monte Carlo). The
validation suite ships with a parametrised convergence plot
showing 1 % error reached at `n_paths ≈ 5e7` for a 1 mm-radius
aperture at the canonical 50 mm / 50 mm geometry; finer apertures
or longer free-space legs need proportionally more paths because
the per-path Fresnel weight has higher variance.

If you need millions of paths but limited memory, the `paths`
data structure is processed in chunks; `chunk_paths` (default
`100_000`) controls per-chunk memory.

## What HFPI is NOT good at

* **High-NA / wide-aperture imaging.** Each path's amplitude is
  computed under the paraxial Fresnel approximation. Beyond
  NA ~ 0.6 - 0.7 the per-path weight becomes inaccurate at the
  margins. Use Richards-Wolf focus models in that regime.
* **Coherent imaging through a stack of diffractive elements.**
  Every diffractive surface multiplies the path count by the
  number of orders you sum over. For a Dammann splitter +
  metasurface system the path count quickly explodes.
  `apply_doe_phase_traced` + ASM is much cheaper.
* **Polarised propagation.** HFPI here is the scalar formulation.
  For Jones / Mueller propagation see `lumenairy.propagate_jones`
  and friends.

## Through-prescription HFPI

`propagate_hfpi_through_prescription(E_in, prescription, ...)`
walks an arbitrary lumenairy prescription dict and applies an
HFPI leg at each free-space gap, with refraction at each
refractive surface and a phase-multiply at each diffractive
surface. This is the most physically faithful but most
expensive propagator in the package; budget accordingly.

## API summary

| Function | Purpose |
|---|---|
| `propagate_hfpi(E, z, wavelength, dx, *, aperture_radius, z_aperture_to_output, n_paths, **kwargs)` | Canonical-order three-leg HFPI (recommended). |
| `propagate_hfpi_freespace_aperture(E, dx, *, z_to_aperture, ...)` | Legacy three-leg HFPI signature; same physics. |
| `propagate_hfpi_through_prescription` | Walk an arbitrary prescription dict path-by-path. |
| `init_paths_from_field` | Sample `n_paths` source rays from `E_in`'s intensity. |
| `propagate_paths_freespace` | Free-space leg; updates each path's amplitude/phase. |
| `apply_aperture_diffraction` | Clip paths against an aperture and add the diffraction integral. |
| `accumulate_to_grid` | Sum surviving path contributions onto an output grid. |

## Validation

The `test_hfpi.py` suite verifies HFPI against:
* Far-field plane wave through circular aperture: Airy pattern
  match to within `~1/sqrt(n_paths)`.
* On-axis Fresnel zone plate alternation as `z` sweeps.
* Power conservation across an unaperture'd free-space leg.
* Source-plane intensity reconstruction at `z = 0`.
