# Huygens-Fresnel Path Integration (HFPI)

The HFPI module computes diffraction by sampling stochastic
optical paths from source to receiver instead of evaluating
field integrals on a grid. It is the **gold-standard validation
tool** for cases where ASM is undersampled — specifically when
(a) the diffracting aperture is small relative to the spatial
bandwidth of the source, or (b) the geometry has multiple stops /
vignetting features that grid-based ASM has trouble resolving
without an extreme `dx`.  In the well-sampled regime ASM is exact
to numerical precision (~$10^{-15}$ rel) while HFPI is
Monte-Carlo-noise-limited at $1/\sqrt{N_\mathrm{paths}}$ (~$10^{-4}$
at $N = 10^8$); use ASM whenever it is well-sampled.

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

HFPI computes diffraction by Monte Carlo sampling of a
**Feynman-style path integral** (Mandel-Wolf §10.7; Feynman-Hibbs
*Quantum Mechanics and Path Integrals* §3.1 for the optical
analogy).  Each sampled path is a piecewise-linear ray from the
source plane through every intervening surface to the receiver:

```
source → free space → aperture / refractive surface → free space → ... → receiver
```

At each surface the path can:
* clip on the aperture (binary 0/1 weight),
* refract per Snell's law (the path direction is bent; no
  amplitude change for ideal-coating refractive surfaces),
* pick up a phase-mask contribution from a diffractive surface.

For a source-to-receiver path of total OPL $L$ through legs of
length $z_1, z_2, \ldots, z_n$, the per-path Fresnel-paraxial
weight is

$$w = \frac{1}{(i \lambda)^{n/2}} \cdot \frac{e^{i k L}}{\sqrt{z_1 z_2 \cdots z_n}} \cdot \frac{1}{p(\text{path})}$$

where $p(\text{path})$ is the importance-sampling density of the
path (uniform over apertures when no further IS is enabled, or
intensity-weighted on the source plane when
`init_paths_from_field=True`).  The destination field is the sum
of $w \cdot E_\mathrm{src}(\mathbf{r}_\mathrm{src})$ over all
sampled paths.

This is the **path-integral** algorithm, distinct from a direct
Monte Carlo sampling of the textbook Huygens-Fresnel surface
integral.  Both converge to the same field in the limit of many
paths; the path-integral form is easier to extend to multi-surface
geometries with refraction.  In Physics VII §5 we called the
small-leg-count case "Rayleigh-Sommerfeld I in the paraxial
limit"; for the multi-leg case here the Fresnel-paraxial weight
above is the right per-path Green's function.

The single-aperture validation case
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

An alternate kwarg-only signature
`propagate_hfpi_freespace_aperture(E_in, dx, *, z_to_aperture=...,
wavelength=..., ...)` is also available.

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
| `propagate_hfpi_freespace_aperture(E, dx, *, z_to_aperture, ...)` | Alternate three-leg HFPI signature; same physics, kwarg-only ordering. |
| `propagate_hfpi_through_prescription` | Walk an arbitrary prescription dict path-by-path. |
| `init_paths_from_field` | Sample `n_paths` source rays from `E_in`'s intensity. |
| `propagate_paths_freespace` | Free-space leg; updates each path's amplitude/phase. |
| `apply_aperture_diffraction` | Clip paths against an aperture and add the diffraction integral. |
| `accumulate_to_grid` | Sum surviving path contributions onto an output grid. |

## Cost vs accuracy

HFPI scales as $O(N_\mathrm{paths})$ wall-clock, with statistical
noise dropping as $1/\sqrt{N_\mathrm{paths}}$.  Rough budget for
1% per-pixel accuracy on a 1 mm aperture at 50 mm / 50 mm
geometry:

| Method | Approx. wall-clock |
|---|---|
| ASM, well-sampled, 1024² grid (CPU) | ~0.1 s |
| ASM, well-sampled, 1024² grid (GPU via CuPy) | ~5 ms |
| HFPI, $n = 10^7$ paths (CPU) | minutes |
| HFPI, $n = 10^8$ paths (CPU) | hours |

HFPI is embarrassingly parallel — every path is independent, so a
CuPy backend trivially scales with GPU cores.  A GPU
implementation is on the roadmap; the current 4.8 path is
CPU-only.

For variance-reduction (faster convergence per path):
* `init_paths_from_field=True` uses **importance sampling** on the
  source-plane intensity — roughly 2-3× variance reduction for
  beam-like sources.
* **Quasi-Monte Carlo** sequences (Sobol, Halton) replace the
  uniform RNG and convert $O(1/\sqrt{N})$ to $O(1/N)$ for smooth
  integrands — a $\sim 10^4 \times$ speedup at the same accuracy
  for typical apertures.  Not yet implemented; on the roadmap.
* **Stratified aperture sampling** divides the aperture into
  $K \times K$ cells and draws $N / K^2$ paths per cell — modest
  variance reduction (~$\sqrt{K}$ for $K \sim 10$), already
  available via `n_strata=...`.

## Validation

The `validation/test_hfpi.py` suite verifies HFPI against:

* Far-field plane wave through a 1 mm circular aperture at
  $\lambda = 1.31$ µm: Airy first-zero position matches the
  analytical $1.22 \lambda / D$ to within $1/\sqrt{N_\mathrm{paths}}$,
  i.e. relative error $< 0.5\%$ at $N = 10^7$ paths.
* On-axis Fresnel zone plate alternation as $z$ sweeps the
  per-zone phase: peak-to-trough modulation contrast $> 0.9$
  through the predicted alternation pattern.
* Power conservation across an unapertured free-space leg:
  relative power loss $< 0.5\%$ at $N = 10^7$.
* Source-plane intensity reconstruction at $z = 0$: complex
  correlation with the input field $> 0.99$ at $N = 10^7$.

> The Quickstart's `n_paths=10_000_000` is the low end of the
> "production" range; for paper-grade contrast curves push to
> $10^7$ to $10^8$.  The "through-prescription HFPI" path is
> typically 10×-100× slower than the single-aperture mode for a
> 4-surface refractive system; budget accordingly.
