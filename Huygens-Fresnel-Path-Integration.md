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

This subsystem actually ships **two distinct algorithm families**
that both implement the Huygens-Fresnel principle:

* **`hfpi.py`** — the *stochastic Monte-Carlo* path integral
  documented in most of this page (`propagate_hfpi`,
  `propagate_hfpi_through_prescription`).  Throws random rays and
  lets the law of large numbers reconstruct the diffraction
  pattern; handles cascaded hard apertures natively at the cost of
  a $1/\sqrt{N}$ noise floor.
* **`hf.py`** — a *deterministic, Van-Vleck-corrected* direct
  Huygens-Fresnel integrator (`propagate_huygens_fresnel` and its
  `_freespace` / `_with_opl_callable` / `_through_prescription`
  siblings).  Closed-form, energy-conserving, and free of Monte
  Carlo noise.  See [Deterministic vs Monte-Carlo HF](#deterministic-vs-monte-carlo-hf) below.

> **⚠ Amplitude-normalization caveat (read this first).**
> The Monte-Carlo `propagate_hfpi*` functions return a field whose
> **phase / interference structure is correct** (fringe positions,
> contrast, relative-intensity ratios *within one run*) but whose
> **absolute amplitude is arbitrary**.  The implementation
> deliberately omits the per-path $1/r$ geometric-spreading factor
> and the full importance density, folding only a constant
> solid-angle weight into each emission (see
> [Conceptual model](#conceptual-model)).  Its own docstring carries a
> `.. warning::` to this effect.  **Do not read absolute
> coupling-efficiency numbers off an HFPI result** without
> re-normalising against a known-amplitude reference — use it as a
> phase-structure / interference diagnostic.  The deterministic
> `hf.py` propagators, by contrast, *are* energy-conserving via the
> Van Vleck density factor.

Source lives at `lumenairy/propagators/hfpi.py` (Monte Carlo),
`lumenairy/propagators/hf.py` (deterministic), and
`lumenairy/propagators/vectorial_hfpi.py` (polarized).  All public
names are re-exported from `lumenairy.propagators` and the top-level
`lumenairy` namespace.

[← back to Function Reference](Function-Reference)

## When to use HFPI

| You want... | HFPI vs alternatives |
|---|---|
| Validation of an aperture-diffraction calculation against a first-principles path integral | **HFPI**, then compare against ASM |
| The exit irradiance from a small aperture deep in the near field | HFPI is exact in the limit of `n_paths → ∞`; ASM may need `N` >> grid extent |
| A clean field through a chain of refractive surfaces with no apertures | ASM (`angular_spectrum_propagate` or `propagate_through_system`) — much faster |
| Caustic-region accuracy past a converging beam | Maslov apply-real-lens or HFPI-with-many-paths |
| Stray-light + ghost analysis | combine HFPI with `enumerate_ghost_paths` |

**Why "slow-but-trustworthy referee"?**  Because HFPI is
statistical, its error shrinks only as $1/\sqrt{N_\mathrm{paths}}$ —
to *halve* the noise you must *quadruple* the path count.  ASM has
no such noise floor (it is exact to machine precision when
well-sampled), so the rule of thumb is: **use ASM unless it is
undersampled, and reach for HFPI as the slow-but-trustworthy
referee** that confirms ASM in the regimes where you are unsure ASM
is sampling the geometry correctly.

## Conceptual model

**Intuition — couriers with stopwatches.**  Picture light as a
swarm of tiny couriers, each carrying a stopwatch (its phase).
Every courier leaves a point on the source, walks a *straight-line*
path through the apertures to one pixel on the screen, and its
stopwatch advances by $k$ times the optical distance travelled.  At
the screen we add up the complex stopwatch readings of all couriers
that landed in the same pixel: where they agree, they reinforce
(constructive → a bright fringe); where they disagree, they cancel
(destructive → a dark fringe).  Grid methods like ASM evaluate this
same sum *analytically* on a regular lattice; HFPI instead throws
*random* couriers and lets the law of large numbers reconstruct the
identical interference pattern.

**When to reach for it.**  When the aperture is so small, or the
geometry so vignetted by multiple stops, that a grid method would
need an impractically fine `dx` to avoid aliasing the diffraction
integral, the random-courier picture stays well-behaved — each
courier is just a straight ray, with no grid to under-resolve.
That is exactly the regime HFPI is built to referee.

HFPI computes diffraction by Monte Carlo sampling of a
**Feynman-style path integral** (Mandel-Wolf §10.7; Feynman-Hibbs
*Quantum Mechanics and Path Integrals* §3.1 for the optical
analogy).  Each sampled path is a piecewise-linear ray from the
source plane through every intervening surface to the receiver:

```
source → free space → aperture / refractive surface → free space → ... → receiver
```

At each surface the path can:
* clip on the aperture (binary 0/1 weight: paths landing outside
  are killed; survivors continue),
* refract per Snell's law (the path direction is bent, via the
  library's `raytrace.trace` geometry),
* pick up a phase contribution from a diffractive surface
  (an order kick / DOE phase),
* **re-emit as a secondary Huygens source**, which multiplies its
  complex weight by the symmetric Kirchhoff obliquity
  $(\cos\theta_\mathrm{in} + \cos\theta_\mathrm{out})/2$ and the
  per-emission factor $\tfrac{1}{i\lambda}\,d\Omega$, and *resets*
  the per-path OPL accumulator to zero (the accumulated propagation
  phase up to that surface has already been folded into the complex
  weight).

**The weight the code actually evaluates.**  Each path's complex
weight is built up multiplicatively as it walks the system, not
from a closed-form $n$-leg Green's function.  At the source the
weight of a path emitted from source point $\mathbf r_s$ is

$$
w_0 = E_\mathrm{in}(\mathbf r_s)\,\cos\theta\,dx^2\cdot\frac{1}{i\lambda}\,d\Omega,
\qquad d\Omega = \frac{2\pi\,(1 - \cos\theta_\mathrm{max})}{N_\mathrm{paths}}
$$

where $\theta$ is the emission angle from the surface normal,
$dx^2$ is the source-pixel area, $\tfrac{1}{i\lambda}$ is the
Kirchhoff prefactor, and $d\Omega$ is the uniform-cone Monte-Carlo
solid-angle weight (`cone_half_angle` sets $\theta_\mathrm{max}$).
Then at each free-space leg the weight advances by the propagation
phase

$$w \;\mathrel{*}=\; e^{\,i k\,\Delta s}, \qquad k = \frac{2\pi}{\lambda},$$

with $\Delta s = n_\mathrm{medium}\,|\Delta t|$ the optical path
length of that leg, and at every aperture / diffractor re-emission

$$w \;\mathrel{*}=\; \tfrac{1}{2}\!\left(\cos\theta_\mathrm{in} + \cos\theta_\mathrm{out}\right)\cdot\frac{1}{i\lambda}\,d\Omega.$$

The destination field is the coherent sum of these weights over all
sampled paths binned into each output pixel.

> **Normalization, stated precisely.**  Source pixels are sampled
> **uniformly** (not intensity-importance-weighted), so there is *no*
> $1/p(\text{path})$ importance-density division — the Monte-Carlo
> normalization is carried entirely by the constant solid-angle
> weight $d\Omega$, which is valid only for the uniform sampler.
> Two factors of the full Fresnel-Kirchhoff integral
> $E(P)=\tfrac{1}{i\lambda}\iint E(Q)\,\tfrac{\cos\theta}{r}\,e^{ikr}\,dS$
> are **deliberately omitted**: the per-path $1/r$
> geometric-spreading attenuation and the full per-path density.
> Consequently the returned field has the correct **phase / contrast
> structure** but an **arbitrary absolute amplitude** (see the
> caveat at the top of the page).  An earlier version of this page
> quoted a closed-form weight $\tfrac{1}{(i\lambda)^{n/2}}\cdot
> \tfrac{e^{ikL}}{\sqrt{z_1\cdots z_n}}\cdot\tfrac{1}{p}$; that is
> *not* what the code computes and is documented here only to retire
> it.

This is the **path-integral** algorithm, distinct from a direct
Monte Carlo sampling of the textbook Huygens-Fresnel surface
integral.  Both converge to the same field (up to the global
amplitude normalization above) in the limit of many paths; the
path-integral form is easier to extend to multi-surface geometries
with refraction.  The deterministic counterpart in
[`hf.py`](#deterministic-vs-monte-carlo-hf) instead evaluates the
Huygens-Fresnel surface integral directly, with the Van Vleck
density factor restoring energy conservation.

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

**Via the unified dispatcher.**  HFPI is also reachable through the
smart-method front door
`la.propagate(E_in, wavelength=..., dx=..., method='hfpi',
z_to_aperture=..., aperture_radius=..., z_aperture_to_output=...,
n_paths=...)` (note that `wavelength` and `dx` are keyword-only on
`propagate`).  In the bare-aperture (no-prescription) `'hfpi'` route
the dispatcher forwards every extra kwarg straight to
`propagate_hfpi_freespace_aperture`, so you pass the first leg as its
native `z_to_aperture=` keyword — the dispatcher's own top-level `z=`
argument is **not** consumed by this route, so do not rely on it here.
The auto-selector routes a prescription that contains a DOE / hard
diffractive surface to `'hfpi'` automatically, and the deterministic
Van-Vleck propagator is reachable as `method='hf'`.  `VALID_METHODS`
is `('auto', 'asm', 'sas', 'fresnel', 'fraunhofer', 'rs', 'maslov',
'asymptotic', 'gbd', 'hfpi', 'hf', 'mhs')`; `which_propagator(...)`
advises (for the ASM family) without running anything.

## Convergence with `n_paths`

Strehl-equivalent error of the irradiance at a fixed receiver point
scales as `~1/sqrt(n_paths)` (standard Monte Carlo). The
validation suite ships with a parametrised convergence plot
showing 1 % error reached at `n_paths ≈ 5e7` for a 1 mm-radius
aperture at the canonical 50 mm / 50 mm geometry; finer apertures
or longer free-space legs need proportionally more paths because
the per-path Fresnel weight has higher variance.

Paths are processed as flat arrays (`PathBundle`), so peak memory
scales with `n_paths`.  There is **no** `chunk_paths` kwarg on any
Monte-Carlo HFPI propagator.  The only output-chunking knob in this
subsystem is `chunk_output` (default `64`) on the *deterministic*
`propagate_huygens_fresnel_with_opl_callable` in `hf.py`, which
iterates the output grid in blocks — see
[Deterministic vs Monte-Carlo HF](#deterministic-vs-monte-carlo-hf).
If you need millions of paths but limited memory, split the run
into several smaller `n_paths` batches (with distinct `rng` seeds)
and sum the resulting complex grids; HFPI is linear in the path
contributions, so batching is exact.

## What HFPI is NOT good at

* **High-NA / wide-aperture imaging.** Each path's amplitude is
  weighted as if the wavefront were nearly flat (paraxial Kirchhoff
  obliquity). At high numerical aperture the wavefront tilts steeply
  at the aperture edge, the small-angle approximation breaks, and
  the edge couriers carry the wrong weight — so the focal-spot shape
  near a high-NA focus is unreliable beyond NA ~ 0.6 - 0.7. Reach
  for a full vectorial Richards-Wolf model there
  (`lumenairy.propagators.vector_diffraction.richards_wolf_focus`,
  which carries the longitudinal $E_z$ component explicitly).
* **Coherent imaging through a stack of diffractive elements.**
  Every diffractive surface multiplies the path count by the
  number of orders you sum over. For a Dammann splitter +
  metasurface system the path count quickly explodes.
  `apply_doe_phase_traced` + ASM is much cheaper.
* **Polarised propagation — now shipped natively.** The scalar
  `hfpi.py` formulation above tracks a single complex amplitude per
  path. For Jones / vector propagation the library ships a native
  **vectorial HFPI** in
  `lumenairy.propagators.vectorial_hfpi`, which carries a Jones
  vector $(E_x, E_y)$ on every path. Public API (all re-exported
  from `lumenairy.propagators` and the top-level `lumenairy`
  namespace):

  | Name | Purpose |
  |---|---|
  | `propagate_vector_hfpi_freespace_aperture(Ex_in, Ey_in, dx, *, z_to_aperture, aperture_radius, z_aperture_to_output, wavelength, n_paths, ...)` | End-to-end three-leg vector HFPI; returns `(Ex_out, Ey_out)`. |
  | `VectorPathBundle` | Path bundle carrying `positions`, `directions`, `Ex`, `Ey`, `opl`, `alive` (plus `n_alive`). |
  | `init_vector_paths_from_field(Ex_in, Ey_in, dx, *, n_paths, wavelength, ...)` | Sample paths from a 2-component Jones source. |
  | `propagate_vector_to_plane(paths, z_target, wavelength, *, n_medium=1.0)` | Free-space leg for the vector bundle. |
  | `apply_vector_aperture_diffraction(paths, aperture_radius, *, ..., vector_projection=False)` | Vector aperture clip + re-emission; optional transverse Jones projection. |
  | `accumulate_vector_to_grid(paths, *, Ny, Nx, dx, ...)` | Bin into separate `(Ex_out, Ey_out)` grids. |

  Use the scalar HFPI for low-NA / unpolarized fields (it is faster
  and equivalent); reach for the vectorial path when polarization
  rotates strongly across the focus, or when waveplates / polarizers
  / birefringent elements are interleaved between apertures. For a
  fully rigorous high-NA vector focus, prefer `richards_wolf_focus`
  (above), which carries $E_z$ that the 2-component bundle cannot.

## Through-prescription HFPI

```
propagate_hfpi_through_prescription(
    E_in, dx, prescription, *, wavelength, n_paths,
    rng=None, diffracting_surfaces=None, surface_diffraction=None,
    output_shape=None, output_dx=None, output_centre=(0.0, 0.0),
    sampling='stratified', cone_half_angle=np.pi/2 - 1e-6,
)
```

walks a sequential lumenairy prescription dict and applies an HFPI
leg at each free-space gap, with refraction at each refractive
surface and an order kick at each diffractive surface.  Note that
`dx` and `prescription` are **positional** — the call is
`(E_in, dx, prescription, ...)`, not `(E_in, prescription, ...)`.

Mechanism (so you can predict its behaviour):

* It uses the library's geometric `lumenairy.raytrace.trace` for
  the per-segment refraction + OPL accumulation; each surviving
  path's weight gains $e^{ik\,\mathrm{OPL}}$ along its journey.
* Diffractors are **auto-detected** as surfaces with a finite
  positive `semi_diameter` (apertures / stops). Override with
  `diffracting_surfaces=[...]` (zero-based indices). At each
  diffractor the path is hard-clipped, a fresh forward-cone
  direction is sampled, and the OPL accumulator is reset.
* `surface_diffraction=` maps a surface index to a DOE order kick
  `(order_x, order_y, period_x, period_y)`, forwarded to `trace`.
* `sampling='stratified'` (default) partitions the source-direction
  cone into equal-solid-angle cells and forces one path per cell
  (lower variance); `sampling='uniform'` is the naive sampler.
* Finite-conjugate sources are handled: paths are initialised at
  `z = -object_distance` and travel forward through the system.

This is the most physically faithful but most expensive propagator
in the package; it is typically 10×-100× slower than the
single-aperture mode for a multi-surface refractive system — budget
accordingly.

> **Output-grid kwargs.** Both `propagate_hfpi_freespace_aperture`
> and `propagate_hfpi_through_prescription` take `output_shape=(Ny,
> Nx)` for a custom output-grid *shape*. The legacy spelling
> `output_grid` still works but emits a `DeprecationWarning`
> (renamed in v5.2; on the dispatcher, `output_grid=(N_out, dx_out)`
> carries the grid-*spec* meaning instead). Use `output_shape` in
> new code.

## Deterministic vs Monte-Carlo HF

The same subsystem ships a second, **deterministic** Huygens-Fresnel
family in `lumenairy/propagators/hf.py`.  Where the Monte-Carlo
`hfpi.py` throws random couriers and tolerates a $1/\sqrt{N}$ noise
floor, `hf.py` evaluates the Huygens-Fresnel diffraction integral
*directly* and in closed form:

$$
E_\mathrm{out}(s_2) = \int E_\mathrm{in}(s_1)\,
\sqrt{\left|\det\frac{\partial^2 \Phi}{\partial s_1\,\partial s_2}\right|}\,
e^{\,2\pi i\,\Phi(s_1, s_2)}\,d^2 s_1.
$$

The crucial ingredient is the **Van Vleck density factor**
$\sqrt{\lvert\det\,\partial^2\Phi/\partial s_1\partial s_2\rvert}$.
Physically it is the local ray-bundle compression: it counts how
many source points funnel into a unit area at the output, so the
integrand brightens exactly where rays bunch up and dims where they
fan out.  That factor is what makes the bare HF integrand
**energy-conserving on non-conjugate output planes** and keeps it
**finite at a focus** (where a naïve $1/r$ kernel would blow up).
Unlike the Monte-Carlo path integral, this family has **no noise
floor** and a **well-defined absolute amplitude**.

| When you want… | Use |
|---|---|
| A noise-free, energy-conserving field through cascaded *hard apertures* | Monte-Carlo `propagate_hfpi*` (handles hard cutoffs natively) but accept the amplitude caveat |
| A noise-free, energy-conserving field on a non-conjugate plane / near a focus | Deterministic `propagate_huygens_fresnel*` (Van Vleck) |
| HF through a custom optical-path-length model $\Phi(s_1,s_2)$ | `propagate_huygens_fresnel_with_opl_callable` |
| HF through a full prescription, fast | `propagate_huygens_fresnel_through_prescription(method='asymptotic')` (saddle-point, ~ms) |
| The same but without the saddle-point approximation | `…through_prescription(method='direct')` (full Van-Vleck quadrature, ~seconds) |

Both the asymptotic and direct prescription modes carry the Van
Vleck density; `method='asymptotic'` (default) routes to the modal
saddle-point propagator and is closed-form and fast, while
`method='direct'` performs the 2-D Chebyshev quadrature of the HF
integral and does not assume the saddle-point limit.

> The deterministic HF family is a distinct algorithm from the
> Monte-Carlo path integral; the two are documented together here
> because they implement the same Huygens-Fresnel physics with
> opposite trade-offs (closed-form & energy-conserving vs. stochastic
> & cascade-robust).

## API summary

### Front-door propagators (one-call entry points)

| Function | Purpose |
|---|---|
| `propagate_hfpi(E, z, wavelength, dx, *, aperture_radius, z_aperture_to_output, n_paths, **kwargs)` | Canonical-order three-leg HFPI (recommended). `z` is the source→aperture leg. |
| `propagate_hfpi_freespace_aperture(E_in, dx, *, z_to_aperture, aperture_radius, z_aperture_to_output, wavelength, n_paths, ...)` | Alternate three-leg HFPI signature; same physics, kwarg-only ordering. |
| `propagate_hfpi_through_prescription(E_in, dx, prescription, *, wavelength, n_paths, ...)` | Walk a sequential prescription dict path-by-path. |
| `la.propagate(E_in, *, z, wavelength, dx, method='hfpi'/'hf', ...)` | Unified dispatcher route; auto-selects `'hfpi'` for DOE/aperture prescriptions. |

### Composable path-bundle primitives

| Name | Purpose |
|---|---|
| `PathBundle` | Dataclass: `positions` (N,3), `directions` (N,3), `weights` (N,) complex, `opl` (N,), `alive` (N,) bool; `len()` and `n_alive` property. |
| `init_paths_from_field(E_in, dx, *, n_paths, wavelength, rng=None, cone_half_angle=..., z_input_plane=0.0)` | Sample `n_paths` paths; pixels chosen **uniformly**, weight $= E_\mathrm{in}[i,j]\cos\theta\,dx^2\cdot\tfrac{1}{i\lambda}d\Omega$. |
| `init_paths_stratified(E_in, dx, *, n_paths, wavelength, n_strata_xy=None, n_strata_dir=None, ...)` | Stratified-sampling variant: one path per phase-space cell (lower variance). |
| `propagate_to_plane(paths, z_target, wavelength, *, n_medium=1.0)` | Advance every alive path to `z_target`; accumulates `OPL = n_medium·|Δt|` and the $e^{ik\Delta s}$ phase. |
| `apply_aperture_diffraction(paths, aperture_radius, *, centre=(0,0), shape='circular', wavelength=0.0, ...)` | Hard-clip against an aperture, re-emit secondary HF sources, reset OPL. |
| `accumulate_to_grid(paths, *, Ny, Nx, dx, centre=(0,0), output_dtype=None)` | Coherently bin surviving path weights onto an output grid. |

### Deterministic Van-Vleck HF (`hf.py`)

| Function | Purpose |
|---|---|
| `propagate_huygens_fresnel(E_in, z, wavelength, dx, **kwargs)` | Canonical-order deterministic HF free-space (recommended entry). |
| `propagate_huygens_fresnel_freespace(E_in, z, wavelength, dx, *, output_shape=None, output_dx=None, ...)` | RS kernel + Van Vleck $1/(i\lambda z)$ factor; returns `(E_out, dx_out)` when a resample grid is requested, else a bare array. |
| `propagate_huygens_fresnel_with_opl_callable(E_in, *, opl_fn, output_grid_x, output_grid_y, input_grid_dx, wavelength, apply_van_vleck=True, chunk_output=64, ...)` | HF integral for a user OPL callable $\Phi(s_1,s_2)$, with the Van Vleck density factor. |
| `propagate_huygens_fresnel_through_prescription(E_in, dx, prescription, *, wavelength, method='asymptotic', ...)` | End-to-end Van-Vleck HF; `method='asymptotic'` (saddle-point, fast) or `'direct'` (full quadrature). |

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

HFPI is embarrassingly parallel — every path is independent.  As of
v5.14.3 the **whole pipeline is multi-backend**: it is written
against `lumenairy.backend.array_namespace` and accepts NumPy,
CuPy, or JAX source fields, returning the same backend.  In
particular `accumulate_to_grid` has explicit JAX
(`out.at[...].add`) and CuPy (`cupyx.scatter_add`) scatter paths, so
a GPU run is a matter of handing in a CuPy / JAX array — GPU is
**shipped**, not roadmap.

### Variance reduction

All the knobs that buy you faster convergence per path, in one
place:

* **Stratified sampling.** Naive random sampling occasionally clumps
  couriers in one corner of the phase space and leaves gaps
  elsewhere, and those gaps are pure noise. Stratified sampling
  divides the source / direction phase space into a checkerboard and
  forces (at least) one courier per cell — like systematic vs.
  haphazard surveying — guaranteeing even coverage. Use
  `init_paths_stratified(..., n_strata_xy=(n_iy, n_ix),
  n_strata_dir=(n_theta, n_phi))` directly, or
  `propagate_hfpi_through_prescription(..., sampling='stratified')`
  (the default; `'uniform'` is the naive sampler). Typical variance
  reduction is 2-10× for smooth-amplitude / smooth-OPL systems.
  *(There is no `n_strata=` kwarg — that was a documentation error;
  the real names are `n_strata_xy` / `n_strata_dir`.)*
* **Quasi-Monte Carlo** sequences (Sobol, Halton) would replace the
  uniform RNG and convert $O(1/\sqrt{N})$ to nearly $O(1/N)$ for
  smooth integrands. **Not implemented; on the roadmap.**
* **Intensity-importance source sampling.** Note that
  `init_paths_from_field` is a *function*, not a `=True` flag, and
  the current implementation samples source pixels **uniformly** —
  the source amplitude $E_\mathrm{in}[i,j]$ rides in the per-path
  weight, not in the sampling density. Intensity-importance source
  sampling (drawing more paths where the source is bright) is **not
  currently implemented**.

## Validation

The `validation/propagators/test_hfpi.py` suite verifies HFPI against:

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
