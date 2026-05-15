# Function Reference — Geometric Ray Tracing

The `lumenairy.raytrace` module is a self-contained sequential
ray tracer built around three dataclasses (`RayBundle`, `Surface`,
`TraceResult`) plus a long list of helper functions for common
ray patterns, post-trace metrics, and bridging to the wave-optics
side of the library.

The ray tracer is what powers `apply_real_lens_traced`'s
per-pixel OPD computation, but it is fully usable on its own —
think of it as a lightweight version of Zemax's sequential mode.

## Data model

| Class | Holds |
|---|---|
| `RayBundle` | a stack of rays: `(x, y, z, L, M, N, wavelength, opl, status)` |
| `Surface` | one surface in a sequential system: radius, conic, asphere coeffs, glass before/after, thickness, decenter/tilt |
| `TraceResult` | per-surface positions, direction cosines, OPL, statuses, plus convenience accessors for spot/RMS/OPD |
| `LensInfo` | summary of one detected lens element (vertices, focal length, principal planes) |
| `PupilInfo` | entrance / exit pupil location and size |

Status flags returned in `TraceResult.status`:

- `RAY_OK` — passed through normally
- `RAY_TIR` — total internal reflection at a surface
- `RAY_APERTURE` — clipped by a clear aperture
- `RAY_MISSED_SURFACE` — no real intersection (sag too steep, ray off-axis)
- `RAY_NAN` — numerical failure
- `RAY_EVANESCENT` — diffraction order does not propagate
  (`L'² + M'² > 1` after a grating k-shift); set by
  [`apply_doe_phase_traced`](#apply_doe_phase_traced)

## Quick chooser

| You want… | Use |
|---|---|
| One ray | [`make_ray`](#make_ray) |
| A 1-D ray fan across the pupil | [`make_fan`](#make_fan) |
| A ring of rays at a fractional pupil radius | [`make_ring`](#make_ring) |
| A 2-D ray grid (square, hex, …) | [`make_grid`](#make_grid) |
| Concentric rings (good for spot diagrams) | [`make_rings`](#make_rings) |
| Trace through a `surfaces` list | [`trace`](#trace) |
| Split rays into grating diffraction orders | [`apply_doe_phase_traced`](#apply_doe_phase_traced) |
| Do all of the above for a full prescription | [`trace_prescription`](#trace_prescription) |
| Convert a prescription to `Surface` objects | [`surfaces_from_prescription`](#surfaces_from_prescription) |
| Find the aperture stop in a surface list | [`find_stop`](#find_stop) |
| Find the entrance / exit pupil | [`compute_pupils`](#compute_pupils) |
| Single-call paraxial summary (EFL, BFL, EP, XP, H, H') | [`first_order_data`](#first_order_data) (3.8) |
| Detect lens elements in a surface list | [`find_lenses`](#find_lenses) |
| ABCD matrix of a system or one lens | [`system_abcd`](#system_abcd), [`lens_abcd`](#lens_abcd) |
| Seidel coefficients (S1–S5), on-axis | [`seidel_coefficients`](#seidel_coefficients) |
| Seidel coefficients at multiple field heights (4.3) | [`seidel_field_sweep`](#seidel_field_sweep) |
| Reconstruct W(rho, theta) from Seidel sums (4.3) | [`seidel_wfe`](#seidel_wfe) |
| World-frame surfaces from a folded prescription (4.4) | [`world_surfaces_from_prescription`](#world_surfaces_from_prescription) |
| Trace through world-frame surfaces (folded designs) | `trace_world` (top-level since 4.4) |
| Paraxial focus position + direction in world coords (4.5) | [`paraxial_focus_world`](#paraxial_focus_world) |
| Spot diagram metrics | [`spot_rms`](#spot_rms), [`spot_geo_radius`](#spot_geo_radius), [`spot_diagram`](#spot_diagram) |
| Ray-fan / OPD-fan plots | [`ray_fan_data`](#ray_fan_data), [`ray_fan_plot`](#ray_fan_plot), [`opd_fan_data`](#opd_fan_data) |
| Best-focus refocus / through-focus RMS | [`refocus`](#refocus), [`through_focus_rms`](#through_focus_rms), [`find_paraxial_focus`](#find_paraxial_focus) |
| Pretty-print a prescription | [`prescription_summary`](#prescription_summary) |
| Pretty-print a trace summary | [`trace_summary`](#trace_summary) |
| Trace and apply a system to a wave field | [`raytrace_system`](#raytrace_system) |

---

## Building rays

### `make_ray`

```python
make_ray(x=0.0, y=0.0, L=0.0, M=0.0, wavelength=550e-9) -> RayBundle
```

A single ray at position `(x, y)` with direction cosines
`(L, M, N=√(1-L²-M²))`.  Wavelength in metres.

### `make_fan`

```python
make_fan(axis='y', semi_aperture=12.7e-3, n_rays=21,
         field_angle=0.0, wavelength=550e-9) -> RayBundle
```

1-D fan across the pupil along `axis` (`'x'` or `'y'`).  All
rays start at the entrance plane with the same field angle (in
the orthogonal axis) — feed to [`ray_fan_data`](#ray_fan_data) for
the classic ray-fan plot.

### `make_ring`

```python
make_ring(semi_aperture=12.7e-3, n_rays=36, field_angle=0.0,
          wavelength=550e-9, fraction=1.0) -> RayBundle
```

Ring of `n_rays` evenly-spaced rays at fractional pupil radius
`fraction` (0 = on-axis, 1 = at the rim).  Useful for sampling
specific zones for chromatic and spherical aberration studies.

### `make_grid`

```python
make_grid(semi_aperture=12.7e-3, n_across=11, field_angle=0.0,
          wavelength=550e-9, pattern='square') -> RayBundle
```

2-D grid of rays.  `pattern` is one of:

- `'square'` — `n_across × n_across` square grid (clipped to the
  inscribed circle).
- `'hex'` — hexagonal close-pack.
- `'fibonacci'` — golden-angle spiral, gives the most uniform
  pupil sampling per ray count.

### `make_rings`

```python
make_rings(semi_aperture=12.7e-3, num_rings=6, rays_per_ring=36,
           field_angle=0.0, wavelength=550e-9, include_chief=True) -> RayBundle
```

`num_rings` concentric rings + optionally a chief ray on-axis.
Standard input for spot-diagram and OPD-fan plots.

---

## Tracing

### `trace`

```python
trace(rays, surfaces, wavelength, output_filter='all') -> TraceResult
```

The core sequential ray trace.  Iterates each ray through every
surface in `surfaces`, refracting at each interface using Snell's
law in vector form, accumulating OPL.  Handles spheres, conics,
even-aspheres, and biconics; vignetting via `clear_aperture`;
decenter and tilt per surface.

- **`output_filter`** — `'all'` (return every ray), `'ok'` (drop
  failed rays), or `'image'` (only rays that reach the image
  plane successfully).

The return is a `TraceResult` with arrays of shape
`(N_surfaces+1, N_rays)` for positions and direction cosines —
`result.x[i, k]` is x-coordinate of ray `k` at surface `i`.

### `apply_doe_phase_traced`

```python
apply_doe_phase_traced(rays, order_x, order_y=0, *,
                       period_x, period_y=None,
                       wavelength=None) -> RayBundle
```

Apply a thin-grating / DOE diffraction-order direction shift to a ray
bundle.  Each ray's transverse direction cosines are updated by the
grating equation:

```
L_new = L + order_x * lambda / period_x
M_new = M + order_y * lambda / period_y
```

`N` is recomputed from `L² + M² + N² = 1`.  Orders for which
`L_new² + M_new² > 1` are evanescent (do not propagate); those rays
are flagged `alive=False` with `error_code = RAY_EVANESCENT`.

Ray positions `(x, y, z)` and the OPL accumulator are *not*
modified — the grating is treated as a thin diffractive surface
that only redirects each ray.

> **Foot-gun for hybrid ray + wave DOE workflows.**  The constant
> per-order phase shift $\Delta \phi_m = m \cdot \phi_\mathrm{cell}$
> (the diffraction-order's piston) is **not** added to the
> `opd` accumulator.  If you then sum the per-order ray-traced
> OPL with a wave-domain DOE multiplication (the `apply_real_lens`
> + `* T_doe` workflow in [[Guide-DOE-Workflows]]), the constant
> piston is missing from the ray leg and the two paths will
> disagree on inter-order phase by an order-dependent constant.
> For interference calculations between diffracted orders,
> accumulate the constant manually after this call:
> `result.opd += order_x * cell_phase_x + order_y * cell_phase_y`.
> For a single-order trace (the common case) this is a global
> piston and can be ignored; for multi-order coherent
> interference it matters.

**Two calling conventions:**

1. **Single order** — pass scalar `order_x` and `order_y`.  The
   returned bundle has the same length as `rays`.

2. **Order array** — pass 1-D arrays of equal length for `order_x`
   and `order_y`.  The returned bundle is replicated `n_orders`
   times in *order-major* layout:

   ```
   out[order=k, ray=i] = out[k * n_rays + i]
   ```

   i.e. all rays for order 0, then all rays for order 1, ...
   This is the form to use when splitting a single pre-grating
   bundle into a set of orders for a single downstream `trace()`
   call through the post-grating optics.

**Parameters**

- **`rays`** : `RayBundle`
  Input bundle.  Not modified in place.
- **`order_x`** : `float`, `int`, or 1-D array-like
  Diffraction order along the grating's x-axis.  Half-integer
  orders are allowed (e.g. for even-N Dammann splitters).
- **`order_y`** : `float`, `int`, or 1-D array-like, default `0`
  Diffraction order along the grating's y-axis.  When passing
  arrays, `order_x` and `order_y` must broadcast to the same 1-D
  length.
- **`period_x`** : `float` (keyword-only, required)
  Grating period along x [m].
- **`period_y`** : `float`, optional
  Grating period along y [m].  Defaults to `period_x` (square
  crossed grating).  Use `np.inf` to disable diffraction along
  one axis (1-D grating).
- **`wavelength`** : `float`, optional
  Vacuum wavelength [m].  Defaults to `rays.wavelength`.

**Example — single order**

```python
import numpy as np
import lumenairy as op

rays = op.make_grid(semi_aperture=2e-3, n_across=9,
                    wavelength=1.31e-6)
diff = op.apply_doe_phase_traced(rays, order_x=1, order_y=0,
                                 period_x=10e-6)
print(f"alive: {diff.alive.sum()} / {diff.n_rays}")
print(f"max dL = {(diff.L - rays.L).max():.4e}")
```

**Example — split bundle into a 5x5 order grid for one trace**

```python
m = np.linspace(-2, 2, 5)
mx, my = np.meshgrid(m, m, indexing='xy')
mx = mx.flatten(); my = my.flatten()    # length 25

# Trace through the pre-grating optics first
res_pre = op.trace(rays, surfaces[:DOE_IDX + 1], lam,
                   output_filter='last')

# Replicate the bundle, one copy per order, all in order-major
split = op.apply_doe_phase_traced(res_pre.image_rays,
                                  order_x=mx, order_y=my,
                                  period_x=PERIOD,
                                  wavelength=lam)
# split.n_rays == 25 * res_pre.image_rays.n_rays

# One trace call covers all orders
res_post = op.trace(split, surfaces[DOE_IDX + 1:], lam,
                    output_filter='last')
```

**Notes**

The grating equation is the small-angle / paraxial direction-cosine
form: `sin(theta_diff) − sin(theta_in) = m * lambda / Lambda`
expressed as `L_new = L_in + m * lambda / Lambda`.  This is the
standard 1st-order DOE / Dammann ray-tracing convention; it
neglects the cosine factor that distinguishes `sin` from the
direction cosine for very large grating angles.  For modest
deflections (sub-100 mrad ~ 5.7°) the two are interchangeable
to <1% even at the pupil edge.

> **High-NA / wide-angle / metasurface caveat.**  For gratings
> deflecting past ~5° (sin θ vs L diverge ~0.5%) or
> metasurfaces with effective period $\Lambda \sim \lambda$
> (where the propagating-order set itself is angle-dependent),
> the paraxial form gives the wrong order direction at the
> percent level.  Switch to the exact form `sin(theta_diff) =
> sin(theta_in) + m * lambda / Lambda` and compute
> `(L, M, N)_diff` directly from `theta_diff` and the azimuth.
> For full metasurface analysis at the per-order level (including
> non-trivial reflected orders and polarisation), use RCWA — see
> [[Diffractive-Optical-Elements]] for the external-solver
> escalation path.

See also: [`trace`](#trace),
[Diffractive Optical Elements](Diffractive-Optical-Elements).

### `trace_prescription`

```python
trace_prescription(prescription, wavelength, semi_aperture=None,
                   field_angle=0.0, num_rings=6, rays_per_ring=36,
                   ray_pattern='rings', n_across=11,
                   include_chief=True, output_filter='all') -> TraceResult
```

Convenience wrapper: builds the surface list from a prescription
dict, generates a ray bundle in the requested pattern, and traces.
The fastest path from "I have a Zemax prescription" to a usable
`TraceResult`.

### `surfaces_from_prescription`

```python
surfaces_from_prescription(prescription) -> list[Surface]
```

Just the conversion step — useful if you want to combine
prescriptions or insert a surface manually before tracing.

`surfaces_from_elements(elements_list)` does the analogous
conversion from the higher-level Optical Designer element list.

---

## Pupil / stop / lens analysis

### `find_stop`

```python
find_stop(surfaces) -> int
```

Index of the aperture stop in the surface list.  By default the
smallest clear-aperture surface; respects an explicit `stop_index`
in the prescription.

### `compute_pupils`

```python
compute_pupils(surfaces, wavelength) -> (entrance, exit)
```

Locate the entrance and exit pupils as `PupilInfo(z, diameter)` —
images of the stop seen from object and image space respectively.

### `first_order_data`

```python
first_order_data(surfaces_or_prescription, wavelength,
                 stop_index=None) -> FirstOrderData
```

Comprehensive paraxial first-order summary in a single call.
Combines [`system_abcd`](#system_abcd), [`compute_pupils`](#compute_pupils),
and the standard focal-length / principal-plane geometry into
one record.

Returned `FirstOrderData` fields:

| Field | Units | Description |
|---|---|---|
| `efl`, `bfl`, `ffl` | m | Focal lengths (EFL = `-1/C`; BFL = last vertex → rear focus; FFL = first vertex → front focus) |
| `ep_z`, `ep_radius` | m | Entrance pupil position (from S0) and radius |
| `xp_z`, `xp_radius` | m | Exit pupil position (from last surface) and radius |
| `pp_object_z` | m | Object principal plane H, from S0 (`efl - ffl`) |
| `pp_image_z` | m | Image principal plane H', from last surface (`bfl - efl`) |
| `fnum` | — | Working f-number `efl / (2 * ep_radius)` |
| `abcd` | (2, 2) | Full system ABCD matrix |
| `stop_index` | `int` | Aperture stop surface index |

Method `summary(units='mm')` returns a printable text block:

```python
import lumenairy as la
p = la.make_singlet(R1=51.68e-3, R2=float('inf'), d=4.1e-3,
                      glass='N-BK7', aperture=12e-3)
fod = la.first_order_data(p, wavelength=587.56e-9)
print(fod.summary())
```

For a plano-convex with the curved surface facing the object,
H sits at the first vertex (zero); H' sits inside the lens.
For symmetric thick equiconvex, H and H' are symmetric about
the lens center.  Used internally by
[`eval_image_plane_wfe`](Function-Reference-Analysis#eval_image_plane_wfe)
to derive the finite-conjugate image distance.

### `find_lenses`

```python
find_lenses(surfaces) -> list[LensInfo]
```

Group surfaces into lens elements (every air-to-glass-to-air
sequence is one lens).  Each `LensInfo` reports vertex z's,
back focal length, principal planes, and a name if present.

### `system_abcd` / `lens_abcd`

```python
system_abcd(surfaces, wavelength) -> 2x2 ndarray
lens_abcd(lens_info, wavelength) -> 2x2 ndarray
```

Paraxial ray-transfer matrices.  `system_abcd_prescription` and
`seidel_prescription` are the prescription-dict equivalents.

### `seidel_coefficients`

```python
seidel_coefficients(surfaces, wavelength, object_distance=inf,
                     stop_index=None, field_angle=0.01) -> (dict, abcd)
```

The five primary monochromatic Seidel coefficients (S1 spherical,
S2 coma, S3 astigmatism, S4 field curvature, S5 distortion) at the
single chief-ray field angle `field_angle`.  The returned dict has
per-surface ``S1`` ... ``S5`` arrays plus a ``total`` sub-dict of
sums plus a ``field_angle`` key so
[`seidel_wfe`](#seidel_wfe) can apply the Petzval ``sigma^2``
scaling automatically.

### `seidel_field_sweep`

```python
seidel_field_sweep(surfaces, wavelength, field_heights, *,
                     object_distance=inf, stop_index=None)
    -> (dict, abcd)
```

Evaluate Seidel sums at a grid of field heights in one call.  Returns a dict with the same keys as
[`seidel_coefficients`](#seidel_coefficients) but stacked:

* Per-surface ``S1`` ... ``S5`` arrays have shape
  ``(N_surfaces, N_fields)``.
* ``total`` dict entries have shape ``(N_fields,)``.
* ``field_heights`` carries the evaluated field angles.

Useful for plotting S1-S5 vs field angle in one call:

```python
import numpy as np, matplotlib.pyplot as plt, lumenairy as la

presc = la.make_singlet(R1=50e-3, R2=np.inf, d=3e-3,
                          glass='N-BK7', aperture=10e-3)
surfaces = la.surfaces_from_prescription(presc)
heights = np.linspace(0, 0.1, 21)
res, _ = la.seidel_field_sweep(surfaces, 1.31e-6, heights)
for k in ('S1', 'S2', 'S3'):
    plt.plot(heights, res['total'][k], label=res['labels'][k])
plt.xlabel('Field angle [rad]'); plt.legend()
```

Scaling laws (verified in
``validation/raytrace/test_seidel_field.py``):
``S1`` and ``S4`` are field-independent; ``S2 ~ h``; ``S3 ~ h²``;
``S5`` is mixed (Petzval-distortion linear part plus
astigmatism-distortion cubic part).

### `seidel_wfe`

```python
seidel_wfe(seidel_or_totals, rho, theta, *,
            field_index=None, field_angle=None) -> ndarray
```

Reconstruct the third-order wavefront error from Seidel totals
using the Welford expansion

```
W = (1/8) S1 rho^4
  + (1/2) S2 rho^3 cos(theta)
  + (1/2) S3 rho^2 cos^2(theta)
  + (1/4) S4 sigma^2 rho^2
  + (1/2) S5 rho cos(theta)
```

S2 / S3 / S5 already encode their field-height scaling via the
chief ray heights traced inside `seidel_coefficients`.  Only S4
(Petzval, computed from curvatures only, field-independent in the
Hopkins convention) needs explicit ``sigma^2`` scaling — read from
``seidel_or_totals['field_angle']`` (single-field result) or
``seidel_or_totals['field_heights'][field_index]`` (sweep result).
Pass ``field_angle=...`` explicitly when feeding a bare totals
dict.

```python
N = 64
x = np.linspace(-1, 1, N); X, Y = np.meshgrid(x, x)
rho = np.sqrt(X**2 + Y**2); theta = np.arctan2(Y, X)
inside = rho <= 1.0

s, _ = la.seidel_coefficients(surfaces, 1.31e-6, field_angle=0.05)
W = la.seidel_wfe(s, rho, theta)
W = np.where(inside, W, np.nan)
plt.imshow(W); plt.colorbar()
```

### `world_surfaces_from_prescription`

```python
world_surfaces_from_prescription(prescription) -> list of Surface
```

Build world-frame surfaces from a prescription that may contain
coordinate breaks (e.g. a folded ``.zmx`` loaded via
``load_zmx_prescription``).  Walks the combined ``coord_breaks`` +
``surfaces`` sequence in ``surf_num`` order, applies Zemax-style
tilts and decenters (PARM 6: ``0`` = decenter then tilt, ``1`` =
tilt then decenter), and emits ``Surface`` objects with
``world_origin`` (m) and ``world_R`` (3×3) populated.

Pair with ``trace_world`` for folded-design ray tracing without
needing to instantiate the GUI's ``SystemModel``:

```python
presc = la.load_zmx_prescription('folded_design.zmx')
wsurfs = la.world_surfaces_from_prescription(presc)
result = la.trace_world(rays, wsurfs, 1.31e-6)
```

For straight (un-folded) prescriptions the result is bit-identical
to ``trace`` on the same prescription -- the world frames just have
identity rotations and cumulative-along-+z origins.

### `paraxial_focus_world`

```python
paraxial_focus_world(world_surfaces, wavelength, *,
                       aperture_radius=None)
    -> (focus_origin, focus_normal)
```

Returns the world-frame ``(focus_origin, focus_normal)`` of the
paraxial image plane.

Traces a chief ray and a paraxial marginal ray with
``trace_world`` and finds the closest-approach point of the two ray
lines in world coordinates.  Robust to mirror reflections and
Zemax-signed post-mirror thicknesses -- the failure mode that a
direct "BFL along last-surface +z" walk has on folded designs.

```python
import lumenairy as la

presc = la.load_zmx_prescription('folded.zmx')
wsurfs = la.world_surfaces_from_prescription(presc)
focus, normal = la.paraxial_focus_world(wsurfs, 1.31e-6)
# focus[0..2] is the world (x, y, z) of the paraxial image-plane vertex
# normal[0..2] is the unit propagation direction at the image
```

For an un-folded singlet:

```python
focus, _ = la.paraxial_focus_world(wsurfs, 1.31e-6)
# focus = (0, 0, last_surface_z + BFL)
```

For a 90-degree fold (periscope or curved-mirror setup):

```python
focus, normal = la.paraxial_focus_world(wsurfs, 1.31e-6)
# normal = (0, 1, 0) or (0, -1, 0) depending on fold direction
# focus is the world (x, y, z) of the paraxial image
```

For systems with strong aberrations the focus location will be
perturbed; use [`through_focus_rms`](#through_focus_rms) /
``find_best_focus`` for non-paraxial focus searches.

---

## Spot / fan diagnostics

### `spot_rms` / `spot_geo_radius`

```python
spot_rms(trace_result) -> float
spot_geo_radius(trace_result) -> float
```

RMS and geometric (largest-radius) spot size at the image plane.
Both ignore failed rays.

### `spot_diagram`

```python
spot_diagram(trace_result, ax=None, ...) -> matplotlib axes
```

Scatter plot of ray positions at the image plane.  Returns a
matplotlib `Axes` for further customisation.

### `ray_fan_data` / `ray_fan_plot`

```python
ray_fan_data(trace_result, axis='y') -> (h, dy)
ray_fan_plot(trace_result, axis='y', ax=None) -> Axes
```

The classical "transverse aberration vs pupil coordinate" plot.
`ray_fan_plot_prescription` builds the fan from a prescription
in one call.

### `opd_fan_data`

```python
opd_fan_data(trace_result, axis='y') -> (h, opd)
```

OPD-vs-pupil-coordinate fan from the OPL accumulated during the
trace.

### `through_focus_rms` / `refocus` / `find_paraxial_focus`

```python
through_focus_rms(trace_result, dz_range, n_samples=51) -> (z, rms)
refocus(trace_result, dz) -> TraceResult
find_paraxial_focus(surfaces, wavelength) -> float
```

Best-focus search.  `through_focus_rms` sweeps the image plane,
`refocus` returns the trace result evaluated at the shifted
plane, `find_paraxial_focus` returns the paraxial back focal
distance.

---

## Wave / ray bridge

### `raytrace_system`

```python
raytrace_system(E_in, prescription, wavelength, dx,
                ray_subsample=8, **kwargs) -> E_out
```

Trace a wave field through a prescription using the same
mechanism as `apply_real_lens_traced`, but with the full kwarg
surface exposed.  Used internally; available as a low-level
escape hatch.

---

## Pretty printing

### `prescription_summary`

```python
prescription_summary(prescription) -> str
```

Human-readable per-surface table — radius, glass, thickness,
clear aperture.  Print this any time you load or build a
prescription to confirm it matches your intent.

### `trace_summary`

```python
trace_summary(trace_result) -> str
```

Per-surface ray statistics: positions, angles, OPL, status counts.

---

## JAX-traceable ray trace

For autodiff-style design optimisation, Lumenairy ships a
functional / immutable JAX variant of the trace pipeline:

### `JaxRayState` / `make_jax_ray_state`

```python
@dataclass(frozen=True)
class JaxRayState:
    x: jax.Array; y: jax.Array; z: jax.Array
    L: jax.Array; M: jax.Array; N: jax.Array
    opd: jax.Array
    alive: jax.Array
    wavelength: float

make_jax_ray_state(x, y, z, L, M, N, wavelength,
                     opd=None, alive=None) -> JaxRayState
```

Immutable container of ray state for JAX tracing.  Replace
`RayBundle`'s in-place mutations with functional updates suitable
for `jax.jit` / `jax.grad`.

### `trace_jax`

```python
trace_jax(state: JaxRayState,
            surfaces: list[Surface],
            wavelength: float,
            output_filter: str = 'last') -> JaxRayState
```

JAX-traceable version of `trace`.  Same surface model, same
Snell's law / Newton-Raphson intersection — but every operation
is functional so the entire trace is differentiable via
`jax.grad` for design optimisation.

### `jax_state_to_raybundle` / `raybundle_to_jax_state`

```python
jax_state_to_raybundle(state: JaxRayState) -> RayBundle
raybundle_to_jax_state(bundle: RayBundle) -> JaxRayState
```

Conversion utilities for bridging between NumPy `RayBundle`
(mutable, fast) and `JaxRayState` (functional, differentiable).
Use them at the boundaries of a JAX-jitted optimisation loop.

See `validation/test_raytrace.py` (the
``test_trace_jax_vs_numpy_*`` family of tests) for the
agreement against NumPy `trace` (< 1 nm position, < 1 nm OPD on
a moderate aspheric singlet).

---

## World-frame trace + element bridge

### `trace_world`

```python
trace_world(rays: RayBundle, surfaces: list[Surface],
              wavelength: float, **kwargs) -> TraceResult
```

Sequential ray trace in the **global / world** coordinate frame
(as opposed to `trace`, which advances along the chained
surface-local frames).  Each `Surface` must have its
`world_origin` and `world_R` fields populated (e.g., via a
folded-system unfold step).  Useful when modelling tilted,
decentered, or off-axis-mirror prescriptions where the
sequential-local picture loses geometric meaning.

See also [[Guide Folded Designs]] for the end-to-end recipe that
chains `world_surfaces_from_prescription` → `trace_world` →
`paraxial_focus_world`.

### `surfaces_from_elements`

```python
surfaces_from_elements(
    elements: list, wavelength: float, **kwargs,
) -> list[Surface]
```

Convert a high-level element list (the format used by the
GUI's `SystemModel` and the `to_prescription()`-style export
flow) into the `Surface` list `trace()` consumes.  Complements
`surfaces_from_prescription` (dict-input) for callers that
already have element objects in hand.

---

## See also

- [[Function Reference Lenses]] — wave-side lens functions
  (`apply_real_lens_traced` is the integration point).
- [[Function Reference Backend]] — `array_namespace`,
  `to_backend`, FFT / RNG dispatch.
- [Validation and Accuracy / Inter-library cross-validation](Validation-and-Accuracy#inter-library-cross-validation) — cross-library OPD agreement
  (Lumenairy vs OPDPy / rayoptics / Optiland / Zemax) across
  13 lens forms.
- The `lumenairy.through_focus` module has higher-level
  through-focus / tolerancing helpers (`through_focus_scan`,
  `tolerancing_sweep`, `monte_carlo_tolerancing`) — see
  [[Function Reference]].
- `validation/test_raytrace.py` and the
  `validation/raytrace_zemax/` files in the repo — round-trip
  tests against Zemax reference traces.
