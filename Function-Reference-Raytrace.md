# Function Reference — Geometric Ray Tracing

The `lumenairy.raytrace` module is a self-contained sequential
ray tracer built around three dataclasses (`RayBundle`, `Surface`,
`TraceResult`) plus a long list of helper functions for common
ray patterns, post-trace metrics, and bridging to the wave-optics
side of the library.

The ray tracer is what powers `apply_real_lens_traced`'s
per-pixel OPD computation, but it is fully usable on its own —
think of it as a lightweight version of Zemax's sequential mode.

**What a sequential ray tracer physically does.**  It launches a
fan or grid of light rays from the pupil, then walks each ray
surface-by-surface, bending it at every glass interface by Snell's
law (in vector form) and adding up the optical path length it
accumulates along the way.  Two numbers fall out of that bookkeeping
and drive almost every metric on this page:

- **Where the rays *land*** at the image plane is the blur spot.
  Their scatter is the geometric point-spread function — see
  [`spot_rms`](#spot_rms--spot_geo_radius), [`spot_diagram`](#spot_diagram).
- **The spread of their *path lengths*** is the wavefront error.
  A perfect lens delivers every ray with the same optical path
  (a spherical converging wavefront); the disagreement is the OPD —
  see [`opd_fan_data`](#opd_fan_data), [`seidel_wfe`](#seidel_wfe).

So every downstream diagnostic — spot RMS, OPD fan, Seidel sums — is
ultimately measuring *the disagreement between where the rays land /
how far they travel and where a perfect lens would have put them*.

> **Input-type cheat-sheet.**  Most *analysis* helpers
> (`ray_fan_data`, `opd_fan_data`, `through_focus_rms`,
> `seidel_coefficients`, `compute_pupils`, `system_abcd`) take a
> **surface list + `wavelength`** (plus a `semi_aperture` for the fan
> family) and trace internally — you hand them the *optics*, not a
> trace.  The *spot / diagram* helpers (`spot_rms`,
> `spot_geo_radius`, `spot_diagram`) take a **`TraceResult`** you
> already produced.  The `*_prescription` twins accept a prescription
> dict directly.  Keeping this split in mind avoids the most common
> "wrong first argument" mistake.

## Data model

| Class | Holds |
|---|---|
| `RayBundle` | a stack of rays as parallel arrays: `(x, y, z, L, M, N, wavelength, alive, opd, error_code)` |
| `Surface` | one surface in a sequential system: radius, conic, asphere coeffs, glass before/after, thickness, plus biconic / freeform / BSDF / coordinate-break fields (see below) |
| `TraceResult` | `surfaces`, `ray_history` (a `RayBundle` after each surface), `input_rays`, `wavelength`; the `image_rays` property and `rays_at(i)` method |
| `LensInfo` | summary of one detected lens element: `abcd`, `efl`, `bfl`, `ffl`, `principal_planes` (an `(H, H')` tuple), `thickness`, `start_index`, `end_index`, `label` |
| `PupilInfo` | entrance / exit pupil location and **radius**: `ep_z`, `ep_radius`, `xp_z`, `xp_radius`, `stop_index` |

`RayBundle` stores `opd` (the accumulated optical path length [m]; **there is no `opl` field** — that is the same quantity under a different name) and a per-ray `error_code`.  `alive` is a derived boolean mask with the invariant `alive == (error_code == RAY_OK)`.  `TraceResult` has **no** spot / RMS / OPD accessor methods — those live as free functions (`spot_rms`, `opd_fan_data`, …); a `TraceResult` is just the raw per-surface ray history.  `RayBundle.to_jax_state()` returns the differentiable `JaxRayState` twin (see [JAX-traceable ray trace](#jax-traceable-ray-trace)).

**`Surface` extended fields.**  Beyond the rotationally-symmetric
`radius` / `conic` / `aspheric_coeffs`, a `Surface` also supports:

- **Biconic / anamorphic** — `radius_y`, `conic_y`, `aspheric_coeffs_y`
  (set these to give each axis its own curvature).
- **Freeform departure** — `freeform` (a dict with `kind` ∈
  `'xy_polynomial'` / `'zernike'` / `'chebyshev'` plus coefficients;
  normals are taken by finite difference).
- **BSDF** — `bsdf`, a scatter model for stray-light analysis (does
  not affect the specular trace).
- **Coordinate break** — `is_coordbrk`, `tilt_x_deg` / `tilt_y_deg` /
  `tilt_z_deg`, `decenter_x_m` / `decenter_y_m`, `coordbrk_order`
  (Zemax-style decenter/tilt order: `0` = decenter-then-tilt, `1` =
  tilt-then-decenter).  A coord-break surface is a pure frame
  transform — no intersection or refraction.
- **World frame** — `world_origin`, `world_R` (populated by the
  world-frame builder for folded designs; see
  [Folded / world-frame designs](#folded--world-frame-designs)).
- **Stop flag** — `is_stop` marks the aperture stop (see
  [`find_stop`](#find_stop)).

Per-ray diagnostic codes (in `RayBundle.error_code`; the matching
`alive` bit is `False` for any non-`RAY_OK` code).  Codes are
**first-failure-wins** — once a ray is killed, downstream surfaces
do not overwrite the root cause:

- `RAY_OK` (0) — passed through normally
- `RAY_TIR` (1) — total internal reflection at a surface
- `RAY_APERTURE` (2) — clipped by a clear aperture (`semi_diameter`)
- `RAY_MISSED_SURFACE` (3) — no real intersection (sag too steep, ray off-axis)
- `RAY_NAN` (4) — numerical failure (NaN/Inf)
- `RAY_EVANESCENT` (5) — diffraction order does not propagate
  (`L'² + M'² > 1` after a grating k-shift); set by
  [`apply_doe_phase_traced`](#apply_doe_phase_traced)

Use [`trace_summary`](#trace_summary) for the per-code breakdown.

## Quick chooser

| You want… | Use |
|---|---|
| One ray | [`make_ray`](#make_ray) |
| A 1-D ray fan across the pupil | [`make_fan`](#make_fan) |
| A ring of rays at a fractional pupil radius | [`make_ring`](#make_ring) |
| A 2-D ray grid (square / circular) | [`make_grid`](#make_grid) |
| Concentric rings (good for spot diagrams) | [`make_rings`](#make_rings) |
| Trace through a `surfaces` list | [`trace`](#trace) |
| Split rays into grating diffraction orders | [`apply_doe_phase_traced`](#apply_doe_phase_traced) |
| Do all of the above for a full prescription | [`trace_prescription`](#trace_prescription) |
| Sanity-check a prescription before tracing | [`validate_prescription`](#validate_prescription) |
| Convert a prescription to `Surface` objects | [`surfaces_from_prescription`](#surfaces_from_prescription) |
| Find the aperture stop in a surface list | [`find_stop`](#find_stop) |
| Find the entrance / exit pupil | [`compute_pupils`](#compute_pupils) |
| Single-call paraxial summary (EFL, BFL, EP, XP, H, H') | [`first_order_data`](#first_order_data) |
| One-liner f/#, FoV, optical invariant | [`f_number`](#paraxial-one-liners), [`field_of_view`](#paraxial-one-liners), [`optical_invariant`](#paraxial-one-liners) |
| Detect lens elements in a surface list | [`find_lenses`](#find_lenses) |
| ABCD matrix of a system or one lens | [`system_abcd`](#system_abcd--lens_abcd), [`lens_abcd`](#system_abcd--lens_abcd) |
| Seidel coefficients (S1–S5), on-axis | [`seidel_coefficients`](#seidel_coefficients) |
| Seidel coefficients at multiple field heights | [`seidel_field_sweep`](#seidel_field_sweep) |
| Reconstruct W(rho, theta) from Seidel sums | [`seidel_wfe`](#seidel_wfe) |
| Folded / world-frame designs | [Folded / world-frame designs](#folded--world-frame-designs) |
| Spot diagram metrics | [`spot_rms`](#spot_rms--spot_geo_radius), [`spot_geo_radius`](#spot_rms--spot_geo_radius), [`spot_diagram`](#spot_diagram) |
| Ray-fan / OPD-fan plots | [`ray_fan_data`](#ray_fan_data--ray_fan_plot), [`ray_fan_plot`](#ray_fan_data--ray_fan_plot), [`opd_fan_data`](#opd_fan_data) |
| Best-focus refocus / through-focus RMS | [`refocus`](#through_focus_rms--refocus--find_paraxial_focus), [`through_focus_rms`](#through_focus_rms--refocus--find_paraxial_focus), [`find_paraxial_focus`](#through_focus_rms--refocus--find_paraxial_focus) |
| Pretty-print a prescription | [`prescription_summary`](#prescription_summary) |
| Pretty-print a trace summary | [`trace_summary`](#trace_summary) |
| Sample a wave field into a ray bundle | [`rays_from_field`](#rays_from_field) |
| Ray-trace a `propagate_through_system` element list | [`raytrace_system`](#raytrace_system) |
| Bridge rays into HFPI / GBD propagators | [`ray_to_path`](#bundle-interop), [`ray_to_beamlet`](#bundle-interop) |

---

## Building rays

### `make_ray`

```python
make_ray(x=0.0, y=0.0, L=0.0, M=0.0, *, wavelength) -> RayBundle
```

A single ray at position `(x, y)` with direction cosines
`(L, M, N=√(1-L²-M²))`.  Wavelength in metres.

> **`wavelength` is keyword-only and has NO default here.**  You
> must call `make_ray(..., wavelength=1.31e-6)`.  This is the one
> bundle factory that forces an explicit wavelength — the fan / ring
> / grid / rings factories below all default `wavelength=550e-9`.
> The asymmetry is deliberate: a single hand-placed ray is usually
> part of a deliberate setup where guessing 550 nm would be a silent
> trap, whereas the pattern factories are convenience constructors.

### `make_fan`

```python
make_fan(axis='y', semi_aperture=12.7e-3, n_rays=21,
         field_angle=0.0, wavelength=550e-9) -> RayBundle
```

1-D fan across the pupil along `axis` (`'x'` or `'y'`).  All
rays start at the entrance plane with the same field angle (in
the orthogonal axis).  This is the per-pupil sampling pattern that
[`ray_fan_data`](#ray_fan_data--ray_fan_plot) builds internally for the classic
transverse-aberration plot — use `make_fan` directly when you want
to `trace` a fan yourself.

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

- `'square'` — the full `n_across × n_across` rectangular grid.
- `'circular'` — only the rays whose `(x, y)` fall inside the
  inscribed pupil circle (the corners of the square grid are
  dropped).

These are the only two patterns supported.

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
trace(rays, surfaces, wavelength, output_filter='all',
      surface_diffraction=None) -> TraceResult
```

The core sequential ray trace.  Iterates each ray through every
surface in `surfaces`, refracting at each interface using Snell's
law in vector form, accumulating optical path length into each
ray's `opd`.  Handles spheres, conics, even-aspheres, and biconics;
vignetting via `semi_diameter`; decenter and tilt per surface.

- **`output_filter`** — controls *what per-surface state is kept* in
  `result.ray_history`, not which rays survive (rays are never
  dropped — vignetted rays stay in the bundle with `alive=False`):
  - `'all'` (default) — save a `RayBundle.copy()` after **every**
    surface (full per-surface history).
  - `'last'` — save only the final post-last-surface bundle (a
    one-element `ray_history`).  Memory-lean: `result.image_rays`
    still works, but `rays_at(i)` for earlier surfaces raises.  This
    is what `apply_real_lens_traced` uses at large grids to avoid
    gigabytes of transient copies.
  - a **callable** `fn(rays, surf, index) -> Any` — its return value
    is appended to `ray_history` (return `None` to skip), e.g. to
    record only `(x, y, opd)` per surface.

  There is no `'ok'` / `'image'` option.
- **`surface_diffraction`** — optional `{i: (order_x, order_y,
  period_x, period_y)}` dict that turns surface `i` into a grating:
  after refraction at that surface each ray gets the diffractive
  angular kick `L += order_x·λ/period_x`, `M += order_y·λ/period_y`
  (the same kick as [`apply_doe_phase_traced`](#apply_doe_phase_traced)),
  applied **in place** so the rays continue through the post-surface
  optics already diffracted.  `period_y` may be `np.inf` (1-D
  grating); orders may be half-integer; orders that turn evanescent
  are flagged `RAY_EVANESCENT`.

`result.ray_history[i]` (equivalently `result.rays_at(i)`) is the
`RayBundle` **after** surface `i`; `result.image_rays` is the final
image-plane bundle.  Each bundle's per-ray arrays have shape
`(N_rays,)`, so `result.image_rays.x[k]` is the x-coordinate of ray
`k` at the image plane.

### `apply_doe_phase_traced`

```python
apply_doe_phase_traced(rays, order_x, order_y=0, *,
                       period_x, period_y=None,
                       wavelength=None) -> RayBundle
```

Apply a thin-grating / DOE diffraction-order direction shift to a ray
bundle.

A grating or DOE gives each ray a
sideways *kick* in angle.  The size of that kick is proportional to
the diffraction order $m$ and inversely proportional to the line
spacing $\Lambda$ (the period): finer gratings (smaller period) and
longer wavelengths kick harder.  Each ray's transverse direction
cosines just have that kick *added* to them:

$$
L_\text{new} = L + \frac{m_x \lambda}{\Lambda_x},
 \qquad
 M_\text{new} = M + \frac{m_y \lambda}{\Lambda_y}
$$

`N` is recomputed from the unit-vector constraint

$$
L^2 + M^2 + N^2 = 1 .
$$

Orders for which
$L_\text{new}^2 + M_\text{new}^2 > 1$ are **evanescent** — the kick
would demand a transverse direction steeper than grazing, i.e. a ray
with no real forward (z) component, so the order cannot physically
propagate.  Those rays are flagged `alive=False` with
`error_code = RAY_EVANESCENT`.

Ray positions `(x, y, z)` and the `opd` accumulator are *not*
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
form:

$$
\sin\theta_\text{diff} - \sin\theta_\text{in} = \frac{m \lambda}{\Lambda}
\qquad\text{expressed as}\qquad
L_\text{new} = L_\text{in} + \frac{m \lambda}{\Lambda} .
$$

This is the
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
                   image_distance=None) -> TraceResult
```

Convenience wrapper: builds the surface list from a prescription
dict, generates a ray bundle in the requested pattern, and traces.
The fastest path from "I have a Zemax prescription" to a usable
`TraceResult`.

- **`ray_pattern`** — `'rings'` (default; uses `num_rings` /
  `rays_per_ring`), `'grid'` (uses `n_across`, circular), or
  `'fan_xy'` (crossed tangential + sagittal fans).
- **`semi_aperture`** — if `None`, taken from
  `prescription['aperture_diameter'] / 2`.
- **`image_distance`** — if given, appends a flat image-plane surface
  at that distance after the last prescription surface, so the spot
  is evaluated at exactly that plane.

### `validate_prescription`

```python
validate_prescription(prescription, *, strict=True) -> list[(str, str)] | None
```

Sanity-check a prescription dict *before* tracing.  Catches the
common mistakes (missing `'surfaces'` / `'thicknesses'` keys, a
length mismatch between them, a non-finite or missing `radius`,
empty `glass_before` / `glass_after`, a non-positive
`aperture_diameter`) that would otherwise surface much later as a
cryptic `KeyError` / `IndexError` deep inside `trace` — or, worse,
be silently accepted.  With `strict=True` (default) it raises
`ValueError` on the first problem; with `strict=False` it returns a
list of `(key, reason)` tuples (empty list = valid) so a caller can
decide whether to proceed.

### `surfaces_from_prescription`

```python
surfaces_from_prescription(prescription) -> list[Surface]
```

Just the conversion step — useful if you want to combine
prescriptions or insert a surface manually before tracing.

`surfaces_from_elements(elements, wavelength)` does the analogous
conversion from the higher-level Optical Designer element list (it
requires `wavelength` because element glasses are resolved at that
wavelength; see [World-frame trace + element bridge](#surfaces_from_elements)).

---

## Pupil / stop / lens analysis

### `find_stop`

```python
find_stop(surfaces) -> int
```

Index of the aperture stop in the surface list.  Dispatch order:

1. The first surface with `is_stop=True` (multiple flagged surfaces
   emit a `RuntimeWarning` and the earliest wins).
2. Otherwise the first surface with a **finite** `semi_diameter`
   (a legacy fallback — note this is *not* the smallest aperture,
   just the first declared one).
3. Otherwise surface 0, with a `UserWarning` for multi-surface
   systems (the guess is almost certainly wrong — flag the real
   stop with `is_stop=True`).

It keys off the per-surface `is_stop` flag, not a `stop_index`
prescription field.

### `compute_pupils`

```python
compute_pupils(surfaces, wavelength, stop_index=None) -> PupilInfo
```

Locate the entrance and exit pupils, returned as a **single**
`PupilInfo` with fields `ep_z`, `ep_radius`, `xp_z`, `xp_radius`,
`stop_index` (positions and **radii** — not diameters, and not
separate entrance/exit objects).  `ep_z` is measured from
`surfaces[0]`, `xp_z` from `surfaces[-1]`.  Computed by imaging the
aperture stop through the pre- and post-stop sub-system ABCDs — no
ray tracing needed.  `stop_index` defaults to [`find_stop`](#find_stop).

**What the pupils physically are.**  The **entrance pupil** is the
image of the aperture stop *as seen from object space* — the
effective "window" the incoming light aims at.  The **exit pupil**
is the image of that same stop *in image space* — the window the
converging light appears to emerge from.  This is why the working
f-number is `EFL / (2 · ep_radius)`, and why the fan helpers launch
the chief ray through the **centre of the entrance pupil**: the
chief ray is, by definition, the ray that passes through the stop
centre, so referencing aberrations to it is referencing them to the
geometric centre of the beam.

### `first_order_data`

```python
first_order_data(surfaces_or_prescription, wavelength,
                 stop_index=None) -> FirstOrderData
```

Comprehensive paraxial first-order summary in a single call.
Combines [`system_abcd`](#system_abcd--lens_abcd), [`compute_pupils`](#compute_pupils),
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

**What the principal planes physically mean.**  `pp_object_z` (H)
and `pp_image_z` (H′) are the two "effective lens planes" where a
thick or compound system behaves *exactly* like an ideal thin lens
of focal length EFL.  Measure object and image distances from these
planes (not from the glass vertices) and the simple thin-lens
formula

$$
\frac{1}{f} = \frac{1}{s'} - \frac{1}{s}
$$

works again — H and H′ tell you *where
the effective lens actually sits*.  For a plano-convex with the
curved surface facing the object, H sits at the first vertex (zero)
and H′ sits inside the lens; for a symmetric thick equiconvex, H and
H′ are symmetric about the lens centre.  Used internally by
[`eval_image_plane_wfe`](Function-Reference-Analysis#eval_image_plane_wfe)
to derive the finite-conjugate image distance.

### `find_lenses`

```python
find_lenses(surfaces, wavelength) -> list[LensInfo]
```

Group surfaces into lens elements (every air-to-glass-to-air
sequence is one lens; cemented multi-element blocks stay grouped,
and free-standing mirrors become their own single-surface element).
Requires `wavelength` because each element's power is resolved
through its glass dispersion.  Each `LensInfo` reports the
`abcd` matrix, `efl` / `bfl` / `ffl`, the `principal_planes`
`(H, H')` tuple, `start_index` / `end_index`, and a `label`.

### `system_abcd` / `lens_abcd`

```python
system_abcd(surfaces, wavelength) -> (M, efl, bfl, ffl)
lens_abcd(lens, wavelength, *, start=None, end=None,
          label=None, surfaces=None) -> LensInfo
```

Paraxial ray-transfer matrices.

- **`system_abcd`** returns a **4-tuple**: the 2×2 matrix `M = [[A,
  B], [C, D]]` *plus* the derived `efl` (`= -1/C`), `bfl`, and `ffl`
  — not a bare matrix.  Unpack with `M, efl, bfl, ffl =
  system_abcd(...)`.
- **`lens_abcd`** accepts a prescription dict, a `Surface` list (use
  `start` / `end` to slice one element out of a full system), a
  single `Surface`, or a `LensInfo` (then pass the original
  `surfaces=` it was derived from), and returns a `LensInfo` — not a
  bare matrix.

`system_abcd_prescription(prescription, wavelength)` and
`seidel_prescription(prescription, wavelength, ...)` are the
prescription-dict convenience twins (`system_abcd_prescription`
returns the same `(M, efl, bfl, ffl)` 4-tuple; `seidel_prescription`
mirrors [`seidel_coefficients`](#seidel_coefficients)).

### Paraxial one-liners

For quick first-order numbers without assembling a full
`FirstOrderData`, the `paraxial` helpers each answer one question:

```python
f_number(prescription, wavelength) -> float
field_of_view(prescription, wavelength,
              sensor_half_height_m=None) -> (half_fov_rad, half_fov_obj_m)
optical_invariant(efl, f_number_val,
                  pupil_diameter_m=None, field_height_m=0.0) -> float
defocus_waves_to_zernike(defocus_waves) -> float
astigmatism_waves_to_zernike(astig_waves) -> float
```

- **`f_number`** — paraxial `EFL / D_pupil` (returns `inf` for a
  degenerate zero-aperture / zero-EFL prescription).
- **`field_of_view`** — returns both the angular half-FoV [rad] and
  the object-space linear half-FoV [m]; pass `sensor_half_height_m`
  for the infinite-conjugate (collimated) case.
- **`optical_invariant`** — the Lagrange invariant
  $H = (D/2)\cdot(h/f)$, the conserved "throughput" quantity that
  underlies the Seidel field scaling.
- **`defocus_waves_to_zernike`** / **`astigmatism_waves_to_zernike`**
  — convert a geometric defocus / astigmatism magnitude (in waves)
  to its OSA Zernike coefficient ($c_{(2,0)} = \text{defocus}/2\sqrt3$,
  $c_{(2,2)} = \text{astig}/\sqrt6$).

### `seidel_coefficients`

```python
seidel_coefficients(surfaces, wavelength, object_distance=inf,
                     stop_index=None, field_angle=0.01) -> (dict, abcd)
```

The five primary monochromatic Seidel coefficients (S1 spherical,
S2 coma, S3 astigmatism, **S4 Petzval (field curvature)**, S5
distortion) at the single chief-ray field angle `field_angle`.
(The code's `res['labels']` dict names S4 `'Petzval'` — the wiki
text matches it here so cross-references agree.)  The returned dict
has per-surface ``S1`` ... ``S5`` arrays plus a ``total`` sub-dict
of sums, a ``labels`` dict, per-surface ``y_marginal`` /
``y_chief`` ray heights, the ``stop_index`` used, and the
``field_angle`` and ``lagrange_invariant`` keys so
[`seidel_wfe`](#seidel_wfe) can apply the Petzval $H^2$ scaling
automatically.

**What this means physically / when to reach for it.**  The five
Seidel sums are a closed-form **aberration budget** computed from
paraxial ray data alone (a marginal ray and a chief ray) — *no full
ray trace required*.  They tell you *which* aberration each surface
contributes (spherical, coma, astigmatism, field curvature,
distortion) and *how* it scales with field height — invaluable for
diagnosing which surface to bend or where to put the stop, far
faster than eyeballing a spot diagram.  The field-scaling pattern is
the key intuition: S1 and S4 are flat in field (on-axis spherical
and field curvature don't grow with how far off-axis you look),
while S2 ~ $h$, S3 ~ $h^2$, S5 ~ $h^3$ grow with field.  *This is
exactly why off-axis image points blur differently than on-axis
ones* — and why you read S2/S3/S5 first when an edge-of-field point
looks worse than the centre.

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
using the Hopkins / Welford expansion (in Lagrange-invariant $H^2$
form, with the field-curvature DC term written explicitly):

$$
W(\rho,\theta)
 = \tfrac{1}{8} S_1 \rho^4
 + \tfrac{1}{2} S_2 \rho^3\cos\theta
 + \tfrac{1}{2} S_3 \rho^2\cos^2\theta
 + \tfrac{1}{4} S_3 \rho^2
 + \tfrac{1}{4} S_4 H^2 \rho^2
 + \tfrac{1}{2} S_5 \rho\cos\theta
$$

where $H = n_0 y_c u_m - n_0 y_m u_c$ is the Lagrange invariant
(computed inside `seidel_coefficients` and carried as the
`lagrange_invariant` key).  Two details that distinguish this from
the textbook five-term shorthand:

- **The $\tfrac{1}{4} S_3 \rho^2$ DC term** is the field-curvature
  companion to the astigmatism term: Welford eq. 7.11 writes the
  rotationally-symmetric (defocus-like) part as $\tfrac{1}{4}(S_3 +
  S_4) \rho^2$, so the astigmatism coefficient $S_3$ contributes
  *both* a $\cos^2\theta$ term and a DC term.  Omitting it drops the
  symmetric field-curvature defocus that $S_3$ carries.
- **The Petzval term uses $H^2$, not a bare $\sigma^2$.**  $S_4$ is
  the field-independent Hopkins Petzval sum (computed from curvatures
  alone), so it is the only term that needs explicit field scaling —
  multiplied by the *Lagrange invariant squared* $H^2$.  $H^2$ equals
  $f_\text{eff}^2 \sigma^2$ only in the small-angle, infinite-conjugate
  limit; using $H^2$ keeps it correct for finite-conjugate and
  stop-shifted systems.  S1, S2, S3, S5 already encode their
  field-height powers via the chief-ray heights traced inside
  `seidel_coefficients`.

The field angle for the $H^2$ scaling is read from
``seidel_or_totals['field_angle']`` (single-field result) or
``seidel_or_totals['field_heights'][field_index]`` (sweep result);
pass ``field_angle=...`` explicitly when feeding a bare totals dict.
(If the dict carries `lagrange_invariant`, $H^2$ is taken directly;
if only `abcd` is present, $H \approx f_\text{eff} \sigma$ is
recovered from it; a bare totals dict falls back to $\sigma^2$ with a
one-time `RuntimeWarning`.)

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

---

## Spot / fan diagnostics

### `spot_rms` / `spot_geo_radius`

```python
spot_rms(result) -> (rms, (cx, cy))
spot_geo_radius(result) -> float
```

Spot size at the image plane from a `TraceResult`.  `spot_rms`
returns a **tuple** of the RMS spot radius [m] *and* the spot
centroid `(cx, cy)` [m] — not a bare float.  `spot_geo_radius`
returns the geometric (largest-radius) spot size [m] as a float.
Both ignore failed (vignetted / TIR) rays.

### `spot_diagram`

```python
spot_diagram(result, ax=None, title=None, units='um', **kwargs) -> (fig, ax)
```

Scatter plot of ray positions at the image plane from a
`TraceResult`.  Returns a `(Figure, Axes)` **pair** (the existing
axes is reused if you pass `ax=`).  An Airy-disc circle is drawn for
reference.

### `ray_fan_data` / `ray_fan_plot`

```python
ray_fan_data(surfaces, wavelength, semi_aperture,
             field_angle=0.0, n_rays=101) -> (py, ey, px, ex)
ray_fan_plot(surfaces, wavelength, semi_aperture,
             field_angles=None, n_rays=101, ax=None,
             units='um') -> (fig, (ax_tangential, ax_sagittal))
```

The classical "transverse aberration vs pupil coordinate" plot.
Unlike the spot helpers, these take a **surface list +
`wavelength` + `semi_aperture`** and trace internally (they are *not*
fed a `TraceResult`).  `ray_fan_data` returns **both** fans as a
4-tuple: the normalised tangential pupil coordinate `py` and its
transverse Y error `ey` [m], then the sagittal `px` / `ex` [m] —
each referenced to the chief ray (launched through the entrance-pupil
centre for off-axis fields).  `ray_fan_plot` takes a *list* of
`field_angles` and returns `(Figure, (ax_t, ax_s))` — a tangential
and a sagittal axes, not a single one.
`ray_fan_plot_prescription(prescription, wavelength, field_angles=None,
n_rays=101, units='um')` builds the fan from a prescription dict in
one call.

### `opd_fan_data`

```python
opd_fan_data(surfaces, wavelength, semi_aperture,
             field_angle=0.0, n_rays=101) -> (py, opd_y, px, opd_x)
```

OPD-vs-pupil-coordinate fan, also from a **surface list +
`wavelength` + `semi_aperture`**.  Returns the tangential
(`py`, `opd_y`) and sagittal (`px`, `opd_x`) fans; the OPD is
**in waves** (the accumulated path is divided by `wavelength`) and
is referenced to the chief ray's path length.  This is the literal
"how much does each ray's path length disagree with the chief ray's"
measurement — i.e. the wavefront-error profile across the pupil.

### `through_focus_rms` / `refocus` / `find_paraxial_focus`

```python
through_focus_rms(surfaces, wavelength, semi_aperture, focus_shifts,
                  field_angle=0.0, num_rings=6,
                  rays_per_ring=36) -> (shifts, rms_values, best_shift)
refocus(result, delta_z, wavelength=None) -> TraceResult
find_paraxial_focus(surfaces, wavelength) -> float
```

Best-focus search.

- **`through_focus_rms`** takes a **surface list** (not a
  `TraceResult`) and an explicit `focus_shifts` array of *absolute
  image distances* [m] from the last vertex (e.g.
  `bfl + np.linspace(-1e-3, 1e-3, 51)`).  It traces once and uses
  `refocus` for each shift, returning the `shifts` array, the
  `rms_values` at each, and the `best_shift` (the distance of minimum
  RMS).
- **`refocus`** projects a previous trace's final bundle to a plane
  `delta_z` downstream of the last vertex (signed — negative moves
  toward the lens) and returns a new `TraceResult`.  It is a
  closed-form straight-line transfer, so it is orders of magnitude
  cheaper than re-tracing — which is why `through_focus_rms` is fast.
  The optional `wavelength` resolves the image-space index (defaults
  to `result.wavelength`).
- **`find_paraxial_focus`** returns the paraxial back focal distance
  [m].

---

## Wave / ray bridge

This section collects the functions that move *between* the
geometric ray world and the wave / propagator worlds: the
element-list ray tracer ([`raytrace_system`](#raytrace_system)), the
field → rays sampler ([`rays_from_field`](#rays_from_field)), and the
ray ↔ propagator-bundle converters ([Bundle interop](#bundle-interop)).

### `raytrace_system`

```python
raytrace_system(elements, wavelength, semi_aperture=None,
                field_angle=0.0, num_rings=6, rays_per_ring=36,
                ray_pattern='rings', n_across=11,
                image_distance=None) -> (TraceResult, list[Surface])
```

The **geometric-optics counterpart to
`propagate_through_system`**.  It accepts the *same element-list
format* that `propagate_through_system` consumes (an aperture / lens
/ gap element list — **not** an `E_in` field, prescription, or `dx`),
converts it to a sequential surface list with
[`surfaces_from_elements`](#surfaces_from_elements), generates a ray
bundle in the requested pattern, traces, and returns a
`(TraceResult, surfaces)` tuple — the converted surface list comes
back so you can run further analysis on it.  If `image_distance` is
`None` it appends an image plane at the paraxial back focal length;
if `semi_aperture` is `None` it infers one from the first
finite-aperture element.

This lets you ray-trace exactly the system you wave-propagate, for
quick geometric cross-validation.  (The "push a wave field *through*
a prescription" role belongs to `apply_real_lens_traced` — see
[[Function-Reference-Lenses]] — not to this function.)

### `rays_from_field`

```python
rays_from_field(E, *, dx, wavelength, dy=None, n_rays=200,
                placement='cdf', angle_method='complex_gradient',
                intensity_threshold=1e-4, z0=0.0,
                random_state=None) -> RayBundle
```

The **wave → ray on-ramp**: sample a complex field `E` into a cloud
of geometric rays so a diffraction result can be handed to the ray
tracer.  Intuitively it does two things — it puts rays
*where the light is bright* and aims each ray *along the local phase
tilt*:

- **Position** is drawn from the field's intensity $|E|^2$
  (Monte-Carlo from the intensity CDF by default, `placement='cdf'`;
  `'rejection'` for non-separable intensities, `'uniform'` for a
  deterministic fan).  Brighter pixels get more rays.
- **Direction** comes from the local phase gradient
  $\mathbf{k}_\perp = \nabla\phi$ via the paraxial mapping
  $(L, M) = (k_x, k_y)/k_0$ — a steeper phase tilt makes a
  steeper ray.  `angle_method='complex_gradient'` (default) computes
  $\mathbf{k}_\perp = \operatorname{Im}(\nabla E / E)$ and avoids
  phase unwrapping (singularity-safe near vortex cores).
- Components with transverse $k > k_0$ are evanescent and flagged
  `RAY_EVANESCENT` / `alive=False`; the OPD is seeded with
  $\phi/k_0$ so geometric OPD accumulation continues from the
  wave-optical state.

This is the natural counterpart to the ray → wave path, and together
with the converters below it is how a diffraction field flows into a
geometric trace.

### Bundle interop

```python
ray_to_path(ray_bundle, *, weights=None) -> PathBundle
ray_to_beamlet(ray_bundle, *, wavelength, waist0, amplitude=None) -> BeamletBundle
path_to_ray(path_bundle) -> RayBundle
```

Convert a `RayBundle` into the bundle types the Monte-Carlo (HFPI)
and Gaussian-beamlet (GBD) propagators consume, and back:

- **`ray_to_path`** — attach a complex per-path `weights` amplitude
  (default `1+0j`) and produce an HFPI `PathBundle`.  The standard
  hand-off when switching from a geometric trace into an HFPI
  Monte-Carlo accumulation.  `RayBundle.opd` maps to `PathBundle.opl`.
- **`ray_to_beamlet`** — make each ray the central base ray of a
  Gaussian beamlet of waist `waist0` [m], with the complex
  Q-parameter seeded at the waist plane ($-i/z_R$, Rayleigh range
  $z_R = \pi w_0^2 / \lambda$).  Use when entering a GBD coherent-
  recombination workflow.
- **`path_to_ray`** — drop an HFPI `PathBundle`'s complex weight and
  recover its geometric `RayBundle` core (for piping paths into a
  downstream geometric trace).

The `BundleProtocol` structural type captures the shared
positions / directions interface these converters operate on.  See
[[Function-Reference-Lenses]] and the HFPI / GBD propagator
references for the destinations.

---

## Pretty printing

### `prescription_summary`

```python
prescription_summary(prescription, wavelength, units='mm') -> None
```

**Prints** (does not return) a human-readable system summary —
name, wavelength, surface count, EFL / BFL / FFL, the ABCD matrix,
and the aperture / f-number.  Call this any time you load or build a
prescription to confirm it matches your intent.  Requires
`wavelength` (the focal lengths are dispersion-resolved at it).

### `trace_summary`

```python
trace_summary(trace_result, units='mm') -> None
```

**Prints** (does not return) post-trace statistics: wavelength,
surface count, alive/total ray count with the per-`error_code`
loss breakdown (`RAY_TIR` / `RAY_APERTURE` / `RAY_MISSED_SURFACE` /
`RAY_NAN`), spot centroid, RMS spot radius, and geometric radius.

---

## JAX-traceable ray trace

For autodiff-style design optimisation, Lumenairy ships a
functional / immutable JAX variant of the trace pipeline:

### `JaxRayState` / `make_jax_ray_state`

```python
class JaxRayState(NamedTuple):
    x: jax.Array; y: jax.Array; z: jax.Array
    L: jax.Array; M: jax.Array; N: jax.Array
    opd: jax.Array
    alive: jax.Array

make_jax_ray_state(x, y, z, L, M, N,
                   opd=None, alive=None) -> JaxRayState
```

Immutable container of ray state for JAX tracing.  Replace
`RayBundle`'s in-place mutations with functional updates suitable
for `jax.jit` / `jax.grad`.  It is a `NamedTuple` (so JAX can flatten
it as a pytree for `lax.scan`) and — unlike `RayBundle` — carries
**no `wavelength` and no `error_code`** (neither has a JAX-traceable
analogue; the wavelength is passed to `trace_jax` separately and
restored on the way back out).

### `trace_jax`

```python
trace_jax(initial_state: JaxRayState,
          prescription,
          wavelength: float,
          surface_diffraction=None) -> JaxRayState
```

JAX-traceable version of `trace`.  Same surface model, same
Snell's law / Newton-Raphson intersection — but every operation
is functional so the entire trace is differentiable via
`jax.grad` for design optimisation.  It takes a **prescription**
(dict or pytree-registered `JaxPrescription`), not a raw `Surface`
list; `surface_diffraction` mirrors the `trace` grating-kick dict.
Only the final state is returned (there is no per-surface history /
`output_filter`).

### `jax_state_to_raybundle` / `raybundle_to_jax_state`

```python
jax_state_to_raybundle(state: JaxRayState) -> RayBundle
raybundle_to_jax_state(bundle: RayBundle) -> JaxRayState
```

Conversion utilities for bridging between NumPy `RayBundle`
(mutable, fast) and `JaxRayState` (functional, differentiable).
Use them at the boundaries of a JAX-jitted optimisation loop.

See `validation/raytrace/test_raytrace.py` (the
``test_trace_jax_vs_numpy_*`` family of tests) for the
agreement against NumPy `trace` (< 1 nm position, < 1 nm OPD on
a moderate aspheric singlet).

---

## Folded / world-frame designs

For tilted, decentered, off-axis-mirror, or otherwise *folded*
systems, the chained surface-local picture loses geometric meaning,
so the raytrace ships a parallel **world-frame** path in which every
surface carries an explicit `world_origin` and `world_R` (3×3
rotation).  The end-to-end recipe is
`world_surfaces_from_prescription` → `trace_world` →
`paraxial_focus_world`; the fan analytics have world-frame twins too.
See also [[Guide-Folded-Designs]] for the full walkthrough.

### `world_surfaces_from_prescription`

```python
world_surfaces_from_prescription(prescription) -> list[Surface]
```

Build world-frame surfaces from a prescription that may contain
coordinate breaks (e.g. a folded ``.zmx`` loaded via
``load_zemax_zmx``).  Walks the combined ``coord_breaks`` +
``surfaces`` sequence in ``surf_num`` order, applies Zemax-style
tilts and decenters (PARM 6: ``0`` = decenter then tilt, ``1`` =
tilt then decenter), and emits ``Surface`` objects with
``world_origin`` (m) and ``world_R`` (3×3) populated.

For straight (un-folded) prescriptions the result is bit-identical
to ``trace`` on the same prescription -- the world frames just have
identity rotations and cumulative-along-+z origins.

### `trace_world`

```python
trace_world(rays, surfaces, wavelength, **kwargs) -> TraceResult
```

Sequential ray trace in the **global / world** coordinate frame
(as opposed to `trace`, which advances along the chained
surface-local frames).  Each `Surface` must have its `world_origin`
and `world_R` fields populated (e.g. via
`world_surfaces_from_prescription`).  Rays propagate in world
coordinates between surfaces and are transformed into a surface's
local frame only for the intersection / refraction / reflection step.

```python
presc = la.load_zemax_zmx('folded_design.zmx')
wsurfs = la.world_surfaces_from_prescription(presc)
result = la.trace_world(rays, wsurfs, 1.31e-6)
```

### `paraxial_focus_world`

```python
paraxial_focus_world(world_surfaces, wavelength, *,
                     aperture_radius=None) -> (focus_origin, focus_normal)
```

Returns the world-frame ``(focus_origin, focus_normal)`` of the
paraxial image plane.  Traces a chief ray and a paraxial marginal
ray with ``trace_world`` and finds the closest-approach point of the
two ray lines in world coordinates.  Robust to mirror reflections and
Zemax-signed post-mirror thicknesses -- the failure mode a direct
"BFL along last-surface +z" walk has on folded designs.

```python
presc = la.load_zemax_zmx('folded.zmx')
wsurfs = la.world_surfaces_from_prescription(presc)
focus, normal = la.paraxial_focus_world(wsurfs, 1.31e-6)
# focus[0..2] is the world (x, y, z) of the paraxial image-plane vertex
# normal[0..2] is the unit propagation direction at the image
#   un-folded singlet:  focus = (0, 0, last_surface_z + BFL)
#   90-degree fold:      normal = (0, ±1, 0) depending on fold direction
```

For systems with strong aberrations the focus location will be
perturbed; use [`through_focus_rms`](#through_focus_rms--refocus--find_paraxial_focus) for
non-paraxial focus searches.

### `ray_fan_data_world` / `opd_fan_data_world`

```python
ray_fan_data_world(surfaces, wavelength, semi_aperture,
                   field_angle=0.0, n_rays=101) -> (py, ey, px, ex)
opd_fan_data_world(surfaces, wavelength, semi_aperture,
                   field_angle=0.0, n_rays=101) -> (py, opd_y, px, opd_x)
```

The folded-design counterparts to [`ray_fan_data`](#ray_fan_data--ray_fan_plot) /
[`opd_fan_data`](#opd_fan_data): identical signatures and return
shapes, but they route through `trace_world` so the fans are
geometry-accurate on folded layouts (chief- and per-pupil-coord rays
all land at the correct *world* image-plane position).  These two are
importable by name from `lumenairy.raytrace` but are intentionally
kept off `__all__` (they are not advertised in the top-level public
surface).

---

## Element-list bridge

### `surfaces_from_elements`

```python
surfaces_from_elements(elements, wavelength) -> list[Surface]
```

Convert a high-level `propagate_through_system` element list (the
format used by the GUI's `SystemModel` and the
`to_prescription()`-style export flow) into the `Surface` list
`trace()` consumes.  **Requires `wavelength`** (element glasses are
resolved at that wavelength); it takes no extra kwargs.  Complements
`surfaces_from_prescription` (dict input) for callers that already
hold element objects, and is what [`raytrace_system`](#raytrace_system)
calls internally.

---

## See also

- [[Function Reference Lenses]] — wave-side lens functions
  (`apply_real_lens_traced` is the integration point).
- [[Function Reference Backend]] — `array_namespace`,
  `to_backend`, FFT / RNG dispatch.
- [Validation and Accuracy / Inter-library cross-validation](Validation-and-Accuracy#inter-library-cross-validation) — cross-library OPD agreement
  (Lumenairy vs OPDPy / rayoptics / Optiland / Zemax) across
  13 lens forms.
- The `lumenairy.analysis.through_focus` module (re-exported at top
  level) has higher-level through-focus / tolerancing helpers
  (`through_focus_scan`, `tolerancing_sweep`,
  `monte_carlo_tolerancing`) — see [[Function-Reference-Through-Focus]].
- `validation/raytrace/test_raytrace.py` — round-trip tests against
  Zemax reference traces (and `validation/raytrace/test_seidel_field.py`,
  `validation/raytrace/test_folded_designs.py`,
  `validation/raytrace/test_world_surfaces.py` for the Seidel,
  folded, and world-frame suites).
