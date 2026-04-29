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

## Quick chooser

| You want… | Use |
|---|---|
| One ray | [`make_ray`](#make_ray) |
| A 1-D ray fan across the pupil | [`make_fan`](#make_fan) |
| A ring of rays at a fractional pupil radius | [`make_ring`](#make_ring) |
| A 2-D ray grid (square, hex, …) | [`make_grid`](#make_grid) |
| Concentric rings (good for spot diagrams) | [`make_rings`](#make_rings) |
| Trace through a `surfaces` list | [`trace`](#trace) |
| Do all of the above for a full prescription | [`trace_prescription`](#trace_prescription) |
| Convert a prescription to `Surface` objects | [`surfaces_from_prescription`](#surfaces_from_prescription) |
| Find the aperture stop in a surface list | [`find_stop`](#find_stop) |
| Find the entrance / exit pupil | [`compute_pupils`](#compute_pupils) |
| Detect lens elements in a surface list | [`find_lenses`](#find_lenses) |
| ABCD matrix of a system or one lens | [`system_abcd`](#system_abcd), [`lens_abcd`](#lens_abcd) |
| Seidel coefficients (S1–S5) | [`seidel_coefficients`](#seidel_coefficients) |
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
seidel_coefficients(surfaces, wavelength, semi_aperture, field_angle) -> dict
```

The five primary monochromatic Seidel coefficients (S1 spherical,
S2 coma, S3 astigmatism, S4 field curvature, S5 distortion) plus
chromatic terms, returned as a dict.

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

## See also

- [[Function Reference Lenses]] — wave-side lens functions
  (`apply_real_lens_traced` is the integration point).
- The `lumenairy.through_focus` module has higher-level
  through-focus / tolerancing helpers (`through_focus_scan`,
  `tolerancing_sweep`, `monte_carlo_tolerancing`) — see
  [[Function Reference]].
- `validation/test_raytrace.py` and the
  `validation/raytrace_zemax/` files in the repo — round-trip
  tests against Zemax reference traces.
