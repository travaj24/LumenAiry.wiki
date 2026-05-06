# Multi-Huygens-Surface (MHS) and Subaperture Patches

The MHS module decomposes an input field into spatial patches,
propagates each patch through a refractive prescription via the
asymptotic propagator, and reconstructs the output field by
coherent summation. It exists to handle wide-field problems where
the field's local structure varies across the simulation grid and
no single set of asymptotic-fit parameters covers the whole field
accurately.

[← back to Function Reference](Function-Reference)

## When to use MHS

| Scenario | MHS vs alternatives |
|---|---|
| Wide-FOV imaging through a refractive system: the same lens behaves like a different ABCD at different object points | **MHS** -- one patch per object-point neighbourhood |
| 12×12 transmitter array imaged onto a metasurface, where each TX point has its own chief ray and aberration content | **MHS** with a patch per TX or per DOE order |
| Single on-axis beam through a lens | A single canonical fit + `propagate_modal_asymptotic` -- no patches needed |
| Pure free-space propagation | ASM |
| Through diffractive elements that mix the field globally | Hard for MHS; use ASM or HFPI |

## Conceptual model

The asymptotic-propagator family represents `E_out` as an
integral over the input field weighted by a stationary-phase
contribution from a polynomial-fit `Phi(s2, v2)` and
back-map `s1(s2, v2)`. The fit is built from a **canonical
polynomial fit** of ray-traced data over a particular
`(source_box_half, pupil_box_half)` window, and is most accurate
inside that window.

For a field that spans many such windows -- for example a
multi-source TX plane or an off-axis chief-ray fan -- a single
fit cannot match every region. MHS partitions the input plane
into a grid of patches; each patch gets its own canonical fit
centred at its local chief ray and propagates independently. The
output patches are then assembled with overlap-blended summation.

## Quickstart

```python
import lumenairy as la

# A 12 x 12 transmitter array on a 100 um pitch.  Build a patch
# grid that matches that geometry: 12 x 12 patches centred at
# each TX point.
patches = la.PatchGrid.from_centres_and_box(
    centres=[(i*100e-6, j*100e-6) for i in range(-6, 6) for j in range(-6, 6)],
    box_halfwidth=70e-6,
)

# For each patch, build a canonical fit at the patch chief ray
# (typical workflow uses fit_canonical_polynomials inside
# propagate_subaperture_asymptotic).
result = la.propagate_subaperture_asymptotic(
    E_in, dx, wavelength, prescription, patches=patches,
    n_field_per_patch=8, n_pupil_per_patch=8, poly_order=4,
)
E_out = result.E_out  # coherent sum over patches
```

## Patch construction primitives

* **`patches_for_box(centre, halfwidth, n_patches)`** -- regular
  N×N grid centred on `centre` with overlap.
* **`PatchGrid.from_centres_and_box(centres, box_halfwidth)`** --
  arbitrary patch centres, equal box size. The natural fit for
  TX arrays / DOE-order grids.
* **`PatchGrid.from_box_and_grid(box, n_patches)`** -- regular
  patches over a rectangular box.
* **`patches_from_field(E, dx, density_threshold)`** -- adaptive
  patches placed where the field has significant power. Useful
  when you don't know in advance where the field lives (e.g.
  after several diffractive surfaces).

## Subdomain primitives

The four `*_subdomain` builders construct asymptotic propagators
for a single patch:

* **`build_subdomain_asymptotic`** -- the workhorse: canonical
  fit + `propagate_modal_asymptotic` for one patch.
* **`build_subdomain_modal`** -- decomposes the patch field into
  LG modes first, then propagates the modal coefficients through
  the asymptotic kernel. Cheaper for fields with few dominant
  modes.
* **`build_subdomain_quadrature`** -- direct quadrature
  evaluation of the asymptotic integral; expensive but most
  faithful for highly structured patches.
* **`build_subdomain_traced`** -- replaces the polynomial fit
  with `apply_real_lens_traced` per-pixel OPL. Most accurate at
  the cost of one ray trace per output pixel; the right choice
  for caustic neighbourhoods.

## Reconstruction blending

Output patches overlap; the reconstructor blends them with a
raised-cosine window so the seams are continuous.
`PatchGrid.blend_window` exposes the per-patch window if you
need to weight an external metric (e.g. local Strehl) by the
same support.

## What MHS is NOT good at

* **Highly mixing diffractive surfaces.** A single global DOE
  with many orders re-distributes power across the field plane.
  MHS patches assume each output region is reached primarily
  from a small input region. For DOEs, propagate the orders
  separately (one MHS run per order) and sum at the end.
* **Patches smaller than the local feature size.** If your
  patch is smaller than the field's spatial-frequency content,
  the patch's canonical fit will under-resolve and the
  reconstruction will alias. Set `box_halfwidth` >= a few times
  the source-plane Gaussian waist.
* **Thin grids.** MHS bookkeeping has overhead per patch; for
  fewer than ~10 patches you're better off with a single
  whole-grid `propagate_modal_asymptotic` call.

## Patch-aware optimization

`design_optimize` accepts patch-aware merits via
`LGAberrationMerit(field_points=..., image_points=..., ...)`
where each `field_point` becomes the centre of a per-patch
asymptotic fit. This is how the lumenairy multi-emitter
optimization workflow (e.g. Design-71-style 12×12 fan-outs)
gets per-frame aberration control without rebuilding fields.

## API summary

| Symbol | Purpose |
|---|---|
| `PatchGrid` | Container for patch centres + box specs |
| `patches_for_box` | Regular grid factory |
| `patches_from_field` | Adaptive density-based factory |
| `propagate_subaperture_asymptotic` | End-to-end patch-by-patch propagation |
| `build_subdomain_asymptotic`, `build_subdomain_modal`, `build_subdomain_quadrature`, `build_subdomain_traced` | Per-patch builders for different fidelity / cost trade-offs |

## Examples

`examples/05_mhs_pipeline_with_replay.py` walks an end-to-end
MHS run on a singlet through-focus plus reconstruction, with
`replay_run` showing how to re-run a saved patch decomposition
deterministically.

## Validation

`test_mhs.py` covers:
* Single-patch MHS reproduces a single canonical-fit
  `propagate_modal_asymptotic` result.
* 4-patch coverage of a 2x2 TX array reconstructs the same
  total intensity (within blend window roundoff) as a single
  big-grid run.
* Patch density agreement with the underlying field intensity
  for `patches_from_field`.
