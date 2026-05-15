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
raised-cosine ($\cos^2(\pi x / W)$) window so the seams are
continuous.  `PatchGrid.blend_window` exposes the per-patch
window if you need to weight an external metric (e.g. local
Strehl) by the same support.

The raised-cosine window is a strict partition of unity *only*
at 50% overlap.  At lower overlaps the windows leave dips between
patches; at higher overlaps they over-count the field.  The
implementation renormalises so $\sum_i W_i(x) = 1$ globally
(Voronoi-style partition of unity), so the only residual error
is a higher-derivative discontinuity at patch edges.  Recommended
overlap fraction: 30–50%; the Quickstart's 28.6% (140 µm patches
on 100 µm pitch) is at the low end of "safe", with the seam
discontinuity below the noise floor for typical aberration work.

> **Caveat:** the Quickstart geometry uses 12×12 patches on a
> 100 µm pitch with 140 µm halfwidth (so 40 µm overlap = 28.6%
> of patch width).  A reader extracting these numbers and
> applying them to a different geometry should re-check the
> overlap fraction; a 25% configuration starts to show seam
> ripple on aberration-limited spots.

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
asymptotic fit.  This is how the LumenAiry multi-emitter
optimisation workflow (one example: a 12×12 fan-out grid with
per-emitter aberration control on each spot) keeps per-emitter
aberration control without rebuilding fields per evaluation.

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

`validation/test_mhs.py` (in the
[[Validation-and-Accuracy]] inventory) covers:

* Single-patch MHS reproduces a single canonical-fit
  `propagate_modal_asymptotic` result to relative tolerance
  $< 10^{-12}$ (round-trip identity within float64).
* 4-patch coverage of a 2×2 TX array reconstructs the same total
  intensity as a single big-grid run within $< 0.1\%$ over the
  patch support (blend-window roundoff floor, with the
  Voronoi-style partition-of-unity renormalisation).
* Patch density agreement with the underlying field intensity
  for `patches_from_field`: within 5% per-patch.

## Per-subdomain trade-offs

The four `build_subdomain_*` variants form a fidelity hierarchy.
Approximate per-patch cost + per-patch accuracy on a 6 mm box
through an f/2 doublet:

| Builder | Per-patch cost | Per-patch accuracy vs traced reference |
|---|---|---|
| `build_subdomain_asymptotic` | ~10 ms | $< 1\%$ on Strehl, $< 10$ nm RMS OPD for aberration-limited spots |
| `build_subdomain_modal` | ~25 ms | $< 0.5\%$ on Strehl; the LG pre-decomposition reduces canonical-fit residual at the cost of a per-patch eigendecomp |
| `build_subdomain_quadrature` | ~150 ms | $< 0.1\%$ on Strehl; direct asymptotic-integral quadrature, no Chebyshev fit |
| `build_subdomain_traced` | ~1 s | gold standard; treat as the per-patch reference |

For most production design work `build_subdomain_asymptotic` is
the right choice; reach for `build_subdomain_traced` when
validating a new patch grid or when the field crosses a caustic.

## See also

- [[Phase-Space-Asymptotic-Propagator]] — the per-patch
  canonical-fit math (the `Phi(s2, v2)` and back-map `s1(s2, v2)`
  polynomials that each subdomain builder produces).
- [[Physics-VII-Phase-Space-and-Asymptotic#patches]] — the
  textbook treatment of patch-grid arithmetic.  The 4.8 wiki
  pass updated Physics VII §7's worked example so the
  `patches_for_box` math matches a 5×5 grid for a 2 mm box at
  25% overlap; the formula
  $\mathrm{box}/(n - 2 \cdot \mathrm{overlap}) = \mathrm{halfwidth}$
  gives the right halfwidth for any grid.
