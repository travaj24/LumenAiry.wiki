# What's New in 3.7.8

Closes the remaining 3.7.6 / 3.7.7 fold-correctness gaps and ships
three discoverability / workflow polishes.  All four ray-trace
analysis docks (Footprint, Distortion, Spot vs Field, Ray Fan) and
the Tolerance Monte Carlo now route through the world-frame trace.

> **The GUI is in beta.** See the
> [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29)
> wiki page for the full UI walkthrough.

## Ray Fan dock -- tangential / sagittal / OPD plots are now fold-accurate

3.7.7 migrated the Ray Fan dock's field-curvature plot to the
world-frame trace but left the main tangential / sagittal ray-fan
and OPD-fan plots on the legacy `ray_fan_data` / `opd_fan_data`
helpers (which used the local-frame `trace()`).  3.7.8 plumbs the
dock through new `ray_fan_data_world` / `opd_fan_data_world` core
helpers, so folded designs see the same `~1/cos(θ)`-corrected
residuals that the 2D / 3D layouts have been showing since 3.7.6.

The new core helpers are drop-in replacements (same signature, same
return shape) -- the only difference is they expect each `Surface`
in the input list to have populated `world_origin` and `world_R`
fields and route through `trace_world` internally.  Both are
re-exported from `lumenairy.raytrace` for use by external scripts.

## Tolerance dock -- world-frame Monte Carlo

3.7.7 documented the Tolerance dock as "intentionally not
migrated" because the Monte Carlo trial loop perturbs
`Surface.thickness`, which the world trace ignores entirely (the
gap to the next surface is encoded in the next surface's
`world_origin`).  3.7.8 fixes this properly.

The new trial loop:

1. Copies the world surface list with fresh `world_origin` /
   `world_R` arrays so per-trial mutations don't leak.
2. Applies radius perturbations per-surface (no downstream
   shift).
3. For each positive-thickness gap, draws a `delta_t` from
   `N(0, tol_thickness_mm * 1e-3)` and shifts every downstream
   surface's `world_origin` by `delta_t * surface_i.world_R[:, 2]`.
4. Applies decenter to the ray bundle (unchanged from prior
   releases).
5. Routes through `trace_world`.

This is the correct world-frame analogue of the local-frame
thickness-chain perturbation: shifting the gap between surface i
and surface i+1 by `delta_t` shifts surface i+1 (and every
downstream surface including the image plane) by the same delta
along surface i's local +z direction, exactly as the local trace
would have but with the post-fold geometry-correctness 3.7.6
introduced.

## 2D layout -- source-preview toggle exposed

The `show_source_preview` preference has existed since 3.6.1 but
was undiscoverable (only settable by editing the prefs dict
directly).  3.7.8 adds a `Source preview` checkbox to the 2D
layout's toolbar that persists to the same pref key, so users can
flick downstream preview rays on / off without leaving the dock.

The preview rays draw from the source plane to the first optical
surface, coloured by wavelength.  Shape depends on source type:

* `plane_wave` / `top_hat` -- parallel rays from the source aperture.
* `gaussian` / `gaussian_aperture` -- diverging fan from the waist.
* `fiber_mode` -- diverging cone with the NA-derived half-angle.
* `point_source` -- diverging fan from the source point.
* `emitter_array` -- one short parallel ray per visible emitter.

## 2D layout -- Export to SVG / PNG

New `Export…` button in the 2D layout toolbar opens a file dialog
and renders the current scene to either SVG (vector, zoom-
independent line weight, default) or PNG (raster, 2× device-
pixel-ratio so slide-deck inserts stay sharp).  Includes a 40-px
margin around the bounding box matching the "Reset View" framing.

Useful for design reviews, papers, and pasting layouts into
presentation decks without screenshotting.

## Wave-optics fold-awareness -- inventoried, deferred

The Wave Optics dock still routes through `apply_real_lens_traced`
(`lumenairy/elements/lenses.py`), which builds its own surface list
from the prescription dict's `'surfaces'` key and calls the
legacy local-frame `trace()`.  The prescription's `'surfaces'` key
drops coord-break entries during `to_prescription()`, so wave-
optics propagation through folded systems silently runs the
unfolded equivalent path.

A `angular_spectrum_propagate_tilted` exists in
`lumenairy.propagation` and could feed a fold-aware lens
propagator, but composing through a folded prescription needs
~500-1000 lines of new core code:

* Per-fold rotation bookkeeping through the wave-optics step
  sequence.
* Tilted-frame Newton inversion in the OPL extraction
  (analogous to the existing un-tilted Newton inversion in
  `_lens_traced.py`).
* Grid resampling at each fold to manage walk-off.

Documented as a known limitation; queued for a future minor
release.  Workaround for now: unfold the system manually for
wave-optics analysis (the layouts will still show the folded
geometry, and the ray-trace docks are fold-accurate).

## Non-sequential trace -- deferred to a major release

Beam splitters, ghost analysis, double-pass systems can't be
expressed in the sequential trace.  The 3.7.6 world-frame surface
representation (`world_origin` + `world_R` per surface) is exactly
the input a non-sequential trace would need, so the foundation is
in place -- but implementing the ray-vs-surfaces priority search,
the per-ray surface candidate list, and the energy bookkeeping
for splitter / partial-reflection branches is the scope of an
architectural overhaul rather than a dock migration.  Queued for
the 3.9 / 4.0 line.

## Backwards compatibility

No public API removals.  All 26 validation suite files pass.

## Migration notes

If you're calling `ray_fan_data()` or `opd_fan_data()` directly
from a custom dock or external script and want fold-accurate
residuals:

```python
# Before
from lumenairy.raytrace import ray_fan_data
surfaces = model.build_trace_surfaces()
py, ey, px, ex = ray_fan_data(surfaces, wv, semi_ap, fa_rad, 101)

# After
from lumenairy.raytrace import ray_fan_data_world
surfaces = model.build_run_trace_world_surfaces()
py, ey, px, ex = ray_fan_data_world(surfaces, wv, semi_ap, fa_rad, 101)
```

The signatures and return shapes are identical; the only
difference is the input surface list and the internal trace path.
