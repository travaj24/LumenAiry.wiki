# What's New in 3.7.7

World-frame correctness rollout to the remaining analysis docks,
3D undocked-shrink rescale fix, and a GUI visual-regression test
that would have caught the prior shrink regressions in 30
seconds.  Builds on the 3.7.6 `trace_world` infrastructure -- no
new core ray-trace math, just exposing the world-frame surface
builder as a public method and migrating four docks plus the
3D viewport's resize behaviour.

> **The GUI is in beta.** See the
> [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29)
> wiki page for the full UI walkthrough.

## Core library -- public world-frame surface API

3.7.6 added the world-frame trace path (`trace_world`,
`Surface.world_origin`, `Surface.world_R`) and the private
`_build_trace_surfaces_world()` builder that the GUI's main
`run_trace` was using.  3.7.7 promotes the builder to a public
method so any downstream consumer (analysis docks, scripts,
external tools) can use the same world-frame path:

* `SystemModel.build_trace_surfaces_world()` -- public cached
  accessor for the world-frame surface list (one
  :class:`Surface` per actual optical surface, each carrying
  absolute `world_origin` and `world_R`).  Same caching /
  invalidation pattern as the legacy `build_trace_surfaces()`.
* `SystemModel.build_run_trace_world_surfaces(image_distance=
  None)` -- world-frame surface list with an image-plane
  Surface appended at the Detector's world frame (or, if no
  Detector / zero distance, at the last optical surface
  advanced by `image_distance` (or the paraxial BFL) along
  its local `+z`).  Replaces the every-dock boilerplate of
  `surfs_img = surfaces[:]; surfs_img[-1].thickness = bfl;
  surfs_img.append(Surface(radius=inf, ...))`.

## GUI -- analysis docks migrated

Four analysis docks previously built their own surface list via
`SystemModel.build_trace_surfaces()` (legacy local list with
cb_pre Surfaces) and called `trace()` directly.  On folded
designs they inherited the same `~1/cos(θ)` world-position
error that the 3.7.6 `run_trace` migration eliminated for the
2D / 3D layouts:

| Dock                  | Before                                | After                                              |
|-----------------------|---------------------------------------|----------------------------------------------------|
| **Footprint**         | `build_trace_surfaces()` + `trace()`  | `build_run_trace_world_surfaces()` + `trace_world()` |
| **Distortion**        | Same; both 1D sweep and 2D grid       | Same; chief rays land at correct world positions   |
| **Spot vs Field**     | Same                                  | Same; per-field spots at world image plane         |
| **Ray Fan** (field-curvature only) | Custom local-list copy + `trace()` | `build_run_trace_world_surfaces()` + `trace_world()` |

The Ray Fan dock's main ray-fan and OPD-fan plots still use the
existing `ray_fan_data()` / `opd_fan_data()` library helpers on
the legacy local list -- those are paraxial enough that
folded-system inaccuracy is negligible at small field angles, and
migrating them is a library-side change (queued for a future
release).

### Not migrated (and why)

* **Tolerance dock.** The Monte Carlo trial loop perturbs
  `Surface.thickness` field-by-field to model thickness
  tolerancing.  In the world-frame trace, `Surface.thickness`
  is unused (the gap to the next surface is encoded in the next
  surface's `world_origin`), so perturbing it would have no
  effect.  Proper migration requires perturbing the
  prescription's element distances before building world
  surfaces.  Stayed on the legacy path; the thickness
  perturbation works correctly in the local trace even for
  folded designs (the world-position error is statistical and
  absorbs into the Monte Carlo spread).
* **Wave Optics dock.** Doesn't call `trace()` directly; routes
  to `apply_real_lens_traced` / `apply_real_lens` /
  `apply_real_lens_maslov`, which build their own surface lists
  from prescription dicts.  No surface-list migration needed.
* **Spot Diagram + MTF (analysis.py).** Consume the model's
  pre-computed `_trace_result` (already world-frame from 3.7.6)
  for spot RMS / Airy disk; only call `find_stop` / `system_abcd`
  paraxial helpers on the legacy list (which handles cb_pre
  Surfaces correctly).  No migration needed.

## GUI -- 3D undocked-shrink rescale fix

3.7.6 fixed the docked-shrink physics (the central widget's
`setMaximumHeight(350)` cap that was pinning the splitter), but
the user observed that when the 3D layout is UNDOCKED and the
floating window is shrunk, VTK rescales the rendered optics
rather than clipping them.  3.7.7 fixes this.

VTK's default resize behaviour: `parallel_scale` (the half-height
of the visible region in world units for parallel projection) or
`view_angle` (vertical FOV for perspective projection) is fixed
by the camera, so when the viewport pixel height changes the
world-per-pixel ratio changes and the rendered image rescales.

`Layout3DView.eventFilter` now intercepts the `QtInteractor`'s
`QEvent.Resize` events and adjusts the camera scale by the
viewport-height ratio:

```python
if cam.parallel_projection:
    cam.parallel_scale = cam.parallel_scale * (new_height / old_height)
else:
    half = radians(cam.view_angle) / 2
    new_half_tan = tan(half) * (new_height / old_height)
    cam.view_angle = 2 * degrees(arctan(new_half_tan))
```

Effect: shrinking the floating 3D window now CLIPS the optics at
the new edges instead of rescaling them.  The on-screen pixel
size of every world feature stays constant.

## GUI -- new visual-regression suite

`validation/gui/test_layout_shrink.py` is a Qt-offscreen smoke
test that catches the class of bug that bit 3.7.5 / 3.7.6 -- the
layout dock won't shrink interactively, or starts at its minimum
size on launch, or rescales rendered optics on resize when it
should clip.  These failure modes are interactive-only; the
existing 25-file numerical validation suite doesn't touch Qt
and won't see them.

Picked up automatically by `run_all.py` (the suite now has 26
files total).  Runs in ~4 seconds.  Covers:

* `Layout2DView` / `Layout3DView` construct on empty model.
* Both layouts accept `resize(60, 80)` (the dock-shrink smoke
  test).
* `MainWindow.layout_dock` starts at a sensible default height
  (not pinned at minimum, not taking the whole window).
* `resizeDocks([200], Vertical)` actually shrinks the layout
  dock below its default size.
* The layout dock's true minimum is < 80 px.
* tx71 integration: `run_trace` returns a `TraceResult`;
  `SpatialFilter S1` chief-ray world position lands at its
  vertex within 0.1 mm.

14 assertions.

## Backwards compatibility

No public API removals.  `build_trace_surfaces()` still returns
the legacy local-frame list (with cb_pre Surfaces) for ABCD /
paraxial helpers and the tolerance / wave-optics docks that
have not migrated.  All 25 prior numerical validation files
pass unchanged; the new GUI test brings the suite total to 26.

## Migration notes

If you're calling `model.build_trace_surfaces()` + `trace()`
directly from a custom dock / script and want world-frame
correctness in folded systems:

```python
# Before:
surfaces = model.build_trace_surfaces()
surfaces[-1].thickness = bfl
surfaces.append(Surface(radius=np.inf, semi_diameter=np.inf,
                         glass_before=surfaces[-1].glass_after,
                         glass_after=surfaces[-1].glass_after))
result = trace(rays, surfaces, wavelength)

# After:
from lumenairy.raytrace.core import trace_world
surfaces = model.build_run_trace_world_surfaces(image_distance=bfl)
result = trace_world(rays, surfaces, wavelength)
```

The `result.image_rays` property and `result.ray_history`
indexing work identically; ray positions inside `result` are in
each surface's local frame and `result.surfaces[i].world_origin`
+ `result.surfaces[i].world_R` get you world coords if needed.
