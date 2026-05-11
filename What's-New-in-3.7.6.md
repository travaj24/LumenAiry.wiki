# What's New in 3.7.6

Sequential **world-coordinate ray trace** lands in the core
library; the GUI's run_trace switches to it; the long-running
"dock won't shrink" UX complaint is finally fixed.  3.7.6 also
consolidates the 3.7.1 → 3.7.5 in-flight commits (3D fold
orientation, cb-fields-preserved-in-run_trace, `Element.origin`/
`Element.R` cached as canonical world frame, exact Zemax→world
conversion, direction-coloured ray segments) that never got a
formal wiki entry into a single release.

> **The GUI is in beta.** See the
> [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29)
> wiki page for the full UI walkthrough.

## Core library — `trace_world` sequential world-coord trace

The core's existing `trace()` is a **local-frame** sequential
trace.  Each surface lives at z = 0 in its own local frame; a
`Surface.thickness` field defines the axial distance to the next
surface in that local frame; and folded geometry is encoded by
inserting `is_coordbrk=True` Surfaces between optical surfaces
that transform the ray bundle's frame in place (decenter + tilt).

This works -- it preserved correctness through the 3.7.0 tilt-
aware release -- but has a subtle accuracy gap when a coord-
break tilts the local frame at an angle to the actual ray
direction (the typical Zemax 45° fold has `cb_pre` tilt the
frame 45° from the incoming ray, then a `cb_post` after the
mirror tilts another 45° to re-align with the reflected ray).
In the cb-pre-tilted local frame, the ray's local z-direction
cosine is `cos(45°) ≈ 0.707`, NOT 1.  Transferring `d` mm "to
the next surface" in that frame moves the ray `d / 0.707 ≈
1.41 d` mm in world along the wrong direction (cb-pre-tilted
+z, not the reflected ray direction).  For
`tx4designstudy71.zmx` this manifested as the chief ray
landing 1-2 mm off from each post-fold lens centre.

3.7.6 adds a **second sequential trace path** built on
absolute-coordinate surfaces:

* `lumenairy.raytrace.trace_world(rays, surfaces, wavelength,
  output_filter='all', surface_diffraction=None)` -- same
  signature and `TraceResult` shape as `trace()`, but expects
  each `Surface` to carry its own `world_origin` (m, shape
  `(3,)`) and `world_R` (shape `(3, 3)`).
* `Surface` gains two optional fields, both default `None`:
  * `world_origin` -- the surface vertex's world position.
  * `world_R` -- the local-to-world rotation, i.e. the
    columns are local +x, +y, +z expressed in world coords.
    Surface curvature / sag is defined in this local frame
    (`z = sag(x, y)` with vertex at origin).
* `_world_to_local_state(rays, origin, R)` and
  `_local_to_world_state(rays, origin, R)` transform a
  `RayBundle`'s positions and direction cosines between world
  and surface-local frames.  Orthogonal transforms (preserve
  unit-length direction vectors).

The trace loop is structurally identical to the local-frame
`trace()`: walk surfaces in order, intersect / refract /
reflect, optionally apply a DOE grating-order kick, record
history, transfer to the next surface.  The only difference
is that **the rays live in world coords between surfaces**:
each iteration starts by transforming the bundle into the
current surface's local frame for the existing
`_intersect_surface` / `_refract` / `_reflect` math (so all
aspheric / conic / biconic / freeform / grating support is
reused, not re-implemented), then transforms back to world
for the leg to the next surface.  There is no `_transfer`
step -- propagation between surfaces is implicit in the
world→local transform of the next surface.

### Why the local-frame `trace()` is still the default

`trace()` is unchanged.  Code that builds custom `Surface`
lists -- test suites (the 25-file validation suite), the
wave-optics modules (`gbd`, `hfpi`, `mhs`, ...), the ABCD /
paraxial / Seidel helpers, and several analysis docks
(footprint, rayfan, spot-field, distortion, tolerance) all
continue to call `trace()` directly on lists that don't have
`world_origin` / `world_R` populated.  None of those code
paths needs world-frame accuracy yet, and the local-frame
path remains the most-tested code in the library.

`trace_world` is gated on the new fields being populated; if a
surface arrives with `world_origin is None`, it raises
`ValueError` rather than silently falling back, so callers
know which path they're on.

### Verified on a folded design

`tx4designstudy71.zmx` is a 1× telecentric design with a 45°
fold mirror between the pre-fold leg (six lenses + Metasurface
+ six return-leg lenses + the fold mirror) and the post-fold
leg (SpatialFilter + three lenses + Detector).  Pre-3.7.6 the
chief ray after the fold landed at world `(0, 2.97, 160.25)`
mm while SpatialFilter's vertex was at `(0, 2.93, 160.30)`
mm -- 0.04 mm off in y, 0.05 mm off in z -- and accumulated
into ~1.5 mm misses at the last lens.  3.7.6's `trace_world`
produces:

| Surface         | Chief ray world (mm)                | Vertex world (mm)                   |
|-----------------|-------------------------------------|-------------------------------------|
| Mirror 2 S1     | (0.0, 0.645, 160.252)               | (0.0, 0.600, 160.297)               |
| SpatialFilter   | (0.0, 2.929, 160.262)               | (0.0, 2.929, 160.297)               |
| Lens 10 S1      | (0.0, 8.594, 160.289)               | (0.0, 8.594, 160.297)               |
| Lens 11 S1      | (0.0, 23.154, 160.354)              | (0.0, 23.154, 160.297)              |
| Lens 12 S1      | (0.0, 26.651, 160.364)              | (0.0, 26.651, 160.297)              |
| Image           | (0.0, 61.907, 160.395)              | (0.0, 61.907, 160.297)              |

Lens centres match to floating-point precision.  The chief ray
world direction after the 45° fold is `(0, +1, 0)` -- parallel
to the post-fold optical axis -- instead of off by ~30 %.

## GUI -- run_trace switches to the world path

`SystemModel.run_trace` now uses `trace_world` +
`_build_trace_surfaces_world`.  Per-surface frames
(`surface_frames_2d_mm` / `surface_frames_3d_mm`) emit ONE
entry per actual optical surface (no separate cb_pre frame),
matching the world-trace ray history one-to-one.  Layout
colour-coding indexes off `trace_result.surfaces` (the actual
traced list) rather than the legacy `build_trace_surfaces()`
output, so the direction-based mirror-count palette stays
aligned with the ray history through any fold geometry.

The legacy `_build_trace_surfaces_internal` (with cb_pre
Surfaces) and the legacy `trace()` are retained as the public
`build_trace_surfaces()` for ABCD / paraxial / wave-optics
consumers that don't yet need world-frame accuracy.

## GUI -- the long-running "dock won't shrink" UX fix

The 2D / 3D layout dock would refuse to shrink when docked, no
matter what minimum-size constraints the contained widget or
QDockWidget reported.  Multiple previous attempts
(`setMinimumSize(0, 0)`, `minimumSizeHint(40, 40)` override,
`QLayout.SetNoConstraint`, `QDockWidget.setMinimumSize(0, 0)`)
all failed because they made the layout dock _willing_ to
shrink, but Qt's main-window splitter physics still refused
to move the splitter.

The real culprit was `element_editor.setMaximumHeight(350)` on
the central widget: when the user dragged the splitter UP to
shrink the layout dock, the freed vertical space wanted to
flow into the central widget -- but it was capped at 350 px,
so the freed space had nowhere to go and Qt refused to move
the splitter at all.  Removed the cap; the element table now
grows naturally into freed vertical space (its internal
scrollbar handles overflow).

Other shrink-related fixes in the same pass:

* **3D layout's button row is now a `QToolBar`** (was a
  `QHBoxLayout` of `QPushButton` with `setMinimumWidth(40)` /
  `(56)`).  Qt's `QToolBar` has built-in overflow handling --
  when the dock is narrower than the natural action row,
  hidden buttons go into a `">>"` popup instead of pinning
  the dock wide.
* **Shrinking now CLIPS the 2D scene** (and shows scrollbars
  if needed) instead of rescaling -- `Layout2DView.resizeEvent`
  no longer calls `fitInView`.  Users complained the
  rescale-on-resize destroyed their chosen zoom and made the
  layout feel "live" in a distracting way.  The toolbar's
  "Reset View" button still re-fits on demand.
* Reverted the over-aggressive `QSizePolicy.Ignored` policies
  on inner widgets (`QGraphicsView`, `QtInteractor`, toolbar
  widgets) that the prior dock-shrink experiments had
  introduced -- those made the docks start at minimum size on
  first launch because `Ignored` tells Qt the widget doesn't
  want any space.  Restored to `Expanding` so docks start at a
  useful default size while still allowing shrinking.

## GUI -- View ▸ Reset to Default Layout

New top-level **View ▸ Reset to Default Layout** menu action.
Captures the freshly-built default dock geometry once on
startup (after `_create_docks()`, before any persisted
workspace state restoration) and lets the user restore it on
demand without restarting the application.  Un-floats / re-tabs
/ re-sizes every dock back to first-launch state and resets
the workspace set to the built-in defaults.  Prescription, undo
history, and preferences are unaffected.

The previously-buried
**View ▸ Workspace ▸ Reset Workspaces to Defaults** entry
remains for users who want to reset only the workspace
definitions without touching dock geometry.

## Rolled-in 3.7.1 → 3.7.5 highlights

| Commit  | Date       | Change                                                                                  |
|---------|------------|------------------------------------------------------------------------------------------|
| 3.7.1   | 2026-05-10 | 3D fold orientation now matches 2D (optical-convention rotations, not math-convention)   |
| 3.7.2   | 2026-05-10 | cb fields (is_coordbrk + tilt + decenter + order) preserved in run_trace fresh-copy      |
| 3.7.3   | 2026-05-10 | `Element.origin` / `Element.R` cached as canonical world frame; absolute-coords editor   |
| 3.7.4   | 2026-05-10 | Zemax → world conversion now exact for folded designs (cb_pre / cb_post asymmetry)       |
| 3.7.5   | 2026-05-11 | Ray segments coloured by direction (mirror count): forward / return / post-fold separate |

## Backwards compatibility

* `lumenairy.raytrace.trace()` (legacy local-frame trace) is
  unchanged.  Custom Surface lists, ABCD / paraxial / Seidel
  helpers, the wave-optics dock, tolerance / rayfan / spot-field
  / distortion / footprint docks (all of which build their own
  surface lists and call `trace()` directly) continue to work.
* `Surface` is a frozen dataclass with two new optional fields
  (`world_origin`, `world_R`, both `default=None`).  Existing
  constructor calls and pickled surface lists are unaffected.
* All 25 validation suite files pass unchanged.

## Migration notes

* If you call `SystemModel.run_trace()` from a custom script
  and consume `result.ray_history`, the history is now
  shorter for folded designs (no cb_pre entries).  Use
  `result.surfaces` (the actual traced list) for any index-
  based bookkeeping rather than the legacy
  `model.build_trace_surfaces()` output.
* If you have a saved workspace layout from 3.6.x or 3.7.0
  where the layout dock is pinned to a specific height, the
  3.7.6 startup will respect that height.  Use
  **View ▸ Reset to Default Layout** to recover the
  first-launch arrangement.
