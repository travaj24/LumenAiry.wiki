# What's New in 3.6.1

GUI-only release.  No core-library API changes.  3.6.1 bundles
the audit-driven LumenAiry Designer overhaul described in the
3.6.0 plan plus three hotfixes against bugs caught after the
first push, plus the removal of the legacy
`optical-designer` console-script and `run_optical_designer.py`
launcher aliases that 3.5.9 had retained for backward
compatibility.

> **The GUI is in beta.** See the new
> [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29)
> wiki page for the full UI walkthrough.

## Layout fixes (the headline 3.6.0 audit issues)

* **Sources are now drawn in the 2D and 3D layouts** as per-
  source-type glyphs at z = 0:
  * `plane_wave` — vertical bar (2D) / disc cap + propagation
    cone (3D).
  * `gaussian` / `gaussian_aperture` — filled ellipse (2D) /
    oblate sphere (3D), sized by `beam_diameter_mm` /
    `sigma_mm`.
  * `top_hat` — square cap (2D) / disc (3D).
  * `fiber_mode` — annular ring outline (MFD-derived radius).
  * `point_source` — small dot.
  * `emitter_array` — grid of dots (capped at 7×7 visible).
  Glyph carries a description label (`SourceDefinition.describe()`)
  and the source z-position is registered into the layout's
  click-zone map so the source row in the prescription editor
  is selectable from the layout.

* **Selecting a row in the prescription editor highlights the
  corresponding element in 2D and 3D layouts.**  Amber rectangle
  in 2D, gold ring in 3D.  Highlight survives auto-retraces.
  The reverse direction (clicking the layout selects the table
  row) was already plumbed; 3.6.1 closes the asymmetry.

* **Source-type combo changes refresh the layouts immediately.**
  The previous version waited 200 ms on a debounce timer that
  only fires on user idle.  The combo-box change now flushes
  the timer and applies the new source synchronously.

* **The detector is selectable from the 2D layout's image-plane
  line.**  Was previously skipped because the loop-skip for
  `Source` and `Detector` element types didn't register a click
  zone for either.

* **Rays render in correct world-frame z** with a proper pre-
  lens segment.  The previous version computed `z_positions`
  from cumulative thicknesses of the optical surfaces only --
  ignoring the source-to-first-surface air gap entirely -- so
  for a 50 mm source-to-lens + 100 mm detector setup the entire
  ray fan was squished into the first ~10 mm.  Plus no segment
  was drawn from the source plane to the first lens surface so
  the parallel pre-lens beam was invisible.  The fix walks the
  element list to compute world-frame z for every traced
  surface, appends the detector position for the final history
  bundle, and prepends a (z=0, y_in) → (z=z_first_surf, y_in)
  segment.

* **3D layout preserves orbit / zoom / pan across rebuilds.**
  Previously every parameter edit re-snapped the camera to the
  iso default.  The fix snapshots `camera_position` before
  `plotter.clear()` and restores it after the new scene is
  drawn; only the very first rebuild snaps to iso.  The
  toolbar's *Reset View* button still works for deliberate
  recentring.

## Workspace UX cleanup

`DEFAULT_WORKSPACES` rebalanced:

| Workspace | 3.6.0 docks | 3.6.1 docks |
|---|---|---|
| Design | 5 | 4 (layout, layout3d, summary, library) |
| Optimize | 6 | 3 (layout, optimizer, sliders) |
| Analysis | 13 | 5 (layout, spot, rayfan, summary, psfmtf) |
| Wave Optics | 9 | 4 (layout, waveoptics, zernike, interferometry) |
| Tolerancing | 4 | 3 (layout, tolerance, sensitivity) |
| Materials | 4 | 2 (materials, glassmap) |

`DEFAULTS_REVISION` bumped 4 → 6 (5 was an internal step during
the hotfix sequence).  Existing users with persisted layouts
get a one-time *"Workspaces simplified — reset to new
defaults?"* prompt on first 3.6.1 launch via the new
`WorkspaceManager.needs_reset_prompt` signal; choosing No
preserves the old layout.  All trimmed-out specialty docks
(caustic, richards_wolf, coherence, shack_hartmann,
lg_aberration, rcwa, ...) remain available via *View > Configure
Workspace Docks…*.

* New top-level **View > Configure Workspace Docks…** action
  (was previously buried two levels deep under View > Workspace
  > Manage Docks).
* The View menu's flat dock-toggle list now exposes every 3.6
  specialty dock, organised into four groups separated by
  separators: Layouts & overview / Geometric analysis / Wave
  optics & specialty / Materials, optimization, utilities.

## Industry-pattern adoptions

Inspired by Optiland / Zemax / OSLO:

* **Source-preview rays** in the 2D layout, drawn from the
  source plane to the first lens surface (per-source-type
  pattern: parallel for plane wave, diverging cone with NA-
  derived half-angle for fiber mode, diverging fan from the
  source point for point source, etc.).  Off by default in
  3.6.1; opt-in via `model.prefs['show_source_preview'] = True`.

* **OSLO-style "Attach slider to this parameter…"** — right-
  click any numeric cell in the surface sub-table (Radius /
  Thickness / Semi-Diam / Conic / Radius Y / Conic Y) and pick
  *Attach slider…*.  In one click, the cell is promoted to an
  optimization variable, the Sliders dock raises automatically,
  and the new slider pulses amber for ~3 seconds.  Drag it →
  2D and 3D layouts update live.  Backed by a new
  `SystemModel.add_optimization_variable(elem_idx, surf_idx,
  field)` helper.

## Removed: legacy launcher / script alias

The 3.5.9 backward-compat aliases for the rename are dropped:

* `run_optical_designer.py` deleted.
* `optical-designer` console-script entry removed from
  `pyproject.toml`.
* `run_lumenairy_designer.py` is now self-contained (no longer
  imports from the old launcher) and uses the top-level
  `lumenairy as la` namespace for the prescription helpers.

Use **`lumenairy-designer`** or **`python
run_lumenairy_designer.py`** to launch.  The QSettings storage
key is unchanged so all existing user customisations
(workspaces, recent files, dock layouts, pinned-dock
preferences) survive.

## Backwards compatibility

* No public-API additions or removals on the library side.
  `__all__` unchanged.
* GUI-side: the launcher / script-alias removal is the only
  breaking change.  Existing saved JSON designs, workspace
  layouts, and snapshots all load unchanged.

## Install

```bash
pip install -U lumenairy==3.6.1
```

## See also

* [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29) — full UI walkthrough.
* [What's New in 3.6.0](What's-New-in-3.6.0)
* [What's New in 3.5.9](What's-New-in-3.5.9)
