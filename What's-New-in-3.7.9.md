# What's New in 3.7.9

Quality-of-life pass for the GUI: debounced auto-retrace, wave-
optics fold filters + saved-file loader, multi-row prescription
editing, template-driven inserts, recent-files timestamps, F1
cheatsheet.  One small core API addition (`trace_started` signal).

> **The GUI is in beta.** See the
> [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29)
> wiki page for the full UI walkthrough.

## Wave Optics dock

### Explicit unfold + lateral-cb filters

Two new checkboxes on the wave-optics dock, both default ON:

* **Unfold steering mirrors** — when building the trace-surface
  list for the wave-optics propagation loop, skip every Mirror
  element and the coord-break pair flanking it; flip post-
  mirror Zemax-signed negative thicknesses back to positive.
* **Ignore lateral coord-breaks (x/y decenter only)** — drop
  any `is_coordbrk=True` Surface with `tilt_x_deg == tilt_y_deg
  == 0`.  Treats decentered elements as if they were on-axis
  for wave-optics propagation.

Both make the existing implicit "wave optics runs the un-folded
equivalent" behaviour explicit.  See `_filter_wave_optics_surfaces`
in `waveoptics_dock.py` for the per-flag semantics; the duration
forecast is now updated to use the filtered surface count, so a
folded design's runtime estimate is no longer ~10-20 % pessimistic.

### Embedded prescription metadata in saved runs

HDF5 / Zarr outputs from the wave-optics dock now embed:

* Full JSON-encoded prescription (via `SystemModel.to_prescription`).
* Lumenairy version string.
* Lens model + ray subsample + bandlimit flag.
* Unfold / ignore-CB flag state.

The dock's new **Load saved run…** button opens a saved file,
shows the embedded metadata + plane list in a dialog, and offers
a one-click "Load prescription into model" action so the exact
prescription that produced the saved file can be recovered weeks
later.  Older files (no embedded prescription) load fine; the
dialog notes that the prescription wasn't embedded.

## Debounced auto-retrace + status indicator

The model's `auto_retrace_mode` pref has existed since 3.x but
was never actually wired -- traces only fired on Ctrl+T / F6 /
toolbar click.  3.7.9 connects `system_changed → 200 ms one-shot
timer → model.retrace()`, so:

* Slider drags / rapid text edits coalesce into one retrace at
  the end of the edit.
* The pref now controls something: `'on'` and `'geometric-only'`
  auto-retrace, `'manual'` is the historical "Ctrl+T only" path.

New `SystemModel.trace_started` signal fires at the top of
`run_trace`.  `MainWindow` listens, raises a wait cursor +
"Tracing…" status label; `trace_ready` restores both.  Users get
clear feedback during heavy traces instead of a frozen window.

## Multi-row select in the prescription editor

`Shift`-click or `Ctrl`-click rows in the element table to build
a multi-row selection, then right-click for the context menu:

* "Delete N Elements" / "Duplicate N Elements" replace the
  single-row equivalents.
* Source / Detector rows are excluded from batch operations
  regardless of selection state.
* Move Up / Move Down stay single-row-only for now -- proper
  drag-to-reorder is queued for a future release.

Multi-element delete is processed bottom-up so earlier indices
stay valid as later ones disappear.

## Insert from Template

New **Insert → From Template** submenu drops complete multi-
element builds into the prescription in one click:

| Template            | Use case                                |
|---------------------|------------------------------------------|
| Cemented doublet    | Achromat starting point, F/4.5 default   |
| Plossl eyepiece     | Symmetric doublet-pair eyepiece          |
| Petzval objective   | Photographic objective skeleton, F/2.8   |
| Kepler telescope    | Afocal magnifier, user-picked mag        |
| 4-f relay           | Unit-magnification image relay           |

All templates parametrise on focal length so they scale to any
system size.  The same builders are exposed as **example-design
buttons** in the Welcome dock so new users see a working multi-
element design one click after the demo.

Each `_ins_before_detector` creates its own undo entry, so
reverting a multi-element template currently takes N Ctrl+Z
keystrokes.  An undo-group wrapper is queued.

## F1 / Ctrl+? cheatsheet

The existing Keyboard Shortcuts dialog (sortable + filterable
table, 50+ entries since 3.6) is now reachable via **F1** and
**Ctrl+?** as well as the Help menu.  One keystroke from
anywhere in the application.

The **What's New** modal body was updated for 3.7.x highlights
and now auto-renders the current `__version__` in its menu entry
title (was hard-coded as "3.6…" since the 3.5.9 entry).

## Recent files — timestamps

`_push_recent_file` stores `(path, iso_timestamp)` pairs instead
of just paths.  Welcome dock's Recent list shows relative age
tags next to each file:

* `(just now)` — within 1 minute
* `(2m ago)` / `(45m ago)` — within 1 hour
* `(3h ago)` / `(23h ago)` — within 1 day
* `(5d ago)` / `(27d ago)` — within 1 month
* `(2mo ago)` — more than 30 days

Legacy string-list storage migrates transparently on read.

## Backwards compatibility

* No public Python API removals.
* `Surface`, `SystemModel`, all changelogs, all 26 validation
  files pass unchanged.
* Saved HDF5 / Zarr files from prior releases still load (the
  new metadata loader handles the "no embedded prescription"
  case gracefully).
* The new `trace_started` signal is opt-in -- consumers that
  haven't connected to it see no change.

## Documented deferrals

These items were requested for 3.7.9 but moved to future releases:

* **Optimizer convergence plot** — needs `design_optimize` to
  expose per-iteration merit history through a structured
  callback.  Library-side work queued.
* **Drag-to-reorder rows** — `QTableView` internal-move with a
  custom model is fiddly; Move Up / Move Down keyboard
  shortcuts cover the common case for now.
* **Per-surface Seidel decomposition**, **sensitivity-analysis
  auto-vars**, **multi-stage optimization scripts**, **tutorial
  mode**, **NA cones**, **ray-density heat-map**, **glass-color
  fills**, **MTF target overlays**, **auto-Airy overlay on
  every spot dock** — all useful, all queued.
