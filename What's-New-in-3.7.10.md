# What's New in 3.7.10

Workspace reorganisation.  Every default tab's dock set is rebuilt
so the tab's headline tool gets the dominant space, rather than
competing with a 2D layout view that was duplicated on every
workspace.  Driven by a parallel-agent survey of Zemax OpticStudio,
Code V, OSLO, and Optiland conventions.

> **The GUI is in beta.** See the
> [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29)
> wiki page for the full UI walkthrough.

## Why this release

3.6.1 trimmed the dock *count* per workspace (Analysis 13 → 5,
Wave Optics 9 → 4) but left every workspace including the
`layout` dock.  In practice the layout dock took the dominant
space slot on every tab -- so the Wave Optics dock got a thin
strip at the bottom, the Optimizer got a thin strip, etc.

The user complaint: *"I am not currently a fan of the waveoptics
tab as I think the layout is duplicated too much on each tab and
the waveoptics dock is not front and center enough in it."*

3.7.10 fixes this by mirroring the convention every comparable
desktop tool uses: the **prescription editor** (which LumenAiry
already shows as an always-visible central widget) provides
geometric context; the layout dock is **reference, not
headline**, and lives only on the design / overview tab.

## Reference-tool survey

Six parallel research agents each surveyed one workspace:

* **Zemax OpticStudio** keeps the Lens Data Editor central; layout
  is an analysis window opened on demand and tiled to the side.
* **Code V** centres the Lens Data Manager spreadsheet; layout is
  one tabbed plot among many in the Output Window.
* **OSLO** is the most extreme: surface data spreadsheet + command
  line *is* the design view; layout plots open in separate graphics
  windows.
* **Optiland** docks a Lens Data Editor + System Properties; the
  Viewer panel toggles between 2D and 3D (never both at once).

All four tools converge on **layout-is-reference**, **prescription-
is-headline**.  3.7.10 follows suit.

## Per-tab dock changes (revision 7)

| Tab           | Old dock list | New dock list |
|---------------|---------------|---------------|
| Design        | `[layout, layout3d, summary, library]` | `[summary, layout, layout3d, library, snapshots]` |
| Optimize      | `[layout, optimizer, sliders]` | `[optimizer, sliders, spot, rayfan, psfmtf, summary, snapshots]` |
| Analysis      | `[layout, spot, rayfan, summary, psfmtf]` | `[spot, rayfan, psfmtf, distortion, spot_field, field_browser, footprint, through_focus, caustic]` |
| **Wave Optics** | `[layout, waveoptics, zernike, interferometry]` | `[waveoptics, zernike, phase_retrieval, interferometry, jones_pupil, coherence]` |
| Tolerancing   | `[layout, tolerance, sensitivity]` | `[tolerance, sensitivity, spot, optimizer, multiconfig, diagnostics]` |
| Materials     | `[materials, glassmap]` | `[materials, glassmap, summary, optimizer]` |

The 2D / 3D layout pair is only on the **Design** tab by default
(they're tabbed together in one dock slot, so including both
costs one dock area, not two).  Every specialty dock not in a
default workspace stays one click away via the View menu.

## What each new workspace gives you

### Design

Prescription editor (central, always visible) + `summary` (System
Data; the System-Explorer analogue) docked left + `layout` /
`layout3d` thumbnail tabbed right + `library` / `snapshots`
tabbed bottom.  Reference tools all keep the prescription
spreadsheet centre-stage with system properties immediately
adjacent.

### Optimize

`optimizer` + `sliders` form the left spine (declare variables,
nudge them).  `spot` + `rayfan` + `psfmtf` tabbed top-right as
live-update convergence views.  `summary` bottom-right for live
before/after EFL / BFL / RMS / Strehl deltas.  `snapshots` for
pre-/post-state capture.  No layout dock -- the central
prescription editor already shows the system.

### Analysis

2×2 plot grid of the four canonical geometric-analysis plots
(`spot`, `rayfan`, `psfmtf`, `distortion`), with field-aware
drill-downs (`spot_field`, `field_browser`) tabbed beside
`spot` and aperture / focus diagnostics (`footprint`,
`through_focus`, `caustic`) tabbed beside `distortion`.
Mirrors Zemax's 2×2 tiled Layout / Spot / Ray Fan / FFT MTF
pattern (but with the prescription-editor central widget
replacing the Layout window).

### Wave Optics

**The user's explicit ask.**  Layout dropped entirely.
`waveoptics` is now the dominant left ~60% so its ~3 dozen
controls finally have room to lay out in logical groups (grid /
propagator / source / output) without the user hunting through
a compressed strip.  `zernike` right ~40% as the canonical
"what came out" view.  `phase_retrieval`, `interferometry`,
`jones_pupil`, and `coherence` tabbed below as field-consumer
tools (matches Zemax's POP-window convention where wavefront
analyses are parallel siblings, not children of the POP
window).

### Tolerancing

`tolerance` (MC histograms) top-left dominant; `sensitivity`
(worst-offenders bar chart / table) full-height right; `spot`
below `tolerance` as the worst-trial inspector; `optimizer`
tabbed with `spot` (compensator setup); `multiconfig` tabbed
with `sensitivity`; `diagnostics` for the MC run log.  Matches
the Zemax tolerance-analysis-report layout (Worst Offenders +
Monte Carlo statistics paired with sensitivity sweeps).

### Materials

`materials` (catalog list) top-left + `glassmap` (Abbe diagram)
dominant right ~65%.  `summary` keeps the user oriented to
surface-by-surface glass assignments without an in-the-way
layout view.  `optimizer` tabbed for one-click Hammer-style
glass-substitution solves.

## Migration prompt for existing users

`DEFAULTS_REVISION` bumped 6 → 7.  Existing users with a
persisted workspace blob get a one-time **"Workspaces
reorganised (3.7.10)"** prompt on their first 3.7.10 launch:

> Default workspaces have been reorganised so each tab's
> headline tool gets the dominant space:
>
> • Design — prescription + system data + layout thumbnail
> • Optimize — merit function & sliders + live spot / OPD / MTF
> • Analysis — 2×2 plot grid (spot / rayfan / PSF-MTF / distortion)
> • Wave Optics — Wave-optics dock dominant + Zernike + interferometry-family tabs
> • Tolerancing — Monte-Carlo histograms + sensitivity worst-offenders
> • Materials — glass catalog + Abbe map
>
> The 2D layout is now only on the Design tab so it doesn't crowd
> out each workspace's primary tool. Every specialty dock remains
> one click away via View → Configure Workspace Docks…
>
> Reset to the new defaults? Your custom workspace tabs are
> preserved either way.

Choosing **Yes** rebuilds the six built-in tabs from the new
defaults; **No** keeps the user's current layout.  Custom
workspaces the user added (beyond the six built-in tabs) are
preserved either way.

## Backwards compatibility

* No public Python API removals.
* All 26 validation suite files pass.
* Per-workspace dock placement (drag-to-resize / split / tabify)
  is still persisted via QSettings for users who want to
  customise individual tabs.
* Specialty docks not in any default workspace are unchanged --
  toggle them via View → Workspace Configure or the per-dock
  entries in the View menu.

## Verified

Headless smoke test on a fresh launch (no persisted workspace
state):

```
Design        : layout=visible   waveoptics=HIDDEN
Optimize      : layout=HIDDEN    waveoptics=HIDDEN
Analysis      : layout=HIDDEN    waveoptics=HIDDEN
Wave Optics   : layout=HIDDEN    waveoptics=VISIBLE
Tolerancing   : layout=HIDDEN    waveoptics=HIDDEN
Materials     : layout=HIDDEN    waveoptics=HIDDEN
```

The Wave Optics tab now correctly hides the layout dock and
shows the waveoptics dock; no other workspace shows a layout
dock by default.
