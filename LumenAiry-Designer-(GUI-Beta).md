# LumenAiry Designer — GUI (beta)

> **Status: BETA.**  The desktop GUI tracks the same version
> number as the core library but its UX is still evolving rapidly.
> Layouts, dock arrangements, menu organisation, default
> workspaces, signal wiring, and even menu / dock names may
> change between minor releases.  Pin a specific lumenairy
> version if you depend on a particular GUI behaviour.  Use
> the GitHub issue tracker for bug reports and feature
> requests; a release candidate stamp is **not** in place yet
> and breaking GUI-side changes are still in scope.

[![PyPI](https://img.shields.io/pypi/v/lumenairy.svg)](https://pypi.org/project/lumenairy/)

LumenAiry Designer is a PySide6 desktop application built on
top of the core `lumenairy` library.  It exposes the library's
ray-tracing, wave-optics, optimization, and tolerancing
capabilities through an interactive workspace-based UI suited
to the same kind of design-review work people do in commercial
tools (Zemax, CodeV, Quadoa, Optiland, OSLO).  It is the
recommended way to drive the library when you want to see what
you're doing rather than script it.

## Install + launch

```bash
pip install -e ".[gui]"                  # GUI extra: PySide6 + pyvista + h5py
python run_lumenairy_designer.py --demo  # launch with the AC254-100-C demo
```

After install, a console-script entry point is also registered:

```bash
lumenairy-designer --demo
```

> **Renamed in 3.5.9.**  The application was originally called
> "Optical Designer" with a matching `optical-designer` script and
> `run_optical_designer.py` launcher.  Both legacy aliases were
> removed in 3.6.1.  Existing user customisations (saved
> workspaces, recent files, dock layouts, pinned docks) survive
> the rename and the alias removal because the underlying
> `QSettings('lumenairy', 'OpticalDesigner')` storage key is
> deliberately unchanged.

## Application shell

The main window is a `QMainWindow` with five permanent areas:

1. **Top toolbar / workspace tabs** — the Design / Optimize /
   Analysis / Wave Optics / Tolerancing / Materials top-of-window
   strip.  Each tab is a saved dock-visibility preset; switching
   tabs hides docks not in that workspace and restores docks that
   are.  Per-tab dock geometry is preserved across switches via
   `QMainWindow.saveState()` / `restoreState()`.
2. **Top docks: 2D Layout, 3D Layout** — the always-visible
   geometry views that drive most of the design feedback loop.
3. **Central widget: Element Table + Surface Detail Panel** — the
   prescription editor.  Top half is the element list (one row per
   optical element); bottom half is the surface sub-table for the
   selected element + a source-row form when row 0 is selected.
4. **Right docks: System Data, Spot Diagram, Library, ...** — the
   per-workspace analysis panels.
5. **Bottom docks: Optimizer, Sliders, Tolerance, Wave Optics, ...**
   — heavier interactive panels.  Most are tabified by default
   so you can flip between them.

Every dock is float-/dock-/closeable.  Right-click any title bar
to drag it out into a separate window (multi-monitor friendly).

## Workspace tabs

The workspace strip is the GUI's organising principle.  Default
workspaces (3.6.1):

| Workspace | Default docks |
|---|---|
| **Design** | 2D Layout · 3D Layout · System Data · Library |
| **Optimize** | 2D Layout · Optimizer · Sliders |
| **Analysis** | 2D Layout · Spot Diagram · Ray Fan / OPD · System Data · PSF / MTF |
| **Wave Optics** | 2D Layout · Wave Optics · Zernike · Interferometry |
| **Tolerancing** | 2D Layout · Tolerance · Sensitivity |
| **Materials** | Materials · Glass Map |

Every other dock (caustic diagnostic, through-focus, footprint,
distortion, spot-vs-field, field browser, ghost analysis, jones
pupil, phase retrieval, Richards-Wolf, partial-coherence, RCWA,
LG aberration, Shack-Hartmann, multi-config, Python REPL, ...)
is **available** but **not opened by default** in any workspace.
Add the ones you want via *View > Configure Workspace Docks…*
(promoted to a top-level View action in 3.6.1).  All
specialty docks are also reachable from the *View* menu's flat
toggle list, organised into four groups: Layouts & overview,
Geometric analysis, Wave optics & specialty, Materials &
utilities.

`Ctrl+1` … `Ctrl+9` jumps directly to a workspace tab.
Right-click a tab to manage / rename / duplicate / delete.  The
`+` button at the right end of the strip adds a new workspace.
Workspace state persists in `QSettings` and is migrated forward
when `DEFAULTS_REVISION` bumps (currently 6).

## Element table — the prescription editor

The central widget is the prescription editor.  Each row in the
top table is an **element** (lens, mirror, DOE, source,
detector), not a raw surface.  The Distance column is the
distance from the previous element to this one — no air-gap
confusion.

* **Element view (default)** — one row per optic with columns
  Elem# / Name / Type / Distance / Tilt X / Tilt Y / Decenter X /
  Decenter Y (or Z / Rx / Ry / X / Y in **Absolute coordinates**
  mode, toggleable via the toolbar).
* **Surface view** — flat Zemax-style table showing every
  refractive surface plus air gaps.  Toggle via the *Element View
  / Surface View* toolbar button.
* **Selection cross-link** (3.6.1) — clicking a row highlights
  the corresponding element in the 2D layout (amber rectangle)
  and 3D layout (gold ring).  The reverse direction (clicking
  in the layout selects the element row) is also wired.
* **Surface detail panel** — opens for the currently-selected
  element, showing each internal surface with editable Radius /
  Thickness / Glass / Semi-Diam / Conic / Radius Y / Conic Y
  cells.
* **Source detail form** — replaces the surface sub-table when
  Source (row 0) is selected.  Combo-box source-type chooser plus
  per-type parameter rows (only the relevant ones for the chosen
  type are visible).  Source types: `plane_wave`, `gaussian`,
  `gaussian_aperture`, `top_hat`, `fiber_mode`, `point_source`,
  `emitter_array`.

### Right-click context menu on the surface sub-table

* **Attach slider to this `<field>…`** (3.6.1, OSLO-inspired).
  Right-click any numeric cell (Radius / Thickness / Semi-Diam /
  Conic / Radius Y / Conic Y) and pick "Attach slider to this
  parameter…".  The cell is promoted to an optimization
  variable, the Sliders dock raises automatically, and the new
  slider pulses amber for ~3 seconds so you can see which one
  was added.  Drag it → 2D and 3D layouts update live.
* **Edit Asphere coefficients…** — opens the asphere editor
  (even-power coefficients up to r²⁰, live sag preview).
* **Edit Biconic (Ry, ky)…** — anamorphic Y overrides.
* **Edit Freeform XY polynomial…** — `i + j ≤ N` polynomial sag.
* **Edit AR coating…** — broadband / narrowband AR with
  wavelength range + R target.
* **Propagate "<glass>" to all cemented faces in this element**
  — convenience for doublets / triplets.

### Source visualisation in the layouts (3.6.1)

When the Source row is selected, both 2D and 3D layouts draw a
per-source-type glyph at the source plane (z = 0) in mint green:

* **plane_wave** — vertical bar across the EPD with three
  propagation arrows (2D); disc cap perpendicular to the optical
  axis plus a propagation cone (3D).
* **gaussian / gaussian_aperture** — filled ellipse (2D) /
  oblate sphere (3D), sized by `beam_diameter_mm` or `sigma_mm`.
* **top_hat** — square cap (2D) / disc (3D) of width
  `top_hat_diameter_mm`.
* **fiber_mode** — annular ring outline (MFD-derived radius).
* **point_source** — small dot.
* **emitter_array** — grid of dots at the configured pitch
  (capped at 7×7 visible).

The glyph carries a description label above it (output of
`SourceDefinition.describe()`).  Source-type combo changes
update the layouts immediately (no debounce).

## 2D Layout

Interactive cross-section showing lenses, glass fills, and
traced rays.

* **Source** — drawn as a per-source-type glyph at z = 0.
* **Refractive surfaces** — sampled curves using the core
  `surface_sag_biconic` so conic / aspheric polynomial / biconic-Y
  contributions appear correctly.
* **Glass fills** — semi-transparent rectangles between
  successive refractive surfaces of the same element.
* **Mirrors** — vertical line with hatch marks.
* **Image plane** — dashed line + "Image" label at the detector
  position.
* **Rays** — drawn in world-frame z (3.6.1 hotfix-2).  For each
  alive input ray: a parallel pre-lens segment from z = 0 to the
  first lens surface, then through-system segments using the
  per-surface positions returned by the trace's history.  Colour
  is wavelength-derived by default; override via *View > Colors*
  > Ray color.
* **Source-preview rays** — optional overlay of upstream→
  downstream rays illustrating propagation direction (parallel
  for plane wave, diverging cone for fiber, etc.).  Off by
  default; enable via the per-system preference
  `model.prefs['show_source_preview'] = True`.
* **Selection highlight** — amber translucent rectangle on the
  currently-selected element's z-zone.
* **Click** anywhere in a surface zone to select that element
  (table + detail panel update).
* **Scroll wheel** zooms; **drag** pans.

## 3D Layout

Interactive PyVista / VTK rendering of the system.

* Orbit (left-drag), zoom (scroll), pan (middle-drag).
* Axes gizmo in the corner (X / Y / Z labels).
* Toolbar buttons: *Refresh*, *Reset View*, *Front / Side / Top /
  Iso* axis snaps.
* **Camera persistence (3.6.1 hotfix-3)** — the camera position
  is preserved across `system_changed` rebuilds.  Editing a
  parameter no longer resets your view; only the very first
  rebuild snaps to iso, and the *Reset View* button still
  re-snaps when you want it.
* Refractive surfaces drawn as curved discs evaluated with
  `surface_sag_biconic`.
* Mirrors drawn as opaque discs with edge rings.
* Sources drawn as PyVista primitives (Disc, Sphere, Cone,
  MultiBlock for emitter arrays).
* Rays drawn as line strips coloured by wavelength.
* Selection highlight: gold ring around the highlighted element.

## Wave Optics dock

The most full-featured dock.  Two tabs:

### Tab 1 — Per-element propagation

Wave-optics simulation through the prescription, surface by
surface.

* **Quick-run preset bar** at the top: *Fast preview* (N=512,
  dx=4 µm, ASM, complex64), *Production* (N=1024, dx=2 µm, ASM,
  complex128, bandlimit ON), *Sub-nm validation* (N=2048,
  dx=1 µm, real-lens-traced sub=1, complex128).  One-click sane
  defaults.
* **Method dropdown** — ASM, Fresnel, Fraunhofer, Rayleigh-
  Sommerfeld, SAS, Fresnel MFT, Fraunhofer MFT, ASM MFT, GBD,
  HFPI, Huygens-Fresnel, Subaperture.
* **Bandlimit (Matsushima)** checkbox.
* **Convert focal field to chief-relative OPD** checkbox (uses
  `apply_fresnel_curvature`, R = v − f).
* **MFT focal-zoom group** (revealed for MFT methods): output
  dx, output N, output centre x/y.
* **Detector model** group: optional `apply_detector` post-
  processing (pixel pitch, QE, read noise, dark current,
  exposure).
* **Lens model** dropdown: ASM phase-screen / apply_real_lens /
  apply_real_lens_traced / apply_real_lens_maslov.
* **Compute backend**: NumPy / pyFFTW / SciPy / CuPy.
* **Memory-aware forecast strip**: peak RAM, disk, estimated
  runtime, with warnings for infeasible configurations
  (memory exceeded, disk full, > 24 h runtime).
* **Output** — save to HDF5 / Zarr; per-plane checkboxes; folder
  picker.
* **PSF display** — log-scale 2D plot + cross-section after run.

### Tab 2 — Custom MHS chain

Drives `lumenairy.MhsPipeline.from_prescription` directly.  Pick
a per-subdomain method, set pre/post free-space distances,
*Build pipeline* to populate the subdomain table, *Run pipeline*
to propagate.  Useful for advanced chained-domain workflows.

## Optimizer dock

Hybrid wave / ray design optimization via the core library's
`design_optimize`.

* **Variable selection** — one-click *Add variable* dialog
  (checkbox grid: rows are surfaces, columns are
  radius/thickness/glass/conic/...).  Or right-click a cell in
  the prescription editor and pick *Attach slider…*.
* **Geometric merits** — RMS spot, EFL target, BFL target,
  Seidel spherical, min thickness, max f/#, chromatic focal
  shift, tolerance-aware.
* **Wave merits** — Strehl, RMS wavefront, spot size, chromatic
  shift, match-ideal-system (validation), Zernike coefficient
  targets.
* **Wavelength / field weight editors** with photopic + cos⁴
  presets.
* **Compute backend** group (3.6.1) — Max iterations + JAX wave-
  propagator toggle.  When enabled, routes the wave leg through
  `apply_real_lens_traced_jax` so `design_optimize`'s
  `jac='auto'` can build analytic Jacobians for JAX merit terms.
* **Primary "Optimize" button** auto-routes to the wave engine
  when a wave merit is selected.  Advanced *Global Search…* and
  *Wave Optimize…* buttons under a disclosure row.
* **Live convergence plot** (merit vs iteration) inside the
  dock.

## Sliders dock

OSLO-style live parameter tuning.  Each registered optimization
variable becomes a slider with a per-parameter range
(conic ±2 absolute; thickness / distance bounded below at 0;
others ±50%).  Drag a slider → 2D / 3D layouts and any open
analysis docks update live.  *Snapshot* button preserves the
current state for A/B comparison via the Snapshots dock.

## Tolerance dock

Monte-Carlo perturbation sweeps.

* Per-knob 1σ tolerances: radius (%), thickness (mm), decenter
  (mm).
* **Run MC** in background; live histogram update as trials
  arrive.
* **Limitations banner** (3.6.0+) up-front: the bundle-level
  decenter is a first-order approximation; for full per-element
  decenter / tilt / form-error MC, use the core
  `monte_carlo_tolerancing` API in a script.
* **Export Report** button: structured JSON or text with
  versioned schema, per-knob tolerances, summary statistics
  (mean / std / median / p05 / p95 / min / max for both RMS
  spot and EFL), full per-trial arrays, and a `limitations`
  field documenting the dock's MC scope.

## Caustic Diagnostic dock (3.5.9+)

Wraps `caustic_diagnostic` + `plot_caustic_diagnostic` from the
core library (3.5.4).  Configurable fan radius and per-gap
sample count; optional post-surface sample length.  Plots
det(J) along the chief-ray axis with caustic crossings ranked
by Maslov index, plus a text summary.

## Specialty analysis docks

Available via View > Configure Workspace Docks…

* **PSF / MTF** — log-scale PSF + radial MTF, polychromatic-
  Strehl across the optimizer's wavelength list.
* **Through-focus** — axial Strehl / peak / RMS / d4σ scan
  with best-focus marker and CSV export.
* **Spot vs Field** — spot-size sweep across field positions.
* **Distortion** — F/Tan-θ / F-θ residual grid.
* **Footprint** — beam footprint at selected surfaces.
* **Field Browser** — browse saved HDF5 / Zarr planes; route
  any plane into Zernike / Interferometry / PSF-MTF docks.
* **Sensitivity** — ranked d(merit)/d(var) bar chart with a
  selectable output metric.
* **Interferometry** — Twyman-Green fringe simulator + N-step
  phase-shift extraction.
* **Phase Retrieval** — Gerchberg-Saxton / error-reduction with
  preset target images.
* **Ghost Analysis** — surface-pair ghost intensities.
* **Jones Pupil** — full polarization characterisation.
* **Multi-Config** — joint optimisation across multiple
  configurations.
* **Richards-Wolf** (3.6.0) — high-NA vector-diffraction PSF.
* **Partial Coherence (Köhler)** (3.6.0) — Köhler-decomposed
  extended-source imaging.
* **Shack-Hartmann** (3.6.0) — virtual MLA wavefront sensor on
  the most recent wave-optics focal field.
* **LG Aberration Tensor** (3.6.0) — Laguerre-Gauss aberration
  tensor heat-map with Seidel-equivalent labels.
* **RCWA Grating** (3.6.0) — 1-D rigorous-coupled-wave grating
  efficiency with wavelength-sweep plot.

## Menu reference

* **File** — New, Open Prescription File…, Save Design (JSON),
  Save Design As… (JSON, 3.6.0), Open Design (JSON), Open Demo
  Lens, Export Prescription…, Export Python Sim Script…, Quit.
* **Edit** — Undo, Redo, Save Snapshot, Restore Last Session.
* **Insert** — Lens (plano-convex / biconvex / achromat /
  cylindrical / biconic), Mirror, DOE, Source (3.6.0: presets
  for plane wave / Gaussian / Gaussian aperture / top-hat /
  fiber-mode / point source), Thorlabs Catalog (grouped by
  family + EFL), Repeat last insert, Delete element, Find
  nearest Thorlabs part…
* **Analysis** — Retrace, F5..F10 one-keystroke launchers
  (wave optics / retrace / through-focus / Zernike / PSF-MTF /
  caustic), the analysis docks, plus *Custom MHS chain* and the
  3.6.0 specialty docks.
* **View** — *Configure Workspace Docks…* (3.6.1), per-dock
  toggles in four groups, Workspace submenu, Colors, Theme.
* **Preferences** — Units, Auto-retrace mode, Error-routing
  policy.
* **Tools** — Scale system…, Find nearest Thorlabs part…, Quick
  Zernikes from ray-trace OPD, Chromatic focal shift…
* **Options** — Lens function options… (per-function kwarg
  overrides).
* **Help** — Command Palette (Ctrl+K), Keyboard Shortcuts,
  What's New in 3.6.1…, GUI README…, Examples folder…, Wiki /
  Documentation, Report a Bug, About.

## Keyboard shortcuts

| Action | Shortcut |
|---|---|
| New system | Ctrl+N |
| Open prescription | Ctrl+O |
| Save design as JSON | Ctrl+S |
| Save design As JSON | Ctrl+Shift+S |
| Quit | Ctrl+Q |
| Undo / Redo | Ctrl+Z / Ctrl+Y |
| Save snapshot | Ctrl+B |
| Insert plano-convex singlet | Ctrl+L |
| Insert achromatic doublet | Ctrl+Shift+L |
| Insert flat mirror | Ctrl+M |
| Repeat last insert | Ctrl+R |
| Delete element | Ctrl+D |
| Focus element table | Ctrl+E |
| Move selected element up / down | Alt+↑ / Alt+↓ |
| Bump element distance ±0.1 mm | Shift+↑ / Shift+↓ |
| Bump element distance ±1 mm | Ctrl+Shift+↑ / Ctrl+Shift+↓ |
| Retrace | Ctrl+T |
| Run Wave Optics | F5 |
| Retrace | F6 |
| Through-focus scan | F7 |
| Zernike decomposition | F8 |
| PSF / MTF | F9 |
| Caustic diagnostic | F10 |
| Workspace tab N | Ctrl+1 … Ctrl+9 |
| Compact mode (toggle menus / titlebars) | F11 |
| Command palette | Ctrl+K (or Ctrl+Shift+P) |

`Help > Keyboard Shortcuts` opens a sortable + filterable
table of every shortcut (3.6.0).  `Help > What's New in 3.6.1…`
opens the in-app changelog modal that pops once per release.

## Embedded Python REPL

The *Python Console (REPL)* dock provides an interactive
console with the model and library pre-bound:

* `model` — the GUI's `SystemModel` (mutable; edits propagate
  back to the table / layouts).
* `np` — numpy.
* `plt` — matplotlib.pyplot (when available).
* `result` — the most recent `TraceResult`.
* `wave` — the most recent wave-optics result dict (set by the
  Wave Optics dock after each run; carries `planes`, `I_focus`,
  `propagation_result`, etc.).
* `la` — `lumenairy` (3.6.0+).

Examples printed in the banner cover the most common workflows:
load a Thorlabs lens via `la.thorlabs_lens(...)`, push it into
the model with `model.load_prescription(...)`, save to the user
library with `la.save_lens(...)`, and plot the most recent
wave-optics PSF with
`plt.imshow(np.abs(wave['planes'][-1]['field'])**2)`.

## Persistence

* **Native JSON design format** — `Ctrl+S` (Save Design) writes
  a self-contained JSON describing the prescription, source,
  optimization variables, and lens-options preferences.
* **Autosave** — every edit triggers a debounced (1 s) autosave
  to `~/.lumenairy/last_session.json`.  *Edit > Restore Last
  Session* brings it back after a crash or accidental close.
* **Snapshots dock** — name-and-save designs in-session for
  A/B comparison (`Ctrl+B`).  Double-click a snapshot to
  restore (the restore is itself undoable).
* **User Library** — persistent material / lens / phase-mask
  catalog stored in `~/.lumenairy/user_library/`.  Available
  from Python scripts via `la.save_material`, `la.save_lens`,
  `la.save_phase_mask` — the GUI's Library dock browses the
  same store.

## Known beta-quality friction

These items are documented gaps that are tracked but not yet
fixed:

* The Tolerance dock's MC engine is a lightweight ray-trace MC
  collecting RMS spot + EFL only.  Decenter is bundle-level,
  not per-element.  For Strehl-yield curves and per-element
  decenter / tilt / form-error MC use
  `lumenairy.monte_carlo_tolerancing` in a script.
* The Library dock browses the user library only; the Thorlabs
  catalog is reachable via *Insert > Thorlabs Catalog* and
  *Tools > Find nearest Thorlabs part…* but not via the
  Library dock.
* The 3D layout uses VTK / OpenGL; on Windows in offscreen Qt
  mode the underlying VTK render-window can fail to initialise
  cleanly, which makes headless smoke tests of the full
  MainWindow unreliable.  The fallback path renders a static
  label.
* Some specialty docks (Richards-Wolf, partial-coherence, RCWA,
  Shack-Hartmann, LG aberration) shipped in 3.6.0 with minimal
  default plotting; deeper visualisation polish is on the
  roadmap.
* The optical-design workflow patterns inspired by Optiland /
  Zemax / OSLO landed as Stage C in 3.6.1 but are still
  evolving — expect adjustments to the source-preview overlay,
  the attach-slider amber pulse, and the Workspace defaults
  trim in subsequent minor releases.

## Reporting issues

The GUI is in active beta.  When filing an issue, include:

* OS + Python version (e.g. Windows 11, Python 3.13.x).
* lumenairy version (`from lumenairy import __version__`).
* PySide6 version (`PySide6.__version__`).
* The `lumenairy_designer.workspace` JSON export of your
  workspace state (View > Workspace > Export…) when the bug is
  layout-related.
* A minimal-repro Python snippet using the REPL when the bug
  is data-related — most bugs reproduce by constructing a
  `SystemModel`, calling `load_prescription`, and asserting on
  the visible result.

Issues at https://github.com/travaj24/LumenAiry/issues — tag
GUI-related reports with the `gui` label.
