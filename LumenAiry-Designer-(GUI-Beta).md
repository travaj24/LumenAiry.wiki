# LumenAiry Designer — GUI (beta)

> **Status: BETA.**  The desktop GUI tracks the same version
> number as the core library but its UX is still evolving rapidly.
> Layouts, dock arrangements, menu organisation, default
> workspaces, signal wiring, and even menu / dock names may
> change between minor releases.  Pin a specific lumenairy
> version if you depend on a particular GUI behaviour.

[![PyPI](https://img.shields.io/pypi/v/lumenairy.svg)](https://pypi.org/project/lumenairy/)

LumenAiry Designer is a PySide6 desktop application built on top of
the core `lumenairy` library.  It exposes the library's ray-tracing,
wave-optics, optimisation, and tolerancing capabilities through an
interactive workspace-based UI suited to the kind of design-review
work people do in commercial tools (Zemax, CodeV, Quadoa, Optiland,
OSLO).  Use it when you want to see what you are doing rather than
script it.

This page is task-oriented.  Each workflow starts at the workspace
tab you would actually click and walks through to a result.  The
dock inventory at the bottom is the reference for "where does X
live?".

## Quick start: launching the GUI

For end-users (from PyPI or a wheel):

```bash
pip install lumenairy[gui]               # GUI extra: PySide6 + pyvista + h5py
lumenairy-designer --demo                # launch with the AC254-100-C demo
```

For developers (from a source checkout):

```bash
pip install -e ".[gui]"                  # editable / developer install
python run_lumenairy_designer.py --demo  # the script in the repo root
# `lumenairy-designer --demo` also works after the editable install.
```

What you see on first launch:

* Top strip: workspace tabs **Design / Optimize / Analysis /
  Wave Optics / Tolerancing / Materials**.  Click a tab to switch
  the visible docks.  `Ctrl+N` jumps directly to the *N*-th
  workspace tab (so `Ctrl+1` … `Ctrl+6` reach the six default
  tabs); indices past the last tab do nothing.  If you add a 7th+
  workspace, `Ctrl+7` and beyond start working for them.
* Top docks: as of the 3.7.10 workspace reorg, **2D Layout** and
  **3D Layout** are both Design-only by default — every other tab
  drops the layout dock so its headline tool (Optimizer, Wave
  Optics, Tolerance, …) gets the dominant space.  Either layout
  can still be added to any workspace via the dock selector — see
  the default-docks table below.
* Centre: **Element Table** + **Surface Detail Panel** — the
  prescription editor.  Top half lists elements; bottom half shows
  the surfaces of the selected element (or a source-row form when
  row 0 is selected).
* Right and bottom: per-workspace analysis panels.  Most are
  tabified by default; right-click a dock title bar to float it
  into a separate window.

Right-clicking any title bar lets you drag the dock out into a
separate window — multi-monitor friendly.

## Workflow: design a lens from scratch

**Workspace tab: Design.**  Default docks are System Data, 2D Layout,
3D Layout, Library, Snapshots.

1. **Insert your first element.**  *Insert > Lens > plano-convex /
   biconvex / achromat / cylindrical / biconic* (or `Ctrl+L` for
   plano-convex, `Ctrl+Shift+L` for an achromatic doublet).  Or pull
   one from the **Library** dock or *Insert > Thorlabs Catalog…*.
2. **Edit it in the Element Table.**  Each row is an optic, not a
   raw surface.  The Distance column is the distance from the
   previous element — no air-gap confusion.  Toggle to absolute
   coordinates via the toolbar if you prefer Z / Rx / Ry / X / Y.
3. **Edit surfaces in the Surface Detail Panel.**  The bottom half
   of the central widget opens for the currently selected element,
   showing each surface with editable Radius / Thickness / Glass /
   Semi-Diam / Conic / Radius Y / Conic Y cells.  Right-click any
   numeric cell for the asphere / biconic / freeform / AR-coating
   editors.
4. **See it in the Layouts.**  2D Layout draws the cross-section
   (lenses, glass fills, traced rays, source glyph at z = 0); 3D
   Layout renders the same in PyVista (orbit / zoom / pan, axes
   gizmo, Front / Side / Top / Iso snaps).  Click a surface in
   either view to select the element back in the table; the
   selection highlight pulses amber in 2D and gold in 3D.
5. **Set the source.**  Click row 0 in the Element Table to open
   the source-detail form.  Pick a type (`plane_wave`, `gaussian`,
   `gaussian_aperture`, `top_hat`, `fiber_mode`, `point_source`,
   `emitter_array`) and fill in the per-type parameter rows.  The
   source glyph updates in both layouts immediately.
6. **Save the design.**  `Ctrl+S` writes a self-contained JSON
   describing prescription + source + optimization variables.
   *File > Export Prescription…* writes the prescription dict in
   the canonical schema.  To read it back in a script, `json.load`
   the file and feed the dict to a top-level helper — e.g.
   `la.trace_prescription(p, ...)` to trace it or
   `la.surfaces_from_prescription(p)` to build the surface list
   (there is no top-level `la.load_prescription`; that name exists
   only as a method of the GUI's `SystemModel`, i.e.
   `model.load_prescription(p)` in the REPL).  *File > Export Python
   Sim Script…* emits a standalone Python script that reproduces
   the system.

Autosave fires after every edit (debounced 1 s) to
`~/.lumenairy/last_session.json`; *Edit > Restore Last Session*
brings it back after a crash.  *Preferences > Auto-retrace* sets
how aggressively the trace refreshes: **On every edit** (the
default — a 200 ms debounced re-trace after each change), **Geometric
only** (skip the wave-optics leg so big edits stay snappy), or
**Manual** (nothing re-traces until you press `Ctrl+T`).

## Workflow: optimize a design

**Workspace tab: Optimize.**  Default docks are Optimizer, Sliders,
Spot Diagram, Ray Fan / OPD, PSF / MTF, System Data, Snapshots.

1. **Pick variables.**  Either click *Add variable* in the Optimizer
   dock (checkbox grid: rows are surfaces, columns are
   radius / thickness / glass / conic / …), or right-click any
   numeric cell in the prescription editor and choose *Attach
   slider to this parameter…*.  The Sliders dock raises
   automatically and the new slider pulses amber for ~3 seconds.
2. **Pick a merit function.**
   * Geometric: RMS spot, EFL target, BFL target, Seidel spherical,
     min thickness, max f/#, chromatic focal shift, tolerance-aware
     budgets.
   * Wave: Strehl, RMS wavefront, spot size, chromatic shift,
     match-ideal-system (validation), Zernike coefficient targets.
3. **Configure wavelengths and fields** in the weight editors
   (photopic + cos⁴ presets bundled).
4. **Run.**  Press **Optimize**.  The button auto-routes to the
   wave engine when a wave merit is selected; *Global Search…* and
   *Wave Optimize…* live under the disclosure row for the
   advanced cases.  The live convergence plot updates as iterations
   land.
5. **Tune interactively in parallel.**  Drag any slider in the
   Sliders dock.  2D / 3D layouts and every open analysis dock
   update live (OSLO-style).  Press *Snapshot* (`Ctrl+B`) before a
   change to enable A/B comparison via the Snapshots dock.

For autodiff-driven optimisation, enable the **JAX wave-propagator
toggle** in the Optimizer's Compute Backend group.  The wave leg
routes through `apply_real_lens_traced_jax` and `design_optimize`'s
`jac='auto'` builds analytic Jacobians for JAX merit terms.

*Why flip it?*  Normally the optimizer measures each variable's
effect by nudging it and re-running the whole simulation (finite
differences) — cheap for a handful of knobs, but slow and noisy
when there are many, because the cost grows with the number of
variables and the answer is only as good as the nudge step you
chose.  With JAX on, the wave propagator is *differentiable*, so the
gradient of every merit term with respect to *every* variable comes
out of a single backward pass — the cost is roughly one extra
forward-run regardless of how many knobs there are.  Reach for it
when you have many free parameters (freeform polynomial
coefficients, multi-element spacings) or a wave merit (Strehl, RMS
wavefront) whose tiny gradients finite differences struggle to
resolve cleanly.

## Workflow: analyze a finished design

**Workspace tab: Analysis.**  Default docks are Spot Diagram, Ray Fan
/ OPD, PSF / MTF, Distortion, Spot vs Field, Field Browser, Footprint,
Through-focus, Caustic.

One-keystroke launchers from the *Analysis* menu:

| Key | Analysis |
|---|---|
| F5 | Run Wave Optics |
| F6 | Retrace (geometric) |
| F7 | Through-focus scan |
| F8 | Zernike decomposition |
| F9 | PSF / MTF |
| F10 | Caustic diagnostic |

* **Spot Diagram** — geometric spot at the image plane.
* **Ray Fan / OPD** — tangential / sagittal ray and OPD fans.
* **PSF / MTF** — log-scale PSF plus radial MTF, polychromatic-Strehl
  across the optimizer's wavelength list.
* **Through-focus** — axial scan of Strehl / peak / RMS / d4σ with a
  best-focus marker and CSV export.
* **Spot vs Field**, **Distortion**, **Footprint**, **Field
  Browser** — field-resolved diagnostics.  Add them to the
  workspace via *View > Configure Workspace Docks…* if they aren't
  already showing.
* **System Data** dock summarises EFL, BFL, FoV, f/#, paraxial
  image distance, image-plane RMS WFE, Strehl.
* **Caustic Diagnostic** dock plots `det(J)` along the chief-ray
  axis with caustic crossings ranked by Maslov index.
  *Reading it:* `det(J)` is the local stretch factor of the ray
  bundle's cross-section — how much area a small patch of rays
  spans as it propagates.  Where it crosses zero the bundle
  momentarily collapses to a line or a point: that is a caustic, a
  focus.  The Maslov index counts how many such focal crossings a
  ray has already passed through, which is exactly the bookkeeping
  the asymptotic propagators need to keep the phase correct (each
  focus adds a known phase jump).  So this dock really answers
  "*where, and how many times, does the beam focus along the axis,
  and is my propagator handling each focus correctly?*"

## Workflow: high-contrast imaging

**Workspace tab: Wave Optics.**  Default docks are Wave Optics,
Zernike, Phase Retrieval, Interferometry, Jones Pupil, Partial
Coherence.

The Wave Optics dock is the centre of gravity.  Two tabs:

* **Per-element propagation** — wave-optics simulation through the
  prescription, surface by surface.  Quick-run preset bar offers
  *Fast preview* (N=512, dx=4 µm, ASM, complex64, bandlimit ON),
  *Production* (N=1024, dx=2 µm, ASM, complex128, bandlimit ON),
  and *Sub-nm validation* (N=2048, dx=1 µm, real-lens-traced sub=1,
  complex128).  Method dropdown covers ASM, Fresnel, Fraunhofer,
  Rayleigh-Sommerfeld, SAS, Fresnel MFT, Fraunhofer MFT, ASM MFT,
  GBD, HFPI, Huygens-Fresnel, Subaperture.  Lens-model dropdown
  picks `ASM phase-screen (fastest)` / `apply_real_lens` /
  `apply_real_lens_traced` / `apply_real_lens_maslov` (the first is
  the inline ASM phase-screen path, not a separate thin-lens
  function).  Memory-aware forecast strip warns before infeasible
  runs; it drives `estimate_op_memory` from
  [[Function-Reference-Memory]] so the same forecast is scriptable
  for headless batch runs.

  *What the preset knobs mean.*  **N** is the grid sampling — how
  many pixels across the field; a bigger N resolves a finer field
  but costs roughly *N²* in both memory and time, so doubling N
  quadruples the bill.  **dx** is the pixel pitch — a smaller dx
  resolves steeper phase ramps (high-angle rays), but the simulated
  window is `N·dx`, so shrinking dx without raising N shrinks the
  physical aperture you can fit.  **complex64 vs complex128** trades
  about 2× speed and memory for single- vs double-precision phase
  accuracy — fine for previews, but single precision can lose the
  last nanometre of OPD.  **Bandlimit** suppresses the aliased
  high-angle content that the angular-spectrum (ASM) transfer
  function would otherwise wrap back into the window as spurious
  energy.  Rule of thumb: *Fast preview* to frame the problem and
  iterate, *Production* for a design review, and *Sub-nm
  validation* only when you are chasing OPD at the nanometre level.
* **Custom MHS chain** — drives `lumenairy.MhsPipeline.from_prescription`
  directly: per-subdomain method, pre/post free-space distances,
  build pipeline, run.  Use it for advanced chained-domain
  workflows.

For coronagraph design, add the coronagraph dock via *View >
Configure Workspace Docks…*.  It chains the Wave Optics result
through `apply_lyot_focal_plane_mask` / `apply_vortex_phase_mask` /
`apply_lyot_stop` / `apply_apodized_pupil`, and reports a
log-scale contrast plot.  The **Jones Pupil** dock characterises
polarisation across the pupil; the **Richards-Wolf** dock handles
high-NA vector focusing; the **Partial Coherence (Köhler)** dock
runs Köhler-decomposed extended-source imaging.

After a Wave Optics run, route the resulting plane into the
**Zernike** dock for decomposition, the **Interferometry** dock
for Twyman-Green fringe simulation + N-step phase-shift
extraction, or the **Phase Retrieval** dock for Gerchberg-Saxton
work.

## Workflow: tolerancing

**Workspace tab: Tolerancing.**  Default docks are Tolerance,
Sensitivity, Spot Diagram, Optimizer, Multi-Config, Diagnostics.

1. **Rank what matters.**  Open the Sensitivity dock and pick an
   output metric (RMS spot, EFL, Strehl, ...).  The bar chart
   shows `d(merit)/d(var)` for every registered optimisation
   variable.  Physically, each bar is how far the output metric
   moves per unit change of that one knob, so the tallest bars are
   the surfaces and spacings the shop must hold tightest — this is
   your tolerance budget, telling you where the precision (and
   money) needs to go *before* you ever run a Monte Carlo.
2. **Set per-knob 1σ tolerances** in the Tolerance dock — radius
   (%), thickness (mm), decenter (mm).
3. **Run Monte Carlo.**  The trials run in a background thread;
   the histogram updates live.
4. **Export the report** — structured JSON or text with a
   versioned schema, per-knob tolerances, summary statistics
   (mean / std / median / p05 / p95 / min / max for RMS spot and
   EFL), full per-trial arrays, and a `limitations` field
   documenting the dock's MC scope.

Note: the dock's MC engine is a lightweight ray-trace MC that
collects RMS spot + EFL only, and the decenter is bundle-level.
For Strehl-yield curves and per-element decenter / tilt /
form-error MC, use `lumenairy.monte_carlo_tolerancing` in a script.

## Workflow: load a folded `.zmx` design

1. *File > Open Prescription File…* → pick the `.zmx`.  Coord
   breaks, decenters, tilts, and `MIRROR` glass tags are parsed
   into the prescription dict.
2. The 3D Layout renders the folded geometry in world coordinates
   automatically.
3. *Analysis > F6 Retrace* runs the world-frame trace through
   `trace_world(world_surfaces_from_prescription(p), ...)`.
4. *Analysis > System Data* reports paraxial image-plane placement
   via `paraxial_focus_world`.

For the scripting equivalent without the GUI, see
[[Guide Folded Designs]].

## Materials workflow

**Workspace tab: Materials.**  Default docks are Materials, Glass Map,
System Data, Optimizer.

The Materials dock is a `refractiveindex.info`-backed glass picker.
Browse by family or by Abbe number; the Glass Map shows the
classic `(V_d, n_d)` plot with the current glass selection
highlighted.  Pick a glass and right-click it in any Surface
Detail Panel `Glass` cell to assign it.

## Reference: dock inventory by workspace

Default workspaces (as of v5.14.3, from
`lumenairy/ui/workspace.py` `DEFAULT_WORKSPACES`,
`DEFAULTS_REVISION=7`):

| Workspace | Default docks |
|---|---|
| **Design** | System Data · 2D Layout · 3D Layout · Library · Snapshots |
| **Optimize** | Optimizer · Sliders · Spot Diagram · Ray Fan / OPD · PSF / MTF · System Data · Snapshots |
| **Analysis** | Spot Diagram · Ray Fan / OPD · PSF / MTF · Distortion · Spot vs Field · Field Browser · Footprint · Through-focus · Caustic |
| **Wave Optics** | Wave Optics · Zernike · Phase Retrieval · Interferometry · Jones Pupil · Partial Coherence |
| **Tolerancing** | Tolerance · Sensitivity · Spot Diagram · Optimizer · Multi-Config · Diagnostics |
| **Materials** | Materials · Glass Map · System Data · Optimizer |

The 3.7.10 reorg made **2D Layout** and **3D Layout** Design-only
by default: every other tab drops the layout dock (the central
prescription editor is always visible and gives the same geometric
orientation) so each tab's headline tool dominates the space.

Every other dock is **available** but **not opened by default** in
any workspace.  Add the ones you want via *View > Configure
Workspace Docks…*.  Most specialty docks also appear in the *View*
menu's flat toggle list, organised into four groups: Layouts &
overview, Geometric analysis, Wave optics & specialty, Materials &
utilities.  The seven v5.4 workflow docks (Coronagraph workflow,
AO closed loop, Operator algebra, Thin-film coatings, Wavefront
map, Chebyshev fit, Log viewer) are an exception — they are
registered but have **no** View-menu toggle and no Analysis-menu
entry, so the only way to surface them is *View > Configure
Workspace Docks…*.

### Specialty docks

Each specialty dock drives a Python API in `lumenairy` that you
can call directly from a script — useful for batch runs and
headless reproductions of GUI sessions.  The function-reference
links below show the script-level entry point each dock wraps.

* **Caustic Diagnostic** — [`caustic_diagnostic`](Function-Reference-Analysis#caustic-diagnostic)
  + `plot_caustic_diagnostic`; det(J) along the chief-ray axis
  with caustic crossings ranked by Maslov index.
* **PSF / MTF** — log-scale PSF + radial MTF, polychromatic Strehl.
* **Through-focus** — axial Strehl / peak / RMS / d4σ scan with
  best-focus marker and CSV export.
* **Spot vs Field** — spot-size sweep across field positions.
* **Distortion** — F·Tan-θ / F·θ residual grid.
* **Footprint** — beam footprint at selected surfaces.
* **Field Browser** — browse saved HDF5 / Zarr planes; route any
  plane into Zernike / Interferometry / PSF-MTF docks.
* **Sensitivity** — ranked d(merit)/d(var) bar chart.
* **Interferometry** — Twyman-Green fringe simulator
  ([`simulate_interferogram`](Function-Reference-Analysis#interferometry))
  + N-step phase-shift extraction (`phase_shift_extract`).
* **Phase Retrieval** —
  [`gerchberg_saxton`](Function-Reference-Analysis#phase-retrieval-gerchberg-saxton-family)
  / `error_reduction` / `hybrid_input_output` with preset target
  images.  All three accept `backend='jax'` per 4.7.
* **Ghost Analysis** —
  [`enumerate_ghost_paths`](Function-Reference-Analysis#ghost--non-sequential-stray-light)
  + `ghost_analysis` for surface-pair ghost intensities.
* **Jones Pupil** — full polarisation characterisation; see
  [[Function-Reference-Polarization]].
* **Multi-Config** — joint optimisation across multiple
  configurations via `MultiPrescriptionParameterization` in
  [[Function-Reference-Optimization]].
* **Richards-Wolf** — high-NA vector-diffraction PSF; drives
  [`richards_wolf_focus`](Function-Reference-Analysis#vector--richardswolf-focusing)
  / `debye_wolf_psf`.
* **Partial Coherence (Köhler)** — extended-source imaging via
  [`koehler_image`](Function-Reference-Analysis#coherence-and-partial-coherence-imaging)
  / `extended_source_image`.
* **Shack-Hartmann** — virtual MLA wavefront sensor on the most
  recent wave-optics focal field; drives `shack_hartmann` from
  [[Function-Reference-Adaptive-Optics]].
* **AO closed loop** (objectName `ao_closed_loop`) — the full
  deformable-mirror / wavefront-sensor / leaky-integrator control
  loop, with a live residual-error plot.  Where the Shack-Hartmann
  dock *measures* a wavefront, this dock *corrects* it iteratively;
  drives `ao_closed_loop` from [[Function-Reference-Adaptive-Optics]].
  Reachable only via *View > Configure Workspace Docks…*.
* **LG Aberration Tensor** — Laguerre-Gauss aberration tensor
  heat-map with Seidel-equivalent labels; drives `aberration_tensor`
  / `lg_seidel_label` from [[Function-Reference-Asymptotic]].
* **Thin grating** (objectName `thin_grating`) — 1-D thin-grating
  efficiency with a wavelength-sweep plot; drives
  [`thin_grating_efficiency_1d`](Function-Reference-Analysis#grating-efficiency-thin-grating-scalar-approximation)
  + `grating_efficiency_vs_wavelength`.  This dock is a *scalar*
  thin-element approximation — fast, but it does not solve
  Maxwell's equations across the grating.  For rigorous diffraction
  the library now ships a full native RCWA subsystem
  (`rcwa_efficiency_1d` / `rcwa_efficiency_2d`, `RCWAStack`,
  `RCWAResult`, `rcwa_convergence`) and a polynomial-modal-method
  (PMM) subsystem (`pmm_efficiency_1d` / `pmm_efficiency_2d`,
  `PMMStack`, `PMM2DStack`, `pmm_jones_1d` / `pmm_jones_2d`, plus
  slanted / segmented / dispersive-sweep variants).  The GUI dock
  still wraps only the scalar `thin_grating_efficiency_1d`, but the
  rigorous solvers are one import away in scripts — see
  [[Function-Reference-RCWA]] and [[Function-Reference-PMM]].
* **Snapshots** — name-and-save designs in-session for A/B
  comparison (`Ctrl+B`).
* **Python Console (REPL)** — interactive console with `model`,
  `np`, `plt`, `result` (most recent `TraceResult`), `wave` (most
  recent wave-optics result), and `la` (lumenairy) pre-bound.

The remaining docks were added in the v5.4 line and, as noted
above, are reachable only through *View > Configure Workspace
Docks…* (no View-menu toggle):

* **Coronagraph workflow** (objectName `coronagraph`) — a 4-stop
  high-contrast chain (apodised pupil → Lyot focal-plane mask →
  Lyot stop → image plane) with a live log-scale contrast curve.
  It threads the most recent Wave Optics result through
  `apply_apodized_pupil` / `apply_lyot_focal_plane_mask` /
  `apply_vortex_phase_mask` / `apply_lyot_stop`; see
  [[Function-Reference-Coronagraphs]].
* **Operator algebra** (objectName `algebra`) — surfaces
  `lumenairy.algebra` (eight operator kinds) as an editable operator
  *chain* with a tree view, a live ABCD-matrix display, save / load
  of a chain, and a "from prescription" populator
  (`Operator.from_prescription` / `CompositeOperator`).  Think of it
  as a symbolic bench where each element is a matrix you can compose
  and inspect; see [[Function-Reference-Operator-Algebra]].
* **Thin-film coatings** (objectName `coatings`) — a stack editor
  with a substrate dropdown, an R(λ) reflectance sweep, and AR /
  Bragg-HR quick templates over `elements/coatings.py`.  It also
  feeds the right-click *Edit AR coating…* surface editor; see
  [[Function-Reference-Materials-and-Coatings]].
* **Wavefront map** (objectName `wavefront_map`) — a 2-D OPD map
  with OPD-source / units / aperture-overlay controls and a live
  hook that refreshes on each optimiser iteration, so you can watch
  the wavefront flatten as the design converges.
* **Chebyshev fit** (objectName `chebyshev_fit`) — fits measured
  `z(x, y)` profilometer / interferometer data to 2-D Chebyshev
  coefficients via `chebyshev_fit_2d`, turning a measured surface
  into a freeform-surface description you can drop back into the
  prescription.
* **Log viewer** (objectName `log_viewer`) — a filterable telemetry
  view of per-Newton / per-SciPy-iteration / per-Monte-Carlo-trial
  progress with CSV export; reach for it to see *why* an optimise
  or tolerance run behaved the way it did.

### Element Table — right-click context menu

* **Attach slider to this `<field>…`** (OSLO-inspired) on any
  numeric cell promotes the cell to an optimisation variable and
  pulses the new slider amber.
* **Edit Asphere coefficients…** opens the asphere editor (even-
  power coefficients up to r²⁰, live sag preview).
* **Edit Biconic (Ry, ky)…** anamorphic Y overrides.
* **Edit Freeform XY polynomial…** `i + j ≤ N` polynomial sag.
* **Edit AR coating…** broadband / narrowband AR with wavelength
  range + R target.
* **Propagate "<glass>" to all cemented faces in this element**
  convenience for doublets / triplets.

### Menu reference

The menubar order is **File, Edit, Insert, Analysis, View,
Preferences, Options, Tools, Help** (Options precedes Tools).

* **File** — New, Open Prescription File…, Load Thorlabs Lens…,
  Save Design (JSON), Save Design As… (JSON), Open Design (JSON),
  Open Demo Lens, Export Prescription…, Export Python Sim Script…,
  Quit.
* **Edit** — Undo, Redo, Save Snapshot, Restore Last Session.
* **Insert** — Lens, From Template (Cemented doublet F/4.5 EFL
  100 mm / Plossl eyepiece 25 mm / Petzval objective F/2.8 / Kepler
  telescope 3× afocal / 4-f relay), Mirror, DOE, Source presets
  (plane wave / Gaussian / Gaussian aperture / top-hat / fiber-mode
  / point source), Thorlabs Catalog (grouped by family + EFL),
  Repeat last insert, Delete element, Find nearest Thorlabs part…
* **Analysis** — Retrace, F5..F10 launchers, the analysis docks,
  Custom MHS chain.
* **View** — Configure Workspace Docks…, Reset to Default Layout,
  per-dock toggles in four groups, Workspace submenu, Compact Mode,
  Colors, Theme.
* **Preferences** — Units, Auto-retrace mode (On every edit /
  Geometric only / Manual), Error-routing policy.
* **Options** — Lens function options… (per-function kwarg
  overrides).
* **Tools** — Scale system…, Find nearest Thorlabs part…, Quick
  Zernikes from ray-trace OPD, Chromatic focal shift…
* **Help** — Command Palette (Ctrl+K), Keyboard Shortcuts, What's
  New…, GUI README…, Examples folder…, Wiki / Documentation,
  Report a Bug, About.

> **Note:** the bundled `GUI_README.md` shown by *Help > GUI
> README…* still carries a v3.7.10 version banner and an old
> application-layout diagram (2D + 3D Layout on every workspace).
> It is queued for a re-sync to v5.14.3; **this wiki page is the
> current reference** for the default-dock layout, menus, and
> shortcuts.

### Keyboard shortcuts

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
| Jump to workspace tab N (no-op past the last tab) | Ctrl+1 … Ctrl+9 |
| Compact mode (toggle menus / titlebars) | F11 |
| Command palette | Ctrl+K (or Ctrl+Shift+P) |

`Help > Keyboard Shortcuts` opens a sortable + filterable table of
every shortcut.

### Source visualisation in the layouts

When the Source row is selected, both 2D and 3D layouts draw a
per-source-type glyph at the source plane (z = 0) in mint green:

* **plane_wave** — vertical bar across the EPD with three
  propagation arrows (2D); disc cap perpendicular to the optical
  axis plus a propagation cone (3D).
* **gaussian / gaussian_aperture** — filled ellipse (2D) / oblate
  sphere (3D), sized by `beam_diameter_mm` or `sigma_mm`.
* **top_hat** — square cap (2D) / disc (3D) of width
  `top_hat_diameter_mm`.
* **fiber_mode** — annular ring outline (MFD-derived radius).
* **point_source** — small dot.
* **emitter_array** — grid of dots at the configured pitch (capped
  at 7×7 visible).

The glyph carries a description label above it (output of
`SourceDefinition.describe()`); source-type combo changes update
the layouts immediately.

## Persistence

* **Native JSON design format** — `Ctrl+S` writes a self-contained
  JSON (prescription + source + optimisation variables +
  lens-options preferences).
* **Autosave** — debounced 1 s autosave to
  `~/.lumenairy/last_session.json`; *Edit > Restore Last Session*
  brings it back after a crash or accidental close.
* **Snapshots dock** — name-and-save designs in-session for A/B
  comparison (`Ctrl+B`); double-click to restore (itself undoable).
* **User Library** — persistent material / lens / phase-mask
  catalog at `~/.lumenairy/user_library/`.  These `save_*` /
  `load_*` helpers live in the `lumenairy.user_library` submodule
  and are **not** re-exported at the top level, so call them as
  `from lumenairy import user_library` then
  `user_library.save_material(...)` /
  `user_library.save_lens(...)` /
  `user_library.save_phase_mask(...)` (a bare
  `la.save_material(...)` would raise `AttributeError`).  The GUI's
  Library dock browses the same store.

## Embedded Python REPL

The *Python Console (REPL)* dock provides an interactive console
with `model` (the GUI's mutable `SystemModel`), `np`, `plt`,
`result` (most recent `TraceResult`), `wave` (most recent
wave-optics result dict), and `la` (the lumenairy package)
pre-bound.  The banner shows examples for the common round-trips
(load a Thorlabs lens via `la.thorlabs_lens(...)`, push it into the
model with `model.load_prescription(...)`, save to the user library
with `from lumenairy import user_library; user_library.save_lens(...)`
— the `save_*` helpers live in that submodule, not on `la` — plot
the most recent PSF with
`plt.imshow(np.abs(wave['planes'][-1]['field'])**2)`).

## Known beta-quality friction

* The Tolerance dock's MC engine is a lightweight ray-trace MC
  collecting RMS spot + EFL only; decenter is bundle-level, not
  per-element.  For Strehl-yield curves and per-element decenter /
  tilt / form-error MC, use `lumenairy.monte_carlo_tolerancing`
  in a script.
* The Library dock browses the user library only; the Thorlabs
  catalog is reachable via *Insert > Thorlabs Catalog* and
  *Tools > Find nearest Thorlabs part…* but not via the Library
  dock.
* The 3D layout uses VTK / OpenGL; on Windows in offscreen Qt mode
  the underlying VTK render-window can fail to initialise cleanly,
  which makes headless smoke tests of the full MainWindow
  unreliable.  The fallback path renders a static label.
* Some specialty docks (Richards-Wolf, partial-coherence, Thin
  grating, Shack-Hartmann, LG aberration) ship with minimal default
  plotting; deeper visualisation polish is on the roadmap.

## Reporting issues

When filing an issue, include:

* OS + Python version (e.g. Windows 11, Python 3.13.x).
* `lumenairy` version (`from lumenairy import __version__`).
* PySide6 version (`PySide6.__version__`).
* The `lumenairy_designer.workspace` JSON export of your workspace
  state (View > Workspace > Export…) when the bug is layout-
  related.
* A minimal-repro Python snippet using the REPL when the bug is
  data-related — most bugs reproduce by constructing a
  `SystemModel`, calling its `model.load_prescription(p)` method
  (the dict-based loader; there is no top-level
  `la.load_prescription`), and asserting on the visible result.

Issues at https://github.com/travaj24/LumenAiry/issues — tag
GUI-related reports with the `gui` label.
