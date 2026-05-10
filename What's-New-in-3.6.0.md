# What's New in 3.6.0

GUI feature-coverage release.  No core-library API changes.
3.6.0 closes ~30 of 42 audit findings raised after 3.5.9 by
shipping five new specialty docks, expanding the Wave Optics
dispatch dropdown with whole-prescription propagators,
reorganising the application shell (keyboard shortcuts,
What's-New modal, Help / Tools menu expansion, F-key
analyses), redesigning the Optimizer hierarchy and the Welcome
dock, standardising Run buttons across docks, and enabling
`top_hat` / `fiber_mode` source factories in the GUI.

> **The GUI is in beta.** See the
> [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29)
> wiki page for the full UI walkthrough.

## Five new specialty docks

| Dock | Library API |
|---|---|
| **Richards-Wolf focus** | `richards_wolf_focus`, `debye_wolf_psf` — high-NA vector PSF with \|Ex\|² / \|Ey\|² / \|Ez\|² components and 6 polarization presets |
| **Partial coherence (Köhler)** | `koehler_image`, `extended_source_image` — Köhler-decomposed extended-source imaging with σ slider |
| **Shack-Hartmann** | `shack_hartmann` — virtual MLA wavefront sensor, auto-fed from the Wave Optics dock |
| **LG aberration tensor** | `aberration_tensor`, `decompose_lg`, `lg_seidel_label` — heat-map with Seidel-equivalent labels |
| **RCWA grating** | `rcwa_1d`, `grating_efficiency_vs_wavelength` — 1-D grating efficiency with wavelength-sweep plot |

All five live in the appropriate workspace by default and have
menu entries.  Workspace migration's `defaults_revision`
union-merges new docks into existing user workspaces.

## Wave Optics dispatch — four new whole-prescription propagators

The Method dropdown gained `GBD`, `HFPI`, `Huygens-Fresnel`,
and `Subaperture` entries.  When one of these is selected the
worker short-circuits the per-element loop and calls the
corresponding `propagate_*_through_prescription` from the core
library on the full prescription.

## Wave Optics — Quick-run presets, Detector model

* **Quick-run preset bar** at the top: *Fast preview* / *Production*
  / *Sub-nm validation*.  One-click sane defaults.
* **Detector model** group exposes `apply_detector` as opt-in
  post-processing: pixel pitch, QE, read noise, dark current,
  exposure.

## Source factories: top-hat, fiber-mode, source polarization

* `SourceDefinition.TYPES` now includes `top_hat` and
  `fiber_mode`; `to_source()` routes to `Source.top_hat()` /
  `Source.fiber_mode()`.
* Element table source-row form has parameter rows for top-hat
  diameter, fiber MFD, and fiber NA.
* New `polarization` field on `SourceDefinition` (None /
  linear_x / linear_y / linear_45 / rcp / lcp) is plumbed for
  future Jones flows.
* New *Insert > Source* submenu offers six one-click presets.

## Application-shell upgrades

* **Keyboard Shortcuts dialog** is now a sortable + filterable
  `QTableWidget` covering all ~25 shortcuts.
* **What's New in 3.6.0** in-app modal triggered automatically
  once per release version via a `QSettings.value('last_seen_version')`
  comparison.  Manually re-openable via Help > What's New.
* **About dialog** lists detected optional dependencies (pyFFTW
  / CuPy / JAX / h5py / zarr / numba / astropy).
* **Help menu** expanded: Wiki / GUI README / Examples folder /
  Open Demo / What's New / Report a Bug.
* **Tools menu** expanded: Scale system, Find nearest Thorlabs,
  Quick Zernikes from trace, Chromatic focal shift.
* **F-key shortcuts**: F5 wave optics, F6 retrace, F7 through-
  focus, F8 Zernike, F9 PSF/MTF, F10 caustic.
* **Save As** (Ctrl+Shift+S) added to File menu.
* **Status-bar metrics** (EFL / BFL / f# / EPD / λ) clickable →
  raise System Data dock.

## Welcome dock + REPL improvements

* Hero **▶ Open Demo (AC254-100-C)** button at +2pt size.
* New **Open Python REPL** button in the secondary row.
* REPL banner expanded with five commented examples;
  `lumenairy` pre-imported as `la` in the namespace.

## Optimizer redesign

Three coequal Local / Global / Wave buttons replaced with a
single primary **▶ Optimize** (auto-routes to the wave engine
when a wave merit is selected) plus a secondary disclosure row
for **Global Search…** / **Wave Optimize…**.  JAX wave-
propagator checkbox moved into a dedicated **Compute backend**
group at the top of the Optimization group.

## Run-button standardisation

Every dock's primary action sets `objectName('run_button')`.
A single new stylesheet rule in `apply_theme` styles all run
buttons identically (accent background, bold weight, larger
padding).  Verbs unified to **▶ Run \<noun\>** pattern with F-key
hints appended where applicable.

## Tolerance dock — limitations surfaced

* Yellow-bordered banner explaining the lightweight ray-trace
  MC's limitations up-front.
* Export Report JSON schema gained a `limitations` field
  enumerating the same caveats.

## Backwards compatibility

No public API changes.  `__all__` unchanged.  Existing user
customisations all survive.

## Install

```bash
pip install -U lumenairy==3.6.0
```

## See also

* [What's New in 3.5.9](What's-New-in-3.5.9)
* [What's New in 3.6.1](What's-New-in-3.6.1) — bug-fix release on top of 3.6.0
* [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29)
