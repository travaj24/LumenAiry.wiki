# What's New in 3.5.9

GUI catch-up release.  No core-library API changes.  The
desktop application was renamed from "Optical Designer" to
**LumenAiry Designer** with backward-compat aliases for the
launcher and console-script entry point.  Plus the GUI catches
up to 3.3-3.5 core-library work that hadn't yet been wired into
docks.

## Application rename

* Window title, About dialog, welcome panel, file-dialog
  filters, and `app.setApplicationName` all read **LumenAiry
  Designer**.
* New `run_lumenairy_designer.py` launcher and
  `lumenairy-designer` console-script entry point in
  `pyproject.toml`.
* `run_optical_designer.py` and the `optical-designer` script
  retained as backward-compatible aliases (both invoke the
  same `_cli_main`).  *(These aliases were dropped in 3.6.1.)*
* The `QSettings('lumenairy', 'OpticalDesigner')` storage key
  is intentionally **left unchanged** so user customisations
  (workspaces, recent files, dock layouts, pinned docks)
  survive the rename.

## Wave Optics dock — propagator family catch-up

The Method dropdown grows three MFT siblings (3.5.7) on top of
the five already there:

```
ASM · Fresnel · Fraunhofer · Rayleigh-Sommerfeld · SAS
Fresnel MFT · Fraunhofer MFT · ASM MFT          ← new in 3.5.9
```

When an MFT method is selected, a new *Focal-plane zoom* group
is revealed for `dx_out`, `N_out`, and `centre_out`.  Between-
element steps fall back to the natural-grid base method; only
the to-focus call uses the Bluestein chirp-Z path.

Plus:

* **Bandlimit (Matsushima)** checkbox passed to ASM, RS, and
  ASM-MFT calls (surfaces the kwarg added in 3.5.8).
* **Convert focal field to chief-relative OPD (R = v − f)**
  checkbox using `apply_fresnel_curvature` (3.5.7).
* **Recommend grid** button now delegates to
  `recommend_grid_for_prescription` (3.3.3).

## Wave Optics dock — Custom MHS chain tab

New tab inside the Wave Optics dock that drives
`MhsPipeline.from_prescription` (3.5.0) directly.  Per-subdomain
method (gbd / asm / fresnel / rayleigh_sommerfeld), pre/post-
distance fields, *Build pipeline* / *Run pipeline* buttons, and
a subdomain inventory table.

## Tolerance dock — structured Export Report

New **Export Report…** button writes a versioned JSON / text
report covering per-knob tolerances, summary statistics, and
the full per-trial RMS / EFL arrays.

## Optimizer dock — JAX wave-propagator toggle

New checkbox routes the wave leg through
`apply_real_lens_traced_jax` so `design_optimize`'s
`jac='auto'` strategy can build analytic Jacobians for JAX-
aware merit terms.  Greyed out when `jax` is not installed.

## New: Caustic Diagnostic dock

Wraps `caustic_diagnostic` + `plot_caustic_diagnostic` (3.5.4)
with configurable fan radius, samples per gap, and post-surface
sample length.  Lives in the Analysis workspace.

## New: Tools > Scale system…

Uses `scale_prescription` (3.3.3) to multiply every linear
dimension of the current system by a user factor while
preserving F/#, NA, and paraxial magnification.

## Architecture adoption

* `SystemModel.SourceDefinition.to_source(N, dx_m, epd_m=...)`
  returns a `lumenairy.Source` (3.5.0) instance built via the
  appropriate core factory.  Wave Optics dock now uses this for
  source construction.
* `WaveOpticsWorker.run` produces a `PropagationResult` (3.5.0)
  in the result dict under the new key `propagation_result`.
* Stage-3a / 3b adoption complete — both were "deferred" in the
  initial 3.5.9 plan and reverted to "shipped" in the same
  release after the user asked for full coverage.

## Backwards compatibility

* No public API changes.  `__all__` unchanged.
* All existing user customisations survive the rename.
* `run_optical_designer.py` and `optical-designer` retained as
  aliases (subsequently dropped in 3.6.1).

## Install

```bash
pip install -U lumenairy==3.5.9
```

## See also

* [What's New in 3.5.8](What's-New-in-3.5.8)
* [What's New in 3.6.0](What's-New-in-3.6.0)
* [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29)
