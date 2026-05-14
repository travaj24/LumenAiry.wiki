# Release Notes

Consolidated history of user-visible changes. Newest first.
See [CHANGELOG.md](https://github.com/travaj24/LumenAiry/blob/main/CHANGELOG.md) for the full per-commit notes.

## Quick index

- [4.6.0](#whats-new-in-4-6-0)
- [4.5.0](#whats-new-in-4-5-0)
- [4.4.0](#whats-new-in-4-4-0)
- [4.3.0](#whats-new-in-4-3-0)
- [4.0.1](#whats-new-in-4-0-1)
- [4.0.0](#whats-new-in-4-0-0)
- [3.9.0](#whats-new-in-3-9-0)
- [3.8.2](#whats-new-in-3-8-2)
- [3.8.0](#whats-new-in-3-8-0)
- [3.7.10](#whats-new-in-3-7-10)
- [3.7.9](#whats-new-in-3-7-9)
- [3.7.8](#whats-new-in-3-7-8)
- [3.7.7](#whats-new-in-3-7-7)
- [3.7.6](#whats-new-in-3-7-6)
- [3.6.1](#whats-new-in-3-6-1)
- [3.6.0](#whats-new-in-3-6-0)
- [3.5.9](#whats-new-in-3-5-9)
- [3.5.8](#whats-new-in-3-5-8)
- [3.5.7](#whats-new-in-3-5-7)
- [3.5.6](#whats-new-in-3-5-6)
- [3.5.5](#whats-new-in-3-5-5)
- [3.5.4](#whats-new-in-3-5-4)
- [3.5.3](#whats-new-in-3-5-3)
- [3.5.2](#whats-new-in-3-5-2)
- [3.5.1](#whats-new-in-3-5-1)
- [3.5.0](#whats-new-in-3-5-0)

---

## What's new in 4.6.0

**Documentation overhaul -- decision-tree front door + lens-family
cross-refs.**  No code changes; the public API is identical to 4.5.0.

The 4.5 ship was a code-complete world-frame story, but the
README -- the front door for new users -- was still the same dense
feature-list it had been since 3.x.  4.6 fixes that without touching
a single line of library code.

### Changed (documentation only)

* **README "Quick start: which function should I use?"** -- five
  decision-tree tables replacing the former monolithic Quick Start.
  One table for each user question: free-space propagation, lens
  application, folded designs, output-field analysis, optimisation
  / tolerancing.  Three minimal end-to-end examples below.

  The longer recipes (Zernike decomposition, phase retrieval, HDF5
  storage, polarization, plotting, ...) moved into a new
  `## Cookbook` section near the bottom of the README -- nothing
  was removed, just relocated so they don't crowd the first-read
  experience.

* **`apply_real_lens` / `_traced` / `_maslov` docstrings now
  cross-link.**  Each opens with a ``See Also`` block + a one-line
  ``Quick decision guide``, so ``help(la.apply_real_lens)`` makes
  the three-way fidelity choice obvious right at the top.

* **Dense physics citations moved out of the README's main flow.**
  Matsushima-Shimobaba, Heintzmann-Loetgering-Wechsler, Maslov
  integral details, and the per-variant real-lens accuracy
  description now live in `Appendix: Physics references` at the
  bottom -- still here for anyone who wants them, just out of the
  way on first read.

### No code changes

The public API, all imports, exports, and wheel contents are
bit-identical to 4.5.0.  ``pip install --upgrade lumenairy`` only
delivers the documentation; existing scripts are unaffected.

---

## What's new in 4.5.0

**World-frame ray tracing for folded prescriptions, end-to-end.**
Closes the deferred 4.4 gap: a folded prescription can now go from
``load_zmx_prescription`` to a world-coordinate paraxial focus
without ever touching the GUI's ``SystemModel``.  Pure-additive; no
breaking changes.  All 34 validation files pass.

### What this enables

```python
import lumenairy as la

# Load a folded design from .zmx (or build one by hand with
# 'coord_breaks' entries and 'is_mirror' / 'glass_after'='MIRROR'
# on surface dicts).
presc = la.load_zmx_prescription('folded_design.zmx')

# Convert prescription -> world-frame surfaces (handles tilts,
# decenters, mirrors, post-mirror Zemax sign convention).
wsurfs = la.world_surfaces_from_prescription(presc)

# Trace any ray bundle through the bent optical axis.
result = la.trace_world(rays, wsurfs, wavelength)

# Get the paraxial image-plane position + chief-ray direction in
# world coordinates.
focus, normal = la.paraxial_focus_world(wsurfs, wavelength)
```

### Added

* **`paraxial_focus_world(world_surfaces, wavelength, *,
  aperture_radius=None)`** in `lumenairy.raytrace.world`.  Returns
  the world-frame ``(focus_origin, focus_normal)`` of the paraxial
  image plane by tracing a chief and paraxial-marginal ray with
  ``trace_world`` and finding their closest-approach point.  This
  ray-trace approach (rather than walking an unfolded BFL) is robust
  to mirror reflections and Zemax-signed post-mirror thicknesses.

### Changed (additive, backward-compatible)

* **`surfaces_from_prescription` honours per-surface ``is_mirror``
  flags and the ``glass_after='MIRROR'`` Zemax marker string.**
  Previously a prescription with a mirror surface had its
  ``is_mirror`` flag silently dropped (every surface emitted with
  ``is_mirror=False``), making folded designs unusable from a
  script.  4.5 auto-detects the marker and normalises ``glass_after``
  back to ``glass_before`` (reflection doesn't change the medium and
  ``'MIRROR'`` is not a real glass).

### Validation

A new file `validation/raytrace/test_folded_designs.py` (8 tests)
builds two folded designs from scratch -- a periscope (plano-convex
singlet + 45-deg flat fold mirror) and an oblique concave spherical
mirror at 45 deg -- and cross-checks each against an independent
analytical baseline:

* The mirror lands at the expected world coordinate (`(0, 0, 53mm)`
  for the periscope; `(0, 0, 100mm)` for the curved fold).
* The detector lands 50mm (100mm) post-fold in `+y`.
* An on-axis chief ray reflects off the mirror and lands at the
  detector vertex with sub-nanometre agreement.
* The singlet's paraxial focus matches `BFL + last-surface-z`.
* The curved fold mirror focuses to the analytical Coddington
  tangential focal length `f_t = R/2 cos(45 deg) ~ 70.7mm` in
  `+y` post-fold.
* Straight-axis prescriptions give the same focus as the local-frame
  ABCD walk.

These analytical cross-checks (singlet thin-lens image position;
closed-form oblique-spherical-mirror tangential focal length) are
an independent ground truth equivalent to a cross-library check on
the same problems.

---

## What's new in 4.4.0

**Field-resolved analyses lifted from the GUI + world-frame surface
builder for folded prescriptions + Strehl alternatives + grating
rename + glass-catalog warnings.**  Mostly additive; one breaking
name change.  All 31 pre-existing validation files plus 2 new ones
(29 new tests) pass.

### Added — World-frame surface builder (`lumenairy.raytrace.world`)

Previously, building world-frame surfaces from a folded prescription
required instantiating the GUI's `SystemModel`.  4.4 lifts the
translator into the library:

* **`world_surfaces_from_prescription(prescription)`** -- walks the
  prescription's combined coord-break + optical-surface sequence in
  ``surf_num`` order, applies tilts and decenters with Zemax PARM
  ordering (PARM 6: 0 = decenter then tilt, 1 = tilt then decenter),
  and emits `Surface` objects with `world_origin` (m) and
  `world_R` (3×3) populated.

* **`trace_world` exported at top level** -- ``la.trace_world(rays,
  world_surfaces, wavelength)``.

```python
import lumenairy as la

presc = la.load_zmx_prescription('folded_design.zmx')
wsurfs = la.world_surfaces_from_prescription(presc)
result = la.trace_world(rays, wsurfs, 1.31e-6)
```

For straight (un-folded) prescriptions the world trace gives
bit-identical image-plane ray positions to the local-frame
`la.trace`.  Coord-break tilts, decenters, and PARM-6 ordering are
all covered by 7 new validation tests
(`validation/raytrace/test_world_surfaces.py`).

### Added — Field-resolved analyses (`lumenairy.analysis.field`)

Eight analyses that previously lived only inside the GUI's
`ui/*_dock.py` `_replot()` bodies are now first-class public API,
callable from any script.  The four affected docks
(`distortion_dock`, `footprint_dock`, `spot_field_dock`,
`sensitivity_dock`) were refactored to call the new public
functions and render the returned dataclasses -- GUI behavior is
preserved.

* **`distortion_vs_field`** -- chief-ray f-tan(theta) distortion
  sweep.  Returns `DistortionVsField` dataclass.
* **`distortion_grid`** -- 2-D distortion grid (paraxial vs traced).
* **`footprint_per_surface`** -- per-surface ray footprints grouped
  by field angle.
* **`spot_diagram_vs_field`** -- spot diagrams at multiple field
  angles on a common image plane.
* **`sensitivity_ranking`** -- central-difference d(merit)/d(var)
  for an arbitrary parameter vector.  Returns `SensitivityResult`.
* **`relative_illumination`** -- geometric vignetting fraction vs
  field (new analysis, not previously available).  Returns
  `RelativeIllumination`.
* **`field_aberration_sweep`** -- real-ray sagittal / tangential
  focus shifts and astigmatism vs field.  Companion to the paraxial
  `seidel_field_sweep` from 4.3.
* **`petzval_radius`** -- paraxial Petzval surface radius from the
  curvature-only Hopkins sum.

All eight accept either a prescription dict or a pre-built surface
list.  An internal `_trace` dispatcher routes folded-design surface
lists (world frames populated) to `trace_world` and prescription-
based surface lists to `trace`, so the same public functions handle
both.

### Added — Strehl alternatives

The peak-ratio `strehl_ratio` is biased high on asymmetric PSFs
where the diffraction peak shifts off the chief ray.  Two textbook
alternatives:

* **`strehl_marechal(rms_waves)`** -- closed-form
  ``exp(-(2 pi sigma)^2)`` approximation.  ~0.82 at 1/14 wave
  (diffraction-limited rule of thumb).
* **`strehl_phase_integral(pupil)`** -- exact small-aberration
  ``|<A exp(i phi)>|^2 / <A>^2`` (Born & Wolf 9.1.10).  No
  peak-finding step.

### Changed -- glass catalog warns loudly on unknown glass

When `aberration_summary` was given a prescription with a glass not
in `GLASS_REGISTRY`, the underlying `ValueError` was silently
caught, an entry was appended to `notes`, and Seidel coefficients
returned zero -- making an unanalysable system look diffraction-
limited.  4.4 issues a `UserWarning` while keeping the zero-fill
for back-compat.

### Breaking change -- `rcwa_1d` removed

The function name advertised full Rigorous Coupled-Wave Analysis but
the implementation has always been an analytical thin-grating scalar
approximation (R = 0; no S-matrix interface matching).  Call
**`thin_grating_efficiency_1d`** instead -- same signature, same
output.  The 4.0.1 alias is now the canonical name.

### Packaging

* **`validation/` and `tests/` ship in the sdist.**  Added
  `MANIFEST.in`; ``pip download lumenairy --no-binary :all:``
  followed by ``python validation/run_all.py`` now actually works.

### Validation summary

| Layer | Files / Tests | Status |
|-------|---------------|--------|
| Pre-existing validation | 31 files | All pass |
| New validation (field + world-surfaces) | 2 files, 29 tests | All pass |
| Unit tests (4.3 + 4.4 additions) | 52 tests | All pass in <1 s |

---

## What's new in 4.3.0

**Diffractive lens trio + off-axis Seidel + module organization +
unit-test layer.**  Pure-additive; no breaking changes.  All 31
validation files (29 pre-existing + 2 new) and 52 new unit tests
pass.

### Added — Diffractive lens trio (`lumenairy.elements.doe`)

Three new factory functions for diffractive optical elements; all
exposed at top level.

* **`create_diffractive_lens(N, dx_m, focal_length_m, wavelength_m)`**
  -- continuous-phase thin-lens equivalent
  ``exp(-i k r^2 / (2 f))``.  The limiting case of `create_kinoform`
  as ``n_levels -> inf``.  Useful as a reference and for pedagogy.

* **`create_kinoform(..., n_levels=8)`** -- multi-level quantized
  phase diffractive lens (etched-DOE / SLM model).  First-order
  diffraction efficiency

  ```
  eta_1 = sinc^2(1 / n_levels)
  ```

  ~40.5 % at 2 levels, ~81 % at 4 levels, ~95 % at 8 levels, ~99 %
  at 16 levels.

* **`create_fresnel_zone_plate(..., binary=True, n_zones=None)`** --
  classical amplitude FZP (``binary=True``, default; ~10 %
  efficiency) or Rayleigh-Wood phase FZP (``binary=False``; ~40 %
  efficiency).  ``n_zones`` crops to a finite aperture at
  ``r_n = sqrt(n_zones * lambda * f)``.

```python
import numpy as np
import lumenairy as la

# Continuous diffractive lens
T = la.create_diffractive_lens(N=256, dx_m=10e-6,
                                 focal_length_m=50e-3,
                                 wavelength_m=1.31e-6)
pupil = la.apply_aperture(np.ones((256, 256), dtype=np.complex128),
                            10e-6, shape='circular',
                            params={'diameter': 4e-3})
E_focus = la.angular_spectrum_propagate(pupil * T, 50e-3, 1.31e-6, 10e-6)
```

### Added — Off-axis Seidel analysis (`lumenairy.raytrace.seidel_analysis`)

The existing `seidel_coefficients` is on-axis only by design (a
single chief-ray trace at one ``field_angle``).  Two new helpers
extend it without breaking it:

* **`seidel_field_sweep(surfaces, wavelength, field_heights)`** --
  evaluates the five Hopkins sums at a grid of field heights in one
  call.  Returns per-surface arrays of shape
  ``(N_surfaces, N_fields)`` and total sums of shape
  ``(N_fields,)``.

* **`seidel_wfe(seidel_or_totals, rho, theta, *, field_index=None,
  field_angle=None)`** -- reconstructs the third-order wavefront
  error ``W(rho, theta)`` from a Seidel total dict using the
  standard Welford expansion

  ```
  W = (1/8) S1 rho^4
    + (1/2) S2 rho^3 cos(theta)
    + (1/2) S3 rho^2 cos^2(theta)
    + (1/4) S4 sigma^2 rho^2
    + (1/2) S5 rho cos(theta)
  ```

  S2/S3/S5 already encode their field-height scaling via the chief
  ray; the Petzval ``S4`` is field-independent in the Hopkins
  convention, so `seidel_wfe` multiplies it by ``sigma^2``
  automatically (sigma = chief-ray field angle from the result
  dict's new ``'field_angle'`` metadata).

```python
import numpy as np
import lumenairy as la

presc = la.make_singlet(R1=50e-3, R2=np.inf, d=3e-3,
                          glass='N-BK7', aperture=10e-3)
surfaces = la.surfaces_from_prescription(presc)

heights = np.linspace(0, 0.1, 21)
result, abcd = la.seidel_field_sweep(surfaces, 1.31e-6, heights)
# Plot spherical/coma/astigmatism vs field
import matplotlib.pyplot as plt
for k in ('S1', 'S2', 'S3'):
    plt.plot(heights, result['total'][k], label=result['labels'][k])
plt.xlabel('Field angle [rad]'); plt.legend(); plt.show()
```

### Added — Module organization polish

Two functions moved to their conceptual home with full
backward-compat re-exports.  Every existing import path keeps
working:

* **`lumenairy.ao` -> `lumenairy.analysis.ao`.**  Adaptive optics
  is an analysis / control layer, not a top-level element family.
  The old import path ``from lumenairy.ao import ...`` continues to
  work via a thin shim.
* **`coronagraph_contrast_curve`** moved from
  ``lumenairy.elements.elements`` to a new
  ``lumenairy.analysis.coronagraph`` (it's a post-processing
  contrast analysis, not an element factory).  The old import
  paths still work via a deferred-import shim.
* New **`lumenairy.elements.coronagraph`** namespace module
  re-exports the four coronagraph builders for discoverability
  (`apply_lyot_focal_plane_mask`, `apply_vortex_phase_mask`,
  `apply_lyot_stop`, `apply_apodized_pupil`).

### Added — Unit-test layer (`tests/unit/`)

A fast (<1 s) API-contract test suite that complements the
~30-minute integration validation suite.  Five focused modules,
52 tests total, runnable on a fresh checkout with no Zemax /
rayoptics / Optiland dependency:

* `test_elements_lens.py` -- thin-lens + diffractive-lens
  contracts.
* `test_propagation.py` -- ASM round-trip, Fresnel, resample.
* `test_sources.py` -- shape / dtype / ``(E, x, y)`` tuple
  return.
* `test_analysis.py` -- Strehl, centroid, beam power, Zernike.
* `test_raytrace.py` -- ABCD det=1, paraxial helpers.

```bash
pytest tests/unit              # fast (default; 0.76s on a fresh checkout)
pytest tests/integration       # full validation subprocess wrapper (~30 min)
pytest tests/ -m "unit or integration"   # everything
```

The existing pytest wrapper around `validation/` moved to
`tests/integration/test_validation_files.py`.

### Changed (backward-compat)

* `seidel_coefficients` result dict now also contains the key
  ``'field_angle': float``.  Existing accessors are unaffected.

### Validation summary

| Layer | Files / Tests | Status |
|-------|---------------|--------|
| Pre-existing validation | 29 files | All pass |
| New validation (diffractive + Seidel-field) | 2 files, 26 tests | All pass |
| Unit tests | 5 modules, 52 tests | All pass in 0.76 s |

---

## What's new in 4.0.1

**Bug-fix patch from the post-4.0 deep audit.**  A multi-agent
correctness / performance / API / scope review of 4.0.0 surfaced
five real or latent bugs and a handful of polish items.  This
release ships fixes + regression tests for each verified bug.
Pure-additive; no breaking changes.

### Fixed

* **Off-axis `eval_image_plane_wfe` chief-ray N-fallback.**  The
  new off-axis path I shipped in 4.0 had
  ``N_chief = float(Nd[chief]) if Nd[chief] != 0 else 1.0`` --
  an exact-zero comparison plus a non-physical unit-vector
  default for grazing-incidence chief rays.  4.0.1 replaces this
  with ``abs(N_chief) < 1e-12`` -> ``(nan, nan)`` so pathological
  cases produce visible NaN outputs rather than silent wrong
  results.  See
  [`lumenairy/analysis/image_plane_wfe.py`](https://github.com/travaj24/LumenAiry/blob/main/lumenairy/analysis/image_plane_wfe.py).

* **Ray-trace direction-cosine zero-magnitude silent unit-vector.**
  After ``_refract`` and ``_reflect``, the renormalisation step
  was ``mag = np.maximum(mag, 1e-30); rays.L /= mag``, which
  turned a numerically-degenerate ``(0, 0, 0)`` direction-cosine
  vector into a bogus unit vector along ``(0, 0, 1e-30)``.  Now
  flags such rays with ``RAY_NAN`` so downstream diagnostics
  catch the pathology.  See
  [`lumenairy/raytrace/core.py`](https://github.com/travaj24/LumenAiry/blob/main/lumenairy/raytrace/core.py).

* **`BSDFModel` base class was a regular class with
  `NotImplementedError`** in its `evaluate`/`sample` methods --
  meaning users who accidentally instantiated the base got a
  deferred runtime error at first method call instead of a loud
  failure at construction.  Promoted to an explicit ``abc.ABC``
  with ``@abstractmethod`` decorators.  Direct instantiation now
  raises ``TypeError`` immediately; concrete subclasses
  (`LambertianBSDF`, `GaussianBSDF`, `HarveyShackBSDF`)
  unchanged.

### Documentation

* **`rcwa_1d` was misadvertised.**  The name suggests full
  Rigorous Coupled-Wave Analysis but the implementation is an
  analytical thin-grating scalar approximation (reflection
  hardcoded to zero; no S-matrix interface matching, which is
  explicitly disclosed in the module-level docstring).  Added
  the honest-name alias ``thin_grating_efficiency_1d`` so users
  can call the function under a name that reflects what it
  actually computes.  ``rcwa_1d`` is reserved for a future genuine
  RCWA implementation.

* **`create_hermite_gauss` / `create_laguerre_gauss`
  normalisation note.**  These helpers use grid-numerical
  power-normalisation while the asymptotic modal-propagator's
  internal basis uses analytical normalisation.  The two
  conventions agree to ~1e-6 on typical grids
  (``L >= 4 w0``) but can differ on tight grids that clip the
  Gaussian tails.  Both docstrings now call this out with
  guidance to prefer the asymptotic module's internal basis when
  chaining through the modal-asymptotic propagator.

### Validation

* 4 new regression tests guard against each verified bug
  re-emerging:
  - chief-ray N-fallback uses ``abs() < eps`` + NaN return
  - `_refract`/`_reflect` flag zero-mag rays as RAY_NAN
  - `thin_grating_efficiency_1d` bit-identical to `rcwa_1d`
  - `BSDFModel` instantiation raises `TypeError`
* 29/29 validation files pass.

### Audit findings deferred to future releases

The deep audit also surfaced a set of *non-bug* observations
that don't fit a patch release:

* **DM influence-function memory footgun** -- the
  `DeformableMirror` constructor pre-allocates ``(n_act², N, N)``,
  which is 8 GB for a 32x32 DM on 1024x1024 grid.  Fix is a
  lazy-IF / sparse-RBF rewrite (not patch-scope).
* **API breadth** -- 7 lens APIs, 11+ propagators, 200+ flat
  exports.  The smart `propagate(...)` dispatcher helps but
  doesn't fully eliminate the choice paralysis.  Targeted for a
  future polish release (sub-namespace organisation,
  deprecation of legacy lens APIs).
* **No unit-test layer separate from the integration `validation/`
  suite.**  The biggest hygiene gap in the library.  Targeted for
  the next minor release.

---

## What's new in 4.0.0

**Polish + Tier-1-gap-closing release.**  A four-tier audit of the
library (API consistency, sign / unit conventions, cross-module
pipelines, peer-library feature parity) surfaced a set of verified
bugs and genuine functional gaps; 4.0 ships fixes for all of them
plus a batch of new helpers.  Pure-additive -- no breaking changes.

> **The GUI is in beta.**  See
> [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29).

### Adaptive optics primitives (new module `lumenairy.ao`)

The most-requested gap from the audit: closed-loop AO simulation.
4.0 ships the four building blocks needed to wire one up end-to-end.

* [`DeformableMirror(n_actuators, pitch, dx, N,
  inter_actuator_coupling=0.15)`](Function-Reference-Adaptive-Optics#deformablemirror) --
  Gaussian-influence-function DM on a Cartesian actuator grid.
* [`zernike_modal_basis(n_modes, n_lenslets, semi_aperture,
  first_mode=1)`](Function-Reference-Adaptive-Optics#zernike_modal_basis)
  + [`slope_to_modal(slopes, basis)`](Function-Reference-Adaptive-Optics#slope_to_modal) --
  slope-to-Zernike-coefficient reconstructor for SH-WFS output.
* [`LeakyIntegrator(gain, n_modes, leak=0.0)`](Function-Reference-Adaptive-Optics#leakyintegrator) --
  first-order leaky-integrator control law.

Compose with the existing
[`shack_hartmann`](Function-Reference-Analysis)
and [`generate_turbulence_screen`](Function-Reference#optical-elements-lumenairy-elements)
for a full single-conjugate AO closed loop.  See the
[new wiki page](Function-Reference-Adaptive-Optics) for the
canonical pipeline.

### Off-axis image-plane wavefront error

The audit's other Tier-1 gap.  `eval_image_plane_wfe` now accepts
off-axis field points instead of raising `NotImplementedError`.

* [`eval_image_plane_wfe(field=(Hx, Hy), field_max_m=...)`](Function-Reference-Analysis#eval_image_plane_wfe) --
  off-axis fields supported.  ``field_max_m`` is the object-space
  half-field radius in metres corresponding to `|H| = 1`.  The
  reference-sphere kernel now generalises to arbitrary
  ``(cx, cy, cz)`` sphere centres; the chief-ray transverse
  position at the image plane is computed by free-space
  propagation from the last lens vertex.
* [`field_grid_wfe(prescription, wavelength, field_max_m, n_field=5,
  ...)`](Function-Reference-Analysis) -- wraps `eval_image_plane_wfe` over a
  Cartesian field grid and returns `(Hx, Hy, pv_waves, rms_waves,
  strehl, img_d_m, wfe_per_field)`.  The standard "image quality
  across the field" plot in one call.

```python
import lumenairy as la
p = la.thorlabs_lens('AC254-100-C')
p['object_distance'] = 0.5
grid = la.field_grid_wfe(p, 1.31e-6, field_max_m=2e-3, n_field=5)
rms_field = grid['rms_waves']           # 5x5 RMS-WFE map
```

### Coronagraph contrast-curve helper

* [`coronagraph_contrast_curve(psf_coro, psf_ref, dx_focal,
  wavelength, f_eff, ...)`](Function-Reference-Coronagraphs) --
  radial contrast vs angular separation in `λ·f/D` units.  Three
  azimuthal-reduction modes (`'mean'` / `'median'` / `'rms'`).
  Sits on top of the 3.9.0 coronagraph templates.

### Paraxial-design helpers (new `lumenairy.raytrace.paraxial`)

* [`field_of_view(prescription, wavelength)`](Function-Reference-Raytrace) --
  `(half_FoV_rad, half_FoV_object_m)`.
* `f_number(prescription, wavelength)` -- paraxial `EFL / D`.
* `optical_invariant(efl, f_number, ...)` -- Lagrange invariant.
* `defocus_waves_to_zernike(d)` -- convert geometric defocus to
  the OSA `c(2, 0)` coefficient.
* `astigmatism_waves_to_zernike(a)` -- same for `(2, ±2)`.

### Prescription schema unification

* [`normalize_prescription(prescription)`](Function-Reference-Prescriptions) --
  returns a deep-copied prescription with the canonical superset of
  schema keys populated, regardless of which loader / builder
  produced the input.  Avoids the silent-fallback bugs the audit
  surfaced (for instance, `monte_carlo_tolerancing` perturbing only
  `'surfaces'` and silently skipping mirrors in `'elements'`).

### JonesField bound analysis methods

* `jf.stokes_parameters()`, `jf.degree_of_polarization()`,
  `jf.polarization_ellipse()` -- bound forms of the existing
  module-level helpers so chained pipelines
  (`jf.propagate(...).stokes_parameters()`) compose cleanly.

### Storage round-trip dtype preservation

* `save_field_h5(..., preserve_dtype=True)` and
  `save_planes_h5(..., preserve_dtype=True)` keep native
  complex64 / complex128 precision across the file round-trip.
  Defaults to the historical complex128-coercion for back-compat.

### Realistic detector noise

* [`apply_detector`](Function-Reference-Analysis) gains four new
  kwargs:

  * `hot_pixel_map` -- boolean defect map (saturated pixels).
  * `cosmic_ray_rate` + `cosmic_ray_amp_e` -- Poisson strike count
    + per-strike charge.
  * `bayer_pattern` (`'RGGB'` / `'BGGR'` / `'GRBG'` / `'GBRG'`) +
    `bayer_qe=(R, G, B)` -- per-cell QE mosaic for RGB CFAs.

### Source-normalisation control

`create_gaussian_beam`, `create_hermite_gauss`, and
`create_laguerre_gauss` all accept a `normalize` kwarg with
`'peak'` / `'power'` / `'none'` options.  Each function preserves
its historical default; pass `normalize='power'` to homogenise
across the source family.

### Verified bug fixes

* `apply_zernike_aberration` now accepts a `dy` kwarg.  Previous
  versions hardcoded `dx` for both axes, silently breaking on
  rectangular grids.
* `create_hermite_gauss` and `create_laguerre_gauss` now accept a
  `dy` kwarg and an `(Ny, Nx)` tuple for `N`.  Same bug.
* `JonesField` previously had no bound `stokes_parameters` /
  `degree_of_polarization` / `polarization_ellipse` methods --
  callers had to round-trip through the scalar API.  Now bound.

### Analysis-layer + element-family backend preservation

* `beam_centroid`, `beam_d4sigma`, `beam_power`, `strehl_ratio`,
  `compute_psf`, `compute_otf`, `compute_mtf` now dispatch through
  `lumenairy.backend.array_namespace`.  CuPy / JAX field inputs no
  longer silently coerce to NumPy.
* Same dispatch added to `apply_aperture` and
  `apply_gaussian_aperture`.

### New wiki pages

* [Function Reference - Adaptive Optics](Function-Reference-Adaptive-Optics)
* [Migration Guide](Migration-Guide) -- POPPy / HCIPy / prysm /
  Optiland / rayoptics -> LumenAiry function mapping.
* [Glossary](Glossary) -- sign / unit conventions + when-to-use-which
  propagator cheat-sheet.

### Validation

* **29 / 29 validation files pass** (up from 27 / 27 in 3.9.0).
* Two new files: `test_ao.py` (12 tests covering DM, modal
  reconstructor, integrator, end-to-end zero-aberration sanity
  check) and `test_coherence.py` (7 tests covering
  `koehler_image`, `extended_source_image`, `mutual_coherence` --
  previously untested).
* ~30 new tests across existing files covering off-axis WFE,
  field grid, paraxial helpers, schema normalisation, contrast
  curve, detector noise sources, JonesField bound methods, and
  `dy` support.

### Files changed (library)

* New: `lumenairy/ao.py`, `lumenairy/raytrace/paraxial.py`.
* Edited: `lumenairy/__init__.py`,
  `lumenairy/elements/elements.py`,
  `lumenairy/elements/polarization.py`,
  `lumenairy/sources/core.py`,
  `lumenairy/analysis/analysis.py`,
  `lumenairy/analysis/image_plane_wfe.py`,
  `lumenairy/analysis/detector.py`,
  `lumenairy/io/prescriptions.py`,
  `lumenairy/io/storage.py`,
  `lumenairy/raytrace/__init__.py`,
  `lumenairy/elements/__init__.py`,
  `lumenairy/analysis/__init__.py`,
  `lumenairy/io/__init__.py`.

### Files changed (wiki)

* New: `Function-Reference-Adaptive-Optics.md`,
  `Migration-Guide.md`, `Glossary.md`.
* Edited: `_Sidebar.md`, `Function-Reference.md`, `Home.md`,
  `Release-Notes.md`.

---

## What's new in 3.9.0

**Coronagraph templates + polychromatic-PSF accumulator +
fully-documented MFT family.**  A high-leverage feature release
that lights up the high-contrast-imaging / broadband-detector
slice of the API surface.  No breaking changes -- everything is
pure-additive.

> **The GUI is in beta.**  See
> [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29).

### Coronagraph templates

Four canonical building blocks of high-contrast-imaging
pipelines, all `apply_*`-style transmission filters that compose
cleanly with the existing aperture / mask machinery:

* [`apply_lyot_focal_plane_mask(E, dx, mask_diameter, profile=...)`](Function-Reference-Coronagraphs#apply_lyot_focal_plane_mask)
  -- classical Lyot focal-plane occulter with hard / Gaussian /
  band-limited (`sin²`) profile options.
* [`apply_vortex_phase_mask(E, dx, charge=2)`](Function-Reference-Coronagraphs#apply_vortex_phase_mask)
  -- scalar focal-plane vortex (`exp(i · l · θ)`).  Charge 2 / 4
  / 6 / 8 are the standard astronomical values.
* [`apply_lyot_stop(E, dx, outer_diameter, inner_diameter=0)`](Function-Reference-Coronagraphs#apply_lyot_stop)
  -- downstream pupil annulus.  Coronagraph-literature naming over
  the equivalent annular `apply_aperture` call.
* [`apply_apodized_pupil(E, dx, diameter, apodization='cos2')`](Function-Reference-Coronagraphs#apply_apodized_pupil)
  -- entrance-pupil graded-transmission apodiser with `cos²`,
  `cos^n`, Gaussian, and Sonine `(1 - ρ²)^n` profile options.
  Starting points for shaped-pupil / APLC designs.

The new
[Function Reference Coronagraphs](Function-Reference-Coronagraphs)
wiki page documents each function and walks through the
end-to-end vortex+Lyot pipeline.  The
[`validation/elements/test_elements.py`](https://github.com/travaj24/LumenAiry/blob/main/validation/elements/test_elements.py)
test demonstrates >100× on-axis starlight suppression for a
charge-2 vortex with an 0.85·D Lyot stop.

### Polychromatic PSF accumulator

[`polychromatic_psf(prescription, wavelengths, weights, N, dx, ...)`](Function-Reference-Analysis#polychromatic_psf)
returns the **full integrated intensity map** on a common image
plane across wavelengths -- the broadband-detector picture that
includes chromatic-defocus broadening.  Complements the existing
[`polychromatic_strehl`](Function-Reference-Analysis#polychromatic_strehl)
which only reports the per-wavelength best-focus Strehl.

```python
psf, dx_psf, info = la.polychromatic_psf(
    prescription, wavelengths, weights, N, dx,
    normalize='power')
mtf_poly = np.abs(la.compute_otf(psf))
```

Returns power-normalised, peak-normalised, or raw weighted-sum
PSFs, plus diagnostic metrics: spectral centroid, per-λ peak
intensities and Strehl, accumulated-PSF centroid `(x, y)` and
D4-σ widths `(Dx, Dy)`.

### MFT propagator family -- fully documented

The matrix-Fourier-transform (MFT) propagator family shipped in
3.5.7 but was thinly documented.  3.9.0 ships full
Function-Reference coverage for all three with examples,
parameter tables, and a feature-comparison callout against the
natural-grid counterparts:

* [`fresnel_propagate_mft`](Function-Reference-Propagation#fresnel_propagate_mft)
  -- paraxial Fresnel onto an arbitrary `(dx_out, N_out, centre_out)`.
* [`fraunhofer_propagate_mft`](Function-Reference-Propagation#fraunhofer_propagate_mft)
  -- far-field counterpart; the standard tool for coronagraph
  focal-plane sampling.
* [`angular_spectrum_propagate_mft`](Function-Reference-Propagation#angular_spectrum_propagate_mft)
  -- exact (non-paraxial) ASM onto an arbitrary output grid.

All three internally use the Bluestein chirp-Z transform
(O((N+M)·log(N+M)) per axis) and agree with their natural-grid
siblings to ~1e-12 relative at the natural-grid sampling.

### Turbulence-screen helper -- documented + better tested

The existing
[`generate_turbulence_screen(N, dx, r0, L0=inf, l0=0, seed=None)`](Function-Reference#optical-elements-lumenairy-elements)
gets new validation tests: it now also verifies the **Kolmogorov
5/3 structure-function slope** and that a finite outer scale
`L0` reduces the overall phase variance (von Kármán branch
exercised).  No code changes -- documentation surfacing only.

### Wiki structure

* New page: [Function Reference Coronagraphs](Function-Reference-Coronagraphs).
* Expanded [Function Reference Propagation](Function-Reference-Propagation)
  with full MFT-family sections + an "Arbitrary-output-grid (MFT
  family)" overview.
* Expanded [Function Reference Analysis](Function-Reference-Analysis)
  with the `polychromatic_psf` section.
* [Home](Home) "What's in the box" section adds bullets for
  high-contrast imaging and atmospheric / broadband imaging.

### Validation coverage

* 5 new coronagraph tests in
  `validation/elements/test_elements.py`: Lyot mask (hard + soft
  + sin²), vortex topology, Lyot stop, apodised pupil
  (cos²+Sonine), end-to-end vortex+Lyot starlight suppression.
* 6 new polychromatic-PSF tests in
  `validation/analysis/test_analysis.py`: power normalisation,
  peak normalisation, on-axis centroid, per-λ-component sum,
  chromatic broadening, centroid wavelength.
* 2 new turbulence tests: structure-function slope, outer-scale
  variance reduction.

### Files changed

* `lumenairy/elements/elements.py` -- 4 new coronagraph helpers
  (~250 LoC + docstrings).
* `lumenairy/analysis/analysis.py` -- `polychromatic_psf`
  function (~200 LoC).
* `lumenairy/__init__.py`, `lumenairy/elements/__init__.py`,
  `lumenairy/analysis/__init__.py` -- exports + `__all__`.
* `validation/elements/test_elements.py` -- 7 new tests.
* `validation/analysis/test_analysis.py` -- 6 new tests.
* New wiki page: `Function-Reference-Coronagraphs.md`.
* Updated: `Function-Reference-Propagation.md`,
  `Function-Reference-Analysis.md`, `Function-Reference.md`,
  `Home.md`, `_Sidebar.md`.

---

## What's new in 3.8.2

Adds two optional convention controls to
[`eval_image_plane_wfe`](Function-Reference-Analysis#eval_image_plane_wfe)
so the function can be aligned exactly with Zemax /
rayoptics / Optiland defaults during cross-library validation,
and can also report "best-focus" wavefront error -- the focus
a real lab tech finds by maximising spot intensity, which is
what published Strehl ratios implicitly assume.

> **The GUI is in beta.**  See
> [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29).

### Why this release

3.8.0's `eval_image_plane_wfe` reported WFE at the
**paraxial chief focus** with the reference sphere tangent at
the **last lens vertex**.  Both choices are mathematically
unambiguous but diverge from what every other peer library does
internally:

* Zemax `WavefrontMap` defaults to **paraxial chief focus** for
  the image plane but uses an **exit-pupil-tangent** reference
  sphere; users opt in to "Best Focus" via the analysis settings.
* rayoptics `eval_wavefront(opm, fld, wvl, foc=0)` uses paraxial
  focus + an exit-pupil-tangent sphere derived from
  `parax_data.fod.exp_dist`.
* Optiland's `OPD(strategy='chief_ray')` uses the same.

These differences explain almost all of the *raw* per-ray diff
that the cross-check repo
`OPDPy_Lumenairy_Crosscheck/xcheck_lens_variety.py` reports
between Lumenairy and the open-source peers (~5-10 % of OPD
RMS for normal singlets); after best-fit-defocus removal the
residual drops to < 1 %, but for users who want raw apples-to-
apples agreement up front, the new conventions in 3.8.2 let
Lumenairy match each peer library's internal sphere placement
exactly.

3.8.2 also exposes the **`'best_rms'`** focus -- the closed-form
shift that absorbs the defocus content of any aberrated lens.
That's the focus where Strehl ratio is highest, MTF is
sharpest, and a lab measurement would land if the user turned
the focus knob.  Reporting both `paraxial` and `best_rms`
distinguishes "how aberrated is the design at its nominal image
plane?" from "how aberrated is the design at its diffraction-
limited operating point?".

### image_plane parameter

```python
import lumenairy as la
WL = 587.56e-9
p = la.make_singlet(R1=51.68e-3, R2=float('inf'), d=4.1e-3,
                      glass='N-BK7', aperture=12e-3)
p['object_distance'] = 200e-3

# Default: paraxial focus -- matches Zemax / rayoptics / Optiland
wfe_par = la.eval_image_plane_wfe(p, WL, n_pupil=31)
print(f'paraxial:  PV={wfe_par.pv_waves:.4f}  RMS={wfe_par.rms_waves:.4f}')

# Best-RMS focus -- closed-form defocus subtraction
wfe_rms = la.eval_image_plane_wfe(p, WL, n_pupil=31,
                                    image_plane='best_rms')
print(f'best_rms:  PV={wfe_rms.pv_waves:.4f}  RMS={wfe_rms.rms_waves:.4f}')
print(f'shift = {(wfe_rms.img_d_m - wfe_rms.img_d_m_paraxial)*1e6:.1f} um')
```

For a plano-convex BK7 f=100 mm at 1:1 conjugates this gives:

```
paraxial:  PV=1.1637  RMS=0.5239
best_rms:  PV=0.3024  RMS=0.2025
shift = -1499.2 um
```

The image plane shifts ~1.5 mm closer to the lens, dropping RMS
~2.6×.  The `'best_pv'` option does the analogous minimisation
of peak-to-valley via `scipy.optimize.minimize_scalar` (with a
21-point coarse-scan fallback if scipy is unavailable).

#### How `'best_rms'` works

Closed-form, no iteration:

1. Trace the same pupil grid as the paraxial pass (single trace).
2. Compute paraxial-focus WFE.
3. Fit `W ≈ c₀ + c₁·r²` to the per-ray OPD by least squares.
4. Convert `c₁` (waves) to a longitudinal image shift via

   $$\frac{1}{R'} = \frac{1}{R} + \frac{2 c_1 \lambda}{r_{\text{pupil}}^2}$$

   where `r_pupil` is the entrance-pupil semi-aperture.
5. Re-evaluate the ray-sphere intersection with the shifted
   radius `R'`.

The trace doesn't repeat; only the reference-sphere placement
changes.  Mathematically equivalent to subtracting the best-fit
defocus term from the paraxial-focus WFE -- but it returns the
WFE at the corresponding *image plane*, not just the
defocus-removed residual.  Strehl and MTF computed from this
WFE are therefore "what a real instrument at its best-focus
position would deliver."

### sphere_tangent parameter

```python
# Vertex-tangent sphere (default; same as 3.8.0/3.8.1)
wfe_v = la.eval_image_plane_wfe(p, WL, sphere_tangent='vertex')
print(f"R_sphere = {wfe_v.r_sphere_m*1e3:.3f} mm")  # 197.297 mm

# Exit-pupil-tangent sphere (Zemax / rayoptics / Optiland convention)
wfe_x = la.eval_image_plane_wfe(p, WL, sphere_tangent='exit_pupil')
print(f"R_sphere = {wfe_x.r_sphere_m*1e3:.3f} mm")  # 201.397 mm
```

Both produce essentially identical WFE numbers
(`PV diff < 1 mw` for this lens), because every chief-ray-
centred reference sphere passes through the chief with zero OPD
regardless of radius -- so the WFE is invariant to where on
the chief the sphere is tangent.  See
`OPDPy_Lumenairy_Crosscheck/CROSS_CHECK_METHODOLOGY.md` for the
geometric proof.

The reason to switch is consistency: when reporting `r_sphere_m`
in a paper or comparing against Zemax's "Reference Sphere Radius"
field, the exit-pupil convention is what the rest of the optical-
design community uses.

### New ImagePlaneWFE fields

`ImagePlaneWFE` gained four reporter fields so the conventions
used to produce the result are recoverable:

| Field | Description |
|---|---|
| `image_plane` | `'paraxial'` / `'best_rms'` / `'best_pv'` |
| `sphere_tangent` | `'vertex'` / `'exit_pupil'` |
| `r_sphere_m` | Signed reference-sphere radius actually used [m] |
| `img_d_m_paraxial` | Pre-shift paraxial image distance [m] |

Reading `(wfe.img_d_m - wfe.img_d_m_paraxial)` gives the
longitudinal best-focus shift directly in metres.

### Validation

`validation/analysis/test_image_plane_wfe.py` grew from 11 to
**18 checks**, adding:

* Default behaviour matches `image_plane='paraxial'` (back-compat).
* `best_rms` reduces RMS below paraxial for any aberrated lens.
* `best_pv` reduces PV below paraxial.
* `best_rms` records distinct `img_d_m` and `img_d_m_paraxial`.
* `sphere_tangent='exit_pupil'` rebases the sphere radius.
* `sphere_tangent` vertex vs exit_pupil produces WFEs that agree
  within FP noise (verifies the no-op claim).
* Invalid argument values raise `ValueError`.

All 18 pass, and the full 27-file validation suite is unchanged.

### Backwards compatibility

Fully back-compatible.  Default values of both new parameters
(`image_plane='paraxial'`, `sphere_tangent='vertex'`) reproduce
3.8.0 / 3.8.1 output bit-for-bit.  No changes to
`apply_real_lens_traced`, the `trace()` ray-trace primitive,
`first_order_data`, or `remove_low_order_aberrations`.  Saved
simulations from earlier releases are unaffected.

### Picking conventions for cross-library validation

When comparing Lumenairy against Zemax / rayoptics / Optiland on
the same lens, pass these on the Lumenairy side to match the
peer library exactly:

| Peer library | `image_plane` | `sphere_tangent` |
|---|---|---|
| Zemax `WavefrontMap` (default) | `'paraxial'` | `'exit_pupil'` |
| Zemax with "Best Focus" enabled | `'best_rms'` | `'exit_pupil'` |
| rayoptics `eval_wavefront(foc=0)` | `'paraxial'` | `'exit_pupil'` |
| Optiland `OPD(strategy='chief_ray')` | `'paraxial'` | `'exit_pupil'` |

If you don't pass these, the defaults (`'paraxial'`, `'vertex'`)
give the same numbers Lumenairy reported in 3.8.0 / 3.8.1, with
the small raw residual documented in
[`CROSS_CHECK_METHODOLOGY.md`](https://github.com/travaj24/OPDPy_Lumenairy_Crosscheck/blob/main/CROSS_CHECK_METHODOLOGY.md).

---

## What's new in 3.8.0

Image-plane wavefront-analysis release.  Adds three peer-library
features that have been missing from the public API up to now:

* [`eval_image_plane_wfe`](#eval_image_plane_wfe) — direct
  image-plane reference-sphere wavefront-error evaluation
  (textbook Zemax / Code V WFE convention).
* [`remove_low_order_aberrations`](#remove_low_order_aberrations) —
  best-fit subtraction of piston + tilt + defocus + r⁴ from a
  scattered OPD field, leaving only the genuinely-higher-order
  aberration content for cross-library / fabrication-residual
  diagnostics.
* [`first_order_data`](#first_order_data) — single-call paraxial
  first-order summary: EFL, BFL, FFL, EP/XP positions and radii,
  principal-plane offsets, working f-number, full ABCD matrix.

All three were validated against rayoptics + Optiland + OPDPy
across 13 lens forms.  See the cross-check methodology in
`OPDPy_Lumenairy_Crosscheck/CROSS_CHECK_METHODOLOGY.md`
(companion repo) for the design rationale, the per-lens
agreement table, and the "best-fit removed vs raw" diff
discussion.

> **The GUI is in beta.**  See
> [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29)
> for the desktop tool.

### Why this release

`apply_real_lens_traced` (since 3.1.x) returns OPL at the
last lens surface — the correct quantity for the ASM /
Fresnel propagators that consume it.  But for tasks like:

* PSF / MTF / Strehl from a ray-traced wavefront
* Zernike decomposition of the residual aberration
* Fabrication-tolerance budgeting (which aberrations have
  improved or degraded?)
* Cross-validation against other Python optical-design tools

what users actually want is the textbook **image-plane
wavefront error**, referenced to a sphere centered on the
chief image intersect.  That quantity is what every
aberration-theory textbook plots and what every commercial
tool (Zemax, Code V, OSLO) reports by default.  3.8.0
exposes it directly via `eval_image_plane_wfe`, alongside
the helper utilities you'd want around it.

### eval_image_plane_wfe

```python
import lumenairy as la

WL = 587.56e-9  # d-line
presc = la.make_singlet(R1=51.68e-3, R2=float('inf'),
                          d=4.1e-3, glass='N-BK7',
                          aperture=12e-3)
presc['object_distance'] = 200e-3   # 1:1 conjugates

wfe = la.eval_image_plane_wfe(presc, wavelength=WL, n_pupil=31)

print(f'PV:  {wfe.pv_waves:.4f} waves')   # ~1.16 (matches rayoptics)
print(f'RMS: {wfe.rms_waves:.4f} waves')  # ~0.52
print(f'Strehl (Marechal): {wfe.strehl:.4f}')

# Per-ray pupil coords and OPD:
import matplotlib.pyplot as plt
plt.scatter(wfe.px, wfe.py, c=wfe.opd_w, cmap='RdBu_r')
plt.colorbar(label='RS-OPD (waves)')
plt.gca().set_aspect('equal')
```

The function:

1. Builds surfaces from the prescription.
2. Derives the **finite-conjugate** image distance from the
   Gauss imaging equation + the system's principal-plane
   offsets (uses `first_order_data` internally).  For
   diverging singlets with virtual images, the image distance
   is negative; the formula handles both cases through a
   smallest-|t| root selector.
3. Traces a square `n_pupil × n_pupil` pupil grid clipped
   to the unit disk from the object plane through the lens
   to the last lens surface.
4. Solves the exact ray-sphere quadratic to find each ray's
   intersection with the image-plane reference sphere (sphere
   centered on the chief image intersect, radius = chief
   lens-exit-to-image distance).
5. Computes the OPL at the sphere ray-intersect, subtracts the
   chief OPL, sign-flips to match the rayoptics / Optiland
   convention (positive OPD at the marginal edge for an
   undercorrected singlet), and re-zeros on the chief.

The returned `ImagePlaneWFE` dataclass exposes:

| Attribute | Description |
|---|---|
| `px`, `py` | Per-ray normalised pupil coords |
| `opd_w` | Per-ray reference-sphere OPD (waves) |
| `alive` | `True` for rays that survived the trace |
| `chief_idx` | Index of the chief ray (OPD = 0 by construction) |
| `img_d_m` | Image distance used [m] |
| `pv_waves`, `rms_waves`, `strehl` | Aggregated summaries |

#### Validation

`eval_image_plane_wfe` agrees with rayoptics' `eval_wavefront`
to within 2–5 % PV on spherical singlets and within 3 % on
fast f/2 systems.  After `remove_low_order_aberrations`, the
residual agreement is < 1 % of OPD RMS across all 13
validated lens forms.  See `validation/analysis/
test_image_plane_wfe.py` for the 11 in-tree checks.

### remove_low_order_aberrations

```python
resid = la.remove_low_order_aberrations(wfe.opd_w, wfe.px, wfe.py)
```

Fits

$$W(p_x, p_y) = c_0 + c_1 r^2 + c_2 p_x + c_3 p_y + c_4 r^4,
\quad r^2 = p_x^2 + p_y^2$$

by least squares and returns the residual.  Removes:

* piston (`c0`)
* x / y tilt (`c2`, `c3`)
* defocus (`c1`) — absorbs any chief-ray / image-plane
  / sphere-radius convention difference between libraries
* 4th-order spherical aberration (`c4`) — dominant for fast
  singlets; including it makes the residual a clean comparison
  metric across systems with very different SA content

Pass `include_r4=False` for the classic "piston + tilt +
defocus" three-mode removal.

The residual is what each ray-trace implementation is
**genuinely** computing in terms of higher-order aberration
content — the appropriate apples-to-apples cross-library
metric.  Conversely, the raw OPD difference between two
libraries' image-plane WFE outputs is dominated by
exit-pupil-placement / chief-ray-reference convention slop
that doesn't reflect any physical disagreement.

### first_order_data

```python
fod = la.first_order_data(presc, wavelength=WL)
print(fod.summary())
```

Outputs (for the plano-convex f=100 mm BK7 example):

```
First-order data:
  EFL = +100.0000 mm
  BFL = +97.2969 mm   (last vertex -> rear focus)
  FFL = +100.0000 mm   (first vertex -> front focus)
  f/# = 8.333
  EP  z=+0.0000 mm  radius=6.0000 mm
  XP  z=-4.1000 mm  radius=6.0000 mm
  H   (object PP, from surf 0)        = +0.0000 mm
  H'  (image  PP, from last surface) = -2.7031 mm
  Stop surface index = 0
```

Returned `FirstOrderData` fields:

| Field | Units | Description |
|---|---|---|
| `efl`, `bfl`, `ffl` | m | Focal lengths |
| `ep_z`, `ep_radius` | m | Entrance pupil position (from S0) and radius |
| `xp_z`, `xp_radius` | m | Exit pupil position (from last surface) and radius |
| `pp_object_z` | m | Object principal plane H, from S0 |
| `pp_image_z` | m | Image principal plane H', from last surface |
| `fnum` | — | Working f-number `efl / (2 * ep_radius)` |
| `abcd` | (2,2) | Full system ABCD matrix |
| `stop_index` | int | Aperture stop surface index |

For a plano-convex singlet with the curved surface facing
the object, H sits at the first vertex (the well-known
"thin-lens-like" location).  For a symmetric thick equiconvex,
H and H' are symmetric about the lens center.

Internally combines `system_abcd` + `compute_pupils` + the
standard `H = efl - ffl`, `H' = bfl - efl` principal-plane
relations.

### GUI integration

The Analysis tab's "System Summary" dock now appends an
**Image-plane WFE (on-axis)** block under the existing
EFL / BFL / NA / Airy / EP / XP listing, reporting the
new metrics live for the active prescription:

```
═══ Image-plane WFE (on-axis) ═══
  PV:               +1.1637 waves
  RMS:                0.5239 waves
  Strehl (Marechal):  0.0001
  Residual after best-fit (piston+tilt+defocus+r^4): 12.7 mw
```

The block appears automatically whenever the prescription has
a valid finite-conjugate object distance.  No new controls;
no workspace migration.  See
[GUI_CHANGELOG.md](https://github.com/travaj24/LumenAiry/blob/main/GUI_CHANGELOG.md)
for the dock-placement details.

### Backwards compatibility

No removals.  No changes to `apply_real_lens_traced`, the
`trace()` ray-trace primitive, or any pre-3.8 public API.
The three new functions are purely additive and live alongside
the existing `compute_pupils`, `system_abcd`,
`find_paraxial_focus`, `aberration_summary`, and
`zernike_decompose` helpers.

The companion 13-lens cross-check repo
`OPDPy_Lumenairy_Crosscheck/` documents the methodology and
serves as an integration-level regression baseline for future
releases.

---

## What's new in 3.7.10

Workspace reorganisation.  Every default tab's dock set is rebuilt
so the tab's headline tool gets the dominant space, rather than
competing with a 2D layout view that was duplicated on every
workspace.  Driven by a parallel-agent survey of Zemax OpticStudio,
Code V, OSLO, and Optiland conventions.

> **The GUI is in beta.** See the
> [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29)
> wiki page for the full UI walkthrough.

### Why this release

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

### Reference-tool survey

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

### Per-tab dock changes (revision 7)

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

### What each new workspace gives you

#### Design

Prescription editor (central, always visible) + `summary` (System
Data; the System-Explorer analogue) docked left + `layout` /
`layout3d` thumbnail tabbed right + `library` / `snapshots`
tabbed bottom.  Reference tools all keep the prescription
spreadsheet centre-stage with system properties immediately
adjacent.

#### Optimize

`optimizer` + `sliders` form the left spine (declare variables,
nudge them).  `spot` + `rayfan` + `psfmtf` tabbed top-right as
live-update convergence views.  `summary` bottom-right for live
before/after EFL / BFL / RMS / Strehl deltas.  `snapshots` for
pre-/post-state capture.  No layout dock -- the central
prescription editor already shows the system.

#### Analysis

2×2 plot grid of the four canonical geometric-analysis plots
(`spot`, `rayfan`, `psfmtf`, `distortion`), with field-aware
drill-downs (`spot_field`, `field_browser`) tabbed beside
`spot` and aperture / focus diagnostics (`footprint`,
`through_focus`, `caustic`) tabbed beside `distortion`.
Mirrors Zemax's 2×2 tiled Layout / Spot / Ray Fan / FFT MTF
pattern (but with the prescription-editor central widget
replacing the Layout window).

#### Wave Optics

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

#### Tolerancing

`tolerance` (MC histograms) top-left dominant; `sensitivity`
(worst-offenders bar chart / table) full-height right; `spot`
below `tolerance` as the worst-trial inspector; `optimizer`
tabbed with `spot` (compensator setup); `multiconfig` tabbed
with `sensitivity`; `diagnostics` for the MC run log.  Matches
the Zemax tolerance-analysis-report layout (Worst Offenders +
Monte Carlo statistics paired with sensitivity sweeps).

#### Materials

`materials` (catalog list) top-left + `glassmap` (Abbe diagram)
dominant right ~65%.  `summary` keeps the user oriented to
surface-by-surface glass assignments without an in-the-way
layout view.  `optimizer` tabbed for one-click Hammer-style
glass-substitution solves.

### Migration prompt for existing users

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

### Backwards compatibility

* No public Python API removals.
* All 26 validation suite files pass.
* Per-workspace dock placement (drag-to-resize / split / tabify)
  is still persisted via QSettings for users who want to
  customise individual tabs.
* Specialty docks not in any default workspace are unchanged --
  toggle them via View → Workspace Configure or the per-dock
  entries in the View menu.

### Verified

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

---

## What's new in 3.7.9

Quality-of-life pass for the GUI: debounced auto-retrace, wave-
optics fold filters + saved-file loader, multi-row prescription
editing, template-driven inserts, recent-files timestamps, F1
cheatsheet.  One small core API addition (`trace_started` signal).

> **The GUI is in beta.** See the
> [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29)
> wiki page for the full UI walkthrough.

### Wave Optics dock

#### Explicit unfold + lateral-cb filters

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

#### Embedded prescription metadata in saved runs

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

### Debounced auto-retrace + status indicator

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

### Multi-row select in the prescription editor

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

### Insert from Template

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

### F1 / Ctrl+? cheatsheet

The existing Keyboard Shortcuts dialog (sortable + filterable
table, 50+ entries since 3.6) is now reachable via **F1** and
**Ctrl+?** as well as the Help menu.  One keystroke from
anywhere in the application.

The **What's New** modal body was updated for 3.7.x highlights
and now auto-renders the current `__version__` in its menu entry
title (was hard-coded as "3.6…" since the 3.5.9 entry).

### Recent files — timestamps

`_push_recent_file` stores `(path, iso_timestamp)` pairs instead
of just paths.  Welcome dock's Recent list shows relative age
tags next to each file:

* `(just now)` — within 1 minute
* `(2m ago)` / `(45m ago)` — within 1 hour
* `(3h ago)` / `(23h ago)` — within 1 day
* `(5d ago)` / `(27d ago)` — within 1 month
* `(2mo ago)` — more than 30 days

Legacy string-list storage migrates transparently on read.

### Backwards compatibility

* No public Python API removals.
* `Surface`, `SystemModel`, all changelogs, all 26 validation
  files pass unchanged.
* Saved HDF5 / Zarr files from prior releases still load (the
  new metadata loader handles the "no embedded prescription"
  case gracefully).
* The new `trace_started` signal is opt-in -- consumers that
  haven't connected to it see no change.

### Documented deferrals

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

---

## What's new in 3.7.8

Closes the remaining 3.7.6 / 3.7.7 fold-correctness gaps and ships
three discoverability / workflow polishes.  All four ray-trace
analysis docks (Footprint, Distortion, Spot vs Field, Ray Fan) and
the Tolerance Monte Carlo now route through the world-frame trace.

> **The GUI is in beta.** See the
> [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29)
> wiki page for the full UI walkthrough.

### Ray Fan dock -- tangential / sagittal / OPD plots are now fold-accurate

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

### Tolerance dock -- world-frame Monte Carlo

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

### 2D layout -- source-preview toggle exposed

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

### 2D layout -- Export to SVG / PNG

New `Export…` button in the 2D layout toolbar opens a file dialog
and renders the current scene to either SVG (vector, zoom-
independent line weight, default) or PNG (raster, 2× device-
pixel-ratio so slide-deck inserts stay sharp).  Includes a 40-px
margin around the bounding box matching the "Reset View" framing.

Useful for design reviews, papers, and pasting layouts into
presentation decks without screenshotting.

### Wave-optics fold-awareness -- inventoried, deferred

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

### Non-sequential trace -- deferred to a major release

Beam splitters, ghost analysis, double-pass systems can't be
expressed in the sequential trace.  The 3.7.6 world-frame surface
representation (`world_origin` + `world_R` per surface) is exactly
the input a non-sequential trace would need, so the foundation is
in place -- but implementing the ray-vs-surfaces priority search,
the per-ray surface candidate list, and the energy bookkeeping
for splitter / partial-reflection branches is the scope of an
architectural overhaul rather than a dock migration.  Queued for
the 3.9 / 4.0 line.

### Backwards compatibility

No public API removals.  All 26 validation suite files pass.

### Migration notes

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

---

## What's new in 3.7.7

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

### Core library -- public world-frame surface API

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

### GUI -- analysis docks migrated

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

#### Not migrated (and why)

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

### GUI -- 3D undocked-shrink rescale fix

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

### GUI -- new visual-regression suite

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

### Backwards compatibility

No public API removals.  `build_trace_surfaces()` still returns
the legacy local-frame list (with cb_pre Surfaces) for ABCD /
paraxial helpers and the tolerance / wave-optics docks that
have not migrated.  All 25 prior numerical validation files
pass unchanged; the new GUI test brings the suite total to 26.

### Migration notes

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

---

## What's new in 3.7.6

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

### Core library — `trace_world` sequential world-coord trace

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

#### Why the local-frame `trace()` is still the default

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

#### Verified on a folded design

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

### GUI -- run_trace switches to the world path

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

### GUI -- the long-running "dock won't shrink" UX fix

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

### GUI -- View ▸ Reset to Default Layout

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

### Rolled-in 3.7.1 → 3.7.5 highlights

| Commit  | Date       | Change                                                                                  |
|---------|------------|------------------------------------------------------------------------------------------|
| 3.7.1   | 2026-05-10 | 3D fold orientation now matches 2D (optical-convention rotations, not math-convention)   |
| 3.7.2   | 2026-05-10 | cb fields (is_coordbrk + tilt + decenter + order) preserved in run_trace fresh-copy      |
| 3.7.3   | 2026-05-10 | `Element.origin` / `Element.R` cached as canonical world frame; absolute-coords editor   |
| 3.7.4   | 2026-05-10 | Zemax → world conversion now exact for folded designs (cb_pre / cb_post asymmetry)       |
| 3.7.5   | 2026-05-11 | Ray segments coloured by direction (mirror count): forward / return / post-fold separate |

### Backwards compatibility

* `lumenairy.raytrace.trace()` (legacy local-frame trace) is
  unchanged.  Custom Surface lists, ABCD / paraxial / Seidel
  helpers, the wave-optics dock, tolerance / rayfan / spot-field
  / distortion / footprint docks (all of which build their own
  surface lists and call `trace()` directly) continue to work.
* `Surface` is a frozen dataclass with two new optional fields
  (`world_origin`, `world_R`, both `default=None`).  Existing
  constructor calls and pickled surface lists are unaffected.
* All 25 validation suite files pass unchanged.

### Migration notes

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

---

## What's new in 3.6.1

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

### Layout fixes (the headline 3.6.0 audit issues)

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

### Workspace UX cleanup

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

### Industry-pattern adoptions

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

### Removed: legacy launcher / script alias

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

### Backwards compatibility

* No public-API additions or removals on the library side.
  `__all__` unchanged.
* GUI-side: the launcher / script-alias removal is the only
  breaking change.  Existing saved JSON designs, workspace
  layouts, and snapshots all load unchanged.

### Install

```bash
pip install -U lumenairy==3.6.1
```

### See also

* [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29) — full UI walkthrough.
* [What's New in 3.6.0](What's-New-in-3.6.0)
* [What's New in 3.5.9](What's-New-in-3.5.9)

---

## What's new in 3.6.0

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

### Five new specialty docks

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

### Wave Optics dispatch — four new whole-prescription propagators

The Method dropdown gained `GBD`, `HFPI`, `Huygens-Fresnel`,
and `Subaperture` entries.  When one of these is selected the
worker short-circuits the per-element loop and calls the
corresponding `propagate_*_through_prescription` from the core
library on the full prescription.

### Wave Optics — Quick-run presets, Detector model

* **Quick-run preset bar** at the top: *Fast preview* / *Production*
  / *Sub-nm validation*.  One-click sane defaults.
* **Detector model** group exposes `apply_detector` as opt-in
  post-processing: pixel pitch, QE, read noise, dark current,
  exposure.

### Source factories: top-hat, fiber-mode, source polarization

* `SourceDefinition.TYPES` now includes `top_hat` and
  `fiber_mode`; `to_source()` routes to `Source.top_hat()` /
  `Source.fiber_mode()`.
* Element table source-row form has parameter rows for top-hat
  diameter, fiber MFD, and fiber NA.
* New `polarization` field on `SourceDefinition` (None /
  linear_x / linear_y / linear_45 / rcp / lcp) is plumbed for
  future Jones flows.
* New *Insert > Source* submenu offers six one-click presets.

### Application-shell upgrades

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

### Welcome dock + REPL improvements

* Hero **▶ Open Demo (AC254-100-C)** button at +2pt size.
* New **Open Python REPL** button in the secondary row.
* REPL banner expanded with five commented examples;
  `lumenairy` pre-imported as `la` in the namespace.

### Optimizer redesign

Three coequal Local / Global / Wave buttons replaced with a
single primary **▶ Optimize** (auto-routes to the wave engine
when a wave merit is selected) plus a secondary disclosure row
for **Global Search…** / **Wave Optimize…**.  JAX wave-
propagator checkbox moved into a dedicated **Compute backend**
group at the top of the Optimization group.

### Run-button standardisation

Every dock's primary action sets `objectName('run_button')`.
A single new stylesheet rule in `apply_theme` styles all run
buttons identically (accent background, bold weight, larger
padding).  Verbs unified to **▶ Run \<noun\>** pattern with F-key
hints appended where applicable.

### Tolerance dock — limitations surfaced

* Yellow-bordered banner explaining the lightweight ray-trace
  MC's limitations up-front.
* Export Report JSON schema gained a `limitations` field
  enumerating the same caveats.

### Backwards compatibility

No public API changes.  `__all__` unchanged.  Existing user
customisations all survive.

### Install

```bash
pip install -U lumenairy==3.6.0
```

### See also

* [What's New in 3.5.9](What's-New-in-3.5.9)
* [What's New in 3.6.1](What's-New-in-3.6.1) — bug-fix release on top of 3.6.0
* [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29)

---

## What's new in 3.5.9

GUI catch-up release.  No core-library API changes.  The
desktop application was renamed from "Optical Designer" to
**LumenAiry Designer** with backward-compat aliases for the
launcher and console-script entry point.  Plus the GUI catches
up to 3.3-3.5 core-library work that hadn't yet been wired into
docks.

### Application rename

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

### Wave Optics dock — propagator family catch-up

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

### Wave Optics dock — Custom MHS chain tab

New tab inside the Wave Optics dock that drives
`MhsPipeline.from_prescription` (3.5.0) directly.  Per-subdomain
method (gbd / asm / fresnel / rayleigh_sommerfeld), pre/post-
distance fields, *Build pipeline* / *Run pipeline* buttons, and
a subdomain inventory table.

### Tolerance dock — structured Export Report

New **Export Report…** button writes a versioned JSON / text
report covering per-knob tolerances, summary statistics, and
the full per-trial RMS / EFL arrays.

### Optimizer dock — JAX wave-propagator toggle

New checkbox routes the wave leg through
`apply_real_lens_traced_jax` so `design_optimize`'s
`jac='auto'` strategy can build analytic Jacobians for JAX-
aware merit terms.  Greyed out when `jax` is not installed.

### New: Caustic Diagnostic dock

Wraps `caustic_diagnostic` + `plot_caustic_diagnostic` (3.5.4)
with configurable fan radius, samples per gap, and post-surface
sample length.  Lives in the Analysis workspace.

### New: Tools > Scale system…

Uses `scale_prescription` (3.3.3) to multiply every linear
dimension of the current system by a user factor while
preserving F/#, NA, and paraxial magnification.

### Architecture adoption

* `SystemModel.SourceDefinition.to_source(N, dx_m, epd_m=...)`
  returns a `lumenairy.Source` (3.5.0) instance built via the
  appropriate core factory.  Wave Optics dock now uses this for
  source construction.
* `WaveOpticsWorker.run` produces a `PropagationResult` (3.5.0)
  in the result dict under the new key `propagation_result`.
* Stage-3a / 3b adoption complete — both were "deferred" in the
  initial 3.5.9 plan and reverted to "shipped" in the same
  release after the user asked for full coverage.

### Backwards compatibility

* No public API changes.  `__all__` unchanged.
* All existing user customisations survive the rename.
* `run_optical_designer.py` and `optical-designer` retained as
  aliases (subsequently dropped in 3.6.1).

### Install

```bash
pip install -U lumenairy==3.5.9
```

### See also

* [What's New in 3.5.8](What's-New-in-3.5.8)
* [What's New in 3.6.0](What's-New-in-3.6.0)
* [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29)

---

## What's new in 3.5.8

H-cache standardisation across the rest of the propagator family.
The same `_h_cache_lookup` pattern that already speeds up
`angular_spectrum_propagate` is now applied to Rayleigh-Sommerfeld,
tilted ASM, scalable ASM (SAS), and ASM-MFT, plus a Matsushima-style
`bandlimit` kwarg on RS and an `'rs'` short alias in the
`apply_real_lens` dispatcher.

[← back to Home](Home) · [3.5.7 release notes](What%27s-New-in-3.5.7)

### TL;DR

* **`rayleigh_sommerfeld_propagate`** picks up an H-cache, an optional
  Matsushima `bandlimit=False` kwarg, and standardised `target_cdtype`
  inference.  ~2-4x warm-call speedup at N=1024-2048.
* **`angular_spectrum_propagate_tilted`** picks up an H-cache.
  ~1.5-1.7x warm-call speedup at N >= 1024.
* **`scalable_angular_spectrum_propagate`** picks up a tuple-bundled
  cache for its three padded-grid kernels.  ~2x warm-call speedup
  across N=512-2048.
* **`angular_spectrum_propagate_mft`** picks up a cache for its
  input-grid H (separate from the per-call Bluestein step).
  **~2.7x amortised speedup** across multiple output grids from one
  input plane at N=1024.
* **`apply_real_lens(wave_propagator='rs')`** is a new short alias for
  `'rayleigh_sommerfeld'`; the dispatcher also forwards `bandlimit`
  into the RS path.

No existing API behaviour changes.  `__all__` unchanged.  46/46
propagator validation tests pass; all 25 validation files green.

### Why the cache pattern, and why now?

`angular_spectrum_propagate` has used an H-cache since 3.2.14.  The
cache stores the FFT-domain transfer function `H = exp(i*kz*z)` keyed
on geometry signature, so repeat calls at the same `(N, dx, λ, z)`
skip ~30-40% of total ASM time.  Optical workflows where this
matters: optimization loops over a fixed system, through-focus scans,
tolerance Monte Carlo, and any pipeline where one input plane is
propagated to several output planes.

3.5.7's MFT family inherited the standardisation conventions
(`target_cdtype`, backend dispatch, `bandlimit=True` defaults) but
not the cache.  3.5.8 closes that gap, plus does the same for
`angular_spectrum_propagate_tilted` and
`scalable_angular_spectrum_propagate` which had been stuck rebuilding
their kernels every call since their introduction.

### Rayleigh-Sommerfeld changes

#### H-cache

`rayleigh_sommerfeld_propagate` builds its kernel as a spatial-domain
Green's function on a 2N×2N zero-padded grid, then FFTs it once to
get `H = FFT(h)` for the convolution.  Both the kernel build (lots of
trig + sqrt on the padded grid) and its FFT are now skipped on cache
hit, keyed on
`(2*Ny, 2*Nx, dy, dx, wavelength, z, bandlimit, dtype)` plus an
`'RS'` discriminator string.

Measured warm-call speedups on a NumPy CPU backend at λ = 1.31 µm,
dx = 2 µm:

| Grid | Cold | Warm | Speedup |
|---|---|---|---|
| 512  | ~230 ms  | ~110 ms  | **~2.1×** |
| 1024 | ~670 ms  | ~270 ms  | **~2.4×** |
| 2048 | ~1640 ms | ~390 ms  | **~4.2×** |

The cache is shared with `angular_spectrum_propagate` and obeys the
same byte budgets configured via `set_asm_cache_size`.  CuPy device
arrays and JAX traced arrays continue to rebuild every call (the
host-side dict can't safely retain device pointers / abstract
tracers).

#### `bandlimit=False` kwarg (default off)

```python
E = la.rayleigh_sommerfeld_propagate(
    E_in, z, wavelength, dx, bandlimit=True)
```

Applies a Matsushima-style frequency cutoff on the FFT'd kernel:

```
f_max = (2 * N * dx) / (2 * λ * |z|)
```

(computed on the *padded* grid so the bandwidth budget matches the
FFT length actually used).  Default `False` preserves the historical
"exact Green's function" character of RS that justifies its use over
ASM in the near field; set `True` to suppress aliasing artifacts on
coarse grids at long propagation distances.  Reference: Matsushima &
Shimobaba 2009, Opt. Express 17(22):19662.

#### `target_cdtype` standardisation

Previously the RS path always upcast to complex128 regardless of
input precision.  Now it infers from `E_in.dtype` and falls back to
`DEFAULT_COMPLEX_DTYPE` for non-complex input, matching the rest of
the library.

#### `'rs'` short alias

`apply_real_lens` and `apply_real_lens_traced` accept
`wave_propagator='rs'` as a short alias for `'rayleigh_sommerfeld'`.
The dispatcher also now forwards the function's `bandlimit` kwarg
into the RS path so users who deliberately enable bandlimit get the
same treatment in the in-glass propagation step that they get on the
ASM path.

### Tilted ASM cache

`angular_spectrum_propagate_tilted` removes the carrier tilt before
propagating, then restores it afterwards.  The shifted transfer
function `H(kx + kx0, ky + ky0)` depends on
`(Ny, Nx, dy, dx, λ, z, fx0, fy0, bandlimit, dtype)`, where
`fx0 = sin(tilt_x)/λ` and `fy0 = sin(tilt_y)/λ` fully encode the
tilt direction.  Cache key uses these quantities directly so any
tilt angle is cacheable.  `'ASM_TILTED'` tag keeps tilted-ASM
entries disjoint from plain-ASM entries.

The carrier `exp(-i*2π(fx0*X + fy0*Y))` is *not* cached -- it's
cheap, and not caching it keeps the hot path simple.

### Scalable-ASM (SAS) kernel-bundle cache

SAS builds three padded-grid kernels per call:
- `delta_H` -- the ASM-minus-Fresnel precompensation phase
- `H1` -- the Fresnel chirp on the padded input grid
- `H2` -- the output-plane quadratic phase (only when
  `skip_final_phase=False`)

All three depend only on `(N_new, dx, λ, z, skip_final_phase, dtype)`
so they are cached together as a tuple under one key.  The internal
`_h_cache_store` byte-budget grew a small `_entry_bytes` helper to
correctly account for tuple-bundled entries; the per-entry and
total-bytes caps work identically whether the entry is a single
ndarray (RS / ASM / tilted-ASM / ASM-MFT) or a 3-tuple (SAS).

Measured ~2× warm-call speedup across N=512-2048 -- consistent
because all three kernels contribute substantially at the
(`pad × N`)² padded grid size.

### ASM-MFT cache: separating input H from per-call Bluestein

`angular_spectrum_propagate_mft` does FFT-of-input → multiply by
input-grid H → Bluestein chirp-Z onto the user output grid.  The
input-grid H depends only on the input geometry; the user output
grid (`dx_out`, `N_out`, `centre_out`) only enters in the Bluestein
step downstream.

3.5.8 caches just the input H, keyed on
`(Ny_in, Nx_in, dy_in, dx_in, λ, z, bandlimit, dtype)` plus an
`'ASM_MFT'` tag.  This is the most natural use pattern for ASM-MFT
in practice: one input plane, several output grids (probing several
focal-plane zooms).  Each output-grid call after the first hits the
H cache and goes straight to the Bluestein step.

Measured at N = 1024:

| Step | Time |
|---|---|
| Cold call (build H + Bluestein) | ~1420 ms |
| Subsequent calls at different `centre_out` (cached H, fresh Bluestein) | ~530 ms each |
| **Amortised speedup per call after first** | **~2.7×** |

The `'ASM_MFT'` tag matters because the MFT builder uses
`|fx| <= fx_max` (closed boundary) where plain ASM uses
`|fx| < fx_max` (open boundary).  This is a one-bin difference at
exactly the Nyquist frequency; the tag preserves both behaviours
without forcing one to change.

### Internals: `_entry_bytes`

The H-cache size accounting now goes through a small helper:

```python
def _entry_bytes(v):
    if isinstance(v, (tuple, list)):
        return sum(int(getattr(a, 'nbytes', 0))
                   for a in v if a is not None)
    return int(getattr(v, 'nbytes', 0))
```

`_h_cache_store`'s per-entry cap, total-bytes eviction loop, and the
eviction loop in `set_asm_cache_size` all use it.  The previous
`getattr(v, 'nbytes', 0)` would have under-counted SAS tuple entries
as 0 bytes.

### Validation

`validation/propagators/test_propagation.py` adds six tests for
3.5.8 (now **46/46 passing**):

| # | Test | Result |
|---|---|---|
| 1 | RS H-cache idempotent (cached vs fresh bit-for-bit) | max diff = 0 |
| 2 | RS `bandlimit=True` accepted, agrees with `False` at well-sampled z | rel diff < 1e-6 |
| 3 | `apply_real_lens(wave_propagator='rs')` == `'rayleigh_sommerfeld'` | max diff = 0 |
| 4 | Tilted ASM H-cache idempotent (under `bandlimit=True`) | max diff = 0 |
| 5 | SAS kernel-bundle cache idempotent (default + `skip_final_phase=True`) | both branches max diff = 0 |
| 6 | ASM-MFT input-H cache idempotent + correctness reuse | rel-err 1.5e-14 |

All 25 validation files pass.

### Backwards compatibility

- No public API additions or removals (`__all__` unchanged).
- No existing public API behaviour changes.
- `bandlimit=False` is the default on RS, preserving prior numeric
  output exactly.

### Install

```
pip install -U lumenairy==3.5.8
```

---

## What's new in 3.5.7

Inter-library compatibility improvements driven by an empirical
cross-validation against five excellent independently-developed
propagation libraries: LightPipes, prysm, POPPy, diffractio, and
OPDPy.  The cross-check both confirmed Lumenairy's existing
correctness and surfaced two practical gaps -- a phase-convention
mismatch against ray-trace-rooted aberration tools, and a missing
arbitrary-output-grid focal-zoom propagator family.  Both addressed in
3.5.7.  Nothing existing changes.

[← back to Home](Home) · [3.5.6 release notes](What%27s-New-in-3.5.6)

### TL;DR

* **`apply_fresnel_curvature`** -- new utility for round-tripping
  between phase conventions when comparing Lumenairy's complex fields
  against ray-trace-rooted aberration tools (OPDPy, Zemax wavefront
  operands).  Each form is correct for its intended use; this utility
  is the bridge.
* **`fresnel_propagate_mft`** -- new public propagator.  Single-FFT
  paraxial Fresnel onto an arbitrary user-specified output grid via
  Bluestein chirp-Z.  Standard tool for focal-plane zoom.
* **`fraunhofer_propagate_mft`** -- new public propagator.  Far-field
  counterpart to `fresnel_propagate_mft`.  Excellent for coronagraph
  and high-contrast imaging workflows.  POPPy and prysm have
  well-established equivalents and were the inspiration.
* **`angular_spectrum_propagate_mft`** -- new public propagator.
  Exact ASM with arbitrary-output-grid focal zoom -- extends the
  paraxial-Fresnel focal-zoom capability of POPPy / prysm /
  diffractio to high-NA / strongly-diverging beams where the exact
  ASM kernel is preferred.

`__all__` grows from 391 to 395.  No existing API changes.  All 40
propagator validation tests pass.

### Inter-library cross-validation (the work that motivated 3.5.7)

Same setup -- 1 mm Gaussian propagated through a thin lens of
f = 100 mm at 1:1 conjugate, λ = 1310 nm, 256×256 @ 50 µm grid -- run
through four independent Fresnel/ASM-based libraries with the same
input field and the same thin-lens phase mask `exp(-i·k·r²/(2f))`.

![Multi-library convention comparison](images/fig_multilib.png)

Four libraries, same physical wavefront curvature at the image plane.
Pairwise complex correlations post-alignment:

| Pair | Complex correlation |
|---|---|
| Lumenairy ↔ prysm | **1.00000** (exact agreement to float64 precision) |
| Lumenairy ↔ LightPipes (Forvard) | **0.996** (sub-pixel grid offset) |
| Lumenairy ↔ POPPy | qualitative match (R = 113.9 mm fit on POPPy's auto-rescaled grid; predicted 100 mm) |

These three independent libraries -- prysm, LightPipes, POPPy -- all
confirmed Lumenairy's absolute-phase convention.  The remaining
library, **OPDPy** (an excellent aberration-analysis tool), uses
a different and equally-valid phase
reference: it stores the chief-relative OPD, purpose-built for Strehl,
RMS WFE, and Zernike decomposition.  After applying the predicted
Fresnel curvature `exp(i·k·r²/(2R))` with `R = v − f` (Gaussian-beam
ABCD prediction), Lumenairy and OPDPy agree at **0.99996 complex
correlation** -- they implement the same physics, just expressed
against different reference wavefronts.

The "smoking gun" diagnostic that identified this as a clean defocus
(rather than something more complicated):

![Phase residual diagnostic](images/diag_phase.png)

Top row: Lumenairy ASM applied to a plane wave produces uniform output
phase exactly equal to `k·z mod 2π`, confirming the exact ASM kernel
`exp(i·kz·z)` is correct.  Bottom-left: the unwrapped phase residual
between Lumenairy and OPDPy is a **clean parabola**.  Bottom-right:
quadratic-fit residual collapses from RMS 16.9 rad (linear fit) to
0.0008 rad (quadratic fit) -- confirming the disagreement is *purely
defocus*, with R ≈ 107 mm matching the Gaussian-beam ABCD prediction
`v − f`.  See [Phase Conventions and Inter-Library
Comparison](Phase-Conventions-and-Inter-Library-Comparison) for the
full discussion.

### `apply_fresnel_curvature` -- convert between phase conventions

```python
import lumenairy as la

# Convert OPDPy / Zemax-OPD output to Lumenairy / LightPipes form
# (add the natural Gaussian-beam Fresnel curvature back).
# R = image_distance - focal_length for a thin-lens imager:
E_absolute = la.apply_fresnel_curvature(
    E_chief_relative, dx, wavelength, R=v - f
)

# Or the reverse:
E_chief_relative = la.apply_fresnel_curvature(
    E_absolute, dx, wavelength, R=v - f, sign=-1
)
```

For multi-element systems where `v − f` isn't a simple scalar, use
the wavefront radius of curvature predicted by Gaussian-beam ABCD at
the image plane (`Re(q_out)` from the ABCD-propagated complex beam
parameter — see Saleh & Teich §3.1).  Round-trips exactly to floating
point precision (validated: max round-trip error 1.25e-16 on a
unit-amplitude Gaussian; magnitude unchanged).

### The MFT-propagator family

Three new propagators that evaluate their respective diffraction
integrals on a **user-specified output grid** rather than the natural
FFT-output grid forced by the input pitch.  All three share the same
internal Bluestein chirp-Z helper and the same backend dispatch as
`angular_spectrum_propagate` (NumPy / pyFFTW / CuPy / JAX).

#### `fresnel_propagate_mft`

Single-FFT paraxial Fresnel.  Same math as `fresnel_propagate` but
the user picks `dx_out`, `N_out`, and (optionally) an off-axis output
centre `centre_out=(x, y)` independently.

```python
import lumenairy as la

# Propagate through 100 mm by Fresnel, sample at the focal plane at
# 1 um pitch on a 128x128 grid -- without padding the input grid.
E_focal = la.fresnel_propagate_mft(
    E_in, z=0.1, wavelength=1.31e-6,
    dx_in=10e-6, dx_out=1e-6, N_out=128,
)
```

Same-grid agreement with `fresnel_propagate` at the natural FFT-output
grid: rel err 2.25e-14 (float64 round-off).

#### `fraunhofer_propagate_mft`

Far-field counterpart -- drops the input quadratic phase.  Excellent
for coronagraph and high-contrast imaging workflows.  POPPy's
`apply_image_plane_fftmft` and prysm's `focus_fixed_sampling` are
well-established equivalents in their ecosystems and the inspiration
for this addition.

```python
# Sample the Airy PSF of a circular aperture at sub-(lambda/D)
# resolution on a 256x256 grid.
E_far = la.fraunhofer_propagate_mft(
    aperture, z=1.0, wavelength=1.31e-6,
    dx_in=8e-6, dx_out=r_null/30, N_out=256,
)
```

Validated against the analytical Airy first-null position
`1.22 * λ * z / D`: exact agreement (0.00 % rel err).

#### `angular_spectrum_propagate_mft`

Exact ASM (`exp(i·kz·z)` with `kz = √(k² − kx² − ky²)`) followed by a
Bluestein chirp-Z inverse FT onto the user-specified output grid.
POPPy, prysm, and diffractio offer arbitrary-output-grid focal zoom
via their paraxial Fresnel propagators -- excellent for the imaging
applications they're built for.  This addition extends the same
focal-zoom capability to high-NA / strongly-diverging beams where the
exact ASM kernel is preferred.

```python
# High-NA imaging with focal zoom.
E_focal = la.angular_spectrum_propagate_mft(
    E_in, z=1e-3, wavelength=1.31e-6,
    dx_in=5e-6, dx_out=1e-6, N_out=128,
    bandlimit=True,  # same default as angular_spectrum_propagate
)
```

Same-grid agreement with `angular_spectrum_propagate`: rel err 1.07e-14.

#### Performance

Bluestein chirp-Z achieves O((N + M) log (N + M)) per axis.  Compared
to the alternative direct matrix-Fourier-transform (O(N² M²)):

| Setting | MDFT (CPU) | Bluestein/CZT (CPU) |
|---|---|---|
| 512² → 128² | ~50-100 ms | **~10-30 ms** |
| 2048² → 256² | ~2-5 s | **~80-200 ms** |

The Bluestein helper internally calls Lumenairy's `_fft2` / `_ifft2`
dispatch, so pyFFTW is used automatically when available, and GPU /
JAX paths benefit from cuFFT / XLA acceleration of the same FFTs.

### Validation

Total propagator-suite tests: **40 / 40 pass.**

| # | Test | Result |
|---|------|--------|
| 1 | `apply_fresnel_curvature` round-trip | round-trip err 1.25e-16 |
| 2 | `apply_fresnel_curvature` R=0 / R=∞ identity | passes |
| 3 | `fresnel_propagate_mft` @ natural grid = `fresnel_propagate` | rel err **2.25e-14** |
| 4 | `fraunhofer_propagate_mft` @ natural grid = `fraunhofer_propagate` | rel err **2.09e-14** |
| 5 | `angular_spectrum_propagate_mft` @ same grid = `angular_spectrum_propagate` | rel err **2.35e-14** |
| 6 | Fresnel-MFT focal zoom matches Gaussian-beam ABCD formula | 1.28% / 0.00% on waist / amplitude |
| 7 | Fraunhofer-MFT focal zoom matches Airy first-null `1.22·λ·z/D` | exact (0.00%) |
| 8 | ASM-MFT central sub-window matches ASM reference | rel err **1.07e-14** |
| 9-11 | `jax.grad` of all three matches FD | rel err 2-5e-5 |

Per-ray ray-trace agreement (Lumenairy vs OPDPy on a 100 mm BK7
plano-convex singlet, 9×9 Chebyshev pupil samples):

![Per-ray OPD validation: Lumenairy vs OPDPy](images/fig1_per_ray_validation.png)

* Position and direction agree to **floating-point precision**
  (1.7×10⁻¹⁸ m, 5.9×10⁻¹⁷ rad max).
* Chief-relative OPD agrees to **0.001% of PV** (0.53 mwave RMS over
  59 waves of dynamic range).

End-to-end field-level cross-validation (full pipeline including
`apply_real_lens_traced` + ASM legs):

![Field-level cross-validation](images/fig_field_A_on_axis_w1mm.png)

* Intensity correlation: **0.9999**.
* Complex correlation post-convention-correction: **0.99996**.

### Standardisation across new propagators

Each new `*_propagate_mft` follows the existing Lumenairy
propagator conventions:

* Backend dispatch identical to `angular_spectrum_propagate`: NumPy
  CPU (with pyFFTW dispatch via `_fft2` / `_ifft2`), CuPy GPU, JAX.
* Float32 / float64 controlled by `DEFAULT_COMPLEX_DTYPE` and the
  input dtype.
* JAX-traceable end-to-end (validated with `jax.grad`).
* Carrier `exp(i·k·z)` preserved -- absolute-phase convention,
  consistent with the rest of Lumenairy and most of the Fresnel/ASM
  ecosystem.
* Live in `lumenairy/propagators/propagation.py` next to their
  same-grid siblings.
* Exposed at top level (`la.fresnel_propagate_mft`, etc.) and added to
  `__all__`.

### Files changed

* `lumenairy/propagators/_bluestein.py` -- NEW.  Internal Bluestein
  chirp-Z helper with `_bluestein_2d` primitive and
  `_bluestein_centred_2d` wrapper.  Reusable for future MFT-based
  work in `analysis/` (MTF, phase retrieval).
* `lumenairy/propagators/propagation.py` -- added `apply_fresnel_curvature`,
  `fresnel_propagate_mft`, `fraunhofer_propagate_mft`,
  `angular_spectrum_propagate_mft`.
* `lumenairy/__init__.py` -- exported new functions.
* `validation/propagators/test_propagation.py` -- added 11 new
  validation tests.

### See also

* [Phase Conventions and Inter-Library
  Comparison](Phase-Conventions-and-Inter-Library-Comparison) --
  detailed write-up of the convention work.
* [Validation and Accuracy](Validation-and-Accuracy) -- includes the
  inter-library cross-validation section with all the figures.
* [`OPDPy_Lumenairy_Crosscheck/`](https://github.com/travaj24/LumenAiry/tree/main/OPDPy_Lumenairy_Crosscheck)
  -- the cross-validation scripts and figures (one-shot, not in CI).

---

## What's new in 3.5.6

CI hotfix + 14 audit-driven performance / accuracy improvements.

[← back to Home](Home) · [3.5.5 release notes](What%27s-New-in-3.5.5)

### CI hotfix (the headline bug)

3.5.5 didn't reach PyPI cleanly: the ``lenses.py`` split forgot to
carry over ``from typing import Tuple, ...``, causing
``NameError: name 'Tuple' is not defined`` at import on Linux/3.11-3.13.
The local Python 3.14 dev env hid the issue via lazy annotation
evaluation.  3.5.6 ships the missing import.

### The big one: `trace_jax_with_params`

The audit's #1 unrealized speedup: making `trace_jax` accept JAX-array
prescription parameters so `jax.grad` can flow through radii / conics /
aspheric coefficients / thicknesses.  3.5.5 partially addressed this
via `make_lg_aberration_merit_jax` (only differentiable in
sampling-box / wavelength).  3.5.6 closes the gap.

```python
import jax
jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp
import lumenairy as la
from lumenairy.raytrace.jax_trace import (
    make_jax_ray_state, trace_jax_with_params)

# Build a prescription as usual.
presc = la.make_singlet(R1=20e-3, R2=float('inf'), d=2e-3,
                         glass='N-BK7', aperture=4e-3)

# Define a loss in terms of differentiable surface params.
def loss(R1):
    radii = jnp.array([R1, float('inf')])
    state = make_jax_ray_state(
        x=jnp.array([0.5e-3]), y=jnp.zeros(1), z=jnp.zeros(1),
        L=jnp.zeros(1), M=jnp.zeros(1), N=jnp.ones(1))
    out = trace_jax_with_params(state, presc, 633e-9, radii=radii)
    return out.opd.sum()

# jax.grad through R1.  Matches FD to 1e-5 rel.
g = jax.grad(loss)(jnp.float64(20e-3))
```

Verified against finite differences:
* `trace_jax_with_params` with default kwargs reproduces `trace_jax`
  to floating-point roundoff (x diff < 1e-12 m, OPD diff < 1e-15 m).
* `jax.grad` w.r.t. R1 matches FD to 1e-5 relative (single-FD-step
  precision floor).

Implementation: a new always-Newton intersection path that handles
flat / spherical / conic / aspheric uniformly via `jnp.where`
branches.  Cost on the non-aspheric path is ~10% (one extra Newton
iteration); the spherical guess is exact for non-aspheric so Newton
converges in 1 step.  Aspheric **powers** stay compile-time-static
(they're integers); only the **coefficients** are differentiable.

### Other items shipped

| # | Item | Result |
|---|------|--------|
| 2 | Newton iter cap reverted 8 → 12 in `apply_real_lens_traced` | 3.5.5 dropped this based on an audit recommendation; benchmarks showed 0% speedup (active-mask early-exit dominates).  Restoring 12 protects outlier pixels needing 9-12 iters. |
| 3 | Adaptive Newton tolerance + visible warning | When >1% of wave-grid pixels fail to converge, emit `RuntimeWarning` (suppressed by `on_undersample='silent'`).  Previously silent. |
| 4 | Maslov upsample phase fix | Replaced fragile line-by-line `np.unwrap` + zoom with cubic zoom of `cos(phase)` and `sin(phase)` separately.  Eliminates unwrap-induced seams near caustics. |
| 5 | JAX x64 auto-enable | `fit_canonical_polynomials_jax` no longer raises if x64 isn't on -- emits a warning and enables it.  **Raises** precision (was silent 5% coefficient error in float32), never lowers. |
| 6 | `poly_order` auto-bump | New `auto_bump_threshold_waves` kwarg recursively retries at higher order when residual exceeds threshold. |
| 7 | `set_pyfftw_planner('FFTW_MEASURE')` | New API.  ~20% faster FFTs after ~1 s planning cost.  `FFTW_PATIENT` and `FFTW_EXHAUSTIVE` also supported. |
| 8-9 | Vectorised Vandermonde + `_evaluate_polynomial_4d` | Removes per-basis-term Python loops.  3-5x faster on the Maslov integration hot path. |
| 10 | `design_optimize(precision='single')` | New kwarg switches default complex dtype to `np.complex64` for the optimization run.  ~2x FFT throughput, ~2x memory headroom.  Restored on return. |
| 11 | `non_sequential_stray_light` | Wraps `ghost_analysis` + optional BSDF TIS into a single structured stray-light report. |
| 12 | `monte_carlo_tolerancing_linearized` | Per-knob FD sensitivity + per-trial linear superposition.  ~3-6x faster than full MC for typical specs.  Accuracy degrades for large perturbations. |

### Items deferred

* Pre-allocated buffers in merit eval -- modest impact (~5-15%),
  high refactor risk.
* Cached prescription parsing -- empirically 3.3 µs per call,
  already not a bottleneck.
* GPU `apply_real_lens_traced` benchmark -- already plumbed since
  3.2.x; no CUDA available locally to benchmark.

### Backwards compatibility

`__all__` grows from 384 to 391.  No existing API changes.

### What's still on the audit roadmap

* Full non-sequential stray-light pipeline (branching reflected +
  scattered children at every surface, irradiance map at detector).
  3.5.6's `non_sequential_stray_light` is a first-pass estimate.
* Deeper pytest refactor -- each `t_*` as a parametrized pytest
  test, drop the subprocess wrapper.
* NA-aware vector source / objective lens primitive composable in
  `propagate_through_system`.
* Detector ROIC modelling: saturation, blooming, rolling shutter.

---

## What's new in 3.5.5

Performance + structural cleanup release.  Six audit-driven
optimisations + a six-way split of the 5,597-line ``lenses.py`` into
focused modules of 576-2,098 lines each.

[← back to Home](Home) · [3.5.4 release notes](What%27s-New-in-3.5.4)

### Performance

Six audit-flagged levers; what shipped, with measured impact:

#### #1 - JAX adjoint gradient (partial)

New ``lumenairy.make_lg_aberration_merit_jax(prescription, wavelength,
targets, build_args, ...)`` factory wraps the existing ``JaxMeritTerm``
for the LG-aberration case.  Plug into ``CompositeMerit`` and
``design_optimize(jac='auto', ...)`` will use ``jax.grad`` for the
analytic gradient.

```python
def build_args(x):
    return (None, None, None, None, x[0], None)  # only w_s differentiable

merit = la.make_lg_aberration_merit_jax(
    prescription, wavelength=1.31e-6,
    targets={(2, 0): 1.0},
    build_args=build_args,
    field_points=[(0.0, 0.0)],
)
```

**Differentiable inputs supported today:** ``wavelength``,
``source_box_half``, ``pupil_box_half``, ``object_distance``,
``w_s``, ``w_p`` -- anything you map into via ``build_args``.

**NOT yet supported as differentiable inputs:** radii, thicknesses,
conics, aspheric coefficients.  Reason: ``trace_jax`` reads
prescription params as static Python floats.  Making the trace
JAX-array-aware in the prescription is a separate, multi-day
extension on the roadmap.

For Andrew's design 71 work specifically, prescription-parameter
gradients are the use case -- those are still FD until that
extension lands.

#### #2 - Canonical-fit cache across multi-term merits (verified 2.8x)

When a ``CompositeMerit`` has several ``LGAberrationMerit`` terms with
the same ``fit_kwargs`` (typical: one per emitter class -- centre /
edge / corner), the canonical polynomial fit is now built **once per
merit eval and shared** across terms.  Lives in
``EvaluationContext._canonical_fit_cache``; cleared automatically
between merit evals.

Bench: 3-term composite on a moderate singlet, 50 evals each:

| | Time / eval | Speedup |
|---|---:|---:|
| Without cache (3 trace+fits) | 67 ms | 1.0x |
| With cache (1 trace+fit, reused) | 24 ms | **2.8x** |

For the design 71 v5 optimizer (3 LG terms x 1041 evals) this saves
about 50 s on the 124 s run.

#### #3 - GPU FFT for ``apply_real_lens`` (no implementation needed)

``apply_real_lens(use_gpu=True)`` was already wired through the
``xp.*`` polymorphic backbone.  The bug was conceptual: the module
docstring said "currently runs on the CPU only" -- not true since
3.2.x.  Fixed the docstring, plus a lazy-load bug from 3.5.3
(``xp = cp`` when CuPy hadn't been loaded yet).  CuPy users now get
the GPU path with a one-liner.

#### #4 - Persistent worker pool (verified 3x on subsequent calls)

``apply_real_lens_traced`` used ``concurrent.futures.ProcessPoolExecutor``
per call -- on Windows, that's ~5 s spawn overhead per call at
``n_workers=8``.  Now there's a module-level pool that's lazily
created on first parallel-Newton call and reused across subsequent
calls with the same worker count.  Tear-down happens at interpreter
exit, or earlier via ``lumenairy.close_worker_pool()``.

Bench: 5 successive calls at N=2048, n_workers=4:

| Call | Time |
|---:|---:|
| 1st (pool spawn) | 4.4 s |
| 2nd | 1.5 s |
| 3rd | 1.4 s |
| 4th | 1.5 s |
| 5th | 1.5 s |

For tolerancing runs that call ``apply_real_lens_traced`` 100x, this
saves about 5 minutes of cumulative spawn overhead.

#### #5 - Newton iter count adaptation

Default ``_NEWTON_MAX_ITERS`` lowered from 12 -> 8 in
``apply_real_lens_traced``.  Empirically **no-op** (the per-pixel
``active``-mask early-exit already converges most pixels in <8 iters)
but the lower default shaves outlier-pixel worst-case.  Override
via ``apply_real_lens_traced(newton_max_iters=12)``.  OPD agreement
with old default: 0 nm RMS.

#### #6 - Pre-warm FFT plan cache (verified 1.8x first-call)

New ``lumenairy.warmup_fft_plans(shapes, dtype=None, threads=None)``.
Pre-builds pyFFTW plans for given shapes so the first ASM call at
each shape doesn't pay the planning cost in a hot loop.

```python
import lumenairy as la
la.warmup_fft_plans([(2048, 2048)])  # plans built in 1 ms
# subsequent ASM at N=2048: 551 ms (vs 977 ms cold)
```

The bulk of cold-first-call cost is the ASM transfer-function cache,
not the FFT plan -- so the speedup is modest (1.8x), but it's free.

### Structural: ``lenses.py`` split into 6 focused modules

The audit flagged ``lenses.py`` (5,597 lines) as the worst readability
offender in the package.  3.5.5 splits it into focused modules along
natural physics boundaries.  All public names continue to be importable
from ``lumenairy.elements.lenses`` -- the split is transparent.

| File | Lines | Owns |
|---|--:|---|
| ``lenses.py`` | **950** | surface sag, grid-vs-aperture utilities, shared Chebyshev helpers (consumed by both Maslov and asymptotic propagators), re-exports for backwards compat |
| ``_lens_thin.py`` | 576 | ``apply_thin_lens``, ``apply_spherical_lens``, ``apply_aspheric_lens``, ``apply_cylindrical_lens``, ``apply_axicon``, ``apply_grin_lens`` |
| ``_lens_real.py`` | 629 | ``apply_real_lens`` (analytic split-step ASM through glass) |
| ``_lens_traced.py`` | 2,098 | ``apply_real_lens_traced`` + ``_Cheb2DEvaluator`` + Newton inversion + persistent worker pool helpers |
| ``lenses_maslov.py`` | 857 | ``apply_real_lens_maslov`` (phase-space Maslov propagator) |
| ``_lens_jax.py`` | 710 | ``apply_real_lens_traced_jax``, ``apply_real_lens_maslov_jax`` + JAX-traceable Chebyshev fit helpers |

``lenses.py`` is now **83 % smaller** (5,597 -> 950 lines).  The mid-file
``from .. import raytrace as rt`` workaround the audit flagged is gone
-- it lives at the top of ``lenses_maslov.py`` where it belongs.

#### Backwards compatibility

Every existing import continues to work:

```python
# These all still work in 3.5.5
from lumenairy.elements.lenses import apply_real_lens
from lumenairy.elements.lenses import apply_real_lens_traced
from lumenairy.elements.lenses import apply_real_lens_maslov
from lumenairy.elements.lenses import apply_thin_lens
from lumenairy import apply_real_lens_traced  # top-level export, unchanged
```

You only need to know the new modules if you're adding code or
debugging stack traces.  A new ``apply_*`` function should land in
the appropriate ``_lens_*.py`` going forward.

### Backwards compatibility

All existing supported APIs continue to work.  ``__all__`` grows from
380 to 384 (``make_lg_aberration_merit_jax``, ``warmup_fft_plans``,
``close_worker_pool``, plus ``tolerancing_report`` from 3.5.4 that
was already counted).

### What's still on the audit roadmap

- True JAX adjoint through prescription parameters -- needs
  ``trace_jax`` to accept JAX-array radii / conics / asphere
  coefficients.  Multi-day refactor.
- Stray-light pipeline integration (``BSDFModel`` +
  ``enumerate_ghost_paths`` + ``coatings.py`` -> single
  ``non_sequential_stray_light()``).
- Deeper pytest refactor (each ``t_*`` function as a parametrized
  pytest test, not the current subprocess wrapper).
- NA-aware vector source / objective lens primitive.
- Detector ROIC modelling: saturation, blooming, rolling shutter.

---

## What's new in 3.5.4

Audit follow-up release.  Three audit-flagged gaps closed; one
quiet-failure mode in the core propagator now visible.

[← back to Home](Home) · [3.5.3 release notes](What%27s-New-in-3.5.3)

### `caustic_diagnostic` — where do focuses live in this design?

```python
import lumenairy as la
presc = la.make_singlet(R1=20e-3, R2=float('inf'), d=2e-3,
                         glass='N-BK7', aperture=4e-3)
diag = la.caustic_diagnostic(presc, wavelength=1.31e-6,
                              fan_radius=2e-4,
                              n_z_per_gap=64,
                              z_after_last_surface=80e-3)
print(f'caustic z (mm): {[f"{z*1e3:.2f}" for z in diag.caustic_z]}')
print(f'Maslov index = {diag.maslov_index}')
# -> caustic z (mm): ['39.51']    # the BFL of the singlet
# -> Maslov index = 2             # point focus = both eigenvalues cross
```

Surfaces the math already in `apply_real_lens_maslov` to give
designers a quick "show me where caustics live" answer.  Traces a
fan of rays through the prescription, computes the per-z Jacobian
eigenvalues, and reports zero-crossings (caustic locations) plus
the Maslov index that the Maslov-method propagator uses for
``-pi/2``-per-crossing phase corrections.

A companion `plot_caustic_diagnostic(diag)` helper produces a
two-panel matplotlib figure (det J + chief-ray height vs z) with
caustic crossings + surface positions annotated.

Worked examples:
* On-axis collimated singlet -> 1 caustic at the BFL,
  Maslov index = 2 (both eigenvalues cross simultaneously).
* Tilted-input singlet -> 2 caustics at the sagittal + tangential
  foci, Maslov index = 2.
* Flat plate, no power -> 0 caustics, Maslov index = 0.

### `tolerancing_report` — structured reporting for MC runs

```python
stats = la.monte_carlo_tolerancing_jax(...)
print(la.tolerancing_report(stats, format='text'))
```

```
============================================================
Tolerancing Report
============================================================
Trials: 100 (100 valid)

Strehl summary
------------------------------
  mean  = 0.4965
  std   = 0.1889
  P05   = 0.2485
  P50   = 0.4570
  P95   = 0.8244

Yield at threshold
------------------------------
  P(S_peak > 0.50) = 40.0 %
  P(S_peak > 0.70) = 20.0 %
  P(S_peak > 0.80) = 15.0 %
  P(S_peak > 0.90) = 0.0 %
  P(S_peak > 0.95) = 0.0 %
```

Pass `format='dict'` to get a structured dict (yield curve
arrays, sensitivity ranking, summary stats) for further
processing in your own report templates.

Pass `perturbation_spec=` and `trial_perturbations=` to add a
per-knob sensitivity ranking — correlation between each
perturbation magnitude (decenter / tilt / form-error per surface)
and Strehl loss, ranked by importance.

### Pytest entry point

```bash
pip install pytest pytest-xdist
pytest                            # all 25 validation files
pytest -k 'asymptotic'            # filter
pytest -x                         # fail-fast
pytest -n auto                    # parallel via pytest-xdist
pytest --junitxml=results.xml     # CI integration
pytest --cov=lumenairy            # coverage (with pytest-cov)
```

`tests/test_validation_files.py` parametrizes over each of the
25 validation files and runs each as a subprocess.  This is a
thin pytest layer over the existing `validation/_harness.py`
infrastructure — `validation/run_all.py` continues to work
unchanged.  A deeper refactor (each `t_*` function as a
parametrized pytest test) is on a future roadmap.

### Core-path silent-failure fixes in `propagators/propagation.py`

The audit flagged three `except Exception: pass` blocks in
`propagation.py`'s core path.  All three now emit visible
diagnostics:

* pyfftw cache reset failures in `reset_fft_backend` and after a
  per-shape FFT failure now emit `RuntimeWarning` instead of
  swallowing silently.
* The verbose-mode kernel-max print in
  `propagate_rayleigh_sommerfeld` (which can fail under JAX
  tracing) now prints `<unavailable: TraceError>` with the
  exception class name instead of silently producing no output.

The remaining ~169 `except Exception: pass` blocks across the
package are mostly Qt/PySide UI defensive disconnects (125 of
them) where silent fall-through is correct; the non-UI blocks
have been triaged and confirmed defensive.

### Backwards compatibility

`__all__` grows from 377 to 380 (`caustic_diagnostic`,
`plot_caustic_diagnostic`, `CausticDiagnostic`,
`tolerancing_report`).  No existing API changes.

### What's still on the roadmap

* Stray-light pipeline integration (`BSDFModel` +
  `enumerate_ghost_paths` + `coatings.py` into a single
  `non_sequential_stray_light()` entry point).
* Deeper pytest refactor — each `t_*` as a parametrized pytest
  test, dropping the subprocess wrapper.
* NA-aware vector source / objective-lens primitive that fits in
  `propagate_through_system`.
* Detector ROIC modelling: saturation / blooming / rolling
  shutter / temporal integration.

---

## What's new in 3.5.3

Audit-driven cleanup release.  No behaviour changes for any
existing supported call; every change is additive or under-the-hood
performance + correctness.

[← back to Home](Home) · [3.5.2 release notes](What%27s-New-in-3.5.2)

### 3.85x faster import — `import lumenairy` in 0.60 s

3.5.2 took ~2.3 s to import and pulled in 10 heavy optional
dependencies eagerly (jax, jaxlib, cupy, h5py, pyfftw, numexpr,
matplotlib, astropy, refractiveindex, PIL).  3.5.3 lazy-loads
all ten — none of them are loaded until you actually call
something that needs them.

Import-time benchmark (Windows / Python 3.14 / Ryzen):

| Version | Time | Heavy deps loaded |
|---|---:|---:|
| 3.5.2 | 2.31 s | 10 |
| 3.5.3 | 0.60 s | 0 |

Implementation: replaces unguarded `try: import X` blocks in
`backend/array.py`, `backend/scipy.py`, `backend/fft.py`,
`propagators/propagation.py`, `elements/lenses.py`,
`elements/doe.py`, `glass.py`, `analysis/plotting.py`,
`io/storage.py`, and `sources/core.py` with `find_spec` checks
plus per-module `_ensure_*_loaded()` accessors.  The
`JAX_AVAILABLE` / `CUPY_AVAILABLE` / etc. module-level constants
are preserved, so existing code that branches on them needs no
change.

### Canonical propagator argument order

Adds canonical-order entry points so that all four end-to-end
propagators agree on `(E_in, z, wavelength, dx, ...)` matching
`angular_spectrum_propagate`:

```python
import lumenairy as la

# All four propagators, identical leading argument order:
E_asm = la.angular_spectrum_propagate(E, z, wl, dx)
E_hf  = la.propagate_huygens_fresnel_freespace(E, z, wl, dx)
E_gbd = la.propagate_gbd(E, z, wl, dx)             # NEW in 3.5.3
E_hfpi = la.propagate_hfpi(E, z, wl, dx,           # NEW in 3.5.3
    aperture_radius=1e-3, z_aperture_to_output=50e-3, n_paths=1_000_000)
```

The legacy
`propagate_gbd_freespace(E, dx, *, z, wavelength, ...)` and
`propagate_hfpi_freespace_aperture(E, dx, *, z_to_aperture, ...)`
continue to work unchanged; the canonical-order forms are
recommended for new code.

### New: `coupling_efficiency` and `M2`

Two analysis utilities the audit specifically called out as
glaring omissions for an FSO library.

```python
# Fiber / receiver coupling efficiency (mode-overlap integral)
mode = la.create_fiber_mode(N, dx, mode_field_diameter=10e-6,
                             wavelength=1310e-9)
eta = la.coupling_efficiency(E_focal, mode, dx)
# eta in [0, 1]; 1.0 means E_focal is a unit complex multiple of mode.

# Beam-quality factor M^2 (ISO 11146, Wigner-corrected so it is
# invariant under propagation -- single-plane, no z-scan needed)
M2x, M2y = la.M2(E, dx, wavelength=1310e-9)
# Fundamental Gaussian -> (1.0, 1.0) to grid-sampling precision.
# Two-spot beam -> M2x > 1 along spread axis, M2y = 1.
# Curved (non-waist) Gaussian -> still 1.0; M^2 is propagation-invariant.
```

Both have full validation in `test_analysis.py`:
| Test | Verified result |
|---|---|
| coupling_efficiency self-overlap | 1.0 to machine precision |
| coupling_efficiency 2x-wider Gaussian | matches analytic ``(4/5)^2 = 0.64`` |
| coupling_efficiency orthogonal tilt | < 1e-6 |
| M2 fundamental Gaussian | (1.0000, 1.0000) |
| M2 invariant under spherical phase curvature | (1.0012, 1.0012) |
| M2 two-spot beam | (2.99, 1.00) -- M2x>>1, M2y unchanged |

### Library export bug fixes

Two bugs in `export_zemax_zmx` and `export_zemax_lens_data` that
caused round-trip information loss when exporting an
aperture-overridden or aspheric prescription:

* **Per-surface `semi_diameter` is now honoured.** Previously
  every surface in the exported file got the global
  `aperture_diameter / 2`, dropping all aperture-override
  information.  Now per-surface values from the prescription
  dict survive the export.
* **Aspheric coefficients are no longer silently dropped.**
  `export_zemax_zmx` now emits `TYPE EVENASPH` and `PARM`
  rows for surfaces with `aspheric_coeffs`, with proper
  m^(1-power) -> mm^(1-power) unit conversion to match Zemax's
  millimetre conventions.
* `export_zemax_lens_data(..., extra_notes=...)` now correctly
  handles a list-of-strings input (previously a string with
  newlines was iterated one character per output line).

### Four new wiki pages

The audit pointed at four major documentation gaps; all four are
now filled:

* [Huygens-Fresnel Path Integration](Huygens-Fresnel-Path-Integration)
  — when to use HFPI, convergence, three-leg validation case.
* [Gaussian Beamlet Decomposition](Gaussian-Beamlet-Decomposition)
  — when to use GBD, knobs, what GBD is *not* good at.
* [Multi-Huygens-Surface and Patches](Multi-Huygens-Surface-and-Patches)
  — patch-based asymptotic propagation for wide-FOV problems.
* [Validation and Accuracy](Validation-and-Accuracy) — single-page
  index of every quantitative tolerance verified in the suite.

The sidebar now links all four.

### What didn't make it into 3.5.3 (audit-flagged follow-ups)

These are real items that need real time:

* **Pytest migration.**  Validation harness is still
  per-test-file `subprocess.run(...)`.  Each child process pays
  the import cost once, so amortising imports could ~halve the
  ~3-minute total suite time.
* **`except Exception: pass` triage.**  The audit counted 74;
  spot-check finds 178 across the package.  Many are reasonable
  defensive catches (load-time, optional-feature probes), but
  some sit in core paths and need real diagnostic logging.
* **Stray-light pipeline.**  `BSDFModel` /
  `enumerate_ghost_paths` / `coatings.py` exist in isolation; an
  end-to-end non-sequential stray-light run from a single API
  is not yet there.
* **Maslov-index diagnostic surfaced to users.**  The math is in
  `apply_real_lens_maslov_jax` (3.5.2); a "show me where caustics
  live in this design" plot is on the roadmap.

### Backwards compatibility

All existing supported APIs continue to work unchanged.  The new
canonical-order propagator names live alongside the legacy ones;
`__all__` size grows from 373 to 377 (`propagate_gbd`,
`propagate_hfpi`, `coupling_efficiency`, `M2`).

---

## What's new in 3.5.2

Patch release.  Lands the four reserved JAX stubs from 3.5.1
(`apply_real_lens_traced_jax`, `apply_real_lens_maslov_jax`,
`fit_canonical_polynomials_jax`, `monte_carlo_tolerancing_jax`)
as real, validated, `jax.grad`-compatible implementations.

[← back to Home](Home) · [3.5.1 release notes](What%27s-New-in-3.5.1)

### Why this matters

3.5.1 added the public API surface for seven JAX-companion functions
but only filled in three of them; the remaining four raised
`NotImplementedError` and were documented as "reserved for a future
release."  3.5.2 closes that gap.

The four functions cover the path most callers would build: a
JAX-traceable apply-lens (so loss-of-spot at the image plane flows
gradient back through the lens), a JAX canonical-polynomial fit
(so the LG aberration tensor can run end-to-end under `jax.grad`),
the Maslov variant for caustic regions, and a JAX-accelerated
Monte-Carlo tolerancing harness.

### `apply_real_lens_traced_jax`

```python
import jax
jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp
import lumenairy as la

presc = la.make_singlet(R1=20e-3, R2=float('inf'), d=2e-3,
                         glass='N-BK7', aperture=4e-3)
N, dx, wl = 1024, 5e-6, 633e-9
E_in = jnp.ones((N, N), dtype=jnp.complex128)

E_out = la.apply_real_lens_traced_jax(
    E_in, presc, wl, dx, ray_subsample=4, cheb_order=10)
# Differentiable in E_in:
loss = lambda E: jnp.sum(jnp.abs(la.apply_real_lens_traced_jax(
    E, presc, wl, dx, ray_subsample=4)) ** 2)
grad_E = jax.grad(loss, holomorphic=False)(E_in)
```

Pipeline:

1. Launch a coarse grid of collimated rays through the prescription
   via `trace_jax`.
2. Project each ray to the exit-vertex plane (z = 0) using its final
   direction cosine and accumulate the remaining OPL in the exit
   medium.  Reference all OPL values to the on-axis launch.
3. Fit Chebyshev tensor-product polynomials (default total-degree 10,
   66 basis terms) to `(x_out, y_out, OPD)(x_e, y_e)` on the
   entrance-grid samples.
4. For each wave-grid pixel `(X_w, Y_w)`, Newton-invert the entrance
   coordinates that land there: solve
   `(Sx, Sy)(x_e, y_e) = (X_w, Y_w)` via 12 fixed-iteration Newton
   steps in `lax.fori_loop`.
5. Evaluate `OPD = So(x_e, y_e)` at the converged entrance positions
   and apply as a phase screen on `E_in`.

Default amplitude treatment: `E_out = E_in * mask * exp(i k0 OPD)`.
Pass `amplitude='analytic'` for the NumPy reference's diffractive-
amplitude leg via callback (linearised through `jax.custom_jvp`).

Validation: forward output OPD matches NumPy `apply_real_lens_traced`
to ~0.7 nm RMS / 1 nm peak on a moderate singlet; `jax.grad` matches
finite differences to 5e-7 relative.

### `apply_real_lens_maslov_jax`

Same pipeline as the traced version plus a Maslov-index correction
in step 5: walk a 32-step radial ray from origin to each entrance
position and count Jacobian-determinant sign flips along the way,
adding `-π/2` to the phase per crossing.  Extends valid OPD modelling
into caustic / focal-region neighbourhoods.

For a non-caustic geometry (typical refractive lens at the entrance
plane) the Maslov index is zero everywhere and the output equals
`apply_real_lens_traced_jax` exactly.

### `fit_canonical_polynomials_jax`

```python
import jax
jax.config.update('jax_enable_x64', True)

fit = la.fit_canonical_polynomials_jax(
    presc, wavelength=633e-9,
    source_box_half=20e-6, pupil_box_half=0.05,
    n_field=4, n_pupil=8, poly_order=4,
)

# fit.coef_phi / coef_s1x / coef_s1y are JAX arrays.
# eval_phi_xp / eval_s1_xp keep the gradient graph alive into
# downstream JAX paths:
phi = fit.eval_phi_xp(s2x, s2y, v2x, v2y)
res = la.aberration_tensor_lg00_jax(fit, ...)
```

Same API as the NumPy `fit_canonical_polynomials`; the prescription
is treated as a static argument (consistent with `trace_jax`).
**Requires JAX x64** -- single-precision lstsq on the Chebyshev
tensor product gives ~5% coefficient error and NaN gradients, so
the function raises `RuntimeError` if called with x64 disabled.

Validation: coefficients agree with the NumPy fit to 1e-7 relative;
`jax.grad` w.r.t. `source_box_half` matches finite differences to
~5e-3 (lstsq backward through the fit normaliser is the limiting
factor).

### `monte_carlo_tolerancing_jax`

```python
stats = la.monte_carlo_tolerancing_jax(
    prescription, wavelength=633e-9, N=512, dx=5e-6,
    E_source=plane_wave, perturbation_spec=spec,
    focal_length=fl, aperture=ap,
    n_trials=100, seed=0, z_scan_n=21,
    wave_propagator='real_lens_traced_jax',  # or 'real_lens'
)
```

Per-trial structure mirrors `monte_carlo_tolerancing`: draw
perturbations, perturb the prescription, propagate the wave leg,
through-focus scan, peak Strehl.  The trial loop stays in NumPy
(`apply_perturbations` mutates a Python prescription dict and
cannot be `vmap`'d), but the wave-leg propagation runs through
either `apply_real_lens_traced_jax` or NumPy `apply_real_lens`,
and the through-focus scan uses the fused JAX `through_focus_scan_jax`.

Validation: same Strehl distribution as the NumPy reference on the
same RNG seed (verified to 1e-3 max difference); ~25 % faster on
the validation case (5 trials, 11-point z-scan, N=256) thanks to
the fused per-z propagation.  Larger speedups on GPU and on bigger
z-scans / grids.

### Backwards compatibility

- Every behaviour change is "stub now works."  No NumPy function
  changed signature or return type.
- `__all__` size unchanged at 373; same entries as 3.5.1.
- All 25 validation files remain green.

---

## What's new in 3.5.1

Patch release.  Adds JAX-companion functions across `analysis`,
`system`, and `propagators`.  Every addition is **opt-in** via the
`_jax` suffix; no existing function behaviour changes.

[← back to Home](Home) · [3.5.0 release notes](What%27s-New-in-3.5.0)

### Headline addition: JAX-IFT envelope-stationary solver

`lumenairy.solve_envelope_stationary_jax_ift(fit, s2, source_point, w_s, w_p, v2_centre, n_iter=15)`

JAX-grad-friendly Newton solver with backward computed by the
**implicit function theorem** (`jax.custom_vjp`) instead of unrolled
autograd through the iteration loop.

Forward: 15-iteration Gauss-Newton in `jax.lax.fori_loop`.
Backward: a single 2x2 linear solve `[∂F/∂v]ᵀ λ = grad_v`, then
`−λᵀ ∂F/∂θ` for each differentiable input.  The gradient is exact
at the converged fixed point regardless of `n_iter`.

```python
import lumenairy as la
import jax

v_star = la.solve_envelope_stationary_jax_ift(
    fit, (s2x, s2y), (src_x, src_y),
    w_s=20e-6, w_p=0.02, v2_centre=(0, 0),
)
# Differentiable in s2, source_point, w_s, w_p, v2_centre.
grad_fn = jax.grad(lambda src_x: my_loss(la.solve_envelope_stationary_jax_ift(...)))
```

Validation (test_asymptotic.py): forward matches NumPy to 4.6e-12;
backward IFT matches finite differences to rel < 1e-3 (single-precision
float32 JAX floor).

### Additive JAX paths (real implementations)

| Function | Purpose | Notes |
|---|---|---|
| `through_focus_scan_jax` | JAX-batched z-scan | Same return contract as `through_focus_scan`.  GPU runtime can be 5-15x lower; CPU runtime is comparable to pyFFTW. |
| `gerchberg_saxton_jax` | JAX-jit'd GS iteration | `jax.lax.fori_loop` |
| `error_reduction_jax` | JAX-jit'd ER iteration | `jax.lax.fori_loop` |
| `hybrid_input_output_jax` | JAX-jit'd HIO iteration | `jax.lax.fori_loop` |
| `propagate_through_system_jax` | Element-by-element walk with JAX dispatch | Falls back to NumPy at element boundaries for unsupported element types. |

### Reserved stubs (raise `NotImplementedError`)

These document the planned interface and point users to the NumPy
version that's already complete:

- `fit_canonical_polynomials_jax`
- `apply_real_lens_traced_jax`
- `apply_real_lens_maslov_jax`
- `monte_carlo_tolerancing_jax`

Each is a real entry in `__all__` so type checkers / IDEs see them,
but calling raises a clear error pointing to the NumPy companion.

### Backwards compatibility

- Every added function is opt-in via the `_jax` suffix.
- No NumPy function changed behaviour, signature, or return type.
- `__all__` grew from 358 → 373; no entries were removed.
- All 25 validation files remain green.

---

## What's new in 3.5.0

Major release covering three sessions of feature work and API
harmonization.  Every new feature is **opt-in** -- existing code keeps
working unchanged.  See the [CHANGELOG][changelog] for the complete
file-by-file diff.

[changelog]: https://github.com/travaj24/LumenAiry/blob/main/CHANGELOG.md

---

### At a glance

| Feature | One-line summary |
|---------|------------------|
| `Source` class | Bundles `(E, dx, wavelength, source_point, name)` with chainable `.propagate(...)`. |
| `MhsPipeline.from_prescription(...)` | One-call ASM -> lens -> ASM chain builder. |
| `aberration_summary(...)` | Seidel + EFL/BFL + LG aberration tensor in one call. |
| `JaxMeritTerm + jac='auto'` | Analytic JAX gradients flow into SciPy. |
| `wave_propagator='gbd'\|'hf'\|'hfpi'\|'asymptotic'` | Drive `design_optimize` with any modern propagator. |
| `WAVE_PROPAGATOR_REGISTRY` | Plug in custom wave-leg propagators. |
| `PropagationResult` | Opt-in unified return type for `propagate()` + MHS + system. |
| `replay_run(filepath, ...)` | Read back stored runs into a `PropagationResult`. |
| Smarter `propagate(method='auto')` | Inspects asphericity / DOEs / apertures + accuracy hint. |
| `trace_jax` aspheric / aperture / DOE | Newton intersect + alive mask + grating kicks, fully JAX-grad. |
| LG aberration tensor on JAX | `aberration_tensor_lg00_jax`, `propagate_modal_asymptotic_lg00_jax`. |
| 10-tier `__all__` | 358-entry public API regrouped by user journey. |
| `examples/` directory | Five end-to-end runnable scripts. |

---

### Source object

`lumenairy.Source` bundles a complex field with everything a
propagator needs.  Chainable:

```python
import lumenairy as la

src = la.Source.gaussian(w0=200e-6, N=256, dx=4e-6, wavelength=1.31e-6)
out = src.propagate(method='asm', z=10e-3)
final = out.propagate(method='gbd', prescription=presc)
```

Class-method factories:

- `Source.gaussian(w0, N, dx, wavelength, ...)`
- `Source.plane_wave(N, dx, wavelength, angle_x=, angle_y=, ...)`
- `Source.point_source(N, dx, wavelength, x0=, y0=, z0=, ...)`
- `Source.top_hat(diameter, N, dx, wavelength, ...)`
- `Source.fiber_mode(mode_field_diameter, N, dx, wavelength, ...)`

The wavelength and source_point are inherited automatically;
`.name` is extended with `->{method}` for trace-ability.

---

### MhsPipeline.from_prescription

The Multiple Huygens Surface framework gets a one-call builder for
the most common pattern:

```python
pipe = la.MhsPipeline.from_prescription(
    prescription=presc,
    wavelength=633e-9, dx=10e-6, Ny=64, Nx=64,
    pre_distance=5e-3, post_distance=5e-3,
    method='gbd',           # lens propagator
)
final = pipe.run(E_in)      # runs ASM -> GBD-prescription -> ASM
```

With storage hooks:

```python
final = pipe.run(
    E_in,
    checkpoint=lambda idx, surf, field: print(idx, surf.label),
    store='runs/today.zarr',
    label_prefix='exp01',
)

# Read it back later:
result = la.replay_run('runs/today.zarr', label_prefix='exp01',
                        wavelength=633e-9)
print(result.labels())
```

---

### JAX-differentiable optimization

`JaxMeritTerm` wraps a JAX-traceable callable.  Two modes:

```python
import jax.numpy as jnp

# Mode 1: forward-only -- SciPy uses FD gradient.
term = la.JaxMeritTerm(fn=lambda ctx: jnp.array(ctx.strehl_best))

# Mode 2: differentiable in x -- analytic JAX gradient flows
# into SciPy via jac='auto'.
term = la.JaxMeritTerm(
    fn=lambda R: jnp.abs((R - 30e-3) * 1e3),
    build_args=lambda x: (x[0],),
    real_part=True,
)

res = la.design_optimize(
    parameterization=param, merit_terms=[term],
    jac='auto',  # picks up the JaxMeritTerm gradients automatically
    ...
)
```

When `build_args` is provided, `gradient_at_x(x)` returns a NumPy
array via `jax.grad`.

---

### Wave-propagator registry

`design_optimize` now picks the wave-leg propagator from a string
hint:

```python
res = la.design_optimize(
    parameterization=param, merit_terms=merits,
    wave_propagator='gbd',  # or 'hf', 'hfpi', 'asymptotic', 'real_lens'
    ...
)
```

Custom propagators register at runtime:

```python
def my_propagator(E0, pres, *, wavelength, dx, N, wp_kwargs, opts):
    # ... return E_exit ...
    return E_out

la.register_wave_propagator('my_method', my_propagator)
res = la.design_optimize(..., wave_propagator='my_method')
```

---

### PropagationResult

Opt-in unified return type.  The default return shape of every
propagator is **unchanged** (zero-overhead fast loops still work);
pass `return_result=True` to get the structured container:

```python
result = la.propagate(E_in, z=1e-3, wavelength=lam, dx=dx,
                       method='asm', return_result=True)
print(result)  # PropagationResult(shape=(...), dx=..., method='asm', ...)
print(result.field.shape)
print(result.metadata)

# Tuple-unpack as a drop-in for the legacy
# `(E_out, intermediates)` return shape:
field, intermediates = result

# np.asarray() falls through to the field:
np.fft.fft2(result)  # works -- same as np.fft.fft2(result.field)
```

Available on:

- `la.propagate(..., return_result=True)`
- `MhsPipeline.run(..., return_result=True, wavelength=lam)`
- `propagate_through_system(..., return_result=True)`
- `aberration_summary(..., differentiable=True)` returns a JAX
  result wrapping `JaxAberrationTensorResult`

---

### Smarter `method='auto'`

The dispatcher now inspects the prescription:

| Condition | Selected method |
|-----------|-----------------|
| Has DOE / grating events | `'hfpi'` |
| Has aspheric coefficients (accuracy in 'balanced'/'accurate') | `'gbd'` |
| Has hard apertures + accuracy='accurate' | `'hf'` |
| Otherwise (with prescription) | `'maslov'` |
| No prescription, far-field (N_F < 0.1) | `'fraunhofer'` |
| No prescription, near-field | `'asm'` |

New `accuracy` hint:

```python
out = la.propagate(E_in, dx=dx, wavelength=lam, prescription=presc,
                    method='auto', accuracy='accurate')
```

---

### JAX-traceable ray trace extensions

`trace_jax` now handles aspheric surfaces (Newton via
`jax.lax.fori_loop`), aperture clipping (alive mask), and DOE order
kicks:

```python
from lumenairy.raytrace.jax_trace import make_jax_ray_state, trace_jax
state = make_jax_ray_state(...)
out = trace_jax(state, prescription, wavelength=633e-9,
                 surface_diffraction={3: (1, 0, 2e-6, float('inf'))})
# `jax.grad` works through the entire trace.
```

Bidirectional bundle conversion:

```python
js = rb.to_jax_state()                           # method
js = la.raybundle_to_jax_state(rb)               # function
rb2 = la.jax_state_to_raybundle(js, wavelength=633e-9)
```

---

### Examples

Five end-to-end runnable scripts in
[`examples/`](https://github.com/travaj24/LumenAiry/tree/main/examples):

1. `01_basic_propagation.py` -- Source + free-space + thin lens
2. `02_design_optimization.py` -- design_optimize with FocalLength + Strehl
3. `03_high_fidelity_wave.py` -- compare real_lens / GBD / HF
4. `04_jax_differentiable.py` -- JaxMeritTerm + jac='auto'
5. `05_mhs_pipeline_with_replay.py` -- MHS chain + checkpoint logging + replay

---

### Backwards compatibility

Every entry point I touched adds new keyword-only parameters with
sensible defaults.  Existing code keeps working unchanged:

- `propagate()` returns the bare ndarray by default; `return_result=True`
  is opt-in.
- `MhsPipeline.run()` returns its legacy list-of-tuples or bare
  ndarray; `return_result=True` is opt-in.
- `propagate_through_system()` returns `(E_out, intermediates)`;
  `return_result=True` is opt-in.
- `aberration_summary()` returns the NumPy `AberrationTensorResult`;
  `differentiable=True` is opt-in.
- `design_optimize(jac='auto')` falls back to plain FD when no
  `JaxMeritTerm` carries `build_args`.
- The wave-propagator registry preserves the exact behaviour of the
  legacy if/elif chain.
- `__all__` was reorganized but **no entries were removed**.

---
