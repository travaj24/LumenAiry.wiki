# What's new in 3.5.3

Audit-driven cleanup release.  No behaviour changes for any
existing supported call; every change is additive or under-the-hood
performance + correctness.

[← back to Home](Home) · [3.5.2 release notes](What%27s-New-in-3.5.2)

## 3.85x faster import — `import lumenairy` in 0.60 s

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

## Canonical propagator argument order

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

## New: `coupling_efficiency` and `M2`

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

## Library export bug fixes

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

## Four new wiki pages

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

## What didn't make it into 3.5.3 (audit-flagged follow-ups)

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

## Backwards compatibility

All existing supported APIs continue to work unchanged.  The new
canonical-order propagator names live alongside the legacy ones;
`__all__` size grows from 373 to 377 (`propagate_gbd`,
`propagate_hfpi`, `coupling_efficiency`, `M2`).
