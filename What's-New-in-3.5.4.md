# What's new in 3.5.4

Audit follow-up release.  Three audit-flagged gaps closed; one
quiet-failure mode in the core propagator now visible.

[← back to Home](Home) · [3.5.3 release notes](What%27s-New-in-3.5.3)

## `caustic_diagnostic` — where do focuses live in this design?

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

## `tolerancing_report` — structured reporting for MC runs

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

## Pytest entry point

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

## Core-path silent-failure fixes in `propagators/propagation.py`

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

## Backwards compatibility

`__all__` grows from 377 to 380 (`caustic_diagnostic`,
`plot_caustic_diagnostic`, `CausticDiagnostic`,
`tolerancing_report`).  No existing API changes.

## What's still on the roadmap

* Stray-light pipeline integration (`BSDFModel` +
  `enumerate_ghost_paths` + `coatings.py` into a single
  `non_sequential_stray_light()` entry point).
* Deeper pytest refactor — each `t_*` as a parametrized pytest
  test, dropping the subprocess wrapper.
* NA-aware vector source / objective-lens primitive that fits in
  `propagate_through_system`.
* Detector ROIC modelling: saturation / blooming / rolling
  shutter / temporal integration.
