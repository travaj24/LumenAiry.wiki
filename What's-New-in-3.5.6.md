# What's new in 3.5.6

CI hotfix + 14 audit-driven performance / accuracy improvements.

[← back to Home](Home) · [3.5.5 release notes](What%27s-New-in-3.5.5)

## CI hotfix (the headline bug)

3.5.5 didn't reach PyPI cleanly: the ``lenses.py`` split forgot to
carry over ``from typing import Tuple, ...``, causing
``NameError: name 'Tuple' is not defined`` at import on Linux/3.11-3.13.
The local Python 3.14 dev env hid the issue via lazy annotation
evaluation.  3.5.6 ships the missing import.

## The big one: `trace_jax_with_params`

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

## Other items shipped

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

## Items deferred

* Pre-allocated buffers in merit eval -- modest impact (~5-15%),
  high refactor risk.
* Cached prescription parsing -- empirically 3.3 µs per call,
  already not a bottleneck.
* GPU `apply_real_lens_traced` benchmark -- already plumbed since
  3.2.x; no CUDA available locally to benchmark.

## Backwards compatibility

`__all__` grows from 384 to 391.  No existing API changes.

## What's still on the audit roadmap

* Full non-sequential stray-light pipeline (branching reflected +
  scattered children at every surface, irradiance map at detector).
  3.5.6's `non_sequential_stray_light` is a first-pass estimate.
* Deeper pytest refactor -- each `t_*` as a parametrized pytest
  test, drop the subprocess wrapper.
* NA-aware vector source / objective lens primitive composable in
  `propagate_through_system`.
* Detector ROIC modelling: saturation, blooming, rolling shutter.
