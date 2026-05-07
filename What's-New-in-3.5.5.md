# What's new in 3.5.5

Performance + structural cleanup release.  Six audit-driven
optimisations + a six-way split of the 5,597-line ``lenses.py`` into
focused modules of 576-2,098 lines each.

[← back to Home](Home) · [3.5.4 release notes](What%27s-New-in-3.5.4)

## Performance

Six audit-flagged levers; what shipped, with measured impact:

### #1 - JAX adjoint gradient (partial)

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

### #2 - Canonical-fit cache across multi-term merits (verified 2.8x)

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

### #3 - GPU FFT for ``apply_real_lens`` (no implementation needed)

``apply_real_lens(use_gpu=True)`` was already wired through the
``xp.*`` polymorphic backbone.  The bug was conceptual: the module
docstring said "currently runs on the CPU only" -- not true since
3.2.x.  Fixed the docstring, plus a lazy-load bug from 3.5.3
(``xp = cp`` when CuPy hadn't been loaded yet).  CuPy users now get
the GPU path with a one-liner.

### #4 - Persistent worker pool (verified 3x on subsequent calls)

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

### #5 - Newton iter count adaptation

Default ``_NEWTON_MAX_ITERS`` lowered from 12 -> 8 in
``apply_real_lens_traced``.  Empirically **no-op** (the per-pixel
``active``-mask early-exit already converges most pixels in <8 iters)
but the lower default shaves outlier-pixel worst-case.  Override
via ``apply_real_lens_traced(newton_max_iters=12)``.  OPD agreement
with old default: 0 nm RMS.

### #6 - Pre-warm FFT plan cache (verified 1.8x first-call)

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

## Structural: ``lenses.py`` split into 6 focused modules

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

### Backwards compatibility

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

## Backwards compatibility

All existing supported APIs continue to work.  ``__all__`` grows from
380 to 384 (``make_lg_aberration_merit_jax``, ``warmup_fft_plans``,
``close_worker_pool``, plus ``tolerancing_report`` from 3.5.4 that
was already counted).

## What's still on the audit roadmap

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
