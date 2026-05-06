# What's new in 3.5.0

Major release covering three sessions of feature work and API
harmonization.  Every new feature is **opt-in** -- existing code keeps
working unchanged.  See the [CHANGELOG][changelog] for the complete
file-by-file diff.

[changelog]: https://github.com/travaj24/LumenAiry/blob/main/CHANGELOG.md

---

## At a glance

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

## Source object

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

## MhsPipeline.from_prescription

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

## JAX-differentiable optimization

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

## Wave-propagator registry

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

## PropagationResult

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

## Smarter `method='auto'`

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

## JAX-traceable ray trace extensions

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

## Examples

Five end-to-end runnable scripts in
[`examples/`](https://github.com/travaj24/LumenAiry/tree/main/examples):

1. `01_basic_propagation.py` -- Source + free-space + thin lens
2. `02_design_optimization.py` -- design_optimize with FocalLength + Strehl
3. `03_high_fidelity_wave.py` -- compare real_lens / GBD / HF
4. `04_jax_differentiable.py` -- JaxMeritTerm + jac='auto'
5. `05_mhs_pipeline_with_replay.py` -- MHS chain + checkpoint logging + replay

---

## Backwards compatibility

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
