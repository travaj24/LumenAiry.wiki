# What's new in 3.5.1

Patch release.  Adds JAX-companion functions across `analysis`,
`system`, and `propagators`.  Every addition is **opt-in** via the
`_jax` suffix; no existing function behaviour changes.

[← back to Home](Home) · [3.5.0 release notes](What%27s-New-in-3.5.0)

## Headline addition: JAX-IFT envelope-stationary solver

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

## Additive JAX paths (real implementations)

| Function | Purpose | Notes |
|---|---|---|
| `through_focus_scan_jax` | JAX-batched z-scan | Same return contract as `through_focus_scan`.  GPU runtime can be 5-15x lower; CPU runtime is comparable to pyFFTW. |
| `gerchberg_saxton_jax` | JAX-jit'd GS iteration | `jax.lax.fori_loop` |
| `error_reduction_jax` | JAX-jit'd ER iteration | `jax.lax.fori_loop` |
| `hybrid_input_output_jax` | JAX-jit'd HIO iteration | `jax.lax.fori_loop` |
| `propagate_through_system_jax` | Element-by-element walk with JAX dispatch | Falls back to NumPy at element boundaries for unsupported element types. |

## Reserved stubs (raise `NotImplementedError`)

These document the planned interface and point users to the NumPy
version that's already complete:

- `fit_canonical_polynomials_jax`
- `apply_real_lens_traced_jax`
- `apply_real_lens_maslov_jax`
- `monte_carlo_tolerancing_jax`

Each is a real entry in `__all__` so type checkers / IDEs see them,
but calling raises a clear error pointing to the NumPy companion.

## Backwards compatibility

- Every added function is opt-in via the `_jax` suffix.
- No NumPy function changed behaviour, signature, or return type.
- `__all__` grew from 358 → 373; no entries were removed.
- All 25 validation files remain green.
