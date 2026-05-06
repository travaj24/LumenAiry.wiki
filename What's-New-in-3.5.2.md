# What's new in 3.5.2

Patch release.  Lands the four reserved JAX stubs from 3.5.1
(`apply_real_lens_traced_jax`, `apply_real_lens_maslov_jax`,
`fit_canonical_polynomials_jax`, `monte_carlo_tolerancing_jax`)
as real, validated, `jax.grad`-compatible implementations.

[← back to Home](Home) · [3.5.1 release notes](What%27s-New-in-3.5.1)

## Why this matters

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

## `apply_real_lens_traced_jax`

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

## `apply_real_lens_maslov_jax`

Same pipeline as the traced version plus a Maslov-index correction
in step 5: walk a 32-step radial ray from origin to each entrance
position and count Jacobian-determinant sign flips along the way,
adding `-π/2` to the phase per crossing.  Extends valid OPD modelling
into caustic / focal-region neighbourhoods.

For a non-caustic geometry (typical refractive lens at the entrance
plane) the Maslov index is zero everywhere and the output equals
`apply_real_lens_traced_jax` exactly.

## `fit_canonical_polynomials_jax`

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

## `monte_carlo_tolerancing_jax`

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

## Backwards compatibility

- Every behaviour change is "stub now works."  No NumPy function
  changed signature or return type.
- `__all__` size unchanged at 373; same entries as 3.5.1.
- All 25 validation files remain green.
