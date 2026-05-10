# What's New in 3.5.8

H-cache standardisation across the rest of the propagator family.
The same `_h_cache_lookup` pattern that already speeds up
`angular_spectrum_propagate` is now applied to Rayleigh-Sommerfeld,
tilted ASM, scalable ASM (SAS), and ASM-MFT, plus a Matsushima-style
`bandlimit` kwarg on RS and an `'rs'` short alias in the
`apply_real_lens` dispatcher.

[← back to Home](Home) · [3.5.7 release notes](What%27s-New-in-3.5.7)

## TL;DR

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

## Why the cache pattern, and why now?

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

## Rayleigh-Sommerfeld changes

### H-cache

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

### `bandlimit=False` kwarg (default off)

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

### `target_cdtype` standardisation

Previously the RS path always upcast to complex128 regardless of
input precision.  Now it infers from `E_in.dtype` and falls back to
`DEFAULT_COMPLEX_DTYPE` for non-complex input, matching the rest of
the library.

### `'rs'` short alias

`apply_real_lens` and `apply_real_lens_traced` accept
`wave_propagator='rs'` as a short alias for `'rayleigh_sommerfeld'`.
The dispatcher also now forwards the function's `bandlimit` kwarg
into the RS path so users who deliberately enable bandlimit get the
same treatment in the in-glass propagation step that they get on the
ASM path.

## Tilted ASM cache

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

## Scalable-ASM (SAS) kernel-bundle cache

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

## ASM-MFT cache: separating input H from per-call Bluestein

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

## Internals: `_entry_bytes`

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

## Validation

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

## Backwards compatibility

- No public API additions or removals (`__all__` unchanged).
- No existing public API behaviour changes.
- `bandlimit=False` is the default on RS, preserving prior numeric
  output exactly.

## Install

```
pip install -U lumenairy==3.5.8
```
