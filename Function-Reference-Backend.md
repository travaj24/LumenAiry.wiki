# Function Reference — Backend

The `lumenairy.backend` module is the **numerical-backend
dispatch layer** that lets every other module run transparently
on NumPy (default), CuPy (NVIDIA CUDA or AMD ROCm GPU), or JAX
(autodiff + CPU/GPU/TPU) — without per-function
`if isinstance(...)` branches.  Most users never touch it
directly, but power users writing custom propagators, optimization
loss functions, or JIT-able helpers need it.

> **GPU vendor support.**  CuPy ships separate wheels for NVIDIA
> (`cupy-cuda12x`, `cupy-cuda11x`) and AMD (`cupy-rocm-6-1`,
> `cupy-rocm-5-0`); both expose the same `cupy` namespace, so the
> dispatch logic in this module is vendor-agnostic — any function
> with `use_gpu=True` works identically on either platform.  See
> [Installation → GPU setup](Installation#gpu-setup) for the
> wheel matrix.  Intel oneAPI / SYCL backends are not yet
> available because CuPy does not ship an oneAPI wheel; the
> CPU path is the fallback on that hardware.

[← back to Function Reference](Function-Reference)

## Quick chooser

| You want… | Use |
|---|---|
| Detect what backend an array uses | [`backend_name`](#backend_name) / [`is_numpy_array`](#array-type-checks) / [`is_cupy_array`](#array-type-checks) / [`is_jax_array`](#array-type-checks) |
| Get the right `xp` (numpy / cupy / jax.numpy) module for an array | [`array_namespace`](#array_namespace) |
| Convert a CuPy / JAX array to a NumPy array on host | [`to_numpy`](#to_numpy) |
| Move a NumPy array onto a specific backend | [`to_backend`](#to_backend) |
| Check whether CuPy / JAX are importable | `CUPY_AVAILABLE`, `JAX_AVAILABLE` |
| Backend-aware FFT (pyFFTW → scipy.fft → numpy.fft, plus CuPy / JAX short-circuits) | [`fft2`](#fft-helpers) / [`ifft2`](#fft-helpers) / [`fft`](#fft-helpers) / [`ifft`](#fft-helpers) |
| Backend-aware RNG | [`RandomState`](#randomstate) |
| Backend-aware `scipy.special` / `scipy.linalg` | `lumenairy.backend.scipy.*` |

---

## Array dispatch

### `array_namespace`

```python
array_namespace(*arrays) -> module
```

Return the array-API namespace (`numpy`, `cupy`, or `jax.numpy`)
appropriate for the input(s).  Raises if the inputs mix
backends.  Use this in your own functions to write backend-
agnostic code:

```python
from lumenairy.backend import array_namespace
def my_op(x):
    xp = array_namespace(x)
    return xp.sin(x) ** 2 + xp.cos(x) ** 2
```

The function works on every Lumenairy backend without per-type
branching.

### Array-type checks

```python
is_numpy_array(x) -> bool
is_cupy_array(x)  -> bool
is_jax_array(x)   -> bool
```

Predicate helpers used internally for dispatch.  Cheap and safe
to call repeatedly (cached after the first check per type).

### `backend_name`

```python
backend_name(x) -> str   # 'numpy' | 'cupy' | 'jax'
```

Single-string form of the type checks.  Useful in log messages
or for branching on the backend identifier.

### `to_numpy`

```python
to_numpy(x) -> ndarray   # always numpy
```

Bring an array back to host memory as a NumPy array.  Idempotent
on NumPy arrays.  For CuPy: triggers a device→host transfer.
For JAX: calls `np.asarray(jax.device_get(x))`.

> **Blocking.**  `to_numpy` synchronises the device queue before
> returning — equivalent to `cp.cuda.Stream.null.synchronize()` on
> CuPy and `jax.block_until_ready` on JAX.  Calling it inside a
> tight loop turns asynchronous GPU work into a serial
> host-controlled pipeline; keep arrays on-device until you
> actually need a value on the host (e.g. for `print`, for a
> matplotlib plot, or to save to disk).

### `to_backend`

```python
to_backend(x, backend: str) -> array
```

Move an array TO a specific backend.  `backend` is one of
`'numpy'`, `'cupy'`, `'jax'`.  Useful at function entry points
to coerce user input to the backend you're set up for.

> **Device placement.**  For `'cupy'` the array lands on the
> currently-active CUDA device (controlled by
> `cp.cuda.Device(i)` context or `CUDA_VISIBLE_DEVICES`).  For
> `'jax'` the array lands on the default device — usually
> `jax.devices()[0]` — and inherits the platform JAX was
> configured for (`JAX_PLATFORM_NAME=cuda` / `cpu` / `tpu`).
> `to_backend` does not currently expose a `device=` argument;
> if you need explicit device control, call
> `cupy.asarray(x, device=cp.cuda.Device(i))` or
> `jax.device_put(x, device=jax.devices('gpu')[i])` directly and
> let `array_namespace` pick up the result.

### Availability flags

```python
CUPY_AVAILABLE: bool   # True if `import cupy` succeeded
JAX_AVAILABLE:  bool   # True if `import jax` succeeded
```

Module-level constants set once at import time.  Use these
to short-circuit code paths instead of try/except per call.

> **`CUPY_AVAILABLE = True` only means `import cupy` worked, not
> that a usable GPU is reachable.**  CuPy on a node with no CUDA
> runtime, or a driver/toolkit mismatch, can still import yet
> raise `CUDARuntimeError` on the first kernel launch.  Confirm
> with `cupy.show_config()` and a one-shot
> `cupy.zeros(1).sum()` smoke test at app startup if your code
> path is mission-critical.

---

## FFT helpers

```python
fft2(x, **kwargs)            -> array
ifft2(x, **kwargs)           -> array
fft(x, axis=-1, **kwargs)    -> array
ifft(x, axis=-1, **kwargs)   -> array
fftshift(x, axes=None)       -> array
ifftshift(x, axes=None)      -> array
fftfreq(n, d=1.0, xp=None)   -> array
fft_backend_for(x) -> str
```

Single-call FFT helpers that dispatch to the fastest available
backend:

1. For CuPy or JAX arrays — uses their native FFT.
2. For NumPy arrays — prefers `pyfftw` if installed and the
   plan-cache is warm, falls back to `scipy.fft`, finally
   `numpy.fft`.

`fft_backend_for(x)` returns the string that *would* be used
without actually performing the FFT — useful for diagnostic
logging.

> **`**kwargs` semantics.**  The keyword arguments are forwarded
> verbatim to the backend's own FFT call.  In practice the only
> portable kwarg is `norm` (`'backward'` / `'ortho'` / `'forward'`,
> default `'backward'` matches NumPy/SciPy convention).  Backend-
> specific options leak through but are not portable: `pyfftw`
> accepts `threads`, `planner_effort`, `overwrite_input`;
> `scipy.fft` accepts `workers`; CuPy accepts `plan`; JAX ignores
> unknown kwargs.  If you care about portability, restrict
> yourself to `norm` and configure the rest globally via
> `set_pyfftw_planner` / `set_fft_threads` in
> [[Function-Reference-Memory]].  `fft`/`ifft` (1-D variants) take
> an explicit `axis=-1` to match `numpy.fft.fft`; `fft2`/`ifft2`
> always transform the last two axes (no `axes=` kwarg in the
> shim) — call the underlying `xp.fft.fftn` directly if you need
> to transform a non-trailing axis pair.

For controlling the pyFFTW planner (`FFTW_ESTIMATE` /
`FFTW_MEASURE` / etc.), pre-warming FFT plans for known shapes,
overriding the FFT thread count, and the RAM-budgeting helpers
that drive batch-size selection (`set_max_ram`, `estimate_op_memory`,
`pick_batch_size`, ...), see [[Function-Reference-Memory]].

---

## RandomState

```python
class RandomState:
    def __init__(self, seed: int | None = None, backend: str = 'numpy'): ...
    def normal(self, size=None, loc=0.0, scale=1.0): ...
    def uniform(self, low=0.0, high=1.0, size=None): ...
    # ... matches numpy.random.RandomState surface
```

Thin wrapper providing the **same API as `numpy.random.RandomState`**
across NumPy, CuPy, and JAX.  For JAX (functional PRNG) the
state is held inside the wrapper and a key is split on each
call so identical seeds produce identical streams across
backends.

Use this in Monte-Carlo code (e.g. HFPI path init, tolerancing
sweeps) to keep results reproducible regardless of backend.

> **Cross-backend reproducibility has a cost.**  The JAX key-split
> chain that makes JAX agree bit-for-bit with NumPy under the
> *same* seed adds ~10-30% overhead vs `jax.random` used natively
> with explicit PRNG keys.  For Monte-Carlo runs where you don't
> need NumPy-comparable streams (only intra-backend
> reproducibility), construct `jax.random.PRNGKey(seed)` and pass
> it explicitly.  RandomState's value-add is the cross-backend
> agreement, not raw JAX-native performance.

---

## `scipy` shim

```python
from lumenairy.backend import scipy as la_scipy
la_scipy.special.j0(x)       # Bessel functions
la_scipy.linalg.solve(A, b)  # linear-algebra
```

Backend-aware re-exports of the subset of `scipy.special` and
`scipy.linalg` that Lumenairy uses internally.  For CuPy:
routes to `cupyx.scipy.*`.  For JAX: routes to
`jax.scipy.*` (when the operation is supported there) or falls
back to NumPy + automatic backend coercion.

---

## When to use this module

* **You're writing a custom propagator or merit function** and
  want it to work on whatever backend the user calls it with.
  Use `array_namespace(x)` to grab the right `xp` and write
  everything in array-API style.
* **You're moving data between hosts** (CPU ↔ GPU, NumPy ↔ JAX)
  in a Jupyter notebook or scripted pipeline.  Use `to_numpy`
  and `to_backend`.
* **You're profiling FFT bottlenecks.**  Check
  `fft_backend_for(x)` to confirm which underlying library is
  actually being called.
* **You're writing Monte-Carlo code.**  Use `RandomState` for
  cross-backend reproducibility.

For most everyday work (apply a lens, propagate, analyze) you
don't need to touch this module — Lumenairy's high-level
functions accept any backend and dispatch internally.

---

## See also

* [[Theory and Conventions]] — discusses backend trade-offs
  (NumPy: portable, CuPy: fast on NVIDIA CUDA or AMD ROCm, JAX:
  differentiable + CPU/GPU/TPU support).
* [[Function Reference Optimization]] — many optimization
  routines have `_jax` variants that exercise the JAX path.
