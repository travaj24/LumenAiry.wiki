# Function Reference — Backend

The `lumenairy.backend` module is the **numerical-backend
dispatch layer** that lets every other module run transparently
on NumPy (default), CuPy (NVIDIA CUDA or AMD ROCm GPU), or JAX
(autodiff + CPU/GPU/TPU) — without per-function
`if isinstance(...)` branches.  Most users never touch it
directly, but power users writing custom propagators, optimization
loss functions, or JIT-able helpers need it.

> **The mental model.**  Think of an array as carrying a hidden
> label saying *where it lives* and *which math library
> understands it* — NumPy (your CPU), CuPy (an NVIDIA/AMD GPU), or
> JAX (a differentiable engine that can also run on GPU/TPU).
> Normally you would have to write three copies of every routine,
> one per library.  This module reads that hidden label off
> whatever array you pass in and hands you the matching library
> (the `xp` namespace) so you write the math once and it runs
> everywhere.  Everything else on this page is a tool for reading,
> switching, or acting on that label.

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
| Detect what backend an **array** uses | [`is_numpy_array`](#array-type-checks) / [`is_cupy_array`](#array-type-checks) / [`is_jax_array`](#array-type-checks) |
| Get the right `xp` (numpy / cupy / jax.numpy) module for an array | [`array_namespace`](#array_namespace) |
| Name the backend of an `xp` **namespace** | [`backend_name`](#backend_name) |
| Convert a CuPy / JAX array to a NumPy array on host | [`to_numpy`](#to_numpy) |
| Move an array onto a specific backend namespace | [`to_backend`](#to_backend) |
| Check whether CuPy / JAX are importable | `CUPY_AVAILABLE`, `JAX_AVAILABLE` |
| Backend-aware FFT (pyFFTW → scipy.fft → numpy.fft, plus CuPy / JAX short-circuits) | [`fft2`](#fft-helpers) / [`ifft2`](#fft-helpers) / [`fft`](#fft-helpers) / [`ifft`](#fft-helpers) |
| Backend-aware RNG | [`RandomState`](#randomstate) |
| Backend-aware special functions / linear algebra | `lumenairy.backend.scipy.*` ([shim](#scipy-shim)) |

---

## Array dispatch

### `array_namespace`

```python
array_namespace(*arrays) -> module
```

Return the array-API namespace (`numpy`, `cupy`, or `jax.numpy`)
appropriate for the input(s).  Raises `TypeError` if the inputs
mix backends.  With no arguments — or with only Python scalars —
it returns NumPy.  Use this in your own functions to write
backend-agnostic code:

```python
from lumenairy.backend import array_namespace
def my_op(x):
    xp = array_namespace(x)
    return xp.sin(x) ** 2 + xp.cos(x) ** 2
```

The function works on every Lumenairy backend without per-type
branching.

> **The `xp` mental model.**  `xp` is a stand-in for whichever
> array library matches your input — write `xp.sin`, `xp.exp`,
> `xp.fft.fft2` instead of `np.sin`, and your function
> automatically follows the input onto the GPU or into a JAX
> gradient.  Reach for `array_namespace` at the **top** of any
> custom propagator or loss function; everything below it then
> stays backend-agnostic for free.

> **Why mixing backends raises.**  A NumPy array and a CuPy array
> live in different memories (host RAM vs GPU RAM), and a JAX
> array may be a lazy trace rather than concrete values.  They
> cannot be combined without an explicit copy across that
> boundary, so the library refuses to guess which one you meant
> and makes you convert deliberately (see [`to_backend`](#to_backend)).
> This catches a whole class of silent host↔device-transfer bugs
> at the call site instead of deep inside a kernel.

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
backend_name(xp) -> str   # 'numpy' | 'cupy' | 'jax'
```

Short, human-readable name of an `xp` **namespace** (the module
returned by [`array_namespace`](#array_namespace)) — *not* of an
array.  Returns `'numpy'`, `'cupy'`, or `'jax'` so you can branch
on which library `xp` is, or label a log message.  If `xp` is
something else, it falls back to the module's `__name__`.

To name the backend of an **array** `x`, compose the two calls:

```python
from lumenairy.backend import array_namespace, backend_name
name = backend_name(array_namespace(x))   # e.g. 'jax'
```

This pairing is exactly how the RCWA/PMM kernels decide whether
to take the JAX-traced path or the NumPy path (e.g.
`is_jax = backend_name(xp) == "jax"`).  It is distinct from the
[`is_*_array`](#array-type-checks) predicates, which inspect an
array directly.

### `to_numpy`

```python
to_numpy(x) -> ndarray   # always numpy
```

Bring an array back to host memory as a NumPy array.  Idempotent
on NumPy arrays.  For CuPy: triggers a device→host transfer via
`cupy.asnumpy(x)`.  For JAX: calls `np.asarray(x)`, which
materialises and copies the array to the host.

> **Blocking — why it matters.**  GPUs and JAX run work *lazily*:
> you queue operations and they execute in the background while
> your Python keeps going.  Asking for the values on the host
> (`to_numpy`) forces the program to **stop and wait** for that
> whole queue to finish — like asking a kitchen for a dish before
> it has been plated.  Concretely it synchronises the device
> queue before returning (equivalent to
> `cp.cuda.Stream.null.synchronize()` on CuPy and
> `jax.block_until_ready` on JAX).  Doing this every loop
> iteration removes all the overlap that makes a GPU fast and
> turns asynchronous work into a serial, host-controlled pipeline.
> **Rule of thumb:** keep everything on-device through your inner
> loop and call `to_numpy` *once*, at the very end, when you
> actually need a value on the host — to `print`, to make a
> matplotlib plot, or to save to disk.

### `to_backend`

```python
to_backend(x, xp) -> array
```

Move an array `x` onto the backend named by the namespace `xp`.
The second argument is one of the **namespace modules** `numpy`,
`cupy`, or `jax.numpy` — the same object [`array_namespace`](#array_namespace)
returns — **not** a string.  Pass the module, not `'cupy'`;
passing a string raises `TypeError` (`unrecognised target
namespace`).  Conversion is cheap if `x` already lives on the
target backend; cross-backend conversion materialises through the
host (NumPy) on the way.  Useful at function entry points to
coerce user input to the backend you're set up for:

```python
import cupy
from lumenairy.backend import to_backend
x_gpu = to_backend(x, cupy)        # NumPy/JAX -> CuPy
```

> **Device placement.**  For CuPy the array lands on the
> currently-active CUDA device (controlled by
> `cp.cuda.Device(i)` context or `CUDA_VISIBLE_DEVICES`).  For
> JAX the array lands on the default device — usually
> `jax.devices()[0]` — and inherits the platform JAX was
> configured for (`JAX_PLATFORM_NAME=cuda` / `cpu` / `tpu`).
> Because `to_backend` selects only the *backend namespace*, it
> deliberately has no `device=` argument.  If you need explicit
> device control, call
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

> **Lazy import — why importing Lumenairy is cheap.**  These flags
> are computed with `importlib.util.find_spec('cupy')` /
> `find_spec('jax')`, which only checks whether the package
> *could* be imported — it does **not** actually import CuPy or
> JAX, and it never touches a GPU.  The heavy modules are loaded
> only on the first call that genuinely needs them (the first
> CuPy/JAX array you hand in).  So `import lumenairy` stays fast
> even on a machine where both flags are `True`, and a pure-NumPy
> workflow never pays the cost of spinning up the GPU stack.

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
fft2(x)                      -> array
ifft2(x)                     -> array
fft(x, axis=-1, n=None)      -> array
ifft(x, axis=-1, n=None)     -> array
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
logging.  It reports `'jax'`, `'cupy'`, `'pyfftw'`, `'scipy.fft'`,
or `'numpy.fft'`.

> **The signatures are deliberately minimal — no `**kwargs`.**
> These helpers do **not** forward arbitrary keyword arguments to
> the backend; there is no `norm`, `threads`, `workers`, or `plan`
> pass-through.  Planning, threading, and the NumPy
> pyFFTW→scipy.fft→numpy.fft fallback chain are managed *for* you
> inside `lumenairy.propagators.fft_infra`, so the public surface
> stays identical across all three backends.  The only extra
> parameters are:
> - **`axis`** (1-D `fft`/`ifft` only, default `-1`) — which axis
>   to transform, matching `numpy.fft.fft`.
> - **`n`** (1-D `fft`/`ifft` only, default `None`) — the output
>   length.  `n` shorter than the input **truncates**; `n` longer
>   **zero-pads**; `None` uses the input length — exactly the
>   `numpy.fft.fft` semantics.
>
> The 2-D `fft2`/`ifft2` take no axis selector at all: they always
> transform the last two axes.  If you need a non-trailing axis
> pair, grab the namespace with [`array_namespace`](#array_namespace)
> and call `xp.fft.fftn` directly.

> **Which helpers take a selector.**  `fft`/`ifft` take `axis`;
> `fftshift`/`ifftshift` take `axes` (one axis or a sequence);
> `fft2`/`ifft2` are fixed to the last two axes; `fftfreq` takes
> `xp=` to choose which backend the frequency grid is built in
> (CuPy on-GPU, JAX traced; `None` → NumPy).

For controlling the pyFFTW planner (`FFTW_ESTIMATE` /
`FFTW_MEASURE` / etc.) via `set_pyfftw_planner`, pre-warming FFT
plans for known shapes, overriding the FFT thread count with
`set_fft_threads`, and the RAM-budgeting helpers that drive
batch-size selection (`set_max_ram`, `estimate_op_memory`,
`pick_batch_size`, ...), see [[Function-Reference-Memory]].
(These planner/thread setters live in
`lumenairy.propagators.fft_infra`; the Memory page documents them
because they sit alongside the resource-budgeting helpers, not
because they are part of the `lumenairy.memory` module.)

---

## RandomState

```python
class RandomState:
    def __init__(self, rng=None): ...
    #   rng: int | None              -> NumPy (seeded default_rng)
    #        np.random.Generator     -> NumPy
    #        cp.random.Generator     -> CuPy
    #        jax.random.PRNGKey       -> JAX

    def uniform(self, shape, low=0.0, high=1.0, dtype=None): ...
    def normal(self,  shape, mean=0.0, std=1.0, dtype=None): ...
    def integers(self, shape, low=0, high=None, dtype=None): ...
    def choice(self, n, shape, p=None, replace=True): ...

    backend: str   # read-only property: 'numpy' | 'cupy' | 'jax'
```

A thin wrapper that gives you **one sampling API across all three
backends**.  Note the contract carefully — it is *not*
`numpy.random.RandomState`:

* The constructor takes a single `rng` argument and **infers the
  backend from its type**: an `int` (or `None`) seeds a NumPy
  `default_rng`; an `np.random.Generator` stays NumPy; a
  `cp.random.Generator` selects CuPy; a JAX `PRNGKey` selects
  JAX.  There is no separate `seed=` or `backend=` parameter.
* `shape` is the **first, required, positional** argument of
  every sampler and is given as a **tuple** — there is no `size=`
  keyword.
* The scale/shift keywords are `mean`/`std` (not `loc`/`scale`).

```python
from lumenairy.backend import RandomState
rs = RandomState(rng=42)             # NumPy, seeded
x  = rs.uniform((1000, 2))           # uniform on [0, 1)
y  = rs.normal((1000, 2), std=0.5)   # N(0, 0.5^2)
idx = rs.integers((8,), low=0, high=4)
rs.backend                           # -> 'numpy'

import jax
rs_j = RandomState(rng=jax.random.PRNGKey(0))   # JAX path
xj   = rs_j.uniform((1000, 2))                  # rs_j.backend == 'jax'
```

Use this in Monte-Carlo code (e.g. HFPI path init, tolerancing
sweeps) to write the sampling once and run it on whichever
backend the surrounding pipeline uses.

> **Two PRNG idioms, one wrapper.**  NumPy and CuPy use a
> **stateful** generator — each draw quietly advances an internal
> counter, like dealing cards off a shuffled deck.  JAX is
> **stateless / functional** — there is no hidden counter; you
> must hand it an explicit *key*, and to get a fresh draw you
> *split* that key into two.  `RandomState` hides this split for
> you (it splits `rs.key` on every JAX draw) so JAX *feels*
> stateful like the others and chained calls never repeat.
>
> **What it does *not* do** is make JAX deal the *same cards* as
> NumPy.  The decks are shuffled by different algorithms (NumPy's
> PCG/Mersenne stream vs JAX's threefry), so reproducibility is
> **per-backend only**: pass the same `int` / `Generator` /
> `PRNGKey` and you get the same stream *on that backend*.  Do not
> expect a NumPy seed and a JAX key to agree bit-for-bit.

### Methods

* **`uniform(shape, low=0.0, high=1.0, dtype=None)`** — samples on
  `[low, high)`.  `dtype=None` matches the backend's default
  float precision (x64-aware on JAX: float64 when `jax_enable_x64`
  is set, else float32).
* **`normal(shape, mean=0.0, std=1.0, dtype=None)`** — standard
  normal scaled by `std` and shifted by `mean`.
* **`integers(shape, low=0, high=None, dtype=None)`** — uniform
  integers on `[low, high)`.  On JAX, `high` is required (the
  underlying `jax.random.randint` has no open-ended form);
  `dtype=None` matches the NumPy/CuPy int64 default on
  x64-enabled JAX, int32 otherwise.
* **`choice(n, shape, p=None, replace=True)`** — integer indices
  drawn from `[0, n)`, optionally weighted by `p`.  The
  without-replacement path on JAX (`replace=False`) requires
  **JAX >= 0.4.0**; on older builds it raises a clear
  `RuntimeError` telling you to upgrade or switch to
  `backend='numpy'`.  (Unweighted with-replacement draws route
  through `jax.random.randint`; weighted or no-replacement draws
  through `jax.random.choice`.)
* **`backend`** — read-only property returning `'numpy'`,
  `'cupy'`, or `'jax'`, reflecting the inferred backend.

---

## `scipy` shim

```python
from lumenairy.backend import scipy as la_scipy

# Special functions (flat, module-level — no .special subnamespace):
la_scipy.jv(2, x)        # Bessel of the first kind, order v=2, at x
la_scipy.erf(x)          # error function
la_scipy.gammaln(x)      # log-gamma
la_scipy.expi(x)         # exponential integral Ei

# Linear algebra (flat, module-level — no .linalg subnamespace):
la_scipy.solve(A, b)        # solve A x = b
la_scipy.lstsq(A, b)        # least-squares solve
vals, vecs = la_scipy.eigh(A)   # Hermitian eigendecomposition
```

Backend-aware re-exports of the small subset of `scipy.special`
and `scipy.linalg` that Lumenairy uses internally.  The full
public surface is **flat** — `__all__` is exactly
`jv, erf, gammaln, expi, solve, lstsq, eigh`.  There is **no**
`la_scipy.special` / `la_scipy.linalg` subnamespace and **no**
`j0` (use `jv(0, x)` for the order-0 Bessel function).  Dispatch
is by the input array's type: JAX arrays route to `jax.scipy.*`
(staying differentiable / JIT-able); CuPy arrays route to
`cupyx.scipy.*`, falling back to a host round-trip when a given
function is missing there; NumPy arrays use host `scipy`.

> **When to reach for it.**  Use this *only* when you need a
> special function (Bessel `jv`, `erf`, `gammaln`, `expi`) or a
> linear solve **inside code that must stay differentiable or
> on-GPU**.  A plain `scipy.special.jv` would yank a JAX array
> back to the CPU and break the gradient (and copy a CuPy array
> off the device); the shim routes the same call into
> `jax.scipy` / `cupyx.scipy` so the operation stays in the trace
> and on the device.  For ordinary host-NumPy code there is no
> benefit to the shim — call `scipy` directly.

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
* **You're writing Monte-Carlo code.**  Use `RandomState` to
  write the sampling once and run it on whichever backend the
  pipeline uses.  Reproducibility is *per-backend*: the same
  seed/key reproduces the same stream on the same backend, but
  NumPy and JAX streams do not match each other.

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
