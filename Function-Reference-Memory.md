# Function Reference — Memory, FFT, and scoped runtime context

LumenAiry ships a small set of helpers in `lumenairy.memory` (RAM
budgeting, batch-size selection, memory-info reporting),
`lumenairy.propagators.propagation` (FFT-backend tuning), and
`lumenairy._context` (the `lumenairy_context` block manager) for
users who need to:

- Cap the library's memory consumption on a shared machine.
- Batch a large per-source workflow without spilling to disk.
- Pre-build pyFFTW plans so the first propagation in a script is
  fast instead of paying the planner cost mid-loop.
- Tune the FFT thread count or planner effort for production runs.
- Scope the library's process-global runtime state (default
  complex dtype, pyFFTW planner, FFT threads, RAM budget, ASM
  cache caps) to a single `with` block.

For most workflows you don't need to touch any of these — the
library's defaults (auto-detected available RAM via psutil,
`FFTW_ESTIMATE` planner, FFT-thread count matching the process's
CPU affinity, `np.complex128` precision) are right.

[← back to Function Reference](Function-Reference)

## Quick chooser

| You want… | Use |
|---|---|
| Scope a block of code with isolated runtime settings | [`lumenairy_context`](#lumenairy_context) |
| Cap LumenAiry's RAM use on a shared machine | [`set_max_ram`](#set_max_ram) / [`get_max_ram`](#get_max_ram) |
| Inspect available RAM | [`memory_info`](#memory_info), [`available_memory_bytes`](#available_memory_bytes) |
| Estimate how much RAM one propagation will take | [`estimate_op_memory`](#estimate_op_memory) |
| Pick a batch size that fits | [`pick_batch_size`](#pick_batch_size) |
| Decide whether to chunk an op | [`should_split`](#should_split) |
| Print a one-line memory status | [`print_memory_report`](#print_memory_report) |
| Configure pyFFTW planning effort | [`set_pyfftw_planner`](#set_pyfftw_planner) / [`get_pyfftw_planner`](#get_pyfftw_planner) |
| Pre-build pyFFTW plans for known shapes | [`warmup_fft_plans`](#warmup_fft_plans) |
| Set the FFT thread count | [`set_fft_threads`](#set_fft_threads) / [`get_fft_threads`](#get_fft_threads) |
| Configure / inspect the ASM kernel cache caps | `set_asm_cache_size` / `get_asm_cache_size` — see [[Function-Reference-Propagation#asm-kernel-cache]] |
| Flush FFT plan cache after a memory crunch | [`reset_fft_backend`](#reset_fft_backend) |

---

## Scoped runtime context

### `lumenairy_context`

```python
@contextmanager
lumenairy_context(*, complex_dtype=None, pyfftw_planner=None,
                  fft_threads=None, max_ram=None,
                  asm_cache_max_total_bytes=None,
                  asm_cache_max_bytes_per_entry=None,
                  clear_caches_on_exit=False)
```

Scope a block of code with isolated library runtime settings.
Every kwarg defaults to `None` meaning "leave that knob alone".  On
exit (normal or exception) the prior values are restored.

```python
import numpy as np
import lumenairy as la

with la.lumenairy_context(
    complex_dtype=np.complex64,
    pyfftw_planner='FFTW_MEASURE',
    fft_threads=8,
):
    E = la.create_gaussian_beam(
        N=4096, dx=2e-6, wavelength=1.55e-6, sigma=1e-3,
    )
    E_out = la.angular_spectrum_propagate(
        E, z=0.2, wavelength=1.55e-6, dx=2e-6,
    )
# Outside the with: defaults restored automatically.
```

Knobs the manager scopes:

- **`complex_dtype`** — library default complex dtype
  (`np.complex64` or `np.complex128`).  Controls internal scratch
  allocations and the dtype source factories use when `dtype=None`
  is passed in their per-call kwarg.
- **`pyfftw_planner`** — one of `'FFTW_ESTIMATE'`,
  `'FFTW_MEASURE'`, `'FFTW_PATIENT'`, `'FFTW_EXHAUSTIVE'`.
- **`fft_threads`** — pin pyFFTW + scipy.fft to this thread count.
- **`max_ram`** — manual RAM-budget override.  `< 1024` is
  interpreted as gigabytes; `>= 1024` as bytes.
- **`asm_cache_max_total_bytes`**, **`asm_cache_max_bytes_per_entry`** —
  ASM H-cache total / per-entry byte caps.
- **`clear_caches_on_exit`** — if True, drops the H,
  freq-grid, and band-limit caches on exit (useful for hard
  experiment isolation; off by default to preserve the cache
  speedup for subsequent calls).

Nests cleanly — inner contexts override outer values for their
scope, then the outer's state restores on inner exit:

```python
with la.lumenairy_context(complex_dtype=np.complex64):
    # complex64 active
    with la.lumenairy_context(pyfftw_planner='FFTW_MEASURE'):
        # complex64 AND FFTW_MEASURE
        ...
    # complex64 still active; planner restored
```

> **`atexit` auto-restore.**  On first `import lumenairy` the
> library snapshots the import-time defaults and registers an
> atexit handler that restores them on process shutdown.  This
> catches the foot-gun where `set_default_complex_dtype` /
> `set_pyfftw_planner` etc. called at module scope in a
> long-running session would otherwise permanently leak state.

### `snapshot_globals` / `apply_globals`

```python
snapshot_globals() -> dict
apply_globals(state: dict) -> None
```

Lower-level building blocks used by `lumenairy_context`.
`snapshot_globals` returns a dict of every knob the context manager
covers; `apply_globals` applies a snapshot back.  The round-trip
`apply_globals(snapshot_globals())` is a no-op (the implementation
short-circuits each setter call when the value hasn't changed, so
caches are not invalidated unnecessarily).

```python
# Manual save / restore around a code block that needs the
# control flow of a context manager but is laid out as imperative
# code (e.g. inside an async callback).
prior = la.snapshot_globals()
try:
    la.set_default_complex_dtype(np.complex64)
    ...
finally:
    la.apply_globals(prior)
```

---

## RAM budgeting

### `set_max_ram`

```python
set_max_ram(value: int | float | None) -> None
```

Override the library's auto-detected RAM budget.  All memory-aware
code paths in LumenAiry (ASM propagation, batch sizing,
prescription pre-flight checks) consult the budget before
deciding whether to spill temporaries to disk or use a
lean-in-memory algorithm.

- `value < 1024`: treated as **gigabytes** (e.g. `16` = 16 GB).
- `value >= 1024`: treated as **bytes**.
- `value is None`: revert to auto-detection (the default; uses
  `psutil.virtual_memory().available`, with a 4 GB fallback when
  psutil is not installed).

```python
import lumenairy as la
la.set_max_ram(16)         # 16 GB
la.set_max_ram(64 * 1e9)   # 64 GB (as bytes)
la.set_max_ram(None)        # auto-detect
```

### `get_ram_budget`

```python
get_ram_budget() -> int
```

Return the effective RAM budget in bytes (the override from
`set_max_ram` if set, otherwise auto-detected).

### `get_max_ram`

```python
get_max_ram() -> int | None
```

Return the current manual RAM-budget override in bytes, or `None`
if no override is in effect (psutil auto-detection applies).
Round-trips through `set_max_ram(get_max_ram())` as a no-op.  Use
`get_ram_budget` instead when you want the *effective* budget
(override or auto-detected value).

### `available_memory_bytes` / `total_memory_bytes`

```python
available_memory_bytes() -> int
total_memory_bytes() -> int
```

Raw queries against `psutil.virtual_memory()`.  `available` is
the OS-reported amount you can allocate without swapping;
`total` is the physical RAM.  Both fall back to conservative
4 GB / 8 GB values with a `RuntimeWarning` when psutil is not
installed.

### `memory_info`

```python
memory_info() -> dict
```

Return a dict with `available`, `total`, `used`, `percent_used`,
plus `available_gb` / `total_gb` convenience floats and a
`has_psutil` flag.  Useful for emitting structured logs.

---

## Per-operation memory estimation

### `bytes_per_element`

```python
bytes_per_element(dtype) -> int
```

Wrapper for `np.dtype(dtype).itemsize`.  Accepts dtype objects,
dtype strings, or Python types.

### `array_bytes`

```python
array_bytes(shape, dtype='complex128') -> int
```

Memory footprint of a numpy array of the given shape.  `shape`
may be an int or a tuple.

### `estimate_op_memory`

```python
estimate_op_memory(shape, dtype='complex128',
                    n_work_arrays=3, extra_bytes=0) -> int
```

Estimate the peak additional memory cost of a typical operation.
The input array is assumed already-allocated; this returns the
extra (temporaries) cost.

`n_work_arrays` rules of thumb:

| Operation family | Typical `n_work_arrays` |
|---|---|
| ASM propagation | 3 (FFT input, transfer function, FFT output) |
| Single phase-screen multiply (lens, aperture) | 2 (mask + output) |
| Per-source synthesis (sum into accumulator) | 1 |

### `pick_batch_size`

```python
pick_batch_size(n_items, cost_per_item, available=None,
                 safety=0.5, min_batch=1, max_batch=None) -> int
```

Choose the largest batch size `k` such that
`k * cost_per_item <= safety * available`.  Clamped to
`[min_batch, n_items]` and to `max_batch` when given.

```python
import lumenairy as la
# Processing 144 sources, each needs (8192, 8192) complex128 = 1 GB.
cost = la.array_bytes((8192, 8192), 'complex128')
batch = la.pick_batch_size(144, cost)
print(f'Batch size: {batch}')   # e.g. 12 on a 24 GB machine
```

### `should_split`

```python
should_split(total_cost, available=None, safety=0.5) -> bool
```

Quick predicate — True iff `total_cost > safety * available`.
Use as a guard inside an algorithm that has both a fast
single-pass path and a slower split-into-batches path.

### `print_memory_report`

```python
print_memory_report(planned_cost_bytes=None, prefix='') -> None
```

Print a one-line memory status string.  When
`planned_cost_bytes` is given, the line includes the planned
operation's cost and an `OK` / `SPLIT needed` verdict.

```python
import lumenairy as la
cost = la.estimate_op_memory((4096, 4096), n_work_arrays=3)
la.print_memory_report(planned_cost_bytes=cost, prefix='[asm] ')
# [asm] Memory: 18.4 GB free / 32.0 GB total (42% used) -- planned op: 384.0 MB [OK]
```

### `format_bytes`

```python
format_bytes(nbytes) -> str
```

Format a byte count as a human-readable string (`'1.50 GB'`,
`'1024 B'`, etc.).  Used internally by `print_memory_report`.

### `available_cpus`

```python
available_cpus() -> int
```

Return the number of CPUs this process can actually use,
respecting cgroup quotas and CPU-affinity masks.  Preference
order: `os.process_cpu_count()` (Python 3.13+) →
`os.sched_getaffinity(0)` (Linux/BSD) → `psutil.Process().cpu_affinity()`
→ `os.cpu_count()`.  Always returns at least 1.

---

## FFT backend tuning

### `set_pyfftw_planner`

```python
set_pyfftw_planner(planner='FFTW_ESTIMATE') -> None
```

Configure the pyFFTW planning effort.  Valid values:

| Planner | Behaviour |
|---|---|
| `'FFTW_ESTIMATE'` (default) | Quick planning, ~baseline FFT execution speed.  Best for interactive use. |
| `'FFTW_MEASURE'` | Spends ~100 ms-2 s building each plan; subsequent FFT execution ~20-30% faster.  The right choice for production optimisation loops that hit the same handful of shapes. |
| `'FFTW_PATIENT'` | Slower planning (~seconds-minutes) for a few more percent in FFT speed.  Rarely worth it. |
| `'FFTW_EXHAUSTIVE'` | Slowest planning; tiny additional speedup.  Useful only for very-large-shape, very-many-iteration runs. |

Switching the planner clears the existing plan cache.  Note that
the higher-effort planners actually run FFTs on the supplied
buffer during planning, so plan rebuilds may clobber whatever
was in the buffer — use this at script start, not mid-loop.

### `get_pyfftw_planner`

```python
get_pyfftw_planner() -> str
```

Return the current pyFFTW planner flag (one of `'FFTW_ESTIMATE'`,
`'FFTW_MEASURE'`, `'FFTW_PATIENT'`, `'FFTW_EXHAUSTIVE'`).
Round-trips through `set_pyfftw_planner(get_pyfftw_planner())`.

### `warmup_fft_plans`

```python
warmup_fft_plans(shapes, dtype=None, threads=None) -> int
```

Pre-build pyFFTW plans for the given shapes.  The first
`angular_spectrum_propagate` / `apply_real_lens` / similar call
at a new shape spends ~100-1000 ms inside FFTW's plan optimiser
(more under `FFTW_MEASURE`); subsequent calls reuse the cached
plan in ~10-100 ms.  For optimisation runs and parameter sweeps
that hit the same shapes thousands of times this is a no-op (the
cache warms itself on the first iteration); for interactive
sessions where the first call needs to be fast, call this once
at script start.

```python
import lumenairy as la
la.set_pyfftw_planner('FFTW_MEASURE')
la.warmup_fft_plans([(2048, 2048), (4096, 4096)])
# Now the first propagation at each shape is fast.
```

Returns the number of plans successfully built.

### `set_fft_threads`

```python
set_fft_threads(n: int | None) -> None
```

Override the thread count used by the pyFFTW / scipy.fft path.
`n = None` reverts to the default (`available_cpus()` —
auto-detected).  Pass a smaller value on shared machines where
you want to leave room for other processes.

### `get_fft_threads`

```python
get_fft_threads() -> int
```

Return the current pyFFTW thread count (the effective integer
being passed to pyFFTW, either the affinity-aware default or the
user override).  Round-trips through
`set_fft_threads(get_fft_threads())`.

### `set_fft_plan_cache_size`

```python
set_fft_plan_cache_size(n: int) -> None
```

Set the maximum number of pyFFTW plans kept resident.  Default
is 8.  Pass `1` to use a single-slot cache (smaller
memory footprint but every shape change re-plans).

### `reset_fft_backend`

```python
reset_fft_backend() -> None
```

Clear the pyFFTW plan cache and the "bad-shape blacklist" (the
set of shapes that previously failed planning and got bumped
back to the scipy fallback).  Use this after a transient memory
crunch has passed so subsequent large FFTs can retry the fast
pyFFTW path instead of staying pinned to the scipy fallback.

---

## Backend / array-namespace helpers

For backend selection (NumPy / CuPy / JAX) see
[[Function-Reference-Backend]] — `array_namespace`, `to_backend`,
`to_numpy`, `fft_backend_for`, etc.  Those live in
`lumenairy.backend`; this page covers the `lumenairy.memory`
and `lumenairy.propagators.propagation` helpers only.

## See also

- [[Physics-I-Foundations#appendix-c-ram--fft-helpers]] — the
  narrative-form introduction to these helpers.
- [[Function-Reference-Backend]] — backend-dispatch
  (NumPy/CuPy/JAX), array-namespace introspection, RNG.
- [[Function-Reference-Propagation]] — the propagator entry
  points that consume the RAM / FFT settings configured here.
- [[Function-Reference-Storage]] — on-disk persistence
  (HDF5 / Zarr) for fields that exceed RAM.
