# Function Reference — Memory, FFT, and scoped runtime context

LumenAiry ships a small set of helpers in `lumenairy.memory` (RAM
budgeting, batch-size selection, memory-info reporting), FFT-backend
tuning (implemented in `lumenairy.propagators.fft_infra` and
re-exported through `lumenairy.propagators.propagation` and the
top-level `lumenairy` namespace), and `lumenairy._context` (the
`lumenairy_context` block manager) for users who need to:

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
| Set the global default complex precision | [`set_default_complex_dtype`](#set_default_complex_dtype--get_default_complex_dtype) / [`get_default_complex_dtype`](#set_default_complex_dtype--get_default_complex_dtype) |
| Cap LumenAiry's RAM use on a shared machine | [`set_max_ram`](#set_max_ram) / [`get_max_ram`](#get_max_ram) |
| Read the effective RAM budget (override or auto-detected) | [`get_ram_budget`](#get_ram_budget) |
| Inspect available RAM | [`memory_info`](#memory_info), [`available_memory_bytes`](#available_memory_bytes--total_memory_bytes) |
| Estimate how much RAM one propagation will take | [`estimate_op_memory`](#estimate_op_memory) |
| Pick a batch size that fits | [`pick_batch_size`](#pick_batch_size) |
| Decide whether to chunk an op | [`should_split`](#should_split) |
| Print a one-line memory status | [`print_memory_report`](#print_memory_report) |
| Configure pyFFTW planning effort | [`set_pyfftw_planner`](#set_pyfftw_planner) / [`get_pyfftw_planner`](#get_pyfftw_planner) |
| Enable / disable automatic ESTIMATE→MEASURE plan promotion | [`set_fft_auto_promote`](#set_fft_auto_promote--get_fft_auto_promote) |
| Pre-build pyFFTW plans for known shapes | [`warmup_fft_plans`](#warmup_fft_plans) |
| Set the FFT thread count | [`set_fft_threads`](#set_fft_threads) / [`get_fft_threads`](#get_fft_threads) |
| Bound the number of resident pyFFTW plans | [`set_fft_plan_cache_size`](#set_fft_plan_cache_size) |
| Configure / inspect the ASM kernel cache caps | [`set_asm_cache_size`](#set_asm_cache_size--get_asm_cache_size) / [`get_asm_cache_size`](#set_asm_cache_size--get_asm_cache_size) — see also [[Function-Reference-Propagation#cache-and-backend-control]] |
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

**When to reach for this.**  The everyday foot-gun this solves is the
Jupyter notebook: you call `set_default_complex_dtype(np.complex64)`
in cell 3 to save memory, forget about it, and every later cell
silently runs in single precision — quietly losing ~60 dB of dynamic
range with no error to tell you why your sidelobes look wrong.
Wrapping just the memory-tight experiment in
`with la.lumenairy_context(complex_dtype=np.complex64): ...`
guarantees the global precision / planner / thread state snaps back
the moment the block ends, even if the block raises.  Think of it as a
RAII guard around the library's process-global settings: the `with`
block is a checkpoint, and the checkpoint is always rolled back.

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
  ASM H-cache total / per-entry byte caps.  Note: the context manager
  scopes **only** these two *byte* caps.  The *count* bounds
  (`h_cache`, `freq_cache`, `bandlimit_cache`) are not scopable here —
  set those directly with
  [`set_asm_cache_size`](#set_asm_cache_size--get_asm_cache_size)
  (full signature
  `set_asm_cache_size(h_cache=None, freq_cache=None, bandlimit_cache=None, h_max_bytes_per_entry=None, h_max_total_bytes=None)`;
  defaults 2 GB per-entry, 8 GB total).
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

### `set_default_complex_dtype` / `get_default_complex_dtype`

```python
set_default_complex_dtype(dtype) -> None
get_default_complex_dtype() -> np.dtype
```

The global counterpart of the `complex_dtype` context knob, for code
that needs to change precision *outside* a `with` block (e.g. once at
script start).  `dtype` must be `np.complex64` or `np.complex128`
(anything else raises `ValueError`); `np.complex128` is the library
default.  Functions that receive an already-complex input preserve
that input's dtype — this knob only governs the dtype the library
reaches for when it has to allocate a *fresh* complex array (a real
input handed to a source factory, or any code that reads
`DEFAULT_COMPLEX_DTYPE` directly).

What single precision buys you, physically: `complex64` halves memory
and runs FFTs ~1.6x faster, but it pins the cumulative dynamic range
near the float32 noise floor (~80 dB) instead of ~140 dB.  The library
folds every kernel phase mod-2π before exponentiating, so this floor
stays flat with propagation distance rather than degrading as the
optical path length (and hence the raw phase magnitude) grows — you
lose absolute precision, not stability.  Reach for `complex64` when a
grid would otherwise blow your RAM budget and you only need ~60-70 dB
of contrast (most imaging); stay at `complex128` for deep-null
metrology and far-sidelobe work.

> **Side effect.**  `set_default_complex_dtype` clears the ASM
> transfer-function (`H`) cache, because every cached `H` is keyed by
> its storage dtype and would otherwise be stale.  The frequency-grid
> and band-limit caches are dtype-independent and are left intact.
> (For one-block scoping, prefer
> [`lumenairy_context(complex_dtype=...)`](#lumenairy_context), which
> restores the prior dtype — and re-clears the cache — on exit.)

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

**Why a budget matters.**  LumenAiry never asks the OS how much RAM
you have and then grabs it all — instead it keeps a *self-imposed*
budget.  Memory-aware operations (ASM transfer-function construction,
batch sizing) compare their projected footprint against
`safety × budget` and, if they would blow past it, transparently
switch to a slower chunked path instead of crashing with an
out-of-memory error.  The override exists because on shared HPC nodes
`psutil` reports the *whole machine's* free RAM, not the slice your
cgroup actually grants you, so the auto-detected value is dangerously
optimistic — set `max_ram` to your cgroup limit and the library will
size every operation to fit inside it.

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

**What `safety=0.5` means.**  It is the instruction "only ever plan to
fill *half* of free RAM."  The other half is headroom for transient
FFT scratch buffers, the OS file cache, and other processes — a field
routinely spawns a same-size temporary mid-FFT, so a workload sized to
100% of free RAM would spill to swap at exactly the moment it peaks and
your run grinds to a halt.  Raise `safety` (e.g. toward `0.8`)
on a dedicated node you fully own and whose workload you've measured;
raise the margin (drop `safety` toward `0.3`) on a contended login node
shared with other users.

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
# cost = 3 * 4096 * 4096 * 16 B = 805,306,368 B = 768.00 MB
la.print_memory_report(planned_cost_bytes=cost, prefix='[asm] ')
# [asm] Memory: 18.43 GB free / 32.00 GB total (42% used) — planned op: 768.00 MB [OK]
```

### `format_bytes`

```python
format_bytes(nbytes) -> str
```

Format a byte count as a human-readable string.  Sub-kilobyte values
print as an integer count of bytes (`format_bytes(512)` → `'512 B'`);
everything from 1 KB up uses two decimals (`format_bytes(1536)` →
`'1.50 KB'`, `format_bytes(1073741824)` → `'1.00 GB'`).  The rollover
is `abs(x) < 1024`, so exactly 1024 already reads as the next unit
up — `format_bytes(1024)` → `'1.00 KB'`, not `'1024 B'`.  Used
internally by `print_memory_report`.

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

**A one-line mental model of FFTW planning.**  FFTW is a library that,
the first time it sees a given array shape, benchmarks several internal
FFT algorithms and remembers the winner — that recorded choice is the
"plan."  `FFTW_ESTIMATE` *guesses* the winner cheaply from a heuristic;
`FFTW_MEASURE` (and stronger) actually *times* the candidates on real
buffers.  You pay the planning cost once per shape, then every FFT of
that shape reuses the cached plan.  That is why `MEASURE` pays off in
sweeps and optimisation loops that reuse a handful of shapes thousands
of times, and is wasted effort on a one-shot script that touches each
shape once.  This is also exactly what [`warmup_fft_plans`](#warmup_fft_plans)
front-loads: it forces the benchmark-and-remember step to happen up
front so the first *real* propagation isn't the one that pays for it.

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

### `set_fft_auto_promote` / `get_fft_auto_promote`

```python
set_fft_auto_promote(enabled: bool) -> None
get_fft_auto_promote() -> bool
```

By default the library auto-promotes *hot* `FFTW_ESTIMATE` plans to
`FFTW_MEASURE`: once a given `(direction, shape, dtype, threads)` key
has been used 5 times, the plan is silently rebuilt with the
better-but-slower-to-plan `MEASURE` algorithm.  This gives you the
best of both worlds without thinking about it — cold shapes that are
touched once stay cheap (`ESTIMATE`), while the handful of shapes that
dominate a sweep graduate to the faster steady-state plan after the
one-shot ~100-1000 ms promotion cost has clearly paid for itself.  The
promotion is per-key and persists until the cache is cleared (by
[`reset_fft_backend`](#reset_fft_backend),
[`set_pyfftw_planner`](#set_pyfftw_planner), or
[`set_fft_plan_cache_size`](#set_fft_plan_cache_size)); eviction from
the LRU resets a key's counter so a rarely-used shape never keeps
re-paying the `MEASURE` cost.

Call `set_fft_auto_promote(False)` for bit-for-bit reproducible output
across runs — `MEASURE` can pick a different (float-LSB-level)
algorithm than `ESTIMATE` — or when you are driving the planner
yourself with an explicit [`set_pyfftw_planner`](#set_pyfftw_planner)
strategy.  No-op when pyFFTW is not installed.  `get_fft_auto_promote`
returns the current state (defaults to `True`).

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
`n = None` (or `0`) reverts to the default (`available_cpus()` —
auto-detected, affinity-aware).  Pass a smaller positive value on
shared machines where you want to leave room for other processes
(e.g. `set_fft_threads(1)` inside a process pool so each worker runs
single-threaded FFTs and the workers don't oversubscribe the box).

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

### `set_asm_cache_size` / `get_asm_cache_size`

```python
set_asm_cache_size(h_cache=None, freq_cache=None, bandlimit_cache=None,
                   h_max_bytes_per_entry=None, h_max_total_bytes=None) -> None
get_asm_cache_size() -> dict
```

Tune (or read back) the bounds on the three ASM caches that
`angular_spectrum_propagate` fills: the transfer-function cache (`H`,
the band-limited $\exp(i k_z z)$ kernel), the spatial-frequency-grid
cache, and the band-limit-mask cache.  Each `None` leaves that bound
unchanged.

- `h_cache`, `freq_cache`, `bandlimit_cache` — maximum **entry count**
  for each cache (defaults: H = 8, freq = 16, bandlimit = 16).
- `h_max_bytes_per_entry` — **per-entry** byte cap on `H`.  Default
  **2 GB**.  An `H` larger than this is never stored — at $N=32768$ a
  `complex128` `H` is 16 GB, so caching one would starve every other
  allocator on the machine; the lookup simply misses and the kernel
  rebuilds it.
- `h_max_total_bytes` — **total** byte budget across all `H` entries.
  Default **8 GB**.  After each insert the cache evicts the oldest
  entries until the running total fits.

The two *byte* caps (and only those two) are also scopable per-block
via [`lumenairy_context`](#lumenairy_context)'s
`asm_cache_max_total_bytes` / `asm_cache_max_bytes_per_entry` kwargs;
the three *count* caps must be set with `set_asm_cache_size` directly.
`get_asm_cache_size()` returns all five as a dict, so
`set_asm_cache_size(**get_asm_cache_size())` is a no-op round-trip
(used internally by `snapshot_globals` / `apply_globals`).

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
`lumenairy.backend`; this page covers the `lumenairy.memory`,
`lumenairy.propagators.fft_infra` (re-exported via
`lumenairy.propagators.propagation` and the top-level namespace),
and `lumenairy._context` helpers only.

## See also

- [[Physics-I-Foundations#appendix-c-memory-safe-operation-sizing]] —
  the narrative-form introduction to these helpers.
- [[Function-Reference-Backend]] — backend-dispatch
  (NumPy/CuPy/JAX), array-namespace introspection, RNG.
- [[Function-Reference-Propagation]] — the propagator entry
  points that consume the RAM / FFT settings configured here.
- [[Function-Reference-Storage]] — on-disk persistence
  (HDF5 / Zarr) for fields that exceed RAM.
