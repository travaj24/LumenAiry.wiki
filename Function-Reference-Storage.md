# Function Reference — Storage (HDF5 / Zarr)

The `lumenairy.storage` module is a unified persistence layer for
optical fields, multi-plane stacks, Jones (polarized) fields, and
simulation metadata.  It speaks two backends — **HDF5** (`.h5`) and
**Zarr** (`.zarr`) — through a single auto-dispatching API so you
can swap between them by changing one line, or pick the right
format per file.

**What is actually on disk?**  Each *plane* is a complex E-field
array $E(y,x)$ sampled on a grid of pitch `dx` — the amplitude and
phase of the light at one $z$-slice of the optical system.  A
*multi-plane store* is just a stack of these slices along the
optical axis (one per surface, plus the image plane), so the file
is a literal 3-D **movie of the beam** marching through the system.
Reading a plane back gives you exactly the field you would have had
in memory at that point in the propagation — nothing is lost but the
intermediate compute.  By default fields are stored as `complex128`
(see [`preserve_dtype`](#storage-precision-preserve_dtype) to keep `complex64` on
disk).

When to pick which:

- **HDF5** — single-file, tightly compressed, one writer/reader at
  a time, the de-facto scientific Python standard.  Great for
  finished simulation outputs you'll archive or share.  Requires
  `[hdf5]` extra (`pip install lumenairy[hdf5]`).
- **Zarr** — directory-based, chunked, parallel-friendly, plays
  well with cloud object storage (S3, GCS) and incremental writes.
  Great for very large multi-plane stacks that won't fit in RAM
  and for runs that may be inspected/extended over time.  Requires
  `[zarr]` extra.

For most workflows pick HDF5 and stop thinking about it; reach for
Zarr when you hit single-file size limits or want concurrent
readers.

## Quick chooser

| You want… | Use |
|---|---|
| Set the default backend for new files | [`set_storage_backend`](#set_storage_backend) |
| Read the current backend | [`get_storage_backend`](#get_storage_backend), [`default_extension`](#default_extension) |
| Append one z-plane to a multi-plane store | [`append_plane`](#append_plane) |
| Load all (or some) planes back | [`load_planes`](#load_planes) |
| List planes without loading data | [`list_planes`](#list_planes) |
| Find a plane by label substring | [`load_plane_by_label`](#load_plane_by_label) |
| Load a sub-region of one plane | [`load_plane_slice`](#load_plane_slice) |
| Read / write top-level run metadata | [`read_sim_metadata`](#read_sim_metadata--write_sim_metadata), [`write_sim_metadata`](#read_sim_metadata--write_sim_metadata) |
| Save a single field | [`save_field_h5`](#save_field_h5) |
| Load a single field back | [`load_field_h5`](#load_field_h5) |
| Save a whole list of planes in one shot | [`save_planes_h5`](#save_planes_h5) |
| Load a whole list of planes (HDF5) | [`load_planes_h5`](#load_planes_h5) |
| Save a JonesField (polarized) | [`save_jones_field_h5`](#save_jones_field_h5--load_jones_field_h5) |
| Append one plane explicitly to HDF5 | [`append_plane_h5`](#append_plane_h5) |
| Rebuild a `PropagationResult` from a saved run | [`replay_run`](#replay_run) |
| Inspect contents of an HDF5 file | [`list_h5_contents`](#list_h5_contents) |
| Scratch field store for OOM-prone workflows | [`TempFieldStore`](#tempfieldstore) |

The unified-dispatch functions (`append_plane`, `load_planes`,
etc.) auto-detect the backend in this order:

1. If the path ends in `.zarr`, route to Zarr.
2. Otherwise, if the path is an **existing directory**, route to
   Zarr **only if it carries a real Zarr store marker** — `zarr.json`
   (Zarr v3 group root) or `.zarray` (Zarr v2 array root).  A
   generic directory, or a stale `output.h5/` directory sitting next
   to your real `output.h5`, no longer mis-routes to Zarr (v4.16.1
   fix); it falls through to HDF5, which then raises a clear "not an
   HDF5 file" error rather than a confusing wrong-backend trace.
3. Fall back to the current `_BACKEND` (default `'hdf5'`, set via
   `set_storage_backend`).

The `_h5` / `_zarr` suffixed helpers below are the format-specific
implementations — call them when you want to bypass auto-detection
or when you need format-specific options (compression filter, chunk
shape).

---

## Backend selection

### `set_storage_backend`

```python
set_storage_backend(backend)
```

Set the default backend used when a *new* path is created with no
extension hint.  `backend` is a **required positional argument** —
pass `'hdf5'` or `'zarr'` (there is no default on the call itself;
the global default *before any call* is `'hdf5'`, the value of the
module-level `_BACKEND`).  Raises `ValueError` for any other string.
Raises `ImportError` immediately if `'zarr'` is requested but the
package isn't installed (the check is eager — you find out at
config time, not three hours into a run).

### `get_storage_backend`

```python
get_storage_backend() -> str
```

Return the current default backend name.

### `default_extension`

```python
default_extension() -> str
```

Returns `'.h5'` or `'.zarr'`.  Useful when synthesising file paths:

```python
import lumenairy as la
out = f'run_{label}{la.default_extension()}'
```

---

## Unified multi-plane API

All four take a path and dispatch on its detected backend.

### `append_plane`

```python
append_plane(filepath, field, dx, dy=None, z=None, label=None,
             metadata=None, chunk_size=1024, preserve_dtype=False,
             **kwargs)
```

Append one plane (a complex `(Ny, Nx)` field) to a multi-plane
store.  Creates the store if it doesn't exist.  Constant-memory
writer — large stacks never live in RAM.  CuPy / JAX arrays are
accepted and converted to NumPy (via `to_numpy`) for storage.

- **`dx`, `dy`** — pixel pitch [m].  `dy` defaults to `dx`.
- **`z`** *(float, optional)* — axial position [m] of this plane.
- **`label`** *(str, optional)* — human-readable tag (e.g.
  `'After L1'`, `'Best focus'`).
- **`metadata`** *(dict, optional)* — additional per-plane
  attributes.
- **`chunk_size`** *(int, default 1024)* — tile size for HDF5 /
  Zarr chunking.  Smaller = better partial-load performance, more
  per-chunk overhead.
- **`preserve_dtype`** *(bool, default `False`)* — see
  [`preserve_dtype`](#storage-precision-preserve_dtype) below.  Forwarded to the
  chosen backend so a `complex64` input round-trips without being
  silently promoted to `complex128`.

The following are forwarded through `**kwargs` to the backend
(v4.16.0):

- **`swmr`** *(bool, default `True`, HDF5 only)* — enable
  Single-Writer-Multiple-Reader mode so concurrent reader processes
  can follow appends safely.  Silently dropped on the Zarr path.
- **`lock_timeout`** *(float, default `30.0`, both backends)* —
  seconds to wait for the multi-process append lock before raising
  `TimeoutError`.  See [Concurrency](#concurrency-multi-process-writes--swmr-reads)
  below.

The HDF5 path takes additional kwargs `compression='gzip'` and
`compression_opts=4` (gzip level 0-9).  **The Zarr path currently
ignores these kwargs silently** — Zarr writes at the default codec
(Blosc/LZ4) regardless of what you pass.  This is a known gap;
when writing to Zarr and needing a specific codec, build a
`numcodecs.GZip(level=4)` (or similar) and pass it explicitly via
the Zarr-native codec mechanism.  A future release will either
translate `compression='gzip'` to the matching numcodecs choice on
the Zarr path or raise `TypeError` to make the mismatch explicit.

### `load_planes`

```python
load_planes(filepath, indices=None) -> (planes, file_metadata)
```

Load multi-plane field data.

- **`indices`** *(sequence of int, optional)* — load only these
  plane indices.  `None` = all.

Returns:

- `planes` — list of dicts, one per plane.  Each has a
  `'field'` key plus all per-plane attributes (`dx`, `dy`, `z`,
  `label`, `metadata`).
- `file_metadata` — dict of group-level attributes
  (`n_planes`, `wavelength`, …).

### `list_planes`

```python
list_planes(filepath) -> (planes_info, file_metadata)
```

Same as `load_planes` but skips the field data — only the
per-plane attributes (`index`, `shape`, `label`, `dx`, `z`, …).
Use it to inspect a large file without paying the read cost.

### `load_plane_by_label`

```python
load_plane_by_label(filepath, label_substring, *, case_sensitive=False) -> dict
```

Look up the **first** plane whose `label` attribute contains the
substring.  Returns the same dict shape as one element of
`load_planes`.  Raises `KeyError` if no match.

> **Two semantics combined; watch for false-positive matches.**
> The match is `label.contains(substring)` (substring, *not*
> exact match) and `case_sensitive=False` by default.  For
> machine-generated labels (`f'plane_{i:02d}'`,
> `f'wavelength_{wl_nm}_nm'`), this can produce false-positive
> matches: searching `'focus'` matches both `'best_focus'` and
> `'focus_blur_residual'`; only the first by insertion order
> is returned.  Similarly `'tx_lens_1'` matches both `'tx_lens_1'`
> and `'tx_lens_10'`.  For exact-match lookups pass
> `f'^{label}$'` and use a deterministic naming scheme, or
> retrieve the full plane list via `load_planes(filepath)` and
> filter in Python.

### `load_plane_slice`

```python
load_plane_slice(filepath, plane_index, y_slice, x_slice) -> (E_sub, attrs)
```

Load a rectangular sub-region of one plane.  Both backends honour
chunking, so this is `O(slice size)` rather than
`O(full plane)` — important for very large grids.

*Why this exists physically.*  A single $8192\times 8192$ complex
plane is 1 GB.  If you only need the on-axis PSF core, or one
corner, chunked storage lets you read just that tile straight off
disk without ever materialising the whole gigabyte — the optical
equivalent of cropping the sensor before readout.  The returned
`attrs` is the full per-plane attribute dict (label, `dx`, `dy`,
`z`, …), so a cropped read still tells you where on the optical
axis it came from.

```python
sub, attrs = la.load_plane_slice(
    'run.h5', plane_index=3,
    y_slice=slice(512, 1536), x_slice=slice(512, 1536),
)
```

### `read_sim_metadata` / `write_sim_metadata`

```python
write_sim_metadata(filepath, metadata)
read_sim_metadata(filepath) -> dict
```

Top-level run metadata: anything you'd record in a header line
(wavelength sweep, source params, timestamp, code version).
Stored on the file's root attributes (HDF5) or the root group's
attributes (Zarr).  Nested dicts are flattened with `.` separators.

> **Flattening foot-gun.**  `{'wavelength': {'mean': 1.55e-6}}` is
> stored as the single attribute key `'wavelength.mean'`.  A
> subsequent `read_sim_metadata` returns it flat — you do not get
> the nested dict back automatically.  Avoid writing keys that
> already contain a literal `.` (e.g. file names with extensions),
> or round-tripping will reconstruct a phantom level of nesting.

`write_sim_metadata` is safe to call **before any planes have
been saved** — backend detection considers the path extension, so
calling on an empty `.zarr` path won't accidentally write an HDF5
header at that location.  A later `write_sim_metadata` call
**merges** keys into existing root attrs (replacing on conflict),
so the natural pattern is: write a single skeleton at run start,
then append a few completion-time keys (`'completed_at'`,
`'final_strehl'`, …) at run end — no need to read-modify-write the
whole dict.

### Concurrency (multi-process writes + SWMR reads)

*New in v4.16.0.*  This is a cross-cutting contract that applies to
every appender — `append_plane`, `append_plane_h5`, and the Zarr
append path all share it — so it lives in one place rather than
being repeated per function.

**The problem.**  If several worker processes each `append_plane`
to the *same* file, they would otherwise race: two appenders read
the same `n_planes`, both write to slot `plane_NN`, and one
silently clobbers the other (silent data loss).

**The fix — one bathroom key.**  Every append first acquires a
cross-process advisory lock — a sibling file `<path>.lock` sitting
right next to your data — via [`filelock`](https://pypi.org/project/filelock/)
(`filelock>=3.0`, declared in the `[hdf5]` and `[zarr]` extras).
Think of it as a **single bathroom key** passed between writers:
only one process writes at a time, nobody is lost, but it is *not*
parallel — throughput is one writer at a time.  The contract is
"no data loss", not "faster writes".

- **`lock_timeout`** *(float, default `30.0` s, both backends)* —
  how long to wait for the key before giving up.  On contention
  past the timeout, a `TimeoutError` is raised whose message points
  at the `<path>.lock` file.  A zero or negative timeout fails
  immediately.  If a previous job was `SIGKILL`-ed while holding
  the lock, the advisory state can be orphaned — inspect or delete
  the `.lock` file to recover (the lock file is otherwise harmless
  and persists between runs; deleting your data file leaves it
  behind).

**Live readers — SWMR.**  Separately, HDF5 **SWMR**
(Single-Writer-Multiple-Reader) lets a live dashboard or monitoring
process *watch planes appear in real time* without crashing on a
half-written file.  With `swmr=True` (the default) the writer opens
the file with `libver='latest'` and flips `swmr_mode = True` after
the `planes` group exists, so a reader can do:

```python
import h5py
with h5py.File('run.h5', 'r', swmr=True, libver='latest') as f:
    n = f['planes'].attrs['n_planes']   # grows as the writer appends
```

Multiple readers plus one writer can coexist.  Set `swmr=False`
only to interoperate with pre-HDF5-1.10 readers — that drops the
concurrent-reader guarantee (the filelock still serialises
writers).  SWMR is **HDF5-only**; the `swmr` kwarg is silently
dropped on the Zarr path.

*Reach for this* when a long sweep writes planes from a process
pool while you monitor progress, or when you fan a design study out
across machines that all append to one shared archive.  Single-
process callers see no behaviour change — the lock is uncontended
and adds < 1 ms per append.

### Storage precision (`preserve_dtype`)

By default every save/append coerces the field to **`complex128`**
on disk (two `float64`s — real + imaginary — so **16 bytes per
pixel**).  Pass `preserve_dtype=True` to instead store the field at
its *native* precision, so a `complex64` input round-trips as
`complex64`:

> **Rule of thumb.**  `complex64` (single precision) **halves** disk
> size and is fine for visualising or further propagating most
> beams — the relative error is $\sim 10^{-7}$, far below typical
> beam-shaping tolerances.  Keep `complex128` (the default, i.e.
> `preserve_dtype=False`, or explicitly `preserve_dtype=True` on a
> `complex128` array) when you will do precision-sensitive analysis
> — wavefront-error fitting, energy-conservation checks, anything
> where the last few digits matter.

`preserve_dtype` is accepted by [`save_field_h5`](#save_field_h5),
[`save_planes_h5`](#save_planes_h5),
[`save_jones_field_h5`](#save_jones_field_h5--load_jones_field_h5),
[`append_plane_h5`](#append_plane_h5), and the unified
[`append_plane`](#append_plane).  Added in v4.13.0.

### Provenance stamping (`lumenairy_version`)

*New in v4.15.0.*  Every dataset and group written by this module
carries a `lumenairy_version` attribute recording the library
version that wrote it.  This lets a future reader distinguish data
written by different releases — useful for migration paths around
schema changes, or to flag data produced by a known-buggy version.
The stamp is visible in [`list_h5_contents`](#list_h5_contents)
output and survives into the dicts returned by
[`read_sim_metadata`](#read_sim_metadata--write_sim_metadata) /
[`load_planes`](#load_planes).  Multi-version archives stay
resolvable: the group-level stamp records the *creating* version,
while each plane carries the version that wrote *that* plane.

---

## HDF5-specific helpers

These never auto-dispatch.  Use them when you want HDF5 specifically
(compression knobs, single-field layout) and you know the file is
HDF5.  All require `h5py` (`[hdf5]` extra).  Like the unified API,
`save_field_h5` / `load_field_h5` / `save_planes_h5` /
`load_planes_h5` accept CuPy / JAX field arrays and convert them via
`to_numpy` before writing — you don't have to move a GPU field back
to the host yourself.

### `save_field_h5`

```python
save_field_h5(filepath, E, dx, dy=None, wavelength=None, label=None,
              metadata=None, compression='gzip', compression_opts=4,
              preserve_dtype=False)
```

Save a single complex field to a one-shot `.h5` file.  Stored
under `/field`.  See [`preserve_dtype`](#storage-precision-preserve_dtype) for the
`complex64`-vs-`complex128` storage-precision behaviour.

### `load_field_h5`

```python
load_field_h5(filepath) -> (E, metadata)
```

Inverse of `save_field_h5`.  If the file has no `/field` dataset
(e.g. it is a multi-plane container), raises `KeyError` whose
message names the file and redirects you to `load_planes` — the
error is self-documenting.

### `save_planes_h5`

```python
save_planes_h5(filepath, planes, wavelength=None, metadata=None,
               compression='gzip', compression_opts=4,
               preserve_dtype=False)
```

Save a **list** of planes in one shot (vs. `append_plane_h5`'s
incremental writer).  `planes` is a list of dicts each with
`'field'`, `'dx'`, optional `'dy'`, `'z'`, `'label'`, plus extras.
A per-plane `'wavelength'` key (4.0+) survives the round-trip and
**overrides** the run-level `wavelength` on load — handy for
chromatic-design runs where different planes were propagated at
different wavelengths.  See [`preserve_dtype`](#storage-precision-preserve_dtype).

### `load_planes_h5`

```python
load_planes_h5(filepath, indices=None) -> (planes, file_metadata)
```

HDF5-specific equivalent of the unified `load_planes`.

### `save_jones_field_h5` / `load_jones_field_h5`

```python
save_jones_field_h5(filepath, jones_field, wavelength=None,
                    label=None, metadata=None,
                    compression='gzip', compression_opts=4,
                    preserve_dtype=False)
load_jones_field_h5(filepath) -> (JonesField, metadata)
```

Persist a polarized field.  Stored as `/jones/Ex` + `/jones/Ey`
with shared grid attributes on the parent group.

```python
import lumenairy as la
# Save a JonesField after applying a quarter-wave plate.
jf = la.JonesField(Ex=E_x, Ey=E_y, dx=5e-6)
jf_qwp = la.apply_quarter_wave_plate(jf, angle=np.pi / 4)
la.save_jones_field_h5('qwp_out.h5', jf_qwp,
                       wavelength=1.31e-6,
                       label='post_qwp',
                       metadata={'source': 'linear_x'})

# Reload later.
jf_loaded, meta = la.load_jones_field_h5('qwp_out.h5')
assert jf_loaded.Ex.shape == jf.Ex.shape
```

### `append_plane_h5`

```python
append_plane_h5(filepath, field, dx, dy=None, z=None, label=None,
                metadata=None, compression='gzip',
                compression_opts=4, chunk_size=1024,
                preserve_dtype=False, swmr=True, lock_timeout=30.0)
```

HDF5-specific append.  Same semantics as `append_plane` but with
the explicit compression knobs exposed.  `preserve_dtype`,
`swmr`, and `lock_timeout` carry the same meaning as on
[`append_plane`](#append_plane); see
[`preserve_dtype`](#storage-precision-preserve_dtype) and
[Concurrency](#concurrency-multi-process-writes--swmr-reads).  The
write is atomic at the slot level (the `n_planes` counter is
reserved *before* the dataset is created and rolled back on
failure), so a mid-append crash never strands a slot or silently
clobbers a neighbour.

### `list_h5_contents`

```python
list_h5_contents(filepath) -> dict
```

Inspect what's actually inside an HDF5 file (single field?
multi-plane group? Jones field? all three?).  Useful when you've
inherited a file and aren't sure what wrote it.  Among the printed
attributes is the [`lumenairy_version`](#provenance-stamping-lumenairy_version)
stamp on each dataset/group, so you can also see *which release*
produced the data.

---

## `TempFieldStore`

```python
class TempFieldStore:
    def __init__(self, prefix='op_temp_'): ...
    def store(self, field, dx=None) -> str  # returns handle
    def load(self, handle) -> ndarray
    def load_slice(self, handle, *slices) -> ndarray
    def cleanup(self): ...
    def __enter__(self), __exit__(self, *args)
```

Context-managed scratch HDF5 store.  Drops large complex fields to
disk (uncompressed for speed, chunked for partial loads) and gives
you a string handle to `load()` them back later.  The handle
is the dataset name within the temp file, e.g. `'tmp_0001'` —
opaque to most users, but inspect-able with `h5py` if you need to
debug.  The temp file is deleted on context exit.

**Disk usage.**  TempFieldStore writes complex128 fields
uncompressed for speed.  The arithmetic is the whole table: a
`complex128` pixel is **16 bytes** (two `float64`s, real +
imaginary), so disk per field $= N_y \times N_x \times 16$ bytes.
Doubling the grid edge quadruples both pixel count and disk — which
is why an 8K field is $64\times$ a 1K field.

| Grid | Per-field disk |
|---|---|
| 1024² | 16 MB |
| 2048² | 64 MB |
| 4096² | 256 MB |
| 8192² | 1 GB |

A long `apply_real_lens_traced` run on 8K grids can produce tens
of GB of scratch.  The default `prefix='op_temp_'` writes to the
OS temp directory (`tempfile.gettempdir()`), which on Linux is
often a small in-memory `/tmp`.  For large workflows pass a
`prefix=` path on a larger volume:

```python
with la.TempFieldStore(prefix='/mnt/scratch/op_temp_') as store:
    ...
```

```python
import numpy as np, lumenairy as la

with la.TempFieldStore() as store:
    h1 = store.store(big_field_a, dx=2e-6)   # frees the array from RAM
    h2 = store.store(big_field_b, dx=2e-6)

    # ... do other memory-hungry work ...

    a = store.load(h1)
    b_corner = store.load_slice(h2, slice(0, 512), slice(0, 512))
# temp file removed here
```

Reach for this to keep peak RAM bounded when a workflow must hold
several large complex fields live at once on very large grids —
park the ones you are not actively touching on disk and reload them
on demand.

---

## `replay_run`

```python
replay_run(filepath, *, label_prefix=None,
             wavelength=None, method=None) -> PropagationResult
```

Reconstruct a [[`PropagationResult`|Function-Reference-Propagation]]
from a saved multi-plane archive in **one call** — the read-side
mirror image of an `append_plane` loop.  Physically: it rewinds the beam-movie back
into a single object you can re-plot, diff, or feed downstream,
without re-running the simulation that produced it.

**What it actually does**, step by step (the implementation is
mechanical — no hidden state):

1. Calls [`list_planes`](#list_planes) to enumerate the archive.
2. If `label_prefix` is given, keeps only planes whose stored
   `label` **starts with** that prefix
   (`label.startswith(label_prefix)`).
3. Sorts the survivors by their stored `index`.
4. Bulk-loads the field arrays via [`load_planes`](#load_planes).
5. Packs everything into a `PropagationResult` and returns it.

The returned `PropagationResult` is populated as follows:

- **`.field`** — the **last** plane (the exit-plane field, by
  convention).
- **`.dx`** — the last plane's `dx`.
- **`.history`** — *every* selected plane as a list of
  `(label, field, dx)` 3-tuples, in index order.
- **`.wavelength`** — `float(wavelength or 0.0)`; defaults to
  `0.0` because the store carries no per-plane wavelength attribute
  to recover (pass `wavelength=` to stamp one onto the result).
- **`.method`** — `method or 'replay'` (defaults to the literal
  `'replay'`).
- **`.metadata`** — `{'source': str(filepath)}`.

> **No prescription is read, resolved, or attached.**  `replay_run`
> works purely from the stored plane fields and their `label` / `dx`
> / `index` attributes.  It never reads an "embedded prescription",
> never emits a warning when one is absent, and `PropagationResult`
> has no `prescription` attribute at all.  If a downstream analysis
> needs an optical prescription, supply it separately — it is not
> recoverable from a plane archive.

If **no** plane survives the filter, you get back a well-formed but
empty `PropagationResult`: `.field` is a `(0, 0)` `complex128`
array, `.dx = 0.0`, `.history = []`, and `.wavelength` / `.method`
as above.  (It does not raise.)

* `label_prefix` *(str, optional)* — keep only planes whose `label`
  starts with this prefix (e.g. `'tx_'` to load only the TX-leg
  planes, or `'mhs'` to pull the MHS-only planes out of a mixed
  run).
* `wavelength` *(float, optional)* — stamped onto the result's
  `.wavelength` via `float(wavelength or 0.0)`.  Because storage
  carries no per-plane wavelength, this is the *only* way to give
  the replayed result a meaningful wavelength.
* `method` *(str, optional)* — free-form method tag for the result
  (e.g. `'mhs'`, `'system'`); defaults to `'replay'`.

This is the read-side end of the pipeline written by
`MhsPipeline.run(store=...)`,
`propagate_through_system(store=...)`, and any
`design_optimize(plane_logger=...)` that wires a logger calling
`append_plane`.  It is used in the GUI's "Load saved run" flow
(Wave Optics dock) and in the validation suite as the read-side
counterpart to `append_plane`.

---

## End-to-end example

A minimal multi-plane archive of a TX simulation, read back later:

```python
import numpy as np
import lumenairy as la

# Pick a backend (or accept the default 'hdf5')
la.set_storage_backend('hdf5')
out_path = f'tx_run{la.default_extension()}'

# Write top-level metadata first (wavelength sweep, source params, ...)
la.write_sim_metadata(out_path, {
    'wavelength': 1550e-9,
    'source': {'kind': 'gaussian', 'sigma': 1.0e-3},
    'design': 'TX_ROWAN',
    'commit': 'a1b2c3d',
})

# Append planes as the simulation runs
for i, (z, E) in enumerate(zip(z_values, fields)):
    la.append_plane(
        out_path, E, dx=5e-6, z=z,
        label=f'plane_{i:02d}',
        metadata={'iteration': i},
    )

# Later, in a different process / notebook:
infos, header = la.list_planes(out_path)
print(f'{len(infos)} planes, λ = {header["wavelength"]*1e9:.0f} nm')

# Load just the best-focus plane
best = la.load_plane_by_label(out_path, 'best_focus')
E_best = best['field']

# Load a region of plane 12
E_corner, attrs = la.load_plane_slice(out_path, 12,
                                       slice(0, 1024), slice(0, 1024))
```

Switching to Zarr is a one-line change:

```python
la.set_storage_backend('zarr')
out_path = f'tx_run{la.default_extension()}'   # now '.zarr'
# ... rest is identical ...
```

---

## Backwards-compatible aliases

A few functions exist under both their canonical names and older
`_store` / `_metadata` aliases for backwards compatibility:

| Canonical | Alias |
|---|---|
| `list_planes` | `list_planes_store` |
| `load_plane_by_label` | `load_plane_by_label_store` |
| `load_plane_slice` | `load_plane_slice_store` |
| `write_sim_metadata` | `write_metadata` |
| `read_sim_metadata` | `read_metadata` |

Both forms are exported from the top-level package; new code
should prefer the canonical names.

---

## See also

- [[Function Reference Lenses]] — typical producer of multi-plane
  output (one plane per surface, plus image plane).
- [[Function Reference Polarization]] — `JonesField` is the input
  to `save_jones_field_h5`.
- [[Function Reference Through-Focus|Function-Reference-Through-Focus]] — `ThroughFocusResult` is
  pickle-friendly and can also be written via `write_sim_metadata`
  for plain-attribute archives.
- The `lumenairy.memory` module (`set_max_ram`, `pick_batch_size`)
  for memory-aware batching that pairs naturally with
  `append_plane` for constant-memory writers.
- For round-trip / cross-backend tests, see `validation/io/test_io.py`
  and `tests/unit/test_audit_io.py` in the repo; the multi-process
  concurrency contract is exercised by
  `tests/unit/test_v4_16_0_agent_b_multiprocess_storage.py`.
