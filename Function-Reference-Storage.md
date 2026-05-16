# Function Reference — Storage (HDF5 / Zarr)

The `lumenairy.storage` module is a unified persistence layer for
optical fields, multi-plane stacks, Jones (polarized) fields, and
simulation metadata.  It speaks two backends — **HDF5** (`.h5`) and
**Zarr** (`.zarr`) — through a single auto-dispatching API so you
can swap between them by changing one line, or pick the right
format per file.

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
| Read / write top-level run metadata | [`read_sim_metadata`](#read_sim_metadata), [`write_sim_metadata`](#write_sim_metadata) |
| Save a single field | [`save_field_h5`](#save_field_h5) |
| Save a JonesField (polarized) | [`save_jones_field_h5`](#save_jones_field_h5) |
| Append one plane explicitly to HDF5 | [`append_plane_h5`](#append_plane_h5) |
| Inspect contents of an HDF5 file | [`list_h5_contents`](#list_h5_contents) |
| Scratch field store for OOM-prone workflows | [`TempFieldStore`](#tempfieldstore) |

The unified-dispatch functions (`append_plane`, `load_planes`,
etc.) auto-detect the backend in this order:

1. If the file/directory exists, inspect it.
2. Otherwise, look at the path extension (`.zarr` → zarr).
3. Fall back to the current `_BACKEND` (set via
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
extension hint.  `backend` is `'hdf5'` (default) or `'zarr'`.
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
import lumenairy as lm
out = f'run_{label}{lm.default_extension()}'
```

---

## Unified multi-plane API

All four take a path and dispatch on its detected backend.

### `append_plane`

```python
append_plane(filepath, field, dx, dy=None, z=None, label=None,
             metadata=None, chunk_size=1024, **kwargs)
```

Append one plane (a complex `(Ny, Nx)` field) to a multi-plane
store.  Creates the store if it doesn't exist.  Constant-memory
writer — large stacks never live in RAM.

- **`dx`, `dy`** — pixel pitch [m].  `dy` defaults to `dx`.
- **`z`** *(float, optional)* — axial position [m] of this plane.
- **`label`** *(str, optional)* — human-readable tag (e.g.
  `'After L1'`, `'Best focus'`).
- **`metadata`** *(dict, optional)* — additional per-plane
  attributes.
- **`chunk_size`** *(int, default 1024)* — tile size for HDF5 /
  Zarr chunking.  Smaller = better partial-load performance, more
  per-chunk overhead.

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

```python
sub, attrs = lm.load_plane_slice(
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

---

## HDF5-specific helpers

These never auto-dispatch.  Use them when you want HDF5 specifically
(compression knobs, single-field layout) and you know the file is
HDF5.  All require `h5py` (`[hdf5]` extra).

### `save_field_h5`

```python
save_field_h5(filepath, E, dx, dy=None, wavelength=None, label=None,
              metadata=None, compression='gzip', compression_opts=4)
```

Save a single complex field to a one-shot `.h5` file.  Stored
under `/field`.

### `load_field_h5`

```python
load_field_h5(filepath) -> (E, metadata)
```

Inverse of `save_field_h5`.  Raises `KeyError` with the message
`'file is a multi-plane container; use load_planes()'` if the
file is a multi-plane container — the redirect is self-documenting.

### `save_planes_h5`

```python
save_planes_h5(filepath, planes, wavelength=None, metadata=None,
               compression='gzip', compression_opts=4)
```

Save a **list** of planes in one shot (vs. `append_plane_h5`'s
incremental writer).  `planes` is a list of dicts each with
`'field'`, `'dx'`, optional `'dy'`, `'z'`, `'label'`, plus extras.

### `load_planes_h5`

```python
load_planes_h5(filepath, indices=None) -> (planes, file_metadata)
```

HDF5-specific equivalent of the unified `load_planes`.

### `save_jones_field_h5` / `load_jones_field_h5`

```python
save_jones_field_h5(filepath, jones_field, wavelength=None,
                    label=None, metadata=None,
                    compression='gzip', compression_opts=4)
load_jones_field_h5(filepath) -> (JonesField, metadata)
```

Persist a polarized field.  Stored as `/jones/Ex` + `/jones/Ey`
with shared grid attributes on the parent group.

```python
import lumenairy as lm
# Save a JonesField after applying a quarter-wave plate.
jf = lm.JonesField(Ex=E_x, Ey=E_y, dx=5e-6, wavelength=1.31e-6)
jf_qwp = lm.apply_quarter_wave_plate(jf, angle=np.pi / 4)
lm.save_jones_field_h5('qwp_out.h5', jf_qwp,
                        label='post_qwp',
                        metadata={'source': 'linear_x'})

# Reload later.
jf_loaded, meta = lm.load_jones_field_h5('qwp_out.h5')
assert jf_loaded.Ex.shape == jf.Ex.shape
```

### `append_plane_h5`

```python
append_plane_h5(filepath, field, dx, dy=None, z=None, label=None,
                metadata=None, compression='gzip',
                compression_opts=4, chunk_size=1024)
```

HDF5-specific append.  Same semantics as `append_plane` but with
the explicit compression knobs exposed.

### `list_h5_contents`

```python
list_h5_contents(filepath) -> dict
```

Inspect what's actually inside an HDF5 file (single field?
multi-plane group? Jones field? all three?).  Useful when you've
inherited a file and aren't sure what wrote it.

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
format is an HDF5 dataset path within the temp file, e.g.
`'/scratch/field_0001'` — opaque to most users, but inspect-able
with `h5py` if you need to debug.  The temp file is deleted on
context exit.

**Disk usage.**  TempFieldStore writes complex128 fields
uncompressed for speed.  Rule of thumb:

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
with lm.TempFieldStore(prefix='/mnt/scratch/op_temp_') as store:
    ...
```

```python
import numpy as np, lumenairy as lm

with lm.TempFieldStore() as store:
    h1 = store.store(big_field_a, dx=2e-6)   # frees the array from RAM
    h2 = store.store(big_field_b, dx=2e-6)

    # ... do other memory-hungry work ...

    a = store.load(h1)
    b_corner = store.load_slice(h2, slice(0, 512), slice(0, 512))
# temp file removed here
```

This is what `apply_real_lens_traced`'s parallel-amplitude path
uses internally to keep peak RAM bounded on very large grids.

---

## `replay_run`

```python
replay_run(filepath, *, label_prefix=None,
             wavelength=None, method=None) -> PropagationResult
```

Reconstruct a complete `PropagationResult` from a saved
multi-plane archive in one call.  Reads every plane from the
archive, resolves the embedded prescription (saved by
`append_plane`), and returns a populated result object ready for
re-analysis.

> **Archives without an embedded prescription** (e.g. produced by
> third-party tools or pre-existing files that never went through
> `append_plane`) trigger a `RuntimeWarning` from `replay_run` and
> return a `PropagationResult` with `prescription=None`.
> Downstream analyses that consult the prescription (e.g.
> `eval_image_plane_wfe` on the result) will then either re-derive
> what they need from the field data or raise a clear error.  To
> add a prescription to an existing archive in place, open it,
> attach `prescription` to the file's root group metadata via
> `write_sim_metadata`, and re-save.

* `label_prefix` — filter planes by an optional prefix
  (e.g., `'tx_'` to load only the TX-leg planes).
* `wavelength`, `method` — override the metadata's
  `wavelength` / propagation `method` if the saved values are
  missing or you want to re-interpret the planes under a
  different convention.

> **Interaction between `label_prefix` and `wavelength` /
> `method`.**  The filtering and the override are independent:
> the prefix selects which planes get loaded; the
> `wavelength` / `method` overrides apply to *every* loaded plane
> after selection.  In particular, an override is unconditional —
> if the saved metadata disagreed plane-to-plane (which can
> happen on a multi-wavelength archive saved with different
> per-plane attrs) the override silently flattens the variation.
> If you need plane-specific overrides, load planes individually
> via `load_plane_by_label` (which preserves per-plane metadata)
> and rebuild the `PropagationResult` by hand.

Used in the GUI's "Load saved run" flow (Wave Optics dock) and
in the validation suite as the read-side counterpart to
`append_plane`.

---

## End-to-end example

A minimal multi-plane archive of a TX simulation, read back later:

```python
import numpy as np
import lumenairy as lm

# Pick a backend (or accept the default 'hdf5')
lm.set_storage_backend('hdf5')
out_path = f'tx_run{lm.default_extension()}'

# Write top-level metadata first (wavelength sweep, source params, ...)
lm.write_sim_metadata(out_path, {
    'wavelength': 1550e-9,
    'source': {'kind': 'gaussian', 'sigma': 1.0e-3},
    'design': 'TX36',
    'commit': 'a1b2c3d',
})

# Append planes as the simulation runs
for i, (z, E) in enumerate(zip(z_values, fields)):
    lm.append_plane(
        out_path, E, dx=5e-6, z=z,
        label=f'plane_{i:02d}',
        metadata={'iteration': i},
    )

# Later, in a different process / notebook:
infos, header = lm.list_planes(out_path)
print(f'{len(infos)} planes, λ = {header["wavelength"]*1e9:.0f} nm')

# Load just the best-focus plane
best = lm.load_plane_by_label(out_path, 'best_focus')
E_best = best['field']

# Load a region of plane 12
E_corner, attrs = lm.load_plane_slice(out_path, 12,
                                       slice(0, 1024), slice(0, 1024))
```

Switching to Zarr is a one-line change:

```python
lm.set_storage_backend('zarr')
out_path = f'tx_run{lm.default_extension()}'   # now '.zarr'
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
- `validation/test_storage.py` and `validation/test_zarr.py` in
  the repo for round-trip tests across backends.
