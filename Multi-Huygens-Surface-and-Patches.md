# Multi-Huygens-Surface (MHS) Pipeline and Subaperture Patches

This page covers **two distinct subsystems** that are easy to confuse
because both break a hard propagation problem into smaller, more
tractable pieces — but they cut the problem along *different axes*:

* **MHS pipeline** (`lumenairy.propagators.mhs`) chains propagators
  **along the optical axis (z)**. Each link spans from one flat
  *Huygens surface* to the next, and you can use a different propagator
  in each link (ASM through free space, GBD/Maslov through a thick
  lens, a hard-aperture mask, HFPI through a stop). It is the
  bookkeeping that keeps those hand-offs phase-aligned.

* **Subaperture / patch decomposition**
  (`lumenairy.propagators.subaperture`) splits a single wide
  **transverse field** into overlapping spatial **patches**, fits a
  *local* asymptotic polynomial per patch, propagates each
  independently, and stitches the outputs back together with a
  partition-of-unity blend.

> **Two subsystems, one page.** These were merged on an earlier wiki
> page and the merge bred a fictional API. They are genuinely separate
> modules with separate `__all__` lists, and a future pass should split
> this into **"Multiple Huygens Surface (MHS) Pipeline"** and
> **"Subaperture / Patch Decomposition"** pages. Until then they are
> documented side by side below, clearly partitioned.

[← back to Function Reference](Function-Reference)

---

## Part A — The MHS Pipeline (axis-chaining)

### When to reach for MHS

Use the MHS pipeline when **one global propagator cannot span your
system** because the light passes through physically different regimes
in sequence: a stretch of free space, then a thick refractive lens,
then a hard aperture, then more free space. No single method is good at
all of those at once — ASM breaks down at a refractive interface, a
ray trace loses diffraction at the aperture, GBD wants a smooth pupil.

**Physical picture.** Think of a long optical bench broken into *rooms*
by glass walls. Each *wall* is a Huygens surface — a flat plane where
the field is sampled onto a shared pixel grid. Inside each *room* the
light is propagated with whatever method fits that room (free space
with ASM, a thick lens with GBD/Maslov, an aperture with a mask). At
each wall the field is read off, handed to the next room, and used as
that room's new source. MHS is the bookkeeping that keeps every
hand-off phase-aligned: **all surfaces share the same pixel-centred
grid convention** so coherent overlays line up to the pixel.

| Scenario | Why MHS |
|---|---|
| My system has natural planes along z (an intermediate image, a pupil, a stop) each best handled by a different propagator | **MhsPipeline** — one subdomain per region |
| Free-space lead-in + lens prescription + free-space lead-out | `MhsPipeline.from_prescription(..., method='gbd')` — the 3-link convenience |
| A thick lens immediately followed by a hard aperture and more free space | Chain `prescription_subdomain` → `aperture_subdomain` → `asm_subdomain` |
| Pure free-space propagation, one plane to one plane | Plain ASM — no pipeline needed |
| Through diffractive elements that mix the field globally | MHS planes assume each region is a clean hand-off; for DOEs propagate orders separately |

### Building blocks

The pipeline is assembled from three dataclasses plus four subdomain
builders, all exported at top level (`la.HuygensSurface`, etc.):

* **`HuygensSurface(z, Ny, Nx, dx, centre=(0.0, 0.0), label='')`** —
  one flat sampling plane. `z` is the axial position [m], `dx` the
  (isotropic) pitch, `centre` the transverse grid centre.
  `.grid()` returns the `(X, Y)` meshgrid using the library-wide
  **pixel-centred** convention `(arange(N) - N/2) * dx + centre`, the
  same grid ASM / Fresnel / sources use, so phases stay aligned across
  hand-offs.

* **`MhsSubdomain(propagator, in_surface, out_surface, kwargs={}, label='')`**
  — one link of the chain. `propagator` is any callable with the
  signature `f(E_in, in_surface, out_surface, **kwargs) -> E_out`,
  mapping the field on `in_surface` to the field on `out_surface`.

* **`MhsPipeline(subdomains)`** — composes the links and applies them
  in order. It `_validate()`s that each subdomain's `out_surface`
  matches the next subdomain's `in_surface` grid (z, Ny, Nx, dx), so a
  grid mismatch fails loudly at construction time instead of silently
  corrupting a downstream field.

The four **subdomain builders** in `mhs.py` each return an
`MhsSubdomain`. These build **propagation-axis links**, not per-patch
fidelity variants:

* **`asm_subdomain(in_surface, out_surface, *, wavelength, bandlimit=True)`**
  — Angular-Spectrum free-space leg. ASM preserves grid pitch, so it
  raises `ValueError` if `in_surface.dx != out_surface.dx`.
* **`aperture_subdomain(in_surface, aperture_radius, *, shape='circular', centre=(0.0, 0.0))`**
  — a zero-thickness operator link (`out_surface is in_surface`) that
  multiplies the field by a hard `'circular'` or `'square'` mask.
* **`gbd_freespace_subdomain(in_surface, out_surface, *, wavelength, waist_factor=1.0, sample_step=1, chunk_beamlets=4096)`**
  — Gaussian-Beamlet-Decomposition free-space leg; honours the
  output surface's grid / pitch / centre natively.
* **`prescription_subdomain(in_surface, out_surface, prescription, *, wavelength, method='maslov', **method_kwargs)`**
  — propagates through a full lens prescription via the dispatcher
  (`la.propagate`). `method` is one of `'gbd'`, `'hf'`, `'hfpi'`,
  `'maslov'`.

> **Maslov grid constraint (v5.2.3).** The `'maslov'` kernel requires a
> **square** input grid (`Ny == Nx`) and square pixels; if `out_surface`
> declares a different grid, the subdomain runs maslov natively on the
> input grid and then `resample_field`s onto `out_surface`,
> re-normalising power across the resample. A non-square input or
> output raises at construction time. By contrast `'gbd'` / `'hfpi'` /
> `'hf'` sample the requested output grid natively (Bluestein chirp-Z /
> HFPI integration), so prefer those when the resample's edge
> interpolation error is unacceptable.

### `MhsPipeline.from_prescription` — the common case

The "free-space lead-in + lens + free-space lead-out" pattern is so
common it has a constructor:

```python
import lumenairy as la

presc = la.make_singlet(
    R1=50e-3, R2=float('inf'), d=4e-3, glass='N-BK7', aperture=10e-3,
)

pipe = la.MhsPipeline.from_prescription(
    presc, wavelength=633e-9, dx=10e-6, Ny=64, Nx=64,
    pre_distance=5e-3, post_distance=5e-3, method='gbd',
    sample_step=4, chunk_beamlets=128,
)
# -> 3 subdomains: asm -> prescription[gbd] -> asm
```

`from_prescription` places four surfaces (`input`, `pre-lens`,
`post-lens`, `output`) and inserts an ASM leg only when
`pre_distance > 0` / `post_distance > 0`. Set `post_distance` to the
back focal length to land the output plane on the image plane. Extra
`**method_kwargs` (`sample_step`, `chunk_beamlets`, ...) flow to the
lens propagator.

### Running, checkpointing, storing, and replay

`MhsPipeline.run` is the executor:

```python
MhsPipeline.run(
    E_in,
    return_intermediate=True,   # list of (HuygensSurface, field) per plane
    checkpoint=None,            # cb(idx, surface, field) after every link
    store=None,                 # path -> append each plane to a Zarr/HDF5 store
    label_prefix='mhs',         # per-plane key prefix in the store
    return_result=False,        # True -> PropagationResult with full history
    wavelength=0.0,             # metadata for the PropagationResult
)
```

* With the default `return_intermediate=True` you get a list of
  `(surface, field)` tuples — the field sampled at *every* Huygens
  surface, input plane included.
* `return_intermediate=False` returns only the final-plane `ndarray`.
* `return_result=True` returns a
  [`PropagationResult`](Function-Reference-Storage) whose `.history` is
  a list of `(label, field, dx)` for every surface and whose
  `.labels()` lists the plane labels.
* `checkpoint(idx, surface, field)` fires after each link (and once for
  the input plane at `idx=0`) — handy for progress bars or custom
  persistence.
* `store=<path>` appends each plane to a unified Zarr/HDF5 store (via
  `lumenairy.io.storage.append_plane`); each key is
  `f"{label_prefix}_{idx:03d}_{surface.label or 'plane'}"`.

The store closes the loop with **`replay_run`**, which reads every
saved plane back into a `PropagationResult` without re-running the
simulation — see `examples/05_mhs_pipeline_with_replay.py`:

```python
final = pipe.run(
    src.E, return_intermediate=False,
    checkpoint=log_cb, store=store_path, label_prefix='example5',
)

result = la.replay_run(store_path, label_prefix='example5',
                       wavelength=633e-9, method='mhs-replay')
result.labels()                          # plane labels, in write order
err = float(np.max(np.abs(result.field - final)))   # ~0: replay == live exit plane
```

`replay_run(filepath, *, label_prefix=None, wavelength=None, method=None)`
returns a `PropagationResult` whose `.field` is the **last** plane
(the exit field by convention) and whose `.history` carries every plane
as `(label, field, dx)`.

---

## Part B — Subaperture / Patch Decomposition (field-splitting)

### When to reach for patches

Use subaperture decomposition when your **field is wide** and a single
asymptotic fit degrades toward the edges. The
[asymptotic propagator](Phase-Space-Asymptotic-Propagator) represents
the output as a stationary-phase integral driven by a global Chebyshev
polynomial fit of the system's ray map. That single fit assumes one
polynomial of total degree `poly_order` can describe the whole
source-plus-pupil domain — true near the axis, but it drifts at the
edges.

**Physical picture.** Fitting one global polynomial to a wide field is
like trying to fit a single parabola to an entire wide image: it is
accurate near the axis and drifts at the edges, because the lens
*looks like a different lens* for each off-axis source point (different
chief ray, different aberration content, different effective ABCD).
Splitting the source into patches and fitting each patch locally is
like giving every field point its own custom local lens model; the
overlap-blend then stitches them so there are no visible seams. The
cost trade is one polynomial fit **per patch** instead of one global
fit. (Physics-VII §7 puts it as: *a camera lens is not really one
lens* — to a ray heading for the frame corner it behaves like a
different, more-aberrated lens than on-axis.)

| Scenario | Why patches |
|---|---|
| My field is wide and a single asymptotic fit's residual grows toward the edges | **`propagate_subaperture_asymptotic`** — per-patch local fits |
| Wide-FOV imaging where the same lens behaves like a different ABCD at different object points | One patch per object-point neighbourhood |
| Off-axis chief-ray fan / multi-emitter TX plane | A patch grid covering the field; per-patch local fit centred on each region |
| A single on-axis beam through a lens | A single global fit + `propagate_modal_asymptotic` — no patches needed |
| Highly mixing diffractive surfaces (a DOE spreading power across the whole field) | Patches assume each output region comes mostly from a small input region; propagate orders separately and sum |

### Quickstart

`propagate_subaperture_asymptotic` builds its **own** patch grid
internally from `n_patches`, `source_box_half`, and `patch_overlap` —
you do not pass a `PatchGrid`. It returns a **bare `ndarray`**
`(Ny, Nx)` complex field (no result object, no `.E_out`):

```python
import numpy as np
import lumenairy as la

# A singlet imaging an off-axis object.
presc = la.make_singlet(R1=5.16e-3, R2=float('inf'), d=2e-3,
                        glass='N-BK7', aperture=4e-3)
presc['object_distance'] = 30e-3

N, dx, lam = 32, 5e-6, 633e-9
x = (np.arange(N) - N / 2 + 0.5) * dx
X, Y = np.meshgrid(x, x, indexing='xy')
E_in = np.exp(-(X * X + Y * Y) / (30e-6) ** 2).astype(np.complex128)

E_out = la.propagate_subaperture_asymptotic(
    E_in, dx, presc,                 # prescription is the 3rd positional
    wavelength=lam,                  # wavelength is keyword-only
    n_patches=(2, 2),                # (n_y, n_x) patches
    source_box_half=40e-6,           # per-patch source half-width [m]
    pupil_box_half=2e-3,
    n_field=6, n_pupil=6, poly_order=4,
)
# E_out is an (N, N) complex ndarray — coherently recombined output.
```

Full signature (keyword-only after `prescription`):

```python
propagate_subaperture_asymptotic(
    E_in, dx, prescription, *,
    wavelength,
    output_grid=None, output_dx=None, output_centre=(0.0, 0.0),
    source_box_half=50e-6, pupil_box_half=0.05,
    n_field=8, n_pupil=8, poly_order=6,
    n_patches=(3, 3), patch_overlap=0.25, edge_smoothness=0.15,
    source_lg_p_max=3, source_lg_ell_max=3,
    source_lg_amp_threshold=1e-6,
) -> np.ndarray
```

### What the function actually does

For each patch it:

1. Fits a **local** canonical polynomial with
   `fit_canonical_polynomials(..., source_centre=(cx_i, cy_i))` — the
   Chebyshev grid is centred on *that* patch's object-plane footprint,
   so off-axis patches get their own chief-ray fit (not a copy of the
   on-axis fit).
2. **Projects the actual `E_in`** onto a Laguerre-Gaussian basis per
   patch via `decompose_lg`, bounded by
   `source_lg_p_max` / `source_lg_ell_max` and thresholded by
   `source_lg_amp_threshold`. Structured inputs (off-axis Gaussian,
   vortex, Airy) are preserved — they are *not* replaced by a unit
   fundamental Gaussian.
3. Estimates the source waist from the field via `beam_d4sigma`
   (falling back to `source_box_half / 2` if the moment diverges).
4. Propagates with `propagate_modal_asymptotic` onto the global output
   grid.
5. Recombines the per-patch fields with the partition-of-unity blend
   below.

It also probes the system ABCD (`system_abcd_prescription`) to find the
**paraxial magnification**, and uses it to map each source-plane patch
centre / half-width onto its **image-plane footprint** for the blend
(via the `image_centres` / `image_half_widths` kwargs of
`combine_patch_fields`). For a unit-magnification system the mapped
centres equal the source-plane centres bit-for-bit, so legacy numerics
are preserved exactly. If the ABCD probe fails (degenerate /
coord-break-heavy prescriptions), the function emits a `UserWarning`
and falls back to source-plane centres — reliable only for
unit-magnification, no-tilt geometries.

### Patch construction primitives (build-it-yourself)

If you want to drive the blend yourself (e.g. for HFPI/GBD subaperture
modes, or to weight an external metric by the patch support), the
module exposes three public primitives plus the dataclass:

* **`PatchGrid`** — a plain dataclass: fields `centres` `(N_patch, 2)`,
  `half_widths` `(N_patch, 2)`, `overlap`, `box_size`; only `__len__`.
  There are **no** alternate constructors.

* **`patches_for_box(box_size, patch_size, *, overlap=0.25, centred=True) -> PatchGrid`**
  — the only factory. It tiles a rectangular box with overlapping
  patches:

  $$
  \begin{aligned}
  \text{step}_x &= w_x\,(1-\text{overlap}), &
  n_x &= \max\!\bigl(1,\ \lceil W_x/\text{step}_x\rceil\bigr),\\
  x_0 &= -W_x/2 + w_x/2, &
  c_x^{(i)} &= x_0 + i\,\text{step}_x,\quad i=0,\dots,n_x-1,
  \end{aligned}
  $$

  with the $y$-axis identical, and `half_widths = (w_x/2, w_y/2)`.
  Worked count: a 1 mm box of 0.3 mm patches at `overlap=0.25` gives
  $\text{step}=0.3\,(1-0.25)=0.225$ mm, $n=\lceil 1/0.225\rceil=5$ per
  axis → **5×5 = 25 patches**.

* **`patch_window(x, y, centre, half_widths, *, edge_smoothness=0.1) -> ndarray`**
  — the per-patch blend window (see below).

* **`combine_patch_fields(patch_fields, patch_grid, *, output_grid_x, output_grid_y, edge_smoothness=0.1, image_centres=None, image_half_widths=None) -> ndarray`**
  — the partition-of-unity recombiner (see below). Pass
  `image_centres` / `image_half_widths` to centre the windows on the
  *image-plane* footprint for non-unit-magnification systems;
  `propagate_subaperture_asymptotic` fills these in automatically from
  the system ABCD.

### The patch window — a flat-top with a raised-cosine edge

`patch_window` is **not** a full-width $\cos^2$ bump. It is a
**flat-top of value 1** across the inner region, tapering to 0 only on
the outer edge. Separably in $x$ and $y$, with
$\text{inner} = \text{hw}\,(1-\text{edge\_smoothness})$:

$$
W_{\text{axis}}(d) = \tfrac12\bigl[\,1+\cos(\pi t)\,\bigr],
\qquad
t = \operatorname{clip}\!\left(\frac{d-\text{inner}}{\text{hw}-\text{inner}},\,0,\,1\right),
\qquad d = |x-c_x|,
$$

and the 2-D window is $W = W_{\text{axis}}^{(x)}\cdot W_{\text{axis}}^{(y)}$.
So $W=1$ wherever $|x-c_x|<\text{inner}$ (the plateau), then a raised
cosine carries it down to 0 at the patch edge $|x-c_x|=\text{hw}$.
`edge_smoothness` sets the taper width as a fraction of the half-width
(default `0.1`; `propagate_subaperture_asymptotic` uses `0.15`).

> Note $\tfrac12[1+\cos\theta]=\cos^2(\theta/2)$, so the taper *is* a
> squared cosine — but of the *taper coordinate* $t$, not of
> $\pi x/W$. The earlier "$\cos^2(\pi x/W)$ across the full width" form
> misstated both the support (plateau, not full-width bump) and the
> argument scaling.

### Reconstruction blending — a normalized weighted average

`combine_patch_fields` forms a **normalized convex combination** at
every output pixel:

$$
E_{\text{out}}(x,y) = \frac{\sum_i F_i(x,y)\,W_i(x,y)}{\sum_i W_i(x,y)},
$$

with a zero-coverage guard (where `weight_total <= 1e-12` — i.e. a gap
no patch reaches — the divisor is replaced by `1.0`, leaving that
already-near-zero pixel near zero instead of dividing by zero). Because
we divide by the **total** weight, the effective
weights sum to 1 by construction at every pixel **for any overlap** —
this is not a "50%-overlap partition of unity" nor a Voronoi scheme.

**Why this matters, physically.** Each output pixel may be covered by
several patches. We trust each patch most near its own centre (where
its window is 1) and least near its edge (where the taper falls off).
Taking the weighted average — and dividing by the total weight — means
the brightness is neither double-counted where patches overlap nor
dimmed in any gap between them. The division by the total weight is
what guarantees the seams stay flat. (The validation test confirms a
uniform field is reproduced to $<10^{-6}$ across the centre region.)

### Overlap guidance

The real knob is `patch_overlap` (default `0.25`). Inside
`propagate_subaperture_asymptotic` the source box is built from it: with
per-axis patch size $w = 2\cdot\texttt{source\_box\_half}$,

$$
\text{total source box} = n_{\text{patches}}\cdot w \cdot (1 - \texttt{patch\_overlap}),
$$

then handed to `patches_for_box(box_size, patch_size, overlap=patch_overlap)`.
More overlap means smoother seams at the cost of more patches; the
partition-of-unity normalization keeps the brightness correct at any
overlap, so there is no special "50%" value.

### What patches are NOT good at

* **Highly mixing diffractive surfaces.** A global DOE with many orders
  redistributes power across the whole field plane. Patch decomposition
  assumes each output region is reached mostly from a small input
  region. For DOEs, propagate the orders separately and sum at the end.
* **Patches smaller than the local feature size.** If a patch is
  smaller than the field's spatial-frequency content, its local fit
  under-resolves and the reconstruction aliases. Keep
  `source_box_half` at least a few times the source-plane waist.
* **Too few patches.** There is per-patch overhead; for a single
  on-axis beam a whole-grid `propagate_modal_asymptotic` is simpler.

---

## Patch-aware optimization

`design_optimize` can target per-field-point aberration content via
`LGAberrationMerit`. Each `field_point` becomes the centre of a
per-patch asymptotic fit, so per-emitter aberration control happens
without rebuilding fields per evaluation:

```python
LGAberrationMerit(
    targets={(2, 0): 1.0, (1, 1): 1.0, (1, -1): 1.0,
             (0, 2): 1.0, (0, -2): 1.0},   # spherical, coma, astigmatism
    field_points=[(0.0, 0.0), (100e-6, 0.0), ...],   # source-plane points
)
```

`LGAberrationMerit(targets, field_points=None, image_points=None, w_s=50e-6, w_p=0.05, ...)`
takes `field_points` (source-plane evaluation points; default a single
on-axis point) and an optional `image_points` (image-plane points, one
per field point; defaults to each chief ray's Newton-found landing).
This is how the multi-emitter workflow (e.g. a 12×12 fan-out grid with
per-emitter aberration control on each spot) keeps per-spot control.
See [[Function-Reference-Optimization]].

## API summary

**MHS pipeline** (`lumenairy.propagators.mhs`):

| Symbol | Purpose |
|---|---|
| `HuygensSurface` | A flat sampling plane (`z, Ny, Nx, dx, centre, label`; `.grid()`) |
| `MhsSubdomain` | One axis link (`propagator, in_surface, out_surface, kwargs, label`) |
| `MhsPipeline` | Composes links; `.run(...)`, `.surfaces()`, `.n_subdomains`, `.from_prescription(...)` |
| `asm_subdomain` | ASM free-space leg |
| `aperture_subdomain` | Hard-aperture (zero-thickness) operator leg |
| `gbd_freespace_subdomain` | GBD free-space leg |
| `prescription_subdomain` | Full-prescription leg via the dispatcher (`gbd`/`hf`/`hfpi`/`maslov`) |

**Subaperture / patches** (`lumenairy.propagators.subaperture`):

| Symbol | Purpose |
|---|---|
| `PatchGrid` | Container for patch centres + half-widths (`__len__` only) |
| `patches_for_box` | The regular-tiling factory |
| `patch_window` | Per-patch flat-top + raised-cosine-edge window |
| `combine_patch_fields` | Partition-of-unity recombiner |
| `propagate_subaperture_asymptotic` | End-to-end patch-by-patch asymptotic propagation |

## Examples

`examples/05_mhs_pipeline_with_replay.py` builds an **MHS pipeline**
(`MhsPipeline.from_prescription(presc, wavelength=633e-9, dx=10e-6, Ny=64, Nx=64, pre_distance=5e-3, post_distance=5e-3, method='gbd', ...)`)
— an ASM → prescription[gbd] → ASM chain on an N-BK7 singlet. It runs
with a checkpoint callback that logs every plane and an HDF5 `store`,
then uses `replay_run` to read every saved plane back and verify the
replayed exit field matches the live one. There is **no** patch
decomposition in this example.

## Validation

Two validation files in the [[Validation-and-Accuracy]] inventory cover
the two subsystems:

* **`validation/propagators/test_mhs.py`** (MHS pipeline):
  `HuygensSurface.grid()` returns the right shape; a grid mismatch
  between adjacent subdomains raises `ValueError`; a 3-subdomain
  ASM → aperture → ASM chain runs and stays finite;
  `return_intermediate=False` returns only the final field; the
  `checkpoint` callback fires once per subdomain (input plane included);
  `from_prescription` builds an ASM → prescription → ASM chain; a
  single-`asm_subdomain` pipeline matches a direct
  `angular_spectrum_propagate` to $<10^{-12}$; power is conserved
  through ASM legs and only drops through an aperture; and
  `aperture_subdomain` zeros the field outside the aperture.

* **`validation/propagators/test_subaperture.py`** (patches):
  `patches_for_box` count (5×5 = 25 for a 1 mm box of 0.3 mm patches at
  0.25 overlap); `patch_window` is 1 at the centre and 0 outside;
  `combine_patch_fields` reproduces a uniform field to $<10^{-6}$
  (partition-of-unity); the window sum stays positive and finite over a
  0.5-overlap tiling; and `propagate_subaperture_asymptotic` runs
  through a singlet and returns a finite, shape-preserving field.

## See also

- [[Phase-Space-Asymptotic-Propagator]] — the per-patch canonical-fit
  math (the $\Phi(s_2, v_2)$ and back-map $s_1(s_2, v_2)$ polynomials
  the asymptotic propagator uses).
- [[Physics-VII-Phase-Space-and-Asymptotic#7-subaperture-decomposition-for-hybrid-waveray-pipelines]]
  — the textbook treatment of patch-grid arithmetic. Note that
  §7 asks the *coverage* question (how many patches you must **request**
  to span a box) and answers it with
  $n = \lceil (W - w) / (w(1-\text{overlap}))\rceil + 1$: covering a 2 mm
  box with 0.5 mm patches at 25% overlap needs `n_patches=(5, 5)`. That
  is a different quantity from the `n = \lceil W / (w(1-\text{overlap}))\rceil`
  that `patches_for_box` uses internally to tile a box it is *given*.
- [[Physics-VII-Phase-Space-and-Asymptotic#6-multi-huygens-surface-cascading-hfpi-across-a-system]]
  — the MHS / cascaded-HFPI treatment.
- [[Function-Reference-Storage]] — `replay_run`, `append_plane`, and
  `PropagationResult`.
- [[Function-Reference-Optimization]] — `LGAberrationMerit` and the
  multi-emitter workflow.
