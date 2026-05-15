# Function Reference — Advanced Propagators

The classical free-space propagators (ASM, Fresnel, Fraunhofer,
Rayleigh-Sommerfeld) cover the bulk of optical-design work — see
[Function Reference Propagation](Function-Reference-Propagation)
for those.  This page documents the **specialty propagators** in
`lumenairy.propagators` that handle regimes the classical
methods can't: spatially-decomposed grids, beamlet-based modal
propagation, Monte-Carlo path integration, and multi-surface
Huygens pipelines.

[← back to Function Reference](Function-Reference)

## Quick chooser

| You want… | Use |
|---|---|
| Auto-pick a propagator based on field and z | [`propagate`](#propagate) (smart dispatcher) |
| Modal beam decomposition + per-beamlet ABCD trace (fast for vignetted apertures, multi-element systems) | [`propagate_gbd_*`](#gbd-gaussian-beamlet-decomposition) |
| Monte-Carlo Huygens-Fresnel path integration (rough surfaces, scattering, very-near-field) | [`propagate_hfpi_*`](#hfpi-huygens-fresnel-path-integration) |
| Polarised version of HFPI (vectorial fields, polarising elements) | [`propagate_vector_hfpi_*`](#vectorial-hfpi) |
| Patch-decomposed large-grid propagation (huge fields, GPU-friendly tiling) | [`propagate_subaperture_*`](#subaperture-patch-decomposition) |
| Custom multi-surface pipeline composing arbitrary stages | [`MhsPipeline`](#mhs-multi-huygens-surface-pipelines) |
| Van-Vleck-corrected Huygens-Fresnel (curved-wavefront free-space + edge diffraction) | [`propagate_huygens_fresnel_*`](#hf-van-vleck-corrected-huygens-fresnel) |

> **Theory backgrounders.**  Each family has a dedicated theory
> page that explains the math and shows the trade-offs:
> [[Gaussian Beamlet Decomposition]],
> [[Huygens Fresnel Path Integration]],
> [[Multi Huygens Surface and Patches]],
> [[Phase Space Asymptotic Propagator]].  This page is the API
> reference; read those for context.

---

## `propagate`

```python
propagate(E_in, z, wavelength, dx, method='auto', **kwargs) -> ndarray
```

The top-level smart dispatcher.  Picks an appropriate propagator
based on field properties (size, sampling, pupil-vs-image regime)
and the requested target distance.  `method='auto'` is the default;
you can also force a specific method by name (see
`lumenairy.propagators.dispatch.VALID_METHODS`).

| `method=` value | Routes to |
|---|---|
| `'auto'` | dispatcher chooses based on Fresnel number, sampling, pupil/image regime |
| `'asm'` | exact angular-spectrum (the default for most near-field work) |
| `'sas'` | scalable angular-spectrum (Heintzmann-Loetgering-Wechsler 2023; long-distance high-NA) |
| `'fresnel'` | direct-convolution Fresnel (intermediate / Fresnel ≳ 10) |
| `'fraunhofer'` | far-field single-FFT |
| `'rs'` | Rayleigh-Sommerfeld (largest-angle / very-near-field) |
| `'maslov'` | Phase-space Maslov / Chebyshev-fit canonical-polynomial propagator |
| `'asymptotic'` | LG-tensor modal asymptotic propagator |
| `'gbd'` | Gaussian Beamlet Decomposition (see below) |
| `'hfpi'` | Huygens-Fresnel Path Integration |
| `'hf'` | Van Vleck-corrected Huygens-Fresnel |
| `'mhs'` | Multi-Huygens-Surface pipeline driver (see `MhsPipeline`) |

The authoritative list is
`lumenairy.propagators.dispatch.VALID_METHODS`; this table is kept
in sync with it.  Vectorial / polarised variants are exposed as
their own functions (`propagate_vector_hfpi`, `propagate_subaperture`)
rather than as `method=` values on the scalar dispatcher.

The auto-dispatcher emits a diagnostic line if the resulting
method differs from a naïve choice (e.g. picks ASM-MFT instead of
plain ASM because the input has a strong spherical phase).

---

## GBD — Gaussian Beamlet Decomposition

Decomposes the incident field into a set of paraxial Gaussian
beamlets, propagates each one analytically (ABCD-matrix) through
the system, and reconstructs the output field.  Strong for fast /
strongly-aberrated optics where the local beam parameters change
rapidly across the pupil and a single-step FFT would alias.

### `BeamletBundle`

Dataclass holding the per-beamlet state — central position,
direction, complex amplitude, q-parameter, and waist.

```python
@dataclass
class BeamletBundle:
    x: ndarray   # (Nbeamlets,) central x position
    y: ndarray   # central y
    z: float     # current axial position
    Lx, Ly: ndarray   # direction cosines (paraxial)
    A: ndarray (complex)   # complex amplitude
    qx, qy: ndarray (complex)   # q-parameters (1/q = 1/R - i*λ/(π·w²))
    wavelength: float
```

### `decompose_field_to_beamlets`

```python
decompose_field_to_beamlets(
    E_in, dx, wavelength,
    n_beamlets_x=21, n_beamlets_y=21,
    waist_factor=1.5, sampling='hexagonal',
) -> BeamletBundle
```

Fit a Gaussian beamlet basis to the incident field.  `sampling`
is `'cartesian'` or `'hexagonal'` (the latter has tighter
disk-packing — fewer beamlets cover the same aperture).

### `propagate_beamlets_freespace`

```python
propagate_beamlets_freespace(
    bundle: BeamletBundle, z: float,
) -> BeamletBundle
```

Advance each beamlet by axial distance `z` in vacuum via the
free-space ABCD (`q' = q + z`).  Returns a NEW bundle (immutable).

### `apply_thin_lens_to_beamlets` / `apply_abcd_to_beamlets`

```python
apply_thin_lens_to_beamlets(bundle, f) -> BeamletBundle
apply_abcd_to_beamlets(bundle, ABCD) -> BeamletBundle
```

Apply an analytic optical element to every beamlet.  The thin-lens
form is a shortcut for `apply_abcd_to_beamlets` with the
appropriate 2×2 matrix.

### `reconstruct_field_from_beamlets`

```python
reconstruct_field_from_beamlets(
    bundle: BeamletBundle, x_out, y_out, dx_out,
) -> ndarray
```

Sum each beamlet's contribution at every output grid point.  Use
this to convert a BeamletBundle back to a complex E-field on a
regular grid.

### `propagate_gbd_freespace` / `propagate_gbd_thin_lens` / `propagate_gbd_through_prescription`

```python
propagate_gbd_freespace(E_in, z, wavelength, dx,
                         n_beamlets=21, **kwargs) -> ndarray

propagate_gbd_thin_lens(E_in, f, wavelength, dx,
                          n_beamlets=21, **kwargs) -> ndarray

propagate_gbd_through_prescription(
    E_in, prescription, wavelength, dx,
    n_beamlets=21, **kwargs) -> ndarray
```

High-level convenience wrappers that decompose, propagate, and
reconstruct in one call.  Use these when you don't need access to
the intermediate `BeamletBundle`.

---

## HFPI — Huygens-Fresnel Path Integration

Monte-Carlo sampling of optical paths from input plane to output
plane, accumulating coherent contributions per path.  Handles
arbitrary aperture geometry, multi-surface systems, and
non-paraxial regimes where Fresnel breaks down.  Much slower than
ASM for clean coherent beams (it's MC) but mandatory for
spatially-incoherent or rough-surface modelling.

### `PathBundle`

Per-path state during the trace.

```python
@dataclass
class PathBundle:
    x: ndarray (npaths,)         # transverse coords at current z
    y: ndarray (npaths,)
    z: float
    Lx, Ly: ndarray              # direction cosines
    A: ndarray (complex)         # complex amplitude carried along path
    opl: ndarray                 # accumulated optical path length
    wavelength: float
```

### `init_paths_from_field`

```python
init_paths_from_field(
    E_in, dx, wavelength,
    n_paths=10_000, sampling='importance',
) -> PathBundle
```

Sample initial paths from the incident-field amplitude / phase
distribution.  `sampling='importance'` weights paths by `|E|²`
(efficient for compact beams); `'uniform'` samples uniformly
across the input plane.

### `init_paths_stratified`

```python
init_paths_stratified(
    E_in, dx, wavelength,
    n_paths_x=80, n_paths_y=80,
) -> PathBundle
```

Quasi-Monte-Carlo init — one path per grid cell, deterministic.
Slower convergence than `importance` but reproducible.

### `propagate_to_plane`

```python
propagate_to_plane(paths: PathBundle, z_target: float) -> PathBundle
```

Free-space ray propagation: each path advances along its direction
cosine until reaching `z_target`.  Coherent amplitude and OPL are
updated; no diffraction effects (those happen at the destination
plane during `accumulate_to_grid`).

### `apply_aperture_diffraction`

```python
apply_aperture_diffraction(
    paths: PathBundle, aperture_mask, dx_mask,
) -> PathBundle
```

Stochastic edge-diffraction: paths that pass near the aperture
edge get a random kick from a Huygens-source distribution.
Models the diffractive fringes that classical ray-trace misses.

### `accumulate_to_grid`

```python
accumulate_to_grid(
    paths: PathBundle, x_out, y_out, dx_out,
) -> ndarray   # complex E at output
```

Coherent sum of all path contributions on the output grid.  This
is the final step of an HFPI run.

### `propagate_hfpi_freespace_aperture` / `propagate_hfpi_through_prescription`

```python
propagate_hfpi_freespace_aperture(
    E_in, z, wavelength, dx,
    aperture_mask=None, n_paths=10_000,
    **kwargs) -> ndarray

propagate_hfpi_through_prescription(
    E_in, prescription, wavelength, dx,
    n_paths=10_000, **kwargs) -> ndarray
```

End-to-end HFPI propagation for the common cases.  The latter
traces paths through every surface in a prescription and
accumulates at the image plane.

---

## Vectorial HFPI

Polarisation-aware version of HFPI — paths carry a complex
2-vector (Jones state) instead of a scalar amplitude.  Use when
the system contains polarising elements (waveplates, polarisers,
Jones surfaces).

### `VectorPathBundle`

```python
@dataclass
class VectorPathBundle:
    x, y: ndarray
    z: float
    Lx, Ly: ndarray
    Ex, Ey: ndarray (complex)   # Jones state
    opl: ndarray
    wavelength: float
```

### Top-level entry point

```python
propagate_vector_hfpi_freespace_aperture(
    Ex_in, Ey_in, z, wavelength, dx,
    aperture_mask=None, n_paths=10_000,
    **kwargs) -> (Ex_out, Ey_out)
```

Lower-level building blocks `init_vector_paths_from_field`,
`propagate_vector_to_plane`, `apply_vector_aperture_diffraction`,
and `accumulate_vector_to_grid` mirror their scalar HFPI
counterparts.

---

## Subaperture — patch decomposition

Tile a large input field into overlapping patches, propagate each
patch independently (typically via asymptotic / ABCD), and stitch
the results.  Good for very large grids where a single-FFT
ASM would exceed memory.

### `PatchGrid`

```python
@dataclass
class PatchGrid:
    centers: ndarray (Npatches, 2)   # (x, y) of each patch centre
    half_widths: ndarray (Npatches, 2)
    apodisation: callable            # see below
```

`apodisation` is a callable with signature
`apodisation(x_grid, y_grid) -> ndarray` (same shape as the
broadcast meshgrid).  It returns the per-pixel window value
(typically in `[0, 1]`) that smoothly tapers from 1 at the
patch centre to 0 at the patch edge.  Use `patch_window(...)` to
build a standard window function, or supply your own callable
for non-standard tapers.

### `patches_for_box` / `patch_window`

```python
patches_for_box(box_extent, patch_size, overlap=0.25) -> PatchGrid
patch_window(patch_size, kind='hann') -> ndarray
```

Build a tiling of the input plane.  Patches overlap by `overlap`
fraction; the window function smooths the join.  Valid `kind`
values: `'hann'` (default, $\cos^2$, the partition-of-unity
window at 50% overlap), `'hamming'` (similar but with a small DC
floor for less ringing), `'blackman'` (steeper roll-off, wider
overlap recommended), `'tukey'` (flat-top with cosine edges; pass
`alpha=` for the edge fraction).

### `combine_patch_fields`

```python
combine_patch_fields(
    per_patch_fields: list[ndarray], grid: PatchGrid,
    out_extent, dx_out,
) -> ndarray
```

Apodised sum of all patch fields onto a common output grid.

### `propagate_subaperture_asymptotic`

```python
propagate_subaperture_asymptotic(
    E_in, z, wavelength, dx,
    patch_size=64, overlap=0.25, **kwargs) -> ndarray
```

End-to-end: tile, propagate each patch via the asymptotic method,
recombine.

---

## MHS — Multi-Huygens-Surface pipelines

Compose a propagation as a sequence of *Huygens surfaces*
connected by *subdomains* (ASM, aperture, GBD, prescription, …).
Equivalent in capability to chaining `propagate_*` calls, but
keeps the per-stage state addressable for diagnostics, caching,
or non-standard surface geometries.

### `HuygensSurface` / `MhsSubdomain` / `MhsPipeline`

```python
@dataclass
class HuygensSurface:
    name: str
    E: ndarray (complex)   # field on this surface
    x, y: ndarray
    dx: float
    z: float

@dataclass
class MhsSubdomain:
    name: str
    in_surface: HuygensSurface
    out_surface: HuygensSurface
    metadata: dict

class MhsPipeline:
    """Ordered list of MhsSubdomains; run() returns final surface."""
    def add(self, subdomain): ...
    def run(self) -> HuygensSurface: ...
    def get(self, name: str) -> HuygensSurface: ...
```

### Subdomain factories

```python
asm_subdomain(in_surface, z_target, *, name='', **kwargs)
    -> MhsSubdomain
aperture_subdomain(in_surface, aperture_mask, *, name='',
                    **kwargs) -> MhsSubdomain
gbd_freespace_subdomain(in_surface, z_target,
                          n_beamlets=21, *, name='',
                          **kwargs) -> MhsSubdomain
prescription_subdomain(in_surface, prescription,
                        *, name='', **kwargs) -> MhsSubdomain
```

The `name` kwarg labels the subdomain's output surface for
later retrieval with `MhsPipeline.get(name)` (used in the
named-subdomain chaining pattern below).  Pass `name='stop'` to
look the subdomain's output back up as `pipeline.get('stop')`;
leave empty `name=''` for ad-hoc one-shot pipelines.

Each factory wraps the corresponding low-level propagator into an
`MhsSubdomain` so it can be added to a pipeline:

```python
import lumenairy as la
pipeline = la.MhsPipeline()
s0 = la.HuygensSurface('input', E=E_in, x=x0, y=y0, dx=dx, z=0.0)
pipeline.add(la.aperture_subdomain(s0, mask, name='stop'))
pipeline.add(la.gbd_freespace_subdomain(
    pipeline.get('stop'), z_target=100e-3, name='free1'))
pipeline.add(la.prescription_subdomain(
    pipeline.get('free1'), my_lens_dict, name='lens'))
final = pipeline.run()
```

For the common case of converting an entire prescription into an
MHS pipeline in one call, use the `from_prescription` classmethod:

```python
pipeline = la.MhsPipeline.from_prescription(
    prescription=rx, wavelength=wl, dx=dx,
    free_space_method='gbd',     # or 'asm', 'fresnel'
    aperture_method='hard',
    lens_method='real_lens',
)
final = pipeline.run(E_in)
```

This is the entry point the GUI's "Custom MHS chain" dock drives.

---

## HF — Van-Vleck-corrected Huygens-Fresnel

```python
propagate_huygens_fresnel_freespace(
    E_in, z, wavelength, dx, *, output_dx=None) -> ndarray
propagate_huygens_fresnel_with_opl_callable(
    E_in, opl_callable, z, wavelength, dx,
    *, output_dx=None) -> ndarray
propagate_huygens_fresnel_through_prescription(
    E_in, prescription, wavelength, dx,
    *, output_dx=None, **propagator_kwargs) -> ndarray
```

Direct evaluation of the Huygens-Fresnel integral with the
Van-Vleck-Pauli-Morette stationary-phase correction:

$$
E(\mathbf{r}_2) = \int K(\mathbf{r}_2, \mathbf{r}_1)\,E(\mathbf{r}_1)\,d^2\mathbf{r}_1,
\quad
K = \sqrt{\bigl|\det(-\partial^2 S/\partial \mathbf{r}_2 \partial \mathbf{r}_1)\bigr|}\,
    e^{i S/\hbar - i\pi\nu/2}
$$

where $S = k \cdot \mathrm{OPL}$ is the optical-path action along
the chief / stationary ray between $\mathbf{r}_1$ and
$\mathbf{r}_2$, and $\nu$ is the Maslov index (number of caustic
crossings).  The free-space variant evaluates $S$ as
$k\sqrt{|\mathbf{r}_2 - \mathbf{r}_1|^2 + z^2}$; the
`opl_callable` variant accepts a user-supplied
`opl(r1_xy, r2_xy) -> opl_array` callable for the OPL between two
ray-endpoints (used internally by the through-prescription
variant, which integrates `opl_callable` via the per-pixel ray
trace from `apply_real_lens_traced`).  Slower than ASM but
handles arbitrarily curved wavefronts and lens-element OPL
distributions without aliasing.

**Validity envelope.**  VVPM is exact in the stationary-phase
limit (one stationary point per source-receiver pair, well away
from caustics).  At a caustic crossing the prefactor's $\det$
goes to zero and the kernel diverges; the integral still
converges because the contribution from the singular point is
sub-leading, but the per-pixel accuracy degrades to
$O(\epsilon^{1/2})$ rather than $O(\epsilon)$ in the asymptotic
parameter $\epsilon = \lambda / L_\mathrm{system}$.  Past two or
more caustic crossings the $\nu$ tracking is needed; the
current implementation handles up to one caustic per leg.
Validated against the LG aberration tensor's
`propagate_modal_asymptotic` for a moderate aspheric singlet to
relative error < 1e-4 in non-caustic regions.

See [[Huygens-Fresnel-Path-Integration]] for the conceptual
treatment + the Monte-Carlo-sampling variant (`HFPI` proper) and
[[Phase-Space-Asymptotic-Propagator]] for the deeper VVPM
derivation.

---

## See also

* [[Function Reference Propagation]] — classical free-space (ASM,
  Fresnel, Fraunhofer, Rayleigh-Sommerfeld).
* [[Function Reference Asymptotic]] — phase-space asymptotic / LG
  aberration tensor.
* [[Gaussian Beamlet Decomposition]] — theory + design tradeoffs.
* [[Huygens Fresnel Path Integration]] — theory + sampling
  strategies.
* [[Multi Huygens Surface and Patches]] — pipeline composition
  patterns.
* `validation/propagators/test_propagation.py`,
  `validation/propagators/test_gbd.py`,
  `validation/propagators/test_hfpi.py` etc. in the repo —
  per-propagator validation tests.
