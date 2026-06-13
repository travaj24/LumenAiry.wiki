# Function Reference — Advanced Propagators

The classical free-space propagators (ASM, Fresnel, Fraunhofer,
Rayleigh-Sommerfeld) cover the bulk of optical-design work — see
[Function Reference Propagation](Function-Reference-Propagation)
for those.  This page documents the **specialty propagators** in
`lumenairy.propagators` that handle regimes the classical
methods can't: beamlet-based modal propagation, Monte-Carlo path
integration, patch-decomposed wide-field imaging, multi-surface
Huygens pipelines, partial-coherence ensembles, and rigorous
high-NA vector focusing.

> **Conventions.**  Everything on this page uses the library-wide
> $e^{-i\omega t}$ time convention, so forward propagation by a
> distance $z$ imparts $e^{+ikz}$; SI units throughout;
> $\mathrm{Im}(\varepsilon) > 0$ is loss.  Signatures use the
> `(E_in, dx, *, ...)` keyword-only convention unless noted — every
> argument **after** the last positional one is keyword-only.
> *Verified against v5.14.3.*

[← back to Function Reference](Function-Reference)

## Quick chooser

| You want… | Use |
|---|---|
| Auto-pick a propagator based on field and z | [`propagate`](#propagate) (smart dispatcher) |
| Modal beam decomposition + per-beamlet ABCD trace (fast for vignetted apertures, multi-element systems) | [`propagate_gbd`](#gbd--gaussian-beamlet-decomposition) (canonical) / `propagate_gbd_*` |
| Monte-Carlo Huygens-Fresnel path integration (rough surfaces, scattering, very-near-field) | [`propagate_hfpi`](#hfpi--huygens-fresnel-path-integration) (canonical) / `propagate_hfpi_*` |
| Polarised version of HFPI (vectorial fields, polarising elements) | [`propagate_vector_hfpi_freespace_aperture`](#vectorial-hfpi) |
| Patch-decomposed wide-field asymptotic imaging through a lens prescription | [`propagate_subaperture_asymptotic`](#subaperture--patch-decomposition) |
| Custom multi-surface pipeline composing arbitrary stages | [`MhsPipeline`](#mhs--multi-huygens-surface-pipelines) |
| Van-Vleck-corrected Huygens-Fresnel (curved-wavefront free-space + edge diffraction) | [`propagate_huygens_fresnel`](#hf--van-vleck-corrected-huygens-fresnel) (canonical) / `propagate_huygens_fresnel_*` |
| Partial-coherence (Schell-model) source through any propagator | [`propagate_ensemble`](#ensemble--partial-coherence-propagation) |
| Rigorous high-NA (NA > 0.5) vector focal field (Ex, Ey, Ez) | [`richards_wolf_focus`](#high-na-vector-diffraction-richards-wolf--debye-wolf) / `debye_wolf_psf` |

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
propagate(
    E_in, *,
    z=None, wavelength, dx,
    prescription=None,
    method='auto',
    accuracy='balanced',
    output_grid=None, output_dx=None,
    return_result=False,
    **method_kwargs,
) -> ndarray | PropagationResult
```

The top-level smart dispatcher.  **Only `E_in` is positional**;
`wavelength` and `dx` are *required* keyword arguments, `z` is
optional (defaults to `None`, meaning "no free-space hop"), and the
call can take either a free-space `z` *or* a `prescription` dict
(or both).  `method='auto'` is the default; you can force a specific
method by name (see
`lumenairy.propagators.dispatch.VALID_METHODS`).

**What it does, physically.**  Think of `propagate` as a triage
nurse for diffraction problems.  Different propagators excel in
different regimes — near-field vs. far-field, smooth pupils vs. hard
apertures, paraxial vs. wide-angle — and picking the wrong one
either aliases (silent garbage) or wastes orders of magnitude of
compute.  The dispatcher reads the geometry of *your* request (grid
size, sampling pitch, target distance, whether a lens prescription
is attached) and routes to the method that is asymptotically valid
and cheapest for that regime.

| `method=` value | Routes to |
|---|---|
| `'auto'` | dispatcher chooses based on Fresnel number, grid Fresnel ratio, and prescription structure (see below) |
| `'asm'` | exact angular-spectrum (the default for near/intermediate-field free space; `z=None` returns the input unchanged) |
| `'sas'` | scalable angular-spectrum (Heintzmann-Loetgering-Wechsler 2023; long-distance, grid-Fresnel ratio `Q = λz/(N·dx²) > 1`) |
| `'fresnel'` | direct-convolution Fresnel (intermediate field) |
| `'fraunhofer'` | far-field single-FFT (small Fresnel number `N_F < 0.1`) |
| `'rs'` | Rayleigh-Sommerfeld (largest-angle / very-near-field) |
| `'maslov'` | Maslov paraxial-corrected analytic lens propagator (`apply_real_lens_maslov`; the fast prescription path) |
| `'asymptotic'` | LG-tensor modal asymptotic propagator over a Chebyshev canonical-polynomial fit (`fit_canonical_polynomials` → `propagate_modal_asymptotic`) |
| `'gbd'` | Gaussian Beamlet Decomposition (see below) |
| `'hfpi'` | Huygens-Fresnel Path Integration |
| `'hf'` | Van-Vleck-corrected Huygens-Fresnel |
| `'mhs'` | Multi-Huygens-Surface pipeline driver (pass `pipeline=` or `subdomains=`; see `MhsPipeline`) |

`'maslov'` and `'asymptotic'` are **distinct methods**: `'maslov'`
is the Maslov chirp-kernel paraxial lens propagator, whereas
`'asymptotic'` fits a Chebyshev canonical polynomial to the
system's optical-path map and evaluates the LG-tensor modal
asymptotic propagator on it.  The authoritative list is

```python
VALID_METHODS = (
    'auto', 'asm', 'sas', 'fresnel', 'fraunhofer', 'rs',
    'maslov', 'asymptotic', 'gbd', 'hfpi', 'hf', 'mhs',
)
```

Vectorial / polarised and wide-field-imaging variants are exposed
as their own functions — `propagate_vector_hfpi_freespace_aperture`
and `propagate_subaperture_asymptotic` — **not** as `method=` values
on the scalar dispatcher.

### `accuracy` hint

```python
accuracy: 'fast' | 'balanced' | 'accurate'   # default 'balanced'
```

Steers the `method='auto'` selector (and only the auto selector —
it has no effect once `method` is pinned to a name):

* `'fast'` — prefer the cheapest asymptotically-valid method (e.g.
  `'maslov'` over GBD when both apply).
* `'balanced'` — the default; trades accuracy for speed
  case-by-case.
* `'accurate'` — prefer the highest-fidelity method for the
  geometry (e.g. `'gbd'` over `'maslov'` for prescriptions with
  aspheric terms, `'hf'` over `'maslov'` when a hard aperture is
  present).

### How `auto` chooses

* **With a prescription:** any DOE/grating surface → `'hfpi'`; else
  any aspheric coefficients (and `accuracy ∈ {balanced, accurate}`)
  → `'gbd'`; else a hard aperture (and `accuracy == 'accurate'`) →
  `'hf'`; otherwise → `'maslov'`.
* **Free-space (no prescription):** `z` is `None`/`0` → `'asm'`;
  far-field `N_F < 0.1` → `'fraunhofer'`; grid-Fresnel ratio
  `Q = λ·z/(N·dx²) > 1` → `'sas'`; otherwise → `'asm'`.  For
  `z < 0` (back-propagation) the auto selector always routes to
  `'asm'`, the only auto-selectable kernel that runs both
  directions; the forward-only kernels (`sas`/`fresnel`/`fraunhofer`/`rs`)
  raise a clear dispatcher-level `ValueError` if you pick them by
  name with `z < 0`.

### Custom output grid (`output_grid` / `output_dx`)

Request an output pitch/extent that differs from the input.
`output_grid` may be a `(N_out, dx_out)` tuple or a
`{'N': ..., 'dx': ...}` dict; `output_dx` is the shortcut when only
the pitch changes (`N_out` defaults to the input `N`).

* **ASM / Fresnel / Fraunhofer** auto-promote to their matrix-Fourier
  (MFT / Bluestein) variants
  (`angular_spectrum_propagate_mft`, `fresnel_propagate_mft`,
  `fraunhofer_propagate_mft`).
* **GBD / HFPI / HF** forward the request to their underlying
  prescription-driven propagators directly.
* **SAS / RS** have no MFT analogue and raise a `ValueError`
  pointing at the ASM-MFT entry point.

### `return_result` and `PropagationResult`

```python
res = propagate(E_in, z=z, wavelength=wl, dx=dx, return_result=True)
res.field        # the complex output field
res.dx           # output pitch (the kernel's *output* dx for tuple-returning kernels)
res.wavelength   # wavelength
res.z, res.method, res.metadata
```

When `return_result=True`, the output is wrapped in a
`PropagationResult` dataclass carrying the field plus `dx`,
`wavelength`, `z`, `method`, and a `metadata` dict.  When `False`
(default) you get the bare propagator output — zero overhead for
tight loops and full backward compatibility.

### Introspection: `which_propagator`, `asm_propagate`, `ASM_FAMILY`

To see *which* method auto-dispatch would pick (without running
anything), call the ASM-family advisor:

```python
which_propagator(E_in, z, wavelength, dx, *, tilt_x=0.0, tilt_y=0.0,
                 output_dx=None, aperture_radius=None, verbose=False)
    -> {'method': str, 'reason': str, 'fresnel_number': float}
```

It returns the chosen ASM-family method name, a one-line reason, and
the Fresnel number it computed — handy for documenting a design
choice in a notebook.  `asm_propagate(...)` is the companion that
*runs* the chosen ASM-family member (`asm` / `asm_tilted` /
`asm_mft` / `sas` / `fraunhofer`), and `ASM_FAMILY` is the tuple of
names it can return.

---

## GBD — Gaussian Beamlet Decomposition

Decomposes the incident field into a set of paraxial Gaussian
beamlets, propagates each one analytically (ABCD-matrix / Collins
law) through the system, and reconstructs the output field.  Strong
for fast / strongly-aberrated optics where the local beam
parameters change rapidly across the pupil and a single-step FFT
would alias.

**The physical picture.**  Instead of marching the whole wavefront
through one giant FFT, GBD chops the beam into many narrow Gaussian
"pencil beams" (beamlets), each of which propagates by a simple
closed-form rule — because a Gaussian *stays* Gaussian through any
paraxial system, you just update its complex curvature parameter
with an ABCD matrix.  You then add the pencils back up at the
output.  This is fast and alias-free for smooth, strongly-curved
systems (fast lenses, vignetted pupils) where a single FFT step
would need an impractically fine grid.  It struggles at hard
aperture edges (a Gaussian has soft edges) and near focal caustics
(where the paraxial pencil picture breaks).  **Reach for GBD when
ASM would alias on a steeply converging or aberrated beam but the
system itself is smooth.**

### `propagate_gbd` (canonical entry point)

```python
propagate_gbd(E_in, z, wavelength, dx, **kwargs) -> ndarray
```

Canonical-order free-space GBD.  The `(E_in, z, wavelength, dx)`
argument order matches `angular_spectrum_propagate` and
`propagate_huygens_fresnel` — **prefer this for new code.**  It
delegates to `propagate_gbd_freespace` (which keeps the legacy
`(E_in, dx, *, z, wavelength, ...)` order).

### `BeamletBundle`

Dataclass holding the per-beamlet state.

```python
@dataclass
class BeamletBundle:
    positions:  ndarray   # (N, 3) base-ray position per beamlet
    directions: ndarray   # (N, 3) base-ray direction per beamlet
    Q:          ndarray   # (N,) complex — ENGINEERING 1/q (see note)
    amplitude:  ndarray   # (N,) complex on-axis amplitude
    waist0:     ndarray   # (N,) initial waist (for the profile)
```

`Q` is a single complex array per beamlet (isotropic beam) and is
stored in the **engineering** $1/q$ convention,
$q_\mathrm{code} = \overline{q_\mathrm{phys}}$.  At a waist it takes
the value

$$
Q = -\,\frac{i}{z_R} = -\,i\,\frac{\lambda}{\pi w^2}.
$$

This conjugation is load-bearing: under the library's
$e^{-i\omega t}$ / forward-$e^{+ikz}$ convention the *physical*
inverse-$q$ is

$$
\frac{1}{q_\mathrm{phys}} = \frac{1}{R} + i\,\frac{\lambda}{\pi w^2}
\qquad(\text{note the } +i),
$$

so the reconstruction renders the transverse curvature as

$$
\exp\!\Bigl(\tfrac{i k \rho^2}{2\,q_\mathrm{phys}}\Bigr)
= \exp\!\bigl(+\tfrac{1}{2} i\,k\,\overline{Q}\,\rho^2\bigr),
$$

i.e. with `conj(Q)` (the v5.4.6 sign fix — using `Q` directly would
render the complex-conjugate wavefront, which the $|E|$-envelope
tests can't catch because the Gaussian decay and on-axis waist are
sign-blind).

### `decompose_field_to_beamlets`

```python
decompose_field_to_beamlets(
    E_in, dx, *,
    wavelength,
    waist_factor=1.0,
    sample_step=1,
    z_input_plane=0.0,
) -> BeamletBundle
```

Position-decomposition of the field: each (sub-)sampled grid pixel
becomes one beamlet centred at its physical coordinate, with on-axis
amplitude `E_in[i, j]`, direction `(0, 0, +1)`, and Gaussian waist
`w0 = waist_factor * dx`.  `sample_step` thins the beamlet grid
(one beamlet every `sample_step` pixels); there is **no** beamlet
count argument and **no** disk-packing / hexagonal-vs-cartesian
option — it is one beamlet per sampled pixel.

> **⚠ Position-only decomposition.**  All beamlets are assigned the
> axial direction `(0, 0, +1)`; the local $k$-content of the input
> lives in the beamlet *amplitude*, not its *direction*.  A tilted
> input plane wave is therefore reconstructed as a phase-ramped sum
> of axial beamlets rather than walked off in the tilted direction.
> This is fine for small-tilt / near-collimated / paraxial sources
> (the design target) but fails for steeply off-axis or strongly
> diverging beams; for those, use HFPI or sub-aperture ASM.

### `propagate_beamlets_freespace`

```python
propagate_beamlets_freespace(
    beamlets, z_distance, wavelength, *, n_medium=1.0,
) -> BeamletBundle
```

Advance every beamlet by `z_distance`.  `wavelength` is required (it
supplies the axial phase $e^{+ikt}$, correct for both signs of $t$
under $e^{-i\omega t}$), and a refractive medium `n_medium` is
supported.  In the stored **engineering**-$Q$ convention the
free-space ABCD update is

$$
Q_\mathrm{new} = \frac{Q}{1 + t\,Q},
$$

**not** the physical-$q$ form $q' = q + t$ (which would contradict
the conjugated storage convention).  Returns a new bundle
(immutable).

### `apply_thin_lens_to_beamlets` / `apply_abcd_to_beamlets`

```python
apply_thin_lens_to_beamlets(
    beamlets, focal_length, wavelength, *, centre=(0.0, 0.0),
) -> BeamletBundle

apply_abcd_to_beamlets(
    beamlets, A, B, C, D, wavelength, axial_opl=None,
) -> BeamletBundle
```

Apply an analytic optical element to every beamlet.  **ABCD is
passed as four scalars** `A, B, C, D`, *not* a 2×2 matrix object,
and both require `wavelength`.  The complex beam parameter
transforms as

$$
Q_\mathrm{out} = \frac{C + D\,Q_\mathrm{in}}{A + B\,Q_\mathrm{in}},
$$

while the base ray's height $x$ and paraxial slope $u$ map by
$x_\mathrm{out} = A x_\mathrm{in} + B u_\mathrm{in}$,
$u_\mathrm{out} = C x_\mathrm{in} + D u_\mathrm{in}$.  The thin-lens
kick acts on the paraxial slopes $u = L/N$ (not the raw direction
cosines), then the direction is re-normalised — this stays accurate
for moderately non-paraxial bundles.  Pass `axial_opl` to fold in
the chief-ray axial-OPL piston when interfering the GBD output with
a separately-propagated reference arm.

### `reconstruct_field_from_beamlets`

```python
reconstruct_field_from_beamlets(
    beamlets, *,
    Ny, Nx, dx,
    centre=(0.0, 0.0),
    wavelength,
    chunk_beamlets=4096,
) -> ndarray
```

Coherently sum every beamlet's transverse profile on a 2-D output
grid.  Takes the grid **shape** `(Ny, Nx)` + pitch `dx` + `centre`
(not coordinate arrays) and requires `wavelength`; `chunk_beamlets`
bounds the working-set size of the inner sum.

### High-level wrappers

```python
propagate_gbd_freespace(
    E_in, dx, *,
    z, wavelength,
    output_shape=None, output_dx=None, output_centre=(0.0, 0.0),
    waist_factor=1.0, sample_step=1, chunk_beamlets=4096,
) -> ndarray

propagate_gbd_thin_lens(
    E_in, dx, *,
    z_to_lens, focal_length, z_lens_to_output, wavelength, ...,
) -> ndarray

propagate_gbd_through_prescription(
    E_in, dx, prescription, *, wavelength, ...,
) -> ndarray
```

Decompose, propagate, and reconstruct in one call.  All use the
`(E_in, dx, *, ...)` keyword-only order; **none takes an
`n_beamlets` argument** (beamlet count is controlled by
`sample_step`).

> **v5.2 rename.**  The shape-only kwarg on these wrappers is now
> `output_shape=(Ny, Nx)`; the legacy `output_grid` spelling still
> works but emits a `DeprecationWarning`.  (The dispatcher-level
> `propagate(output_grid=(N_out, dx_out), ...)` keeps the
> `(N_out, dx_out)` grid-resampling meaning.)

---

## HFPI — Huygens-Fresnel Path Integration

Monte-Carlo sampling of optical paths from input plane to output
plane, accumulating coherent contributions per path.  Handles
arbitrary aperture geometry, multi-surface systems, and
non-paraxial regimes where Fresnel breaks down.  Slower than ASM
for clean coherent beams (it's Monte Carlo) but mandatory for
hard-edged, cascaded, or rough-surface modelling.

**The physical picture.**  Huygens said every point on a wavefront
is itself a little source of spherical wavelets.  HFPI takes that
literally and Monte-Carlos it: it launches thousands of random rays
from the source, lets them re-emit fresh wavelets at each aperture
or surface, and adds up their complex (phase-carrying) contributions
at the screen — a courier-with-a-stopwatch picture, where each
courier carries a phase clock ($e^{ik\,\mathrm{OPL}}$) and you sum
all the clock hands at the destination.  Because it is ray-based it
copes with hard apertures, cascaded stops, and non-paraxial geometry
that grid methods choke on — at the cost of $1/\sqrt{N}$ Monte-Carlo
noise.  **Reach for HFPI for rough-surface/scatter problems and
multi-aperture cascades.**

> **⚠ Amplitude caveat.**  Treat HFPI output as a **phase /
> fringe-structure diagnostic, not a photometric number.**  The
> implementation samples paths uniformly across the source grid and
> the full Fresnel-Kirchhoff normalization (the $1/(i\lambda)$
> prefactor, the per-path $1/r$ spreading, and the Monte-Carlo
> solid-angle weight) is only *partially* applied.  Fringe
> positions, interference contrast, and relative-intensity ratios
> within a single run are correct; absolute amplitudes are
> arbitrary.  Do not read off cross-experiment coupling-efficiency
> numbers without re-normalising against a known-amplitude
> reference.

### `propagate_hfpi` (canonical entry point)

```python
propagate_hfpi(
    E_in, z, wavelength, dx, *,
    aperture_radius, z_aperture_to_output, n_paths,
    **kwargs,
) -> ndarray
```

Canonical-order three-leg HFPI.  The `(E_in, z, wavelength, dx)`
order matches `angular_spectrum_propagate`; here `z` is the
source-plane→aperture distance (the first leg).  Delegates to
`propagate_hfpi_freespace_aperture`.

### `PathBundle`

Per-path state during the trace.

```python
@dataclass
class PathBundle:
    positions:  ndarray   # (N, 3)
    directions: ndarray   # (N, 3)
    weights:    ndarray   # (N,) complex amplitude carried along the path
    opl:        ndarray   # (N,) accumulated optical path length
    alive:      ndarray   # (N,) bool mask
    # property: n_alive -> int
```

The complex amplitude is `weights`; `alive` masks paths that have
been killed (e.g. clipped by an aperture), and the `n_alive`
property counts the survivors.

### `init_paths_from_field`

```python
init_paths_from_field(
    E_in, dx, *,
    n_paths, wavelength,
    rng=None,
    cone_half_angle=np.pi/2 - 1e-6,
    z_input_plane=0.0,
) -> PathBundle
```

Sample `n_paths` paths from the source field.  Each path starts at a
**uniformly random** source pixel with a direction drawn uniformly
inside the forward cone (clipped to `cone_half_angle`).  `n_paths`
is a required keyword (no default); there is no importance-sampling
mode — for variance reduction use `init_paths_stratified` below.
The complex weight applies the Kirchhoff weighting
$E_\mathrm{in}\cdot\cos\theta\cdot dx^2 \cdot \tfrac{1}{i\lambda}\,d\Omega$.

### `init_paths_stratified`

```python
init_paths_stratified(
    E_in, dx, *,
    n_paths, wavelength,
    rng=None,
    cone_half_angle=np.pi/2 - 1e-6,
    z_input_plane=0.0,
    n_strata_xy=None,
    n_strata_dir=None,
) -> PathBundle
```

Stratified-sampling variant: it partitions **both** the source-pixel
index space *and* the forward-cone direction sphere into equal-area
strata and draws one (jittered) path per stratum.  It still takes a
single `n_paths`; the optional 4-D controls `n_strata_xy =
(n_iy, n_ix)` and `n_strata_dir = (n_theta, n_phi)` set the
per-axis stratification (defaults to roughly the fourth root of
`n_paths` per axis).  This is still random, but with lower variance
— typically a 2–10× reduction for smooth-amplitude / smooth-OPL
systems.

### `propagate_to_plane`

```python
propagate_to_plane(
    paths, z_target, wavelength, *, n_medium=1.0,
) -> PathBundle
```

Geometrically advance every alive path to `z_target` along its
direction vector.  `wavelength` is required (it applies the
$e^{ik\,\Delta\mathrm{OPL}}$ phase to the weights), and a medium
index `n_medium` is supported.

### `apply_aperture_diffraction`

```python
apply_aperture_diffraction(
    paths, aperture_radius, *,
    centre=(0.0, 0.0),
    shape='circular',
    wavelength=0.0,
    rng=None,
    cone_half_angle=np.pi/2 - 1e-6,
) -> PathBundle
```

Apply a hard aperture at the current plane.  It takes a **scalar**
`aperture_radius` + `shape` (`'circular'` or `'square'`), *not* a
mask array.  Paths landing outside are killed; **every** surviving
path re-emits a fresh forward-cone direction as a new secondary
Huygens source, with the symmetric Kirchhoff obliquity
$\tfrac{1}{2}(\cos\theta_\mathrm{in} + \cos\theta_\mathrm{out})$ and
the $\tfrac{1}{i\lambda}\,d\Omega$ prefactor; the OPL accumulator is
reset.  This is a genuine re-emission of all survivors, not just an
edge kick.

### `accumulate_to_grid`

```python
accumulate_to_grid(
    paths, *,
    Ny, Nx, dx,
    centre=(0.0, 0.0),
    output_dtype=None,
) -> ndarray
```

Coherently scatter-add all path weights into a 2-D output field of
shape `(Ny, Nx)` at pitch `dx`.  Paths that miss the grid are
dropped.  This is the final step of an HFPI run.

### End-to-end wrappers

```python
propagate_hfpi_freespace_aperture(
    E_in, dx, *,
    z_to_aperture, aperture_radius, z_aperture_to_output,
    wavelength, n_paths,
    rng=None,
    output_shape=None, output_dx=None, output_centre=(0.0, 0.0),
    aperture_shape='circular', aperture_centre=(0.0, 0.0),
) -> ndarray

propagate_hfpi_through_prescription(
    E_in, dx, prescription, *,
    wavelength, n_paths,
    rng=None,
    diffracting_surfaces=None, surface_diffraction=None,
    output_shape=None, output_dx=None, output_centre=(0.0, 0.0),
    sampling='stratified',
    cone_half_angle=np.pi/2 - 1e-6,
) -> ndarray
```

`propagate_hfpi_freespace_aperture` is a **three-leg**
source→aperture→output call with a scalar `aperture_radius` (no
mask array, no `n_paths` default).
`propagate_hfpi_through_prescription` traces paths through every
surface in a prescription and re-emits secondary sources at each
diffracting surface (by default every surface with a finite
`semi_diameter`); `sampling='stratified'` (default) partitions the
emission cone for variance reduction.  The legacy shape-only kwarg
`output_grid` is the deprecated spelling of `output_shape` here too.

---

## Vectorial HFPI

Polarisation-aware version of HFPI — paths carry a complex Jones
2-vector `(Ex, Ey)` instead of a scalar amplitude.  Use when the
system contains polarising elements (waveplates, polarisers, Jones
surfaces) or when high-NA geometry rotates the polarisation across
the field.

### `VectorPathBundle`

```python
@dataclass
class VectorPathBundle:
    positions:  ndarray   # (N, 3)
    directions: ndarray   # (N, 3)
    Ex:         ndarray   # (N,) complex — Jones x-component (lab frame)
    Ey:         ndarray   # (N,) complex — Jones y-component (lab frame)
    opl:        ndarray   # (N,)
    alive:      ndarray   # (N,) bool
    # property: n_alive -> int
```

### Top-level entry point

```python
propagate_vector_hfpi_freespace_aperture(
    Ex_in, Ey_in, dx, *,
    z_to_aperture, aperture_radius, z_aperture_to_output,
    wavelength, n_paths,
    rng=None,
    output_grid=None, output_dx=None, output_centre=(0.0, 0.0),
    aperture_shape='circular', aperture_centre=(0.0, 0.0),
) -> (Ex_out, Ey_out)
```

A three-leg vector source→aperture→output call with scalar
`aperture_radius`, returning the two Jones components.  The
lower-level building blocks `init_vector_paths_from_field`,
`propagate_vector_to_plane`, `apply_vector_aperture_diffraction`,
and `accumulate_vector_to_grid` mirror their scalar HFPI
counterparts.

`apply_vector_aperture_diffraction` has a `vector_projection=False`
flag (v5.4.6): when `True`, it additionally projects the input
Jones vector onto the new direction's transverse plane,
$\mathbf{E}_t = \mathbf{E} - (\mathbf{E}\cdot\hat{\boldsymbol{\rho}})\,\hat{\boldsymbol{\rho}}$,
dropping the longitudinal component the 2-component bundle can't
represent.

> For a *rigorous* high-NA vector focus that carries the
> longitudinal $E_z$ explicitly, use
> [`richards_wolf_focus`](#high-na-vector-diffraction-richards-wolf--debye-wolf)
> rather than the dropped-$E_z$ vector-HFPI projection.

---

## Subaperture — patch decomposition

Wide-field deterministic asymptotic imaging through a lens
prescription, computed patch-by-patch.  This is **not** a free-space
`z` propagator — it propagates the source field through a
`prescription` using the modal asymptotic kernel, tiled so a single
global polynomial fit doesn't degrade off-axis.

**The physical picture.**  A single global polynomial can't
faithfully represent the system's optical-path map across a wide
field — the Chebyshev fit gets sloppy at the edges of the source /
pupil box, so off-axis points pick up spurious aberration.  The fix
is to tile the source plane into overlapping patches, fit a fresh
*local* polynomial in each patch, propagate each through the
asymptotic kernel, and feather the patches back together with a
partition-of-unity window (each patch acts like its own little local
lens, valid over its small footprint).  **Reach for it for
wide-field or high-NA imagers where the plain asymptotic propagator
loses accuracy off-axis.**

### `PatchGrid`

```python
@dataclass
class PatchGrid:
    centres:     ndarray            # (N_patch, 2) — British spelling
    half_widths: ndarray            # (N_patch, 2)
    overlap:     float
    box_size:    tuple[float, float]
```

A regular tiling of a 2-D box.  There is no apodisation callable on
the dataclass; windowing is done by the standalone `patch_window`
function.

### `patches_for_box` / `patch_window`

```python
patches_for_box(
    box_size, patch_size, *, overlap=0.25, centred=True,
) -> PatchGrid

patch_window(
    x, y, centre, half_widths, *, edge_smoothness=0.1,
) -> ndarray
```

`patches_for_box` builds a tiling over a box of extent `box_size`
with rectangular patches of `patch_size = (w_x, w_y)`, adjacent
patches overlapping by the `overlap` fraction.  `patch_window`
returns the per-pixel window for **one** patch evaluated on the
supplied `x, y` grids: it is a **raised-cosine taper** — equal to 1
inside $|x-c_x| < \mathrm{half\_w}_x\,(1-\texttt{edge\_smoothness})$
and smoothly cosine-tapered to 0 at the patch edge.  There is no
`kind='hann'/'hamming'/'blackman'/'tukey'` selector and no `alpha`
— the taper width is set entirely by `edge_smoothness`.

### `combine_patch_fields`

```python
combine_patch_fields(
    patch_fields, patch_grid, *,
    output_grid_x, output_grid_y,
    edge_smoothness=0.1,
    image_centres=None,
    image_half_widths=None,
) -> ndarray
```

Partition-of-unity recombination of the per-patch output fields onto
a common grid defined by explicit 1-D coordinate arrays
`output_grid_x` / `output_grid_y`.  The optional `image_centres` /
`image_half_widths` (v5.2.3) let you centre the partition-of-unity
windows on the image-plane (post-magnification) patch footprints
rather than the source-plane positions — the correct behaviour for
non-unit-magnification systems.

### `propagate_subaperture_asymptotic`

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
) -> ndarray
```

End-to-end wide-field asymptotic imaging through `prescription`:
tile the source plane into `n_patches` overlapping patches, fit a
local Chebyshev canonical polynomial per patch
(`fit_canonical_polynomials`), propagate each patch with the modal
asymptotic kernel (`propagate_modal_asymptotic`), and recombine with
the image-plane-mapped partition-of-unity windows.  There is no
free-space `z` and no `patch_size` argument; the per-patch source
extent is set by `source_box_half`, and the tiling by `n_patches` /
`patch_overlap`.

---

## MHS — Multi-Huygens-Surface pipelines

Compose a propagation as a sequence of *Huygens surfaces* (sampling
planes) connected by *subdomains* (ASM, aperture, GBD, prescription,
…).  Each subdomain converts a field on its input surface to a field
on its output surface using whatever propagator suits that leg.

**The physical picture.**  A long optical chain rarely wants one
propagator end-to-end.  MHS is a relay race: you drop "Huygens
surfaces" along the path and hand the baton (the complex field) to
the best runner for each leg — raytrace through a thick lens, ASM
through free space, GBD through a smooth pupil, HFPI through a hard
stop — converting ray bundles to a field and back at every surface.
**Reach for it when no single method spans the whole system, or when
you need the intermediate-plane fields for diagnostics.**

This module complements the single-plane propagators:

* **HFPI / GBD** go from one source plane to one output plane; MHS
  partitions a long chain into per-leg sub-problems.
* **Wave-only methods** (ASM, Fresnel) use one fixed grid and break
  at refractive interfaces; MHS lets each subdomain use its own
  grid + propagator.
* **Pure raytrace** loses diffraction; MHS interleaves rays with
  field reconstruction at every surface.

### `HuygensSurface` / `MhsSubdomain` / `MhsPipeline`

```python
@dataclass
class HuygensSurface:
    z:      float                       # axial position [m]
    Ny:     int
    Nx:     int
    dx:     float                       # isotropic grid pitch [m]
    centre: tuple[float, float] = (0.0, 0.0)
    label:  str = ''                    # diagnostics label (no 'name' field)
    # method: grid() -> (X, Y) meshgrid

@dataclass
class MhsSubdomain:
    propagator:  Callable               # f(E_in, in_surface, out_surface, **kwargs) -> E_out
    in_surface:  HuygensSurface
    out_surface: HuygensSurface
    kwargs:      dict = {}
    label:       str = ''

class MhsPipeline:
    def __init__(self, subdomains: list[MhsSubdomain]): ...
    def surfaces(self) -> list[HuygensSurface]: ...
    def run(self, E_in, return_intermediate=True,
            checkpoint=None, store=None, label_prefix='mhs',
            return_result=False, wavelength=0.0): ...
    @classmethod
    def from_prescription(cls, prescription, *, wavelength, dx,
                          Ny, Nx, pre_distance=0.0, post_distance=0.0,
                          method='gbd', **method_kwargs): ...
```

A `HuygensSurface` holds only **grid geometry** (`z, Ny, Nx, dx,
centre, label`) — it does *not* store a field or x/y arrays, and
there is no `name` field (use `label`).  An `MhsSubdomain`'s first
field is the **propagator callable**, with any extra arguments in
`kwargs`.  An `MhsPipeline` is constructed **from a list** of
subdomains — there is no `.add()` and no `.get(name)`.

`run` returns, by default (`return_intermediate=True`), a list of
`(surface, field)` tuples for every plane along the chain; with
`return_intermediate=False` it returns just the final field; with
`return_result=True` it returns a `PropagationResult` whose
`.history` holds `(label, field, dx)` for every surface (including
the input plane).

### Subdomain factories

```python
asm_subdomain(in_surface, out_surface, *, wavelength, bandlimit=True)
    -> MhsSubdomain

aperture_subdomain(in_surface, aperture_radius, *,
                   shape='circular', centre=(0.0, 0.0))
    -> MhsSubdomain        # zero-thickness operator (out_surface == in_surface)

gbd_freespace_subdomain(in_surface, out_surface, *,
                        wavelength, waist_factor=1.0,
                        sample_step=1, chunk_beamlets=4096)
    -> MhsSubdomain

prescription_subdomain(in_surface, out_surface, prescription, *,
                       wavelength, method='maslov', **method_kwargs)
    -> MhsSubdomain
```

Each factory wraps the corresponding propagator into an
`MhsSubdomain`.  `aperture_subdomain` is a zero-thickness "operator"
that multiplies the field by a hard aperture mask in place (it takes
a scalar `aperture_radius`, not an `out_surface`).
`prescription_subdomain` routes through `propagate(method=...)` —
the `gbd`/`hfpi`/`hf` methods sample the output grid natively, while
`maslov` runs on the input grid and resamples (with an L2-power
renorm) to the declared `out_surface`.

### Building a pipeline

```python
from lumenairy.propagators.mhs import (
    HuygensSurface, MhsSubdomain, MhsPipeline,
    asm_subdomain, aperture_subdomain,
)

# Three surfaces along the chain (geometry only — no stored field).
s0 = HuygensSurface(z=0.0,   Ny=64, Nx=64, dx=5e-6, label='source')
s1 = HuygensSurface(z=5e-3,  Ny=64, Nx=64, dx=5e-6, label='aperture')
s2 = HuygensSurface(z=10e-3, Ny=64, Nx=64, dx=5e-6, label='image')

sub1 = asm_subdomain(s0, s1, wavelength=633e-9)
sub2 = asm_subdomain(s1, s2, wavelength=633e-9)

pipe = MhsPipeline([sub1, sub2])
history = pipe.run(E_in)            # [(s0, E_in), (s1, E1), (s2, E2)]
final = history[-1][1]
```

### `from_prescription`

For the common "free-space lead-in + lens prescription + free-space
lead-out" case, build a fixed **3-subdomain ASM → prescription →
ASM** pipeline directly:

```python
pipe = MhsPipeline.from_prescription(
    rx, wavelength=wl, dx=dx, Ny=128, Nx=128,
    pre_distance=0.0,         # input plane → first lens surface
    post_distance=bfl,        # last surface → image plane
    method='gbd',             # any prescription-capable method: gbd / hf / hfpi / maslov
)
final = pipe.run(E_in)
```

Its keyword arguments are `wavelength, dx, Ny, Nx, pre_distance,
post_distance, method` — it is a *fixed* three-leg helper (the lens
block uses `method`, the free-space legs use ASM), not an
arbitrary-chain builder.

---

## Ensemble — partial-coherence propagation

```python
propagate_ensemble(
    ensemble, *,
    dx, wavelength,
    propagator='asm',
    propagator_kwargs=None,
    return_intensity=True,
    return_ensemble=False,
    show_progress=False,
    **kwargs,
) -> ndarray | (I_partial, ensemble_out)
```

Iterates a Schell-family `(n_realizations, Ny, Nx)` ensemble through
any coherent propagator and returns the Wolf partial-coherence
intensity

$$
I_\mathrm{partial}(\mathbf{r}) = \bigl\langle\,|E_k(\mathbf{r})|^2\,\bigr\rangle_k .
$$

**The physical picture.**  A partially-coherent beam can't be
described by a single field — it is an *ensemble* of fluctuating
fields whose statistics encode the coherence.  The Wolf result says
you simply propagate each member of the ensemble coherently, then
average the intensities; the cross-realisation averaging is exactly
what washes out the fringes that a single coherent field would show.
This helper closes the Schell-model workflow: the source factories
(`create_gaussian_schell_source`, `create_schell_model_source`,
`create_annular_incoherent_source`, and the
`PartialCoherenceMCF` / `MCF` mutual-coherence object) emit the
ensemble; `propagate_ensemble` carries it to the output plane.

`propagator` is either a string in `{'asm', 'fresnel', 'fraunhofer',
'rs', 'sas'}` or any callable with signature
`propagator(E, dx=dx, wavelength=wavelength, **kwargs) -> E_out`.
By default only `I_partial` (a real `(Ny, Nx)` array) is returned;
set `return_ensemble=True` to also get the propagated complex
ensemble (memory-permitting).

```python
import lumenairy as la

ens, dx, dy, wl = la.create_gaussian_schell_source(
    N=128, dx=2e-6, wavelength=633e-9,
    w0=20e-6, sigma_g=5e-6,
    n_realizations=64, return_kind='ensemble')

I_partial = la.propagate_ensemble(
    ens, dx=dx, wavelength=wl, propagator='asm', z=0.1)
# I_partial.shape == (128, 128), real-valued
```

> See [[Partial-Coherence-Sources]] for the source factories, the
> mutual-coherence-function object, and the coherent-mode
> decomposition.

---

## HF — Van-Vleck-corrected Huygens-Fresnel

### `propagate_huygens_fresnel` (canonical entry point)

```python
propagate_huygens_fresnel(E_in, z, wavelength, dx, **kwargs) -> ndarray
```

Canonical-order free-space entry point, matching
`angular_spectrum_propagate` / `propagate_gbd` / `propagate_hfpi`.
**Prefer this for new code**; the `_freespace` / `_with_opl_callable`
/ `_through_prescription` trio below is the lower-level API.

### Lower-level forms

```python
propagate_huygens_fresnel_freespace(
    E_in, z, wavelength, dx, *,
    dy=None, output_shape=None, output_dx=None, **kwargs,
) -> ndarray | (E_out, dx_out)

propagate_huygens_fresnel_with_opl_callable(
    E_in, *,
    opl_fn,
    output_grid_x, output_grid_y, input_grid_dx,
    wavelength,
    apply_van_vleck=True,
    finite_diff_step=1e-9,
    chunk_output=64,
) -> ndarray

propagate_huygens_fresnel_through_prescription(
    E_in, dx, prescription, *,
    wavelength,
    output_shape=None, output_dx=None, output_centre=(0.0, 0.0),
    source_box_half=50e-6, pupil_box_half=0.05,
    n_field=8, n_pupil=8, poly_order=6,
    method='asymptotic',                 # 'asymptotic' | 'direct'
    ...,
) -> ndarray
```

`_freespace` delegates to `rayleigh_sommerfeld_propagate` (the
standard $1/(i\lambda z)$ RS kernel) and returns the bare field
unless you pass `output_shape`/`output_dx`, in which case it returns
an `(E_out, dx_out)` tuple after a `resample_field` step (v5.3).
`_with_opl_callable` evaluates the integral for a user-supplied OPL
function $\Phi(s_1, s_2)$ (note the keyword-only signature with
`opl_fn`, output coordinate arrays, and `input_grid_dx`).
`_through_prescription` runs either the saddle-point asymptotic
(`method='asymptotic'`, default — fast, closed-form) or a direct
2-D quadrature (`method='direct'`) of the HF integral.

### The Van-Vleck-Pauli-Morette kernel

```python
propagate_huygens_fresnel_with_opl_callable(...)
```

evaluates the direct Huygens-Fresnel diffraction integral with the
**Van-Vleck density correction** in the integrand:

$$
E(s_2) = \int E(s_1)\,
\sqrt{\left|\det\dfrac{\partial^2 \Phi}{\partial s_1\,\partial s_2}\right|}\;
\exp\!\bigl(2\pi i\,\Phi(s_1, s_2)\bigr)\,d^2 s_1,
$$

with $\Phi$ measured **in waves** ($\Phi = \mathrm{OPL}/\lambda$),
times a global Maslov prefactor $-i$ (the $d=2$ value of
$(2\pi)^{-d/2}\,i^{-d/2}$, with the $2\pi$ absorbed into the
$e^{2\pi i\Phi}$ phase convention).  The cross-Hessian determinant
is evaluated by central differences on the supplied callable.  For
the free-space leg, $\mathrm{OPL} = \sqrt{|s_2 - s_1|^2 + z^2}$, so
the phase is $\exp(i k\,\mathrm{OPL}) = \exp(2\pi i\,\mathrm{OPL}/\lambda)$,
matching the RS kernel that `propagate_huygens_fresnel_freespace`
delegates to.

**What the Van-Vleck factor is doing, physically.**  The bare
Huygens-Fresnel sum loses energy on non-conjugate planes and blows
up at focus.  The Van-Vleck density factor is a **Jacobian** — the
square root of how much a little bundle of rays is being squeezed or
stretched between the two planes — that re-weights each contribution
so energy is conserved and the focus stays finite.  Where a bundle
is compressed (heading toward focus) the factor is large; where it
spreads, small.  It is exact wherever rays cross cleanly (one
stationary path per source-receiver pair) and degrades only at
caustics, where infinitely many rays pile up and the Jacobian
vanishes.  The Maslov index $\nu$ (the number of caustic crossings)
is the extra $-\tfrac{\pi}{2}$ phase jump each ray accrues passing
through a focus; the simplified kernel here folds the single-caustic
case into the global $-i$ prefactor.

**Validity envelope.**  VVPM is exact in the stationary-phase limit
(one stationary point per source-receiver pair, well away from
caustics).  At a caustic crossing the prefactor's $\det$ goes to
zero and the kernel diverges; the integral still converges because
the contribution from the singular point is sub-leading, but the
per-pixel accuracy degrades to $O(\epsilon^{1/2})$ rather than
$O(\epsilon)$ in the asymptotic parameter
$\epsilon = \lambda / L_\mathrm{system}$.  Past two or more caustic
crossings the $\nu$ tracking is needed; the current implementation
handles up to one caustic per leg.  Validated against the LG
aberration tensor's `propagate_modal_asymptotic` for a moderate
aspheric singlet to relative error $< 10^{-4}$ in non-caustic
regions.

See [[Huygens-Fresnel-Path-Integration]] for the conceptual
treatment + the Monte-Carlo-sampling variant (`HFPI` proper) and
[[Phase-Space-Asymptotic-Propagator]] for the deeper VVPM
derivation.

---

## High-NA vector diffraction (Richards-Wolf / Debye-Wolf)

```python
richards_wolf_focus(
    pupil, wavelength, NA, f, dx_pupil,
    N_focal=None, dx_focal=None,
    z_planes=None, polarization='x',
) -> (Ex, Ey, Ez, x_focal, y_focal)

debye_wolf_psf(
    pupil, wavelength, NA, f, dx_pupil,
    N_focal=None, dx_focal=None, z_planes=None, polarization='x',
) -> (psf, x_focal, y_focal)
```

The rigorous high-NA vectorial focal-field propagator.  Below about
NA 0.5 the scalar approximation is fine, but for a tightly focused
beam the polarisation state varies across the focal spot and a
longitudinal $E_z$ component appears — the on-axis field is no
longer purely transverse.  `richards_wolf_focus` integrates
plane-wave contributions over the exit-pupil solid angle to return
the full complex $(E_x, E_y, E_z)$ near focus; `debye_wolf_psf`
wraps it and returns the intensity PSF
$|E_x|^2 + |E_y|^2 + |E_z|^2$.

**The physical picture.**  Each point of the exit pupil launches a
plane wave converging toward focus at its own angle.  At high NA
those angles are steep, so the waves arrive non-paraxially and their
($\mathbf{E}$-vector) polarisations no longer all point the same
way — they must be tilted to stay transverse to their own
propagation direction.  Richards-Wolf adds them up *as vectors*,
which is why a longitudinal $E_z$ emerges on-axis: it's the residue
of all those tilted transverse fields.  This is the correct tool for
NA > 0.5 vector focus — including the case the vectorial-HFPI
section points you to, where the dropped-$E_z$ projection is not
good enough.

The integral (Richards & Wolf 1959, Eq. 3.7) is

$$
\mathbf{E}(P) = -\,\frac{i k f}{2\pi}\,e^{+ikf}
\int\!\!\int \mathbf{E}_\infty(\theta,\phi)\,
e^{\,i\mathbf{k}\cdot\mathbf{r}}\,\sin\theta\;d\theta\,d\phi,
$$

evaluated here by FFT over a Cartesian pupil grid.  The change of
variables $(\theta,\phi)\to(k_x,k_y)$ introduces the Jacobian
$1/(k^2\cos\theta)$ and the pupil mapping $x_\mathrm{pupil}=f\sin\theta$
gives $dk_x = (k/f)\,dx_\mathrm{pupil}$, so the discrete prefactor
is

$$
\texttt{rw\_prefactor}
= -\,\frac{i k}{2\pi f}\,e^{+ikf}\;dx_\mathrm{pupil}^2 ,
$$

i.e. the amplitude scales as $1/f$ (intensity as $1/f^2$) with an
on-axis phase $+ikf$ — consistent with every other forward
propagator under $e^{-i\omega t}$.  The pupil is apodised by the
aplanatic-plus-Jacobian factor $1/\sqrt{\cos\theta}$ and masked to
the geometric exit pupil $\sin\theta \le \mathrm{NA}$.

> **Focal pitch is FFT-fixed.**  The focal-plane pitch is set by the
> FFT to $dx_\mathrm{focal} = \lambda f / (N_\mathrm{focal}\,dx_\mathrm{pupil})$
> regardless of any user-supplied `dx_focal` (which only relabels
> the axes — the code warns if it disagrees with the natural pitch).
> For an arbitrary focal pitch you need a Bluestein/chirp-Z backend.

`polarization` accepts `'x'` (default), `'y'`, `'circular'`, or an
explicit `(px, py)` Jones tuple.  Multiple `z_planes` return a
through-focus stack of shape `(N_z, N_focal, N_focal)`.

> See [[Physics-IX-Polarization-and-Vector]] for the full Richards-Wolf
> derivation and the trade-offs vs. vectorial HFPI.

---

## See also

* [[Function Reference Propagation]] — classical free-space (ASM,
  Fresnel, Fraunhofer, Rayleigh-Sommerfeld).
* [[Function Reference Asymptotic]] — phase-space asymptotic / LG
  aberration tensor.
* [[Partial-Coherence-Sources]] — Schell-model source factories and
  the mutual-coherence-function object feeding `propagate_ensemble`.
* [[Physics-IX-Polarization-and-Vector]] — Richards-Wolf / Debye-Wolf theory
  + when to use it vs. vectorial HFPI.
* [[Gaussian Beamlet Decomposition]] — theory + design tradeoffs.
* [[Huygens Fresnel Path Integration]] — theory + sampling
  strategies.
* [[Multi Huygens Surface and Patches]] — pipeline composition
  patterns.
* `validation/propagators/test_propagation.py`,
  `validation/propagators/test_gbd.py`,
  `validation/propagators/test_hfpi.py` etc. in the repo —
  per-propagator validation tests.

---

*Verified against LumenAiry v5.14.3 (`pip install lumenairy`;
Python ≥ 3.10).*
