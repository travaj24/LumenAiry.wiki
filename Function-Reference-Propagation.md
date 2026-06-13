# Function Reference — Propagation

The `lumenairy.propagation` module exposes a family of free-space
propagators, each suited to a different regime — plus a top-level
smart dispatcher (`propagate`) and an ASM-family auto-selector
(`asm_propagate` / `which_propagator`) that pick one for you.  Each
propagator accepts a complex 2-D field; the constant-grid kernels
return a complex 2-D field, while the grid-rescaling kernels
(`fresnel_propagate`, `fraunhofer_propagate`,
`scalable_angular_spectrum_propagate`) return a 3-tuple
`(E_out, dx_out, dy_out)`.  Coordinate conventions follow
[[Theory and Conventions]].

> **Physical picture.**  Every propagator answers the same
> question — "given the field on this plane, what is the field on a
> plane a distance `z` downstream?" — but each makes a different
> trade between exactness, speed, and how the output is sampled.
> The angular-spectrum method is exact but keeps the grid fixed;
> the Fresnel/Fraunhofer kernels are paraxial approximations that
> let the output grid grow as the beam spreads; the MFT variants
> let you point a fine output window anywhere you like.  Pick by
> the regime (see the Quick chooser), or let `propagate` /
> `asm_propagate` decide.

> **Looking for GBD, HFPI, vectorial HFPI, MHS pipelines, or
> sub-aperture patch propagation?**  Those are *specialty*
> propagators that handle regimes the classical free-space ones
> can't; they have their own reference page —
> [[Function Reference Advanced Propagators]].  Also see
> [[Function Reference Asymptotic]] for the phase-space
> asymptotic family.

## Quick chooser

For a field of extent `L = N * dx` propagating distance `z`:

| Regime | Use |
|---|---|
| `z << L² / (N · λ)` (small distance, near field) | [`angular_spectrum_propagate`](#angular_spectrum_propagate) |
| `z ~ L² / (N · λ)` (intermediate) | ASM or [`scalable_angular_spectrum_propagate`](#scalable_angular_spectrum_propagate) |
| `z >> L² / (N · λ)` (long distance) | [`scalable_angular_spectrum_propagate`](#scalable_angular_spectrum_propagate) |
| `z → ∞` (far field) | [`fraunhofer_propagate`](#fraunhofer_propagate) |
| Beam arrives at an angle | [`angular_spectrum_propagate_tilted`](#angular_spectrum_propagate_tilted) |
| Few-wavelength near field, no band-limit smearing | [`rayleigh_sommerfeld_propagate`](#rayleigh_sommerfeld_propagate) |
| Quick-and-dirty paraxial regime | [`fresnel_propagate`](#fresnel_propagate) |
| Resample a field onto a new grid | [`resample_field`](#resample_field) |
| **Focal-plane zoom** onto an arbitrary output grid (`dx_out`, `N_out`, off-axis centre) | [`fresnel_propagate_mft`](#fresnel_propagate_mft), [`fraunhofer_propagate_mft`](#fraunhofer_propagate_mft), [`angular_spectrum_propagate_mft`](#angular_spectrum_propagate_mft) |
| Auto-pick propagator from field + distance | `propagate(E, z=..., wavelength=..., dx=...)` — see [Smart dispatch](#smart-dispatch-propagate) below and [[Function Reference Advanced Propagators]] |
| Auto-pick within the ASM family (advisor + runner) | [`which_propagator`](#auto-selecting-an-asm-family-propagator) / [`asm_propagate`](#auto-selecting-an-asm-family-propagator) |
| Partial-coherence / Schell-model ensemble | [`propagate_ensemble`](#propagate_ensemble) — see [[Partial-Coherence-Sources]] |
| Modal beamlet propagation through compound systems | `propagate_gbd_*` — see [[Function Reference Advanced Propagators]] |
| Monte-Carlo path-integral propagation (rough surfaces, scattering) | `propagate_hfpi_*` — see [[Function Reference Advanced Propagators]] |
| Large grids via patch decomposition | `propagate_subaperture_asymptotic` — see [[Function Reference Advanced Propagators]] |

---

## `angular_spectrum_propagate`

```python
angular_spectrum_propagate(E_in, z, wavelength, dx, dy=None,
                           bandlimit=True, return_transfer_function=False,
                           use_gpu=False, verbose=False)
```

The workhorse propagator.  Exact within scalar diffraction theory
— no paraxial / Fresnel / small-angle approximation.  Output grid
is the **same** as the input grid.

> **What ASM physically does.**  Any field on a plane can be
> written as a sum of tilted plane waves — that decomposition *is*
> the 2-D Fourier transform, and each Fourier component `(kx, ky)`
> is one plane wave heading in a particular direction.  ASM takes
> the FFT of the input (split the field into directions, like a
> prism), advances each plane wave by the phase it accumulates over
> distance `z` — multiply by `exp(i·kz·z)` with
> `kz = sqrt(k² − kx² − ky²)` — then inverse-FFTs to recombine them
> (re-merge the directions).  Because the only approximation is
> scalar (no vector coupling), it is **exact** for propagating
> waves: reach for it as the default whenever the beam stays inside
> the grid window, i.e. near and intermediate distances. For `z`
> large enough that the beam diverges past the window, switch to
> SAS or Fraunhofer, which let the output grid grow.

**Parameters**

- **`E_in`** — complex `(Ny, Nx)` field.  NumPy or CuPy.
- **`z`** *(float, m)* — propagation distance.  Negative `z` is
  backward propagation (toward source).
- **`wavelength`** *(float, m)* — vacuum wavelength.
- **`dx`** *(float, m)* — pixel pitch in x.
- **`dy`** *(float, optional)* — pitch in y; defaults to `dx`.
- **`bandlimit`** *(bool, default True)* — apply the
  Matsushima-Shimobaba (2009) anti-alias mask.  Cutoff per axis is
  `f_max = L / (2λ|z|)`.  Recommended for long propagation; turn
  off only when you know the field's support is well inside the
  grid.

  > **Why the mask exists (and the geometry of the cutoff).**  On a
  > finite grid the transfer-function phase `kz·z` winds faster and
  > faster as the spatial frequency rises; past a certain frequency
  > it advances by more than π between adjacent pixels, so those
  > high-angle plane waves can no longer be sampled — they *alias*
  > and wrap around as fake content (typically a checkerboard or
  > ringing artifact). The mask simply discards the plane-wave
  > directions that would alias at this `z`.  The cutoff has a clean
  > geometric meaning: a plane wave travelling at angle `θ` walks
  > sideways by `z·tanθ` over distance `z`; once that lateral walk
  > exceeds the grid half-width `L/2`, the wave has left the window
  > entirely and is physically meaningless to keep — and that
  > walk-off condition is exactly `f_max = L/(2λ|z|)`.
- **`return_transfer_function`** *(bool)* — also return the ASM
  transfer function `H` (useful for caching repeated
  same-distance propagations).
- **`use_gpu`** *(bool)* — dispatch to CuPy.  Auto-on if `E_in`
  is already a CuPy array.

**Sampling rule:** `dx < λ/2` is necessary but not sufficient.
For aliasing-free propagation also require `L > 2 λ |z| / d_min`,
where `d_min` is the smallest feature you need to resolve.

**Memory:** ~3x the input array (input + FFT + transfer function).

---

## `angular_spectrum_propagate_tilted`

```python
angular_spectrum_propagate_tilted(E_in, z, wavelength, dx, dy=None,
                                  tilt_x=0.0, tilt_y=0.0, bandlimit=True,
                                  *, tilt_x_deg=None, tilt_y_deg=None)
```

ASM with a carrier-tilt removal step.  Lets you propagate a beam
arriving at a non-trivial angle to the grid axes without the field
walking off the grid window between source and target.

- **`tilt_x`, `tilt_y`** *(float, rad)* — propagation direction
  relative to the z-axis.  Carrier spatial frequencies are
  `fx0 = sin(tilt_x)/λ`, `fy0 = sin(tilt_y)/λ`.
- **`tilt_x_deg`, `tilt_y_deg`** *(float, deg, keyword-only)* —
  the same tilt expressed in **degrees**.  When supplied they take
  precedence over the radian forms; `_deg` is the canonical
  user-facing angle unit across LumenAiry, so prefer these for
  hand-entered angles.

The function demodulates `E_in` by the carrier, propagates the
baseband with a frequency-shifted transfer function, then
remodulates.  At `tilt_x = tilt_y = 0` it reduces to standard ASM.

---

## `fresnel_propagate`

```python
fresnel_propagate(E_in, z, wavelength, dx, dy=None)
```

Single-FFT Fresnel (paraxial) diffraction.  Faster than ASM at
long distance but **changes the grid spacing** in the output
plane:

```
dx_out = λ z / (N · dx)
```

Returns `(E_out, dx_out, dy_out)`.  Use when the paraxial
approximation holds and you want the natural Fresnel-scaled output
grid.  For a constant-grid version use
`scalable_angular_spectrum_propagate`.

> **Fresnel vs Fraunhofer — the parabola-vs-point picture.**  The
> exact spherical wavefront from a point on the aperture is
> awkward; Fresnel *approximates that sphere by a parabola* (a
> quadratic phase across the input), which is the paraxial
> approximation — accurate for small angles. Fraunhofer goes one
> step further and drops the input quadratic phase entirely, valid
> only once you are so far away that the whole aperture looks like
> a single point (`z >> a²/λ`); there the far field is *literally*
> the Fourier transform of the aperture.  Both rescale the output
> grid because, as the wave spreads, a fixed number of samples must
> cover a physically larger region — so the output pitch
> `dx_out = λz/(N·dx)` grows with `z`.

> **Forward-only.**  `z` must be `> 0`; Fresnel is a
> forward-propagating paraxial kernel and raises `ValueError` on
> `z <= 0`.  Fresnel, Fraunhofer, RS, and SAS are *all* forward-only;
> to back-propagate, use
> [`angular_spectrum_propagate`](#angular_spectrum_propagate) (or
> `angular_spectrum_propagate_mft` for a custom output pitch) — ASM
> is the only family that handles negative `z` correctly.

---

## `fraunhofer_propagate`

```python
fraunhofer_propagate(E_in, z, wavelength, dx, dy=None)
```

Single-FFT far-field diffraction.  Output is the (scaled) Fourier
transform of the input — drops the **input-plane** quadratic
Fresnel phase $\exp(ik(\xi^2+\eta^2)/2z)$ that `fresnel_propagate`
applies inside the integral.  The **output-plane** quadratic
$\exp(ik(x^2+y^2)/2z)$ is still applied, just like in
`fresnel_propagate`.  Returns `(E_out, dx_out, dy_out)` with the
same `dx_out = λ z / (N · dx)` scaling.  Use only when `z` is
truly in the far field (`z >> N²·dx² / λ`, the Fraunhofer
condition).

> **Forward-only.**  Like `fresnel_propagate`, Fraunhofer requires
> `z > 0` and raises `ValueError` on `z <= 0`; it is the far-field
> limit of Fresnel and inherits the same forward-only restriction.
> Back-propagate with ASM (the only family that accepts negative
> `z`).

---

## Arbitrary-output-grid propagators (MFT family)

The three propagators in this group — `fresnel_propagate_mft`,
`fraunhofer_propagate_mft`, and `angular_spectrum_propagate_mft` —
are the **matrix-Fourier-transform** counterparts of the natural-grid
Fresnel / Fraunhofer / ASM functions above.  They evaluate the
diffraction integral on an **arbitrary user-specified output grid**
(`dx_out`, `N_out`, off-axis `centre_out`) instead of being forced
onto the FFT-natural sampling.

Implementation is a **Bluestein chirp-Z transform** (O((N+M)·log(N+M))
per axis), not a literal matrix-DFT — same effect, but ~50-1000×
faster than the O(N²M²) direct MDFT once `N`, `M ≳ 256`.

> **Why you would ever want this (the optical-loupe analogy).**  A
> plain FFT does not let you choose the output pixel size — it is
> locked to `λz/(N·dx)`.  So if you want to zoom into the bright
> core of a focal spot and sample it finely, an FFT would force you
> to zero-pad the input pupil to enormous sizes (a huge, mostly
> wasted grid) just to make the output pitch small enough.  The
> Bluestein/MFT trick instead lets you point a fine, arbitrarily
> placed output window anywhere in the diffraction pattern, at
> exactly the resolution you ask for, cheaply — like cropping and
> zooming with an optical loupe instead of re-rendering the entire
> scene at higher resolution.

When to use the MFT family over the natural-grid version:

- **Focal-plane zoom.**  Sample the diffraction-limited PSF core
  at sub-FFT-pitch resolution (`dx_out << λ·f / (N·dx_in)`) without
  zero-padding the input pupil to enormous sizes.
- **Off-axis sampling.**  Evaluate the far field at an exoplanet's
  predicted location relative to the stellar chief by setting
  `centre_out = (x_offset, y_offset)`.
- **Coronagraph pipelines.**  The forward→focal-plane and back→pupil
  steps in a vortex / Lyot coronagraph need fine focal sampling
  to resolve the mask features cleanly; the MFT variants let each
  step pick its own grid.
- **Independent input / output sampling.**  When the input is a
  large pupil at one pitch and you want to look at the output at
  a wildly different pitch (e.g. a 30 mm pupil at 5 µm pitch
  imaged onto a 50 µm detector at 4.5 µm pitch over 1 m), the MFT
  variants do that in one call.

> **Forward-only (Fresnel/Fraunhofer MFT).**  `fresnel_propagate_mft`
> and `fraunhofer_propagate_mft` inherit the forward-only
> restriction of their natural-grid parents and raise `ValueError`
> on `z <= 0`.  Only `angular_spectrum_propagate_mft` supports
> negative `z` (back-propagation) — use it for MFT-style
> back-propagation at a custom output pitch.

Same physics, same conventions, same sign of the carrier as the
natural-grid versions.  At the natural grid
(`dx_out = dx_in`, `N_out = N_in`, `centre_out = (0, 0)`) all three
MFT functions agree with their natural-grid counterparts to
float64 round-off (~1e-12 relative error).

> **Caching.**  `angular_spectrum_propagate_mft` caches the
> input-grid transfer function `H` (keyed by `(N, dx_in, dy_in,
> wavelength, z, bandlimit, dtype)`) just like
> `angular_spectrum_propagate` does, with an `'ASM_MFT'`
> discriminator so the two propagators do not collide in the
> cache.  Per-call cost on a warm cache: ~530 ms at N=1024 vs
> ~1420 ms cold (typical `centre_out` sweep workload).

### `fresnel_propagate_mft`

```python
fresnel_propagate_mft(E_in, z, wavelength, dx_in, dx_out, N_out,
                      *, dy_in=None, dy_out=None,
                      centre_out=(0.0, 0.0), use_gpu=False)
```

Paraxial Fresnel diffraction onto an arbitrary user-specified output
grid.  Single-FFT carrier + input quadratic-phase Fresnel integral,
with the FT step replaced by Bluestein chirp-Z that targets exactly
the requested output grid.

**Parameters**

- **`E_in`** — complex `(Ny, Nx)` field on a centred grid.
- **`z`** *(float, m)* — propagation distance.
- **`wavelength`** *(float, m)*.
- **`dx_in`** *(float, m)* — input grid pitch in x.
- **`dx_out`** *(float, m)* — **independent** of `dx_in` and `z`; pick
  whatever output sampling you want.  Sub-`λ·z/(N·dx_in)` is the
  focal-plane-zoom regime.
- **`N_out`** *(int)* — output grid size (square: `N_out × N_out`).
- **`dy_in`, `dy_out`** *(float, optional)* — y pitches; default to
  their x counterparts.
- **`centre_out`** *(tuple, m)* — physical `(x, y)` centre of the
  output grid.  Default `(0, 0)` (on-axis).
- **`use_gpu`** *(bool)* — dispatch to CuPy; auto-on if `E_in` is a
  CuPy array.

**Returns** complex `(N_out, N_out)` field on the user's centred
grid, with the same `exp(i·k·z) / (i·λ·z)` carrier prefactor as
`fresnel_propagate`.

```python
import lumenairy as la

# 100-mm singlet exit pupil, then zoom in 4× on the focal core
E_exit = la.apply_real_lens(E_in, lens, wavelength=1.31e-6, dx=5e-6)
dx_focal = (1.31e-6 * 0.1) / (1024 * 5e-6) / 4          # 4× zoom
E_focal = la.fresnel_propagate_mft(
    E_exit, z=0.1, wavelength=1.31e-6,
    dx_in=5e-6, dx_out=dx_focal, N_out=512)
```

### `fraunhofer_propagate_mft`

```python
fraunhofer_propagate_mft(E_in, z, wavelength, dx_in, dx_out, N_out,
                         *, dy_in=None, dy_out=None,
                         centre_out=(0.0, 0.0), use_gpu=False)
```

Far-field counterpart of `fresnel_propagate_mft`: skips the
input-plane quadratic phase (assumed negligible at large `z` /
small Fresnel number) but keeps the output quadratic phase + carrier
prefactor.  Standard tool for **coronagraph and high-contrast
imaging codes** — sample the stellar PSF at sub-`λ·f/D`
resolution around an off-axis location without zero-padding.

Same parameter list as `fresnel_propagate_mft`.

```python
# Look at the far field 5 lambda*f/D off the chief ray
lam_over_D = wavelength * f / D_pupil
E_far = la.fraunhofer_propagate_mft(
    E_pupil, z=1e6, wavelength=wavelength,
    dx_in=dx_pupil, dx_out=0.2 * lam_over_D, N_out=128,
    centre_out=(5 * lam_over_D, 0.0))
```

### `angular_spectrum_propagate_mft`

```python
angular_spectrum_propagate_mft(E_in, z, wavelength, dx_in, dx_out,
                                N_out, *, dy_in=None, dy_out=None,
                                centre_out=(0.0, 0.0),
                                bandlimit=True, use_gpu=False)
```

Exact (non-paraxial) ASM onto an arbitrary output grid.  Forward FFT
of the input → transfer-function multiplication → Bluestein chirp-Z
inverse FT onto the user-specified output grid.  The right
propagator when:

- NA is high (`> ~0.1`) and the paraxial assumption in
  `fresnel_propagate_mft` breaks.
- The field has significant evanescent / sub-wavelength content
  (sub-λ structures, near field).
- You'd otherwise use `angular_spectrum_propagate`, but the natural
  FFT grid is the wrong sampling for your output plane.

Extra kwarg over the other MFTs:

- **`bandlimit`** *(bool, default True)* — Matsushima/Shimobaba
  band-limit on the ASM transfer function; same behaviour as
  `angular_spectrum_propagate`.

```python
E_out = la.angular_spectrum_propagate_mft(
    E_pupil, z=0.05, wavelength=1.55e-6,
    dx_in=2e-6, dx_out=0.5e-6, N_out=256,
    centre_out=(0.0, 0.0), bandlimit=True)
```

---

## Smart dispatch (`propagate`)

```python
propagate(E_in, *, z=None, wavelength, dx, prescription=None,
          method='auto', accuracy='balanced',
          output_grid=None, output_dx=None, return_result=False,
          **method_kwargs)
```

The top-level one-call entry point.  You hand it a field and a
geometry and it routes to the most appropriate propagator — the
free-space kernels on this page (`asm` / `sas` / `fresnel` /
`fraunhofer` / `rs`) plus the prescription-driven specialty
methods documented in [[Function Reference Advanced Propagators]]
(`maslov` / `asymptotic` / `gbd` / `hfpi` / `hf` / `mhs`).

> **Note the signature.**  Everything after `E_in` is
> **keyword-only**: `z`, `wavelength`, and `dx` must all be passed
> by name (`propagate(E, z=..., wavelength=..., dx=...)`).  This is
> a guardrail — it makes the unit of every scalar explicit at the
> call site so you cannot accidentally swap `z` and `wavelength`.

**Auto-select rules** (when `method='auto'`, no prescription):

| Condition | Chosen method |
|---|---|
| `z` is `None` or `0` | `asm` |
| `z < 0` (back-propagation) | `asm` (only ASM handles negative `z`) |
| Fresnel number `N_F = a²/(λ·|z|) < 0.1` (far field) | `fraunhofer` |
| Grid-Fresnel ratio `Q = λ·|z|/(N·dx²) > 1` | `sas` |
| otherwise | `asm` |

where `a = ½·N·dx` is the grid half-width.  The `Q > 1` test
captures the regime where the plain ASM transfer function would
alias on the grid, so SAS's variable output pitch is the right
tool.  With a **prescription** the selector instead keys off the
optics (DOE → `hfpi`; aspherics → `gbd`; hard apertures with
`accuracy='accurate'` → `hf`; else `maslov`).  `accuracy` is a
`'fast' | 'balanced' | 'accurate'` hint that only affects the
prescription branch.

**Requesting a different output grid.**  Pass `output_dx` (just the
pitch; `N_out` defaults to the input `N`) or `output_grid`
(a `(N_out, dx_out)` tuple or `{'N': ..., 'dx': ...}` dict):

- `asm` / `fresnel` / `fraunhofer` **auto-promote** to their MFT
  variants (`angular_spectrum_propagate_mft`,
  `fresnel_propagate_mft`, `fraunhofer_propagate_mft`).
- `sas` / `rs` have no MFT analogue and **raise `ValueError`**
  pointing you at `method='asm'` (which promotes to ASM-MFT).
- `gbd` / `hfpi` / `hf` forward the request to their own
  prescription-driven propagators.

**`return_result`** *(bool, default False)* — when `True`, wrap the
output in a `PropagationResult` carrying `field`, `dx`, `dy`,
`wavelength`, `z`, `method`, and a `metadata` dict (the wrapper
correctly reports the *output* pitch for the tuple-returning
kernels).  When `False`, return the bare propagator output for
zero-overhead loops.

`VALID_METHODS` is the canonical tuple of accepted `method`
strings: `('auto', 'asm', 'sas', 'fresnel', 'fraunhofer', 'rs',
'maslov', 'asymptotic', 'gbd', 'hfpi', 'hf', 'mhs')`.

---

## Auto-selecting an ASM-family propagator

When you know you want a *free-space* (ASM-family) method but not
which one, two helpers in `dispatch.py` choose for you without the
prescription machinery of `propagate`:

```python
which_propagator(E_in, z, wavelength, dx, *, tilt_x=0.0, tilt_y=0.0,
                 output_dx=None, aperture_radius=None, verbose=False)
asm_propagate(E_in, z, wavelength, dx, *, tilt_x=0.0, tilt_y=0.0,
              output_dx=None, output_N=None, aperture_radius=None,
              bandlimit=True, verbose=False, **method_kwargs)
```

- **`which_propagator`** is a *dry-run advisor*: it runs nothing
  and returns a dict
  `{'method': str, 'reason': str, 'fresnel_number': float}`.  Use
  it to document or surface a design choice in a notebook / GUI.
- **`asm_propagate`** picks *and runs* the chosen propagator,
  returning that propagator's native output (a bare `ndarray` for
  plain ASM, a 3-tuple for the MFT/rescaling variants).

The decision order: a requested `output_dx ≠ dx` → `asm_mft`;
significant tilt (`> 1e-6` rad, or via `tilt_x`/`tilt_y`) →
`asm_tilted`; `|z|` past `20×` the SAS threshold `L²/(N·λ)` →
`fraunhofer`; past `2×` → `sas`; otherwise plain `asm`.

`ASM_FAMILY` is the canonical name tuple
`('asm', 'asm_tilted', 'asm_mft', 'sas', 'fresnel', 'fraunhofer')`.

```python
advice = la.which_propagator(E, z=2.0, wavelength=1.31e-6, dx=5e-6)
# -> {'method': 'sas', 'reason': '... scalable ASM ...',
#     'fresnel_number': ...}
E_out = la.asm_propagate(E, z=2.0, wavelength=1.31e-6, dx=5e-6)
```

---

## `propagate_ensemble`

```python
propagate_ensemble(ensemble, *, dx, wavelength, propagator='asm',
                   propagator_kwargs=None, return_intensity=True,
                   return_ensemble=False, show_progress=False,
                   **kwargs)
```

Propagate a **partial-coherence** field ensemble through any
coherent propagator and recover the mutually-incoherent intensity.
The Schell-model factories (see [[Partial-Coherence-Sources]])
return a `(n_realizations, Ny, Nx)` stack of coherent-mode /
random-phase realisations; the coherent propagators on this page
take 2-D inputs and reject 3-D ensembles.  This helper iterates
each realisation through `propagator` and averages the
intensities, giving the canonical Wolf coherence-theory result

$$
I_\text{partial}(\mathbf{r}) =
\big\langle\, |E_k(\mathbf{r})|^2 \,\big\rangle_k .
$$

> **What this physically means.**  A partially-coherent source is
> modelled as an *ensemble of fully-coherent fields* that never
> interfere with one another.  Each member propagates by ordinary
> diffraction; what a detector sees is the **incoherent sum of
> their intensities**, not the (coherent) sum of their fields.
> Averaging `|E_k|²` over the ensemble is exactly that detector
> average.

- **`propagator`** — a propagator name (`'asm'`, ...) or a callable
  with the standard `(E, z, wavelength, dx)` signature.
- **`return_intensity`** *(bool, default True)* — return the
  averaged intensity map; set `False` to get the raw propagated
  ensemble instead.
- **`return_ensemble`** *(bool, default False)* — also return the
  per-realisation propagated stack alongside the intensity.

---

## `rayleigh_sommerfeld_propagate`

```python
rayleigh_sommerfeld_propagate(E_in, z, wavelength, dx, dy=None,
                              bandlimit=False,
                              use_gpu=False, verbose=False)
```

First Rayleigh-Sommerfeld solution computed as a spatial-domain
convolution with the free-space Green's function (Goodman,
*Introduction to Fourier Optics*, eq. 3-43)

$$
h(x, y, z) = \frac{1}{2\pi}\,\frac{z}{r^{2}}
             \left(\frac{1}{r} - ik\right) e^{ikr},
\qquad r = \sqrt{x^{2}+y^{2}+z^{2}}
$$

via zero-padded FFT.  Captures near-field diffraction without
ASM's band-limiting approximation, at ~4x ASM cost and ~6x memory.

> **Mind the sign.**  The radial factor is `(1/r − ik)`, **not**
> `(ik − 1/r)`.  The library carries an explicit note (`rs.py`) that
> a pre-4.10 implementation flipped this to `(ik − 1/r) = −h`, which
> left `|E|²` (intensity) correct but put any *coherent* sum of an
> RS field with an ASM/Fresnel field 180° out of phase.  If you
> superpose RS with another propagator, the `(1/r − ik)` form is the
> one that agrees in phase.

Use when:

- Propagating a few wavelengths (where ASM band-limiting can
  suppress valid high-`k` content).
- Cross-checking ASM results.
- Computing reference solutions for validation.

At long distances ASM (with `bandlimit=False`) and RS agree to
machine precision.

> **Forward-only.**  As of 4.12 RS requires `z > 0` and raises
> `ValueError` on `z <= 0` (pre-4.12 it silently built a
> 180°-wrong-phase kernel for back-propagation).  Use
> `angular_spectrum_propagate` / `angular_spectrum_propagate_mft`
> for negative `z`.

- **`bandlimit`** *(bool, default False)* — apply a Matsushima-style
  frequency cutoff to the FFT'd kernel `H = FFT(h)`, computed on the
  padded (2N×2N) grid:
  `f_max = (2·N·dx) / (2·λ·|z|)`.  Default `False` preserves the
  historical "exact Green's function" character of RS that justifies
  its use over ASM in the near field; set `True` to suppress aliasing
  artifacts on coarse grids at long propagation distances (the same
  regime where ASM's `bandlimit=True` default is needed).  The cached
  H is keyed on the bandlimit flag, so the two variants do not
  collide.

The FFT'd kernel `H` is cached on the NumPy backend keyed on
`(2·Ny, 2·Nx, dy, dx, λ, z, bandlimit, dtype)` plus an `'RS'`
discriminator; repeat calls at the same geometry skip the kernel
build and its FFT (~2-4× warm-call speedup at N=1024-2048).  The
cache is shared with `angular_spectrum_propagate` and obeys the same
byte budgets configured via `set_asm_cache_size`.

---

## `scalable_angular_spectrum_propagate`

```python
scalable_angular_spectrum_propagate(E_in, z, wavelength, dx,
                                    pad=2, skip_final_phase=False,
                                    use_gpu=False, verbose=False)
```

Heintzmann-Loetgering-Wechsler 2023 three-FFT kernel.  Produces a
**variable output pitch** so you can propagate over distances that
would require an impractical grid for plain ASM.

> **Why a growing output pitch is the point.**  A beam that has
> diverged over a long distance is physically much wider than the
> input aperture.  To capture it with plain ASM at the original
> fine pitch you would need an absurd number of samples (the window
> has to grow but the pitch stays fixed).  SAS instead lets the
> output *pixels* grow with `z` (`dx_out = λz/(pad·N·dx)`) so the
> spread-out beam still fits inside the same `N×N` grid — while a
> precompensation phase preserves the phase accuracy that a plain
> Fresnel rescaling would lose.  Reach for SAS in the
> "medium-to-far field" gap between ASM (output too small) and
> Fraunhofer (not yet the true far field).

The output pitch is

```
dx_out = λ · z / (pad · N · dx)
```

Returns `(E_out, dx_out, dy_out)`.  Input must be square.

> **Forward-only.**  SAS requires `z > 0` and raises `ValueError`
> on `z <= 0` (the variable-pitch rescaling and the `z_limit`
> bound assume forward propagation).  Use ASM / ASM-MFT for
> back-propagation.

- **`pad`** *(int, default 2)* — zero-padding factor before the
  kernel.  Larger reduces aliasing at higher cost; the reference
  paper uses 2.
- **`skip_final_phase`** *(bool)* — drop the post-FFT quadratic
  phase.  Output is correct in *intensity* but not phase; saves
  one N² multiply.

The closed-form `z_limit` from the paper bounds the propagation
distance for which the kernel remains valid at the input
sampling; we warn (not raise) when `z > z_limit` so you can still
experiment.

The three padded-grid kernels (`delta_H`, `H1`, and the optional
`H2`) are bundled into one cache entry keyed on
`(N_pad, dx, λ, z, skip_final_phase, dtype)` plus a `'SAS'`
discriminator (~2× warm-call speedup across N=512-2048).

**Reference:** Heintzmann, Loetgering, Wechsler, *Optica*
**10**(11):1407, 2023, doi:10.1364/OPTICA.497809.

---

## Grid utilities

These are not propagators — they move a field between grids or
between phase conventions, and naturally sit alongside the
grid-rescaling propagators above (whose changing output pitch is
exactly the problem they solve).

### `resample_field`

```python
resample_field(E_in, dx_in, dx_out, N_out=None, order=3)
```

Resample a complex optical field onto a new grid spacing.  Real
and imaginary parts are interpolated separately with `scipy.ndimage`
(default `order=3` cubic).

- **`N_out`** *(int, optional)* — output grid size; defaults to
  `int(N_in · dx_in / dx_out)`.

Use when you need to register a propagated field onto a coarser
sensor grid, or feed a fixed-grid downstream stage from a
Fresnel-scaled output.

> **Phase-ramp interpolation foot-gun.**  Physically: a tilted or
> converging field has a phase that spins through many cycles per
> pixel, so its real and imaginary parts are themselves fast sine
> waves.  Interpolating those sine waves between samples is like
> trying to redraw a fast oscillation from too few dots — you get
> beat-frequency (aliasing) artifacts.  Subtracting the known
> reference phase first makes the residual field smooth (slowly
> varying), so interpolation becomes safe again.  Concretely:
> separately interpolating
> Re and Im is correct only when both are *slowly varying* on the
> grid.  For fields with strong phase ramps (tilted plane waves,
> converging beams, fields near a focus) Re and Im are rapidly
> oscillating high-frequency signals; cubic-spline interpolation
> of each separately introduces phase-error artefacts that can
> corrupt the field.  The safe pattern for phase-ramped fields:
>
> 1. Subtract a reference phase (tilt / converging-sphere /
>    chief-ray) from `E_in`.
> 2. Resample the now slowly-varying residual.
> 3. Re-apply the reference phase on the new grid.
>
> For fields that are already nearly real-valued or near the
> waist, the direct call is fine.

### `apply_fresnel_curvature`

```python
apply_fresnel_curvature(E, dx, wavelength, R, sign=+1, dy=None)
```

Multiply (or divide) a Fresnel quadratic phase
$\exp(i\,\mathrm{sign}\cdot k\,r^{2}/(2R))$ into a field, where
$r^{2}=x^{2}+y^{2}$ on a chief-centred grid.  This is the
**inter-library convention bridge**: LumenAiry (and the standard
Fresnel/ASM family — LightPipes, prysm, diffractio, POPPY, Zemax
POP) keep the **full physical phase** at the output plane, whereas
ray-trace-rooted aberration tools (OPDPy, Zemax `OPDX` operands)
store the **chief-relative OPD**, which implicitly subtracts the
natural Gaussian-beam wavefront curvature at the image plane.  The
two differ by exactly this quadratic phase with `R` = the
image-plane wavefront radius of curvature (for a thin-lens imager,
`R = image_distance − focal_length`).

> **Physical picture.**  "Chief-relative OPD" measures wavefront
> error *against a perfectly focusing reference sphere*; "absolute
> phase" measures it against a flat plane.  Adding back that
> reference sphere (`sign=+1`) converts the former into the latter;
> removing it (`sign=-1`) goes the other way.  Round-trip both
> directions to compare a LumenAiry field against an OPDPy/Zemax
> wavefront.

- **`R`** *(float, m)* — wavefront radius of curvature.  `R = 0`,
  `±inf`, or `NaN` is treated as a no-op (afocal sections pass
  through unchanged).
- **`sign`** *(int, ±1)* — `+1` adds curvature (chief-relative →
  absolute), `-1` removes it (absolute → chief-relative).
- **`dy`** *(float, optional)* — y pitch; defaults to `dx`.

```python
# OPDPy / Zemax-OPD  ->  LumenAiry / LightPipes (add curvature):
E_absolute = la.apply_fresnel_curvature(
    E_chief_relative, dx, wavelength, R=v - f, sign=+1)
# LumenAiry / LightPipes  ->  chief-relative (remove curvature):
E_chief_relative = la.apply_fresnel_curvature(
    E_absolute, dx, wavelength, R=v - f, sign=-1)
```

See [[Phase-Conventions-and-Inter-Library-Comparison]] for the full
derivation and worked OPDPy/Zemax cross-checks.

---

## `angular_spectrum_propagate_batch` (submodule-only)

> **Not a top-level export.**  `angular_spectrum_propagate_batch`
> is a power-user variant that is deliberately **excluded** from
> the top-level `lumenairy.__all__` — `la.angular_spectrum_propagate_batch`
> raises `AttributeError`.  Reach it from the submodule:
>
> ```python
> from lumenairy.propagators.propagation import (
>     angular_spectrum_propagate_batch)
> ```

```python
angular_spectrum_propagate_batch(
    E_stack, z, wavelength, dx, dy=None,
    bandlimit=True, use_gpu=False, verbose=False,
) -> ndarray
```

Batch propagation of a 3-D stack of fields with shape
`(N_planes, Ny, Nx)` over a SINGLE distance `z` at a SINGLE
wavelength.  The transfer function `H(kx, ky)` is computed once
and re-used across every plane in the stack — substantially
faster than a Python loop of `angular_spectrum_propagate` calls
once `N_planes ≳ 5`.  Returns an `(N_planes, Ny, Nx)` complex
output.

```python
import numpy as np
from lumenairy.propagators.propagation import (
    angular_spectrum_propagate_batch)
E_stack = np.stack([E1, E2, E3])  # (3, 2048, 2048)
E_out = angular_spectrum_propagate_batch(
    E_stack, z=0.1, wavelength=1.064e-6, dx=1e-6)
```

For DIFFERENT `z` values per plane, use a single
`angular_spectrum_propagate` per plane in a list comprehension
(or pass `np.array([z1, z2, ...])` to functions that support
broadcasting; this batch helper is the same-`z` shortcut).

---

## Cache and backend control

> **Two homes.**  `set_default_complex_dtype` /
> `set_asm_cache_size` / `clear_asm_caches` operate on the
> transfer-function cache used by the propagators on *this* page.
> The pyFFTW **planner** controls (`set_fft_plan_cache_size`,
> `set_fft_threads`, `set_fft_fallback`, `reset_fft_backend`, and
> the `set_pyfftw_planner` / `warmup_fft_plans` tuning ladder) are
> documented in full on [[Function-Reference-Memory]]; they are
> listed here only because they tune the same propagation calls.

```python
set_default_complex_dtype(np.complex64)   # or complex128
get_default_complex_dtype()

set_asm_cache_size(N_entries)             # ASM transfer-function cache
set_fft_plan_cache_size(N_entries)        # pyFFTW plan cache
clear_asm_caches()

set_fft_threads(N)                        # pyFFTW thread count
set_fft_fallback(True | False)            # fall back to numpy if pyFFTW errors
reset_fft_backend()                       # rebuild pyFFTW state
```

The ASM transfer-function cache is keyed by `(shape, z, wavelength,
dx, dy, bandlimit, dtype)` and survives between calls — re-using
the same propagation parameters in a loop is amortized to a single
H build.  The cache is sized in *number of entries* (default 8)
and total bytes (default 8 GB) with a 2 GB per-entry cap to
prevent a single huge `H` from squeezing everything else out.

The same cache is shared across the propagator family, each
tagged with a discriminator string in its key so entries don't
collide:

| Propagator | Tag | What's cached |
|---|---|---|
| `angular_spectrum_propagate` | (untagged) | `H = exp(i·kz·z)` |
| `angular_spectrum_propagate_tilted` | `'ASM_TILTED'` | shifted-carrier `H(fx + fx0, fy + fy0)` |
| `angular_spectrum_propagate_mft` | `'ASM_MFT'` | input-grid H (Bluestein step is per-call) |
| `rayleigh_sommerfeld_propagate` | `'RS'` | `H = FFT(h)` on the padded grid |
| `scalable_angular_spectrum_propagate` | `'SAS'` | tuple `(delta_H, H1, H2_or_None)` on the padded grid |

`set_asm_cache_size` adjusts the count and byte caps for all of
these together.  Tuple-bundled entries (the SAS case) are accounted
for via summed array `nbytes`.

`PYFFTW_AVAILABLE`, `CUPY_AVAILABLE`, `NUMEXPR_AVAILABLE`, and
`DEFAULT_COMPLEX_DTYPE` are all importable from the top-level
package for runtime backend introspection.

> **FFT-planner controls live in [[Function-Reference-Memory]].**
> `set_pyfftw_planner('FFTW_MEASURE')`, `warmup_fft_plans(shape)`,
> and `set_fft_threads(n)` configure the FFT backend used by the
> propagators on this page; see the dedicated FR sub-page for the
> tuning ladder (`FFTW_ESTIMATE` → `FFTW_MEASURE` → `FFTW_PATIENT`)
> and the RAM-budget helpers (`set_max_ram`, `pick_batch_size`)
> that interact with the FFT cache.

---

## Input validation

Every public propagator entry routes through an internal
`_validate_propagator_inputs` helper that surfaces silent-garbage
configurations as descriptive errors before the FFT runs:

| Garbage | What happens |
|---|---|
| `wavelength = 0` or negative | `ValueError("... wavelength must be positive [m]; ...")` |
| `wavelength = 1.31` (forgot to convert to metres) | `ValueError` — `wavelength = 1.31 m looks suspicious (> 1 mm)`; the hard threshold is `> 1 mm` (`1310 nm -> 1.31e-6`) |
| `dx = 0` or negative | `ValueError("... dx must be positive [m]; ...")` |
| `dx = 2.0` (forgot metres) | `ValueError` — `dx = 2.0 m looks suspicious (> 100 mm)`.  The **hard** threshold is `> 100 mm`; between **1 mm and 100 mm** the helper emits a one-time `RuntimeWarning` and proceeds (to allow mm-scale large-telescope-pupil sampling), it does **not** error |
| 1-D or 3-D `E_in` | `ValueError("... E_in must be a 2-D array of shape (Ny, Nx); got shape ...")` (the shared `_check_2d_scalar_field` guard fires first for `PartialCoherenceMCF` / 3-D ensemble inputs) |
| Undersized array (`< 4` per axis) | `ValueError("... E_in is too small (NxN); each axis must be >= 4 samples ...")` (there is no separate "empty" message) |
| Non-finite `z` | `ValueError("... z must be a finite real scalar; ...")` (any finite sign is allowed; `z = 0` returns the input unchanged) |

The helper is prefixed with `_` because it's not intended to be
called directly; consume the descriptive errors via the public
propagators.  If you want to validate a *prescription* dict against
its own rules ahead of time, use the top-level
[`validate_prescription`](Function-Reference-Prescriptions#validate_prescription)
(defined in `lumenairy.raytrace.trace` and re-exported as
`lumenairy.validate_prescription` — it is **not** in
`lumenairy.io`).

---

## See also

- [[Theory and Conventions]] — the math behind the ASM transfer
  function.
- [[Function Reference Lenses]] — what to do with a propagated
  field once it hits a lens.
- [[Function Reference Advanced Propagators]] — the
  prescription-driven specialty methods (`maslov` / `gbd` /
  `hfpi` / `hf` / `mhs`) that `propagate` can also route to.
- [[Partial-Coherence-Sources]] — the Schell-model factories that
  feed `propagate_ensemble`.
- [[Phase-Conventions-and-Inter-Library-Comparison]] — the
  absolute-phase vs chief-relative-OPD bridge that
  `apply_fresnel_curvature` implements.
- `validation/test_propagation.py` in the repo has worked
  examples for every propagator above plus cross-checks between
  them.
