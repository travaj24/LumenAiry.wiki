# Function Reference — Propagation

The `lumenairy.propagation` module exposes six free-space
propagators, each suited to a different regime.  All accept a
complex 2-D field and return a complex 2-D field; coordinate
conventions follow [[Theory and Conventions]].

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
| Auto-pick propagator from field + distance | `propagate(E, z, ...)` — see [[Function Reference Advanced Propagators]] |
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
                                  tilt_x=0.0, tilt_y=0.0, bandlimit=True)
```

ASM with a carrier-tilt removal step.  Lets you propagate a beam
arriving at a non-trivial angle to the grid axes without the field
walking off the grid window between source and target.

- **`tilt_x`, `tilt_y`** *(float, rad)* — propagation direction
  relative to the z-axis.  Carrier spatial frequencies are
  `fx0 = sin(tilt_x)/λ`, `fy0 = sin(tilt_y)/λ`.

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

Returns `(E_out, dx_out)`.  Use when the paraxial approximation
holds and you want the natural Fresnel-scaled output grid.  For a
constant-grid version use `scalable_angular_spectrum_propagate`.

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
`fresnel_propagate`.  Returns `(E_out, dx_out)` with the
same `dx_out = λ z / (N · dx)` scaling.  Use only when `z` is
truly in the far field (`z >> N²·dx² / λ`, the Fraunhofer
condition).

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

## `rayleigh_sommerfeld_propagate`

```python
rayleigh_sommerfeld_propagate(E_in, z, wavelength, dx, dy=None,
                              bandlimit=False,
                              use_gpu=False, verbose=False)
```

First Rayleigh-Sommerfeld solution computed as a spatial-domain
convolution with the free-space Green's function

```
h(x, y, z) = (1 / 2π) · (z / r²) · (ik − 1/r) · exp(ikr)
```

via zero-padded FFT.  Captures near-field diffraction without
ASM's band-limiting approximation, at ~4x ASM cost and ~6x memory.
Use when:

- Propagating a few wavelengths (where ASM band-limiting can
  suppress valid high-`k` content).
- Cross-checking ASM results.
- Computing reference solutions for validation.

At long distances ASM (with `bandlimit=False`) and RS agree to
machine precision.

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
would require an impractical grid for plain ASM.  The output
pitch is

```
dx_out = λ · z / (pad · N · dx)
```

Returns `(E_out, dx_out, dy_out)`.  Input must be square.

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

## `resample_field`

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

> **Phase-ramp interpolation foot-gun.**  Separately interpolating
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

---

## `angular_spectrum_propagate_batch`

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
E_stack = np.stack([E1, E2, E3])  # (3, 2048, 2048)
E_out = la.angular_spectrum_propagate_batch(
    E_stack, z=0.1, wavelength=1.064e-6, dx=1e-6)
```

For DIFFERENT `z` values per plane, use a single
`angular_spectrum_propagate` per plane in a list comprehension
(or pass `np.array([z1, z2, ...])` to functions that support
broadcasting; this batch helper is the same-`z` shortcut).

---

## Cache and backend control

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
| `angular_spectrum_propagate` | (none, legacy) | `H = exp(i·kz·z)` |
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
`_validate_propagator_inputs` helper (4.7+) that surfaces
silent-garbage configurations as descriptive errors before the
FFT runs:

| Garbage | What happens |
|---|---|
| `wavelength = 0` or negative | `ValueError("wavelength must be positive metres")` |
| `wavelength = 1.31` (forgot to convert to metres) | `ValueError` with the suggestion to multiply by `1e-6` |
| `dx = 0` or negative | `ValueError("dx must be positive metres")` |
| `dx = 2.0` (probably mm) | `ValueError` flagging the > 1 m pitch as almost certainly a unit error |
| 1-D or 3-D `E_in` | `ValueError("expected 2-D complex array, got shape (...)")` |
| Empty array | `ValueError("E_in is empty")` |
| Non-finite `z` | `ValueError("z must be finite")` |

The helper is prefixed with `_` because it's not intended to be
called directly; consume the descriptive errors via the public
propagators.  If you want to validate a prescription against the
same rules ahead of time, use
[`validate_prescription`](Function-Reference-Prescriptions#validate_prescription)
from `lumenairy.io` (a separate public helper for prescription
dicts).

---

## See also

- [[Theory and Conventions]] — the math behind the ASM transfer
  function.
- [[Function Reference Lenses]] — what to do with a propagated
  field once it hits a lens.
- `validation/test_propagation.py` in the repo has worked
  examples for every propagator above plus cross-checks between
  them.
