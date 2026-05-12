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
  Matsushima/Schuster anti-alias mask.  Cutoff per axis is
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
transform of the input — drops the quadratic Fresnel phase that
`fresnel_propagate` retains.  Returns `(E_out, dx_out)` with the
same `dx_out = λ z / (N · dx)` scaling.  Use only when `z` is
truly in the far field (`z >> N²·dx² / λ`, the Fraunhofer
condition).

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

Since 3.5.8, the same cache is shared across the propagator family,
each tagged with a discriminator string in its key so entries don't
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

---

## See also

- [[Theory and Conventions]] — the math behind the ASM transfer
  function.
- [[Function Reference Lenses]] — what to do with a propagated
  field once it hits a lens.
- `validation/test_propagation.py` in the repo has worked
  examples for every propagator above plus cross-checks between
  them.
