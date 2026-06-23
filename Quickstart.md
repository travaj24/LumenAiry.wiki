# Quickstart

A minimal "Hello, world" — propagate a Gaussian beam through free
space and show the diffracted intensity:

```python
import numpy as np
import matplotlib.pyplot as plt
import lumenairy as lm

# ---------- Grid + source ---------------------------------------------------
N         = 1024              # square grid (Ny=Nx=N)
dx        = 5e-6              # 5 µm pixel pitch
wl        = 1550e-9           # 1550 nm
sigma_0   = 1.0e-3            # field std-dev sigma -> waist w0 = sigma*sqrt2

E0, x, y = lm.create_gaussian_beam(N, dx, wl, sigma=sigma_0)

# ---------- Propagate in free space ----------------------------------------
# ASM's aliasing safety threshold is z ≲ N·dx²/λ ≈ 16 mm here.  Past that
# the bandlimit kicks in (the default `bandlimit=True` keeps the result
# physically meaningful, just with the highest plane-wave components
# masked).  10 mm sits well under the threshold; for longer propagations
# the beam stays narrow and aliasing is below the noise floor, but bump
# to `scalable_angular_spectrum_propagate` (SAS — handles z far past the
# threshold) or a Fourier-resampling propagator (`fresnel_propagate_mft`) /
# GBD (`propagate_gbd`) if you need quantitative accuracy past ~10 z_max.
E1 = lm.angular_spectrum_propagate(E0, z=0.010, wavelength=wl, dx=dx)

# ---------- Plot intensity --------------------------------------------------
lm.plot_intensity(E1, dx=dx, title='Gaussian after 10 mm')
plt.show()
```

That's it.  The grid is `(N, N)`, all spatial units are SI metres,
and the field returned by every propagator/lens function is a
complex `ndarray` of the same shape as the input.

> **Note on `sigma`.** `create_gaussian_beam`'s width parameter is the
> field standard deviation $\sigma$, not the waist. The $1/e$
> field-amplitude radius and the $1/e^2$ intensity radius (the beam
> waist $w_0$) are both $\sigma\sqrt2$, so the $D4\sigma$ beam diameter
> is $4\sigma = 2 w_0$. With `sigma=1e-3` here, $w_0 = 1.414$ mm and
> $D4\sigma = 4$ mm; to get a clean $w_0 = 1$ mm waist pass
> `sigma=1e-3/np.sqrt(2)`.

**What ASM is doing.** Intuitively, the angular-spectrum method (ASM)
decomposes the field into a fan of plane waves (a spatial Fourier
transform), advances each one by its own phase over the distance $z$,
then sums them back up — it is the wave-optics analogue of letting
every plane-wave component travel in a straight line. The aliasing
threshold $z \lesssim N\,dx^2/\lambda$ is the distance at which the
steepest plane waves have tilted so far that, in a single pixel, their
phase winds more than half a cycle — past that the grid can no longer
represent them, and the bandlimit mask (`bandlimit=True`) quietly drops
them rather than aliasing them back as garbage. Reach for ASM whenever
the source and observation planes share the same sampling grid and $z$
is short-to-moderate; reach for a Fourier-resampling propagator
(MFT / Fraunhofer) or SAS when the beam must be re-gridded or sent very
far. You can verify a grid is adequate *before* running with
`lm.check_sampling_conditions(...)`.

## One-call propagation

For a new user the ergonomic entry point is the smart dispatcher
`lm.propagate`, which auto-selects the propagator from the geometry —
ASM in the near/intermediate field, Fraunhofer in the deep far field,
SAS / Maslov / GBD / HFPI when a prescription or a long throw calls for
them:

```python
E1 = lm.propagate(E0, z=0.010, wavelength=wl, dx=dx)   # method='auto'
```

To see *which* propagator it would pick (and why) without running one,
do a dry run:

```python
advice = lm.which_propagator(E0, 0.010, wl, dx)
# -> {'method': 'asm', 'reason': '...', 'fresnel_number': ...}
```

The explicit low-level call `angular_spectrum_propagate` used above is
exactly what `lm.propagate` dispatches to here; reach for it directly
when you want to pin the method, or use `lm.asm_propagate` to auto-pick
*within* the ASM family (`asm` / `asm_tilted` / `asm_mft` / `sas` /
`fraunhofer`). `lm.VALID_METHODS` lists every method string and
`lm.ASM_FAMILY` the ASM-family members. `lm.propagate` also takes
`output_grid=` / `output_dx=` to land on a different pitch (it
auto-promotes to the MFT variants), `accuracy='fast'|'balanced'|'accurate'`
to bias the `'auto'` choice, and `return_result=True` to wrap the
output in a `PropagationResult` carrying `dx`, `wavelength`, and
`method`. Under `method='auto'`, negative `z` (back-propagation) is
routed to ASM — the only auto-selectable kernel that runs in reverse;
the forward-only kernels (`sas` / `fresnel` / `fraunhofer` / `rs`)
reject `z < 0` if you pick them by name. See
[[Function-Reference-Propagation]] for the full table.

## Add a thin lens

Drop a converging thin lens in front of the beam, then propagate
to the geometric focus:

```python
f  = 0.100                                         # 100 mm focal length

E_after_lens = lm.apply_thin_lens(E0, f=f, wavelength=wl, dx=dx)
E_focus      = lm.angular_spectrum_propagate(E_after_lens, z=f,
                                             wavelength=wl, dx=dx)

lm.plot_intensity(E_focus, dx=dx, title='Focal-plane intensity')
```

`apply_thin_lens` adds the paraxial lens phase but does **not**
propagate — propagation always happens explicitly, so there's no
hidden distance accumulation.

**Which lens model to reach for.** LumenAiry offers a ladder of lens
models, trading fidelity for cost:

- `apply_thin_lens` — a single ideal paraxial phase screen. Fast sanity
  checks; no aberration, no thickness.
- `apply_real_lens` — analytic split-step through the real surfaces.
  Captures spherical aberration, in-glass diffraction, and finite
  thickness; the everyday workhorse.
- `apply_real_lens_traced` — launches a real geometric ray per pixel for
  sub-nm OPD on cemented doublets and strongly curved multi-surface
  systems.
- `apply_real_lens_maslov` — a caustic-safe, JAX-differentiable
  phase-space propagator for optimisation loops and output planes at or
  near a focus.

## Use a real (multi-surface) lens

Replace the thin-lens phase with a full prescription that captures
spherical aberration, in-glass diffraction, and finite thickness:

```python
# Built-in singlet: f ~ 100 mm BK7 plano-convex, 25 mm dia.
# make_singlet takes explicit surface radii.  At 1550 nm, N-BK7 has
# n ~ 1.50, so 1/f = (n-1) * (1/R1 - 1/R2) gives R1 = (n-1) * f = 50 mm
# (curved front, flat back).
prescription = lm.make_singlet(R1=50e-3, R2=np.inf, d=3e-3,
                                glass='N-BK7', aperture=25e-3)

E_after = lm.apply_real_lens(E0, prescription=prescription,
                              wavelength=wl, dx=dx)
E_focus = lm.angular_spectrum_propagate(E_after, z=f,
                                        wavelength=wl, dx=dx)
```

> **Mind the grid span vs. the aperture.** The `N=1024`, `dx=5e-6` grid
> above spans only `N*dx = 5.12` mm, which is *smaller* than this lens's
> 25 mm clear aperture — so this exact grid would vignette the lens.
> For a real run, size the grid to the prescription with
> `lm.recommend_grid_for_prescription(prescription, wl, ...)` (it pins
> `N` and `dx` from the largest `semi_diameter`), and sanity-check an
> existing grid against the apertures with
> `lm.check_grid_vs_apertures(...)`. The snippet is kept compact here to
> show the call shape, not a production grid.

For high-NA or strongly aberrated lenses, swap to
`apply_real_lens_traced` (per-pixel ray launch). Like `apply_real_lens`
it is keyword-only (`E_in, *, prescription, wavelength, dx, ...`), but it
exposes a substantially larger tuning set — `ray_subsample`,
`inversion_method`, `newton_fit`, `tilt_aware_rays`, `n_workers`,
`on_undersample`, `preserve_input_phase`, … — and drops the
`fresnel` / `slant_correction` / `seidel_correction` knobs that
`apply_real_lens` carries. `ray_subsample` sets the stride of the
coarse ray grid that is launched and then interpolated up to the full
simulation grid; it is independent of the pixel pitch `dx`. Larger =
fewer rays = faster but coarser OPD; drop to 2-4 when you need sub-nm
OPD fidelity (default 8). Run `lm.check_opd_sampling(...)` first — it is
the docstring's recommended pre-flight check that the grid is fine
enough to unwrap the converging-wavefront OPD without losing cycles at
the pupil edge. See [[Function-Reference-Lenses]] for the full
parameter list.

```python
E_after = lm.apply_real_lens_traced(
    E0, prescription=prescription, wavelength=wl, dx=dx,
    ray_subsample=4,
)
```

## Power normalisation

`create_gaussian_beam` takes a keyword-only `normalize` argument that
controls the output scaling, and it **peak-normalises by default**
(`normalize='peak'`): the field is divided by its actual peak amplitude
so it has unit peak. This is a genuine rescaling step, not the raw
analytic Gaussian.

With `normalize='peak'` the field has $|E|_{\max} = 1$, so
$|E|^2 = \exp(-r^2/\sigma^2)$ and the integrated intensity is

$$
\int |E|^2 \, dA = \pi \sigma^2 = \tfrac{1}{2}\pi w_0^2
  \quad (\text{since } w_0 = \sigma\sqrt2),
$$

which is **not** unity — it scales with the beam size in physical units.
When you want the *total power* fixed to 1 (the natural choice for
cross-comparisons and for chaining against the mode-family helpers),
pass `normalize='power'` at creation, which matches
`create_hermite_gauss` / `create_laguerre_gauss`:

```python
E0, x, y = lm.create_gaussian_beam(N, dx, wl, sigma=sigma_0,
                                   normalize='power')   # ∫|E|² dA = 1
```

Use `normalize='none'` for the raw $\exp(-r^2/(2\sigma^2))$ with no
scaling at all.

> The old manual rescale `E0 = E0 / np.sqrt(lm.beam_power(E0, dx))`
> still works and gives the same unit-power result, but the native
> `normalize='power'` flag is now the preferred, one-line way.

## Where the speed comes from

LumenAiry will use whatever optional backends you have installed,
without you having to do anything:

```python
print(lm.PYFFTW_AVAILABLE)      # True if pyFFTW is installed
print(lm.NUMEXPR_AVAILABLE)     # True if numexpr is installed
print(lm.CUPY_AVAILABLE)        # True if cupy is installed
```

To turn on the GPU explicitly:

```python
E1 = lm.angular_spectrum_propagate(E0, z=0.1, wavelength=wl,
                                   dx=dx, use_gpu=True)
```

To run in single precision (~2x memory headroom, ~1.6x FFT throughput on
most hardware, fine for most propagation tasks):

```python
lm.set_default_complex_dtype(np.complex64)
```

complex64 holds about 80 dB of cumulative dynamic range — ample for
intensity imaging and most propagation. The library folds every kernel
phase mod-$2\pi$, so single precision sits at the float32 noise floor
rather than degrading further as phases pile up. But if you are chasing
deep coronagraphic contrast ($10^{-8}$ and beyond), or summing many
cascaded surfaces where rounding accumulates, stay in `complex128`.

`set_default_complex_dtype` is **global process state** — every
subsequent call in the same Python process inherits it.  If you
run multiple tutorials or simulations in one notebook / REPL,
either explicitly reset (`lm.set_default_complex_dtype(np.complex128)`)
between them or wrap the single-precision block in a context
manager.

## Object-oriented alternative

Everything above is array-first. If you prefer to carry the field,
pitch, and wavelength together, wrap them in a `Source` and use its
methods — `src.propagate(z=..., method='auto')` returns a new `Source`
on the (possibly resampled) output plane, and the one-call system
entry points `lm.evaluate(rx, source)` /
`lm.propagate_through_system(...)` run a whole prescription chain. See
[[Function-Reference-Sources]] and [[Tutorial-First-Propagation]].

## What to read next

- **[[Theory and Conventions]]** — sign conventions, unit policy,
  and the math behind ASM / `apply_real_lens`.
- **[[Tutorial-First-Propagation]]** — a longer walk-through that
  builds a complete TX/RX chain end to end.
- **[[Function-Reference-Propagation]]** — every propagator and the
  `lm.propagate` / `which_propagator` dispatcher, including SAS and the
  MFT-resampling variants.
- **[[Function-Reference-Lenses]]** — the full parameter lists for
  `apply_thin_lens` / `apply_real_lens` / `apply_real_lens_traced` /
  `apply_real_lens_maslov` and the grid-sizing helpers.
- **[[Function-Reference-Sources]]** — `create_gaussian_beam` and the
  mode-family factories, plus the `Source` object.
- **[[Validation-and-Accuracy]]** — dozens of self-contained
  validation files plus the full unit-test suite, with reference
  tolerances per propagator. (That page carries the live file/test
  counts.)
- **[[Phase-Conventions-and-Inter-Library-Comparison]]** —
  cross-library mapping when comparing against Zemax / POPPy / prysm.
- The `validation/` folder in the repo has self-contained test
  files that double as worked examples for every public function;
  see [[Validation-and-Accuracy]] for the index.

---

*Verified against LumenAiry v5.14.3 (`pip install lumenairy`;
Python 3.10+).*
