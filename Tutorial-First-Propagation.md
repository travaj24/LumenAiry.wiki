# Tutorial: First Propagation

This tutorial walks through a complete end-to-end simulation of a
small free-space optical link — the kind of pipeline you would
actually run for a TX-side design study.  By the end you will have:

1. Generated a Gaussian source at the laser plane.
2. Collimated it through a real (multi-surface) singlet lens.
3. Propagated 1 metre to a target plane.
4. Measured the resulting beam quality (D4σ width, Strehl, RMS
   wavefront error).

Everything is exact-ASM scalar diffraction with full glass
dispersion.  Total runtime: a few seconds at `N=2048`.

## 0. Imports and global config

```python
import numpy as np
import matplotlib.pyplot as plt
import lumenairy as lm

# Use single precision throughout: ~2x faster, half the memory,
# and round-off is well below the level we care about for this
# kind of geometry.  set_default_complex_dtype is global process
# state, so reset it back at the end of the tutorial body (see
# step 8) if you'll run other LumenAiry code in the same kernel.
lm.set_default_complex_dtype(np.complex64)
```

## 1. Define the grid

```python
N        = 2048                  # 2048x2048 grid -> 4 megapixels
dx       = 5e-6                  # 5 µm pitch -> 10.24 mm physical extent
wl       = 1550e-9               # C-band telecom wavelength

x = np.arange(-N // 2, N // 2) * dx
y = x.copy()
print(f"Grid: {N} x {N}, pitch = {dx*1e6:.1f} µm, "
      f"extent = ±{N*dx*1000/2:.2f} mm")
```

Sanity check: your laser's beam waist must fit comfortably inside
the grid (roughly 4σ on each side), and the diffraction-limited
spot at the target plane must be sampled by at least a few pixels.
Lumenairy can do this check for you with `lm.check_sampling_conditions`:

```python
lm.check_sampling_conditions(
    grid_N=N, dx=dx, wavelength=wl,
    propagation_distances=[0.200, 1.000],
    beam_sigma=1.0e-3,   # see step 2 below
)
```

A failed check is informative on its own; the propagation calls
below additionally default to `bandlimit=True` so the ASM kernel
remains physically meaningful even past the strict aliasing
threshold ($z \lesssim N \cdot dx^2 / \lambda \approx 33$ mm here).

## 2. Create the source

A 1 mm field-1/e² (i.e. 1 mm intensity-1/e², which is also the
1/e *field*-amplitude radius $w_0$) Gaussian centred on the
optical axis:

```python
sigma_0 = 1.0e-3                 # w_0: 1/e^2 intensity radius = 1/e field radius
E_src, _, _ = lm.create_gaussian_beam(N, dx, sigma=sigma_0, wavelength=wl)

print(f"Input D4σ width = {lm.beam_d4sigma(E_src, dx):.3e} m")
print(f"Input total power = {lm.beam_power(E_src, dx):.3e}")
```

The expected D4σ for a Gaussian with $w_0 = 1$ mm is
$\sqrt{2}\,w_0 \approx 1.414$ mm — confirm the print matches.
`beam_d4sigma` returns the second-moment width (the ISO standard
for non-Gaussian beam diameter).  `beam_power` is the integrated
$|E|^2 \cdot dA$ (so unit power if the source factory normalises;
verify the printed value).

## 3. Build the lens prescription

We'll use a ~200 mm equivalent focal length BK7 plano-convex
singlet, 25 mm diameter.  `make_singlet` takes the geometric
surface radii (`R1`, `R2`), the centre thickness `d`, the glass
name, and the clear aperture diameter:

```python
# Plano-convex N-BK7 at 1550 nm gives n ≈ 1.50, so for f ≈ 200 mm:
# 1/f = (n-1) * (1/R1 - 1/R2);  with R2 = ∞, R1 = (n-1)*f ≈ 100 mm.
lens = lm.make_singlet(R1=100e-3, R2=np.inf, d=3e-3,
                        glass='N-BK7', aperture=25e-3,
                        name='200mm PCV BK7')

# Confirm the resulting prescription parameters:
abcd = lm.lens_abcd(lens, wavelength=wl)
print(f"Lens EFL @ {wl*1e9:.0f} nm = {-1.0/abcd[1,0]*1e3:.1f} mm")
```

## 4. Apply the lens (f-f Fourier-transform configuration)

We'll place the input plane at one focal length before the lens
and the output at the back focal plane — the classic **f-f
Fourier-transform configuration**.  The Gaussian at the front
focal plane Fourier-transforms to a tightly focused Gaussian at
the back focal plane with width $w_0' = \lambda f / (\pi w_0)
\approx 99$ µm.  Then we propagate from the back focal plane out
to a 1 m detector to see the post-focus divergence.

> Aside on "collimator": placing the waist at $f$ in front of a
> lens only *collimates* (output $w_0 \to \infty$) when
> $z_R \gg f$ — i.e. for a point-source or fibre-output-like
> source.  Here $z_R = \pi w_0^2/\lambda \approx 2$ m, so
> $z_R / f \approx 10$ — we are in the imaging-of-the-input-
> Gaussian regime, not the collimator regime.

```python
# Pre-lens propagation: laser -> lens (placed at one focal length).
E_at_lens = lm.angular_spectrum_propagate(
    E_src, z=0.200, wavelength=wl, dx=dx
)

# Real-lens phase screen (multi-surface, in-glass ASM between surfaces).
# `seidel_correction` fits a polynomial Seidel WFE correction at the
# exit pupil; default False is fine for this f/8 lens.  Turn it on for
# fast (f/# < 4) systems where the thin-element approximation drifts.
E_after_lens = lm.apply_real_lens(
    E_at_lens, prescription=lens, wavelength=wl, dx=dx)

# Post-lens propagation: lens -> 1 m target plane (back focal plane
# at z=200 mm past the lens, then 800 mm of post-focus divergence).
E_target = lm.angular_spectrum_propagate(
    E_after_lens, z=1.000, wavelength=wl, dx=dx
)
```

## 5. Inspect the result

```python
fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))

# Source
lm.plot_intensity(E_src, dx=dx, ax=axes[0],
                  title='Source (laser plane)')

# Just after lens
lm.plot_intensity(E_after_lens, dx=dx, ax=axes[1],
                  title='Just after lens')

# At target
lm.plot_intensity(E_target, dx=dx, ax=axes[2],
                  title='Target plane (1 m)')

plt.tight_layout()
plt.show()
```

## 6. Quantitative metrics

```python
d4_in     = lm.beam_d4sigma(E_src, dx)
d4_target = lm.beam_d4sigma(E_target, dx)
strehl    = lm.strehl_ratio(E_target, dx, wavelength=wl)
opd_pv, opd_rms = lm.opd_pv_rms(E_target, dx, wavelength=wl)

print(f"D4σ at source : {d4_in*1e3:.3f} mm")
print(f"D4σ at target : {d4_target*1e3:.3f} mm")
print(f"Strehl ratio  : {strehl:.4f}")
print(f"OPD PV / RMS  : {opd_pv*1e9:.1f} / {opd_rms*1e9:.1f} nm")
```

Expected ballpark for this prescription:

- D4σ at target: a few mm.  The Gaussian focuses to $w_0' \approx
  99$ µm at the back focal plane (z = 200 mm past the lens), then
  diverges with $z_R' = \pi (w_0')^2 / \lambda \approx 19.7$ mm.
  At z = 800 mm past the focus the beam has expanded by a factor of
  $\sqrt{1 + (800/19.7)^2} \approx 40\times$, giving a 1/e² radius
  of $\sim 4$ mm and a D4σ of $\sim 8$ mm.
- Strehl: > 0.99.  This is a stock BK7 singlet at f/8 — comfortably
  diffraction-limited at 1550 nm.
- OPD RMS: a few nm — well below λ/14 (Maréchal-Strehl
  diffraction-limited bound: Strehl ≥ 0.8 ⟺ RMS WFE ≤ λ/14,
  equivalently $\sigma_\varphi \lesssim 0.45$ rad).  Note: with
  `complex64` and a 200 mm carrier ($\sim 8 \times 10^8$ rad of
  total phase), $10^{-7}$ relative carrier-phase precision puts
  the OPD recovery floor at ~20 nm — close to the intrinsic
  few-nm SA.  In practice the chief-phase subtraction in
  `wave_opd_2d` removes the carrier first, so the residual stays
  well below "a few nm", but at higher Strehl comparisons switch
  back to `complex128` to keep rounding noise out of the
  residual.

If your numbers are wildly different, the most common causes are:

1. **Grid too small.**  The beam clipped the array edges.  Bump
   `N` up to 4096 or shrink `dx`.
2. **Wrong sign of `f`.**  Positive = converging, but if you flip
   the lens orientation (`shape='convex-plano'`) the principal
   planes shift.  Use `lm.lens_abcd` to check.
3. **Forgot to set the dtype back.**  Single precision is fine for
   this scale; if you start seeing 1e-3-level OPD noise on a
   small beam, switch back to `complex128`.

## 7. Where to go from here

- **Add aberrations:** swap `apply_real_lens` for
  `apply_real_lens_traced` and decrease `ray_subsample` (default
  8; lower = denser ray launch, finer per-pixel OPD detail).  At
  `ray_subsample=2-4` you'll start to see spherical aberration
  accumulate at f/2 and below.
- **Check sensitivity:** wrap the whole simulation in a
  `tolerancing_sweep` over decenters and tilts to see how much
  Strehl you lose to a 50 µm decenter.  Default `n_trials=11`
  for `monte_carlo_tolerancing`; bump to 50-100 for production
  Strehl-yield curves.
- **Optimize:** define a `StrehlMerit + RMSWavefrontMerit` and
  let `design_optimize` find better surface curvatures.
- **Move to GPU:** add `use_gpu=True` to every propagation /
  lens call and re-run.  Realistic speedups vs multi-threaded
  pyFFTW depend on the GPU and the workload: 5-30× at `N=2048`
  on a consumer Ampere / Ada card (the lower end for FFT-heavy
  ASM, the higher end for ray-trace-dominated traced paths).
  Benchmark on your own hardware before relying on a specific
  number.
- **Reset the global dtype** if you set `complex64` at the start
  and want to run other LumenAiry code in the same kernel:
  `lm.set_default_complex_dtype(np.complex128)`.  A
  `complex_dtype_context` manager is on the roadmap.

The full validation suite under `validation/test_lenses.py`,
`validation/test_propagation.py`, etc. has dozens more worked
examples organized by topic.
