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
# kind of geometry.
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
Lumenairy can do this check for you with `lm.check_sampling_conditions`.

## 2. Create the source

A 1 mm-σ Gaussian centred on the optical axis:

```python
sigma_0 = 1.0e-3                 # 1 mm field-1/e² waist
E_src, _, _ = lm.create_gaussian_beam(N, dx, sigma=sigma_0, wavelength=wl)

print(f"Input D4σ width = {lm.beam_d4sigma(E_src, dx):.3e} m")
print(f"Input total power = {lm.beam_power(E_src, dx):.3e}")
```

`beam_d4sigma` returns the second-moment width (the ISO standard
for non-Gaussian beam diameter).  `beam_power` is the integrated
`|E|²` * pixel area.

## 3. Build the lens prescription

We'll use a 200 mm focal length BK7 plano-convex singlet, 25 mm
diameter — a stock part you could buy off the shelf:

```python
lens = lm.make_singlet(focal_length=0.200,
                        glass='N-BK7',
                        diameter=0.025,
                        shape='plano-convex',
                        wavelength=wl)

lm.prescription_summary(lens)    # human-readable surface table
```

`prescription_summary` prints the per-surface curvatures, glasses,
and thicknesses — useful for confirming that `make_singlet` built
what you expected.

## 4. Apply the lens

We're using the singlet as a collimator: the beam waist sits at
the back focal length, so we propagate `f` first, *then* apply the
lens, *then* propagate to the target.

```python
# Pre-lens propagation: laser -> lens (placed at one focal length)
E_at_lens = lm.angular_spectrum_propagate(
    E_src, z=0.200, wavelength=wl, dx=dx
)

# Real-lens phase screen (multi-surface, in-glass ASM between surfaces)
E_after_lens = lm.apply_real_lens(
    E_at_lens, lens, wavelength=wl, dx=dx,
    bandlimit=True,                 # default; safe for finite-extent fields
    seidel_correction=False         # turn on for short-focus / high-NA
)

# Post-lens propagation: lens -> 1 m target plane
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

- D4σ at target: a few mm (slightly diverging — a perfect
  collimator places the waist exactly one focal length back, not
  at infinity).
- Strehl: > 0.99.  This is a stock BK7 singlet at f/8 — comfortably
  diffraction-limited at 1550 nm.
- OPD RMS: a few nm — well below λ/14 (Maréchal's criterion).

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
  `apply_real_lens_traced` and crank `ray_subsample` up; you'll
  start to see spherical aberration accumulate at f/2 and below.
- **Check sensitivity:** wrap the whole simulation in a
  `tolerancing_sweep` over decenters and tilts to see how much
  Strehl you lose to a 50 µm decenter.
- **Optimize:** define a `StrehlMerit + RMSWavefrontMerit` and
  let `design_optimize` find better surface curvatures.
- **Move to GPU:** add `use_gpu=True` to every propagation /
  lens call and re-run.  At `N=2048` the speedup is ~5x on a
  consumer card.

The full validation suite under `validation/test_lenses.py`,
`validation/test_propagation.py`, etc. has dozens more worked
examples organized by topic.
