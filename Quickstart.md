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
sigma_0   = 1.0e-3            # 1 mm field-1/e width

E0, x, y = lm.create_gaussian_beam(N, dx, sigma=sigma_0, wavelength=wl)

# ---------- Propagate in free space ----------------------------------------
# ASM's aliasing safety threshold is z ≲ N·dx²/λ ≈ 16 mm here.  Past that
# the bandlimit kicks in (the default `bandlimit=True` keeps the result
# physically meaningful, just with the highest plane-wave components
# masked).  10 mm sits well under the threshold; for longer propagations
# the beam stays narrow and aliasing is below the noise floor, but bump
# to GBD or fresnel_mft if you need quantitative accuracy past ~10 z_max.
E1 = lm.angular_spectrum_propagate(E0, z=0.010, wavelength=wl, dx=dx)

# ---------- Plot intensity --------------------------------------------------
lm.plot_intensity(E1, dx=dx, title='Gaussian after 10 mm')
plt.show()
```

That's it.  The grid is `(N, N)`, all spatial units are SI metres,
and the field returned by every propagator/lens function is a
complex `ndarray` of the same shape as the input.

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

For high-NA or strongly aberrated lenses, swap to
`apply_real_lens_traced` (per-pixel ray launch).  The signature is
the same as `apply_real_lens` plus a `ray_subsample` parameter that
trades trace speed against ray-density (default 8 — coarser grids
trace faster; reduce to 2-4 for sub-nm OPD on a faster lens):

```python
E_after = lm.apply_real_lens_traced(
    E0, prescription=prescription, wavelength=wl, dx=dx,
    ray_subsample=4,
)
```

Power normalisation: `create_gaussian_beam` returns the analytic
Gaussian without an explicit power-rescaling step; the integrated
intensity ($\int |E|^2 \, dA$) is then $\pi w_0^2 / 2$ in
amplitude-units squared (so non-unity).  For cross-comparisons that
need unit total power, normalise explicitly:

```python
E0 = E0 / np.sqrt(lm.beam_power(E0, dx))   # unit-power input
```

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

To run in single precision (half the memory, ~2x speed on most
hardware, fine for most propagation tasks):

```python
lm.set_default_complex_dtype(np.complex64)
```

`set_default_complex_dtype` is **global process state** — every
subsequent call in the same Python process inherits it.  If you
run multiple tutorials or simulations in one notebook / REPL,
either explicitly reset (`lm.set_default_complex_dtype(np.complex128)`)
between them or wrap the single-precision block in a context
manager.

## What to read next

- **[[Theory and Conventions]]** — sign conventions, unit policy,
  and the math behind ASM / `apply_real_lens`.
- **[[Tutorial-First-Propagation]]** — a longer walk-through that
  builds a complete TX/RX chain end to end.
- **[[Validation-and-Accuracy]]** — the 34 validation files +
  119 unit tests, with reference tolerances per propagator.
- **[[Phase-Conventions-and-Inter-Library-Comparison]]** —
  cross-library mapping when comparing against Zemax / POPPy / prysm.
- The `validation/` folder in the repo has 34 self-contained test
  files that double as worked examples for every public function;
  see [[Validation-and-Accuracy]] for the index.
