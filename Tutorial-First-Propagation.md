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

> **Prerequisites.** `pip install lumenairy` (Python 3.10+).  Every
> function used here lives at the top level of the `lumenairy`
> namespace; the deep-dive references are linked inline.  For the
> propagation physics see [[Physics-III-Free-Space-Propagation]]; for
> the lens model see [[Physics-IV-Lenses-and-Refraction]]; for the
> sign/units conventions see [[Theory-and-Conventions]].

## 0. Imports and global config

```python
import numpy as np
import matplotlib.pyplot as plt
import lumenairy as lm

# Single precision (complex64): ~1.6x faster FFTs and ~2x less memory,
# with round-off well below the level we care about for this geometry.
# set_default_complex_dtype is global process state, so reset it back
# at the end of the tutorial body (see step 7) if you'll run other
# LumenAiry code in the same kernel.
lm.set_default_complex_dtype(np.complex64)
```

**Why is single precision safe here?**  Think of `complex64` as
keeping about **7 significant digits** instead of the ~16 of
`complex128`.  For a beam diffracting over centimetres, the physically
meaningful structure (the spot, its width, its divergence) lives far
above that noise floor — you lose nothing visible.  You only feel the
limit when you later **subtract two nearly-identical large phases** —
e.g. recovering a few-nanometre wavefront error sitting on top of a
million-radian carrier.  That is exactly why step 6 tells you to switch
back to `complex128` for high-Strehl OPD work.  See
[[Function-Reference-Backend]] for the precision knobs.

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

**Two opposite pressures fight over `dx`.**  The grid must be *fine*
enough that the smallest feature (the focused spot) lands on several
pixels — that is the **Nyquist** constraint.  Yet the window
$N\cdot dx$ must be *wide* enough that the spreading beam never wraps
around the array edge during propagation — that is the **Fresnel
aliasing** constraint.  `check_sampling_conditions` simply checks both
ends of that squeeze for you and returns a dict of
`nyquist_ok` / `fresnel_ok` plus actionable recommendations
(see [[Function-Reference-Analysis]]):

```python
report = lm.check_sampling_conditions(
    N=N, dx=dx, z=1.000, wavelength=wl,
    NA=0.06,            # numerical aperture of the converging cone
)
# -> {'nyquist_ok': True, 'fresnel_ok': True, 'd_min': 3.03e-4, ...}
```

The current signature is
`check_sampling_conditions(N, dx, z, wavelength, feature_size=None, NA=None, verbose=True)`
— a **single** distance `z`, not a list.  Call it once per plane if you
want to check several distances.  Passing `NA` relaxes the strict
$dx < \lambda/2$ Nyquist limit to the physically-needed
$dx < \lambda/(2 \mathrm{NA})$ — you only need the strict form if you
intend to resolve the full evanescent spectrum.

A failed check is informative on its own; the propagation calls below
additionally default to `bandlimit=True`.  **What does bandlimiting do
physically?**  Past the aliasing distance, the bare ASM transfer
function starts oscillating faster than the grid can sample, which
*manufactures* spurious high-angle waves out of pure round-off.
`bandlimit=True` simply zeroes those un-sampleable angles — it throws
away the part of the spectrum it could only get wrong anyway — so a
propagation can stay physically sensible even past the strict
threshold ($z \lesssim N \cdot dx^2 / \lambda \approx 33$ mm here).

## 2. Create the source

We want a Gaussian whose **waist** $w_0 = 1$ mm, centred on the
optical axis.  The one subtlety you must get right is that
`create_gaussian_beam` is parameterised by the **field standard
deviation** $\sigma_{\text{field}}$, *not* by $w_0$
(see [[Function-Reference-Sources]]):

```python
# create_gaussian_beam takes sigma = field std-dev. The waist is
# w0 = sigma*sqrt(2), so for w0 = 1 mm we pass sigma = 1mm / sqrt(2).
sigma_0 = 1.0e-3 / np.sqrt(2)    # field std -> waist w0 = 1.000 mm
E_src, _, _ = lm.create_gaussian_beam(
    N, dx, wl, sigma=sigma_0, normalize='power')

d4x, d4y = lm.beam_d4sigma(E_src, dx)
print(f"Input D4σ width = {d4x*1e3:.3f} mm (x), {d4y*1e3:.3f} mm (y)")
print(f"Input total power = {lm.beam_power(E_src, dx):.4e}")
```

Expected output:

```
Input D4σ width = 2.000 mm (x), 2.000 mm (y)
Input total power = 1.0000e+00
```

`beam_d4sigma` returns a **tuple** `(d4σ_x, d4σ_y)` — unpack it before
formatting (a bare `:.3e` on the tuple raises `TypeError`).  It is the
second-moment width, the ISO 11146 standard for non-Gaussian beam
diameter.

The expected D4σ for a Gaussian with $w_0 = 1$ mm is $2 w_0 = 2.0$ mm,
not $\sqrt{2} w_0$:

$$
D4\sigma = 2 w_0 = 2.0 \text{ mm}.
$$

Numerically, the code computes $4\sqrt{\operatorname{Var}}$ of the
**intensity** distribution.  The intensity is itself a Gaussian whose
standard deviation is $\sigma_I = \sigma_{\text{field}}/\sqrt{2}$:

$$
|E|^2 \propto e^{-r^2/\sigma_{\text{field}}^2},
\qquad
\sigma_I = \frac{\sigma_{\text{field}}}{\sqrt{2}}.
$$

The second-moment diameter therefore reads

$$
4\sqrt{\operatorname{Var}} = 4\sigma_I = 2\sqrt{2} \sigma_{\text{field}}
= 2 w_0,
$$

using $w_0 = \sqrt{2} \sigma_{\text{field}}$.  Confirm the print reads
2.000 mm.

`create_gaussian_beam` defaults to `normalize='peak'` (unit **peak
amplitude**), so without an explicit choice `beam_power` would **not**
be 1.  We pass `normalize='power'` above to get a unit-integrated-power
field — the same convention as `create_hermite_gauss` /
`create_laguerre_gauss`, so the source chains and compares cleanly.
`beam_power` is the integrated $|E|^2 \cdot dA$.

> ### Beam-width conventions (read once, lean on it everywhere)
>
> Three radii describe the *same* Gaussian, and conflating them is the
> single most common bug in beam code:
>
> | quantity | meaning | relation |
> |---|---|---|
> | $\sigma_{\text{field}}$ | std-dev of the **field** amplitude (`sigma` arg) | — |
> | $w_0$ | waist = $1/e^2$ **intensity** radius = $1/e$ **field-amplitude** radius | $w_0 = \sqrt{2} \sigma_{\text{field}}$ |
> | $D4\sigma$ | ISO second-moment **diameter** | $D4\sigma = 2 w_0 = 2\sqrt{2} \sigma_{\text{field}}$ |
>
> Note that the $1/e^2$ *intensity* radius and the $1/e$
> *field-amplitude* radius are the **same** number (both $= w_0$); only
> the $1/e^2$ *field* radius differs.  For reference, FWHM (intensity)
> $= \sqrt{2\ln 2} w_0 \approx 1.177 w_0$.  See the
> [[Glossary]] for the full table.

## 3. Build the lens prescription

We'll use a ~200 mm equivalent focal length BK7 plano-convex
singlet, 25 mm diameter.  `make_singlet(R1, R2, d, glass, aperture=25.4e-3, name=None)`
takes the geometric surface radii (`R1`, `R2`), the centre thickness
`d`, the glass name, and the clear aperture diameter — there is **no
`shape` parameter**; orientation is set purely by the signs/values of
`R1` and `R2` (see [[Function-Reference-Prescriptions]]):

```python
# Plano-convex N-BK7 at 1550 nm gives n ≈ 1.50, so for f ≈ 200 mm:
# 1/f = (n-1) * (1/R1 - 1/R2);  with R2 = ∞, R1 = (n-1)*f ≈ 100 mm.
lens = lm.make_singlet(R1=100e-3, R2=np.inf, d=3e-3,
                        glass='N-BK7', aperture=25e-3,
                        name='200mm PCV BK7')

# Confirm the resulting paraxial parameters. lens_abcd returns a
# LensInfo dataclass (.efl, .bfl, .ffl, .abcd, .principal_planes),
# NOT a bare 2x2 matrix -- 'wavelength' is the 2nd positional arg
# (no default, since the EFL is dispersion-dependent).
info = lm.lens_abcd(lens, wl)
print(f"Lens EFL @ {wl*1e9:.0f} nm = {info.efl*1e3:.1f} mm")
```

Expected output:

```
Lens EFL @ 1550 nm = 199.7 mm
```

If you genuinely want the raw air-to-air transfer matrix, it is
`info.abcd` (a `(2, 2)` ndarray); the focal length is then
`-1.0/info.abcd[1, 0]`, but `info.efl` already gives it to you
directly.  See [[Physics-V-Ray-Optics-and-Paraxial]] for the ABCD
formalism and [[Function-Reference-Raytrace]] for `lens_abcd` /
`find_lenses`.

## 4. Apply the lens (f-f Fourier-transform configuration)

We'll place the input plane at one focal length before the lens
and the output at the back focal plane — the classic **f-f
Fourier-transform configuration**.  The Gaussian at the front
focal plane Fourier-transforms to a tightly focused Gaussian at
the back focal plane whose width is

$$
w_0' = \frac{\lambda f}{\pi w_0} \approx 99 \ \mu\mathrm{m}.
$$

Then we propagate from the back focal plane out
to a 1 m detector to see the post-focus divergence.

**What is the lens actually doing?**  A lens turns an *angle* at its
front focal plane into a *position* at its back focal plane, and vice
versa — it is an **optical Fourier transformer**.  A Gaussian is its
own Fourier transform, so a wide, soft Gaussian in front becomes a
narrow Gaussian behind, with the width trade governed exactly by
$w_0' = \lambda f / (\pi w_0)$ (wider in front $\Rightarrow$ tighter
behind).

> Aside on "collimator": placing the waist at $f$ in front of a
> lens only *collimates* (output $w_0 \to \infty$) when
> $z_R \gg f$ — i.e. for a point-source or fibre-output-like
> source.  A lens only collimates when its input already looks like a
> point source.  Here the Rayleigh range
> $z_R = \pi w_0^2/\lambda \approx 2$ m, so $z_R / f \approx 10$ —
> the input does **not** look like a point, so we are **imaging the
> Gaussian** (focusing it to $w_0'$), not collimating it.  See
> [[Physics-III-Free-Space-Propagation]] for Gaussian-beam ABCD.

```python
f = info.efl                     # 0.1997 m, from step 3

# Pre-lens propagation: laser -> lens (placed at one focal length).
E_at_lens = lm.angular_spectrum_propagate(
    E_src, z=f, wavelength=wl, dx=dx
)

# Real-lens phase screen (multi-surface, in-glass ASM between surfaces).
# `seidel_correction` fits a polynomial Seidel WFE correction at the
# exit pupil; default False is fine for this f/8 lens.  Turn it on for
# fast (f/# < 4) systems where the thin-element approximation drifts.
E_after_lens = lm.apply_real_lens(
    E_at_lens, prescription=lens, wavelength=wl, dx=dx)

# Post-lens propagation: lens -> 1 m target plane (back focal plane
# at z=f past the lens, then ~0.8 m of post-focus divergence).
E_target = lm.angular_spectrum_propagate(
    E_after_lens, z=1.000, wavelength=wl, dx=dx
)
```

See [[Function-Reference-Propagation]] for `angular_spectrum_propagate`
and [[Function-Reference-Lenses]] for `apply_real_lens`.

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

Three metrics quantify the result: the **D4σ width** (how big the
beam is), the **Strehl ratio** (how bright the focus is relative to a
perfect lens), and the residual **OPD / wavefront error** (how
wrinkled the wavefront is).  The last two each need a reference, so
they take a little setup — that is the part the older docs skipped.

> **For high-Strehl OPD work, switch back to `complex128` first.**
> The OPD residual is the difference of two large phases, so it sits
> right at the single-precision floor.  Re-run from step 0 with
> `lm.set_default_complex_dtype(np.complex128)` before trusting
> sub-nm OPD numbers.

### Width

```python
d4x_src, d4y_src = lm.beam_d4sigma(E_src, dx)
d4x_tgt, d4y_tgt = lm.beam_d4sigma(E_target, dx)
print(f"D4σ at source : {d4x_src*1e3:.3f} mm")
print(f"D4σ at target : {d4x_tgt*1e3:.3f} mm")
```

```
D4σ at source : 2.000 mm
D4σ at target : 7.094 mm
```

The Gaussian focuses to $w_0' \approx 99$ µm at the back focal plane
(z = $f$ past the lens), then diverges with a focused Rayleigh range

$$
z_R' = \frac{\pi (w_0')^2}{\lambda} \approx 19.7 \text{ mm}.
$$

From the back focal plane to the 1 m detector is $\approx 0.8$ m, so
the beam has expanded by

$$
\sqrt{1 + (0.8/0.0197)^2} \approx 40\times,
$$

giving a $1/e^2$ radius of $\sim 3.5$ mm and the D4σ $\approx 7.1$ mm
printed above.

### Strehl ratio

`strehl_ratio(E, E_ref, dx, dy=None)` **requires** a
diffraction-limited reference field at the *same plane* as its second
positional argument, and takes **no** `wavelength`.  Build the
reference by sending the same input through an **ideal thin lens** (a
pure quadratic phase, no glass, no aberration) to the focal plane, and
compare it with the real focal-plane field:

```python
# Real field at the focal plane (one focal length past the lens):
E_focus = lm.angular_spectrum_propagate(
    E_after_lens, z=f, wavelength=wl, dx=dx)

# Ideal (diffraction-limited) reference: same input, perfect thin lens.
x = (np.arange(N) - N // 2) * dx
X, Y = np.meshgrid(x, x)
k0 = 2 * np.pi / wl
E_ref_lens  = E_at_lens * np.exp(-1j * k0 * (X**2 + Y**2) / (2 * f))
E_ref_focus = lm.angular_spectrum_propagate(
    E_ref_lens, z=f, wavelength=wl, dx=dx)

strehl = lm.strehl_ratio(E_focus, E_ref_focus, dx)
print(f"Strehl ratio  : {strehl:.4f}")
```

```
Strehl ratio  : 0.9897
```

**What does Strehl mean?**  It is simply the fraction of the *ideal*
peak brightness you actually achieve — 1.0 is a perfect spot, and the
rule-of-thumb cutoff for "diffraction-limited" is **0.8**.  At 0.99 this
stock BK7 singlet at f/8 is comfortably diffraction-limited at 1550 nm.

### Residual wavefront error (OPD)

`opd_pv_rms(opd)` takes a **single OPD array** and returns
`(pv, rms)` — it does *not* take a field, `dx`, or `wavelength`.  So
first extract the OPD map from the exit-pupil field.  Use
`wave_opd_1d` (a pupil cut) with `f_ref=f` to divide out the ideal
converging reference sphere before unwrapping, then strip
piston/tilt/defocus (which are just registration, not aberration) so
what remains is the *interesting* high-order wavefront error:

```python
# Exit-pupil OPD cut, reference sphere removed for a robust unwrap.
coord, opd1d = lm.wave_opd_1d(
    E_after_lens, dx, wl, axis='x', aperture=2.0e-3, f_ref=f)

# Remove the boring low-order modes (piston, tilt, defocus).
resid, coeffs = lm.remove_wavefront_modes(
    coord, opd1d, modes='piston,tilt,defocus')

opd_pv, opd_rms = lm.opd_pv_rms(resid)
print(f"Residual OPD PV / RMS : {opd_pv*1e9:.2f} / {opd_rms*1e9:.3f} nm")
```

```
Residual OPD PV / RMS : 0.02 / 0.005 nm
```

(For a full 2-D map instead of a cut, use
`X, Y, opd_map = lm.wave_opd_2d(E_after_lens, dx, wl, aperture=2e-3, f_ref=f)`
and pass `opd_map` to `opd_pv_rms`; the raw 2-D map still contains
residual defocus from the finite-aperture diffraction, so its RMS is
larger — strip low-order modes for the apples-to-apples aberration
figure.)

**Strehl and OPD are two views of the same thing: how flat is the
wavefront arriving at focus.**  The Maréchal relation ties them
together — Strehl $\ge 0.8$ corresponds to a wavefront wrinkled by no
more than about $\lambda/14$ RMS ($\approx 0.45$ rad of phase):

$$
S \approx \exp\left(-\sigma_\varphi^2\right),
\qquad
\sigma_\varphi = \frac{2\pi}{\lambda} \mathrm{RMS}_{\text{WFE}},
\qquad
S \ge 0.8 \iff \mathrm{RMS}_{\text{WFE}} \le \frac{\lambda}{14}.
$$

Here the residual high-order WFE is well below a nanometre — orders of
magnitude under the $\lambda/14 \approx 111$ nm bound at 1550 nm — so
the Strehl of 0.99 is set by finite-aperture diffraction, not by
aberration.  See [[Physics-VI-Aberrations-and-WFE]] for the OPD /
Strehl machinery and [[Function-Reference-Analysis]] for `strehl_ratio`,
`wave_opd_1d` / `wave_opd_2d`, `remove_wavefront_modes`, and
`opd_pv_rms`.

If your numbers are wildly different, the most common causes are:

1. **Grid too small.**  The beam clipped the array edges (the lens
   aperture is 25 mm but the grid is only 10.24 mm wide, so the lens
   itself is the stop here — fine for the beam, but bump `N` to 4096
   or shrink `dx` if the *beam* itself starts touching the edge).
2. **Wrong sign of `f`.**  Positive = converging.  To flip the lens
   orientation, swap `R1` ↔ `R2` (or negate their signs) in
   `make_singlet` — there is no `shape=` argument.  Use `lm.lens_abcd`
   to check the resulting EFL.
3. **Forgot to set the dtype back.**  Single precision is fine for the
   width and Strehl; if you start seeing OPD noise at the $10^{-3}$
   level on a small beam, switch back to `complex128` (see the box
   above).

## 7. Where to go from here

- **Add aberrations (which lens propagator?):** `apply_real_lens`
  treats each surface as a thin phase screen with free-space hops in
  glass between them — fast and accurate for gentle (f/4+) singlets
  like this one.  `apply_real_lens_traced` instead shoots a real
  geometric ray through every pixel, so it captures the true glass
  path each ray takes; reach for it when the thin-screen picture
  breaks down — **cemented doublets, steep aspheres, or fast (f/2 and
  below) systems where spherical aberration matters**.  Swap in
  `apply_real_lens_traced(E_at_lens, prescription=lens, wavelength=wl, dx=dx, ray_subsample=4)`
  (it returns a bare ndarray — there is no `return_opl` kwarg); the
  default `ray_subsample=8`, and lowering it densifies the ray launch
  for finer per-pixel OPD.  See [[Function-Reference-Lenses]] for the
  full decision guide.
- **More realism on the same `apply_real_lens` call:** opt in to
  `fresnel=True` for the ~4% per-surface throughput loss at each
  uncoated air-glass interface, `absorption=True` for bulk glass
  attenuation, and `slant_correction=True` for the large-angle OPD
  term — each is a one-keyword realism knob.
- **Other propagators (the free-space menu):** `apply_real_lens` and
  this tutorial use the exact `angular_spectrum_propagate`.  For other
  regimes reach for `fresnel_propagate` (paraxial, far field),
  `scalable_angular_spectrum_propagate` (different input/output pixel
  pitch), `angular_spectrum_propagate_mft` (matrix-FT, arbitrary
  output window/zoom), or `rayleigh_sommerfeld_propagate`
  (wide-angle, near field).  See [[Function-Reference-Propagation]]
  and [[Function-Reference-Advanced-Propagators]].
- **Check sensitivity:** wrap the whole simulation in a
  `tolerancing_sweep` (a **deterministic** sweep over an explicit
  `perturbations` list) to see how much Strehl you lose to a 50 µm
  decenter, or `monte_carlo_tolerancing` to draw random
  decenters/tilts from distributions and aggregate Strehl statistics.
  The default for `monte_carlo_tolerancing` is already `n_trials=100`
  — drop it for a quick look, raise it for production Strehl-yield
  curves.  See [[Function-Reference-Through-Focus]].
- **Optimize:** `MeritTerm` objects do **not** add with `+`; compose
  them with `CompositeMerit`, then let `design_optimize` find better
  surface curvatures:

  ```python
  merit = lm.CompositeMerit([
      lm.StrehlMerit(min_strehl=0.95),
      lm.RMSWavefrontMerit(max_rms_waves=0.05),
  ])
  # result = lm.design_optimize(parameterization, [merit], wavelength=wl, ...)
  ```

  See [[Function-Reference-Optimization]].
- **Move to GPU / JAX:** add `use_gpu=True` to every propagation /
  lens call and re-run.  For a **differentiable** lens — the right
  tool inside an autodiff design loop, and the caustic-safe choice for
  output planes at or near a focus — use the phase-space Maslov
  propagator `apply_real_lens_maslov` and its JAX twin
  `apply_real_lens_maslov_jax` (with `apply_real_lens_traced_jax` as
  the traced differentiable path).  Realistic GPU speedups vs
  multi-threaded pyFFTW depend on the GPU and the workload: 5-30× at
  `N=2048` on a consumer Ampere / Ada card (the lower end for
  FFT-heavy ASM, the higher end for ray-trace-dominated traced paths).
  Benchmark on your own hardware before relying on a specific number.
- **Reset the global dtype** if you set `complex64` at the start
  and want to run other LumenAiry code in the same kernel:
  `lm.set_default_complex_dtype(np.complex128)`.

The validation suite has dozens more worked examples organized by
topic — e.g. `validation/elements/test_lenses.py` and
`validation/propagators/test_propagation.py`.

---

*Verified against LumenAiry v5.14.3 (PyPI: `pip install lumenairy`;
Python 3.10+).*
