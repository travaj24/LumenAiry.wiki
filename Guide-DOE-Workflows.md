# Guide: DOE Workflows

Diffractive optical elements (DOEs) -- Fresnel zone plates, kinoforms, Dammann gratings, computer-generated holograms -- are everywhere in modern systems.  LumenAiry handles them through a **wave-domain multiplication by a complex transmission function**, not the ray tracer.  This guide collects the recipes you actually need: how to build a DOE phase profile, how to apply it correctly inside a lens stack, and how to compute thin-grating efficiencies for design tradeoffs.

For the underlying physics (paraxial Fourier optics, scalar diffraction theory, kinoform efficiency derivations) see [[Physics-VIII-Diffractive-Optical-Elements]].

---

## 1. The thin-DOE model in one minute

A thin DOE imposes a single multiplicative complex transmission on the field crossing it:

```
T(x, y) = exp(i * phi(x, y))    [phase-only; |T| = 1]
```

For a **periodic** phase profile of period `Lambda`, Fourier decomposition gives

```
exp(i * phi(x, y)) = sum_{m,n} c_{mn} * exp(2*pi*i * (m*x + n*y) / Lambda)
```

where `c_{mn}` carries both the amplitude `|c_{mn}|` and the phase of the (m, n) diffraction order.  When you do

```python
E_after = E_before * np.exp(1j * phi)
```

**every order appears in `E_after` with the right relative weight and phase** -- that's just what Fourier decomposition is.  No per-order ray launch, no separate phase ramps, no order-by-order bookkeeping.  This is fundamentally different from a ray-trace OPD computation: in the wave domain a single multiplication captures every order at once.

The same model handles non-periodic DOEs (Fresnel lenses, kinoforms, CGHs, etc.) -- the only difference is that they have a continuous angular spectrum rather than discrete orders.

For sampling requirements and when the thin model breaks down (high-NA, polarization-sensitive metasurfaces, deep-etched gratings), see [[Diffractive-Optical-Elements]] and [[Physics-VIII-Diffractive-Optical-Elements]].

---

## 2. Critical pitfall: never `apply_real_lens` across a Diffractive surface

This is the single most important rule in this guide.  If your `.zmx` (or hand-built prescription) has a diffractive surface and you call `la.apply_real_lens` on the whole prescription, **the diffraction orders are silently dropped**:

```python
# WRONG -- the DOE phase is silently dropped
E_out = la.apply_real_lens(E_in, rx_full, wavelength=wl, dx=dx)
```

The reason: `apply_real_lens` walks the prescription surface-by-surface and applies `(n2 - n1) * sag` as the per-surface phase.  At a `Diffractive` surface it sees `glass_before == glass_after == 'air'`, computes `(n2 - n1) * sag = 0`, and applies **zero phase**.  The ray-traced variants (`apply_real_lens_traced`, `apply_real_lens_maslov`) do the same thing -- the ray tracer only accumulates geometric path length, not grating phase.

From the existing wiki page on this failure mode:

> Symptom: the call returns a finite, plausible-looking field, but the diffraction orders are gone.  Power that should have been split into the m-th order all stays in the zeroth-order chief ray.  This is a quiet correctness failure, easy to miss in the output.

**The correct workflow** is to split the prescription into pre-DOE and post-DOE halves, propagate the refractive segments with `apply_real_lens`, and multiply by the DOE's complex transmission between them.  See recipe 5 below.

---

## 3. Recipe: applying a Fresnel zone plate

A Fresnel zone plate focuses light to a design focal length `f` via diffraction from concentric zones.  LumenAiry exposes two flavours through a single factory:

* **Binary amplitude FZP** (default).  Alternating zones transmit `1.0` or block `0.0`.  First-order efficiency ~1/pi^2 ~ 10%.
* **Binary phase FZP** (Rayleigh-Wood zone plate).  Alternating zones receive `0` or `pi` phase; magnitude is unity everywhere.  First-order efficiency `4/pi^2` ~ 40% (4x the amplitude case).

Both are built with `la.create_fresnel_zone_plate`:

```python
import numpy as np
import lumenairy as la

# Common parameters
N, dx = 256, 10e-6          # 256x256 grid, 10 um pixel
wl = 1.31e-6                 # 1.31 um wavelength
f = 50e-3                    # 50 mm focal length
aperture_diameter = 4e-3     # 4 mm circular pupil

# Binary amplitude FZP
T_amp = la.create_fresnel_zone_plate(N, dx, f, wl, binary=True)

# Phase FZP (Rayleigh-Wood)
T_phase = la.create_fresnel_zone_plate(N, dx, f, wl, binary=False)

# Crop to a finite number of zones (otherwise zones extend to grid edge)
T_5zone = la.create_fresnel_zone_plate(N, dx, f, wl, binary=False,
                                        n_zones=5)
# Outside the 5th zone (r >= sqrt(5 * lambda * f)) the transmission is zero.

# Off-axis FZP -- shift the lens center to focus off-axis
T_offset = la.create_fresnel_zone_plate(N, dx, f, wl, binary=False,
                                         center=(50e-6, 0.0))
# Focal peak will land at +50 um in x.
```

To verify focusing, propagate a clipped plane wave through the FZP to the focal plane:

```python
pupil = la.apply_aperture(np.ones((N, N), dtype=np.complex128),
                           dx, shape='circular',
                           params={'diameter': aperture_diameter})
E_focus = la.angular_spectrum_propagate(pupil * T_phase, f, wl, dx)
I_focus = np.abs(E_focus) ** 2

# Verify on-axis peak vs corner background
peak = I_focus.max()
edge = I_focus[:8, :8].mean()
print(f'peak/edge intensity ratio = {peak / edge:.2e}')
# Phase FZP: ~7000.  Binary amplitude FZP: ~2000.  Continuous lens: ~10^9.
```

The factory uses the zone-index formula `n = floor(r^2 / (lambda * f))`, which aligns exactly with the phase-flip boundaries of an ideal converging quadratic phase.  Zone radii are `r_n = sqrt(n * lambda * f)` (paraxial).  At 1.31 um and `f=50 mm`, that gives `r_1 ~ 256 um`, `r_5 ~ 572 um`, `r_50 ~ 1.81 mm` -- on a 4 mm-diameter aperture (2 mm half-aperture) you'd retain `n_max = r_max^2 / (lambda * f) ~ 61` zones, well into the regime where the zone count is irrelevant for first-order efficiency.

For pedagogical / reference purposes, the **continuous-phase** equivalent (no quantization, ideal thin-lens phase) is `la.create_diffractive_lens(N, dx, f, wl)`:

```python
T_ideal = la.create_diffractive_lens(N, dx, f, wl)
# T = exp(-i * k * r^2 / (2 * f))  -- the n_levels -> inf limit
```

This is the same phase as `la.apply_thin_lens` would impose, but pre-baked as a 2-D complex array you can multiply against any field.

---

## 4. Recipe: applying a kinoform diffractive lens

A kinoform is a multi-level quantised version of the continuous diffractive lens.  Real etched DOEs and SLM-displayed lenses have a finite number of discrete phase levels -- `la.create_kinoform` builds that profile directly:

```python
# 8-level kinoform at 1.31 um, f = 50 mm
T_kino = la.create_kinoform(N=256, dx_m=10e-6,
                             focal_length_m=50e-3,
                             wavelength_m=1.31e-6,
                             n_levels=8)
```

The first-order diffraction efficiency of an ideal kinoform follows a sinc-squared law:

```
eta_1 = sinc^2(1 / n_levels)
```

This gives:

| `n_levels` | First-order efficiency |
|---|---|
| 2 (binary phase) | `4/pi^2` ~ 40.5% |
| 4 | ~81% |
| 8 | ~95% |
| 16 | ~98.7% |
| 32 | ~99.7% |
| infinity (continuous) | 100% |

The remaining power appears in higher diffraction orders.  For comparison the binary amplitude FZP gives `1/pi^2` ~ 10%, and a clean glass lens with anti-reflection coatings is ~99% throughput at the design wavelength.

`n_levels=2` is mathematically identical to the binary-phase Fresnel zone plate (`create_fresnel_zone_plate(binary=False)`), and the two match to numerical precision.  `n_levels -> inf` recovers the continuous limit, also available directly as `la.create_diffractive_lens`:

```python
T_continuous = la.create_diffractive_lens(N=256, dx_m=10e-6,
                                           focal_length_m=50e-3,
                                           wavelength_m=1.31e-6)
# Equivalent to the limit n_levels -> inf
```

Empirical peak-to-edge ratios at the focal plane on a 4 mm aperture
(ratio of focal-plane peak intensity to median intensity in an
annulus at $r = 5\lambda f/D$ from the chief image — the same metric
table in [[Diffractive-Optical-Elements#peak-to-edge]]):

| Element | Peak-to-edge |
|---|---|
| `create_diffractive_lens` (continuous) | ~5e8 |
| `create_kinoform(n_levels=16)` | ~3e8 |
| `create_kinoform(n_levels=8)` | ~7e5 |
| `create_kinoform(n_levels=4)` | ~1e5 |
| `create_kinoform(n_levels=2)` = phase FZP | ~7e3 |
| `create_fresnel_zone_plate(binary=True)` | ~3e3 |

At 8 levels and up you're effectively at the continuous limit for
most applications.  Below 4 levels the loss to higher orders is
noticeable in coherent simulations.  An off-axis (`center=(xc, yc)`
kwarg) variant lets you displace the focal peak laterally.

> The "First-order efficiency" column in [[Diffractive-Optical-Elements]]
> reports a *different* quantity: fraction of power in the m=1
> order, a property of the DOE alone, useful for power-budget
> calculations.  Peak-to-edge (here) is the focal-plane stray-light
> contrast, a property of the propagated PSF.  Roughly
> $\text{peak-to-edge} \sim \eta_1^2 \cdot D_\mathrm{Airy}$ but the
> two are *not* directly interchangeable — pick the right one for
> the question you're asking.

---

## 5. Recipe: split-and-inject around a DOE in a lens stack

This is **the** workflow for any system with both refractive lenses and a diffractive surface.  Conceptually:

1. **Detect** the diffractive element in the prescription.
2. **Split** the prescription into pre-DOE and post-DOE halves.
3. **Propagate** through the pre-DOE refractive chain with `apply_real_lens`.
4. **Multiply** by the DOE's complex transmission.
5. **Propagate** through the post-DOE refractive chain with `apply_real_lens`.

Minimal example for a two-lens-plus-DOE system loaded from a `.zmx`:

```python
import numpy as np
import lumenairy as la

# --- Load and split the prescription ---------------------------------
rx = la.load_zemax_zmx('my_system.zmx')

# Find the index of the Diffractive element in the full element list.
doe_idx = next(i for i, e in enumerate(rx['elements'])
               if 'Diffractive' in (e.get('comment') or '')
               or e.get('element_type') == 'diffractive')
# `all_thicknesses` has len = len(elements) - 1; thickness[i] is the
# gap *after* element i.  We want every gap that doesn't touch the DOE.
all_th = rx.get('all_thicknesses') or rx.get('thicknesses')

# Pre-DOE refractive chain: elements 0..doe_idx-1, and the gaps
# *between* them (so doe_idx-1 gaps for doe_idx elements).  Clamp to
# max(0, ...) so a DOE-first prescription (doe_idx = 0) yields an
# empty pre-chain instead of negative-indexing the thickness list.
n_pre = max(0, doe_idx)
n_pre_thick = max(0, n_pre - 1)
rx_pre = {**rx, 'elements': rx['elements'][:n_pre],
          'thicknesses': list(all_th[:n_pre_thick])}

# Post-DOE refractive chain: elements doe_idx+1..end, with the
# corresponding internal gaps (doe_idx+1, doe_idx+2, ...).
rx_post = {**rx, 'elements': rx['elements'][doe_idx + 1:],
           'thicknesses': list(all_th[doe_idx + 1:])}

# Gaps that the two sub-prescriptions don't consume:
#   pre  -> DOE   :   all_th[doe_idx - 1]   (last pre-DOE -> DOE plane)
#   DOE  -> post  :   all_th[doe_idx]       (DOE plane -> first post-DOE)
gap_pre_to_doe  = float(all_th[doe_idx - 1]) if doe_idx >= 1 else 0.0
gap_doe_to_post = float(all_th[doe_idx])

# --- Build the DOE phase profile -------------------------------------
wl, dx = 1.31e-6, 2.1e-6
T_doe = la.create_kinoform(N=2048, dx_m=dx,
                            focal_length_m=80e-3,
                            wavelength_m=wl,
                            n_levels=8)

# --- Forward propagation through the system --------------------------
E = E_in
E = la.apply_real_lens(E, prescription=rx_pre, wavelength=wl, dx=dx)
# Explicit propagation across the last pre-DOE -> DOE gap.
if gap_pre_to_doe != 0.0:
    E = la.angular_spectrum_propagate(
        E, z=gap_pre_to_doe, wavelength=wl, dx=dx)
E = E * T_doe                                  # all orders at once
# Explicit propagation across the DOE -> first post-DOE gap.
if gap_doe_to_post != 0.0:
    E = la.angular_spectrum_propagate(
        E, z=gap_doe_to_post, wavelength=wl, dx=dx)
E = la.apply_real_lens(E, prescription=rx_post, wavelength=wl, dx=dx)
```

This pattern preserves the diffraction physics exactly -- every
order is propagated through the post-DOE optics with the correct
relative amplitude and phase.  No per-order ray launch is needed.

**Why the explicit gap propagations?**  Both `rx_pre` and `rx_post`
own only the gaps *between* their member elements, so the gaps
that touch the DOE plane (pre→DOE and DOE→post) are not consumed
inside either `apply_real_lens` call.  This split makes the
boundary explicit; an earlier wiki revision used asymmetric slicing
that quietly folded the DOE→post gap into `rx_post['thicknesses']`
and silently dropped the pre→DOE gap, producing a missing
propagation step.  Spelling out both gaps explicitly avoids that
class of bug.

**Variants:**

* **Multiple DOEs in series.**  Split into N+1 segments for N diffractive surfaces, apply each transmission between the corresponding refractive segments.
* **Tiled periodic DOEs.**  Use `la.create_periodic_phase_mask(N, dx, phase_cell, cell_pixel_size)` to tile a unit cell across the simulation grid.  The cell can be loaded with `la.load_phase_file` (CSV) or designed with `la.makedammann2d` (IFTA-designed beam splitter).
* **DOE plus extra `object_distance`.**  When the `.zmx` carries an `object_distance` (a chain of dummy surfaces / stop / source plane before the first lens), propagate that gap separately before `rx_pre` -- `apply_real_lens` itself does not consume the `object_distance` field.

**Ray-trace path (geometric only).**  When you don't need amplitude or wave-domain phase -- e.g. lens-design optimisation, distortion mapping, edge-frame chief-ray studies through a Dammann splitter -- use `la.apply_doe_phase_traced` instead.  It bends each ray's direction cosines by `m * lambda / Lambda` per the grating equation, replicates the bundle for multiple orders, and feeds back into `la.trace` for the post-grating optics.  This **does not** capture wave-domain amplitude balance or efficiency; for that you need the split-and-inject workflow above.

```python
# Geometric-only ray path through a 71.5-um-period 12x12 splitter
result_pre = la.trace(rays, surfaces[:doe_idx + 1], wl, output_filter='last')
split = la.apply_doe_phase_traced(
    result_pre.image_rays,
    order_x=np.arange(-6, 6), order_y=0,
    period_x=71.5e-6, wavelength=wl)
result_post = la.trace(split, surfaces[doe_idx + 1:], wl)
```

---

## 6. Recipe: thin-grating diffraction efficiency

For design tradeoff studies -- "what duty cycle and depth maximise the first-order efficiency at 1310 nm?", "how does +1 efficiency vary across 1260-1360 nm?" -- LumenAiry provides analytical thin-grating efficiency formulas.

`la.thin_grating_efficiency_1d` (a scalar analytical formula, not rigorous RCWA) returns the diffraction efficiency per order for a 1-D binary phase grating:

```python
import numpy as np
import lumenairy as la

orders, R, T = la.thin_grating_efficiency_1d(
    period=2e-6,             # 2 um period
    n_ridge=1.45,            # fused silica ridge
    n_groove=1.0,            # air groove
    n_substrate=1.45,
    n_superstrate=1.0,
    depth=1.45e-6,           # ridge depth: ~lambda/(2*(n-1)) for pi phase
    duty_cycle=0.5,
    wavelength=1.31e-6,
    n_orders=11)             # keeps orders -11 to +11

# orders: array of int diffraction-order indices, centered on 0
# T:      transmitted efficiency per order (sums to 1.0 for lossless)
# R:      reflected efficiency per order (always 0 in the thin-grating limit)

print(f'T[+1] = {T[orders == 1][0]:.4f}')
print(f'T[ 0] = {T[orders == 0][0]:.4f}')
print(f'sum(T) = {T.sum():.6f}  (should be 1.0 by Parseval)')
```

To sweep efficiency over wavelength for a single order, use `la.grating_efficiency_vs_wavelength`:

```python
wavelengths = np.linspace(1.26e-6, 1.36e-6, 51)
eff_plus1 = la.grating_efficiency_vs_wavelength(
    period=2e-6, n_ridge=1.45, n_groove=1.0,
    n_substrate=1.45, n_superstrate=1.0,
    depth=1.45e-6, duty_cycle=0.5,
    wavelengths=wavelengths,
    order=1)
# eff_plus1 has the same shape as wavelengths
```

**Important limitations:**

* **The function is scalar, not rigorous RCWA.**  It's correct and energy-conserving for low-contrast gratings (`n_ridge / n_groove < ~1.3`) and grating periods much larger than the wavelength.  For high-contrast or sub-wavelength gratings (where polarisation and angle-of-incidence effects matter), the results are approximate.
* **Reflection is always zero.**  A true RCWA calculation would compute non-zero R via S-matrix interface matching; this is not implemented.  For lossless thin phase gratings the approximation is fine, but it's wrong in the high-contrast / deep-grating regime.
* **The `polarization` argument is ignored.**  It's present for API compatibility with a future full-RCWA implementation but does not affect the current calculation.
* **1-D only.**  2-D gratings would require block-Toeplitz matrices, not yet implemented.

When you need genuine RCWA -- high-contrast metasurfaces, deep gratings, polarisation discrimination, 2-D periodicity -- **escalate to an external library** such as `S4` (Stanford), `inkstone`, `grcwa`, or commercial codes (RSoft, Lumerical FDE/RCWA).  Export the geometry from LumenAiry, run the rigorous solver, and bring the per-order efficiencies back as a lookup table for downstream system simulations.

---

## See also

* [[Physics-VIII-Diffractive-Optical-Elements]] -- thin-DOE theory, kinoform efficiency derivation, the `sinc^2(1/n_levels)` formula, when the scalar model breaks down.
* [[Diffractive-Optical-Elements]] -- in-depth treatment of the silent-drop pitfall, sampling/Nyquist requirements, sign conventions, Dammann grating design.
* [[Function-Reference-Lenses]] -- `apply_real_lens`, `apply_real_lens_traced`, `apply_real_lens_maslov`.  Each carries a per-function warning about the diffractive silent-drop.
* [[Function-Reference-Propagation]] -- `angular_spectrum_propagate`, `apply_aperture`, `apply_thin_lens`.
* [[Function-Reference-Raytrace]] -- `apply_doe_phase_traced` for the geometric ray-trace direction-shift primitive (chief-ray distortion, lens-design optimisation merit functions).
* [[Theory-and-Conventions]] -- `exp(-i*omega*t)` time dependence, SI units, sign convention for converging vs diverging wavefronts.
