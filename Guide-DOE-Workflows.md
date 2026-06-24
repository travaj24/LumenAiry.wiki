# Guide: DOE Workflows

Diffractive optical elements (DOEs) -- Fresnel zone plates, kinoforms, Dammann gratings, computer-generated holograms -- are everywhere in modern systems.  LumenAiry handles them through a **wave-domain multiplication by a complex transmission function**, not the ray tracer.  This guide collects the recipes you actually need: how to build a DOE phase profile, how to apply it correctly inside a lens stack, and how to compute thin-grating efficiencies for design tradeoffs.

For the underlying physics (paraxial Fourier optics, scalar diffraction theory, kinoform efficiency derivations) see [[Physics-VIII-Diffractive-Optical-Elements]].

---

## 1. The thin-DOE model in one minute

Physically, a thin DOE is a sheet that is perfectly transparent but locally retards the wavefront by a position-dependent amount $\phi(x,y)$ -- like pressing the beam through a pane of glass whose thickness varies pixel-by-pixel.  Because the field just after it is simply (field before) $\times$ (local phase factor), and any *periodic* phase pattern is a sum of sinusoids (a Fourier series), each sinusoid kicks a slice of the light off into its own propagation direction -- a diffraction order.  The single complex multiply $E e^{i\phi}$ therefore does the whole job at once: the order-by-order bookkeeping a ray tracer would have to grind through is automatic in the wave domain.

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
E_out = la.apply_real_lens(E_in, prescription=rx_full, wavelength=wl, dx=dx)
```

The reason: `apply_real_lens` walks the prescription surface-by-surface and applies `(n2 - n1) * sag` as the per-surface phase.  At a `Diffractive` surface it sees `glass_before == glass_after == 'air'`, computes `(n2 - n1) * sag = 0`, and applies **zero phase**.  The ray-traced variants (`apply_real_lens_traced`, `apply_real_lens_maslov`) do the same thing -- the ray tracer only accumulates geometric path length, not grating phase.

From the existing wiki page on this failure mode:

> Symptom: the call returns a finite, plausible-looking field, but the diffraction orders are gone.  Power that should have been split into the m-th order all stays in the zeroth-order chief ray.  This is a quiet correctness failure, easy to miss in the output.

**The correct workflow** is to split the prescription into pre-DOE and post-DOE halves, propagate the refractive segments with `apply_real_lens`, and multiply by the DOE's complex transmission between them.  See recipe 5 below.

---

## 3. Recipe: applying a Fresnel zone plate

A Fresnel zone plate focuses light to a design focal length `f` via diffraction from concentric zones.  LumenAiry exposes two flavours through a single factory:

* **Binary amplitude FZP** (default).  Alternating zones transmit `1.0` or block `0.0`.  First-order efficiency $\sim 1/\pi^2$ ~ 10%.
* **Binary phase FZP** (Rayleigh-Wood zone plate).  Alternating zones receive `0` or `pi` phase; magnitude is unity everywhere.  First-order efficiency $4/\pi^2$ ~ 40% (4x the amplitude case).

**Why the phase zone plate is ~4x better.**  A binary *amplitude* zone plate throws away half the light outright -- the opaque zones simply block it -- and the half that does get through is only partly in phase, so the focus collects only ~10%.  A binary *phase* zone plate keeps **all** the light (nothing is blocked) and flips the light that *would* have arrived out of phase by $\pi$, so it now adds constructively at the focus instead of being discarded.  That recovered light is roughly the missing factor of 4 in first-order efficiency (~10% $\to$ ~40%).  When to reach for each: an amplitude FZP for the cheapest possible lithography or for X-ray optics where you cannot etch a usable phase depth; a phase FZP / kinoform whenever you *can* etch a depth and you want the throughput.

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

The factory uses the zone-index formula $n = \lfloor r^2/(\lambda f)\rfloor$, which aligns exactly with the phase-flip boundaries of an ideal converging quadratic phase.  Zone radii are $r_n = \sqrt{n\lambda f}$ (paraxial).  At 1.31 um and $f = 50~\mathrm{mm}$, that gives $r_1 \approx 256~\mu\mathrm{m}$, $r_5 \approx 572~\mu\mathrm{m}$, $r_{50} \approx 1.81~\mathrm{mm}$ -- on a 4 mm-diameter aperture (2 mm half-aperture) you'd retain $n_\mathrm{max} = r_\mathrm{max}^2/(\lambda f) \approx 61$ zones, well into the regime where the zone count is irrelevant for first-order efficiency.

For pedagogical / reference purposes, the **continuous-phase** equivalent (no quantization, ideal thin-lens phase) is `la.create_diffractive_lens(N, dx, f, wl)`:

```python
T_ideal = la.create_diffractive_lens(N, dx, f, wl)
# T = exp(-i * k * r^2 / (2 * f))  -- the n_levels -> inf limit
```

This is the same phase as `la.apply_thin_lens` would impose, but pre-baked as a 2-D complex array you can multiply against any field.

**Phase-mask factory roundup.**  The DOE module exposes a small family of phase-only `exp(i*phi)` factories, all returning a complex `(N, N)` array you multiply against the field:

| Factory | Builds |
|---|---|
| `la.create_diffractive_lens(N, dx, f, wl, *, center=(0,0))` | continuous ideal thin-lens phase |
| `la.create_kinoform(N, dx, f, wl, *, n_levels=8, center=(0,0))` | `n_levels`-quantized diffractive lens |
| `la.create_fresnel_zone_plate(N, dx, f, wl, *, binary, n_zones, center)` | amplitude / phase zone plate |
| `la.create_microlens_array(N, dx, n_lenslets, pitch, focal_length, wavelength)` | square-aperture lenslet grid (`n_lenslets^2` converging lenslets, phase only inside each cell) |

The three single-focus factories (`create_diffractive_lens`, `create_kinoform`, `create_fresnel_zone_plate`) each take a `center=(xc, yc)` offset (metres) so you can place the focal peak off-axis -- e.g. `create_fresnel_zone_plate(..., center=(50e-6, 0.0))` lands the peak at $+50~\mu\mathrm{m}$ in $x$.  `create_microlens_array` has no `center` argument (its lenslets are auto-centred on a regular grid); reach for it when you need a Shack-Hartmann-style array of identical sub-lenses rather than a single focusing element.

---

## 4. Recipe: applying a kinoform diffractive lens

A kinoform is a multi-level quantised version of the continuous diffractive lens.  Real etched DOEs and SLM-displayed lenses have a finite number of discrete phase levels -- `la.create_kinoform` builds that profile directly:

```python
# 8-level kinoform at 1.31 um, f = 50 mm
T_kino = la.create_kinoform(N=256, dx=10e-6,
                             focal_length=50e-3,
                             wavelength=1.31e-6,
                             n_levels=8)
```

`n_levels` is physically how finely you can carve the ideal *smooth* lens phase into discrete etch depths (or SLM gray levels).  Two levels is a coarse staircase that only loosely tracks the ideal curve, so a lot of light scatters into junk orders; doubling the levels halves the staircase error, and the wasted power roughly halves with it.  By 8 levels the staircase hugs the ideal curve closely enough that you keep ~95% of the light, and there is little practical reason to fabricate beyond 16.  Reach for more levels only when stray light from the wasted orders is your limiting noise.

The first-order diffraction efficiency of an ideal kinoform follows a sinc-squared law:

$$\eta_1 = \operatorname{sinc}^2\left(\frac{1}{n_\text{levels}}\right)$$

This gives:

| `n_levels` | First-order efficiency |
|---|---|
| 2 (binary phase) | `4/pi^2` ~ 40.5% |
| 4 | ~81% |
| 8 | ~95% |
| 16 | ~98.7% |
| 32 | ~99.7% |
| infinity (continuous) | 100% |

The remaining power appears in higher diffraction orders.  For comparison the binary amplitude FZP gives $1/\pi^2$ ~ 10%, and a clean glass lens with anti-reflection coatings is ~99% throughput at the design wavelength.

`n_levels=2` is mathematically identical to the binary-phase Fresnel zone plate (`create_fresnel_zone_plate(binary=False)`), and the two match to numerical precision.  `n_levels -> inf` recovers the continuous limit, also available directly as `la.create_diffractive_lens`:

```python
T_continuous = la.create_diffractive_lens(N=256, dx=10e-6,
                                           focal_length=50e-3,
                                           wavelength=1.31e-6)
# Equivalent to the limit n_levels -> inf
```

Empirical peak-to-edge ratios at the focal plane on a 4 mm aperture
(ratio of focal-plane peak intensity to median intensity in an
annulus at $r = 5\lambda f/D$ from the chief image — the same metric
table in [[Diffractive-Optical-Elements#diffractive-lens-factories]]):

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
> reports a *different* quantity: fraction of power in the $m=1$
> order, a property of the DOE alone, useful for power-budget
> calculations.  Peak-to-edge (here) is the focal-plane stray-light
> contrast, a property of the propagated PSF.  Roughly
> $\text{peak-to-edge} \sim \eta_1^2 \cdot D_\mathrm{Airy}$ but the
> two are *not* directly interchangeable — pick the right one for
> the question you're asking.

---

## 5. Recipe: split-and-inject around a DOE in a lens stack

Think of the DOE plane as a hard cut through the optical system.  Everything upstream of the cut is ordinary refraction (handled by `apply_real_lens`); *at* the cut you stamp the diffractive phase onto the field; everything downstream is again ordinary refraction.  The only subtlety is plumbing -- making sure the two air gaps that straddle the cut (last-lens $\to$ DOE, and DOE $\to$ first-lens) are each propagated exactly once.  That is why both gaps are spelled out explicitly below rather than folded into either sub-prescription.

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
T_doe = la.create_kinoform(N=2048, dx=dx,
                            focal_length=80e-3,
                            wavelength=wl,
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
* **Tiled periodic DOEs.**  Use `la.create_periodic_phase_mask(N, dx, phase_cell, cell_pixel_size)` to tile a unit cell across the simulation grid.  The cell can be loaded with `la.load_phase_file` (CSV) or designed with `la.makedammann2d` (IFTA-designed beam splitter).  Round-trip a designed cell to disk with `la.save_phase_file(path, phase, cell_pixel_size=...)` (self-describing CSV that `load_phase_file` reads back), or persist a full complex field with `la.save_fits_field` / `la.load_fits_field` (FITS, requires the optional `astropy` package).

  **Intuition -- the IFTA "two rooms" ping-pong.**  Designing a beam splitter is a constraint-satisfaction problem with one constraint in each Fourier domain: in the near field the DOE must be *phase-only* (unit amplitude -- you can etch a depth but you cannot make glass amplify light), and in the far field the spots must be *uniform*.  `makedammann2d` enforces them alternately: take the FFT, force the far-field amplitudes toward the target spot array, inverse-FFT, force the near-field amplitude back to 1 (keeping only the phase), repeat.  Each round-trip is a step bouncing between two rooms, each room snapping the field onto its own wall; the phase quantization is tightened over the iterations (annealing-style) so the final cell lands on a fabricable `phaselevels`-level grating.

  **Units (since v4.14.2): `makedammann2d` is SI metres.**  `periodx`, `periody`, `waveln` are now in **metres** (e.g. `periodx=80e-6`, `waveln=1.31e-6`), not micrometres.  Legacy micrometre-scale values (`> 1e-3 m`) trigger a `DeprecationWarning` and are auto-rescaled by `1e-6` under the default `_legacy_units='auto'`; values `> 1 m` raise `ValueError`.  Pass `_legacy_units='SI'` to accept legitimate mm-scale inputs (THz / MMW designs) without rescaling, or `_legacy_units='um'` to opt into the legacy rescale silently.  It returns a **3-tuple** `(nearfield, farfield, (dx, dy))` -- the near field is the *complex* phase-only cell (not a bare phase array), `(dx, dy)` is its pixel pitch in metres -- and accepts `plot=False` to suppress the progress figures and `save_path=...` to write the final quantized phase straight to a `load_phase_file`-compatible CSV.

  ```python
  # 8x8 splitter at 633 nm, SI metres, headless, saved to disk
  nf, ff, (cell_dx, cell_dy) = la.makedammann2d(
      periodx=80e-6, periody=80e-6, waveln=633e-9,
      diforders=np.ones((8, 8)), phaselevels=8,
      plot=False, seed=42, save_path='splitter_8x8.csv')
  phase_cell = np.angle(nf)               # complex near field -> phase
  mask = la.create_periodic_phase_mask(N, dx, phase_cell, cell_dx)
  ```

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

## 6. Recipe: grating diffraction efficiency

Sections 1-5 build and *apply* a phase **mask** in the wave domain (a 2-D `exp(i*phi)` array you multiply against a field).  Section 6 instead asks a different question: given a vertical-wall grating *profile*, what fraction of power lands in each diffraction **order**?  That per-order efficiency is the currency of grating-design tradeoffs, and LumenAiry answers it two ways: a fast scalar thin-phase formula (§6a, for first-pass scans) and the native rigorous RCWA / PMM solvers (§6b, for the confirm).

**Aside -- the sawtooth blaze and chromatic dispersion.**  The reason a kinoform or blazed grating works at all is that a *sawtooth* phase ramp that resets by exactly $2\pi$ at each period boundary is, modulo $2\pi$, indistinguishable from a continuous tilt -- so essentially all the light goes into one order (the "blaze" order).  But the $2\pi$ reset is exact only at the design wavelength: at a different $\lambda$ the same etched depth produces a $2\pi (\lambda_0/\lambda)$ step, the reset no longer matches, and efficiency bleeds into neighbouring orders.  That wavelength sensitivity is *chromatic dispersion*, and it is precisely why diffractive lenses have strong (and opposite-sign) chromatic aberration compared with refractive ones -- the sweeps below let you quantify it.

### 6a. Fast scalar thin-grating efficiency

For design tradeoff studies -- "what duty cycle and depth maximise the first-order efficiency at 1310 nm?", "how does +1 efficiency vary across 1260-1360 nm?" -- the analytical thin-grating efficiency formula is fast enough to sweep thousands of geometries in milliseconds.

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

**Limitations of `thin_grating_efficiency_1d` specifically** (these scope the *scalar* model, not LumenAiry's rigorous solvers -- see §6b):

* **Scalar, not rigorous.**  It is correct and energy-conserving for low-contrast gratings (`n_ridge / n_groove < ~1.3`) and grating periods much larger than the wavelength.  For high-contrast or sub-wavelength gratings (where polarisation and angle-of-incidence effects matter), the results are approximate -- use `la.rcwa_efficiency_1d` (§6b) instead.
* **Reflection is set to zero.**  `thin_grating_efficiency_1d` returns `R = 0`; the native S-matrix RCWA solver (`la.rcwa_efficiency_1d` / `rcwa_efficiency_2d`) *does* compute non-zero reflected orders via interface matching -- reach for it when reflection matters.
* **The `polarization` argument is physically ignored by the scalar model**, but it is no longer silently swallowed: since v5.5.2 the value is validated (`'te'`/`'tm'`, or the `'s'`/`'p'` aliases) and a typo raises `ValueError`.  For genuinely polarization-resolved (TE/TM) results use `la.rcwa_efficiency_1d`, which honours `polarization`.
* **1-D only.**  This particular function handles a single-axis grating; for 2-D (doubly periodic) rigorous efficiencies use `la.rcwa_efficiency_2d` / `rcwa_efficiency_2d_shapes` or `la.pmm_efficiency_2d` -- all implemented natively (block-Toeplitz / hybrid spectral assembly).

**When to trust the scalar formula vs reach for RCWA.**  Rule of thumb: if the grating is *shallow*, *low index-contrast* (`n_ridge/n_groove < ~1.3`), and its period is several wavelengths or more, the light barely notices polarization or the vertical grating walls -- the thin-phase scalar formula is fast and accurate, and you can sweep thousands of duty-cycle/depth combos in milliseconds.  Once the grating becomes *deep*, *high-contrast*, or *sub-wavelength* (period $\sim \lambda$), the field couples strongly between orders and to polarization at the walls -- exactly the regime the native rigorous solvers (`rcwa_efficiency_1d`/`2d`, `pmm_*`) were built for.  Use the scalar formula for first-pass design-space exploration; confirm the winner with `rcwa_efficiency_1d`.

### 6b. Rigorous efficiency: native RCWA and PMM

When you need genuine rigour -- high-contrast metasurfaces, deep gratings, polarisation discrimination, non-zero reflection, 2-D periodicity -- **you do not need to leave LumenAiry**.  v5.14.3 ships a native, validated rigorous grating stack:

* **RCWA (Fourier Modal Method).**  `la.rcwa_efficiency_1d` (1-D binary gratings, planar/conical, TE/TM, Laurent vs Li inverse-rule factorization, optional ASR coordinate-stretch and GPU), `la.rcwa_efficiency_2d` / `rcwa_efficiency_2d_shapes` (2-D crossed gratings), `la.rcwa_jones_1d` / `rcwa_jones_2d` (full Jones / retardance-diattenuation), `la.rcwa_efficiency_vs_wavelength` / `rcwa_jones_vs_wavelength` (dispersion sweeps), convergence helpers `la.rcwa_convergence` / `rcwa_extrapolate`, the segment builders (`binary_grating_segments`, `interdigitated_grating_segments`), and the `la.RCWAStack` OOP API for multilayer stacks.
* **PMM (Polynomial Modal Method).**  `la.pmm_efficiency_1d` / `pmm_efficiency_2d` / `pmm_jones_1d` / `pmm_jones_2d` and `la.PMMStack` / `PMM2DStack` -- a *non-Fourier* subsectional spectral-element solver with no Gibbs floor at the walls.  Its sweet spot is **slanted** and high-contrast gratings: `la.pmm_efficiency_1d_slanted` handles a tilted grating profile directly, where a Fourier method would have to staircase it.

Same geometry as §6a, now solved rigorously (note: the per-order efficiencies and a *non-zero* reflection both come back):

```python
orders, R, T = la.rcwa_efficiency_1d(
    period=2e-6,
    n_ridge=1.45, n_groove=1.0,      # refractive INDEX (see warning below)
    n_substrate=1.45, n_superstrate=1.0,
    depth=1.45e-6, duty_cycle=0.5,
    wavelength=1.31e-6,
    polarization='tm',               # honoured: real TM result
    n_orders=11,
    formulation='auto')              # 'li' for TM/metals, else 'laurent'
print(f'R[+1] = {R[orders == 1][0]:.4f}   T[+1] = {T[orders == 1][0]:.4f}')
```

> **Convention warning -- index vs permittivity.**  The *scalar* entry points (`thin_grating_efficiency_1d`, `rcwa_efficiency_1d`, `pmm_efficiency_1d`) take the refractive **index** `n_ridge`/`n_groove` (with `n = n + i*kappa`, `kappa > 0` for loss).  The **Jones** family (`rcwa_jones_1d`, `pmm_jones_2d`, ...) instead takes the **permittivity** `eps = n**2`.  A wrong-convention value is silently accepted (e.g. `n=2.1` read as `eps=2.1`), so pass `n` to the efficiency functions and `n**2` to the Jones functions.

Useful `rcwa_efficiency_1d` keywords: `formulation` (`'auto'`/`'laurent'`/`'li'` -- the `'li'` inverse rule is strongly preferred for metals / high-contrast TM), `asr_eta` (Granet adaptive spatial resolution, low-order speedup for hard TM/metal cases), `polarization`, `n_orders`, and `use_gpu`.  **All native efficiency entry points are JAX-differentiable** (`rcwa_efficiency_1d` / `pmm_efficiency_1d` dispatch to JAX automatically when handed a JAX array; the legacy `rcwa_efficiency_1d_jax` / `pmm_efficiency_1d_jax` forward to them, and the `jnp`-backed `PMMStack` / `RCWAStack` are differentiable) -- so the same call that scores a grating can be dropped straight into an inverse-design gradient loop.

For the full solver reference -- 1-D vs 2-D, planar vs conical, Laurent vs Li factorization, ASR, convergence/extrapolation, and when to choose RCWA vs PMM -- see [[Function-Reference-RCWA]] and [[Function-Reference-PMM]].  External rigorous codes (`S4`, `inkstone`, `grcwa`, RSoft, Lumerical) remain useful as optional independent **cross-check oracles**, but they are no longer the primary path -- escalate *within* LumenAiry first.

---

## See also

* [[Physics-VIII-Diffractive-Optical-Elements]] -- thin-DOE theory, kinoform efficiency derivation, the $\operatorname{sinc}^2(1/n_\mathrm{levels})$ formula, when the scalar model breaks down.
* [[Diffractive-Optical-Elements]] -- in-depth treatment of the silent-drop pitfall, sampling/Nyquist requirements, sign conventions, Dammann grating design.
* [[Function-Reference-Lenses]] -- `apply_real_lens`, `apply_real_lens_traced`, `apply_real_lens_maslov`.  Each carries a per-function warning about the diffractive silent-drop.
* [[Function-Reference-Propagation]] -- `angular_spectrum_propagate`, `apply_aperture`, `apply_thin_lens`.
* [[Function-Reference-Raytrace]] -- `apply_doe_phase_traced` for the geometric ray-trace direction-shift primitive (chief-ray distortion, lens-design optimisation merit functions).
* [[Function-Reference-RCWA]] -- the native rigorous Fourier Modal Method: `rcwa_efficiency_1d`/`2d`, `rcwa_jones_*`, wavelength sweeps, `RCWAStack`, Laurent vs Li factorization, ASR, convergence helpers, and the segment builders.
* [[Function-Reference-PMM]] -- the native Polynomial Modal Method (non-Fourier spectral element): `pmm_efficiency_1d`/`2d`, slanted variants, `pmm_jones_*`, `PMMStack`/`PMM2DStack`; the no-Gibbs alternative for slanted / high-contrast gratings.
* [[Theory-and-Conventions]] -- $\exp(-i\omega t)$ time dependence, SI units, sign convention for converging vs diverging wavefronts.

---

> *Verified against v5.14.3.*
