# Theory and Conventions

This page is a single-source-of-truth for the math conventions
LumenAiry follows.  If a function's behaviour seems "off by a sign",
this is the first place to check.

## 1. Sign convention: `exp(-i ω t)`

Every complex field, transfer function, and phase-screen in
LumenAiry assumes the time-harmonic dependence

$$E(\mathbf{r}, t) = E(\mathbf{r})   e^{-i \omega t}$$

This is the **physics / optics** convention (as opposed to the
electrical-engineering `exp(+iωt)`).  Practical consequences:

- A wave propagating in `+z` carries a phase factor `exp(+i k z)`.
- A converging lens of focal length `f` adds the phase
  `exp(-i k r² / (2f))` (note the **negative** exponent — opposite
  to the EE convention).
- A right-handed circularly polarized field is `(1, +i)/√2`,
  paired with Stokes $V = -2\,\mathrm{Im}\langle E_x E_y^*\rangle > 0$
  for RHC.  This is the **physics / source-frame** convention
  (looking along $+z$ from source to receiver); the IEEE /
  antenna convention swaps the Jones-vector sign and the
  $V$-sign together (see §7).

If you import a field generated under the opposite convention,
take the complex conjugate first.

## 2. Units

Everything spatial is **SI metres**.  The library does not accept
nm, microns, or mm shortcuts; pass `1550e-9` not `1550` or `1.55`.

| Quantity | Unit |
|---|---|
| Wavelength `wavelength`, `wl` | metres |
| Pixel pitch `dx`, `dy` | metres |
| Propagation distance `z` | metres |
| Focal length `f` | metres |
| Surface curvature `c` | 1 / metres |
| Aperture / lens diameter | metres |
| Time `t` | seconds |
| Frequency `ω`, `f_optical` | rad/s, Hz |
| Power | watts (intensity is `\|E\|²` in arbitrary units unless calibrated) |

Refractive indices are dimensionless.  Glass dispersion is
evaluated at the wavelength you pass — do not pre-multiply.

## 3. Coordinate system

- **Right-handed** with `+z` along the optical axis pointing in the
  direction of nominal propagation.
- Field arrays are shaped `(Ny, Nx)` (NumPy row-major).  Index
  `[iy, ix]` corresponds to physical `(y, x)` with `iy = 0` at
  the **top** of the array (matching `imshow`'s default origin).
- Grid is **centred** at `(N//2, N//2)` for even `N`.  The
  spatial extent in x is `(-N/2*dx, +N/2*dx)`; same for y.
- Off-axis sources / decentered lenses use `(x0, y0)` or `(xc, yc)`
  in metres, measured from the grid centre.

## 4. The Angular Spectrum Method

The wave-propagation workhorse.  Given the input field `E(x, y; z=0)`
and propagation distance `z`, the propagated field is

$$E(x, y; z) = \mathcal{F}^{-1} \big\\{ \tilde{E}(k_x, k_y) \cdot H(k_x, k_y; z) \big\\}$$

with the **exact** transfer function

$$H(k_x, k_y; z) = \exp \left( i   z \sqrt{k^2 - k_x^2 - k_y^2} \right)$$

where `k = 2π n / λ` and `(k_x, k_y)` are the spatial-frequency
coordinates conjugate to `(x, y)`.

Two important details:

1. **Evanescent waves.**  When `k_x² + k_y² > k²` the square root
   is imaginary and the corresponding plane-wave component decays
   exponentially.  LumenAiry handles this with a `+0j` cast so you
   never get a NaN, and the decay is correctly reproduced.
2. **Bandlimit.**  At long propagation distances the highest-`k`
   components alias under the FFT's periodic boundary.  Pass
   `bandlimit=True` (the default) to apply the Matsushima-Shimobaba
   (2009) anti-aliasing mask.  Disable it only when you know your field's
   support is well inside the grid.

The ASM is **exact within scalar diffraction theory** — there is
no paraxial approximation, no Fresnel approximation, no
small-angle assumption.  It works equally well for a 0.1° tilt and
a 60° marginal ray.  The only fundamental limit is grid sampling
(Nyquist).

## 5. Real lenses: phase screens vs. ray-traced phase

Three flavours of real-lens application live in `lumenairy.lenses`:

### `apply_real_lens` — multi-surface phase screens + in-glass ASM

Each refracting surface is modelled as a thin phase screen with
sag-dependent OPD:

$$\Delta \phi(x, y) = (n_2 - n_1)   \frac{2 \pi}{\lambda}   \mathrm{sag}(x, y)$$

(or the slant-corrected $n_2 \, \mathrm{sag}/\cos\theta_t - n_1 \, \mathrm{sag}/\cos\theta_i$ if `slant_correction=True`).
Between successive surfaces the field propagates through the glass
with ASM at the **glass index** wavelength `λ/n`.

This is fast and matches geometric ray-trace OPD to better than
a few millilengths-of-wave for paraxial systems (the in-glass ASM
captures most of the obliquity physics that the paraxial sag
formula misses).

### `apply_real_lens_traced` — per-pixel ray-launched OPD

For each output pixel, a chief ray is launched, traced through every
surface in the prescription, and the geometric OPD is returned to
the wave path.  Slower, but accurate for highly aberrated systems
(short-focal aspheres, off-axis decenters, large field angles)
where `apply_real_lens`'s phase-screen model breaks down.  Use
`ray_subsample` to trade speed against detail (8 is a good default).

### `apply_real_lens_maslov` — caustic-safe + differentiable

Uses Maslov's method (Chebyshev expansion in mixed
position/momentum space).  The two reasons to reach for Maslov:

1. **Caustic-safe.**  Keeps the phase well-defined through
   caustics where straight ray-OPD would give a multivalued or
   singular phase.
2. **Differentiable end-to-end via JAX.**  The Chebyshev fit is
   a smooth function of the prescription parameters, so the
   companion `apply_real_lens_maslov_jax` is the path of choice
   inside an autodiff design-optimisation loop.  Neither
   `apply_real_lens` nor `apply_real_lens_traced` are
   differentiable through the prescription (the latter uses
   Newton inversion).

See Physics VII §3 and the [[Phase-Space Asymptotic Propagator]]
page for the full picture.

## 6. Glass dispersion

Refractive indices come from the
[refractiveindex.info](https://refractiveindex.info) database,
wrapped by `lumenairy.glass.get_glass_index(name, wavelength)`.

```python
import lumenairy as lm
n_bk7 = lm.get_glass_index('N-BK7', wavelength=1550e-9)
n_bk7_complex = lm.get_glass_index_complex('Si', wavelength=1550e-9)
```

The full registry is `lm.GLASS_REGISTRY` — a dict of `name -> entry`
where each entry knows the valid wavelength range and the dispersion
formula coefficients.  Out-of-range wavelengths raise rather than
silently extrapolating.

## 7. Polarization

Scalar fields are `complex ndarray` of shape `(Ny, Nx)`.  Vector
fields use the `JonesField` container in `lumenairy.polarization`,
which carries an `Ex` and an `Ey` complex array plus the same grid
metadata.  Scalar functions accept Jones fields when they make
sense (propagation, lenses, apertures); polarization-changing
optics live in their own functions (`apply_polarizer`,
`apply_waveplate`, `apply_jones_matrix`, …).

The Stokes parameters use the ordering
`(S0, S1, S2, S3) = (I, Q, U, V)`.  Under the library's
$e^{-i\omega t}$ time-harmonic convention with RHC Jones vector
$(1, +i)/\sqrt{2}$, the consistent Stokes-V definition is

$$S_3 = V = -2 \, \mathrm{Im}\langle E_x E_y^* \rangle,$$

which gives $V > 0$ for RHC.

### Cross-convention table

Different communities pair the time-harmonic, RHCP Jones vector,
and Stokes-V definitions differently.  All three rows below
describe the *same* physical handedness — they just label the
basis vectors and the Stokes coefficient with opposite signs.
Pick a row, stay on it, and use this table when interoperating
with data from another tool.

| | Time convention | RHCP Jones | Stokes $V$ | $V > 0$ means |
|---|---|---|---|---|
| **LumenAiry** | $e^{-i\omega t}$ | $(1, +i)/\sqrt{2}$ | $-2\,\mathrm{Im}\langle E_x E_y^*\rangle$ | RHCP |
| **Born & Wolf, Hecht** (physics optics) | $e^{-i\omega t}$ | $(1, -i)/\sqrt{2}$ | $+2\,\mathrm{Im}\langle E_x E_y^*\rangle$ | RHCP |
| **IEEE / antennas / RF** | $e^{+j\omega t}$ | $(1, -j)/\sqrt{2}$ | $+2\,\mathrm{Im}\langle E_x E_y^*\rangle$ | RHCP |
| **POPPy, HCIPy, prysm** | $e^{-i\omega t}$ | $(1, -i)/\sqrt{2}$ | $+2\,\mathrm{Im}\langle E_x E_y^*\rangle$ | RHCP |
| **Zemax** | $e^{-i\omega t}$ | $(1, +i)/\sqrt{2}$ | $-2\,\mathrm{Im}\langle E_x E_y^*\rangle$ | RHCP |

LumenAiry's row matches Zemax (the "source-frame" optical-design
convention); the other three optical libraries plus IEEE use the
"opposite-handedness Jones label" convention.  This is a labelling
choice, not a physics disagreement — but the labels propagate
into every downstream Stokes plot.

**Translation rule.**  To import data following any of the
non-LumenAiry rows above, conjugate the Jones vector
($E_y \to -E_y$), or equivalently flip Stokes $V \to -V$.  After
the flip the field is in LumenAiry's row and feeds into the
library's polarization routines correctly.  Re-flip on export if
the downstream tool expects its own convention back.

Also note: Sections [1 Sign Conventions](#1-sign-and-time-harmonic-convention)
and [Physics-IX §1](Physics-IX-Polarization-and-Vector#sign-conventions)
repeat this point in narrative form — this table is the canonical
reference; downstream chapters link here.

## 8. What is *not* assumed

- **No paraxial approximation** unless you explicitly call a paraxial
  function (`apply_thin_lens` with `lens_model='paraxial'`,
  `system_abcd`, etc.).
- **No small-tilt approximation** in propagation.  ASM handles
  arbitrary plane-wave content within the Nyquist limit.
- **No 1-of-`N//2` factor weirdness.**  Grids are FFT-shifted such
  that physical `x = 0` lives at array index `N//2` (consistent with
  how every lab plot of an aperture or PSF is displayed).
