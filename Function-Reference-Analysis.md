# Function Reference — Analysis

The `lumenairy.analysis` module is the metrology toolkit.  Think of
it as the bench of test instruments you point at a field *after* the
optics have done their work: it tells you how good the beam is
(beam-quality metrics, Strehl, `M2`), how sharp the system is
(PSF / MTF / OTF, resolution), what the wavefront is doing (OPD
extraction, Zernike decomposition, image-plane WFE), and how the
design behaves under realistic conditions (through-focus,
tolerancing, partial coherence, ghosts, detector response, adaptive
optics).  Almost everything takes a complex field (or a real
intensity map, or a lens prescription) and returns scalars or
1-D / 2-D summaries.

This page is the central index, but the package has grown larger
than one page can comfortably hold.  Several subsystems have their
own dedicated reference pages (linked inline and in
[See also](#see-also)); a handful of functions documented here for
convenience actually *live* in other packages
(Richards–Wolf in `lumenairy.propagators.vector_diffraction`,
thin-grating efficiency in `lumenairy.elements.thin_grating`) and
are flagged where they appear.

> **Module-path note.**  As of **v5.1.0** the implementations live in
> topical submodules — `lumenairy.analysis.beam_stats`,
> `.strehl`, `.psf_mtf_otf`, `.polychromatic`, `.zernike`, and
> `.opd` (plus `.coherence`, `.interferometry`, `.phase_retrieval`,
> `.ghost`, `.detector`, `.through_focus`, `.field`, `.ao`,
> `.coronagraph`, `.image_plane_wfe`, `.aberration`, `.plotting`).
> `lumenairy.analysis.core` is now a **thin back-compat shim** that
> re-exports every historical name, so `from lumenairy.analysis.core
> import *` still resolves exactly as before.  `from
> lumenairy.analysis import *` and the recommended top-level
> `import lumenairy as la; la.compute_psf(...)` form are unaffected.
> (The pre-5.1 `lumenairy.analysis.analysis` doubled-name and the
> 4.7-era `analysis.core` *implementation* module are gone — only
> the shim remains.)

## Quick chooser

| You want… | Use |
|---|---|
| Beam centroid `(x̄, ȳ)` | [`beam_centroid`](#beam_centroid) |
| Beam diameter (D4σ, ISO standard) | [`beam_d4sigma`](#beam_d4sigma) |
| Beam diameter at a 1/e² / FWHM / D4σ threshold | [`beam_diameter`](#beam_diameter) |
| Beam-quality factor `M²` from a single plane | [`M2`](#m2) |
| Total power or power in a region | [`beam_power`](#beam_power) |
| Encircled-energy curve / radius / polychromatic | [`encircled_energy_curve`](#encircled-energy-and-coupling), [`encircled_energy_radius`](#encircled-energy-and-coupling), [`ee_polychromatic`](#encircled-energy-and-coupling) |
| Cumulative power within concentric radii | [`radial_power_bands`](#radial_power_bands) |
| Fibre / mode coupling efficiency (scalar / vector) | [`coupling_efficiency`](#encircled-energy-and-coupling), [`coupling_efficiency_vector`](#encircled-energy-and-coupling) |
| Strehl ratio vs. an ideal reference | [`strehl_ratio`](#strehl_ratio) |
| Strehl from RMS-WFE / from a pupil / vector | [`strehl_marechal`](#strehl_marechal), [`strehl_phase_integral`](#strehl_phase_integral), [`strehl_vector`](#strehl_vector) |
| Polychromatic Strehl over a wavelength list | [`polychromatic_strehl`](#polychromatic_strehl) |
| Integrated polychromatic PSF on a common image plane | [`polychromatic_psf`](#polychromatic_psf) |
| PSF from a pupil field | [`compute_psf`](#compute_psf) |
| OTF / MTF from a PSF | [`compute_otf`](#compute_otf--compute_mtf), [`compute_mtf`](#compute_otf--compute_mtf), [`mtf_radial`](#mtf_radial) |
| MTF cut-off frequency | [`mtf_cutoff`](#resolution-and-mtf-cut-off) |
| Rayleigh / Sparrow / FWHM resolution, depth of focus | [`rayleigh_resolution`](#resolution-and-mtf-cut-off), [`sparrow_resolution`](#resolution-and-mtf-cut-off), [`fwhm_resolution`](#resolution-and-mtf-cut-off), [`depth_of_focus`](#resolution-and-mtf-cut-off) |
| Verify your grid is large enough | [`check_sampling_conditions`](#check_sampling_conditions) |
| Verify OPD extraction won't alias | [`check_opd_sampling`](#check_opd_sampling) |
| 1-D / 2-D OPD from a complex field | [`wave_opd_1d`](#wave_opd_1d), [`wave_opd_2d`](#wave_opd_2d) |
| OPD peak-valley and RMS | [`opd_pv_rms`](#opd_pv_rms) |
| Subtract low-order modes from an OPD | [`remove_wavefront_modes`](#remove_wavefront_modes), [`remove_low_order_aberrations`](#remove_low_order_aberrations) |
| Image-plane reference-sphere wavefront error from a prescription | [`eval_image_plane_wfe`](#eval_image_plane_wfe) |
| WFE across a grid of field points | [`field_grid_wfe`](#image-plane-wfe-helpers) |
| Pre-built pupil sample grids (Zemax / OPDPy match) | [`zemax_pupil_grid`](#image-plane-wfe-helpers), [`chebyshev_pupil_grid`](#image-plane-wfe-helpers) |
| One-shot Seidel + LG aberration tensor summary | [`aberration_summary`](#aberration_summary), [`format_aberration_summary`](#format_aberration_summary) |
| Locate caustic / focal crossings + Maslov index | [`caustic_diagnostic`](#caustic_diagnostic), [`plot_caustic_diagnostic`](#plot_caustic_diagnostic) |
| Decompose / reconstruct OPD onto Zernikes | [`zernike_decompose`](#zernike_decompose), [`zernike_reconstruct`](#zernike_reconstruct) |
| Evaluate one Zernike polynomial | [`zernike_polynomial`](#zernike_polynomial) |
| Build a Zernike design matrix | [`zernike_basis_matrix`](#zernike_basis_matrix) |
| Astigmatism magnitude + angle from Zernikes | [`astigmatism_mag_angle`](#zernike-helpers) |
| Convert OSA `j` ↔ `(n, m)` Zernike indices | [`zernike_index_to_nm`](#zernike_index_to_nm-zernike_nm_to_index), [`zernike_nm_to_index`](#zernike_index_to_nm-zernike_nm_to_index) |
| Chromatic focal shift across wavelengths | [`chromatic_focal_shift`](#chromatic_focal_shift) |
| Rigorous grating efficiency (RCWA / PMM) | [[Function-Reference-RCWA]], [[Function-Reference-PMM]] |
| Through-focus scan / best focus / tolerancing | [[Function-Reference-Through-Focus]] |
| Field-resolved distortion / illumination / spot vs field | [[Guide-Field-Resolved-Analyses]] |
| Detector response / Shack–Hartmann WFS | [`apply_detector`](#detector-and-wavefront-sensing), [`shack_hartmann`](#detector-and-wavefront-sensing) |
| Adaptive-optics closed loop / deformable mirror | [[Function-Reference-Adaptive-Optics]] |
| Coronagraph contrast curve | [[Function-Reference-Coronagraphs]] |

---

## Beam-quality metrics

### `beam_centroid`

```python
beam_centroid(E, dx, dy=None) -> (xc, yc)
```

Intensity-weighted centroid `(xc, yc)` in metres, measured from
the grid origin.  Useful for tracking pointing drift through a
chain of optics.

### `beam_d4sigma`

```python
beam_d4sigma(E, dx, dy=None) -> (Dx, Dy)
```

ISO-standard second-moment widths along each axis,
`D = 4σ` where `σ` is the intensity-weighted standard deviation.
Returns a tuple `(Dx, Dy)` in metres.  For Gaussian beams
`D4σ = 2 w₀`; for non-Gaussian beams it is the right thing to
report and the metric used by ISO 11146.

### `beam_power`

```python
beam_power(E, dx, dy=None, region=None) -> float
```

Integrated `|E|²` × pixel area.  When `region` is given as a
boolean mask of the same shape, returns the power inside that
mask only — i.e. power-in-bucket.

### `radial_power_bands`

```python
radial_power_bands(E, dx, radii, dy=None, center=None) -> ndarray
```

Cumulative integrated power within concentric circles of the
given radii.  `radii` is a sequence of metres; `center` defaults
to the beam centroid.  The standard tool for "power within X
microns of focus".

### `beam_diameter`

```python
beam_diameter(E, dx, *, dy=None, threshold='1/e^2',
              centroid=None) -> float
```

Beam diameter [m] at a chosen intensity threshold, found by
radially averaging the intensity about the centroid and
interpolating the first crossing below `threshold * peak`.
`threshold` accepts a numeric fraction in `(0, 1]` or one of the
named conventions `'1/e^2'` (default; gives the classical `2 w₀`),
`'1/e'`, `'FWHM'`, or `'D4sigma'` (which forwards to
[`beam_d4sigma`](#beam_d4sigma) and returns the geometric-mean
second-moment diameter).

> **Which width should I report?**  `beam_d4sigma` is the
> *moment-based* width (the whole intensity distribution votes,
> weighted by `r²`) and is what ISO 11146 wants for laser specs;
> `beam_diameter` is the *level-crossing* width (where does the
> profile fall to 1/e² of peak), which is what you read off an
> oscilloscope-style line cut.  For a clean Gaussian they agree;
> for a beam with wings or a flat top they diverge, and the level
> crossing is the more intuitive "how wide is the bright core."

### `M2`

```python
M2(E, dx, wavelength, dy=None) -> (M2_x, M2_y)
```

ISO 11146 beam-quality factor `M²` along each axis, from a
**single** plane.  The second-moment definition is

$$M^2 = 2\sqrt{\sigma_x^2 \sigma_{k_x}^2 - \sigma_{x,k_x}^2},$$

where $\sigma_x$ is the real-space intensity-weighted width,
$\sigma_{k_x}$ the angular-spectrum width, and $\sigma_{x,k_x}$
the **Wigner cross-correlation** that encodes phase curvature.
That cross-term is the trick that lets a single plane (any `z`)
recover the propagation invariant — no lab-style through-focus
sweep needed, because the curvature tells the formula how far the
beam is from its waist.  Returns `(M2_x, M2_y)`, both `≥ 1` for any
physical field (a small `~1e-3` round-off floor can dip just below
1; clamp if you need strict physicality).

> **What `M²` physically means.**  It is "how many times bigger
> this beam is than a perfect Gaussian of the same wavelength."
> `M² = 1` is a flawless `TEM₀₀` Gaussian — the diffraction-limited
> floor that focuses to the tightest possible spot and diverges the
> slowest.  `M² = 2` means the beam focuses to a spot **twice** as
> large and diverges **twice** as fast as that ideal; multi-mode
> fibres, super-Gaussians, and aberrated beams all push `M²` up.
> When you want one number for "how usable is this beam," this is it.

---

## Strehl and reference-based metrics

### `strehl_ratio`

```python
strehl_ratio(E, E_ref, dx, dy=None) -> float
```

Strehl ratio of `E` relative to a reference field `E_ref` (the
diffraction-limited result at the same plane).  Computed as

$$S = \frac{\max\lvert E\rvert^2}{\max\lvert E_\text{ref}\rvert^2}$$

after both fields have been normalised to **equal total power** —
i.e. it is the ratio of the two *peak* intensities taken over the
whole grid, not the value at any particular centroid pixel.  The
power normalisation is what makes the number a measure of wavefront
quality (how much energy stays in the core) rather than of
throughput.  `dy` (added in v4.13.2) gives the correct pixel area
for anamorphic / non-square grids; omit it on a square grid and the
result is bit-for-bit identical to the pre-4.13.2 form.

> **Reach for this** when you only have focal-plane fields (yours
> and a diffraction-limited reference).  If you instead have the
> *pupil* field in hand, [`strehl_phase_integral`](#strehl_phase_integral)
> is the bias-free choice (it needs no peak search).

### `strehl_marechal`

```python
strehl_marechal(rms_waves) -> float
```

Closed-form Mahajan / extended-Maréchal Strehl

$$S = \exp\bigl(-(2\pi \sigma)^2\bigr)$$

from a single OPD-RMS number, where **`σ` is the RMS wavefront
error in *waves* (not radians)** — the `2π` is exactly the factor
that converts waves to radians, so do not double-count it.  Cheap
quick-look; degrades past the Maréchal regime (`σ ≳ 0.2` waves)
where the true Strehl plateaus near the speckle floor while this
formula keeps dropping toward zero — see Physics VI §4 for the
bracket-of-validity table.

### `strehl_phase_integral`

```python
strehl_phase_integral(pupil_complex) -> float
```

Born & Wolf 9.1.10 phase-integral Strehl

$$S = \left\lvert\frac{\langle A e^{i\varphi}\rangle}{\langle A\rangle}\right\rvert^2$$

evaluated directly on the complex pupil (`A = |pupil|`,
`φ = arg(pupil)`).  Exact for the on-axis peak in the
small-aberration / unstructured-amplitude regime, and the
recommended bias-free Strehl whenever you already have the
pupil-plane complex field in hand.  Use over `strehl_ratio` when
peak-finding bias matters (strong coma, off-axis fields).

> **The physical picture.**  The Strehl ratio is literally "how
> much of the wavefront still adds up *in phase* at the focal
> point."  Each patch of the pupil contributes a little complex
> phasor $A e^{i\varphi}$; the focal-point amplitude is their sum.
> If every patch arrives in phase (a flat wavefront, all `φ` equal)
> the phasors line up and add coherently, giving `S = 1`.
> Aberrations tilt some phasors out of phase so they partially
> cancel, shrinking the sum and dropping the on-axis peak.  The
> ratio above is exactly that coherent sum normalised by the
> in-phase ideal — no PSF, no peak search required.

### `strehl_vector`

```python
strehl_vector(Ex, Ey, Ez=None, *, reference) -> float
```

Polarisation-aware Strehl for vector (multi-component) focal
fields.  It is the peak-intensity ratio of the **total** vector
intensity $\lvert E_x\rvert^2 + \lvert E_y\rvert^2 + \lvert E_z\rvert^2$
against an explicit `reference` field, after normalising both to
equal total power; it reduces exactly to [`strehl_ratio`](#strehl_ratio)
when `Ey = Ez = 0`.  `reference` is a required keyword giving
`(Ex_ref, Ey_ref)` or `(Ex_ref, Ey_ref, Ez_ref)`.  Reach for it
after a high-NA [`richards_wolf_focus`](#vector--richardswolf-focusing)
where the focal `E_z` content is non-negligible and a scalar
Strehl would miss the depolarised energy.

### `polychromatic_strehl`

```python
polychromatic_strehl(prescription, wavelengths, weights,
                     N, dx, E_in=None)
    -> (strehl_poly, strehls, z_bests)
```

Spectrally-weighted Strehl ratio across a list of wavelengths.
`weights` are the spectral-density weights (e.g. AM1.5, LED
emission curve, or a flat sum); they are renormalised to
unit sum internally.  If `E_in` is None a unit plane wave is
used.

Returns a **3-tuple**: `strehl_poly` (the weighted-average Strehl,
float), `strehls` (the per-wavelength Strehl array), and `z_bests`
(the per-wavelength best-focus positions [m]).  Each wavelength is
evaluated at *its own* best focus, so this is the clean
"diffraction-limit at each colour" metric — contrast with
[`polychromatic_psf`](#polychromatic_psf), which holds one fixed
image plane and therefore folds in chromatic defocus.

### `polychromatic_psf`

```python
polychromatic_psf(prescription, wavelengths, weights, N, dx, *,
                   E_in=None, image_distance=None,
                   normalize='power', bandlimit=True,
                   return_components=False) -> (psf, dx_psf, info)
```

Accumulates a polychromatic PSF on a common image-plane grid.
Companion to [`polychromatic_strehl`](#polychromatic_strehl) (which
returns Strehl numbers — a weighted-average scalar plus the
per-wavelength arrays); this routine instead returns the full
integrated intensity map at the detector.

For each wavelength, propagates the pupil-plane field through the
prescription via `apply_real_lens`, then through free space to a
common image plane via ASM, and accumulates the per-wavelength
intensities weighted by `weights`.  All wavelengths share the
same image plane (no per-wavelength best-focus shift), so the
returned PSF includes chromatic-defocus broadening — the realistic
"what does a broadband detector see" picture.

| Parameter | Description |
|---|---|
| `prescription` | LumenAiry lens prescription. |
| `wavelengths` | Vacuum wavelengths [m].  Typically 3-10 samples bracketing the band. |
| `weights` | Per-wavelength spectral weights (renormalised to sum 1). |
| `N`, `dx` | Pupil-plane grid (input field is `N × N` on pitch `dx`). |
| `E_in` | Optional pupil-plane input field; defaults to a unit plane wave. |
| `image_distance` | Image-plane distance from the exit surface [m].  Defaults to the paraxial back focal length at the spectral centroid `Σ w·λ`. |
| `normalize` | `'power'` (integral = 1, default) / `'peak'` (max = 1) / `'none'` (raw weighted sum). |
| `bandlimit` | Forwarded to the internal ASM steps. |
| `return_components` | If True, the per-wavelength stack lands under `info['per_wavelength_psf']`. |

Returns `(psf, dx_psf, info)` where `dx_psf == dx` (ASM preserves
the grid) and `info` carries diagnostic metrics: spectral centroid,
per-wavelength peak intensities and Strehl, accumulated-PSF
centroid `(x, y)`, and D4-σ widths `(Dx, Dy)`.

```python
import lumenairy as la
import numpy as np

p = la.thorlabs_lens('AC254-100-C')
wvs = np.linspace(1.20e-6, 1.55e-6, 7)
weights = np.exp(-((wvs - 1.31e-6) / 1e-7) ** 2)   # gaussian band
psf, dx_psf, info = la.polychromatic_psf(
    p, wvs, weights, N=512, dx=8e-6, normalize='power')
print(f'centroid wavelength: {info["centroid_wavelength"]*1e9:.1f} nm')
print(f'image distance:      {info["image_distance"]*1e3:.3f} mm')
print(f'D4-sigma:            {info["d4sigma"][0]*1e6:.1f} um')

# Polychromatic OTF / MTF from the integrated PSF:
otf_poly = la.compute_otf(psf)
mtf_poly = np.abs(otf_poly)
```

> **When to use which.**  `polychromatic_strehl` reports each
> wavelength's *own* best-focus Strehl and combines them — a clean
> diffraction-limit metric.  `polychromatic_psf` instead samples a
> single fixed image plane across all wavelengths, so the
> chromatic-defocus contribution shows up in the returned PSF
> (and its D4-σ, encircled-energy, MTF, etc.).  Use the first for
> "how well does this lens focus light at each colour"; use the
> second for "what does my broadband detector record."

### `chromatic_focal_shift`

```python
chromatic_focal_shift(prescription, wavelengths)
    -> (efls, bfls, shift)
```

Paraxial focal lengths at each wavelength.  Returns a **3-tuple**:
`efls` (effective focal length array), `bfls` (back focal length
array), and `shift` — the peak-to-valley of the BFL across the
band, i.e. the scalar **axial colour** of the design.  Plot `bfls`
vs wavelength to see the focus walk; report `shift` as the
one-number longitudinal-chromatic-aberration spec.

---

## PSF / OTF / MTF

### `compute_psf`

```python
compute_psf(pupil, wavelength, f, dx_pupil, N_psf=None,
            oversample=1, normalize='power') -> (psf, dx_psf)
```

Free-space-Fourier PSF from a pupil-plane complex field.

- **`pupil`** *(complex 2-D ndarray)* — the pupil function (any
  field at the exit pupil; amplitude ramps and phase aberrations
  are both allowed).
- **`f`** *(float, m)* — back focal length (PSF-plane distance).
- **`dx_pupil`** *(float, m)* — pupil-plane pitch.
- **`N_psf`** *(int, optional)* — output PSF grid size.  Defaults
  to the pupil's `N` × `oversample`.
- **`oversample`** *(int)* — zero-pad factor before the FFT.  4–8
  is typical for diffraction-limited PSFs.
- **`normalize`** — `'power'` (sum to 1), `'peak'` (max = 1), or
  `'none'`.

Returns `(psf, dx_psf)` where `dx_psf = λ f / (oversample·N·dx_pupil)`.

### `compute_otf` / `compute_mtf`

```python
compute_otf(psf) -> ndarray (complex)
compute_mtf(psf) -> ndarray (real)
```

`compute_otf` returns the centred 2-D Fourier transform of the
PSF (the optical transfer function); `compute_mtf` returns its
modulus.  Both inputs are intensity (real, non-negative); pass
`np.abs(E)**2` if you have a complex field.

### `mtf_radial`

```python
mtf_radial(mtf, dx_psf, wavelength, f) -> (frequencies, mtf_radial)
```

Azimuthally-averaged radial MTF profile.  Frequencies are returned
in **cycles per metre** at the image plane (multiply by `λ f` to
convert to spatial-frequency units in the pupil).

---

## Resolution and MTF cut-off

These helpers measure the textbook resolution limits *from a
computed PSF or MTF profile* (not from a closed-form `λ`/`NA`
plug-in), so they reflect the real, possibly-aberrated spot.

### `rayleigh_resolution`, `sparrow_resolution`, `fwhm_resolution`

```python
rayleigh_resolution(psf, dx, wavelength, *, axis='radial', dy=None) -> float
sparrow_resolution(psf, dx, *, axis='radial', dy=None)             -> float
fwhm_resolution(psf, dx, *, axis='radial', dy=None)               -> float
```

The three classic two-point-resolution criteria, returned as the
minimum resolvable separation [m], measured along `axis` of the
supplied `psf`.  Physically they answer the same question — "how
close can two point sources be before they blur into one" — but draw
the line at different contrast dips: **Rayleigh** (the conservative
one) puts the second peak on the first zero of the first Airy disk,
so it reads off the PSF's first dark ring; **Sparrow** is the
tighter limit where the dip between the two peaks just vanishes;
**FWHM** uses the half-width of a single PSF as a rule-of-thumb,
handy when the first zero is poorly defined (Gaussian / heavily
aberrated PSFs).  Pick the criterion your spec or reviewer expects.

### `depth_of_focus`

```python
depth_of_focus(wavelength, f_number, *, formula='rayleigh') -> float
```

One-sided depth of focus [m] for a diffraction-limited system — how
far you can move the detector before the spot visibly degrades.
`formula` selects the `'rayleigh'` or an alternative convention.

### `mtf_cutoff`

```python
mtf_cutoff(mtf_profile, freq, *, threshold=0.5) -> float
```

The spatial frequency [cycles/m] at which a 1-D `mtf_profile`
(sampled at frequencies `freq`) first drops below `threshold`,
linearly interpolated across the bracketing samples.  The default
`0.5` is the "useful cut-off" most lens spec sheets quote — the
frequency where contrast has fallen to half.  Feed it a radial MTF
from [`mtf_radial`](#mtf_radial).

---

## Encircled energy and coupling

### `encircled_energy_curve`, `encircled_energy_radius`, `ee_polychromatic`

```python
encircled_energy_curve(E, dx, *, dy=None, radii=None,
                       centroid=None, n_radii=64) -> (radii, ee)
encircled_energy_radius(E, dx, *, dy=None, threshold=0.84,
                        centroid=None) -> float
ee_polychromatic(prescription, wavelengths, weights, radii, *, ...)
    -> (ee, dx_out)
```

Encircled energy describes how the captured power grows as you open
up a circular bucket around the PSF core.  `encircled_energy_curve`
returns `(radii, ee)` where `ee[i]` is the power fraction inside a
circle of radius `radii[i]`; `encircled_energy_radius` inverts it to
"what radius captures `threshold` (default **84 %**, the canonical
spec-sheet figure ≈ Airy first dark ring) of the power";
`ee_polychromatic` builds the same across a spectral band via
[`polychromatic_psf`](#polychromatic_psf).  This is the natural
detector-pixel / pinhole / fibre-core sizing metric — it answers
"how big does my bucket need to be to catch most of the light."

### `coupling_efficiency`, `coupling_efficiency_vector`

```python
coupling_efficiency(E, mode, dx, dy=None) -> float
coupling_efficiency_vector(Ex, Ey, Ez=None, *, mode_Ex, mode_Ey,
                           mode_Ez=None, dx, dy=None) -> float
```

Overlap-integral power coupling between a field `E` and a target
`mode` (e.g. a single-mode-fibre Gaussian).  Physically it is the
fraction of the incident power that lands in the wanted mode — the
normalised modulus-squared of the field–mode overlap integral.  The
`_vector` form generalises the overlap to polarised (Jones / vector)
fields; you give the target mode component-wise as `mode_Ex`,
`mode_Ey` (and optional `mode_Ez`) and the grid pitch `dx` as
keyword arguments.  Use it to predict fibre-coupling or cavity
mode-matching loss directly from a simulated field.

---

## Sampling guards

### `check_sampling_conditions`

```python
check_sampling_conditions(N, dx, z, wavelength, feature_size=None,
                          NA=None, verbose=True) -> dict
```

Verify that an `N×N` grid with pitch `dx` is adequate for ASM
propagation over distance `z` at the given wavelength.  Returns a
dict with keys `'nyquist_ok'` (bool), `'fresnel_ok'` (bool),
`'d_min'` (the minimum resolvable feature size $2\lambda z / L$ [m]),
and `'recommendations'` (a list of fix-it strings, empty when all
conditions pass).  Print a human-readable summary when
`verbose=True`.

When you pass `NA`, the Nyquist test is **relaxed** from the strict
$dx < \lambda/2$ (which resolves the full angular spectrum,
evanescents and all) to $dx < \lambda/(2 \text{NA})$ — the looser
bound you actually need to capture only the propagating cone inside
your beam's numerical aperture.  In practice this lets you use a
much coarser, faster grid for a low-NA beam without aliasing.

### `check_opd_sampling`

```python
check_opd_sampling(dx, wavelength, aperture, focal_length,
                   verbose=True) -> dict
```

Verify that the grid is fine enough that OPD extracted from a
converging wave at the given focal length will not alias.  The
critical bound is `dx ≤ λ f / aperture`.  Run before any large
`apply_real_lens_traced` call.

---

## OPD extraction

### `wave_opd_1d`

```python
wave_opd_1d(E, dx, wavelength, axis='x', aperture=None, dy=None,
            focal_length=None, f_ref=None) -> (h, opd)
```

Extract a 1-D OPD profile along the central row (`axis='x'`) or
column (`'y'`) of a complex field.  Returns `(h, opd)` — the
radial coordinate and the unwrapped OPD in metres.

- **`aperture`** — clip the profile to ±aperture/2.
- **`focal_length`** / **`f_ref`** — subtract a reference
  spherical wavefront before unwrapping (essential when the
  field is converging — otherwise unwrap chases the focus phase).

### `wave_opd_2d`

```python
wave_opd_2d(E, dx, wavelength, aperture=None, dy=None,
            f_ref=None, focal_length=None) -> (X, Y, opd_map)
```

Same as `wave_opd_1d`, but returns the full 2-D OPD map over the
pupil as a **3-tuple** `(X, Y, opd_map)`: the two pupil-coordinate
grids [m] and the OPD map [m] (pixels outside `aperture` set to
NaN).  Use the `f_ref` / `focal_length` reference subtraction in
the same way.

### `opd_pv_rms`

```python
opd_pv_rms(opd) -> (pv, rms)
```

Peak-to-valley and RMS of a 1-D or 2-D OPD array, ignoring NaN
pixels.

### `remove_wavefront_modes`

```python
remove_wavefront_modes(x, opd, modes='piston,tilt,defocus',
                       weights=None) -> (opd_residual, coeffs)
```

Least-squares-subtract low-order 1-D wavefront modes from an OPD
profile.  `modes` is a comma-separated subset of `'piston'`,
`'tilt'`, and `'defocus'` (the only three supported); `weights`
optionally biases the fit (e.g. by pupil intensity `|E|²`, so the
split honours where the light actually is — important for
vignetted or annular pupils).

Returns a **2-tuple** `(opd_residual, coeffs)`: the input OPD minus
the fitted modes, and a dict mapping each removed mode name to its
fitted coefficient (piston [m]; tilt [dimensionless slope]; defocus
[1/m], the coefficient of `x²`).  Physically, **piston** is a
constant phase offset (invisible — detectors see only intensity),
**tilt** is a linear ramp (it just shifts the image sideways), and
**defocus** is the quadratic term (it slides the focal plane
axially); removing them isolates the genuinely interesting
higher-order aberration content.  (For 2-D scattered-grid OPDs,
including a 4th-order spherical term, see
[`remove_low_order_aberrations`](#remove_low_order_aberrations).)

---

## Zernike decomposition

LumenAiry uses the **OSA / ANSI Z80.28** convention with the
single-index `j` ordering and unit-RMS normalisation over the
unit disk.

### `zernike_polynomial`

```python
zernike_polynomial(n, m, rho, theta) -> ndarray
```

Evaluate a single Zernike `Z_n^m` on pupil polar coordinates.
`rho` is the normalised radius (`0` at centre, `1` at the rim);
points outside the unit disk are returned as zeros.

### `zernike_basis_matrix`

```python
zernike_basis_matrix(n_modes, X, Y, pupil_radius)
    -> (basis, pupil_mask)
```

Build the OSA-ordered design matrix of the first `n_modes` Zernike
polynomials evaluated on the simulation grid.  Returns a **2-tuple**:
`basis`, shape `(N_pupil, n_modes)` where `N_pupil` is the number of
points inside the pupil (each row a pupil pixel, each column a
mode); and `pupil_mask`, a boolean array the shape of `X` that is
`True` exactly at the pixels that became the rows of `basis`.
Results are LRU-cached on a small grid fingerprint, so treat both
returned arrays as immutable (copy before modifying); call
[`clear_zernike_basis_cache`](#zernike-helpers) to drop the cache.

### `zernike_decompose`

```python
zernike_decompose(opd_map, dx, aperture, n_modes=21, dy=None,
                  return_residual=False, normalization='OSA',
                  weighting=None)
    -> (coeffs, names)                              # default
    -> (coeffs, names, residual, rms_residual)      # return_residual=True
```

Project a 2-D OPD map onto the first `n_modes` Zernikes via a
numerically-stable pivoted-QR least-squares solve.  By default
returns `(coeffs, names)`: the coefficient vector (units of metres,
same as the input OPD — with OSA normalisation, `|coeffs[j]|` is the
RMS wavefront error contributed by mode `j`) and a list of
human-readable mode names (`'Defocus'`, `'Primary spherical'`, …).
With `return_residual=True` it returns four values, adding the 2-D
`residual` map (`opd_map − reconstruction`) and its scalar
`rms_residual`.

`normalization` accepts `{'OSA', 'Noll', 'Standard', 'Fringe'}`.
`'OSA'` (default) and `'Standard'` are orthonormal on the unit disk
and give identical coefficients; `'Noll'` flips the sign on the
sine-like (`m < 0`) modes; `'Fringe'` raises `NotImplementedError`.
`weighting` is an optional per-pixel weight array applied as a
$\sqrt{w}$ row scaling — the canonical weighted-least-squares
transform — useful to down-weight obstructed or ragged pupil edges.
Calling with no `normalization=`/`weighting=` is bit-for-bit
identical to the v5.3.2 output.

### `zernike_reconstruct`

```python
zernike_reconstruct(coeffs, dx, shape, aperture, dy=None) -> ndarray
```

Rebuild an OPD map from a coefficient vector.  `shape` is the
output grid shape `(Ny, Nx)`; pixels outside `aperture` are NaN.

### `zernike_index_to_nm`, `zernike_nm_to_index`

```python
zernike_index_to_nm(j) -> (n, m)
zernike_nm_to_index(n, m) -> j
```

Convert between the OSA single-index `j` and the radial-azimuthal
`(n, m)` form.  Useful when you want to look up the meaning of
coefficient `j = 4` (= `(2, 0)` = defocus).

### Zernike helpers

```python
astigmatism_mag_angle(coeffs) -> (magnitude, theta)
clear_zernike_basis_cache() -> None
```

`astigmatism_mag_angle` takes an OSA-indexed coefficient array (as
returned by [`zernike_decompose`](#zernike_decompose)) and combines
its two primary-astigmatism terms — oblique `Z(2,-2)` at `coeffs[3]`
and vertical `Z(2,2)` at `coeffs[5]` — into a single **magnitude**
and **axis angle** `theta`.  This is the physically meaningful "how
much astigmatism and along what axis," exactly the form an optometry
prescription or a power-vector analysis wants, instead of two
abstract coefficients.  `clear_zernike_basis_cache` drops the
LRU design-matrix cache shared by
[`zernike_basis_matrix`](#zernike_basis_matrix) and
[`zernike_decompose`](#zernike_decompose); call it after mutating a
grid array in place.

---

## Image-plane wavefront error

The image-plane reference-sphere OPD is the textbook
"Zernike / Strehl-ready" wavefront-error convention used by
Zemax / Code V / OSLO.  It's the natural complement to
[`apply_real_lens_traced`](Function-Reference-Lenses#apply_real_lens_traced),
which returns the **lens-exit** OPL (the right input for
downstream ASM / Fresnel propagation).

### `eval_image_plane_wfe`

```python
eval_image_plane_wfe(
    prescription: dict,
    wavelength: float,
    field: tuple = (0.0, 0.0),
    n_pupil: int = 31,
    img_d_m: float | None = None,
    image_plane: str = 'paraxial',
    sphere_tangent: str = 'vertex',
    field_max_m: float | None = None,
    pupil_grid: tuple[ndarray, ndarray] | None = None,
) -> ImagePlaneWFE
```

> **Cross-library default-difference foot-gun.**  The default
> `sphere_tangent='vertex'` (radius = `img_d_m`, tangent at the
> last-surface vertex) is **not** the convention Zemax,
> rayoptics, or Optiland use — those default to exit-pupil
> tangency (radius = `img_d_m - xp_z`).  The per-ray OPD is
> mathematically the same (the chief sits on every concentric
> sphere with zero OPD), but the *reported* numbers — and any
> diagnostic plot of the reference-sphere position — differ.
> For raw cross-library OPD agreement, pass
> `sphere_tangent='exit_pupil'`.  See the 3.8.2 release notes
> for the per-singlet residual budget caused by this default.

Per-ray image-plane reference-sphere wavefront error.  Traces a
square `n_pupil × n_pupil` pupil grid clipped to the unit disk
from the object plane through the prescription's surfaces,
then solves the exact ray-sphere quadratic to find each ray's
intersection with the reference sphere centered on the chief
image intersect.  The chief ray sits on the sphere by
construction (OPD = 0); marginal rays carry the wavefront error.

**Sign convention:** positive OPD at the marginal edge for an
undercorrected positive singlet (matches rayoptics / Optiland
/ Zemax).  Output unit: **waves of the input wavelength**.

**Image distance default:** for finite-conjugate systems
(prescription has `object_distance > 0`), the image distance
is derived from the Gauss imaging equation
`1/v = 1/EFL - 1/(u + H)` plus the image-side principal-plane
offset H'.  For collimated / virtual-image cases, pass
`img_d_m` explicitly (negative values supported for diverging
singlets — see L5 biconcave in the cross-check repo).

Parameters:

| Param | Type | Description |
|---|---|---|
| `prescription` | `dict` | Lumenairy lens prescription (with `object_distance`, `aperture_diameter`, and a `surfaces` list — see [[Function Reference Prescriptions]]). |
| `wavelength` | `float` | Vacuum wavelength [m]. |
| `field` | `tuple` | Normalised field coordinate `(Hx, Hy)` (off-axis supported; pass `field_max_m` to set the half-field radius in metres corresponding to `\|H\| = 1`). |
| `field_max_m` | `float \| None` | Object-space half-field radius [m] used to convert normalised `field` to a chief-ray slope. |
| `n_pupil` | `int` | Pupil samples per axis (square grid clipped to disk). |
| `img_d_m` | `float \| None` | Override image distance from last surface [m]. |
| `image_plane` | `str` | Which longitudinal image-plane convention to evaluate WFE at.  Default `'paraxial'` — matches Zemax `WavefrontMap` / rayoptics `foc=0` / Optiland default.  Alternatives: `'best_rms'` (closed-form shift to minimise RMS; matches lab-aligned "best focus"); `'best_pv'` (1-D numerical search to minimise PV). |
| `sphere_tangent` | `str` | Where on the chief ray the reference sphere is tangent.  Default `'vertex'` (tangent at last lens vertex; radius = `img_d_m`).  `'exit_pupil'` tangents at the exit pupil instead (radius = `img_d_m - xp_z`); this matches the convention rayoptics, Optiland, and Zemax use internally.  Mathematically a no-op for the WFE itself (chief sits on every concentric sphere with zero OPD), but the reported `r_sphere_m` then matches what other tools report. |
| `pupil_grid` | `(px, py) \| None` | Optional pre-built **flat** pupil-sample arrays in normalised coords (e.g. from [`zemax_pupil_grid`](#image-plane-wfe-helpers) or [`chebyshev_pupil_grid`](#image-plane-wfe-helpers)).  When supplied, these exact samples are traced instead of the internal `n_pupil × n_pupil` square grid — the key to a zero-interpolation per-ray cross-check against Zemax / OPDPy. |

> **Picture the reference sphere.**  Imagine a *perfect* spherical
> wavefront converging exactly onto the image point.  The wavefront
> error is just the gap — in waves — between the real, aberrated
> wavefront and that ideal sphere, measured along each ray.  The
> chief ray defines the sphere's centre, so it sits on the sphere
> with zero error *by construction*; the marginal (edge) rays are
> where the aberration shows up.  This is also why the
> `vertex`-vs-`exit_pupil` choice is only a reporting convention:
> you are merely sliding where the sphere touches the chief ray, not
> changing the physical gap between wavefront and sphere.

Returns: [`ImagePlaneWFE`](#imageplanewfe).

#### Image-plane convention

| `image_plane` | When to use |
|---|---|
| `'paraxial'` (default) | Validating against Zemax/rayoptics/Optiland with their defaults (which is what publications typically use).  Feeding a downstream ASM at a specific known plane.  Reporting "what is the Seidel third-order content of this design at its paraxial image." |
| `'best_rms'` | Reporting Strehl ratio / diffraction-limited f-number / "real lab" MTF — anywhere the lens will actually be deployed at its best-focus position.  Closed-form (no iteration): fits defocus to the paraxial-focus WFE, derives the longitudinal shift, re-evaluates. |
| `'best_pv'` | Niche; minimises peak-to-valley instead of RMS.  Useful for tolerancing against PV-defined specs (e.g., interferometer surface specs).  Uses `scipy.optimize.minimize_scalar` (Brent's method) with a 21-point coarse-scan fallback. |

```python
# Validate against Zemax / rayoptics with their defaults:
wfe = la.eval_image_plane_wfe(presc, WL)  # paraxial / vertex

# Report best-focus performance for a real instrument:
wfe = la.eval_image_plane_wfe(presc, WL, image_plane='best_rms')

# Inspect the image-plane shift used:
print(f'Paraxial img_d = {wfe.img_d_m_paraxial*1e3:.3f} mm')
print(f'Best-RMS img_d = {wfe.img_d_m         *1e3:.3f} mm')
print(f'Shift          = {(wfe.img_d_m - wfe.img_d_m_paraxial)*1e6:.1f} um')
```

```python
import lumenairy as la
WL = 587.56e-9
p = la.make_singlet(R1=51.68e-3, R2=float('inf'), d=4.1e-3,
                      glass='N-BK7', aperture=12e-3)
p['object_distance'] = 200e-3
wfe = la.eval_image_plane_wfe(p, wavelength=WL, n_pupil=31)
print(f'PV={wfe.pv_waves:.4f}, RMS={wfe.rms_waves:.4f}, '
      f'Strehl={wfe.strehl:.4f}')
```

### `ImagePlaneWFE`

Dataclass result of `eval_image_plane_wfe`.

| Attribute | Type | Description |
|---|---|---|
| `px`, `py` | `ndarray` | Per-ray normalised pupil coords in `[-1, 1]`. |
| `opd_w` | `ndarray` | Per-ray RS-OPD in waves of `wavelength_m`. |
| `alive` | `ndarray[bool]` | `True` for rays that survived the trace. |
| `chief_idx` | `int` | Index of the chief ray (OPD = 0 by construction). |
| `img_d_m` | `float` | Chief image distance from the last lens vertex [m].  Equals `img_d_m_paraxial` for `image_plane='paraxial'`; shifted for `'best_rms'`/`'best_pv'`. |
| `wavelength_m`, `aperture_m` | `float` | Echo of the inputs. |
| `image_plane` | `str` | Which focus convention produced `img_d_m`. |
| `sphere_tangent` | `str` | Which point on the chief ray the reference sphere is tangent to. |
| `r_sphere_m` | `float` | Signed reference-sphere radius actually used [m]. |
| `img_d_m_paraxial` | `float` | Paraxial image distance before any `best_*` shift; equals `img_d_m` when `image_plane='paraxial'`. |

Properties (computed lazily over `alive` rays):

| Property | Description |
|---|---|
| `pv_waves` | Peak-to-valley OPD [waves]. |
| `rms_waves` | RMS OPD [waves]. |
| `strehl` | Marechal-approximation Strehl ratio `exp(-(2π·RMS)²)`.  Valid only for small aberration (RMS ≪ 1 wave); use [`compute_psf`](#compute_psf) for strongly aberrated systems. |

### `remove_low_order_aberrations`

```python
remove_low_order_aberrations(
    opd_w: ndarray, px: ndarray, py: ndarray,
    include_r4: bool = True,
) -> ndarray
```

Subtract the best-fit low-order content from a scattered OPD
field.  By default fits

$$W(p_x, p_y) = c_0 + c_1 \cdot r^2 + c_2 \cdot p_x + c_3 \cdot p_y + c_4 \cdot r^4, \qquad r^2 = p_x^2 + p_y^2$$

by least squares and returns `opd - fit`.  This removes:

- piston (`c0`)
- x/y tilt (`c2`, `c3`)
- defocus (`c1`) — absorbs any chief-ray / image-plane / sphere-radius convention difference
- 4th-order spherical (`c4`) — dominant content of fast singlets; including it makes the residual a clean comparison metric across systems with very different SA

Pass `include_r4=False` for the classic three-mode removal
(piston + tilt + defocus only).

The residual is the genuinely-higher-order aberration content
(6th-order SA, coma, astigmatism, residuals), which is what
each ray-trace implementation is **actually** computing —
the realistic apples-to-apples cross-library agreement
metric.  See the cross-check methodology in the companion
repo `OPDPy_Lumenairy_Crosscheck/CROSS_CHECK_METHODOLOGY.md`
for why best-fit removal works where naive common-sphere
projection fails.

```python
import lumenairy as la
wfe = la.eval_image_plane_wfe(p, WL, n_pupil=31)
resid = la.remove_low_order_aberrations(wfe.opd_w, wfe.px, wfe.py)
import numpy as np
print(f'Residual RMS = {np.sqrt(np.nanmean(resid**2))*1e3:.3f} mw')
```

### Image-plane WFE helpers

```python
field_grid_wfe(prescription, wavelength, field_max_m,
               n_field=5, n_pupil=21, image_plane='paraxial',
               sphere_tangent='vertex', img_d_m=None) -> dict
zemax_pupil_grid(N=512, clip_to_disk=True)     -> (px, py)
chebyshev_pupil_grid(N=31, clip_to_disk=True)  -> (px, py)
```

`field_grid_wfe` runs [`eval_image_plane_wfe`](#eval_image_plane_wfe)
over an `n_field × n_field` grid of normalised field points and
returns a dict of `(n_field, n_field)` `pv_waves` / `rms_waves` /
`strehl` maps (plus per-field `img_d_m` and the raw
`wfe_per_field` results) — the one call behind the standard "how
does performance vary across the field?" plot.

`zemax_pupil_grid` and `chebyshev_pupil_grid` return flat `(px, py)`
arrays of normalised pupil coordinates to feed
`eval_image_plane_wfe`'s `pupil_grid` kwarg.  The first reproduces
Zemax `WavefrontMap`'s uniform `N × N` Cartesian sampling
(`N` = 32/64/.../1024); the second is a Chebyshev-Gauss-Lobatto grid
whose nodes **cluster at the rim** where aberration gradients are
steepest (the grid OPDPy uses).  Use them when you want a true
per-ray comparison against those tools with **zero**
nearest-neighbour interpolation noise.

---

## Unified aberration summary

A single entry point combining the **geometric** (ray-trace Seidel)
and **wave-asymptotic** (LG mode tensor) views of a prescription.
Useful when you want a one-shot characterisation without keeping
track of which subpackage owns which formalism.

### `aberration_summary`

```python
aberration_summary(
    prescription, wavelength, *,
    source_point=(0.0, 0.0),
    include_lg_tensor=True,
    output_modes=None,
    w_s=50e-6, w_p=0.05,
    fit_kwargs=None,
    differentiable=False,
) -> AberrationSummary
```

Runs the ray trace to extract Seidel coefficients and ABCD-derived
EFL/BFL, then (optionally) builds the canonical polynomial fit and
evaluates the LG aberration tensor at the chief-ray image of
`source_point`.

Parameters:

| Param | Description |
|---|---|
| `prescription` | Standard LumenAiry prescription dict. |
| `wavelength` | Vacuum wavelength [m]. |
| `source_point` | Object-plane field point `(x, y)` [m]; anchors the LG tensor's chief ray.  Ignored when `include_lg_tensor=False`. |
| `include_lg_tensor` | Skip for fast geometric-only summaries. |
| `output_modes` | LG `(p, l)` indices for the tensor.  Default = piston / defocus / spherical / tilts / coma / astigmatism / trefoil. |
| `w_s`, `w_p` | LG basis waists for source / pupil [m]. |
| `fit_kwargs` | Forwarded to [`fit_canonical_polynomials`](Function-Reference-Optimization). |
| `differentiable` | Route the LG-tensor branch through `aberration_tensor_lg00_jax` (JAX, supports `jax.grad`).  Only the `(0,0)`-channel is computed in this mode. |

Returns `AberrationSummary` with attributes:

| Attribute | Description |
|---|---|
| `seidel_total` | `(5,)` array `(S1, S2, S3, S4, S5)` [m]. |
| `seidel_per_surface` | Per-surface Seidel breakdown (or `None` if extraction failed). |
| `efl`, `bfl` | Effective / back focal lengths [m] from the system ABCD. |
| `lg_tensor` | `AberrationTensorResult` (NumPy) at the chief-ray image, or `None`. |
| `fit` | The `CanonicalPolyFit` used for the LG tensor — pass it to `propagate_modal_asymptotic` to skip refitting. |
| `wavelength` | Echo of input. |
| `notes` | Diagnostic strings (which sub-steps were skipped and why). |

```python
import lumenairy as la
p = la.thorlabs_lens('AC254-100-C')
summ = la.aberration_summary(p, wavelength=1.31e-6)
print(la.format_aberration_summary(summ))
```

### `format_aberration_summary`

```python
format_aberration_summary(summary, units='mm') -> str
```

Pretty-print an `AberrationSummary` to a multi-line string.
`units` controls EFL / BFL display (`'m'`, `'mm'`, `'um'`).

---

## Caustic diagnostic

Localises the on-chief-ray caustic crossings of a prescription and
returns the **Maslov index** the asymptotic / Maslov-method
propagators need.  Use this to decide whether the geometric-OPL
approximation in [`apply_real_lens`](Function-Reference-Lenses#apply_real_lens)
/ [`apply_real_lens_traced`](Function-Reference-Lenses#apply_real_lens_traced)
is safe, or whether
[`apply_real_lens_maslov`](Function-Reference-Lenses#apply_real_lens_maslov)
is required.

### `caustic_diagnostic`

```python
caustic_diagnostic(
    prescription, wavelength, *,
    chief_ray=(0.0, 0.0, 0.0, 0.0),
    fan_radius=1e-4,
    n_z_per_gap=32,
    z_after_last_surface=None,
) -> CausticDiagnostic
```

Traces a small fan of rays (chief + 4 marginals offset by
`±fan_radius` in `x` and `y`) through the prescription, samples
the geometric Jacobian `det(d(s_out)/d(s_in))` at `n_z_per_gap`
planes between each pair of surfaces (and over a stretch of
free-space after the last surface), and detects sign flips of
each Jacobian eigenvalue.  Each sign flip is a caustic crossing —
the asymptotic phase picks up `-π/2` per crossing.

> **What the Maslov index physically counts.**  Every time a ray
> bundle passes through a focus — a *caustic*, where neighbouring
> rays cross and the geometric beam area momentarily collapses to a
> line or a point — the wave picks up an extra `-π/2` of phase that
> pure ray-tracing completely misses.  The Maslov index is just the
> running tally of those crossings, so the asymptotic propagator can
> add the lost phase back in.  Concretely: **if `maslov_index > 0`
> between your optic and your evaluation plane, the plain
> geometric-OPL phase from
> [`apply_real_lens`](Function-Reference-Lenses#apply_real_lens) is
> wrong by `index · π/2`**, and you should switch to
> [`apply_real_lens_maslov`](Function-Reference-Lenses#apply_real_lens_maslov)
> to get the correct field past focus.

Returns `CausticDiagnostic`:

| Attribute | Description |
|---|---|
| `z_samples` | `(n_z,)` array of sample positions [m], measured from the first refractive surface. |
| `det_J` | Signed Jacobian determinant at each sample. |
| `caustic_z` | Caustic-crossing z-coordinates [m] (linearly interpolated between samples; deduplicated within one sample step). |
| `maslov_index` | Total eigenvalue sign-flip count from entrance pupil to the last sample plane.  A point caustic (axisymmetric focus) contributes 2; an astigmatic system contributes 1 at each of sagittal / tangential foci. |
| `surface_z` | Surface positions [m], for plot context. |
| `chief_ray_height` | Chief-ray transverse height at each sample [m]. |

```python
import lumenairy as la
p = la.thorlabs_lens('LA1509-C')
diag = la.caustic_diagnostic(p, wavelength=1.31e-6)
print(f"Caustic at z = {diag.caustic_z[0]*1e3:.2f} mm, "
      f"Maslov index = {diag.maslov_index}")
```

### `plot_caustic_diagnostic`

```python
plot_caustic_diagnostic(diag, *, ax=None, title=None) -> (fig, axes)
```

Plot `det(J)` and chief-ray height vs z, with caustic crossings
(red) and surface positions (dotted black) annotated.  Requires
matplotlib.  Returns `(fig, (ax_det, ax_height))`.

---

## Coherence and partial-coherence imaging

`lumenairy.analysis.coherence`.  For building partially-coherent
*source* ensembles (Gaussian-Schell, Van Cittert–Zernike, etc.) to
feed these analyses, see [[Partial-Coherence-Sources]].

### `koehler_image`

```python
koehler_image(object_field, prescription, wavelength, dx,
              condenser_NA=0.1, n_source_points=9,
              focal_length=None) -> ndarray
```

Köhler-illumination partial-coherent imaging.  The second
positional argument is the lens `prescription`; `condenser_NA`
(default `0.1`), `n_source_points`, and `focal_length` are
ordinary positional/keyword parameters (not keyword-only).  Iterates
over an
$n_\mathrm{sp} \times n_\mathrm{sp}$
uniformly-sampled condenser source (cone half-angle set by
`condenser_NA`, with a Lambertian `cos θ` weight) and sums the
intensity contributions to give the partially-coherent image.
Implements the Hopkins isoplanatic Köhler integral: a single
on-axis PSF is reused for every source angle, valid for small
condenser cones on a slow system; see
[[Physics-X-Coherence-and-Polychromatic#2-köhler-illumination-and-partial-coherence]]
for the math.

> **The everyday picture.**  Köhler illumination is the
> microscope-lamp trick: each point of the lamp filament lights the
> *whole* sample, but from a slightly different angle, so the
> filament's own structure is completely washed out and you get
> even, partially-coherent lighting.  Here, each source angle is one
> tilted plane wave through the object, and the incoherent sum over
> the cone is the image.  The "isoplanatic single-PSF reuse" is the
> speed-saving approximation that *every* illumination angle blurs
> the image with the same on-axis PSF — fine for a small condenser
> cone on a slow lens, but it breaks down at high condenser NA where
> the off-axis PSF genuinely differs.

### `extended_source_image`

```python
extended_source_image(object_field, prescription, wavelength, dx,
                       source_angles, source_weights=None,
                       focal_length=None) -> ndarray
```

Generalised version of `koehler_image` for an arbitrary source
*intensity-vs-angle* distribution (not just a circular condenser
cone).  You supply `source_angles` — a list of `(θx, θy)` source
directions in radians — with optional per-direction
`source_weights` (uniform by default).  Each direction contributes
one coherent sub-image (a tilted-plane-wave illumination through
the object); the weighted incoherent sum is the partially-coherent
result.  Use it to model an off-centre or shaped source — an LED
emitter sampled at a handful of angles, an annular / dipole
illuminator, or any custom angular intensity map — by listing the
angles and their relative brightness directly.

### `mutual_coherence`

```python
mutual_coherence(fields, dx) -> Tuple[ndarray, ndarray]
```

Build the $(N_x, N_x)$ mutual-coherence matrix

$$\Gamma(\mathbf{r}_1, \mathbf{r}_2) = \langle E(\mathbf{r}_1) E^\ast(\mathbf{r}_2)\rangle$$

from a list of complex-field realisations, evaluated along the
central row $y = 0$.  Returns
$(\Gamma, x)$.  Restricted to 1-D along the central row for
memory reasons (the full 2-D matrix is
$N_y N_x N_y N_x$ = up to TBs at $N = 512$); see
[[Physics-X-Coherence-and-Polychromatic#1-the-mutual-coherence-function-and-its-propagation]]
for the rationale.

> **What $\Gamma(\mathbf{r}_1,\mathbf{r}_2)$ tells you.**  It answers
> "if I know how the field is wobbling at point $\mathbf{r}_1$, how
> predictable is the field at $\mathbf{r}_2$?"  Fully coherent light
> (a clean laser) is perfectly correlated everywhere, so
> $\lvert\Gamma\rvert$ stays high across the whole pupil; a thermal
> or extended source decorrelates over a finite distance, so
> $\lvert\Gamma\rvert$ falls off the further apart the two points
> are.  The width of that falloff is exactly the **transverse
> coherence length**, and it is what sets the fringe visibility in
> any interferometer fed by the beam — wide $\Gamma$, crisp fringes;
> narrow $\Gamma$, washed-out fringes.

---

## Phase retrieval (Gerchberg-Saxton family)

`lumenairy.analysis.phase_retrieval`.  Used in the GUI Phase
Retrieval dock.

### `gerchberg_saxton`

```python
gerchberg_saxton(source_amplitude, target_amplitude,
                 n_iter=200, initial_phase=None,
                 return_history=False, seed=None, dtype=None, *,
                 backend='numpy')
    -> (source_phase, error)[, history]
```

Standard Gerchberg-Saxton phase retrieval: find a source-plane
phase that maps `source_amplitude` to `target_amplitude` under
Fourier transform — the workhorse for phase-only CGH / DOE design.
`seed` makes the random initial-phase guess reproducible (set it
when you want repeatable runs); `dtype` pins the working precision.
`backend='jax'` dispatches to `gerchberg_saxton_jax` for
autodiff-friendly use.  Returns the recovered source-plane phase
plus a final mean-squared-error value (and the per-iteration error
history if `return_history=True`).

### `error_reduction`

```python
error_reduction(source_amplitude, target_amplitude,
                 n_iter=200, ..., *, backend='numpy')
```

A constrained variant of GS that enforces sign and amplitude
constraints on both planes more strictly.  Typically slower
convergence than GS for unconstrained problems but more robust
when the target has hard-edge constraints.

### `hybrid_input_output`

```python
hybrid_input_output(source_amplitude, target_amplitude,
                     n_iter=200, beta=0.7, ..., *,
                     backend='numpy')
```

Fienup's hybrid-input-output algorithm: combines GS with a
relaxation term that lets the algorithm escape local minima.
The `beta` parameter (0 < β < 1; default 0.7) controls the
relaxation strength; pure GS is `beta = 0`.

All three accept `backend='jax'` for autodiff routing per the
4.7 release notes.

---

## Interferometry

`lumenairy.analysis.interferometry`.  Used in the GUI
Interferometry / Twyman-Green dock.

### `simulate_interferogram`

```python
simulate_interferogram(opd_map, wavelength,
                       tilt_x=0.0, tilt_y=0.0,
                       visibility=1.0, background=0.5,
                       dx=None) -> ndarray
```

Synthesise a 2-D fringe pattern from an **OPD map** (not a
test/reference field pair).  Models a Twyman-Green / Fizeau
interferometer in which the test wavefront — encoded in `opd_map`
[m] — beats against a flat reference tilted by `(tilt_x, tilt_y)`
fringes/metre, producing the classic Michelson fringe

$$I = \text{background} (1 + \text{visibility}\cdot\cos\phi),$$

where $\phi = 2\pi \mathrm{OPD}/\lambda + \text{tilt}$.  `visibility`
(default `1.0`) is the fringe contrast and `background` (default
`0.5`) the DC level; `dx` is required only when a tilt is non-zero.
`NaN` pixels render as zero intensity.

### `phase_shift_extract`

```python
phase_shift_extract(frames, shifts=None, convention='hardware')
    -> (phase, modulation)
```

Extract the wrapped phase from a stack of phase-shifted
interferograms via a general least-squares N-bucket solve (valid
for arbitrary, even non-equispaced, `shifts`; defaults to equally
spaced over $[0, 2\pi)$ when `shifts=None`).  Returns a **2-tuple**:
the wrapped `phase` map [rad] in $(-\pi, \pi]$ and a `modulation`
map (a fringe-visibility / quality proxy, useful for masking
low-contrast pixels).

`convention` selects the fringe-phase sign: `'hardware'` (default,
$I = a + b\cos(\phi - s)$ — what real piezo-actuated
interferometers and Hariharan/Schwider use) or `'library'`
($I = a + b\cos(\phi + s)$ — round-trips exactly with this library's
own [`simulate_interferogram`](#simulate_interferogram)).

### `fringe_spacing`

```python
fringe_spacing(wavelength, tilt_angle) -> float
```

The geometric fringe spacing for two beams meeting at a full
included angle $\theta$ (the reference-beam tilt),

$$\Delta = \frac{\lambda}{2\sin(\theta/2)},$$

returning $\infty$ at $\theta = 0$ (parallel beams, no fringes).
Physically, the smaller the tilt, the wider apart the fringes — a
near-flat reference gives a few broad fringes across the field,
while a steep tilt packs them tight.

---

## Ghost / non-sequential stray light

`lumenairy.analysis.ghost`.  Used in the GUI Ghost Analysis dock.

### `enumerate_ghost_paths`

```python
enumerate_ghost_paths(n_surfaces) -> list[tuple[int, int]]
```

Enumerate the second-order (single double-bounce) ghost paths
through an `n_surfaces` system as `(reflect_at, reflect_at)`
pairs.  $n(n-1)/2$ pairs for an $n$-surface system.

### `ghost_analysis`

```python
ghost_analysis(prescription, wavelength, semi_aperture=None,
               n_rays=21, verbose=True) -> List[Dict[str, Any]]
```

Trace every 2-bounce (double-reflection) ghost path through the
prescription and rank them.  `semi_aperture` is the ray-fan
half-aperture [m] (defaults to `aperture_diameter / 2`); `n_rays`
sets the fan resolution.  Returns a **list of per-path dicts**, one
per ghost, with keys including `'path'` (the `(i, j)` bouncing
surface indices), `'R_i'` / `'R_j'` (the *Fresnel reflectances* —
not radii — at the two surfaces), `'intensity'` (an upper-bound
relative ghost brightness, ≈ `R_i · R_j`), and a
`'focus_z_estimate'` quick-rank scalar.  Sort the list by
`'intensity'` to find the worst offender.

### `non_sequential_stray_light`

```python
non_sequential_stray_light(prescription, wavelength, *,
                           n_rays=21, semi_aperture=None,
                           top_n=10, bsdf_model=None,
                           seed=None, verbose=True)
    -> Dict[str, Any]
```

A **combined ghost + scatter stray-light report** — the single
design-review entry point.  It wraps
[`ghost_analysis`](#ghost_analysis) (2-bounce Fresnel reflections)
and, when you pass a `bsdf_model`, adds each surface's Total
Integrated Scatter (TIS) on top to give a worst-case stray-light
fraction.  Returns a **dict** holding the truncated `'ghosts'` list
(brightest `top_n`), the `'ghost_total_intensity'` across all
paths, and (with a BSDF) the scatter contributions.  `seed` makes
the BSDF-integration Monte Carlo reproducible; leave it `None` to
draw fresh randomness and gauge the integration spread.

---

## Vector / Richards–Wolf focusing

> **Documented here for convenience — lives elsewhere.**  The
> Richards–Wolf functions are part of
> `lumenairy.propagators.vector_diffraction`, **not** the analysis
> package; they appear here because high-NA focal-field analysis
> naturally sits next to the metrology tools.

The Richards–Wolf focal-field calculation lives in
`lumenairy.propagators.vector_diffraction`:

```python
richards_wolf_focus(pupil, wavelength, NA, f, dx_pupil,
                     *, polarization='x', ...) -> (Ex, Ey, Ez, x, y)
debye_wolf_psf(pupil, wavelength, NA, f, dx_pupil,
                *, polarization='x', ...) -> ndarray
```

`richards_wolf_focus` returns the full vector field $(E_x, E_y, E_z)$ at the focal plane of an aplanatic objective from a pupil $P(\rho, \phi)$ and a uniform input polarisation state.  `debye_wolf_psf` returns the focal-plane intensity $\lvert E_x\rvert^2 + \lvert E_y\rvert^2 + \lvert E_z\rvert^2$ in one call.  Both are documented in detail
on [[Physics-IX-Polarization-and-Vector#4-richardswolf-high-na-focal-fields]]
and in [[Function-Reference-Polarization]].

---

## Grating efficiency (thin-grating scalar approximation)

> **Documented here for convenience — lives elsewhere.**  These two
> helpers are in `lumenairy.elements.thin_grating` (top-level
> exports), **not** the analysis package.  They are the *scalar
> thin-phase-grating* model — for genuine rigorous results use the
> native RCWA / PMM solvers (see [Rigorous grating
> analysis](#rigorous-grating-analysis-rcwa--pmm) below).

### `thin_grating_efficiency_1d`

```python
thin_grating_efficiency_1d(period, n_ridge, n_groove,
                           n_substrate, n_superstrate,
                           depth, duty_cycle, wavelength,
                           angle=0.0, polarization='te',
                           n_orders=11)
    -> (orders, R_eff, T_eff)
```

Per-order diffraction efficiency of a 1-D binary phase grating from
its **physical parameters** (period, ridge/groove/substrate/
superstrate indices, etch depth, duty cycle).  Returns a 3-tuple of
arrays: the integer `orders`, the reflected efficiency `R_eff`
(**always zero** in this model), and the transmitted efficiency
`T_eff`.  This is the closed-form Fourier-series *thin-phase-grating
scalar approximation* (no S-matrix interface matching, no real
reflected orders, polarisation ignored — present for forward
compatibility only).  By Parseval, for a pure phase grating

$$\sum |t_m|^2 = 1,$$

with power lost only to evanescent / truncated orders.
Valid for low-contrast gratings with periods $\gg \lambda$.

### `grating_efficiency_vs_wavelength`

```python
grating_efficiency_vs_wavelength(period, n_ridge, n_groove,
                                 n_substrate, n_superstrate,
                                 depth, duty_cycle, wavelengths,
                                 order=1, polarization='te',
                                 n_orders=11) -> ndarray
```

Sweep `thin_grating_efficiency_1d` across a `wavelengths` array and
return the transmitted efficiency of a single diffraction `order` at
each wavelength (raises if `|order| > n_orders`).  The rigorous
spectral companion is `rcwa_efficiency_vs_wavelength` (below).

---

## Rigorous grating analysis (RCWA / PMM)

LumenAiry now ships **native rigorous** grating solvers — there is
no longer any need to escalate to an external tool for accurate
per-order efficiencies.  For most work you should **escalate within
LumenAiry first**; external solvers (S4, inkstone, grcwa, EMpy,
Meep, RSoft, Lumerical) are useful only as optional cross-check
oracles, not as the primary engine.

Physically, the difference from the thin-grating model above is that
RCWA / PMM solve **Maxwell's equations exactly** inside the grating
(full Fourier-modal field matching across every interface), so they
capture reflected orders, polarisation (TE/TM), high contrast,
sub-wavelength periods, deep / slanted profiles, and resonances that
the scalar approximation simply cannot see.

* **RCWA** (Rigorous Coupled-Wave Analysis) — eigenmode +
  S-matrix machinery with the Li inverse-rule factorisation:
  `rcwa_efficiency_1d`, `rcwa_efficiency_vs_wavelength`,
  `rcwa_efficiency_2d`, `rcwa_efficiency_2d_shapes`,
  `rcwa_efficiency_2d_vs_wavelength`, the `rcwa_jones_*` family, and
  the `RCWAStack` OOP builder.  See [[Function-Reference-RCWA]].
* **PMM** (Polynomial / spectral-element Modal Method) — a
  no-Fourier-floor spectral-element solver:
  `pmm_efficiency_1d` / `pmm_efficiency_2d` and their slanted,
  segmented, staggered, and `_vs_wavelength` variants, plus the
  `pmm_jones_*` family.  See [[Function-Reference-PMM]].

To reconstruct the modal field *inside* a layer (not just the
far-field orders), see [[Internal-Field-Reconstruction]].

---

## Through-focus and tolerancing

`lumenairy.analysis.through_focus`.  These answer the two questions
every real build asks: "where exactly is best focus, and how fast
does the spot degrade as I walk away from it?" and "how much do my
part-to-part manufacturing errors blur the final image?"

| Function | What it does |
|---|---|
| `through_focus_scan` (`_jax`) | Sweep the PSF / metrics through a range of focal positions. |
| `find_best_focus` | Locate the focus that optimises a chosen metric. |
| `single_plane_metrics` | Beam metrics (Strehl, D4σ, peak) at one plane. |
| `diffraction_limited_peak` | The ideal peak intensity to normalise Strehl against. |
| `plot_through_focus` | Plot a through-focus scan. |
| `ThroughFocusResult` | Result dataclass. |
| `Perturbation`, `apply_perturbations` | Define + apply tolerance perturbations (decenter, tilt, radius, index, …). |
| `tolerancing_sweep` | Deterministic one-parameter-at-a-time sensitivity sweep. |
| `monte_carlo_tolerancing` (`_jax`, `_linearized`) | Randomised Monte-Carlo yield estimate (the `_linearized` form trades exactness for speed via a sensitivity Jacobian). |
| `tolerancing_report` | Pretty-print a tolerancing summary. |

See [[Function-Reference-Through-Focus]] for full signatures and
worked examples.

---

## Field-resolved metrics

`lumenairy.analysis.field`.  Where the metrics above characterise a
single field point, these sweep across the **field of view** — the
"how does the lens behave off-axis / toward the edge of the image?"
questions.  Public exports include `distortion_vs_field`,
`distortion_grid`, `relative_illumination` (vignetting / cos⁴
roll-off), `spot_diagram_vs_field`, `field_aberration_sweep`,
`petzval_radius` (the field-curvature radius), `sensitivity_ranking`,
and `footprint_per_surface`, each with a matching result dataclass.
See [[Guide-Field-Resolved-Analyses]].

---

## Detector and wavefront sensing

`lumenairy.analysis.detector`.

### `apply_detector`

```python
apply_detector(E, dx_field, pixel_pitch, n_pixels=None,
               exposure_time=1.0, quantum_efficiency=1.0,
               read_noise_e=0.0, dark_current_e_per_s=0.0,
               full_well=inf, seed=None, ...) -> (counts, ...)
```

Simulate detection of a field `E` on a pixel array of pitch
`pixel_pitch`: rebinning, quantum efficiency, shot / read / dark
noise, well saturation, optional hot-pixel / cosmic-ray / Bayer
models.  Turns an ideal continuous intensity into "what the camera
actually records," returning the binned count map (plus auxiliary
arrays).  `seed` makes the noise draw reproducible.

### `shack_hartmann`

```python
shack_hartmann(E, dx, wavelength, lenslet_pitch, lenslet_focal,
               n_lenslets=None, detector_pixels_per_lenslet=16,
               seed=None) -> (slopes_x, slopes_y, ...)
```

Simulate a Shack–Hartmann wavefront sensor: a lenslet array dices
the pupil into sub-apertures and each focuses a spot whose
**displacement** is proportional to the local wavefront slope.
Physically it is the sensor that turns "what shape is the
wavefront?" into a grid of measurable spot shifts — the front end of
most adaptive-optics loops.  Returns the per-lenslet slope maps and
the reconstructed wavefront.

---

## Adaptive optics and coronagraphy (cross-references)

Adaptive-optics functionality moved under `lumenairy.analysis.ao`
(in 4.3.0; the old `lumenairy.ao` path still works via a shim).  It
exports `DeformableMirror`, `apply_dm`, `zernike_modal_basis`,
`slope_to_modal`, `LeakyIntegrator`, and the closed-loop /
WFS builders.  Full reference: [[Function-Reference-Adaptive-Optics]]
(physics in [[Physics-XI-Adaptive-Optics]]).

Coronagraph contrast (`coronagraph_contrast_curve` in
`lumenairy.analysis.coronagraph`) measures starlight suppression vs
angular separation.  Full reference:
[[Function-Reference-Coronagraphs]] (physics in
[[Physics-XII-Coronagraphy]]).

---

## Plotting helpers

`lumenairy.analysis.plotting`.  GUI-equivalent matplotlib helpers
for script / notebook use.  All require `matplotlib`; no other
extras.  The module exports far more than the three detailed below —
here is the full set (each takes an optional `ax=` and returns the
axes / figure for further composition):

| Helper | Plots |
|---|---|
| `plot_intensity` | `|E|²` intensity map. |
| `plot_phase` | wrapped phase map. |
| `plot_amplitude_phase` | amplitude + phase side by side. |
| `plot_field` | a complex field (amplitude/phase or real/imag). |
| `plot_cross_section` | a 1-D line cut through a field. |
| `plot_planes_grid` | a montage of multiple propagation planes. |
| `plot_beam_profile` | radial / axial beam-width profile. |
| `plot_psf` | a point-spread function. |
| `plot_mtf` | an MTF curve. |
| `plot_wavefront` | a 2-D wavefront / OPD map. |
| `plot_opd_fan` | OPD-vs-pupil ray-fan curves. |
| `plot_opd_summary` | a combined OPD diagnostic panel. |
| `plot_stokes` | the Stokes parameter maps. |
| `plot_polarization_ellipses` | the local polarisation-ellipse field. |
| `plot_jones_pupil` | a Jones-matrix pupil map. |
| `compute_jones_pupil` | (not a plot) builds the Jones-pupil data `plot_jones_pupil` draws. |
| `plot_lens_layout` | a 2-D lens cross-section (detailed below). |
| `abbe_diagram` | the `nd`-vs-`Vd` Abbe glass diagram (below). |
| `plot_glass_map` | refractive-index curves `n(λ)` (below). |

### `plot_lens_layout`

```python
plot_lens_layout(prescription, *, ax=None,
                  draw_axis=True, draw_image_plane=True,
                  ray_fan=None, wavelength=None,
                  glass_shading=True) -> matplotlib.axes.Axes
```

Draw a 2-D cross-section of a lens prescription: surfaces with
glass shading, the optical axis, the image plane, and optionally
a tangential ray fan from a specified field angle.  Script /
notebook equivalent of the GUI's `Layout2DView`.  Pass an
existing `ax` to compose with other plots; defaults to a new
figure.  Returns the axes for further customisation.

### `abbe_diagram`

```python
abbe_diagram(glasses=None, *, ax=None,
              annotate=True, color_by='manufacturer') -> matplotlib.axes.Axes
```

Draw the classic $n_d$-vs-$V_d$ Abbe diagram for a set of
glasses.  Default `glasses=None` plots the full registered glass
catalogue (Schott + Ohara + Hoya + CDGM).  Pass an explicit list
to highlight a design's actual glasses.  `color_by` picks the
colour-coding scheme (`'manufacturer'`, `'family'`, or `'none'`).

### `plot_glass_map`

```python
plot_glass_map(glasses=None, *, ax=None,
                wavelength_range=(0.4e-6, 1.7e-6),
                manufacturers=None) -> matplotlib.axes.Axes
```

Draw the refractive-index curves $n(\lambda)$ for a set of
glasses across a wavelength range.  Useful for picking an
achromat-pair partner glass or for seeing which glasses transmit
the band you care about.  Default plots the full catalogue;
restrict via `glasses=...` or `manufacturers=['SCHOTT']` for
subset views.

---

## See also

- [[Function Reference Lenses]] — generates the fields these
  metrics analyse.
- [[Function Reference Raytrace]] — geometric ray-trace metrics
  (Seidel coefficients, spot RMS, ray fans) live there, not here.
- [[Function Reference Polarization]] — Richards–Wolf focal
  fields, Jones-matrix elements, Stokes / DOP analysis.
- [[Function-Reference-Through-Focus]] — through-focus scans,
  best-focus search, tolerancing sweeps.
- [[Guide-Field-Resolved-Analyses]] — distortion, relative
  illumination, spot-vs-field, field-aberration sweeps.
- [[Function-Reference-Adaptive-Optics]] — deformable mirrors,
  Shack–Hartmann reconstruction, closed-loop AO.
- [[Function-Reference-Coronagraphs]] — coronagraph contrast.
- [[Function-Reference-RCWA]] / [[Function-Reference-PMM]] —
  native rigorous grating efficiency / Jones solvers
  (replacing the old "use an external tool" guidance).
- [[Internal-Field-Reconstruction]] — modal field *inside* a
  grating layer.
- [[Partial-Coherence-Sources]] — build Gaussian-Schell /
  Van Cittert–Zernike source ensembles for the coherence tools.
- Validation tests live under `validation/analysis/`:
  `test_analysis.py` (beam / Strehl / PSF / MTF / OPD / Zernike),
  `test_coherence.py`, `test_detector.py`, `test_field.py`,
  `test_image_plane_wfe.py`, and `test_ao.py` — comprehensive
  correctness checks.
