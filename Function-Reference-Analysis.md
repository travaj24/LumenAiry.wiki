# Function Reference — Analysis

The `lumenairy.analysis` module is the metrology toolkit:
beam-quality metrics, PSF/MTF, OPD extraction, and Zernike
decomposition.  Almost everything takes a complex field (or a
real intensity map) and returns scalars or 1-D / 2-D summaries.

> **Module-path note.**  Through 4.6 the functions lived under
> `lumenairy.analysis.analysis` (a historical doubled-name).
> 4.7.0 renamed the module to `lumenairy.analysis.core` and kept
> a back-compat shim, so both `from lumenairy.analysis import *`
> and `from lumenairy.analysis.core import *` work.  Top-level
> `import lumenairy as la; la.compute_psf(...)` (the recommended
> form) is unaffected.

## Quick chooser

| You want… | Use |
|---|---|
| Beam centroid `(x̄, ȳ)` | [`beam_centroid`](#beam_centroid) |
| Beam diameter (D4σ, ISO standard) | [`beam_d4sigma`](#beam_d4sigma) |
| Total power or power in a region | [`beam_power`](#beam_power) |
| Encircled energy at one or more radii | [`radial_power_bands`](#radial_power_bands) |
| Strehl ratio vs. an ideal reference | [`strehl_ratio`](#strehl_ratio) |
| Polychromatic Strehl over a wavelength list | [`polychromatic_strehl`](#polychromatic_strehl) |
| Integrated polychromatic PSF on a common image plane | [`polychromatic_psf`](#polychromatic_psf) |
| PSF from a pupil field | [`compute_psf`](#compute_psf) |
| OTF / MTF from a PSF | [`compute_otf`](#compute_otf), [`compute_mtf`](#compute_mtf), [`mtf_radial`](#mtf_radial) |
| Verify your grid is large enough | [`check_sampling_conditions`](#check_sampling_conditions) |
| Verify OPD extraction won't alias | [`check_opd_sampling`](#check_opd_sampling) |
| 1-D / 2-D OPD from a complex field | [`wave_opd_1d`](#wave_opd_1d), [`wave_opd_2d`](#wave_opd_2d) |
| OPD peak-valley and RMS | [`opd_pv_rms`](#opd_pv_rms) |
| Subtract low-order modes from an OPD | [`remove_wavefront_modes`](#remove_wavefront_modes), [`remove_low_order_aberrations`](#remove_low_order_aberrations) |
| Image-plane reference-sphere wavefront error from a prescription | [`eval_image_plane_wfe`](#eval_image_plane_wfe) |
| One-shot Seidel + LG aberration tensor summary | [`aberration_summary`](#aberration_summary), [`format_aberration_summary`](#format_aberration_summary) |
| Locate caustic / focal crossings + Maslov index | [`caustic_diagnostic`](#caustic_diagnostic), [`plot_caustic_diagnostic`](#plot_caustic_diagnostic) |
| Decompose / reconstruct OPD onto Zernikes | [`zernike_decompose`](#zernike_decompose), [`zernike_reconstruct`](#zernike_reconstruct) |
| Evaluate one Zernike polynomial | [`zernike_polynomial`](#zernike_polynomial) |
| Build a Zernike design matrix | [`zernike_basis_matrix`](#zernike_basis_matrix) |
| Convert OSA `j` ↔ `(n, m)` Zernike indices | [`zernike_index_to_nm`](#zernike_index_to_nm), [`zernike_nm_to_index`](#zernike_nm_to_index) |
| Chromatic focal shift across wavelengths | [`chromatic_focal_shift`](#chromatic_focal_shift) |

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

---

## Strehl and reference-based metrics

### `strehl_ratio`

```python
strehl_ratio(E, E_ref, dx) -> float
```

Strehl ratio of `E` relative to a reference field `E_ref` (the
diffraction-limited result at the same plane).  Computed as the
ratio of peak intensities at the centroid of `E_ref`, after
power-normalising both fields.

### `strehl_marechal`

```python
strehl_marechal(rms_waves) -> float
```

Closed-form Mahajan / extended-Maréchal Strehl
`S = exp(−(2π · σ)²)` from a single OPD-RMS-in-waves number.
Cheap quick-look; degrades past the Maréchal regime (`σ ≳ 0.2`
waves) where the true Strehl plateaus near the speckle floor
while this formula keeps dropping toward zero — see Physics VI
§4 for the bracket-of-validity table.

### `strehl_phase_integral`

```python
strehl_phase_integral(pupil_complex) -> float
```

Born & Wolf 9.1.10 phase-integral Strehl
`S = |⟨A·exp(iφ)⟩ / ⟨A⟩|²` evaluated directly on the complex
pupil (`A = |pupil|`, `φ = arg(pupil)`).  Exact for the on-axis
peak in the small-aberration / unstructured-amplitude regime, and
the recommended bias-free Strehl whenever you already have the
pupil-plane complex field in hand.  Use over `strehl_ratio` when
peak-finding bias matters (strong coma, off-axis fields).

### `polychromatic_strehl`

```python
polychromatic_strehl(prescription, wavelengths, weights,
                     N, dx, E_in=None) -> float
```

Spectrally-weighted Strehl ratio across a list of wavelengths.
`weights` are the spectral-density weights (e.g. AM1.5, LED
emission curve, or a flat sum); they are renormalised to
unit sum internally.  If `E_in` is None a unit plane wave is
used.

### `polychromatic_psf`

```python
polychromatic_psf(prescription, wavelengths, weights, N, dx, *,
                   E_in=None, image_distance=None,
                   normalize='power', bandlimit=True,
                   return_components=False) -> (psf, dx_psf, info)
```

Accumulates a polychromatic PSF on a common image-plane grid.
Companion to `polychromatic_strehl`, which only returns scalar
Strehl ratios — this routine returns the full integrated
intensity map at the detector.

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
chromatic_focal_shift(prescription, wavelengths) -> ndarray
```

Paraxial focal length at each wavelength, returned as an array
the same length as `wavelengths`.  Subtract the reference-wavelength
value to get the axial-colour curve.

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

## Sampling guards

### `check_sampling_conditions`

```python
check_sampling_conditions(N, dx, z, wavelength, feature_size=None,
                          verbose=True) -> dict
```

Verify that an `N×N` grid with pitch `dx` is adequate for ASM
propagation over distance `z` at the given wavelength.  Returns
a dict with `nyquist_ok`, `bandlimit_ok`, `feature_ok` bools and
the relevant numerical bounds.  Print a human-readable summary
when `verbose=True`.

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
            f_ref=None, focal_length=None) -> opd_map
```

Same as `wave_opd_1d`, but returns the full 2-D OPD map over the
pupil.  Pixels outside `aperture` are set to NaN.  Use the
`f_ref` / `focal_length` reference subtraction in the same way.

### `opd_pv_rms`

```python
opd_pv_rms(opd) -> (pv, rms)
```

Peak-to-valley and RMS of a 1-D or 2-D OPD array, ignoring NaN
pixels.

### `remove_wavefront_modes`

```python
remove_wavefront_modes(x, opd, modes='piston,tilt,defocus',
                       weights=None) -> opd_residual
```

Least-squares-subtract low-order 1-D wavefront modes from an OPD
profile.  `modes` is a comma-separated string of any of `piston`,
`tilt`, `defocus`, `spherical3`, `spherical5`, …; `weights`
optionally biases the fit (for instance to weight the central
region more heavily).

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
zernike_basis_matrix(n_modes, X, Y, pupil_radius) -> ndarray
```

Build the OSA-ordered design matrix of the first `n_modes`
Zernike polynomials evaluated on the simulation grid.  Shape
`(N_pupil, n_modes)` where `N_pupil` is the number of points
inside the pupil.

### `zernike_decompose`

```python
zernike_decompose(opd_map, dx, aperture, n_modes=21, dy=None,
                  return_residual=False) -> coeffs (or coeffs, residual)
```

Project a 2-D OPD map onto the first `n_modes` Zernikes via
least squares.  Returns the coefficient vector (units of metres,
same as the input OPD) and optionally the residual map after
subtracting the fitted modes.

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
    field_max_m: float | None = None,
    n_pupil: int = 31,
    img_d_m: float | None = None,
    image_plane: str = 'paraxial',
    sphere_tangent: str = 'vertex',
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

W(pₓ, p_y) = c₀ + c₁·r² + c₂·pₓ + c₃·p_y + c₄·r⁴,  r² = pₓ² + p_y²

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

`lumenairy.analysis.coherence`.

### `koehler_image`

```python
koehler_image(object_field, lens, wavelength, dx,
               *,
               condenser_NA, n_source_points=9,
               focal_length, ...) -> ndarray
```

Köhler-illumination partial-coherent imaging.  Iterates over an
$n_\text{source\\_points} \times n_\text{source\\_points}$ uniformly-
sampled condenser source (angular range = `condenser_NA`) and sums
the intensity contributions to give the partially-coherent
image.  Implements the Hopkins isoplanatic Köhler integral: a
single on-axis PSF is reused for every source angle, valid for
small condenser cones on a slow system; see
[[Physics-X-Coherence-and-Polychromatic#2-koehler-illumination]]
for the math.

### `extended_source_image`

```python
extended_source_image(object_field, lens, wavelength, dx,
                       *,
                       source_intensity_map,
                       source_dx, ...) -> ndarray
```

Generalised version of `koehler_image` for an arbitrary
intensity-map source (not just a circular condenser cone) —
e.g. an LED chip, a structured illumination pattern, or a
shaped Köhler illuminator.

### `mutual_coherence`

```python
mutual_coherence(fields, dx) -> Tuple[ndarray, ndarray]
```

Build the $(N_x, N_x)$ mutual-coherence matrix $\Gamma(\mathbf{r}_1, \mathbf{r}_2) = \langle E(\mathbf{r}_1) E^*(\mathbf{r}_2)\rangle$ from a list of complex-field realisations, evaluated along the central row $y = 0$.  Returns
$(\Gamma, x)$.  Restricted to 1-D along the central row for
memory reasons (the full 2-D matrix is
$N_y N_x N_y N_x$ = up to TBs at $N = 512$); see
[[Physics-X-Coherence-and-Polychromatic#mutual_coherence]] for
the rationale.

---

## Phase retrieval (Gerchberg-Saxton family)

`lumenairy.analysis.phase_retrieval`.  Used in the GUI Phase
Retrieval dock.

### `gerchberg_saxton`

```python
gerchberg_saxton(source_amplitude, target_amplitude,
                  n_iter=200, initial_phase=None,
                  return_history=False, *,
                  backend='numpy')
    -> source_phase, error[, history]
```

Standard Gerchberg-Saxton phase retrieval: find a source-plane
phase that maps `source_amplitude` to `target_amplitude` under
Fourier transform.  `backend='jax'` dispatches to
`gerchberg_saxton_jax` for autodiff-friendly use.  Returns the
recovered source-plane phase plus a final mean-squared-error
value (and the per-iteration error history if requested).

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
simulate_interferogram(test_field, reference_field, dx,
                        *,
                        tilt_x=0.0, tilt_y=0.0,
                        bias=0.0, contrast=1.0,
                        wavelength=None) -> ndarray
```

Synthesise a 2-D interferogram from a complex test field and a
reference (typically a tilted plane wave).  Used for
Twyman-Green / Fizeau-style WFE recovery via phase-shifting.

### `phase_shift_extract`

```python
phase_shift_extract(interferograms, phase_steps,
                     *,
                     mask=None) -> ndarray
```

Extract the wrapped phase map from a stack of phase-shifted
interferograms using the standard N-bucket algorithm (4-, 5-,
or 8-step depending on `phase_steps`).

### `fringe_spacing`

```python
fringe_spacing(wavelength, tilt_angle) -> float
```

The geometric fringe spacing $\lambda / \sin(\theta)$ given the
wavelength and the reference-beam tilt angle.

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
ghost_analysis(prescription, wavelength, dx,
                *,
                aperture_diameter, ...) -> dict
```

Wave-optics ghost analysis: launch a field, propagate through
each enumerated ghost path, sum into a ghost intensity map.
Returns a dict with per-path peak intensity and the integrated
ghost map.

### `non_sequential_stray_light`

```python
non_sequential_stray_light(prescription, wavelength, dx,
                            *, ...) -> ndarray
```

Higher-order (triple-bounce and above) stray-light
contributions, integrated via Monte Carlo path sampling.

---

## Vector / Richards-Wolf focusing

The Richards-Wolf focal-field calculation lives in
`lumenairy.propagators.vector_diffraction`:

```python
richards_wolf_focus(pupil, wavelength, NA, f, dx_pupil,
                     *, polarization='x', ...) -> (Ex, Ey, Ez, x, y)
debye_wolf_psf(pupil, wavelength, NA, f, dx_pupil,
                *, polarization='x', ...) -> ndarray
```

`richards_wolf_focus` returns the full vector field $(E_x, E_y, E_z)$ at the focal plane of an aplanatic objective from a pupil $P(\rho, \phi)$ and a uniform input polarisation state.  `debye_wolf_psf` returns the focal-plane intensity $\lvert E_x\rvert^2 + \lvert E_y\rvert^2 + \lvert E_z\rvert^2$ in one call.  Both are documented in detail
on [[Physics-IX-Polarization-and-Vector#richards-wolf]] and in
[[Function-Reference-Polarization]].

---

## RCWA-adjacent grating analysis

`lumenairy.elements.rcwa`.  Used in the GUI RCWA Grating dock.

### `thin_grating_efficiency_1d`

```python
thin_grating_efficiency_1d(phase_levels, *,
                            wavelength, period,
                            orders=range(-5, 6),
                            ...) -> dict
```

Compute the per-order diffraction efficiency of a 1-D thin
phase grating from its phase-level array.  This is the *thin-
grating scalar approximation* (no S-matrix interface matching,
no reflected orders) — the function was renamed from `rcwa_1d`
in 4.4 to reflect what it actually computes.  For genuine
rigorous coupled-wave analysis use an external tool (S4,
Lumerical RCWA, etc.) and pipe per-order efficiencies into a
LumenAiry `Diffractive` element manually.

### `grating_efficiency_vs_wavelength`

```python
grating_efficiency_vs_wavelength(phase_levels, *,
                                   period,
                                   wavelengths,
                                   orders=range(-5, 6),
                                   ...) -> dict
```

Sweep `thin_grating_efficiency_1d` across a wavelength array
and return the per-order, per-wavelength efficiency matrix
ready for plotting.

---

## Plotting helpers

`lumenairy.analysis.plotting`.  GUI-equivalent matplotlib helpers
for script / notebook use.  All require `matplotlib`; no other
extras.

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
- [[Function Reference Polarization]] — Richards-Wolf focal
  fields, Jones-matrix elements, Stokes / DOP analysis.
- `validation/test_analysis.py`, `validation/test_zernike.py`,
  `validation/test_aberration_summary.py`,
  `validation/test_caustic_diagnostic.py`,
  `validation/test_phase_retrieval.py`, and
  `validation/test_ghost.py` in the repo — comprehensive
  correctness checks.
