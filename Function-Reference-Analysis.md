# Function Reference — Analysis

The `lumenairy.analysis` module is the metrology toolkit:
beam-quality metrics, PSF/MTF, OPD extraction, and Zernike
decomposition.  Almost everything takes a complex field (or a
real intensity map) and returns scalars or 1-D / 2-D summaries.

## Quick chooser

| You want… | Use |
|---|---|
| Beam centroid `(x̄, ȳ)` | [`beam_centroid`](#beam_centroid) |
| Beam diameter (D4σ, ISO standard) | [`beam_d4sigma`](#beam_d4sigma) |
| Total power or power in a region | [`beam_power`](#beam_power) |
| Encircled energy at one or more radii | [`radial_power_bands`](#radial_power_bands) |
| Strehl ratio vs. an ideal reference | [`strehl_ratio`](#strehl_ratio) |
| Polychromatic Strehl over a wavelength list | [`polychromatic_strehl`](#polychromatic_strehl) |
| PSF from a pupil field | [`compute_psf`](#compute_psf) |
| OTF / MTF from a PSF | [`compute_otf`](#compute_otf), [`compute_mtf`](#compute_mtf), [`mtf_radial`](#mtf_radial) |
| Verify your grid is large enough | [`check_sampling_conditions`](#check_sampling_conditions) |
| Verify OPD extraction won't alias | [`check_opd_sampling`](#check_opd_sampling) |
| 1-D / 2-D OPD from a complex field | [`wave_opd_1d`](#wave_opd_1d), [`wave_opd_2d`](#wave_opd_2d) |
| OPD peak-valley and RMS | [`opd_pv_rms`](#opd_pv_rms) |
| Subtract low-order modes from an OPD | [`remove_wavefront_modes`](#remove_wavefront_modes), [`remove_low_order_aberrations`](#remove_low_order_aberrations) (3.8) |
| Image-plane reference-sphere wavefront error from a prescription | [`eval_image_plane_wfe`](#eval_image_plane_wfe) (3.8) |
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

## Image-plane wavefront error (3.8.0+)

The image-plane reference-sphere OPD is the textbook
"Zernike / Strehl-ready" wavefront-error convention used by
Zemax / Code V / OSLO.  It's the natural complement to
[`apply_real_lens_traced`](Function-Reference-Lenses#apply_real_lens_traced),
which returns the **lens-exit** OPL (the right input for
downstream ASM / Fresnel propagation).  See
[Release Notes / 3.8.0](Release-Notes#whats-new-in-3-8-0) for the full design rationale.

### `eval_image_plane_wfe`

```python
eval_image_plane_wfe(
    prescription: dict,
    wavelength: float,
    field: tuple = (0.0, 0.0),
    n_pupil: int = 31,
    img_d_m: float | None = None,
    image_plane: str = 'paraxial',          # 3.8.2+
    sphere_tangent: str = 'vertex',         # 3.8.2+
) -> ImagePlaneWFE
```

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
| `field` | `tuple` | Normalised field coordinate `(Hx, Hy)`.  Currently only `(0, 0)` supported; off-axis fields raise `NotImplementedError`. |
| `n_pupil` | `int` | Pupil samples per axis (square grid clipped to disk). |
| `img_d_m` | `float \| None` | Override image distance from last surface [m]. |
| `image_plane` *(3.8.2+)* | `str` | Which longitudinal image-plane convention to evaluate WFE at.  Default `'paraxial'` — matches Zemax `WavefrontMap` / rayoptics `foc=0` / Optiland default.  Alternatives: `'best_rms'` (closed-form shift to minimise RMS; matches lab-aligned "best focus"); `'best_pv'` (1-D numerical search to minimise PV). |
| `sphere_tangent` *(3.8.2+)* | `str` | Where on the chief ray the reference sphere is tangent.  Default `'vertex'` (tangent at last lens vertex; radius = `img_d_m`).  `'exit_pupil'` tangents at the exit pupil instead (radius = `img_d_m - xp_z`); this matches the convention rayoptics, Optiland, and Zemax use internally.  Mathematically a no-op for the WFE itself (chief sits on every concentric sphere with zero OPD), but the reported `r_sphere_m` then matches what other tools report. |

Returns: [`ImagePlaneWFE`](#imageplanewfe).

#### Image-plane convention (3.8.2+)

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
| `image_plane` *(3.8.2+)* | `str` | Which focus convention produced `img_d_m`. |
| `sphere_tangent` *(3.8.2+)* | `str` | Which point on the chief ray the reference sphere is tangent to. |
| `r_sphere_m` *(3.8.2+)* | `float` | Signed reference-sphere radius actually used [m]. |
| `img_d_m_paraxial` *(3.8.2+)* | `float` | Paraxial image distance before any `best_*` shift; equals `img_d_m` when `image_plane='paraxial'`. |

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

## See also

- [[Function Reference Lenses]] — generates the fields these
  metrics analyse.
- [[Function Reference Raytrace]] — geometric ray-trace metrics
  (Seidel coefficients, spot RMS, ray fans) live there, not here.
- `validation/test_analysis.py` and `validation/test_zernike.py`
  in the repo — comprehensive correctness checks.
