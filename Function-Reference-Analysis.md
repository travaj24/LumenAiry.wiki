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
| Subtract low-order modes from an OPD | [`remove_wavefront_modes`](#remove_wavefront_modes) |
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

## See also

- [[Function Reference Lenses]] — generates the fields these
  metrics analyse.
- [[Function Reference Raytrace]] — geometric ray-trace metrics
  (Seidel coefficients, spot RMS, ray fans) live there, not here.
- `validation/test_analysis.py` and `validation/test_zernike.py`
  in the repo — comprehensive correctness checks.
