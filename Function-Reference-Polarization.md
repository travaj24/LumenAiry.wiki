# Function Reference — Polarization & Jones Calculus

The `lumenairy.elements.polarization` module (re-exported at the
top level — `lumenairy.JonesField` and friends all resolve) extends
LumenAiry's scalar field model to **vector** (polarized) fields.  The core abstraction
is the [`JonesField`](#jonesfield) class, which carries two complex
2-D arrays (`Ex`, `Ey`) plus the same grid metadata as a scalar
field, and exposes propagation, lens, and aperture methods that
dispatch the underlying scalar functions to each component.

Conventions:

- Time dependence `exp(-i ω t)` (matches the rest of the library).
- Right-handed circular polarization = `(1, +i)/√2` (looking *into*
  the source) — `Ey` leads `Ex` by `π/2`.
- Stokes ordering `(S0, S1, S2, S3) = (I, Q, U, V)` with right-circular = `+V`.
- Angles measured from `+x`, counter-clockwise.

## Quick chooser

| You want… | Use |
|---|---|
| Container for a vector field | [`JonesField`](#jonesfield) |
| Build a linearly-polarized field from a scalar | [`create_linear_polarized`](#create_linear_polarized) |
| Right- or left-handed circular state | [`create_circular_polarized`](#create_circular_polarized) |
| Arbitrary elliptical state | [`create_elliptical_polarized`](#create_elliptical_polarized) |
| Apply an arbitrary 2×2 Jones matrix | [`apply_jones_matrix`](#apply_jones_matrix) |
| Linear polarizer | [`apply_polarizer`](#apply_polarizer) |
| Half-wave plate | [`apply_half_wave_plate`](#apply_half_wave_plate) |
| Quarter-wave plate | [`apply_quarter_wave_plate`](#apply_quarter_wave_plate) |
| Arbitrary linear retarder | [`apply_waveplate`](#apply_waveplate) |
| Polarization rotator (e.g. Faraday) | [`apply_rotator`](#apply_rotator) |
| Stokes parameters per pixel | [`stokes_parameters`](#stokes_parameters) |
| Degree of polarization | [`degree_of_polarization`](#degree_of_polarization) |
| Polarization-ellipse `(ψ, χ)` per pixel | [`polarization_ellipse`](#polarization_ellipse) |

---

## End-to-end example

A linearly-polarized Gaussian transformed by a quarter-wave plate
and then propagated through a real lens:

```python
import numpy as np
import lumenairy as lm

N, dx, wl = 1024, 5e-6, 1550e-9

# Scalar Gaussian envelope
E_scalar, _, _ = lm.create_gaussian_beam(N, dx, sigma=1.0e-3, wavelength=wl)

# Lift to a JonesField, polarized along x
jf = lm.create_linear_polarized(E_scalar, dx, angle=0.0)

# Pass through a QWP at 45 deg -> circular polarization
jf = lm.apply_quarter_wave_plate(jf, angle=np.pi / 4)

# Propagate through a 200 mm BK7 plano-convex singlet.
# At NIR n ~ 1.5, so R1 = (n-1) * f ~ 100 mm; flat back surface.
lens = lm.make_singlet(R1=100e-3, R2=np.inf, d=3e-3,
                        glass='N-BK7', aperture=25e-3)
jf.apply_real_lens(lens, wavelength=wl)
jf.propagate(z=0.200, wavelength=wl)

# Inspect Stokes
S = lm.stokes_parameters(jf)
print(S['S3'].mean() / S['S0'].mean())   # near +1 -> right-circular
print(lm.degree_of_polarization(jf).mean())  # ~1.0 (coherent)
```

---

## `JonesField`

```python
JonesField(Ex, Ey, dx, dy=None)
```

Two-component complex field on a discrete 2-D grid.

**Attributes**

- `Ex`, `Ey` — complex `(Ny, Nx)` arrays.  Must have the same
  shape.
- `dx`, `dy` — pixel pitches (`dy` defaults to `dx`).

**Properties**

- `shape` — `(Ny, Nx)`.

**Convenience**

- `intensity()` — `|Ex|² + |Ey|²` per pixel.
- `power()` — integrated intensity × pixel area.
- `copy()` — deep copy.

**Methods (in-place; return `self` so they chain)**

Non-polarizing operations are dispatched independently to each
component:

```python
jf.propagate(z, wavelength, bandlimit=True)
jf.propagate_tilted(z, wavelength, tilt_x, tilt_y, bandlimit=True)
jf.propagate_fresnel(z, wavelength)        # updates dx/dy
jf.propagate_fraunhofer(z, wavelength)     # updates dx/dy
jf.sas_propagate(z, wavelength, pad=2, skip_final_phase=False)

jf.apply_thin_lens(f, wavelength, **kwargs)
jf.apply_spherical_lens(**kwargs)
jf.apply_real_lens(prescription, wavelength,
                   bandlimit=True, slant_correction=False,
                   fresnel=False, absorption=False)

jf.apply_mirror(wavelength, **kwargs)
jf.apply_aperture(shape='circular', params=None, xc=0, yc=0)
jf.apply_mask(mask)
```

`propagate` uses a batched FFT (one H build, one batched
forward+inverse pair) for grids `≥ 512×512` so `Ex` and `Ey` share
the transfer-function build.  Below that, two sequential ASM calls
are faster (the second hits the H cache).  Adjust the threshold
via `JonesField._BATCH_PROPAGATE_MIN_N` if you need to.

`sas_propagate` requires `dx == dy`.  All `propagate_*` variants
update `self.dx` / `self.dy` when the propagator changes the grid
(Fresnel, Fraunhofer, SAS).

Polarization-changing operations live as **module-level functions**
(below) — they all take a `JonesField`, mutate it in place, and
return it.

---

## Polarization-changing elements

### `apply_jones_matrix`

```python
apply_jones_matrix(field, matrix) -> JonesField
```

Apply an arbitrary 2×2 Jones matrix:

```
[Ex']   [J00 J01] [Ex]
[Ey'] = [J10 J11] [Ey]
```

- **`matrix`** — either a `(2, 2)` complex array (uniform) or a
  callable `matrix(X, Y) → (2, 2, Ny, Nx)` for spatially-varying
  Jones matrices (patterned waveplates, polarization gratings,
  metasurface-style elements).

### `apply_polarizer`

```python
apply_polarizer(field, angle=0.0, *, angle_deg=None) -> JonesField
```

Ideal linear polarizer with transmission axis at `angle` (rad,
from `+x`).  Implements the projection matrix
`[[c², cs], [cs, s²]]`.  Pass `angle_deg=...` for degree input
(4.7+); `angle` and `angle_deg` are mutually exclusive — exactly
one must be set.

### `apply_waveplate`

```python
apply_waveplate(field, retardance, angle=0.0,
                 *, retardance_deg=None, angle_deg=None)
    -> JonesField
```

Linear retarder with arbitrary phase retardance between fast and
slow axes.

- **`retardance`** *(float, rad)* — `π/2` = QWP, `π` = HWP.  Or
  pass `retardance_deg` (4.7+) in degrees (`90` = QWP, `180` =
  HWP).
- **`angle`** *(float, rad)* — fast-axis angle from `+x`.  Or
  `angle_deg` (4.7+) for degree input.

The Jones matrix is `R(θ) · diag(1, exp(-i φ)) · R(-θ)` under
LumenAiry's $e^{-i\omega t}$ convention (the slow axis is delayed
by $\phi$), matching the QWP-at-45° → RHCP behaviour in §1.

### `apply_half_wave_plate`, `apply_quarter_wave_plate`

```python
apply_half_wave_plate(field, angle=0.0, *, angle_deg=None)
apply_quarter_wave_plate(field, angle=0.0, *, angle_deg=None)
```

Convenience wrappers around `apply_waveplate(field, π, angle)`
and `apply_waveplate(field, π/2, angle)`.  Same `_deg` aliases
as `apply_waveplate`.

### `apply_rotator`

```python
apply_rotator(field, angle) -> JonesField
```

Polarization rotator (e.g. Faraday rotator).  Rotates the
polarization state by `angle` (rad) without changing its
ellipticity.  Jones matrix `[[c, -s], [s, c]]`.

---

## Polarized sources

These functions take a **scalar amplitude distribution** (from
`create_gaussian_beam`, `create_top_hat_beam`, etc.) and lift it
into a `JonesField` with the requested polarization state.  They
do not allocate new amplitude — the scalar field is the
spatial envelope.

### `create_linear_polarized`

```python
create_linear_polarized(scalar_field, dx, angle=0.0, dy=None)
```

`Ex = E·cos(angle)`, `Ey = E·sin(angle)`.  `angle = 0` → x-polarized,
`π/2` → y-polarized, `π/4` → diagonal.

### `create_circular_polarized`

```python
create_circular_polarized(scalar_field, dx, handedness='right', dy=None)
```

`Ex = E/√2`, `Ey = ±i·E/√2`.

- `handedness='right'` (default) — `+i` (right-circular, `Ey`
  leads `Ex`).
- `handedness='left'` — `-i`.

### `create_elliptical_polarized`

```python
create_elliptical_polarized(scalar_field, dx,
                            ellipticity=0.0, orientation=0.0, dy=None)
```

General elliptical state, parameterised by:

- **`ellipticity`** *(rad)* — `χ`, the polarization-ellipse
  ellipticity angle.  `0` = linear, `±π/4` = circular.
- **`orientation`** *(rad)* — `ψ`, the major-axis angle from `+x`.

Jones vector `[cos(ψ) cos(χ) − i sin(ψ) sin(χ); sin(ψ) cos(χ) + i cos(ψ) sin(χ)]`.

---

## Polarization analysis

### `stokes_parameters`

```python
stokes_parameters(field) -> dict
```

Returns `{'S0': ndarray, 'S1': ndarray, 'S2': ndarray, 'S3': ndarray}`,
each a 2-D array on the grid:

```
S0 =  |Ex|² + |Ey|²            (total intensity)
S1 =  |Ex|² − |Ey|²            (H − V)
S2 =  2·Re(Ex · Ey*)           (D − A)
S3 = −2·Im(Ex · Ey*)           (R − L; right-handed positive)
```

### `degree_of_polarization`

```python
degree_of_polarization(field) -> ndarray
```

`DOP = √(S1² + S2² + S3²) / S0`.  For fully-coherent single-source
fields DOP = 1 everywhere `S0 > 0`; values below 1 indicate
depolarization (partial coherence or depolarizing optics).

### `polarization_ellipse`

```python
polarization_ellipse(field) -> (orientation, ellipticity)
```

Per-pixel polarization-ellipse parameters:

- **`orientation`** *(ψ, rad, range [−π/2, π/2])* — major-axis
  angle from `+x`.
- **`ellipticity`** *(χ, rad, range [−π/4, π/4])* — `0` = linear,
  `±π/4` = circular, sign = handedness.

Computed via `tan(2ψ) = S2 / S1`, `sin(2χ) = S3 / √(S1² + S2² + S3²)`.

> **Branch / quadrant note (ψ).**  A naive `0.5 * np.arctan(S2/S1)`
> only resolves ψ modulo π/2 because `tan(2ψ)` has period π — it
> collapses the four (S1, S2) sign-quadrants onto one.
> `polarization_ellipse` internally uses `0.5 * np.arctan2(S2, S1)`,
> which recovers the full [−π/2, π/2] range from the signed (S1, S2)
> pair.  If you compute ψ yourself from a Stokes triplet, reach for
> `arctan2`, not `arctan`, or you will get the wrong major-axis
> direction whenever S1 < 0.

---

## Plotting helpers (in `lumenairy.plotting`)

| Function | What it does |
|---|---|
| `plot_stokes(jf, ...)` | 2×2 panel of the four Stokes parameters. |
| `plot_polarization_ellipses(jf, ...)` | Draw the polarization ellipse on a coarse grid overlaid on the intensity. |
| `plot_jones_pupil(jf, ...)` | Pupil-plane Jones display. |
| `compute_jones_pupil(...)` | Backing data for the above. |

---

## See also

- [[Function Reference Lenses]] — non-polarizing optics dispatched
  through `JonesField` methods.
- [[Function Reference Sources]] — scalar sources used as the
  amplitude envelope for polarized states.
- The `lumenairy.vector_diffraction` module
  (`richards_wolf_focus`, `debye_wolf_psf`) for high-NA vector
  focusing — see the [[Function Reference]] index.
- `validation/test_polarization.py` in the repo — round-trips for
  every element above (HWP at 22.5° rotates linear by 45°, QWP +
  linear ⇒ circular, polarizer extinction at orthogonal angle, …).
