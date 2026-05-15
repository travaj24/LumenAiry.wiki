# Function Reference — Sources

The `lumenairy.sources` module generates the input fields you
feed into propagators and lenses.  Every function returns a
complex `(N, N)` array plus the 1-D x/y coordinate arrays that
match it.  Energy is **power-normalised by default** (Gaussian and
mode-family beams) so `beam_power` returns 1 unless you scale
the output.

| You want… | Use |
|---|---|
| Bundle `E + dx + wavelength + source_point` with chainable `.propagate()` | [`Source`](#source) |
| Standard Gaussian beam (TEM₀₀) | [`create_gaussian_beam`](#create_gaussian_beam) |
| Hermite-Gaussian higher-order mode | [`create_hermite_gauss`](#create_hermite_gauss) |
| Laguerre-Gaussian (donut / OAM) mode | [`create_laguerre_gauss`](#create_laguerre_gauss) |
| Off-axis collimated source | [`create_tilted_plane_wave`](#create_tilted_plane_wave) |
| Diverging or converging spherical wave | [`create_point_source`](#create_point_source) |
| Several tilted plane waves at once | [`create_multi_field_sources`](#create_multi_field_sources) |
| Uniform / flat-top circular beam | [`create_top_hat_beam`](#create_top_hat_beam) |
| Annulus | [`create_annular_beam`](#create_annular_beam) |
| Single-mode fiber output | [`create_fiber_mode`](#create_fiber_mode) |
| Lambertian LED with sampled emission cone | [`create_led_source`](#create_led_source) |
| Ideal Bessel beam (`J₀` profile) | [`create_bessel_beam`](#create_bessel_beam) |
| Hermite or Laguerre polynomial values | [`hermite_physicist`](#hermite_physicist), [`laguerre_generalized`](#laguerre_generalized) |

---

## `Source`

```python
Source(E, dx, wavelength, source_point=(0.0, 0.0), name=None)
```

Dataclass that bundles the four pieces of state every propagator
wants — `E`, `dx`, `wavelength`, and `source_point` — and exposes
a chainable `.propagate(...)` method.  Factory classmethods (below)
wrap the scalar `create_*` helpers so you don't lose the metadata
on the way in.

**Attributes**

| Attribute | Description |
|---|---|
| `E` | Complex field on `(Ny, Nx)` grid (NumPy / CuPy / JAX). |
| `dx` | Sample spacing [m]. |
| `wavelength` | Vacuum wavelength [m]. |
| `source_point` | Object-plane location `(x, y)` [m]; used by the asymptotic / LG-tensor propagators, ignored by ASM / GBD / HFPI. |
| `name` | Optional human-readable label, threaded through descendants for trace-ability. |

**Properties**

- `shape` — `(Ny, Nx)`.

**Method**

```python
source.propagate(*, method='auto', z=None, prescription=None, **kwargs) -> Source
```

Dispatches through [`lumenairy.propagate`](Function-Reference-Propagation#propagate),
returns a fresh `Source` on the (possibly resampled) output plane.
Wavelength, `source_point`, and `name` are inherited, with
`->{method}` appended to `name` for trace-ability.  Pass
`output_dx=...` to change spacing through Fresnel / Fraunhofer
modes.

**Factory classmethods**

| Factory | Wraps | Notes |
|---|---|---|
| `Source.gaussian(w0, N, dx, wavelength, x0=0, y0=0, source_point=(0,0), name=None, use_gpu=False)` | `create_gaussian_beam` | `w0` is the 1/e² **intensity** radius (translated internally to `σ = w0/√2`). |
| `Source.plane_wave(N, dx, wavelength, angle_x=0, angle_y=0, amplitude=1.0, source_point=(0,0), name=None)` | `create_tilted_plane_wave` | |
| `Source.point_source(N, dx, wavelength, x0=0, y0=0, z0=0, amplitude=1.0, name=None)` | `create_point_source` | `source_point` is set from `(x0, y0)`. |
| `Source.top_hat(diameter, N, dx, wavelength, x0=0, y0=0, source_point=(0,0), name=None)` | `create_top_hat_beam` | |
| `Source.fiber_mode(mode_field_diameter, N, dx, wavelength, x0=0, y0=0, na=0.12, source_point=(0,0), name=None)` | `create_fiber_mode` | |

```python
import lumenairy as la
src = la.Source.gaussian(w0=1e-3, N=512, dx=5e-6, wavelength=1.31e-6,
                         name='collimated probe')
focused = src.propagate(method='asm', z=0.2)        # -> Source('...->asm')
psf_plane = focused.propagate(method='gbd', prescription=lens)
print(psf_plane.name)   # 'collimated probe->asm->gbd'
```

The bare `create_*` helpers below still work and return
`(E, x, y)` — `Source` is purely an ergonomic wrapper for callers
who want to chain.

### GUI source-type strings → Python API cross-walk

The Designer GUI's Element Table "source" row uses short string
identifiers for source types.  The Designer's `to_source(N, dx)`
method (in `lumenairy.ui.model`) maps each to one of the Python
factories below; the table is the canonical mapping:

| GUI string | Python factory | Notes |
|---|---|---|
| `plane_wave` | `Source.plane_wave` (`create_tilted_plane_wave`) | optionally clipped to entrance pupil |
| `gaussian` | `Source.gaussian` (`create_gaussian_beam`) | `w0 = beam_diameter_mm / 2` |
| `gaussian_aperture` | `Source.gaussian` (`create_gaussian_beam`) | `w0 = sigma_mm` (sigma is the 1/e amplitude radius, equal to $w_0$) |
| `point_source` | `Source.point_source` (`create_point_source`) | `z0 = -object_distance_mm` (diverging by sign convention) |
| `top_hat` | `Source.top_hat` (`create_top_hat_beam`) | `diameter = top_hat_diameter_mm` |
| `fiber_mode` | `Source.fiber_mode` (`create_fiber_mode`) | `mode_field_diameter = fiber_mfd_um` |
| `emitter_array` | tiled superposition of `Source.gaussian` instances | grid driven by `emitter_nx × emitter_ny`, pitch `emitter_pitch_mm`, per-emitter `w0 = emitter_waist_mm` |

There is no top-level `create_emitter_array` factory; the GUI
emits a sum-of-Gaussians directly (see `SourceDefinition.to_source`
in `lumenairy/ui/model.py`).  If you need a scriptable emitter
array, copy that mapping or build a small wrapper that loops
`create_gaussian_beam` over the actuator grid and sums the
fields.

---

## `PropagationResult`

```python
PropagationResult(field, dx, wavelength, z=None, method=None,
                  history=None, metadata=None)
```

Dataclass returned by `propagate(..., return_result=True)` and by
`Source.propagate()` (the bare `propagate(...)` and legacy
`angular_spectrum_propagate(...)` default to a raw ndarray for
backward compatibility — pass `return_result=True` to get this
container instead).

**Attributes**

| Attribute | Description |
|---|---|
| `field` | Exit-plane complex field on the *output* grid. |
| `dx` | Sample spacing on the **output** grid (= input `dx` for grid-preserving propagators; = `output_dx` for Fresnel-MFT, Fraunhofer-MFT, and other grid-changing modes). |
| `wavelength` | Vacuum wavelength threaded through. |
| `z` | Exit-plane `z` coordinate (when meaningful — `None` for grid-only operations). |
| `method` | Method label: `'asm'`, `'gbd'`, `'mhs:gbd'`, … |
| `history` | List of `(label, field, dx)` tuples for multi-stage propagators (MHS, multi-Z chains). |
| `metadata` | Free-form dict for propagator-specific extras (e.g. patch grid for MHS, beamlet count for GBD, RNG seed for HFPI). |

**Properties / methods**

- `result.shape` — `(Ny, Nx)`.
- `iter(result)` returns `(field, intermediates)` for the legacy
  `E, intermediates = propagate_through_system(...)` unpack.
- `intermediates` — shorthand for `[h[1] for h in history]`.
- `np.asarray(result)` returns `field` (via `__array__`).
- `result.to_source()` — drop back into a fresh `Source` for
  another `.propagate()` call.  Wavelength, output `dx`, and
  `name` (with method trace) carry over.

**Grid-preserving vs grid-changing propagators**

`PropagationResult.dx` always reflects the *output* sample
spacing.  Grid-preserving (`asm`, `gbd`, `mhs`, near-field
Huygens-Fresnel): equals input `dx`.  Grid-changing (`fresnel`,
`fresnel_mft`, `fraunhofer`, `fraunhofer_mft`): equals the
computed or requested output `dx`.  When chaining via
`Source.propagate(method='fresnel_mft', z=z, output_dx=new_dx)`
the returned `Source` carries `new_dx` so the next call sees the
correct pitch.

```python
import lumenairy as la
src = la.Source.gaussian(w0=1e-3, N=512, dx=5e-6, wavelength=1.31e-6)
res = la.propagate(src.E, method='fresnel_mft', z=0.1,
                   wavelength=1.31e-6, dx=5e-6, output_dx=1e-6,
                   return_result=True)
print(res.method, res.dx, res.shape)   # 'fresnel_mft' 1e-06 (512, 512)
src2 = res.to_source()                  # ready for next propagate
```

**Note on this page as the consolidated home.**  Earlier wiki
revisions described `Source` and `PropagationResult` separately in
[Physics I §6](Physics-I-Foundations#6-data-contracts-field-and-result)
and [Physics II Appendix A](Physics-II-Sources#appendix-a-the-source-dataclass),
sometimes with subtly different field tables.  This page is the
single source of truth — the physics chapters now cross-link here
rather than re-declaring the schema.

---

## `create_gaussian_beam`

```python
create_gaussian_beam(N, dx, sigma, wavelength=None, x0=0, y0=0,
                     use_gpu=False)
```

Fundamental Gaussian beam (TEM₀₀) at the waist with flat phase.

- **`N`** *(int or `(Ny, Nx)`)* — grid size.
- **`sigma`** *(float, m)* — field standard deviation.  Note this
  is `σ`, not the more common `w₀` — relate them via
  `w₀ = σ · √2`.
- **`wavelength`** *(float, optional, m)* — currently unused
  (the field is returned at the waist with flat phase); reserved
  for future-curvature support.
- **`x0`, `y0`** *(float, m)* — beam centre offset.
- **`use_gpu`** *(bool)* — return a CuPy array.

**Returns** `(E, x, y)` — the complex field, plus the 1-D `x`
and `y` coordinate arrays for convenience.  Like the rest of the
source helpers in this module, you can ignore the coordinate
arrays with `E, _, _ = lm.create_gaussian_beam(...)`.

---

## `create_hermite_gauss`

```python
create_hermite_gauss(N, dx, w0, wavelength, m=0, n=0, x0=0, y0=0)
```

Hermite-Gaussian mode `HG_mn` at the waist:

```
E_mn(x, y) = C_mn · H_m(√2 x / w₀) · H_n(√2 y / w₀) · exp(-(x²+y²)/w₀²)
```

The implementation includes the standard power-normalisation
prefactor `C_mn = sqrt(2/(π m! n! 2^(m+n))) / w₀`; the schematic
above omits it for readability.  The integrated power
$\int |E_{mn}|^2 \,dx\,dy = 1$ (modulo grid roundoff).

- **`w0`** *(float, m)* — beam waist (1/e² **intensity** radius).
- **`m`, `n`** *(int)* — transverse mode indices.  `(0, 0)` =
  fundamental Gaussian.

Returns `(E, x, y)`.

---

## `create_laguerre_gauss`

```python
create_laguerre_gauss(N, dx, w0, wavelength, p=0, l=0, x0=0, y0=0)
```

Laguerre-Gaussian mode `LG_pl`, complex-valued (carries OAM):

```
E_pl(r, θ) = C_pl · (r√2/w₀)^|l| · L_p^|l|(2r²/w₀²)
              · exp(-r²/w₀²) · exp(i l θ)
```

The implementation includes the power-normalisation prefactor
`C_pl = sqrt(2 p! / (π (p + |l|)!)) / w₀`; the schematic above
omits it for readability.  Integrated power
$\int |E_{p\ell}|^2 \,r\,dr\,d\theta = 1$ (modulo grid roundoff).

- **`p`** *(int)* — radial index (number of radial nodes).
- **`l`** *(int)* — azimuthal index / topological charge / OAM.
  Sign of `l` determines the helicity of the spiral phase.

Returns `(E, x, y)`.

---

## `create_tilted_plane_wave`

```python
create_tilted_plane_wave(N, dx, wavelength,
                         angle_x=0.0, angle_y=0.0,
                         *, angle_x_deg=None, angle_y_deg=None,
                         amplitude=1.0, dy=None)
```

Collimated beam arriving at field angles `(angle_x, angle_y)` from
the optical axis.  Linear phase ramp across the pupil:

```
E(x, y) = A · exp(i k₀ (sin(angle_x)·x + sin(angle_y)·y))
```

`angle_x` / `angle_y` are radians; pass `angle_x_deg` /
`angle_y_deg` (4.7+) for degree input (mutually exclusive with
the radian forms).  The standard input for off-axis imaging
studies — feed it through `apply_real_lens` and compare
exit-pupil OPD or PSF to the on-axis case.  Returns `(E, x, y)`.

---

## `create_point_source`

```python
create_point_source(N, dx, wavelength, x0=0.0, y0=0.0, z0=0.0,
                    amplitude=1.0, dy=None)
```



Spherical wave evaluated on the grid plane at `z = 0` from a point
at `(x0, y0, z0)`.  The sign of `z0` selects diverging vs converging:

```
r = √((x-x0)² + (y-y0)² + z0²)
E(x, y) = A · exp(+i k₀ r) / r       if z0 ≤ 0   (diverging)
E(x, y) = A · exp(-i k₀ r) / r       if z0 >  0  (converging)
```

- `z0 < 0` — source **before** the grid; wavefront at `z = 0` is
  *diverging* (positive curvature), the classical outgoing spherical
  wave under LumenAiry's `exp(-iωt)` time convention.
- `z0 > 0` — focus **after** the grid; wavefront at `z = 0` is
  *converging* (negative curvature), with sign flip to give an
  incoming wave that focuses at `z = z0` after free-space propagation.
- `z0 = 0` — `1/r` in-plane profile (the central pixel is clamped to
  a finite floor); rarely the right tool — prefer a non-zero `z0`.

> Before 4.8 (this fix) the formula used `exp(+i k₀ r)` for both
> signs of `z0` and produced a diverging wave even when the caller
> requested converging.  Code that relied on the broken `z0 > 0`
> branch will now actually converge — review downstream tests.

Returns `(E, x, y)`.

---

## `create_multi_field_sources`

```python
create_multi_field_sources(N, dx, wavelength, field_angles,
                           amplitude=1.0, dy=None)
```

Convenience batch wrapper around `create_tilted_plane_wave`.

- **`field_angles`** — sequence where each element is either a
  scalar (interpreted as `angle_y`) or `(angle_x, angle_y)`.

Returns `(sources, x, y)` where `sources` is a list of
`(E, angle_x, angle_y)` — note the different return shape from
the scalar source helpers.

---

## `create_top_hat_beam`

```python
create_top_hat_beam(N, dx, diameter, wavelength=None, x0=0, y0=0)
```

Uniform-intensity circular beam (flat-top); zero outside the
specified diameter.  Power-normalised.

- **`wavelength`** *(reserved)* — currently unused on this purely
  spatial profile; the kwarg exists so the call signature mirrors
  the wavelength-dependent factories.  Pass `wavelength=None` (the
  default) or your simulation wavelength; either is accepted and
  ignored.  Future versions may use it to thread wavelength
  metadata into `Source` wrappers.

Returns `(E, x, y)`.

## `create_annular_beam`

```python
create_annular_beam(N, dx, outer_diameter, inner_diameter,
                    wavelength=None, x0=0, y0=0)
```

Donut / annulus — uniform between the inner and outer diameters,
zero elsewhere.  Power-normalised.  Same `wavelength`-is-reserved
caveat as `create_top_hat_beam`.  Returns `(E, x, y)`.

---

## `create_fiber_mode`

```python
create_fiber_mode(N, dx, mode_field_diameter, wavelength,
                  x0=0, y0=0, na=0.12)
```

Single-mode-fiber output, modelled as a Gaussian with
`w₀ = MFD / 2`.

- **`mode_field_diameter`** *(float, m)* — the 1/e² **intensity**
  diameter.
- **`na`** *(float, default 0.12)* — informational only; the
  near-field profile is determined entirely by MFD.

Returns `(E, x, y)`.

---

## `create_led_source`

```python
create_led_source(N, dx, diameter, divergence_angle, wavelength,
                  x0=0, y0=0)
```

Lambertian LED with both spatial and angular extent.

- **`diameter`** *(float, m)* — emitting-area diameter.
- **`divergence_angle`** *(float, rad)* — half-angle of the
  emission cone.

Returns a **4-tuple** `(E, source_angles, x, y)` — note this is
*not* the standard `(E, x, y)` shape of the scalar source helpers.
`E` is the spatial-envelope (uniform disk); `source_angles` is a
list of `(angle_x, angle_y)` samples covering the divergence cone
(~21 samples in 3 rings, uniform-solid-angle weighting that already
absorbs the Lambertian $\cos\theta$ Jacobian); feed them through
`koehler_image` or `extended_source_image` to compute the
partially-coherent field at a target plane.  Destructure with
`E, source_angles, x, y = la.create_led_source(...)` — using the
3-tuple form `E, x, y = ...` will fail at runtime.

---

## `create_bessel_beam`

```python
create_bessel_beam(N, dx, wavelength, cone_angle, x0=0, y0=0)
```

Idealised Bessel beam: `E ∝ J₀(k·sin(cone_angle)·r)`.  In practice
produced by an axicon or annular aperture; this function gives the
analytic profile.  Returns `(E, x, y)`.

---

## Polynomial helpers

These are also exported in case you need them directly (e.g. for
custom mode-decomposition work).

### `hermite_physicist`

```python
hermite_physicist(n, x)
```

Evaluates the physicist's Hermite polynomial `H_n(x)` via the
three-term recurrence

```
H_0(x) = 1,  H_1(x) = 2x,
H_n(x) = 2x H_{n-1}(x) - 2(n-1) H_{n-2}(x)
```

`x` may be a scalar or ndarray.

### `laguerre_generalized`

```python
laguerre_generalized(p, l_abs, x)
```

Generalised Laguerre polynomial `L_p^|l|(x)` via:

```
L_0^l(x) = 1,  L_1^l(x) = 1 + l - x,
L_k^l(x) = ((2k-1+l-x) L_{k-1}^l - (k-1+l) L_{k-2}^l) / k
```

`p` is the radial index (integer ≥ 0); `l_abs` is `|l|`.

---

## See also

- [[Function Reference Lenses]] — what to do with a generated
  field once it hits a lens.
- `validation/test_sources.py` in the repo — round-trip tests
  for every source above (orthogonality of HG/LG modes, far-field
  consistency of fiber/Gaussian, etc.).
