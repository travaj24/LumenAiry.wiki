# Function Reference — Sources

The `lumenairy.sources` module generates the input fields you
feed into propagators and lenses.  Every function returns a
complex `(N, N)` array plus the 1-D x/y coordinate arrays that
match it.

**What is a "source"?**  A source is the *starting light field* —
the complex amplitude (brightness **and** phase) sampled on a
square pixel grid at one plane (typically the beam waist), before
any optic has touched it.  Think of it as the photograph of the
wavefront you hand the rest of the library.  Pick the factory that
matches the physical emitter you are modelling — a laser →
[`create_gaussian_beam`](#create_gaussian_beam), a fibre tip →
[`create_fiber_mode`](#create_fiber_mode), an LED →
[`create_led_source`](#create_led_source) — generate the
`(E, x, y)` field, then hand `E` to a propagator or a lens.

**A note on normalisation.**  Mode-family beams (Hermite- and
Laguerre-Gaussian) are **power-normalised by default**
(`normalize='power'`), so `beam_power` returns 1.  The fundamental
[`create_gaussian_beam`](#create_gaussian_beam), however, defaults
to **unit-peak amplitude** (`normalize='peak'`) — its peak value is
1, not its integrated power.  Pass `normalize='power'` to the
Gaussian factory whenever you want it to match the HG/LG energy
convention.  (The flat-top and annular factories are
power-normalised; the fibre factory inherits the Gaussian's
**unit-peak** default — it wraps `create_gaussian_beam` without
overriding `normalize`; the plane-wave, point-source, and Bessel
factories carry whatever `amplitude` you ask for and are not
re-scaled.)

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
| Coherent annulus (deterministic ring field) | [`create_annular_beam`](#create_annular_beam) |
| Single-mode fiber output | [`create_fiber_mode`](#create_fiber_mode) |
| Extended LED with sampled emission cone (incoherent) | [`create_led_source`](#create_led_source) |
| Ideal Bessel beam (`J₀` profile) | [`create_bessel_beam`](#create_bessel_beam) |
| Partially-coherent Gaussian-Schell beam | [`create_gaussian_schell_source`](#partial-coherence-sources) |
| Partially-coherent source with a custom intensity profile | [`create_schell_model_source`](#partial-coherence-sources) |
| Spatially-**incoherent** ring source | [`create_annular_incoherent_source`](#partial-coherence-sources) |
| The mutual-coherence-function container itself | [`PartialCoherenceMCF`](#partialcoherencemcf) (alias `MCF`) |
| Hermite or Laguerre polynomial values | [`hermite_physicist`](#hermite_physicist), [`laguerre_generalized`](#laguerre_generalized) |

---

## `Source`

```python
Source(E, dx, wavelength, source_point=(0.0, 0.0), name=None, dy=None)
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
| `dx` | Sample spacing along x [m]. |
| `dy` | Sample spacing along y [m]; defaults to `dx` for square grids (set in `__post_init__`).  Carries the anamorphic y-pitch through the `Source → propagate → PropagationResult` chain (v4.13.0). |
| `wavelength` | Vacuum wavelength [m]. |
| `source_point` | Object-plane location `(x, y)` [m]; used by the asymptotic / LG-tensor propagators, ignored by ASM / GBD / HFPI. |
| `name` | Optional human-readable label, threaded through descendants for trace-ability. |

**Properties**

- `shape` — `(Ny, Nx)`.

**Method**

```python
source.propagate(*, method='auto', z=None, prescription=None, **kwargs) -> Source
```

Dispatches through [`lumenairy.propagate`](Function-Reference-Propagation#smart-dispatch-propagate),
returns a fresh `Source` on the (possibly resampled) output plane.
Wavelength, `source_point`, and `name` are inherited, with
`->{method}` appended to `name` for trace-ability.  Pass
`output_dx=...` to change the x-spacing through Fresnel / Fraunhofer
modes, and `output_dy=...` to set a distinct y-pitch on an
anamorphic output grid (parallels `output_dx`; falls through to the
input `dy` when omitted).

**Factory classmethods**

| Factory | Wraps | Notes |
|---|---|---|
| `Source.gaussian(w0, N, dx, wavelength, x0=0, y0=0, source_point=(0,0), name=None, use_gpu=False)` | `create_gaussian_beam` | `w0` is the 1/e² **intensity** radius (translated internally to `σ = w0/√2`). |
| `Source.plane_wave(N, dx, wavelength, angle_x=0, angle_y=0, amplitude=1.0, source_point=(0,0), name=None)` | `create_tilted_plane_wave` | |
| `Source.point_source(N, dx, wavelength, x0=0, y0=0, z0=0, amplitude=1.0, name=None)` | `create_point_source` | `source_point` is set from `(x0, y0)`. |
| `Source.top_hat(diameter, N, dx, wavelength, x0=0, y0=0, source_point=(0,0), name=None)` | `create_top_hat_beam` | |
| `Source.fiber_mode(mode_field_diameter, N, dx, wavelength, x0=0, y0=0, na=0.12, source_point=(0,0), name=None)` | `create_fiber_mode` | |
| `Source.gaussian_schell(*, N, dx, wavelength, w0, sigma_g, n_realizations=16, return_kind='ensemble', ...)` | [`create_gaussian_schell_source`](#partial-coherence-sources) | **Does not return a `Source`** — returns the raw `(ensemble, dx, dy, wavelength)` 4-tuple (or a `PartialCoherenceMCF`). |
| `Source.schell_model(*, N, dx, wavelength, intensity_profile, coherence_length, n_realizations=16, return_kind='ensemble', ...)` | [`create_schell_model_source`](#partial-coherence-sources) | Same partial-coherence return contract (ensemble tuple / `PartialCoherenceMCF`). |

> **The two partial-coherence classmethods break the `Source`
> invariant on purpose.**  Every other `Source.*` factory returns a
> `Source` wrapping a *2-D* field.  `gaussian_schell` and
> `schell_model` instead return the raw `(ensemble, dx, dy,
> wavelength)` 4-tuple (a *3-D* `(n_realizations, Ny, Nx)` stack) by
> default, or a [`PartialCoherenceMCF`](#partialcoherencemcf) when
> `return_kind='mcf'`.  A single coherent `Source` cannot hold a
> partial-coherence ensemble, so the abstraction is dropped honestly
> rather than silently broken.  `source_point` / `name` are accepted
> for API symmetry but unused on the ensemble path.  Unpack with
> `ens, dx, dy, wl = Source.gaussian_schell(...)` and wrap each
> realisation yourself if you want per-draw `Source` objects.

**Signature migration (v4.15+).**  The 5 coherent `Source.*`
classmethods and `create_led_source` adopted a canonical
*keyword-only* form — `Source.gaussian(*, N, dx, wavelength, w0,
...)` and `create_led_source(N, dx, wavelength, *, diameter=...,
divergence_angle=...)`.  The pre-v4.15 positional forms (e.g.
`Source.gaussian(w0, N, dx, wavelength)`) still work but emit a
`DeprecationWarning` (scheduled for removal in v5.0).  Migrate
positional callers to keyword arguments; see the
[[Migration-Guide]] for the full mapping.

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
identifiers for source types.  The Designer's
`to_source(N, dx_m, *, epd_m=0.0)` method (on `SourceDefinition`
in `lumenairy.ui.model`) maps each to one of the Python factories
below; the table is the canonical mapping.  The second positional
is `dx_m` (metres); the keyword-only `epd_m` is the entrance-pupil
diameter used by the `plane_wave` branch to clip the field to the
pupil (`epd_m > 0`), and is ignored by the other source types:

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
                  history=None, metadata=<empty dict>,
                  intermediates=None, dy=None)
```

Dataclass returned by `propagate(..., return_result=True)` and by
`Source.propagate()`.  The bare `propagate(...)` and
`angular_spectrum_propagate(...)` default to a raw ndarray; pass
`return_result=True` to get this container instead.

> **Where it lives.**  `PropagationResult` is defined in
> `lumenairy/propagators/result.py`, *not* in the sources module —
> if you grep `sources/` for it you will not find it.  It is
> documented here only because this page is the single schema home
> for the field/grid contract; the propagators chapter cross-links
> back rather than re-declaring it.

**Attributes**

| Attribute | Description |
|---|---|
| `field` | Exit-plane complex field on the *output* grid. |
| `dx` | Sample spacing on the **output** grid along x (= input `dx` for grid-preserving propagators; = `output_dx` for Fresnel-MFT, Fraunhofer-MFT, and other grid-changing modes). |
| `dy` | Sample spacing on the output grid along y; defaults to `dx` (set in `__post_init__`).  Anamorphic Fresnel / Fraunhofer / SAS kernels return a distinct `dy_out` that is threaded here (v4.13.0). |
| `wavelength` | Vacuum wavelength threaded through. |
| `z` | Exit-plane `z` coordinate (when meaningful — `None` for grid-only operations). |
| `method` | Method label: `'asm'`, `'gbd'`, `'mhs:gbd'`, … |
| `history` | List of `(label, field, dx)` tuples for multi-stage propagators (MHS, multi-Z chains). |
| `metadata` | Free-form dict for propagator-specific extras (e.g. patch grid for MHS, beamlet count for GBD, RNG seed for HFPI).  Defaults to an **empty dict** (via `default_factory`), not `None`. |
| `intermediates` | Legacy shorthand `[h[1] for h in history]`; auto-derived from `history` in `__post_init__` if not supplied. |

**Properties / methods**

- `result.shape` — `(Ny, Nx)`.
- `result.dx_out` / `result.dy_out` — alias properties for `dx` /
  `dy`, matching the `E_out, dx_out, dy_out` naming the
  tuple-returning kernels use.
- `result.labels()` — the ordered list of plane labels from
  `history` (`[]` when there is no history).
- `iter(result)` returns `(field, intermediates)` so the
  `E, intermediates = propagate_through_system(...)` two-tuple unpack
  keeps working.
- `intermediates` — shorthand for `[h[1] for h in history]`.
- `np.asarray(result)` returns `field` (via `__array__`).
- `result.to_source()` — drop back into a fresh `Source` for
  another `.propagate()` call.  Wavelength, output `dx`, `dy`, and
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

**This page is the source of truth for the `Source` and
`PropagationResult` schemas.**  The physics chapters cross-link
here rather than re-declaring the field tables.

---

## `create_gaussian_beam`

```python
create_gaussian_beam(N, dx, wavelength, *, sigma,
                     x0=0, y0=0, use_gpu=False, dy=None,
                     normalize='peak', dtype=None)
```

Fundamental Gaussian beam (TEM₀₀) at the waist with flat phase.
This is the bread-and-butter laser source — the lowest-order mode
a clean laser cavity produces, a smooth bell-shaped spot that stays
bell-shaped as it propagates (only its width and curvature change).

> **`σ` vs `w₀` — the width that trips everyone up.**  This factory
> takes `σ` (sigma), the *statistician's* width of the **field**.
> Optical engineers and datasheets quote `w₀`, the beam radius
> where the **intensity** (field *squared*) has fallen to `1/e²` of
> its peak.  Because intensity squares the field, the two differ by
> `√2`:
> $$ w_0 = \sigma\sqrt{2}. $$
> So if a datasheet gives you a beam *diameter* `D`, use
> `sigma = (D/2)/√2`.  When in doubt, prefer
> [`Source.gaussian(w0=...)`](#source), which takes the engineer's
> `w₀` directly and converts to `σ` internally.

- **`N`** *(int or `(Ny, Nx)`)* — grid size.
- **`dx`** *(float, m)* — grid pitch along x.
- **`wavelength`** *(float, m)* — vacuum wavelength.
- **`sigma`** *(float, m, keyword-only)* — field standard deviation.
  Note this is `σ`, not the more common `w₀` — relate them via
  `w₀ = σ · √2`.
- **`x0`, `y0`** *(float, m)* — beam centre offset.
- **`dy`** *(float, optional)* — grid pitch along y; defaults to `dx`.
- **`use_gpu`** *(bool)* — allocate on CuPy if available.
- **`normalize`** *(`'peak'` / `'power'` / `'none'`)* — output
  scaling.  `'peak'` returns a unit-peak-amplitude field;
  `'power'` returns a unit-integrated-power field matching
  `create_hermite_gauss` / `create_laguerre_gauss` defaults.
- **`dtype`** *(`np.complex64` / `np.complex128` / `None`)* —
  output complex precision.  `None` (default) inherits from
  `DEFAULT_COMPLEX_DTYPE` (set via `set_default_complex_dtype` or
  scoped with `lumenairy_context(complex_dtype=...)`).  Explicit
  `dtype=np.complex64` halves the RAM footprint and ~doubles FFT
  throughput at the cost of ~6 nm OPD precision floor.

**Returns** `(E, x, y)` — the complex field, plus the 1-D `x`
and `y` coordinate arrays for convenience.  Like the rest of the
source helpers in this module, you can ignore the coordinate
arrays with `E, _, _ = lm.create_gaussian_beam(...)`.

All other `create_*` factories in this module follow the same
`dtype=None` convention.  See the [global precision
control](#global-precision-and-the-lumenairy_context-manager) section
near the bottom of this page for the relationship between the
factory-level kwarg and `lumenairy_context(complex_dtype=...)`.

---

## `create_hermite_gauss`

```python
create_hermite_gauss(N, dx, w0, wavelength, m=0, n=0,
                     x0=0, y0=0, dy=None,
                     normalize='power', dtype=None)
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
create_laguerre_gauss(N, dx, w0, wavelength, p=0, l=0,
                      x0=0, y0=0, dy=None,
                      normalize='power', dtype=None)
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
                         amplitude=1.0, dy=None,
                         *, angle_x_deg=None, angle_y_deg=None,
                         dtype=None)
```

Collimated beam arriving at field angles `(angle_x, angle_y)` from
the optical axis.  Linear phase ramp across the pupil:

```
E(x, y) = A · exp(i k₀ (sin(angle_x)·x + sin(angle_y)·y))
```

`angle_x` / `angle_y` are radians; pass `angle_x_deg` /
`angle_y_deg` for degree input (mutually exclusive with the
radian forms).  The standard input for off-axis imaging studies —
feed it through `apply_real_lens` and compare exit-pupil OPD or
PSF to the on-axis case.  Returns `(E, x, y)`.

---

## `create_point_source`

```python
create_point_source(N, dx, wavelength, x0=0.0, y0=0.0, z0=0.0,
                    amplitude=1.0, dy=None, dtype=None)
```

Spherical wave evaluated on the grid plane at `z = 0` from a point
at `(x0, y0, z0)`.  The sign of `z0` selects diverging vs converging
under LumenAiry's `exp(-iωt)` time convention:

```
r = √((x-x0)² + (y-y0)² + z0²)
E(x, y) = A · exp(+i k₀ r) / r       if z0 ≤ 0   (diverging)
E(x, y) = A · exp(-i k₀ r) / r       if z0 >  0  (converging)
```

- `z0 < 0` — source **before** the grid; the wavefront at `z = 0`
  is *diverging* (positive curvature), the classical outgoing
  spherical wave.
- `z0 > 0` — focus **after** the grid; the wavefront at `z = 0` is
  *converging* (negative curvature), the incoming wave that
  focuses at `z = z0` after free-space propagation.
- `z0 = 0` — `1/r` in-plane profile (the central pixel is clamped
  to a finite floor); rarely the right tool — prefer a non-zero
  `z0` for a well-defined spherical wavefront.

> **Picturing the sign.**  Think of `z0` as where the point *lives*
> relative to your grid.  **Negative `z0`** = a bulb sitting
> *behind* the screen, so its light fans **out** as it reaches the
> grid (diverging — the everyday outgoing spherical wave).
> **Positive `z0`** = the grid already carries the *converging*
> wavefront a perfect lens would imprint to bring the light to a
> focus a distance `z0` in **front** of it.  The `exp(+ikr)` vs
> `exp(-ikr)` flip is just the bookkeeping for outgoing vs incoming
> under LumenAiry's `exp(-iωt)` clock.  Keep `|z0| ≫ dx` (the code
> warns below that) or the central pixel sits on the `1/r`
> singularity and dominates the power integral.

Returns `(E, x, y)`.

---

## `create_multi_field_sources`

```python
create_multi_field_sources(N, dx, wavelength, field_angles,
                           amplitude=1.0, dy=None, dtype=None)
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
create_top_hat_beam(N, dx, wavelength, *, diameter,
                    x0=0, y0=0, dy=None, dtype=None)
```

Uniform-intensity circular beam (flat-top); zero outside the
specified diameter.  Power-normalised.

- **`wavelength`** *(float, m — required positional)* — currently
  **unused** on this purely spatial profile (it does not affect the
  returned field), but it is still a **required positional
  argument**, validated as positive-finite by `_validate_grid_params`.
  Pass your simulation wavelength.  Do **not** pass `wavelength=None` —
  there is no default and `None` fails validation.  (The kwarg exists
  so the call signature mirrors the wavelength-dependent factories;
  future versions may use it to thread wavelength metadata into
  `Source` wrappers.)
- **`dy`** *(float, optional)* — grid pitch along y; defaults to
  `dx` (square grid).  Added in v4.10 so anamorphic grids thread a
  distinct y-pitch through this factory.

Returns `(E, x, y)`.

## `create_annular_beam`

```python
create_annular_beam(N, dx, wavelength, *,
                    outer_diameter, inner_diameter,
                    x0=0, y0=0, dy=None, dtype=None)
```

Donut / annulus — uniform between the inner and outer diameters,
zero elsewhere.  Power-normalised.  `dy=None` defaults to `dx`
(v4.10).  Same required-positional-`wavelength` caveat as
`create_top_hat_beam` (validated, but unused on this spatial-only
profile — pass your wavelength, not `None`).  Returns `(E, x, y)`.

> **Coherent vs incoherent ring — don't confuse the two.**  This
> factory returns the **deterministic, coherent** annular field
> (one fixed phase across the ring).  For a *spatially incoherent*
> ring — every pixel an independent random phase, the classic
> off-axis illuminator used in partial-coherence imaging — reach
> for [`create_annular_incoherent_source`](#partial-coherence-sources)
> instead.  Note also the argument convention differs: this
> coherent factory takes **diameters** (`outer_diameter`,
> `inner_diameter`); the incoherent twin takes **radii**
> (`inner_radius`, `outer_radius`).

---

## `create_fiber_mode`

```python
create_fiber_mode(N, dx, wavelength, *, mode_field_diameter,
                  x0=0, y0=0, na=0.12, dtype=None)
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
create_led_source(N, dx, wavelength, *, diameter, divergence_angle,
                  dy=None, x0=0, y0=0, dtype=None)
```

Extended LED-style source with both spatial and angular extent.
The canonical signature is keyword-only for the physical parameters
(`wavelength` in the 3rd positional slot, since v4.14.2); the legacy
positional form `create_led_source(N, dx, diameter, divergence_angle,
wavelength, ...)` still works for one release with a
`DeprecationWarning` (see [[Migration-Guide]]).

- **`diameter`** *(float, m)* — emitting-area diameter.
- **`divergence_angle`** *(float, rad)* — half-angle of the
  emission cone.

> **Why an LED needs a *list of angles* at all.**  Unlike a laser,
> an LED is **spatially incoherent** — every point on its face
> emits independently and over a spread of directions.  You cannot
> capture that with one coherent field.  Instead you sample several
> illumination directions (`source_angles`), propagate each one
> coherently, and **sum the resulting intensities** (not the
> fields).  The returned angle list is precisely the recipe for
> that incoherent sum.  This is the same idea that motivates the
> [partial-coherence factories](#partial-coherence-sources) below.

Returns a **4-tuple** `(E, source_angles, x, y)` — note this is
*not* the standard `(E, x, y)` shape of the scalar source helpers.
`E` is the spatial envelope (uniform disk); `source_angles` is a
list of `(angle_x, angle_y)` samples covering the divergence cone:
**37 samples in 3 concentric rings (`1 + 6 + 12 + 18` for the fixed
`n_ring = 3`)**, sampled **uniformly over the divergence cone with
unit weight**.  This models a **uniform-radiance disk in angle, NOT
a true Lambertian ($I \sim \cos\theta$) emitter** — the weighting
does *not* absorb a $\cos\theta$ Jacobian.  For a genuine Lambertian
profile, weight each returned angle by
$\cos\!\big(\sqrt{a_x^2 + a_y^2}\big)$ in the downstream
integration.  Feed `source_angles` through `koehler_image` or
`extended_source_image` (each defaults every angle to unit weight)
to compute the partially-coherent field at a target plane.
Destructure with `E, source_angles, x, y = la.create_led_source(...)` —
the 3-tuple form `E, x, y = ...` will fail at runtime.

---

## `create_bessel_beam`

```python
create_bessel_beam(N, dx, wavelength, cone_angle,
                   x0=0, y0=0, dy=None, dtype=None)
```

Idealised Bessel beam: $E \propto J_0\big(k\sin(\text{cone\_angle})\,r\big)$.
In practice produced by an axicon or annular aperture; this
function gives the analytic profile.

- **`cone_angle`** *(float, rad)* — the half-angle of the Bessel
  cone.  Must lie in the open interval $(0, \pi/2)$; values outside
  it raise `ValueError` (≤ 0 gives a flat DC field, ≥ π/2 is
  grazing / evanescent and non-propagating).
- **`dy`** *(float, optional)* — grid pitch along y; defaults to
  `dx` (v4.10).

> **Why reach for a Bessel beam.**  It is the textbook
> *non-diffracting* beam: its bright central core keeps the **same
> width over a long range** instead of spreading like a Gaussian.
> Use it when you need a long, thin, depth-of-focus-extended spot —
> light-sheet microscopy, optical trapping, long-range alignment.
> The `cone_angle` sets how steeply the constituent plane waves
> converge onto the axis: a **larger** angle gives a **tighter,
> brighter** core but a **shorter** non-diffracting range.
> Physically it is realised with an axicon (cone lens) or a thin
> annular aperture — exactly the two recipes this analytic profile
> stands in for.

Returns `(E, x, y)`.

---

## Partial-coherence sources

The factories above all produce a **single coherent field** — one
fixed phase relationship locked across the whole grid.  Real beams
are rarely that pure.  They are also rarely *fully* incoherent
(every pixel rattling independently).  Most sit **in between**,
described by a **coherence length** `σ_g` telling you how far apart
two points can be and still "vibrate together".  A
**Gaussian-Schell** beam is the standard tractable model of that
in-between regime:

- `σ_g → ∞` recovers an ordinary **coherent** Gaussian (one mode);
- `σ_g → 0` recovers a fully **incoherent** disk (every pixel
  independent).

These factories return an **ensemble** of random realisations by
default — you propagate each one through a coherent propagator and
average the *intensities* (see
[`propagate_ensemble`](Function-Reference-Propagation#propagate_ensemble)) —
**or** you ask for `return_kind='mcf'` to get the
[mutual-coherence function](#partialcoherencemcf) directly.

> The downstream analysis-side consumers (`koehler_image`,
> `extended_source_image`) live under `analysis/coherence.py`.  For
> the full coherent-mode / MCF treatment see the
> [[Partial-Coherence-Sources]] page; this section is the source
> generation summary.

All three are exported at the top level
(`lumenairy.create_gaussian_schell_source`, …) and share a common
**keyword-only** signature and return contract.

### `create_gaussian_schell_source`

```python
create_gaussian_schell_source(*, N, dx, wavelength, w0, sigma_g,
                              n_realizations=16, dy=None, seed=None,
                              dtype=None, return_kind='ensemble',
                              max_full_N=64, n_modes=None,
                              energy_threshold=0.99)
```

Gaussian intensity envelope (`1/e²` intensity radius `w0`) with a
Gaussian coherence kernel
$\mu(r_1, r_2) = \exp\!\big(-|r_1 - r_2|^2 / (2\sigma_g^2)\big)$.

- **`w0`** *(float, m)* — Gaussian `1/e²` intensity radius of the
  beam envelope.
- **`sigma_g`** *(float, m)* — transverse coherence length; must be
  `> 0`.  `sigma_g ≫ w0` → coherent limit; `sigma_g ≪ dx` →
  incoherent limit.
- **`n_realizations`** *(int, default 16)* — number of independent
  ensemble draws.
- **`return_kind`** *(`'ensemble'` / `'mcf'`, default `'ensemble'`)*.
- **`max_full_N` / `n_modes` / `energy_threshold`** — forwarded to
  [`PartialCoherenceMCF.from_ensemble`](#partialcoherencemcf) on the
  `'mcf'` path (dense vs modal storage, Karhunen-Loève truncation
  rank).  No-ops on the `'ensemble'` path.

**Returns** — with `return_kind='ensemble'` (default): the 4-tuple
`(E_ensemble, dx, dy, wavelength)` where `E_ensemble` is a
`(n_realizations, Ny, Nx)` complex array.  With `return_kind='mcf'`:
a [`PartialCoherenceMCF`](#partialcoherencemcf).  (This 4-tuple /
MCF contract replaced the pre-v4.15.1 single-field `(E, x, y)`
return — see [[Migration-Guide]].)

### `create_schell_model_source`

```python
create_schell_model_source(*, N, dx, wavelength, intensity_profile,
                           coherence_length, n_realizations=16,
                           dy=None, seed=None, dtype=None,
                           return_kind='ensemble', max_full_N=64,
                           n_modes=None, energy_threshold=0.99)
```

Generic Schell-model source — like the Gaussian-Schell factory but
you supply the intensity profile yourself.  The MCF factorises as
$J(r_1, r_2) = \sqrt{I(r_1)\,I(r_2)}\;\mu(r_1 - r_2)$ with the
Gaussian coherence kernel
$\mu(\Delta r) = \exp\!\big(-|\Delta r|^2 / (2\,\text{coherence\_length}^2)\big)$.

- **`intensity_profile`** *(ndarray `(N, N)`, real ≥ 0)* — the
  time-averaged source intensity, your shape of choice.
- **`coherence_length`** *(float, m)* — Gaussian transverse
  coherence length; must be `> 0`.

Same `(ensemble, dx, dy, wavelength)` / `PartialCoherenceMCF`
return contract as `create_gaussian_schell_source`.

### `create_annular_incoherent_source`

```python
create_annular_incoherent_source(*, N, dx, wavelength,
                                 inner_radius, outer_radius,
                                 n_realizations=16, dy=None,
                                 seed=None, dtype=None,
                                 return_kind='ensemble', max_full_N=64,
                                 n_modes=None, energy_threshold=0.99)
```

A spatially-**incoherent** ring source: the amplitude is the
unit-norm annular indicator, and **every pixel carries its own
independent uniform-`(-π, π)` phase** (coherence kernel ≈ a delta
function at the pixel scale).  This is the classic off-axis
illuminator used in partial-coherence imaging.

> **NOT the same as [`create_annular_beam`](#create_annular_beam).**
> That factory returns the **deterministic coherent** ring (one
> fixed phase).  This one is the **random-phase incoherent** twin.
> The argument units also differ: this factory takes **radii**
> (`inner_radius`, `outer_radius`); the coherent factory takes
> **diameters** (`inner_diameter`, `outer_diameter`).

- **`inner_radius`** *(float, m, ≥ 0)*, **`outer_radius`**
  *(float, m, > inner_radius)* — the annulus bounds.

Same `(ensemble, dx, dy, wavelength)` / `PartialCoherenceMCF`
return contract as the other two.

---

## `PartialCoherenceMCF`

The container returned by the three Schell-model factories when you
pass `return_kind='mcf'`.  Aliased at the top level as
`lumenairy.MCF` (`lumenairy/__init__.py`).  It holds the **mutual
coherence function**
$J(r_1, r_2) = \langle E(r_1)\, E^*(r_2)\rangle$ — the two-point
statistic that *is* partial coherence: its diagonal is the
intensity, and its normalised off-diagonal is how strongly any two
points stay in step.

Two storage forms are chosen automatically by
`from_ensemble()` based on grid size:

- **Full (dense)** — the `(Ny·Nx, Ny·Nx)` Hermitian matrix
  `J_full`, used when `Ny·Nx ≤ max_full_N²` (default `max_full_N =
  64`, i.e. up to `64 × 64` grids).  Exact; every two-point query
  reads the matrix directly.
- **Modal** — a coherent-mode decomposition (Mandel & Wolf §4.7;
  Wolf 1982, *JOSA* 72 343).  Stores the leading `K` eigenmodes and
  eigenvalues so that
  $J(r_1, r_2) \approx \sum_k \lambda_k\, \phi_k(r_1)\,\phi_k^*(r_2)$.
  `K` defaults to the smallest number of modes whose cumulative
  eigenvalue mass exceeds `energy_threshold` (the standard 99%
  Karhunen-Loève truncation).  Used for grids too large to store
  the dense `J`.

> **Intuition.**  Any partially-coherent beam can be written as an
> *incoherent sum of a few perfectly-coherent modes* — the
> coherent-mode decomposition.  A laser is one mode; a thermal
> source is hundreds; a Gaussian-Schell beam is a handful whose
> count grows as `w0/σ_g`.  Keeping only the top 99% of the
> eigenvalue mass is what makes a large MCF tractable.

**Attributes** — `shape` `(Ny, Nx)`, `dx`, `dy`, `wavelength`,
`J_full` (dense form), `modes` `(K, Ny, Nx)` and `eigenvalues`
`(K,)` (modal form), `n_realizations`.

**Construction / methods**

- `PartialCoherenceMCF.from_ensemble(ensemble, *, dx, dy, wavelength, max_full_N=64, n_modes=None, energy_threshold=0.99)`
  — build from an `(n_realizations, Ny, Nx)` ensemble; picks dense
  vs modal storage automatically.
- `mcf.intensity()` — the `(Ny, Nx)` intensity diagonal
  $I(r) = J(r, r)$.
- `mcf.coherence_at(ix1, iy1, ix2, iy2)` — the complex coherence
  factor $\mu = J(r_1, r_2)/\sqrt{I(r_1) I(r_2)}$ between two grid
  points; `|μ| ≤ 1` (Schwarz), `1` = fully coherent, `0` = fully
  incoherent.  Index order is `(ix, iy)` = (column, row).
- `mcf.coherent_modes()` — `(modes, eigenvalues)` of the
  coherent-mode decomposition (returned directly in modal storage;
  computed on demand via Hermitian eigendecomposition of `J_full`
  in the dense form).

> MCF-aware downstream propagators (coherent-mode / Hopkins-style
> MCF transport) are not yet shipped; the current
> `PartialCoherenceMCF` is for **inspection and analysis** —
> intensity, two-point coherence, mode extraction.  To *propagate*
> partial coherence today, use the ensemble path with
> [`propagate_ensemble`](Function-Reference-Propagation#propagate_ensemble).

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

## Global precision and the `lumenairy_context` manager

Every `create_*` factory takes a `dtype=None` kwarg.  The
resolution rules are uniform across the module:

| `dtype=` argument | Resulting field dtype |
|---|---|
| omitted / `None` | follows `DEFAULT_COMPLEX_DTYPE` (currently `np.complex128` by default) |
| `np.complex64` | `complex64`, regardless of the library default |
| `np.complex128` | `complex128`, regardless of the library default |
| anything else | `ValueError` |

For a single explicit call, the per-call kwarg is the cleanest way
to ask for a specific precision:

```python
E, x, y = la.create_gaussian_beam(
    N=4096, dx=2e-6, wavelength=1.55e-6, sigma=1e-3,
    dtype=np.complex64,
)
```

For a block of code that allocates many fields and runs propagation
at the same precision throughout, use the `lumenairy_context`
manager so the library's internal scratch buffers and the FFT
plan / ASM kernel caches also follow the chosen precision:

```python
with la.lumenairy_context(complex_dtype=np.complex64):
    E   = la.create_gaussian_beam(N=4096, dx=2e-6,
                                  wavelength=1.55e-6, sigma=1e-3)
    E_out = la.angular_spectrum_propagate(E, z=0.1,
                                          wavelength=1.55e-6, dx=2e-6)
# Outside the with: default complex128 restored automatically.
```

The context manager also restores on exception, and a process-wide
atexit hook (installed at first `import lumenairy`) restores the
import-time defaults on shutdown — so even a bare
`set_default_complex_dtype(np.complex64)` at the top of a
shell-launched script doesn't leak state into anything that runs
after it.  See [[Function-Reference-Memory#lumenairy_context]] for
the full set of knobs the context manager scopes (precision,
pyFFTW planner, FFT thread count, RAM budget, ASM cache caps).

---

## See also

- [[Function Reference Lenses]] — what to do with a generated
  field once it hits a lens.
- [[Function Reference Memory]] — `lumenairy_context`, RAM and FFT
  helpers that interact with the precision knob above.
- [[Partial-Coherence-Sources]] — the full coherent-mode / MCF
  treatment behind the [partial-coherence factories](#partial-coherence-sources)
  above, plus the analysis-side `koehler_image` /
  `extended_source_image` consumers.
- [[Migration-Guide]] — the v4.15+ keyword-only signature migration
  and the v4.15.1 Schell-factory return-shape change.
- `validation/sources/test_sources.py` in the repo — round-trip
  tests for every source above (orthogonality of HG/LG modes,
  far-field consistency of fiber/Gaussian, etc.).

---

*Verified against LumenAiry v5.14.3 (published on PyPI:
`pip install lumenairy`).  Python floor 3.10.  Source factories and
the partial-coherence subsystem checked against
`lumenairy/sources/core.py`, `lumenairy/propagators/result.py`, and
`lumenairy/ui/model.py`; round-trips covered by the
`validation/sources/` suite.*
