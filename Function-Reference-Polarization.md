# Function Reference — Polarization & Jones Calculus

The `lumenairy.elements.polarization` module (re-exported at the
top level — `lumenairy.JonesField` and friends all resolve) extends
LumenAiry's scalar field model to **vector** (polarized) fields.  The core abstraction
is the [`JonesField`](#jonesfield) class, which carries two complex
2-D arrays (`Ex`, `Ey`) plus the same grid metadata as a scalar
field, and exposes propagation, lens, and aperture methods that
dispatch the underlying scalar functions to each component.

**What a Jones field is, in plain terms.** A *scalar* field tracks one
complex number per pixel — the amplitude and phase of a single wave.
A `JonesField` tracks *two*: the `x` and `y` components of the electric
field's wiggle direction.  That extra component is exactly what lets it
represent **polarization** — whether the light wobbles back and forth
along a line, traces out a circle, or sweeps an ellipse as it travels.
Think of the two components as two knobs you can dial independently:
their relative amplitude sets the *shape's aspect ratio* and their
relative phase sets *how the two wiggles are timed* (and therefore the
handedness).  Non-polarizing optics — lenses, apertures, free space —
treat both knobs identically and never mix them.  Polarizers, waveplates
and beam splitters are precisely the elements that *do* mix them.

Conventions:

- Time dependence $e^{-i\omega t}$ (matches the rest of the library).  This
  sign choice fixes which way "time runs" in the phase, and therefore
  which circular handedness counts as positive — every formula below is
  internally consistent with it (in particular the waveplate's
  $e^{-i\phi}$ slow-axis delay and the $S_3 = -2 \mathrm{Im}(E_x E_y^\ast)$ Stokes sign
  are mutually pinned to it).
- Right-handed circular polarization $= (1, +i)/\sqrt{2}$ (looking *into*
  the source) — $E_y$ leads $E_x$ by $\pi/2$.
- Stokes ordering $(S_0, S_1, S_2, S_3) = (I, Q, U, V)$ with right-circular $= +V$.
- Angles measured from $+x$, counter-clockwise.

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
| Split into two orthogonal polarization ports | [`apply_polarizing_beam_splitter`](#apply_polarizing_beam_splitter) |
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

- `intensity()` — $|E_x|^2 + |E_y|^2$ per pixel.
- `power()` — integrated intensity × pixel area.
- `copy()` — deep copy.

**Analysis (bound methods)**

The three module-level analyzers below are also exposed as bound
methods, so a pipeline can chain straight off a propagate call without
round-tripping through the module-level API:

- `stokes_parameters()` — bound form of
  [`stokes_parameters`](#stokes_parameters); returns the
  `{'S0', 'S1', 'S2', 'S3'}` dict.
- `degree_of_polarization()` — bound form of
  [`degree_of_polarization`](#degree_of_polarization).
- `polarization_ellipse()` — bound form of
  [`polarization_ellipse`](#polarization_ellipse); returns
  `(orientation, ellipticity)`.

So `jf.propagate(z, wl).stokes_parameters()` is equivalent to
`lm.stokes_parameters(jf.propagate(z, wl))`.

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
are faster (the second hits the H cache).  Adjust the threshold by
setting the class attribute `JonesField._BATCH_PROPAGATE_MIN_N`
directly if you need to.

> **Note.**  The in-source docstring still references a helper
> `set_jones_batch_threshold` to tune this; no such function exists in
> the package — set the `_BATCH_PROPAGATE_MIN_N` class attribute as
> shown above (the docstring is stale, the attribute is read at
> runtime).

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
  metasurface-style elements).  Both index layouts of the callable's
  output are accepted: the canonical `(2, 2, Ny, Nx)` *and* the
  `(Ny, Nx, 2, 2)` layout that `np.meshgrid`-based callables produce
  naturally (the latter is transposed internally via `np.moveaxis`).

This is the low-level primitive every other polarization element is
built on — `apply_polarizer`, the waveplates, and `apply_rotator` all
construct a `(2, 2)` matrix and call through here.  For a *rigorous*,
non-thin polarization-altering grating or an anisotropic / liquid-
crystal layer — where the per-order Jones response must come from a
full electromagnetic solve rather than a hand-written matrix — reach
for the RCWA path instead: see
[`rcwa_jones_1d` / `rcwa_jones_2d` and
`jones_retardance_diattenuation`](Function-Reference-RCWA) in the
[[Function Reference RCWA]] page.

### `apply_polarizer`

```python
apply_polarizer(field, angle=0.0, *, angle_deg=None) -> JonesField
```

Ideal linear polarizer with transmission axis at `angle` (rad,
from $+x$).  It implements the projection matrix

$$\begin{bmatrix} c^2 & cs \\ cs & s^2 \end{bmatrix}.$$

Pass `angle_deg=...` for degree input;
`angle` and `angle_deg` are mutually exclusive — exactly one must
be set.

### `apply_waveplate`

```python
apply_waveplate(field, retardance, angle=0.0,
                 *, retardance_deg=None, angle_deg=None)
    -> JonesField
```

Linear retarder with arbitrary phase retardance between fast and
slow axes.

- **`retardance`** *(float, rad)* — `π/2` = QWP, `π` = HWP.  Or
  pass `retardance_deg` in degrees (`90` = QWP, `180` = HWP).
- **`angle`** *(float, rad)* — fast-axis angle from `+x`.  Or
  `angle_deg` for degree input.

Under LumenAiry's $e^{-i\omega t}$ convention (the slow axis is delayed
by $\phi$), the Jones matrix is

$$R(\theta) \mathrm{diag}(1, e^{-i\phi}) R(-\theta),$$

matching the QWP-at-45° → RHCP behaviour in §1.

**Physically**, a waveplate is a slab of birefringent crystal whose
"fast" axis lets one polarization component slip slightly ahead of the
other.  The matrix reads right-to-left as a three-step recipe: rotate
the field into the crystal's own axis frame ($R(-\theta)$ ), delay the slow
component relative to the fast one by $\phi$ ($\mathrm{diag}(1, e^{-i\phi})$ ), then
rotate back out to the lab frame ($R(\theta)$ ).  Concretely:

- A **quarter-wave plate** ($\phi = \pi/2$) with its fast axis at 45° turns
  linear light into circular — the two components, started in phase,
  end up a quarter-cycle out of step, so the E-vector spirals.
- A **half-wave plate** ($\phi = \pi$) at angle $\theta$ mirror-flips a linear
  polarization about the fast axis, rotating it by $2\theta$.  That is why
  the test suite's HWP at 22.5° rotates linear light by exactly 45°
  (see the validation round-trips listed under [See also](#see-also)).

### `apply_half_wave_plate`

```python
apply_half_wave_plate(field, angle=0.0, *, angle_deg=None)
```

Convenience wrapper around `apply_waveplate(field, π, angle)`.  Same
`_deg` aliases as `apply_waveplate`.

### `apply_quarter_wave_plate`

```python
apply_quarter_wave_plate(field, angle=0.0, *, angle_deg=None)
```

Convenience wrapper around `apply_waveplate(field, π/2, angle)`.  Same
`_deg` aliases as `apply_waveplate`.

### `apply_rotator`

```python
apply_rotator(field, angle) -> JonesField
```

Polarization rotator (e.g. Faraday rotator).  Rotates the
polarization state by `angle` (rad) without changing its
ellipticity.  The Jones matrix is

$$\begin{bmatrix} c & -s \\ s & c \end{bmatrix}.$$

### `apply_polarizing_beam_splitter`

```python
apply_polarizing_beam_splitter(field, angle=0.0, *,
                               angle_deg=None,
                               extinction_ratio=None)
    -> (transmitted, reflected)
```

Split a field into the **two orthogonally-polarized output ports** of a
polarizing beam splitter (PBS).  The *transmitted* port carries the
linear polarization along the transmission axis (`angle`, the "p"
component); the *reflected* port carries the orthogonal polarization
(`angle + 90°`, the "s" component).

> **Returns a TUPLE of two new `JonesField`s** — this is the one element
> on the page that does **not** mutate in place.  It operates on
> independent copies of the input, so the original `field` is left
> untouched.  Bind both ports: `t, r = lm.apply_polarizing_beam_splitter(jf)`.

- **`angle`** *(float, rad)* — transmission-axis (p) angle from `+x`.
  Pass `angle_deg` for degrees; the two are mutually exclusive and must
  agree if both are given (same `_deg` rule as the other elements).
- **`extinction_ratio`** *(float, optional)* — finite polarization
  extinction ratio, i.e. the **wanted : unwanted power ratio** in each
  port, modelling a real PBS's leakage.  `None` (default) is an ideal
  PBS (infinite extinction).  A value of, say, `1000` lets `1/1001` of
  the wrong polarization's power leak into each port.  Must be positive;
  a non-positive value raises `ValueError`.

For an ideal PBS the two ports are complementary projections, so **power
is conserved exactly, per pixel**:

$$|E_t|^2 + |E_r|^2 = |E_{\mathrm{in}}|^2.$$

A finite `extinction_ratio` still conserves power *between* the two ports
— it just moves a small wanted/unwanted fraction across.

> **Physically**, a PBS is a cube (or plate) that sends one linear
> polarization straight through and kicks the orthogonal one off at 90°.
> Where a [`apply_polarizer`](#apply_polarizer) *discards* the rejected
> component, a PBS *keeps both* and hands you the two halves on separate
> ports — the natural primitive for balanced detection, interferometer
> arms, and polarization-diversity receivers.  The reflected port is
> returned in the **same lab `(x, y)` basis** as the input (no
> handedness flip); if your reflection geometry needs the mirror
> coordinate flip, apply it to the returned reflected port yourself.

---

## Polarized sources

These functions take a **scalar amplitude distribution** (from
`create_gaussian_beam`, `create_top_hat_beam`, etc.) and lift it
into a `JonesField` with the requested polarization state.  They
reuse the scalar field as the **spatial envelope** and only apply the
polarization weighting on top of it — `Ex` and `Ey` are the same
envelope scaled by the appropriate (possibly complex) Jones weights, so
the *shape* of the beam is preserved while the *polarization* is set.
(New component arrays are allocated for the weighted result; the scalar
array is not modified in place.)

### `create_linear_polarized`

```python
create_linear_polarized(scalar_field, dx, angle=0.0, dy=None)
```

The components are

$$E_x = E\cos(\mathrm{angle}), \qquad E_y = E\sin(\mathrm{angle}).$$

`angle = 0` → x-polarized, `π/2` → y-polarized, `π/4` → diagonal.

### `create_circular_polarized`

```python
create_circular_polarized(scalar_field, dx, handedness='right', dy=None)
```

The components are

$$E_x = E/\sqrt{2}, \qquad E_y = \pm i E/\sqrt{2}.$$

- `handedness='right'` (default) — $+i$ (right-circular, $E_y$
  leads $E_x$).
- `handedness='left'` — $-i$.

### `create_elliptical_polarized`

```python
create_elliptical_polarized(scalar_field, dx,
                            ellipticity=0.0, orientation=0.0, dy=None)
```

General elliptical state, parameterised by:

- **`ellipticity`** *(rad)* — $\chi$, the polarization-ellipse
  ellipticity angle.  `0` = linear, `±π/4` = circular.
- **`orientation`** *(rad)* — $\psi$, the major-axis angle from $+x$.

The Jones vector is

$$\begin{bmatrix} \cos\psi\cos\chi - i\sin\psi\sin\chi \\ \sin\psi\cos\chi + i\cos\psi\sin\chi \end{bmatrix}.$$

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

**What these mean physically.**  The Stokes parameters are what a
sequence of *real measurements* would give — each one is a difference of
intensities you could read off a power meter:

- **`S0`** — total power (no filter).
- **`S1`** — how much more power passes a **horizontal** vs a
  **vertical** polarizer.
- **`S2`** — the same comparison for **+45° vs −45°** diagonal
  polarizers.
- **`S3`** — the excess of **right- over left-circular** light (measured
  with a quarter-wave plate followed by a polarizer).

They are the bridge between the complex Jones picture — which a detector
can never see directly, because detectors respond to intensity, not to
`Ex` and `Ey` phases — and the intensities you can actually measure.
A further advantage: unlike `Ex`/`Ey`, the Stokes parameters are
defined as *averages of intensities*, so they remain meaningful for
partially coherent light, where no single Jones vector exists.

### `degree_of_polarization`

```python
degree_of_polarization(field) -> ndarray
```

The degree of polarization is

$$\mathrm{DOP} = \frac{\sqrt{S_1^2 + S_2^2 + S_3^2}}{S_0}.$$

For fully-coherent single-source
fields DOP = 1 everywhere `S0 > 0`; values below 1 indicate
depolarization (partial coherence or depolarizing optics).

**What it answers.**  DOP is "what fraction of the light has a definite,
well-defined polarization ellipse?"  A laser — or any single coherent
source — gives DOP = 1 everywhere there is power.  A DOP below 1 means
the polarization is partly randomized: you have summed mutually
incoherent beams, or passed the light through a depolarizing scatterer.
Because **every `JonesField` here is a single coherent field**, DOP will
come out as 1 wherever `S0 > 0`; a value below 1 is therefore a useful
*red flag* that you have averaged incoherent fields somewhere upstream
rather than a property of any one Jones field.

### `polarization_ellipse`

```python
polarization_ellipse(field) -> (orientation, ellipticity)
```

Per-pixel polarization-ellipse parameters:

- **`orientation`** *(ψ, rad, range [−π/2, π/2])* — major-axis
  angle from `+x`.
- **`ellipticity`** *(χ, rad, range [−π/4, π/4])* — `0` = linear,
  `±π/4` = circular, sign = handedness.

Computed via

$$\tan(2\psi) = \frac{S_2}{S_1}, \qquad \sin(2\chi) = \frac{S_3}{\sqrt{S_1^2 + S_2^2 + S_3^2}}.$$

**When to reach for it.**  Use `polarization_ellipse` when you want the
*geometric* picture — the tilt ($\psi$) and the fatness ($\chi$) of the
ellipse the E-vector traces at each pixel — rather than the four Stokes
numbers.  $\chi$ near $0$ means nearly **linear**; $\chi$ near $\pm\pi/4$ means
nearly **circular**; and the **sign of $\chi$ is the handedness**.  It is
the exact inverse of [`create_elliptical_polarized`](#create_elliptical_polarized):
feed its $(\psi, \chi)$ output back into that constructor and you recover the
same state.

> **Branch / quadrant note ($\psi$).**  A naive `0.5 * np.arctan(S2/S1)`
> only resolves $\psi$ modulo $\pi/2$ because $\tan(2\psi)$ has period $\pi$ — it
> collapses the four $(S_1, S_2)$ sign-quadrants onto one.
> `polarization_ellipse` internally uses `0.5 * np.arctan2(S2, S1)`,
> which recovers the full $[-\pi/2, \pi/2]$ range from the signed $(S_1, S_2)$
> pair.  If you compute $\psi$ yourself from a Stokes triplet, reach for
> `arctan2`, not `arctan`, or you will get the wrong major-axis
> direction whenever $S_1 < 0$.

---

## Plotting helpers (in `lumenairy.plotting`)

| Function | What it does |
|---|---|
| `plot_stokes(jf, ...)` | 2×2 panel of the four Stokes parameters. |
| `plot_polarization_ellipses(jf, ...)` | Draw the polarization ellipse on a coarse grid overlaid on the intensity. |
| `plot_jones_pupil(jf, ...)` | Pupil-plane Jones display. |
| `compute_jones_pupil(...)` | Backing data for the above. |

### Jones-pupil Stokes / DOP helpers

A *Jones pupil* is the full `2×2` transfer matrix at each spatial point
(shape `(Ny, Nx, 2, 2)`, e.g. from `compute_jones_pupil`).  Two
pure-NumPy helpers turn it into the Stokes / DOP maps that back the
plots above:

| Function | What it does |
|---|---|
| `jones_pupil_to_stokes_unpolarized(J)` | Per-pixel Stokes maps `{'S0','S1','S2','S3'}` for an **unpolarized input** (the Mueller column-0 / intensity-average of the x- and y-input outputs), under the library's $S_3 = -2 \mathrm{Im}(E_x E_y^\ast)$ sign. |
| `stokes_to_dop(stokes)` | Per-pixel `{'DOP','DOLP','DOCP'}` from a Stokes dict: $\mathrm{DOP} = \sqrt{S_1^2+S_2^2+S_3^2}/S_0$, $\mathrm{DOLP} = \sqrt{S_1^2+S_2^2}/S_0$, $\mathrm{DOCP} = \lvert S_3\rvert/S_0$. |

> These two are **not re-exported at the top level** — import them from
> `lumenairy.elements.polarization` (e.g.
> `from lumenairy.elements.polarization import jones_pupil_to_stokes_unpolarized`).
> Collapsing a Jones pupil to a single Stokes image requires *choosing*
> an input polarization; `jones_pupil_to_stokes_unpolarized` makes the
> canonical unpolarized-input choice for you.

---

## See also

- [[Function Reference Lenses]] — non-polarizing optics dispatched
  through `JonesField` methods.
- [[Function Reference Sources]] — scalar sources used as the
  amplitude envelope for polarized states.
- The `lumenairy.propagators.vector_diffraction` module
  (`richards_wolf_focus`, `debye_wolf_psf`) — also available at the top
  level as `lm.richards_wolf_focus` / `lm.debye_wolf_psf` — provides
  **native high-NA vector focusing** via the Richards-Wolf integral,
  returning the full vectorial `(Ex, Ey, Ez)` near focus (including the
  longitudinal `Ez` component the paraxial per-component dispatch cannot
  model).  The amplitude prefactor is $-i k/(2\pi f)\cdot e^{+ikf}$ (amplitude
  scales as $1/f$, on-axis phase $+ikf$, consistent with the library's
  $e^{+ikz}$ forward-prop sign under $e^{-i\omega t}$), and the focal
  grid pitch is FFT-fixed at $\lambda f / (N_{\mathrm{focal}} \cdot dx_{\mathrm{pupil}})$ regardless of any
  user-supplied `dx_focal`.  This — together with the companion vector
  diffraction utilities (`propagate_vector_hfpi_freespace_aperture`,
  `VectorPathBundle`, `strehl_vector`, `coupling_efficiency_vector`, and
  the `vector_projection` flag on `apply_vector_aperture_diffraction`) —
  is the supported path for high-NA / longitudinal-field work, not an
  external tool.
- [[Function Reference RCWA]] — for **rigorous** (non-thin) polarization-
  altering gratings and anisotropic / liquid-crystal layers:
  `rcwa_jones_1d` / `rcwa_jones_2d` give the per-order Jones reflection
  and `jones_retardance_diattenuation` extracts the equivalent retarder
  parameters from a solved Jones matrix.  Use these when a hand-written
  `apply_jones_matrix` is not enough because the element's Jones response
  must come from a full electromagnetic solve.
- `validation/test_polarization.py` in the repo — round-trips for
  every element above (HWP at 22.5° rotates linear by 45°, QWP +
  linear ⇒ circular, polarizer extinction at orthogonal angle, …).
