# Function Reference — Adaptive Optics

> **Current as of v5.14.3** (`pip install lumenairy`).  The AO module
> has been API-stable since v5.4; the signatures, defaults, and physics
> below are verified against the v5.14.3 source.

The [`lumenairy.analysis.ao`](https://github.com/travaj24/LumenAiry/blob/main/lumenairy/analysis/ao.py)
module is the closed-loop adaptive-optics layer for LumenAiry.

> **Module path.**  AO primitives live in `lumenairy.analysis.ao`
> -- they are an analysis / control layer, not a top-level element
> family.  Import them via the top-level package:
> `import lumenairy as la; la.DeformableMirror`.

**What adaptive optics is, in one breath.**  Turbulence (or a warm
optic, or a flexing mount) wrinkles the wavefront so the beam no longer
focuses to a tight spot — the same reason stars twinkle.  AO *measures*
those wrinkles with a wavefront sensor, then *bends a deformable mirror
to the opposite shape* so the two cancel and the spot sharpens back to
the diffraction limit.  This module gives you the three pieces of that
feedback loop: a mirror you can shape on command
([`DeformableMirror`](#deformablemirror)), a way to turn raw sensor
readings into a list of "how much of each aberration is present"
([`zernike_modal_basis`](#zernike_modal_basis) +
[`slope_to_modal`](#slope_to_modal)), and a controller that decides how
hard to push the mirror each frame ([`LeakyIntegrator`](#leakyintegrator)).
Two higher-level helpers — [`ao_closed_loop`](#ao_closed_loop) and
[`make_shack_hartmann_wfs`](#make_shack_hartmann_wfs) — wire those pieces
into a runnable loop so you rarely have to assemble them by hand.

It ships minimum-viable primitives that compose with the existing
wavefront-sensing
([`shack_hartmann`](Function-Reference-Analysis#shack_hartmann))
and turbulence-screen generator
([`generate_turbulence_screen`](Function-Reference#optical-elements-lumenairyelements))
into a single-conjugate AO simulation:

- A **deformable mirror** ([`DeformableMirror`](#deformablemirror)) on a
  Cartesian Gaussian-influence-function grid.
- A **slope-to-modal reconstructor** built on a Zernike basis
  ([`zernike_modal_basis`](#zernike_modal_basis) and
  [`slope_to_modal`](#slope_to_modal)).
- A **leaky integrator** control law
  ([`LeakyIntegrator`](#leakyintegrator)).

Two pieces of jargon recur throughout:

- $r_0$ **(the Fried parameter)** measures how bad the turbulence is: it
  is the diameter of a telescope that turbulence would blur down to the
  same resolution as a perfect telescope of that size.  Larger $r_0$ =
  calmer air, gentler wrinkles.  The relevant difficulty knob is the
  ratio $D/r_0$ of pupil diameter to $r_0$ — a small ratio is easy
  ($r_0/D \gtrsim 0.05$ converges in tens of frames), a large ratio
  needs more actuators and modes.
- A **Shack-Hartmann sensor** is an array of tiny lenslets, like a grid
  of survey stakes laid across the pupil.  Each lenslet focuses its
  patch of the wavefront to a spot; if that patch is tilted, the spot
  shifts off-centre.  The grid of spot shifts *is* the slope map the
  reconstructor turns back into aberrations.

For multi-DM, laser-guide-star, or tomographic AO, reach for the
HCIPy ecosystem.  This module is sized for single-DM ground-based
AO demos, AO-coursework projects, and the wavefront-control layer of
high-contrast-imaging pipelines.

## Quick chooser

| You want… | Use |
|---|---|
| Gaussian-influence-function DM with N actuators on a grid | [`DeformableMirror`](#deformablemirror) |
| Apply a DM phase to a field | [`DeformableMirror.apply`](#deformablemirror) / [`apply_dm`](#apply_dm) |
| Build a Zernike-basis slope-to-modal reconstructor | [`zernike_modal_basis`](#zernike_modal_basis) |
| Reconstruct modal coefficients from SH slopes | [`slope_to_modal`](#slope_to_modal) |
| Closed-loop temporal filter (gain + leak) | [`LeakyIntegrator`](#leakyintegrator) |
| Run a closed loop on a known disturbance (one call) | [`ao_closed_loop`](#ao_closed_loop) |
| Realistic SH-WFS measurement inside the loop | [`make_shack_hartmann_wfs`](#make_shack_hartmann_wfs) |
| Full end-to-end SH-WFS + DM closed loop, under the hood | [appendix below](#appendix-hand-rolled-end-to-end-loop) |

---

## `ao_closed_loop`

This is the recommended entry point.  For the common case of "given a
known phase disturbance and a DM, run a closed loop and return the
residual", `ao_closed_loop` wraps the canonical leaky-integrator
control law into a single call — it handles the residual recomputation,
the modal-to-zonal `fit_phase` projection, the command accumulation, and
(optionally) a realistic sensor in the loop.  You almost never need to
assemble the loop by hand; the [appendix](#appendix-hand-rolled-end-to-end-loop)
shows what it does internally.

```python
ao_closed_loop(phase_disturbance, *, dm, dx,
               n_iterations=10, gain=0.5, leak=0.0,
               wavelength=633e-9, wfs=None,
               tol=None, return_history=False)
```

**The four boxes and what flows between them.**  Read the loop as a
pipeline that runs once per frame:

> aberrated field → **WFS** (residual phase → measured phase) →
> **reconstructor / fit** (measured phase → DM command increment) →
> **integrator** (increment → smoothed accumulated command) →
> **DM** (command → phase that is *subtracted* from the next frame's
> residual).

Each pass nudges the mirror a little closer to the negative of the
disturbance, and the residual shrinks frame by frame.

```python
import lumenairy as la
import numpy as np

dm = la.DeformableMirror(n_actuators=9, pitch=0.025, dx=1e-3, N=128)
phase_disturbance = la.generate_turbulence_screen(128, 1e-3,
                                                    r0=0.10, seed=42)

# Default = pure integrator (leak=0), ideal phase sensing (wfs=None).
residual = la.ao_closed_loop(
    phase_disturbance, dm=dm, dx=1e-3,
    n_iterations=10, gain=0.5,
)

# Leaky integrator + early-stop tolerance + per-iteration history.
residual, history = la.ao_closed_loop(
    phase_disturbance, dm=dm, dx=1e-3,
    n_iterations=30, gain=0.5,
    leak=0.05,            # 5% leak per iteration
    tol=0.1,              # stop when residual RMS < 0.1 rad
    return_history=True,
)
print(f"converged in {len(history['rms_per_iter']) - 1} iterations")
print(f"residual RMS: {history['rms_per_iter'][-1]:.3f} rad")

# gain=0 is the open-loop fallback (for noise-only WFS characterisation).
# With leak=0 too, the DM command is frozen and the residual equals the
# disturbance minus the DM's pre-existing phase exactly.
residual_open = la.ao_closed_loop(
    phase_disturbance, dm=dm, dx=1e-3,
    n_iterations=10, gain=0.0,
)
```

| Parameter | Description |
|---|---|
| `phase_disturbance` | ``(Ny, Nx)`` phase disturbance to correct, in radians. |
| `dm` | The [`DeformableMirror`](#deformablemirror).  **Mutated in place** — on return `dm.command` holds the accumulated closed-loop command.  Call `dm.reset()` first for a fresh loop. |
| `dx` | Grid spacing [m].  Must match `dm.dx`.  Validated `> 0`. |
| `n_iterations` | Upper bound on closed-loop iterations (default 10).  Validated `>= 0`.  If `tol` fires first, the loop returns early. |
| `gain` | Loop gain, validated in ``[0, 2]`` (default 0.5).  See the [gain guidance](#leakyintegrator).  `gain=0` is the open-loop fallback (no new correction from the WFS each step). |
| `leak` | Per-iteration leak in ``[0, 1]`` (default 0.0 = pure integrator, bit-for-bit identical to the v5.2.3 behaviour).  Small positive leak prevents long-term command drift. |
| `wavelength` | Operating wavelength [m] (default 633 nm).  Used *only* to convert `history['rms_per_iter']` (radians) into `history['wfe_per_iter']` (meters of OPD). |
| `wfs` | Wavefront-sensor callable ``residual_phase -> measured_phase``.  **`None` (default) = ideal pass-through** (`measured = residual`).  Pass [`make_shack_hartmann_wfs(...)`](#make_shack_hartmann_wfs) for a realistic SH measurement.  A `wfs` that returns `None` signals a *missed measurement*: that frame's command update is skipped (the leak still applies if `leak > 0`). |
| `tol` | Residual-RMS early-stop threshold [rad], or `None` (default).  Checked on the initial sample too, so an already-converged input returns immediately. |
| `return_history` | If `True`, also return a per-iteration diagnostic dict (see below). |

**Returns.**  `residual_phase` — the ``(Ny, Nx)`` residual after the loop
terminates, equal to `phase_disturbance - dm.phase()`.  When
`return_history=True`, a `(residual, history)` tuple where `history` has
two keys, each an array of length `iterations_run + 1` (index 0 is the
initial state):

| History key | Meaning |
|---|---|
| `'rms_per_iter'` | RMS of the residual phase **in radians** at each iteration. |
| `'wfe_per_iter'` | The same RMS converted to **meters of OPD** via $\mathrm{rms}/(2\pi)\cdot\mathrm{wavelength}$ — i.e. wavefront error in physical path length. |

The control law applied each iteration is the leaky integrator (here
$\mathrm{fit}$ is the DM's least-squares projection
[`fit_phase`](#deformablemirror), and $g$ the gain):

$$
\mathrm{cmd}_{k+1}
= (1 - \mathrm{leak}) \mathrm{cmd}_k +
g\cdot\mathrm{fit}\bigl(\mathrm{wfs}(\mathrm{residual}_k)\bigr)
$$

Sign convention: phases follow `CONVENTIONS.md` Section 7 (positive OPD =
phase advance / wavefront leads the reference sphere; time convention
$\exp(-i\omega t)$ with forward propagation $\exp(+ikz)$ ).

See [`examples/11_ao_closed_loop.py`](https://github.com/travaj24/LumenAiry/blob/main/examples/11_ao_closed_loop.py)
for a worked Kolmogorov-screen + Shack-Hartmann demo.

---

## `make_shack_hartmann_wfs`

```python
make_shack_hartmann_wfs(*, subaperture_grid=8, noise_sigma_pixels=0.0,
                        modal_basis='zernike', n_modes=36,
                        rng_seed=None, dx_pupil=None,
                        wavelength=None, lenslet_focal=5e-3)
    -> Callable[[np.ndarray], np.ndarray]
```

**What it gives you.**  `ao_closed_loop`'s `wfs=None` default is an
*ideal* sensor: it hands the controller the true residual phase, as if
you could read the wavefront perfectly.  Real wavefront sensors don't
work that way — a Shack-Hartmann array only sees how much the wavefront
tilts inside each little lenslet, with finite resolution, calibration
offsets, and centroid noise.  `make_shack_hartmann_wfs` is the factory
that builds a *realistic* `wfs(residual) -> measured` closure wrapping
the real [`shack_hartmann`](Function-Reference-Analysis#shack_hartmann)
simulator + [`slope_to_modal`](#slope_to_modal) reconstructor into one
callable you drop straight into `ao_closed_loop(wfs=...)`.

Crucially, it performs the calibration that raw slopes require (see the
[slope-units note](#slope_to_modal)): on first call it captures a
**zero-phase reference centroid** (so a flat input maps to zero slope)
and a **unit-ramp `slope_scale`** (so the reconstructed coefficients have
the correct magnitude), caches both per lenslet geometry, masks
out-of-bounds (`NaN`) lenslets to the in-disk subset, and optionally adds
centroid noise.

```python
import lumenairy as la

dm = la.DeformableMirror(n_actuators=9, pitch=0.025, dx=1e-3, N=128)
screen = la.generate_turbulence_screen(128, 1e-3, r0=0.10, seed=42)

# Realistic SH sensor in the loop: 8x8 subapertures, 36 Zernikes,
# 0.2-pixel centroid noise, deterministic via rng_seed.
wfs = la.make_shack_hartmann_wfs(
    subaperture_grid=8, n_modes=36,
    noise_sigma_pixels=0.2, rng_seed=0,
    dx_pupil=1e-3, wavelength=633e-9,
)
residual, history = la.ao_closed_loop(
    screen, dm=dm, dx=1e-3,
    n_iterations=20, gain=0.4,
    wfs=wfs, return_history=True,
)
```

> This snippet shows the *wiring* — how to drop a realistic sensor into
> the loop via `wfs=`.  Achieving a clean RMS reduction with a real SH
> sensor depends on matching `subaperture_grid` / `n_modes` to the
> disturbance's spatial content and tuning `gain`; under-sampled
> subapertures or too few modes leave the loop fighting reconstruction
> aliasing.  Start from the ideal-sensor (`wfs=None`) loop to confirm
> the geometry, then add the SH sensor.

| Parameter | Description |
|---|---|
| `subaperture_grid` | Lenslets per axis on the SH array (default 8).  Maps to `shack_hartmann(n_lenslets=...)` and `zernike_modal_basis(n_lenslets=...)`.  Must be coarse enough that `lenslet_pitch >= 2·dx`. |
| `noise_sigma_pixels` | Gaussian centroid-noise sigma in detector-pixel units of the input grid (default 0.0 = noiseless).  Non-zero injects fresh noise each call (deterministic only when `rng_seed` is set). |
| `modal_basis` | Modal-basis identifier.  Only `'zernike'` is supported at v5.14.3; other values raise (`'karhunen_loeve'` is reserved for a future revision). |
| `n_modes` | OSA-indexed Zernike modes to reconstruct, starting at index 1 = tip (default 36, through 7th-order spherical aberration). |
| `rng_seed` | Seed for the noise RNG.  Set it for a fully deterministic closure; `None` (default) samples a fresh `default_rng()` per call. |
| `dx_pupil` | Pupil-grid spacing [m].  If `None`, assumes the residual fills a normalised `[-1, 1]` pupil (`dx = 2/N`).  Pass the real value when the residual lives on a physical grid. |
| `wavelength` | Wavelength [m] (default `None` → 633 nm).  Affects only the lenslet-focus FFT inside `shack_hartmann`; the reconstructed phase is wavelength-agnostic. |
| `lenslet_focal` | Lenslet focal length [m] (default 5e-3).  Sets the centroid-to-slope conversion `slope = centroid / lenslet_focal`. |

**Returns.**  A `wfs(residual: ndarray) -> measured: ndarray` closure.  It
requires a square (`Ny == Nx`) residual and reprojects the reconstructed
Zernike coefficients back onto the full pupil grid via
[`zernike_basis_matrix`](Function-Reference-Analysis), so `measured`
lives on the same grid as the input residual — exactly what
`ao_closed_loop` expects.

---

## `DeformableMirror`

```python
DeformableMirror(n_actuators, pitch, dx, N,
                  inter_actuator_coupling=0.15,
                  cache_basis='auto')
```

Gaussian-influence-function deformable mirror on a Cartesian
actuator grid.  Imparts a 2-D phase screen that's a weighted sum of
per-actuator Gaussian bumps:

$$
\phi(x, y)
= \sum_{ij} a_{ij} \exp\left(-\frac{(x - x_{ij})^2 + (y - y_{ij})^2}{2 \sigma_{IF}^2}\right)
$$

where $a_{ij}$ is the command vector, $(x_{ij}, y_{ij})$ is the
actuator-grid position, and $\sigma_{IF}$ is the influence-function
width derived from `inter_actuator_coupling`.

A real DM is a thin reflective membrane sitting
on a bed of actuators.  Pushing one actuator drags its neighbours up a
little, because the membrane is continuous — you cannot make a single
infinitely sharp spike.  Each actuator therefore contributes a smooth
Gaussian bump, and the mirror's surface is the sum of all of them.  The
practical consequence is a resolution limit: **the DM cannot reproduce
wrinkles finer than roughly the actuator pitch**, so it corrects the
low-and-mid-spatial-frequency part of an aberration and leaves the rest.

| Parameter | Description |
|---|---|
| `n_actuators` | Per-axis actuator count (square ``n_actuators × n_actuators`` grid). |
| `pitch` | Actuator spacing [m] on the DM. |
| `dx` | Wavefront-grid spacing [m] -- must match the pupil grid. |
| `N` | Pupil grid size (``N × N``). |
| `inter_actuator_coupling` | Cross-talk between neighbouring actuators (0 = perfectly localised, 1 = unlocalised).  Default 0.15 reproduces typical MEMS / piezoelectric DM behaviour.  Physically it is *how much of a poke leaks to the next actuator*: 0 would be an impossibly stiff membrane (isolated spikes), 1 an infinitely floppy one (one poke lifts the whole mirror).  Sets the bump width via $\sigma_{IF} = \mathrm{pitch}/\sqrt{-2\ln(\text{coupling})}$.  Wider coupling = smoother but lower-spatial-frequency correction. |
| `cache_basis` | ``'auto'``, ``True``, or ``False``.  Controls whether the ``(n_act, n_act, N, N)`` influence-function stack is pre-computed at init.  ``'auto'`` caches when the stack fits under 512 MB, otherwise computes per-actuator on demand.  Set ``True`` to force eager caching (fast `phase()` at the cost of memory — 8 GB for a 32×32 DM on a 1024² grid); ``False`` to force the lazy path. |

**Attributes**

| Attribute | Description |
|---|---|
| `command` | ``(n_actuators, n_actuators)`` actuator amplitudes [radians of OPD]. |
| `_sigma_IF` | Influence-function width, derived from `pitch` and `inter_actuator_coupling`. |
| `_IF_basis` | Pre-computed ``(n_act, n_act, N, N)`` influence-function stack when ``cache_basis`` resolves to ``True`` at init; otherwise ``None``.  **Treat as implementation detail** — use `fit_phase` for modal-to-zonal projection. |

**Methods**

```python
dm.set_command(command)         # (n_act, n_act) or flat (n_act**2,)
dm.fit_phase(target_phase)      # (N, N) target -> command via least-squares
dm.phase()                       # -> (N, N) phase map [rad]
dm.apply(E_in, scale=1.0)        # -> E_in * exp(i · scale · dm.phase())
dm.reset()                       # zero the command vector
```

`fit_phase(target_phase) -> command` projects an arbitrary
``(N, N)`` target phase map onto the DM influence-function basis via
least squares and stores the resulting command vector on the DM.
This is the public replacement for reaching into the private
`_IF_basis` attribute to do modal-to-zonal projection.  Works
regardless of `cache_basis` setting; when the design matrix would
not fit in the 512 MB cache ceiling, the function streams normal-
equations columns in instead of materialising it.

**Why `fit_phase` exists — the modal-to-zonal translator.**  A
reconstructor hands you the aberration as a *list of Zernike amounts*
("0.3 waves of astigmatism, 0.1 of coma…") — a **modal** description.
But the mirror has no idea what astigmatism is; it only understands
*actuator pushes* — a **zonal** description.  `fit_phase` is the
translator between the two: give it the phase *shape* you want on the
pupil and it least-squares-solves for the set of actuator commands that
best reproduces it.  This is the bridge that closes the loop, and it is
exactly what `ao_closed_loop` calls internally each iteration.

**Method notes.**

- `set_command(command)` overwrites the command from a `(n_act, n_act)`
  array or a flat `(n_act**2,)` vector; mismatched sizes raise
  `ValueError`.
- `reset()` zeros the command vector — call it before starting a fresh
  closed loop, since `ao_closed_loop` mutates the DM in place.
- `apply(E_in, scale=1.0)` returns `E_in * exp(i · scale · dm.phase())`.
  The `scale` factor is a **non-mutating transient**: it scales the
  command *for this evaluation only* and does **not** modify
  `dm.command`.  Handy for stepping a simulated DM excursion (e.g. a
  gain-ramp or a poke-matrix sweep) without re-allocating the IF basis.

### `apply_dm`

```python
apply_dm(E_in, dm, scale=1.0) -> E_out
```

Module-level convenience wrapper for `dm.apply(E_in, scale)`.  Useful
when threading a DM through a generic `apply_*`-style pipeline.

---

## `zernike_modal_basis`

```python
zernike_modal_basis(n_modes, n_lenslets, semi_aperture,
                    first_mode=1) -> dict
```

Build the slope-to-modal reconstruction matrix for an OSA-indexed
Zernike basis on a Shack-Hartmann lenslet grid.

| Parameter | Description |
|---|---|
| `n_modes` | Number of Zernike modes to reconstruct. |
| `n_lenslets` | Lenslets per axis on the SH-WFS (square grid, clipped to unit disk). |
| `semi_aperture` | Pupil semi-aperture [m] -- the radius over which the Zernikes are normalised. |
| `first_mode` | OSA index of the first mode to include.  Default 1 (skip piston, which is unobservable from slopes). |

Returns a dict with:

| Key | Description |
|---|---|
| `'reconstructor'` | ``(n_modes, 2 · N_lens)`` pseudo-inverse of the influence matrix. |
| `'mode_indices'` | OSA indices of the included modes. |
| `'lenslet_xy'` | Tuple of two ``(N_lens,)`` arrays giving lenslet centre coordinates [m]. |
| `'semi_aperture'`, `'n_lenslets'`, `'influence_matrix'` | Echoed inputs and intermediate. |

**What this is doing — decomposing a chord into notes.**  A
Shack-Hartmann sensor never sees the wavefront directly; it sees how
much the wavefront is *tilted* inside each little lenslet — a map of
local slopes.  `zernike_modal_basis` pre-computes, for *each* Zernike
aberration, the exact pattern of lenslet tilts that aberration would
produce (the `'influence_matrix'`), stacks those patterns into a matrix,
and inverts it into the `'reconstructor'`.  At runtime
[`slope_to_modal`](#slope_to_modal) multiplies the measured tilts by that
inverse to read off *how much of each aberration is present* — exactly
like decomposing a musical chord into the individual notes that make it
up.

**Why piston is skipped (`first_mode=1`).**  Piston is a uniform phase
offset — the whole wavefront pushed forward or back by the same amount.
A flat shift tilts *no* lenslet, so a slope sensor is physically **blind**
to it: there is no measurement to reconstruct, and including the piston
column would just add an unconstrained degree of freedom.  Hence the
basis starts at OSA index 1 (tip) by default.

The Zernike-mode gradient at each lenslet is computed via central
finite differences with a stencil of $10^{-4}$ in normalised pupil
coordinates.  Sufficient for `n_modes ≤ 50` to ~4-decimal relative
accuracy; higher-order modes have steeper radial derivatives and
benefit from analytic Zernike-derivative formulas (well-known
polynomial recursions; not yet shipped — track this as a future
addition).

## `slope_to_modal`

```python
slope_to_modal(slopes, basis) -> ndarray
```

Reconstruct modal coefficients from Shack-Hartmann slopes.  Accepts
slopes either as a flat ``(2 · N_lens,)`` array
``[dWdx_all; dWdy_all]`` or as ``(N_lens, 2)`` with columns
``[dWdx, dWdy]``.  Disambiguation is by `slopes.ndim`: 1-D is
treated as the flat form, 2-D as per-lenslet.  Other shapes raise
`ValueError`; in particular a `(2, N_lens)` array (the transpose
of the per-lenslet form) will *not* auto-transpose — pass
`slopes.T` explicitly.

Returns a ``(n_modes,)`` array of modal coefficients in the same
units as the input slopes' OPD (typically waves).

> **Masking raw SH slopes first.**  `shack_hartmann` returns a 5-tuple
> `(slopes_x, slopes_y, wavefront, centroids_x, centroids_y)`, each a
> `(n_lenslets, n_lenslets)` grid carrying `NaN` sentinels at
> out-of-bounds lenslets.  `zernike_modal_basis` builds its
> reconstructor over only the **in-disk** lenslet subset, so you must
> *mask to the in-disk lenslets and `NaN`-clean* the slopes before
> passing them to `slope_to_modal` — feeding a raw flat
> `slopes_x.ravel()` / `slopes_y.ravel()` (the full $n_\text{lenslets}^2$
> array, including `NaN` and out-of-disk entries) is both a shape
> mismatch and `NaN`-poisons the solve.  [`make_shack_hartmann_wfs`](#make_shack_hartmann_wfs)
> does this masking for you.

> **Slope units — what the sensor really measures.**  `shack_hartmann`
> returns slopes as **geometric wavefront tilt** $dW/dx = c/f$, where
> $c$ is the lenslet-spot centroid displacement and $f$ the lenslet
> focal length — i.e. *radians of local wavefront tilt* (an OPD
> gradient, $\mathrm{m/m}$), **not** a phase gradient.  To convert a
> geometric tilt to a phase gradient you would multiply by the
> wavenumber $k = 2\pi/\lambda$.  More importantly, **the *magnitude* of
> the measured slope is not the linear-theory tilt**: it carries the
> lenslet diffraction PSF, finite sub-aperture size, and FFT-
> discretisation response of the real sensor.  Recovering correctly
> scaled modal coefficients therefore requires two calibration steps —
> subtracting a **zero-phase reference centroid** (so a flat input maps
> to zero slope) and dividing by a **unit-ramp `slope_scale`** (so the
> coefficient magnitudes come out right).  That is exactly what
> [`make_shack_hartmann_wfs`](#make_shack_hartmann_wfs) does; reach for
> it rather than assuming a bare unit pass-through from sensor to DM.

---

## `LeakyIntegrator`

```python
LeakyIntegrator(gain, n_modes, leak=0.0)
```

First-order leaky integrator -- the canonical single-conjugate AO
control law:

$$
c[t] = (1 - \mathrm{leak}) c[t-1] + \mathrm{gain}\cdot e[t]
$$

where $c$ is the DM command and $e$ is the modal-error estimate from
the wavefront sensor.

**Control-loop intuition — the bucket with a small hole.**  `gain` is
how aggressively you correct each frame: too low and the loop crawls
(and lags fast-moving turbulence), too high and it overshoots, rings, or
goes unstable.  `leak` slowly bleeds the accumulated command back toward
zero — like a bucket with a small hole in the bottom — so that sensor
biases or un-sensed modes don't wind the mirror into a large, meaningless
shape over thousands of frames.  A pure integrator (`leak=0`) has perfect
DC rejection (it will, given enough frames, drive a constant error to
zero) but can drift on bias; a small leak trades a tiny steady-state
error for robustness.  The steady-state relation below makes this
concrete: the leak sets a *ceiling* on how far a constant error can push
the mirror.

| Parameter | Description |
|---|---|
| `gain` | Loop gain.  **The accepted/validated range is $[0, 2]$** (values $> 1$ are allowed for aggressive plants; `gain=0` is the open-loop fallback, so seeing `gain=1.5` accepted is not a bug).  For *stability* with most real AO plants you still want $0 < \text{gain} < 1$, typically 0.3 - 0.6. |
| `n_modes` | Number of modal coefficients in the command vector. |
| `leak` | Per-iteration leak applied to the previous command, in $[0, 1]$.  ``0`` = pure integrator; small positive values prevent long-term command drift. |

**Methods**

```python
integ.update(error)   # step the integrator, return updated command
integ.reset()         # zero the command vector
```

The steady state for constant unit error is

$$
c_\infty = \mathrm{gain}/\mathrm{leak}
$$

the fixed point of $c = (1-\mathrm{leak}) c + \mathrm{gain}\cdot e$ at
$e = 1$.  This is the "ceiling" the leak imposes: a constant error can
push the command no further than $\mathrm{gain}/\mathrm{leak}$, no matter
how many frames run.  For ``leak = 0`` (pure integrator) that ceiling is
infinite and the command grows linearly with $t$.

---

## Appendix: hand-rolled end-to-end loop

You should normally use [`ao_closed_loop`](#ao_closed_loop) (with
[`make_shack_hartmann_wfs`](#make_shack_hartmann_wfs) for a realistic
sensor) — it is the canonical idiom and handles the slope masking,
calibration, and command accumulation for you.  This appendix shows the
same loop assembled *by hand* from the three primitives, so you can see
what the helper does internally.  It also illustrates the two things that
trip people up: **masking the raw SH slopes to the in-disk lenslets**
(and `NaN`-cleaning them) before `slope_to_modal`, and **accumulating**
the DM command through the integrator rather than overwriting it each
frame.

```python
import numpy as np
import lumenairy as la

# 1. System geometry.
N, dx = 256, 1e-3                    # pupil grid: 256 x 256, 1 mm pitch
D = 0.2                              # entrance-pupil diameter [m]
semi = D / 2

# 2. Kolmogorov turbulence screen at r0 = 5 cm.
screen = la.generate_turbulence_screen(N, dx, r0=0.05, seed=1)

# 3. DM (11 x 11 actuators, 20 mm pitch) + integrator (gain 0.3, leak 0.01).
dm = la.DeformableMirror(n_actuators=11, pitch=0.02, dx=dx, N=N)
n_modes = 15
integ = la.LeakyIntegrator(gain=0.3, leak=0.01, n_modes=n_modes)

# 4. SH-WFS modal reconstructor (15 Zernikes, 16 lenslets).  The basis
#    is built over the IN-DISK lenslet subset only.
n_lenslets = 16
basis = la.zernike_modal_basis(n_modes=n_modes, n_lenslets=n_lenslets,
                                semi_aperture=semi)

# Pre-compute the in-disk lenslet mask in the SAME row-major order
# zernike_modal_basis uses, so we can select the matching slopes.
p = (np.arange(n_lenslets) - (n_lenslets - 1) / 2) / ((n_lenslets - 1) / 2)
XL, YL = np.meshgrid(p, p)
inside = (XL ** 2 + YL ** 2) <= 1.0

pupil = la.apply_aperture(np.ones((N, N), dtype=complex), dx,
                          shape='circular', params={'diameter': D})

# The integrator `integ` is the accumulator here: it holds the running
# modal command, so each frame we re-materialise the *full* integrated
# phase and fit the DM to it.  (ao_closed_loop instead accumulates on
# dm.command directly via a scratch DM for the per-frame increment; both
# routes converge to the same correction.)
for t in range(50):
    # Residual phase = turbulence minus the current DM correction.
    residual_phase = screen - dm.phase()
    E_pup = pupil * np.exp(1j * residual_phase)

    # Run the SH-WFS (5-tuple; OOB lenslets carry NaN sentinels).
    slopes_x, slopes_y, *_ = la.shack_hartmann(
        E_pup, dx, wavelength=600e-9,
        lenslet_pitch=D / n_lenslets, lenslet_focal=10e-3,
        n_lenslets=n_lenslets)

    # Mask to the in-disk lenslets and NaN-clean before reconstruction.
    sx = np.where(np.isfinite(slopes_x[inside]), slopes_x[inside], 0.0)
    sy = np.where(np.isfinite(slopes_y[inside]), slopes_y[inside], 0.0)
    slopes_flat = np.concatenate([sx, sy])     # flat (2 * N_lens,) form
    modes = la.slope_to_modal(slopes_flat, basis)

    # Integrate the modal error, then project the *accumulated* integrated
    # phase onto the DM via fit_phase.  fit_phase overwrites dm.command each
    # frame, but `cmd_modes` is the integrator's running command, so the DM
    # tracks the built-up correction rather than a single-frame estimate.
    cmd_modes = integ.update(modes)
    target_phase = la.apply_zernike_aberration(
        np.ones((N, N), dtype=complex), dx,
        coefficients={la.zernike_index_to_nm(k + 1): float(cmd_modes[k])
                      for k in range(n_modes)},
        aperture_radius=semi)
    target_phase = np.angle(target_phase)
    dm.fit_phase(target_phase)                  # modal -> zonal
```

> **Note on materialising phase from coefficients.**  There is no
> dedicated `zernike_phase_from_coefficients(...)` helper at v5.14.3, so
> the example uses the `apply_zernike_aberration` + `np.angle` round-trip
> to turn the integrated Zernike coefficients into a pupil-plane phase
> map.  `apply_zernike_aberration` imprints $e^{i\phi}$ onto an input
> field; passing a flat unit-amplitude input and recovering `np.angle()`
> materialises just $\phi$ on the grid.  `make_shack_hartmann_wfs` avoids
> this entirely by reprojecting coefficients with
> [`zernike_basis_matrix`](Function-Reference-Analysis).

The loop converges in ~20 - 50 iterations for $r_0/D \gtrsim 0.05$.
Production AO loops use a richer plant model (DM dynamics, latency,
photon shot-noise), but the core architecture (sensor → reconstructor →
integrator → DM) is identical to what `ao_closed_loop` runs.

---

## See also

- [[Function Reference Analysis]] -- `shack_hartmann` (the sensor),
  `apply_detector` (the camera that reads the sensor focal plane).
- [[Function Reference]] -- `generate_turbulence_screen`
  (atmospheric input for the loop), `apply_zernike_aberration`
  (modal-to-phase converter for the appendix example).
- `validation/analysis/test_ao.py` -- end-to-end tests for the
  three primitives.

---

*Verified against LumenAiry v5.14.3.*
