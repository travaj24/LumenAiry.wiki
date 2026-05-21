# Function Reference — Adaptive Optics

The [`lumenairy.analysis.ao`](https://github.com/travaj24/LumenAiry/blob/main/lumenairy/analysis/ao.py)
module is the closed-loop adaptive-optics layer for LumenAiry.

> **Module path.**  AO primitives live in `lumenairy.analysis.ao`
> -- they are an analysis / control layer, not a top-level element
> family.  Import them via the top-level package:
> `import lumenairy as la; la.DeformableMirror`.

It ships minimum-viable primitives that compose with the existing
wavefront-sensing
([`shack_hartmann`](Function-Reference-Analysis#shack_hartmann))
and turbulence-screen generator
([`generate_turbulence_screen`](Function-Reference#optical-elements-lumenairy-elements))
into a single-conjugate AO simulation:

- A **deformable mirror** ([`DeformableMirror`](#deformablemirror)) on a
  Cartesian Gaussian-influence-function grid.
- A **slope-to-modal reconstructor** built on a Zernike basis
  ([`zernike_modal_basis`](#zernike_modal_basis) and
  [`slope_to_modal`](#slope_to_modal)).
- A **leaky integrator** control law
  ([`LeakyIntegrator`](#leakyintegrator)).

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
| Full end-to-end SH-WFS + DM closed loop | [pipeline below](#end-to-end-closed-loop) |

---

## End-to-end closed loop

A canonical single-conjugate AO loop in the LumenAiry idiom:

```python
import numpy as np
import lumenairy as la

# 1. System geometry.
N, dx = 256, 1e-3                   # pupil grid: 256 x 256, 1mm pitch
D = 0.2                              # entrance-pupil diameter [m]
semi = D / 2

# 2. Generate a Kolmogorov turbulence screen at r0 = 5 cm.
screen = la.generate_turbulence_screen(N, dx, r0=0.05, seed=1)

# 3. Build the DM (11 x 11 actuators, 20 mm pitch).
dm = la.DeformableMirror(n_actuators=11, pitch=0.02, dx=dx, N=N)

# 4. Build the SH-WFS modal reconstructor (15 Zernikes, 16 lenslets).
n_modes = 15
basis = la.zernike_modal_basis(n_modes=n_modes, n_lenslets=16,
                                  semi_aperture=semi)

# 5. Build the integrator (gain 0.3, leak 0.01).
integ = la.LeakyIntegrator(gain=0.3, leak=0.01, n_modes=n_modes)

# 6. Closed loop: each iteration applies the current DM correction
#    to the turbulence-aberrated input, runs the sensor, reconstructs
#    modes, and feeds them to the integrator.
pupil = la.apply_aperture(np.ones((N, N), dtype=complex), dx,
                            shape='circular', params={'diameter': D})

for t in range(50):
    # Residual phase = turbulence minus DM correction.
    residual_phase = screen - dm.phase()
    E_pup = pupil * np.exp(1j * residual_phase)
    # Run SH-WFS.
    slopes_x, slopes_y, *_ = la.shack_hartmann(
        E_pup, dx=dx, wavelength=600e-9,
        lenslet_pitch=D / 16, lenslet_focal=10e-3,
        n_lenslets=16)
    # Reconstruct modal error in waves.
    slopes = np.stack([slopes_x.ravel(), slopes_y.ravel()], axis=1)
    modes = la.slope_to_modal(slopes, basis)
    # Update DM command via integrator.
    cmd_modes = integ.update(modes)
    # Convert modal coefficients to DM actuator commands.
    # (For this minimum-viable example we project modal-Zernike phase
    # back onto the DM IF basis via least-squares.)
    # apply_zernike_aberration imprints e^{i·phi} onto an input field;
    # passing a flat unit-amplitude input and recovering np.angle()
    # is a convenient way to materialise just phi on the pupil grid.
    # A direct zernike_phase_from_coefficients(coefficients, ...) helper
    # is on the roadmap; for now the round-trip is the canonical pattern.
    target_phase = la.apply_zernike_aberration(
        np.ones((N, N), dtype=complex), dx,
        coefficients={la.zernike_index_to_nm(k + 1): float(cmd_modes[k])
                       for k in range(n_modes)},
        aperture_radius=semi)
    target_phase = np.angle(target_phase)
    # Modal-to-zonal projection via the public fit_phase helper;
    # streams design-matrix columns so the projection works
    # regardless of whether _IF_basis is cached eagerly or
    # computed on demand.
    dm.fit_phase(target_phase)
```

The loop converges in ~20 - 50 iterations for r0 / D > ~0.05.  Production
AO loops use a richer plant model (DM dynamics, latency, photon
shot-noise), but the core architecture (sensor → reconstructor →
integrator → DM) is the same.

### Quick-start: the v5.2.3 `ao_closed_loop` helper

For the common case of "given a known phase disturbance and a DM,
run a closed loop and return the residual", v5.2.3 added a
high-level helper that wraps the canonical leaky-integrator
control law.  v5.2.5 added `leak` + `tol` kwargs and an open-loop
fallback (`gain=0`).

```python
import lumenairy as la
import numpy as np

dm = la.DeformableMirror(n_actuators=9, pitch=0.025, dx=1e-3, N=128)
phase_disturbance = la.generate_turbulence_screen(128, 1e-3,
                                                    r0=0.10, seed=42)

# Default = pure integrator (matches v5.2.3 behavior bit-for-bit).
residual = la.ao_closed_loop(
    phase_disturbance, dm=dm, dx=1e-3,
    n_iterations=10, gain=0.5,
)

# v5.2.5: with leaky integrator + early-stop tolerance.
residual, history = la.ao_closed_loop(
    phase_disturbance, dm=dm, dx=1e-3,
    n_iterations=30, gain=0.5,
    leak=0.05,            # 5% leak per iteration
    tol=0.1,              # stop when residual RMS < 0.1 rad
    return_history=True,
)
print(f"converged in {len(history['rms_per_iter']) - 1} iterations")
print(f"residual RMS: {history['rms_per_iter'][-1]:.3f} rad")

# v5.2.5: gain=0 is now valid (open-loop fallback for
# noise-only characterization).
residual_open = la.ao_closed_loop(
    phase_disturbance, dm=dm, dx=1e-3,
    n_iterations=10, gain=0.0,
)
# residual_open == phase_disturbance exactly
```

See [`examples/11_ao_closed_loop.py`](https://github.com/travaj24/LumenAiry/blob/main/examples/11_ao_closed_loop.py)
for a worked Kolmogorov-screen + Shack-Hartmann demo.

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

```
φ(x, y) = Σ_{ij} a_{ij} · exp(-((x - x_ij)² + (y - y_ij)²) / (2 σ_IF²))
```

| Parameter | Description |
|---|---|
| `n_actuators` | Per-axis actuator count (square ``n_actuators × n_actuators`` grid). |
| `pitch` | Actuator spacing [m] on the DM. |
| `dx` | Wavefront-grid spacing [m] -- must match the pupil grid. |
| `N` | Pupil grid size (``N × N``). |
| `inter_actuator_coupling` | Cross-talk between neighbouring actuators (0 = perfectly localised, 1 = unlocalised).  Default 0.15 reproduces typical MEMS / piezoelectric DM behaviour. |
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
units as the input slopes.

> **Unit chain through the AO loop.**  The SH-WFS produces
> *physical* slopes in radians (wavefront-tilt across each
> lenslet, $\Delta\phi / \Delta x$, in rad/m if the lenslet
> coordinates are in metres).  `slope_to_modal` returns
> coefficients in the same unit, so for typical SH-WFS output
> the coefficients are in radians of wavefront amplitude per
> Zernike mode.  `DeformableMirror.command` is documented as
> "radians of OPD" — the same unit, so the chain
> (slopes → modal → DM command) is unit-consistent **with no
> hidden 2π conversion**.  If you're feeding the loop with a
> SH-WFS output in *waves* rather than radians, convert at the
> source (multiply slopes by $2\pi$) before calling
> `slope_to_modal`.

---

## `LeakyIntegrator`

```python
LeakyIntegrator(gain, n_modes, leak=0.0)
```

First-order leaky integrator -- the canonical single-conjugate AO
control law:

```
c[t] = (1 - leak) · c[t-1] + gain · e[t]
```

| Parameter | Description |
|---|---|
| `gain` | Loop gain.  Stability for most plants requires 0 < gain < 1 (typically 0.3 - 0.6). |
| `n_modes` | Number of modal coefficients in the command vector. |
| `leak` | Per-iteration leak applied to the previous command, in [0, 1].  ``0`` = pure integrator; small positive values prevent long-term command drift. |

**Methods**

```python
integ.update(error)   # step the integrator, return updated command
integ.reset()         # zero the command vector
```

Steady state for constant unit error: ``c_inf = gain / leak``.  For
``leak = 0`` (pure integrator), the command grows linearly with `t`.

---

## See also

- [[Function Reference Analysis]] -- `shack_hartmann` (the sensor),
  `apply_detector` (the camera that reads the sensor focal plane).
- [[Function Reference]] -- `generate_turbulence_screen`
  (atmospheric input for the loop), `apply_zernike_aberration`
  (modal-to-phase converter for the example above).
- `validation/analysis/test_ao.py` -- end-to-end tests for the
  three primitives.
