# Diffractive Optical Elements

LumenAiry handles diffractive elements (DOEs, phase gratings, metasurfaces) through **wave-domain multiplication by a complex transmission function** — never through the ray tracer.  This page documents the model, the workflow pattern your simulation should follow, and a silent-drop pitfall to avoid.

## TL;DR

A thin DOE is modelled by:

```python
import lumenairy as lm

# Build the complex transmission function exp(i·φ)
doe_mask = lm.create_periodic_phase_mask(N, dx, phase_unit_cell, cell_pitch)

# Apply at the DOE plane
E = E * doe_mask
```

That single multiplication delivers **every diffraction order with the correct amplitude and phase**, by direct Fourier decomposition of `exp(i·φ)` — no approximation, no per-order bookkeeping needed.

**Important:** if your prescription dict has a `Diffractive` element in it, **do not pass it directly through `apply_real_lens` / `apply_real_lens_traced` / `apply_real_lens_maslov`** — they treat unknown surface types as flat air-to-air and the diffraction phase is silently dropped.  See [Workflow](#workflow) below for the correct split-and-inject pattern.

---

## Diffractive lens factories (4.3.0)

For the common case of a diffractive **lens** (focusing element), 4.3.0 adds three drop-in factories.  All three live in `lumenairy.elements.doe` and are exposed at top-level:

| Function | What it builds | First-order efficiency |
|---|---|---|
| `create_diffractive_lens(N, dx_m, focal_length_m, wavelength_m)` | Continuous-phase `exp(-i k r² / 2f)` thin-lens equivalent. | ~100 % (single-wavelength) |
| `create_kinoform(..., n_levels=8)` | Multi-level quantized phase profile (etched DOE / SLM). | `sinc²(1/n_levels)` — ~95 % at 8 levels, ~99 % at 16. |
| `create_fresnel_zone_plate(..., binary=True, n_zones=None)` | Classical amplitude FZP (`binary=True`, default; ~10 % efficiency) or Rayleigh-Wood phase FZP (`binary=False`; ~40 %). | ~10 % amplitude / ~40 % phase. |

All three return the same shape as `create_microlens_array`: an `(N, N)` complex transmission ready to multiply onto a field at the DOE plane.

```python
import numpy as np
import lumenairy as la

# 50 mm focal-length 8-level kinoform at 1.31 µm on a 256x256 / 10 µm grid
T = la.create_kinoform(N=256, dx_m=10e-6,
                          focal_length_m=50e-3,
                          wavelength_m=1.31e-6,
                          n_levels=8)

# Apply to a clipped plane wave and focus
pupil = la.apply_aperture(np.ones((256, 256), dtype=np.complex128),
                            10e-6, shape='circular',
                            params={'diameter': 4e-3})
E_focus = la.angular_spectrum_propagate(pupil * T, 50e-3, 1.31e-6, 10e-6)
```

Comparing the trio on identical 4 mm-aperture inputs (peak-to-edge intensity at the focal plane):

| Element | Peak-to-edge ratio |
|---|---|
| `create_diffractive_lens` | ~5×10⁸ |
| `create_kinoform(n_levels=16)` | ~3×10⁸ |
| `create_kinoform(n_levels=8)` | ~7×10⁵ |
| `create_kinoform(n_levels=4)` | ~1×10⁵ |
| `create_kinoform(n_levels=2)` | ~7×10³ |
| `create_fresnel_zone_plate(binary=False)` | ~7×10³ |
| `create_fresnel_zone_plate(binary=True)` | ~3×10³ |

The kinoform-`n_levels=2` and the phase FZP are mathematically equivalent (binary-phase zone plates) and match to numerical precision; the continuous-phase lens is the `n_levels → ∞` limit.

---

## Why a single multiply captures every order correctly

A thin DOE imposes the operator

```
T(x, y) = exp(i · φ(x, y))
```

on the field crossing it.  For a periodic phase profile of period `Λ`, Fourier decomposition gives

```
exp(i · φ(x, y)) = Σ_{m,n} c_{mn} · exp(2πi · (m·x + n·y) / Λ)
```

where the complex coefficients `c_{mn}` carry **both** the amplitude `|c_{mn}|` and the phase `arg(c_{mn})` of the (m, n) diffraction order.  When you do

```python
E_after = E_before * exp(1j * phi)
```

every order is automatically present in `E_after` with the right relative weight and phase — that's just what Fourier decomposition means.  No per-order ray launch, no separate phase ramp injection, no order-by-order bookkeeping.  The thin-DOE multiplication is the exact mathematical model, modulo finite-precision arithmetic.

This is **fundamentally different** from a ray-tracer-based OPD computation through a diffractive surface, where the chief ray would have to be bent into a specific order and all the off-chief rays would need their own grating phase added.  LumenAiry sidesteps that whole branch by working in the wave domain at the DOE.

---

## Workflow

Diffractive surfaces in a `.zmx` file are loaded as `Diffractive` elements with no phase data.  Your simulation needs to:

1. **Detect** the `Diffractive` element in the prescription.
2. **Split** the propagation chain at the DOE position.
3. Run `apply_real_lens` (or `_traced`) on the **refractive-only** sub-prescription up to the DOE.
4. **Multiply** the field by the DOE's complex transmission at the DOE plane.
5. Run `apply_real_lens` on the refractive-only sub-prescription after the DOE.

A minimal example for a two-lens-plus-DOE forward path:

```python
import numpy as np
import lumenairy as lm

# --- Load and split the prescription -----------------------------------
rx = lm.load_zmx_prescription('my_system.zmx')

# Find the index of the Diffractive element
doe_idx = next(i for i, e in enumerate(rx['elements'])
               if 'Diffractive' in (e.get('comment') or ''))

# Pre-DOE refractive chain (truncate copy)
rx_pre = {**rx, 'elements': rx['elements'][:doe_idx],
          'thicknesses': rx['thicknesses'][:doe_idx-1]}
# Post-DOE refractive chain
rx_post = {**rx, 'elements': rx['elements'][doe_idx+1:],
           'thicknesses': rx['thicknesses'][doe_idx:]}

# --- DOE phase profile -------------------------------------------------
# Either load a designed pattern from disk:
#   phi = lm.load_phase_file('dammann_12x12.dat')
# Or generate one (Dammann-style uniform beam splitter):
phi, cell_dx = lm.makedammann2d(
    n_orders=(12, 12), period_um=71.51, lam=1310e-9,
    levels=8, iterations=3000, seed=42)

# --- Forward propagation through the DOE event -------------------------
E = E_in
E = lm.apply_real_lens(E, rx_pre, wavelength=wl, dx=dx)

# Wave-domain DOE: complex transmission, then per-pixel multiply
doe_mask = lm.create_periodic_phase_mask(N, dx, phi, cell_dx)
E = E * doe_mask                            # all orders applied at once

E = lm.apply_real_lens(E, rx_post, wavelength=wl, dx=dx)
```

This is the pattern `tx_design_study_sim.py` follows internally for the
TX-design experiments.

---

## ⚠️ The silent-drop pitfall

If you instead pass the **full prescription** (including the `Diffractive` element) to `apply_real_lens`:

```python
# WRONG — the DOE phase is silently dropped
E_out = lm.apply_real_lens(E_in, rx_full, wavelength=wl, dx=dx)
```

…the function processes every element uniformly.  At the `Diffractive` surface it sees `glass_before == glass_after == 'air'`, computes `(n2 − n1) · sag = 0`, and applies **zero phase**.  The ray-trace path of `apply_real_lens_traced` and `apply_real_lens_maslov` does the same: the ray tracer accumulates only geometric path length, with no grating phase.

Symptom: the call returns a finite, plausible-looking field, but **the diffraction orders are gone**.  Power that should have been split into the m-th order all stays in the zeroth-order chief ray.  This is a quiet correctness failure, easy to miss in the output.

The split-and-inject pattern above is the only correct workflow.

---

## Sign and centering conventions

- **Sign convention.**  LumenAiry uses `exp(−i ω t)` time dependence (see [[Theory and Conventions]]).  Multiplying by `exp(+i · φ)` adds positive phase, the standard convention for a transmissive phase mask.  A converging wavefront acquires `exp(−i k r² / 2f)` — its negative quadratic phase combines correctly with a positive phase mask.
- **Centering.**  `create_periodic_phase_mask` centres the unit cell at the simulation grid origin `(x=0, y=0)`.  If your design intent is for the DOE to be laterally offset (e.g., aligned to a specific emitter or to a Zemax aperture center), pre-shift the input field with a linear-phase ramp or roll the unit cell before calling.
- **Absolute phase.**  Shifting the DOE by `Δx` multiplies the m-th order's coefficient by `exp(2πi · m · Δx / Λ)`.  For multi-emitter coherent systems, keep the centering consistent — every emitter must see the same DOE position.

---

## Sampling, aliasing, and Nyquist requirements

For a periodic DOE of period `Λ` operating up to order `m_max`, the highest-spatial-frequency component is `k_x = m_max / Λ`.  Two sampling constraints to verify:

| Constraint | Requirement |
|---|---|
| **DOE phase resolution** | `dx ≪ Λ` so the unit cell is well-sampled.  E.g. `Λ = 71.5 µm, dx = 0.3 µm` → 238 samples/period — comfortable. |
| **Post-DOE propagation Nyquist** | `m_max / Λ ≪ 1 / (2 dx)` so every order propagates without aliasing.  E.g. `m_max=6, Λ=71.5 µm` → 0.084 cyc/µm vs Nyquist 1.67 cyc/µm — ~20× margin. |

If the simulation grid pitch is comparable to or larger than the DOE unit-cell pitch, `create_periodic_phase_mask` does nearest-neighbour downsampling and aliasing is possible.  For deeply sub-pixel DOE features, pre-average the *complex* transmission `exp(i·φ)` over each simulation pixel before tiling.

---

## Phase quantization (Dammann)

`makedammann2d` produces a discrete phase mask with a fixed number of levels (default 8: `0, π/4, π/2, …, 7π/4`).  This is a *design* constraint — IFTA at 8 levels gives ~few-percent amplitude ripple across the target orders.  The **simulation** faithfully renders whatever pattern the design produced; the orders come out as the Fourier coefficients of that quantized phase.  Increasing the level count tightens the design's amplitude uniformity; it doesn't affect simulation correctness.

The IFTA optimizer targets only **amplitude** uniformity across the orders, not specific order phases.  So `|c_{mn}|` is by-design uniform across the 12×12 target orders, but `arg(c_{mn})` is whatever the algorithm converges to.  For pure beam-splitter use cases this is fine.  For interferometric or coherent-combining schemes that depend on specific inter-order phase relationships, you'd need an optimizer that targets phase too — that's outside `makedammann2d`'s current scope.

---

## When the thin-DOE approximation breaks down

The `E *= exp(i·φ)` model is exact for a **zero-thickness** phase element with paraxial input.  Three situations where it stops being exact:

1. **Finite-thickness DOE.**  A real etched substrate has thickness `d` and refractive index `n`.  Strictly, the transmission is `exp(i k₀ n d) · exp(i Δφ(x,y))` plus in-medium propagation `T(d/n)`.  For zero-thickness DOEs in your prescriptions (typical for Zemax `Diffractive` placeholders), this is moot.  For thick DOEs, you'd need to split: half-substrate ASM → phase apply → half-substrate ASM, ideally at the in-medium wavelength.
2. **Wide-angle / high-NA inputs.**  The thin model assumes the local grating sees the input ray as approximately on-axis.  At marginal-ray angles approaching the grating's nominal angle, full-vector or RCWA treatment is needed.  See [`lumenairy.rcwa`](Function-Reference#rcwa-gratings-lumenairyrcwa) for rigorous coupled-wave analysis.
3. **Polarization-sensitive metasurfaces.**  The scalar `exp(i·φ)` model averages over polarization.  For Jones-style metasurfaces with different x/y phase profiles, use `JonesField` and apply two scalar masks per component (see [[Function Reference Polarization]]).

For your typical TX/RX optical-system DOE at 1310-1550 nm with paraxial input through a slow lens chain, none of the above is in play — the thin scalar model is the right tool.

---

## Why the ray tracer ignores DOEs by default

The sequential ray tracer in `lumenairy.raytrace` accumulates only **geometric optical path length** (`n_medium · t`) along each ray.  At a `Diffractive` surface it has no grating period, no order index, and no phase profile to consult — that information lives in the wave-domain DOE phase mask, which is built and applied *outside* the prescription dict.  So:

- The bare `trace()` call does not bend rays into diffraction orders.
- The OPL accumulated through a chain that includes a diffractive surface is the **zeroth-order** OPL only.
- Functions that consume the ray tracer's OPL (`apply_real_lens_traced`, `apply_real_lens_maslov`) inherit this limitation.

This is the LumenAiry analog of a known issue with Zemax's `OPTH` operand.  The fix for the **wave-leg pipeline** is the same in both tools: **don't ray-trace across a diffractive surface**.  Split the chain, propagate refractive segments via the ray-tracer-backed propagators, and inject the DOE phase as a wave-domain multiply between segments.

---

## Pure raytrace path: `apply_doe_phase_traced`

For *purely geometric* analyses (lens-design optimization, distortion mapping, edge-frame chief-ray studies) where amplitude and wave-domain phase are not needed, lumenairy provides a thin-grating direction-shift primitive: [`apply_doe_phase_traced`](Function-Reference-Raytrace#apply_doe_phase_traced).  This *does* bend rays into diffraction orders — but only at the bundle level, by adding `m·λ/Λ` to each ray's transverse direction cosine.  Workflow:

```python
# Trace pre-grating optics
res_pre = trace(rays, surfaces[:DOE_IDX + 1], lam,
                output_filter='last')

# Bend the bundle into one or more orders
split = apply_doe_phase_traced(res_pre.image_rays,
                               order_x=mx_arr, order_y=my_arr,
                               period_x=PERIOD,
                               wavelength=lam)

# Continue tracing through post-grating optics
res_post = trace(split, surfaces[DOE_IDX + 1:], lam,
                 output_filter='last')
```

Use this when you need:

- **Geometric distortion** of edge-frame chief rays (where each frame lands at the image plane vs its theoretical grid position)
- **Lens-design optimization** with diffraction orders in the merit function (e.g. minimizing field distortion across a Dammann-splitter array)
- **Spot-size (geometric) analysis** at off-axis orders

Do *not* use this when you need diffraction efficiency, amplitude balance between orders, residual wavefront error from the DOE phase, or thin-DOE-approximation breakdown effects — those require the wave-leg split-and-inject workflow above.

---

## See also

- **[`lumenairy.doe`](Function-Reference#doe--io-lumenairydoe)** — `create_periodic_phase_mask`, `create_microlens_array`, `makedammann2d`, `load_phase_file`, `save_phase_file`.
- **[`apply_doe_phase_traced`](Function-Reference-Raytrace#apply_doe_phase_traced)** — geometric ray-trace direction shift for thin gratings (chief-ray distortion analysis, optimization merit functions).
- **[[Function Reference Lenses]]** — `apply_real_lens` and friends; the silent-drop pitfall is documented on each function's page.
- **[[Theory and Conventions]]** — sign convention, units, ASM math.
- **[`lumenairy.rcwa`](Function-Reference#rcwa-gratings-lumenairyrcwa)** — `rcwa_1d` for rigorous (vector, finite-thickness) treatment when the thin scalar model breaks down.
