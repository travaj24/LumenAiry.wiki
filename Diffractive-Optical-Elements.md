# Diffractive Optical Elements

LumenAiry handles diffractive elements (DOEs, phase gratings, metasurfaces) through **wave-domain multiplication by a complex transmission function** — never through the ray tracer.  This page documents the model, the workflow pattern your simulation should follow, and a silent-drop pitfall to avoid.

> **This page is the canonical API and workflow reference for
> diffractive elements** (it is not superseded — it is the
> how-to-use-it counterpart to the theory page).  For the textbook
> treatment — derivations, the scalar-vs-vector boundary, the
> sampling-Nyquist rationale — see
> [[Physics-VIII-Diffractive-Optical-Elements]].  For the *rigorous*
> finite-thickness / vector solvers, see [[Function-Reference-RCWA]]
> and [[Function-Reference-PMM]].**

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

## Why a single multiply captures every order correctly

**The physical picture first.**  A thin DOE is, at heart, a
*position-dependent phase clock*: at every point `(x, y)` it nudges the
passing wave's phase forward or back by `φ(x, y)` — as if the wave had
to wade through a tiny extra slab of glass whose thickness varies across
the element.  Once it emerges, the formerly flat wavefront has been
warped into a rippled, sculpted surface.  Now recall that *any*
wavefront can be written as a sum of plain plane waves each heading in
its own direction (that is exactly what a Fourier transform does), and
each of those directions **is** a diffraction order.  Sculpting the
wavefront and choosing how much light goes into each order are therefore
the *same act*.  The single multiply is the exact mathematical statement
of this: think of a rippled bathroom-glass window splitting one beam
into a fan of beams — the multiply computes that whole fan at once, with
no ray-by-ray bookkeeping, because the FFT evaluates every outgoing
direction simultaneously.

Now the rigorous version.  A thin DOE imposes the operator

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

## Diffractive lens factories

For the common case of a diffractive **lens** (focusing element), LumenAiry ships three drop-in factories.  All three live in `lumenairy.elements.doe` and are exposed at top-level:

| Function | What it builds | First-order efficiency |
|---|---|---|
| `create_diffractive_lens(N, dx, focal_length, wavelength)` | Continuous-phase `exp(-i k r² / 2f)` thin-lens equivalent. | ~100 % (single-wavelength) |
| `create_kinoform(..., n_levels=8)` | Multi-level quantized phase profile (etched DOE / SLM). | `sinc²(1/n_levels)` — ~95 % at 8 levels, ~99 % at 16. |
| `create_fresnel_zone_plate(..., binary=True, n_zones=None)` | Classical amplitude FZP (`binary=True`, default; ~10 % efficiency) or Rayleigh-Wood phase FZP (`binary=False`; ~40 %). | ~10 % amplitude / ~40 % phase. |

All three return an `(N, N)` complex transmission ready to
multiply onto a field at the DOE plane.  Each also accepts a
`center=(xc, yc)` keyword (metres) to place the lens off-axis —
useful for aligning a diffractive lens to a specific emitter rather
than the grid centre.

**Which one to reach for.**  These three are the same lens at three
levels of fabrication realism:

- **`create_diffractive_lens`** is the *ideal reference* — a
  perfectly smooth etched profile that puts essentially all the power
  into one focus.  Use it as the "what a flawless device would do"
  yardstick, or when you don't care about manufacturing limits.
- **`create_kinoform`** models a *real etched / SLM device* whose
  phase is built from a finite number of fabrication steps
  (`n_levels`).  More levels send more power into the wanted focus;
  the leftover power scatters into ghost foci.  Tie `n_levels` to your
  process budget: each *doubling* of levels is roughly one more etch
  or mask step (2→4→8→16 levels ≈ 1→2→3→4 binary masks), and the
  first-order efficiency climbs `sinc²(1/n_levels)` accordingly
  (~40.5% → ~81% → ~95% → ~99%).
- **`create_fresnel_zone_plate`** is the *cheapest to fabricate* —
  just open/closed rings (`binary=True`) or 0/π rings
  (`binary=False`) — at the cost of throwing most of the light away
  (~10% amplitude, ~40% phase).  Reach for it when fabrication
  simplicity dominates and you can spare the light.

(`create_microlens_array(N, dx, n_lenslets, pitch, focal_length,
wavelength)` is a related factory in the same module that builds an
array of thin square lenslets; each pixel belongs to exactly one
lenslet, and the phase is left **zero outside the array footprint**
(transmission 1, *not* blocked).  See
[[Function-Reference#doe--io-lumenairydoe]] for the full doe
factory list.)

```python
import numpy as np
import lumenairy as la

# 50 mm focal-length 8-level kinoform at 1.31 µm on a 256x256 / 10 µm grid
T = la.create_kinoform(N=256, dx=10e-6,
                          focal_length=50e-3,
                          wavelength=1.31e-6,
                          n_levels=8)

# Apply to a clipped plane wave and focus
pupil = la.apply_aperture(np.ones((256, 256), dtype=np.complex128),
                            10e-6, shape='circular',
                            params={'diameter': 4e-3})
E_focus = la.angular_spectrum_propagate(pupil * T, 50e-3, 1.31e-6, 10e-6)
```

Comparing the trio on identical 4 mm-aperture inputs at the
50 mm focal plane.  "Peak-to-edge" here is the ratio of focal-
plane peak intensity to the median intensity in an annulus at
$r = 5\lambda f/D \approx 80$ µm from the geometric image of the
chief ray.  The "edge" annulus is chosen to sit well outside the
diffraction core (a few times the Airy radius) but well inside
the simulation grid, so it captures stray-light leakage from
higher-order kinoform contributions and FZP harmonic leakage:

| Element | Peak-to-edge ratio |
|---|---|
| `create_diffractive_lens` | ~5×10⁸ |
| `create_kinoform(n_levels=16)` | ~3×10⁸ |
| `create_kinoform(n_levels=8)` | ~7×10⁵ |
| `create_kinoform(n_levels=4)` | ~1×10⁵ |
| `create_kinoform(n_levels=2)` | ~7×10³ |
| `create_fresnel_zone_plate(binary=False)` | ~7×10³ |
| `create_fresnel_zone_plate(binary=True)` | ~3×10³ |

Peak-to-edge is a *focal-plane PSF* metric, distinct from the
first-order efficiency column in the factory table above.
Efficiency is the fraction of power in the m=1 order (a property
of the DOE alone, valued for power-budget calculations); peak-to-
edge is the focal-plane stray-light contrast (a property of the
PSF, valued for ghost / leakage analyses).  They are roughly
related by $(\eta_1)^2 \cdot D_\mathrm{Airy}$ where
$D_\mathrm{Airy}$ is the Airy-pattern dynamic range at the edge
annulus, but the extra factor of $\sim$ 100 between $n = 8$ and
$n = 2$ kinoforms comes from higher-order leakage onto the edge
annulus, which isn't captured by $\eta_1$ alone.

The kinoform-`n_levels=2` and the phase FZP are mathematically
equivalent (binary-phase zone plates) and match to numerical
precision; the continuous-phase lens is the `n_levels → ∞`
limit.

---

## Workflow

Diffractive surfaces in a `.zmx` file are loaded as `Diffractive` elements with no phase data.  Your simulation needs to:

1. **Detect** the `Diffractive` element in the prescription.
2. **Split** the propagation chain at the DOE position.
3. Run `apply_real_lens` (or `_traced`) on the **refractive-only** sub-prescription up to the DOE.
4. **Multiply** the field by the DOE's complex transmission at the DOE plane.
5. Run `apply_real_lens` on the refractive-only sub-prescription after the DOE.

A minimal example for a forward path with a precomputed DOE phase.

> **Split on `surfaces`, not `elements`.**  `apply_real_lens`
> consumes the lens-only `prescription['surfaces']` /
> `prescription['thicknesses']` lists — **not** the full
> `prescription['elements']` list (which also carries mirrors and
> the `Diffractive` placeholder).  The two lists are *not* the same
> length and *not* index-aligned, so slicing `elements` and handing
> the result to `apply_real_lens` would silently fall back to the
> full unsliced `surfaces` and defeat the split.  The robust way to
> get clean pre- and post-DOE refractive sub-prescriptions is to
> reload the `.zmx` twice with `surface_range=(first, last)`
> (inclusive Zemax surface numbers), which builds each
> sub-prescription's `surfaces`/`thicknesses` pair directly.

```python
import numpy as np
import lumenairy as lm

# --- Build pre- and post-DOE refractive sub-prescriptions --------------
# Split by Zemax surface number so the surfaces/thicknesses lists stay
# paired.  DOE_SURF is the Zemax surface number of the Diffractive
# placeholder, LAST is the last refractive surface number in the file.
DOE_SURF, LAST = 4, 7          # <-- set these to match your .zmx
rx_pre  = lm.load_zemax_zmx('my_system.zmx', surface_range=(1, DOE_SURF - 1))
rx_post = lm.load_zemax_zmx('my_system.zmx', surface_range=(DOE_SURF + 1, LAST))

# --- DOE phase profile -------------------------------------------------
# Load a designed PHASE pattern from disk (load_phase_file returns a
# real phase array in radians); cell_dx is the cell's native pixel
# pitch [m] from the design step (e.g. saved alongside the pattern).
phi = lm.load_phase_file('dammann_12x12.dat')   # (M, M) radians

# --- Forward propagation through the DOE event -------------------------
E = E_in
E = lm.apply_real_lens(E, rx_pre, wavelength=wl, dx=dx)

# Wave-domain DOE: tile the phase cell into a complex transmission,
# then per-pixel multiply.  create_periodic_phase_mask expects PHASE
# (radians), so pass `phi` here.
doe_mask = lm.create_periodic_phase_mask(N, dx, phi, cell_dx)
E = E * doe_mask                            # all orders applied at once

E = lm.apply_real_lens(E, rx_post, wavelength=wl, dx=dx)
```

This is the pattern `lens_design_study_sim.py` follows internally for the
lens-design experiments.

> **`load_phase_file` returns phase; `makedammann2d` returns a
> complex field.**  `load_phase_file` gives you a *real phase array*
> (radians) that drops straight into the `phase_cell` slot of
> `create_periodic_phase_mask`.  `makedammann2d` (next section)
> returns a *complex* near-field, so to reuse it in the same slot you
> must pass `np.angle(nf)`.  They are **not** drop-in interchangeable.

### Designing a Dammann splitter inline

To generate the splitter pattern instead of loading one, call
`makedammann2d` and feed its phase into the same workflow:

```python
import numpy as np
import lumenairy as lm

# IFTA-designed 12x12 uniform beam splitter.  Units are SI METRES
# (v4.14.2+); pass plot=False for non-interactive / batch runs.
nf, ff, (cell_dx, cell_dy) = lm.makedammann2d(
    periodx=71.51e-6, periody=71.51e-6, waveln=1310e-9,
    diforders=np.ones((12, 12)), phaselevels=8,
    itr=3000, plot=False, seed=42)

# nf is the COMPLEX unit-cell field (phase-only exp(i*phi)); take its
# angle to get the radians that create_periodic_phase_mask wants.
phi = np.angle(nf)
doe_mask = lm.create_periodic_phase_mask(N, dx, phi, cell_dx)
```

See [Phase quantization (Dammann)](#phase-quantization-dammann) below
for the full `makedammann2d` signature, the SI-units migration, and the
`ff` far-field diagnostic.

---

## ⚠️ The silent-drop pitfall

**Why this happens, physically.**  The refractive propagators only
know how to turn an index jump times a surface sag into phase
(`(n₂ − n₁) · sag`).  A Zemax `Diffractive` placeholder has air on
*both* sides and *zero* sag, so to those propagators it is literally a
pane of nothing.  The actual diffraction lives in a phase map stored
**outside** the prescription dict, so unless you multiply it in by
hand it never enters the calculation.  The arithmetic stays
self-consistent and the call succeeds — which is exactly what makes
this failure silent and dangerous.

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

- **Sign convention.**  LumenAiry uses `exp(−iωt)` time dependence
  (see [[Theory and Conventions]]).  Transmissive masks apply
  `t(x, y) = exp(+i · φ(x, y))`, where `φ` carries whatever sign
  the design specifies — no implicit sign flip.  A converging-
  lens DOE has `φ_lens(r) = −kr²/(2f)` (negative quadratic for
  `f > 0`); multiplied as `exp(+i · φ_lens) = exp(−ikr²/(2f))`,
  this gives the standard converging-wavefront transmittance.
  Bake the sign into `φ` at construction time; the per-pixel
  multiply does no sign manipulation of its own.
- **Centering.**  `create_periodic_phase_mask` centres the unit cell at the simulation grid origin `(x=0, y=0)`.  If your design intent is for the DOE to be laterally offset (e.g., aligned to a specific emitter or to a Zemax aperture center), pre-shift the input field with a linear-phase ramp or roll the unit cell before calling.
- **Absolute phase.**  Shifting the DOE by `Δx` multiplies the m-th order's coefficient by `exp(2πi · m · Δx / Λ)`.  For multi-emitter coherent systems, keep the centering consistent — every emitter must see the same DOE position.

---

## Sampling, aliasing, and Nyquist requirements

**The intuition: two independent sampling jobs.**  There are two
separate things the grid has to do well, and they fail in different
ways.  (1) *Drawing the DOE* — the simulation pixels must be fine
enough that the element's little phase ramps aren't rendered jaggy
(`dx ≪ Λ`); get this wrong and the *element itself* is mis-shaped
before any light hits it.  (2) *Carrying the diffracted beams* — the
grid must be able to propagate the steepest outgoing order without it
"wrapping around" the FFT (Nyquist); get this wrong and a real
high-angle order silently folds back and lands on top of a fake one.
In a typical lens design *both* margins are ~20× (see the table), so you
rarely think about it — but a sub-wavelength or very-high-order DOE can
violate (2) and produce a plausible-looking but physically wrong order
map.

For a periodic DOE of period `Λ` operating up to order `m_max`, the highest-spatial-frequency component is `k_x = m_max / Λ`.  Two sampling constraints to verify:

| Constraint | Requirement |
|---|---|
| **DOE phase resolution** | `dx ≪ Λ` so the unit cell is well-sampled.  E.g. `Λ = 71.5 µm, dx = 0.3 µm` → 238 samples/period — comfortable. |
| **Post-DOE propagation Nyquist** | `m_max / Λ ≪ 1 / (2 dx)` so every order propagates without aliasing.  E.g. `m_max=6, Λ=71.5 µm` → 0.084 cyc/µm vs Nyquist 1.67 cyc/µm — ~20× margin. |

If the simulation grid pitch is comparable to or larger than the DOE unit-cell pitch, `create_periodic_phase_mask` does nearest-neighbour downsampling and aliasing is possible.  For deeply sub-pixel DOE features, pre-average the *complex* transmission `exp(i·φ)` over each simulation pixel before tiling.

---

## Phase quantization (Dammann)

> **Coherent-uniformity caveat — equal-brightness ≠ phase-locked.**
> `makedammann2d`'s IFTA optimiser targets *amplitude* uniformity
> ($|c_{mn}|$ constant across the target orders) and lets *phase*
> float ($\arg c_{mn}$ converges to whatever the algorithm finds).
> In plain terms: the algorithm makes every output spot equally
> *bright*, but it does not care about the relative *phase* between
> spots — it lets them drift to whatever is convenient.  That is
> perfectly fine if you just want N equal beams (a beam splitter).
> But if you later want those beams to *interfere coherently* —
> phased-array combining, multi-emitter interferometry, coherent
> beam combining — you need an optimiser that pins the phases too,
> which is outside `makedammann2d`'s current scope.  This is the
> most common surprise for users coming from the coherent-VCSEL /
> phased-array side.

**How IFTA designs the pattern (the ping-pong picture).**  The
Iterative Fourier Transform Algorithm bounces a candidate field back
and forth between two planes, enforcing what it knows in each: in the
**far field** it overwrites the order amplitudes with the desired
uniform target (but keeps the phases it found); back in the **near
field** it forces the element to be phase-only and quantised to
`phaselevels` steps (but keeps the resulting far-field directions).
Each round trip is one "ping-pong," and the constraints are tightened
gradually (simulated-annealing style) so the design settles into a
quantised phase mask whose Fourier transform is a uniform spot array.
The number of `itr` iterations is how many ping-pongs it gets.

`makedammann2d` produces a discrete phase mask with a fixed
number of levels (default 8: `0, π/4, π/2, …, 7π/4`).  This is a
*design* constraint — IFTA at 8 levels gives ~few-percent
amplitude ripple across the target orders.  The **simulation**
faithfully renders whatever pattern the design produced; the
orders come out as the Fourier coefficients of that quantised
phase.  Increasing the level count tightens the design's
amplitude uniformity; it doesn't affect simulation correctness.

### `makedammann2d` signature, units, and return value

```python
nf, ff, (dx, dy) = lm.makedammann2d(
    periodx=61e-6, periody=61e-6,   # grating periods [m]  (SI metres)
    waveln=1.31e-6,                 # design wavelength [m] (SI metres)
    phaselevels=8,                  # number of quantised phase steps
    diforders=None,                 # target-order amplitudes; None -> ones((12,12))
    itr=3000,                       # IFTA iteration count
    plot=True,                      # interactive matplotlib progress windows
    plot_every=50, diffractionthr=0.25, nfmov=0.5,
    save_path=None, seed=None, _legacy_units='auto')
```

It returns a **3-tuple** `(nearfield, farfield, (dx, dy))`:

- `nearfield` — the **complex** unit-cell field (phase-only,
  `exp(i·φ)` quantised to `phaselevels`).  This is *not* a phase
  array; take `np.angle(nearfield)` when a phase in radians is
  expected (e.g. for `create_periodic_phase_mask` or
  `save_phase_file`).
- `farfield` — the complex Fourier-plane field at the last iteration.
  This is a **free diagnostic**: `np.abs(farfield)**2` shows the
  realized order intensities, so you can verify order uniformity
  directly without running a separate propagation.
- `(dx, dy)` — the near-field pixel spacing in **metres** (equal for
  square gratings).

**Units are SI metres (v4.14.2+).**  Pass `periodx=71.51e-6` /
`waveln=1310e-9`, not bare micrometres.  Under the default
`_legacy_units='auto'` the function emits a `DeprecationWarning` and
auto-rescales by `1e-6` when an input looks like micrometres
(heuristic: value > 1 mm); any input above **1 m** is rejected with a
`ValueError`.  THz / MMW designs with genuinely mm-scale SI periods or
wavelengths should pass `_legacy_units='SI'` to bypass the heuristic.

**Pass `plot=False` for non-interactive runs.**  The default
`plot=True` opens blocking matplotlib windows every `plot_every`
iterations — fine for interactive design, but it will hang a batch or
headless script.  Use `save_path='dammann_12x12.dat'` to write the
final quantised phase straight to a `load_phase_file`-compatible CSV.

---

## When the thin-DOE approximation breaks down

The `E *= exp(i·φ)` model is exact for a **zero-thickness** phase element with paraxial input.  Three situations where it stops being exact:

1. **Finite-thickness DOE.**  A real etched substrate has thickness `d` and refractive index `n`.  Strictly, the transmission is `exp(i k₀ n d) · exp(i Δφ(x,y))` plus in-medium propagation `T(d/n)`.  For zero-thickness DOEs in your prescriptions (typical for Zemax `Diffractive` placeholders), this is moot.  For thick DOEs, you'd need to split: half-substrate ASM → phase apply → half-substrate ASM, ideally at the in-medium wavelength.
2. **Wide-angle / high-NA inputs.**  The thin model assumes the local grating sees the input ray as approximately on-axis.  At marginal-ray angles approaching the grating's nominal angle, full-vector / finite-thickness treatment is needed.  LumenAiry's `thin_grating_efficiency_1d` (in [`lumenairy.elements.thin_grating`](Function-Reference#thin-grating-scalar-lumenairyelementsthin_grating)) is the *analytical scalar approximation* — useful for low-contrast, large-period gratings and as a quick first pass (its companion `grating_efficiency_vs_wavelength` sweeps the same scalar model across wavelength).  Its module docstring is explicit that it is **not** RCWA.  When the scalar model is not enough, escalate *within LumenAiry* to the native rigorous solvers (next subsection) — external solvers are now only an optional cross-check.
3. **Polarization-sensitive metasurfaces.**  The scalar `exp(i·φ)` model averages over polarization.  For Jones-style metasurfaces with different x/y phase profiles, use `JonesField` and apply two scalar masks per component (see [[Function Reference Polarization]]) — or, for a rigorous vector answer, the Jones-valued RCWA / PMM entry points below (`rcwa_jones_1d` / `rcwa_jones_2d` / `pmm_jones_2d`).

For your typical TX/RX optical-system DOE at 1310-1550 nm with paraxial input through a slow lens chain, none of the above is in play — the thin scalar model is the right tool.

### Going rigorous: native RCWA and PMM

When the thin scalar model breaks down, **stay inside LumenAiry** —
v5.14.3 ships two full native rigorous-grating subsystems, both
top-level exports.  The thin DOE multiply asks "what plane waves does
this *infinitely thin* phase screen emit?"; these solvers instead solve
Maxwell's equations inside a grating of *real thickness and contrast*,
so they capture finite depth, high index contrast, sub-wavelength
periods, polarization, and oblique incidence that the scalar model
averages away.

- **Fourier Modal Method / RCWA** — expands the field in Fourier
  harmonics and matches modes layer-by-layer via an S-matrix, with
  Li's inverse rule for fast convergence on high-contrast gratings.
  Use **`rcwa_efficiency_1d`** for a 1-D binary grating (returns
  `(orders, R_eff, T_eff)`; pass refractive *indices*, `polarization`
  `'te'`/`'tm'`, `n_orders`, `angle`), **`rcwa_jones_1d`** for the
  full anisotropic / Jones response (takes *permittivity* `eps = n²`),
  **`rcwa_efficiency_2d`** / **`rcwa_jones_2d`** for crossed 2-D
  gratings, and the **`RCWAStack`** class for multilayer stacks.
  GPU (`use_gpu=True`) and differentiable JAX backends are available.
- **Polynomial Modal Method / PMM** — a spectral-element solver with
  **no Fourier-truncation floor**, which makes it the better tool for
  resonant, slanted, or otherwise hard-to-converge gratings.  Use
  **`pmm_efficiency_1d`** (and `pmm_efficiency_1d_slanted`),
  **`pmm_efficiency_2d`** / **`pmm_jones_2d`**, and the
  **`PMMStack`** / **`PMM2DStack`** classes; `*_vs_wavelength`
  variants sweep spectra and a convergence classifier helps pick the
  order count.

For full signatures and convergence guidance see
[[Function-Reference-RCWA]] and [[Function-Reference-PMM]].

> **External solvers are now optional cross-checks only.**  S4,
> inkstone, grcwa, meep, RSoft / Lumerical are no longer the
> recommended path; the native `rcwa_*` / `pmm_*` families cover the
> rigorous case.  Reach for an external solver only to *cross-validate*
> a LumenAiry result, not to obtain one.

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

- **[`lumenairy.doe`](Function-Reference#doe--io-lumenairydoe)** — `create_periodic_phase_mask`, `create_microlens_array`, the diffractive-lens trio, `makedammann2d`, `load_phase_file`, `save_phase_file`, `load_fits_field`.
- **[`apply_doe_phase_traced`](Function-Reference-Raytrace#apply_doe_phase_traced)** — geometric ray-trace direction shift for thin gratings (chief-ray distortion analysis, optimization merit functions).
- **[[Function Reference Lenses]]** — `apply_real_lens` and friends; the silent-drop pitfall is documented on each function's page.
- **[[Theory and Conventions]]** — sign convention, units, ASM math.
- **[`lumenairy.elements.thin_grating`](Function-Reference#thin-grating-scalar-lumenairyelementsthin_grating)** — `thin_grating_efficiency_1d` (analytical scalar thin-phase-grating efficiencies, explicitly *not* RCWA) and `grating_efficiency_vs_wavelength` (the spectral sweep of the same model).
- **[[Function-Reference-RCWA]]** — native rigorous Fourier Modal Method: `rcwa_efficiency_1d`, `rcwa_jones_1d`, `rcwa_efficiency_2d`, `rcwa_jones_2d`, `RCWAStack` (vector, finite-thickness, high-contrast / sub-wavelength gratings).
- **[[Function-Reference-PMM]]** — native rigorous Polynomial Modal Method (no Fourier-floor): `pmm_efficiency_1d`, `pmm_efficiency_1d_slanted`, `pmm_efficiency_2d`, `pmm_jones_2d`, `PMMStack`, `PMM2DStack` (resonant / slanted / spectral-element cases).
