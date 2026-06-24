# Internal-Field Reconstruction (in-structure E/H for RCWA & PMM stacks)

> Verified against LumenAiry **v5.14.3**.
> Companion pages: [[Function-Reference-RCWA]], [[Function-Reference-PMM]],
> [[Physics-VIII-Diffractive-Optical-Elements]] (§6, the limits of scalar
> theory), [[Physics-IX-Polarization-and-Vector]], [[Theory-and-Conventions]].
> Source modules: `lumenairy/elements/rcwa/stack.py` (`RCWAStack`,
> `RCWAResult`) and `lumenairy/elements/pmm/{stack.py, stack2d.py}`
> (`PMMStack`, `PMM2DStack`).

A far-field grating solve tells you the *outside* story: how much light
bounces back (R), how much passes through (T), and at what angles.  It
says nothing about the light that lives *inside* the structure — the
standing wave rattling between two layers, the bright hot spot in a
high-index ridge, the field that piles up by orders of magnitude at a
guided-mode resonance, or the evanescent skin clinging to the back of a
metal film.  Those in-structure fields are what set the absorption, the
damage threshold, the local heating, and the field-enhancement figure of
merit a metasurface designer actually cares about.

This page is the X-ray.  It documents how to ask LumenAiry's native
rigorous solvers — RCWA and PMM, both shipping in v5.14.3 — to hand back
the full six-component electromagnetic field $(E_x, E_y, E_z, H_x, H_y, H_z)$
at any depth inside the stack, plus the matching **per-layer absorption**
breakdown that says *where* the lost power went.

> **Stale-doc note.**  [[Physics-VIII-Diffractive-Optical-Elements]] used
> to say LumenAiry "has no rigorous solver yet."  That is no longer true:
> as of v5.14.3 the library ships two *native* rigorous Maxwell engines
> (RCWA and PMM) with full internal-field reconstruction.  External
> solvers (`grcwa`, `S4`, `inkstone`, `meep`) are now optional
> cross-check **oracles**, not the path.

---

## 1. Seeing the field INSIDE a grating

A diffraction-efficiency table — `orders, R, T` — is a *boundary*
quantity.  It is the amplitude of each outgoing plane wave evaluated at
the entrance and exit planes, far above and far below the grating.  Two
physically different structures can produce nearly identical R/T tables
while having wildly different *internal* fields: one might quietly dump
30% of the incident power into ohmic heating in a thin buried metal
liner, the other might ring up a 50× field enhancement in a dielectric
gap.  You cannot see either from the far field alone.

The internal field is also the only honest way to answer engineering
questions:

- **Where is the hot spot?**  Plot $|E|^2$ versus depth and lateral
  position; the field-enhancement peak is the sensor / nonlinear /
  damage-relevant quantity.
- **Where did the light go?**  Integrate the local loss density layer by
  layer (§6) and confirm it sums back to $A = 1 - R - T$.
- **Did I get the handedness right?**  A circularly polarized drive that
  reconstructs with the wrong sense of rotation is a silent bug; the two
  independent engines catch each other (§2).

The reconstruction is built on the standard modal picture.  Inside each
layer the rigorous solver has already found a basis of guided / leaky
**eigenmodes**; the total field at depth $z$ is a superposition of the
forward-decaying and backward-decaying mode sets with amplitudes fixed
by the interface-matching (S-matrix) cascade.  Reconstruction simply
evaluates that superposition on a real-space grid — see §5 for the
numerically careful way it is done.

---

## 2. Two engines, one picture: RCWA vs PMM

LumenAiry computes the in-grating field two independent ways, and they
agree.  That redundancy is not an accident — it is the validation
strategy.

**RCWA (Rigorous Coupled-Wave Analysis / Fourier Modal Method).**
Expands the field in a finite comb of Fourier harmonics (plane waves),
solves the in-layer eigenvalue problem in that truncated basis, and
stitches layers with S-matrices.  Fast and fully general (1-D, 2-D
crossed, anisotropic / liquid-crystal tensor layers).  Its one weakness
is the **Gibbs phenomenon**: a sharp permittivity wall is a step
function, and a truncated Fourier sum of a step rings.  Near a
high-contrast wall the reconstructed field oscillates; the `filter='lanczos'`
option (§4) damps that ringing for visualisation.

**PMM (Polynomial Modal Method).**  Lays down a flexible spectral-element
polynomial mesh whose element boundaries **snap exactly onto every
dielectric wall**.  Because no basis function straddles a discontinuity,
there is **no Gibbs ringing in x** and the in-plane convergence is
spectral — but it costs a denser nodal grid and is restricted (for
internal fields) to all-vertical, in-plane stacks.

**Validated parity (v5.14.3).**  The two reconstructions **co-register
pointwise** — same grid conventions, same carriers, same output layout —
so you can overlay them and difference them cell-by-cell.  This is
exactly how the v5.14.3 sign / handedness bugs were caught: the PMM
internal-field oracle on a uniform film pinned the modal-H sign
conventions and exposed the RCWA complex-incident handedness bug fixed in
§4.  The two engines disagreeing at a single node is a tripwire.

| | RCWA (`RCWAStack` / `RCWAResult`) | PMM (`PMMStack`, `PMM2DStack`) |
|---|---|---|
| Basis | truncated Fourier harmonics | spectral-element polynomials |
| In-x at a sharp wall | rings (Gibbs); `filter='lanczos'` damps | wall-snapped, no Gibbs floor |
| Geometry | 1-D, 2-D crossed, tensor / anisotropic | 1-D (`PMMStack`), 2-D crossed (`PMM2DStack`) |
| Internal-field scope | uniform / isotropic-cell / **in-plane** tensor layers | **all-vertical, in-plane** stacks only |
| Per-material absorption split | no | yes (1-D `PMMStack` only) |
| Grid output | `(nz, ny, nx)` cubes on a centred unit cell | 1-D nodal grid (or uniform `nx` resample) |

Reach for **RCWA** as the default workhorse (general geometry, fast).
Reach for **PMM** when RCWA's Fourier truncation struggles — sharp
high-contrast corners and deep gratings — or when you want the
per-material loss split.

---

## 3. How to ask for the field: `solve(retain_internal=True)` then `internal_field(z)`

Reconstructing the inside is **opt-in at solve time**, because it costs
extra work and memory: the solver must keep every layer's modal matrices
($W$, $V$, eigenvalues, permittivity operators) and the cumulative
partial S-matrices that bracket each layer.  A hot efficiency sweep does
not want that overhead, so it is off by default.  Once you have asked for
it, you can query any depth as many times as you like.

The pattern is the same in all three engines:

1. Build the stack and set the source.
2. `solve(retain_internal=True)`.
3. Call `internal_field(z, ...)` at whatever depths you want.

### RCWA — `RCWAStack.solve` / `RCWAResult.internal_field`

```python
RCWAStack.solve(*, retain_internal=False, stabilize=False, symmetry=False)
    -> RCWAResult
```

`retain_internal=True` retains the per-layer modes and the gap-free
partial S-matrices needed by `RCWAResult.internal_field` and
`RCWAResult.layer_absorption`.  It costs an extra $O(n\_\mathrm{layers})$
star-product sweep and keeps the per-layer $2N \times 2N$ matrices.

> **Fences.**  `retain_internal=True` is **NumPy / CuPy only** — the JAX
> (differentiable) path does not retain it (it warns and returns the
> efficiencies *without* internal-field data; re-solve with NumPy inputs
> for field maps).  It is also **incompatible with out-of-plane tensor
> layers** (the partial-S recovery is symmetric-mode based and raises
> `NotImplementedError`), and the `symmetry=True` even-parity fast path
> falls back to the full solve when `retain_internal=True` is requested.

```python
RCWAResult.internal_field(
    z, *, component="all", nx=64, ny=None, dx=None, dy=None,
    layer=None, incident=(1.0, 0.0), filter="none") -> dict
```

- **`z`** *(float or array-like)* — depth(s) [m] measured from the **TOP**
  of the stack (the superstrate interface).  With `layer=i` given, `z` is
  instead the **local** depth inside layer `i` (`0` = its top).
- **`component`** *(`'E'` | `'H'` | `'all'`, default `'all'`)* — which
  field(s) to return.
- **`nx`, `ny`** *(int)* — real-space grid; `ny` defaults to 1 for a 1-D
  stack, else `nx`.
- **`dx`, `dy`** *(float, optional)* — grid pitch [m]; default tiles one
  unit cell (`period / n`).  Match these to `to_multiorder_field` to
  co-register the near field with the far field.
- **`layer`** *(int, optional)* — force a layer index (then `z` is local
  to that layer); default maps each `z` to its layer via the cumulative
  thicknesses.
- **`incident`** *(complex pair, default `(1.0, 0.0)`)* — incident Jones
  vector $(E_x, E_y)$.  See the handedness gauge note in §4.
- **`filter`** *(`'none'` | `'lanczos'`, default `'none'`)* — Lanczos
  damping of the high orders (Gibbs suppression; a smoothing aid, not
  energy-exact).

### PMM (1-D) — `PMMStack.solve` / `PMMStack.internal_field`

```python
PMMStack.solve(*, stabilize=None, retain_internal=False)
    -> (orders, R_eff, T_eff, jones_reflection)
```

```python
PMMStack.internal_field(
    z, *, component="all", incident=None, pol=None, nx=None, layer=None)
    -> dict
```

- **`z`** — depth(s) [m] from the stack TOP (or local with `layer=i`).
- **`incident`** *(complex pair, optional)* — incident Jones $(E_x, E_y)$;
  default x-polarized.  **Mutually exclusive** with `pol`.
- **`pol`** *(0 | 1, optional)* — legacy selector (0 = incident $E_x$,
  1 = $E_y$).
- **`nx`** *(int, optional)* — resample onto a **uniform** x grid of `nx`
  points (barycentric evaluation of the spectral interpolant).  Default:
  the exact (non-uniform) GLL nodal grid, returned in `'x'`.
- **`layer`** *(int, optional)* — force a layer index.

> **Fences.**  Requires a prior `solve(retain_internal=True)` on an
> **all-vertical, in-plane** stack.  Any slanted or out-of-plane layer
> promotes the cascade to the general forward/backward S-matrix, for
> which `retain_internal=True` raises.  NumPy only (the JAX path raises).

### PMM (2-D crossed) — `PMM2DStack.solve` / `PMM2DStack.internal_field`

```python
PMM2DStack.solve(*, retain_internal=False)
    -> (orders, R, T, jones_reflection)
```

```python
PMM2DStack.internal_field(
    z, *, component="all", nx=64, ny=None, dx=None, dy=None,
    layer=None, incident=(1.0, 0.0), filter="none") -> dict
```

The 2-D signature mirrors `RCWAResult.internal_field` exactly (same grid
conventions, carriers, and output layout, so the two co-register
pointwise).  `retain_internal=True` is restricted to **symmetric** — i.e.
in-plane, vertical — cascades; an out-of-plane (`gen`-mode) layer raises,
and the JAX / tensor paths raise.

### A minimal RCWA call

```python
import numpy as np
import lumenairy as la

stack = la.RCWAStack(period=0.8e-6, n_superstrate=1.0, n_substrate=1.5,
                     n_orders=21)
stack.add_layer(0.20e-6, eps=2.1)                  # uniform dielectric spacer
cell = np.where(np.arange(64) < 32, 2.4 ** 2, 1.0)  # 1-D binary ridge cell
stack.add_layer(0.30e-6, eps_cell=cell)            # patterned high-contrast ridge
res = stack.set_source(1.31e-6, theta=0.0).solve(retain_internal=True)

# Field everywhere from top to bottom, x-polarized drive:
depths = np.linspace(0.0, 0.50e-6, 200)
F = res.internal_field(depths, component="all", nx=128)
# F['Ex'], F['Ey'], F['Ez'], F['Hx'], F['Hy'], F['Hz'] each (200, 128)
# (the ny axis is dropped for a 1-D stack); F['z'], F['x'], F['y'] are axes.
I = np.abs(F['Ex'])**2 + np.abs(F['Ey'])**2 + np.abs(F['Ez'])**2  # |E|^2(z, x)
```

---

## 4. What comes back, and the conventions that bite

A reconstructed field is *meaningless* until its sign and time
conventions are pinned — and this is exactly where silent bugs live.

### Return contract

`internal_field` returns a **dict**.  Per the requested `component` it
holds some of `{'Ex','Ey','Ez','Hx','Hy','Hz'}`, plus the axis arrays.

- **RCWA / `PMM2DStack`** — each field is a `(nz, ny, nx)` complex array
  (the `ny` axis is dropped when `ny == 1`, e.g. a 1-D RCWA stack), plus
  `'z'` (the depth samples), `'x'`, `'y'` (the grid axes).  Fields live on
  a **centred** $(ny, nx)$ grid of one unit cell.
- **`PMMStack` (1-D)** — scalar `z` gives 1-D `(n_x,)` arrays and an int
  `'layer'`; array `z` gives `(nz, n_x)` arrays and an `(nz,)`
  `'layer'` index array.  Also returns `'x'`, `'z'`.  The fields are the
  **full Bloch fields** (envelope × carrier $e^{i k\_{x0} x}$).

All fields are in the **public** $e^{-i\omega t}$ time convention (the
internal solver runs in the conjugate gauge and conjugates back on
output), SI units, and the registry's $\mathrm{Im}(\varepsilon) > 0$
loss sign (passive media absorb).

### Three load-bearing facts

**(1) Complex (circular / elliptical) incidence uses a specific gauge — get it wrong and you flip the handedness.**
The cascade runs in the internal (conjugate) gauge and the output is
conjugated back, so a **public** incident Jones $(e\_{x0}, e\_{y0})$ must
enter the reconstruction **conjugated**:

$$
\mathrm{conj}\big(S(\mathrm{conj}(\mathrm{inc}))\big) = e_{x0} F^{\mathrm{pub}}_x + e_{y0} F^{\mathrm{pub}}_y,
$$

the public-linear superposition.  Real incidents are unchanged, but a
**complex** (circular / elliptical) drive previously returned the field
of the *conjugated* incident — i.e. the **opposite handedness**.  This
was a genuine bug, caught by the PMM internal-field co-registration
oracle (2026-06-11) and fixed in v5.14.3.  You do not have to do anything
special — just pass your physical Jones vector to `incident=` — but be
aware that the right answer for a right-circular drive requires this
gauge handling under the hood.

**(2) The magnetic field $H$ carries a specific scale — and the 1-D PMM partner has the OPPOSITE sign.**
RCWA and 2-D PMM build $H$ from the modal partner $u$ with the
co-registered $-i \eta_0$ scale:

$$
H_x = -i u_x, \qquad H_y = -i u_y \quad\text{(RCWA, \texttt{PMM2DStack})}.
$$

The **1-D `PMMStack` modal $V$-partner is built with the opposite sign
convention** ($+i$, not $-i$):

$$
H_x = +i u_x, \qquad H_y = +i u_y \quad\text{(\texttt{PMMStack})}.
$$

This is **not a typo** — it is oracle-pinned.  The 1-D PMM $V$-partner is
assembled with the opposite-sign block, and the $+i$ is exactly what
makes the reconstruction co-register with RCWA on a uniform film (the
forward vacuum wave satisfies $H_y = +E_x$).  Both choices yield the
*same physical* $H$; they differ only because the two solvers' internal
$u$ has opposite sign.  (As of v5.14.3 the 1-D PMM `internal_field`
returns $H$ in this RCWA-co-registered $-i \eta_0$ scale — changed from
the raw modal-convention envelope the day-one v5.14.2 method returned.)

**(3) Internal fields INCLUDE evanescent orders; the far field does not.**
The near field genuinely needs the evanescent (sub-cutoff) harmonics —
they are the exponentially-localised skin at a wall or a metal interface.
So `internal_field` sums over **all** retained orders (carriers for every
harmonic, propagating *and* evanescent).  Contrast this with the
far-field reconstruction `RCWAResult.to_multiorder_field`, which keeps
**only the propagating orders** ($\mathrm{Re}(k_z) > 0$) because an
evanescent carrier would be a non-physical fast-oscillating plane wave
far from the structure.  (The raw per-order data behind that bridge is
`RCWAResult.per_order_amplitudes(port=...)`, which returns the per-order
tangential `Ex`/`Ey` amplitudes and normalised `kx`/`ky`/`kz` — the
tangential amplitudes alone are *not* an efficiency; recovering one needs
the Poynting weight $\mathrm{Re}(k\_{z,m}/k\_{z,\mathrm{inc}})$.)  If you
compare a near-field slice against a far-field reconstruction, this is why
they differ near sharp features.

### The longitudinal $E_z$ / $H_z$ note

The transverse components $(E_x, E_y, H_x, H_y)$ come straight from the
modal superposition.  The **longitudinal** components come from Maxwell's
curl relations.

**RCWA** applies the inverse-permittivity rule to the curl of $H$, and reads the curl of $E$ for $H_z$, with $K_x, K_y$ the diagonal transverse-wavevector operators:

$$
E_z = \varepsilon^{-1}\big(-(K_x H_y - K_y H_x)\big), \qquad
H_z = K_x S_y - K_y S_x.
$$

**PMM (1-D)** evaluates the same relations with $\partial_x$ taken by per-element spectral derivatives and averaged at shared (wall) nodes:

$$
E_z = \dfrac{i}{k_0}\dfrac{1}{\varepsilon_{zz}}
\big(\partial_x H_y + i k_{x0} H_y\big), \qquad
H_z = -\dfrac{i}{k_0}\big(\partial_x E_y + i k_{x0} E_y\big).
$$

A consequence: **at a sharp permittivity wall the value of the
wall-normal field is a convergent compromise.**  In PMM, $E_x$ is the
wall-normal component, and at a segment wall the $C^0$ nodal basis stores
a single (convergent) compromise value rather than the two-sided limit;
$E_z$ and $H_z$ are averaged at shared nodes.  In RCWA the same physics
shows as Gibbs ringing that `filter='lanczos'` smooths.  Neither is
"wrong" — the normal $D$ continuity makes $E_x$ genuinely discontinuous
at the wall, and a single-valued grid sample necessarily reports a
weighted average there.

---

## 5. Numerical stability: why deep lossy layers used to blow up

This is the trust paragraph.  A naive reconstruction is a correctness
*and* an overflow trap, and the fix is the whole reason
`internal_field` can be relied upon inside thick absorbers.

**The trap.**  Inside a layer the field is the sum of a forward-decaying
mode set with amplitude $c^+$ and a backward-decaying set with amplitude
$c^-$.  A naive implementation references **both** amplitudes to the
layer's **TOP** and writes the backward wave as $c^- e^{+\lambda k_0 z}$.
For a lossy layer $\mathrm{Re}(\lambda) > 0$, so that exponential *grows*
with depth — like $e^{+ \mathrm{loss}\cdot\mathrm{depth}}$.  In a thick
metal film it overflows to `inf`/`NaN`, and the poisoned field silently
**zeroes the absorption** (`layer_absorption` returns nothing useful with
no error).

**The fix.**  Reference the **forward** wave to the layer **TOP** (local
depth $z$) and the **backward** wave to the layer **BOTTOM** (distance
$L - z$ from the bottom):

$$
\text{forward} = c^+ e^{-\lambda k_0 z}, \qquad
\text{backward} = c^-_{\mathrm{bot}} e^{-\lambda k_0 (L - z)}.
$$

Now **both** exponents are $\le 0$ on the forward branch
($\mathrm{Re}(\lambda) \ge 0$), so every exponential only **decays** — no
overflow, ever.  This is the *same field* as the old top-referenced
form, evaluated in a numerically-stable order: with $X = e^{-\lambda k_0 L}$
one has the algebraic identity $c^- = X c^-\_{\mathrm{bot}}$.

The amplitudes themselves come from **gap-free partial S-matrices**:
`solve(retain_internal=True)` keeps the cumulative S-matrices that
bracket each layer's top plane (`S_above`, `S_below`, `S_below_bot`), and
$c^+$ at the top / $c^-\_{\mathrm{bot}}$ at the bottom are recovered from a
single $2N \times 2N$ solve per layer:

$$
c^+ = \big(I - S^{\mathrm{above}}_{22} S^{\mathrm{below}}_{11}\big)^{-1} S^{\mathrm{above}}_{21} c_{\mathrm{inc}}, \qquad
c^-_{\mathrm{bot}} = S^{\mathrm{below,bot}}_{11} (X c^+).
$$

This recovery uses the *same* gap-free interface / propagation /
Redheffer sequence as the global solve — re-star-producting `S_above[0]`
with `S_below[0]` reproduces the global S used for R/T — so the
internal field and the far field are consistent by construction.  All
three engines (RCWA, 1-D PMM, 2-D PMM) use this bottom-referenced
backward convention.

---

## 6. Where did the light go? Per-layer (and per-material) absorption

The total absorptance $A = 1 - \sum R - \sum T$ tells you **how much**
power was lost.  It does not tell you **where**.  `layer_absorption`
attributes it layer by layer by integrating the local loss density, and
normalises the result so the layers **sum back to $A$** — an
energy-honest cross-check between the internal field and the far field.

### RCWA — `RCWAResult.layer_absorption`

```python
RCWAResult.layer_absorption(*, nx=64, ny=None, nz_per_layer=8)
    -> (2, n_layers) ndarray
```

Returns the absorbed fraction in each layer; **row 0 for incident
$E_x$, row 1 for incident $E_y$**, with `row.sum() == absorptance()[row]`
by construction.  The local loss density it integrates is

- **scalar (uniform / isotropic-cell) layer:** $\mathrm{Im}(\varepsilon) |E|^2$;
- **anisotropic (tensor) layer:** the full quadratic form
  $\mathrm{Im}\big(E^{\ast}\cdot\varepsilon\cdot E\big)$ — the rigorous
  power-loss operator, which reduces to $\mathrm{Im}(\varepsilon) |E|^2$
  for a diagonal medium.  The reconstructed $(E_x, E_y, E_z)$ is
  contracted against the local $\mathrm{Im}(\varepsilon\_{\text{tensor}})$.

`nx`, `ny` set the lateral cell sampling and `nz_per_layer` (default 8)
the number of depth quadrature planes per layer.  Uniform, isotropic-cell,
and **in-plane** tensor layers are supported; **analytic-shape** layers
raise `NotImplementedError` (their local $\mathrm{Im}(\varepsilon)$ map is
not reconstructed here).  Requires `solve(retain_internal=True)`.

### PMM (1-D) — `PMMStack.layer_absorption`, including the per-material split

```python
PMMStack.layer_absorption(*, by_material=False)
    -> (n_layers, 2) ndarray            # or (A, by_material_dict) if by_material
```

Returns an `(n_layers, 2)` array (one column per incident polarization,
the `solve` row order) computed from the **internal z-Poynting flux
difference** across each layer, normalised so the totals close against
the far field.  The invariant is

$$
\sum_i A_i \approx 1 - \sum R - \sum T,
$$

an honest closure check, because the fluxes come from the internal modal
amplitudes while R/T come from the Rayleigh far field — two independent
sources that must agree.

The device-engineer feature: **`by_material=True` splits a layer's loss
*by material***.  This answers "how much of this loss is in the Cu vs in
the Ta liner?" directly.  It returns `(A, out)` where `out` maps each
distinct material to its `(2,)` absorbed fraction, attributed by the
per-element lossy volume integral $\mathrm{Im}\big(E^{\ast}\cdot\varepsilon\cdot E\big)$
within each layer (GLL quadrature in x, closed-form in z).  When the
stack was built via `SegmentStackGeometry.to_pmm_stack`, the split is
keyed by **material name** (`"Cu"`, `"Ta"`) — so two twin keys with the
*same* permittivity (the under-tooth-liner trick) split the loss map the
way they split the geometry.  Otherwise the split is keyed by distinct
complex permittivity.

```python
A, by_mat = pmm_stack.layer_absorption(by_material=True)
# A: (n_layers, 2);  by_mat: {'Cu': array([Ax, Ay]), 'Ta': array([...])}
```

### PMM (2-D crossed) — `PMM2DStack.layer_absorption`

```python
PMM2DStack.layer_absorption() -> (n_layers, 2) ndarray
```

The 2-D mirror of the 1-D method, again from the internal z-Poynting
flux difference across each layer, with the same closure invariant:

$$
\sum_i A_i \approx 1 - \sum R - \sum T.
$$

> **2-D has no per-material split yet.**  The retained 2-D modes live in
> the projected Rayleigh basis (the nodal volume data is not stored), so
> `by_material` is not offered in `PMM2DStack` — it is a follow-up if an
> application needs it.  Use the 1-D `PMMStack` for the per-material
> question.

---

## 7. Worked example + validation

A short end-to-end recipe: build a high-contrast grating, retain the
internal field, plot $|E|^2$ versus depth, and read the per-layer
absorption.

```python
import numpy as np
import lumenairy as la

# --- A 2-layer high-contrast grating on glass: a lossy metal liner under a
#     dielectric ridge.  (Im(eps) > 0 == loss, public convention.) ----------
stack = la.RCWAStack(period=0.7e-6, n_superstrate=1.0, n_substrate=1.5,
                     n_orders=21)

# Layer 0: a thin lossy "metal" film (uniform, complex eps -> absorbs).
stack.add_layer(0.03e-6, eps=(-10.0 + 1.5j))        # Drude-like lossy film

# Layer 1: a binary high-index dielectric ridge (no loss).
cell = np.where(np.arange(64) < 32, 3.5 ** 2, 1.0)  # Si-like ridge / air groove
stack.add_layer(0.25e-6, eps_cell=cell)

res = stack.set_source(1.31e-6, theta=0.0).solve(retain_internal=True)

# --- |E|^2 vs depth and lateral position ----------------------------------
depths = np.linspace(0.0, 0.28e-6, 300)
F = res.internal_field(depths, component="E", nx=128)
I = np.abs(F['Ex'])**2 + np.abs(F['Ey'])**2 + np.abs(F['Ez'])**2   # (300, 128)
# I.max(axis=1) is the field-enhancement profile vs depth; the spike sits
# where the standing wave / guided mode piles up.

# --- Where did the light go? ----------------------------------------------
orders, R, T = res.efficiencies()
A_total = res.absorptance()                 # (2,) = 1 - sum(R) - sum(T)
A_layer = res.layer_absorption()            # (2, n_layers)
# Energy-honest: A_layer[p].sum() == A_total[p] by construction.
print("absorptance (Ex, Ey):", A_total)
print("per-layer absorption (row0=Ex, row1=Ey):\n", A_layer)
# The lossy film (layer 0) should carry essentially all of A_total; the
# lossless dielectric ridge (layer 1) carries ~0.
```

**Accuracy.**  The two engines validate each other: RCWA and PMM
internal-field reconstructions **agree pointwise** (same conventions,
same grid, co-registered carriers — the parity that caught the v5.14.3
handedness and modal-sign bugs), and `layer_absorption` **closes against
the far field** — the per-layer fractions sum to $A = 1 - R - T$ to
numerical precision.  If you want a third, fully independent check, run
the same stack through an external oracle (`grcwa` / `S4` / `inkstone`
for RCWA, `meep` for FDTD) and compare the absorptance; LumenAiry's
rigorous per-order efficiencies now come from `rcwa_*` / `pmm_*`
directly, with the external solver as a cross-check only.

---

## See also

- [[Function-Reference-RCWA]] — the native Fourier Modal Method:
  `rcwa_efficiency_1d/2d`, `rcwa_jones_*`, the `RCWAStack` / `RCWAResult`
  OOP API, segment builders, and convergence guidance.
- [[Function-Reference-PMM]] — the native Polynomial Modal Method (no
  Gibbs / staircase floor; slanted gratings): `pmm_efficiency_*`,
  `pmm_jones_*`, `PMMStack`, `PMM2DStack`.
- [[Physics-VIII-Diffractive-Optical-Elements]] §6 — *when* the scalar
  thin-element approximation breaks down and you must escalate to RCWA /
  PMM (near-wavelength period, high index contrast, deep gratings).
- [[Function-Reference-Grating-Geometry]] —
  `SegmentStackGeometry.to_pmm_stack` and the segment / region builders
  that feed the per-material loss split.
- [[Function-Reference-Polarization]] — `JonesField`, the polarization
  pipeline that `RCWAResult.to_jones_field` / `to_multiorder_field` feed
  the far-field reconstruction into.
- [[Physics-IX-Polarization-and-Vector]] — the Jones / Stokes
  conventions behind the complex-incidence handedness gauge.
- [[Theory-and-Conventions]] — the $e^{-i\omega t}$ time convention,
  $\mathrm{Im}(\varepsilon) > 0$ loss sign, and forward-propagation
  $e^{+ikz}$ sign that every field on this page obeys.
- [[Validation-and-Accuracy]] — the cross-engine parity and energy-closure
  test suite.
