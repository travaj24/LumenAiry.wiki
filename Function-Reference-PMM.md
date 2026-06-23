# Function Reference — Polynomial Modal Method (PMM)

The `lumenairy.elements.pmm` package is LumenAiry's **highest-accuracy
rigorous grating engine** — a full vector-Maxwell solver for periodic
structures that, unlike RCWA, does **not** expand the field in a
truncated Fourier series.  Every function on this page is re-exported at
the top level, so `lumenairy.pmm_efficiency_1d` and
`lumenairy.elements.pmm.pmm_efficiency_1d` are the same object; the
examples below assume `import lumenairy as la`.

> **This is a rigorous Maxwell solver, not the scalar `thin_grating`
> model.**  The `thin_grating_efficiency_1d` family (Physics chapter
> [[Physics-VIII-Diffractive-Optical-Elements]] §1) multiplies the field
> by a phase screen $e^{i\phi}$ and assumes zero reflection.  The PMM
> solves the in-grating wave equation *exactly* — real eigenmodes inside
> the structure, S-matrix interface matching at the entrance and exit
> faces, polarization-resolved reflection **and** transmission.  Reach for
> it (or for [[Function-Reference-RCWA]]) when the thin-element
> approximation breaks: sub-wavelength period, deep grooves, high index
> contrast, metals, steep angles, or any polarization-sensitive design.

All public functions use LumenAiry's **public physics conventions**
(see [[Theory-and-Conventions]]): the $e^{-i\omega t}$ time convention,
SI metres, and refractive index $n = n + i\kappa$ with $\kappa > 0$ (so
permittivity $\mathrm{Im}(\varepsilon) > 0$) meaning **loss**.  These are
*identical* to the RCWA family's, so you can swap `pmm_*` for `rcwa_*` on
the same geometry and compare per-order efficiencies directly.

> **Want to understand *how* the solve works?**  [[Physics-XIV-PMM-Polynomial-Modal-Method]]
> is a from-scratch, intuition-first walkthrough — why a Fourier basis
> rings at a wall, how the wall-snapped spectral-element mesh fixes it, the
> nodal eigenproblem, and the slanted-wall coordinate-shear trick — with
> the math shown. Read it before (or alongside) this API reference.

---

## 1. What the PMM is, and why "non-Fourier" matters

RCWA represents a grating's sharp material wall as a
Fourier sum — the way a square wave is built from infinitely many sines.
Truncate that sum and you get **Gibbs ripples** at the wall: an
oscillatory overshoot that never goes away, only gets pushed around.  No
matter how many orders you keep, a hard dielectric step has a residual
**Fourier-truncation floor** on accuracy.

The Polynomial Modal Method takes the opposite stance.  It **cuts the
period at each material wall** and fits a smooth, high-order polynomial
*inside* each homogeneous slice (a spectral element).  A wall is a wall —
exact by construction, sitting on an element boundary where the
permittivity is piecewise-constant and the polynomial basis never has to
straddle a discontinuity.  Because each slice is interior-smooth, the
solution converges **spectrally** (exponentially) in the polynomial
`degree`, with **no Fourier-truncation floor**.

Concretely, the in-grating field is expanded on a Gauss–Lobatto–Legendre
(GLL) nodal grid per element, the modal eigenproblem is solved on that
grid, and the layer is matched to the homogeneous half-spaces through a
numerically stable Redheffer **S-matrix** (no exponential overflow).  The
1-D solvers are *fully* nodal (no-floor); the 2-D hybrid (§6) projects
into a truncated Rayleigh basis and therefore *does* carry a floor — read
that section before reaching for 2-D.

This is the spectral-element counterpart of
`rcwa_efficiency_1d` / `rcwa_jones_1d`; the methods agree to within their
respective convergence tolerances on the same geometry, with the PMM
winning per-degree on the hard cases below.

---

## 2. PMM vs RCWA: when to reach for which

Both solvers are rigorous and share conventions, so the choice is about
*which discretization fits your geometry*:

| Your geometry / regime | Prefer | Why |
|---|---|---|
| Metals, high index contrast, lossy corners | **PMM** | Spectral convergence with `grade`d corner elements; RCWA needs many Fourier orders / ASR stretch |
| **TM** polarization at a sharp wall | **PMM** | The Fourier inverse-rule floor is replaced by a no-floor nodal basis |
| **Slanted / blazed** sidewalls | **PMM** | Shears its coordinates so a tilted wall is solved as "vertical" in **one** layer; RCWA must staircase it in z |
| Need a gold-standard 1-D reference | **PMM** | No accuracy floor; cross-checks RCWA |
| Curved / non-axis-aligned 2-D shapes | **RCWA** | `rcwa_efficiency_2d_shapes` analytic form-factors; PMM-2D resolves only axis-aligned rectangles geometrically |
| Large dense **2-D pixel-art** metasurfaces | **RCWA** | A sampled smooth profile makes nearly every pixel a PMM wall (cost blow-up) |
| A fast first pass / broad survey | **RCWA** | Lower per-solve cost at modest accuracy |

Because the public conventions match
(`Im(eps) > 0` = loss, $e^{-i\omega t}$, `te`/`tm` = `s`/`p`), you can use
RCWA as the survey tool and PMM as the high-accuracy referee on the
same grating — they read the *same* `period`, `depth`, `duty_cycle`,
indices, and `angle`.

---

## 3. The 1-D family: scalar efficiency vs full Jones

Two questions a grating user asks:

- *"What fraction of light goes into each order?"* — for **one**
  polarization.  That is **efficiency** (a real power fraction per order).
- *"How does the grating rotate / retard the polarization?"* — captured
  by the $2\times2$ **Jones** matrix.  This is what you need for
  waveplates, polarization gratings, and birefringent / liquid-crystal
  (LC) materials, where an incident $E_x$ can emerge with some $E_y$
  (cross-polarization).

The scalar solvers (`pmm_efficiency_1d*`) answer the first; the Jones
solvers (`pmm_jones_1d*`, `pmm_1d`) answer the second.

> ⚠️ **eps-vs-index convention split.**  The **scalar** entry points take
> *refractive indices* `n_ridge`, `n_groove` (with $n = n + i\kappa$).
> The **Jones** entry points take *permittivity tensors* `eps_ridge`,
> `eps_groove` (full $(3,3)$, $\varepsilon = n^2$, $\mathrm{Im} > 0$ for
> loss).  This mirrors the RCWA family.  Pass `scalar * np.eye(3)` for an
> isotropic region, or build LC tensors with
> `lumenairy.uniaxial_tensor`.

### `pmm_efficiency_1d`

```python
pmm_efficiency_1d(period, n_ridge, n_groove, n_substrate, n_superstrate,
                  depth, duty_cycle, wavelength, *, angle=0.0, theta=None,
                  polarization='te', degree=16, elements_per_region=1,
                  grade=True, far_field_orders=21, n_orders=None,
                  stabilize=True)
```

Rigorous diffraction efficiencies of a **1-D binary grating** (one ridge
+ one groove) by the subsectional spectral-element PMM (Edee 2011).  The
ridge occupies the fraction `duty_cycle` of the period; the planar
interfaces are at $z = 0$ and $z =$ `depth`.

**The accuracy-vs-cost levers** (shared across the whole 1-D family):

- **`degree`** *(int, default 16)* — polynomial degree per spectral
  element.  **This is the spectral knob**: raise it for accuracy, and the
  error falls exponentially (no floor).  Reach for `degree` *before*
  adding elements.
- **`elements_per_region`** *(int, default 1)* — spectral elements per
  homogeneous subsection (ridge / groove).  Raise to 2–4 to resolve the
  metal-corner field singularity (hp-refinement) — the speed lever for TM.
- **`grade`** *(bool, default True)* — when `elements_per_region > 1`,
  cluster the elements toward the walls (Chebyshev–Lobatto spacing) so the
  dense elements land **exactly where the field blows up**: the lossy
  metal corner, where the in-plane $E$-field is mathematically singular.
  No effect when `elements_per_region == 1`.
- **`polarization`** *(`'te' | 'tm'`, default `'te'`)* — `'te'` is
  $E$ along the grooves; `'tm'` is $E$ across them.  (`s`/`p` aliases are
  accepted everywhere.)
- **`angle`** *(float, rad, default 0)* — incidence angle in the x–z
  plane (classical mount, $k_y = 0$).  `theta` is an accepted cross-suite
  alias and **wins** when both are given.  Oblique is supported via the
  $+i k_{x0}$ Bloch shift of the pseudo-periodic envelope.
- **`far_field_orders`** *(int, default 21)* — Rayleigh-order count for
  the once-only forward far-field projection (auto-grown to cover the
  propagating orders).  `n_orders` is an accepted alias (the RCWA / 2-D
  spelling) and overrides it.
- **`stabilize`** *(bool, default True)* — guards against isolated
  near-singular layer↔region mode-matches (PMM quasi-resonances) by
  scanning a short upward `degree` window and returning the energy-passive
  **consensus**.  Set `False` to solve at exactly `degree` (required on
  the JAX path; see §7).

**Returns** — `(orders, R_eff, T_eff)`:

- `orders` — `(M,)` int ndarray of retained Rayleigh-order indices.
- `R_eff`, `T_eff` — `(M,)` float ndarrays of reflected / transmitted
  efficiency per order (real power fractions; evanescent orders are 0).
  For a lossless grating `sum(R) + sum(T) == 1`; **with loss the deficit
  is the absorptance.**

```python
import lumenairy as la

# High-contrast TM binary grating — the regime the scalar TEA cannot handle.
# n_ridge / n_groove are INDICES here.
orders, R, T = la.pmm_efficiency_1d(
    period=0.8e-6, n_ridge=2.4, n_groove=1.0,
    n_substrate=1.5, n_superstrate=1.0,
    depth=0.5e-6, duty_cycle=0.5, wavelength=1.31e-6,
    polarization='tm', degree=16)
```

> **Lossless energy conservation does not prove per-order correctness.**
> A lossless cell auto-balances total power even with a wrong split — so
> for a **lossy** cell, validate per-order or absorbed-fraction against an
> independent oracle (e.g. `rcwa_efficiency_1d`), not against
> `sum(R)+sum(T)`.

### `pmm_jones_1d`

```python
pmm_jones_1d(period, eps_ridge, eps_groove, n_substrate, n_superstrate,
             depth, duty_cycle, wavelength, *, angle=0.0, theta=None,
             degree=16, elements_per_region=1, grade=True,
             far_field_orders=21, n_orders=None, stabilize=True)
```

The anisotropic counterpart: ridge and groove are full $(3,3)$
permittivity tensors, **in-plane OR out-of-plane**.  The off-diagonal
$\varepsilon_{xy}$ couples $E_x$ and $E_y$ in the modal eigenproblem, so
the response is a full Jones matrix — the phase relationship the scalar
`pmm_efficiency_1d` cannot carry.  An out-of-plane cell
($\varepsilon_{xz}/\varepsilon_{yz}/\varepsilon_{zx}/\varepsilon_{zy}\neq 0$,
e.g. a tilted-director LC or a magneto-optic medium) routes to the native
full-3×3 metric generator (the $\varepsilon_{zz}$-Schur fold, Li 1999
Eq. 12), matching `rcwa_jones_1d` per-order to `<1e-3`.

**Returns** — `(orders, R_eff, T_eff, jones_reflection)`:

- `R_eff`, `T_eff` — `(2, M)` float: **row 0** is the response to an
  incident $E_x$ wave, **row 1** to incident $E_y$ (cross-pol included).
- `jones_reflection` — `(2, 2)` complex zeroth-order Jones reflection in
  the lab $(x, y)$ basis; columns are the responses to incident
  $E_x$ / $E_y$, rows are $[E_x; E_y]$ reflected.

```python
import numpy as np, lumenairy as la
eps_iso = 2.1 * np.eye(3)
lc = la.uniaxial_tensor(n_o=1.5, n_e=1.7, theta=0.4, phi=0.0)  # LC director
orders, R, T, J = la.pmm_jones_1d(
    period=0.8e-6, eps_ridge=lc, eps_groove=eps_iso,
    n_substrate=1.5, n_superstrate=1.0,
    depth=0.5e-6, duty_cycle=0.5, wavelength=1.31e-6, degree=16)
```

### Arbitrary lateral profiles: the `*_segments` solvers

```python
pmm_efficiency_1d_segments(period, segments, n_substrate, n_superstrate,
                           depth, wavelength, *, angle=0.0, theta=None,
                           polarization='te', degree=16,
                           elements_per_region=1, grade=True,
                           far_field_orders=21, n_orders=None,
                           stabilize=True)

pmm_jones_1d_segments(period, segments, n_substrate, n_superstrate,
                      depth, wavelength, *, angle=0.0, theta=None,
                      degree=16, elements_per_region=1, grade=True,
                      far_field_orders=21, n_orders=None, stabilize=True)
```

Where the binary entry points are the two-region (ridge/groove) special
case, the `*_segments` variants take an **arbitrary piecewise-constant
lateral profile**: `segments` is a list of `(width_fraction, value)`
pairs along $x$ (ridge side first), the fractions summing to 1 (within
`1e-6`).  `value` is a refractive index for the scalar solver, or a scalar
/ $(3,3)$ in-plane permittivity tensor for the Jones solver.  This covers
multi-level staircases (blazed-grating approximations), interdigitated /
N-region cells, and mixed isotropic / LC regions.  They accept the output
of the `grating_segments` / `binary_grating_segments` /
`interdigitated_grating_segments` builders.

A region wall lands on **every** spectral-element boundary, so the
permittivity is exact per element — no Gibbs.

### `pmm_graded_segments` — discretize a continuous profile

```python
pmm_graded_segments(profile, n_segments=16)
```

Approximate a **continuous** lateral permittivity profile by
piecewise-constant segments for the `*_segments` solvers.  `profile` is a
callable `u -> eps` (scalar or $(3,3)$ tensor) over the normalized period
coordinate $u \in [0, 1)$; each of `n_segments` equal-width segments takes
the **midpoint** value (an $O(1/n^2)$ staircase error — double
`n_segments` to quarter it).  Returns the `segments` list for
`pmm_efficiency_1d_segments` / `pmm_jones_1d_segments` /
`PMMStack.add_layer`.

### `pmm_1d` — the auto-dispatcher

```python
pmm_1d(period, n_substrate, n_superstrate, depth, wavelength, *,
       eps_ridge=None, eps_groove=None, duty_cycle=0.5, segments=None,
       slant_angle=0.0, angle=0.0, theta=None, degree=16,
       elements_per_region=1, grade=True, far_field_orders=21,
       n_orders=None, stabilize=True)
```

One unified anisotropic-Jones entry point that auto-routes to the right
solver by geometry — give **either** `segments` **or**
`eps_ridge` + `eps_groove` (+ `duty_cycle`), not both:

| geometry | `slant_angle == 0` | `slant_angle != 0` |
|---|---|---|
| **binary** (`eps_ridge`+`eps_groove`+`duty_cycle`) | `pmm_jones_1d` | `pmm_jones_1d_slanted` |
| **multi-region** (`segments`) | `pmm_jones_1d_segments` | `pmm_jones_1d_slanted_segments` |

Each `eps` may be a scalar (promoted to an isotropic tensor) or a full
$(3,3)$ tensor.  Returns `(orders, R_eff, T_eff, jones_reflection)` as
`pmm_jones_1d`.

---

## 4. Slanted gratings and the inclined-coordinate trick

A blazed or tilted grating has **diagonal** side-walls.
A Fourier method (RCWA) cannot represent a slanted wall directly, so it
**staircases** the slant into many laterally-shifted thin layers and
converges only in the slice count — slow and Gibbs-limited.

The PMM instead **shears its grid to follow the slant**: in the inclined
coordinate $u = x - \tan(\text{slant\_angle})\,z$, the diagonal wall
becomes a *vertical* coordinate surface, and the hard problem reduces to
the easy one — solved **exactly in a single tilted layer**, no z-staircase.

### `pmm_efficiency_1d_slanted`

```python
pmm_efficiency_1d_slanted(period, n_ridge, n_groove, n_substrate,
                          n_superstrate, depth, duty_cycle, wavelength,
                          slant_angle, *, angle=0.0, theta=None,
                          polarization='te', degree=16,
                          elements_per_region=1, grade=True,
                          far_field_orders=21, n_orders=None,
                          stabilize=True)
```

Scalar efficiencies of a slanted binary grating (Granet, Randriamihaja &
Raniriharinosy, *JOSA A* 34:975, 2017).  `slant_angle` is the side-wall
tilt from the vertical (radians); `0` reduces **bit-identically** to
`pmm_efficiency_1d`.

- **Validated range:** $0 \le$ `slant_angle` $\le \sim$75°.  Conditioning
  grows as $\sec^2(\text{slant\_angle})$ at steep tilt, so very steep
  slants are harder.
- **Cost win:** reaches converged efficiencies at ~30–70× fewer
  DOF·slices than an RCWA z-staircase in the validated dielectric cases.
- TE matches a fine RCWA staircase to ~`1e-5`; TM **self-converges and is
  the better reference** (RCWA-TM is Gibbs/slice-limited).
- **Combined oblique incidence + nonzero slant is supported** — it is
  routed through the metric-generator Jones solver
  (`pmm_jones_1d_slanted`) with an isotropic tensor and the requested
  scalar channel extracted (TE = Jones row 1, TM = row 0), per-order to
  ~2–3e-3 vs an RCWA staircase.

```python
orders, R, T = la.pmm_efficiency_1d_slanted(
    period=0.8e-6, n_ridge=2.0, n_groove=1.0,
    n_substrate=1.5, n_superstrate=1.0,
    depth=0.6e-6, duty_cycle=0.5, wavelength=1.31e-6,
    slant_angle=np.deg2rad(30), polarization='tm', degree=18)
```

### `pmm_jones_1d_slanted` and `pmm_jones_1d_slanted_segments`

```python
pmm_jones_1d_slanted(period, eps_ridge, eps_groove, n_substrate,
                     n_superstrate, depth, duty_cycle, wavelength,
                     slant_angle, *, angle=0.0, theta=None, degree=16,
                     elements_per_region=1, grade=True,
                     far_field_orders=21, n_orders=None, stabilize=True,
                     factorization='auto')

pmm_jones_1d_slanted_segments(period, segments, n_substrate,
                              n_superstrate, depth, wavelength,
                              slant_angle, *, angle=0.0, theta=None,
                              degree=16, elements_per_region=1, grade=True,
                              far_field_orders=21, n_orders=None,
                              stabilize=True, factorization='auto')
```

The anisotropic-Jones slanted solvers — full $(3,3)$ tensors **in-plane
OR out-of-plane**, binary or multi-region, normal or oblique incidence at
any slant (validated $0 \le$ `slant_angle` $\le \sim$60°).  Returns
`(orders, R_eff, T_eff, jones_reflection)` as `pmm_jones_1d`.

The `factorization` kwarg picks the slant treatment:

- **`'auto'`** *(default)* — uses the spectral **covariant** path for any
  slanted cell, and the convection path for vertical cells.
- **`'covariant'`** — the Li-1999 oblique-coordinate generator: the
  slanted wall becomes a coordinate surface, so the TM channel converges
  **spectrally** (vertical-grade ~`1e-7` by degree ~24) — the *same*
  physical answer as convection but ~100–2400× fewer degrees for matched
  accuracy.  Handles diagonal, coupled ($\varepsilon_{xy}$), and full
  out-of-plane tensors.
- **`'convection'`** — carries the tilt as an exact first-order convection
  ($\tan\cdot\,d/dx$) on the lab-Cartesian metric generator: robust at all
  slants and tensors, but TM/p-pol converges **algebraically** (~`1e-4` at
  practical degree).  Pass it explicitly for byte-stable cross-checks.

---

## 5. Multilayer stacks: `PMMStack`

Real devices are sandwiches — an AR film on top of a
grating on top of a spacer on top of a substrate.  `PMMStack` lets you
`add_layer` each slice (uniform, patterned, vertical or slanted, isotropic
or full tensor), set the incident wave, and `solve` once.  The whole stack
is solved on the **union of every layer's walls** (one shared nodal grid),
so each layer converges spectrally in `degree` with no in-plane Fourier
truncation; the layers are matched mode-to-mode by a numerically stable
Redheffer **star product**.

```python
PMMStack(period, *, n_substrate=1.0, n_superstrate=1.0, degree=16,
         elements_per_region=1, grade=True, far_field_orders=21,
         n_orders=None, factorization='auto', min_feature=None)
```

`factorization` is as in `pmm_jones_1d_slanted`.  `min_feature` is the
physical wall-snap threshold for the shared union grid (absolute metres;
default `period * 1e-5`) — snapping colliding cross-layer walls shrinks
the grid and is the **cost knob** for dense staircases.

```python
st = PMMStack(0.8e-6, n_substrate=1.5, n_superstrate=1.0, degree=20)
st.add_layer(0.2e-6, eps=2.1)                              # uniform spacer
st.add_layer(0.3e-6, segments=[(0.5, lc), (0.5, 1.0)])     # patterned LC
orders, R, T, jones = st.set_source(0.55e-6, angle=0.2).solve()
```

### Builder methods

- **`add_layer(thickness, *, segments=None, eps=None, slant_angle=0.0)`**
  — append one layer.  Give exactly one of `eps` (uniform: scalar or
  $(3,3)$) or `segments` (a `(width_fraction, eps)` list).  `slant_angle`
  tilts the walls (a stack may **mix** vertical and slanted layers).  Any
  `eps` slot may also be a `wl -> value` callable (dispersive; solve with
  `solve_vs_wavelength`) or a material **key** string (resolve via
  `prepare()`/`solve(materials=...)`).  Returns `self`.
- **`add_tapered_grating(thickness, *, eps_ridge, eps_groove,
  duty_bottom, duty_top=None, n_slices=8, rule='midpoint')`** — a grating
  with **trapezoidal** sidewalls, realized as an auto-sliced z-staircase
  of thin *vertical* PMM layers (each laterally exact — no Gibbs in x).
  The centred ridge's duty cycle varies linearly with depth from
  `duty_top` to `duty_bottom`.  The only approximation is the z-staircase
  of the taper (a true trapezoid is the `n_slices -> ∞` limit; the
  staircase converges as $O(1/n_\text{slices}^2)$ with the default
  `'midpoint'` rule).
- **`add_tapered_ridges(thickness, *, ridges, eps_groove, n_slices=8,
  rule='midpoint')`** — the **N-feature** generalization: `ridges` is a
  list of `(center, w_top, w_bottom, eps)` tuples in absolute metres, each
  narrowing/widening linearly **about its own fixed center** (the
  load-bearing detail — a left-anchored width sequence would drift the
  center).
- **`plot_geometry(ax=None, material_names=None)`** — draw the
  cross-section **exactly as the solver sees it** (one rectangle per
  layer×segment from the stored analytic walls; crisp nm features, no
  pixelation).  "The picture *is* the model": the renderer reads the same
  `_layers` the solve consumes.  Returns a matplotlib `Axes`.
- **`set_source(wavelength, *, angle=0.0, theta=None)`** — set the
  incident plane wave; `theta` is the cross-suite alias (wins when both
  given).  Returns `self`.

### `solve` and its high-value outputs

```python
solve(*, stabilize=None, retain_internal=False)
```

Returns `(orders, R_eff, T_eff, jones_reflection)` exactly as
`pmm_jones_1d_segments` (`R_eff`/`T_eff` are `(2, M)`: row 0 = incident
$E_x$, row 1 = incident $E_y$; `jones` is the zeroth-order $2\times2$
reflection).

- **`stabilize='slices'`** *(opt-in, ~3× cost)* — the n_slices-consensus
  tripwire for a **passive-but-wrong** staircase.  An over-sliced taper
  whose walls collide can return an energy-clean yet completely wrong
  answer; raising `degree` restores *passivity*, **not** accuracy.  The
  check re-solves every recorded taper at `n_slices ± 1` and **warns** when
  the zeroth-order Jones moves beyond consensus tolerance — energy cannot
  catch this class, slice-consensus can.
- **`retain_internal=True`** *(all-vertical in-plane stacks)* — keep the
  partial cascades needed by `internal_field` and `layer_absorption`.

**`internal_field(z, *, component='all', incident=None, pol=None,
nx=None, layer=None)`** — reconstruct the E and/or H field **inside** the
device on the spectral-element **nodal grid** — *exact in x, with no
Fourier/Gibbs reconstruction floor* (the PMM advantage over RCWA's field
reconstruction).  `z` is the depth (or array of depths) from the stack
top; `component` selects `'E'`/`'H'`/`'all'`; `incident` is the incident
Jones vector $(E_x, E_y)$ (or the legacy `pol` selector 0/1); `nx`
optionally resamples onto a uniform x-grid (barycentric evaluation of the
spectral interpolant), else the exact non-uniform GLL nodes are returned in
`'x'`.  Returns a dict
`{'Ex','Ey','Ez','Hx','Hy','Hz'}` (per `component`) plus `'x'`, `'z'`,
`'layer'`.  Fields are the full Bloch fields (envelope × carrier
$e^{i k_{x0} x}$) in the public $e^{-i\omega t}$ convention, with `H` in
the RCWA-co-registered $-i\eta_0$ scale.  Requires a prior
`solve(retain_internal=True)`.

**`layer_absorption(*, by_material=False)`** — per-layer absorbed power
fraction, an `(n_layers, 2)` array (one column per incident polarization),
computed from the **internal z-Poynting flux difference** across each
layer.  The honest cross-check invariant is
$\sum_i A_i \approx 1 - \sum R - \sum T$ (the fluxes come from internal
modal amplitudes, R/T from the Rayleigh far field).  With
`by_material=True` it *additionally* returns a dict mapping each distinct
material — by **key name** when the stack was built via
`SegmentStackGeometry.to_pmm_stack`, else by distinct permittivity — to its
$(2,)$ absorbed fraction, attributed by the per-element lossy volume
integral $\mathrm{Im}(E^* \cdot \varepsilon \cdot E)$.  Requires
`solve(retain_internal=True)`.

### Dispersive and material sweeps

- **`solve_vs_wavelength(wavelengths, *, angle=0.0, theta=None,
  jones=False)`** — efficiencies across a sweep on one call, reusing the
  geometry-only assembly.  **All-vertical in-plane stacks only.**  Returns
  `(orders, R, T)` with `R`/`T` shaped `(n_wl, 2, N)`; add a fourth
  `jones (n_wl, 2, 2)` element when `jones=True`.  *Honest perf note:* the
  per-layer eig dominates, so this is a correctness/convenience wrapper,
  not a speedup over a per-wavelength `solve` loop.
- **`prepare()`** — hoist the stack for **material** sweeps at fixed
  geometry: segments carrying material **key** strings
  (`(width, "LC")`) get a prepared object whose `.solve(wavelength=...,
  materials={"LC": tensor})` re-eigs **only** the layers whose keys
  changed.  All-vertical in-plane stacks.

---

## 6. 2-D crossed gratings: hybrid vs no-floor

In 2-D a *fully* spectral nodal modal method is
unstable — the degenerate uniform-region nodal eigenproblem is
flux-inconsistent and the all-nodal solve violates energy conservation
(the same wall RCWA hits).  So LumenAiry offers **two** routes.

### Route A — the hybrid (fast, small floor)

`pmm_efficiency_2d` / `pmm_efficiency_2d_cell` / `pmm_jones_2d` resolve the
pillar **edges exactly** with a tensor-product GLL spectral element, then
**Fourier-Galerkin project** into a truncated Rayleigh order set
(`n_orders`) for the modal solve and far field, while the half-spaces are
treated **analytically** as exact plane waves ($W = I$).  Because the layer
lives in a truncated Rayleigh basis, this route **does carry an
`n_orders` Fourier-truncation floor**, exactly like RCWA — it is *not*
no-floor like the 1-D PMM.  Its edge over RCWA is that the pillar wall is
geometry-conforming (no Gibbs staircase), so for a given `n_orders` it
tends to be at least as accurate.  `pmm_jones_2d` is also the library's
**first 2-D out-of-plane anisotropic** solver.

> **The odd-node-count gotcha.**  A periodic nodal first-derivative
> operator has an exact **Nyquist null mode** when the per-axis node count
> is *even*.  The fix is to keep the count odd: for the pillar entry
> points the per-axis count is `3 * degree * elements_per_strip`, which
> must be **odd** — so `degree` must be **odd** (default 11).  The cell
> path keeps it odd automatically by bumping the widest strip's element
> count.

```python
pmm_efficiency_2d(period_x, period_y, eps_pillar, eps_host, x_bounds,
                  y_bounds, n_substrate, n_superstrate, depth, wavelength,
                  *, degree=11, elements_per_strip=1, grade=False,
                  polarization='te', theta=0.0, phi=0.0, n_orders=11,
                  formulation='li', stabilize=False)
```

A single separable rectangular pillar (`eps_pillar` rectangle in an
`eps_host` background); `x_bounds`/`y_bounds` are the
`(x0, x1)`/`(y0, y1)` rectangle edges (strictly interior:
`0 < lo < hi < period`).  `formulation='li'` uses the inverse rule for the
wall-normal field component (recommended); `'laurent'` is the direct rule.
Isotropic **scalar TE/TM** only.

```python
pmm_efficiency_2d_cell(period_x, period_y, eps_cell, n_substrate,
                       n_superstrate, depth, wavelength, *, degree=11,
                       elements_per_strip=1, grade=False, polarization='te',
                       theta=0.0, phi=0.0, n_orders=11, formulation='li',
                       max_nodal_dof=150_000, stabilize=False,
                       region_layout=None)
```

The multi-region generalization: an **arbitrary axis-aligned
piecewise-constant** `(Sx, Sy)` cell (multiple pillars, crosses,
interdigitated pads).  *The pixel grid IS the geometry* — every boundary
where the adjacent column/row differs becomes an exact spectral-element
wall.  Intended for a **modest** number of rectangles; a sampled smooth
profile makes nearly every pixel a wall and trips the `max_nodal_dof`
cost guard (use `rcwa_efficiency_2d` or the staggered solver there).

```python
pmm_jones_2d(period_x, period_y, eps_tensor_cell, n_substrate,
             n_superstrate, depth, wavelength, *, theta=0.0, phi=0.0,
             degree=11, elements_per_strip=1, grade=False, n_orders=11,
             formulation='laurent', max_nodal_dof=150_000, stabilize=False)
```

The anisotropic 2-D solver — `eps_tensor_cell` is `(Sx, Sy, 3, 3)` (full
tensors, including out-of-plane $xz/yz/zx/zy$ coupling).  Mirror of
`rcwa_jones_2d`.

The two **scalar** solvers (`pmm_efficiency_2d`, `pmm_efficiency_2d_cell`)
return a `lumenairy.elements.rcwa.Efficiency2D` — a `tuple` subclass that
**unpacks as `orders, R, T`** (not a 4-tuple) and carries the modal DOF on
`.dof`; here `orders` is `(M, 2)` $(m, n)$ pairs and `R`/`T` are `(M,)`.
The anisotropic `pmm_jones_2d` instead returns a plain **4-tuple**
`(orders, R_eff(2, N), T_eff(2, N), jones_reflection(2, 2))` (row 0 =
incident $E_x$, row 1 = incident $E_y$) — like `rcwa_jones_2d`, it does
**not** wrap in `Efficiency2D` and carries no `.dof`.

```python
res = la.pmm_efficiency_2d(
    period_x=0.5e-6, period_y=0.5e-6,
    eps_pillar=12.0, eps_host=1.0,
    x_bounds=(0.15e-6, 0.35e-6), y_bounds=(0.15e-6, 0.35e-6),
    n_substrate=1.5, n_superstrate=1.0,
    depth=0.3e-6, wavelength=1.31e-6, degree=11, n_orders=11)
orders, R, T = res
print(res.dof)            # 2 * (2*n_orders+1)**2
```

### Route B — the no-floor staggered solver (gold-standard reference)

```python
pmm_efficiency_2d_staggered(period_x, period_y, eps_cell, n_substrate,
                            n_superstrate, depth, wavelength, *, degree=8,
                            n_modes=None, n_orders=7, polarization='te',
                            theta=0.0, phi=0.0)
```

The **canonical no-floor** 2-D PMM (Granet 2023 staggered
modified-Legendre basis).  It keeps every region in **one modal basis**, so
the energy balance is **`n_orders`-independent** — no Fourier floor — and
tracks only the modal `degree`.  This is the 2-D analogue of the 1-D PMM's
no-floor property: slower than the hybrid, axis-aligned rectangles /
scalar only, but the gold-standard reference the hybrid is checked against.

> **Naming divergence.**  Here `degree` is the *modified-Legendre
> basis-function count* $M$ (default 8), **not** a GLL polynomial degree
> — so a cross-solver `degree` sweep compares unlike quantities.  Prefer
> the clearer alias **`n_modes`** in new code (it overrides `degree`).
> `eps_cell` is the per-segment `(Nx, Ny)` grid (the pillar walls are the
> segment boundaries — a centred half-fill pillar is `Nx = Ny = 2`), and
> $M$ must be $\ge 3$.

Returns an `Efficiency2D` unpacking as `orders, R, T` with
`.dof = 2 * Nx*(M-1) * Ny*(M-1)`.  The solver **warns** near a Rayleigh
(Wood) cutoff, where its $V \sim 1/\gamma$ H-partner amplifies
basis-truncation error — use the hybrid `pmm_efficiency_2d_cell` there.

### `PMM2DStack` — multilayer 2-D

```python
PMM2DStack(period_x, period_y=None, *, n_superstrate=1.0, n_substrate=1.0,
           degree=11, elements_per_strip=1, grade=False, n_orders=11,
           formulation='li', max_nodal_dof=150_000)
```

Cascades **multiple** doubly-periodic layers — uniform films, patterned
scalar cells, and in-plane anisotropic tensor cells — through the
Redheffer S-matrix in the shared Rayleigh basis.  Because every patterned
layer is *projected* into the same order set, each layer gets its **own**
exact spectral-element grid (walls need not align across layers — *no*
union-grid constraint, unlike the 1-D `PMMStack`).  The 2-D counterpart of
`RCWAStack`.

- **`add_layer(thickness, *, eps=None, eps_cell=None,
  eps_tensor_cell=None, region_layout=None)`** — exactly one of: a uniform
  film (`eps`), a patterned scalar cell (`eps_cell`), or an in-plane tensor
  cell (`eps_tensor_cell`, `(Sx, Sy, 3, 3)`).  Any slot may be a
  `wl -> value` callable (dispersive).
- **`add_tapered_pillar(thickness, *, eps_pillar, eps_host,
  x_bounds_bottom, y_bounds_bottom, x_bounds_top=None, y_bounds_top=None,
  n_slices=8, rule='midpoint')`** — a tapered rectangular pillar as a
  z-staircase of exact-wall scalar layers.
- **`add_tapered_pillars(thickness, *, pillars, eps_host, n_slices=8)`** —
  the N-pillar, center-anchored generalization (`pillars` is a list of
  `((cx, cy), (wx_top, wy_top), (wx_bottom, wy_bottom), eps)`).
- **`set_source(wavelength, *, theta=None, phi=0.0, angle=None)`** —
  polar `theta` / azimuth `phi`; `angle` is the cross-suite alias.
- **`solve(*, retain_internal=False)`** — returns
  `(orders, R(2, N), T(2, N), jones_reflection(2, 2))`.
- **`internal_field(z, *, component='all', nx=64, ny=None, dx=None,
  dy=None, layer=None, incident=(1.0, 0.0), filter='none')`** — real-space
  E/H field inside the 2-D stack (the crossed-grating mirror of
  `RCWAResult.internal_field`), requires `solve(retain_internal=True)`.
- **`layer_absorption()`** — per-layer absorbed power `(n_layers, 2)` from
  the internal z-flux difference (per-material attribution is not offered
  in 2-D yet).
- **`solve_vs_wavelength(wavelengths, *, theta=None, phi=0.0, angle=None,
  jones=False)`** — wavelength sweep, materialising dispersive callables
  per wavelength.

---

## 7. Differentiable PMM for inverse design (JAX)

To *design* a grating you want the gradient of
efficiency with respect to each index, thickness, wavelength, and angle so
an optimizer can steer it.  Autodiff gives that for free: pass JAX arrays
in and the entry point routes to a self-contained `jax.numpy` twin that is
forward-identical to NumPy (~`1e-15`) and differentiable through every
traced input (AD-vs-FD validated to ~`1e-8`).

Differentiable entry points and their scope:

- **`pmm_efficiency_1d`** (and the explicit twin **`pmm_efficiency_1d_jax`**)
  — binary, normal or oblique incidence, lossless **or lossy** eps (both
  real and imaginary parts), `elements_per_region=1`, a single fixed
  `degree` with `stabilize=False`.  Differentiable w.r.t. `eps` (via `n`),
  `depth`, `wavelength`, `angle`, the half-space indices, **and**
  `duty_cycle` (the moving wall is a smooth fixed-topology shape gradient —
  the wall sits on an element boundary, so no remeshing).
- **`pmm_jones_1d`** — in-plane tensor
  ($\varepsilon_{xz}=\varepsilon_{yz}=\varepsilon_{zx}=\varepsilon_{zy}=0$),
  vertical wall, normal or oblique, fixed degree, `stabilize=False`.
  Out-of-plane and slant raise on the JAX path (NumPy-only).
- **`PMMStack.solve`** — **all-vertical in-plane** stacks with static
  walls; slant, out-of-plane tensors, `stabilize`, `retain_internal`, and
  the assemble-once sweep/prepare paths raise.
- **`pmm_efficiency_2d` / `pmm_efficiency_2d_cell` / `PMM2DStack.solve`** —
  the scalar in-plane vertical 2-D surface (a traced `eps_cell` additionally
  needs a concrete `region_layout` int grid, since a tracer cannot derive
  the walls from pixel values).

> **Scope line — wall *positions* are frozen.**  The differentiable PMM
> differentiates material **values** (and `depth`/`duty_cycle`/`angle`/
> `wavelength`) on a **fixed topology** — it does *not* move walls
> continuously across element boundaries.  Use it to optimize *what the
> regions are made of*, not to grow/shrink an arbitrary feature past a
> mesh line.  Requires `jax_enable_x64` (the modal eig is too
> ill-conditioned in complex64); `jnp.linalg.eig` is CPU-only.  For a lossy
> cell, validate per-order against an oracle, not energy.

---

## 8. Dispersive sweeps and prepared assemblies

Most of a single solve's cost is geometry setup that
**does not change with color**: the shared union grid, the spectral-element
operators, the Fourier projector.  For a spectrum, build the geometry once
and redo only the cheap per-wavelength step.

### `*_vs_wavelength` — real material dispersion

```python
pmm_efficiency_1d_vs_wavelength(period, n_ridge, n_groove, n_substrate,
                                n_superstrate, depth, duty_cycle,
                                wavelengths, *, polarization='te',
                                angle=0.0, theta=None, degree=16,
                                elements_per_region=1, grade=True,
                                far_field_orders=21, n_orders=None,
                                stabilize=True)

pmm_jones_1d_vs_wavelength(period, eps_ridge, eps_groove, n_substrate,
                           n_superstrate, depth, duty_cycle, wavelengths,
                           *, angle=0.0, theta=None, degree=16,
                           elements_per_region=1, grade=True,
                           far_field_orders=21, n_orders=None,
                           stabilize=True)

pmm_jones_1d_segments_vs_wavelength(period, segments, n_substrate,
                                    n_superstrate, depth, wavelengths, *,
                                    angle=0.0, theta=None, degree=16,
                                    elements_per_region=1, grade=True,
                                    far_field_orders=21, n_orders=None,
                                    stabilize=True)
```

Dispersive spectral sweeps — the PMM mirrors of the RCWA `*_vs_wavelength`
family.  **Each index / eps slot may be a fixed value OR a `wl -> value`
callable** for real material dispersion (e.g. an $n(\lambda)$ closure from
the bundled refractiveindex database).  The scalar sweep returns
`(wavelengths, R_total, T_total)` (summed over orders); the Jones sweeps
return `(wavelengths, jones (Nwl, 2, 2), R_total (Nwl, 2),
T_total (Nwl, 2))`.  A scalar wavelength in gives scalars out.

```python
wls = np.linspace(1.26e-6, 1.36e-6, 21)
wl, Rt, Tt = la.pmm_efficiency_1d_vs_wavelength(
    period=0.8e-6, n_ridge=lambda w: 2.4 + 0.0*w, n_groove=1.0,
    n_substrate=1.5, n_superstrate=1.0, depth=0.5e-6, duty_cycle=0.5,
    wavelengths=wls, polarization='tm', degree=16)
```

### 2-D prepared assemblies — non-dispersive sweeps

```python
prepare_pmm_2d(period_x, period_y, eps_pillar, eps_host, x_bounds,
               y_bounds, n_substrate, n_superstrate, depth, *, degree=11,
               elements_per_strip=1, grade=False, polarization='te',
               theta=0.0, phi=0.0, n_orders=11, formulation='li')
            -> PreparedPMM2D

prepare_pmm_2d_cell(period_x, period_y, eps_cell, n_substrate,
                    n_superstrate, depth, *, degree=11,
                    elements_per_strip=1, grade=False, polarization='te',
                    theta=0.0, phi=0.0, n_orders=11, formulation='li',
                    max_nodal_dof=150_000) -> PreparedPMM2D
```

`prepare_pmm_2d` / `prepare_pmm_2d_cell` assemble the **wavelength-invariant**
part of a hybrid 2-D solve once — the $k_0$-free Fourier-projected operators
(the reused nodal inversions + the $O(N^3)$ pseudo-inverse).  Call
`PreparedPMM2D.solve(wavelength)` per color; each call runs only the
per-wavelength operator rescale, the small projected eig, and the S-matrix
cascade, reproducing `pmm_efficiency_2d(...)` to ~`1e-13`.  This is the
**highest-leverage** sweep in the library when `degree >> n_orders` (the
reusable nodal/pinv work dominates).  **Non-dispersive** indices and a
fixed `(theta, phi)` are assumed.

The convenience wrappers
**`pmm_efficiency_2d_vs_wavelength`** /
**`pmm_efficiency_2d_cell_vs_wavelength`** wrap that loop and return
`(orders (Nf, 2), R (n_wl, Nf), T (n_wl, Nf))`.

```python
prep = la.prepare_pmm_2d(
    0.5e-6, 0.5e-6, eps_pillar=12.0, eps_host=1.0,
    x_bounds=(0.15e-6, 0.35e-6), y_bounds=(0.15e-6, 0.35e-6),
    n_substrate=1.5, n_superstrate=1.0, depth=0.3e-6, degree=11, n_orders=9)
for wl in np.linspace(1.25e-6, 1.35e-6, 51):
    orders, R, T = prep.solve(wl)
```

---

## 9. Convergence diagnostics: corners and the Li–Granet class

At a right-angle dielectric/metal corner the
in-plane electric field is **mathematically singular** — it blows up as a
fractional power of the distance to the vertex.  That singularity slows
*every* modal method (FMM/RCWA, AMM, and PMM alike), and in the worst case
**no method converges at all**.  These O(1) diagnostics predict — *without
solving the grating* — whether your corner is benign or pathological and
how fast convergence will be (Li & Granet, *JOSA A* 28:738, 2011).

### `grating_convergence_class`

```python
grating_convergence_class(eps_quadrants) -> dict
```

`eps_quadrants` is the four permittivities meeting at the corner, **in
order around the vertex** $(\varepsilon_1, \varepsilon_2, \varepsilon_3,
\varepsilon_4)$, where $(\varepsilon_1, \varepsilon_3)$ and
$(\varepsilon_2, \varepsilon_4)$ are the diagonal pairs (public
$\mathrm{Im}(\varepsilon) > 0$ for loss).  Returns a dict with `type`
(`'I'`/`'II'`/`'III'`/`'degenerate'`), `tau` (the complex singularity
exponent, Eq. 2), `delta` (Eq. 4), `delta_prime` (Eq. 3),
`predicted_rate` ($\mathrm{Re}[\tau]$, the algebraic decay exponent for
Type I; else NaN), `converges` (bool), and `warning` (str).

Classification at a **lossless** edge:

- **Type I** ($0 < \Delta < 1$, all-dielectric) — **regular** singularity;
  modal methods converge **algebraically** at rate $\mathrm{Re}[\tau]$
  (slow as $\mathrm{Re}[\tau]\to 0$; `elements_per_region>1, grade=True`
  recovers it).
- **Type II** ($\Delta < 0$, lossless metal–dielectric) — **irregular**
  singularity; **no method converges.**  Mitigate with metal loss, a
  rounded corner, or accept non-convergence — do *not* trust efficiencies
  from this edge.
- **Type III** ($\Delta > 1$, requires a metal quadrant) — no singularity,
  fast.  Impossible for an all-dielectric corner.

> **Loss caveat.**  A lossless metal corner is Type II; absorption
> ($\mathrm{Im}(\varepsilon) > 0$) lifts the irregularity *asymptotically*
> and is reported as (slowly) convergent.  This is **not** a hard switch —
> a weakly lossy metal corner can still stall like Type II at practical
> truncation, so read `converges=True` for a near-lossless metal as
> "convergent in the limit," not "fast."

### `classify_from_grating`

```python
classify_from_grating(eps_superstrate, eps_ridge, eps_groove,
                      eps_substrate) -> dict
```

A convenience wrapper that maps the four regions around a 1-D binary
grating's ridge/groove corner onto the vertex ordering
`(sup, ridge, sub, groove)` (so the diagonal pairs are `(sup, sub)` and
`(ridge, groove)`; Li & Granet Fig. 1) and calls
`grating_convergence_class`.

```python
info = la.classify_from_grating(
    eps_superstrate=1.0, eps_ridge=(0.2 + 7j),   # a lossy metal ridge
    eps_groove=1.0, eps_substrate=2.25)
print(info['type'], info['predicted_rate'], info['warning'])
```

---

## See also

- [[Function-Reference-RCWA]] — the native rigorous Fourier Modal Method
  (`rcwa_efficiency_1d/2d`, `rcwa_jones_*`, `RCWAStack`, segment builders,
  `uniaxial_tensor`).  Shares conventions with this page; the natural
  cross-check oracle.
- [[Physics-VIII-Diffractive-Optical-Elements]] — the physics chapter:
  when the scalar thin-element approximation breaks down (§6) and why you
  escalate to RCWA / PMM.
- [[Function-Reference-Grating-Geometry]] — `grating_segments`,
  `binary_grating_segments`, `interdigitated_grating_segments`, and the
  freeform sag / segment-geometry builders that feed the `*_segments`
  solvers and `PMMStack.add_layer`.
- [[Physics-IX-Polarization-and-Vector]] — Jones / Stokes conventions for
  the anisotropic `pmm_jones_*` outputs.
- [[Function-Reference-Lenses]] — the wave-optics element family that the
  grating solvers feed into.
- [[Theory-and-Conventions]] — the $e^{-i\omega t}$ time convention, SI
  units, and the `Im(eps) > 0` = loss / `te`=`s`, `tm`=`p` aliases used
  throughout.
- `la.pmm_efficiency_1d`, `la.pmm_jones_1d`, `la.pmm_1d`,
  `la.pmm_efficiency_1d_slanted`, `la.PMMStack`,
  `la.pmm_efficiency_2d`, `la.pmm_efficiency_2d_cell`, `la.pmm_jones_2d`,
  `la.pmm_efficiency_2d_staggered`, `la.PMM2DStack`,
  `la.prepare_pmm_2d`, `la.grating_convergence_class`,
  `la.classify_from_grating`.
