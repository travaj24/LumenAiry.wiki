# Function Reference — Grating Cross-Section Geometry & Forbes Q Freeforms

> Verified against LumenAiry **v5.14.3**.
> Source modules: `lumenairy.elements.segment_geometry` and
> `lumenairy.elements.freeform`.  Every symbol on this page is re-exported
> at the top level, so `lumenairy.SegmentStackGeometry` and
> `lumenairy.elements.segment_geometry.SegmentStackGeometry` are the same
> object.  All lengths are SI metres; permittivities follow the public
> convention $\mathrm{Im}(\varepsilon) > 0$ = loss (see
> [[Theory-and-Conventions]]).

This page documents two solver-independent geometry tools:

1. **`SegmentStackGeometry`** — the *drawing board* for a nanostructured
   grating's $(x, z)$ cross-section.  You build the picture once with
   exact interval arithmetic (ridges, conformal coats, interface liners,
   fills) and hand the same object to either rigorous solver
   ([[Function-Reference-PMM]] or [[Function-Reference-RCWA]]) or to a
   plotter.
2. **`surface_sag_q_bfs`** / **`surface_sag_q_con`** — Forbes Q-type
   orthonormal freeform surface-sag evaluators, the well-conditioned
   modern replacement for raw even-power asphere monomials.

## Quick chooser

| You want… | Use |
|---|---|
| Draw a coated-grating cross-section once, feed both solvers | [`SegmentStackGeometry`](#the-mental-model) |
| A multi-ridge tapered tooth region about fixed centres | [`add_ridges`](#add_ridges) |
| An explicit band of labelled x-intervals | [`add_band`](#add_band) |
| A conformal film hugging tops + walls + floors | [`coat`](#coat) |
| A thin liner only on specific material-material seams | [`line_interface`](#line_interface) |
| Backfill the rest with one material | [`fill`](#fill) |
| Hand the drawing to the PMM solver (keeps key names) | [`to_pmm_stack`](#to_pmm_stack) |
| Hand the drawing to RCWA (exact-boundary pixelation) | [`to_rcwa_stack`](#to_rcwa_stack) |
| See the model as a picture | [`plot`](#plot) |
| A best-fit-sphere-subtracted Forbes freeform sag | [`surface_sag_q_bfs`](#surface_sag_q_bfs) |
| A conic-subtracted Forbes freeform sag | [`surface_sag_q_con`](#surface_sag_q_con) |

---

## Why a geometry builder

When you model a real nanostructured grating, **roughly nine bugs in ten
are not in the physics — they are in *drawing the cross-section*.**  A
coating must hug tooth tops *and* sidewalls *and* the gap floors; a 1 nm
adhesion liner belongs only on certain material-against-material seams;
a liquid-crystal fill takes whatever space is left over.  Each of those
operations is a little geometry problem, and getting a sidewall offset
or a liner side wrong produces a model that *looks* plausible and
silently computes the wrong answer.  The module docstring records that
three review rounds of a real device port were spent on exactly this
class of error.

`SegmentStackGeometry` is the cure: **one drawing you build once and
hand to either solver.**  It is pure interval arithmetic on a stack of
1-D segment layers — no pixel grid, no rounding fuzz — so the *same*
object feeds the PMM solver, the RCWA cross-check, and the geometry
viewer.  That single-source-of-truth design is what stops the drift
where the RCWA model and the PMM model slowly disagree because each was
hand-built from the prescription separately.

> **Convention.** Permittivity is resolved *late*: the geometry carries
> string material **keys** (`"Cu"`, `"Ta"`, `"LC"`) and only at
> `to_pmm_stack` / `to_rcwa_stack` time are those keys mapped to $\varepsilon$
> values.  Keys ride along into loss maps and legends, which is what makes
> the twin-key loss-splitting trick (below) work.

---

## The mental model

Picture the cross-section as **a stack of horizontal $z$-bands**, listed
top to bottom.  Each band has a thickness and is cut into labelled
$x$-intervals spanning exactly **one period** $\Lambda$.  Internally a
band is

$$\big(\, \text{thickness},\ [(x_\mathrm{lo},\ x_\mathrm{hi},\ \texttt{material\_key}),\ \dots]\,\big)$$

with $x$ in absolute metres over $[0, \Lambda)$.  Every operation —
splitting a band at a new interface depth, growing a film, carving a
liner — is **exact interval arithmetic, wrap-aware in $x$** (an interval
that runs off the right edge of the period reappears on the left).  There
is no pixelation until you explicitly pixelate for RCWA.

The sentinel **`BACKGROUND`** marks *not-yet-filled* space — the empty air
(or void) you have not yet assigned a material.  It is a module-level
string constant (`lumenairy.BACKGROUND`); pass `None` anywhere a material
key is expected and it is normalised to `BACKGROUND`.  The exporters
**refuse to run while any `BACKGROUND` remains** — you must `fill(...)`
(or assign it explicitly) first, which guarantees you never silently ship
a model with a forgotten void.

```python
import lumenairy as la
from lumenairy import SegmentStackGeometry, BACKGROUND

g = SegmentStackGeometry(period=550e-9)   # one period, in metres
```

- **`SegmentStackGeometry(period)`** — `period` is the grating pitch
  $\Lambda$ [m].  The drawing starts empty (no bands).
- Every building / geometry method **returns `self`**, so the operations
  chain fluently:
  `g.add_ridges(...).coat(...).fill(...)`.

---

## Building solids

### `add_band`

```python
SegmentStackGeometry.add_band(thickness, segments)
```

Append one explicit band **below** the current stack.  `segments` is a
list `[(width_fraction, material_key), ...]` in the *solver segment
convention*: each `width_fraction` is the fraction of the period that
interval spans, and **the fractions must sum to 1**.  Use `BACKGROUND`
(or `None`) for not-yet-filled space.

This is the low-level primitive — you give the cut points yourself.  Most
real geometries are easier to express with `add_ridges` (tapered teeth)
plus the safe operations below, but `add_band` is the escape hatch for an
arbitrary labelled layer.

- **`thickness`** *(float, m)* — band depth in $z$.  Must be `> 0`
  (raises `ValueError` otherwise).
- **`segments`** *(list of `(float, str | None)`)* — `(width_fraction,
  key)` pairs; widths must sum to 1 (checked to a part in $10^9$ of the
  period) or it raises.

```python
g = SegmentStackGeometry(period=500e-9)
# a 200 nm band: 40% Si over the left, 60% still-empty
g.add_band(200e-9, [(0.4, "Si"), (0.6, BACKGROUND)])
```

### `add_ridges`

```python
SegmentStackGeometry.add_ridges(thickness, *, ridges, n_slices=8)
```

Append a **multi-ridge tapered tooth region** — the builder you reach for
when drawing the actual grating teeth.  Each ridge is described in
**absolute metres** as `(center, w_top, w_bottom, material_key)` and
tapers *linearly about its own fixed centre* from width `w_top` at the
top of the region to `w_bottom` at the bottom.  Physically: a trapezoidal
(or rectangular, if `w_top == w_bottom`) tooth whose centreline stays put
while its sidewalls flare.

The tapered region is sliced into `n_slices` constant-width bands so the
continuous taper is staircased — more slices, smoother walls.  Within a
slice at fractional depth $\zeta = (k + \tfrac{1}{2})/n$ for slice $k$,
the local width is the linear blend

$$w(\zeta) = w_\mathrm{top} + (w_\mathrm{bottom} - w_\mathrm{top})\,\zeta ,$$

and the interval is centred on `center` (wrap-aware across the period
seam).  The remainder of every slice is left as `BACKGROUND`, so you fill
the gaps later.

- **`thickness`** *(float, m)* — total tooth height.
- **`ridges`** *(list of `(center, w_top, w_bottom, key)`, all m / str)* —
  one tuple per tooth.  **Overlapping ridges raise `ValueError`.**
- **`n_slices`** *(int, default 8)* — taper staircase resolution; must be
  `>= 1`.  A rectangular tooth (`w_top == w_bottom`) is exact at any
  `n_slices`; a steep taper wants more.

```python
g = SegmentStackGeometry(period=550e-9)
g.add_ridges(
    350e-9,
    ridges=[(130e-9, 110e-9, 130e-9, "Cu"),    # left tooth, mild flare
            (400e-9, 200e-9, 220e-9, "Cu")],   # right tooth
    n_slices=4,
)
```

---

## The error-prone operations made safe

These three operations are the whole reason the module exists — each one
encapsulates a geometry manipulation that is famously easy to get wrong
by hand.

### `coat`

```python
SegmentStackGeometry.coat(t, mat, *, where="all")
```

Grow a **conformal film** of thickness `t` and material `mat` over *every
exposed solid surface at once* — tooth tops, sidewalls, and gap floors —
plus the substrate floor at the bottom of the band stack.  Think of it as
**spray-painting everything currently exposed with a coat of uniform
thickness `t`**: the paint wraps around corners, runs down the walls, and
pools on the floors, all in one pass.

Mathematically the film is the **$L_{\inf}ty$ (square structuring element)
morphological dilation of the current solid set, minus the solid
itself.** Dilating by `t` in the chessboard ($L_{\inf}ty$) metric is exactly
right for axis-aligned staircase cross-sections: it produces square outer
corners, the same convention a hand-built rectangle model uses. The film
only occupies space that was `BACKGROUND`, so **earlier materials are
never overwritten**, and a fresh band of thickness `t` is added on top to
carry the film over the topmost surfaces.

- **`t`** *(float, m)* — film thickness.  Must be `> 0`.
- **`mat`** *(str)* — film material key.
- **`where`** *(str, default `"all"`)* — only `"all"` (the full conformal
  film) is implemented.  Any other value raises `NotImplementedError`.
  The tops / walls / floor *subset* filters are **deliberately withheld**:
  a wrong subset classification is the exact failure class this layer
  exists to remove, so v1 offers only the validated whole-surface film.

```python
g.coat(6e-9, "Al2O3")    # 6 nm conformal oxide over tops, walls, floors
```

### `line_interface`

```python
SegmentStackGeometry.line_interface(mat_a, mat_b, *, t, mat, side="a")
```

Insert a thin **liner** of thickness `t` and material `mat` *only where
material A touches material B* — the "1 nm tantalum on specific
interfaces only" operation.  It handles **both** vertical (sidewall) A|B
contacts *within* a band and horizontal A|B contacts *between* adjacent
bands.

The subtlety this gets right: the liner is **carved out of one side** of
the interface (the `side` material, `'a'` or `'b'`), so the *outer*
geometry is unchanged. You are not growing the structure outward by `t`
the way `coat` does; you are converting a `t`-thick skin of the chosen
material into the liner material, right at the seam. That distinction is
what makes an under-tooth adhesion layer or a barrier liner come out
dimensionally correct.

- **`mat_a`, `mat_b`** *(str)* — the two materials whose seam is lined.
  Order does not matter for *detecting* the seam (the test is the set
  `{mat_a, mat_b}`); it only labels which is "a".
- **`t`** *(float, m)* — liner thickness.
- **`mat`** *(str)* — liner material key.
- **`side`** *(str, default `"a"`)* — which side the liner is carved
  from: `"a"` carves into `mat_a`, `"b"` into `mat_b`.  Any other value
  raises `ValueError`.

```python
# 1 nm Ta carved out of the Cu side wherever Cu meets the LC fill
g.line_interface("Cu", "LC", t=1e-9, mat="Ta", side="a")
```

### `fill`

```python
SegmentStackGeometry.fill(mat)
```

Replace **every remaining `BACKGROUND` region** with `mat`.  This is the
final "everything still empty becomes one material" step — typically the
liquid-crystal or air backfill over whatever the ridges and coats did not
claim.  After `fill`, no `BACKGROUND` remains and the exporters will run.

```python
g.fill("LC")    # remaining void -> liquid crystal
```

---

## Handing it to a solver

The cross-section means nothing until a rigorous solver consumes it.
Three consumers share the one drawing.

### `to_pmm_stack`

```python
SegmentStackGeometry.to_pmm_stack(*, materials=None, **stack_kwargs)
```

Build a [`PMMStack`](Function-Reference-PMM) from the geometry. `materials`
maps each key to its permittivity — a scalar $\varepsilon$, a $(3,3)$
permittivity tensor (anisotropic / liquid-crystal director), or a
wavelength-callable `wl -> value` (dispersive).  **Omitted keys are left
as material-key strings**, so the resulting stack can later swap them via
`stack.prepare()` for a fixed-geometry material sweep.  Any extra keyword
arguments (`n_substrate`, `degree`, `factorization`, …) pass straight
through to the `PMMStack` constructor.

The load-bearing feature is that **the material key *names* ride along**.
`stack.plot_geometry()` legends then read `"LC"` / `"Ta"` instead of bare
$\varepsilon$ numbers, and — the real prize —
`stack.layer_absorption(by_material=True)` attributes the absorbed power
*by key name*.  That enables the **twin-key loss-splitting trick**: map
two distinct keys (say `"Cu"` and `"CuCol"` for an under-tooth collar) to
the *same* $\varepsilon$ value, and the loss map splits exactly as the
geometry splits them — you read out how much power the collar absorbed
separately from the bulk copper, even though they are electromagnetically
identical material.

```python
st = g.to_pmm_stack(
    materials={"Cu": eps_cu, "Al2O3": 3.1, "LC": lc_tensor},
    n_substrate=1.5, degree=12,
)
o, R, T, J = st.solve(retain_internal=True)   # see Function-Reference-PMM
A = st.layer_absorption(by_material=True)      # dict keyed by "Cu"/"Al2O3"/...
```

> **Note.** `to_pmm_stack` produces an all-vertical (in-plane) PMM stack
> from the band segments.  For slanted side-walls use `PMMStack.add_layer`
> with `slant_angle` directly; see [[Function-Reference-PMM]].

### `to_rcwa_stack`

```python
SegmentStackGeometry.to_rcwa_stack(*, materials, n_x=1024, **stack_kwargs)
```

Build a 1-D [`RCWAStack`](Function-Reference-RCWA) by **exact-boundary
pixelation** at `n_x` samples per period.  Unlike the PMM path, RCWA
layers hold *values*, not keys, so **`materials` must resolve every key**
(it has no default).  Sample points sit at cell centres,
$x_i = (i + \tfrac{1}{2})\,\Lambda / n_x$, and each is assigned the
permittivity of the interval it lands in — so a boundary always falls
between two samples, never on one (the "exact-boundary" part: the cut is
honoured at the half-pixel, no straddling).

It is **anisotropic-tensor aware**: a band containing *any* $(3,3)$ tensor
material is pixelated into an `eps_tensor_cell` (scalar materials in that
band are promoted to $\varepsilon\,\mathbf{I}_3$); scalar-only bands keep
the lighter `eps_cell` path.  Each material must be a scalar or a $(3,3)$
tensor — anything else raises `ValueError`.  A leftover `BACKGROUND` also
raises (fill first).

- **`materials`** *(dict, required)* — key → scalar $\varepsilon$ or
  $(3,3)$ tensor.  No callables here (resolve dispersion at the chosen
  wavelength before building, or use the PMM path).
- **`n_x`** *(int, default 1024)* — samples per period.  Higher `n_x`
  resolves narrow features (thin liners) more faithfully at FFT cost.
- **`**stack_kwargs`** — forwarded to the `RCWAStack` constructor
  (`n_orders`, `n_superstrate`, `n_substrate`, …).

```python
rc = g.to_rcwa_stack(
    materials={"Cu": eps_cu, "Al2O3": 3.1, "LC": lc_eps_scalar},
    n_x=2048, n_orders=21, n_substrate=1.5,
)
```

> **Why two exporters, one drawing.** The whole point is the
> *cross-check*: solve the identical geometry with the spectral PMM solver
> and the Fourier-modal RCWA solver and confirm they agree.  Because both
> stacks come from the same `SegmentStackGeometry`, any disagreement is a
> physics / convergence question, never a "did the two models describe the
> same device?" question.

### `layers`

```python
SegmentStackGeometry.layers()
```

Export the cross-section as `[(thickness, [(width_fraction, key), ...]),
...]` (top → bottom) — the solver segment convention, the same form
`add_band` consumes.  Useful for inspection, serialisation, or feeding a
custom consumer.  **Raises `ValueError` if any `BACKGROUND` remains** (the
same guard the exporters use).

### `plot`

```python
SegmentStackGeometry.plot(ax=None, material_colors=None)
```

Draw the cross-section **exactly — one matplotlib rectangle per
interval** — on the principle that *"the picture IS the model"*.  Because
the geometry is exact interval arithmetic, the plot is not an
approximation of the model; it is a faithful rendering of the very
intervals the solver will see, which makes it the fastest way to catch a
mis-drawn coat or a liner on the wrong side before you spend a solve on
it.

- **`ax`** *(matplotlib Axes, optional)* — draw into an existing axis;
  creates a `(6, 4)` figure if omitted.
- **`material_colors`** *(dict, optional)* — key → colour overrides;
  unlisted keys cycle the `tab10` colormap, and `BACKGROUND` defaults to
  light grey (`"0.95"`).  Returns the `Axes`.  Note $z$ increases
  *downward* (the axis is labelled "z [m] (0 = top)").

```python
import matplotlib.pyplot as plt
ax = g.plot(material_colors={"Cu": "tab:orange", "LC": "tab:blue"})
plt.show()
```

### End-to-end example

```python
import lumenairy as la
from lumenairy import SegmentStackGeometry

g = (SegmentStackGeometry(period=550e-9)
     .add_ridges(350e-9,
                 ridges=[(130e-9, 110e-9, 130e-9, "Cu"),
                         (400e-9, 200e-9, 220e-9, "Cu")],
                 n_slices=4)
     .coat(6e-9, "Al2O3")          # conformal oxide: tops + walls + floors
     .line_interface("Cu", "Al2O3", t=1e-9, mat="Ta", side="a")  # adhesion
     .fill("LC"))                  # liquid-crystal backfill

st = g.to_pmm_stack(materials={"Cu": eps_cu, "Al2O3": 3.1,
                               "Ta": eps_ta, "LC": lc_tensor},
                    n_substrate=1.5, degree=12)
o, R, T, J = st.solve(retain_internal=True)
A = st.layer_absorption(by_material=True)
```

---

## Forbes Q freeform surfaces

The Forbes Q evaluators answer a different question: given an axially
symmetric optical *surface* far smoother than a grating tooth, what is its
sag $z(r)$?

**Why Forbes Q instead of raw monomials.** A classical asphere stacks
even powers $A_4 r^4 + A_6 r^6 + A_8 r^8 + \dots$ on top of a conic. Those
monomials are a *terrible* numerical basis: over the aperture they look
nearly identical to one another (each is a slightly steeper bowl), so
their coefficients are strongly correlated — nudging $A_6$ forces a
compensating change in $A_4$, fits are ill-conditioned, and the numbers
have no individual meaning. Forbes replaced the monomials with
**orthonormal** polynomial families whose coefficients are *independent,
well-conditioned dials*: each $a_m$ controls one orthogonal "shape" of the
departure, the fit is stable, and a coefficient's magnitude is directly
the RMS sag it contributes. The cost is that the basis is defined on a
*normalised* radial coordinate $u = r/r_\mathrm{max}$ over the unit disc,
so **`r_max` is the true edge of the domain** and must be set to the
clear-aperture semi-diameter.

Both families are shifted-Jacobi polynomials in $x = u^2$ over $[0, 1]$,
differing only in the orthogonality weight:

$$
\int_0^1 Q_m(x)\, Q_n(x)\, w(x)\, dx = \delta_{mn},
\qquad
\begin{cases}
w(x) = x\,(1 - x) & \text{(Q-bfs, shifted Jacobi } P_m^{(1,1)}) \\[2pt]
w(x) = x^2        & \text{(Q-con, shifted Jacobi } P_m^{(0,2)})
\end{cases}
$$

They differ in *what base shape is subtracted before fitting the
departure* — best-fit sphere for Q-bfs, the full conic for Q-con — which
sets the natural radial prefactor multiplying the series.

### `surface_sag_q_bfs`

```python
surface_sag_q_bfs(X, Y, *, radius, coefficients, r_max,
                  dx, dy=None, norm_x=1.0, norm_y=1.0)
```

Forbes **Q-bfs** (best-fit-sphere subtracted) freeform sag — Eq. 13 of
Forbes 2007.  Reach for it when the natural reference is a *sphere* (a
slow surface whose departure from the best-fit sphere you want to dial in
orthogonally):

$$
z(r) = z_\mathrm{bfs}(r) + u^2\,(1 - u^2)\sum_{m=0}^{M} a_m\, Q_m^\mathrm{bfs}(u^2),
\qquad u = \frac{r}{r_\mathrm{max}},
$$

where the best-fit sphere is
$z_\mathrm{bfs}(r) = \dfrac{c\,r^2}{1 + \sqrt{1 - c^2 r^2}}$ with curvature
$c = 1/\texttt{radius}$, and the $Q_m^\mathrm{bfs}$ are evaluated by the
shifted-Jacobi $(\alpha, \beta) = (1, 1)$ three-term recurrence (Forbes
2010 §3.2).  The orthonormality convention is

$$\int_0^1 Q_m^\mathrm{bfs}(u^2)\, Q_n^\mathrm{bfs}(u^2)\, u^2\,(1 - u^2)\, d(u^2) = \delta_{mn}.$$

**Parameters**

- **`X`, `Y`** *(ndarray, m)* — surface-local coordinates (NumPy or CuPy;
  the return follows the input array type).
- **`radius`** *(float, m)* — best-fit-sphere radius of curvature.  Use
  `np.inf` for a flat base.
- **`coefficients`** *(sequence of float, m)* — the $a_m$, with
  `coefficients[m]` $= a_m$.  An empty list, `None`, or all-zeros yields a
  pure best-fit-sphere sag (the polynomial evaluation is skipped).
- **`r_max`** *(float, m)* — normalisation radius for $u = r/r_\mathrm{max}$,
  typically the clear-aperture semi-diameter.  **Must be positive and
  finite** (raises otherwise).
- **`dx`** *(float, m)* — grid spacing in x.  **Required by signature** and
  validated (`> 0`, finite) for API symmetry with the other
  `surface_sag_*` helpers; *not used in the sag computation itself*.
- **`dy`** *(float, optional, m)* — defaults to `dx`.
- **`norm_x`, `norm_y`** *(float, default 1.0, m)* — secondary
  *rectangular* pupil-clip half-extents (see clipping note below).

**Returns** — `sag`, ndarray of the same shape as `X`.

> ⚠️ **Two clips, and the radial one is primary (v4.15.1).** The Q-bfs
> basis lives on the disc $u \le 1$, so the *primary* clip is **radial**:
> pixels with $r > r_\mathrm{max}$ have their freeform departure zeroed.
> The `norm_x` / `norm_y` box is a *secondary* rectangular clip; a pixel
> must lie inside **both** $r \le r_\mathrm{max}$ **and**
> $|x| \le \texttt{norm\_x}$ *and* $|y| \le \texttt{norm\_y}$ to receive a
> non-zero departure.  The default `1.0 m` box is deliberately
> non-restrictive so the radial clip dominates when you care only about
> the Forbes domain.  A negative or zero `norm_x` / `norm_y` raises
> (it would silently zero the whole departure — the v4.14.3 guard).

```python
import numpy as np
from lumenairy import surface_sag_q_bfs

N, dx = 512, 2e-6
x = (np.arange(N) - N/2) * dx
X, Y = np.meshgrid(x, x)
sag = surface_sag_q_bfs(
    X, Y, radius=0.05,            # 50 mm best-fit sphere
    coefficients=[0.0, 1.2e-7],  # a_1 only: one orthogonal departure mode
    r_max=5e-4, dx=dx)           # 0.5 mm clear-aperture semi-diameter
```

### `surface_sag_q_con`

```python
surface_sag_q_con(X, Y, *, radius, conic, coefficients, r_max,
                  dx, dy=None, norm_x=1.0, norm_y=1.0)
```

Forbes **Q-con** (conic subtracted) freeform sag — Eq. 6 of Forbes 2010.
Reach for it when the natural reference is a full *conic* (parabola,
ellipse, hyperbola) rather than a sphere — i.e. when the base surface
already carries a meaningful conic constant and you want the departure
*from that conic* to be the orthogonal dials:

$$
z(r) = z_\mathrm{conic}(r) + u^4 \sum_{m=0}^{M} a_m\, Q_m^\mathrm{con}(u^2),
\qquad u = \frac{r}{r_\mathrm{max}},
$$

where the base conic is
$z_\mathrm{conic}(r) = \dfrac{c\,r^2}{1 + \sqrt{1 - (1 + k)\,c^2 r^2}}$
with $c = 1/\texttt{radius}$ and conic constant $k = \texttt{conic}$, and the
$Q_m^\mathrm{con}$ use the shifted-Jacobi $(\alpha, \beta) = (0, 2)$
recurrence (Forbes 2010 §3.1).  The orthonormality convention is

$$\int_0^1 Q_m^\mathrm{con}(u^2)\, Q_n^\mathrm{con}(u^2)\, u^4\, d(u^2) = \delta_{mn}.$$

The two differences from Q-bfs: a **non-zero conic** enters the base sag,
and the series prefactor is $u^4$ (not $u^2(1 - u^2)$).

**Parameters** — identical to `surface_sag_q_bfs` plus:

- **`conic`** *(float)* — base conic constant $k$.  `0` = sphere,
  `-1` = paraboloid, `< -1` = hyperboloid, $-1 < k < 0$ = prolate
  ellipse, `> 0` = oblate ellipse.

Same two-clip behaviour (primary radial $r \le r_\mathrm{max}$, secondary
rectangular box) and the same positive-finite `r_max` / `dx` /
`norm_x` / `norm_y` guards.

**Returns** — `sag`, ndarray of the same shape as `X`.

```python
from lumenairy import surface_sag_q_con
sag = surface_sag_q_con(
    X, Y, radius=0.05, conic=-1.0,   # parabolic base
    coefficients=[0.0, 0.0, 8e-8],   # a_2 departure
    r_max=5e-4, dx=dx)
```

### Using Q freeforms inside a prescription

You rarely call these evaluators by hand inside a wave-optics run.  A
prescription surface carrying `freeform_type='q_bfs'` or `'q_con'` is
dispatched automatically by `surface_sag_freeform`, which
`apply_real_lens` folds into the per-surface OPD.  That dispatcher
**requires an explicit `r_max`** for either Forbes type (it raises a
`TypeError` if absent — pre-v4.15.1 silently defaulted to `r_max=1.0`,
shrinking the Forbes domain to a 1 m disc and quietly no-op-ing the
freeform when `X`/`Y` were in metres).  See [[Function-Reference-Lenses]]
for the `apply_real_lens` freeform-surface contract and
[[Function-Reference-Prescriptions]] for the surface-dict schema.

> **References.** G. W. Forbes, *Opt. Express* **15**(8), 5218 (2007)
> (Q-bfs, Eq. 13); G. W. Forbes, *Opt. Express* **18**(13), 13851 (2010)
> (Q-con Eq. 6, and the explicit three-term recurrences for both bases in
> §3).

---

## See also

- [[Function-Reference-PMM]] — `PMMStack`, `add_layer`, `solve`,
  `layer_absorption(by_material=True)`, `prepare()` for material sweeps;
  the spectral solver consuming `to_pmm_stack`.
- [[Function-Reference-RCWA]] — `RCWAStack`, `add_layer`, the
  Fourier-modal solver consuming `to_rcwa_stack`, and the
  `RCWAResult.layer_absorption` counterpart.
- [[Function-Reference-Lenses]] — `apply_real_lens`,
  `surface_sag_general`, `surface_sag_biconic`; how a `freeform_type`
  surface is folded into the wave-optics OPD.
- [[Function-Reference-Prescriptions]] — the prescription-dict schema and
  the surface keys (`freeform_type`, `q_bfs_coeffs`, `q_con_coeffs`,
  `r_max`) consumed by `surface_sag_freeform`.
- [[Physics-VIII-Diffractive-Optical-Elements]] — the diffraction-grating
  physics (Fourier orders, thin-element approximation, and where the
  scalar TEA breaks down and you must reach for the rigorous RCWA / PMM
  solvers this geometry feeds).
- [[Theory-and-Conventions]] — sign conventions, the
  $\exp(-i\omega t)$ time convention, and $\mathrm{Im}(\varepsilon) > 0$ =
  loss.
