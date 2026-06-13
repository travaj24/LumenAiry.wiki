# Function Reference — Operator Algebra (`lumenairy.algebra`)

The `lumenairy.algebra` module lets you *write an optical system the
way you'd describe it out loud* — "free space, then a lens, then more
free space" — and have that description become both a runnable
propagator and a closed-form ray-transfer summary of the whole train.
It is a Python surface for the Nazarathy/Shamir operator algebra
(JOSA **70** (2), 150–159, 1980) layered over LumenAiry's existing
array-first propagators: each element is a small object that carries a
$2\times2$ ABCD matrix and knows how to push a complex field through
itself, and you glue them together with the `*` operator.

Every class on this page is re-exported at the top level, so
`la.FreeSpace` and `lumenairy.algebra.FreeSpace` are the same object.
The source lives in `lumenairy/algebra/base.py` (the `Operator` /
`CompositeOperator` machinery), `lumenairy/algebra/primitives.py`
(`FreeSpace`, `ThinLens`, `CylindricalLens`, `Magnify`,
`FourierTransform`), `lumenairy/algebra/apertures.py` (`Aperture`,
`GaussianAperture`), and `lumenairy/algebra/from_prescription.py`
(the prescription bridge).  All spatial inputs are SI metres and the
library-wide $\exp(-i\omega t)$ time convention applies throughout
(see [[Theory-and-Conventions]]).

> **Paraxial by design.**  The operator algebra is a *first-order*
> (Gaussian-optics) construction surface.  `ThinLens` applies the
> closed-form quadratic phase that matches its ABCD; it does **not**
> carry spherical aberration, coma, or any higher-order departure.
> For high-fidelity diffraction through a real prescription reach for
> [`apply_real_lens`](Function-Reference-Lenses#apply_real_lens) /
> `propagate_through_system`.  The algebra is for *algebraic
> analysis* — reading system ABCDs, overlaying 4f relays, composing
> textbook layouts — not for production aberration budgets.

## Quick chooser

| You want… | Use |
|---|---|
| A drift / propagation leg | [`FreeSpace`](#freespace) |
| A paraxial focusing element | [`ThinLens`](#thinlens) |
| A one-axis (line-focus) lens, or any anamorphic pair | [`CylindricalLens`](#cylindricallens) |
| A pure zoom / scale change (no ray bending) | [`Magnify`](#magnify) |
| A clean optical Fourier transform (angular spectrum on a plane) | [`FourierTransform`](#fouriertransform) |
| A hard clear-aperture stamp (circle / square / ring) | [`Aperture`](#aperture) |
| A soft, ring-suppressing apodizer | [`GaussianAperture`](#gaussianaperture) |
| The whole train summarized as one ABCD / EFL | [`Operator` readouts](#the-operator-base-class) |
| A prescription dict turned into an operator chain | [`Operator.from_prescription`](#operatorfrom_prescription) |
| Inspect / plot the field at each stage | [`CompositeOperator.apply_with_intermediates`](#compositeoperator) |

---

## Why an algebra

**The picture.**  A telescope, a relay, a beam expander — each is just
a *list of things light passes through in order*.  In first-order
optics every one of those things acts on a ray by the same simple
rule: it takes the ray's height $x$ and angle $\theta$ and returns a
new height and angle that are a *linear* mix of the old ones.  That
linear mix is a $2\times2$ matrix — the **ABCD** (ray-transfer)
matrix:

$$
\begin{pmatrix} x_\mathrm{out} \\ \theta_\mathrm{out} \end{pmatrix}
=
\begin{pmatrix} A & B \\ C & D \end{pmatrix}
\begin{pmatrix} x_\mathrm{in} \\ \theta_\mathrm{in} \end{pmatrix}.
$$

The magic of first-order optics is that *stacking* elements is just
*multiplying* their matrices.  One fat $2\times2$ matrix can summarize
an entire telescope by how it bends a ray's height and angle, no
matter how many lenses and air gaps are inside.  This module lets you
write that stack as a literal **product of objects**: multiplying two
operators with `*` multiplies their ABCDs and chains their
field-application steps.

**The convention that bites — read it once.**  Optics matrices
multiply *right-to-left*, the same as composing functions.  In
LumenAiry,

$$
A * B \;\equiv\; \text{"apply } B \text{ first, then } A\text{"},
\qquad (A * B).\mathtt{abcd} = A.\mathtt{abcd}\,@\,B.\mathtt{abcd},
$$

and the field-application order is $A(B(\text{field}))$.  So you write
the system **in the order light hits the elements, reading
left-to-right** *only if you also remember that the leftmost factor is
applied last*.  Concretely, a beam that meets `FreeSpace(z)` first and
`ThinLens(f)` second is written `ThinLens(f) * FreeSpace(z)` — lens on
the left (applied last), drift on the right (applied first).  This is
the standard `system_abcd` matrix-on-the-left convention
(`lumenairy.raytrace.system_abcd`); every primitive's ABCD is pinned
to that ground truth.

When to reach for this module: any time you want to *reason about* a
layout (read its EFL, confirm a relay is afocal, check an inverter
gives $-1$ magnification) or assemble a textbook system (4f relay,
Fourier filter, beam expander) without hand-threading `dx`,
`wavelength`, and intermediate fields between a dozen function calls.

---

## The `Operator` base class

`Operator` is the abstract base every primitive inherits from.  It
stores two ABCDs — `_abcd_x` and `_abcd_y` — separately, so the same
class transparently handles **anamorphic** systems (different power in
$x$ and $y$, e.g. a cylindrical lens).  You never instantiate
`Operator` directly; you read its properties off a primitive or a
composed chain.

### ABCD read-outs

| Property | Returns | Notes |
|---|---|---|
| `.abcd` | `(2, 2)` float64 ndarray | The system ABCD **if isotropic**.  Raises `ValueError` if `_abcd_x != _abcd_y` (anamorphic) — read `.abcd_x` / `.abcd_y` instead. |
| `.abcd_x`, `.abcd_y` | `(2, 2)` ndarray each | The per-axis ABCD; always defined, even for anamorphic systems. |
| `.A`, `.B`, `.C`, `.D` | `float` | Scalar matrix elements (isotropic-guarded — raise on anamorphic). |
| `.efl` | `float` [m] | Effective focal length, defined as $-1/C$; returns `+inf` when `\|C\| < 1e-30` (afocal). Isotropic-guarded. |
| `.is_anamorphic` | `bool` | `True` iff `_abcd_x != _abcd_y`. Check this *before* reading the scalar `.abcd` / `.efl` on a system that might be anamorphic. |

**Why EFL is $-1/C$.**  The lower-left ABCD entry $C$ is the
ray-bending coefficient: it tells you how much output *angle* a unit
of input *height* picks up.  A focusing element converts height into a
converging angle, and the focal length is exactly the reciprocal of
that conversion rate with a sign flip — $f = -1/C$.  An afocal system
(a telescope, a 4f relay) bends no ray angle per unit height, so
$C = 0$ and $f = +\infty$.

```python
import lumenairy as la

lens = la.ThinLens(0.1)        # 100 mm converging lens
lens.abcd                       # array([[ 1.,  0.], [-10., 1.]])
lens.efl                        # 0.1
lens.is_anamorphic             # False
```

### Calling an `Operator` on a field

An operator is callable.  Pass it one of three things and get the same
kind back:

- a [`Source`](Function-Reference-Sources) — returns a **new**
  `Source` (the `name` is annotated with `->ClassName`, and the
  updated grid pitch is threaded through automatically, `dy`
  defaulting to `dx`);
- a `(E, dx, wavelength)` tuple — returns `(E_out, dx_out, wavelength)`;
- a `(E, dx, dy, wavelength)` tuple — returns
  `(E_out, dx_out, dy_out, wavelength)`.

```python
src = la.Source.gaussian(N=512, dx=1e-6, wavelength=633e-9, w0=100e-6)
out = la.FreeSpace(0.05)(src)        # propagate 50 mm; returns a Source
```

For the bare-ndarray entry point with named keywords use `.apply`:

```python
Operator.apply(E, *, dx, wavelength, dy=None) -> np.ndarray
```

It returns just the output field (a plain ndarray).  Note that some
operators **change the output pitch** — `FreeSpace` (Fresnel-backed
legs), `FourierTransform`, and `Magnify` deliberately do.  If you need
the updated `dx`/`dy` threaded through, call the operator on a
`Source` via `__call__` rather than using `.apply`.

> **Scalar pre-multiplication is intentionally rejected.**  `3.0 * op`
> raises `TypeError` — operators are physical transforms, not complex
> amplitudes, so there is no meaningful "scale the operator by a
> number" in this algebra.  To scale a *field*, scale it before or
> after applying the operator.

---

## `CompositeOperator`

Composing two operators with `*` produces a `CompositeOperator` — the
multi-stage chain.  You rarely construct one directly; `op_a * op_b`
does it for you, and nested products are **flattened** so
`A * B * C * D` is one flat four-stage chain, not a tree of
intermediates.  The composite pre-computes its own ABCD on
construction (accumulating each stage's matrix on the *left* of the
running product), so `.abcd` / `.efl` read out instantly.

Internally the chain stores stages in **application order**:
`_chain[0]` is applied first, `_chain[-1]` last.  Its `repr` prints in
*math* order (right-applied-first) so what you typed and what you see
agree:

```python
sys = la.ThinLens(0.1) * la.FreeSpace(0.1)
repr(sys)        # 'CompositeOperator(ThinLens * FreeSpace)'
```

Two inspection methods make the chain transparent:

- **`.stages() -> list[Operator]`** — a copy of the underlying chain
  in application order (`[0]` first).  Use it to visualize or
  introspect a composed system.
- **`.apply_with_intermediates(E, *, dx, wavelength, dy=None) -> list[tuple]`**
  — applies the chain but returns the `(E_i, dx_i, dy_i)` state
  **after every stage**, one entry per operator in application order.
  `result[-1]` is the final output.  This is the through-stage
  visualizer: plot the field at each step of a 4f relay, watch a beam
  collimate and refocus, debug where a chain goes wrong.

```python
sys = la.FreeSpace(f) * la.ThinLens(f) * la.FreeSpace(f)
steps = sys.apply_with_intermediates(E, dx=1e-6, wavelength=633e-9)
for k, (E_k, dx_k, dy_k) in enumerate(steps):
    print(f"after stage {k}: peak |E| = {abs(E_k).max():.3e}, dx={dx_k:.3e}")
```

---

## Primitive elements

Each primitive carries its own closed-form ABCD (matching the
Nazarathy/Shamir 1980 conventions) and delegates the field-application
step to an existing LumenAiry function.

### `FreeSpace`

```python
FreeSpace(distance, *, method='auto')
```

**The picture.**  In free space a ray just *drifts*: its angle never
changes, but its height grows in proportion to how far it has
travelled and how steeply it was already heading.  That is the
**shear** matrix

$$
\mathtt{FreeSpace}(d) =
\begin{pmatrix} 1 & d \\ 0 & 1 \end{pmatrix},
$$

— the off-diagonal $d$ converts angle into accumulated height, while
the unit diagonal leaves both height-from-height and angle-from-angle
untouched.

**Parameters.**

- **`distance`** *(float)* — propagation distance $d$ [m]; must be
  real and finite.  **Negative distances back-propagate** (honoured by
  the ASM / Rayleigh-Sommerfeld backends; the Fresnel and Fraunhofer
  kernels are forward-only).
- **`method`** *(str, default `'auto'`)* — propagator backend to
  delegate the *field* step to, one of `lumenairy.VALID_METHODS`
  (`'auto'`, `'asm'`, `'sas'`, `'fresnel'`, `'fraunhofer'`, `'rs'`,
  `'maslov'`, `'asymptotic'`, `'gbd'`, `'hfpi'`, `'hf'`, `'mhs'`).
  `'auto'` lets the dispatcher pick the best kernel for the geometry.
  The ABCD is the same shear regardless of which kernel runs.

**Conventions that bite.**

- A `distance == 0.0` leg is a **fast path no-op** (no FFT round-trip).
- For **anamorphic** input (`dy != dx`), `FreeSpace` forces
  `method='asm'` whenever `method='auto'`, because the SAS kernel is
  square-grid-only and would otherwise raise on the forwarded `dy`.
  ASM is anamorphic-aware and round-trips correctly on non-square
  grids; an explicit non-`'auto'` `method=` you choose is left as
  your responsibility to keep in sync with the grid.

```python
drift = la.FreeSpace(0.25)              # 250 mm of air, auto kernel
drift_rs = la.FreeSpace(1e-4, method='rs')   # very-near-field RS leg
```

### `ThinLens`

```python
ThinLens(f)
```

**The picture.**  A lens bends a ray's *angle* in proportion to how
far off-axis the ray strikes — a high ray is kicked steeply inward, an
on-axis ray not at all — but it never displaces the ray sideways.  In
matrix terms that is a *kink with no height jump*:

$$
\mathtt{ThinLens}(f) =
\begin{pmatrix} 1 & 0 \\ -1/f & 1 \end{pmatrix}.
$$

The $-1/f$ in the lower-left is exactly the height-to-angle conversion
that makes the EFL read-out $f = -1/C$ come out to the lens's own
focal length.

**Parameters.**

- **`f`** *(float)* — focal length [m].  **Positive = converging.**
  `f == 0.0` raises (use `FreeSpace(0)` for a no-op identity).
  **`f = np.inf` is the zero-power identity** — its ABCD is the
  identity and `_apply` is a no-op, handy as an algebraic placeholder.

**Convention.**  Delegates the field step to
[`apply_thin_lens`](Function-Reference-Lenses#apply_thin_lens) with
`lens_model='paraxial'` — the closed-form quadratic phase
$\phi = -\tfrac{k}{2f}\,r^2$ that *exactly matches the ABCD*.  This is
deliberately paraxial-only.  For nonparaxial / aplanatic / decentered
lens models, drop out of the algebra and call `apply_real_lens` (or
`apply_thin_lens` with another `lens_model`) between `FreeSpace`
segments by hand.

```python
lens = la.ThinLens(0.1)        # 100 mm converging
flat = la.ThinLens(np.inf)     # zero-power placeholder (identity)
```

### `CylindricalLens`

```python
CylindricalLens(f_x=np.inf, f_y=np.inf)
```

**The picture.**  A glass rod lying on the bench focuses light across
its width but does nothing along its length — it squeezes a round beam
into a line.  `CylindricalLens` is the algebra's anamorphic primitive:
it carries a *separate* ABCD per axis, so you can focus in $x$, in $y$,
with different powers in each, or (degenerately) in both.

$$
\mathtt{abcd}_x = \begin{pmatrix} 1 & 0 \\ -1/f_x & 1 \end{pmatrix},
\qquad
\mathtt{abcd}_y = \begin{pmatrix} 1 & 0 \\ -1/f_y & 1 \end{pmatrix}.
$$

**Parameters.**

- **`f_x`** *(float, default `np.inf`)* — focal length along $x$ [m];
  positive = converging.  `np.inf` = flat in that axis.
- **`f_y`** *(float, default `np.inf`)* — focal length along $y$ [m].

A zero focal length raises (use `np.inf` for a flat axis).  When
`f_x == f_y` this reduces to a rotationally symmetric
[`ThinLens`](#thinlens), but because its `_abcd_x` and `_abcd_y` are
populated independently, any system containing a single-axis
`CylindricalLens` reports `is_anamorphic == True` and you must read
`.abcd_x` / `.abcd_y` rather than the scalar `.abcd`.

**Convention.**  Delegates to one or two
[`apply_cylindrical_lens`](Function-Reference-Lenses#apply_cylindrical_lens)
calls (one per finite-power axis); the infinite-power axis is
short-circuited and gets no phase mask.

```python
cyl = la.CylindricalLens(f_x=0.05)         # line focus, x only
anamorph = la.CylindricalLens(f_x=0.05, f_y=0.10)
anamorph.is_anamorphic                      # True
```

### `Magnify`

```python
Magnify(a_x, a_y=None)
```

**The picture.**  A pure zoom rescales the picture without bending any
ray — there is no focusing, no kink, just a change of scale.  Its ABCD
is therefore **diagonal** (zero off-diagonals):

$$
\mathtt{Magnify}(a) =
\begin{pmatrix} 1/a & 0 \\ 0 & a \end{pmatrix}.
$$

This is the **corrected** Nazarathy/Shamir $V[a]$ form: the original
1980 paper carried a transcription slip in the off-diagonal sign, and
the height-to-angle off-diagonal is in fact *zero* because pure
magnification doesn't bend rays.  Under the $V[a]$ convention
$V[a]: (x, y) \mapsto (x/a, y/a)$, so the field is **shrunk by $a$**
when $a > 1$ (a demagnifier) and **magnified by $1/a$** when
$0 < a < 1$.

**Parameters.**

- **`a_x`** *(float)* — magnification along $x$; must be **positive**
  and finite.  (Negative magnification is an image inversion — build
  it with a 4f `ThinLens` pair instead, see the worked example below.)
- **`a_y`** *(float, optional)* — magnification along $y$; defaults to
  `a_x` (isotropic).  Pass distinct values for an anamorphic stretch.

**What it does to the grid.**  On a fixed-$N$ grid the application is a
*unitary rescale*: field values are multiplied by
$\sqrt{a_x\,a_y}$ and the announced pitch contracts,

$$
\mathtt{new\_dx} = dx / a_x, \qquad \mathtt{new\_dy} = dy / a_y,
$$

so total power is conserved,
$|E_\mathrm{out}|^2\,dx_\mathrm{out}\,dy_\mathrm{out}
= |E_\mathrm{in}|^2\,dx_\mathrm{in}\,dy_\mathrm{in}$.  **No
interpolation is performed** — the array values stay at the same
indices and only the grid-pitch metadata changes (a clean consequence
of the $V[a]$ algebra collapsing to an amplitude rescale plus a pitch
announcement).  Because the pitch changes, thread it through with a
`Source` call rather than `.apply`.

```python
demag = la.Magnify(2.0)               # shrink by 2x, dx -> dx/2
stretch = la.Magnify(a_x=2.0, a_y=1.0)  # anamorphic: x only
```

### `FourierTransform`

```python
FourierTransform(f_focal)
```

**The picture.**  Put a field one focal length in front of a lens and
read the plane one focal length behind it: what you see there is the
field's **angular spectrum** — its near field has become its far
field.  Each spatial frequency in the input lands at a distinct point
in the output, so a Fourier filter (place a mask in that plane) acts
directly on the beam's *directions* rather than its positions.  In ABCD
terms the $2f$–lens–$2f$ geometry is the anti-diagonal

$$
\mathtt{FourierTransform}(f) =
\begin{pmatrix} 0 & f \\ -1/f & 0 \end{pmatrix}.
$$

**Parameters.**

- **`f_focal`** *(float)* — focal length of the Fourier lens [m]; must
  be **positive and finite**.

**Realization and the convention that bites.**  This is the canonical
3-stage Goodman §5.2 geometry, and `_apply` runs the **literal**
3-stage chain `FreeSpace(f) -> ThinLens(f) -> FreeSpace(f)`.  Only this
full geometry yields the *pure* scaled optical Fourier transform with
**no residual quadratic-phase factor** on the output (matching the
ABCD on *both* the matrix and the field).  If you instead want the
single-lens back-focal-plane shortcut — which *does* carry an
output-plane quadratic phase and whose ABCD is
$\bigl(\begin{smallmatrix}1 & f \\ -1/f & 0\end{smallmatrix}\bigr)$,
not the anti-diagonal — compose it explicitly as
`ThinLens(f) * FreeSpace(f)` (recall `*` applies the right factor
first, so this drifts one focal length *then* applies the lens; its
$D = 0$ marks the input as one focal length in front of the lens).  The two `FreeSpace` legs use
`method='auto'` (the dispatcher picks Fresnel at typical optical
scales); the 3-stage chain is anamorphic-safe by composition because
each `FreeSpace` leg forces ASM on non-square grids.

```python
ft = la.FourierTransform(0.150)         # 150 mm Fourier lens
spectrum = ft(src)                       # angular spectrum on a plane
ft.abcd                                  # array([[0., 0.15], [-6.67, 0.]])
```

---

## Apertures as operators

Aperture operators have **identity ABCD** — paraxial rays pass through
unbent — but they vignette or soft-clip the field *amplitude*.  They
compose with the optical-ABCD operators in the usual way:
`ThinLens(f) * Aperture(D)` is a system with a finite clear aperture
upstream of the focusing element.

### `Aperture`

```python
Aperture(diameter, shape='circular', *, inner_diameter=0.0)
```

**The picture.**  A hard stamp: transmission is exactly 1 inside the
opening and exactly 0 outside it, with a sharp edge.  Great for
modelling a real stop or a pupil; the sharp edge is also what *causes*
diffraction ringing, which is why you sometimes reach for the soft
version below.

**Parameters.**

- **`diameter`** *(float)* — full diameter [m]; must be positive and
  finite.  For `'rectangular'` this is the side length of a *square*.
- **`shape`** *(str, default `'circular'`)* — one of:
  - `'circular'` — disk of diameter `diameter`.
  - `'rectangular'` — square of side `diameter`.
  - `'annular'` — ring with outer diameter `diameter`; the inner
    diameter **defaults to `diameter / 2`** if you don't pass one.
- **`inner_diameter`** *(float, keyword-only, default `0.0`)* — for
  `shape='annular'`, the central-obstruction diameter [m].  Must lie
  in $[0, \text{diameter})$.

> **Annular default fixed in v5.4.6.**  An earlier guard meant a
> default `Aperture(D, shape='annular')` silently had *no* central
> obstruction.  It now correctly defaults the inner diameter to
> `D / 2`, matching the documented behaviour.

**Convention.**  Delegates to `apply_aperture`.  For genuinely
non-square rectangles (`width_x != width_y`) or decentered apertures,
call `apply_aperture` directly — the algebraic surface deliberately
exposes a minimal shape vocabulary.

```python
stop = la.Aperture(0.0254)                          # 1-inch circular stop
ring = la.Aperture(0.020, shape='annular',          # 20 mm OD ring,
                   inner_diameter=0.008)            # 8 mm central block
sq = la.Aperture(0.010, shape='rectangular')        # 10 mm square
```

### `GaussianAperture`

```python
GaussianAperture(sigma)
```

**The picture.**  A soft-edged stamp.  Instead of a cliff at the rim,
transmission falls off as a Gaussian, so the beam's edge is *apodized*
— the diffraction ringing a hard edge would launch is suppressed.
Reach for it as an apodizer ahead of a downstream propagation, or
cascade it with a hard `Aperture` for a hard-soft combination.  The
transmission is

$$
T(r) = \exp\!\left(-\frac{r^2}{2\sigma^2}\right).
$$

**Parameters.**

- **`sigma`** *(float)* — Gaussian width [m]; must be positive and
  finite.  (The $1/e$ amplitude radius is $\sigma\sqrt{2}$.)

**Convention.**  Delegates to `apply_gaussian_aperture`; ABCD is
identity.

```python
apod = la.GaussianAperture(2e-3)            # 2 mm soft apodizer
soft_stop = la.Aperture(0.020) * la.GaussianAperture(8e-3)
```

---

## Building from a prescription

### `Operator.from_prescription`

```python
Operator.from_prescription(prescription, wavelength, *, method='auto')
    -> CompositeOperator
```

**The picture.**  The rest of the library describes a real lens as a
*surface table* — a prescription dict of radii, glasses, and
thicknesses (see [[Function-Reference-Prescriptions]]).
`from_prescription` walks that exact table and emits the equivalent
operator chain: one [`ThinLens`](#thinlens) per refractive surface
(with paraxial power $\phi = (n_2 - n_1)/R$, so $f = 1/\phi$) and one
[`FreeSpace`](#freespace) per thickness gap (using the **reduced
thickness** $d_\mathrm{eff} = t / n$ in glass).  The result is a
`CompositeOperator` whose `.abcd` matches the ground-truth
`system_abcd(surfaces, wavelength)` to $< 10^{-12}$ absolute on
representative singlet / doublet / telephoto prescriptions.

**Parameters.**

- **`prescription`** *(dict)* — a LumenAiry prescription that satisfies
  `validate_prescription`.
- **`wavelength`** *(float)* — vacuum wavelength [m], used to resolve
  glass indices.
- **`method`** *(str, default `'auto'`)* — propagator method passed to
  every emitted `FreeSpace`.

**Mirrors.**  A curved mirror flips the propagation sign for every
subsequent thickness (the Welford convention), exactly as
`system_abcd` does; flat fold mirrors carry no power and (since
v4.15.2) do **not** toggle the parity, matching the ground truth.

> **Paraxial only — by design.**  The emitted thin-lens phases are the
> closed-form paraxial reduction of each surface; they carry *no*
> spherical aberration, coma, distortion, or aspheric / freeform
> departure.  Use `from_prescription` for **algebraic analysis** —
> reading the system ABCD/EFL, overlaying a 4f relay on a
> prescription-driven sim — not for high-fidelity forward propagation.
> For that, run `propagate_through_system` (or
> [`apply_real_lens`](Function-Reference-Lenses#apply_real_lens)) on
> the original dict, which honours sag, aspheric coefficients,
> biconic / freeform departures, and full-spectrum chromatic
> dispersion.

```python
rx = la.make_singlet(R1=50e-3, R2=-50e-3, d=5e-3,
                     glass='N-BK7', aperture=25.4e-3)
sys = la.Operator.from_prescription(rx, wavelength=633e-9)
sys.efl                       # ~50 mm for this near-symmetric singlet
sys.stages()                  # the emitted [ThinLens, FreeSpace, ...] chain
```

---

## Worked example — the 4f inverter

A symmetric 4f relay — `FreeSpace(f)`, `ThinLens(f)`, `FreeSpace(2f)`,
`ThinLens(f)`, `FreeSpace(f)` — is the canonical afocal, unit-power,
*image-inverting* system: it relays the input plane to the output
plane with magnification $-1$ (the image is flipped).  Building it
algebraically and reading its ABCD makes both facts fall straight out:

```python
import lumenairy as la
import numpy as np

f = 100e-3
sys = (
    la.FreeSpace(f) * la.ThinLens(f) * la.FreeSpace(2 * f)
    * la.ThinLens(f) * la.FreeSpace(f)
)

print(sys.abcd)        # [[-1.  0.] [ 0. -1.]]  -- the inverter
print(sys.efl)         # inf  (C == 0  =>  afocal)
print(sys.is_anamorphic)   # False
```

The composite ABCD comes out to

$$
\mathtt{sys.abcd} =
\begin{pmatrix} -1 & 0 \\ 0 & -1 \end{pmatrix},
$$

which reads directly as: **height inverts** ($A = -1$, the $-1$
magnification), **angle inverts** ($D = -1$), and **no ray bending**
($C = 0$), so the EFL read-off is $+\infty$ — the system is afocal.
Apply the whole chain to a field in one call:

```python
src = la.Source.gaussian(N=512, dx=1e-6, wavelength=633e-9, w0=100e-6)
out = sys(src)                  # a new Source: the relayed, inverted field
```

If you want a *real* (not $\pm1$) magnification with a sign flip, this
4f pattern — not [`Magnify`](#magnify), which forbids negative scale —
is the right tool: change the two focal lengths to $f_1 \ne f_2$ and
the relay magnification becomes $-f_2/f_1$.

---

## See also

- [[Function-Reference-Lenses]] — `apply_thin_lens`,
  `apply_cylindrical_lens`, and `apply_real_lens`, the field-level
  functions that the algebra primitives delegate to (and the
  high-fidelity path the algebra deliberately does *not* replace).
- [[Function-Reference-Sources]] — the `Source` object that operators
  accept and return via `__call__`.
- [[Function-Reference-Prescriptions]] — `make_singlet`,
  `make_doublet`, the `load_*` loaders, and the prescription-dict
  schema consumed by `Operator.from_prescription`.
- [[Function-Reference-Raytrace]] — `system_abcd`, the ABCD ground
  truth every primitive is pinned to, and `validate_prescription`.
- [[Function-Reference-Propagation]] — `propagate` and the
  `VALID_METHODS` kernels behind `FreeSpace`.
- [[Physics-VIII-Diffractive-Optical-Elements]] — the Fourier-optics
  chapter; `FourierTransform` is the operator-algebra face of the
  angular-spectrum / back-focal-plane physics derived there.
- [[Theory-and-Conventions]] — the $\exp(-i\omega t)$ time convention,
  SI units, and the `system_abcd` matrix-on-the-left ordering the
  algebra inherits.
