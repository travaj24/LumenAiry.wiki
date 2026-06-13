# Physics IV: Lenses and Refraction

> **Audience**: undergraduate-and-up Goodman / Saleh-Teich reader.  Physical
> picture first, then math, then the LumenAiry recipe, then "See also."
> Deep derivations are in `### Appendix` sections at the bottom.
>
> **Conventions** (see [[Theory-and-Conventions]] for the canonical
> rundown): time-harmonic factor `exp(-i*omega*t)`, SI metres,
> right-handed coordinates with `+z` along the optical axis,
> `k = 2*pi/lambda`.  A converging lens of focal length $f > 0$ adds
> phase $\phi(x, y) = -k (x^2 + y^2) / (2f)$ -- note the **negative**
> sign that follows from `exp(-i*omega*t)`.

This chapter develops refractive optics in the order that makes
sense for someone who reads code: start with the lens phase, work
out the sag of real surfaces, then deal with the three different
ways LumenAiry actually pushes a field through a multi-surface lens.

---

## 1. The thin lens: quadratic phase from Fermat's principle

### Physical picture

A thin converging lens collapses the wavefront of a collimated beam
onto a single image-side point at $z = f$.  By Fermat's principle,
every ray (or, equivalently, every point on the wavefront) that
makes it to that focus must traverse the same total optical path
length.  A ray that enters at the edge of the lens has to travel a
longer geometric distance to the focal point than the on-axis ray --
so the lens must subtract that extra path from the wavefront on
the way in.  The "subtraction" is exactly an OPD that decreases
as you move outward from the axis, i.e. the wavefront acquires a
quadratic phase delay $\phi(r) = -k r^2 / (2f)$.

This is the whole physics of a thin lens.  Everything else --
spherical aberration, coma, chromatic aberration -- enters when
the actual glass-and-curvature combination does not perfectly
implement this quadratic phase.

### Math

Consider a paraxial ray at height $r$ entering a focusing element
located at $z = 0$ and converging to a focus at $(0, 0, f)$.  The
geometric distance from $(r, 0, 0)$ to $(0, 0, f)$ is

$$
L(r) = \sqrt{r^2 + f^2} = f \sqrt{1 + r^2/f^2}
     \approx f + \frac{r^2}{2f} - \frac{r^4}{8 f^3} + \cdots
$$

For Fermat balance the lens must add a path-length **decrement**
of $r^2/(2f)$ to the edge ray relative to the chief ray:

$$
\text{OPL}_\text{lens}(r) = -\frac{r^2}{2f} + \text{const.}
$$

Multiplying by the wavenumber and dropping the constant gives the
canonical thin-lens transmission

$$
\boxed{
\quad T(x, y) \;=\; \exp \left(- i  k  \frac{x^2 + y^2}{2 f}\right)
\quad
}
$$

with the sign convention $f > 0$ for **converging** lenses
(quadratic phase delay), $f < 0$ for diverging.  Under the
`exp(-i*omega*t)` time convention this minus sign is the one that
collapses a plane wave to a converging spherical wavefront -- the
opposite sign would diverge it.

### Beyond the quadratic: where does the approximation fail?

The expansion above is accurate to second order in $r/f$.  Three
non-paraxial variants of the same physics are useful in code:

| Model          | Phase $\phi(r)$                          | Domain of validity                 |
|----------------|-------------------------------------------|------------------------------------|
| paraxial       | $-k r^2 / (2f)$                          | $r/f \lesssim 0.1$ (~6 deg)        |
| nonparaxial    | $k\bigl(f - \sqrt{f^2 + r^2}\bigr)$       | $r/f \lesssim 0.5$ (~30 deg)       |
| aplanatic      | $-k f \bigl(1 - \sqrt{1 - r^2/f^2}\bigr)$ | obeys the Abbe sine condition      |

The aplanatic form generates an outgoing ray whose direction sine
is exactly $\sin\theta = r/f$ -- the condition Abbe identified as
necessary for sharp imaging of a small region around the axis.  It
is also what a properly-corrected microscope objective approximates.

**Which `lens_model` to reach for.**  These four modes are not
interchangeable -- each is the right tool for a different cone of
light:

* **`'paraxial'`** -- ordinary slow imaging (f/8 and slower) where
  no ray strays more than a few degrees off-axis.  The textbook
  quadratic phase; fastest and the default.
* **`'nonparaxial'`** -- a *fast* lens (low f-number) or a beam that
  fills a wide cone.  Keeps the exact $\sqrt{f^2+r^2}$ path length
  so the edge rays don't accumulate a spurious phase error.
* **`'aplanatic'`** -- microscope-objective-like jobs where off-axis
  sharpness matters.  This is the one model that obeys Abbe's sine
  condition, so a small field *around* the axis (not just the axial
  point) images cleanly.
* **`'local_only'`** -- microlens arrays.  Each lenslet must focus
  straight down its own axis; the off-axis linear-phase term that a
  decentered paraxial lens would otherwise inject (a parasitic
  beam-steering tilt) is cancelled, so the array geometry doesn't
  steal a steer from each cell.

**Why this phase obeys the sine condition.**  Starting from
$\sin\theta = r/f$ (Abbe's requirement) and imposing
$\mathrm{OPL}=\text{const}$ along every ray from the pupil edge
to the focal point: a ray at pupil height $r$ has angle
$\theta = \arcsin(r/f)$ and travels a geometric length
$f\cos\theta - f$ on its way to the focus (relative to the
on-axis chief ray).  The wavefront-phase advance accumulated
along that path is
$\Delta\phi = -k f (1 - \cos\theta) = -k f \bigl(1 - \sqrt{1 - r^2/f^2}\bigr)$,
which is exactly the aplanatic phase mask above.

### Numerical recipe: `la.apply_thin_lens`

```python
import lumenairy as la

# create_gaussian_beam takes sigma (field standard deviation),
# where the 1/e^2 intensity waist is w0 = sigma * sqrt(2).
# For w0 = 1 mm use sigma = w0/sqrt(2) ~ 0.707 mm.
E_in, _, _ = la.create_gaussian_beam(
    N=1024, dx=10e-6, wavelength=1550e-9, sigma=0.707e-3,
)

E_out = la.apply_thin_lens(
    E_in,
    f=100e-3,                 # 100 mm focal length, converging
    wavelength=1550e-9,
    dx=10e-6,
    lens_model='paraxial',    # or 'nonparaxial' / 'aplanatic' / 'local_only'
    use_gpu=False,
)
```

The function multiplies $E_\text{in}$ by the phase mask
$T(x, y)$ on a centred grid.  ``lens_model='local_only'`` is a
specialty mode for microlens arrays where each lenslet should
focus locally without applying a beam-steering tilt that a
decentered paraxial lens would otherwise produce; the off-axis
linear-phase term is cancelled.

### Thin-element limits

The phase-screen model assumes that the field passes through the
lens at a single $z$-plane.  In practice that requires
$d \ll z_R$ (lens thickness much less than the Rayleigh range) **and**
$d \ll f$.  Once either inequality is broken, the in-glass
diffraction matters, and you need a real-lens model (Section 3) or
at least a closed-form thick-singlet helper that integrates the OPD
through the actual glass thickness:

* ``la.apply_spherical_lens(E_in, R1=..., R2=..., d=..., n_lens=...,
  wavelength=..., dx=...)`` -- exact OPD through a two-surface
  *spherical* singlet (naturally captures spherical aberration).
* ``la.apply_aspheric_lens(E_in, R1=..., R2=..., d=..., n_lens=...,
  wavelength=..., dx=..., k1=0.0, k2=0.0, A1={4: ...}, A2=...,
  aperture_diameter=...)`` -- the same closed-form thick-singlet OPD,
  but each surface now carries the full conic + even-aspheric sag of
  Section 2 (``k1``/``k2`` conic constants, ``A1``/``A2`` dicts of
  even-power coefficients keyed by the power of $h$).  This is the
  thick-element companion to the conic/aspheric sag discussion below;
  reach for it before the heavier multi-surface real-lens trio of
  Section 3 when you have a single aspheric singlet.

Both are keyword-only after ``E_in`` (every argument must be named),
take a numerical ``n_lens`` index at the operating wavelength, and
return the exit field as a bare array.

> **See also**: [[Physics-III-Free-Space-Propagation]] for the
> ASM and Fresnel transfer functions that propagate the post-lens
> field; [[Physics-VI-Aberrations-and-WFE]] for how departures
> from the ideal $T(r)$ above generate Seidel and Zernike content.

> **Lens chirp vs Fresnel chirp — easy to conflate.**  The
> thin-lens transmission $T = \exp(-ikr^2/(2f))$ derived in this
> section, and the Fresnel propagator's free-space chirp
> $\exp(+ikr^2/(2z))$ in
> [Physics-III-Free-Space-Propagation Appendix A](Physics-III-Free-Space-Propagation#appendix-a-deriving-fresnel-from-asm),
> look identical except for the sign and the meaning of the
> denominator.  They are different physics: the lens phase is a
> *transmission* (an instantaneous wavefront curvature added at
> $z=0$), while the propagator chirp is the *Green's function for
> free-space propagation* over distance $z$.  Imaging at $z = f$
> with a lens-of-focal-$f$ at the aperture works because the two
> chirps cancel in the paraxial Fourier-transform sense.  Do not
> apply both with the same sign or you will accidentally model a
> double-curvature element.

---

## 2. Spherical, aspheric, conic surfaces: sag formulas

### Physical picture

A refractive surface is geometry first, optics second.  Before any
wavefront sees the surface, we need to know *where the glass is*:
the function $z = \text{sag}(h)$ that tells you the surface's
axial displacement at radial distance $h$ from the optical axis.

The basic vocabulary is

* **Sphere**: $z = R - \text{sign}(R)\sqrt{R^2 - h^2}$, parametrised
  by a single radius of curvature $R$.  Positive $R$ = centre of
  curvature on the transmission side (convex toward input).
* **Conic**: a sphere with a "shape parameter" $K$ (the conic
  constant) that interpolates between hyperboloids ($K < -1$),
  paraboloids ($K = -1$), prolate ellipses ($-1 < K < 0$), spheres
  ($K = 0$), and oblate ellipses ($K > 0$).
* **Asphere**: a conic with additional even-polynomial correction
  terms $a_4 h^4 + a_6 h^6 + \cdots$ that let the surface match any
  smooth profile the designer wants.
* **Biconic** / **toroidal**: independent curvature and conic along
  the two principal axes; the workhorse for cylindrical and
  anamorphic optics (Section 4).

The conic generalisation is more than aesthetic: a paraboloidal
mirror produces a stigmatic on-axis image of a point at infinity;
a hyperboloidal singlet of the right conic eliminates third-order
spherical aberration.  The conic constant lets a single curved
surface absorb an entire aberration order with no extra glass.

### Math: the standard sag formula

The geometry that LumenAiry (and Zemax, and every modern
optical-design code) uses is the **conic + even-aspheric standard
sag**:

$$
\text{sag}(h) \;=\;
\underbrace{\frac{c h^2}{1 + \sqrt{1 - (1+K) c^2 h^2}}}_{\text{conic}}
\;+\;
\underbrace{\sum_{i \geq 2} a_{2i}  h^{2i}}_{\text{aspheric polynomial}}
$$

where $c = 1/R$ is the curvature.  Special cases:

* $K = 0$, no aspheric terms: rationalised sphere
  $z = R - \text{sign}(R)\sqrt{R^2 - h^2}$.
* $K = -1$, no aspheric terms: paraboloid $z = h^2 / (2R)$.
* $K = -n_\text{glass}^2$ on a plano-convex singlet's curved face,
  **when the plano side faces the incoming collimated beam and the
  conic side faces the image** ("crown plano towards object"):
  zero third-order spherical aberration for an on-axis collimated
  input.  Flipping the orientation (conic side facing the source)
  requires a different — and more complicated — conic prescribed by
  the Cartesian oval.

The "rationalised" form is preferred over the bare $R - \sqrt{R^2 - h^2}$
because subtracting two nearly-equal quantities at small $h$ loses
floating-point precision.  The denominator $1 + \sqrt{\cdots}$ stays
near $2$ on-axis and produces a numerically clean small-$h$ limit
$\text{sag}(h) \to c h^2 / 2$.

### Biconic / cylindrical / toroidal

A biconic surface drops rotational symmetry: independent radii
$(R_x, R_y)$ and conics $(K_x, K_y)$ along the two axes.  The
standard expression sums the two axis-wise conic sags:

$$
\text{sag}(x, y) \;=\;
\frac{c_x x^2}{1 + \sqrt{1 - (1+K_x) c_x^2 x^2}}
\;+\;
\frac{c_y y^2}{1 + \sqrt{1 - (1+K_y) c_y^2 y^2}}
$$

Special cases:

* **Cylindrical**: $R_y = \infty$ (or $R_x = \infty$) -- focusing
  in one axis only, producing a line focus.
* **Toroidal**: $R_x$ = rotation-axis radius, $R_y$ = cross-section
  radius (the Zemax convention).
* **Anamorphic**: arbitrary $(R_x, R_y, K_x, K_y)$ plus optional
  separate aspheric coefficients per axis.

### Numerical recipe

```python
import numpy as np
import lumenairy as la

# Rotationally symmetric sag (sphere/conic/asphere)
h_sq = X**2 + Y**2
sag = la.surface_sag_general(
    h_sq,
    R=25e-3,                                 # 25 mm convex
    conic=-1.0,                              # paraboloidal
    aspheric_coeffs={4: -1e5, 6: -1e10},     # h^4, h^6 corrections [m^-3, m^-5]
)

# Biconic / cylindrical / toroidal sag
sag_xy = la.surface_sag_biconic(
    X, Y,
    R_x=25e-3, R_y=np.inf,                   # cylindrical: focuses in x only
    conic_x=0.0,
    aspheric_coeffs=None,
)
```

Both helpers are pure-Python and array-API polymorphic: pass NumPy
arrays for the CPU path, CuPy arrays for the GPU path.  When Numba
is available the aspheric polynomial accumulator switches to a
fused single-pass kernel that avoids materialising the per-term
$h^{2i}$ temporaries (a ~640 MB allocation at $N = 4096$ with five
aspheric coefficients otherwise).

> **See also**: [[Function-Reference-Lenses]] for the full API and
> backward-compat aliases; [[Function-Reference-Prescriptions]] for
> the dictionary format that bundles a surface list, glass names,
> and thicknesses into one object.

---

## 3. The real-lens trio: `apply_real_lens` / `_traced` / `_maslov` -- when each is correct

**This is the central section of the chapter.**  LumenAiry exposes
three apparently-redundant functions for the same operation: "propagate
a field through a real refractive lens described by a sequence of
curved surfaces."  They differ in *how* the propagation is computed,
and each has a regime where it is the correct choice.  Choosing the
wrong one is one of the easier ways to spend a Tuesday debugging a
result that looked right.

### Building a prescription

All three real-lens functions consume the same input: a
**prescription** -- a plain dict describing each surface's radii,
conic, glass on either side, and the center thicknesses between
surfaces.  You rarely write that dict by hand.  The public builders
in `lumenairy.io` produce a ready-to-use prescription from a few
datasheet numbers:

```python
import numpy as np
import lumenairy as la

# A plano-convex singlet (flat back), N-BK7, 1" clear aperture:
singlet  = la.make_singlet(R1=51.5e-3, R2=np.inf, d=4.1e-3,
                           glass='N-BK7', aperture=25.4e-3)

# A cemented achromatic doublet (three surfaces, two glasses):
doublet  = la.make_doublet(R1=33.3e-3, R2=-24.1e-3, R3=-95.3e-3,
                           d1=9.0e-3, d2=3.0e-3,
                           glass1='N-BAF10', glass2='N-SF6HT',
                           aperture=25.4e-3)

# A catalog part by name (returns the same kind of dict):
doublet2 = la.thorlabs_lens('AC254-050-C')   # f=50 mm cemented achromat
```

Other builders: `la.make_cylindrical` (one curved + one flat face,
Section 4), `la.make_biconic` (independent per-axis radii/conics,
Section 4), and `la.make_off_axis_parabola` (an OAP for the *traced*
path; routing an OAP through `apply_real_lens` is unsupported because
its `tilt` field is a full surface-normal angle, not a small linear
ramp).  Each returns a dict with `'surfaces'`, `'thicknesses'`, and
`'aperture_diameter'` keys -- the literal format shown in Section 4.
Hand-built dicts are still accepted; the builders just spare you the
boilerplate and the sign-convention bookkeeping.

### Physical picture: three ways to compute the same exit field

All three functions answer the *same* question -- "what does the
field look like after this glass?" -- and they all return the same
physical exit field. The only thing that differs is the bookkeeping
each one uses to get there:

* **`apply_real_lens`** is like reading the surface heights off a
  contour map and adding up the estimated detours: fast, and a little
  approximate where the slopes get steep.
* **`apply_real_lens_traced`** is like physically walking each ray
  through the glass with a tape measure -- the path length is exact,
  but you can't walk two different rays into the *same* spot, so the
  one-to-one map breaks down at a focus.
* **`apply_real_lens_maslov`** integrates over *launch angles*
  instead of *positions*, so it stays well-defined even where many
  rays pile onto one output pixel (a caustic), and it is smooth
  enough to differentiate.

Rule of thumb: default to `apply_real_lens`; switch to `_traced`
when you need ray-trace-grade OPD on a multi-surface lens; reach for
`_maslov` (or its `_jax` twin) at a focus/caustic or inside a
gradient-based optimizer.

A real lens, between an entrance plane and an exit plane, is a
sequence of:

```
[ entrance ] - air - [ surface 1 ] - glass - [ surface 2 ] - air - ...  - [ exit ]
```

The exit field $E_\text{out}(x, y)$ is a deterministic functional of
$E_\text{in}(x, y)$, the prescription, and the wavelength.  Three
different ways to evaluate it:

1. **Wave-optics split-step.**  At each surface, multiply by a
   thin-element phase screen $\exp(-i k  \text{OPD}(x, y))$ that
   encodes the surface's contribution; between surfaces, propagate
   with ASM in the appropriate glass index.  This is
   `la.apply_real_lens`.
2. **Per-pixel ray-tracing.**  For each pixel of the simulation
   grid, geometrically trace a chief ray from the entrance plane
   through every surface, accumulating exact optical-path length
   (OPL) along the way.  Replace the wave's exit phase by
   $\exp(i k  \text{OPL}_\text{geom})$; reuse the wave-optics
   amplitude envelope for diffraction / vignetting / edge ripples.
   This is `la.apply_real_lens_traced`.
3. **Phase-space asymptotic (Maslov).**  Trace a Chebyshev-node
   grid of rays from entrance to exit, fit a 4-variable Chebyshev
   polynomial to the canonical map $(s_1, v_1) \mapsto (s_2, v_2, \text{OPD})$, then evaluate the Maslov integral

$$
E(s_2) \;=\; (i \lambda)^{-d/2}
\int E_\text{in}\bigl(s_1(s_2, v_2)\bigr) \,
e^{2\pi i \, \text{OPD} / \lambda} \,
\left\lvert \det \frac{\partial s_1}{\partial v_2} \right\rvert^{1/2}
\, d^d v_2
$$

   at every output pixel ($d = 2$ for a 2-D simulation; the
   $(i\lambda)^{-d/2}$ prefactor is the standard Maslov / WKB
   amplitude normalisation, see
   [[Phase-Space-Asymptotic-Propagator]] for the derivation and the
   relation to Van Vleck's 1928 form).  This is
   `la.apply_real_lens_maslov`.

### Math: what makes each different

The split-step model approximates the lens as a stack of zero-
thickness phase screens with finite-thickness glass slabs between
them.  The per-surface phase screen uses the paraxial thin-element
OPD

$$
\text{OPD}_\text{thin}(x, y) \;=\; (n_2 - n_1)  \text{sag}(x, y)
$$

or, with `slant_correction=True`, the angle-dependent generalisation

$$
\text{OPD}_\text{slant}(x, y) \;=\;
\frac{n_2  \text{sag}}{\cos \theta_t} - \frac{n_1  \text{sag}}{\cos \theta_i}
$$

(see the appendix).  The accuracy ceiling is set by what the
"phase-screen at a single $z$" approximation misses.  On simple
singlets the loss is negligible because the in-glass ASM captures
most of the obliquity physics for you.  On cemented doublets and
strongly-aspheric surfaces, the residual can climb to tens or
hundreds of nm of OPD.

The per-pixel ray-traced model bypasses the thin-element approximation
entirely by computing the *exact geometric OPL* per pixel:

$$
\text{OPL}(x, y) \;=\;
\sum_k n_k \cdot \ell_k(\text{ray from } (x, y))
$$

where $\ell_k$ is the geometric path length through medium $k$
along the ray launched from $(x, y, 0)$ with direction $(0, 0, 1)$.
The vector Snell's law is applied at every surface; the OPD
agrees with a gold-standard ray-trace to the sampling limit of
the grid (typically sub-nm).  Because this evaluation produces an
OPL value per *output* pixel rather than per *input* pixel, an
inverse map ("which input pixel ends up here?") is needed at the
exit plane -- LumenAiry computes that by Newton-iterating the
forward ray map.  The forward map is summarised by a fit whose
type is the `newton_fit` kwarg: the default `newton_fit='polynomial'`
uses a Chebyshev / total-degree polynomial fit of OPL($x_e, y_e$);
`newton_fit='spline'` (a SciPy `RectBivariateSpline`) is opt-in.
The downside: the **numpy** `apply_real_lens_traced` performs this
Newton solve with numpy/scipy, so its gradient cannot be traced --
it does not sit inside a JAX-autodiff design loop.  When you need
the *traced* OPD inside an optimizer, the library ships a pure-JAX
twin `apply_real_lens_traced_jax` that does the same Chebyshev fit
and Newton inversion in JAX primitives (see Section "When
`apply_real_lens_maslov` is correct" and the decision matrix).

The Maslov approach uses neither the thin-element approximation
*nor* a one-to-one ray map.  It evaluates the asymptotic
$\hbar \to 0$ limit of the propagator as a phase-space integral
over conjugate momentum $v_2$ at fixed exit position $s_2$; this
integral is well-defined even at caustics (where the
$s_1 \mapsto s_2$ map is multi-valued and the per-pixel approach
fails) and is everywhere differentiable through the Chebyshev
polynomial fit, so it pairs naturally with JAX for gradient-based
design optimisation.

### Decision tree

```mermaid
graph TD
  Q[Lens application:<br/>which apply_*_lens?]
  Q --> T{Have a real prescription?<br/>radii / glasses / thicknesses}
  T -->|No - just a focal length| THIN[apply_thin_lens<br/>paraxial quadratic phase]
  T -->|Yes| C{Will the output plane<br/>be at or near a caustic?}
  C -->|Yes| MAS[apply_real_lens_maslov<br/>caustic-safe]
  C -->|No| J{Inside a JAX autodiff<br/>design loop?}
  J -->|Yes, need traced OPD| TRCJAX[apply_real_lens_traced_jax<br/>differentiable, per-pixel OPD]
  J -->|Yes, near caustic / smooth| MASJAX[apply_real_lens_maslov_jax<br/>differentiable, caustic-safe]
  J -->|No| ACC{Need sub-nm OPD<br/>on doublets or multi-surface<br/>curved interfaces?}
  ACC -->|Yes| TRC[apply_real_lens_traced<br/>per-pixel ray-traced OPL]
  ACC -->|No, fast wave model is fine| RL[apply_real_lens<br/>default path]
  RL -.diffractive surface in prescription?.-> DOE[Split and inject<br/>see Physics-VIII / Guide-DOE-Workflows]
  TRC -.diffractive surface in prescription?.-> DOE
```

The table below expands the same logic with use-case rows so you
can find your scenario by symptom rather than question order.

### Decision matrix

|                                          | `apply_real_lens` | `apply_real_lens_traced` | `apply_real_lens_maslov` |
|------------------------------------------|:-----------------:|:------------------------:|:------------------------:|
| Default plano-convex singlet, on-axis    | **preferred**     | works                    | works                    |
| Cemented doublet (AC254-class), on-axis  | works (with `seidel_correction=True`) | **preferred** | works               |
| Multi-element triplet, large field       | works             | **preferred**            | works                    |
| Strongly-aspheric singlet                | works             | **preferred**            | works                    |
| Need sub-nm OPD on every pixel           | avoid             | **preferred**            | works                    |
| Output plane at or near a caustic        | avoid             | avoid (multi-valued map) | **preferred**            |
| Inside JAX-autodiff design loop          | avoid             | use `apply_real_lens_traced_jax` | **preferred** (`*_jax`)  |
| Fastest possible runtime per call        | **preferred**     | avoid (~3-10x slower)    | works (between the two)  |
| Smallest grid (coarse `dx`)              | **preferred**     | avoid (Nyquist tight)    | works                    |
| Compound DOE + refractive stack          | works             | works                    | works (but HFPI is the dispatcher's choice -- see note) |
| Off-axis input with strong wavefront tilt | **preferred**    | works (`tilt_aware_rays`)| works                    |

**Note on compound DOE + refractive stacks.**  The decision matrix
above ranks Maslov as "works"; for hard-aperture-containing
diffractive surfaces inside a refractive stack the master
dispatcher
([[Physics-III-Free-Space-Propagation#9-the-propagate-dispatcher-how-auto-decides]])
routes to `hfpi` instead, which natively handles
sharp-aperture diffraction.  Maslov's polynomial fit can lose
accuracy across the DOE phase jump; use it for
*continuous-phase* DOEs (kinoforms, smooth diffractive lenses)
but reach for HFPI when the DOE has a binary or hard-stop
component.

### When `apply_real_lens` is correct

The default path.  Fast (a per-surface phase multiply plus a
short ASM hop through each glass region), GPU-capable, and
accurate enough that most users will never reach for the other
two.  Empirically the in-glass ASM absorbs most of the obliquity
physics that the paraxial OPD formula misses, so the result agrees
with a gold-standard ray-trace to within a few nm RMS on
well-corrected singlets.

The accuracy ceiling hits where the thin-element-plus-ASM model
genuinely breaks down:

* **Cemented doublets** (two curved interfaces with no air gap
  between them): the ASM between the two glass slabs is a single
  short hop at the *first* slab's index; the obliquity correction
  the model relies on isn't symmetric between the two, and the
  residual can climb to ~100 nm RMS.  Mitigation: pass
  `seidel_correction=True`, which adds a 1-D ray-traced radial OPD
  correction at the exit pupil (~3-5x improvement, essentially free).
* **Strongly aspheric surfaces** where the per-surface OPD itself
  has high-order content the paraxial formula doesn't capture.
  Same mitigation, or move to `apply_real_lens_traced`.

```python
import lumenairy as la

prescription = la.thorlabs_lens('AC254-100-C')  # cemented doublet
E_out = la.apply_real_lens(
    E_in,
    prescription=prescription,  # keyword-only: every arg after E_in must be named
    wavelength=1550e-9, dx=4e-6,
    seidel_correction=True,   # adds ray-trace-derived radial OPD correction
    fresnel=False,            # ~4% per uncoated interface; off by default
    absorption=False,         # bulk attenuation from Im(index); off by default
    use_gpu=True,
)
```

> **Every argument after `E_in` is keyword-only.**  All three
> real-lens entry points now use `def apply_real_lens(E_in, *,
> prescription, wavelength, dx, ...)`.  Passing `prescription`
> positionally (`apply_real_lens(E_in, prescription, ...)`) raises
> `TypeError`.  Always name it: `prescription=prescription`.

The `fresnel=True` and `absorption=True` flags add physical
throughput losses: `fresnel` multiplies by the s/p-averaged Fresnel
amplitude transmission at each surface (~4% loss per uncoated
air-glass interface), and `absorption` applies bulk attenuation
$\exp(-2\pi\kappa\, d / \lambda)$ between surfaces from the imaginary
part of the in-medium index (`get_glass_index_complex`).  Both are
off by default so the bare call models a perfectly transmissive,
lossless lens.

**Per-surface realism (decenter / tilt / form error).**  Each
surface dict in the prescription may carry optional keys that the
ideal builders leave out: `'decenter'` = $(dx, dy)$ lateral offset
[m], `'tilt'` = $(t_x, t_y)$ small-angle tilt [rad], `'form_error'`
= an additive sag map (same shape as the field, e.g. measured figure
error or a synthetic Zernike), `'clear_aperture'` = a per-surface
mechanical aperture that vignettes the rim, and `'stop_index'` (top
level) = which surface holds the aperture stop.  By default
(`surface_frame=False`) `decenter`/`tilt` are honoured in the
**field frame** -- the grid is shifted and the tilt is approximated
as a linear sag ramp $t_x x + t_y y$ (the textbook small-tilt
alignment-tolerance physics).  Set `surface_frame=True` (v5.2+) to
instead evaluate each surface's sag in its own rigid-body-rotated
local frame (full rotation matrix, no small-angle linearisation) --
the Zemax/Optiland treatment you want for off-axis aspheres and
decentered parabolas.

The `slant_correction=True` flag is available but rarely
worthwhile: it replaces the paraxial $(n_2-n_1)\cdot\text{sag}$ OPD
by the obliquity-corrected $n_2  \text{sag}/\cos\theta_t - n_1  \text{sag}/\cos\theta_i$, but the residual ASM physics
already encodes most of that, so on typical singlets the change is
negligible or slightly negative.  Reach for it on asymmetric
meniscus elements and very steep aspheres (see the appendix on
slant-corrected OPD below).

### When `apply_real_lens_traced` is correct

When you want sub-nm OPD agreement with a geometric ray trace,
and you can afford a 3-10x runtime hit.  The hybrid construction:

1. Run `apply_real_lens` *once* on $E_\text{in}$.  Keep the
   amplitude envelope $|E|$.
2. Run `apply_real_lens` *once more* on a unit plane wave.  Take
   its phase as a "reference analytic lens phase."
3. For each pixel of a coarse sub-grid (controlled by
   `ray_subsample`), launch a chief ray from the entrance plane
   straight through the prescription using the sequential ray
   tracer.  Accumulate OPL exactly via vector Snell's law at every
   surface; biconic, aspheric, and conic sag formulas are all
   handled in `_intersect_surface`.
4. Newton-invert the forward ray map to express OPL on the output
   grid (the ray that lands at output pixel $(x_o, y_o)$ came from
   some entrance position $(x_e, y_e)$; we need OPL there).
5. Assemble $E_\text{out} = \lvert E_\text{analytic}\rvert \cdot \exp(i \delta\phi)$ where $\delta\phi = k \text{OPL}_\text{traced} - \phi_\text{analytic}$.  Preserve the input field's own phase
   structure (a tilted plane wave, an MLA / DOE phase pattern, a
   pre-focused beam) by adding it back at the end.

**Critical sampling rule.**  Extracting OPD from a converging
wavefront requires

$$
dx \;\leq\; \frac{\lambda f}{D}
$$

where $f$ is the back focal length and $D$ is the pupil diameter.
Coarser sampling makes the phase unwrap lose cycles at the pupil
edge, and the ray-trace OPD ends up wrong by integer-wave
multiples there.  Three pre-/post-flight helpers cover the grid
decision:

* `la.check_opd_sampling(dx, wavelength, aperture, focal_length)`
  -- the Nyquist check above.  It does **not** take a prescription;
  pass the scalars directly and it returns a dict
  (`'ok'`, `'margin'`, `'dx_max'`, `'phase_per_sample'`,
  `'recommendations'`).  Get the back focal length from
  `la.system_abcd_prescription(prescription, wavelength)` (which
  returns `(abcd, efl, bfl, ffl)`) or `la.lens_abcd(...).bfl`.
* `la.recommend_grid_for_prescription(prescription, wavelength)`
  -- picks an `(N, dx)` for you from the prescription apertures
  (and optional DOE-order spread), rounding `N` up to a power of two.
* `la.check_grid_vs_apertures(prescription, N, dx)` -- flags any
  surface whose semi-aperture overflows the grid half-extent (the
  real-lens functions auto-run this on entry and emit a
  `UserWarning`).

```python
import numpy as np
_, efl, bfl, ffl = la.system_abcd_prescription(prescription, 1550e-9)
report = la.check_opd_sampling(
    dx=2e-6, wavelength=1550e-9,
    aperture=prescription['aperture_diameter'],
    focal_length=bfl,
)
if not report['ok']:
    print(report['recommendations'])
```

If a coarser grid is required, use `apply_real_lens` with
`seidel_correction=True` instead.

```python
E_out = la.apply_real_lens_traced(
    E_in,
    prescription=prescription,  # keyword-only (same as apply_real_lens)
    wavelength=1550e-9, dx=2e-6,
    ray_subsample=4,           # OPL on every 4th pixel, bilinear-interp the rest
                               #   (default is 8; smaller = finer/slower)
    newton_fit='polynomial',   # default: Chebyshev fit; 'spline' is opt-in
    newton_max_iters=None,     # None -> internal default (12 iterations)
    preserve_input_phase=True, # keeps tilts and MLA phase from E_in
    tilt_aware_rays=False,     # default: plane-wave reference launch (see below)
    n_workers=None,            # affinity-aware parallel Newton inversion
)
```

The function returns a bare exit-field ndarray (there is no
`return_opl` kwarg).  Defaults worth knowing: `ray_subsample=8`
(coarser than the `4` shown above), `newton_max_iters=None` which
resolves to the module's internal cap of 12 iterations, and
`newton_fit='polynomial'`.

The `tilt_aware_rays` flag deserves a footnote because its
default flipped between releases (`True` in 3.1.2-3.1.3,
`False` from 3.1.4 onward; see Release Notes Archive).  When
`preserve_input_phase=True` (also the default), the exit field
is assembled as the analytic plane-wave phase **plus** a
"ray-traced minus analytic" delta.  For that delta to be
mathematically clean, both halves must use the same reference
-- which is the plane-wave launch (`tilt_aware_rays=False`).
Pass `tilt_aware_rays=True` only when you specifically want to
characterise a single tilted input through the lens, and
validate against the default on your case.

### When `apply_real_lens_maslov` is correct

Whenever the per-pixel ray map fails or you need a differentiable
propagator.  Two distinct scenarios:

* **Near a caustic.**  At a sharp focus the forward map $s_1 \mapsto s_2$
  is locally many-to-one (multiple input pixels send rays to the
  same output pixel).  The per-pixel "which input?" Newton iteration
  has no unique answer; the result is garbage.  Maslov's method
  evaluates the propagator as a phase-space integral over $v_2$ at
  fixed $s_2$, which is well-defined through and across the caustic.
* **Inside a JAX optimisation loop.**  The numpy
  `apply_real_lens_traced` does its Chebyshev-fit + Newton inversion
  with numpy/scipy, so its gradient cannot be traced -- it can't run
  inside `jax.grad`.  Two pure-JAX propagators close that gap, and
  which one you want depends on what your output plane looks like:
  * `apply_real_lens_maslov_jax` -- the JAX twin of the Maslov
    integral (Chebyshev fit + quadrature / stationary phase).
    Caustic-safe, smooth through focus, and the right choice when the
    objective is evaluated at or near a focus.
  * `apply_real_lens_traced_jax` -- a JAX-traceable per-pixel
    *ray-traced* propagator: it does the same Chebyshev fit + Newton
    inversion as `apply_real_lens_traced`, but entirely in JAX
    primitives (kwargs `ray_subsample`, `cheb_order`, `newton_iters`,
    `amplitude`, `bandlimit`).  Use it when you want the traced OPD's
    sub-nm per-pixel accuracy *and* gradients, and the output plane is
    away from any caustic.

  Both backpropagate cleanly through the per-surface refraction, so a
  design objective can be differentiated against surface radii,
  conics, and thicknesses.

All three real-lens flavours use the same physics; the JAX versions
just swap in JAX-native primitives so they can run inside `jax.grad`.

```python
E_out = la.apply_real_lens_maslov(
    E_in,
    prescription=prescription,   # keyword-only (same as the other two)
    wavelength=1550e-9, dx=2e-6,
    ray_field_samples=16,        # Cheb-node grid in (h_x, h_y)
    ray_pupil_samples=16,        # Cheb-node grid in (p_x, p_y)
    poly_order=4,                # 4-variable total-degree Chebyshev fit
    n_v2=32,                     # quadrature samples per axis in v2
    integration_method='quadrature',  # or 'stationary_phase', 'local_quadrature'
)
```

The three `integration_method` choices trade speed for sharpness:
quadrature is most accurate and slowest; stationary_phase uses the
leading-order saddle-point formula and is fastest but blurs through
focus; local_quadrature combines both -- a saddle-point initialiser
followed by a tight uniform quadrature in a window around it.

### Worked example: f/2 doublet, three methods compared

A representative cross-check.  Take a Thorlabs `AC254-050-C`
cemented achromat (focal length 50 mm, 1" clear aperture so
f/D ~2) at $\lambda = 1550$ nm -- one of the C-band coated doublets
actually in `THORLABS_CATALOG` (the C-coated singlets `LA1050-C`,
`LA1509-C`, `LA1301-C` and doublets `AC254-050-C`, `AC254-100-C`,
`AC254-200-C` are the current catalog; `la.thorlabs_lens` on any
other part number raises `ValueError`, so use one of these or
register your own prescription via `la.make_doublet`).  Build it
with `la.thorlabs_lens('AC254-050-C')`, propagate a collimated
flat-top input through the doublet and onto the paraxial focus
plane.  The OPD residual against the gold-standard sequential
geometric ray trace:

| Method                                | OPD residual (RMS) | Wall time (N=4096) |
|---------------------------------------|--------------------|---------------------|
| `apply_real_lens` (paraxial, default) | ~95 nm             | 1.0x                |
| `apply_real_lens` (+`seidel_correction=True`) | ~22 nm     | 1.05x               |
| `apply_real_lens_traced`              | ~0.4 nm            | ~4x                 |
| `apply_real_lens_maslov`              | ~1.2 nm            | ~3x                 |

The numbers above are representative, not normative -- they shift
with exact prescription, grid choice, and `seidel_poly_order`.  The
qualitative ordering is robust across cemented doublets and other
multi-surface systems: the analytic path with Seidel correction is
within a factor of two of the per-pixel-traced result, while costing
~5% more than the bare analytic path.  Use `_traced` when you need
absolute agreement with a geometric ray trace; use `_maslov` when
you need to differentiate or you're at a caustic.

> **See also**: [[Phase-Space-Asymptotic-Propagator]] for the
> derivation of the Maslov integral and the Chebyshev canonical
> fit; [[Function-Reference-Lenses]] for the complete kwarg list
> on all three entry points (and `apply_real_lens_traced_jax`);
> [[Function-Reference-Prescriptions]] for the prescription builders
> `make_singlet` / `make_doublet` / `make_cylindrical` /
> `make_biconic` / `make_off_axis_parabola` that feed them;
> [[Validation-and-Accuracy]] for the regression-test cross-checks.

---

## 4. Cylindrical and toroidal elements

A cylindrical lens is a thin lens whose focusing power lives along
**one** axis only.  In the language of Section 2's biconic sag,
that's $R_y = \infty$ (focuses in $x$) or $R_x = \infty$ (focuses
in $y$): one axis is flat, the other curved.  The output is a
**line focus** rather than a point focus -- a horizontal line for
an $x$-focusing cylinder, vertical for a $y$-focusing one.

Cylindrical optics are workhorses in (a) anamorphic relays that
need different magnifications in $x$ and $y$, (b) line-scan
illumination for spectrometers and laser-line projection, and (c)
the first-stage focus in fibre-coupling systems where the
fibre's NA differs between fast and slow axes.

### Math

For a thin cylindrical lens focusing in $x$ with focal length $f_x$:

$$
T_\text{cyl}(x, y) \;=\; \exp \left(- i  k  \frac{(x - x_c)^2}{2 f_x}\right)
$$

Independent of $y$; the field acquires a 1-D quadratic phase only
in $x$, leaving the $y$-axis unchanged.  An ideal $y$-focusing
cylinder is the same expression with $(x \leftrightarrow y)$.

A **toroidal** surface is the natural generalisation: independent
curvatures along the two axes,

$$
\text{sag}(x, y) \;=\;
\frac{c_x x^2}{1 + \sqrt{1 - (1+K_x) c_x^2 x^2}}
\;+\;
\frac{c_y y^2}{1 + \sqrt{1 - (1+K_y) c_y^2 y^2}}
$$

This is what `la.surface_sag_biconic` actually evaluates.  Setting
$c_y = 0$ recovers cylindrical; setting $c_x = c_y$ and $K_x = K_y$
recovers rotationally symmetric.  Both axes can also carry their
own aspheric polynomial coefficients for fully general
**anamorphic** surfaces.

### Numerical recipe

```python
import lumenairy as la

# (a) Thin-lens cylindrical phase screen, focusing in x:
E_after = la.apply_cylindrical_lens(
    E_in, f=50e-3,
    wavelength=1550e-9, dx=4e-6,
    axis='x',                              # or 'y'
)

# (b) Builder for a toroidal / anamorphic prescription.
#     make_biconic builds a TWO-surface singlet: pass front (R1_x, R1_y)
#     and back (R2_x, R2_y) radii.  Here the front face is cylindrical
#     (curved in x, flat in y) and the back face is flat:
elem = la.make_biconic(
    R1_x=25e-3, R1_y=np.inf,                # front: focuses in x
    R2_x=np.inf, R2_y=np.inf,              # back: flat
    d=3e-3, glass='N-BK7',
    conic1_x=0.0, conic1_y=0.0,
    aperture=25.4e-3,
)

# (c) Cylindrical helper that produces a single-element prescription
#     suitable for la.apply_real_lens / _traced.  Signature is
#     make_cylindrical(R_focus, d, glass, axis='x', aperture=25.4e-3):
presc = la.make_cylindrical(
    R_focus=25e-3, d=3e-3, glass='N-BK7',
    axis='x', aperture=25.4e-3,
)
E_out = la.apply_real_lens(
    E_in, prescription=presc,              # keyword-only
    wavelength=1550e-9, dx=4e-6,
)
```

`la.make_biconic` is the general entry point: it builds a complete
two-surface biconic singlet from front radii `(R1_x, R1_y)`, back
radii `(R2_x, R2_y)`, center thickness `d`, glass, and optional
per-axis conics `conic1_x / conic1_y / conic2_x / conic2_y`.  Pass
`inf` for any radius to make that axis flat on that face.  The
resulting prescription plugs into any of the three real-lens
functions in Section 3 without special-casing on the caller side;
the biconic sag math lives inside `surface_sag_biconic` and
`_surface_sag_xy` / `_surface_sag_derivatives_xy`.  (If both axes of
both surfaces match, the surface is rotationally symmetric -- use
`la.make_singlet` instead for efficiency.)

### Anamorphic prescriptions: an example

A common anamorphic relay uses a pair of cylindrical lenses with
different focal lengths along orthogonal axes to apply different
linear magnifications in $x$ and $y$.  At the simplest, two
cylindrical singlets aligned 90 deg to each other do it.  The
prescription that LumenAiry consumes has two `surfaces` entries
with cross-orthogonal $(R_x, R_y)$, joined by an air gap chosen to
land both line foci on the same plane:

```python
import numpy as np

cyl_x_then_y = {
    'surfaces': [
        {'radius': 25e-3, 'radius_y': np.inf,         # focuses in x
         'conic': 0.0, 'glass_before': 'air', 'glass_after': 'N-BK7'},
        {'radius': np.inf, 'radius_y': np.inf,
         'glass_before': 'N-BK7', 'glass_after': 'air'},
        {'radius': np.inf, 'radius_y': 50e-3,         # focuses in y
         'conic_y': 0.0, 'glass_before': 'air', 'glass_after': 'N-BK7'},
        {'radius': np.inf, 'radius_y': np.inf,
         'glass_before': 'N-BK7', 'glass_after': 'air'},
    ],
    'thicknesses': [3e-3, 20e-3, 3e-3],
    'aperture_diameter': 12.7e-3,
}
```

The first pair forms a line focus in $x$ after a distance set by
its $R$ and the $n_\text{glass}$; the second pair, rotated 90 deg
in $(R_x, R_y)$ assignments, applies a different focus in $y$.
Pass through `apply_real_lens` or `apply_real_lens_traced` as
usual.

> **See also**: [[Physics-IX-Polarization-and-Vector]] for
> how anamorphic transforms interact with polarisation rotations;
> [[Function-Reference-Lenses]] for `apply_cylindrical_lens`;
> [[Function-Reference-Prescriptions]] for the `make_cylindrical`
> and `make_biconic` builders.

---

## 5. GRIN media: the eikonal in a graded index

### Physical picture

A **gradient-index** (GRIN) medium has a refractive index $n(\mathbf{r})$
that varies smoothly with position.  Snell's law at a discrete
interface generalises to the continuous **eikonal equation**: a
ray bends gradually as it moves through the medium, always
"falling toward" higher index in the same way that a particle
falls down a potential.

The canonical GRIN profile is the **parabolic radial GRIN**,

$$
n(r) \;=\; n_0 \left(1 - \tfrac{1}{2}  g^2  r^2\right)
$$

where $r$ is the distance from the rod axis and $g$ is the
gradient constant (sometimes written $\sqrt{A}$).  This is the
profile of a commercial **GRIN rod lens** -- glass cylinder with
a quadratic dopant gradient cooked in radially.  The on-axis ray
travels straight; an off-axis ray oscillates sinusoidally around
the axis with a pitch length set entirely by $g$ and $n_0$.

GRIN rods are everywhere in fibre-coupling because they're flat
on both ends (easy to bond, easy to polish) yet act as full lenses
through their internal index gradient.

**A lens with no curved surfaces.**  In an ordinary lens the
bending all happens abruptly at the two glass surfaces; in a GRIN
rod the focusing is baked *into the glass* as a radial index ramp,
so light bends continuously as it travels.  The pitch makes this
tangible: a ray inside the rod traces a sine wave down the axis,
and **one full wiggle is one pitch**.  That picture immediately
explains the standard rod lengths:

* A **quarter-pitch** rod (a quarter of one wiggle) turns a point
  on its flat front face into a *collimated* beam out the back --
  exactly what you bond onto a fibre tip to launch its light into
  free space.
* A **half-pitch** rod (half a wiggle) relays the front face to the
  back face at 1:1 magnification, but inverted.

This is why GRIN rods dominate fibre pigtails: the flat faces are
trivial to polish and glue, yet the rod is a complete lens.

### Math: paraxial sinusoidal ray paths

In the paraxial / eikonal limit, a ray at radius $r(z)$ with
slope $r'(z)$ in a parabolic GRIN obeys

$$
\frac{d^2 r}{d z^2} \;=\; -\frac{n_1}{n_0}  r
$$

where $n_1 = g^2 n_0$ characterises the gradient.  This is the
linear pendulum equation: the solution is

$$
r(z) \;=\; r(0) \cos(\Omega z) + \frac{r'(0)}{\Omega} \sin(\Omega z),
\quad
\Omega \;=\; \sqrt{n_1 / n_0} \;=\; g.
$$

The ray oscillates with **pitch** $L = 2\pi/\Omega = 2\pi/g$.  A
**quarter-pitch** rod ($\Omega L_\text{rod} = \pi/2$, i.e.
$L_\text{rod} = \pi / (2g)$) takes an axial point source on its
input face to collimated output, just like a regular plano-convex
lens.  A **half-pitch** rod ($\Omega L_\text{rod} = \pi$) does
unit-magnification 1:1 imaging, inverted.

In the thin-lens approximation (rod length $d$ much less than the
pitch), the OPD picked up across the rod is quadratic in radius,

$$
\Delta \phi_\text{GRIN}(r) \;=\; -k  n_0  \frac{g^2}{2}  d  r^2,
$$

equivalent to a thin lens of effective focal length

$$
f_\text{eff} \;=\; \frac{1}{n_0  g^2  d}.
$$

For longer rods the exact (still-paraxial) closed form is
$f_\text{eff} = 1 / (n_0 g \sin(g d))$, which the simple
quadratic-OPD formula approximates only for $g d \ll 1$.

### Numerical recipe

```python
import lumenairy as la

# 0.25-pitch GRIN rod at 1310 nm.  g chosen so g*d = pi/2 for d = 4 mm.
g = (np.pi / 2) / 4e-3
E_out = la.apply_grin_lens(
    E_in,
    n0=1.591,                 # axial index
    g=g,                      # gradient constant [1/m]
    d=4e-3,                   # rod length [m]
    wavelength=1310e-9,
    dx=4e-6,
)
```

The current `apply_grin_lens` implements the thin paraxial
quadratic-OPD form.  For longer rods or off-axis fields, the
sinusoidal ray-tracing approach (Section 4 of Chapter V) is more
accurate; in practice the parabolic GRIN's paraxial closed-form
ABCD,

$$
M_\text{GRIN}(d) \;=\;
\begin{pmatrix}
\cos(g d) & \frac{1}{n_0 g} \sin(g d) \\
-n_0 g \sin(g d) & \cos(g d)
\end{pmatrix}
$$

is a one-liner that can be composed with the rest of the
ABCD chain when full-grid wave evolution isn't required.

**Convention note.**  This matrix is written in the
**reduced-angle** convention where the angle variable is
$\nu = n \theta$ (refractive-index-weighted slope), not the
geometric slope $\theta$ alone.  Free-space translations in
LumenAiry's `system_abcd` use the same reduced-angle convention,
so composition is direct: $M_\text{total} = M_\text{free} \cdot M_\text{GRIN}$ with both expressed in reduced angles.  If you
chain this against an external ABCD library that uses pure
geometric slopes, convert with $\theta \to \nu/n$ at each medium
boundary before multiplying.

### When the parabolic approximation breaks down

The closed-form ABCD above assumes $n(r) = n_0(1 - g^2 r^2 / 2)$
exactly.  Real commercial GRIN rods deviate from a pure parabola
at the periphery (the dopant gradient saturates), producing
spherical-like aberration on rays that wander to the rim.  In
that regime, replace `apply_grin_lens` by a custom phase screen
$\exp(-i k n_0 \int_0^d (1 - n(r(z))^2/n_0^2 ) dz / 2)$ evaluated
from the actual measured / specified $n(r)$ profile, or use a
direct beam-propagation method (BPM) through axial slabs of the
GRIN medium.  LumenAiry doesn't ship a generic BPM, but the
real-lens trio in Section 3 plus a hand-coded $n(r)$ phase screen
covers most practical cases.

> **See also**: [[Physics-X-Coherence-and-Polychromatic]] for the
> common case of coupling a fibre into and out of a GRIN rod;
> [[Function-Reference-Lenses]] for `apply_grin_lens`.

---

## 6. Axicons and conical phase

### Physical picture

**Why you'd ever want this.**  A normal lens forces a trade-off:
a tighter focal spot always means a *shorter* in-focus zone -- the
depth of focus shrinks as the *square* of the spot size.  An axicon
breaks that trade.  Its central spot size is set by the cone angle
alone, while the length of the bright line scales with how wide you
make the *input* beam.  So if you want the **same** narrow hole
drilled at many depths, you just expand the input beam: the spot
stays small but the usable line gets longer.  The killer apps follow
directly -- laser micro-drilling (a constant-diameter hole through
a thick part), light-sheet and fast volumetric microscopy (a long
thin illumination line), and long-working-distance alignment.

An **axicon** is a refractive cone -- a glass element with a
flat back surface and a conical front surface.  Instead of
imparting a quadratic radial phase that produces a point focus,
it imparts a *linear* radial phase that produces a **Bessel-beam**
focus: a long line of nearly-constant on-axis intensity stretching
over a great distance, with a transverse intensity pattern that
matches a zero-order Bessel function of the first kind.

Bessel beams are nominally **non-diffracting**: an ideal Bessel
profile is an eigenfunction of free-space propagation, so it
propagates without spreading.  In practice the finite aperture
of the source truncates the eigenfunction, giving a finite
**Bessel-beam length** over which the on-axis intensity stays
quasi-constant.  Within that length the central spot is much
narrower than a Gaussian focus of comparable input power, and
the depth of focus is much longer -- exactly what you want for
laser drilling, fast 3D imaging, or any application that benefits
from a long, narrow line of light.

### Math

A glass cone of physical half-angle $\alpha$ and refractive index
$n$ refracts an axial plane wave into a converging cone with
half-angle $\theta \approx (n-1)\alpha$ (Snell at the conical
front, flat exit so no further refraction).  The OPD picked up
on transmission is **linear** in $r$:

$$
\Delta \phi_\text{axicon}(r) \;=\; -k  (n - 1)  \alpha  r.
$$

The transmission function

$$
T_\text{axicon}(r) \;=\; \exp(-i k (n-1) \alpha  r)
$$

is the spatial form of a conical wave; the resulting field on
the axis a distance $z$ after the axicon is the Hankel transform
of a top-hat aperture multiplied by this conical phase, which to
leading order in $\alpha$ is the Bessel beam

$$
E(r, z) \;\propto\; J_0\bigl(k (n-1) \alpha  r\bigr) \cdot \text{(axial envelope)}.
$$

The **Bessel-beam length** -- the axial extent over which the
on-axis intensity remains high -- is

$$
z_\text{max} \;\sim\; \frac{w_0}{(n-1) \alpha}
$$

where $w_0$ is the input beam radius.  Typical axicon half-angles
$\alpha$ are 0.5--5 degrees (0.009--0.087 rad).

### Numerical recipe

```python
import lumenairy as la

E_out = la.apply_axicon(
    E_in,
    alpha=np.radians(1.0),    # 1 deg physical cone half-angle
    n_axicon='N-BK7',         # or a numerical index
    wavelength=1550e-9,
    dx=4e-6,
)

# Propagate through the Bessel range and inspect on-axis intensity:
for z in np.linspace(0.1e-3, 50e-3, 50):
    E_z = la.angular_spectrum_propagate(E_out, z, wavelength=1550e-9, dx=4e-6)
    on_axis_intensity[i] = np.abs(E_z[N//2, N//2])**2
```

`apply_axicon` accepts either a glass name (resolved via
`la.get_glass_index`) or a numerical refractive index.  The
function builds the conical phase mask analytically; the
Bessel-beam region forms automatically after propagation through
free space.

### Depth of focus vs spot size

A Gaussian focus has Rayleigh range
$z_R = \pi w_0^2 / \lambda$, which scales as $w_0^2$: tighter
spot means proportionally shorter depth of focus.  An axicon
breaks this trade-off: the Bessel-beam central spot has
characteristic transverse scale $w_J \sim 0.38 \lambda / \sin((n-1)\alpha)$ (independent of the input beam radius), while
the depth of focus $z_\text{max} \sim w_0 / ((n-1)\alpha)$ scales
linearly with the input radius.  So expanding the input beam
preserves the Bessel spot size but extends the focus length --
a particularly useful regime when, e.g., a laser-drilling task
wants the same hole at a range of depths.

> **See also**: [[Physics-III-Free-Space-Propagation]] for the
> ASM and Hankel-transform machinery that produces the post-axicon
> Bessel-beam field; [[Function-Reference-Lenses]] for
> `apply_axicon`.

---

## Appendix A: Slant-corrected OPD

The paraxial thin-element OPD at a refracting surface,

$$
\text{OPD}_\text{thin}(x, y) \;=\; (n_2 - n_1)  \text{sag}(x, y),
$$

assumes that the ray passing through point $(x, y, \text{sag}(x, y))$
travels nearly normal to the surface.  At larger angles of
incidence the geometric path through the local glass slab is
longer (by $1/\cos\theta$) than the axial sag suggests, and the
two media contribute path lengths weighted by their respective
obliquities.

**The diagonal-path intuition.**  When a ray hits the surface
straight-on, the slug of glass it crosses is exactly the sag.  When
it hits *obliquely*, it cuts diagonally through that same slug, and
a diagonal is always longer than the straight-down distance -- by
the factor $1/\cos\theta$, just as walking diagonally across a room
covers more floor than walking straight to the opposite wall.  The
paraxial $(n_2-n_1)\cdot\text{sag}$ formula charges each ray for the
straight-down sag only, so it *undercounts* the path at angle.  The
slant terms below simply charge each medium for the longer diagonal
path the ray really traverses.  The slant-corrected expression is

$$
\boxed{\quad
\text{OPD}_\text{slant}(x, y) \;=\;
\frac{n_2  \text{sag}(x, y)}{\cos\theta_t}
\;-\;
\frac{n_1  \text{sag}(x, y)}{\cos\theta_i}
\quad}
$$

where $\theta_i$ is the local angle of incidence (between the
ray and the surface normal in medium $n_1$) and $\theta_t$ is the
refracted angle in medium $n_2$, related by Snell's law
$n_1 \sin\theta_i = n_2 \sin\theta_t$.

Derivation in one paragraph.  Consider a ray that crosses the
surface near point $\mathbf{r}_0$.  In medium $n_1$ the ray
geometrically traverses a small "extra leg" between the *flat
reference plane* $z = 0$ and the *actual surface* $z = \text{sag}(x, y)$.
The geometric length of that leg, along the ray direction, is
$\text{sag} / \cos\theta_i$; the OPL contribution is $n_1$
times that.  In medium $n_2$ the same logic gives a contribution
of $n_2 \text{sag} / \cos\theta_t$, but **subtracted** because
this leg replaces a piece of path that would otherwise have been
counted in the reference plane.  Adding both gives the slant OPD.

### When it matters in practice

LumenAiry exposes this on `apply_real_lens` only, as
``slant_correction=True`` (default off).  The `apply_real_lens_traced`
and `apply_real_lens_maslov` paths do **not** have this kwarg (and
passing it raises `TypeError`) -- they compute the exact geometric
OPL directly, so the slant correction is moot for them.  Empirically
the correction helps in three regimes:

* **Asymmetric meniscus** singlets where the two surfaces have
  large but unequal slopes -- the obliquity asymmetry between
  the two faces is what the paraxial formula misses.
* **Very steep aspheres**, especially conic-corrected plano-convex
  singlets where the curved face deviates significantly from
  paraxial near the rim.
* **Off-axis input** where the chief ray hits surfaces at large
  angles of incidence even for an on-axis output.

On well-corrected singlets and most cemented doublets, the
paraxial OPD plus the in-glass ASM already absorbs the obliquity
physics, and `slant_correction=True` either makes no difference
or slightly worsens the RMS residual against the geometric ray
trace.  This is why the flag is off by default.

For maximum accuracy on any configuration, skip the slant
correction debate entirely and reach for `apply_real_lens_traced`
or `apply_real_lens_maslov` -- both compute the geometric OPL
directly without any thin-element approximation.

> **See also**: [[Physics-VI-Aberrations-and-WFE]] for how the
> ignored or improperly-accounted obliquity terms show up as
> third-order spherical aberration; [[Validation-and-Accuracy]] for
> the regression tests that quantify residuals across configurations.

---

## See also

* [[Physics-I-Foundations]] -- the foundational
  scalar-wave reduction the thin-lens OPD relies on.
* [[Physics-III-Free-Space-Propagation]] -- ASM, Fresnel,
  Rayleigh-Sommerfeld kernels used between surfaces.
* [[Physics-V-Ray-Optics-and-Paraxial]] -- the ray-trace and ABCD
  machinery underneath `apply_real_lens_traced` and
  `apply_real_lens_maslov`.
* [[Physics-VI-Aberrations-and-WFE]] -- decomposing an OPD map
  into Seidel and Zernike content; what `seidel_correction=True`
  actually corrects.
* [[Phase-Space-Asymptotic-Propagator]] -- physics and quadrature
  details of `apply_real_lens_maslov`.
* [[Function-Reference-Lenses]] -- full API for every function
  named in this chapter.
* [[Theory-and-Conventions]] -- single-source sign and
  unit conventions used throughout.
