# Physics VII - Phase-Space and Asymptotic Methods

This chapter pulls together the family of LumenAiry propagators
that share a common phase-space backbone: the Maslov method, the
Gaussian Beamlet Decomposition (GBD), Huygens-Fresnel Path
Integration (HFPI), the Multi-Huygens-Surface (MHS) pipeline, and
subaperture decomposition.  All five are answers to a single
question: *what do you do when the angular spectrum method (ASM)
or paraxial OPL fails?*  Each handles a different failure mode --
caustics, steep tilts, hard apertures, mixed propagation regimes,
or wide-field non-uniformity -- and the right tool depends on
which failure mode is biting your design.

Two big ideas organise the chapter.  First: *phase space* is the
natural arena.  A physical field $E(x, y; z)$ has a partner
representation $W(x, k_x; z)$ -- the Wigner distribution -- that
makes the geometric-vs-diffractive trade-off explicit.  Caustics,
which kill ray-traced OPL, are visible in $W$ as folds of a Lagrangian
manifold.  Second: *asymptotic methods* let you use that visibility
to glue ray theory and wave theory together at the seams.  The
Maslov method is the canonical example -- it borrows ray theory
where it works and falls back to a local Fourier patch where it
doesn't -- but GBD, HFPI, and MHS are all variants of the same
trick.

The chapter is built around the LumenAiry implementations of each
method.  It supersedes the older standalone wiki pages on
[Phase-Space Asymptotic Propagator](Phase-Space-Asymptotic-Propagator),
[Gaussian Beamlet Decomposition](Gaussian-Beamlet-Decomposition),
[Huygens-Fresnel Path Integration](Huygens-Fresnel-Path-Integration),
and [Multi-Huygens Surface and Patches](Multi-Huygens-Surface-and-Patches).
We'll point you to those pages for API minutiae but derive the
physics here in one consistent narrative.

## 1. The Wigner distribution and the optical phase space

To see why phase space matters, consider the simplest case where
ray and wave optics disagree: a Gaussian beam converging to a
waist.  Ray theory says rays converge to a point and diverge
again; wave theory says the beam reaches a finite-size waist

$$w_0 \sim \lambda / 2 \tan(\theta_{\max})$$

and the on-axis intensity drops smoothly through focus.  Both
pictures describe
the same field, but the ray view is missing the spatial extent
and the wave view is missing the directional content of each
position.

The Wigner distribution captures both at once.

Before any formulas, the one-sentence picture: **phase space is a
map on which every point answers two questions at once -- *where* is
the light ($x$) and *which way is it heading* ($k_x$).**  A flashlight
beam is a fuzzy blob on this map; a perfectly collimated laser is a
thin *horizontal* streak (all one direction, spread out across many
positions); a point source is a thin *vertical* streak (one place,
fanning out in every direction).  Propagation, lenses, and apertures
just slide, tilt, and clip these blobs around the map -- and the delta
functions and uncertainty bounds below are the precise statements of
that picture.

### Definition

For a complex field $E(x, y; z)$ at a fixed propagation distance,
the Wigner distribution along a single transverse axis (say $x$)
is

$$W(x, k_x; z) = \int E(x + \xi/2, y; z) E^\ast(x - \xi/2, y; z) e^{-i k_x \xi} d\xi.$$

The 2-D version takes a 2-D Wigner transform in both transverse
coordinates; we'll write it as $W(\mathbf x, \mathbf k\_\perp; z)$
when the full notation matters.  $W$ is real-valued (not
generally positive), and it has two satisfying marginals:

$$\int W(x, k_x; z) \frac{d k_x}{2 \pi} = |E(x, y; z)|^2,$$

$$\int W(x, k_x; z) dx = |\tilde E(k_x, y; z)|^2,$$

where $\tilde E$ is the spatial Fourier transform.  The intensity
$|E|^2$ is the marginal in real space; the angular-spectrum
intensity $|\tilde E|^2$ is the marginal in $k_x$.  So $W$ is a
joint position-angular-frequency density (with the negative-value
caveat) -- a *phase-space density* in exactly the sense of
classical mechanics.

### Geometric interpretation

A perfect plane wave $E(x) = e^{i k_0 x}$ has Wigner distribution
$W(x, k_x) = 2 \pi \delta(k_x - k_0)$ -- all power concentrated at
one angular frequency, uniform in space.  A point source at the
origin has $W(x, k_x) = \delta(x)$ -- all angular content,
localised in space.  A Gaussian beam has a 2-D Gaussian Wigner
distribution centred on its position and tilt, with the
$\sigma_x \sigma\_{k_x} = 1/2$ uncertainty bound on the eigenvalues
of its covariance matrix.

Geometric rays correspond to *delta functions in phase space*: a
ray at position $x_0$ heading in direction cosine $L$ corresponds
to a delta function at $(x, k_x) = (x_0, k L)$.  The geometric ray
bundle is a set of delta functions -- a Lagrangian submanifold of
phase space.  Wave optics smears each delta function out into a
Wigner blob whose width is set by Heisenberg.

### Propagation as shear

For free-space propagation by distance $z$, the wave evolves under
the parabolic equation and the Wigner distribution undergoes a
*linear shear*:

$$W(x, k_x; z) = W(x - z k_x / k, k_x; 0)$$

(working in the paraxial limit where $k_x \ll k$).  This is exactly
the same shear that geometric ray theory predicts: each ray at
position $x_0$ with angle $k_x / k$ ends up at
$x_0 + z (k_x / k)$.  The wave version says the *entire phase-space
distribution* shears together; intensity at the output plane is
the marginal of the sheared distribution.

This is the **deck-of-cards** picture: think of the Wigner blob as
a stack of horizontal angular layers.  Free space slides each layer
sideways by an amount proportional to its angle, exactly as you
shear a deck of cards by pushing the top sideways.  Faster-diverging
(steeper-angle) rays sit higher in the deck and slide further; a
lens does the *complementary* shear, leaning the deck over in angle
instead of position.  Operationally this matters because the shear
is *area-preserving*: the blob's footprint deforms but its
phase-space area never changes (this is Liouville's theorem, the
optical etendue).  So if a design is etendue-limited you can read it
straight off the map -- watch the blob's *area*, not its *shape*:
no sequence of lenses and gaps can shrink that area, only re-shape
it.

For a thin lens of focal length $f$, the Wigner distribution
undergoes a *shear* in $k$:

$$W_\mathrm{new}(x, k_x) = W_\mathrm{old}(x, k_x + k x / f).$$

The notation reads "to find the new distribution at $(x, k_x)$,
sample the old distribution at the position $(x, k_x + kx/f)$
that mapped *into* it under the lens shear."  Equivalently in
point-map form, a ray at height $x$ with angle $k_x/k$ becomes
a ray at height $x$ with angle $k_x/k - x/f$ — a converging
lens tilts the angular distribution by $-x/f$, sending the
ray toward the focus.  Both statements are the same geometric
rule applied to the entire distribution.

In general, *any quadratic-phase optical element* induces a
linear symplectic transformation on phase space.  The
composition of free-space propagation and lenses is a sequence of
shears in $x$ and $k$; the resulting symplectic transformation is
exactly the ABCD matrix of the system (treating phase space as
$(\mathbf{x}, \mathbf{k})$ vectors).

### Why phase space is useful

Three uses motivate the rest of the chapter:

* **Separating spatial from angular content.**  A field that has a
  very narrow Wigner spot at large $k_x$ is a strongly tilted beam.
  ASM resolves it badly if the tilt exceeds the sampling cone
  $|k_x| < \pi / dx$.  In phase space the failure is visible: the
  Wigner blob has moved outside the supported cone.  GBD handles
  this case by representing each blob with its own analytic
  beamlet, free of grid sampling.
* **Locating caustics.**  A caustic is where multiple branches of
  the Lagrangian submanifold (the geometric image of the source)
  project onto the same output point -- the ray-bundle has folded.
  In phase space the Lagrangian is still a smooth surface; only
  its projection onto $x$-space is singular.  Maslov's method
  evaluates the integral in a coordinate where the projection is
  smooth, then transforms back.
* **Multi-scale analysis.**  HFPI samples paths in phase space
  directly; MHS partitions a field into patches that each occupy
  a different region of phase space; subaperture decomposition
  does the same for spatially localised pieces of a wide field.

### Computing the Wigner distribution numerically

LumenAiry does not ship a dedicated Wigner-transform routine
(the 2-D version is memory-heavy: a 256x256 field produces a
4-D 256x256x256x256 distribution).  For diagnostic work,
1-D Wigner slices at $y = 0$ via FFT-of-products is
straightforward; for production work, the phase-space content is
encoded indirectly in the Chebyshev fits and beamlet bundles that
the propagators use internally.  See
`la.M2(E, dx, wavelength, dy=None)`, which returns the per-axis
ISO 11146 beam-quality factors as a tuple `(M2_x, M2_y)` -- the
phase-space second-moment figures on each transverse axis (both
$\ge 1$, with a perfect TEM₀₀ Gaussian giving exactly 1.0).
These are the diagonal second moments of the Wigner covariance,
with the phase-curvature (Wigner cross-term) correction folded in
so a single plane at any $z$ recovers the invariant $M^2$.

## 2. Caustics and where ray theory breaks

The most dramatic failure of ray theory is at a *caustic*: a
surface in image space where multiple ray-traced wavefronts pile
up.  You have already *seen* a caustic: it is the bright cusp of
light at the bottom of a coffee mug under a desk lamp, or the
dancing bright lines that ripple across the floor of a swimming
pool.  Those bright curves are places where a whole *family* of
rays piles onto one line, so geometric optics -- which divides
energy by the local ray spacing -- predicts infinite brightness
there.  At a caustic the geometric prediction of intensity diverges
($1/0$), the OPD becomes multi-valued, and any per-pixel ray-trace
formula breaks down.  In wave optics there is no such divergence:
the field is finite, smooth, and continuous through the focus.
The Maslov method (Section 3) is the formal device for getting
the wave answer in the right neighbourhood of a caustic.

### The Jacobian of the ray map

Pick a source point $\mathbf s_1 = (s\_{1x}, s\_{1y})$ on the object
plane.  As you sweep the input direction cosine $\mathbf v_1$ over
the entrance pupil, the system maps $(\mathbf s_1, \mathbf v_1)$ to
an output position $\mathbf s_2(\mathbf s_1, \mathbf v_1)$ on a
chosen image plane.  Hold $\mathbf s_1$ fixed: $\mathbf s_2$ is now
a function of $\mathbf v_1$ alone, and the map's Jacobian is

$$\mathbf J_s(\mathbf v_1) = \frac{\partial \mathbf s_2}{\partial \mathbf v_1}.$$

We call this the *spatial-projection* (caustic-detection) Jacobian
$\mathbf J_s$, to distinguish it from the *Maslov-coordinate*
Jacobian $\mathbf J_v = \partial \mathbf s_1 / \partial \mathbf v_2$
introduced in Section 3.  The two are reciprocal/transposed objects,
not the same matrix; crucially $\det \mathbf J_v \ne 0$ *exactly
where* $\det \mathbf J_s = 0$, which is what lets the Maslov integral
stay finite at the caustic.

When $\det \mathbf J_s \ne 0$, the local image is a unique mapping
from pupil to image -- each output point gets one ray.  Where
$\det \mathbf J_s = 0$, the map folds: multiple pupil rays focus on
one image point.  Physically, $\det \mathbf J_s \to 0$ is just the
statement that the ray map has folded so that many distinct input
rays land on the same output point -- the math behind the bright
coffee-cup cusp.  These are the caustic surfaces.  You hit them
whenever you propagate to or through a focus, an image plane, or any
sharp ray pile-up.

For a paraxial converging lens, $\det \mathbf J_s$ vanishes
*everywhere on the focal plane* -- the focal point is a *point
caustic* (sometimes called the *fold caustic of codimension 2*).
At slightly different defocus the caustic is a smooth surface
that the chief ray crosses transversally.  At a true paraxial
focus, the ray-traced OPL is multi-valued (rays from opposite
sides of the pupil arrive at the same image point with different
phases) and any algorithm that selects "the" OPL at each output
pixel either picks one branch (`apply_real_lens_traced`) or fails.

LumenAiry exposes a caustic-detection helper:

```python
diag = la.caustic_diagnostic(prescription, wavelength,
                              chief_ray=(0, 0, 0, 0))
print(f"Caustic z values: {diag.caustic_z}")
print(f"Maslov index:    {diag.maslov_index}")
```

This traces a small ray fan along the chief ray, evaluates
$\det \mathbf J_s$ at sample planes, and records sign flips.  The
*Maslov index* is the total number of sign flips -- it counts how
many times $\det \mathbf J_s$ has changed sign along the chief ray,
which (Section 3) maps to a fixed phase advance of $-\pi/2$ per
crossing.

The returned `CausticDiagnostic` dataclass carries more than the
two fields printed above, and they directly support the line-cut /
through-focus diagnostic workflow this chapter advocates:

* `diag.z_samples` and `diag.det_J` -- the *raw* determinant
  $\det \mathbf J_s$ at each sample plane (not just its sign), so you
  can plot `det_J` vs `z_samples` and watch the fold orientation
  flip through every caustic.
* `diag.surface_z` -- the $z$ of each refractive surface, for
  annotating that plot.
* `diag.chief_ray_height` -- the chief-ray transverse height at each
  sample; height $\to 0$ marks the *on-axis* crossings, so a crossing
  at non-zero height separates an astigmatic (off-axis) focus from
  the on-axis one.

### Where ASM still works

The angular spectrum method does *not* break at caustics, because
it never computes $1/\det \mathbf J_s$.  ASM is a Fourier-domain
operation:

$$E(x, y; z) = \mathcal F^{-1} \big[ \tilde E(k_x, k_y; 0) e^{i \sqrt{k^2 - k_x^2 - k_y^2} z} \big]$$

with $\tilde E$ the spatial Fourier transform of the input.  This
is *exact* for free-space propagation in any geometry; there is no
saddle-point approximation, no ray-density factor.  ASM happily
produces the finite focal-spot intensity at the caustic.

ASM's failure modes are different: angular bandwidth
($|k_x|, |k_y| < \pi / dx$) and grid aliasing for steep tilts or
fields larger than the simulation window.  These are the regimes
where GBD (Section 4) wins.

### Where ray-traced OPL breaks

`apply_real_lens_traced` evaluates the per-pixel chief-relative
OPL by Newton-inverting the entrance-to-exit ray map.  Its
prescription, wavelength, and dx are *keyword-only* (every argument
after `E_in`), and it returns a single bare field array -- there is
no `opl_map` second return and no `return_opl` flag:

```python
E_out = la.apply_real_lens_traced(
    E_in, prescription=prescription, wavelength=wavelength, dx=dx)
```

At each output pixel, Newton iterates to find the input pupil
coordinate whose ray lands there, then uses that ray's OPL as the
exit-plane phase.  This works when the map is one-to-one -- which
fails inside a fold caustic, where multiple input rays focus on the
same output pixel.  Newton's iteration picks one branch (and
silently misses the others), leaving the corresponding pupil regions
blank.

The qualitative picture: imagine a 1-D ray fan converging from the
left, crossing through a focus, and diverging to the right.  Each
output pixel beyond the focus is reached by *two* rays (one from
above-axis, one from below-axis).  Their phase difference is the
diffractive interference pattern of an Airy disk's first ring.
Newton-inversion drops one of the two rays and so misses the
interference; the resulting field is a smooth single-valued envelope
that does not match the true wave answer near the focal volume.
(The library no longer surfaces a per-pixel OPL map from this
function -- precisely because near a fold that map is multi-valued
and a single-branch OPL is the wrong object.)

The cure is *not* to fix the Newton inverter -- the wave field is
genuinely a sum over two branches, and per-pixel OPL is not the
right object to compute.  The right object is the *Maslov integral*
defined once in Section 3 (Eq. "Maslov integral"), in which the
integration runs over the exit direction cosine $\mathbf v_2$ and
the Jacobian is the Maslov-coordinate
$\det \mathbf J_v = \det(\partial \mathbf s_1/\partial \mathbf v_2)$; that integrand is
smooth through the caustic.  See the next section for the change of
variables that makes this so.

## 3. The Maslov integral: stitching local Fourier patches across caustics

The Maslov method is the formal answer to the caustic problem.
It rewrites the diffraction integral over a coordinate that
remains smooth at the caustic and uses local Fourier patches to
glue solutions across the fold.  In LumenAiry this is exposed
through `apply_real_lens_maslov` (NumPy) and its JAX twin
`apply_real_lens_maslov_jax` for autodiff design.

The intuition for *why changing coordinates helps* is the
**folded-sheet-of-paper** picture.  Photograph a folded sheet of
paper edge-on and the fold looks like a sharp crease -- a
singularity.  Tilt the camera 90 degrees and the very same fold is a
smooth, gently curving line.  Nothing about the paper changed; only
your *projection* of it did.  Maslov does exactly this.  The
Lagrangian surface (the geometric image of the source) is perfectly
smooth in the full *(position, angle)* phase space; it only *looks*
singular when you project it onto position alone -- that projection
is the caustic.  Project instead onto exit-*angle* $\mathbf v_2$ and
the integral is finite again.

**When to reach for Maslov:** use it whenever you must propagate
*through* a focal region or caustic and you need the diffraction
structure there -- the Airy rings, the through-focus Strehl, the
interference between the two ray branches -- the very structure that
a per-pixel ray-traced OPL (`apply_real_lens_traced`) silently drops
one branch of.  It is also the *differentiable* caustic-safe path
(`apply_real_lens_maslov_jax`) for autodiff design optimisation.

**Phase convention (fixed once for this chapter).** We measure the
phase $\Phi$ in *waves* (cycles), so the propagator phasor is
$e^{2\pi i \Phi}$ with

$$\Phi \equiv \frac{\mathrm{OPL}}{\lambda} \quad\text{[waves]},$$

i.e. $\Phi$ is the optical path length divided by the wavelength.
This matches what the library reports
(`CanonicalPolyFit.res_phi_rms_waves` is in waves).  The equivalent
metres-valued form $e^{ik \mathrm{OPL}}$ (used in the Appendix) is
the same phasor since $2\pi\Phi = k \mathrm{OPL}$ with
$k = 2\pi/\lambda$.

### Semiclassical justification

Wave-optical propagation through a lens system is, formally, a
Feynman-style path integral.  In the semiclassical limit
$\lambda \to 0$, the integral is dominated by stationary-phase
contributions -- paths along which $\delta \Phi = 0$.  For most
output positions $\mathbf s_2$, there is one such path: the chief
ray landing on that pixel.  The stationary-phase approximation
gives

$$E(\mathbf s_2) \approx \frac{2 \pi}{k} \frac{1}{\sqrt{|\det \mathbf J_s|}} E_{\rm in}(\mathbf s_1^{\ast}) e^{2 \pi i \Phi^{\ast} + i m \pi/2 + i \pi/4}$$

with $\mathbf s_1^{\ast}, \Phi^{\ast}$ evaluated at the stationary
path (here $\Phi^{\ast} = \mathrm{OPL}^{\ast}/\lambda$, so
$2\pi\Phi^{\ast} = k \mathrm{OPL}^{\ast}$), and $m$ the *Maslov index*
(number of caustic crossings between source and image, each
contributing $-\pi/2$ in phase).

This is the geometric-optics formula, and the $1/\sqrt{|\det \mathbf J_s|}$
factor is the obvious blow-up at the spatial-projection caustic
$\det \mathbf J_s = 0$.  It is *not* what you compute near a caustic.

### The fix: change coordinates

Maslov's insight (1965, see Maslov 1972 for the canonical exposition):
near a caustic, the Lagrangian submanifold

$$L = \lbrace(\mathbf s_2, \mathbf v_2) : \mathbf s_2 = \mathbf s_2(\mathbf s_1, \mathbf v_1)\rbrace$$

is still a smooth surface; only its projection onto
$\mathbf s_2$-space is singular.  Change coordinates: project onto $\mathbf v_2$ instead --
the camera-tilt move from the folded-paper picture above.  In the
new coordinate the integral is the **Maslov integral** referenced
throughout this chapter:

$$\boxed{ E(\mathbf s_2) = \int E_{\rm in}(\mathbf s_1(\mathbf s_2, \mathbf v_2)) e^{2 \pi i \Phi(\mathbf s_2, \mathbf v_2)} |\det \mathbf J_v(\mathbf v_2)| d^2 \mathbf v_2 }$$

where now $\Phi$ (in waves) and $\mathbf s_1$ are both functions of
$\mathbf s_2$ and $\mathbf v_2$.  The Maslov-coordinate Jacobian
$\mathbf J_v = \partial \mathbf s_1 / \partial \mathbf v_2$ is
generically non-zero on the Lagrangian -- it is zero *exactly where*
the spatial-projection Jacobian $\det \mathbf J_s = 0$, i.e. exactly
where projection to $\mathbf s_2$-space is singular -- so the
integrand is smooth everywhere on the integration domain.  The
integral is well-defined at the caustic; the geometric-optics blow-up
of $1/\sqrt{|\det \mathbf J_s|}$ has been absorbed into a finite
integral over $|\det \mathbf J_v|$.  This boxed equation is the one
the rest of the chapter refers back to; it is *not* re-typeset with
drifting notation below.

### The Maslov phase

The Maslov index $m$ enters as a *constant phase shift* (per
caustic crossing) that the integral picks up because the
coordinate-change Jacobian has a definite sign sequence as you
traverse the caustic.  For a system with $m$ caustic crossings
between source and image,

$$E_{\rm geom}(\mathbf s_2) \to E_{\rm wave}(\mathbf s_2) = \cdots \times e^{-i m \pi/2}.$$

In the LumenAiry implementation the Maslov phase is computed
once via `caustic_diagnostic` and applied as a global phase
factor to the output; the per-pixel evaluation of the integral
does not need to track it pixel-by-pixel.

### Chebyshev tensor-product fit of the canonical map

The integrand above involves two functions of four variables
each:

* $\Phi(\mathbf s_2, \mathbf v_2) = \mathrm{OPL}/\lambda$ -- the OPL
  (in waves) from a source-plane point to the image plane,
  parameterised by output position and exit-pupil direction cosine.
* $\mathbf s_1(\mathbf s_2, \mathbf v_2)$ -- the back-map telling
  you which source-plane point reaches $\mathbf s_2$ when the exit
  direction is $\mathbf v_2$.

Both are smooth (no singularities on the integration domain) and
both depend in a complicated way on the prescription.  Instead of
recomputing them for every output pixel, LumenAiry builds a
*Chebyshev tensor-product polynomial fit* once per prescription
and re-evaluates on a coarse grid.

The fit is built by:

1. Trace a 4-D grid of rays on Chebyshev nodes in
   $(s\_{1x}, s\_{1y}, v\_{1x}, v\_{1y})$ through the prescription.
2. Record the per-ray $(s\_{2x}, s\_{2y}, v\_{2x}, v\_{2y}, \Phi)$ at
   the exit plane.
3. Normalise the observed $\mathbf s_2$ and $\mathbf v_2$ ranges
   to $[-1, 1]^4$.
4. Fit $\Phi(\mathbf s_2, \mathbf v_2)$ and
   $\mathbf s_1(\mathbf s_2, \mathbf v_2)$ as 4-variable Chebyshev
   tensor-product polynomials of total-degree $\le 6$.

In LumenAiry:

```python
fit = la.fit_canonical_polynomials(
    prescription, wavelength=1.31e-6,
    source_box_half=50e-6,    # m
    pupil_box_half=0.05,       # direction cosine
    n_field=8, n_pupil=8,
    poly_order=6,
)
print(f"Phi residual RMS: {fit.res_phi_rms_waves:.2e} waves")
print(f"s1 residual RMS:  {fit.res_s1_rms_m * 1e6:.2e} um")
```

The fit is a `CanonicalPolyFit` dataclass carrying coefficient
arrays, multi-indices, normalisation parameters, and residual
statistics.  Typical residuals are sub-microwave for a
well-conditioned refractive design.

### The Maslov integral and its evaluation

Once the fit is in hand, the **Maslov integral** (the boxed equation
in *The fix: change coordinates* above, same convention -- $\Phi$ in
waves, Jacobian $\mathbf J_v = \partial \mathbf s_1/\partial \mathbf v_2$) is quadratured on a uniform $\mathbf v_2$ grid
(Tukey-windowed for clean edges, default $n\_{v_2} = 32$ per axis).
At each output pixel:

1. Evaluate $\mathbf s_1$ and $\Phi$ on the $\mathbf v_2$ grid using
   the polynomial fit.
2. Evaluate the Jacobian $\det \mathbf J_v = \det (\partial \mathbf s_1 / \partial \mathbf v_2)$ from the analytic derivatives of the same fit.
3. Bilinearly interpolate $E\_{\rm in}$ at the $\mathbf s_1$ samples.
4. Sum the integrand with Tukey weighting.

This is implemented in `apply_real_lens_maslov` (note that
`prescription`, `wavelength`, and `dx` are keyword-only):

```python
E_out = la.apply_real_lens_maslov(
    E_in, prescription=singlet, wavelength=wavelength, dx=dx,
    ray_field_samples=16,    # source-plane Chebyshev grid
    ray_pupil_samples=16,    # pupil Chebyshev grid
    poly_order=4,            # fit total-degree
    n_v2=32,                  # v2 quadrature grid
    integration_method='quadrature',
)
```

The integrand is finite and smooth even at caustics, so the result
is well-defined through the focus.  No special treatment is
needed at the geometric focal point -- the integral handles it.

### JAX twin: differentiable Maslov

The same algorithm, written against JAX primitives, is
`apply_real_lens_maslov_jax`:

```python
import jax, jax.numpy as jnp
import lumenairy as la
# (apply_real_lens_maslov_jax is exposed at top level as
#  la.apply_real_lens_maslov_jax -- it is NOT re-exported from
#  lumenairy.elements; import it from `la` or from
#  lumenairy.elements._lens_jax.)

# Wrap as a JAX-traced function of, say, the back-curvature R2
def loss_fn(R2):
    presc_local = dict(prescription)
    surfs = list(prescription['surfaces'])
    surfs[1] = dict(surfs[1], radius=R2)
    presc_local['surfaces'] = surfs
    E_out = la.apply_real_lens_maslov_jax(
        E_in, prescription=presc_local, wavelength=wavelength, dx=dx)
    return -float(jnp.abs(E_out[N//2, N//2]) ** 2)  # neg peak intensity

dL_dR2 = jax.grad(loss_fn)(R2_init)
```

Why differentiable?  Because the entire pipeline is built out of
Chebyshev polynomial evaluation, finite quadrature, and bilinear
interpolation -- *no Newton inversion*, no `argmax`, no branching
on caustic crossings.  The output is a smooth function of the
prescription parameters (to within the polynomial-fit accuracy),
so JAX's automatic differentiation flows through it cleanly.  This
is the foundation for caustic-safe design optimisation through
diffraction-limited focal regions.

### Worked example: Maslov recovers an on-axis caustic where ASM aliases

Consider a fast singlet ($f = 25$ mm, aperture 10 mm, f/2.5) used
at infinite conjugate.  Place a $\lambda = 1.31~\mu\mathrm{m}$ plane wave on
its entrance pupil and propagate to the geometric focal plane.

> **Foot-gun callout -- `make_singlet` conjugate / thickness
> convention.**  `make_singlet(R1, R2, d, glass, aperture=...)`
> returns a prescription dict whose `'thicknesses'` list holds
> *only the lens centre thicknesses* (a singlet has
> `'thicknesses': [d]`, length 1 -- index 0 **is** the glass
> centre thickness, **not** a front airspace).  There is no
> front-airspace slot to zero out.  The object/source conjugate is
> instead set at *propagator call time*: pass
> `collimated_input=True` to `apply_real_lens_maslov` for a
> plane-wave (infinite-conjugate) input, or supply an
> `object_distance=` to `fit_canonical_polynomials` for a finite
> conjugate.  This convention is reused implicitly by every
> prescription-level propagator below, so it is worth pinning once.

```python
import numpy as np, lumenairy as la

# 5 mm x 5 mm input plane, 256x256 grid
N, dx = 256, 19.5e-6
wavelength = 1.31e-6

x = (np.arange(N) - N/2) * dx
X, Y = np.meshgrid(x, x)
E_in = np.exp(-(X**2 + Y**2) / (4e-3)**2).astype(complex)  # 4 mm beam

singlet = la.make_singlet(R1=15e-3, R2=np.inf, d=4e-3,
                            glass='N-BK7', aperture=10e-3)
# `singlet['thicknesses']` == [4e-3]: index 0 is the GLASS centre
# thickness, not a front airspace.  The collimated (infinite-
# conjugate) input is declared at call time via collimated_input=True
# (Maslov) below -- there is no thicknesses[0] airspace to set.

# Path 1: prescription-level diffraction reference (Van-Vleck HF;
# method='direct' quadratures the same Chebyshev fit Maslov uses,
# giving the ground-truth wave field through the prescription).
E_ref = la.propagate_huygens_fresnel_through_prescription(
    E_in, dx, singlet, wavelength=wavelength, method='direct')
peak_ref = np.abs(E_ref).max() ** 2

# Path 2: ray-traced OPL  (apply_real_lens_traced - per-pixel OPL;
# every arg after E_in is keyword-only; returns a bare ndarray)
E_traced = la.apply_real_lens_traced(
    E_in, prescription=singlet, wavelength=wavelength, dx=dx)
peak_traced = np.abs(E_traced).max() ** 2

# Path 3: Maslov integral  (apply_real_lens_maslov; keyword-only)
E_maslov = la.apply_real_lens_maslov(
    E_in, prescription=singlet, wavelength=wavelength, dx=dx,
    collimated_input=True)
peak_maslov = np.abs(E_maslov).max() ** 2

print(f"HF-direct ref peak: {peak_ref:.3e}")
print(f"Traced peak:        {peak_traced:.3e}")
print(f"Maslov peak:        {peak_maslov:.3e}")
```

Typical numerical observations at this grid:

* The HF-direct reference (Path 1) is the ground-truth wave field:
  it quadratures the same Van-Vleck-corrected diffraction integral
  Maslov is approximating, so it captures the full focal-spot
  diffraction structure.  Maslov should agree with it to within the
  polynomial-fit accuracy.  (For contrast, run a plain ASM
  `la.propagate_through_system(E_in, [<lens element dict>], wavelength,
  dx)` at this $dx = 19.5~\mu\mathrm{m}$ and you will see it *under-sample*
  the f/2.5 focusing cone -- the highest spatial frequency in the
  focusing wavefront exceeds $\pi / dx$, the back-FFT aliases part
  of the focal energy outside the spot, and the peak reports
  2-5 $\times$ low.  Note that `propagate_through_system` takes an
  *elements list* and `dx` in that order, and returns
  `(E_out, intermediates)` -- it is not a prescription-dict call.)
* `apply_real_lens_traced` runs Newton iteration per output pixel.
  Inside the geometric focal volume the entrance-to-exit map folds:
  Newton picks one branch (the on-axis ray) and ignores the others.
  The result has a smooth single-valued envelope at focus that
  *misses the diffraction structure* (Airy rings) entirely.
* `apply_real_lens_maslov` evaluates the integral correctly: it
  captures the Airy core, the first dark ring, and the diffraction
  Strehl that a well-sampled ASM would predict.  Refine the
  comparison ASM grid to $dx = 5~\mu\mathrm{m}$ and it converges onto the
  Maslov / HF-direct answer.

This is the textbook example.  In practice the cleanest validation
is to look at *line cuts through the focal plane* and check that
the Maslov line cut shows the correct diffraction structure
(Airy zeros at $r = 1.22 \lambda f / D$, $r = 2.23 \lambda f / D$, ...)
where an undersampled ASM either misses them entirely or aliases
them onto an off-axis position.

### Standalone: the fast closed-form sibling `propagate_modal_asymptotic`

`apply_real_lens_maslov` runs the full $\mathbf v_2$-quadrature.
When you only need the *leading-order* closed form -- the same
Wick-moment / LG-tensor evaluation that powers `LGAberrationMerit`
and the `method='asymptotic'` HF path -- call
`propagate_modal_asymptotic` directly on a `CanonicalPolyFit`.  It
is $\sim 10^3$ $10^4\times$ faster per output evaluation than the
quadrature, which is why it is the design-loop primitive:

```python
fit = la.fit_canonical_polynomials(
    singlet, wavelength=wavelength,
    source_box_half=50e-6, pupil_box_half=0.05,
    n_field=8, n_pupil=8, poly_order=6)

# Output grid (focal-plane samples, here a single on-axis beam)
xo = (np.arange(N) - N / 2) * dx
S2X, S2Y = np.meshgrid(xo, xo, indexing='xy')

E_lg = la.propagate_modal_asymptotic(
    fit,
    source_point=(0.0, 0.0),     # on-axis source
    w_s=50e-6, w_p=0.05,         # source / pupil waists
    s2_grid_x=S2X, s2_grid_y=S2Y)
```

With its default `source_amplitudes=None` / `pupil_amplitudes=None`
the source is a single $\mathrm{LG}\_{0,0}$ Gaussian and the pupil a matched
soft aperture -- the on-axis diffraction-limited beam.  Supply
`source_amplitudes={(p, ell): amp}` to inject named-aberration LG
content.  `s2_grid_x` / `s2_grid_y` are keyword-only and required.

### When NOT to use Maslov

The Maslov integral assumes the Chebyshev fit converges to the
true $\Phi$ and $\mathbf s_1$ within the polynomial order chosen.
For:

* **Heavily aberrated prescriptions** (more than ~5 waves of
  spherical at the pupil edge), `poly_order = 4` is insufficient;
  increase to 6 or 8.  Watch `fit.res_phi_rms_waves`.
* **Multi-stop / vignetted systems**, the fit needs to be built
  per pupil region.  Subaperture decomposition (Section 7) is the
  right tool.
* **Diffractive elements**, the linear-phase-extraction step
  (paper 1 Section 5) handles the multi-hundred-wave linear ramps
  per order; pass `surface_diffraction={surface_idx: (m_x, m_y, Lambda_x, Lambda_y)}`
  to pin the fit to one diffraction order.

The complementary methods (GBD, HFPI, MHS) cover the regimes
where Maslov itself is the wrong primitive.

## 4. Gaussian Beamlet Decomposition (GBD)

GBD is the deterministic phase-space alternative to Maslov.  Where
Maslov fits a smooth polynomial surface to the OPL and integrates
over a single 2-D quadrature, GBD decomposes the *input field*
into a finite set of Gaussian beamlets, propagates each beamlet
analytically through the system, and sums them at the output.

### Why a Gaussian basis

The physical reason Gaussians are special: **a Gaussian beam is the
one shape that passes through lenses and free space unchanged** -- it
stays Gaussian, just re-scaled in width and re-curved in wavefront.
So instead of grinding a complicated wavefront through the optics as
a whole, you chop it into many little Gaussian "flashlights",
slide each one through with a simple $2\times2$ ABCD recipe (no FFT,
no grid sampling), and add them back up at the end.  And because
each flashlet carries *its own direction*, a steeply tilted beamlet
is no harder to push through than an on-axis one -- which is exactly
why GBD beats ASM the moment beams tilt past the grid's angular
limit.  Made precise, a Gaussian beam has three properties that make
it the optimal basis for propagating through smooth refractive
systems:

* It is a *complete* basis in the sense that any finite-energy
  field can be expanded in Gaussians at a chosen plane.
* Each beamlet propagates through a paraxial element by an *exact
  ABCD transformation* on its complex beam parameter $q$ (no
  approximation, no quadrature, no FFT).
* Steeply-tilted Gaussians remain Gaussians under propagation --
  ASM's angular bandwidth limit does not apply.

This makes GBD ideal for *steep-NA systems* where ASM aliases the
high-spatial-frequency content and Maslov would need a very-high-
order polynomial fit.

### The decomposition

Place a Gaussian beamlet at every pixel (or every $N$-th pixel) of
the input grid, with on-axis amplitude equal to the input field
value at that pixel and waist set to $w_0 =$ (waist_factor) $\times dx$.
Each beamlet has:

* A base position $\mathbf r_i = (x_i, y_i, z\_{\rm in})$.
* A base direction $\hat{\mathbf k}\_i$ -- typically $+\hat z$ for
  an on-axis input.
* A complex beam parameter $Q_i = 1/q_i$ with $q_i = -i z\_{R, i}$,
  $z_R = \pi w_0^2 / \lambda$ (the Rayleigh range).
* A complex on-axis amplitude $A_i$ proportional to
  $E\_{\rm in}(\mathbf r_i)$ times the pixel area divided by the
  beamlet's transverse normalisation.

In LumenAiry, this is

```python
bundle = la.decompose_field_to_beamlets(
    E_in, dx, wavelength=1.31e-6,
    waist_factor=1.0,          # beamlet 1/e^2 width = factor * dx
    sample_step=1,             # one beamlet per pixel
)
```

The resulting `BeamletBundle` carries `positions`, `directions`,
`Q`, `amplitude`, and `waist0` arrays.

### Beamlet propagation: ABCD

A Gaussian beamlet's evolution through any paraxial element is
captured exactly by its ABCD matrix.  For free space of distance
$z$:

$$\mathbf{ABCD} = \begin{pmatrix} 1 & z \\ 0 & 1 \end{pmatrix}$$

and the complex beam parameter transforms as

$$q_{\rm new} = \frac{A q + B}{C q + D} = q + z.$$

For a thin lens of focal length $f$:

$$\mathbf{ABCD} = \begin{pmatrix} 1 & 0 \\ -1/f & 1 \end{pmatrix},$$

$$q_{\rm new} = \frac{q}{-q/f + 1}, \quad \frac{1}{q_{\rm new}} = \frac{1}{q} - \frac{1}{f}.$$

The base ray also transforms (its angle picks up the
$-\mathbf r / f$ piece) and the on-axis amplitude picks up the
quadratic-phase piece $e^{-i k r^2 / 2 f}$.  In LumenAiry,

```python
# Free-space hop: the distance kwarg is named `z_distance`
# (NOT `z`); an optional `n_medium=1.0` follows.
bundle = la.propagate_beamlets_freespace(bundle, z_distance=100e-3,
                                           wavelength=wavelength)
bundle = la.apply_thin_lens_to_beamlets(bundle, focal_length=50e-3,
                                          wavelength=wavelength)
bundle = la.propagate_beamlets_freespace(bundle, z_distance=50e-3,
                                           wavelength=wavelength)
```

For an arbitrary prescription, `apply_abcd_to_beamlets` takes the
**four separate scalar matrix elements** `A, B, C, D` (not a packed
$2\times2$ array) followed by `wavelength`.  Get the system matrix
from `system_abcd` and unpack it:

```python
ABCD, efl, bfl, ffl = la.system_abcd(surfaces, wavelength)
A, B, C, D = ABCD.ravel()
bundle = la.apply_abcd_to_beamlets(bundle, A, B, C, D,
                                   wavelength=wavelength)
```

For end-to-end propagation through a prescription with multiple
free-space gaps,

```python
# Signature is (E_in, dx, prescription, *, wavelength, ...):
# dx is the 2nd positional arg, prescription the 3rd.
E_out = la.propagate_gbd_through_prescription(
    E_in, dx, prescription, wavelength=wavelength)
```

walks the surfaces / thicknesses elementwise and returns the
reconstructed output field (an `ndarray`, not a `BeamletBundle`).

### Reconstruction at the output

After all beamlets have been propagated to the output plane, sum
them onto a target grid:

```python
E_out = la.reconstruct_field_from_beamlets(
    bundle, Ny=N, Nx=N, dx=dx, wavelength=wavelength)
```

`Ny`, `Nx`, `dx`, and `wavelength` are all keyword-only here, and
`wavelength` has no default -- it sets the per-beamlet linear-phase
ramp that makes off-chief-ray beamlets interfere correctly, so the
call raises `TypeError` if you omit it.  Each beamlet contributes
its transverse Gaussian profile times its on-axis amplitude.  The
output field is the coherent sum (complex
addition, not power addition).

The full forward path is also wrapped as `propagate_gbd`:

```python
E_out = la.propagate_gbd(
    E_in, z=100e-3, wavelength=wavelength, dx=dx,
    waist_factor=1.0, sample_step=1)
```

### When GBD wins

The qualitative tradeoff:

| Property | ASM | GBD | Maslov |
|---|---|---|---|
| Free space | $O(N^2 \log N)$ FFT | $O(N^2)$ beamlets | N/A |
| Smooth refractive lens (paraxial) | exact at sample | exact | exact |
| Steep-NA focusing (f/2 or faster) | aliases | exact | exact (needs higher poly_order) |
| Caustics | exact (no aliasing) | exact (paraxial limit) | exact |
| Hard apertures | exact | smeared by beamlet edge | hard via fit support |
| Differentiable | yes (FFT is) | yes (analytic ABCD) | yes (Maslov_jax) |

GBD's strengths are deterministic, fast on smooth systems, and
*tolerant of grid undersampling* -- a steeply-tilted Gaussian
beamlet remains a Gaussian after propagation regardless of how the
output grid samples it.  Its weakness is hard apertures: a
beamlet's transverse profile extends beyond any sharp boundary,
so a beamlet sitting at the aperture edge spills over by $\sim w_0$.
ASM and HFPI (Section 5) handle that case better.

### Knobs and trade-offs

* `waist_factor` -- ratio of beamlet $1/e^2$ to grid pitch.  Larger
  values give more overlap (smoother reconstruction, slower)
  but blur sharp features.  Default 1.0 is a good starting point.
* `sample_step` -- one beamlet per $N$-th pixel.  Larger $N$ is
  faster but loses high-spatial-frequency content of the input.
* `chunk_beamlets` -- memory knob for the ABCD-apply step.
  Default 4096 is fine for most cases.

For a high-NA imaging system, the rule of thumb is
`sample_step = 1`, `waist_factor = 1.0`, and a grid pitch fine
enough that the focal spot is resolved (Nyquist on the diffraction-
limited PSF radius).

## 5. Huygens-Fresnel Path Integration, scalar form

The Huygens-Fresnel principle says: every wavefront point is a
secondary source, and the field at any later plane is the coherent
sum of contributions from all those secondary sources.  In
continuous form this is the Rayleigh-Sommerfeld integral; in
discrete form it is path integration.  HFPI is the Monte Carlo
discretisation: sample $N$ paths from source to receiver, evaluate
each path's contribution, sum.

### The integral

The scalar Huygens-Fresnel integral from source plane $\mathbf s_1$
to receiver $\mathbf s_2$ at distance $z$ is

$$E(\mathbf s_2) = \frac{1}{i \lambda z} \int E_{\rm in}(\mathbf s_1) e^{i k r} \cos\theta d^2 \mathbf s_1$$

with $r = |\mathbf s_2 - \mathbf s_1 - z \hat z|$ and $\cos\theta$
the obliquity factor (the angle between the path and the source-
plane normal).  Replacing the exact Rayleigh-Sommerfeld I kernel's
$1/r$ with $1/z$ outside the integral is the **Fresnel
approximation** (the $1/r$ outside the wave-zone phase varies
slowly compared with $e^{ikr}$ in the paraxial regime).  For
arbitrary geometries the full HFPI integrates over piecewise-
linear paths through the system; the Fresnel kernel above is the
near-field reference form before the symbolic / Monte-Carlo
extensions in §6.

### Why Monte Carlo

The intuition: **HFPI is the optical version of a Feynman path
integral, done by dart-throwing.**  Launch millions of little
ray-paths from the source, let each one accumulate its own phase
$e^{ikr}$ as it travels, *kill* the ones that hit a stop, and sum
the survivors.  Hard apertures become trivial -- a blocked dart
simply disappears from the sum -- and that triviality is the whole
reason you put up with Monte Carlo's slow $1/\sqrt{N}$ convergence.
Where a grid method must fight to resolve the diffraction fringes
behind a hard edge, the dart-thrower gets them for free because the
surviving darts already carry the right interference.

Direct quadrature of the integral on a grid of source-receiver
pairs is $O(N^2)$ per output pixel, so the full output field
costs $O(N^4)$ -- much more expensive than ASM's $O(N^2 \log N)$.
For free-space propagation between two parallel planes the integral
*is* the angular spectrum, so ASM is the right primitive there.

HFPI's payoff comes when the geometry breaks ASM:

* **Hard apertures.**  A sharp clip in the middle of the path
  changes the path topology -- some paths are blocked, others
  survive.  In ASM this is implemented as a multiplication by an
  aperture mask, but the resulting near-field diffraction
  (Fresnel zone pattern) is correctly captured only if the
  post-aperture leg is sampled finely enough to resolve the
  fringe spacing.  HFPI handles the aperture by rejection
  sampling: any path landing outside the aperture is killed, and
  the surviving paths carry the right diffraction integrand by
  construction.
* **Cascaded diffraction.**  Multiple stops in a row each impose
  rejection-sampling steps.  Each survives independently, so the
  resulting field captures inter-stop coherent interference.
* **Tight conjugate-plane geometry.**  When the receiver sits at a
  conjugate plane (a paraxial image) of the source, the
  Rayleigh-Sommerfeld integral becomes a delta-like collapse and
  ASM either aliases or under-resolves the focal-spot structure.
  HFPI sums over Monte Carlo paths and converges to the right
  answer with sufficient $N$.

### Sampling: PathBundle

LumenAiry represents an HFPI computation as a `PathBundle`:

```python
paths = la.init_paths_from_field(
    E_in, dx, n_paths=10_000_000, wavelength=wavelength,
    rng=42,                           # reproducible
    cone_half_angle=np.pi/2 - 1e-6,   # forward hemisphere
)
```

Each path has:

* A starting position $\mathbf r_i \in$ source plane (sampled
  on a uniform grid with pixel area $dx^2$; LumenAiry does NOT
  apply intensity-proportional importance sampling by default —
  see note below).
* A starting direction $\hat{\mathbf k}\_i$ (sampled uniformly in
  the forward hemisphere, optionally restricted to a cone).
* A complex weight $w_i = E\_{\rm in}(\mathbf r_i) \cdot \cos\theta_i \cdot dx^2$ corresponding to uniform sampling at pixel area
  $dx^2$.  This is **not** an importance-sampled Monte-Carlo
  estimator; the per-path weight matches the area element of the
  underlying Huygens integral, so summing $w_i e^{ikr_i}$ over
  paths recovers the integral discretisation directly.  If you
  want true importance sampling ($p(r) \propto |E\_{\rm in}(r)|^2$),
  the unbiased weight becomes $w_i = (Z/|E\_{\rm in}(r_i)|) e^{i\phi_i} \cos\theta_i$
  with $Z$ the input-field power — that variant is on the
  HFPI module's roadmap but not in 4.7.
* An accumulated optical path length, updated as the path
  traverses free-space gaps and refractive surfaces.
* An `alive` flag (False after rejection at an aperture or
  refraction failure).

### Propagation through a system

For the simplest geometry -- source $\to$ free space $\to$ aperture
$\to$ free space $\to$ receiver -- LumenAiry exposes

```python
E_out = la.propagate_hfpi(
    E_in, z=50e-3, wavelength=wavelength, dx=dx,
    aperture_radius=1.0e-3,
    z_aperture_to_output=50e-3,
    n_paths=10_000_000,
    rng=42,
)
```

For arbitrary prescriptions, `propagate_hfpi_through_prescription`
walks the surfaces / thicknesses and applies HFPI legs accordingly.

### Convergence

The Monte Carlo standard error on the output intensity at a fixed
receiver point scales as

$$\sigma_I(\mathbf s_2) \sim \frac{1}{\sqrt{n_{\rm paths}}}.$$

Typical numbers for the canonical 1 mm aperture at 50 mm / 50 mm
geometry: 1% intensity error at $n\_{\rm paths} \approx 5 \times 10^7$.
For finer apertures or longer propagation legs, the per-path
amplitude variance is larger, so more paths are needed.  For
single-point-output computations (e.g. Strehl at one pixel),
$\sim 10^5$ paths often suffice; for full $256 \times 256$ output
fields, $10^7$ $10^8$ is the usual budget.

The convergence is slow ($1/\sqrt{N}$) compared to ASM
(deterministic, no Monte Carlo noise) and even slower than GBD,
which is why HFPI is the validation-and-aperture tool of last
resort -- you use it to *verify* an ASM or GBD result on a
problem the cheaper method should also handle, then trust the
cheaper method on production.

### The Van Vleck correction

The bare HF integral has an annoying feature: at non-conjugate
output planes (away from a paraxial focus) the integrand has a
non-uniform Jacobian density, and the resulting field is not
energy-conserving when discretised at finite path count.  The
*Van Vleck correction* — derived from the leading-order
semiclassical Green's-function amplitude in the WKB / path-
integral expansion (Van Vleck 1928, Morette 1951) — restores
the correct amplitude weight by multiplying the integrand by
the square root of the cross-Hessian determinant:

$$|\det \partial^2 \Phi / \partial \mathbf s_1 \partial \mathbf s_2|^{1/2}.$$

In plain terms, the **Van Vleck factor is the energy-bookkeeping
term that stops light from leaking when rays bunch up or fan out.**
When a tube of rays narrows, the same power is packed into a smaller
area, so the amplitude must rise -- and vice versa when it widens.
The factor is precisely the general-optics replacement for the
familiar $1/(i\lambda z)$ spreading factor of free-space Fresnel
diffraction: it is what keeps the answer finite and energy-conserving
right at a focus, where the geometric divergence factor alone would
blow up.

For free-space propagation this *is* the familiar $1 / (i \lambda z)$
factor; for general systems it is the analogue computed from the
canonical-fit Hessian.  LumenAiry's `propagate_huygens_fresnel_*`
family applies the Van Vleck correction by default, so the
resulting integral is energy-conserving on any output plane and
remains finite at the focus.

```python
E_out = la.propagate_huygens_fresnel_freespace(
    E_in, z=50e-3, wavelength=wavelength, dx=dx)

E_out = la.propagate_huygens_fresnel_through_prescription(
    E_in, dx, prescription, wavelength=wavelength,
    method='asymptotic',     # leading-order saddle-point HF
    # or 'direct' for full quadrature
)
```

For `method='direct'`, the HF integral is quadratured using the
same Chebyshev fit as the Maslov method (`fit_hf_polynomials`,
`propagate_hf_chebyshev_quadrature`) with the Van Vleck density
factor applied per output pixel.  This is the "ground-truth"
diffraction integral for the prescription, and is the recommended
validation reference when you suspect Maslov has been outrun by a
strong-aberration-or-non-stationary-phase regime.

### When HFPI is the right tool

* **Small-aperture diffraction at the validation level.**  Build a
  reference HFPI computation with $10^8$ paths, then run ASM at
  several grid resolutions and watch ASM converge to the HFPI
  reference.  This is the canonical near-field aperture validation
  pattern.
* **Cascaded apertures.**  Multiple stops in series; each one
  rejection-samples surviving paths.  ASM-based methods need an
  extreme grid to capture inter-stop interference; HFPI handles it
  natively.
* **Stray-light / ghost analysis.**  When combined with
  `enumerate_ghost_paths`, HFPI evaluates the per-ghost-path
  contribution, which other propagators can't do because they
  fold all paths into a single coherent integral.

### What HFPI is NOT good for

* **High-NA imaging.**  Each scalar path is paraxial
  (Fresnel-amplitude).  Beyond NA $\sim 0.6$ the per-path weight is
  inaccurate and the polarisation mixing at the focus is not
  captured.  This is *not* a gap in the library -- switch to the
  native **vectorial HFPI / Richards-Wolf** routines below
  (Section 5.5).
* **Coherent imaging through a stack of diffractive elements with
  many orders.**  Each diffractive surface multiplies the path
  count by the number of orders to sum; the budget explodes
  quickly.  `apply_doe_phase_traced` + ASM is much cheaper.
* **Routine free-space + smooth lens chains.**  ASM and GBD are
  both faster and have lower variance.

### 5.5 Vector HFPI and Richards-Wolf focus for high-NA

Beyond NA $\sim 0.6$ the scalar approximation breaks: at a tight
focus the field is genuinely a *vector* (the $E_z$ longitudinal
component is no longer negligible and the $x$ / $y$ components mix),
and the Debye-Wolf / Richards-Wolf integral is the correct model.
The library ships this natively -- there is no need to reach for an
outside solver:

```python
# Vectorial focal field from an (x-polarised) pupil.
Ex, Ey, Ez, x_f, y_f = la.richards_wolf_focus(
    pupil, wavelength, NA=0.95, f=2e-3, dx_pupil=dx,
    polarization='x')                 # 'x' / 'y' / 'circular' / (px, py)

# Intensity PSF |Ex|^2 + |Ey|^2 + |Ez|^2 directly:
psf, x_f, y_f = la.debye_wolf_psf(
    pupil, wavelength, NA=0.95, f=2e-3, dx_pupil=dx)

# End-to-end vector HFPI: vector source -> hop -> hard aperture ->
# hop -> vector output (the high-NA analogue of propagate_hfpi):
Ex_out, Ey_out = la.propagate_vector_hfpi_freespace_aperture(
    Ex_in, Ey_in, dx,
    z_to_aperture=50e-3, aperture_radius=1e-3,
    z_aperture_to_output=50e-3, wavelength=wavelength,
    n_paths=10_000_000, rng=42)
```

Companion entry points: `la.init_vector_paths_from_field` (build a
`la.VectorPathBundle` from a Jones field), `la.accumulate_vector_to_grid`
(sum a vector path bundle onto an output grid), and the vector
quality metrics `la.strehl_vector(Ex, Ey, Ez=None, reference=...)`
and `la.coupling_efficiency_vector(...)`.  Note the Richards-Wolf
scalar prefactor is $- i k/(2\pi f) e^{+ikf}$ (so the on-axis
amplitude scales as $1/f$ and carries phase $+ikf$), and the focal
pitch is FFT-fixed at $\lambda f / (N\_\text{focal} dx\_\text{pupil})$
regardless of any `dx_focal` you pass (that argument only relabels
the axes).  These live in `lumenairy.propagators.vector_diffraction`
and `lumenairy.propagators.vectorial_hfpi`; see
[[Function-Reference-Advanced-Propagators]] for full signatures.

## 6. Multi-Huygens Surface: cascading HFPI across a system

Think of MHS as a **relay race.**  The field is the baton; each
Huygens surface is a hand-off line; and over every leg you let the
*fastest-suited runner* carry the baton -- ASM for an open
free-space stretch, Maslov for the focusing lens, HFPI for the hard
stop.  And because the baton is physically handed over (the field is
sampled) at every line, you get a clean snapshot at every hand-off,
which is exactly what makes MHS the diagnostic-friendly choice when
you need to *watch* the beam evolve.

Concretely: a long optical chain rarely fits one propagator's
strengths everywhere.  Free-space gaps want ASM (fast, exact); thick
lenses want Maslov or apply_real_lens_traced (per-pixel OPL);
apertures want HFPI; conjugate planes want GBD.  The
Multi-Huygens-Surface (MHS) framework partitions the chain into
subdomains separated by Huygens surfaces, and lets each subdomain
use the propagator best-suited to its physics.

### The pattern

A `HuygensSurface` is a flat 2-D plane at a chosen $z$ with its own
grid sampling.  An `MhsSubdomain` spans from one surface to the
next, carrying a propagator callable.  An `MhsPipeline` chains the
subdomains in sequence:

```python
from lumenairy.propagators.mhs import (
    HuygensSurface, MhsSubdomain, MhsPipeline,
)

# Four surfaces: input, pre-aperture, post-aperture, output
s0 = HuygensSurface(z=0.0,   Ny=512, Nx=512, dx=4e-6, label='source')
s1 = HuygensSurface(z=50e-3, Ny=512, Nx=512, dx=4e-6, label='aperture')
s2 = HuygensSurface(z=50e-3, Ny=512, Nx=512, dx=4e-6, label='post-stop')
s3 = HuygensSurface(z=100e-3, Ny=512, Nx=512, dx=4e-6, label='output')

# Three subdomains, each with a chosen propagator
sub1 = la.asm_subdomain(s0, s1, wavelength=1.31e-6)
sub2 = la.aperture_subdomain(s1, aperture_radius=1e-3)
sub3 = la.asm_subdomain(s2, s3, wavelength=1.31e-6)

pipe = MhsPipeline([sub1, sub2, sub3])
history = pipe.run(E_in)        # list of (surface, field) tuples
E_at_output = history[-1][1]
```

To put a *thick lens* on a leg, use `prescription_subdomain`, which
wraps a full prescription with a chosen per-leg propagator (this is
the constructor referenced as `prescription_subdomain('maslov')` in
the table below).  Its `wavelength` is keyword-only and `method`
defaults to `'maslov'` -- the caustic-safe choice through a focus:

```python
# A thick-lens leg from surface sL_in to sL_out, propagated by the
# Maslov method (caustic-safe through the focusing region):
sub_lens = la.prescription_subdomain(
    sL_in, sL_out, singlet,
    wavelength=1.31e-6, method='maslov')
# (method='gbd' / 'hfpi' / 'hf' select the other per-leg engines.)
```

Note the maslov branch requires a *square* input grid with isotropic
pitch and resamples its output onto `sL_out`; for a non-resampling
grid change on that leg, pass `method='gbd'` / `'hfpi'` / `'hf'`
instead (those engines sample the output grid natively).

The pipeline yields the field at every surface, so you can inspect
the intermediate states (useful for diagnostics, plotting beam
diameter through the chain, etc.).  Setting `return_result=True`
packages the whole history in a `PropagationResult` with persisted
plane metadata.

### Why MHS beats a single propagator call

For a generic three-stop coherent imaging system, a single-propagator
call has to commit to one tradeoff for the whole chain.  MHS lets
you mix:

| Subdomain | Best propagator | Why |
|---|---|---|
| Free-space lead-in | ASM | Fast, exact for parallel-plane |
| Pre-stop free space | ASM | Fast for smooth field |
| Stop | aperture subdomain | Hard mask, exact |
| Stop -> post-stop free space | HFPI or ASM | HFPI if near-field aperture; ASM otherwise |
| Free-space + thick lens | prescription_subdomain('maslov') | Caustic-safe through focus |
| Post-lens free space | ASM | Fast |

Each subdomain operates on its own grid (so a fine-resolution
aperture stop can sit between coarse-resolution propagation legs)
and the pipeline glues them by sampling the field at every Huygens
surface.

### Convenience constructor

For the common "free space -> prescription -> free space"
chain,

```python
pipe = MhsPipeline.from_prescription(
    prescription,
    wavelength=1.31e-6, dx=4e-6, Ny=512, Nx=512,
    pre_distance=10e-3,      # free-space lead-in
    post_distance=100e-3,     # free-space lead-out
    method='gbd',             # or 'maslov', 'hf', 'hfpi'
)
result = pipe.run(E_in, return_result=True)
```

This is the canonical "single prescription with diffractive lead-in
and lead-out" pattern.

### When MHS is the right tool

* **Imaging systems with multiple natural sampling planes.**  An
  intermediate image plane, a relay pupil, an iris stop -- each
  is a place where the field is well-characterised and a Huygens
  surface is a natural anchor.
* **Mixed propagation regimes.**  A stage of free-space propagation
  followed by a high-NA focusing element followed by a near-field
  aperture -- each segment has a different physics signature, and
  MHS gives you per-segment control.
* **Diagnostic-heavy designs.**  When you need to see the beam
  diameter, the residual phase, or the encircled energy at every
  intermediate plane, MHS gives you that history for free.

### When MHS is NOT the right tool

* **Highly mixing diffractive elements.**  A diffractive grating
  with many orders spreads power across the output plane; MHS
  subdomains assume each subdomain reaches the next via a
  well-defined propagator.  Mixing diffractive surfaces between
  subdomains requires either per-order subdomain calls (one MHS
  run per order) or stepping back to ASM with a phase-multiply
  surface.
* **Pure free-space chains.**  ASM through the whole chain in one
  call is much faster than MHS bookkeeping.

## 7. Subaperture decomposition for hybrid wave/ray pipelines

The final method in this chapter is *subaperture decomposition*:
splitting the source field into spatial patches, propagating each
patch through the system with a method best-suited to it, and
recombining at the output.  This is the wide-field generalisation
of the asymptotic-propagator pattern, and the right tool when no
single global polynomial fit can cover the whole input region
accurately.

### The pattern

A `PatchGrid` is a regular tiling of a 2-D source box into
overlapping patches:

```python
pg = la.patches_for_box(
    box_size=(2e-3, 2e-3),       # total source box, 2 mm x 2 mm
    patch_size=(5e-4, 5e-4),     # each patch 0.5 mm x 0.5 mm
    overlap=0.25,                # 25% overlap for blending
)
```

Each patch has a centre and half-width.  A *partition-of-unity
window* (raised-cosine taper) lets adjacent patches' contributions
blend smoothly at the seams.

### Per-patch propagation

For each patch, build a *local* canonical polynomial fit centred
on the patch's source point.  This is the same `fit_canonical_polynomials`
call used in the global asymptotic propagator, but with smaller
`source_box_half` so the fit's domain matches the patch:

```python
result = la.propagate_subaperture_asymptotic(
    E_in, dx, prescription,
    wavelength=1.31e-6,
    source_box_half=50e-6,         # per-patch
    pupil_box_half=0.05,
    n_field=8, n_pupil=8,
    poly_order=6,
    n_patches=(3, 3),              # 3x3 grid of patches
    patch_overlap=0.25,
    edge_smoothness=0.15,
)
```

Internally, the function:

1. Builds the `PatchGrid` covering the source.
2. For each patch, fits the canonical polynomial centred on the
   patch's source point.
3. Propagates each patch through the modal asymptotic propagator
   onto the global output grid.
4. Combines the per-patch output fields with the raised-cosine
   partition-of-unity weights.

### Why subaperture

The intuition: **a camera lens is not really one lens.**  To a
ray heading for the corner of the frame it behaves like a
different, more-aberrated lens than it does on-axis -- the chief-ray
direction, the aberration content, and the effective ABCD all
change across the field.  A single global polynomial fit has to
*average* over all those personalities, so it gets each one a little
wrong.  Subaperture decomposition gives every field patch its own
locally-fitted lens model -- the way a portrait photographer focuses
separately on each face in a group shot rather than picking one
focus for everyone.

Made precise: a single global Chebyshev fit assumes the system OPL
is well-approximated by a polynomial of total degree `poly_order`
across the entire source-plus-pupil sampling domain.  For wide-field
imaging or off-axis chief rays, this assumption fails: the system
behaves like *different* optical systems at different field points
(different aberration content, different chief-ray direction,
different effective ABCD).  A global fit smooths over the
differences and gives larger residuals at the field edges.

Per-patch fits sharpen the local approximation: each patch sees a
narrower source region and the fit converges to lower residuals.
The trade-off is computational cost (one fit per patch instead of
one global fit) and bookkeeping (the partition-of-unity blend).

For typical Design-cedar-style multi-emitter problems with a 12x12
TX array imaged onto a metasurface, the patch grid is set to one
patch per TX (12x12 = 144 patches), each with a local fit centred
on its TX coordinate.  The merit function inside
[[Function-Reference-Optimization]] handles this with
`LGAberrationMerit(field_points=...)`.

### Build-yourself patch primitives

The helper functions exposed in `lumenairy.propagators.subaperture`
let you build custom patch decompositions:

```python
# Regular grid: covering a 2 mm box with 0.5 mm patches at 25%
# overlap requires ceil((2 - 0.5) / (0.5 * 0.75)) + 1 = 5
# patches per side, so n_patches=(5, 5) is the right argument
# below.  (The naive n_patches=(3, 3) only covers
# 0.5 + 2 * 0.5 * 0.75 = 1.25 mm — a sub-region.)
pg = la.patches_for_box(box_size=(2e-3, 2e-3),
                        patch_size=(5e-4, 5e-4),
                        overlap=0.25)

# Single per-patch window
w = la.patch_window(X, Y, centre=(0, 0),
                    half_widths=(5e-4, 5e-4),
                    edge_smoothness=0.15)

# Combine fields
E_out = la.combine_patch_fields(
    patch_fields, pg,
    output_grid_x=out_x, output_grid_y=out_y)
```

These are deliberately generic -- they have no dependence on
which propagator (asymptotic, HFPI, GBD) the per-patch
propagation used.  You can mix propagators between patches if
you wish (asymptotic for on-axis patches near the diffraction
limit, HFPI for off-axis patches with hard vignetting).

### When subaperture decomposition is the right tool

* **Wide-field imagers** where the same lens behaves like
  different ABCDs at different object points.
* **Multi-source TX arrays** where each TX has its own chief ray
  and aberration content.
* **Off-axis fan-outs** where a single global fit cannot match
  every chief-ray direction.
* **Hybrid wave/ray pipelines** where different regions of the
  source need different propagation methods.

### When it is NOT the right tool

* **Single on-axis beam through a single prescription.**  A
  single global fit + `propagate_modal_asymptotic` is faster and
  simpler.
* **Highly mixing diffractive elements.**  Patches assume each
  output region is reached primarily from a small input region.
  Diffractive elements with many orders mix the field globally;
  patch-decomposition then misses inter-order coherence.
* **Patches smaller than the local feature size.**  The patch's
  canonical fit under-resolves the field structure and the
  reconstruction aliases.

### Coupling to MHS

MHS and subaperture decomposition are complementary, not
competing: MHS partitions the *propagation chain*, subaperture
partitions the *transverse field*.  You can use both together --
each MHS subdomain can internally use subaperture decomposition
for its patch fit, and each patch in the subaperture decomposition
can run through its own MHS subpipeline.  In practice this depth
of nesting is rare; the common case is one or the other, not both.

## See also

* [[Physics-V-Ray-Optics-and-Paraxial]] -- the paraxial machinery
  this chapter builds on (chief rays, ABCD matrices, Snell's law).
* [[Physics-VI-Aberrations-and-WFE]] -- the WFE / Zernike / Strehl
  language that connects diffraction-limited design back to this
  chapter's wave propagators.
* [[Theory-and-Conventions]] -- the sign conventions and SI units
  used throughout LumenAiry.
* [[Function-Reference-Advanced-Propagators]] -- API entry points
  for the propagators discussed here.
* [[Function-Reference-Asymptotic]] -- the LG-tensor / canonical-fit
  family of primitives.
* [[Function-Reference-Optimization]] --
  `LGAberrationMerit`, `RMSWavefrontMerit`, design-time use of the
  Maslov / asymptotic propagators.
* [[Validation-and-Accuracy]] -- the cross-method validation suite
  (HFPI as ground truth, ASM convergence, Maslov caustic recovery).

## Appendix: Full Maslov-method derivation

This appendix gives a more careful derivation of the Maslov
integral, the role of the Maslov phase, and the saddle-point
expansion that the LG aberration tensor is built on top of.
Readers happy with the operational summary in Section 3 can skip
this section.

### Starting point: the Helmholtz Green's function

Consider scalar wave propagation through an arbitrary optical
system characterised by its index profile $n(\mathbf x, z)$.  The
field $\psi(\mathbf x, z)$ satisfies the Helmholtz equation, and
the propagator from source plane $z = 0$ to image plane $z = z\_{\rm img}$
is the Green's function

$$\psi(\mathbf s_2, z_{\rm img}) = \int G(\mathbf s_2, \mathbf s_1) \psi(\mathbf s_1, 0) d^2 \mathbf s_1.$$

In the geometric / asymptotic limit $\lambda \to 0$, the Green's
function admits a *ray expansion*:

$$G(\mathbf s_2, \mathbf s_1) \approx \sum_{\rm rays} A_r(\mathbf s_1, \mathbf s_2) e^{i k \mathrm{OPL}_r(\mathbf s_1, \mathbf s_2)}$$

where the sum runs over geometric rays from $\mathbf s_1$ to
$\mathbf s_2$ (multiple branches for non-paraxial systems), each
with its own amplitude $A_r$ (containing the geometric divergence
factor) and OPL.

### Standard saddle-point: the geometric formula

Single-ray, non-degenerate case.  In the paraxial limit each
output point $\mathbf s_2$ has one stationary path: the ray for
which $\partial \mathrm{OPL} / \partial \mathbf s_1 = 0$.  Expand
$\mathrm{OPL}$ to second order around the stationary point and do
the Gaussian integral:

$$\psi(\mathbf s_2) \approx \frac{2 \pi}{k \sqrt{|\det M|}} \psi_0(\mathbf s_1^{\ast}) A_{\rm geom} e^{i k \mathrm{OPL}^{\ast}}$$

where $M$ is the Hessian of the OPL at the stationary point,
$\mathbf s_1^{\ast}$ is the stationary source point (chief ray), and
$\mathrm{OPL}^{\ast}$ is the path length along the chief.  This is
the *geometric-optics formula*: the geometric divergence factor
$1/\sqrt{|\det M|}$ is the Lagrangian-projection Jacobian.

At a caustic, $\det M \to 0$ and the formula diverges.  This is
the symptom that the saddle-point expansion has broken down,
because at a caustic two stationary paths *coalesce* and the
Gaussian-integral approximation requires a higher-order Taylor
expansion (Airy function in 1-D, Pearcey function in 2-D, etc.).

### Maslov's resolution: project onto $\mathbf v_2$

The Lagrangian submanifold of phase space

$$L = \lbrace(\mathbf s_2(\mathbf s_1, \mathbf v_1), \mathbf v_2(\mathbf s_1, \mathbf v_1))\rbrace$$

is *globally smooth*; the divergence at the caustic is a *projection*
artefact -- the surface, viewed in its natural coordinates, has no
singularity there.

Maslov's procedure: identify a coordinate $\mathbf v$ in which the
Lagrangian projects smoothly near the caustic.  In ray optics,
"near the focus" corresponds to "the rays don't cross spatially yet
but cross angularly" -- the exit direction $\mathbf v_2$ is the
right coordinate.  Re-write the integral using
$\mathbf s_1(\mathbf s_2, \mathbf v_2)$:

$$\psi(\mathbf s_2) = \int A(\mathbf s_2, \mathbf v_2) \psi_0(\mathbf s_1(\mathbf s_2, \mathbf v_2)) e^{i k \Phi(\mathbf s_2, \mathbf v_2)} d^2 \mathbf v_2$$

Here $\Phi$ is the OPL in *metres* and the phasor is $e^{ik\Phi}$;
this is the same propagator phasor as the body's $e^{2\pi i\Phi}$
under the chapter's convention $\Phi\_\text{body} = \Phi/\lambda$ (in
waves), since $k\Phi = 2\pi(\Phi/\lambda)$.  The OPL $\Phi$ here is
written as a function of $(\mathbf s_2, \mathbf v_2)$ via Legendre
transform.  The amplitude $A$ contains the Maslov-coordinate
Jacobian

$$|\det \mathbf J_v| = |\det(\partial \mathbf s_1 / \partial \mathbf v_2)|.$$

Crucially, this Jacobian is non-zero exactly where the
spatial-projection Jacobian $\det \mathbf J_s = \det(\partial \mathbf s_2 / \partial \mathbf s_1)$ is zero,
so the new integrand is finite at the caustic.

### Where the Maslov phase comes from

The coordinate change from $\mathbf s_1$ to $\mathbf v_2$ is a
canonical (symplectic) transformation of phase space.  Symplectic
transformations preserve the symplectic form but can flip the
*orientation* of the Lagrangian projection (the sign of
$\det (\partial \mathbf s_2 / \partial \mathbf s_1)$ along a closed
path).  Each orientation flip corresponds to a caustic crossing,
and contributes a phase factor of $-\pi/2$ to the integral (the
$\sqrt{}$ in the formula above picks up an $i$ each time it crosses
zero).  Sum over all crossings between source and image: the
total Maslov phase is $-m \pi/2$ with $m$ the *Maslov index*.

This phase is fixed by the *topology* of the chief-ray's caustic
crossings, not by the local intensity, so it can be computed once
per prescription via `caustic_diagnostic` and applied as a
constant phase factor.  The Maslov index for a point-caustic
(spherical focal point) is 2; for a smooth astigmatic focus
(sagittal + tangential crossings at different $z$) it is also 2,
but the two $-\pi/2$ contributions appear at different $z$
positions.

### The Chebyshev fit as a finite-degree polynomial approximation

In practice, $\Phi(\mathbf s_2, \mathbf v_2)$ and
$\mathbf s_1(\mathbf s_2, \mathbf v_2)$ are not known in closed
form.  The Chebyshev tensor-product fit approximates them by a
polynomial of total-degree $\le N$ in the four variables
$(s\_{2x}, s\_{2y}, v\_{2x}, v\_{2y})$.  This is a *spectral*
approximation: the residuals decay exponentially in $N$ for smooth
$\Phi$, so for a well-conditioned refractive system at $N = 6$
typical residuals are $10^{-6}$ waves.

The residual matters because the Maslov integral is evaluated at
the wavelength scale; a $10^{-3}$-wave fit residual produces a
$2 \pi \times 10^{-3}$ phase error in the integrand, which is
indistinguishable from a 0.1% peak-intensity error.  For Strehl-
limited design optimisation you want residuals at least one
decade below your Strehl target.

### The LG aberration-tensor expansion

Once the canonical fit is in hand, the Maslov integral can be
expanded in any convenient basis.  The Laguerre-Gaussian basis is
natural because:

1. LG modes are **form-invariant** under ABCD (axisymmetric
   paraxial) propagation: the propagated field stays an LG mode
   of the same indices $(p, \ell)$ with an updated waist and
   Gouy phase.  They are *not* eigenfunctions in the strict
   scalar-eigenvalue sense (different ABCDs map to different
   waist parameters, not different eigenvalues).  The closed
   form follows from this form-invariance: the Gaussian envelope
   of each LG mode combines with the Gaussian weight in the
   Maslov integrand via Wick-moment contractions, leaving a
   polynomial result.
2. LG indices $(p, \ell)$ map directly onto the named Seidel /
   Zernike aberrations (Section 6 of the previous chapter).
3. The LG basis is orthonormal on the full plane, so projection
   coefficients are honest amplitudes without normalisation
   gotchas.

Expand source, pupil, and output in LG:

$$\psi_0(\mathbf s_1) = \sum_n a_n \mathrm{LG}_n(\mathbf s_1; w_s),$$

$$\psi(\mathbf s_2) = \sum_k c_k(\mathbf s_2) \mathrm{LG}_k(\mathbf s_2; w_o),$$

with a similar expansion for the pupil amplitude.  Substitute into
the Maslov integral, perform the integral in a stationary-phase
expansion around the *envelope-stationary point* $\mathbf v_2^{\ast}$
(the point that maximises the joint Gaussian envelope of source
and pupil amplitudes), and the result is a *Wick-contracted
Gaussian moment* over a complex-symmetric covariance:

$$c_k = \sum_{n, m} L_{k; n, m} a_n b_m$$

with $L\_{k; n, m}$ the *aberration tensor* computed via the
algebraic Wick-moment identities in
`lumenairy.propagators.asymptotic`.  The row index
$k = (p_k, \ell_k)$ is the output LG mode (= named aberration),
the column indices are the source and pupil modes.

### Why this matters for design

The closed-form Wick-moment expansion runs $\sim 10^3$ $10^4$ times
faster per output evaluation than the direct $\mathbf v_2$-quadrature
of `apply_real_lens_maslov`.  For diffraction-limited design
optimisation, where the inner loop calls the diffraction propagator
many thousands of times, this speedup is the difference between
"impossible" and "interactive".  The LG aberration tensor is the
foundation of `LGAberrationMerit` in
[[Function-Reference-Optimization]] -- the wave-faithful merit
function that lets optimisers target named aberration channels
directly, without ever evaluating a PSF or a Strehl.

### Quadrature-validity bounds

The leading-order Wick-moment formula is the $\epsilon \to 0$ limit
of an asymptotic expansion in the small parameter

$$\epsilon = \max(w_s / D_{s_1}, w_p / V_{v_2})$$

with $D\_{s_1}$ the back-projected pupil diameter at the source
plane and $V\_{v_2}$ the $\mathbf v_2$ fit-range half-width.  When
$\epsilon \sim 1$, higher-order corrections matter.  For LumenAiry's
default merit-function parameters ($w_s = 50$ um, $w_p = 0.05$),
$\epsilon \sim 10^{-3}$ -- deep in the asymptotic regime for
typical 1-Hz-class lens designs.

The full asymptotic series with higher-order corrections is
documented in the
[Phase-Space Asymptotic Propagator](Phase-Space-Asymptotic-Propagator)
reference page; the leading-order Wick-moment evaluation captures
the dominant contribution, with $O(\epsilon^2)$ relative accuracy
on typical designs.

### Connection back to ray theory

For $\epsilon \to 0$ at fixed $\mathbf s_2$, the LG-tensor evaluation
reproduces the geometric-optics formula exactly: $L\_{(0,0); (0,0), (0,0)}$
collapses to the chief-ray amplitude and the higher-mode coefficients
reproduce the Hopkins / Welford Seidel coefficients (with the
$\pi^2 / 2$, $\pi^2 / 8$ prefactor algebra appearing automatically
from the Gaussian-moment Wick contractions).  This is *why* the LG
basis is the natural diffractive generalisation of Seidel theory:
in the geometric limit it reproduces the classical aberration
names, and outside the geometric limit it remains finite and
caustic-safe.
