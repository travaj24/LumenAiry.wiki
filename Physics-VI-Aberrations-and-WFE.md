# Physics VI - Aberrations and Wavefront Quality

This chapter is about the small, residual phase errors left over after
the paraxial design has been settled.  The previous chapter
([[Physics-V-Ray-Optics-and-Paraxial]]) treats every chief ray as a
straight line that lands on the paraxial focus and accumulates an
optical-path length along the way.  In any real system, marginal
and chief rays disagree at the percent-of-a-wave level, and that
disagreement is what ruins the diffraction-limited Strehl.

Five recurring questions structure the chapter:

1. What surface are we measuring the wavefront on, and what
   reference are we subtracting?
2. Which focus did we measure against -- paraxial, RMS-best, or
   PV-best?
3. How do we read the residual map?  (Zernikes.)
4. What is the relevant figure of merit?  (Spot diagram, encircled
   energy, Strehl, in three flavors.)
5. How does all this behave off-axis?  (Seidel + Welford, and the
   LG aberration tensor as the wave-faithful generalisation.)

Each section follows the same arc: a physical picture, the
mathematics in SI units with the LumenAiry sign convention, and
the function-call recipe for getting a number out of the library.
Cross-references point you back to earlier chapters when we lean
on results derived there, and forward to the phase-space chapter
([[Physics-VII-Phase-Space-and-Asymptotic]]) where the wave
analogues of these constructs live.

> **Important for cross-library validation.**  LumenAiry defaults
> to the **vertex-tangent** reference sphere
> (`sphere_tangent='vertex'`).  rayoptics, Optiland, and Zemax all
> default to the **exit-pupil-tangent** sphere.  Comparisons
> across libraries pick up a low-order $\rho^2$ defocus offset
> if you don't align the convention; pass
> `sphere_tangent='exit_pupil'` when feeding LumenAiry into a
> cross-library validation run.  See §1.2 below for the full
> three-by-two choice matrix.

## 1. The wavefront error map: what surface, what reference

The wavefront error map $W(x, y)$ is a single real-valued surface
defined on the exit pupil of an optical system.  It encodes
*everything* relevant to the diffraction PSF of the system at a
single field point and a single wavelength.  Getting $W$ right --
including its sign and its zero -- is the gateway to every
downstream analysis.

### Physical picture

**In one sentence.**  Think of the wavefront as the leading edge of the
light -- like the crest of a water ripple spreading outward.  A perfect
lens bends that crest into a sphere that collapses cleanly onto a single
point.  Aberrations are the *dents* in that sphere.  The wavefront error
$W(x, y)$ simply measures, at each point across the pupil, how far the
real crest is ahead of (or behind) the ideal sphere -- usually reported
in fractions of a wavelength.  A quarter-wave of dent is the rough
threshold where the focused spot stops looking diffraction-limited
(the Rayleigh / Marechal criterion, Section 4).

The starting object is a *bundle of geometric rays* leaving a
point source on the object plane, propagating through the
prescription, and emerging into image space.  For a perfect (a.k.a.
stigmatic) system, all rays in the bundle land at one image point
and arrive simultaneously -- the wavefront is a *spherical cap*
centred on the image point.  For a real system, rays in the same
bundle differ slightly in transit time and arrive at different
image-plane positions.  Track an isophase surface (a wavefront)
just before it lands on the image plane, and the surface is no
longer a sphere -- it is a perturbed sphere.

The wavefront error $W$ is the *signed deviation* of that perturbed
wavefront from a reference sphere centred on the chief-ray image
point.  Equivalently, it is the difference in optical-path length
(OPL) between a marginal ray and the chief ray, both measured to a
common reference surface.

In SI units, $W$ has units of metres.  Optical engineers nearly
always normalise by wavelength and report $W$ in waves
($W_{\rm waves} = W_{\rm m} / \lambda$).  Throughout this chapter
we follow the convention exposed in the LumenAiry API: $W$ is
returned in waves of the analysis wavelength.

### Sign convention

We use the rayoptics / Optiland / Zemax sign:

> Positive $W$ at the marginal edge for an undercorrected
> converging singlet.

Equivalently: if the marginal ray arrives *later* than the chief
ray (more glass traversed, longer OPL), the marginal end of the
wavefront lags the reference sphere and $W > 0$ there.  An
undercorrected singlet (one with uncorrected primary spherical
aberration) shows this lag at the rim.

This is the *opposite* convention from "OPD = chief - marginal".
LumenAiry's `eval_image_plane_wfe` performs the sign flip
internally so the returned `opd_w` array matches the rayoptics /
Zemax sign by default.

### OPD vs OPL: two paths to W

There are two equivalent recipes for $W(x, y)$ that come up
constantly in practice.  The intuition: **Path A is like measuring
how far apart a row of runners are when they cross the lens-exit
line; Path B is measuring how far apart they are right as they reach
the curved finish-line tape (the reference sphere).**  Path B absorbs
the bulk focusing that every runner shares and leaves only the genuine
speed differences -- the aberrations -- which is why the classical
literature always means Path B.

**Path A (OPL integration).** Trace a ray bundle from a single
object point through every refractive surface.  Each ray
accumulates an optical path length $\mathrm{OPL} = \sum_i n_i d_i$,
where the sum runs over each segment of length $d_i$ in medium
$n_i$.  At the lens-exit plane, the chief-relative OPL is

$$W_{\rm OPL}(x, y) = \mathrm{OPL}(x, y) - \mathrm{OPL}_{\rm chief}.$$

Path A is the OPL evaluated on a *flat plane at the last lens
surface*.  Note that `apply_real_lens_traced` itself returns the
propagated **field** (a complex `ndarray`), not an OPL map; to get a
per-pixel OPL/OPD profile from that field, run `wave_opd_1d` /
`wave_opd_2d` (which unwrap the field phase into OPL), or read the
ray-traced OPL directly out of the image-plane machinery in Path B.

**Path B (reference-sphere subtraction).** Continue each ray from
the lens exit to a reference surface, typically a sphere centred
on the chief-ray image landing.  The OPL from a ray's lens-exit
position to where it intersects the reference sphere is added to
its chief-relative OPL; the result is the *image-plane reference-
sphere OPD*.  The chief ray is on the sphere by construction
(zero OPD); marginals get the residual.

These two paths give *different* $W$ maps in general -- they
differ by the geometric chief-to-image OPL plus the curvature of
the reference sphere.  The classical wavefront-error literature
(Born & Wolf, Welford, Mahajan) always means Path B unless
otherwise stated; the modern raytracing community sometimes uses
Path A as an intermediate.

**Concrete numerical scale for a representative singlet** (AC127-019-A
plano-convex, $f \approx 19$ mm, 1.31 µm, on-axis collimated input,
4-mm clear aperture): Path A reports ~22 nm RMS at the lens exit;
Path B reports ~0.4 nm RMS at the image-plane reference sphere
once `seidel_correction=True` is applied during the lens
application.  The two numbers describe the same physics but
differ by ~50x because the Path-B sphere reference absorbs the
slowly-varying defocus that Path A leaves in.  Use Path B for
cross-library Strehl/Zernike comparison; use Path A for
diagnosing residual aberrations inside the lens itself.

LumenAiry exposes both:

```python
import lumenairy as la

# Path A: propagate the field through the traced lens, then unwrap
# its phase into a per-pixel OPL/OPD map.  Note the KEYWORD-ONLY
# signature (everything after E_in is keyword-only) and that the
# function returns a single complex field, not a tuple.
E_out = la.apply_real_lens_traced(
    E_in, prescription=prescription, wavelength=wavelength, dx=dx)
coord, opd_a = la.wave_opd_1d(           # 1-D OPL cut along x
    E_out, dx, wavelength, axis='x',
    aperture=4e-3, focal_length=19e-3)

# Path B: image-plane reference-sphere OPD (waves), the standard WFE
wfe = la.eval_image_plane_wfe(prescription, wavelength,
                               n_pupil=31)
W_waves = wfe.opd_w  # 1-D per-ray array, rayoptics/Zemax sign
```

### Where does the reference sphere actually live?

A reference sphere is specified by *(a)* a centre and *(b)* a
radius.  The centre is unambiguous -- it is the chief-ray
intersect on the image plane.  The radius (equivalently, the
tangent point of the sphere on the chief ray) is what
implementations differ on.  LumenAiry exposes two choices through
the `sphere_tangent` kwarg of `eval_image_plane_wfe`:

* **`sphere_tangent='vertex'`** -- the sphere is tangent to the
  last lens vertex.  Radius $R = d_{\rm img}$ (the chief-ray image
  distance).  Simplest; the LumenAiry default.
* **`sphere_tangent='exit_pupil'`** -- the sphere is tangent at the
  exit pupil (XP), which is generally inside the lens for a
  stop-at-front singlet.  Radius $R = d_{\rm img} - z_{\rm XP}$
  where $z_{\rm XP}$ is the signed offset of the XP from the last
  surface (negative when the XP is inside the lens).  This is the
  convention rayoptics / Optiland / Zemax use internally.

The XP offset $z_{\rm XP}$ is not a free parameter -- it comes
straight from the system's paraxial first-order data.  Call
`la.first_order_data(prescription, wavelength).xp_z`; by the
`PupilInfo` sign convention a **positive** `xp_z` means the XP sits
on the image side of the last surface, so the exit-pupil sphere
radius is $R = d_{\rm img} - \mathtt{xp\_z}$.  (`first_order_data`
also hands back `ep_z`, `ep_radius`, `efl`, `bfl`, `fnum`, and the
full ABCD matrix, so you can reproduce every reference-sphere
quantity in this section by hand.)

Switching the tangent shifts every pixel of $W$ by the same
defocus-like correction (a $\rho^2$ term in normalised pupil
coordinates), but it preserves the higher-order content
(spherical, coma, astigmatism).  Use `'exit_pupil'` for
inter-library validation and `'vertex'` for the LumenAiry-native
view (slightly more intuitive when working with prescriptions
that have no obvious XP).

See `eval_image_plane_wfe` for the inner kernel that solves the
ray-sphere quadratic and re-zeros on the chief.

> **Two sign conventions live in the codebase -- don't cross them.**
> `eval_image_plane_wfe.opd_w` follows the **rayoptics / Optiland /
> Zemax** sign (positive at the marginal edge for an undercorrected
> singlet -- marginal *lags* the reference).  The separate fan-OPD
> path `opd_fan_data` / `plot_opd_summary` follows the **global
> [[Theory-and-Conventions]] table** (`OPD > 0` -> wavefront *leads*
> the reference, a phase advance).  These are two different code
> paths with **opposite** signs.  If you difference an
> `eval_image_plane_wfe` map against an `opd_fan_data` map, flip one
> of them first or you will see twice the aberration, not zero.

### Comparing only the higher-order residual

When you cross-check WFE against another library, the low-order
shapes (piston, tilt, defocus, even 4th-order spherical) are exactly
the modes that the reference-sphere and focus conventions shuffle
around freely -- so a raw difference is dominated by bookkeeping, not
physics.  `remove_low_order_aberrations(opd_w, px, py, include_r4=True)`
least-squares fits and subtracts $c_0 + c_1 r^2 + c_2 p_x + c_3 p_y
+ c_4 r^4$ and returns the residual, which is the genuinely
higher-order content (6th-order spherical, residual coma /
astigmatism) where independent ray-trace algorithms actually diverge:

```python
wfe = la.eval_image_plane_wfe(prescription, wavelength=587e-9)
resid = la.remove_low_order_aberrations(wfe.opd_w, wfe.px, wfe.py)
# resid is the apples-to-apples cross-library comparison metric
```

Set `include_r4=False` for the classic piston+tilt+defocus removal
when you *want* to keep spherical in the residual.

## 2. Reference choices: paraxial / vertex / exit pupil / best-RMS / best-PV

The reference *sphere* (Section 1) defines the *shape* against
which $W$ is measured.  The reference *image plane* defines
*where along the chief ray* the sphere is centred -- and there
are at least three useful choices.  These reference-plane choices
combine with the two sphere-tangent choices to give six distinct
$W$ maps for one set of ray data.  All six are correct
representations of the same underlying physics; they differ in
which low-order Zernikes are absorbed into the reference vs. left
in the residual.

### The three image-plane choices

* **Paraxial focus.**  The image distance derived from the Gauss
  imaging equation through the system's first-order data
  (effective focal length and principal-plane positions).  This is
  field-independent in the sense that it is set by the system, not
  by the WFE.  Use this for cross-library validation: every
  ray-tracer agrees on the paraxial focus to numerical precision
  once they agree on the prescription.

* **Best-RMS focus.**  Shift the image plane axially by the
  amount that minimises the RMS of $W$.  Closed form: fit a
  defocus mode $c_1 \rho^2$ to the paraxial-focus WFE, derive the
  longitudinal shift that cancels it, re-evaluate.  This is the
  focus an experimentalist finds in the lab by maximising the
  on-axis peak intensity.  Published Strehl ratios *implicitly*
  assume best-RMS focus.  The closed-form shift is

  $$\frac{1}{R'} = \frac{1}{R} + \frac{2 c_1   \lambda}{r_{\rm pup}^2}$$

  where $c_1$ is the **OSA / Noll defocus coefficient in waves**
  with the rayoptics / Zemax OPD sign convention from §1
  (positive at the marginal edge for an undercorrected singlet)
  and $r_{\rm pup}$ is the entrance-pupil semi-aperture.  $R$
  is the paraxial image-plane sphere radius (positive when the
  reference sphere curves *toward* the image, i.e. the lens
  centre of curvature is on the image side).  LumenAiry uses
  this closed form so no Newton iteration is needed.  If you
  derive $c_1$ from an external Zernike fit, double-check the
  sign convention before substituting.

* **Best-PV focus.**  Shift the image plane to minimise the
  peak-to-valley of $W$.  No closed form exists for arbitrary
  aberration content, so LumenAiry runs a one-dimensional Brent
  search over a depth-of-focus window
  $\pm 40 (f/\#)^2 \lambda$ (i.e. 10x the Rayleigh quarter-wave DOF
  $\pm 4 (f/\#)^2 \lambda$, with the 10x as an empirically-safe
  bracket).  That $\pm 4 (f/\#)^2 \lambda$ half-window is exactly
  `la.depth_of_focus(wavelength, f_number)` (the default
  `formula='rayleigh'`), so the search bracket is literally
  `10 * depth_of_focus(...)`.  Best-PV focus matters when the spec
  sheet defines tolerance by PV rather than RMS -- common in laser
  systems with sharp damage thresholds.

### The two sphere-tangent choices

Defined in Section 1 (vertex-tangent $R = d_{\rm img}$ vs
exit-pupil-tangent $R = d_{\rm img} - z_{\rm XP}$); see there for the
`xp_z` sign convention and the `first_order_data` accessor.  Vertex
is LumenAiry's friendly default; exit-pupil is the cross-library
convention.

**Which focus to reach for, in plain terms:**

* **best-RMS** is "where the spot looks brightest on a camera" --
  what a lab tech dials in by maximising on-axis intensity.  Quote
  this for published Strehl and bench checks.
* **best-PV** is "where the worst single ray is least wrong" -- what
  you want when one hot ray near the rim can exceed a damage
  threshold, regardless of how the average looks.
* **paraxial** is "the textbook focus every ray-tracer agrees on."
  Use it only to compare libraries; it is rarely the focus you would
  actually operate at.

### Numerical recipe

```python
import lumenairy as la

# Same prescription, five different reference choices
choices = [
    ('paraxial', 'vertex'),
    ('paraxial', 'exit_pupil'),
    ('best_rms', 'vertex'),
    ('best_rms', 'exit_pupil'),
    ('best_pv',  'vertex'),
]

for image_plane, sphere_tangent in choices:
    wfe = la.eval_image_plane_wfe(
        prescription, wavelength=587.56e-9,
        n_pupil=31,
        image_plane=image_plane,
        sphere_tangent=sphere_tangent,
    )
    print(f"{image_plane:>10s} / {sphere_tangent:>10s}: "
          f"PV={wfe.pv_waves:.3f} wv  "
          f"RMS={wfe.rms_waves:.3f} wv  "
          f"Strehl={wfe.strehl:.3f}")
```

### Worked example: same WFE, five reference choices

Run the snippet above on a fast N-BK7 singlet ($f = 50$ mm,
$f/\# = 5$, aperture 10 mm) at 588 nm.  Representative numbers
(your prescription will differ at the percent level depending on
glass catalog conventions):

| image plane | sphere tangent | PV / wv | RMS / wv | Strehl |
|---|---|---|---|---|
| paraxial | vertex | 1.21 | 0.31 | 0.32 |
| paraxial | exit pupil | 1.19 | 0.30 | 0.34 |
| best RMS | vertex | 0.55 | 0.12 | 0.80 |
| best RMS | exit pupil | 0.54 | 0.12 | 0.81 |
| best PV  | vertex | 0.42 | 0.13 | 0.78 |

The Strehl ratios in the table use the Marechal small-aberration
formula
($S \approx \exp(-(2\pi\sigma)^2)$, Section 4), not the peak-ratio
or pupil-integral forms, for consistency.

The five rows describe the *same physical lens*.  What is changing
is the bookkeeping: how much defocus we move into the reference
sphere vs. leave in the residual.  Moving from paraxial to
best-RMS focus absorbs the on-axis defocus mode $c_1 \rho^2$ into
the reference, halving the RMS for a third-order spherical-limited
system; the residual is then pure spherical and the apparent
Strehl jumps from 0.32 to 0.80 even though no optic has changed.

The lesson: **never quote an RMS or Strehl without saying which
focus convention produced it.**  Within LumenAiry, the
`ImagePlaneWFE` dataclass carries `image_plane` and
`sphere_tangent` fields so the metadata is preserved with the
numbers.

### Where to use which

* Cross-library validation -> `paraxial` + `exit_pupil`.
* Published Strehl, lab-bench checks -> `best_rms` + `vertex`.
* Damage-threshold / sharp-tolerance specs -> `best_pv` + `vertex`.
* `eval_image_plane_wfe` defaults to `paraxial` + `vertex`; pass the
  `image_plane=` and `sphere_tangent=` kwargs for any other
  combination.  The `ImagePlaneWFE` result records both choices in
  its `image_plane` / `sphere_tangent` fields so the metadata travels
  with the numbers.

## 3. Zernike decomposition: orthonormality on the unit disk

The WFE map $W(\rho, \theta)$ on the normalised pupil
$\rho \in [0, 1]$, $\theta \in [0, 2\pi]$ admits a clean
orthonormal expansion in *Zernike polynomials* $Z_n^m$.  The
expansion serves three roles at once: (a) it compresses a 2-D
pupil map into a small set of physically interpretable
coefficients, (b) it diagonalises the variance budget so the
RMS is a Pythagorean sum, and (c) it gives a natural language
("primary spherical", "vertical coma", ...) for talking about
aberrations across designs.

### The basis

The Zernike polynomial $Z_n^m(\rho, \theta)$ is the product of a
radial polynomial $R_n^{|m|}(\rho)$ and an angular factor:

$$Z_n^m(\rho, \theta) = N_n^m   R_n^{|m|}(\rho) \times \begin{cases} \cos(m \theta), & m \ge 0 \\ \sin(|m| \theta), & m < 0 \end{cases}$$

where the radial polynomial is

$$R_n^{|m|}(\rho) = \sum_{s = 0}^{(n - |m|)/2} \frac{(-1)^s (n - s)!}{s!   [(n + |m|)/2 - s]!   [(n - |m|)/2 - s]!}   \rho^{n - 2 s}$$

with $n \ge 0$, $|m| \le n$, and $n - |m|$ even.  The Noll
normalisation $N_n^m = \sqrt{n + 1}$ for $m = 0$, $\sqrt{2(n + 1)}$
otherwise, makes the modes orthonormal on the unit disk:

$$\frac{1}{\pi} \int_0^1 \int_0^{2\pi} Z_{n}^{m}(\rho, \theta) Z_{n'}^{m'}(\rho, \theta)   \rho   d\rho   d\theta = \delta_{n n'} \delta_{m m'}.$$

The factor $1/\pi$ is the disk area divided into the integral so
that each mode has unit RMS over the disk.

### OSA single-index convention

LumenAiry indexes Zernike modes by a single integer $j$
(OSA / ANSI Z80.28):

$$j = \frac{n(n + 2) + m}{2}.$$

The inverse map computes $n$ first, then recovers $m$.  See
`zernike_index_to_nm` and `zernike_nm_to_index` for the explicit
implementations.

The first 22 OSA-indexed modes cover everything through 5th-order
spherical:

| $j$ | $(n, m)$ | classical name |
|---|---|---|
| 0 | (0, 0) | piston |
| 1 | (1, -1) | tilt Y |
| 2 | (1, 1) | tilt X |
| 3 | (2, -2) | oblique astigmatism |
| 4 | (2, 0) | defocus |
| 5 | (2, 2) | vertical astigmatism |
| 6 | (3, -3) | oblique trefoil |
| 7 | (3, -1) | vertical coma |
| 8 | (3, 1) | horizontal coma |
| 9 | (3, 3) | vertical trefoil |
| 10 | (4, -4) | oblique quadrafoil |
| 11 | (4, -2) | oblique secondary astigmatism |
| 12 | (4, 0) | primary spherical |
| 13 | (4, 2) | vertical secondary astigmatism |
| 14 | (4, 4) | vertical quadrafoil |

(Beware the common slip of writing $j = 10$ for primary spherical:
by $j = (n(n+2)+m)/2$ the spherical mode $(4, 0)$ is **$j = 12$**, and
$j = 10$ is the oblique quadrafoil $(4, -4)$.  The table above mirrors
`analysis/zernike.py`'s module docstring exactly; verify any index
with `la.zernike_index_to_nm(j)` / `la.zernike_nm_to_index(n, m)`.)

### Decomposition

Given an OPD map $W(\rho, \theta)$ sampled on a 2-D pixel grid,
decomposition is a linear least-squares problem.  Let $A_{ij}$ be
the design matrix whose columns are the first $J$ Zernikes
evaluated at the pupil pixels, and $w_i$ the OPD samples inside
the pupil.  The Zernike coefficients $c_j$ satisfy

$$A^T A   c = A^T w$$

solved by Householder QR with column pivoting (LAPACK `gelsy`) for
numerical stability when the basis is ill-conditioned (sparse
pupils, near-aliased high orders).  LumenAiry wraps this in

```python
coeffs, names = la.zernike_decompose(
    opd_map, dx, aperture=10e-3, n_modes=21)
```

The returned `coeffs[j]` is in the units of `opd_map` (typically
metres).  With Noll normalisation the RMS contribution of mode
$j$ to the total RMS is exactly $|c_j|$:

$$\sigma_W^2 = \sum_j |c_j|^2 - c_0^2 \quad \text{(piston removed).}$$

This is the *variance budget* identity that makes Zernike
decomposition so useful for design analysis: kill the largest
$|c_j|$ first.

**The graphic-equalizer picture.**  Zernikes are to a wavefront what
a graphic equalizer is to sound: each coefficient $c_j$ is one slider
controlling one independent *kind* of distortion (defocus, coma,
astigmatism, spherical, ...).  Because the modes are orthonormal, the
total RMS wavefront error is just the quadrature sum of the sliders
($\sigma_W = \sqrt{\sum_j c_j^2}$, the identity above) -- no
cross-talk, no double counting.  So "fix the lens" becomes the
concrete instruction: read off which slider is largest and push it
down.  That single property -- a 2-D pupil map collapsed to a handful
of independent, physically-named, quadrature-summable numbers -- is
why every aberration spec sheet is written in Zernikes.

Reconstruction is the matrix-vector product $W = A c$:

```python
W_recon = la.zernike_reconstruct(coeffs, dx, shape=W.shape,
                                  aperture=10e-3)
residual = W - W_recon
```

The library exposes the design matrix directly via
`la.zernike_basis_matrix(n_modes, X, Y, pupil_radius)` for users
who want to roll their own fitting (e.g. weighted least squares,
regularised fits).  This matrix is **cached** (LRU, keyed on a
content fingerprint of the grid) because it is rebuilt dozens of
times per finite-difference Jacobian during `design_optimize`.  Two
consequences: the returned `basis` / `pupil_mask` arrays are shared
and should be treated as **immutable** (copy before mutating), and if
you ever mutate a coordinate grid in place you must call
`la.clear_zernike_basis_cache()` to force a rebuild.

For common readouts you don't have to roll your own at all.  Two
built-in conveniences on top of the fit:

* `coeffs, names, residual, rms = la.zernike_decompose(opd, dx,
  aperture, return_residual=True)` hands back the 2-D residual map and
  its RMS in one call -- the higher-order content the requested modes
  could not absorb.
* `mag, theta = la.astigmatism_mag_angle(coeffs)` reduces the two
  astigmatism coefficients ($c_3$ oblique, $c_5$ vertical) to a single
  magnitude $\sqrt{c_3^2 + c_5^2}$ and a principal-axis angle
  $\tfrac{1}{2}\,\mathrm{atan2}(c_3, c_5)$ -- the form a lab actually
  reports astigmatism in.

### Fitting on annular or non-circular apertures

The orthonormality identity above is on the *full* unit disk.  For
an annular pupil (telescope with central obscuration) or a
hard-clipped square pupil, the Zernike basis is no longer
orthogonal -- the fit still works, but the coefficients no longer
have a clean variance interpretation, and adjacent coefficients
become correlated.

Two practical workarounds:

1. **Re-orthogonalise** the Zernike basis over the actual pupil
   shape (Gram-Schmidt).  This produces the
   "annular Zernikes" of Mahajan; LumenAiry does not ship a
   built-in for these but `zernike_basis_matrix` plus a hand-rolled
   Gram-Schmidt is a 10-line addition.
2. **Mask first, fit later.**  Pass the OPD map with `NaN` outside
   the actual aperture; `zernike_decompose` drops NaN rows from
   the design matrix.  Coefficients now mix because the basis is
   non-orthogonal on the masked support, but the *reconstruction*
   is still least-squares-best.  Adequate for annular obscurations
   under ~30%.
3. **Weight the fit.**  Pass `weighting=W` (a per-pixel non-negative
   array matching `opd_map`) to `zernike_decompose`; each pupil row of
   the design matrix and OPD sample is scaled by $\sqrt{w_i}$, the
   canonical weighted-least-squares transform.  Use it to down-weight
   an obstruction or noisy edge ring without hard-masking it, or to
   weight by the pupil intensity $|E|^2$ so the fit honours where the
   light actually is.

`zernike_decompose` also takes a `normalization=` kwarg:
`'OSA'`/`'Standard'` are the orthonormal default (RMS contribution =
$|c_j|$); `'Noll'` flips the sign of the sine-like ($m < 0$) modes
relative to OSA but keeps the same magnitudes (so RMS sums are
unchanged); `'Fringe'` raises `NotImplementedError` (different mode
set and peak-value-1 polynomials, not a per-mode rescale of OSA).

### Comment on the LumenAiry-Zemax pupil grid

For cross-library validation against Zemax's `WavefrontMap`
analysis, use `la.zemax_pupil_grid(N=512)` to generate the exact
Cartesian sample points Zemax uses, then pass them through
`eval_image_plane_wfe`'s `pupil_grid` kwarg.  This eliminates the
KDTree-nearest-neighbour interpolation noise that otherwise floors
inter-library WFE comparisons at 5-10% of RMS.  The Chebyshev /
Gauss-Lobatto preset `la.chebyshev_pupil_grid` is the equivalent
for OPDPy-side comparisons.

## 4. Spot diagrams, encircled energy, Strehl

After Zernike decomposition the WFE is fully characterised; the
next step is to convert it into image-quality figures of merit
that map onto observable system performance.  Three families
dominate: spot diagrams (geometric), encircled energy
(geometric-or-diffractive), and Strehl ratio (purely
diffractive).

### Spot diagrams: ray dispersion at the image

The simplest is the spot diagram -- the cloud of $(x, y)$
intercepts on the image plane of a uniform pupil-grid ray bundle.
Two summary statistics from the cloud:

* **Spot RMS** -- the second-moment radius
  $\sigma_{\rm spot} = \sqrt{\sigma_x^2 + \sigma_y^2}$ where
  $\sigma_x$ is the standard deviation of the spot's $x$ positions
  (weighted by ray intensity, if applicable).  Useful for
  diffraction-limited spec sheets: a spot RMS at or below
  $\lambda f / D$ (the Airy radius) means the system is
  *probably* diffraction-limited at that field point.
* **Spot GEO** -- the geometric encircled-energy radius at 100%
  enclosed power; the smallest circle containing every ray in the
  bundle.  More pessimistic than RMS; sensitive to outlier rays
  in the corners of the pupil.

Spot diagrams are *geometric*: they neglect diffraction.  At
F-numbers slow enough that the diffraction spot is smaller than
the ray-blur, that's fine; at fast F-numbers the geometric spot
underestimates the actual image size by a factor that depends on
how the Airy core widens under aberration.

### Encircled energy: the diffraction-aware ratio

The encircled-energy curve is the fraction of total irradiance
within radius $r$ of the chief image point, as a function of $r$:

$$\mathrm{EE}(r) = \frac{\int_0^r I(\rho)   2 \pi \rho   d\rho}{\int_0^\infty I(\rho)   2 \pi \rho   d\rho}.$$

For a diffraction-limited circular aperture $\mathrm{EE}(r_{\rm Airy}) = 0.84$;
for an aberrated system the same radius captures less.  EE is the
ratio plotted by Zemax's "Diffraction Encircled Energy" analysis
and is what spec sheets quote as "EE_80 = X um" (the 80%-enclosed
radius).

LumenAiry computes EE from a complex field $E(x, y)$ via the
`radial_power_bands` helper plus a normalisation:

```python
import numpy as np, lumenairy as la

# Build a list of trial radii from 0 to a few Airy radii
r_airy = 1.22 * wavelength * focal_length / aperture_m
radii = np.linspace(0, 5 * r_airy, 200)
P = la.radial_power_bands(E_focal, dx, radii)
EE = P / P[-1]                      # normalise to total power
r_80 = radii[np.argmin(np.abs(EE - 0.80))]
print(f"80%-enclosed radius: {r_80*1e6:.2f} um  ({r_80/r_airy:.2f} Airy)")
```

### Strehl ratio: three flavors

The Strehl ratio is *the* single-number quality figure for
diffraction-limited design: the peak intensity of the actual PSF
divided by the peak intensity of a diffraction-limited PSF on the
same aperture.  A Strehl of 1.0 is diffraction-limited; 0.8 is
"essentially diffraction-limited" (the Marechal criterion); 0.5 is
"useful for most laser applications"; below 0.2 imaging quality
falls off rapidly.

**What it physically means.**  Strehl is just *how bright the real
focal spot is compared to a flawless one*: a Strehl of 0.8 means you
kept 80% of the ideal peak brightness, and the aberrations smeared
the missing 20% out into the wings.  The three variants below are
three ways to estimate that brightness: **(a)** build both spots and
divide -- the most direct, but fooled when the spot wanders off-centre;
**(b)** a back-of-envelope from the RMS wavefront error -- great for a
quick gut check; **(c)** an exact integral over the pupil phase -- the
trustworthy one when you actually have the phase map.

LumenAiry ships three variants because each has its own
applicability and its own failure mode.

**(a) Peak-ratio Strehl** -- the literal definition.  Compute
both PSFs, take their ratios at the geometric chief-ray landing,
normalise to equal total power.

```python
S = la.strehl_ratio(E_focal_aberrated, E_focal_ideal, dx)
```

Failure mode: at high coma the aberrated PSF peak no longer sits
on the chief ray; `strehl_ratio` uses each PSF's maximum, so for
strongly displaced peaks it understates the Strehl.  Best used
for axisymmetric residuals.

**(b) Marechal Strehl** -- the closed-form small-aberration
expression
$S \approx \exp(-(2 \pi \sigma)^2)$, with $\sigma$ the RMS WFE
in waves.  This is the standard Maréchal exponential
approximation; `strehl_marechal`'s own docstring states it is valid
for $\sigma \ll 1$, **typically $\sigma < 0.1$ waves**, and
recommends `strehl_phase_integral` / `strehl_ratio` beyond that.
(Historically the linear Maréchal form is $S \approx 1 - (2\pi\sigma)^2$;
the exponential form here resums that into a non-negative estimate.
The code does not claim a validated extended regime past $\sim 0.1$
waves, so neither do we.)

```python
S = la.strehl_marechal(rms_waves)
```

Failure mode: monotonically decreasing with $\sigma$, so for
$\sigma \gtrsim 0.1$–$0.2$ waves it keeps marching toward $S \to 0$
while the true Strehl plateaus near $0.1$ (the speckle-limited
floor).  Do not use it as a quantitative figure beyond the Marechal
regime.

**(c) Phase-integral Strehl** -- the exact small-aberration
formula from Born & Wolf 9.1.10:

$$S = \left| \frac{\int A(x, y)   e^{i \phi(x, y)}   dA}{\int A(x, y)   dA} \right|^2$$

where $A = |{\rm pupil}|$ and $\phi = \arg({\rm pupil})$.  This is
the *exact* expression for the on-axis peak of the diffraction PSF
when only the pupil-phase aberration is varied; it bypasses the
peak-finding bias of method (a) entirely.

```python
S = la.strehl_phase_integral(pupil_complex)
```

The pupil amplitude defines the aperture (0 outside, 1 inside);
the phase carries the WFE in radians.  This is the recommended
quick-look Strehl for any pupil whose amplitude is constant
inside the aperture.

### When each variant is preferred

| Method | Best for | Avoid when |
|---|---|---|
| `strehl_ratio` (peak ratio) | Symmetric aberrations (spherical, defocus) | Strong coma or off-axis fields where peak shifts |
| `strehl_marechal` | Quick RMS-to-Strehl sanity check, $\sigma < 0.1$ wv | $\sigma \gtrsim 0.1$ wv; marches to 0 past the floor |
| `strehl_phase_integral` | Any pupil with known $\phi(x,y)$, any aberration | Pupils with structured amplitude (apodised) |

In design optimisation the loop is usually:

1. Pupil phase $\phi$ comes from `eval_image_plane_wfe` ->
   `zernike_decompose` -> reconstruct over the pupil grid.
2. Strehl prediction via `strehl_phase_integral` (the wave-faithful
   target for the merit function).
3. Verify against a full PSF (`compute_psf` -> `strehl_ratio`)
   periodically to catch any disagreement.

The Marechal form is mostly for documentation; the merit-function
machinery in [[Function-Reference-Optimization]] uses the
phase-integral form when the pupil aberration is available.

> **For vector / Jones fields**, the scalar `strehl_*` functions
> above collapse the polarisation.  Use `strehl_vector(Ex, Ey, Ez=None,
> *, reference=...)` for a polarisation-aware peak-intensity Strehl
> over the total vector intensity $|E_x|^2 + |E_y|^2 + |E_z|^2$ (the
> `reference` diffraction-limited field tuple is *required*), and
> `coupling_efficiency_vector(...)` for the vector mode-overlap
> efficiency into a target Jones mode.  Both reduce exactly to their
> scalar counterparts when $E_y = E_z = 0$.

## 5. Off-axis Seidel and the Welford expansion

So far the wavefront error has been characterised at a single
field point.  Real systems vary aberration content across the
image plane, and the off-axis behaviour follows a well-defined
polynomial dependence on field angle.  This is the regime where
the *Seidel coefficients* live.

### Seidel sums in third-order theory

Hopkins' third-order theory (Welford ch. 7) expresses the
wavefront error of a centred axisymmetric system as a polynomial
in three variables: pupil radius $\rho$, pupil azimuth $\theta$,
and chief-ray field height $\sigma$ (angular for an object at
infinity, linear in metres for finite conjugates).  Up to third
order in the small parameters, **in strict Welford σ-explicit
form**,

$$W(\rho, \theta; \sigma) = \tfrac{1}{8} S_1^\text{W} \rho^4 + \tfrac{1}{2} S_2^\text{W} \sigma \rho^3 \cos\theta + \tfrac{1}{2} S_3^\text{W} \sigma^2 \rho^2 \cos^2\theta + \tfrac{1}{4} S_3^\text{W} \sigma^2 \rho^2 + \tfrac{1}{4} S_4^\text{W} \sigma^2 \rho^2 + \tfrac{1}{2} S_5^\text{W} \sigma^3 \rho \cos\theta.$$

(The fourth term $\tfrac{1}{4} S_3^\text{W} \sigma^2 \rho^2$ is the
field-curvature DC companion to astigmatism, Welford eq. 7.11; it is
present in the shipping `seidel_wfe` but is sometimes dropped in
textbook quotations of the third-order polynomial.)

LumenAiry's `seidel_coefficients` returns the **σ-absorbed**
form where $S_2^\text{Lum} = \sigma S_2^\text{W}$,
$S_3^\text{Lum} = \sigma^2 S_3^\text{W}$,
$S_5^\text{Lum} = \sigma^3 S_5^\text{W}$, and $S_4^\text{Lum} = S_4^\text{W}$ (Petzval has no chief-ray dependence so no
absorption).  In that absorbed form `seidel_wfe` evaluates the
**six-term** Hopkins / Welford expansion

$$W(\rho, \theta) = \tfrac{1}{8} S_1 \rho^4 + \tfrac{1}{2} S_2 \rho^3 \cos\theta + \tfrac{1}{2} S_3 \rho^2 \cos^2\theta + \tfrac{1}{4} S_3 \rho^2 + \tfrac{1}{4} S_4 H^2 \rho^2 + \tfrac{1}{2} S_5 \rho \cos\theta,$$

where $H$ is the **Lagrange invariant** carried in the
`seidel_coefficients` result under the key `'lagrange_invariant'`.
Two things in this form are easy to miss and both are in the shipping
code:

* The astigmatism term $\tfrac{1}{2} S_3 \rho^2 \cos^2\theta$ has a
  rotationally-symmetric **field-curvature DC companion**
  $\tfrac{1}{4} S_3 \rho^2$ (Welford eq. 7.11).  Astigmatism never
  comes alone -- it always drags a defocus offset with it.
* The Petzval term is scaled by $H^2$, **not** $\sigma^2$.  These
  coincide ($H^2 = \sigma^2 f_{\rm eff}^2$) only in the small-angle,
  infinite-conjugate limit; for finite conjugates or stop-shifted
  systems $H^2$ is the right invariant and bare $\sigma^2$ is
  dimensionally wrong.

See
[[Physics-V-Ray-Optics-and-Paraxial#math-the-hopkins--welford-expansion]]
for the convention rationale and the per-surface
$A_m, A_c, h, \Delta(u/n)$ inputs from which both forms are
computed.  (Note the double hyphen in the anchor -- GitHub turns the
` / ` in the "Hopkins / Welford" heading into `--`.)

The five Seidel sums encode:

* $S_1$ -- primary spherical aberration (field-independent).
* $S_2$ -- coma (linear in field).
* $S_3$ -- astigmatism (quadratic in field).
* $S_4$ -- Petzval field curvature (quadratic in field, no
  $\theta$ dependence).
* $S_5$ -- distortion (cubic in field, linear in $\rho$).

**What each one does to your image** (the picture behind the math):

* **Spherical ($S_1$)** -- the rim rays focus shorter than the
  centre rays, so even a perfectly on-axis point grows a soft halo;
  the sharpest "focus" is a compromise plane, never a true point.
* **Coma ($S_2$)** -- off-axis points smear into little comet tails
  (hence the name), brighter at the head, fanning toward or away from
  the axis.
* **Astigmatism ($S_3$)** -- a single point becomes a short line that
  rotates 90° as you rack through focus (radial line on one side of
  focus, tangential on the other, a blur disk in between).
* **Field curvature ($S_4$)** -- the sharp image lands on a curved
  bowl, not your flat sensor, so the centre and the corners can't both
  be in focus at once.
* **Distortion ($S_5$)** -- every point stays sharp, but straight
  lines bow (barrel or pincushion); it's a geometry error, not a
  blur.

For a given surface, the per-surface Seidel contribution is a
function of the paraxial heights and angles at that surface
(Welford ch. 8); the total $S_i$ is the sum over surfaces.  In
LumenAiry, **`seidel_coefficients` returns a 2-tuple
`(result_dict, abcd)`** -- always unpack it before indexing (indexing
the bare tuple with `['total']` raises `TypeError`):

```python
seidel, abcd = la.seidel_coefficients(surfaces, wavelength,
                                       field_angle=0.05)  # 50 mrad
print(seidel['total'])    # {'S1': ..., 'S2': ..., ...}
print(seidel['S1'])       # per-surface array, shape (n_surfaces,)
print(seidel['lagrange_invariant'])  # H, used by seidel_wfe's S4 H^2
```

The per-surface array lets you identify which surface is
contributing to which aberration -- the standard "which knob
moves what" intuition that drives manual lens optimisation.

### Sagittal vs tangential foci

The astigmatism term $S_3 \sigma^2 \rho^2 \cos^2\theta$ does not
just defocus the image; it focuses *differently* along the two
meridians.  With the chief ray tilted in the $+y$ (meridional)
plane, the $\cos^2\theta$ factor is **maximal on the tangential
(meridional) meridian $\theta = 0, \pi$** and **zero on the sagittal
meridian $\theta = \pi/2, 3\pi/2$** -- so the tangential rays (the fan
in the meridional plane, spread along $y$) feel the full astigmatic
power while the sagittal rays (the fan perpendicular to it, spread
along $x$) do not.  This is exactly the
sagittal-fan-along-$x$ / tangential-fan-along-$y$ convention that
`field.py` traces.  An astigmatic field point therefore shows two
distinct axial foci, with the tangential focus closer to the lens by

$$\Delta z_{T} = \frac{(S_3 + S_4 / 2)   \sigma^2   d_{\rm img}^2}{n_{\rm img}   r_{\rm pup}^2}$$

(Welford eq. 7.34), with $n_{\rm img}$ the refractive index of
the image-space medium (the $n$ factor is often absorbed into
the conventional definition of $S$; carry it explicitly when
imaging in oil or any medium with $n_{\rm img} \neq 1$); and
the sagittal focus closer still by an
amount $S_4$ alone produces.  Between the two foci lies the *medial*
focus, where the geometric spot is round but defocused.  Each focus
has its own field curvature, sweeping out two paraboloids -- the
*Petzval surface* (for the medial focus) and two displaced
field-curving surfaces for sagittal and tangential.

Detection: run `seidel_field_sweep` (Section below) and plot
$S_3$ and $S_4$ vs. field angle.  If $S_3$ exceeds $S_4 / 4$, you
have meaningful astigmatism; design tip is to add weight to the
$S_3$ channel in the optimisation merit.

### Petzval and distortion

The Petzval field curvature $S_4$ is determined by the *Petzval
sum* $\sum_k \phi_k / n_{k-1} n_k$ (curvatures and refractive
indices), summed over the prescription surfaces.  It is
*field-independent* in the sum but contributes a $\sigma^2 \rho^2$
term to the WFE that is quadratic in field.  Because $S_4$
depends only on glass and curvature, not on the lens spacing or
stop position, it is the hardest of the five Seidels to drive to
zero with a single doublet -- which is why most field-flattened
designs use one element of negative power (lowering Petzval) and
several positive elements (recovering EFL).

Distortion ($S_5$, cubic in field, linear in $\rho$) is special
because it does *not* blur the image -- it just shifts each field
point by an amount depending on $\sigma^3$.  The geometric image is
still sharp, but a square grid maps to a barrel- or pincushion-
distorted rendering.  LumenAiry's `seidel_wfe` reconstructs the
full Hopkins polynomial including $S_5$; the rectangular
"distortion" you see in a Zemax distortion map is the
$\sigma^3$-linear piece.

In practice the linear-in-$h$ Petzval piece of distortion is
sometimes lumped separately from the cubic-in-$h$ pure distortion
("third-order distortion") for accounting purposes.  When
optimising a designer for low distortion the right merit is the
*deviation* between the actual chief-ray landing and the linear
extrapolation from on-axis; you build that from real chief-ray
landings traced with `la.trace` (or read $S_5$ vs field directly out
of `seidel_field_sweep`).  Note `field_aberration_sweep` is **not**
the distortion tool -- it reports sagittal/tangential focus shifts and
astigmatism, the field-curvature companion, not distortion.

### Field sweeps: the wave-tracer view

The function

```python
import numpy as np
field_angles = np.linspace(0, 0.1, 11)   # 0 to 100 mrad field angle
result, abcd = la.seidel_field_sweep(
    surfaces, wavelength=1.31e-6, field_heights=field_angles)
```

(`field_heights` is the kwarg name — for an object at infinity
the values are interpreted as angles in radians; for finite
conjugates they are lateral object-plane heights in metres).
Like `seidel_coefficients`, `seidel_field_sweep` returns a 2-tuple
`(result, abcd)` (the snippet above unpacks it correctly).  The
`result` dict carries `'S1'..'S5'` as per-surface arrays of shape
`(n_surfaces, n_fields)`, `result['total']` as a dict of
`(n_fields,)` total-over-surface curves, plus `'y_chief'`
`(n_surfaces, n_fields)`, `'y_marginal'`, `'field_heights'`,
`'labels'`, and `'stop_index'`.  Plotting `result['total']['S3']`
and `result['total']['S4']` vs `field_angles` is the canonical
"where does astigmatism dominate over Petzval?" plot used during the
field-flattening stage of design optimisation.

A real-ray companion `field_aberration_sweep(system, wavelength,
fields_deg, *, semi_aperture=None, dz_search=None, n_z=51, n_fan=15)`
does the same astigmatism / field-curvature scan with a full ray
trace per field point (no third-order assumption).  Note its field
argument `fields_deg` is in **degrees**, and it returns a
`FieldAberrationSweep` carrying `sagittal_focus_shift`,
`tangential_focus_shift`, `astigmatism`
(= sagittal − tangential focus shift), and the paraxial
`petzval_radius` -- it is the real-ray companion to
`seidel_field_sweep` **for astigmatism and field curvature**, not for
distortion, and it does not produce chief-ray clouds or generic WFE
statistics.  Use Seidel sweeps for fast survey work, the real-ray
sweep for high-precision astigmatism / Petzval validation.

### Reconstructing W from S_i

The `seidel_wfe` helper reconstructs the third-order WFE from a
Seidel-sum dict:

```python
seidel, abcd = la.seidel_coefficients(surfaces, wavelength,
                                       field_angle=0.05)
rho_grid = np.linspace(0, 1, 64)
theta_grid = np.linspace(0, 2 * np.pi, 96)
RHO, THETA = np.meshgrid(rho_grid, theta_grid)
W_third_order = la.seidel_wfe(seidel, RHO, THETA)
```

(`seidel` here is the unpacked result dict -- it carries the
`'field_angle'` and `'lagrange_invariant'` metadata that `seidel_wfe`
needs to scale the $S_4 H^2$ Petzval term.  Passing the bare
2-tuple instead misbehaves.)

Compare $W_{\rm third order}$ to the full ray-traced
$W$ (`eval_image_plane_wfe`); the residual is the higher-order
aberration content that third-order theory misses.  For a typical
fast singlet the residual is mostly higher-order spherical, clearly
visible in a Zernike decomposition as the rotationally-symmetric
spherical series $c_{12}$ (primary), $c_{24}$ (secondary, 5th-order),
$c_{40}$ (tertiary, 7th-order).  (The spherical modes are the $(n, 0)$
Zernikes: defocus $c_4$, then $c_{12}, c_{24}, c_{40}$ -- *not*
$c_{10}/c_{20}/c_{35}$, none of which are rotationally symmetric.)

## 6. The LG aberration tensor: phase-space view of off-axis aberrations

Seidel theory, however convenient, is a *paraxial* construction:
its accuracy degrades as the system approaches the wave-optics
regime, and it carries no information about diffraction.  The LG
aberration tensor is the wave-optics generalisation: a closed-form,
modal expansion of the diffraction integral whose indices
correspond one-for-one to the named Seidel/Zernike aberrations.

### Concept

**Why bother, when Seidel already names these aberrations?**  Seidel
theory is a Taylor expansion of *ray geometry* -- it knows nothing
about diffraction and quietly fails at fast f-numbers or anywhere near
a focus (a caustic), where ray density blows up.  The LG aberration
tensor recovers the **same named aberrations** (spherical, coma,
astigmatism, ...) but computes them straight from the diffraction
integral, so it stays honest exactly where Seidel lies.  The price is
a one-time polynomial fit of the system; after that, each field point
is cheap (comparable to a single ray trace).  Reach for it when your
design is fast, near-diffraction-limited, or has output planes sitting
on a caustic.

The wave-optical propagator through a prescription (full theory in
[[Physics-VII-Phase-Space-and-Asymptotic]]) admits a closed-form
expansion when the source, pupil, and output fields are written in
Laguerre-Gaussian bases:

$$\mathrm{LG}_{p, \ell}(x, y; w) = N_{p, \ell}   (\sqrt{2}/w)^{|\ell|} (x + i   {\rm sgn}(\ell) y)^{|\ell|} L_p^{|\ell|}(2 r^2 / w^2)   e^{-r^2 / w^2}$$

with $r^2 = x^2 + y^2$ and $L_p^{|\ell|}$ the associated Laguerre
polynomial.  The leading-order asymptotic propagator (Maslov's
saddle-point evaluation) reduces the diffraction integral to a
Wick-contracted Gaussian moment in the modal variables.  Project
onto the output LG basis and the result is an *aberration tensor*

$$L_{k, n}(\sigma) = \sum_m b_m T_{k; n, m}$$

with row index $k = (p, \ell)$ the output LG mode, column index
$n$ the source LG mode, and contraction over the pupil-LG
amplitude $b_m$.  The non-trivial physics is that the row index
maps directly onto the classical aberration names:

| Output LG $(p, \ell)$ | Classical name |
|---|---|
| (0, 0) | piston / Strehl |
| (1, 0) | defocus |
| (2, 0) | primary spherical |
| (3, 0) | secondary spherical |
| (0, $\pm 1$) | tilt (image shift) |
| (1, $\pm 1$) | coma |
| (2, $\pm 1$) | secondary coma |
| (0, $\pm 2$) | astigmatism |
| (1, $\pm 2$) | secondary astigmatism |
| (0, $\pm 3$) | trefoil |

The mapping is the **asymptotic-limit identification**: in the
short-wavelength / paraxial limit where Wick-moment contractions
collapse Gaussian-LG matrix elements to the Hopkins-Welford
Seidel coefficients, $|L_{(p,\ell), n}|^2$ aligns with the
classical aberration of the same $(p, \ell)$ name.  Outside that
limit the alignment is qualitative — LG modes have full-plane
radial support with Gaussian envelopes, while Zernike modes are
disk-supported polynomials; the two diagonalise different
operators.  In particular don't expect $(1, 0)$ to *literally*
reduce to $\rho^2$ inside the pupil; it reduces to the
Gaussian-weighted moment that, when contracted, gives the
defocus Seidel coefficient.  Driving $|L_{(2, 0), 0}|^2$ to zero
in the merit function still suppresses on-axis primary
spherical aberration without ever computing a spot diagram or a
Strehl ratio.

### Polynomial fit of the canonical map

The asymptotic kernel uses a Chebyshev tensor-product fit of two
quantities derived from the system trace:

* $\Phi(s_2, v_2)$ -- the optical path from a representative source
  region to the image-plane point $s_2$, parameterised by output
  position $s_2$ and exit-pupil direction cosine $v_2$.
* $s_1(s_2, v_2)$ -- the back-map from output to source, telling
  you which source-plane point a given $(s_2, v_2)$ pair came from.

The fit is built by

```python
fit = la.fit_canonical_polynomials(
    prescription, wavelength=1.31e-6,
    source_box_half=50e-6,    # m, source-plane sampling half-width
    pupil_box_half=0.05,       # direction-cosine sampling half-width
    n_field=8, n_pupil=8,      # 8x8x8x8 Chebyshev-node grid
    poly_order=6,              # total-degree truncation
)
print(f"RMS Phi residual: {fit.res_phi_rms_waves:.2e} waves")
```

Typical residuals are sub-microwave on a well-conditioned
refractive design.  The fit is a one-shot artifact: build it once,
reuse it across many image-point evaluations.

### Evaluating the tensor

```python
result = la.aberration_tensor(
    fit,
    s2_image=(0.0, 0.0),         # on-axis chief image
    source_point=(0.0, 0.0),     # on-axis source
    output_modes=[(0, 0), (1, 0), (2, 0),
                  (0, 1), (0, -1), (1, 1), (1, -1),
                  (0, 2), (0, -2), (0, 3), (0, -3)],
    w_s=50e-6,                    # source-plane waist
    w_p=0.05,                     # pupil waist
)

L = result.L          # shape (n_output, n_source)
for k_out, l in zip(result.output_modes, L[:, 0]):
    name = la.lg_seidel_label(*k_out)
    print(f"{name:>15s} = {abs(l):.3e}  (arg {np.angle(l):+.3f} rad)")
```

The result reveals which named aberrations are non-negligible
*as the diffraction integral sees them*, not as third-order
paraxial theory predicts.  Driving the same combination of
$|L_{k, 0}|^2$ to zero through a `LGAberrationMerit` term (see
[[Function-Reference-Optimization]]) gives diffraction-limited
designs that Seidel sums alone cannot identify -- they are
caustic-safe and wave-faithful at evaluation cost comparable to a
ray trace.

### Connection to the Maslov-method propagator

The asymptotic-propagator dual to the LG tensor is
`propagate_modal_asymptotic` (closed-form 2-D output field) and
`apply_real_lens_maslov` (direct-quadrature 2-D output field).
Both use the same `CanonicalPolyFit` machinery; both are
caustic-safe (no $1/J$ blowups); both support a JAX twin
(`apply_real_lens_maslov_jax`) for autodiff design optimisation.
The full derivation lives in
[[Physics-VII-Phase-Space-and-Asymptotic]] -- this section is a
preview pointer.

The relevant computational identity: in the
`apply_real_lens_maslov` path, the output field is

$$E(s_2) = \int E_{\rm in}(s_1(s_2, v_2))   e^{2 \pi i   \Phi(s_2, v_2)}   |\det(\partial s_1 / \partial v_2)|   d^2 v_2,$$

quadratured in $v_2$ on the same Chebyshev nodes as the fit.  In
the `aberration_tensor` path, the LG modal expansion turns this
into a Wick-moment sum that runs ~10^3-10^4 times faster per
output pixel and produces interpretable Seidel-named outputs.

**Locating the caustics that motivate all this.**  To find *where*
along a prescription the geometric approximation breaks -- and thus
where you actually need the Maslov propagator -- use
`la.caustic_diagnostic(prescription, wavelength, ...)`.  It traces a
small ray fan, evaluates the geometric Jacobian determinant
$\det(\partial s_{\rm out} / \partial s_{\rm in})$ at a grid of
$z$-planes, and returns a `CausticDiagnostic` with the raw `det_J`
curve, the `caustic_z` crossings (where `det_J` flips sign -- the
on-axis sagittal/tangential foci), and the integer `maslov_index`
(total sign flips, the count of $-\pi/2$ phase jumps the Maslov
propagator adds).  `la.plot_caustic_diagnostic(diag)` plots `det_J`
and the chief-ray height vs $z$ with the crossings and surface
positions annotated.  This is the concrete tool behind the argument
"Seidel is paraxial and aliases near a caustic; switch to the Maslov
path there."

### Why the LG basis and not Zernikes?

A natural question: if Zernikes are already orthonormal on the
unit disk and have a clean classical aberration interpretation
(Section 3), why introduce a second, *different* modal basis for
the asymptotic propagator?

The answer is computational, not physical.  The Maslov integral
has the form

$$E(s_2) = \int \mathrm{polynomial}(v_2) \times e^{-(\eta_x^2 + \eta_y^2) M_{ij}}   d^2 \eta$$

after the source / pupil amplitudes have been expanded in modes
and the integration variable rescaled by the envelope-stationary
shift.  Gaussian-weighted integrals on the full plane have a
clean *Wick-contraction* closed form -- you can compute
$\int x^a y^b e^{-x^2 M_{ij}}   d^2 x$ analytically as a sum of
products of the covariance entries.  *That* is what
`gaussian_moment_2d` / `gaussian_moment_table_2d` evaluate.

The Laguerre-Gaussian basis is the natural polynomial-times-
Gaussian basis on the plane.  It has a Gaussian envelope
$e^{-r^2/w^2}$ baked in, so when you expand
$E_{\rm in}(s_1)$ in LG modes,

$$E_{\rm in}(s_1) = \sum_n a_n N_n   \mathrm{poly}_n(s_1)   e^{-s_1^2 / w_s^2},$$

the Gaussian envelope merges into the Gaussian weight of the
Maslov integrand, leaving a *polynomial* integrand that the
Wick-moment machinery evaluates in closed form.  Zernikes do not
have this structure -- they live on a *disk*, not on the full
plane, and they multiply a *hard-edged* aperture rather than a
soft Gaussian.  Plugging Zernikes into the Maslov integral would
mean truncating to the unit disk, which kills the closed-form
moment identity.

The two bases are complementary, not redundant:

* **Zernikes:** orthonormal on the hard-aperture pupil; cleanest
  for analysing measured / ray-traced WFE maps where the pupil
  is a sharp boundary.
* **Laguerre-Gaussians:** orthonormal on the full Gaussian-
  weighted plane; cleanest for the closed-form Wick-moment
  expansion that drives the asymptotic propagator.

Both reproduce the same Seidel aberration names through (n, m) /
(p, ell) re-labelling.  Use Zernikes for WFE *analysis* (Section 3)
and LG for diffraction-integral *evaluation* (this section and the
phase-space chapter).

### Off-axis evaluation and the LG aberration tensor

The most powerful use of the LG tensor is at multiple field
points.  Build the fit once, then evaluate the tensor at the
chief-ray landing of each field point of interest:

```python
fit = la.fit_canonical_polynomials(prescription, wavelength)
s2_centre = (fit.s2x_centre, fit.s2y_centre)  # fit's image-plane anchor

# Sweep across object-plane field points
field_points = [(0, 0), (1e-3, 0), (0, 1e-3), (1e-3, 1e-3)]
for src in field_points:
    # Evaluate the tensor at the fit's centre image with this source
    # point.  The envelope-stationary solve inside aberration_tensor
    # lands the chief ray for `src` itself -- exactly how
    # aberration_summary anchors its own tensor (no separate chief-ray
    # trace needed).
    result = la.aberration_tensor(
        fit, s2_image=s2_centre, source_point=src,
        w_s=50e-6, w_p=0.05)
    # Read out per-aberration magnitudes at this field
    for k, l_k in zip(result.output_modes, result.L[:, 0]):
        print(f"{src!r}  {la.lg_seidel_label(*k):>10s}  |L|={abs(l_k):.3e}")
```

(If you do need the explicit chief-ray landing for a field point --
e.g. to compute distortion -- build a chief-ray bundle and call
`la.trace(rays, surfaces, wavelength)`, then read the landing off the
returned `image_rays`.  There is no `trace_chief_ray` convenience
wrapper.)

The tensor captures field dependence the same way Seidel sums do
(astigmatism scales as $\sigma^2$, coma as $\sigma$, etc.) but
without the third-order assumption -- the polynomial fit's
total-degree controls the order to which aberrations are
resolved.  This is what `aberration_summary` aggregates:

```python
summ = la.aberration_summary(
    prescription, wavelength,
    source_point=(0, 0),
    include_lg_tensor=True,
    output_modes=[(0, 0), (1, 0), (2, 0),
                  (0, 1), (1, 1), (0, 2)],
)
print(la.format_aberration_summary(summ))
```

The format helper prints both legs side-by-side: Seidel sums
(third-order paraxial) and LG tensor entries (full diffraction-
integral aberration content).  In the diffraction-limited regime
the two agree; outside it they diverge, and the LG tensor is the
trustworthy half.

## See also

* [[Physics-V-Ray-Optics-and-Paraxial]] -- chief-ray formalism,
  ABCD matrices, paraxial focus.
* [[Physics-VII-Phase-Space-and-Asymptotic]] -- full derivation of
  the Maslov method, GBD, HFPI, MHS, and the LG-tensor underpinnings.
* [[Theory-and-Conventions]] -- the sign conventions and SI units
  used throughout LumenAiry.
* [[Phase-Conventions-and-Inter-Library-Comparison]] -- detailed
  alignment with Zemax / Optiland / rayoptics conventions.
* [[Function-Reference-Analysis]] -- `eval_image_plane_wfe`,
  `zernike_decompose`, `strehl_*`, `aberration_summary`.
* [[Function-Reference-Asymptotic]] -- the LG tensor and modal
  propagator entry points.
* [[Function-Reference-Optimization]] --
  `LGAberrationMerit`, `SphericalSeidelMerit`, `RMSWavefrontMerit`.

## Appendix: Welford Seidel-coefficient derivation

This appendix walks through the surface-by-surface derivation of
the third-order Seidel sums $S_1$ through $S_5$, following Welford
*Aberrations of Optical Systems* (Adam Hilger 1986) Chapter 8.
The goal is to make explicit the paraxial quantities the modern
`seidel_coefficients` implementation uses, and to nail down why
$S_4$ depends only on glass and curvatures (Petzval theorem).

### Paraxial setup

For each surface $k = 1, ..., N$ in a centred axisymmetric system,
define:

* $h_k$ -- the marginal-ray height at surface $k$.
* $u_k$ -- the marginal-ray slope after surface $k$.
* $\bar h_k$ -- the chief-ray height at surface $k$ (proportional
  to field angle).
* $\bar u_k$ -- the chief-ray slope after surface $k$.
* $n_k$ -- the refractive index of the medium *after* surface $k$
  (so $n_0$ is object space, $n_N$ is image space).
* $c_k$ -- the curvature ($1/R_k$) of surface $k$.

Define two paraxial invariants per surface (Welford eq. 8.10):

$$A_k = n_k (u_k + h_k c_k), \quad \bar A_k = n_k (\bar u_k + \bar h_k c_k).$$

These are the *refraction invariants*: $A_k$ and $\bar A_k$ are
unchanged across surface $k$ (by Snell's law at first order),
even though $u_k$ and $h_k$ are each refracted.

### The five surface contributions

Welford's third-order surface contributions (eq. 8.46-8.50) are:

$$S_1^{(k)} = -A_k^2   h_k   \Delta(u/n)_k$$

$$S_2^{(k)} = -A_k   \bar A_k   h_k   \Delta(u/n)_k$$

$$S_3^{(k)} = -\bar A_k^2   h_k   \Delta(u/n)_k$$

$$S_4^{(k)} = -\frac{H^2 c_k   \Delta(1/n)_k}{1}$$

$$S_5^{(k)} = -\bar A_k^3   h_k   \Delta(u/n)_k / A_k$$

with $\Delta(X)_k = X_k - X_{k-1}$ the change in quantity $X$
across surface $k$, and $H$ the Lagrange invariant
$H = n_k (u_k \bar h_k - \bar u_k h_k)$ (which by Snell's law is
the same after every surface -- a global constant of the system).

The total Seidel is the sum across surfaces:
$S_i = \sum_k S_i^{(k)}$.

### Petzval's theorem

Notice that $S_4^{(k)}$ involves only $c_k$ and $\Delta(1/n)_k$,
*not* $h_k$ or $u_k$.  Specifically,

$$S_4 = -H^2 \sum_k \frac{c_k (n_k - n_{k-1})}{n_k n_{k-1}}.$$

The sum is the *Petzval sum*: it depends only on the surface
curvatures and the index discontinuities, not on the spacings or
the position of the stop.  This is Petzval's theorem: the field
curvature of a centred system is determined by glass choice and
curvatures alone.  To flatten the Petzval surface, the design must
balance positive curvatures in high-index glass against negative
curvatures in low-index glass -- which is why field-flattened
designs (Petzval-corrected microscope objectives, retro-focus
camera lenses) always include at least one negative element.

### Where the Hopkins prefactors come from

The Hopkins/Welford expansion in Section 5 writes
$W = \tfrac{1}{8} S_1 \rho^4 + \tfrac{1}{2} S_2 \sigma \rho^3 \cos\theta + ...$.
The numerical prefactors $1/8$, $1/2$, $1/4$, $1/2$ come from
two sources:

1. **Coordinate normalisation.**  The Seidel sums are computed
   with $h$ and $\bar h$ in the *units of the lens prescription*
   (typically metres for tabletop optics).  The WFE polynomial
   uses *normalised* pupil radius $\rho$ -- which folds in a
   factor of $r_{\rm pup}^{-1}$ per power of $\rho$.
2. **The square of the OPL-to-WFE conversion.**  When the
   per-surface OPL gain is squared (because aberration enters as
   the *square* of the marginal-ray deviation), you pick up a 1/2
   for each squared coordinate.

The combination of (1) and (2) for the spherical term yields the
$1/8$ prefactor; for coma and astigmatism the prefactors land at
$1/2$.  Welford ch. 7 derives the prefactor algebra in full; the
`seidel_wfe` implementation hard-codes them as floating-point
constants.

### From per-surface to total: the canonical computation

In code, the canonical computation looks like:

```python
# After paraxial ray trace gives h, u, h_bar, u_bar per surface:
A     = n_k * (u_k     + h_k     * c_k)        # refraction inv
A_bar = n_k * (u_bar_k + h_bar_k * c_k)
H_inv = n_k * (u_k * h_bar_k - u_bar_k * h_k)  # Lagrange invariant
delta_u_n = (u_k / n_k) - (u_kminus1 / n_kminus1)

S1_k = -A**2     * h_k     * delta_u_n
S2_k = -A * A_bar* h_k     * delta_u_n
S3_k = -A_bar**2 * h_k     * delta_u_n
S4_k = -H_inv**2 * c_k     * delta_one_over_n
S5_k = -A_bar**3 * h_k     * delta_u_n / A
```

Summed over surfaces, this is exactly `la.seidel_coefficients`.
The numerical robustness gotchas (handling planar surfaces,
catalog vs. user-supplied indices, stop-at-non-vertex cases) are
delegated to the implementation; the equations above are the
clean third-order statement.

### Higher-order theory: where Seidel breaks

Third-order theory captures spherical aberration through fourth
order in $\rho$, coma through third order, astigmatism through
second order.  At fast F-numbers (below f/4 for a singlet) or
wide field angles (above 10 deg), the next-order terms become
non-negligible:

* *Fifth-order spherical* -- $\rho^6$ contribution; the
  rotationally-symmetric Zernike $(n, m) = (6, 0)$, OSA index
  $j = 24$ (verify with `la.zernike_nm_to_index(6, 0)`; $j = 22$ is
  the $(6, -4)$ mode, not spherical).  Visible on uncorrected fast
  singlets.
* *Linear coma* (true comatic shift) -- $\sigma \rho^5 \cos\theta$.
* *Cubic astigmatism* -- $\sigma^3 \rho^3$.

For these, Seidel theory is *systematically* under-counting --
fitting a Seidel sum to a real ray-traced WFE produces residuals
of a few percent that *can't* be removed by adjusting the
prescription, because the third-order model doesn't have those
modes.  The LG aberration tensor (Section 6) is the correct
generalisation: it captures aberration content to whatever order
the underlying Chebyshev fit resolves, and is the merit-function
target of choice for diffraction-limited design optimisation past
the third-order regime.
