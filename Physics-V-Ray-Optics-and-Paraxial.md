# Physics V: Ray Optics and Paraxial Design

> **Audience**: undergraduate Goodman / Saleh-Teich reader, now stepping
> from wave optics into geometric optics and back.  Same conventions as
> [[Theory-and-Conventions]]: `exp(-i*omega*t)`, SI units, right-handed
> coordinates with `+z` along the optical axis, $k = 2\pi/\lambda$.
>
> Ray direction is parametrised by **direction cosines**
> $(L, M, N)$ with $L^2 + M^2 + N^2 = 1$.  Optical path length is
> denoted OPL or OPD interchangeably and accumulated as $\sum_k n_k > \ell_k$ along the ray.

Ray optics is what wave optics looks like in the limit
$\lambda \to 0$.  This chapter develops the limit carefully, builds
LumenAiry's sequential ray tracer on top of it, then climbs back up
to ABCD matrices, pupils, and Seidel aberration coefficients --
the toolkit you'd use to do paraxial pre-design before any
wave-optics simulation.

---

## 1. Why rays? The eikonal limit

### Physical picture

A monochromatic scalar wave $E(\mathbf{r}) = A(\mathbf{r}) e^{i k_0 S(\mathbf{r})}$ has two real-valued components: an
**amplitude** $A(\mathbf{r})$ that says how bright the field is
at each point, and a **phase function** $k_0 S(\mathbf{r})$
that says where the wavefronts are.  The **eikonal** $S$ has
units of length and is the optical path length from some
reference plane to the point $\mathbf{r}$.

In a medium of slowly-varying refractive index $n(\mathbf{r})$,
plug the WKB ansatz into the Helmholtz equation
$(\nabla^2 + n^2 k_0^2) E = 0$.  Separate real and imaginary parts;
take the limit $k_0 \to \infty$ (equivalently $\lambda \to 0$).
The leading-order real part gives the **eikonal equation**:

$$
|\nabla S(\mathbf{r})|^2 \;=\; n^2(\mathbf{r}).
$$

This is a first-order PDE for the phase function.  Its
characteristics -- the curves orthogonal to wavefronts of constant
$S$ -- are what we call **rays**.  Where wave optics tracks the
full field $E(\mathbf{r})$, ray optics tracks only these
characteristics, propagating energy along them.

### Math: from Helmholtz to the ray equation

Insert the WKB ansatz into Helmholtz and balance orders of $k_0$:

| Order        | Equation                                                              | Name                                  |
|--------------|-----------------------------------------------------------------------|---------------------------------------|
| $k_0^2$      | $|\nabla S|^2 = n^2$                                                  | **Eikonal**                           |
| $k_0$        | $2 \nabla S \cdot \nabla A + A \nabla^2 S = 0$                        | **Transport** (intensity)             |
| $k_0^0$      | $\nabla^2 A / A$                                                      | The diffraction correction we discard |

The transport equation says that $|A|^2$ flux is conserved along
the ray directions $\nabla S / n$ -- precisely energy conservation
along the rays.

Parametrising the ray by arc length $s$ and using $d\mathbf{r}/ds = \nabla S / n$, the eikonal equation rearranges into the
**ray equation**

$$
\frac{d}{ds} \left(n  \frac{d\mathbf{r}}{ds}\right) \;=\; \nabla n.
$$

In a piecewise-homogeneous medium (sequence of glass slabs and air
gaps separated by curved interfaces) $\nabla n$ is zero everywhere
except at the interfaces, so the ray equation collapses to "rays
travel in straight lines between surfaces" plus a discontinuous
direction change at each surface.  That discontinuous change is
**Snell's law** in vector form.

In a continuous gradient (e.g. parabolic GRIN, Chapter IV section 5)
the ray equation gives sinusoidal trajectories analytically; in
general it's an ODE solved numerically.

### When rays are exact, and when they're only approximate

| Regime                                              | Rays are              |
|-----------------------------------------------------|-----------------------|
| Piecewise-uniform media + smooth surfaces           | Exact                 |
| Smoothly-varying $n(\mathbf{r})$ (GRIN, atmosphere) | Exact in the eikonal limit |
| Near a caustic (focus, focal line)                  | Ambiguous (multivalued $S$) |
| Near a sharp edge or a wavelength-scale feature     | Wrong (diffraction not captured) |
| Far-field of a Gaussian beam                        | Approximate ("ray bundle that spreads") |

The single biggest practical caveat: **rays cannot diffract**.
They cannot ripple at the edge of a hard aperture, they cannot
spread a focused Gaussian beam past its Rayleigh range, and they
cannot redistribute energy from a bright spot to a dim one when
nothing geometric blocks the path.  When any of those matter,
ray optics undercounts what wave optics correctly accounts for.

Two compromise paths sidestep this limitation by attaching wave
structure to each ray rather than replacing the ray picture
wholesale: **Gaussian-Beamlet Decomposition (GBD)** propagates
each ray as the centre of a Gaussian beamlet that carries
diffraction physics in its waist evolution; **Huygens-Fresnel
Path Integration (HFPI)** treats each "ray" as a Monte-Carlo
sample of the Huygens secondary-wavelet integral.  Both are
covered in [[Physics-VII-Phase-Space-and-Asymptotic]] and live
in `lumenairy.propagators`.

The right mental model is: **rays carry the phase structure
through smooth multi-surface optics correctly, but you must
re-add wave optics at every plane where diffraction matters**
(typically: at apertures and at the output focus).  This is
exactly what `apply_real_lens_traced` does -- ray-trace the OPL,
wave-optics the amplitude.

> **See also**: [[Physics-I-Foundations]] for the
> Helmholtz reduction; [[Physics-III-Free-Space-Propagation]] for
> ASM that captures the diffraction physics that rays cannot.

---

## 2. Sequential local-frame ray tracing

### Physical picture

A real optical system is a sequence of refracting surfaces
indexed $i = 0, 1, 2, \ldots$, with axial gaps between them.
Trace a ray "sequentially" by repeatedly applying

1. **Transfer**: advance the ray from the previous surface's
   vertex plane to the current surface's vertex plane through the
   gap medium (refractive index $n_\text{after}$ of the previous
   surface).
2. **Intersection**: find where the straight-line ray actually hits
   the curved surface $z = \text{sag}(x, y)$.  In general this is
   a Newton iteration; for a flat surface it's a one-line linear
   solve.
3. **Refraction / reflection**: apply vector Snell's law (or
   reflection) at the intersection point using the local surface
   normal.

Repeating across all surfaces transports the ray from object
space to image space.  "Sequential" means we follow the prescribed
surface order; no backward / branching / scatter rays.  That's
the workhorse model for design and tolerancing -- non-sequential
tracing for stray-light analysis is a separate problem.

### Math: vector Snell's law and Newton intersection

**Vector Snell's law.**  At a surface with outward unit normal
$\hat{\mathbf{n}}$ (pointing from $n_1$ medium into $n_2$ medium)
and incident direction $\hat{\mathbf{d}}_i$, define
$\cos\theta_i = -\hat{\mathbf{d}}_i \cdot \hat{\mathbf{n}} > 0$.
The refracted direction is

$$
\hat{\mathbf{d}}_t \;=\; \mu  \hat{\mathbf{d}}_i + \bigl(\mu \cos\theta_i - \cos\theta_t\bigr)  \hat{\mathbf{n}},
\qquad \mu = n_1 / n_2,
\qquad \cos\theta_t = \sqrt{1 - \mu^2(1 - \cos^2\theta_i)}.
$$

If $1 - \mu^2(1 - \cos^2\theta_i) < 0$ the ray undergoes total
internal reflection (TIR) and is killed (LumenAiry's
`RAY_TIR = 1`).  For a mirror replace the refraction formula by
$\hat{\mathbf{d}}_r = \hat{\mathbf{d}}_i + 2 \cos\theta_i   \hat{\mathbf{n}}$.

**Newton intersection.**  Given a ray at $(x_0, y_0, z_0)$ with
direction $(L, M, N)$, find the parameter $t$ such that

$$
F(t) \;=\; \bigl(z_0 + N t\bigr) \;-\; \text{sag}\bigl(x_0 + L t,\; y_0 + M t\bigr) \;=\; 0.
$$

Newton iteration $t \leftarrow t - F(t)/F'(t)$ with

$$
F'(t) \;=\; N \;-\; \frac{\partial \text{sag}}{\partial x}  L \;-\; \frac{\partial \text{sag}}{\partial y}  M
$$

converges in ~3-8 iterations from a paraxial initial guess
(ray-sphere intersection for the conic part, $-z_0/N$ for the
flat part).  LumenAiry caps the surface-intersection Newton at
10 iterations inside `_intersect_surface`.  The separate
entrance-to-exit-map Newton inside `apply_real_lens_traced` has
its own cap (12 since 3.5.6, configurable via the function's
`newton_max_iters` kwarg) — the two share no state and have
no reason to use the same cap.

**OPL accumulation.**  Two pieces of OPL get added per surface
crossing:

* Transfer leg through the gap: $n_\text{before}\cdot|t_\text{transfer}|$.
* Vertex-to-sag leg: $n_\text{before}\cdot|t_\text{Newton}|$ to
  account for the geometric path between the vertex plane (where
  the transfer leg landed the ray) and the actual sag intersection.
  Without this term thick lenses with curved surfaces would have
  systematically wrong OPL.

### The Surface dataclass and the trace pipeline

LumenAiry packs all per-surface information into a single
`Surface` dataclass:

```python
@dataclass
class Surface:
    radius: float = np.inf          # 1/c, R > 0 if centre of curvature is downstream
    conic: float = 0.0
    aspheric_coeffs: Optional[Dict] = None
    semi_diameter: float = np.inf   # clear aperture; rays beyond are vignetted
    glass_before: str = 'air'
    glass_after: str = 'air'
    is_mirror: bool = False
    is_stop: bool = False           # stop flag for paraxial helpers
    thickness: float = 0.0          # to NEXT surface
    label: str = ''
    surf_num: int = -1
    # Coord-break / world-frame fields (sections 3 below):
    is_coordbrk: bool = False
    tilt_x_deg: float = 0.0
    tilt_y_deg: float = 0.0
    decenter_x_m: float = 0.0
    decenter_y_m: float = 0.0
    # Anamorphic / freeform:
    radius_y: Optional[float] = None
    conic_y: Optional[float] = None
    aspheric_coeffs_y: Optional[Dict] = None
    freeform: Optional[Dict] = None
    # World-frame trace metadata:
    world_origin: Optional[np.ndarray] = None
    world_R: Optional[np.ndarray] = None
```

The **trace** itself is the function `la.trace(rays, surfaces,
wavelength) -> TraceResult`.  Given a `RayBundle` and a list of
`Surface` objects, it walks the surfaces in order, applying the
transfer / intersection / refraction triple per surface, and
returns a `TraceResult` carrying per-surface ray history plus
the final image-plane ray bundle.  Inside, the work is fully
vectorised: NumPy array operations across all rays simultaneously,
no Python-level per-ray loop.

The companion **builder** is `la.surfaces_from_prescription`:
given a prescription dict (the same one consumed by
`apply_real_lens`), it returns a list of `Surface` objects with
all the radii / conics / aspheric coefficients / thicknesses /
glass names populated.

### Numerical recipe

```python
import numpy as np
import lumenairy as la

# Load a Thorlabs achromat prescription:
presc = la.thorlabs_lens('AC254-100-C')
surfaces = la.surfaces_from_prescription(presc)

# Build a fan of rays: 41 rays from x = -9 mm to +9 mm,
# all parallel to z, at 1.31 um.
fan = la.make_fan(
    h_max=9e-3, n_rays=41,
    axis='x',                  # vary along x; chief ray = on-axis
    wavelength=1.31e-6,
)

# Trace:
result = la.trace(fan, surfaces, wavelength=1.31e-6)

# Inspect results:
final = result.image_rays          # final RayBundle at image plane
print(f"{final.alive.sum()}/{len(final.x)} rays survived")
print(f"OPD spread = {(final.opd[final.alive].ptp() * 1e9):.2f} nm")

# Per-surface history available:
after_surf2 = result.rays_at(2)    # ray state immediately after surface 2
```

`la.make_fan` / `la.make_rings` / `la.make_grid` are the
convenience generators; for full control over each ray's
position and direction use the lower-level `la._make_bundle(x, y,
L, M, wavelength)` which builds a `RayBundle` directly.

Per-ray diagnostics are returned in `result.image_rays.error_code`:
`RAY_OK=0`, `RAY_TIR=1`, `RAY_APERTURE=2` (clipped by a
surface's `semi_diameter`), `RAY_MISSED_SURFACE=3`,
`RAY_NAN=4`, `RAY_EVANESCENT=5` (diffractive surfaces only —
arises when a DOE / grating order has $|\sin\theta| > 1$ and
the order becomes evanescent; see
[[Physics-VIII-Diffractive-Optical-Elements]]; refractive
surfaces flag TIR instead).  First-failure-wins: once a
ray gets a non-zero code, subsequent surfaces don't overwrite
the root cause.

> **See also**: [[Function-Reference-Raytrace]] for the full
> ray-generation, tracing, and analysis API; [[Physics-IV-Lenses-and-Refraction]]
> section 3 for how `apply_real_lens_traced` uses this same tracer.

---

## 3. World-frame tracing for folded / non-sequential layouts

The sequential trace described above assumes a single straight
optical axis: every surface sits at $z = z_\text{prev} + \text{thickness}_\text{prev}$ along $+z$, with no tilts or
decenters.  Real laboratory layouts -- folded designs with
mirrors, periscopes, off-axis paraboloids, anything from a
Zemax `.zmx` with `COORDBRK` entries -- need a richer description.

### Physical picture

A **coordinate break** (Zemax `COORDBRK`) is a frame
transformation between optical surfaces: decenter the local
frame by $(\Delta x, \Delta y)$, then rotate it by some
combination of tilts $(\theta_x, \theta_y, \theta_z)$, with order
determined by Zemax's `PARM 6`.  A mirror is then a surface whose
"after" direction reverses through the surface normal; the
downstream optical axis takes a sharp bend.  Zemax bookkeeps the
post-mirror geometry by allowing **negative thicknesses** on
subsequent surfaces, which is a perfectly valid sign convention but
non-trivial to reproduce in a sequential local-frame trace.

LumenAiry's solution: keep both representations.

* **Local-frame trace** (`la.trace`): the original sequential
  tracer.  Works for any straight-axis design without coord-breaks.
  Fast, simple, correct for the common case.
* **World-frame trace** (`la.trace_world`): each `Surface` carries
  a `world_origin` (3-vector) and `world_R` (3x3 rotation matrix)
  giving its placement in a single global coordinate system.
  Rays propagate in the world frame between surfaces and get
  transformed into each surface's local frame only for the
  intersection / refraction / reflection step.

### Math: per-surface frame accumulation

Starting from the entrance plane with $\mathbf{r}_0 = 0$,
$R_0 = I$, walk the prescription's combined `surf_num` schedule
of coord-breaks and optical surfaces:

* On a **coord-break** with order = 0 (decenter then tilt):
  $$
  \mathbf{r}_\text{new} \;=\; \mathbf{r} + R \cdot (\Delta x, \Delta y, 0)^T, \qquad
  R_\text{new} \;=\; R \cdot R_x(\theta_x)  R_y(\theta_y)  R_z(\theta_z).
  $$
  Then advance along the new $+z$ axis by the coord-break's
  thickness: $\mathbf{r} \leftarrow \mathbf{r} + t \cdot R[:, 2]$.
* On an **optical surface**: snapshot `world_origin = r`,
  `world_R = R`, then advance the cursor along $+z$ in the current
  frame by the surface's `thickness` to land at the next surface's
  vertex.

This is exactly what `la.world_surfaces_from_prescription` does
internally, returning a list of `Surface` objects with `world_origin`
and `world_R` populated for the entire system.

For a straight-axis design with no coord-breaks, the world-frame
walk reduces to identity rotations and cumulative axial
positions; `la.trace_world` then agrees with `la.trace` to
numerical precision.

### Mirror reflection in the world frame

A mirror surface in the world frame is handled by:

1. Transforming the incoming ray into the surface's local frame
   using $R^T$.
2. Finding the local intersection and reflecting in the local
   frame (the usual $\hat{\mathbf{d}}_r = \hat{\mathbf{d}}_i + 2 \cos\theta_i \hat{\mathbf{n}}$).
3. Transforming the reflected ray back into the world frame
   with $R$.

The next surface's `world_R` then encodes whatever fold the
designer specified after the mirror; we never need negative
thicknesses to track the new axis direction, because the rotation
is explicit.

### Numerical recipe

```python
import lumenairy as la

# Load a folded design (offner relay, dichroic-folded laser system,
# off-axis paraboloid plus a tilted detector, ...):
presc = la.load_zmx_prescription('folded_design.zmx')

# Build world-frame surfaces (interleaves COORDBRK entries):
wsurfs = la.world_surfaces_from_prescription(presc)

# Trace in world coordinates:
rays = la.make_rings(r_max=9e-3, n_rings=4, n_per_ring=12,
                     field_angle=0.0, wavelength=1.31e-6)
result = la.trace_world(rays, wsurfs, wavelength=1.31e-6)

# Paraxial focus in world coordinates (chief + marginal ray
# convergence; robust to mirror folds and signed thicknesses):
focus_xyz, focus_dir = la.paraxial_focus_world(
    wsurfs, wavelength=1.31e-6,
    aperture_radius=9e-3,
)
print(f"Paraxial focus at world position {focus_xyz} m")
print(f"Axis direction at focus = {focus_dir}")
```

`la.paraxial_focus_world` is the key utility for folded
designs: it traces a chief and a paraxial marginal ray, finds
their convergence point in world coordinates, and reports both
the focal position and the local axis direction.  Because it
uses real ray traces (not the local-frame ABCD), it is robust to
mirror reflections and Zemax's signed-thickness convention --
the user never has to reconcile sign conventions by hand.

> **See also**: [[Guide-Folded-Designs]] for the full walkthrough of
> a periscope and an off-axis paraboloid laid out in world coordinates;
> [[Function-Reference-Raytrace]] for `world_surfaces_from_prescription`,
> `trace_world`, and `paraxial_focus_world`.

---

## 4. ABCD matrices and paraxial pre-design

### Physical picture

In the **paraxial approximation** (small ray angles, small heights
relative to radii of curvature) any rotationally-symmetric optical
system can be characterised by a single $2 \times 2$ matrix that
maps an input ray's (height, angle) to its output (height, angle).
Translations and refractions become matrix multiplications; the
system matrix is the product of per-element matrices in
*reverse* surface order.  Effective focal length, back / front
focal length, principal-plane positions all fall out as algebra
on the four entries.

This is the right level of abstraction for back-of-the-envelope
design: before launching any wave-optics propagation, you want
to know the EFL, the BFL, where the pupils sit, and what your
f-number is going to be.  ABCD matrices answer all of that in
microseconds.

### Math

A paraxial ray is a column vector
$\mathbf{r} = (y, n u)^T$ in **reduced coordinates**: $y$ is the
ray height and $n u$ is the angle weighted by the local refractive
index (so it stays invariant across an unrefracting transition).
Every paraxial element acts by a $2\times 2$ matrix:

* **Translation** through distance $t$ in a medium of index $n$:
  $$
  T(t, n) \;=\; \begin{pmatrix} 1 & t/n \\ 0 & 1 \end{pmatrix}
  $$
* **Refraction** at a surface of radius $R$ between media $n_1 \to n_2$:
  $$
  L(R, n_1, n_2) \;=\; \begin{pmatrix} 1 & 0 \\ -(n_2 - n_1)/R & 1 \end{pmatrix}
  $$
  Define $\Phi = (n_2 - n_1)/R$ as the surface's **power**.
* **Mirror** at a surface of radius $R$ in medium $n$:
  $$
  L_\text{mirror}(R, n) \;=\; \begin{pmatrix} 1 & 0 \\ -2n/R & 1 \end{pmatrix}
  $$
  This is the **unfolded** / **straight-axis** convention used by
  `system_abcd`: positive $z$ is preserved across the reflection,
  i.e. the mirror is treated as a refractive surface with
  $n_2 = -n_1$ so the post-mirror ray continues in $+z$.  This is
  the convention Zemax sequential mode uses by default.  If you
  work in a world-frame where the physical reflection flips the
  $z$-axis (as in `trace_world` for folded designs, §3), use
  `world_surfaces_from_prescription` rather than chaining ABCDs
  manually.

The **system ABCD** for a sequence of surfaces $1, 2, \ldots, K$
separated by translations $T_1, T_2, \ldots, T_{K-1}$ is

$$
M_\text{sys} \;=\; L_K  T_{K-1}  L_{K-1}  \cdots  T_1  L_1.
$$

**GRIN.**  `system_abcd` does *not* currently include a GRIN
element type — for a parabolic-GRIN segment use the closed-form
matrix in [[Physics-IV-Lenses-and-Refraction#5-grin-media]] and
compose by hand, or model the GRIN as a single equivalent
thick lens by collapsing the closed-form ABCD into A/B/C/D
entries before passing to `system_abcd`.

Read right-to-left, in physical order of the ray's encounter.
The four entries $(A, B, C, D)$ give:

| Quantity | Expression                                          |
|----------|-----------------------------------------------------|
| EFL      | $f_\text{eff} = -1/C$                               |
| BFL      | $-A/C$ (last vertex to back focus)                  |
| FFL      | $-D/C$ (front focus to first vertex)                |
| Principal plane $H'$ | $(1 - A)/C$ behind last vertex (positive = downstream of the last surface in $+z$) |
| Principal plane $H$  | $(D - 1)/C$ in front of first vertex (positive = upstream of the first surface in $-z$)|

The **Lagrange / optical invariant** $H = y_m u_c - y_c u_m$,
evaluated at any plane in the system (with the marginal-ray
height/angle $(y_m, u_m)$ and chief-ray height/angle
$(y_c, u_c)$), is conserved through any rotationally-symmetric
paraxial system.  Evaluated at the entrance pupil
($y_c = 0$, $y_m = D/2$, $u_c = h/f$ for an object at infinity
producing field height $h$ on the image side), it reduces to

$$
H \;=\; y_m u_c \;=\; \frac{D}{2} \cdot \frac{h}{f}
  \;=\; \frac{D h}{2 f}
  \;=\; \frac{h}{2 (f/\\#)}
$$

where $f/\\# = f/D$.  This is the formula `la.optical_invariant`
returns.

### Numerical recipe

```python
import lumenairy as la
import numpy as np

presc = la.thorlabs_lens('AC254-100-C')
surfaces = la.surfaces_from_prescription(presc)

# System ABCD and the standard first-order quantities:
M, efl, bfl, ffl = la.system_abcd(surfaces, wavelength=1.31e-6)
print(f"ABCD =\n{M}")
print(f"EFL = {efl*1e3:.2f} mm, BFL = {bfl*1e3:.2f} mm, FFL = {ffl*1e3:.2f} mm")

# One-stop first-order summary (EFL, BFL, FFL, principal planes,
# entrance / exit pupil if a stop is defined):
fo = la.first_order_data(presc, wavelength=1.31e-6)
print(fo)

# Paraxial shorthand helpers:
print(f"f/# = {la.f_number(presc, wavelength=1.31e-6):.2f}")
theta_max, h_max = la.field_of_view(presc, wavelength=1.31e-6,
                                     sensor_half_height_m=2e-3)
print(f"Half-FoV = {np.degrees(theta_max):.2f} deg")

# Lagrange invariant sanity check at a given field height:
H = la.optical_invariant(efl=efl, f_number_val=2.0,
                          pupil_diameter_m=12.7e-3,
                          field_height_m=h_max)
print(f"Optical invariant H = {H*1e6:.3f} um.rad")
```

`la.system_abcd` does the matrix product directly from a
`Surface` list, handling coord-breaks (as pure translations
with zero power) and mirrors transparently.  `la.first_order_data`
wraps it and additionally returns pupil positions when a stop
surface is declared.  The one-line helpers `la.f_number`,
`la.field_of_view`, `la.optical_invariant` are the back-of-the-envelope
sanity checks every design engineer runs first.

> **See also**: [[Function-Reference-Raytrace]] for the full API
> on `system_abcd`, `first_order_data`, `lens_abcd`, and
> `find_lenses`; [[Physics-IV-Lenses-and-Refraction]] for the
> wave-optics functions that the ABCD layer is a paraxial
> approximation of.

---

## 5. Stops, pupils, and chief / marginal rays

### Physical picture

The **aperture stop** of an optical system is the physical aperture
that limits the cone of light from an on-axis object point.  It
might be the rim of a lens, an iris diaphragm in the middle of
the system, or any other piece of glass-or-metal that clips the
marginal rays before they make it through.  Two rays organise the
discussion of stops:

* The **chief ray** -- the ray from the *edge* of the field that
  passes through the *centre* of the aperture stop.  It defines
  where energy "from the edge of the scene" lands in image space.
* The **marginal ray** -- the ray from the *centre* of the field
  (on-axis object point) that grazes the *edge* of the aperture
  stop.  It defines the cone of light reaching the on-axis image
  point, and hence the f-number.

The **entrance pupil** is the (paraxial) image of the aperture
stop in object space.  Geometrically, it's what an outside
observer would see "as the aperture" when looking into the
front of the system.  The **exit pupil** is the image of the
aperture stop in image space.

For a single thin lens with no diaphragm, the lens rim **is**
the stop and the entrance and exit pupils coincide with the
lens.  For a compound camera lens with an internal iris, the
entrance pupil sits in front of the front element and the exit
pupil sits behind the back element, both displaced.

### Math: imaging the stop with sub-system ABCD

Given the surface list and a stop index, compute the
**pre-stop ABCD** $M_\text{pre}$ (matrix from surface 0 to the
stop vertex) and **post-stop ABCD** $M_\text{post}$ (from stop
vertex to last surface).

**Entrance pupil** = object-space conjugate of the stop.  Using
the imaging condition: if the system maps $(y_0, u_0)$ at
surface 0 to $(y_\text{stop}, u_\text{stop})$ at the stop, then
prepending a translation $T(z_\text{ep})$ such that the total $B$
matrix entry vanishes gives the conjugate distance

$$
z_\text{ep} \;=\; -B_\text{pre} / A_\text{pre}
$$

(measured from surface 0, negative = upstream).  The pupil radius
is $r_\text{stop} / A_\text{pre}$ -- the inverse magnification
through the pre-stop sub-system.

**Exit pupil** = image-space conjugate, same logic with
$M_\text{post}$:

$$
z_\text{xp} \;=\; -B_\text{post} / D_\text{post}
$$

measured from the last surface (positive = downstream), with
radius $r_\text{stop} \cdot D_\text{post}$.

### Numerical recipe

```python
import lumenairy as la

presc = la.thorlabs_lens('AC254-100-C')
surfaces = la.surfaces_from_prescription(presc)

# Locate the aperture stop.  Dispatch order:
#   1. First surface flagged is_stop=True.
#   2. First surface with finite semi_diameter (legacy fallback).
#   3. Surface 0 with a UserWarning.
stop_index = la.find_stop(surfaces)
print(f"Stop is surface {stop_index}")

# Paraxial pupils from the sub-system ABCDs:
pupils = la.compute_pupils(surfaces, wavelength=1.31e-6,
                           stop_index=stop_index)
print(f"EP at z = {pupils.ep_z*1e3:.2f} mm,  r = {pupils.ep_radius*1e3:.2f} mm")
print(f"XP at z = {pupils.xp_z*1e3:.2f} mm,  r = {pupils.xp_radius*1e3:.2f} mm")

# Launch a chief ray and a marginal ray (paraxial):
# Marginal: y = stop_radius / A_pre at surface 0, u = 0.
# Chief:   u = field_angle at surface 0, y chosen so y_stop = 0.
# system_abcd returns the pre-stop ABCD for that calculation.
```

`la.find_stop` is deliberately small and stateless: O(N_surfaces),
safe to call inside hot loops.  Declare the stop explicitly via
`is_stop=True` on the intended surface to remove ambiguity (the
function emits a `UserWarning` if no flag is set and falls back
to legacy semi-diameter heuristics).

The result of `la.compute_pupils` is a `PupilInfo` namedtuple-like
object carrying `ep_z`, `ep_radius`, `xp_z`, `xp_radius`, plus the
resolved `stop_index` for downstream consumers.

> **See also**: [[Function-Reference-Raytrace]] for `find_stop` and
> `compute_pupils`; [[Physics-VI-Aberrations-and-WFE]] for how the
> chief / marginal pair drive the Seidel sums in Section 6.

---

## 6. Seidel coefficients: on-axis and field-dependent

### Physical picture

Even a perfectly-figured spherical system departs from ideal
imaging at higher orders in pupil radius $\rho$ and field height
$\sigma$.  The third-order (lowest non-trivial) wavefront error
decomposes into five canonical patterns:

| Coefficient | Aberration             | Pupil dependence | Field dependence | Physical signature                                                          |
|:------------|:-----------------------|:-----------------|:-----------------|:----------------------------------------------------------------------------|
| $S_1$       | Spherical aberration   | $\rho^4$         | none ($\sigma^0$)| Rim rays focus shorter than paraxial; halo around on-axis spot              |
| $S_2$       | Coma                   | $\rho^3 \cos\theta$ | $\sigma^1$    | Asymmetric tear-drop / cometary shape for off-axis points                   |
| $S_3$       | Astigmatism            | $\rho^2 \cos^2\theta$ | $\sigma^2$  | Tangential / sagittal foci at different axial positions                     |
| $S_4$       | Petzval / field curvature | $\rho^2$      | $\sigma^2$       | Image surface curls away from a flat sensor                                 |
| $S_5$       | Distortion             | $\rho \cos\theta$ | $\sigma^3$       | Off-axis points shift radially; image gets pin-cushioned or barrelled       |

The **Seidel sums** $S_1, \ldots, S_5$ are surface-by-surface
contributions to the total wavefront error.  Compute them once
and you can write a closed-form expression for $W(\rho, \theta)$
that captures the third-order behaviour of the whole system,
without ever launching a ray.

### Math: the Hopkins / Welford expansion

The wavefront error in third order is

$$
W(\rho, \theta) \;=\;
\tfrac{1}{8} S_1  \rho^4
\;+\;
\tfrac{1}{2} S_2  \rho^3 \cos\theta
\;+\;
\tfrac{1}{2} S_3  \rho^2 \cos^2\theta
\;+\;
\tfrac{1}{4} S_4  \sigma^2 \rho^2
\;+\;
\tfrac{1}{2} S_5  \rho \cos\theta
$$

where $\rho \in [0, 1]$ is the normalised pupil radius and
$\sigma$ is the chief-ray field angle.

**LumenAiry's σ convention is implementation-anchored, not
strict Welford.**  The Seidel totals returned by
`seidel_coefficients` already absorb the field-angle factors
into $S_2$, $S_3$, $S_5$ via the chief-ray Abbe invariants
$A_c \propto \sigma$ at each surface, so $S_2 \propto \sigma$,
$S_3 \propto \sigma^2$, $S_5 \propto \sigma^3$ already.  Only
$S_4$ (the Petzval / field-curvature term) is purely
geometric — it has no $A_c$ factor — which is why $\sigma^2$
appears explicitly only on $S_4$ in the formula above.  Strict
Welford (e.g. eq. 7.1 of Welford 1986) instead exposes
$\sigma$ on every field-dependent term and reports
$\sigma$-independent $S_n$ coefficients.  The two are
equivalent algebraically; LumenAiry's implementation chooses
the absorbed form because it makes
`seidel_field_sweep` reusable (the per-field $S_n$ values plot
directly without extra $\sigma$-power normalization).

**If you need the Welford σ-explicit reconstruction** — for
cross-library comparison or for analytic plots in $\sigma$ —
the relation is
$S_n^\text{Welford} = S_n^\text{Lum} / \sigma^{p_n}$
with $(p_1, p_2, p_3, p_4, p_5) = (0, 1, 2, 0, 3)$, evaluated
at the chief-ray angle the LumenAiry totals were computed at.
Physics VI §5 shows the Welford form for reference.

Each $S_n$ is a sum of per-surface contributions, each computed
from the local marginal and chief ray heights / angles via the
Hopkins formulas.  The key inputs are the four quantities

* $y_m$, $y_c$ -- marginal and chief ray heights at the surface,
* $i_m$, $i_c$ -- angles of incidence of the two rays in object space,
* $\Delta(n/u)$, $\Delta(u/n)$ -- jumps across the surface in
  weighted-angle ratios.

The details of each $S_n$ formula are in any third-order optics
text (Welford ch. 5, Hopkins ch. 4, Born and Wolf section 4.4)
and inside `seidel_coefficients` itself.  The user-facing
guarantee: pass a prescription, get back five per-surface arrays
and their sums, with the stop properly anchored.

### Stop awareness

The chief ray must pass through the centre of the aperture stop
to give physically meaningful Seidel coefficients.  When the
declared stop is somewhere other than surface 0, the chief ray's
initial conditions at surface 0 must be back-propagated through
the pre-stop ABCD so that $y_c = 0$ at the stop vertex.
LumenAiry's `seidel_coefficients` handles this automatically;
prescriptions that assume the stop at surface 0 still work.

### Numerical recipe

```python
import numpy as np
import lumenairy as la

# Single-field Seidel sums (on-axis + a small chief-ray field):
presc = la.thorlabs_lens('AC254-100-C')
surfaces = la.surfaces_from_prescription(presc)
seidel, M = la.seidel_coefficients(
    surfaces, wavelength=1.31e-6,
    object_distance=np.inf,        # collimated input
    field_angle=0.01,              # rad; small-angle normalisation
)
for k in ('S1', 'S2', 'S3', 'S4', 'S5'):
    print(f"{k} total = {seidel['total'][k] * 1e9:.3f} um")
```

For a **field sweep** (Seidel coefficients vs chief-ray angle):

```python
heights = np.linspace(0, 0.1, 21)  # 0 to 0.1 rad
result, _ = la.seidel_field_sweep(
    surfaces, wavelength=1.31e-6, field_heights=heights,
)
# result['S3'].shape == (N_surfaces, len(heights))
# result['total']['S3'].shape == (len(heights),)

# Reconstruct W(rho, theta) at the largest field angle:
rho_grid, theta_grid = np.meshgrid(np.linspace(0, 1, 64),
                                     np.linspace(0, 2*np.pi, 128),
                                     indexing='xy')
W = la.seidel_wfe(result, rho_grid, theta_grid, field_index=-1)
print(f"WFE RMS = {(W * 1e9).std():.2f} nm at h = {heights[-1]:.3f} rad")
```

`la.seidel_field_sweep` is a thin wrapper around
`seidel_coefficients` that vectorises over a 1-D grid of field
angles, returning per-surface arrays of shape $(N_\text{surf}, N_\text{fields})$ and total sums of shape $(N_\text{fields},)$.
`la.seidel_wfe` reconstructs the third-order $W(\rho, \theta)$
from the totals using the Welford expansion above; pass it the
result dict from either entry point.

### Worked example: Cooke triplet Seidel sums

The classic Cooke triplet (Taylor 1893): three elements -- a
positive crown, a negative flint, a positive crown -- with the
six radii and three thicknesses chosen so that the third-order
spherical, coma, and astigmatism all balance to small residuals.
Here is the prescription as a dict, taken from Smith's *Modern
Lens Design*:

```python
import numpy as np

cooke = {
    'aperture_diameter': 20.0e-3,
    'stop_index': 2,
    'thicknesses': [4.0e-3, 6.0e-3, 1.0e-3, 4.0e-3, 6.0e-3, 40.0e-3],
    'surfaces': [
        {'radius':  20.91e-3, 'glass_before': 'air',   'glass_after': 'N-SK16', 'semi_diameter': 10e-3},
        {'radius': -300.0e-3, 'glass_before': 'N-SK16','glass_after': 'air',    'semi_diameter': 10e-3},
        {'radius': -23.21e-3, 'glass_before': 'air',   'glass_after': 'N-F2',   'semi_diameter': 5e-3, 'is_stop': True},
        {'radius':  20.91e-3, 'glass_before': 'N-F2',  'glass_after': 'air',    'semi_diameter': 5e-3},
        {'radius':  79.68e-3, 'glass_before': 'air',   'glass_after': 'N-SK16', 'semi_diameter': 10e-3},
        {'radius': -18.39e-3, 'glass_before': 'N-SK16','glass_after': 'air',    'semi_diameter': 10e-3},
        {'radius':  np.inf,   'glass_before': 'air',   'glass_after': 'air',    'semi_diameter': np.inf},
    ],
}

surfaces = la.surfaces_from_prescription(cooke)
seidel, M = la.seidel_coefficients(
    surfaces, wavelength=587.6e-9,
    object_distance=np.inf,
    field_angle=np.radians(10.0),    # 10 deg half-field
)
print("Total Seidel sums for Cooke triplet:")
for k in ('S1', 'S2', 'S3', 'S4', 'S5'):
    print(f"  {seidel['labels'][k]:<22s} {k} = {seidel['total'][k]*1e6:+8.2f} um")
```

A well-corrected triplet shows the canonical signature: total
$S_1$ and $S_2$ near zero (the triplet's degree of freedom is
exactly there), total $S_3$ small, $S_4$ (Petzval) still nonzero
because Petzval cannot be balanced without specific glass
choices that fight the index-mismatch, and $S_5$ (distortion)
small for symmetric stop placement.  This is the design's whole
point: the prescription is *constructed* to zero the three
balanceable third-order terms while leaving Petzval and
distortion at minimum residual.

Pass the same `seidel` dict into `la.seidel_wfe` to get a 2-D
$W(\rho, \theta)$ map; with the field angle held at 10 deg, the
RMS WFE in waves is your one-number summary of how well the
design has balanced its aberrations.

> **See also**: [[Physics-VI-Aberrations-and-WFE]] for Zernike
> decompositions of the same wavefront error, the bridge from
> Seidel to Zernike conventions, and the Marechal Strehl
> approximation; [[Function-Reference-Raytrace]] for the complete
> API; [[Function-Reference-Analysis]] for spot diagrams and ray
> fan plots that visualise the same physics.

---

## Appendix A: Seidel conventions (Welford / Hopkins / Buchdahl)

Third-order aberration coefficients have a well-deserved
reputation for being convention-dependent.  Three traditions
agree on the underlying physics but disagree on prefactors,
which is enough to make cross-checking against a textbook
non-trivial.

### Welford

The convention LumenAiry follows.  The wavefront error has the
expansion

$$
W \;=\; \tfrac{1}{8} S_1  \rho^4
       + \tfrac{1}{2} S_2  \rho^3 \cos\theta
       + \tfrac{1}{2} S_3  \rho^2 \cos^2\theta
       + \tfrac{1}{4} S_4  \sigma^2 \rho^2
       + \tfrac{1}{2} S_5  \rho \cos\theta
$$

with $\rho$ the normalised pupil radius and $\sigma$ the chief-ray
field angle.  Each $S_n$ has units of length (typically reported
in $\mu$m or waves).  $S_4$ (Petzval) is the **Hopkins sum** -- the
intrinsic field-curvature coefficient, *not* multiplied by
$\sigma^2$ inside the symbol; the expansion does the multiplication
explicitly.  This matches Welford 1986 ch. 5 exactly.

`la.seidel_coefficients` and `la.seidel_wfe` use this expansion.

### Hopkins

Hopkins' formulation (Hopkins 1950) writes the same expansion
without the leading $1/8$, $1/2$, etc. prefactors; instead the
coefficients themselves absorb them.  The conversion to Welford's
$S_n$ is a constant rescaling per coefficient.  Born & Wolf
(*Principles of Optics* section 4.4) uses Hopkins' convention.
LumenAiry **does not** re-emit Hopkins coefficients; callers
needing them divide by the appropriate $1/8, 1/2, 1/2, 1/4, 1/2$
prefactors.

### Buchdahl

Buchdahl (Buchdahl 1968) generalises the third-order Hopkins
expansion to arbitrary order, introducing the **Buchdahl
coefficients** $\sigma_i$ that depend smoothly on aperture and
field height.  Useful for designing tolerances on aspheric
surfaces and for higher-order WFE work.  LumenAiry doesn't ship
a Buchdahl module; for designs where third order isn't enough,
either compute the wavefront directly via `apply_real_lens_traced`
and fit Zernike polynomials, or use a dedicated Buchdahl tool
(Optiland, Code V).

### Sign of $S_4$ (Petzval)

The Petzval sum $1/P = \sum_k (1/n_{k+1} - 1/n_k)/R_k$ has a
sign that depends on whether you measure the Petzval radius
toward or away from the lens.  Welford takes it positive
when the image surface curls *back toward* the lens; some
texts (including older Code V manuals) use the opposite sign.
LumenAiry reports $S_4$ per-surface from the standard Hopkins
formula and matches Welford's sign.

> **See also**: Welford, *Aberrations of Optical Systems*, Adam
> Hilger 1986 (ch. 5); Born and Wolf, *Principles of Optics*,
> 7th ed. (section 4.4); Hopkins, *Wave Theory of Aberrations*,
> Oxford 1950; Buchdahl, *Optical Aberration Coefficients*,
> Oxford 1954.

---

## See also

* [[Physics-IV-Lenses-and-Refraction]] -- the wave-optics
  cousins of every ray-traced thing in this chapter.
* [[Physics-VI-Aberrations-and-WFE]] -- how Seidel sums and
  Zernike decompositions relate, plus the Marechal Strehl bound.
* [[Phase-Space-Asymptotic-Propagator]] -- the Maslov propagator
  that depends on this chapter's ray-trace machinery internally.
* [[Function-Reference-Raytrace]] -- complete API for `trace`,
  `surfaces_from_prescription`, `world_surfaces_from_prescription`,
  `trace_world`, `system_abcd`, `compute_pupils`, `find_stop`,
  `seidel_coefficients`, `seidel_field_sweep`, `seidel_wfe`,
  `f_number`, `field_of_view`, `optical_invariant`,
  `paraxial_focus_world`.
* [[Function-Reference-Prescriptions]] -- the dict format
  consumed by every entry point above.
* [[Theory-and-Conventions]] -- single-source reference for the
  sign and unit conventions used throughout.
