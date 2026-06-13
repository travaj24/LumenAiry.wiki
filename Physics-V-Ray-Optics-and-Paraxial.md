# Physics V: Ray Optics and Paraxial Design

> **Audience**: undergraduate Goodman / Saleh-Teich reader, now stepping
> from wave optics into geometric optics and back.  Same conventions as
> [[Theory-and-Conventions]]: `exp(-i*omega*t)`, SI units, right-handed
> coordinates with `+z` along the optical axis, $k = 2\pi/\lambda$.
>
> Ray direction is parametrised by **direction cosines**
> $(L, M, N)$ with $L^2 + M^2 + N^2 = 1$.  Optical path length is
> denoted OPL or OPD interchangeably and accumulated as $\sum_k n_k\, \ell_k$ along the ray
> (the sum of index times geometric path length over each leg $k$).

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

**Intuition.** Think of $S$ as the running stopwatch of the
wavefront. Multiply the geometric distance light has travelled by
the local refractive index and $S$ tells you how many wavelengths
of phase have piled up since the reference plane. The eikonal
equation $|\nabla S| = n$ then says the wavefront advances fastest
where the medium is densest -- so the surfaces of constant phase
"drag" in high-index regions and the rays (always perpendicular to
those surfaces) bend *toward* the higher index. That single fact is
the mirage shimmering over hot asphalt (light curving up out of the
hot, low-index air near the road) and light staying trapped in the
graded core of an optical fibre. It is the precise, local version
of Fermat's everyday "light takes the fastest path."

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
| $k_0^2$      | $\lvert\nabla S\rvert^2 = n^2$                                        | **Eikonal**                           |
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

The bridges between the ray picture and these wave-carrying
propagators are explicit functions you can call: `la.rays_from_field`
samples a coherent field $E(x, y)$ into a `RayBundle` (positions
drawn from the intensity, directions from the local phase gradient),
while `ray_to_beamlet` and `ray_to_path` (in `lumenairy.raytrace`)
promote a traced `RayBundle` into a GBD `BeamletBundle` or an HFPI
`PathBundle` for coherent recombination; `path_to_ray` strips a
`PathBundle` back to its geometric core.  See [[Function-Reference-Raytrace]]
and the `BundleProtocol` structural type for the conversion contract.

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
its own cap of 12 (configurable via the function's
`newton_max_iters` kwarg) — the two share no state and have
no reason to use the same cap.

**OPL accumulation.**  Two pieces of OPL get added per surface
crossing, *each weighted by the index of the medium the ray is
actually travelling through on that leg*:

* Vertex-to-sag leg: $n_\text{before}\cdot|t_\text{Newton}|$ to
  account for the geometric path between the vertex plane (where
  the transfer leg landed the ray) and the actual sag intersection.
  This leg happens in the medium *upstream* of the surface, so it
  carries the current surface's `glass_before` index $n_\text{before}$
  ( `_intersect_surface` is called with `n_medium = n1 = glass_before`).
  Without this term thick lenses with curved surfaces would have
  systematically wrong OPL.
* Transfer leg through the gap to the *next* surface:
  $n_\text{after}\cdot|t_\text{transfer}|$, where $n_\text{after}$
  is the current surface's `glass_after` -- the gap medium
  *downstream* of the surface.  In the code `trace.py` advances the
  vertex-to-vertex leg with `_transfer(r, surf.thickness, n_after)`
  where `n_after = n2 = get_glass_index(surf.glass_after)`.  Using
  `glass_before` here would be physically wrong: once the ray has
  refracted through the surface it is inside the downstream medium,
  not the upstream one.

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
    tilt_z_deg: float = 0.0
    decenter_x_m: float = 0.0
    decenter_y_m: float = 0.0
    coordbrk_order: int = 0   # Zemax PARM 6: 0 = decenter-then-tilt
    # Anamorphic / freeform:
    radius_y: Optional[float] = None
    conic_y: Optional[float] = None
    aspheric_coeffs_y: Optional[Dict] = None
    freeform: Optional[Dict] = None
    # Stray-light scatter (does not affect the specular trace):
    bsdf: Optional[object] = None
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

### Controlling history and diffractive kicks

`la.trace` exposes two keyword arguments beyond the rays / surfaces /
wavelength triple, both worth knowing because they unlock the
function's heavy-duty uses:

* **`output_filter`** (`'all'` | `'last'` | callable, default
  `'all'`) controls what per-surface state is retained in
  `result.ray_history`.  `'all'` snapshots a `RayBundle.copy()`
  after *every* surface (handy for plotting ray paths, but
  $O(N_\text{rays}\times N_\text{surf})$ memory).  `'last'` keeps
  only the final image-plane bundle in a one-element history -- this
  is the memory-saver `apply_real_lens_traced` uses at
  $N = 32768$, where keeping all history would cost ~1-5 GB of
  transient `RayBundle.copy()` allocations per call (with `'last'`,
  `rays_at(i)` for non-final `i` raises `IndexError`).  A callable
  `fn(rays, surf, index) -> Any` lets you record exactly the
  reduced quantity you want per surface (e.g. just centroids).
* **`surface_diffraction`** (dict or `None`) injects per-surface
  grating-order kicks.  It maps a surface index $i$ to a tuple
  $(\text{order}_x, \text{order}_y, \Lambda_x, \Lambda_y)$, applied
  *after* refraction at surface $i$ via the grating equation

$$
L_\text{new} = L + \text{order}_x\,\frac{\lambda}{\Lambda_x},
\qquad
M_\text{new} = M + \text{order}_y\,\frac{\lambda}{\Lambda_y},
$$

  with $N$ recomputed from $L^2 + M^2 + N^2 = 1$.  Orders that turn
  evanescent ($L_\text{new}^2 + M_\text{new}^2 > 1$) are flagged
  `alive=False` with `error_code = RAY_EVANESCENT`.  Use
  `period_y = np.inf` for a 1-D grating; half-integer orders model
  Dammann-style even-$N$ splitters.  (The standalone
  `la.apply_doe_phase_traced` applies the same kick outside the trace
  loop -- see [[Physics-VIII-Diffractive-Optical-Elements]].)

### Beyond rotationally-symmetric surfaces

The optional `Surface` fields are not decoration -- the tracer
honours them:

* **Biconic / anamorphic**: set `radius_y` (and optionally
  `conic_y`, `aspheric_coeffs_y`) to give a surface different
  curvature in $x$ and $y$ -- the workhorse for cylindrical lenses
  and beam-shaping optics.  The sag becomes a sum of the two
  per-axis conic terms.
* **Freeform departures**: the `freeform` dict layers an
  `'xy_polynomial'`, `'zernike'`, or `'chebyshev'` departure on top
  of the base conic.  Because these bases don't expose analytic
  gradients, the surface normal is computed by a centred finite
  difference at each ray's intersection point.
* **BSDF scatter**: a `bsdf` model attached to a surface does *not*
  perturb the specular trace; call `bsdf.sample_scatter_rays` to
  spawn stray-light scatter rays from that surface for non-sequential
  analysis.

### Numerical recipe

```python
import numpy as np
import lumenairy as la

# Load a Thorlabs achromat prescription:
presc = la.thorlabs_lens('AC254-100-C')
surfaces = la.surfaces_from_prescription(presc)

# Build a fan of rays: 41 rays from x = -9 mm to +9 mm,
# all parallel to z, at 1.31 um.  `semi_aperture` is the pupil
# semi-diameter (the fan spans -semi_aperture .. +semi_aperture).
fan = la.make_fan(
    axis='x',                  # vary along x; chief ray = on-axis
    semi_aperture=9e-3, n_rays=41,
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
convenience generators.  All three take a **`semi_aperture`**
(pupil semi-diameter, metres) and a `field_angle` rather than a
raw `h_max`:

* `make_fan(axis='y', semi_aperture=12.7e-3, n_rays=21, field_angle=0.0, wavelength=550e-9)`
  -- a 1-D line of rays across the pupil along `axis`.
* `make_rings(semi_aperture=12.7e-3, num_rings=6, rays_per_ring=36, field_angle=0.0, wavelength=550e-9, include_chief=True)`
  -- concentric rings (the natural input for a spot diagram).
* `make_grid(semi_aperture=12.7e-3, n_across=11, field_angle=0.0, wavelength=550e-9, pattern='square')`
  -- a 2-D grid; `pattern='circular'` keeps only the rays inside the
  pupil circle, `'square'` keeps the full rectangular array.

For full control over each ray's position and direction use the
lower-level `la._make_bundle(x, y, L, M, wavelength)` which builds a
`RayBundle` directly.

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

### From a TraceResult to numbers and plots

A `TraceResult` is the start, not the end.  The natural next step is
to turn `result.image_rays` into the standard image-quality numbers
and diagnostic plots, and to search for best focus:

```python
# Spot RMS radius and centroid at the image plane:
rms, (cx, cy) = la.spot_rms(result)
print(f"RMS spot radius = {rms*1e6:.2f} um at centroid ({cx*1e6:.1f}, {cy*1e6:.1f}) um")

# OPD (wavefront) fan -- tangential and sagittal, in waves vs pupil:
py, opd_y, px, opd_x = la.opd_fan_data(
    surfaces, wavelength=1.31e-6, semi_aperture=9e-3,
    field_angle=0.0, n_rays=101,
)

# Best-focus search (closed-form, no retrace per step):
bfl = la.find_paraxial_focus(surfaces, wavelength=1.31e-6)  # paraxial guess
result_bf = la.refocus(result, delta_z=bfl)                 # slide image plane
# focus_shifts are ABSOLUTE image distances from the last vertex,
# so scan AROUND the paraxial focus (bfl), not around the vertex:
shifts = bfl + np.linspace(-0.2e-3, 0.2e-3, 41)
z_grid, rms_grid, z_best = la.through_focus_rms(
    surfaces, wavelength=1.31e-6, semi_aperture=9e-3,
    focus_shifts=shifts,
)
print(f"Through-focus RMS minimised at image distance {z_best*1e3:.3f} mm")
```

`la.refocus` slides a *closed-form* image plane along $z$ without
retracing -- each ray is advanced in a straight line from its
post-refraction position to the target plane, orders of magnitude
cheaper than re-tracing inside a focus sweep, which is exactly how
`through_focus_rms` runs.  For spot diagrams and ray-fan plots from
the same `TraceResult`, see `la.spot_diagram` and `la.ray_fan_data`
in [[Function-Reference-Analysis]].

> **See also**: [[Function-Reference-Raytrace]] for the full
> ray-generation, tracing, and analysis API; [[Physics-IV-Lenses-and-Refraction]]
> section 3 for how `apply_real_lens_traced` uses this same tracer.

---

## 2.5. Differentiable ray tracing (JAX)

For inverse design -- optimising radii, conics, or thicknesses to a
merit function -- you want gradients of the trace output with respect
to the surface parameters.  The `lumenairy.raytrace` package ships a
**fully `jax.grad` / `jax.jit`-able tracer** that mirrors the NumPy
path:

* `la.trace_jax(initial_state, prescription, wavelength, surface_diffraction=None)`
  walks the same intersect / refract / clip / DOE-kick / transfer
  steps as `la.trace`, but on a functional `JaxRayState` so the whole
  trace is differentiable end-to-end.  Pass either a plain
  prescription dict or a pre-built `JaxPrescription` whose radii /
  conics / thicknesses are tracer leaves.
* `JaxRayState` is the immutable NamedTuple counterpart of
  `RayBundle` (`x, y, z, L, M, N, opd, alive`), built via
  `la.make_jax_ray_state(x, y, z, L, M, N, opd=None, alive=None)`.
* Bridge both ways: `RayBundle.to_jax_state()` (or the free function
  `la.raybundle_to_jax_state`) converts a NumPy bundle into a
  `JaxRayState`; `la.jax_state_to_raybundle(state, wavelength=0.0)`
  converts back so downstream NumPy analysis (Strehl, Zernike) can
  consume the result.

The mental model: build your input bundle in NumPy, hand it to the
JAX tracer as the *differentiable inner loop*, and let `jax.grad`
flow the image-plane merit back to the prescription parameters.  See
[[Function-Reference-Raytrace]] for the full JAX API and the
`clear_trace_jax_cache` helper.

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

**Why negative thicknesses are painful.** After a fold mirror the
optical axis physically points back the way it came, but Zemax keeps
*tracing* in $+z$ and absorbs the reversal by letting subsequent
thicknesses go negative.  That is bookkeeping, not geometry -- the
sign no longer tells you which way anything physically points, and a
two-fold periscope quickly becomes an exercise in sign-juggling.
LumenAiry's world frame instead stores an explicit $3\times 3$
rotation `world_R` per surface, so a periscope or an off-axis
paraboloid is described by *where each surface actually sits in the
lab*.  You read placements off the world coordinates directly and
never reconcile a sign by hand.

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

**On a coord-break** with order = 0 (decenter then tilt):

$$
\mathbf{r}_\text{new} \;=\; \mathbf{r} + R \cdot (\Delta x, \Delta y, 0)^T, \qquad
R_\text{new} \;=\; R \cdot R_x(\theta_x)  R_y(\theta_y)  R_z(\theta_z).
$$

Then advance along the new $+z$ axis by the coord-break's
thickness: $\mathbf{r} \leftarrow \mathbf{r} + t \cdot R[:, 2]$.

**On an optical surface**: snapshot `world_origin = r`,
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
presc = la.load_zemax_zmx('folded_design.zmx')

# Build world-frame surfaces (interleaves COORDBRK entries):
wsurfs = la.world_surfaces_from_prescription(presc)

# Trace in world coordinates:
rays = la.make_rings(semi_aperture=9e-3, num_rings=4, rays_per_ring=12,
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

**When to reach for ABCD.** Use this when you want EFL / BFL /
f-number / pupil locations *before* committing to a full diffraction
sim -- it is your sanity check and first-cut design tool, not your
final answer. The moment ray angles get large, surfaces stop being
rotationally symmetric, or diffraction matters, drop back to the
real ray trace (§2-3) and the wave-optics propagators.

### Math

A paraxial ray is a column vector
$\mathbf{r} = (y, n u)^T$ in **reduced coordinates**: $y$ is the
ray height and $n u$ is the angle weighted by the local refractive
index (so it stays invariant across an unrefracting transition).
Every paraxial element acts by a $2\times 2$ matrix:

**Why $(y, n u)$ and not $(y, u)$?** Weighting the angle by the
local index makes the ray vector *continuous* across a refraction:
the bare angle $u$ jumps discontinuously via Snell's law, but the
product $n u$ is what changes smoothly (that is just Snell's law
$n_1 u_1 = n_2 u_2$ in paraxial form). It also makes the transfer
matrix have determinant exactly $1$, so the whole system matrix
stays unimodular ($\det M = 1$) -- a free, built-in conservation
check: if you ever compute a system ABCD whose determinant drifts
from $1$, you have a bug.

**Translation** through distance $t$ in a medium of index $n$:

$$
T(t, n) \;=\; \begin{pmatrix} 1 & t/n \\ 0 & 1 \end{pmatrix}
$$

**Refraction** at a surface of radius $R$ between media
$n_1 \to n_2$:

$$
L(R, n_1, n_2) \;=\; \begin{pmatrix} 1 & 0 \\ -(n_2 - n_1)/R & 1 \end{pmatrix}
$$

Define $\Phi = (n_2 - n_1)/R$ as the surface's **power**.

**Mirror** at a surface of radius $R$ in medium $n$:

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
matrix in [[Physics-IV-Lenses-and-Refraction#5-grin-media-the-eikonal-in-a-graded-index]] and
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

The **Lagrange / optical invariant** $H = y_m u_c - y_c u_m$, evaluated at any plane in the system (with the marginal-ray height/angle $(y_m, u_m)$ and chief-ray height/angle $(y_c, u_c)$), is conserved through any rotationally-symmetric paraxial system.  Evaluated at the entrance pupil
($y_c = 0$, $y_m = D/2$, $u_c = h/f$ for an object at infinity
producing field height $h$ on the image side), it reduces to

$$
H \;=\; y_m u_c \;=\; \frac{D}{2} \cdot \frac{h}{f}
  \;=\; \frac{D h}{2 f}
  \;=\; \frac{h}{2 (f/\#)}
$$

where $f/\# = f/D$.  This is the formula `la.optical_invariant`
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

**The photographer's picture.** The aperture stop is the f-stop
blade inside a camera lens. The **entrance pupil** is the dark
circle you see when you look into the front of the lens -- the
apparent aperture -- and the focal length divided by *that*
diameter is the f-number you dial in ($f/2.8$, $f/8$, ...). The
**chief ray** is the line from a corner of the scene through the
*centre* of the blade; the **marginal ray** is the widest ray from
the centre of the scene that the blade still passes (it sets the
cone angle, hence the f-number). **Vignetting** is literally the
marginal ray getting clipped by some *other* piece of glass --
a lens rim, a baffle -- before it ever reaches the stop, which is
why corners darken at wide aperture and clean up as you stop down.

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
#   2. First surface with finite semi_diameter (heuristic fallback).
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
to the semi-diameter heuristic).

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

**What each aberration looks like at the eyepiece.** The
$\rho/\theta$ powers above map directly to visible defects:

* **Spherical** ($S_1$): a soft glow or halo around an otherwise
  sharp on-axis star -- the rim of the lens focuses shorter than the
  centre, so no single plane is crisp.
* **Coma** ($S_2$): off-axis stars grow comet-like tails that point
  radially and get worse toward the field edge.
* **Astigmatism** ($S_3$): a star focuses to a short *horizontal*
  line at one focus and a *vertical* line at a slightly different
  focus -- it never becomes a clean point.
* **Field curvature** ($S_4$): the centre and the edges of a flat
  target cannot both be in focus at once; the sharp-focus surface is
  a bowl, not a plane.
* **Distortion** ($S_5$): straight lines bow outward (barrel) or
  inward (pincushion), but every point stays *sharp* -- it is a
  mapping error, not a blur.

The **Seidel sums** $S_1, \ldots, S_5$ are surface-by-surface
contributions to the total wavefront error.  Compute them once
and you can write a closed-form expression for $W(\rho, \theta)$
that captures the third-order behaviour of the whole system,
*without ever launching a ray*.  That is exactly why a designer
balances the Seidel sums first: you read off the whole system's
third-order behaviour from five numbers and only spend the
expensive full ray trace once the analytic budget already looks
healthy.

### Math: the Hopkins / Welford expansion

The third-order wavefront error that the shipping `seidel_wfe`
(see `seidel_analysis.py`) assembles is the **six-term** form

$$
W(\rho, \theta) \;=\;
\tfrac{1}{8} S_1  \rho^4
\;+\;
\tfrac{1}{2} S_2  \rho^3 \cos\theta
\;+\;
\tfrac{1}{2} S_3  \rho^2 \cos^2\theta
\;+\;
\tfrac{1}{4} S_3  \rho^2
\;+\;
\tfrac{1}{4} S_4  H^2 \rho^2
\;+\;
\tfrac{1}{2} S_5  \rho \cos\theta
$$

where $\rho \in [0, 1]$ is the normalised pupil radius, $\theta$ the
pupil azimuth, and $H$ the **Lagrange (optical) invariant** at the
field point.  Two terms are easy to miss but load-bearing:

* The $\tfrac{1}{4} S_3 \rho^2$ piece is the **field-curvature DC
  companion** to astigmatism (Welford eq. 7.11): together with the
  $\cos^2\theta$ astigmatism term it forms the
  $\tfrac{1}{4}(S_3 + S_3\cos 2\theta)$ rotationally-averaged offset.
  Pre-4.11.2 it was silently dropped.
* The Petzval term carries $H^2$, **not** a bare $\sigma^2$. $H$ is
  the Lagrange invariant ($H = y_m u_c - y_c u_m$, §4); for an object
  at infinity $H = f_\text{eff}\,\sigma$, so $H^2 = f_\text{eff}^2 \sigma^2$
  only in the small-angle / infinite-conjugate limit. Using bare
  $\sigma^2$ is dimensionally and numerically wrong -- off by
  $(y_\text{pupil})^2 \approx (D/2)^2$, which for a typical singlet is
  ~4 orders of magnitude of phantom field curvature (this is the 4.9
  fix: "Petzval term needs $|H|^2$, NOT bare $\sigma^2$").

**The convention is anchored to the code, in one place.**  The
Seidel totals returned by `seidel_coefficients` already absorb the
chief-ray field factors into $S_2$, $S_3$, $S_5$ via the Abbe
invariants $A_c \propto \sigma$ at each surface, so
$S_2 \propto \sigma$, $S_3 \propto \sigma^2$, $S_5 \propto \sigma^3$
already; only $S_4$ stays purely geometric and is scaled by $H^2$ in
the expansion above.  `seidel_wfe` recovers $H$ from the
`lagrange_invariant` (or the embedded `abcd`) that a 4.9+
`seidel_coefficients` / `seidel_field_sweep` result carries; if you
hand it a bare totals dict with only a `field_angle`, it falls back
to $H = \sigma$ with a one-time `RuntimeWarning` (the stale, magnitude-
shifted path -- avoid it). This single absorbed-$H$ convention is the
one used everywhere on this page (cf. Appendix A); strict Welford
(eq. 7.1 of Welford 1986) instead exposes $\sigma$ on every
field-dependent term and reports $\sigma$-independent $S_n$, which is
algebraically equivalent but reads differently against a textbook.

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
    # Seidel sums are returned in metres; *1e6 -> micrometres.
    print(f"{k} total = {seidel['total'][k] * 1e6:.3f} um")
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
from the totals using the six-term expansion above (with the
$H^2$-scaled Petzval and the $\tfrac{1}{4}S_3\rho^2$ DC companion);
pass it the result dict from either entry point.  Because those
result dicts carry the `lagrange_invariant` / `abcd` metadata,
`seidel_wfe` recovers $H$ automatically -- no need to supply
`field_angle` by hand.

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
six-term expansion (identical to the one anchored in Section 6 --
the convention is stated once there and just restated here):

$$
W \;=\; \tfrac{1}{8} S_1  \rho^4
       + \tfrac{1}{2} S_2  \rho^3 \cos\theta
       + \tfrac{1}{2} S_3  \rho^2 \cos^2\theta
       + \tfrac{1}{4} S_3  \rho^2
       + \tfrac{1}{4} S_4  H^2 \rho^2
       + \tfrac{1}{2} S_5  \rho \cos\theta
$$

with $\rho$ the normalised pupil radius and $H$ the **Lagrange
(optical) invariant** at the field point.  Each $S_n$ has units of
length (typically reported in $\mu$m or waves).  $S_4$ (Petzval) is
the **Hopkins sum** -- the intrinsic field-curvature coefficient,
*not* multiplied inside the symbol; the expansion does the scaling
explicitly, and that scaling is $H^2$ (Lagrange invariant squared),
**not** a bare $\sigma^2$.  For an object at infinity
$H = f_\text{eff}\,\sigma$, so $H^2 = f_\text{eff}^2 \sigma^2$ in the
small-angle / infinite-conjugate limit only; the bare-$\sigma^2$ form
is a stale proxy that is off by $\approx (D/2)^2$ and should not be
used (`seidel_wfe` emits a `RuntimeWarning` if it is forced down that
fallback).  The companion $\tfrac{1}{4}S_3\rho^2$ field-curvature DC
term is Welford eq. 7.11.

`la.seidel_coefficients` and `la.seidel_wfe` use this expansion (the
$H^2$ scaling and the $\tfrac{1}{4}S_3\rho^2$ DC companion are the
4.9 / 4.11.2 corrections to the older bare-$\sigma^2$, five-term
form).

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
formula

$$
S_4^{(k)} \;=\; -\,\frac{c_k\,(n_2 - n_1)}{n_1 n_2}
$$

(with $c_k = 1/R_k$ the surface curvature) -- note the **leading
minus sign**, matching Born & Wolf's $S_\mathrm{IV}$ convention
(*Principles of Optics* §4.4) and Welford's sign. This is the exact
form coded in `seidel.py`; flat surfaces ($c=0$) contribute exactly
zero, as Petzval requires.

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
