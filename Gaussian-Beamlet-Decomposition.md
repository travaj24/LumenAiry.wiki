# Gaussian Beamlet Decomposition (GBD)

GBD represents an arbitrary complex field as a sum of overlapping
Gaussian beamlets that are each propagated analytically. It is
the lumenairy answer to "I want to propagate a field through a
stack of refractive optics with curved surfaces, but ASM is
under-sampled for the steep marginal-ray angles I have."

[← back to Function Reference](Function-Reference)

## Why beamlets

Angular Spectrum (ASM) propagates by FFT-multiply-IFFT. It
becomes inaccurate when the field carries significant power at
angles past the bandlimit $\lambda/(2 dx)$. To correctly
sample a fan of strongly-converging chief rays + their per-ray
Gaussian envelopes, ASM needs a pixel pitch fine enough to resolve
the highest spatial frequency present — which in tight focusing
or wide-FOV imaging means a colossal grid.

GBD sidesteps the bandlimit. Each beamlet has its own analytic
ABCD-matrix propagator that is **paraxial-exact in the beamlet's
chief-ray frame**. Because each beamlet's tilt is absorbed into
its local frame, the residual angular content per beamlet is small
even when the global field carries steep angles — that's the
regime where GBD beats ASM.  Reconstructing the field at the
destination plane is a coherent sum.

**The flashlight picture.**  Think of the full wavefront as a
crowd of people each walking in a slightly different direction.
ASM forces you to describe the whole crowd on one fixed camera
grid, so when some people sprint off at a steep angle the grid
can no longer resolve them and smears them into their neighbours
(aliasing).  GBD instead hands each person their own little
flashlight beam — a Gaussian *beamlet* — and lets each one walk
in its own straight line.  Because every beamlet only ever has to
describe the *small* angular spread around its **own** direction,
no single beamlet moves steeply relative to its own frame, and the
sampling never aliases.  You pay for this freedom with a coherent
sum at the very end (adding up all the flashlights, phase and all,
so they interfere correctly).

One caveat on that picture: in the current implementation a beamlet's
*direction* is set by the ray trace **through the system's surfaces** —
each base ray bends at every lens / ABCD element, so a beam that *acquires*
its angles from the optics (a collimated input converging to a focus) is
exactly GBD's sweet spot, and it validates beautifully there (a
collimated-to-focus case matches ASM to a field correlation of 0.99999 and
0.5% amplitude RMS). The **input decomposition itself is position-only**: at
the source plane every beamlet is launched axially, and the field's local
tilt is carried in the beamlet *amplitude*, not its direction. A source that
*already* carries steep angles at the input plane (a strongly tilted or
diverging beam) is therefore not walked off correctly by the default path —
pass **`direction_sampling=True`** for the position-*and*-direction
("Husimi" / Gabor) decomposition: each beamlet is then launched along the
field's local wavevector $k = \nabla(\arg E) = \mathrm{Im}((\nabla E)/E)$, so
the tilt lives in the *direction* and walks off correctly. (Validated: a 2°
tilted Gaussian tracks ASM's centroid to a fraction of a pixel with
`direction_sampling=True`, where the position-only path lands ~25% short.)
When the local phase gradient is *not* grid-resolved (change $> \pi$ per
pixel), fall back to HFPI or sub-aperture ASM.

(Strictly: the per-beamlet ABCD is exact in the paraxial-Gaussian
sense around the local chief ray.  The leading correction is the
quartic wavefront term beyond the quadratic (Gaussian) curvature:
the accumulated phase error of a beamlet propagated a distance $z$
scales as

$$\frac{\pi z}{\lambda} \frac{\theta_\text{local}^4}{4}$$

— i.e. it grows with the propagation distance measured in Rayleigh
ranges, and it is evaluated at the small *per-beamlet* angle
$\theta_\text{local}$ rather than the *global* field angle the ASM
bandlimit cares about.  That replacement of the global angle by the
much smaller local angle is the whole point of GBD.)

## When to use GBD

| You want... | GBD vs alternatives |
|---|---|
| Propagation through a refractive system with NA above `~0.3` and a simulation grid that can't resolve the tilted spatial frequencies | **GBD** |
| Aberration analysis of a lens prescription where you need PSF / MTF at multiple field points without rebuilding the field | **GBD** with `propagate_gbd_through_prescription` |
| A pure-ASM problem (collimated through paraxial optics) | ASM is much faster |
| Diffraction by a hard aperture | ASM, or HFPI for first-principles validation |
| Tight-focus imaging at NA > 0.7 | Richards-Wolf vector model |

## Quickstart

```python
import lumenairy as la
import numpy as np

# Source: 1 mm 1/e^2 Gaussian
N, dx, wavelength = 256, 8e-6, 1.31e-6
x = (np.arange(N) - N/2) * dx
X, Y = np.meshgrid(x, x)
w0 = 0.5e-3
E_in = np.exp(-(X**2 + Y**2) / w0**2).astype(np.complex128)

# Propagate 100 mm through free space via GBD.  Recommended for
# converging or strongly-tilted geometries; for this collimated
# case ASM is ~5x faster but GBD agrees to sub-1% peak intensity.
E_out = la.propagate_gbd(
    E_in, z=100e-3, wavelength=wavelength, dx=dx,
    waist_factor=1.0,    # beamlet 1/e^2 = waist_factor * dx * sample_step
    sample_step=1,       # one beamlet per grid pixel; 2-4 for speed
    chunk_beamlets=4096, # memory knob; default fine for most cases
)
```

`propagate_gbd_freespace(E_in, dx, *, z=..., wavelength=...)` is
also available with kwarg-only ordering; prefer the canonical
`propagate_gbd` shown above.  Both `la.propagate_gbd` and
`la.propagate_gbd_freespace` are first-class public symbols in
`lumenairy.__all__` — neither is a soft wrapper that may move.

The collimated case above is the GBD-agrees-with-ASM **sanity
check**, not where GBD earns its keep.  GBD's advantage shows up
when the field carries steep angles — a converging or tilted beam.
For a focusing beam, run it through a thin lens so each beamlet
genuinely walks off-axis:

```python
# Converging case: collimated Gaussian -> thin lens -> focus.
# This is the geometry where ASM under-samples the marginal rays
# and GBD wins, because each beamlet stays paraxial in its OWN frame.
E_focus = la.propagate_gbd_thin_lens(
    E_in, dx,
    z_to_lens=10e-3,        # source -> lens gap
    focal_length=50e-3,     # ideal thin lens
    z_lens_to_output=50e-3, # lens -> output (= focal plane)
    wavelength=wavelength,
    waist_factor=1.0, sample_step=1,
)
```

### Via the dispatcher

GBD is also reachable through the unified
[[propagate dispatcher|Function-Reference-Propagation#smart-dispatch-propagate]]:

```python
# Free space:
E_out = la.propagate(E_in, z=100e-3, wavelength=wavelength, dx=dx,
                     method='gbd')
# Through a prescription (system ABCD):
E_out = la.propagate(E_in, wavelength=wavelength, dx=dx,
                     method='gbd', prescription=presc)
```

`method='auto'` will itself choose `'gbd'` over `'maslov'` for a
prescription containing an aspheric surface when
`accuracy in ('balanced', 'accurate')` (see `dispatch.py`).  For
grid resampling, the dispatcher takes `output_grid=(N_out, dx_out)`
and forwards it as `output_shape` + `output_dx` internally.

## Algorithm in three steps

The three function calls are one continuous physical story:
**decompose** = chop the field into flashlights; **propagate** =
let the ABCD optics bend each flashlight (free space lets it spread,
a lens focuses it); **reconstruct** = stand at the screen and add
up every flashlight's glow, keeping track of phase so they
interfere.

1. **`decompose_field_to_beamlets(E_in, dx, *, wavelength, waist_factor=1.0, sample_step=1, z_input_plane=0.0)`**
   *(chop the field into flashlights.)* Place a Gaussian centred at
   every grid pixel (or every Nth pixel if `sample_step > 1`).
   There is **no linear-system solve and no least-squares fit**:
   each beamlet is assigned a closed-form complex amplitude equal
   to the local field sample times the pixel area over the beamlet
   normalisation, $A_{ij} = E_\text{in}[i,j] \Delta^2/(\pi w_0^2)$
   (where $\Delta =$ `sample_step * dx` and $w_0 =$ `waist_factor * dx`).
   Returns a `BeamletBundle` with **five** fields:
   `positions`, `directions`, `Q` (the complex beam parameter, the
   central state variable), `amplitude`, and `waist0`.
   `z_input_plane` (default `0.0`) sets the axial coordinate of the
   decomposition plane.

   > **Q sign convention.**  `bundle.Q` stores the *engineering*
   > $1/q$ parameter, $q_\text{code} = \overline{q_\text{physics}}$;
   > at the waist $Q = -i/z_R$ (note the *negative* imaginary part).
   > Reconstruction renders the physical field with the library's
   > $e^{-i\omega t}$ / forward $e^{+ikz}$ convention as
   > $\exp\big(+\tfrac{1}{2} i k \overline{Q} \rho^2\big) = > \exp\big(+i k \rho^2 / (2 q_\text{physics})\big)$.  A reader
   > who derives $q = -i z_R$ from the Physics-VII formula and then
   > inspects `bundle.Q` will see the opposite-sign imaginary part —
   > that is by design, not a bug.

2. **Propagate each beamlet** through the system using its ABCD
   matrix *(bend each flashlight)*. For free-space:
   `propagate_beamlets_freespace(bundle, z_distance, wavelength, *, n_medium=1.0)`
   — `n_medium` is the refractive index of the propagation medium.
   For a thin lens: `apply_thin_lens_to_beamlets(bundle, focal_length, wavelength, *, centre=(0,0))`.
   For an arbitrary system, apply the **four scalar** elements of
   the paraxial system ABCD matrix:
   `apply_abcd_to_beamlets(bundle, A, B, C, D, wavelength, axial_opl=None)`.
   This takes the four numbers $A, B, C, D$ directly — **not** a
   2×2 matrix object.  Each beamlet's $Q$ transforms as
   $Q_\text{out} = (C + D Q_\text{in})/(A + B Q_\text{in})$.

   > **`axial_opl` (absolute-phase piston).**  When supplied, this
   > adds the system's chief-ray axial optical path length as the
   > phase $e^{+i k_0 L_\mathrm{ax}}$, giving the output an
   > *absolute* axial-phase reference.  Without it the field is
   > correct up to an overall constant piston — fine in isolation,
   > but it will **not coherently superpose** with a separately
   > propagated reference arm (ASM / Fresnel). The three-leg helpers
   > accumulate this leg-by-leg automatically; the single-ABCD path
   > only gets it if you pass it.

3. **`reconstruct_field_from_beamlets(bundle, *, Ny, Nx, dx, centre=(0,0), wavelength, chunk_beamlets=4096)`**
   *(add up the flashlights at the screen.)* Coherently sum every
   beamlet's transverse profile onto the output grid. All arguments
   after the bundle are keyword-only.

For the common end-to-end "free space → optics → free space"
case, `propagate_gbd_through_prescription(E_in, dx, prescription, *, wavelength=...)`
walks the steps for you — note `dx` is the **second positional**
argument, before `prescription`, and `wavelength` is keyword-only.
It calls `system_abcd_prescription` to obtain the paraxial system
ABCD, computes the axial OPL automatically (emitting a
`RuntimeWarning` and proceeding *without* the absolute-phase
reference if that computation fails), then applies it beamlet-by-beamlet.

## Knobs

| Knob | What it controls | Default | Tradeoff |
|---|---|---|---|
| `sample_step` | One beamlet every Nth pixel | 1 | Larger = faster but loses high-spatial-frequency content |
| `waist_factor` | Beamlet 1/e^2 width relative to `dx * sample_step` | 1.0 | Smaller = sharper basis; larger = more overlap and conditioning |
| `chunk_beamlets` | How many beamlets in flight per ABCD apply | 4096 | Memory vs throughput |
| `output_dx` | Output grid spacing | same as input | Useful for far-field densification |
| `output_shape` | Output grid shape `(Ny, Nx)` (shape only) | same as input | Resize the output canvas without changing the pitch |

> **`output_shape` vs `output_grid`.**  As of v5.2 the sub-propagators
> take `output_shape=(Ny, Nx)` for the shape-only meaning.  The old
> `output_grid` kwarg on a sub-propagator now emits a
> `DeprecationWarning` (it used to mean `(Ny, Nx)`).  If you want
> actual grid *resampling*, go through the dispatcher with
> `propagate(method='gbd', output_grid=(N_out, dx_out), ...)`, whose
> `output_grid` canonically means `(N_out, dx_out)`.

**What `waist_factor` physically buys you.**  `waist_factor` sets
how fat each beamlet is relative to the pixel spacing.  Too thin
(small factor) and neighbouring beamlets barely overlap — the
reconstructed field picks up a bumpy, ridged texture because the
basis under-covers the gaps between samples.  Too fat (large factor)
and every beamlet overlaps many neighbours, so many nearly-identical
Gaussians must delicately cancel — numerically ill-conditioned and
slow.  `waist_factor=1.0` (beamlet $1/e^2$ ≈ one sample step) is the
sweet spot: neighbours overlap at roughly the $1/e$ level, like
overlapping roof shingles that leave no gaps but don't stack ten
deep.

**Cost scales with the beamlet count.**  More beamlets = finer
sampling = slower, and the count is $(N/s)^2$.
So halving `sample_step` quadruples both the work and the memory;
conversely, doubling `sample_step` on a smooth field is a ~4×
speedup at little accuracy cost.

> **How many beamlets do I actually need?**  The decomposition
> launches `(N/sample_step)²` beamlets, so the count tracks the
> sampling, not a separate knob.  Practical starting points:
>
> | Field content | `sample_step` | Beamlet count on N = 1024 |
> |---|---|---|
> | Smooth, paraxial (Gaussian + low aberration) | `4-8` | 16 k – 65 k |
> | Mild high-frequency texture (slow phase ramps) | `2` | 262 k |
> | High-NA / sharply-varying phase | `1` | ~1 M |
>
> If reconstruction error exceeds a few × 10⁻³ on a clean test
> field, halve `sample_step` before fiddling with `waist_factor`.
> If runtime is the limit and the field is smooth, doubling
> `sample_step` while keeping `waist_factor=1.0` typically gives
> a ~4× speedup at no measurable accuracy cost.

## What GBD is NOT good at

* **Hard apertures.** A beamlet does not stop at an aperture
  edge; you must apply the aperture mask before decomposition or
  in a post-step. Even then, the beamlet edge spills over the
  aperture by `~waist`. For diffraction by hard apertures, ASM
  or HFPI is the correct tool.

  *Why it smears.*  A Gaussian has infinitely soft,
  exponentially-decaying tails — there is no sharp place where it
  stops.  So a hard knife-edge that should cast a crisp diffraction
  fringe instead gets blurred by roughly one beamlet waist.  If you
  need the sharp Fresnel ringing of a real aperture, the field
  itself has to be band-*unlimited* right at the edge — which is
  exactly what [[ASM|Physics-III-Free-Space-Propagation#2-angular-spectrum-method-asm-exact-band-limited-propagation]] / HFPI
  represent and GBD, built from band-limited Gaussians, cannot.
* **Diffractive surfaces with multiple orders.** Each beamlet is
  a single propagating mode; a diffractive surface that splits
  one input into many orders requires beamlet-multiplication
  at the surface, which the current GBD path does not do.
  Combine with `apply_doe_phase_traced` (ray-side) for that case.
* **High-fidelity polarisation.** The current GBD is scalar.
* **Strongly tilted or diverging *source* fields — by default.** The
  *default* (position-only) decomposition assigns every beamlet an axial
  `(0, 0, 1)` direction, so a source that already carries steep angles at the
  input plane keeps that tilt in the amplitude phase and is *not* walked off
  correctly (the field correlation vs ASM falls from 0.997 collimated to ~0.96
  at 0.5° and degrades further with angle). **Fix: pass
  `direction_sampling=True`** — the Husimi decomposition launches each beamlet
  along the local wavevector and tracks ASM to a fraction of a pixel (see
  "flashlight picture" above). Two residual cases still want HFPI /
  sub-aperture ASM: (a) the local phase gradient is under-sampled (phase
  change $> \pi$ per pixel), and (b) *multi-valued* local directions at a
  point (a field with several overlapping congruences / a fold caustic),
  which a single direction per beamlet cannot represent. Converging beams
  through optics are unaffected either way — the directions there come from
  the lens / ABCD kick, not the input decomposition.

## API summary

All of the following are exported in `lumenairy.__all__` and
reachable as `la.<name>`.

| Function | Purpose |
|---|---|
| `propagate_gbd(E, z, wavelength, dx, **kwargs)` | Canonical-order free-space GBD (recommended). Pass `direction_sampling=True` for the Husimi (position+direction) decomposition of a tilted/diverging source. |
| `propagate_gbd_freespace(E, dx, *, z, wavelength, ...)` | Alternate kwarg-only signature; same physics. |
| `propagate_gbd_thin_lens(E, dx, *, z_to_lens, focal_length, z_lens_to_output, wavelength, ...)` | Three-leg geometry: source → gap → thin lens → gap → output. |
| `propagate_gbd_through_prescription(E, dx, prescription, *, wavelength, ...)` | Walk a sequential prescription via its system ABCD (`dx` is positional; `wavelength` keyword-only). |
| `gbd_freespace_subdomain(in_surface, out_surface, *, wavelength, ...)` | GBD-based free-space propagator for one [[MHS|Physics-VII-Phase-Space-and-Asymptotic#6-multi-huygens-surface-cascading-hfpi-across-a-system]] sub-aperture (see below). |
| `decompose_field_to_beamlets`, `propagate_beamlets_freespace`, `apply_thin_lens_to_beamlets`, `apply_abcd_to_beamlets` *(four scalars `A, B, C, D`, not a matrix)*, `reconstruct_field_from_beamlets` | Lower-level building blocks. |
| `BeamletBundle` | Container for a beamlet ensemble: `positions`, `directions`, `Q`, `amplitude`, `waist0`. |

### Sub-domain / MHS interop

`gbd_freespace_subdomain(in_surface, out_surface, *, wavelength,
waist_factor=1.0, sample_step=1, chunk_beamlets=4096)` wraps the
GBD free-space propagator as a single
[[Multi-Huygens-Surface|Physics-VII-Phase-Space-and-Asymptotic#6-multi-huygens-surface-cascading-hfpi-across-a-system]]
sub-aperture: it propagates the field from one Huygens surface to
the next with GBD instead of ASM/HFPI on that leg, so a pipeline can
mix propagators surface-by-surface (use GBD across a strongly-tilted
refractive leg, ASM across a collimated one). The sibling
`prescription_subdomain` does the same for a full prescription leg.

## Validation

`validation/propagators/test_gbd.py` (summarised in
[[Validation-and-Accuracy]]) covers — with the **actual** asserted
tolerances:

* **Decomposition bookkeeping.** Beamlet count equals
  $(N/s)^2$ exactly; every beamlet's $Q$ has a
  *negative* imaginary part (the engineering $Q$ convention).
* **ABCD evolution.** Free-space propagation changes $Q$; a thin
  lens decrements $\mathrm{Re}(Q)$ by exactly $-1/f$ to relative
  error $< 10^{-6}$.
* **Gaussian peak evolution.** A Gaussian propagated half a
  Rayleigh range has its peak amplitude reduced by the analytic
  factor $1/\sqrt{1 + (z/z_R)^2}$ to within **15 %**
  (`waist_factor=2.0`, `sample_step=2`).
* **GBD vs ASM agreement.** For a collimated Gaussian propagated
  $0.5 z_R$, the GBD peak matches the exact
  `angular_spectrum_propagate` peak to relative error $< 5$%.
* **Analytic-Gaussian accuracy where ASM aliases.** Propagated past
  ~1 Rayleigh range on a grid whose discrete Fresnel ratio
  $Q = z\lambda/(N dx^2)$ exceeds 1, GBD reproduces the *closed-form*
  Gaussian beam to sub-percent profile error (and $\to 0$ as the source
  sampling $w_0/dx$ grows), while plain `angular_spectrum_propagate`
  aliases — the expanding beam's tails wrap the periodic FFT grid (the
  $Q>1$ regime of [[Physics-III-Free-Space-Propagation]] §1.1). Padding
  the ASM grid removes ASM's error; GBD needs none. So the bullet above
  is the comparison at low $Q$ (ASM exact); **at $Q>1$ GBD is the more
  accurate reference**, not the other way round. Pinned by
  `test_gbd_vs_analytic_gaussian_Q_gt_1`.
* **Power conservation.** Total power is conserved through
  free-space GBD to relative error $< 5$%.
* **Thin-lens focusing.** `propagate_gbd_thin_lens` produces a
  higher peak at the focal plane ($z=f$) than off-focus ($z=2f$).
* **Through-prescription focus.** GBD through an N-BK7 singlet
  prescription (extended by its BFL) lands the peak within
  **5 pixels** of the grid centre, and the output is finite and
  the right shape.

(These are deliberately *loose* engineering tolerances — GBD is a
paraxial complex-ray method, not a band-exact propagator. The
tighter inter-library Gaussian-beam intensity cross-checks live in
[[Validation-and-Accuracy#multi-library-gaussian-beam-intensity-5-library]].)

## See also / References

- [[Physics-VII-Phase-Space-and-Asymptotic#4-gaussian-beamlet-decomposition-gbd]] —
  the conceptual derivation, including the $A_i$ beamlet
  amplitude formula.
- **Greynolds, A. W.** (1986). Vector formulation of the
  ray-equivalent method for general Gaussian beam propagation.
  *Proc. SPIE* **560**, 33.  The foundational GBD paper.
- **Worku, N. G., Gross, H.** (2019). Gaussian pulsed-beam
  decomposition. *Adv. Opt. Photon.* **11**, 188.  Modern review
  of the family.
- **Cerullo, G., De Silvestri, S.** (2003). Ultrafast optical
  parametric amplifiers. *Rev. Sci. Instrum.* **74**, 1.  GBD-style
  beamlet decompositions in nonlinear optics.

The `propagate_gbd_freespace` kwarg-only signature is supported
indefinitely alongside the canonical-order `propagate_gbd`.
