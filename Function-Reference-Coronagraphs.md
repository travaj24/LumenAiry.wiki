# Function Reference — Coronagraphs

A **coronagraph** hides a blindingly bright star so that a planet ten
billion times fainter, sitting a hair's-width away in the image,
becomes visible — like using your thumb to block the sun so you can
see a jet flying just beside it.  Every element below is one piece of
that thumb: a mask that snuffs out the star's on-axis light while
letting the off-axis companion through.

LumenAiry ships a small set of canonical coronagraph building
blocks, grouped by where they act and how they act:

- **Focal-plane amplitude mask** — the classical Lyot occulter
  ([`apply_lyot_focal_plane_mask`](#apply_lyot_focal_plane_mask)):
  a physical spot that *blocks* the stellar core.
- **Focal-plane phase masks** — the scalar vortex
  ([`apply_vortex_phase_mask`](#apply_vortex_phase_mask)), the
  four-quadrant
  ([`create_four_quadrant_phase_mask`](#create_four_quadrant_phase_mask)),
  and the eight-octant
  ([`create_eight_octant_phase_mask`](#create_eight_octant_phase_mask))
  masks: transparent plates that *re-phase* the starlight so it
  destructively cancels itself.
- **Pupil filters** — the Lyot stop
  ([`apply_lyot_stop`](#apply_lyot_stop)) and the entrance-pupil
  apodizer ([`apply_apodized_pupil`](#apply_apodized_pupil)):
  downstream/upstream irises that trim or taper the beam.
- **Analysis** — the radial contrast curve
  ([`coronagraph_contrast_curve`](#coronagraph_contrast_curve)) that
  turns a pair of PSFs into the performance metric coronagraphers
  actually report.

They live in
[`lumenairy.elements`](Function-Reference#optical-elements-lumenairy-elements)
and are exposed at the top level (`la.apply_lyot_focal_plane_mask`,
`la.apply_vortex_phase_mask`, `la.apply_lyot_stop`,
`la.apply_apodized_pupil`, `la.create_four_quadrant_phase_mask`,
`la.create_eight_octant_phase_mask`); the contrast-curve analysis
helper `la.coronagraph_contrast_curve` lives in
[`lumenairy.analysis`](Function-Reference-Analysis).

Two API shapes appear on this page:

- The **`apply_*` helpers are transmission filters**: each takes a
  complex field on a centred grid and returns the same-shape field
  with the appropriate amplitude / phase modulation applied.  No
  renormalisation — energy blocked by a mask or shaped by an
  apodiser is removed from the field, matching the physical
  behaviour of the corresponding hardware.
- The **`create_*` phase-mask builders return a complex `(N, N)`
  mask array**, which *you* multiply into the focal-plane field
  (`E_foc = E_foc * mask`).  They do not take or return `E_in` —
  they describe a piece of hardware, not an operation on a field.

> **Why these are easy.**  The hard part of a coronagraph
> simulation is sampling the diffracted starlight at the focal
> plane at sub-`λ·f/D` resolution.  That falls naturally on the
> [`fraunhofer_propagate_mft`](Function-Reference-Propagation#fraunhofer_propagate_mft)
> machinery; with the MFT family in place these helpers are
> ~10-line analytical filters that compose cleanly.

## Quick chooser

| You want… | Use | API shape |
|---|---|---|
| *Focal-plane amplitude mask* — block the on-axis stellar core (classical Lyot occulter, hard or soft edge) | [`apply_lyot_focal_plane_mask`](#apply_lyot_focal_plane_mask) | filter (`E_in → E_out`) |
| *Focal-plane phase mask* — scalar vortex (charge `l`) at the focal plane | [`apply_vortex_phase_mask`](#apply_vortex_phase_mask) | filter (`E_in → E_out`) |
| *Focal-plane phase mask* — four-quadrant phase-mask occulter (FQPM) | [`create_four_quadrant_phase_mask`](#create_four_quadrant_phase_mask) | builder (returns mask; you multiply) |
| *Focal-plane phase mask* — eight-octant phase-mask occulter (8OPM, tighter IWA) | [`create_eight_octant_phase_mask`](#create_eight_octant_phase_mask) | builder (returns mask; you multiply) |
| *Pupil filter* — annular Lyot stop in the downstream pupil | [`apply_lyot_stop`](#apply_lyot_stop) | filter (`E_in → E_out`) |
| *Pupil filter* — entrance-pupil graded-transmission apodiser (`cos²`, Gaussian, Sonine, …) | [`apply_apodized_pupil`](#apply_apodized_pupil) | filter (`E_in → E_out`) |
| *Analysis* — quantify performance as a radial contrast curve (vs `λ·f/D`) | [`coronagraph_contrast_curve`](#coronagraph_contrast_curve) | analysis (PSF pair → dict) |
| Resample focal-plane field at sub-`λ·f/D` resolution (and around off-axis points) | [`fraunhofer_propagate_mft`](Function-Reference-Propagation#fraunhofer_propagate_mft) | propagator |

---

## End-to-end pipeline

A canonical vortex+Lyot coronagraph evaluation, written in the
LumenAiry idiom:

```python
import numpy as np
import lumenairy as la

N, dx = 256, 8e-6                # entrance-pupil grid
wl = 1.31e-6                     # wavelength
D = 0.8 * N * dx                 # entrance pupil diameter
f = 0.1                          # 100 mm equivalent focal length

# 1. Build the entrance pupil and (optionally) apodise it.
E_pup = np.ones((N, N), dtype=np.complex128)
E_pup = la.apply_aperture(E_pup, dx,
                            shape='circular', params={'diameter': D})
# Comment in for an APLC-style apodisation:
# E_pup = la.apply_apodized_pupil(E_pup, dx, diameter=D,
#                                   apodization='cos2')

# 2. Forward propagate to the focal plane with sub-lam/D sampling
#    via Fraunhofer-MFT.
dx_focal = wl * f / (N * dx)               # natural focal pitch
E_foc = la.fraunhofer_propagate_mft(
    E_pup, f, wl, dx, dx_focal, N)

# 3. Apply the focal-plane mask -- choose ONE of:
E_foc = la.apply_vortex_phase_mask(E_foc, dx_focal, charge=2)
# E_foc = la.apply_lyot_focal_plane_mask(E_foc, dx_focal,
#                                          mask_diameter=4 * (wl * f / D),
#                                          profile='hard')
# (4 lambda*f/D, the standard Lyot-occulter size; dx_focal = lambda*f/(N*dx)
# is the natural focal pitch, distinct from lambda*f/D.)

# 4. Back to the pupil plane.
E_back = la.fraunhofer_propagate_mft(
    E_foc, f, wl, dx_focal, dx, N)

# 5. Filter through the Lyot stop.
E_lyot = la.apply_lyot_stop(E_back, dx, outer_diameter=0.85 * D)

# 6. Forward propagate to the final imaging plane and measure
#    contrast.  Both PSFs MUST share normalize='none' so the
#    intensities are directly comparable.
psf, dx_psf = la.compute_psf(E_lyot, wl, f, dx, normalize='none')
ref_psf, _ = la.compute_psf(E_pup, wl, f, dx, normalize='none')

# 6a. Quick scalar check: the on-axis intensity ratio.
print(f'on-axis intensity ratio: '
      f'{psf.max() / ref_psf.max():.3e}')

# 6b. Library-idiomatic metric: the full RADIAL contrast curve, not
#     a single on-axis number.  Pass pupil_diameter_m=D so the x-axis
#     is correctly scaled in lambda*f/D (omitting it emits a
#     RuntimeWarning and falls back to the pre-4.9 pix_per_lam_over_D=N
#     approximation, which is wrong for MFT-zoomed focal grids).
curve = la.coronagraph_contrast_curve(
    psf, ref_psf, dx_psf, wl, f, pupil_diameter_m=D)
# curve['r_lam_over_D']  -> separation axis in lambda*f/D
# curve['contrast']      -> azimuthal-mean contrast at each radius
import matplotlib.pyplot as plt
plt.loglog(curve['r_lam_over_D'], curve['contrast'])
```

For a charge-2 vortex + 0.85 D Lyot stop **on a 256×256 grid via
`fraunhofer_propagate_mft`**, the on-axis intensity ratio is
suppressed by 2-3 orders of magnitude relative to the
un-coronagraphed pupil.  This is sampling-limited, not
architecture-limited: the theoretical contrast of an ideal
charge-2 vortex on a clean circular pupil approaches the float64
floor (~10⁻¹²) when the focal plane is oversampled by 4-8×;
realistic hardware floors (chromatic vortex retardance,
fabrication errors) put real-world space-coronagraph designs in
the 10⁻⁸ to 10⁻¹⁰ band (see Mawet et al. 2010 for charge-2
chromatic limits).  Raising the Lyot stop to 0.95 D and the
vortex to charge 4 yields ~5-6 orders of contrast in this same
demo at small inner working angles.  See
[`validation/elements/test_elements.py`](https://github.com/travaj24/LumenAiry/blob/main/validation/elements/test_elements.py)
for the test-harness version of the above.

---

## `apply_lyot_focal_plane_mask`

```python
apply_lyot_focal_plane_mask(E_in, dx, mask_diameter, *,
                            profile='hard', sigma=None,
                            xc=0.0, yc=0.0, dy=None) -> E_out
```

Focal-plane occulter — the classical Lyot mask.  Blocks the
on-axis stellar PSF core, leaving diffracted starlight to
propagate through the downstream Lyot stop.

| Parameter | Description |
|---|---|
| `E_in` | Complex `(Ny, Nx)` focal-plane field. |
| `dx` | Focal-plane grid spacing [m]. |
| `mask_diameter` | Diameter of the occulting mask [m].  Coronagraphs typically size in units of `λ·f/D` — 2-4 `λ·f/D` for ground-based, smaller for space. |
| `profile` | `'hard'` (default), `'gaussian'`, or `'sin2'`.  See below. |
| `sigma` | Gaussian width [m] for `profile='gaussian'`.  Defaults to `mask_diameter / 6`. |
| `xc`, `yc` | Mask centre [m]. |
| `dy` | y-pitch [m].  Defaults to `dx`. |

**Profile shapes**

| `profile` | Transmission `T(r)` | When to use |
|---|---|---|
| `'hard'` | `0` inside, `1` outside | Reference classical Lyot.  Introduces Gibbs ringing into the Lyot pupil → limits final contrast. |
| `'gaussian'` | `1 - exp(-r² / (2 σ²))` | Smooth-edged mask.  Trades inner working angle for cleaner final contrast.  Approximates the Roddier-style band-limited mask. |
| `'sin2'` | `sin²(π r / D)` inside, `1` outside | Simple band-limited mask in the Kuchner-Traub family.  Smooth transition at the edge. |

**Why smooth edges help.**  A hard mask's abrupt `0→1` edge behaves
like the sharp edge of a slit: when the field is transformed back to
the pupil it *rings* (the Gibbs phenomenon), sloshing starlight
outward past the Lyot stop where it leaks into the final image.  A
soft (`gaussian` / `sin2`) edge is like fading a curtain instead of
slamming a shutter — far less light rings around it.  The price is
that a softer edge also lets some near-axis starlight through, so the
inner working angle worsens.  This is the central trade of amplitude
masks: sharper edge → smaller IWA but more ringing; softer edge →
cleaner contrast but a larger blind zone around the star.

Energy blocked by the mask is removed (not renormalised).

---

## `apply_vortex_phase_mask`

```python
apply_vortex_phase_mask(E_in, dx, *, charge=2,
                        xc=0.0, yc=0.0, dy=None) -> E_out
```

Scalar focal-plane vortex.  Applies an azimuthal phase
`exp(i · l · θ)` where `l = charge` and `θ` is the polar angle
around `(xc, yc)`.

Combined with a downstream Lyot stop this is the
**vector-/scalar-vortex coronagraph** — the standard architecture
for high-contrast imaging at small inner working angles.

**Why a phase spiral nulls the star.**  The on-axis star forms a
*centred, circularly symmetric* spot on the mask.  Stamping the
`exp(i·l·θ)` twist onto that symmetric spot and propagating it back
to the pupil makes the starlight interfere destructively with itself
and pile up *entirely outside* the original pupil edge — where the
Lyot stop then trims it away.  The planet's image is *not* centred on
the singularity, so its light keeps its shape and passes straight
through.  Analogy: stir a perfectly centred ripple in a cup and the
energy races outward to the rim; an off-centre splash, by contrast,
just slides across intact.  This is why the vortex achieves a tiny
inner working angle while a physical occulting spot cannot — it
removes the star without ever covering the spot of sky right next to
it.

| Parameter | Description |
|---|---|
| `E_in` | Complex `(Ny, Nx)` focal-plane field. |
| `dx` | Focal-plane grid spacing [m]. |
| `charge` | Topological charge `l`.  Even charges (2, 4, 6, 8, …) produce nulls at the chief; charge 2 (AGPM design [Mawet et al. 2005]) and charge 4 are the standard astronomical values. |
| `xc`, `yc` | Vortex centre [m]. |
| `dy` | y-pitch [m]. |

**Notes**

- Amplitude is unchanged (pure phase mask); the energy
  redistribution happens at the downstream Lyot stop.
- The phase is undefined at `r = 0`; this routine forces
  `phase = 0` on the central **half-pixel cell**
  ($|x| < \mathrm{d}x/2$ and $|y| < \mathrm{d}y/2$ about
  $(x_c, y_c)$), not just the single origin point.  On an even-$N$
  centred grid the origin sits on a *pixel corner*, so this
  half-pixel window can null phase across a small up-to-$2\times2$
  block of pixels.  The simulated mask still aliases slightly even at
  very fine grids — the central-pixel ambiguity is $\ell$-fold for
  charge $\ell$ (a charge-2 vortex has 2-fold ambiguity at $r = 0$;
  charge-4 has 4-fold), so higher charges benefit more from
  oversampling.  Use an oversampled focal-plane sampling
  ([`fraunhofer_propagate_mft`](Function-Reference-Propagation#fraunhofer_propagate_mft)
  with a small `dx_out`) to minimise the alias.
- Sign convention follows the rest of the library:
  ``exp(-i ω t)`` time dependence, ``θ = atan2(y - yc, x - xc)``.
- **Charge vs throughput.**  Higher even charges deepen the
  on-axis null (cleaner contrast at small angular separations)
  at the cost of a larger inner working angle (IWA) and lower
  off-axis throughput.  Rough scaling on a clear circular pupil:
  IWA scales roughly linearly in $\ell/2$; near the axis the
  off-axis *amplitude* throughput grows as $\alpha^{\ell}$, so the
  off-axis PSF-peak **intensity** at separation
  $\alpha < \alpha_\mathrm{IWA}$ rises as
  $(\alpha/\alpha_\mathrm{IWA})^{2\ell}$ (Mawet et al. 2005;
  Jenkins 2008).  Concretely the planet light is suppressed as
  $\alpha^{4}$ for charge 2 and $\alpha^{8}$ for charge 4 inside the
  IWA — i.e. a higher charge digs a wider, steeper "moat" around the
  star.  Physically: the planet has to sit far enough off-axis that
  its image is *not* caught in the singularity's null; the higher the
  charge, the wider that null and the farther out the planet must be
  to escape it.  For ground-based AO-corrected observation choose
  charge 2 for maximum off-axis throughput; for space-based
  deeper-contrast targets choose charge 4 or 6 and accept the IWA
  penalty.  See [[Physics-XII-Coronagraphy]] for the convention
  disambiguation (three different "throughput" scalings appear in the
  literature; the one above is the near-axis $\alpha^{2\ell}$ intensity
  family).

---

## `create_four_quadrant_phase_mask`

```python
create_four_quadrant_phase_mask(N, dx, *,
                                phase_step=np.pi, center=None) -> mask
```

Four-quadrant phase mask (FQPM, Rouan et al. 2000) — a focal-plane
phase-mask coronagraph.  The focal plane is split into four quadrants
by the `x` and `y` axes; one diagonal pair carries a `phase_step`
retardation and the other pair carries none.  For the canonical
`phase_step = π` it is a perfect on-axis nuller for a circularly
symmetric pupil: the half-wave step on opposing quadrants makes the
centred starlight cancel exactly when propagated back to the pupil,
where the Lyot stop trims the residual.

**Intuition.**  Think of it as a coarse, four-petal cousin of the
vortex.  Where the vortex winds the phase smoothly through a full
turn, the FQPM applies the same destructive symmetry in two flat
half-wave steps — cheaper to fabricate (just two etch depths) and
achromatic-friendly, but it leaves four diffraction "dead lines"
along the quadrant boundaries where a planet would be lost.

**API shape.**  Unlike the `apply_*` helpers, this **returns the
complex `(N, N)` mask** — the caller multiplies it into the
focal-plane field:

```python
mask = la.create_four_quadrant_phase_mask(N, dx_focal)   # (N, N) complex
E_foc = E_foc * mask                                     # you apply it
```

| Parameter | Description |
|---|---|
| `N` | Side length of the square `(N, N)` output grid [pixels]. |
| `dx` | Focal-plane grid spacing [m].  Retained for API symmetry / physical-unit centring; the mask magnitude itself is dimensionless. |
| `phase_step` | Phase shift [rad] on the `X·Y < 0` diagonal quadrant pair.  Defaults to `np.pi` (the canonical FQPM); other values give partial nullers. |
| `center` | `(row, col)` pixel index of the mask centre.  `None` ⇒ grid centre `(N // 2, N // 2)`. |

Returns a complex `(N, N)` array: `exp(i · phase_step)` where
`X·Y < 0` and `1 + 0j` elsewhere (including on the axes).  Magnitude
is unity everywhere — it is a pure phase plate.

---

## `create_eight_octant_phase_mask`

```python
create_eight_octant_phase_mask(N, dx, *,
                               phase_step=np.pi, center=None) -> mask
```

Eight-octant phase mask (8OPM, Murakami et al. 2008) — refines the
FQPM by splitting each 90° quadrant into two 45° octants and
alternating the phase between *adjacent* octants.  Doubling the number
of sectors tightens the inner working angle relative to the FQPM and
breaks the residual on-axis leakage that a non-circular pupil leaves
through a four-quadrant design.

**Intuition.**  More petals = a finer approximation to the vortex's
smooth phase winding, so the null gets tighter and cleaner — at the
cost of *eight* diffraction dead lines instead of four (twice as many
narrow blind alleys radiating from the star).  It sits between the
FQPM (coarsest, easiest to make) and the scalar vortex (smoothest,
best IWA) on the "how finely do you spiral the phase" spectrum.

**API shape.**  Same as the FQPM — it **returns the complex `(N, N)`
mask**, which you multiply into the focal field:

```python
mask = la.create_eight_octant_phase_mask(N, dx_focal)
E_foc = E_foc * mask
```

| Parameter | Description |
|---|---|
| `N` | Side length of the square `(N, N)` output grid [pixels]. |
| `dx` | Focal-plane grid spacing [m].  Retained for API symmetry. |
| `phase_step` | Phase shift [rad] applied on the alternating octants.  Defaults to `np.pi` (the canonical 8OPM). |
| `center` | `(row, col)` pixel index of the mask centre.  `None` ⇒ grid centre `(N // 2, N // 2)`. |

Returns a complex `(N, N)` array that alternates between
`exp(i · phase_step)` and `1 + 0j` across the eight angular octants
(octant index `⌊(θ + π)/(π/4)⌋`, with `θ = atan2(y, x)`; even octants
get phase `0`, odd octants get `phase_step`).  Magnitude is unity
everywhere.

---

## `apply_lyot_stop`

```python
apply_lyot_stop(E_in, dx, *, outer_diameter, inner_diameter=0.0,
                xc=0.0, yc=0.0, dy=None) -> E_out
```

Downstream pupil annular aperture used in the pupil plane
following a coronagraphic focal-plane mask.  Functionally
equivalent to
[`apply_aperture(..., shape='annular', ...)`](Function-Reference#optical-elements-lumenairy-elements)
but named to match coronagraph literature and given a more
ergonomic kwarg surface.

| Parameter | Description |
|---|---|
| `E_in` | Complex `(Ny, Nx)` pupil-plane field. |
| `dx` | Pupil-plane grid spacing [m]. |
| `outer_diameter` | Stop outer diameter [m].  Typically 0.85-0.95 × entrance pupil. |
| `inner_diameter` | Optional central obstruction [m].  Use for systems with secondary obscurations, or for tight contrast tuning. |
| `xc`, `yc` | Stop centre [m]. |
| `dy` | y-pitch [m]. |

**Why undersize the stop.**  The focal-plane mask does not destroy
the starlight — it *scatters* it to the **rim** of the downstream
pupil (a bright diffracted ring just inside the geometric pupil
edge).  The Lyot stop is simply an iris stopped down just *inside*
that rim, so the bright ring is clipped while the planet's interior
light passes.  That is exactly why the rule of thumb is `0.85–0.95 D`
and never `1.0 D`: a full-diameter stop would leave the diffracted
starlight in the beam and defeat the coronagraph.  A vortex pushes
its starlight tighter against the very edge (it piles up *outside*
the original pupil), so a vortex can tolerate a more generous
`0.95 D` stop, whereas a hard-edge Lyot mask sprays light further in
and wants the tighter `0.85 D`.

Rule of thumb: for a hard-edge focal plane mask use
`outer = 0.85 D`, `inner = 0`; for a vortex coronagraph use
`outer = 0.95 D` and the same `inner = 0`.  Specialty designs
(shaped-pupil, APLC) need design-specific stops; build them
directly via
[`apply_aperture`](Function-Reference#optical-elements-lumenairy-elements)
with a custom mask.

---

## `apply_apodized_pupil`

```python
apply_apodized_pupil(E_in, dx, diameter, *,
                     apodization='cos2', exponent=2,
                     sigma=None, xc=0.0, yc=0.0,
                     dy=None) -> E_out
```

Entrance-pupil apodiser.  Replaces the hard-edge pupil with a
smooth amplitude distribution that suppresses the high-frequency
diffraction wings of the PSF.  Used at the entrance pupil of
apodized-pupil Lyot coronagraphs (APLC, Soummer 2005) and
shaped-pupil coronagraphs (Kasdin et al. 2003) — a simpler-to-
evaluate analog of the optimal Kasdin / Soummer apodisations.

**Intuition.**  Apodizing is a soft lens vignette — or, in
signal-processing terms, a *window function* applied to the pupil.
A hard pupil edge is a sharp boundary, and the Fourier transform of a
sharp edge is a slowly-decaying ripple: those are the bright Airy
rings (sidelobes) that would otherwise drown a faint companion.
Tapering the pupil transmission gently to zero at the rim removes that
hard boundary, so the diffraction rings collapse far below the
companion's brightness — exactly the way a Hanning or Gaussian window
suppresses spectral leakage in an FFT.  The trade is a slightly wider
PSF core (you have thrown away light at the pupil edge), so the
inner working angle grows a little.

| `apodization` | Profile (with `ρ = 2 r / D ∈ [0, 1]`, zero outside) | Notes |
|---|---|---|
| `'cos2'` (default) | `T(ρ) = cos²(π/2 · ρ)` | Hanning-window-style soft edge.  First null at ~1.5 `λ·f/D`, sidelobes ~30 dB below peak. |
| `'cos_power'` | `T(ρ) = cosⁿ(π/2 · ρ)` with `n = exponent` | Higher `n` ⇒ smoother edge, fainter sidelobes, wider core. |
| `'gaussian'` | `T(ρ) = exp(-(r / σ)² / 2)` | Pure Gaussian (Strehl-optimal for a fixed-area pupil).  Requires `sigma`. |
| `'sonine'` | `T(ρ) = (1 - ρ²)^exponent` | Sonine / Bracewell family.  `exponent = 1` is the simple Bartlett taper. |

Energy removed by the apodisation is NOT renormalised.

> **Optimal apodisation.**  These analytic profiles are starting
> points, not optimal in the Kasdin / Soummer / Vanderbei sense.
> For target contrast curves use these baselines and refine with
> the prolate-spheroidal or shaped-pupil designs from the
> coronagraph-design literature.

---

## `coronagraph_contrast_curve`

```python
coronagraph_contrast_curve(psf_coro, psf_ref, dx_focal, wavelength,
                           f_eff, *, pupil_diameter_m=None,
                           n_radii=64, max_lam_over_D=20.0,
                           center=None, azimuthal='mean') -> dict
```

The canonical **post-coronagraph performance metric**.  Given a
coronagraphed intensity PSF and the un-coronagraphed reference PSF of
the same pupil, it returns the **radial contrast** — the local
coronagraphed intensity divided by the reference *peak* intensity — as
a function of angular separation in units of `λ·f/D`.  This is what
coronagraph papers plot: one curve says "at 3 λ/D this design buys
you 10⁻⁸ contrast," which a single on-axis ratio cannot.  Lives in
[`lumenairy.analysis`](Function-Reference-Analysis); reach for it
instead of computing `psf.max() / ref.max()` by hand.

**Intuition.**  A coronagraph's job is not to dim the star at one
point but to clear a *dark moat* around it.  This function walks
outward in concentric rings, asks "how bright is the leftover light
in this ring compared with the star's true peak?", and plots the
answer versus distance — exactly the planet-detection threshold an
observer cares about.

| Parameter | Description |
|---|---|
| `psf_coro` | Intensity PSF `(N, N)` of the coronagraphed system. |
| `psf_ref` | Intensity PSF `(N, N)` of the *same* pupil with the masks removed, setting the contrast denominator (its peak).  Compute both with the **same** normalisation — `normalize='none'` so intensities are directly comparable. |
| `dx_focal` | Focal-plane grid spacing [m]. |
| `wavelength` | Operating wavelength [m]. |
| `f_eff` | Effective focal length [m]. |
| `pupil_diameter_m` | Entrance-pupil diameter `D` [m].  **Recommended.**  Sets the absolute scale via `pix_per_lam_over_D = λ·f_eff / (D·dx_focal)`.  Omitting it emits a `RuntimeWarning` and falls back to the pre-4.9 `pix_per_lam_over_D = N` approximation — correct only for the natural FFT pitch (no zero-padding, no MFT zoom), and wrong for the oversampled focal grids typical in coronagraphy. |
| `n_radii` | Number of radial bins.  Defaults to `64`. |
| `max_lam_over_D` | Outer radius of the curve in `λ·f_eff/D`.  Defaults to `20.0`. |
| `center` | `(xc_pix, yc_pix)` pixel coords of the chief.  `None` ⇒ brightest pixel of `psf_ref`. |
| `azimuthal` | Per-radius azimuthal reduction (see below).  Defaults to `'mean'`. |

**Azimuthal reduction** — how the ring of values at each radius is
collapsed to one number:

| `azimuthal` | Meaning |
|---|---|
| `'mean'` (default) | Textbook "average contrast curve." |
| `'median'` | Robust against a few bright residual speckles. |
| `'rms'` | Raw `√(mean(I²))` — **includes** any non-zero residual bias, so it is *not* the noise floor. |
| `'std'` | Mean-subtracted `√(mean((I − mean(I))²))` — the true **1-σ speckle-noise floor**, the right metric for detection limits. |

**Returns** a `dict` with keys `'r_lam_over_D'` (radial bin centres in
`λ·f_eff/D`), `'contrast'` (the `(n_radii,)` contrast values),
`'r_pixels'` (bin centres in pixels), `'peak_ref'` (the denominator),
and `'center'` (chief pixel coords).

```python
curve = la.coronagraph_contrast_curve(
    psf_coro, psf_ref, dx_focal, wl, f, pupil_diameter_m=D,
    azimuthal='std')          # 1-sigma speckle floor
plt.loglog(curve['r_lam_over_D'], curve['contrast'])
```

---

## Sampling the far field off-axis (`centre_out`)

When you want the contrast *at a specific planet location* rather than
a full radial sweep, sample the far field directly there.
[`fraunhofer_propagate_mft`](Function-Reference-Propagation#fraunhofer_propagate_mft)
takes a `centre_out=(x, y)` argument — the physical `(x, y)` centre of
the output grid [m], defaulting to `(0.0, 0.0)`.  Set it to the
exoplanet's offset (relative to the stellar chief image) to zoom a
fine sub-`λ·f/D` grid onto that point without zero-padding the input
pupil to enormous sizes:

```python
# Zoom a fine grid onto a planet 5 lambda*f/D off-axis in +x.
planet_x = 5.0 * (wl * f / D)
E_planet = la.fraunhofer_propagate_mft(
    E_lyot, f, wl, dx, dx_focal_fine, N_zoom,
    centre_out=(planet_x, 0.0))
```

This is the Bluestein chirp-Z trick that makes high-contrast imaging
codes tractable: you pay for resolution only where you look.

---

## See also

- [[Function Reference Propagation]] — the **MFT family**
  (`fresnel_propagate_mft`, `fraunhofer_propagate_mft`,
  `angular_spectrum_propagate_mft`) is what makes
  coronagraph-grid propagation tractable.  Without them you'd
  need to zero-pad the input pupil by the coronagraph-zoom
  factor.
- [[Function Reference Analysis]] —
  [`coronagraph_contrast_curve`](#coronagraph_contrast_curve) (the
  idiomatic post-coronagraph radial contrast metric documented
  above), `compute_psf`, `radial_power_bands` (encircled energy →
  contrast curves), `polychromatic_psf` (chromatic broadband
  contrast).
- [[Function Reference]] — the optical-elements table at the
  top level for everything else (apertures, masks, Zernike,
  turbulence).
- `validation/elements/test_elements.py` — the test that
  demonstrates >100x on-axis suppression for a charge-2 vortex
  + 0.85 D Lyot stop.

## References

[1] **Lyot, B.** (1939). The study of the solar corona without
   an eclipse. *Monthly Notices RAS* **99**, 580.
[2] **Mawet, D., Riaud, P., Absil, O., Surdej, J.** (2005).
   Annular Groove Phase Mask Coronagraph.  *ApJ* **633**, 1191.
[3] **Soummer, R.** (2005).  Apodized Pupil Lyot Coronagraphs for
   Arbitrary Telescope Apertures.  *ApJ* **618**, L161.
[4] **Kasdin, N.J., Vanderbei, R.J., Spergel, D.N., Littman, M.G.**
   (2003).  Extrasolar planet finding via optimal apodized-pupil
   and shaped-pupil coronagraphs.  *ApJ* **582**, 1147.
[5] **Soummer, R., Pueyo, L., Sivaramakrishnan, A., Vanderbei, R.J.**
   (2007).  Fast computation of Lyot-style coronagraph
   propagation. *Opt. Express* **15**, 15935.  (The matrix-Fourier-
   transform approach that the MFT propagator family implements.)
[6] **Rouan, D., Riaud, P., Boccaletti, A., Clénet, Y., Labeyrie, A.**
   (2000).  The Four-Quadrant Phase-Mask Coronagraph. I. Principle.
   *PASP* **112**, 1479.
[7] **Murakami, N., Nishikawa, J., Yokochi, K., Tamura, M., Baba, N.,
   Abe, L.** (2008).  Eight-Octant Phase-Mask Coronagraph.
   *PASP* **120**, 1112.
[8] **Jenkins, C.** (2008).  Optical vortex coronagraphs on ground-based
   telescopes.  *MNRAS* **384**, 515.  (Near-axis $\alpha^{\ell}$
   amplitude / $\alpha^{2\ell}$ intensity throughput scaling.)
