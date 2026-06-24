# Physics XII: Coronagraphy and High-Contrast Imaging

> **Audience.**  Goodman / Saleh-Teich-level undergraduate familiar
> with Fourier optics, the angular spectrum method, and the
> Airy/sinc structure of a diffraction-limited PSF.  Prior chapters
> [[Physics-III-Free-Space-Propagation]] (PSF formation) and
> [[Physics-XI-Adaptive-Optics]] (the wavefront-control layer that
> sits beneath every coronagraph) are recommended pre-reading.
>
> **Conventions.**  Time dependence $e^{-i \omega t}$, SI throughout,
> field $E(x, y; z)$, wavenumber $k = 2\pi/\lambda$.  Focal-plane
> coordinates use $\lambda f / D$ as the natural diffraction unit.
> See [[Theory-and-Conventions]] for the master reference.

A coronagraph is an optical instrument designed to defeat the
overwhelming brightness contrast between a star and the planets,
disks, or jets that orbit it.  Direct imaging of an Earth-Sun-
analog system requires a contrast ratio of approximately
$10^{10}$ — the planet is ten billion times fainter than the
diffraction-limited stellar core, separated from it by a few
$\lambda / D$.  No conventional imaging system can achieve this:
the diffraction pattern of the unobstructed star buries the
companion's signal under its own sidelobes.

This chapter develops the four building blocks LumenAiry implements
for coronagraphic high-contrast imaging:

1. The **Lyot coronagraph** — a focal-plane occulter combined with a
   downstream Lyot stop
   ([`la.apply_lyot_focal_plane_mask`](Function-Reference-Coronagraphs),
   [`la.apply_lyot_stop`](Function-Reference-Coronagraphs)).
2. The **vortex coronagraph** — an azimuthal-phase focal-plane mask
   ([`la.apply_vortex_phase_mask`](Function-Reference-Coronagraphs)),
   plus its piecewise-constant cousins, the **four-quadrant** and
   **eight-octant phase masks**
   ([`la.create_four_quadrant_phase_mask`](Function-Reference-Coronagraphs),
   [`la.create_eight_octant_phase_mask`](Function-Reference-Coronagraphs)).
3. **Apodized pupils** — graded-transmission entrance masks that
   suppress sidelobes at the source
   ([`la.apply_apodized_pupil`](Function-Reference-Coronagraphs)).
4. **Contrast curves** — the radial-intensity reduction that
   quantifies coronagraph performance
   ([`la.coronagraph_contrast_curve`](Function-Reference-Coronagraphs)).

We close with an end-to-end pipeline: a vortex + Lyot stop system
delivering > 2 orders of magnitude on-axis suppression on a clean
test pupil, and the contrast-curve recipe that turns the
coronagraphed PSF into a science-grade detection threshold.

---

## 1. The contrast problem

### The 1/r^3 diffraction envelope

A circular aperture of diameter $D$ illuminated by a plane wave
forms an Airy PSF at the focal plane.  The on-axis peak intensity is

$$
I_0 = \left( \frac{\pi D^2}{4 \lambda f} \right)^2
$$

and the radial profile is

$$
I_{\text{Airy}}(r) = I_0 \left[ \frac{2 J_1(\pi r D / \lambda f)}{\pi r D / \lambda f} \right]^2.
$$

At large angles the **envelope** of the Airy pattern decays as
$\sim 1 / r^3$ (the squared Bessel function rolls off as $1/r$
asymptotically and the prefactor adds another $1/r^2$).  Quantitatively
at $r = 10 \lambda f / D$ the envelope is approximately
$10^{-4}$ of the peak; at $r = 30 \lambda f / D$ it is
$10^{-6}$.  This is the **unmodified diffraction floor** — the
contrast you get with no coronagraph at all.

The star is not a problem because it is bright *per se* — it is a
problem because its own diffraction rings, set by the sharp edge of
the telescope pupil, are still $\sim 10^{-4}$ of the peak out where
the planet lives, and the planet is $10^{-10}$.  So you are trying to
spot a candle sitting next to a searchlight, where the searchlight's
stray glow *at the candle's position* is already a million times
brighter than the candle itself.  Every coronagraph architecture
below is a different way to soften or steer that pupil-edge glow — not
to dim the searchlight (you cannot), but to keep its scattered light
out of the patch of sky where the candle sits.

### Where the bar is set

Direct imaging of unresolved exoplanets requires:

| Target type | Wavelength | Required contrast | Required IWA |
|---|---|---|---|
| Hot Jupiter (self-luminous), thermal IR | $\sim 5$ µm | $10^{-5}$ - $10^{-6}$ | 0.1 arcsec ($\sim 10 \lambda/D$ on a ~10 m telescope) |
| Young giant planet (reflected light), near-IR | $\sim 1.6$ µm | $10^{-7}$ - $10^{-8}$ | 0.05 arcsec ($\sim 3 \lambda/D$ on a ~25 m telescope) |
| Mature Jupiter analog (reflected light), visible | $\sim 0.55$ µm | $10^{-9}$ | 0.1 arcsec ($\sim 3 \lambda/D$ on a ~3 m telescope) |
| **Earth-Sun analog** (reflected light), visible | $\sim 0.55$ µm | $10^{-10}$ | 0.05 arcsec ($\sim 3 \lambda/D$ on a ~7 m telescope) |

The inner working angle (IWA) is the smallest angular separation at
which a planet is detectable.  Closer separations require lower
IWAs; smaller IWAs are harder because the coronagraph's null is
finite in extent.  Most coronagraph architectures advertise IWAs
around $1-3 \lambda/D$, with the smallest values restricted to
charge-2 vortex masks under perfect wavefront control.

For comparison, the Airy-envelope intensity at $r = 3 \lambda f/D$ is

$$
\frac{8}{\pi (3\pi)^3} \approx 3 \times 10^{-3}
$$

seven to eight orders of magnitude above the Earth-Sun bar.  The
coronagraph has to bridge that gap.

### The two failure modes

A coronagraph must defeat **two** sources of starlight at the
science focal plane:

1. The **on-axis stellar PSF core** — the central peak of the Airy
   pattern.  This is the easy one: a finite-extent opaque mask in
   the focal plane stops it cold.
2. The **diffracted stellar sidelobes** — the extended Airy rings
   and rim diffraction from the entrance pupil.  This is the hard
   one: even with the core blocked, the sidelobes from the un-
   stopped pupil rim leak around the focal-plane mask and reach the
   detector.

The genius of Bernard Lyot's 1939 solar-corona instrument was the
realisation that the second failure mode has a clean cure: a
**downstream pupil stop** smaller than the entrance pupil
intercepts the rim-diffraction light before it reaches the science
camera.  Every modern coronagraph architecture is a variation on
this two-stage Lyot-plus-stop principle, with the focal-plane mask
varying in form (hard-edge, smooth-edge, vortex, band-limited) and
the apodisation moved between the entrance pupil, the focal plane,
and the Lyot pupil.

### Photon-shot-noise floor

Below the coronagraph's residual-speckle floor, the detection
threshold is photon-shot-noise limited:

$$
C_{\text{photon}}(r) = \frac{n_\sigma \sqrt{I_{\text{star}}(r) \cdot \tau_{\text{exp}}}}{I_{\text{star, peak}} \cdot \tau_{\text{exp}}}
= n_\sigma \sqrt{\frac{I_{\text{star}}(r)}{I_{\text{star, peak}}^2 \cdot \tau_{\text{exp}}}}
$$

where $n_\sigma$ is the detection significance, $I_{\text{star}}(r)$
is the residual stellar *photon rate* at separation $r$ (photons /
second), $I_{\text{star, peak}}$ is the peak stellar photon rate at
the same units, and $\tau_{\text{exp}}$ is the integration time
(seconds).  The two forms are equivalent; the second makes the
$1/\sqrt{\tau}$ shot-noise scaling explicit.  This sets the
**deepest contrast** achievable for fixed observing time; the
coronagraph's job is to reduce $I_{\text{star}}(r)$ at the science
separations so that this shot-noise floor reaches the planet level
in a reasonable number of hours.  [Section 5](#photon-noise-and-observation-time-scaling)
rederives this same floor in the contrast variables $C(r)$ and
$N_\star$ used by the contrast-curve API; the two forms are
identical.

---

## 2. Lyot coronagraph

### Physical picture

The classical Lyot coronagraph has four optical planes:

```
Entrance pupil  --F-->  Focal plane #1  --F^-1-->  Lyot pupil  --F-->  Science focal plane
     (E_pup)             (with occulter)             (with stop)         (final image)
```

where $F$ denotes a Fourier transform (Fraunhofer propagation).
The occulter blocks the on-axis stellar PSF core; the Lyot stop in
the relayed pupil blocks the rim diffraction from the now-occulted
pupil; the science camera images the small leftover starlight plus
any off-axis planet.

The two stops are **complementary**: without the focal-plane mask
the Lyot stop alone just dims the image uniformly; without the
Lyot stop the focal-plane mask alone leaves the rim diffraction
free to spread back into the field.  Both are needed.

### Mathematical model

Let $A(x, y) = 1$ inside the entrance pupil of diameter $D$ and 0
outside, illuminated by an on-axis plane wave of unit amplitude.
The focal-plane field is the Fourier transform of the pupil:

$$
E_{f}(u, v) = \mathcal{F}\lbrace A\rbrace \left( \frac{u}{\lambda f}, \frac{v}{\lambda f} \right)
$$

For a circular pupil this is the Airy function

$$
E_f \propto \frac{J_1(\pi r D / \lambda f)}{r}.
$$

The occulter $M(u, v)$ is a hard-edge mask:

$$
M(u, v) = \begin{cases} 0 & r < R_{\text{mask}} \\ 1 & r \geq R_{\text{mask}} \end{cases}
$$

After the occulter the focal-plane field is $E_f \cdot M$.
Fraunhofer-back-propagating to the Lyot pupil:

$$
E_{\text{Lyot}}(x, y) = \mathcal{F}^{-1}\lbrace E_f \cdot M\rbrace(x, y) = A(x, y) - \mathcal{F}^{-1}\lbrace E_f \cdot (1 - M)\rbrace(x, y).
$$

The second term is the **inverse Fourier transform of the blocked
core**.  Because the blocked core is compact and centred, its
inverse transform is a smooth function that spreads across the
entire Lyot pupil.  The key insight: the difference

$$
A(x, y) - \mathcal{F}^{-1}\lbrace E_f (1 - M)\rbrace
$$

is **enriched at the pupil edge** — the un-occulted Lyot field is
dominated by rim diffraction.

The Lyot stop $L(x, y) = 1$ inside diameter $D_L < D$, 0 outside
removes that rim:

$$
E_{\text{Lyot, out}}(x, y) = L(x, y) \cdot E_{\text{Lyot}}(x, y).
$$

A final Fraunhofer transform produces the science image.  For
hard-edge masks $L = 0.85 D$ is the textbook rule of thumb; for
smoother focal-plane masks (Gaussian, sin^2) the Lyot stop can be
larger because the rim contamination is less severe.

### Code: la.apply_lyot_focal_plane_mask + la.apply_lyot_stop

A Lyot coronagraph in LumenAiry composes the helpers with the
matrix-Fourier-transform (MFT) propagator family
([`fraunhofer_propagate_mft`](Function-Reference-Propagation)),
which lets us sample the focal plane at arbitrary sub $\lambda f/D$
resolution without zero-padding the input pupil:

```python
import numpy as np
import lumenairy as la

N, dx = 256, 8e-6
wl = 1.31e-6
D = 0.8 * N * dx
f = 0.1
dx_focal = wl * f / (N * dx)   # natural focal pitch

# 1. Entrance pupil.
E_pup = la.apply_aperture(
    np.ones((N, N), dtype=complex), dx,
    shape='circular', params={'diameter': D})

# 2. Focal plane #1: apply the occulter.
E_foc = la.fraunhofer_propagate_mft(E_pup, f, wl, dx, dx_focal, N)
# Occulter diameter: 4 lambda*f/D.  Note dx_focal = lambda*f/(N*dx) is
# the natural focal pitch, while lambda*f/D = lambda*f/(fillfac*N*dx)
# is the Airy-disc unit (here fillfac=0.8, so lambda*f/D = 1.25*dx_focal).
mask_diameter_lf_over_D = 4 * (wl * f / D)
E_foc = la.apply_lyot_focal_plane_mask(
    E_foc, dx_focal,
    mask_diameter=mask_diameter_lf_over_D,
    profile='hard')

# 3. Lyot pupil: back-propagate and stop.
E_back = la.fraunhofer_propagate_mft(E_foc, f, wl, dx_focal, dx, N)
E_lyot = la.apply_lyot_stop(E_back, dx, outer_diameter=0.85 * D)

# 4. Science focal plane.
psf, _ = la.compute_psf(E_lyot, wl, f, dx, normalize='none')
```

### Profile choices for the focal-plane mask

The `profile` argument of [`apply_lyot_focal_plane_mask`](Function-Reference-Coronagraphs)
selects the mask shape:

| `profile` | Transmission `T(r)` | Tradeoff |
|---|---|---|
| `'hard'` | 0 inside, 1 outside | Highest IWA-to-mask-size ratio; introduces Gibbs ringing into the Lyot pupil that limits final contrast. |
| `'gaussian'` | `1 - exp(-r^2 / 2 sigma^2)` | Smooth edge -> cleaner Lyot pupil -> deeper contrast; trades IWA. |
| `'sin2'` | `sin^2(pi r / D_mask)` inside | Band-limited (Kuchner-Traub family); intermediate IWA / contrast trade. |

In practice the smooth-edged variants are preferred for ground-based
imaging where the residual wavefront aberrations dominate over the
mask design.  The hard-edge classical Lyot is most useful as a
reference and for systems with very tightly controlled wavefronts.

### Why both stops are required

If we omitted the Lyot stop, the science image would contain not
just the occulter's hole but also the **un-modified rim of the
Lyot pupil**, which is essentially the original Airy ring pattern
shifted by the inverse transform of the missing core.  The net
result: the on-axis core is gone, but the Airy rings (the bright
features that contain most of the contrast-limiting light) survive
unchanged.  The Lyot stop strips the pupil edge so that the
diffraction pattern of the **inner** part of the Lyot pupil — which
has been filtered through the focal-plane mask — is what propagates
to the science camera.

Conversely, with only the Lyot stop and no focal-plane mask, the
on-axis Airy core remains undiminished at the science plane (the
Lyot stop is in the wrong plane to block it; it only blocks
spatial-frequency content above $D_L / 2 \lambda f$, which is the
high end of the Airy ring sequence, not the core).

A plumbing analogy makes the two-stage logic stick.  The
focal-plane mask is a drain cover placed under the main jet of water
(the PSF core): it stops the jet from hitting the floor (the science
camera) directly.  But the jet splashes off the rim of the cover and
runs outward along the pupil edge.  The Lyot stop is a second,
slightly smaller drain that catches that rim runoff before it can
spread back across the floor.  Neither drain alone keeps the floor
dry — the cover stops the jet but not the splash, and the second
drain catches splash that, without the cover, would be drowned by the
full jet anyway.  You need both, in that order.

---

## 3. Vortex coronagraphs

### Physical picture

A **vortex coronagraph** replaces the amplitude-blocking focal-plane
mask with a **phase-only** mask carrying an azimuthal phase ramp:

$$
M_{\text{vortex}}(u, v) = e^{i \ell \theta}
$$

where $\theta = \arctan(v / u)$ is the polar angle around the
chief ray and $\ell$ is the integer **topological charge**.  Unlike
the Lyot occulter, the vortex mask is fully transmissive — no
amplitude is removed at the focal plane.  Yet for the right
choice of $\ell$ it sends **all** of the on-axis stellar light
outside the downstream Lyot stop, achieving in principle a perfect
null at the chief.

The key intuition: a constant-modulus, azimuthally-varying phase
adds a definite amount of orbital angular momentum (OAM) to every
photon passing through the mask.  For a purely on-axis source, the
resulting Lyot-pupil field has support **outside** the original
pupil aperture — so a downstream Lyot stop with $D_L \leq D$ blocks
all of it.  For an off-axis source the OAM-imprinted field is
shifted by the source position, so a fraction of its energy survives
the Lyot stop and reaches the science camera.

A more visceral way to see it: think of the vortex as a **swizzle
stick** that spins the on-axis starlight's phase one full turn around
the optical axis (charge 2 = two full turns).  For a perfectly
centred point source this twist makes the relayed pupil field pile up
entirely in a thin ring *just outside* the original pupil rim — like
water spun to the edge of a glass, leaving the middle empty.  A
slightly undersized Lyot stop ($D_L \leq D$) sits inside that ring
and catches none of it.  A planet sits off-centre, so its twisted
field lands partly back **inside** the stop and survives.  That one
geometric fact — on-axis light flung out of the pupil, off-axis light
not — is the whole trick, and unlike the Lyot occulter it throws the
starlight out *without blocking any focal-plane light at all*.

### Mathematical derivation (charge l = 2)

Consider the simplest non-trivial case, $\ell = 2$, applied to a
circular pupil of diameter $D = 2 a$ illuminated on-axis.  In
polar focal-plane coordinates $(r_f, \theta_f)$, the field is

$$
E_f(r_f, \theta_f) \propto \frac{2 J_1(2 \pi a r_f / \lambda f)}{2 \pi a r_f / \lambda f} \cdot e^{-i \omega t}.
$$

(Azimuthally symmetric — the pure Airy pattern.)  Applying the
vortex multiplies by $e^{i 2 \theta_f}$:

$$
E_f^{\text{after}}(r_f, \theta_f) = E_f(r_f, \theta_f) \cdot e^{i 2 \theta_f}.
$$

Inverse-Fourier-transforming to the Lyot pupil
($x = r_p \cos\phi_p, y = r_p \sin\phi_p$):

$$
E_{\text{Lyot}}(r_p, \phi_p) = \mathcal{F}^{-1}\lbrace E_f e^{i 2 \theta_f}\rbrace(r_p, \phi_p).
$$

A standard identity for Fourier transforms in polar coordinates
states that multiplying the transform by $e^{i \ell \theta_f}$ is
equivalent to applying the operator

$$
(\partial_x + i \partial_y)^{\ell} \cdot r^{-\ell}
$$

to the inverse transform (up to constants).  For an
azimuthally-symmetric pupil $A(r_p)$ the result of charge-2
transformation is a function with **all of its energy outside the
original pupil radius $a$**:

$$
E_{\text{Lyot}}^{\ell=2}(r_p, \phi_p) = \begin{cases} 0 & r_p \leq a \\ \text{some smooth function} & r_p > a \end{cases}
$$

(See the appendix for the explicit calculation.)  A Lyot stop with
outer diameter $D_L \leq D$ therefore extinguishes the on-axis
starlight completely — a **perfect chief-ray null** for the ideal
case of a circular pupil, perfect wavefront, perfect mask, infinite
sampling.

For an off-axis source at angular separation $\alpha$ from the
chief, the focal-plane field is shifted by $\alpha f$:

$$
E_f^{\text{planet}}(r_f, \theta_f) = E_f(\text{shifted}) \cdot e^{i 2 \theta_f}
$$

The shift breaks the azimuthal symmetry; the vortex no longer
fully dumps the light outside the pupil; a fraction passes through
the Lyot stop and forms the planet PSF on the science camera.

**Throughput scaling — three conventions in the literature.**  The
$\alpha$-dependence of "vortex throughput" reported in different
papers is for three different physical quantities, all related but
not identical:

| Quantity | Small $\alpha$ scaling | Reference |
|---|---|---|
| **Field amplitude** in the Lyot plane at separation $\alpha$ | $\alpha^{\ell}$ | Foo, Palacios & Swartzlander 2005 |
| **PSF-peak intensity throughput** (planet-PSF peak / no-coronagraph peak) | $\alpha^{2\ell}$ for $\ell \ge 2$ even | Mawet et al. 2010 (review) |
| **PSF-core integrated throughput** | depends on planet-image footprint integration domain | Ruane et al. 2018 |

Physically the two rows are the same statement seen twice: a
charge $\ell$ vortex twists the on-axis field so hard that an
*on-axis* source ($\alpha = 0$) is dumped entirely outside the Lyot
stop.  An off-axis source escapes the trap only because it is
displaced; close to the axis the surviving field amplitude grows
linearly-to-the $\ell$-th-power in the displacement, $\sim \alpha^{\ell}$, and the **intensity** (amplitude squared) therefore
grows as $\alpha^{2\ell}$.  This is why higher charges null harder
but cost inner working angle: a charge-4 vortex's planet light is
choked off as $\alpha^{8}$, vanishing far faster near the axis than
a charge-2's $\alpha^{4}$.

LumenAiry's `coronagraph_contrast_curve` reports the PSF-peak
intensity throughput convention (row 2).  For a charge-2 vortex this
reduces to $\alpha^{4}$:

$$
T_{\text{vortex}, \ell=2}(\alpha) \approx \left( \frac{\alpha}{\alpha_{\text{IWA}}} \right)^{4}
$$

For higher even charges the PSF-peak scaling is $\alpha^{2\ell}$
(so $\alpha^{8}$ for charge 4), **not** the field-amplitude form
$\alpha^{\ell}$ that appears in some early write-ups and which mixes
the field-amplitude and intensity scalings.  Quote the convention
explicitly whenever you cite a throughput number.

The reference IWA is $\alpha_{\text{IWA}} \approx 0.9 \lambda/D$ for
charge 2 on a clear circular pupil (50% PSF-peak throughput
crossover; the often-cited $0.5\lambda/D$ is the *theoretical* IWA
limit for an infinite-resolution focal plane and undersells the
penalty of finite sampling).  Higher charges push $\alpha_{\text{IWA}}$
outward roughly linearly in $\ell$.

### Even vs odd charge

Only **even** topological charges produce on-axis nulls for
azimuthally-symmetric pupils.  An odd-charge vortex
($\ell = 1, 3, 5, \ldots$) leaves a residual cross-shaped pattern
inside the Lyot pupil that survives any concentric stop.  Standard
astronomical vortex masks are $\ell = 2$ (the AGPM design,
Mawet et al. 2005), $\ell = 4$ (the ELT-class standard), or
$\ell = 6, 8$ for ultra-deep nulls at the cost of larger IWAs.

### Vortex vs amplitude masks

The headline advantage of a vortex mask over a Lyot occulter is
**throughput**: the vortex is phase-only, so for a perfectly
imaged off-axis source well outside the IWA the throughput
approaches 100%, modulated by the $\alpha^{2\ell}$ intensity rolloff
close to the IWA.  A hard-edge Lyot
occulter blocks **all** light inside the mask diameter, so a planet
landing within $4 \lambda f / D$ of the chief sees zero
throughput regardless of its angular separation.  For close-in
companions (3-5 $\lambda / D$) the vortex therefore detects
planets the Lyot mask would have nominally missed.

The cost is sensitivity to wavefront errors: the vortex's on-axis
null depends on the exact $e^{i \ell \theta}$ phase pattern being
present in the focal-plane field.  Any wavefront aberration that
breaks the input pupil's azimuthal symmetry — including tip-tilt
jitter, coma, astigmatism — leaks starlight back through the Lyot
stop.  Vortex coronagraphs typically need adaptive-optics
stabilisation an order of magnitude tighter than Lyot occulters to
deliver their full contrast potential.

### Code: la.apply_vortex_phase_mask

```python
# Drop-in replacement for the focal-plane occulter in the Lyot pipeline:
E_foc = la.apply_vortex_phase_mask(E_foc, dx_focal, charge=2)
```

Only the central cell needs special handling — the $e^{i \ell \theta}$
phase is undefined at $r = 0$, so LumenAiry forces the phase to zero
on every cell within half a pixel of the centre.  Concretely the
mask sets `phase = 0` wherever both $|x - x_c| < \tfrac12 dx$ and
$|y - y_c| < \tfrac12 dy$.  On an odd $N$ grid the centre sits on a
single pixel and exactly one cell is zeroed; on an **even $N$** grid
the centre falls on a cell boundary, so up to a $2\times 2$ block of
cells can satisfy the half-pixel test and be forced to zero phase.
Either way, use an oversampled focal-plane grid
([`fraunhofer_propagate_mft`](Function-Reference-Propagation) with a
small `dx_out`, or the `centre_out=` off-axis sampling below) to keep
this central anomaly from leaking energy back to the Lyot pupil — at
high resolution the central cell(s) contain a negligible fraction of
the total focal-plane energy.

> **Tip — zoom onto the planet.**  `fraunhofer_propagate_mft` accepts
> a `centre_out=(x, y)` argument (physical metres) that re-centres the
> Bluestein chirp-Z output grid on an arbitrary off-axis point without
> re-gridding or zero-padding the pupil.  Set it to a planet's
> $(\alpha f, 0)$ image location to sample the far field densely around
> the companion — exactly the high-contrast use case the docstring
> calls out — instead of paying for a fine grid across the whole field.

---

## 3b. Quadrant and octant phase masks (FQPM / 8OPM)

### Physical picture

The vortex's azimuthal ramp $e^{i \ell \theta}$ is a *continuous*
twist.  The **four-quadrant phase mask** (FQPM, Rouan et al. 2000)
and **eight-octant phase mask** (8OPM, Murakami et al. 2008) are its
piecewise-constant cousins: instead of a smooth spiral they chop the
focal plane into angular sectors and stamp a flat $\pi$ phase step on
alternating ones.  Think of the vortex as a smoothly wound helical
staircase and the FQPM as the same staircase replaced by four flat
landings, two of them lifted by half a wavelength.

For an azimuthally symmetric on-axis PSF the $\pi$-shifted sectors
carry light that is exactly out of phase with the un-shifted sectors,
and because the geometry is balanced the two halves cancel on the
optical axis — a perfect on-axis null, just like the even-charge
vortex.  An off-axis (planet) source breaks that balance and survives.
The trade is the reverse of the vortex's smoothness: the sector
*edges* are hard discontinuities, so FQPM/8OPM null deeply on a clean
circular pupil but leak along the quadrant boundaries and on
non-circular (spider/obstructed) pupils.  The 8OPM's finer eight-way
chop tightens the inner working angle and suppresses some of that
boundary leakage relative to the FQPM, at the cost of more dead
diagonal area where a planet can hide.

### Mathematical model

FQPM transmission, with $(x, y)$ measured from the chief:

$$
M_{\text{FQPM}}(x, y) = \begin{cases} e^{i \pi} & x y < 0 \\ 1 & x y \geq 0 \end{cases}
$$

i.e. a $\pi$ step on the two diagonal quadrants where $x$ and $y$
have opposite signs.  The 8OPM bins the polar angle
$\theta = \mathrm{atan2}(y, x)$ into eight $45^\circ$ octants and
alternates $0 / \pi$ between adjacent octants:

$$
M_{\text{8OPM}}(r, \theta) = \exp\left(i \pi \cdot \big(\lfloor (\theta + \pi)/(\pi/4) \rfloor \bmod 2\big)\right).
$$

Both are **unit-magnitude** everywhere (pure phase masks, like the
vortex) — no light is blocked at the focal plane; the on-axis
extinction happens by destructive interference and is finished off by
the downstream Lyot stop.

### Code: la.create_four_quadrant_phase_mask / create_eight_octant_phase_mask

Unlike `apply_lyot_focal_plane_mask` and `apply_vortex_phase_mask`
(which take the focal field `E_in` and return the masked field), the
quadrant/octant builders are **mask factories**: they return a
complex `(N, N)` array that you multiply into the focal-plane field
yourself.  Note the different signature — `(N, dx)` rather than
`(E_in, dx)`:

```python
# Build the mask once, then multiply it into the focal field.
N = E_foc.shape[0]
fqpm = la.create_four_quadrant_phase_mask(N, dx_focal)   # (N, N) complex
E_foc = E_foc * fqpm

# Eight-octant variant (tighter IWA, less boundary leakage):
opm8 = la.create_eight_octant_phase_mask(N, dx_focal)
E_foc = E_foc * opm8
```

Both accept a `phase_step=` kwarg (default $\pi$; other values give
partial nullers) and a `center=(row, col)` pixel index (default the
grid centre `(N // 2, N // 2)`).  The returned mask is plain NumPy;
the multiplication site dispatches to whatever backend `E_foc` lives
on.  Drop either in where the vortex `apply_*` call sits in the Lyot
pipeline.

---

## 4. Apodized pupils: prolate spheroidals and shaped pupils

### Physical picture

The Lyot and vortex coronagraphs work in the **focal plane**.  An
alternative is to do all the contrast work at the **entrance
pupil** by replacing the hard-edge circular aperture with a
graded-transmission **apodiser**.  A smooth-edged pupil produces a
smooth-edged PSF with vastly reduced sidelobe levels — the PSF of
$\cos^2$-apodised pupil has first sidelobes ~30 dB below peak
(versus ~18 dB for the unapodised Airy).

The intuition is the same one a photographer uses with a **soft
vignette**: a hard-edged aperture rings (the sharp pupil rim is
exactly what produces the bright Airy sidelobes in Section 1), whereas
fading the transmission smoothly to zero at the rim removes the edge
that does the ringing.  The price is paid in the same currency every
time — a softer edge means a slightly wider, dimmer PSF core (lower
resolution and lower throughput) in exchange for far fainter wings.
You are trading sharpness for cleanliness, deliberately blurring the
star a little so its scattered light no longer reaches the planet's
patch of sky.

Two related but distinct architectures use pupil-plane apodisation:

- **Shaped pupil** (Kasdin / Vanderbei family): binary
  transmission only, no focal-plane mask.  The pupil shape itself
  creates a dark region in the science image.
- **Apodised-pupil Lyot coronagraph (APLC)** (Soummer / Aime
  family): graded transmission *plus* a focal-plane occulter
  *plus* a Lyot stop.  The apodiser softens the pre-occulter PSF
  so the post-Lyot dark hole is achievable with a much smaller
  occulter than a bare Lyot.

Both reduce effective pupil area (and hence angular resolution
and throughput) in exchange for clean PSFs with no hard-edge
ringing.

### Mathematical model

Given an apodisation profile $A(r) \in [0, 1]$ over the pupil, the
PSF is

$$
I_{\text{PSF}}(\rho) = \left| \int_0^a A(r) J_0(2 \pi \rho r / \lambda f) 2 \pi r dr \right|^2
$$

where the integral is the Hankel transform of $A(r)$ (the
azimuthally-symmetric Fraunhofer integral).  The choice of $A(r)$
controls the PSF shape:

| Profile | $A(r)$ with $\rho = 2r/D \in [0, 1]$ | First sidelobe | First null |
|---|---|---|---|
| Unapodised circular | $1$ on $[0, 1]$ | -17.6 dB | $1.22 \lambda f / D$ |
| Bartlett / cosine | $1 - \rho$ or $\cos(\pi \rho/2)$ | -26 dB | $1.43 \lambda f / D$ |
| Hann ($\cos^2$) | $\cos^2(\pi \rho / 2)$ | -32 dB | $1.5 \lambda f / D$ |
| Hamming | $0.54 + 0.46 \cos(\pi \rho)$ | -43 dB | $1.5 \lambda f / D$ |
| Gaussian ($\sigma = D/6$) | $\exp(-2 r^2 / (D/3)^2)$ | -55 dB (smooth) | (no hard null) |
| Sonine ($n = 2$) | $(1 - \rho^2)^2$ | -27 dB | $1.7 \lambda f / D$ |

All apodisers trade angular resolution (wider core, later first
null) and effective area (Strehl reduces by the squared-mean of
$A$) for sidelobe suppression.

### Optimal apodisers: prolate spheroidals

**Why prolate spheroidals (in one paragraph).**  You want a pupil
shading that is simultaneously confined to the finite telescope
aperture *and* whose diffraction pattern is as confined as possible
to a small focal-plane region (the dark hole where you hope to find
the planet).  The uncertainty principle says you cannot perfectly
localise in both the pupil and the focal plane at once — squeezing
one spreads the other.  The prolate-spheroidal function is *literally
the best possible compromise*: the single shape that packs the most
energy into both regions at the same time.  That is what "optimal"
means here, and it is why everything else in the table above
($\cos^2$, Gaussian, Sonine) is just a cheaper, easier-to-machine
approximation to the same ideal.

The **optimal** apodiser that maximises the energy concentrated
within a target focal-plane region (the "dark hole") subject to a
fixed pupil-plane support is the **prolate-spheroidal wave
function** (PSWF), denoted $\Psi_0^c$ where $c$ is the
space-bandwidth product

$$
c = \frac{\pi \rho_0 D}{\lambda f}.
$$

The PSWF is the eigenfunction
of the finite Fourier transform with the largest eigenvalue
(closest to unity), and as such it represents the function maximally
concentrated in both the pupil and a given focal-plane region.

In the limit of a small dark-hole radius $\rho_0$, the PSWF
converges to the simple eigenfunction of a circular geometry; for
large dark holes it becomes increasingly oscillatory and is
typically truncated at the first sign change.  See the appendix
for a fuller treatment of PSWFs and the Soummer / Pueyo numerical
construction.

For practical use the analytic profiles in the table above are
adequate baselines.  Production high-contrast missions (HabEx,
LUVOIR-A) use numerically-optimised shaped-pupil masks
(Kasdin / Vanderbei) or APLC apodisers (Soummer / Pueyo) that
extend the analytic prolate-spheroidal forms to arbitrary pupil
geometries with central obstructions, spider veins, and segmented
mirrors.

### Code: la.apply_apodized_pupil

LumenAiry implements four analytical apodisation families:

```python
# Hanning-style cos^2 apodiser (default):
E_pup = la.apply_apodized_pupil(
    E_pup, dx, diameter=D, apodization='cos2')

# Sonine with exponent 2: T(rho) = (1 - rho^2)^2
E_pup = la.apply_apodized_pupil(
    E_pup, dx, diameter=D, apodization='sonine', exponent=2)

# Gaussian with sigma:
E_pup = la.apply_apodized_pupil(
    E_pup, dx, diameter=D, apodization='gaussian', sigma=D/6)
```

These are starting points for analytic studies and teaching; for
production contrast-curve work, replace with the numerically-
optimal apodiser from the coronagraph-design literature.  Energy
removed by the apodisation is **not renormalised** — the Strehl
falls accordingly, and the throughput penalty must be folded into
any photon-budget calculation.

### Trade vs Lyot / vortex

| | **Lyot** | **Vortex** | **Apodised pupil** |
|---|---|---|---|
| Where the contrast work happens | Focal-plane mask + Lyot stop | Focal-plane phase mask + Lyot stop | Entrance pupil |
| IWA (charge 2 / 0.85 D / cos^2) | 2-4 $\lambda/D$ | 0.5-1 $\lambda/D$ | 1.5 $\lambda/D$ (PSF first null) |
| Throughput off-axis | 0 inside mask | 100% modulo $\alpha^{2\ell}$ rolloff | Reduced by apodiser area |
| Wavefront sensitivity | Moderate | High | Low (PSF is intrinsically clean) |
| Hardware complexity | Simple (amplitude mask + stop) | Custom (subwavelength grating or LC vortex) | Custom (graded-density apodiser) |

Hybrid architectures stack all three: an apodised pupil to clean
the PSF, a vortex or band-limited focal-plane mask to null the
chief, and a Lyot stop to remove rim diffraction.  The HabEx and
LUVOIR designs are typically apodised + Lyot or apodised +
vortex + Lyot.

---

## 5. Contrast curves and their statistical interpretation

### Physical picture

The performance metric of a coronagraph is the **radial contrast
curve** $C(r)$: the local mean intensity of the coronagraphed PSF,
normalised by the peak intensity of the un-coronagraphed (reference)
PSF, as a function of angular separation:

$$
C(r) = \frac{\langle I_{\text{coro}}(r) \rangle_{\text{azimuth}}}{I_{\text{ref, peak}}}
$$

A contrast of $C(r) = 10^{-6}$ at $r = 5 \lambda / D$ means that at
five resolution elements off-axis, the residual stellar light is
a million times fainter than the un-coronagraphed stellar peak —
this is the detection floor a planet would have to exceed to be
visible at that separation.

### Azimuthal reductions

The numerator $\langle I_{\text{coro}}(r) \rangle$ is an azimuthal
reduction of the focal-plane intensity inside a radial annulus
centred at $r$.  Four reductions are available
(`azimuthal=` kwarg):

| Reduction | Formula | Interpretation |
|---|---|---|
| `'mean'` | $\frac{1}{N_{\text{ann}}} \sum_p I_p$ | Average contrast — the textbook curve.  Dominated by bright residual speckles when present. |
| `'median'` | $\text{median}(\lbrace I_p\rbrace)$ | Robust against bright speckles; reports the "typical" residual.  Used in survey papers. |
| `'rms'` | $\sqrt{\frac{1}{N_{\text{ann}}} \sum_p I_p^2}$ | Raw second moment $\sqrt{\langle I^2 \rangle}$.  Includes any non-zero residual *bias* (a static dark-hole floor), so it overstates the noise when the mean is not zero. |
| `'std'` | $\sqrt{\frac{1}{N_{\text{ann}}} \sum_p (I_p - \langle I \rangle)^2}$ | Mean-subtracted standard deviation — the **true 1-sigma speckle-noise floor**.  This is what to use for detection thresholds (v4.10). |

The four curves coincide for a flat annulus and diverge wherever the
PSF is dominated by a few bright speckles.  `'rms'` is the largest
because $\langle I^2 \rangle \geq \langle I \rangle^2$, with equality
only for constant intensity.  The distinction between `'rms'` and
`'std'` is exactly the bias term:

$$
\langle I^2 \rangle = \mathrm{std}^2 + \langle I \rangle^2,
$$

so `'rms'` lumps the *static* residual floor $\langle I \rangle$ in
with the *fluctuating* speckle noise, whereas `'std'` isolates the
fluctuation alone.  For a zero-mean Gaussian-distributed speckle
pattern $\langle I^2 \rangle = 2 \langle I \rangle^2$, so `'rms'` is
about $\sqrt{2}$ above `'mean'`.

### Statistical interpretation: when is C(r) = 1-sigma?

The correct 1-sigma metric is **`'std'`** (the mean-subtracted
standard deviation), since it measures the *fluctuation* about the
local mean and excludes any static residual bias.  (Through v4.9 this
chapter and the library docstring described `'rms'` as the 1-sigma
floor; v4.10 corrected that — `'rms'` $=\sqrt{\langle I^2\rangle}$
still carries the bias term, so use `'std'` for detection
thresholds.)  A planet of contrast $C_{\text{planet}}$ at separation
$r$ is detected at $n\sigma$ significance when

$$
C_{\text{planet}} > n \cdot C_{\text{std}}(r).
$$

The standard threshold for an exoplanet "detection" claim is
$5 \sigma$, so $C_{\text{planet}}(r) > 5 C_{\text{std}}(r)$.

A subtlety: the speckle distribution in a coronagraphed PSF is
**not Gaussian**.  Aime & Soummer (2004) and Marois et al. (2008)
showed that quasi-static speckles follow a modified Rician
distribution with heavy tails — the false-alarm rate at $n\sigma$
is **higher** than the Gaussian formula predicts.  For
publication-grade detection thresholds, the standard now is
$5.6 \sigma$ to recover a $5 \sigma$ Gaussian-equivalent
false-alarm rate, and even that is conservative for the deepest
contrasts.

### Photon-noise and observation-time scaling

This is the same photon-shot-noise floor introduced in Section 1
($C_{\text{photon}}$ there), now written in the contrast variables of
this section.  The deepest **achievable** contrast at separation $r$
is set by photon shot noise on the residual stellar light:

$$
C_{\text{lim}}(r) = n_\sigma \sqrt{\frac{C(r)}{N_\star \cdot \tau}}
$$

where $\tau$ is the integration time ($=\tau_{\text{exp}}$ of
Section 1), $N_\star$ is the photon flux from the star in
photons/s/($\lambda/D$), $C(r)$ is the fractional residual-speckle
contrast at $r$ (the post-coronagraph intensity normalised by the
no-coronagraph peak — for a detection threshold use the `'std'`
reduction, $C_{\text{std}}(r)$ ), and $n_\sigma$ is the detection
significance.  Section 1 wrote the identical relation as

$$
C_{\text{photon}} = n_\sigma \sqrt{\frac{I_{\text{star}}(r)}{I_{\text{star, peak}}^2 \tau_{\text{exp}}}};
$$

identifying $C(r) = I_{\text{star}}(r)/I_{\text{star, peak}}$ and
$N_\star \propto I_{\text{star, peak}}$ shows they are the same
result.

**Derivation.**  The residual stellar photon count in one resolution
element at $r$ over time $\tau$ is $N_\star C(r) \tau$;
its shot noise is the square root of that.  A planet signal must
exceed $n_\sigma$ times the noise:

$$
N_\star C_{\text{planet}} \tau \ge n_\sigma \sqrt{N_\star C(r) \tau},
$$

giving

$$
C_{\text{planet}} \ge n_\sigma \sqrt{\frac{C(r)}{N_\star \tau}}.
$$

Doubling the integration time pushes the detection threshold down
by $\sqrt{2}$; for an ideal speckle-free coronagraph the limiting
contrast scales as $\tau^{-1/2}$.  A 10x worse residual speckle
makes $C_{\text{lim}}$ a factor of $\sqrt{10} \approx 3.2\times$ worse,
not better — the correct sign that the formula above respects.
Real coronagraphs are eventually limited not by photon noise but by
**quasi-static speckles** — slowly-evolving wavefront errors that
break the symmetry and don't average out with time.  At that point
$C(r)$ stops improving and **angular differential imaging** (ADI),
**spectral differential imaging** (SDI), or
**reference differential imaging** (RDI) post-processing is needed
to subtract the speckle pattern.

### Code: la.coronagraph_contrast_curve

```python
# Compute the coronagraphed and reference PSFs.  compute_psf returns
# (psf, dx_focal) -- dx (here) is the PUPIL pitch, but the contrast
# curve needs the FOCAL-plane pitch, so keep the second return value.
psf_coro, dx_psf = la.compute_psf(E_after_coro, wl, f, dx, normalize='none')
psf_ref,  _      = la.compute_psf(E_pupil_clean, wl, f, dx, normalize='none')

# Reduce to a radial contrast curve.  Default azimuthal='mean'
# gives the smooth-line summary that matches the visual eye; for
# publication-grade reporting use 'std', which is the true 1-sigma
# speckle-noise floor (variance about the local mean).
curve = la.coronagraph_contrast_curve(
    psf_coro, psf_ref,
    dx_focal=dx_psf,            # FOCAL pitch = wl*f/(N*dx), NOT the pupil pitch
    wavelength=wl, f_eff=f,
    pupil_diameter_m=D,         # REQUIRED for a correct lambda/D x-axis
    n_radii=64,
    max_lam_over_D=20.0,
    azimuthal='std')           # 'mean' (default), 'median', 'rms', or 'std'

import matplotlib.pyplot as plt
plt.loglog(curve['r_lam_over_D'], curve['contrast'])
plt.xlabel(r'Angular separation [$\lambda f / D$]')
plt.ylabel(r'Contrast $C(r)$')
```

Two arguments are easy to get wrong and both silently mis-scale the
x-axis if omitted:

- **`pupil_diameter_m=D`** is keyword-only and *required for correct
  scaling* (as of v4.9).  Omitting it emits a `RuntimeWarning` and
  falls back to the legacy `pix_per_lam_over_D = N` approximation,
  which is correct only when the pupil fills the grid.  For a pupil
  that under-fills the grid (e.g. `D = 0.8 * N * dx`, giving a true
  `pix_per_lam_over_D = lambda*f/(D*dx_focal) = 1.25`, not `N = 256`)
  the $\lambda/D$ axis is mis-labelled by ~200x.
- **`dx_focal` must be the focal-plane pitch** `wl*f/(N*dx)` (the
  second value `compute_psf` returns), *not* the pupil pitch `dx`.
  Passing the pupil pitch puts the radial bins on the wrong physical
  scale.

The function automatically infers the chief location from the
brightest pixel of `psf_ref` (override with the `center=` kwarg if
the coronagraphed chief is not at the centre of the grid).  Note
that both PSFs must use the **same normalisation** — for absolute
contrast in the science-paper sense, pass `normalize='none'` to
both `compute_psf` calls so the intensities are directly
comparable.  This call mirrors `examples/10_coronagraph_workflow.py`,
which passes `pupil_diameter_m=D` and the focal `dx_focal` the same
way.

---

## 6. End-to-end demo: vortex + Lyot + contrast measurement

This recipe combines all four building blocks: build the entrance
pupil, propagate to the focal plane, apply a charge-2 vortex,
back-propagate to the Lyot pupil, stop, propagate to the science
plane, measure contrast.  It also injects a tilted off-axis
"planet" source to demonstrate the differential throughput.

```python
import numpy as np
import lumenairy as la

# --- 1. Geometry ---
N, dx = 256, 8e-6
wl = 1.31e-6
D = 0.8 * N * dx
f = 0.1
dx_focal = wl * f / (N * dx)

# --- 2. Clean entrance pupil (reference). ---
E_pup_ref = la.apply_aperture(
    np.ones((N, N), dtype=complex), dx,
    shape='circular', params={'diameter': D})

# --- 3. Star + planet at the entrance pupil. ---
E_pup_star = E_pup_ref.copy()
# Planet: tilt the pupil by 5 lambda/D in x.
alpha = 5 * wl / D
x = (np.arange(N) - N / 2) * dx
y = (np.arange(N) - N / 2) * dx
X, Y = np.meshgrid(x, y)
tilt = np.exp(1j * 2 * np.pi / wl * alpha * X)
contrast_planet = 1e-4
E_pup_planet = np.sqrt(contrast_planet) * E_pup_ref * tilt
E_pup_total = E_pup_star + E_pup_planet

# --- 4. Coronagraph pipeline. ---
E_foc = la.fraunhofer_propagate_mft(E_pup_total, f, wl,
                                       dx, dx_focal, N)
E_foc = la.apply_vortex_phase_mask(E_foc, dx_focal, charge=2)
E_back = la.fraunhofer_propagate_mft(E_foc, f, wl,
                                        dx_focal, dx, N)
E_lyot = la.apply_lyot_stop(E_back, dx, outer_diameter=0.85 * D)

# --- 5. Final-plane PSFs. ---
psf_coro, _ = la.compute_psf(E_lyot, wl, f, dx, normalize='none')
psf_ref, _ = la.compute_psf(E_pup_ref, wl, f, dx, normalize='none')

# --- 6. On-axis suppression. ---
print(f"on-axis intensity ratio:  {psf_coro.max() / psf_ref.max():.3e}")

# --- 7. Contrast curve. ---
# dx_focal (= wl*f/(N*dx)) is the FOCAL pitch already computed above --
# it matches compute_psf's focal pitch.  Pass pupil_diameter_m=D so the
# lambda/D x-axis is scaled correctly (omitting it warns and mis-scales).
curve = la.coronagraph_contrast_curve(
    psf_coro, psf_ref, dx_focal=dx_focal, wavelength=wl, f_eff=f,
    pupil_diameter_m=D, azimuthal='mean')
```

Typical output:

```
on-axis intensity ratio:  3.2e-3
```

with the contrast curve dropping from $\sim 3 \times 10^{-3}$ at
the chief to a few times $10^{-5}$ in the $3-10 \lambda/D$ science
annulus — > 2 orders of magnitude on-axis suppression, consistent
with the textbook charge-2 vortex performance on a finite-resolution
focal-plane grid.  Raising the Lyot stop to 0.95 D and the vortex
to charge 4 yields 5-6 orders of contrast at the cost of a wider
inner working angle.  For deeper contrast still, add an apodised
entrance pupil and / or a numerically-optimised shaped-pupil mask.

The contrast curve `curve['contrast']` vs `curve['r_lam_over_D']`
is what gets reported in coronagraph science papers — paired with
detection-threshold information ($n\sigma$ floor at fixed
integration time) it becomes the published "contrast curve" you see
in HCI literature.

---

## Appendix A: Prolate-spheroidal wave functions

The **prolate-spheroidal wave function** (PSWF) is the
eigenfunction of the finite-Fourier-transform operator on a finite
interval:

$$
\mathcal{F}_{c}[\Psi_n^c](x) = \int_{-1}^{1} e^{i c x y} \Psi_n^c(y) dy = i^n \lambda_n^c \Psi_n^c(x).
$$

The parameter $c = \pi \alpha \beta$ is the **space-bandwidth
product** (dimensionless), where $\alpha$ is the spatial half-width
of the function and $\beta$ is the half-width of the support in the
frequency domain.  The eigenvalues $\lambda_n^c$ are real, positive,
strictly decreasing in $n$, and approach unity for $n < c / \pi$,
fall off rapidly above that.

The connection to coronagraphy: the function maximally concentrated
inside a target region (the "dark hole") subject to a fixed pupil
support is $\Psi_0^c$, the eigenfunction with the largest
eigenvalue.  For a 1-D problem this is the Slepian function
(Slepian & Pollak 1961, the first of the five-paper BSTJ series);
the 2-D circular case generalises to the **circular prolate
spheroidals** of Slepian (1964) and the **generalised prolate
spheroidals** of Frieden (1971).

Numerically, the PSWFs satisfy a second-order Sturm-Liouville
differential equation:

$$
(1 - x^2) \frac{d^2 \Psi}{d x^2} - 2 x \frac{d \Psi}{d x} + (\chi - c^2 x^2) \Psi = 0
$$

with eigenvalue $\chi = \chi_n^c$.  The Sturm-Liouville problem is
solved by series expansion in Legendre polynomials, and the PSWF is
the resulting Legendre series.  Production high-contrast
coronagraphs (APLC, shaped pupil) use **numerical** PSWFs computed
from this expansion truncated at a finite order; the analytical
profiles ($\cos^2$, Hanning, Sonine) of Section 4 are quick
approximations that capture the qualitative behaviour but miss the
optimal sidelobe suppression by 5-10 dB.

The full theory is developed in Slepian & Pollak (1961, 1-D),
Slepian (1964, 2-D circular), and Frieden (1971, generalised);
the coronagraph-specific construction is detailed in Soummer (2005)
and Soummer et al. (2003).  For implementation, the scipy
`special.pro_ang1` and `pro_rad1` routines give 1-D Slepian
functions but are real-valued only and accept only a narrow range
of bandwidth parameter $c$; for modern high-contrast work prefer
`scipy.signal.windows.dpss` (discrete prolate spheroidal sequences)
in 1-D and the Soummer/Pueyo eigen-construction in 2-D circular.
2-D circular prolate construction is most easily done
by numerical eigendecomposition of the discrete circular-PSF
operator.

## Appendix B: Scalar vortex theory

To derive the on-axis null of a charge $\ell$ scalar vortex, work
in polar coordinates $(r, \theta)$ at the focal plane.  For an
azimuthally-symmetric entrance pupil $A(r_p)$, the focal-plane
field after the vortex mask is

$$
E_f^{\text{after}}(r_f, \theta_f) = \tilde{A}(r_f) e^{i \ell \theta_f}
$$

where $\tilde{A}(r_f)$ is the Hankel transform of $A(r_p)$ (the
azimuthally-symmetric Fraunhofer integral).  Inverse-Fourier-
transforming to the Lyot pupil $(r_p, \phi_p)$:

$$
E_{\text{Lyot}}(r_p, \phi_p) = \frac{1}{2\pi (\lambda f)^2} \iint \tilde{A}(r_f) e^{i \ell \theta_f} e^{-i (2 \pi / \lambda f) (x x_f + y y_f)} dx_f dy_f
$$

In polar form $x_f = r_f \cos\theta_f$, $y_f = r_f \sin\theta_f$,
$x = r_p \cos\phi_p$, $y = r_p \sin\phi_p$:

$$
e^{-i (2 \pi / \lambda f) (x x_f + y y_f)} = e^{-i (2 \pi r_p r_f / \lambda f) \cos(\theta_f - \phi_p)}
$$

Using the **Jacobi-Anger identity**

$$
e^{-i z \cos\alpha} = \sum_{m=-\infty}^{\infty} (-i)^m J_m(z) e^{i m \alpha}
$$

the inner integral over $\theta_f$ picks out a single Bessel
harmonic:

$$
\int_0^{2\pi} e^{i \ell \theta_f} e^{-i z \cos(\theta_f - \phi_p)} d\theta_f = 2 \pi (-i)^\ell J_\ell(z) e^{i \ell \phi_p}
$$

So the Lyot field is

$$
E_{\text{Lyot}}(r_p, \phi_p) = \frac{2 \pi (-i)^\ell}{(\lambda f)^2} e^{i \ell \phi_p} \int_0^\infty \tilde{A}(r_f) J_\ell \left( \frac{2 \pi r_f r_p}{\lambda f} \right) r_f dr_f
$$

The radial integral is the **Hankel transform of order $\ell$** of
$\tilde{A}(r_f)$, evaluated at $r_p$.  Now invoke the key identity
of vortex theory: for a finite-support function $A(r)$ on $[0, a]$
(i.e. the entrance pupil), and for even $\ell$, the
$\ell$-th-order Hankel transform of $\tilde{A}$ is **identically
zero on $[0, a]$**.  That is the chief-ray null.

The proof: $\tilde{A}$ is the 0-th-order Hankel transform of $A$,
so by the inversion theorem $A$ is the 0-th-order Hankel transform
of $\tilde{A}$.  The $\ell$-th-order Hankel transform of $\tilde{A}$
differs from the 0-th-order one by a phase $(-1)^{\ell / 2}$ times
a complementary projector that selects out the $r > a$ support.
The full derivation is in Mawet et al. (2005) and Foo et al. (2005);
see also the textbook treatment in Hecht / Allen, "Optical Angular
Momentum" (2003).

For odd $\ell$, the radial integral does **not** vanish identically
on $[0, a]$; instead it produces a residual ring-shaped field
inside the pupil that the Lyot stop cannot remove without
clipping the off-axis signal.  This is why only even charges are
used in practice.

The above derivation assumes (i) an azimuthally-symmetric pupil
(no spiders, no central obstruction), (ii) perfect wavefront
($A(r)$ real-valued), and (iii) infinite focal-plane sampling.  In
practice the chief-ray null degrades from the theoretical perfect
zero to $10^{-6} - 10^{-9}$ depending on these three factors.

---

## See also

- [[Physics-III-Free-Space-Propagation]] — Airy PSF, Fraunhofer
  integral, focal-plane sampling.
- [[Physics-II-Sources]] — pupil-plane
  amplitude masks, sidelobe behaviour of common apodisers.
- [[Physics-XI-Adaptive-Optics]] — the wavefront-control layer
  that delivers a clean wavefront to the coronagraph.
- [[Function-Reference-Coronagraphs]] — API reference for
  `apply_lyot_focal_plane_mask`, `apply_vortex_phase_mask`,
  `apply_lyot_stop`, `apply_apodized_pupil`,
  `create_four_quadrant_phase_mask`, `create_eight_octant_phase_mask`,
  and `coronagraph_contrast_curve` (the canonical contrast-curve tool).
- [[Function-Reference-Propagation]] — the MFT family
  (`fraunhofer_propagate_mft`, including `centre_out=` off-axis
  far-field sampling) that makes coronagraph-grid propagation
  tractable.
- [[Function-Reference-Analysis]] — `compute_psf`,
  `radial_power_bands`, `polychromatic_psf` for broadband
  chromatic contrast.

## References

[1] **Lyot, B.** (1939). The study of the solar corona without an
   eclipse. *Monthly Notices RAS* **99**, 580.

[2] **Mawet, D., Riaud, P., Absil, O., Surdej, J.** (2005).
   Annular Groove Phase Mask Coronagraph.  *ApJ* **633**, 1191.

[3] **Foo, G., Palacios, D.M., Swartzlander, G.A.** (2005).
   Optical vortex coronagraph. *Opt. Lett.* **30**, 3308.

[4] **Soummer, R.** (2005). Apodized Pupil Lyot Coronagraphs for
   Arbitrary Telescope Apertures. *ApJ* **618**, L161.

[5] **Soummer, R., Aime, C., Falloon, P.E.** (2003). Stellar
   coronagraphy with prolate apodized circular apertures.
   *Astron. Astrophys.* **397**, 1161.

[6] **Kasdin, N.J., Vanderbei, R.J., Spergel, D.N., Littman, M.G.**
   (2003). Extrasolar planet finding via optimal apodized-pupil
   and shaped-pupil coronagraphs. *ApJ* **582**, 1147.

[7] **Aime, C., Soummer, R.** (2004). The Usefulness and
   Limits of Coronagraphy in the Presence of Pinned Speckles.
   *ApJ* **612**, L85.

[8] **Marois, C., Lafreniere, D., Macintosh, B., Doyon, R.** (2008).
   Confidence Level and Sensitivity Limits in High-Contrast
   Imaging. *ApJ* **673**, 647.

[9] **Slepian, D., Pollak, H. O.** (1961). Prolate spheroidal
   wave functions, Fourier analysis and uncertainty - I.  *Bell
   System Technical Journal* **40**, 43.  (The 1-D Slepian /
   prolate-spheroidal foundation, first of a five-paper series.)

[9b] **Slepian, D.** (1964). Prolate spheroidal wave functions,
   Fourier analysis and uncertainty - IV: Extensions to many
   dimensions; generalized prolate spheroidal functions.  *Bell
   System Technical Journal* **43**, 3009.  (The 2-D circular
   generalisation used in this chapter.)

[10] **Soummer, R., Pueyo, L., Sivaramakrishnan, A., Vanderbei, R.J.**
    (2007). Fast computation of Lyot-style coronagraph propagation.
    *Opt. Express* **15**, 15935.

[11] **Rouan, D., Riaud, P., Boccaletti, A., Clenet, Y., Labeyrie, A.**
    (2000). The Four-Quadrant Phase-Mask Coronagraph. I. Principle.
    *PASP* **112**, 1479.

[12] **Murakami, N., Nishikawa, J., Yokochi, K., Tamura, M.,
    Baba, N., Abe, L.** (2008). Eight-Octant Phase-Mask Coronagraph.
    *PASP* **120**, 1112.

[13] **Mawet, D., Serabyn, E., Liewer, K., Burruss, R., Hickey, J.,
    Shemo, D.** (2010). The Vector Vortex Coronagraph: Laboratory
    Results and First Light at Palomar Observatory. *ApJ* **709**,
    53.  (Throughput-convention review used in Section 3.)

[14] **Ruane, G., Riggs, A., Mazoyer, J., et al.** (2018).
    Review of high-contrast imaging systems for current and future
    ground- and space-based telescopes. *Proc. SPIE* **10698**,
    106982S.  (Integrated-throughput convention used in Section 3.)
