# Physics X — Coherence and Polychromatic Imaging

> Series chapter 10 of LumenAiry's physics textbook.
> Companion chapters: [[Physics-IX-Polarization-and-Vector]],
> [[Physics-VIII-Diffractive-Optical-Elements]],
> [[Theory-and-Conventions]].

Every preceding chapter treats light as a single complex field
$E(x, y; z)$: monochromatic, spatially coherent, deterministic.
Real light sources are none of these things.  A light bulb is
spatially incoherent, temporally incoherent, and effectively
stochastic — yet a digital camera records a sensible image of the
world illuminated by one.  This chapter develops the machinery that
bridges from the deterministic, monochromatic field to the
stochastic, broadband intensity that real detectors integrate.

The two enabling ideas are:

1. **Coherence functions**: replace the field $E$ with a
   second-order correlation function $\Gamma(\mathbf{r}_1, \mathbf{r}_2; \tau) = \langle E(\mathbf{r}_1, t)  E^*(\mathbf{r}_2, t + \tau)\rangle$ that describes how
   correlated the field is between two space–time points.  For a
   fully coherent monochromatic field, $\Gamma$ factorises:
   $\Gamma = E(\mathbf{r}_1) E^*(\mathbf{r}_2) e^{-i\omega\tau}$.
   For an arbitrarily partial coherence state, $\Gamma$ carries
   the full statistical content.
2. **Linear superposition of intensities**: a stochastic source
   can be written as an *incoherent* sum of coherent modes (in
   space, in time, or in both).  Each mode propagates through the
   system as a deterministic field; the detector integrates
   $|E_\mathrm{mode}|^2$ for each mode and adds the intensities.
   This is the *modal decomposition* of partial coherence.

LumenAiry's coherence and polychromatic tools (in
`lumenairy.analysis.coherence` and the polychromatic helpers in
`lumenairy.analysis.analysis`) implement this strategy: each
coherent / monochromatic mode is propagated by the standard
deterministic propagators, and intensities are accumulated on a
common detector grid.

---

## 1. The mutual coherence function and its propagation

A statistically stationary, ergodic light field carries the
random-process structure of the source that produced it.  At two
space–time points $(\mathbf{r}_1, t)$ and $(\mathbf{r}_2, t + \tau)$
the simplest non-trivial moment is the **mutual coherence function**

$$
\boxed{\;\Gamma(\mathbf{r}_1, \mathbf{r}_2; \tau) = \langle E(\mathbf{r}_1, t)  E^*(\mathbf{r}_2, t + \tau)\rangle,\;}
$$

where the angle brackets denote a time / ensemble average.  Two
useful normalisations follow:

- The **intensity** at a point: $I(\mathbf{r}) = \Gamma(\mathbf{r}, \mathbf{r}; 0)$.
- The **complex degree of coherence**:
  $\gamma_{12}(\tau) = \Gamma(\mathbf{r}_1, \mathbf{r}_2; \tau) / \sqrt{I(\mathbf{r}_1) I(\mathbf{r}_2)}$,
  with $|\gamma_{12}| \in [0, 1]$.  $|\gamma_{12}| = 1$ means
  fully coherent between the two points; $|\gamma_{12}| = 0$ means
  fully incoherent.

At $\tau = 0$, $\Gamma(\mathbf{r}_1, \mathbf{r}_2; 0)$ encodes
**spatial coherence** — how correlated the field is across the
transverse plane at one instant.  This is what determines fringe
contrast in two-slit and Michelson interferometers and is the
quantity propagated by the Van Cittert–Zernike theorem.

### The Wolf equations

The mutual coherence function obeys two **Wolf equations** —
Helmholtz-like wave equations on $\Gamma$ in each of its spatial
arguments:

$$
\nabla_1^2 \Gamma + k^2 \Gamma = 0,\qquad \nabla_2^2 \Gamma + k^2 \Gamma = 0,
$$

with $\nabla_i^2$ acting on the $\mathbf{r}_i$ coordinate.  This
means **$\Gamma$ propagates by the same machinery the field
$E$ does** — angular spectrum, Fresnel, Fraunhofer — but with two
copies of the propagator, one for each spatial argument.  In a
numerical setting this is $O(N^4)$ memory and is rarely the
practical computational tool.  Instead, in practice we *sample*
the underlying stochastic process: draw realisations of $E$,
propagate each, and accumulate the appropriate second-moment
diagnostic.

### Van Cittert–Zernike theorem

The most useful analytic result in coherence theory is the **Van
Cittert–Zernike theorem**: the spatial coherence at a distance $z$
from an *incoherent* planar source is the **Fourier transform** of
the source's intensity distribution, up to a phase:

$$
\Gamma(\mathbf{r}_1, \mathbf{r}_2; 0) = \frac{e^{i k (|\mathbf{r}_1|^2 - |\mathbf{r}_2|^2) / (2z)}}{(\lambda z)^2} \iint I_\mathrm{source}(\mathbf{\xi})  e^{i k(\mathbf{\xi}\cdot(\mathbf{r}_2 - \mathbf{r}_1))/z} d^2\xi.
$$

The Fourier integral depends only on the **difference**
$\Delta\mathbf{r} = \mathbf{r}_2 - \mathbf{r}_1$, so the propagated
coherence is translationally invariant in the transverse plane —
the field becomes *statistically homogeneous* at large $z$ even
when the source is not.  Two consequences worth committing to
memory:

- An angular source of half-angle $\theta_s$ produces a
  **coherence length** at the observation plane of
  $\ell_c \approx 0.61 \lambda / \theta_s$ (the radius of the
  central peak of the Airy-disk-like coherence function for a
  uniform circular source).  At $\lambda = 550 \mathrm{nm}$ and
  $\theta_s = 0.01 \mathrm{rad}$ (a 1 cm bulb at 1 m), the
  coherence length is $\approx 34 \mu$m — sub-pixel for a 5 µm
  camera grid.
- A point source $\theta_s \to 0$ gives infinite coherence length
  — the canonical "fully coherent" limit recovered by every
  preceding chapter.

### Computing $\Gamma$ from an ensemble

LumenAiry exposes a Monte-Carlo estimator:

```python
import lumenairy as la
import numpy as np

# Build an ensemble of field realisations -- e.g. for an extended
# source with N_src independent points
fields = []
for i in range(N_src):
    angle = source_angles[i]
    E = object_field * np.exp(1j*k*(np.sin(angle[0])*X + np.sin(angle[1])*Y))
    E = la.apply_real_lens(E, prescription, wl, dx)
    E = la.angular_spectrum_propagate(E, z=focal_length, wavelength=wl, dx=dx)
    fields.append(E)

# Mutual coherence along the central row of the image plane
Gamma, x = la.mutual_coherence(fields, dx)
# Gamma[i, j] = mean(E[i] * conj(E[j])) over ensemble
```

`mutual_coherence` returns the full $(N_x, N_x)$ correlation
matrix along the central row $y = 0$, which is the most common
slice for analysing fringe contrast and coherence length.  The
diagonal of $\Gamma$ is the mean intensity along that row, and the
off-diagonal terms decay over a transverse distance equal to the
coherence length.

**The 1-D restriction is deliberate.**  The full 2-D mutual
coherence function $\Gamma(\mathbf{r}_1, \mathbf{r}_2)$ has shape
$(N_y, N_x, N_y, N_x)$ — at $N = 512$ that is 270 GB of complex128
storage, which limits practical use to $N \lesssim 128$ even on a
32 GB workstation.  For full 2-D maps, run `mutual_coherence` per
row and stack the result, or write a custom accumulator that only
materialises the slices you care about.  The library does not
provide a 4-D helper because the answer is almost never the right
thing to ask for; if you find yourself wanting one, ask instead
for the **coherence length** as a function of position (a 2-D map)
or for a specific cross-correlation pair.

### Numerical recipe

1. Choose an ensemble of $N$ deterministic realisations of the
   source (point sources, plane-wave tilts, or stochastic phase
   screens).
2. Propagate each realisation through the system independently,
   keeping the *complex* field at the observation plane.
3. Average $E(\mathbf{r}_1) E^*(\mathbf{r}_2)$ over the ensemble.

Variance of the estimator goes as $1/N$.  For $|\gamma_{12}|$ to
1% accuracy in the central coherence peak, $N \gtrsim 10^4$
realisations are typical.

---

## 2. Köhler illumination and partial coherence

The most common practical partial-coherence setup is the
**Köhler illumination** scheme: an extended incoherent source is
imaged by a **condenser** lens onto the entrance pupil of the
imaging system, so that each source point produces a uniformly
illuminated *plane wave* at the object plane.  Different source
points produce plane waves at different tilt angles.

The object sees, instead of a single plane wave, a *cone* of plane
waves filling the **condenser pupil**.  The cone half-angle is the
**condenser NA**.

### Why Köhler is the practical choice

Köhler illumination has two key properties.  First, the object
plane is uniformly illuminated — there is no inhomogeneity from
the source structure itself (which would be the case for *critical
illumination*, where the source is imaged onto the object).
Second, the angular spectrum of the illumination is set by the
condenser pupil, not by the source structure, so the **coherence
properties** of the illumination at the object are determined by
the condenser NA alone.

The result is an imaging mode where:

- The image is a **superposition of coherent sub-images**, each
  corresponding to one illumination direction.
- The superposition is **incoherent**: intensities add, not fields.

This is the framework all microscopy and lithography rely on.

### The Köhler integral

If the imaging system has impulse response $h(\mathbf{r}; \alpha)$
to an input plane wave at angle $\alpha$, the partially-coherent
image of an object with transmittance $t(\mathbf{r}_o)$ is

$$
I(\mathbf{r}) = \iint p(\alpha)  \left| \int t(\mathbf{r}_o)  e^{i k \alpha\cdot\mathbf{r}_o} h(\mathbf{r} - M \mathbf{r}_o; \alpha) d^2 r_o \right|^2 d^2\alpha,
$$

where $p(\alpha)$ is the source intensity at angle $\alpha$
(non-zero only inside the condenser cone) and $M$ is the imaging
magnification.  The outer integral over $\alpha$ is the
**incoherent** sum over source angles; the inner integral over
$\mathbf{r}_o$ is the **coherent** propagation of one
plane-wave-illuminated sub-image.

**Isoplanatic approximation.**  Writing $h(\cdot; \alpha)$ keeps
the impulse response general — off-axis source points can see
different optical paths and different aberrations than on-axis.
The classical Hopkins formula drops the $\alpha$ dependence and
treats $h$ as the on-axis paraxial PSF for every source angle; this
is the **isoplanatic** assumption.  `koehler_image` implements the
Hopkins / isoplanatic form: a single on-axis $h$ is reused for
every source point.  This is exact for a small condenser cone
($\sigma \lesssim 0.7$) on a slow ($f/\\# > 4$) system and a
near-axial field, and degrades smoothly outside that regime.

In the **coherence ratio** parameter $\sigma = \mathrm{NA}_\mathrm{condenser}/\mathrm{NA}_\mathrm{objective}$:

- $\sigma \to 0$: a single on-axis plane wave, fully coherent
  imaging.  Edges show ringing; resolution limit $0.5\lambda/\mathrm{NA}_\mathrm{obj}$.
- $\sigma \to \infty$: an isotropic source, fully incoherent
  imaging.  No ringing; resolution limit $0.61\lambda/\mathrm{NA}_\mathrm{obj}$.
- $\sigma \approx 0.7$: a "matched" condenser-to-objective NA
  ratio that maximises image SNR for typical extended sources.
  The classical microscopy default.

### Code: `koehler_image`

```python
import lumenairy as la
import numpy as np

# Object: an amplitude USAF target
N, dx, wl = 512, 1e-6, 550e-9
object_field = la.create_amplitude_object(N, dx, ...)  # user-supplied

# Imaging system: a 4f relay through a simple objective
lens = la.make_singlet(R1=2.5e-3, R2=np.inf, d=2e-3,
                        glass='N-BK7', aperture=10e-3)
# Plano-convex BK7 at NIR: n ~ 1.5, so R1 = (n-1)*f = 0.5 * 5 mm.

# Köhler illumination at condenser NA = 0.4 with 9 x 9 source samples
image = la.koehler_image(
    object_field, prescription=lens, wavelength=wl, dx=dx,
    condenser_NA=0.4,
    n_source_points=9,           # 9 x 9 = 81 source samples
    focal_length=5e-3)
```

`koehler_image` iterates over a grid of $n_\mathrm{source\\_points}^2$
illumination angles inside the condenser cone, propagates each as
a coherent sub-image through the prescription, and accumulates the
intensities.  Source points outside the condenser cone are
skipped, so the actual number of evaluations is $\sim \pi/4 \cdot n_\mathrm{src}^2$ for a circular condenser.

### Source-grid sampling

The choice of $n_\mathrm{source\\_points}$ is a convergence
parameter.  Too few sources, and the image has artefacts from
under-sampling the angular spectrum (ripple at spatial frequencies
related to the source spacing).  Too many, and the cost runs away
quadratically.

A rule of thumb: the source grid should resolve the **finest
spatial-frequency component** of the object that the system
transmits.  For an object with maximum spatial frequency
$f_\mathrm{obj} = 1/\lambda_\mathrm{feature}$, the source grid
should have at least $f_\mathrm{obj} / f_\mathrm{Nyquist, condenser}$ samples across the condenser cone, where
$f_\mathrm{Nyquist, condenser} = \mathrm{NA}_\mathrm{condenser}/\lambda$.
In practice $n_\mathrm{src} \in [9, 21]$ is enough for most
imaging scenes; high-resolution / coherent-edge artefacts may
demand more.

A useful diagnostic: increase $n_\mathrm{src}$ by $1.5\times$ and
check that the output image changes by less than 1% RMS.  If yes,
you have converged.

### Worked example: Köhler vs coherent imaging of edges

A useful comparison: image a high-contrast vertical edge under
coherent ($\sigma = 0$) and partially coherent ($\sigma = 0.7$)
illumination, and compare the edge response.

```python
import numpy as np
import lumenairy as la

# Build a vertical-edge object: t = 1 for x > 0, 0 otherwise
N, dx, wl = 512, 0.5e-6, 633e-9
x = (np.arange(N) - N/2) * dx
X, Y = np.meshgrid(x, x)
object_field = (X > 0).astype(complex)

lens = la.make_singlet(R1=5e-3, R2=np.inf, d=2e-3,
                        glass='N-BK7', aperture=8e-3)
# 10 mm plano-convex BK7 at NIR: R1 = (n-1)*f ~ 0.5 * 10 mm = 5 mm.

# Near-coherent: very small source NA, only a few source points
# (strictly coherent would be n_source_points=1; this 3x3 over
# 0.001-NA cone is sigma ~ 0.005, indistinguishable from coherent
# at imaging scales)
I_coh = la.koehler_image(
    object_field, lens, wl, dx,
    condenser_NA=0.001,
    n_source_points=3,
    focal_length=10e-3)

# Partially coherent (sigma ~ 0.7)
NA_obj = 8e-3 / 2 / 10e-3  # ~0.4
I_partial = la.koehler_image(
    object_field, lens, wl, dx,
    condenser_NA=0.7 * NA_obj,
    n_source_points=15,
    focal_length=10e-3)

# Cross-section along y = 0
cy = N // 2
profile_coh = I_coh[cy, :]
profile_par = I_partial[cy, :]
```

The coherent profile shows **edge ringing** (Gibbs-style
oscillations) and a slow rise across roughly $\lambda/\mathrm{NA}$.
The partially-coherent profile rises monotonically with no
ringing, and the rise is **faster** (the edge-spread function is
narrower) than the coherent case — the resolution limit shifts
from $\lambda/(2 \mathrm{NA})$ to $\lambda/(2 (1+\sigma) \mathrm{NA})$
as $\sigma$ increases (valid for $\sigma \le 1$; for $\sigma > 1$
the source already overfills the objective pupil, and the
resolution saturates at the fully-incoherent limit
$\lambda/(4 \mathrm{NA})$ rather than continuing to shrink).

This is the canonical demonstration of why microscopists pick
$\sigma \in [0.6, 0.8]$ for general-purpose imaging: it trades a
small loss in resolution at the cusp of the diffraction limit for
the elimination of coherent ringing artefacts.

---

## 3. Extended sources: source decomposition and incoherent sum

`koehler_image` assumes a *uniform* circular condenser source.
For arbitrary extended sources — annular illumination, dipole,
quadrupole, structured illumination — use the more general
`extended_source_image`, which takes a sequence of source
directions and per-direction weights:

```python
import lumenairy as la
import numpy as np

# Annular illumination: source ring at fixed radial NA
NA_outer, NA_inner = 0.4, 0.3
n_phi = 32
phis = np.linspace(0, 2*np.pi, n_phi, endpoint=False)
NA_avg = 0.5 * (NA_outer + NA_inner)
source_angles = [(NA_avg * np.cos(p), NA_avg * np.sin(p)) for p in phis]
source_weights = np.ones(n_phi)   # uniform around the ring

image = la.extended_source_image(
    object_field, prescription=lens, wavelength=wl, dx=dx,
    source_angles=source_angles,
    source_weights=source_weights,
    focal_length=10e-3)
```

The pattern is the same as `koehler_image` but with an arbitrary
source distribution.  `source_angles` is a sequence of
$(\alpha_x, \alpha_y)$ tilt-angle tuples and `source_weights` is
the corresponding (intensity) weights, internally renormalised to
sum to 1.

### Common source distributions

Annular, dipole, and quadrupole sources are the standard "off-axis"
illumination modes used in advanced lithography to enhance image
contrast for specific feature orientations.  In LumenAiry they are
just different source-direction lists:

```python
# Dipole (2-pole) source -- enhances horizontal periodic features
NA_pole = 0.4
source_angles = [(+NA_pole, 0), (-NA_pole, 0)]
source_weights = [1, 1]

# Quadrupole source -- enhances both horizontal and vertical
source_angles = [(+NA_pole, 0), (-NA_pole, 0),
                 (0, +NA_pole), (0, -NA_pole)]
source_weights = [1, 1, 1, 1]

# Gaussian source profile
sigma_NA = 0.2
grid = np.linspace(-0.4, 0.4, 21)
ax, ay = np.meshgrid(grid, grid)
weights = np.exp(-(ax**2 + ay**2) / (2 * sigma_NA**2))
mask = (ax**2 + ay**2) <= 0.4**2
source_angles = list(zip(ax[mask].ravel(), ay[mask].ravel()))
source_weights = list(weights[mask].ravel())
```

### When the incoherent-sum approximation is tractable

The incoherent-sum approach is computationally tractable when:

- The number of source points is modest ($n_\mathrm{src} \lesssim 10^3$) — each source point is one full coherent simulation.
- The detector-plane intensity is the only quantity needed
  (not the full mutual coherence function).
- The source is **spatially incoherent** — different source
  points are uncorrelated, so their fields add incoherently at
  the image plane.

For each source point, the propagation cost is the same as a
single coherent simulation.  At $n_\mathrm{src} = 100$ and a
typical 5 second coherent run, the full partial-coherence image
takes $\sim$ 8 minutes — uncomfortable but tractable for design
sweeps.  For 10⁶ source points (continuous-source statistical
analysis), Monte-Carlo with a smaller realisation count and a
variance-reduction scheme (importance sampling on the source
brightness distribution) is the only practical path.

### Modal vs Monte-Carlo decomposition

The incoherent-sum approach is the **modal decomposition** of
partial coherence: each source point is a coherent mode, and the
modes are orthogonal because they originate from spatially
disjoint source points.

An alternative is the **stochastic decomposition**: draw random
realisations of the field at the input plane (with prescribed
ensemble statistics matching the source's mutual coherence) and
propagate each.  This is Monte-Carlo wave-optics and is the right
tool for sources that are *not* spatially incoherent (laser
speckle, thermal partial coherence, atmospheric turbulence).
LumenAiry's coherence module focuses on the modal path; turbulence
and Monte-Carlo are covered in
[[Function-Reference-Advanced-Propagators]].

---

## 4. Polychromatic PSFs and chromatic Strehl

The same incoherent-sum strategy that handles spatial extension
handles **spectral extension**: a broadband source is an
*incoherent* superposition of monochromatic modes, and a broadband
detector integrates the intensity of each mode over the spectrum.

The relevant quantities a chromatic analysis produces are:

- **Polychromatic PSF**: the wavelength-weighted intensity at the
  image plane.  This is "what a broadband camera records".
- **Chromatic focal shift**: the variation of paraxial focal
  length with wavelength, a.k.a. *axial chromatic aberration*.
- **Polychromatic Strehl**: the weighted average of per-wavelength
  Strehl ratios — the "image quality" metric for a broadband
  system.
- **Encircled energy in chromatic bands**: how much polychromatic
  power lands inside a given aperture, useful for fibre coupling
  and pixel-binning budgets.

### Polychromatic PSF

The polychromatic PSF accumulates the per-wavelength intensities
on a *common image-plane grid*:

$$
I_\mathrm{poly}(x, y) = \sum_i w_i |E_i(x, y; z_\mathrm{image})|^2,
$$

where $\\{(\lambda_i, w_i)\\}$ is the wavelength weighting (e.g. a
blackbody spectrum, an LED emission curve, AM1.5 solar), and
$E_i(x, y; z_\mathrm{image})$ is the field at the **same** image
plane $z_\mathrm{image}$ for every wavelength.  The crucial
"same image plane" choice means each wavelength experiences its own
**chromatic defocus** relative to the paraxial focus at the
centroid wavelength — which is exactly what a real broadband
detector sees.

```python
import lumenairy as la
import numpy as np

# 9-sample O-band weights (uniform across 1260 - 1360 nm)
wavelengths = np.linspace(1.26e-6, 1.36e-6, 9)
weights = np.ones_like(wavelengths)

# 50 mm singlet
lens = la.make_singlet(R1=50e-3, R2=-50e-3, d=3e-3,
                        glass='N-BK7', aperture=10e-3)
# 50 mm biconvex BK7 at NIR: symmetric R = 2*(n-1)*f = 50 mm.

psf_poly, dx_psf, info = la.polychromatic_psf(
    prescription=lens,
    wavelengths=wavelengths,
    weights=weights,
    N=512, dx=2e-5,
    image_distance=None,       # paraxial BFL at centroid wl
    normalize='power',
    return_components=False)
```

The returned `psf_poly` is the accumulated intensity on the
input pupil grid (the ASM propagation preserves the grid pitch),
and `info` is a dict with diagnostic metrics:

- `info['centroid_wavelength']` — the spectral centroid
  $\sum_i w_i \lambda_i$.
- `info['image_distance']` — the common image-plane distance
  used.
- `info['per_wavelength_peak']` — peak intensity at each
  wavelength.
- `info['per_wavelength_strehl']` — Strehl at each wavelength at
  the common image plane (chromatic-defocus included).
- `info['centroid']`, `info['d4sigma']` — intensity-weighted
  centroid and $D_{4\sigma}$ widths of the accumulated PSF.

The `normalize` argument controls the output scaling:
- `'power'` (default): $\int I dx dy = 1$, correct for
  relative-throughput and encircled-energy calculations.
- `'peak'`: $\max I = 1$, useful for PSF-shape visualisations.
- `'none'`: raw weighted-sum, in the units of the input.

### Chromatic focal shift

Before running an expensive PSF accumulation, it is often
useful to know just **where the foci land** at each wavelength:

```python
efls, bfls, shift = la.chromatic_focal_shift(
    prescription=lens,
    wavelengths=wavelengths)

print(f"BFL at {wavelengths[0]*1e9:.0f} nm: {bfls[0]*1e3:.3f} mm")
print(f"BFL at {wavelengths[-1]*1e9:.0f} nm: {bfls[-1]*1e3:.3f} mm")
print(f"Axial chromatic shift: {shift*1e6:.1f} um")
```

`chromatic_focal_shift` runs a paraxial ABCD solve at each
wavelength (cheap — milliseconds per wavelength).  The returned
`shift` is the peak-to-valley of the BFL across the wavelength set,
i.e. the axial chromatic aberration.  For a singlet, this scales
as the dispersion of the glass; for an achromat, the shift can be
reduced by an order of magnitude.

For an N-BK7 singlet with $f = 50 $mm over the O-band, the BFL
shifts by $\sim 150 \mu$m peak-to-valley — enough to broaden the
spot at the centroid focus by $2$–$3\times$ over the
diffraction-limited spot.

### Polychromatic Strehl

The polychromatic Strehl is the **per-wavelength best-focus**
Strehl, weighted by the spectrum:

```python
strehl_poly, strehls, z_bests = la.polychromatic_strehl(
    prescription=lens,
    wavelengths=wavelengths,
    weights=weights,
    N=512, dx=2e-5,
    E_in=None)        # unit plane wave
```

This differs from the Strehl that falls out of `polychromatic_psf`
in two important ways:

1. **Per-wavelength best focus**: each wavelength's Strehl is
   evaluated at *its own* best focus, not at a common image
   plane.  This isolates wavefront-quality content from
   chromatic-defocus content.
2. **Through-focus scan**: each wavelength does a 21-point scan
   around its paraxial BFL and picks the best-Strehl plane.  The
   default half-window is $\pm 4(f/\\#)^2 \lambda$ — the Marechal
   depth of focus, which already covers $\sim 80\%$ Strehl on a
   diffraction-limited system.  For strongly chromatic singlets
   where the BFL drifts past this window, pass `z_scan_range=`
   explicitly with a larger half-width (e.g. `2e-4` for $\pm 200 \mu$m).  Out-of-window foci would otherwise be flagged with a
   `RuntimeWarning` and the boundary returned.

`polychromatic_strehl` answers "what is the wavefront quality
across the band?".  `polychromatic_psf`'s Strehl entry answers
"what does the broadband detector record at a single image
plane?".  Both are meaningful; pick the one that matches your
question.

### Radial power bands

For a polychromatic PSF, the encircled-energy curve

$$
P(r) = \int_0^r 2\pi r' I_\mathrm{poly}(r') dr'
$$

is often the bottom-line metric for fibre coupling or pixel-binning
budgets:

```python
psf_poly, dx_psf, info = la.polychromatic_psf(lens, wavelengths,
                                                weights, N, dx)
E_complex = np.sqrt(psf_poly) + 0j  # treat as field (we discarded phase)
radii = np.linspace(0, 50e-6, 51)   # 0 - 50 um in 51 steps
P_enc = la.radial_power_bands(E_complex, dx_psf, radii)

# Encircled-energy fraction
P_total = la.radial_power_bands(E_complex, dx_psf, [np.inf])[0]
EE = P_enc / P_total

# 80%-EE radius
r_80 = np.interp(0.8, EE, radii)
print(f"80% EE radius: {r_80*1e6:.1f} um")
```

`radial_power_bands` returns the integrated power inside each of
a sequence of circular apertures, centred at the grid origin (or
at a user-supplied offset).  Combined with the polychromatic PSF,
it gives the polychromatic encircled-energy curve directly.

### Worked example: O-band polychromatic PSF with chromatic blur

Compute the polychromatic PSF of an N-BK7 singlet across the
O-band (1260 – 1360 nm) and quantify the chromatic blur against
the centroid-wavelength diffraction limit:

```python
import numpy as np
import lumenairy as la

# 9 wavelengths uniformly across the O-band
wavelengths = np.linspace(1.26e-6, 1.36e-6, 9)
weights = np.ones_like(wavelengths)

# 50 mm N-BK7 singlet
lens = la.make_singlet(R1=50e-3, R2=-50e-3, d=3e-3,
                        glass='N-BK7', aperture=8e-3)
# 50 mm biconvex BK7 at NIR: symmetric R = 2*(n-1)*f = 50 mm.

# Polychromatic PSF at the centroid-wavelength paraxial focus
psf_poly, dx_psf, info = la.polychromatic_psf(
    prescription=lens,
    wavelengths=wavelengths, weights=weights,
    N=1024, dx=2e-5,
    normalize='peak')

# Compare against the centroid-wavelength monochromatic PSF
psf_mono, _, info_mono = la.polychromatic_psf(
    prescription=lens,
    wavelengths=[1.31e-6], weights=[1.0],
    N=1024, dx=2e-5,
    normalize='peak')

# D4-sigma widths
print(f"Polychromatic D4-sigma:  {info['d4sigma'][0]*1e6:.2f} um")
print(f"Monochromatic D4-sigma:  {info_mono['d4sigma'][0]*1e6:.2f} um")

# Chromatic focal shift for context
efls, bfls, shift = la.chromatic_focal_shift(lens, wavelengths)
print(f"Axial chromatic shift over O-band: {shift*1e6:.1f} um")
```

Typical output for this geometry: monochromatic $D_{4\sigma} \approx 30 \mu$m, polychromatic $D_{4\sigma} \approx 50 \mu$m, an
axial chromatic shift of $\approx 150 \mu$m.  The polychromatic
PSF is roughly $1.7\times$ broader than the monochromatic Airy
disk, with a long-tailed core dominated by the wavelengths whose
foci have drifted past the detector plane.

Achromatic correction (replace the singlet with a cemented BK7 /
SF2 doublet) brings the chromatic shift down by ~10×, and the
polychromatic $D_{4\sigma}$ recovers to within $\sim 10\%$ of the
monochromatic limit.

### Numerical recipe: choosing $n_\mathrm{wavelengths}$

The spectral sampling is a convergence parameter for the
polychromatic PSF.  Too few wavelengths and the chromatic blur is
under-sampled (the integrated PSF shows discrete-wavelength
"ghost" peaks at the per-wavelength foci).  Too many and you pay
$N_\lambda$ times the monochromatic cost.

A rule of thumb: the spectral sampling should resolve the
**chromatic-defocus PSF** at the centroid focus.  If the axial
chromatic shift is $\Delta z$ and each wavelength has a
diffraction-limited PSF of $D_{4\sigma, \lambda}$, then the
fractional defocus blur is $\Delta z / z_\mathrm{Rayleigh}$ where
$z_\mathrm{Rayleigh} \sim \lambda / \mathrm{NA}^2$.  Sample finely
enough that adjacent wavelengths' foci differ by less than one
Rayleigh distance:

$$
n_\lambda \gtrsim \frac{\Delta z}{z_\mathrm{Rayleigh}}.
$$

For the O-band singlet above, $\Delta z \approx 150 \mu$m,
$z_\mathrm{Rayleigh} = \lambda/(\pi\,\mathrm{NA}^2) \approx 42 \mu$m
at NA $\approx 0.1$, so $n_\lambda \gtrsim 4$.  Nine samples is
comfortably converged.

For broadband white-light analyses (400–800 nm in one shot),
$n_\lambda \in [15, 25]$ is typical.

---

## See also

- [[Physics-IX-Polarization-and-Vector]] — coherence's spatial-mode
  analogue is the polarisation degree of freedom.  Both are
  second-moment descriptions of the optical field.
- [[Physics-VIII-Diffractive-Optical-Elements]] — DOEs are
  designed at a single wavelength, but used over a band.  A
  polychromatic-PSF analysis is the right tool for evaluating their
  off-design behaviour.
- [[Function-Reference-Analysis]] — `polychromatic_psf`,
  `polychromatic_strehl`, `chromatic_focal_shift`,
  `radial_power_bands`, plus the encircled-energy and Strehl
  helpers.
- [[Theory-and-Conventions]] — sign convention, units, ASM
  propagation, all in one page.
- `la.mutual_coherence`, `la.koehler_image`,
  `la.extended_source_image`, `la.polychromatic_psf`,
  `la.polychromatic_strehl`, `la.chromatic_focal_shift`,
  `la.radial_power_bands`.

---

## Appendix A. Rigorous polychromatic-PSF derivation: accumulator weights and normalisation

This appendix builds the polychromatic PSF formula of §4 from the
underlying physics, derives the weight and normalisation
conventions used by `polychromatic_psf`, and shows where the
implementation makes choices that the user can override.

### A.1 The spectral source

A monochromatic source at frequency $\omega$ produces a
deterministic field $E_\omega(\mathbf{r})$ (the standard scalar
field of preceding chapters).  A broadband source is a random
process

$$
E(\mathbf{r}, t) = \int d\omega A(\omega) E_\omega(\mathbf{r}) e^{-i\omega t},
$$

where $A(\omega)$ is the (random) complex amplitude per unit
frequency.  Under the stationarity assumption $\langle A(\omega)  A^*(\omega')\rangle = S(\omega) \delta(\omega - \omega')$, with
$S(\omega)$ the **power spectral density** of the source, the
time-averaged intensity at the detector is

$$
\langle I(\mathbf{r})\rangle = \int d\omega S(\omega) |E_\omega(\mathbf{r})|^2.
$$

This is the **incoherent superposition over frequency**, paralleling
the spatial-mode decomposition in §3.  Different spectral
components do not interfere (their cross-terms average to zero in
the time integral), so their *intensities* add.

### A.2 Discretisation

A continuous spectrum is replaced by a finite sample:
$\\{(\lambda_i, w_i)\\}_{i = 1}^{N_\lambda}$ with
$w_i = S(\omega_i) \Delta\omega_i$, where $\Delta\omega_i$ is the
spectral bin width.  The discrete polychromatic PSF is

$$
I_\mathrm{poly}(\mathbf{r}) = \sum_i w_i |E_{\lambda_i}(\mathbf{r})|^2.
$$

LumenAiry normalises $\sum_i w_i = 1$ internally, so the user
passes relative spectral weights (in any units; the routine
absorbs the absolute scale).

### A.3 The common image-plane choice

The non-trivial choice is **at which plane to evaluate the
intensity**.  Three options:

- **Each wavelength at its own best focus** (per-wavelength
  Strehl).  This is what `polychromatic_strehl` computes; it
  isolates the wavefront-quality content of each wavelength from
  the chromatic-defocus content.
- **All wavelengths at the paraxial best focus of the centroid
  wavelength** (common image plane).  This is what
  `polychromatic_psf` computes; it is what a broadband detector
  with a fixed position records.
- **At the user-specified image distance** (passed via
  `image_distance=...`).  Useful for relay-coupling budgets and
  fibre-coupling calculations, where the detector plane is fixed
  by the downstream optics, not by the paraxial physics.

The default is option 2: $z_\mathrm{image} = $ paraxial BFL at the
centroid wavelength $\bar\lambda = \sum_i w_i \lambda_i$.

### A.4 The accumulator

For each wavelength $\lambda_i$:

1. Propagate the input field through the prescription:
   $E_\mathrm{exit, i} = \mathtt{apply\\_real\\_lens}(E_\mathrm{in}, \mathrm{rx}, \lambda_i, dx)$.
2. ASM-propagate to the common image plane:
   $E_\mathrm{image, i} = \mathtt{angular\\_spectrum\\_propagate}( E_\mathrm{exit, i}, z_\mathrm{image}, \lambda_i, dx)$.
3. Square: $I_i = |E_\mathrm{image, i}|^2$.
4. Accumulate: $I_\mathrm{acc} \mathrel{+}= w_i I_i$.

After the loop, $I_\mathrm{acc}$ is the unnormalised polychromatic
intensity.

### A.5 Per-wavelength Strehl reference

At each wavelength, `polychromatic_psf` also computes a Strehl
ratio.  The reference is the **diffraction-limited peak** at the
**same common image plane**, computed by propagating the
amplitude-only pupil with a converging phase tuned to the common
image distance.  Two things to note:

1. This reference includes the *chromatic defocus* — at wavelengths
   far from the centroid, the reference peak is itself defocused,
   so the reported Strehl is the **chromatic-defocus-aware** peak
   ratio.  This is the right number for "what fraction of the
   diffraction-limited peak makes it to the detector at this
   wavelength", which is what a sensitivity analysis needs.
2. It is **not** the same as the per-wavelength best-focus Strehl
   (the `polychromatic_strehl` output).  For wavefront-quality
   diagnosis, use the latter.

In code:
```python
peak_ref_i = la.diffraction_limited_peak(
    E_exit_i, lambda_i, image_distance, dx, bandlimit=True)
strehl_i = per_peak_i / peak_ref_i
```

### A.6 Normalisation modes

Three output normalisations:

- `'power'` — divide $I_\mathrm{acc}$ by $\sum_{x, y} I_\mathrm{acc} \cdot dx^2$, so that the integrated power is 1.  Correct for
  encircled-energy and aperture-throughput work.
- `'peak'` — divide by $\max I_\mathrm{acc}$, so that the peak is
  1.  Useful for PSF-shape display and Strehl-from-output checks.
- `'none'` — keep the raw weighted sum; the absolute scale depends
  on the input field's amplitude.

### A.7 Diagnostics

The `info` dict returned by `polychromatic_psf` includes:

- `wavelengths`, `weights`, `image_distance` — echoed inputs
  (weights renormalised).
- `centroid_wavelength` — $\sum_i w_i \lambda_i$.
- `per_wavelength_peak` — raw peak intensity at each $\lambda_i$.
- `per_wavelength_strehl` — peak / reference, per the §A.5 definition.
- `centroid` — intensity-weighted $(x, y)$ of $I_\mathrm{acc}$.
- `d4sigma` — $D_{4\sigma}$ widths $(D_x, D_y)$ of $I_\mathrm{acc}$.
- `per_wavelength_psf` — full per-wavelength stack, *if*
  `return_components=True`.  Memory-hungry: $N_\lambda \cdot N^2$
  floats.

### A.8 Polychromatic OTF / MTF

The polychromatic optical transfer function is the Fourier
transform of the polychromatic PSF:

$$
\mathrm{OTF}_\mathrm{poly}(f_x, f_y) = \mathcal{F}\\{I_\mathrm{poly}\\}(f_x, f_y).
$$

This is **not** the spectrally-weighted sum of per-wavelength
OTFs, because the PSF and OTF have different normalisations and
the spectral weighting enters the PSF before the Fourier
transform.  In code:

```python
psf_poly, dx_psf, info = la.polychromatic_psf(lens, wavelengths,
                                                weights, N, dx)
otf_poly = la.compute_otf(psf_poly)
mtf_poly = np.abs(otf_poly)
```

The polychromatic MTF rolls off **faster** than the monochromatic
MTF — chromatic blur is a low-pass filter on the system's spatial-
frequency response.  For diffraction-limited systems, the ratio
$\mathrm{MTF}_\mathrm{poly} / \mathrm{MTF}_\mathrm{mono, centroid}$
at the diffraction-limited cutoff is a useful single-number
chromatic-performance metric.
