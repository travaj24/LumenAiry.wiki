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
   second-order correlation function $\Gamma(\mathbf{r}\_1, \mathbf{r}\_2; \tau) = \langle E(\mathbf{r}\_1, t) E^\ast(\mathbf{r}\_2, t + \tau)\rangle$ that describes how
   correlated the field is between two space–time points.  For a
   fully coherent monochromatic field, $\Gamma$ factorises:
   $\Gamma = E(\mathbf{r}\_1) E^\ast(\mathbf{r}\_2) e^{+i\omega\tau}$.
   (The $+i\omega\tau$ sign follows directly from the definition
   $\Gamma(\tau)=\langle E(t) E^\ast(t+\tau)\rangle$ and the library's
   $\exp(-i\omega t)$ time convention: a monochromatic field
   $E\propto e^{-i\omega t}$ gives
   $E(t)E^\ast(t+\tau)\propto e^{-i\omega t}e^{+i\omega(t+\tau)} = e^{+i\omega\tau}$.
   See [[Theory-and-Conventions]] §1.)
   For an arbitrarily partial coherence state, $\Gamma$ carries
   the full statistical content.
2. **Linear superposition of intensities**: a stochastic source
   can be written as an *incoherent* sum of coherent modes (in
   space, in time, or in both).  Each mode propagates through the
   system as a deterministic field; the detector integrates
   $|E\_\mathrm{mode}|^2$ for each mode and adds the intensities.
   This is the *modal decomposition* of partial coherence.

LumenAiry's coherence and polychromatic tools implement this
strategy: each coherent / monochromatic mode is propagated by the
standard deterministic propagators, and intensities are accumulated
on a common detector grid.  They live in three places:

- `lumenairy.sources` — the *source side*: factories that
  manufacture partially-coherent ensembles (Schell-model,
  annular-incoherent, LED) and the `PartialCoherenceMCF` mutual-
  coherence dataclass.  See [[Partial-Coherence-Sources]] for the
  full subsystem.
- `lumenairy.analysis.coherence` — the *analysis side* for spatial
  coherence: `mutual_coherence`, `koehler_image`,
  `extended_source_image`.
- `lumenairy.analysis.polychromatic` — the *analysis side* for
  spectral coherence: `polychromatic_psf`, `polychromatic_strehl`,
  `chromatic_focal_shift`, `ee_polychromatic`, `radial_power_bands`.

**Roadmap for this chapter.**  Sections 1–3 cover **spatial**
partial coherence (the coherence functions and extended-source
imaging); Section 4 covers the **spectral** extension (polychromatic
PSFs / Strehl).  Both are instances of the same incoherent-sum
strategy — modes that do not interfere have their *intensities*
added — applied to two different degrees of freedom (transverse
position vs. wavelength).

---

## 1. The mutual coherence function and its propagation

A statistically stationary, ergodic light field carries the
random-process structure of the source that produced it.  At two
space–time points $(\mathbf{r}\_1, t)$ and $(\mathbf{r}\_2, t + \tau)$
the simplest non-trivial moment is the **mutual coherence function**

$$
\boxed{ \Gamma(\mathbf{r}_1, \mathbf{r}_2; \tau) = \langle E(\mathbf{r}_1, t) E^\ast(\mathbf{r}_2, t + \tau)\rangle, }
$$

where the angle brackets denote a time / ensemble average.  Two
useful normalisations follow:

- The **intensity** at a point: $I(\mathbf{r}) = \Gamma(\mathbf{r}, \mathbf{r}; 0)$.
- The **complex degree of coherence**:
  $\gamma\_{12}(\tau) = \Gamma(\mathbf{r}\_1, \mathbf{r}\_2; \tau) / \sqrt{I(\mathbf{r}\_1) I(\mathbf{r}\_2)}$,
  with $|\gamma\_{12}| \in [0, 1]$.  $|\gamma\_{12}| = 1$ means
  fully coherent between the two points; $|\gamma\_{12}| = 0$ means
  fully incoherent.

At $\tau = 0$, $\Gamma(\mathbf{r}\_1, \mathbf{r}\_2; 0)$ encodes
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

with $\nabla_i^2$ acting on the $\mathbf{r}\_i$ coordinate.  This
means $\Gamma$ **propagates by the same machinery the field
$E$ does** — angular spectrum, Fresnel, Fraunhofer — but with two
copies of the propagator, one for each spatial argument.

**Why correlation diffracts like a field.**  Each spatial argument
of $\Gamma$ propagates *exactly* like an ordinary field because the
correlations are carried by the same waves that carry energy.  Freeze
one observation point and let the other roam: the correlation pattern
you trace out diffracts and refracts through lenses and apertures just
as a real field would.  That is why you can reuse every propagator you
already have — you simply run it *twice*, once per leg
$(\mathbf{r}\_1, \mathbf{r}\_2)$.

**The cost of doubling the propagator.**  Running the propagator on
each leg means the state is now a *matrix*, not a vector.  For an
$N$-pixel transverse line that is $N^2$ complex numbers per plane;
for a full 2-D $(\mathbf{r}\_1, \mathbf{r}\_2)$ pair it is $N^4$ —
quartic in the grid size.  In a numerical setting this $O(N^4)$
memory is rarely the practical tool, which is why we almost always
*sample realisations* instead: draw realisations of $E$, propagate
each (one vector apiece), and accumulate the appropriate
second-moment diagnostic.

### Van Cittert–Zernike theorem

The most useful analytic result in coherence theory is the **Van
Cittert–Zernike theorem**: the spatial coherence at a distance $z$
from an *incoherent* planar source is the **Fourier transform** of
the source's intensity distribution, up to a phase:

$$
\Gamma(\mathbf{r}_1, \mathbf{r}_2; 0) = \frac{e^{i k (|\mathbf{r}_1|^2 - |\mathbf{r}_2|^2) / (2z)}}{(\lambda z)^2} \iint I_\mathrm{source}(\mathbf{\xi}) e^{i k(\mathbf{\xi}\cdot(\mathbf{r}_2 - \mathbf{r}_1))/z} d^2\xi.
$$

The Fourier integral depends only on the **difference**
$\Delta\mathbf{r} = \mathbf{r}\_2 - \mathbf{r}\_1$, so the propagated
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
  coherence length is $\approx 34 \mu\mathrm{m}$ — sub-pixel for a 5 µm
  camera grid.
- A point source $\theta_s \to 0$ gives infinite coherence length
  — the canonical "fully coherent" limit recovered by every
  preceding chapter.

### Computing $\Gamma$ from an ensemble

LumenAiry exposes a Monte-Carlo estimator, `mutual_coherence`,
which consumes an *ensemble* of field realisations.  The cleanest
way to get a physically-correct ensemble is to ask the library to
manufacture one for you: the native partial-coherence source
factories in `lumenairy.sources` (Schell-model, annular-incoherent,
LED) return a `(n_realizations, Ny, Nx)` stack of random-phase
realisations whose ensemble statistics match a prescribed mutual
coherence function.  That stack is exactly the input
`mutual_coherence` expects.

```python
import lumenairy as la
import numpy as np

N, dx, wl = 64, 5e-6, 550e-9

# Native Gaussian-Schell source: Gaussian intensity envelope of
# 1/e^2 radius w0 and Gaussian transverse coherence length sigma_g.
# Default return_kind='ensemble' yields (E_ensemble, dx, dy, wl);
# E_ensemble has shape (n_realizations, N, N).
E_ensemble, dx_e, dy_e, wl_e = la.create_gaussian_schell_source(
    N=N, dx=dx, wavelength=wl,
    w0=80e-6,            # beam envelope 1/e^2 radius
    sigma_g=20e-6,       # transverse coherence length
    n_realizations=2000,
    seed=0)

# A simple imaging lens to relay each realisation to its focus.
lens = la.make_singlet(R1=25e-3, R2=np.inf, d=2e-3,
                       glass='N-BK7', aperture=8e-3)
focal_length = 50e-3

# Propagate every realisation through the optical system (each is an
# ordinary coherent field).  Here we just relay through a lens.
fields = [
    la.angular_spectrum_propagate(
        la.apply_real_lens(E, prescription=lens, wavelength=wl, dx=dx),
        z=focal_length, wavelength=wl, dx=dx)
    for E in E_ensemble
]

# Mutual coherence along the central row of the image plane.
Gamma, x = la.mutual_coherence(fields, dx)
# Gamma[i, j] = mean(E[i] * conj(E[j])) over the ensemble
```

(If you already have your own ensemble — e.g. tilted plane waves
for a discrete extended source, or stochastic phase screens for
turbulence — just pass that list of 2-D complex arrays to
`mutual_coherence` directly; it does not care where the
realisations came from.)  The [[Partial-Coherence-Sources]] page
documents every source factory and the `PartialCoherenceMCF`
class.

`mutual_coherence` returns the full $(N_x, N_x)$ correlation
matrix along the central row $y = 0$, which is the most common
slice for analysing fringe contrast and coherence length.  The
diagonal of $\Gamma$ is the mean intensity along that row, and the
off-diagonal terms decay over a transverse distance equal to the
coherence length.

**The 1-D restriction is deliberate.**  The full 2-D mutual
coherence function $\Gamma(\mathbf{r}\_1, \mathbf{r}\_2)$ has shape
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
3. Average $E(\mathbf{r}\_1) E^\ast(\mathbf{r}\_2)$ over the ensemble.

Variance of the estimator goes as $1/N$.  For $|\gamma\_{12}|$ to
1% accuracy in the central coherence peak, $N \gtrsim 10^4$
realisations are typical.

---

## 2. Köhler illumination and partial coherence

**The "clean sky" picture.**  Köhler illumination is the trick
that makes a lamp behave like a clean, uniform patch of sky.  If you
imaged the lamp *onto the sample* (this is *critical illumination*),
you would see the bumpy, structured filament — the coils — printed
on top of your specimen.  Köhler instead images the lamp onto the
**pupil**, so that every point of the sample is lit by the *whole*
lamp arriving from a controlled cone of directions.  The structure
of the source is washed out; what survives is a smooth, angularly
diverse illumination cone.  **When to reach for it:** use
`koehler_image` whenever your source is an extended incoherent
emitter (an LED, an arc lamp, the sun) and you care how partial
coherence softens edges and shifts resolution — i.e. microscopy,
lithography, and any imaging-quality study where the coherence
ratio $\sigma$ matters.

Concretely: the most common practical partial-coherence setup is the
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
image of an object with transmittance $t(\mathbf{r}\_o)$ is

$$
I(\mathbf{r}) = \iint p(\alpha) \left| \int t(\mathbf{r}_o) e^{i k \alpha\cdot\mathbf{r}_o} h(\mathbf{r} - M \mathbf{r}_o; \alpha) d^2 r_o \right|^2 d^2\alpha,
$$

where $p(\alpha)$ is the source intensity at angle $\alpha$
(non-zero only inside the condenser cone) and $M$ is the imaging
magnification.  The outer integral over $\alpha$ is the
**incoherent** sum over source angles; the inner integral over
$\mathbf{r}\_o$ is the **coherent** propagation of one
plane-wave-illuminated sub-image.

**Isoplanatic approximation.**  Writing $h(\cdot; \alpha)$ keeps
the impulse response general — off-axis source points can see
different optical paths and different aberrations than on-axis.
The classical Hopkins formula drops the $\alpha$ dependence and
treats $h$ as the on-axis paraxial PSF for every source angle; this
is the **isoplanatic** assumption.  `koehler_image` implements the
Hopkins / isoplanatic form: a single on-axis $h$ is reused for
every source point.  This is exact for a small condenser cone
($\sigma \lesssim 0.7$) on a slow ($f/D > 4$) system and a
near-axial field, and degrades smoothly outside that regime.

**What $\sigma$ physically means.**  The **coherence ratio**
$\sigma = \mathrm{NA}\_\mathrm{condenser}/\mathrm{NA}\_\mathrm{objective}$
is just *how fat the illumination cone is compared to the lens's own
acceptance cone*.  $\sigma \to 0$ is a single, laser-like direction:
sharp but ringy edges, because the field interferes with itself.
$\sigma \to \infty$ floods every direction at once: no ringing but
softer.  $\sigma \approx 0.7$ is the sweet spot microscopists settle
on — enough angular diversity to kill the coherent fringes, not so
much that you throw away resolution.

In terms of $\sigma$:

- $\sigma \to 0$: a single on-axis plane wave, fully coherent
  imaging.  Edges show ringing.  The coherent two-point cutoff is
  $\lambda/(2 \mathrm{NA}\_\mathrm{obj})$ (the coherent transfer
  function passes spatial frequencies only up to $\mathrm{NA}/\lambda$).
- $\sigma \to \infty$: an isotropic source, fully incoherent
  imaging.  No ringing.  The incoherent cutoff is finer,
  $\lambda/(4 \mathrm{NA}\_\mathrm{obj})$ (the incoherent OTF passes
  spatial frequencies up to $2 \mathrm{NA}/\lambda$ — twice the
  coherent cutoff, because intensity is the *autocorrelation* of the
  pupil).  Equivalently, the Rayleigh two-point resolution is
  $0.61\lambda/\mathrm{NA}\_\mathrm{obj}$ for incoherent imaging
  vs. the *coarser* $0.77\lambda/\mathrm{NA}\_\mathrm{obj}$ for
  coherent imaging — coherent imaging always resolves a *larger*
  (worse) minimum separation under the same criterion.
- $\sigma \approx 0.7$: a "matched" condenser-to-objective NA
  ratio that maximises image SNR for typical extended sources.
  The classical microscopy default.

(Note the three constants $\tfrac12$, $0.61$ and $0.77$ above each
attach to a *different* criterion — the two-beam cutoff frequency,
the incoherent Rayleigh radius, and the coherent Rayleigh radius
respectively — so they are not interchangeable.  What is invariant
is the *ordering*: for any one criterion, the coherent limit is
always coarser than the incoherent one.)

### Code: `koehler_image`

```python
import lumenairy as la
import numpy as np

# Object: a user-supplied amplitude transmittance.  There is no
# library "object builder" -- you provide the 2-D complex
# transmittance as plain numpy.  Here a simple 3-bar amplitude
# target (1 inside the bars, 0 outside); swap in your own pattern.
N, dx, wl = 512, 1e-6, 550e-9
x = (np.arange(N) - N / 2) * dx
X, Y = np.meshgrid(x, x)
bars = ((np.floor(X / (8 * dx)).astype(int) % 2) == 0)
object_field = bars.astype(complex)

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

`koehler_image` iterates over a grid of `n_source_points`²
illumination angles inside the condenser cone, propagates each as
a coherent sub-image through the prescription, and accumulates the
intensities (each weighted by $\cos\theta$ for a uniform-radiance /
Lambertian condenser).  Source points outside the condenser cone are
skipped, so the actual number of evaluations is $\sim \pi/4 \cdot n\_\mathrm{src}^2$ for a circular condenser.

### Source-grid sampling

The choice of `n_source_points` is a convergence
parameter.  Too few sources, and the image has artefacts from
under-sampling the angular spectrum (ripple at spatial frequencies
related to the source spacing).  Too many, and the cost runs away
quadratically.

A rule of thumb: the source grid should resolve the **finest
spatial-frequency component** of the object that the system
transmits.  For an object with maximum spatial frequency
$f\_\mathrm{obj} = 1/\lambda\_\mathrm{feature}$, the source grid
should have at least $f\_\mathrm{obj} / f\_\mathrm{Nyquist, condenser}$ samples across the condenser cone, where
$f\_\mathrm{Nyquist, condenser} = \mathrm{NA}\_\mathrm{condenser}/\lambda$.
In practice $n\_\mathrm{src} \in [9, 21]$ is enough for most
imaging scenes; high-resolution / coherent-edge artefacts may
demand more.

A useful diagnostic: increase $n\_\mathrm{src}$ by $1.5\times$ and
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
narrower) than the coherent case — in the **two-beam cutoff** sense
the resolution limit shifts from the coherent cutoff
$\lambda/(2 \mathrm{NA})$ to $\lambda/(2 (1+\sigma) \mathrm{NA})$
as $\sigma$ increases (valid for $\sigma \le 1$; for $\sigma > 1$
the source already overfills the objective pupil, and the
resolution saturates at the fully-incoherent cutoff
$\lambda/(4 \mathrm{NA})$ rather than continuing to shrink).  This
is the *same* criterion as the cutoff numbers in §2 above, so the
coherent end ($\sigma\to0$) is correctly the coarser of the two.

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

- The number of source points is modest ($n\_\mathrm{src} \lesssim 10^3$) — each source point is one full coherent simulation.
- The detector-plane intensity is the only quantity needed
  (not the full mutual coherence function).
- The source is **spatially incoherent** — different source
  points are uncorrelated, so their fields add incoherently at
  the image plane.

For each source point, the propagation cost is the same as a
single coherent simulation.  At $n\_\mathrm{src} = 100$ and a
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
tool for sources that are *not* perfectly spatially incoherent
(laser speckle, thermal partial coherence, atmospheric turbulence).

LumenAiry ships these stochastic sources natively in
`lumenairy.sources`.  `create_gaussian_schell_source`,
`create_schell_model_source`, and `create_annular_incoherent_source`
each return (by default, `return_kind='ensemble'`) a
`(n_realizations, Ny, Nx)` stack of random-phase realisations with
the prescribed mutual coherence, ready to feed `mutual_coherence`,
`koehler_image`, or any coherent propagator one realisation at a
time.  `create_led_source` and `create_multi_field_sources` build
broadband / multi-component ensembles.  See
[[Partial-Coherence-Sources]] for the full subsystem; only
*turbulence-specific* propagation (phase-screen transport, Fried-
parameter models) lives in
[[Function-Reference-Advanced-Propagators]].

**The coherent-mode decomposition, materialised.**  The modal
picture this section motivates — writing the mutual coherence as a
sum of orthogonal coherent modes — has a concrete home in the
`PartialCoherenceMCF` dataclass.  Pass any source factory
`return_kind='mcf'` (or call `PartialCoherenceMCF.from_ensemble(...)`
on your own ensemble) and then `.coherent_modes()` returns
`(modes, eigenvalues)`: the leading Wolf–Mandel / Karhunen–Loeve
modes $\phi_k(\mathbf{r})$ and weights $\lambda_k$ such that

$$
J(\mathbf{r}_1, \mathbf{r}_2) \approx \sum_k \lambda_k \phi_k(\mathbf{r}_1) \phi_k^\ast(\mathbf{r}_2),
$$

truncated to the smallest $K$ whose cumulative eigenvalue mass
exceeds `energy_threshold` (default 99%).  A nearly-coherent source
collapses to one dominant mode ($\lambda_1 \gg \lambda_2$); a fully
incoherent one spreads its energy across many.  This *is* the
"each source point is a coherent mode" statement made rigorous —
the modes are the eigenfunctions of the mutual coherence operator,
not the (generally non-orthogonal) raw source points.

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

where $\lbrace(\lambda_i, w_i)\rbrace$ is the wavelength weighting (e.g. a
blackbody spectrum, an LED emission curve, AM1.5 solar), and
$E_i(x, y; z\_\mathrm{image})$ is the field at the **same** image
plane $z\_\mathrm{image}$ for every wavelength.  The crucial
"same image plane" choice means each wavelength experiences its own
**chromatic defocus** relative to the paraxial focus at the
centroid wavelength — which is exactly what a real broadband
detector sees.

**The fixed-sensor picture (PSF) vs. the best-focus picture
(Strehl).**  A real camera sensor sits at *one fixed plane*.  Blue
and red light from a simple lens focus at slightly different depths
(the chromatic focal shift), so at that one sensor plane each colour
is out of focus by a *different* amount.  `polychromatic_psf` bakes
this in by evaluating every wavelength at the same plane — it answers
**"what does my actual camera see"**, blur and all.  By contrast
`polychromatic_strehl` *moves the sensor to each colour's own best
focus*, answering the different question **"how good is the wavefront
for each colour, independent of where it lands"**.  Pick by whether
your detector plane is fixed (use the PSF) or you are diagnosing lens
quality (use the Strehl).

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

The returned `psf_poly` is the accumulated intensity **at the common
image plane**, on a grid with the **same pitch** `dx` as the input
(`dx_psf == dx`, because the ASM propagation preserves the grid
pitch — it is the detector-plane intensity, not a pupil quantity).
`info` is a dict with diagnostic metrics:

- `info['centroid_wavelength']` — the spectral centroid
  $\sum_i w_i \lambda_i$.
- `info['image_distance']` — the common image-plane distance
  used.
- `info['per_wavelength_peak']` — peak intensity at each
  wavelength.
- `info['per_wavelength_strehl']` — Strehl at each wavelength at
  the common image plane (chromatic-defocus included).
- `info['centroid']`, `info['d4sigma']` — intensity-weighted
  centroid and $D\_{4\sigma}$ widths of the accumulated PSF.

The `normalize` argument controls the output scaling:

- `'power'` (default): $\int I dx dy = 1$, correct for
  relative-throughput and encircled-energy calculations.
- `'peak'`: $\max I = 1$, useful for PSF-shape visualisations.
- `'none'`: raw weighted-sum, in the units of the input.

**Keyword-only boundary and two omitted kwargs.**  In the
signature, only `prescription, wavelengths, weights, N, dx` are
positional; everything after them follows a bare `*` and is
**keyword-only** (`E_in`, `image_distance`, `normalize`,
`bandlimit`, `return_components`, `dy`).  Two of these are easy to
miss:

- `bandlimit=True` (default) forwards the Matsushima–Shimobaba
  band-limit to the internal ASM step, suppressing the aliased
  wrap-around that otherwise contaminates long propagations.  Leave
  it on unless you are deliberately comparing against an un-band-
  limited transfer function.
- `dy=None` lets you specify an anamorphic pixel pitch in $y$
  (defaults to `dx`).  It is threaded through the
  `'power'`-normalisation pixel area ($dx \cdot dy$) and the
  centroid / $D\_{4\sigma}$ diagnostics, so on a non-square grid you
  must pass it to get the correct integrated power.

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

**Run it first to size the problem.**  Because this is a paraxial
*ray* calculation — no wave grid, milliseconds total — run it
*before* any expensive PSF accumulation.  The spread $\Delta z$ it
reports is exactly what you need to choose the rest of the
analysis: it tells you how many wavelength samples you need (so
adjacent foci differ by less than a Rayleigh range — see "choosing
$n\_\mathrm{wavelengths}$" below) and how wide a through-focus window
to scan.  It is the cheapest possible sanity check on whether
chromatic blur even matters for your system.

For an N-BK7 singlet with $f = 50$ mm over the O-band, the BFL
shifts by $\sim 150 \mu\mathrm{m}$ peak-to-valley — enough to broaden the
spot at the centroid focus by $2$ – $3\times$ over the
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
2. **Through-focus scan**: for each wavelength the routine scans 21
   planes over $\pm \mathrm{BFL}/20$ (floored at 1 mm) around that
   wavelength's paraxial back focal length, i.e.
   `z = np.linspace(bfl - half, bfl + half, 21)` with
   `half = max(abs(bfl)/20, 1e-3)`, and keeps the best-Strehl plane.
   The returned `z_bests` array reports the chosen plane per
   wavelength, so you can see directly whether any wavelength's true
   focus drifted toward the edge of its $\pm \mathrm{BFL}/20$ window
   (a sign the scan window is too narrow for a very chromatic
   singlet — in that case widen the band or split it before
   interpreting the result).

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
budgets.

**One-shot path: `ee_polychromatic`.**  If the encircled-energy
*curve* is all you want, `ee_polychromatic` does the whole thing in
one call — it builds the polychromatic PSF on a common image plane
and evaluates the normalised encircled-energy fraction at your
radii:

```python
radii = np.linspace(5e-6, 50e-6, 50)   # strictly increasing, > 0
r, ee = la.ee_polychromatic(
    lens, wavelengths, weights, radii,
    N=512, dx=2e-5)        # or output_grid=/output_dx= aliases
# ee in [0, 1]; ee is monotonically non-decreasing in r
r_80 = np.interp(0.8, ee, r)
print(f"80% EE radius: {r_80*1e6:.1f} um")
```

It accepts the same `image_distance`, `bandlimit`, and `dy`
keywords as `polychromatic_psf`, plus a `source` / `E_in` pupil
field and a `centroid` override for the circle centre (it defaults
to the PSF intensity centroid).  Note the radii must be strictly
positive and strictly increasing.

**Manual path: `radial_power_bands`.**  If you instead want the raw
power-vs-radius bands (or want to reuse an already-computed PSF),
build the curve by hand:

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
it gives the polychromatic encircled-energy curve directly — this
is exactly what `ee_polychromatic` wraps.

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

Typical output for this geometry: monochromatic $D\_{4\sigma} \approx 30 \mu\mathrm{m}$, polychromatic $D\_{4\sigma} \approx 50 \mu\mathrm{m}$, an
axial chromatic shift of $\approx 150 \mu\mathrm{m}$.  The polychromatic
PSF is roughly $1.7\times$ broader than the monochromatic Airy
disk, with a long-tailed core dominated by the wavelengths whose
foci have drifted past the detector plane.

Achromatic correction (replace the singlet with a cemented BK7 /
SF2 doublet) brings the chromatic shift down by ~10×, and the
polychromatic $D\_{4\sigma}$ recovers to within $\sim 10$% of the
monochromatic limit.

### Numerical recipe: choosing $n\_\mathrm{wavelengths}$

The spectral sampling is a convergence parameter for the
polychromatic PSF.  Too few wavelengths and the chromatic blur is
under-sampled (the integrated PSF shows discrete-wavelength
"ghost" peaks at the per-wavelength foci).  Too many and you pay
$N\_\lambda$ times the monochromatic cost.

A rule of thumb: the spectral sampling should resolve the
**chromatic-defocus PSF** at the centroid focus.  If the axial
chromatic shift is $\Delta z$ and each wavelength has a
diffraction-limited PSF of $D\_{4\sigma, \lambda}$, then the
fractional defocus blur is $\Delta z / z\_\mathrm{Rayleigh}$ where
$z\_\mathrm{Rayleigh} \sim \lambda / \mathrm{NA}^2$.  Sample finely
enough that adjacent wavelengths' foci differ by less than one
Rayleigh distance:

$$
n_\lambda \gtrsim \frac{\Delta z}{z_\mathrm{Rayleigh}}.
$$

For the O-band singlet above, $\Delta z \approx 150 \mu\mathrm{m}$,
$z\_\mathrm{Rayleigh} = \lambda/(\pi \mathrm{NA}^2) \approx 42 \mu\mathrm{m}$
at NA $\approx 0.1$, so $n\_\lambda \gtrsim 4$.  Nine samples is
comfortably converged.

For broadband white-light analyses (400–800 nm in one shot),
$n\_\lambda \in [15, 25]$ is typical.

---

## See also

- [[Physics-IX-Polarization-and-Vector]] — coherence's spatial-mode
  analogue is the polarisation degree of freedom.  Both are
  second-moment descriptions of the optical field.
- [[Physics-VIII-Diffractive-Optical-Elements]] — DOEs are
  designed at a single wavelength, but used over a band.  A
  polychromatic-PSF analysis is the right tool for evaluating their
  off-design behaviour.
- [[Partial-Coherence-Sources]] — the source-side subsystem:
  `create_gaussian_schell_source`, `create_schell_model_source`,
  `create_annular_incoherent_source`, `create_led_source`,
  `create_multi_field_sources`, the `PartialCoherenceMCF` / `MCF`
  dataclass, and `propagate_ensemble`.
- [[Function-Reference-Analysis]] — `polychromatic_psf`,
  `polychromatic_strehl`, `chromatic_focal_shift`,
  `ee_polychromatic`, `radial_power_bands`, plus the
  encircled-energy and Strehl helpers.
- [[Theory-and-Conventions]] — sign convention, units, ASM
  propagation, all in one page.
- `la.mutual_coherence`, `la.koehler_image`,
  `la.extended_source_image`, `la.polychromatic_psf`,
  `la.polychromatic_strehl`, `la.chromatic_focal_shift`,
  `la.ee_polychromatic`, `la.radial_power_bands`.

---

## Appendix A. Rigorous polychromatic-PSF derivation: accumulator weights and normalisation

This appendix builds the polychromatic PSF formula of §4 from the
underlying physics, derives the weight and normalisation
conventions used by `polychromatic_psf`, and shows where the
implementation makes choices that the user can override.

### A.1 The spectral source

A monochromatic source at frequency $\omega$ produces a
deterministic field $E\_\omega(\mathbf{r})$ (the standard scalar
field of preceding chapters).  A broadband source is a random
process

$$
E(\mathbf{r}, t) = \int d\omega A(\omega) E_\omega(\mathbf{r}) e^{-i\omega t},
$$

where $A(\omega)$ is the (random) complex amplitude per unit
frequency.  The stationarity assumption is

$$
\langle A(\omega) A^\ast(\omega')\rangle = S(\omega) \delta(\omega - \omega'),
$$

with $S(\omega)$ the **power spectral density** of the source, so the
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
$\lbrace(\lambda_i, w_i)\rbrace\_{i = 1}^{N\_\lambda}$ with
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

The default is option 2: $z\_\mathrm{image} =$ paraxial BFL at the
centroid wavelength $\bar\lambda = \sum_i w_i \lambda_i$.

### A.4 The accumulator

The following is the **internal** per-wavelength loop that
`polychromatic_psf` runs (illustrative pseudocode — the variable
names are loop-local, not a public call sequence).  For each
wavelength $\lambda_i$:

1. Propagate the input field through the prescription:
   $E\_{\mathrm{exit},i} =$ `apply_real_lens` $(E\_\mathrm{in}, \mathrm{rx}, \lambda_i, dx)$.
2. ASM-propagate to the common image plane:
   $E\_{\mathrm{image},i} =$ `angular_spectrum_propagate` $(E\_{\mathrm{exit},i}, z\_\mathrm{image}, \lambda_i, dx)$.
3. Square: $I_i = |E\_{\mathrm{image},i}|^2$.
4. Accumulate: $I\_\mathrm{acc} \mathrel{+}= w_i I_i$.

After the loop, $I\_\mathrm{acc}$ is the unnormalised polychromatic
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

In code (again, the **internal** reference computation — `E_exit_i`,
`lambda_i`, `per_peak_i` are loop-local variables, not a user-facing
recipe; the public Strehl number lands in
`info['per_wavelength_strehl']`):

```python
peak_ref_i = la.diffraction_limited_peak(
    E_exit_i, lambda_i, image_distance, dx, bandlimit=True)
strehl_i = per_peak_i / peak_ref_i
```

### A.6 Normalisation modes

Three output normalisations:

- `'power'` — divide $I\_\mathrm{acc}$ by $\sum\_{x, y} I\_\mathrm{acc} \cdot dx^2$, so that the integrated power is 1.  Correct for
  encircled-energy and aperture-throughput work.
- `'peak'` — divide by $\max I\_\mathrm{acc}$, so that the peak is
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
- `centroid` — intensity-weighted $(x, y)$ of $I\_\mathrm{acc}$.
- `d4sigma` — $D\_{4\sigma}$ widths $(D_x, D_y)$ of $I\_\mathrm{acc}$.
- `per_wavelength_psf` — full per-wavelength stack, *if*
  `return_components=True`.  Memory-hungry: $N\_\lambda \cdot N^2$
  floats.

### A.8 Polychromatic OTF / MTF

The polychromatic optical transfer function is the Fourier
transform of the polychromatic PSF:

$$
\mathrm{OTF}_\mathrm{poly}(f_x, f_y) = \mathcal{F}\lbrace I_\mathrm{poly}\rbrace(f_x, f_y).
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
$\mathrm{MTF}\_\mathrm{poly} / \mathrm{MTF}\_\mathrm{mono, centroid}$
at the diffraction-limited cutoff is a useful single-number
chromatic-performance metric.
