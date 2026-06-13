# Physics II — Sources and Initial Conditions

> Series chapter 2 of LumenAiry's physics textbook.
> Prerequisite: [[Physics-I-Foundations]] (grids, units,
> conventions).
> Next: [[Physics-III-Free-Space-Propagation]].

Every wave-optics simulation starts the same way: assemble a
complex field on the grid that represents the light *entering*
the system.  The choice is far from cosmetic — the sampling, the
aperture taper, the wavefront curvature, even the normalisation
convention propagate to every downstream plane, and a Gaussian
sampled at $w_0 / dx = 4$ pixels will *not* give you the same
focal spot as the same Gaussian at $w_0 / dx = 32$.

This chapter is the catalogue of LumenAiry's source factories,
the physical and numerical reasoning behind each one, and the
sampling guard-rails that make sure your simulated beam is the
beam you meant to put on the grid.

The mathematics is closed-form; the codes are one-liners; the
discipline is in the sampling.

---

## 1. Plane waves, spherical waves, Gaussian beams

The three canonical solutions of the scalar Helmholtz equation
form the foundation of every other source.

### Plane wave

A uniform-amplitude wave propagating at angles $(\theta_x, \theta_y)$ relative to the optical axis carries a linear phase
ramp:

$$
E(x, y) = A  \exp \big( i  k  [\sin\theta_x  x + \sin\theta_y  y]\big),
\qquad k = 2\pi/\lambda.
$$

In LumenAiry:

```python
import lumenairy as la

E, x, y = la.create_tilted_plane_wave(
    N=1024, dx=5e-6, wavelength=1.55e-6,
    angle_x=0.0, angle_y=2e-3,        # 2 mrad y-tilt
    amplitude=1.0,
)
```

The on-axis case `angle_x = angle_y = 0` is just a constant `A`
across the grid — useful as a uniformly illuminated pupil, the
classical starting point for a Fourier-optics imaging problem.

`create_tilted_plane_wave` accepts the angle either in radians
(`angle_x`, `angle_y`) or in degrees (`angle_x_deg`, `angle_y_deg`);
when both are given the `*_deg` form wins.  The library is
converging on `*_deg` as the canonical user-facing angle unit (the
bare-radian forms will become deprecated aliases), so prefer the
degree form for human-readable field-angle sweeps.  Note also the
evanescent guard-rail: if $\sin^2\theta_x + \sin^2\theta_y > 1$ the
transverse wavevector would exceed $k_0$ and the factory raises
rather than building a non-propagating field.

Watch the **Nyquist limit**: $|\sin\theta| \le \lambda/(2 dx)$,
otherwise the linear phase ramp wraps around the grid.  At
$\lambda = 1.55 \mu\mathrm{m}$ and $dx = 5 \mu\mathrm{m}$ the
maximum representable tilt is $\sin\theta \approx 0.155$ —
plenty for off-axis imaging, narrow for laser beam steering at
high angles.

### Spherical wave (point source)

A spherical wave from a point at $(x_0, y_0, z_0)$, sampled on the
plane $z = 0$.  The sign of $z_0$ selects diverging vs converging
under LumenAiry's $e^{-i\omega t}$ time convention.

**The sign, in plain language.**  Think of $e^{-i\omega t}$ as a
clock that runs one way.  For an *outgoing* (diverging) wave the
crests have to move *outward* as time advances, so the spatial
phase $e^{+ikr}$ must wind the *opposite* way to keep up — the two
signs cancel along an outgoing crest.  A *converging* wave
$e^{-ikr}$ has its crests collapsing *inward* toward a focus.  So
the choice is literally ripples spreading from a pebble dropped
behind the grid ($z_0 < 0$, diverging) versus ripples rushing
inward to a point in front of it ($z_0 > 0$, converging).

$$
r = \sqrt{(x - x_0)^2 + (y - y_0)^2 + z_0^2}
$$

$$
E(x, y) = \begin{cases}
A\,e^{+i k r}/r, & z_0 \le 0 \;\text{(diverging — source before grid)} \\
A\,e^{-i k r}/r, & z_0 > 0   \;\text{(converging — focus after grid)}
\end{cases}
$$

```python
# Diverging wave: source 250 mm before the grid
E, x, y = la.create_point_source(
    N=1024, dx=5e-6, wavelength=1.55e-6,
    x0=0.0, y0=0.0, z0=-0.250,
)

# Converging wave: focus 100 mm past the grid
E_c, _, _ = la.create_point_source(
    N=1024, dx=5e-6, wavelength=1.55e-6,
    x0=0.0, y0=0.0, z0=+0.100,
)
```

Under $e^{-i\omega t}$, $e^{+ikr}/r$ is an outgoing (diverging)
spherical wave and $e^{-ikr}/r$ is an incoming (converging) one,
so the sign-flip in the formula is what makes
`create_point_source(z0=+f)` produce a field that actually focuses
at $z = +f$ after free-space ASM propagation.  Setting $z_0 = 0$
gives a $1/r$ in-plane singularity (central pixel clamped to a
finite floor) — rarely the right tool; for an impulse, set a
single grid pixel to unit amplitude directly, or use a non-zero
$z_0$ for a well-defined spherical wavefront.

The Nyquist constraint near the source axis is more severe than
for a plane wave because the local tilt
$\sin\theta \approx r_\perp / |z_0|$ grows linearly with off-axis
distance (using $|z_0|$ throughout, since the divergence angle
depends on the source-plane separation magnitude, not its sign).
Make sure
$r_\perp / |z_0| \le \lambda/(2 dx)$ across the part of the grid
that carries non-negligible amplitude.

### Gaussian beam

The fundamental Gaussian (TEM$_{00}$) is the workhorse — it is
the lowest-order eigenmode of a stable cavity, the natural
output of a single-mode laser, and the simplest beam that has
both finite extent and analytic propagation.  At the waist
$z = 0$ with flat phase,

$$
E(x, y) = E_0  \exp \Big(-\frac{x^2 + y^2}{w_0^2}\Big),
$$

where $w_0$ is the **$1/e^2$ intensity radius**.  The
field-amplitude $1/e$ radius is $w_0$ (because intensity is the
field squared); the field-amplitude standard deviation
$\sigma = w_0 / \sqrt{2}$.

Key parameters:

- **Waist** $w_0$ — the beam's narrowest transverse extent.
- **Rayleigh range** $z_R = \pi w_0^2 / \lambda$ — the distance
  over which the beam stays roughly collimated; the radius
  doubles to $\sqrt{2} w_0$ at $z = z_R$.
- **Divergence half-angle** $\theta = \lambda / (\pi w_0)$ — the
  far-field cone half-angle.  Note $z_R = w_0 / \theta$ *exactly*
  (substitute $\theta = \lambda/(\pi w_0)$ and $z_R = \pi w_0^2/\lambda$:
  $w_0/\theta = \pi w_0^2/\lambda = z_R$), and $z_R \approx w_0/\tan\theta$
  in the small-angle limit.
- **Wavefront radius of curvature** $R(z) = z [ 1 + (z_R/z)^2 ]$.
- **Gouy phase** $\psi(z) = \arctan(z/z_R)$ — the
  axial-only phase shift the beam picks up across its waist.

LumenAiry's `create_gaussian_beam` returns the field at the waist
with flat phase; to put it at $z = z_1$ with the correct
curvature and Gouy phase, propagate it via
`angular_spectrum_propagate` from $z = 0$ to $z = z_1$.

The `sigma` argument is the **field standard deviation**, *not*
the $1/e^2$ intensity radius.  The relationship is
$w_0 = \sigma \sqrt{2}$:

```python
w0    = 1.0e-3              # 1 mm 1/e^2 intensity radius
sigma = w0 / np.sqrt(2)     # 0.707 mm field standard deviation

E0, x, y = la.create_gaussian_beam(
    N=1024, dx=5e-6, sigma=sigma, wavelength=1.55e-6,
    normalize='power',
)
```

The `Source.gaussian(w0=..., ...)` factory does that translation
internally — pass $w_0$ directly:

```python
src = la.Source.gaussian(w0=1e-3, N=1024, dx=5e-6, wavelength=1.55e-6)
```

The factory returns a power-normalised field by default for
`Source.gaussian`; the bare `create_gaussian_beam` defaults to
peak-normalised (historical), and accepts
`normalize='peak' | 'power' | 'none'`.  Pass `'power'` whenever
you intend to interfere or compare with HG/LG modes (which are
power-normalised by default).

`create_gaussian_beam` also takes `use_gpu=True` (threaded through
`Source.gaussian`): when CuPy is available the field is built
directly on the GPU, so you never round-trip a large array across
the PCIe bus before propagating.  See
[[Function-Reference-Backend]] for the array-backend dispatch.

---

## 2. Generalized Hermite-Gauss and Laguerre-Gauss bases

The Gaussian beam is one element of two complete orthogonal
families that span the paraxial wave equation in Cartesian and
cylindrical symmetry respectively.

### Hermite-Gauss (HG) — Cartesian symmetry

$$
\mathrm{HG}_{mn}(x, y) = H_m \left(\frac{\sqrt{2} x}{w_0}\right) 
                        H_n \left(\frac{\sqrt{2} y}{w_0}\right) 
                        \exp \Big(-\frac{x^2 + y^2}{w_0^2}\Big)
$$

with $H_m$ the *physicist's* Hermite polynomial of order $m$.
HG modes are the natural eigenmodes of a rectangular-aperture
resonator (think solid-state lasers with rectangular gain
volumes).  $\mathrm{HG}_{00}$ is the fundamental Gaussian;
$\mathrm{HG}_{10}$ has one nodal line along $y$; $\mathrm{HG}_{11}$
is the "four-lobed clover" beam familiar from ill-aligned lasers.

```python
E10, x, y = la.create_hermite_gauss(
    N=1024, dx=5e-6, w0=1e-3, wavelength=1.55e-6,
    m=1, n=0,                  # one x-node
)
```

The Hermite polynomial evaluator `la.hermite_physicist(n, x)` is
exposed in case you want it for custom mode-decomposition work.

### Laguerre-Gauss (LG) — cylindrical symmetry

$$
\mathrm{LG}_{p\ell}(r, \theta) =
  \left(\frac{r\sqrt{2}}{w_0}\right)^{|\ell|} 
  L_p^{|\ell|} \left(\frac{2 r^2}{w_0^2}\right) 
  \exp \Big(-\frac{r^2}{w_0^2}\Big) 
  e^{i \ell \theta}
$$

with $L_p^{|\ell|}$ the generalised Laguerre polynomial.  LG
modes are the natural eigenmodes of a circular-aperture
resonator and the basis in which orbital-angular-momentum (OAM)
states live: the azimuthal index $\ell$ is the topological charge
and carries an OAM of $\ell\hbar$ per photon.

```python
E_LG, x, y = la.create_laguerre_gauss(
    N=1024, dx=5e-6, w0=1e-3, wavelength=1.55e-6,
    p=0, l=2,                  # OAM = 2 hbar
)
```

LG$_{01}$ is the optical "vortex" donut beam; LG$_{0\ell}$ with
$|\ell| > 0$ has a phase singularity on axis and an intensity
zero there.

**What the twist physically means.**  An LG beam with azimuthal
index $\ell$ has a *corkscrew* wavefront: the phase $e^{i\ell\theta}$
winds $\ell$ full turns around the propagation axis, so the surfaces
of constant phase spiral forward like a screw thread.  That spiral
is real, transferable angular momentum — $\ell\hbar$ per photon —
which the beam can hand to a trapped particle and spin it like a
tiny waterwheel.  Reach for LG modes when the hardware imposes the
twist (a spiral phase plate, a $q$-plate, a vortex coronagraph) or
when you need to *sort* light by how many times it twists (OAM-
multiplexed communications).

### When to use which

| Use HG when | Use LG when |
|---|---|
| The system has rectangular symmetry (slit, anamorphic optics, rectangular cavity). | The system has circular symmetry (round aperture, vortex coronagraph). |
| You want to decompose a measured aberration in a Cartesian basis. | You need OAM content explicitly. |
| The modes are easier to interpret as "x-mode times y-mode". | Mode purity is naturally azimuthal (e.g. spiral phase plates). |

The two families are equivalent for the same total mode order
$N = m + n = 2p + |\ell|$; any HG can be written as a sum of
LGs of the same $N$ and vice versa.  Choose the basis that
matches your symmetry; the math is the same.

### Connection to the LG aberration tensor

LG modes are also the basis in which LumenAiry's modal asymptotic
propagator (`lumenairy.propagators.asymptotic`) expresses
wave-propagation OPD as a polynomial tensor.  The forward
reference is [[Physics-VII-Phase-Space-and-Asymptotic]].  Briefly:
a sufficiently smooth aberration map can be expanded in LG
polynomials with $O(N^2)$ coefficients, and propagation through
a paraxial system becomes a linear transformation on those
coefficients.  The 2026-Q1 LG-aberration analysis dock builds on
exactly this representation.

### Normalisation note

`create_hermite_gauss` and `create_laguerre_gauss` default to
`normalize='power'` — the integrated intensity is unity on the
grid.  The normalisation is computed numerically by summing
$|E|^2 dx dy$, which is grid-exact for grids that contain
the mode (typically $L \ge 4 w_0$ for low orders, more for
higher orders because tail extent grows roughly like
$\sqrt{N+1} w_0$).  For modal-asymptotic chains use the
analytical normalisation built into `fit_canonical_polynomials`
(defined in `lumenairy.propagators.asymptotic_canonical_fit` and
re-exported from `lumenairy.propagators.asymptotic`); the grid
integration drifts by $\sim 10^{-6}$ on typical grids and faster
as the grid clips the mode tails.

---

## 3. Apertures, truncation, soft-edge masks

A laser beam in the lab is always truncated — by a fiber tip, a
beam expander, an optical mount, an iris.  How you model that
truncation in the simulation determines what diffraction rings
you see downstream.

### Hard-edge apertures

```python
E_apertured = la.apply_aperture(
    E0, dx=dx,
    shape='circular',
    params={'diameter': 0.020},        # 20 mm clear aperture
    xc=0.0, yc=0.0,
)
```

`la.apply_aperture` supports three shapes:

- `'circular'` — `params={'diameter': D}`.
- `'annular'` — `params={'inner_diameter': Di, 'outer_diameter': Do}`.
- `'rectangular'` — `params={'width_x': Wx, 'width_y': Wy}`.

These are amplitude masks: outside the open region the field is
zeroed exactly.  The far-field intensity of a hard-edge circular
aperture is the familiar Airy pattern — a central peak and a
slowly decaying $1/r^3$ ringing tail.

### The ringing penalty of hard truncation

A hard edge has infinite spatial-frequency content; sampled on a
finite-frequency grid, that turns into Gibbs ringing.  The
symptom is high-frequency oscillations at the edge of the
post-propagation field that decay slowly with grid refinement —
the kind of thing that looks like a real diffraction effect
until you double the grid and watch it persist.

**The picture.**  A hard edge is the optical version of a sudden
cliff.  Fourier optics can only build a field out of a finite set
of smooth waves, and you cannot make a vertical cliff out of smooth
waves without overshooting and wobbling right at the lip — exactly
like a square audio wave rebuilt from a limited number of harmonics
wiggles near each jump (the Gibbs phenomenon).  Rounding the cliff
into a ramp (a soft taper) is what kills the wobble; the gentler
the ramp, the smaller and faster-decaying the rings.

You have two clean fixes.

**Soft-edge masks (Hann / Tukey / super-Gaussian).**  Replace the
step transmission with a continuous taper:

$$
T_\text{Hann}(r) = \tfrac{1}{2}\big(1 + \cos(\pi (r - a) / w)\big)
\quad \text{for } a \le r \le a + w,
$$

zero outside.  In practice a super-Gaussian of order $\sim 10$ is
indistinguishable from a hard top-hat to the eye while having
exponentially small spectral leakage:

```python
import numpy as np

def super_gaussian(N, dx, diameter, order=10):
    x = (np.arange(N) - N/2) * dx
    X, Y = np.meshgrid(x, x)
    r = np.sqrt(X**2 + Y**2)
    return np.exp(-(2*r/diameter)**(2*order)).astype(complex)

mask = super_gaussian(1024, 5e-6, diameter=0.020, order=12)
E_softened = E0 * mask
```

**Gaussian (very-soft) apertures.**  When you don't need a
specific edge profile, a Gaussian truncation is the cleanest:

```python
E_apertured = la.apply_gaussian_aperture(
    E0, dx=dx, sigma=0.005,            # 5 mm 1/e field radius
    xc=0.0, yc=0.0,
)
```

The transmission is $T(r) = \exp(-r^2 / (2\sigma^2))$, the field
$1/e$ amplitude radius is $\sigma\sqrt{2}$, and the spectrum is
a Gaussian — no ringing at all.  Use this whenever a "soft
aperture" is all you need.

### When to keep the hard edge

If you are simulating an actual mechanical iris, an SLM with hard
pixels, or a metasurface with discrete features, you *want* the
hard edge — the Gibbs ringing is physical.  Make sure your grid
is sampled finely enough to resolve the diffraction lobes you
care about and zero-pad to prevent FFT wrap-around.  See
[[Physics-I-Foundations#3-sampling-grids-and-nyquist-for-optical-fields]]
for the sampling discussion.

---

## 4. Discretizing real lasers: M^2, divergence, sampling guard-bands

A real laser is never a perfect TEM$_{00}$ Gaussian.  The
deviation is parameterised by the **beam-quality parameter** $M^2$
(pronounced "M-squared"), the ratio of the actual beam's
divergence-beam-size product to the ideal Gaussian's:

$$
M^2 = \frac{w_{0,\text{actual}} \theta_\text{actual}}{w_{0,\text{ideal}} \theta_\text{ideal}}
     = \frac{\pi w_{0,\text{actual}} \theta_\text{actual}}{\lambda}.
$$

Here $\theta$ is the far-field divergence *half*-angle (the ISO
11146 convention).  The two expressions above are identical *by
construction*: the ideal diffraction-limited beam has beam-parameter
product $w_{0,\text{ideal}}\,\theta_\text{ideal} = \lambda/\pi$, so
dividing by it is the same as multiplying by $\pi/\lambda$.  In
words, $M^2$ just measures how many times worse your beam's
size$\times$divergence is than the best a wave of that wavelength
can do.

The beam-parameter product $w_0 \theta$ is $z$-invariant for a
real beam (the Rayleigh range scales such that the product
stays constant), so $M^2$ is evaluated at the waist on both
factors.

For an ideal Gaussian, $M^2 = 1$; for a real single-mode laser,
$M^2 \in [1.0, 1.2]$; for a multimode laser or a fiber-coupled
diode, $M^2$ can be 5 or larger.

Operationally, an $M^2$ beam can be modelled as an "embedded
Gaussian" of waist $w_e = w_0/M$ that, when propagated, looks
like the real beam scaled by $M$ at every plane.  Equivalently,
the propagation reduces to the same Gaussian formulas with the
Rayleigh range shrunk by $M^2$:

$$
z_R^{(M^2)} = \frac{\pi w_0^2}{M^2 \lambda}.
$$

**The embedded-Gaussian trick, intuitively.**  The remarkable fact
is that a real, messy $M^2$ beam propagates *exactly* like an ideal
Gaussian of smaller waist $w_e = w_0/M$ — just magnified by $M$ at
every plane.  So you never have to simulate the messiness directly:
you propagate a *perfect, small* Gaussian and scale the result up by
$M$.  The catch is in the word "intensity": a real $M^2 > 1$ beam is
several modes summed *in intensity*, not in field, so any single
complex field you write down is only ever an approximation of the
beam's true divergence — the embedded-Gaussian scaling gets the
*size* and *divergence* right but cannot reproduce the modal
interference of the real beam.

You build an $M^2$ beam in LumenAiry by generating an $M^2 = 1$
Gaussian at the *embedded* waist $w_e = w_0/M$ and scaling the
grid accordingly — but the field is *not* a single coherent
Gaussian.  An $M^2 = 2$ beam is an *incoherent* superposition of
several modes (in the simplest case, $\mathrm{HG}_{00}$ and a
fraction of $\mathrm{HG}_{10}/\mathrm{HG}_{01}$); coherent
propagation of "an $M^2 = 2$ beam" only makes sense once you
commit to a specific mode decomposition.  When you need a genuine
partially-coherent *source*, the library now ships dedicated
factories — `create_gaussian_schell_source`,
`create_schell_model_source`, `create_annular_incoherent_source`,
and the `PartialCoherenceMCF` (`MCF`) mutual-coherence-function
class — covered in [§7 below](#7-partial-coherence-sources) and on
[[Partial-Coherence-Sources]].  (The post-hoc Köhler-/Hopkins-style
analysis helpers in `lumenairy.analysis.coherence` are still there
for *decomposing* a measured field.)  The lab-rule remains "if you
can't write down the modes, treat the beam as Gaussian with the
measured $w_0$ and accept the $M^2$ error in the divergence
prediction".

### Why you over-sample at the source

A common mistake is to set `dx` based on what you want to *see*
in the focal plane and discover that the *source* plane is
under-sampled.  The source's highest spatial frequency is the
maximum local tilt, which for a converging beam means the
marginal ray:

$$
\sin\theta_{\max} = \frac{D_\text{beam}}{2 f}
$$

for a beam of diameter $D_\text{beam}$ converging to focus at
distance $f$.  Nyquist demands

$$
dx \le \frac{\lambda}{2 \sin\theta_{\max}}
   = \frac{\lambda f}{D_\text{beam}}
   = \frac{\lambda}{2 \mathrm{NA}}.
$$

At $\lambda = 1.55 \mu\mathrm{m}$, NA 0.1, you need
$dx \le 7.75 \mu\mathrm{m}$ — fine, 5 µm works.  At NA 0.5
you need $dx \le 1.55 \mu\mathrm{m}$, which is starting to bite.
At NA 0.85 (oil immersion microscope objective) you need
$dx \le 0.91 \mu\mathrm{m}$ — sub-wavelength sampling.

When you are propagating *from* a measured beam (the laser is in
the lab, the beam profile is in a `.csv` file, the simulation is
downstream), three sampling pitfalls bite often:

1. **The measurement camera has its own pitch.** Resample to
   the simulation's `dx` with `la.resample_field`, conserving
   power: do not zero-pad an under-sampled measurement.
2. **The measurement is intensity-only.** You will need a phase
   estimate.  For collimated beams, assume flat phase; for
   diverging or focused beams, fit a paraxial wavefront curvature
   from the measured divergence.  Or use a multi-plane phase-
   retrieval algorithm (`la.analysis.phase_retrieval`).
3. **The measurement is uncalibrated.** Power-normalise the field
   for relative comparisons and scale by the measured input power
   only at the end.

### Sampling guard-bands

Once `dx` and the propagation distance are set, check three
quantities before you propagate:

- **Source-plane Nyquist** — does the largest tilt in the source
  satisfy $\sin\theta < \lambda / (2 dx)$?
- **Far-field grid extent** — does the grid extent
  $L = N dx$ exceed $2 \lambda z / d_\text{min}$ for the
  smallest feature you intend to resolve at distance $z$?
- **Edge support** — is the amplitude at $|x| = L/2$ below
  $10^{-3}$ of peak?  If not, soft-aperture the source.

`la.angular_spectrum_propagate` will tell you when its bandlimit
kicks in if you pass `verbose=True`.  Trust the warning.

### Single-precision sources (memory budgeting)

Every `create_*` factory takes a `dtype=` keyword — `None`
(the default), `np.complex64`, or `np.complex128`.  `None` resolves
against the library-global `DEFAULT_COMPLEX_DTYPE`, which you set
with `la.set_default_complex_dtype(...)` or scope with
`la.lumenairy_context(...)`.  Choosing `np.complex64` *halves* the
memory of every field, which matters precisely for the large grids
this chapter recommends: a single $4096 \times 4096$ complex128
field is 256 MB, versus 128 MB in complex64.  When you are
sweeping many sources or holding several intermediate planes on the
GPU, single precision is often the difference between fitting in
memory and not — at the cost of $\sim 7$ significant digits instead
of $\sim 16$.  See [[Function-Reference-Backend]] for the
precision-vs-memory trade-off discussion.

### Guard-rails the factories enforce

Since v4.14+, the source factories fail *loudly* on physically
impossible inputs rather than silently producing a NaN-laced or
inside-out field.  You will get a named error (the message names
the factory) for: `N <= 0`, `dx <= 0`, `wavelength <= 0`,
tuple-form `N` where the factory doesn't support it,
`sigma <= 0` (Gaussian), `mode_field_diameter <= 0` (fiber),
`cone_angle` outside $(0, \pi/2)$ (Bessel), and a tilt with
$\sin^2\theta_x + \sin^2\theta_y > 1$ (evanescent plane wave).
`create_point_source` additionally *warns* when $|z_0| < dx$,
because then the central pixel sits on the $1/r$ singularity and
dominates the integrated power (see §1).  Treat any of these as a
signal that the physical setup, not the code, needs a second look.

---

## 5. Source factories beyond Gaussian

Beyond the Gaussian/HG/LG family, LumenAiry ships a suite of
non-Gaussian *coherent* source factories — `create_point_source`,
`create_top_hat_beam`, `create_annular_beam`, `create_fiber_mode`,
`create_led_source`, `create_bessel_beam`, plus the
`create_multi_field_sources` batch wrapper — each with a specific
lab use case.  (The partially-coherent factories are gathered
separately in [§7](#7-partial-coherence-sources).)

### `create_point_source` — Spherical wave (diverging *or* converging)

```python
E, x, y = la.create_point_source(
    N=1024, dx=5e-6, wavelength=1.55e-6,
    x0=0, y0=0, z0=-0.250,
)
```

The closed-form spherical wave from a point at $(x_0, y_0, z_0)$
evaluated at $z = 0$.  The sign of $z_0$ selects the wavefront
curvature (consistent with §1 and with the source code): $z_0 < 0$
gives the diverging form $A e^{+i k r}/r$ (source *before* the
grid), while $z_0 > 0$ gives the converging form $A e^{-i k r}/r$
(focus *after* the grid — the field a perfect lens would lay down
to focus at distance $z_0$).  Under the library's $e^{-i\omega t}$
convention $e^{+ikr}/r$ is outgoing and $e^{-ikr}/r$ is incoming,
so `create_point_source(z0=+f)` actually focuses at $z=+f$ after
ASM propagation.  Use cases: PSF impulses, hologram playback, the
canonical "object point at infinity" test, illumination from a
fiber tip back-tracked to the launch plane.  For $|z_0|$ large
enough that the wavefront looks
planar across the grid, prefer `create_tilted_plane_wave` —
spherical waves with $|z_0| \gg L^2/\lambda$ are numerically
indistinguishable from plane waves but cost more to construct.

### `create_top_hat_beam` — Uniform-intensity flat-top

```python
E, x, y = la.create_top_hat_beam(
    N=1024, dx=5e-6, wavelength=1.55e-6, diameter=5e-3,
)
```

A circular region of uniform amplitude, zero outside.  Use cases:
"flat" laser illumination after a beam-shaper, the input to an
imaging-system MTF measurement, the canonical incoherent
illumination disk, the "perfectly stopped-down aperture" test.
Power-normalised by default.  Note the hard edge — if you
care about the diffraction-ringed propagated field, soften the
edge per Section 3.

### `create_annular_beam` — Donut / ring beam

```python
E, x, y = la.create_annular_beam(
    N=1024, dx=5e-6,
    outer_diameter=5e-3, inner_diameter=2e-3,
)
```

Uniform amplitude in the annulus between inner and outer
diameters, zero elsewhere.  Use cases: axicon-shaped illumination,
coronagraph Lyot-stop testing, modelling the input to a Bessel-
beam generator.  Note this is the *intensity* annulus, not the
phase annulus of an LG vortex beam — they are different.

### `create_fiber_mode` — Single-mode fiber output

```python
E, x, y = la.create_fiber_mode(
    N=1024, dx=5e-6,
    mode_field_diameter=10.4e-6,        # SMF-28 at 1550 nm
    wavelength=1.55e-6, na=0.14,
)
```

A Gaussian with $w_0 = \mathrm{MFD}/2$.  The numerical aperture
`na` is informational — the near-field profile is determined
entirely by MFD; NA encodes the far-field divergence
$\theta_\mathrm{NA} \approx \arcsin(\mathrm{NA})$.  For
SMF-28 at 1550 nm, MFD $\approx 10.4 \mu\mathrm{m}$, NA $\approx 0.14$, so $w_0 = 5.2 \mu\mathrm{m}$ and $\theta \approx 8°$.  The MFD-based Gaussian is the standard model used by
every fiber-coupling efficiency calculator in the wild.

### `create_led_source` — Lambertian LED with sampled emission cone

```python
E, source_angles, x, y = la.create_led_source(
    N=1024, dx=5e-6, diameter=1e-3,
    divergence_angle=np.deg2rad(30.0),
    wavelength=0.625e-6,
)
```

Notice the four-tuple return: an LED is spatially *and* angularly
extended, so the function gives you the spatial amplitude envelope
*and* a list of `(angle_x, angle_y)` samples covering the
divergence cone.  The recipe is to propagate the same spatial
envelope as a series of tilted plane waves at each of the
returned angles and incoherently sum the intensities at the
output plane — exactly what `la.koehler_image` does for you in
`lumenairy.analysis.coherence`.  Use cases: Köhler illumination
in lithography simulators, partially-coherent imaging through
microscope condensers, source modelling for compact luminaires.

**Sampling convention.**  `create_led_source` returns the angle
samples on a uniform grid *over the divergence cone* — concentric
rings at $\theta = \theta_\text{div}\cdot \text{ring}/3$ for
`ring = 1, 2, 3`, with $6\,\text{ring}$ azimuthal points per ring
(1 axial + 6 + 12 + 18 = **37 samples** total).  Each
$(\theta_x, \theta_y)$ pair is given *unit* weight by the
downstream integrators (`koehler_image`,
`extended_source_image`), so the default model is a
**uniform-radiance disk in angle, not a true Lambertian
($I \propto \cos\theta$) emitter**.  If you need a genuine
Lambertian profile you must weight each returned angle by
$\cos\!\big(\sqrt{\theta_x^2 + \theta_y^2}\big)$ in your own
intensity sum — the factory does *not* fold the
$\cos\theta\,d\Omega$ Jacobian in for you.

### `create_bessel_beam` — Ideal $J_0$ profile

```python
E, x, y = la.create_bessel_beam(
    N=1024, dx=5e-6, wavelength=1.55e-6,
    cone_angle=np.deg2rad(0.5),         # 0.5 deg half cone
)
```

The closed-form $E \propto J_0(k_r r)$ with
$k_r = k \sin(\text{cone\_angle})$.  A mathematically ideal
Bessel beam has infinite extent and infinite energy — what you
get on a finite grid is the analytic profile truncated by the
grid.  In the lab a Bessel-Gauss beam is produced by passing a
Gaussian through an axicon or by illuminating an annular aperture
in the Fourier plane of a lens; use `create_annular_beam` plus a
Fourier transform to model the latter.  Use cases: extended-depth-
of-focus illumination, optical trapping geometries, the
non-diffracting reference for studying actual quasi-Bessel beams.

### `create_multi_field_sources` — Batch tilted plane waves

```python
angles = [(0.0, 0.0), (1e-3, 0.0), (0.0, 1e-3), (1e-3, 1e-3)]
sources, x, y = la.create_multi_field_sources(
    N=1024, dx=5e-6, wavelength=1.55e-6, field_angles=angles,
)
# sources is a list of (E, angle_x, angle_y)
```

Convenience batch wrapper around `create_tilted_plane_wave`.  Use
cases: field-dependent imaging analysis (PSF as a function of
field angle), distortion calibration, off-axis Strehl studies.
**Note the different return shape** from the scalar
`create_*` helpers: you get a list of `(E, angle_x, angle_y)`
triples plus the shared coordinate arrays.

---

## 6. Worked example: D4-sigma of a generated Gaussian matches 2 w_0

The **D4-sigma** (or "ISO 11146 second-moment") beam diameter is
the standard definition of beam size that works for arbitrary
beam profiles, not just Gaussians.  In one dimension,

$$
D_{4\sigma,x} = 4 \sigma_x = 4 \sqrt{\frac{\iint x^2  I(x, y)  dx dy}{\iint I(x, y)  dx dy}},
$$

with the integral taken over the *intensity* $I = |E|^2$ around
the centroid.  For a pure Gaussian of waist $w_0$ (1/e²
intensity radius), the standard deviation of the intensity profile
is $\sigma_x = w_0 / 2$, so $D_{4\sigma} = 2 w_0$ exactly.  This
is the cleanest sanity check on every Gaussian source you
generate.

```python
import numpy as np
import lumenairy as la

# ---- Generate beam ---------------------------------------------------
N   = 2048
dx  = 5e-6
w0  = 1.0e-3
wl  = 1.55e-6
sigma_field = w0 / np.sqrt(2)

E0, x, y = la.create_gaussian_beam(
    N, dx, sigma=sigma_field, wavelength=wl, normalize='power',
)
X, Y = np.meshgrid(x, y)

# ---- Compute D4-sigma -----------------------------------------------
I = np.abs(E0)**2
P = I.sum() * dx**2                          # total power, should be 1
xbar = (X * I).sum() * dx**2 / P
ybar = (Y * I).sum() * dx**2 / P
sx   = np.sqrt(((X - xbar)**2 * I).sum() * dx**2 / P)
sy   = np.sqrt(((Y - ybar)**2 * I).sum() * dx**2 / P)

D4sx, D4sy = 4*sx, 4*sy
target = 2 * w0

print(f'D4-sigma x = {D4sx*1e3:.6f} mm  (target {target*1e3:.6f} mm)')
print(f'D4-sigma y = {D4sy*1e3:.6f} mm')
print(f'Relative error x: {(D4sx - target)/target:.2e}')
# Relative error x: 7.2e-08    (limited by grid truncation of the tails)
```

On a typical grid ($L \ge 8 w_0$), the agreement is at the
$10^{-7}$ level; the residual is the truncation of the Gaussian
tails at $|x| = L/2$.  Doubling the grid extent drops the error
by another two orders of magnitude.  If your beam's $D_{4\sigma}$
exceeds $2 w_0$ by more than $10^{-3}$, the most likely cause is
that you passed the **field** standard deviation $\sigma$ when
the function expected $w_0$ (or vice versa) — see the conversion
$w_0 = \sigma \sqrt{2}$.

The same diagnostic works for HG/LG modes once you correct for
the mode's broader second moment.  The HG/LG $D_{4\sigma}$
expressions are **axis-specific**, not a single scalar
correction:

- $\mathrm{HG}_{mn}$: $D_{4\sigma,x} = 2 w_0 \sqrt{2m + 1}$ and
  $D_{4\sigma,y} = 2 w_0 \sqrt{2n + 1}$ — the two axes scale
  independently.  ($\mathrm{HG}_{11}$: $D_{4\sigma} = 2\sqrt{3}\,w_0$
  on each axis, **not** $2\sqrt{5}\,w_0$ as a $2 w_0\sqrt{2(m+n)+1}$
  scalar formula would predict.)
- $\mathrm{LG}_{p\ell}$: the radial second moment is
  $\langle r^2\rangle = (w_0^2 / 2)(2p + |\ell| + 1)$, so the
  rotationally-averaged $D_{4\sigma} = 2 w_0 \sqrt{2p + |\ell| + 1}$.
  $D_{4\sigma,x}$ and $D_{4\sigma,y}$ separately reflect both
  the radial broadening and the $\cos(\ell\theta) / \sin(\ell\theta)$
  azimuthal structure.

Use the appropriate per-axis formula when calibrating
`beam_d4sigma` against an analytical reference for non-Gaussian
modes.

---

## 7. Partial-coherence sources

Every source in Sections 1-5 produces a single, fully *coherent*
complex field — one definite phase at every pixel.  Real light is
often *partially coherent*: a multimode laser, an LED, sunlight
through a pinhole, or any source whose light wiggles with a phase
that decorrelates over a finite transverse distance.  You cannot
capture that with one complex field, because there is no single
phase — the phase is a *random* quantity with a known correlation.

LumenAiry models this the way coherence theory says you should: not
with one field but with the **mutual coherence function** (MCF)

$$
J(\mathbf{r}_1, \mathbf{r}_2)
   = \big\langle E(\mathbf{r}_1)\, E^{*}(\mathbf{r}_2) \big\rangle,
$$

the ensemble average of how the field at two points moves together.
The diagonal $J(\mathbf{r}, \mathbf{r}) = I(\mathbf{r})$ is just the
intensity; the off-diagonal tells you how *coherently* two points
share phase.  A **Schell-model** source factorises this as

$$
J(\mathbf{r}_1, \mathbf{r}_2)
   = \sqrt{I(\mathbf{r}_1)\, I(\mathbf{r}_2)}\;
     \mu(\mathbf{r}_1 - \mathbf{r}_2),
$$

an intensity envelope times a *coherence kernel* $\mu$ that depends
only on the separation.  For a Gaussian-Schell beam both are
Gaussians:
$\mu(\Delta\mathbf{r}) = \exp\!\big(-|\Delta\mathbf{r}|^2 / (2\sigma_g^2)\big)$,
with $\sigma_g$ the transverse coherence length.

**The intuition.**  Picture the beam as a bundle of independent
"speckle cells" each about $\sigma_g$ wide, each with its own random
phase, all sharing the same intensity envelope.  When
$\sigma_g \gg w_0$ the whole beam is one cell — fully coherent, an
ordinary Gaussian.  When $\sigma_g \ll dx$ every pixel is its own
cell — fully incoherent, like a frosted-glass lamp.  Real sources
live in between.

### How the factories return it

The three factories below build a partially-coherent source by
drawing an **ensemble** of random-phase realisations whose
*average* two-point correlation is exactly the Schell kernel.  Each
factory has the same return contract, governed by `return_kind`:

- `return_kind='ensemble'` (the default) returns the 4-tuple
  `(E_ensemble, dx, dy, wavelength)`, where `E_ensemble` is a
  `(n_realizations, Ny, Nx)` complex array.  You propagate each
  realisation through a *coherent* propagator and average the
  intensities; `la.propagate_ensemble(E_ensemble, dx=..., wavelength=..., propagator='asm', z=...)`
  does exactly that and returns the partial-coherence intensity
  $I(\mathbf{r}) = \langle |E_k(\mathbf{r})|^2\rangle_k$.
- `return_kind='mcf'` returns a `PartialCoherenceMCF` object (see
  below) for direct inspection of $J$ and its coherent modes.

Note this is **not** the `(E, x, y)` shape of the coherent
factories — these return a 3-D ensemble plus the grid metadata.

```python
import lumenairy as la

# Gaussian-Schell: Gaussian envelope (w0) + Gaussian coherence (sigma_g)
E_ens, dx, dy, wl = la.create_gaussian_schell_source(
    N=256, dx=5e-6, wavelength=1.55e-6,
    w0=1e-3, sigma_g=0.3e-3,      # partially coherent
    n_realizations=64, seed=0,
)

# Average intensity after 50 mm of free space:
I_partial = la.propagate_ensemble(
    E_ens, dx=dx, wavelength=wl, propagator='asm', z=0.050,
)
```

`create_gaussian_schell_source` recovers both limits cleanly: take
`sigma_g >> w0` for the coherent Gaussian, `sigma_g << dx` for the
fully incoherent disk.

`create_schell_model_source` is the same machinery with a
*user-supplied* intensity profile instead of a Gaussian envelope —
pass any non-negative `(N, N)` array as `intensity_profile` and a
scalar `coherence_length`:

```python
import numpy as np
I_profile = np.ones((256, 256))          # any non-negative (N, N) map
E_ens, dx, dy, wl = la.create_schell_model_source(
    N=256, dx=5e-6, wavelength=1.55e-6,
    intensity_profile=I_profile,
    coherence_length=0.2e-3,
    n_realizations=64, seed=0,
)
```

### `create_annular_incoherent_source` — incoherent ring

A *spatially-incoherent* ring source: the amplitude is the unit-norm
annular indicator, but each pixel carries an independent
uniform-$(-\pi, \pi)$ phase, so the source is incoherent down to the
pixel scale (the classic "finite source size for partial-coherence
integration").

```python
E_ens, dx, dy, wl = la.create_annular_incoherent_source(
    N=256, dx=5e-6, wavelength=1.55e-6,
    inner_radius=1e-3, outer_radius=2.5e-3,   # RADII, keyword-only
    n_realizations=64, seed=0,
)
```

> **API trap.**  This factory takes `inner_radius` / `outer_radius`
> (radii, keyword-only), whereas the *coherent* `create_annular_beam`
> (§5) takes `inner_diameter` / `outer_diameter` (diameters).  They
> are different functions for different physics — one is an incoherent
> ring source, the other a deterministic coherent annular field — and
> they take radii vs diameters respectively.  Mixing them up gives a
> ring twice (or half) the size you intended.

### The `PartialCoherenceMCF` (`MCF`) object

With `return_kind='mcf'`, the factories return a
`PartialCoherenceMCF` (aliased `la.MCF`) — the materialised mutual
coherence function.  Its storage adapts to grid size:

- **Dense** for small grids (`Ny*Nx <= max_full_N**2`, default
  `max_full_N=64`): the full $(N_\text{pix} \times N_\text{pix})$
  matrix `J_full`, exact and directly queryable.
- **Modal** (coherent-mode / Karhunen-Loeve decomposition) above
  that: the leading $K$ eigenmodes and eigenvalues such that
  $J(\mathbf{r}_1, \mathbf{r}_2) \approx \sum_k \lambda_k\,
  \phi_k(\mathbf{r}_1)\,\phi_k^{*}(\mathbf{r}_2)$, built by SVD of
  the ensemble (default truncation keeps 99% of the eigenvalue
  mass).  This avoids ever forming the dense $J$ for large $N$.

```python
mcf = la.create_gaussian_schell_source(
    N=64, dx=5e-6, wavelength=1.55e-6,
    w0=1e-3, sigma_g=0.3e-3, n_realizations=128,
    return_kind='mcf',
)
I = mcf.intensity()                       # (Ny, Nx) intensity diagonal
mu = mcf.coherence_at(32, 32, 40, 32)     # complex coherence factor |mu|<=1
modes, eigvals = mcf.coherent_modes()     # KL decomposition of J
```

`intensity()` returns the diagonal $I(\mathbf{r})$; `coherence_at`
returns the complex coherence factor
$\mu = J(\mathbf{r}_1, \mathbf{r}_2)/\sqrt{I_1 I_2}$ (with
$|\mu| \le 1$ by Schwarz, $|\mu|=1$ fully coherent, $|\mu|=0$ fully
incoherent); `coherent_modes()` returns the orthonormal modes and
their eigenvalues.  The `Source.gaussian_schell` and
`Source.schell_model` classmethods are thin wrappers over the two
Schell factories — note they return the same ensemble 4-tuple (or
`PartialCoherenceMCF`), **not** a `Source`, because a 3-D ensemble
deliberately breaks the 2-D-field `Source` invariant.

The full API surface (every kwarg, the modal-vs-dense thresholds,
the coherent-mode contracts) lives on [[Partial-Coherence-Sources]].

---

## Appendix A. The Source dataclass

The `lumenairy.Source` dataclass wraps a field + metadata for
chainable propagation.  `Source.propagate(...)` returns a **new
`Source`** on the (possibly resampled) output plane — *not* a
`PropagationResult`.  The top-level `la.PropagationResult` is a
separate, unified one-call result container returned by the
system-level entry points (`la.evaluate`, `propagate_through_system`)
that bundles `.field`, `.dx`, `.history`, and `.metadata`; it is a
different object from the chainable `Source`.  The **canonical API
tables** for both live in
[Function-Reference-Sources](Function-Reference-Sources#source);
this appendix only shows the ergonomic version of the worked
example above.

Because `propagate` returns a `Source`, you can chain calls — each
hop appends `->{method}` to the name for trace-ability:

```python
import lumenairy as la

src = la.Source.gaussian(
    w0=1e-3, N=2048, dx=5e-6, wavelength=1.55e-6,
    name='collimated input',
)

# Chain: 50 mm of free space, then through a thin lens to its focal plane.
focused = (
    src
    .propagate(method='asm', z=0.050)
    .propagate(method='gbd', prescription=lens_rx)
)

print(focused.name)        # 'collimated input->asm->gbd'
print(focused.shape)       # (2048, 2048)
```

A single hop appends just one method tag — e.g.
`src.propagate(method='asm', z=0.050).name` is
`'collimated input->asm'`.  The factory does the
$\sigma = w_0 / \sqrt{2}$ translation internally, so you pass the
more physical $w_0$.

## Appendix B. Sampling tables for common beams

| Beam | $w_0$ | Recommended $dx$ | Recommended $N$ |
|---|---|---|---|
| HeNe collimator (633 nm, 1 mm) | 1 mm | 5 µm | 1024 |
| Telecom diode collimator (1550 nm, 1 mm) | 1 mm | 5 µm | 1024 |
| Single-mode fiber output (1550 nm) | 5.2 µm | 0.25 µm | 1024 |
| Focused beam, NA 0.1 (1550 nm) | 4.9 µm | 0.5 µm | 2048 |
| Focused beam, NA 0.5 (1550 nm) | 0.98 µm | 0.1 µm | 4096 |
| HG mode order 10 (1 mm waist) | 1 mm | 2 µm | 4096 |

These are starting points, not law.  Always run the Nyquist
checks in Section 4 against your *specific* geometry.

## Appendix C. Building a multi-mode source

When the source is partially-coherent (a multimode laser, an LED
with a finite spatial-coherence width), you cannot represent it
with a single complex field.  If you already know the *modes* and
their power weights, the direct approach is to generate that list,
propagate each independently, and sum *intensities* at the output:

```python
import numpy as np
import lumenairy as la

# Three-mode HG basis with measured power weights:
modes = [
    (la.create_hermite_gauss(1024, 5e-6, 1e-3, 1.55e-6, m=0, n=0)[0], 0.7),
    (la.create_hermite_gauss(1024, 5e-6, 1e-3, 1.55e-6, m=1, n=0)[0], 0.2),
    (la.create_hermite_gauss(1024, 5e-6, 1e-3, 1.55e-6, m=0, n=1)[0], 0.1),
]

# Incoherently sum intensities after propagation:
I_total = 0.0
for E, weight in modes:
    E_out = la.angular_spectrum_propagate(E, z=0.1, wavelength=1.55e-6, dx=5e-6)
    I_total = I_total + weight * np.abs(E_out)**2
```

When you *don't* have an explicit modal list — you only know a
coherence length, or a generic intensity profile — reach for the
native partial-coherence *source* factories in
[§7](#7-partial-coherence-sources)
(`create_gaussian_schell_source`, `create_schell_model_source`,
`create_annular_incoherent_source`) and propagate the resulting
ensemble with `la.propagate_ensemble`, which automates exactly the
loop-and-sum-intensities pattern above.  See
[[Partial-Coherence-Sources]] for the full MCF / coherent-mode API,
and [[Function-Reference-Analysis#coherence-and-partial-coherence-imaging]]
for the post-hoc coherence-*analysis* helpers and Köhler-style
integration.

---

## See also

- [[Physics-I-Foundations]] — grids, units, sign conventions,
  energy-conservation check.
- [[Physics-III-Free-Space-Propagation]] — what to *do* with the
  fields you build here.
- [[Phase-Space-Asymptotic-Propagator]] — how LG modes power the
  modal asymptotic propagator.
- [[Function-Reference-Sources]] — full API surface for all the
  factories in this chapter.
- [[Partial-Coherence-Sources]] — the Schell-model / MCF
  subsystem (§7) in full: ensemble-vs-`mcf` contracts, the
  `PartialCoherenceMCF` storage forms, coherent-mode decomposition.
- [[Function-Reference-Backend]] — `set_fft_threads`, GPU opt-in,
  array-backend dispatch.
- [[Theory-and-Conventions]] — single-page conventions cheat-sheet.
- `lumenairy.create_gaussian_beam`,
  `lumenairy.create_tilted_plane_wave`,
  `lumenairy.create_point_source`,
  `lumenairy.create_hermite_gauss`,
  `lumenairy.create_laguerre_gauss`,
  `lumenairy.create_top_hat_beam`,
  `lumenairy.create_annular_beam`,
  `lumenairy.create_fiber_mode`,
  `lumenairy.create_led_source`,
  `lumenairy.create_bessel_beam`,
  `lumenairy.create_multi_field_sources`,
  `lumenairy.create_gaussian_schell_source`,
  `lumenairy.create_schell_model_source`,
  `lumenairy.create_annular_incoherent_source`,
  `lumenairy.PartialCoherenceMCF` / `lumenairy.MCF`,
  `lumenairy.propagate_ensemble`,
  `lumenairy.apply_aperture`,
  `lumenairy.apply_gaussian_aperture`,
  `lumenairy.Source`.
