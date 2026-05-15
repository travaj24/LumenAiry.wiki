# Physics VIII — Diffractive Optical Elements

> Series chapter 8 of LumenAiry's physics textbook.
> Companion chapters: [[Physics-II-Sources]] (or the
> nearest equivalent — diffraction integrals and apertures),
> [[Physics-IX-Polarization-and-Vector]], [[Theory-and-Conventions]].
>
> **This chapter supersedes the standalone [[Diffractive-Optical-Elements]]
> page.**  Material from that page (in particular the
> "single multiply captures every order correctly" argument and the
> silent-drop pitfall warning) is reproduced here verbatim where it
> appears, so the standalone page can be retired or redirected.

A *refractive* lens manipulates light by adding a slowly varying
optical path along the propagation direction: a chunk of glass
that is thicker in the middle than at the edges retards the central
rays and bends a plane wave into a sphere.  A *diffractive* element
manipulates light by adding a wrapped (mod $2\pi$) phase across a
plane; what would have been a sphere ten optical paths deep becomes
a sawtooth one optical path deep, and the missing $9\lambda$ are
recovered by *diffraction* into a chosen order.

That bookkeeping trade — thickness for diffraction efficiency, and a
quadratic phase for a Fresnel ring pattern — is the entire content
of diffractive optics.  The math is Fourier.  The implementation in
LumenAiry is a single complex multiply.  And the most common bug
when running a prescription that contains a diffractive surface is
forgetting to do that multiply at all; we devote the last section to
that pitfall.

---

## 1. The thin-grating approximation and scalar efficiency

A **thin diffractive optical element** (DOE) is a physical surface
thin enough that we can model it as a discontinuous jump in optical
phase: light incident with complex amplitude
$E_\mathrm{before}(x, y; z=0^-)$ leaves with amplitude

$$
E_\mathrm{after}(x, y; z = 0^+) = T(x, y)  E_\mathrm{before}(x, y; z = 0^-),
\qquad T(x, y) = e^{i \phi(x, y)}.
$$

The thin-element approximation (TEA) drops three things in exchange
for that simple multiply: the finite thickness of the element, the
in-medium propagation between its front and back surfaces, and any
polarization dependence of the local groove geometry.  For a DOE
whose feature pitch is large compared to the wavelength and whose
ridges are at most a few microns tall, the dropped corrections are
small.  The TEA breaks down in three places, all of which we
revisit in §6:

- when the period $\Lambda$ approaches $\lambda$ (sub-wavelength
  metasurfaces);
- when the etched depth times the index contrast is large compared
  to the wavelength (deep gratings, where in-element propagation
  matters);
- when the polarization-dependent reflection at the ridge sidewalls
  is large (high-index-contrast structures).

Inside the TEA, the diffraction physics reduces to **Fourier-series
decomposition** of the transmission function.

### Fourier coefficients are the diffraction orders

Consider a periodic phase profile of period $\Lambda$ in one
dimension:

$$
T(x) = e^{i \phi(x)},\quad \phi(x + \Lambda) = \phi(x).
$$

Because $T(x)$ is periodic, it admits a Fourier-series expansion

$$
T(x) = \sum_{m = -\infty}^{\infty} c_m  e^{i   (2\pi m / \Lambda)  x},
\qquad c_m = \frac{1}{\Lambda} \int_0^{\Lambda} T(x)  e^{-i (2\pi m/\Lambda) x}  dx.
$$

When the incident field is a plane wave $E_\mathrm{before} = e^{i k_0 x_0}$
(suppressing the on-axis $z$-phase) and the DOE adds the periodic
phase $\phi(x)$, the field immediately after is the sum

$$
E_\mathrm{after}(x) = \sum_m c_m   e^{i (k_0 + 2\pi m/\Lambda) x}.
$$

Each term is a plane wave with transverse wavenumber shifted by
$2\pi m / \Lambda$ — exactly the **grating equation**

$$
\sin\theta_m = \sin\theta_0 + m \lambda / \Lambda,
$$

with complex amplitude $c_m$.  The amplitude $|c_m|$ tells you what
fraction of the incident power lands in order $m$; the phase
$\arg(c_m)$ tells you the wavefront phase of that order at the
DOE plane.

In two dimensions the generalisation is direct.  For a doubly
periodic phase $\phi(x, y)$ with periods $\Lambda_x, \Lambda_y$,

$$
T(x, y) = \sum_{m, n} c_{mn}  \exp \Big[i 2\pi\big(m x/\Lambda_x + n y/\Lambda_y\big)\Big],
$$

and each $(m, n)$ index labels a diffraction order with its own
amplitude and direction.

### Energy conservation

Because $|T|^2 = 1$ everywhere (the DOE is purely a phase element,
no absorption or reflection in the TEA), Parseval's theorem gives

$$
\sum_{m, n} |c_{mn}|^2 = \frac{1}{\Lambda_x \Lambda_y}
  \int_0^{\Lambda_x}  \int_0^{\Lambda_y} |T(x, y)|^2  dx  dy = 1.
$$

Every photon entering the DOE leaves it; the distribution across
orders is constrained only by this sum rule.  Designing a DOE is
the art of shaping $\phi(x, y)$ so that the desired orders get most
of the power.

### Why a single multiply captures every order correctly

When you do, in code,

```python
E_after = E_before * np.exp(1j * phi)
```

every order is automatically present in `E_after` with the right
relative weight and phase — that is just what Fourier decomposition
means.  No per-order ray launch, no separate phase-ramp injection,
no order-by-order bookkeeping.  The thin-DOE multiplication is the
exact mathematical model, modulo finite-precision arithmetic.

This is **fundamentally different** from a ray-tracer-based OPD
computation through a diffractive surface, where the chief ray
would have to be bent into a specific order and all the off-chief
rays would need their own grating phase added.  LumenAiry sidesteps
that whole branch by working in the wave domain at the DOE.

### Numerical recipe: 1-D binary phase grating

For a binary phase grating with ridge phase $\phi_r$, groove phase
$\phi_g$, and duty cycle $f$ (fraction of the period occupied by
the ridge), the integrals close in form:

$$
c_0 = f  e^{i \phi_r} + (1 - f)  e^{i \phi_g},\qquad
c_{m \ne 0} = \frac{(e^{i\phi_r} - e^{i\phi_g}) (e^{-i 2\pi m f} - 1)}{-i 2\pi m}.
$$

The transmitted efficiency in order $m$ is $\eta_m = |c_m|^2$, and
$\sum_m \eta_m = 1$ exactly.  In LumenAiry this is exposed as

```python
import lumenairy as la

orders, R, T = la.thin_grating_efficiency_1d(
    period=2e-6,             # 2 um pitch
    n_ridge=1.50, n_groove=1.00,
    n_substrate=1.50, n_superstrate=1.00,
    depth=1.31e-6 / (2*(1.50 - 1.00)),   # half-wave ridge
    duty_cycle=0.5,
    wavelength=1.31e-6,
    n_orders=11)
```

`thin_grating_efficiency_1d` (renamed in v4.4 from `rcwa_1d` —
see §6 for why) returns the propagating-order efficiencies and a
zero reflection vector under the TEA.  To scan a single order over
wavelength,

```python
wls = np.linspace(1.26e-6, 1.36e-6, 21)
eta_plus1 = la.grating_efficiency_vs_wavelength(
    period=2e-6, n_ridge=1.50, n_groove=1.00,
    n_substrate=1.50, n_superstrate=1.00,
    depth=1.31e-6, duty_cycle=0.5,
    wavelengths=wls, order=1)
```

The result is the per-wavelength efficiency of the $+1$ order, used
in dispersion-budget calculations and broadband-detector models.

---

## 2. Fresnel zone plates: binary amplitude and binary phase

The simplest diffractive lens is the **Fresnel zone plate** (FZP), a
plane mask of concentric rings whose radii are chosen so that
adjacent zones contribute alternately constructive and destructive
phase at a chosen focal point.  Zone $n$ has its outer radius
defined by the half-wave-OPD condition

$$
r_n^2 + f^2 = (f + n\lambda/2)^2 \implies r_n = \sqrt{n \lambda f + (n\lambda/2)^2}.
$$

In the paraxial limit $n\lambda \ll f$, this reduces to the
textbook

$$
\boxed{\; r_n = \sqrt{n \lambda f}\;}
$$

i.e. the zone areas $\pi(r_n^2 - r_{n-1}^2) = \pi\lambda f$ are
equal.

### Binary amplitude FZP

The classical FZP **blocks** every other zone:

$$
T_\mathrm{amp}(x, y) = \begin{cases} 1, & \lfloor r^2/(\lambda f)\rfloor \text{ even}, \\
0, & \text{otherwise}. \end{cases}
$$

This is the squared, periodic-in-$r^2$ version of a binary
amplitude grating.  Fourier-decomposing in $r^2$ — see Goodman §7.4
for the derivation — gives a first-order focal-spot efficiency of
$1/\pi^2 \approx 10\%$.  The rest of the light goes to higher
orders, the $-1$ order (a diverging beam from a virtual focus at
$-f$), and the zeroth order (an undeflected DC component carrying
25% of the input).

### Binary phase FZP (Rayleigh–Wood)

If, instead of blocking the alternate zones, you etch them to a
**half-wave** retardance, the transmission becomes

$$
T_\mathrm{phase}(x, y) = \begin{cases} +1, & \lfloor r^2/(\lambda f)\rfloor \text{ even}, \\
e^{i\pi} = -1, & \text{otherwise}. \end{cases}
$$

The amplitude blocks are replaced by $\pi$ phase flips, so every
zone now contributes to the focus instead of half of them.  The
Fourier coefficient quadruples in magnitude, the efficiency
quadruples: $4/\pi^2 \approx 40\%$.  This is a Rayleigh–Wood
phase-FZP, the first practical diffractive lens, and the lower
bound on phase-DOE efficiency.

The factor-of-four gain comes from removing the absorbing blocks.
It is the fundamental reason every modern DOE is a phase element.

### Code

```python
import lumenairy as la

# Binary amplitude FZP — Soret zone plate
T_amp = la.create_fresnel_zone_plate(
    N=512, dx_m=2e-6,
    focal_length_m=50e-3,
    wavelength_m=1.31e-6,
    binary=True,            # alternating zones blocked
    n_zones=None,           # extend to grid edge
)

# Binary phase FZP — Rayleigh-Wood
T_phase = la.create_fresnel_zone_plate(
    N=512, dx_m=2e-6,
    focal_length_m=50e-3,
    wavelength_m=1.31e-6,
    binary=False,           # alternating zones phase-flipped
    n_zones=64,             # finite outer aperture
)
```

`n_zones` truncates the zone plate to a finite outer radius
$r_\mathrm{max} = \sqrt{n_\mathrm{zones} \lambda f}$.  Leaving it
`None` extends the zones to the grid edge — convenient for
diagnostics but rarely a real lens.

### Sampling

The width of zone $n$ is
$\Delta r_n = r_n - r_{n-1} \approx \sqrt{\lambda f / n}/2$,
shrinking as $1/\sqrt{n}$ at the rim.  Sampling Nyquist demands
roughly two pixels per zone width at the outermost zone you care
about; this drives the grid pitch when you simulate a large-NA FZP.
For a 1 mm-radius FZP at $\lambda = 1.31 \mu$m, $f = 50 $mm,
the outermost zone width is about 32 µm — comfortable for a
$dx = 2 \mu$m grid.  Push the same lens to $f = 5 $mm and the
outer zones are 3 µm wide — pixel-limited.

---

## 3. Kinoforms and continuous diffractive lenses

Two phase levels recover 40% efficiency.  More phase levels recover
more.  The **kinoform** (Lesem, Hirsch, & Jordan, 1969) is the
multi-level generalisation of the binary phase FZP: instead of two
phases $\{0, \pi\}$, the lens wraps the continuous lens phase

$$
\phi_\mathrm{lens}(x, y) = -\frac{k}{2f}(x^2 + y^2)
$$

modulo $2\pi$ and quantises the result to $n_\mathrm{levels}$
evenly spaced steps in $[0, 2\pi)$:

$$
\phi_q(x, y) = \left\lfloor \frac{\mathrm{mod}_{2\pi}\big[\phi_\mathrm{lens}(x, y)\big]}{2\pi/n_\mathrm{levels}} \right\rfloor \cdot \frac{2\pi}{n_\mathrm{levels}}.
$$

The first-diffraction-order efficiency of this quantised lens is

$$
\boxed{\;\eta_1 = \mathrm{sinc}^2 \left(\frac{1}{n_\mathrm{levels}}\right),\;}
$$

where $\mathrm{sinc}(x) = \sin(\pi x)/(\pi x)$ is the normalised
sinc.  The derivation is straightforward — Goodman §6.1 walks
through the staircase Fourier sum — and gives the table that
DOE designers carry in their heads:

| $n_\mathrm{levels}$ | $\eta_1$ | Common name |
|---|---|---|
| 2 | $4/\pi^2 \approx 40.5\%$ | Binary-phase FZP |
| 4 | $\approx 81.1\%$ | Two-mask grayscale |
| 8 | $\approx 95.0\%$ | Standard etched DOE |
| 16 | $\approx 98.7\%$ | High-fidelity DOE |
| 32 | $\approx 99.7\%$ | Photolith-limited |
| $\to\infty$ | 100% | Continuous-phase lens |

The continuous-phase limit is a **diffractive lens** that focuses
all of its light into the first order:

```python
T_continuous = la.create_diffractive_lens(
    N=512, dx_m=2e-6,
    focal_length_m=50e-3,
    wavelength_m=1.31e-6)
```

Mathematically `create_diffractive_lens` produces the same phase
function as `apply_thin_lens` — wrapped modulo $2\pi$ — and is the
ideal-DOE reference all the quantised cases are compared against.
The quantised version, at user-selectable level count, is

```python
T_kinoform = la.create_kinoform(
    N=512, dx_m=2e-6,
    focal_length_m=50e-3,
    wavelength_m=1.31e-6,
    n_levels=8)
```

The other $1 - \eta_1$ of the power ends up in higher diffraction
orders (zero-order, $\pm 2$, ...).  In an imaging system these
become **ghost foci** at $f/m$ for integer $m$; in a beam-shaping
system they become **side spots** in the far field.  Both are
visible at the few-percent level for $n_\mathrm{levels} = 8$ and
sit below most stray-light budgets at $n_\mathrm{levels} = 16$.

### Choosing between FZP, kinoform, and continuous lens

In a simulation the choice is purely cost vs fidelity:

- **`create_diffractive_lens`** — pedagogy and reference.  Use for
  tutorial diagrams, validation, "ideal" branches of comparative
  experiments.  Indistinguishable from `apply_thin_lens` in
  steady-state focal performance.
- **`create_kinoform(n_levels=8 | 16)`** — the realistic etched DOE.
  Use when you actually plan to fabricate the part; choose
  `n_levels` to match the planned mask count of your
  photolithography (2-mask = 4 levels, 3-mask = 8, 4-mask = 16).
- **`create_fresnel_zone_plate(binary=False)`** — single-mask
  fabrication, X-ray imaging, harmonic-rich beam-shaping where the
  $\pm 1$ symmetry is wanted.  At $\eta_1 \approx 40\%$ it is the
  baseline a kinoform should be 2x better than.
- **`create_fresnel_zone_plate(binary=True)`** — the Soret zone
  plate, a teaching aid more than a practical lens.

A useful empirical cross-check is the **peak-to-edge intensity
ratio** at the focal plane.  Comparing the trio on identical
4 mm-aperture inputs at $\lambda = 1.31 \mu$m, $f = 50 $mm:

| Element | Peak-to-edge |
|---|---|
| `create_diffractive_lens` | $\sim 5\times 10^8$ |
| `create_kinoform(n_levels=16)` | $\sim 3\times 10^8$ |
| `create_kinoform(n_levels=8)` | $\sim 7\times 10^5$ |
| `create_kinoform(n_levels=4)` | $\sim 1\times 10^5$ |
| `create_kinoform(n_levels=2)` | $\sim 7\times 10^3$ |
| `create_fresnel_zone_plate(binary=False)` | $\sim 7\times 10^3$ |
| `create_fresnel_zone_plate(binary=True)` | $\sim 3\times 10^3$ |

(The `n_levels = 2` kinoform and the binary-phase FZP agree to
numerical precision — they *are* the same element, parameterised
two different ways.)

---

## 4. Dammann gratings and beam splitters

The DOEs in §2 and §3 are *focusing* elements: they steer all the
input power into a single point.  A **beam splitter** DOE is the
opposite — it steers the input into a *uniform array* of equal-power
spots.

The defining property is **equal amplitude across target orders**:
inside a chosen $N \times M$ rectangle of order indices,
$|c_{mn}|$ should be a constant; outside it, $|c_{mn}|$ should be
small.  Writing the design problem this way

$$
\text{minimise} \quad \sigma_{|c|}\big(\{c_{mn} : (m, n) \in \text{target}\}\big),
$$

is a constrained Fourier-coefficient problem: find a unit-modulus
$T(x, y)$ whose Fourier coefficients have prescribed magnitudes on
the target set.  Two issues make this non-trivial:

1. The constraint set is not linear (modulus constraint on $T$),
   and
2. The Fourier coefficients of a quantised-phase $T$ are not free
   parameters; they are coupled by the modulus and the discretisation.

The **iterative Fourier transform algorithm** (IFTA), introduced by
Dammann and Görtler (1971), iteratively projects onto each
constraint:

1. Start from a random unit-modulus near-field $T^{(0)}$.
2. Forward FFT to the far field, replace the magnitudes of the
   *target orders* with the desired constant value, keep the
   *phases* as the FFT produced.
3. Inverse FFT back to the near field, replace the magnitude with
   unity (and optionally quantise the phase).
4. Repeat.

In practice the magnitude constraint in step 2 is softened
("error reduction" → "hybrid input–output"), and the phase
quantisation in step 3 is tightened over the iterations
(simulated-annealing schedule) so the algorithm explores the
solution manifold before locking into a discrete level set.

`makedammann2d` implements that recipe in LumenAiry:

```python
import lumenairy as la
import numpy as np

# 5x5 uniform spot array at 1.31 um, 8 phase levels
nf, ff, (cell_dx, cell_dy) = la.makedammann2d(
    periodx=80, periody=80,         # 80 um period each axis
    waveln=1.31,                    # in microns
    wavsamp=0.5,                    # 0.5-wavelength sampling
    phaselevels=8,                  # final quantization
    phasesteps=4,                   # annealing schedule
    diforders=np.ones((5, 5)),      # 5x5 uniform array
    itr=3000,
    seed=42,
    plot=False)

phase_cell = np.angle(nf)           # phase in radians
```

The return tuple is `(nf, ff, (cell_dx, cell_dy))`: the complex
near-field (your DOE — `nf` for short throughout this chapter), the
complex far field at convergence (your spot pattern, `ff`), and the
physical pixel pitch of the near-field array.  `np.angle(nf)` is the
real-valued phase cell — feed that to `create_periodic_phase_mask`
to render onto a simulation grid.

### When to use Dammann vs a simple binary grating

A binary grating ($f = 0.5$, $\phi_r - \phi_g = \pi$) splits a beam
into the $\pm 1$ orders with $\sim 40\%$ each and a small $\pm 3, \pm 5$ tail.  Two orders, one symmetry: that is all you get from a
two-phase profile.

A Dammann grating with $N$ phase transitions per period can
populate up to $N + 1$ orders with controlled amplitudes.  You pay
for that flexibility in two currencies:

- **Design time** — IFTA is iterative, runs for $\sim 10^3$ steps,
  and produces a numerical (not closed-form) phase profile.
- **Phase quantisation** — at 8 levels, IFTA reaches a few-percent
  uniformity across the orders; at 16 levels, sub-percent.

Use a binary grating for prototypes, two-spot demonstrations, and
anywhere a closed-form efficiency matters.  Use Dammann for the
production beam splitter that has to feed an $N \times M$ array of
detectors.  Use a kinoform-style continuous phase if you need
**directed** spots (non-uniform amplitude across orders).

### Worked example: 5×5 uniform beam splitter

Design and verify a 5×5 spot array at $\lambda = 1.31 \mu$m,
period $\Lambda = 80 \mu$m.  The target order set is the 5×5
square centred on the origin; the design grid is automatically
sized to $\Lambda / (0.5 \lambda) = 122$ samples per period.

```python
import lumenairy as la
import numpy as np

# --- Design ---
nf, ff, (cell_dx, _) = la.makedammann2d(
    periodx=80, periody=80, waveln=1.31, wavsamp=0.5,
    phaselevels=8, phasesteps=4,
    diforders=np.ones((5, 5)),
    itr=3000, seed=42, plot=False)

# Pull design metrics from the far-field
diffrac = np.abs(ff) ** 2
# Identify the 5x5 target orders -- centred on the array
n = diffrac.shape[0]
sl = slice(n//2 - 2, n//2 + 3)
target = diffrac[sl, sl]

efficiency = target.sum() / diffrac.sum()
uniformity = target.min() / target.max()
print(f"Efficiency into 5x5 orders: {efficiency:.3f}")
print(f"Uniformity: {uniformity:.3f}")

# --- Simulate on a real grid ---
N, dx = 1024, 0.3e-6     # 1024 x 1024 grid at 0.3 um pitch
phase_cell = np.angle(nf)
T = la.create_periodic_phase_mask(N, dx, phase_cell, cell_dx)

E0 = np.ones((N, N), dtype=complex)
E_after = E0 * T

# Far-field via Fraunhofer
E_far, dx_far, _ = la.fraunhofer_propagate(E_after, z=1.0, wavelength=1.31e-6, dx=dx)
I_far = np.abs(E_far) ** 2
```

A converged design at these parameters returns efficiency $\sim 0.83$
into the 5×5 (i.e. ~83% of the light into the target orders) and
uniformity $\sim 0.96$ (peak-to-trough ratio across the 25 spots
better than $\pm 2\%$).  The losses go into the $\pm 3$ and higher
sidebands and into the residual zero order.

### IFTA optimises magnitudes, not phases

A subtle point.  `makedammann2d` constrains $|c_{mn}|$ on the
target set and lets the phases $\arg(c_{mn})$ float.  This is what
you want for an intensity beam splitter feeding $N \times M$
incoherent detectors.

It is **not** what you want for a coherent combiner or an
interferometer that needs prescribed inter-order phase relationships.
For those, you need a different objective — usually a
gradient-descent on the complex error in the far field — and a
correspondingly different solver.  `makedammann2d` is out of scope.

### Phase quantisation as a *design* parameter

`phaselevels=8` returns a phase profile with eight discrete levels
$\{0, \pi/4, \pi/2, \ldots, 7\pi/4\}$.  Increasing the level count
tightens the design's amplitude uniformity at fixed iteration
budget; it does *not* change simulation correctness.  The
simulation faithfully renders whatever pattern the design produced,
and the orders come out as the Fourier coefficients of that
quantised phase.

---

## 5. Microlens arrays and periodic phase masks

A **microlens array** (MLA) tiles a quadratic lens phase across a
plane.  Each lenslet of pitch $p$ and focal length $f$ contributes,
in its own unit cell,

$$
\phi_\mathrm{lenslet}(x, y) = -\frac{k}{2f}\big[(x - x_c)^2 + (y - y_c)^2\big],
$$

where $(x_c, y_c)$ is the lenslet centre.  Stitching $N \times N$
of them on a square grid gives an aperture-filling phase mask that
produces an $N \times N$ array of focal spots — the basis of
Hartmann–Shack wavefront sensors, light-field imaging, and CCD
microlens stacks.

`create_microlens_array` builds the phase profile directly,
without falling back to a per-lenslet loop:

```python
T_mla = la.create_microlens_array(
    N=1024, dx=1e-6,
    n_lenslets=16, pitch=64e-6,
    focal_length=2e-3, wavelength=1.31e-6)
```

Underneath, each grid point is snapped to its nearest lenslet
centre via integer indexing — the lenslets tile perfectly, every
pixel belongs to exactly one cell — and the local quadratic phase
is computed in closed form.  Cost is $O(N^2)$ (a few meshgrid
operations), not $O(N^2 \cdot n_\mathrm{lenslets}^2)$.

### Period-aware sampling

Two sampling constraints determine whether the MLA simulation is
faithful:

| Constraint | Requirement |
|---|---|
| **Lenslet aperture resolution** | $\mathrm{pitch}/dx \gtrsim 16$ (≥ 16 pixels per lenslet face) so the quadratic curvature is well-sampled and the focal spot is resolved. |
| **Diffraction-pattern Nyquist** | The DOE generates plane-wave components up to $k_\perp = \pi / dx$; the lenslet focal NA must be below that. |

The 16 px/pitch rule is a conservative envelope.  The strict
slope-Nyquist bound comes from $|\partial \phi / \partial x| \cdot dx
< \pi$ at the lenslet edge, which for a quadratic phase
$\phi = -k r^2 / (2f)$ evaluated at $r = \mathrm{pitch}/2$ gives
$dx < \lambda f / \mathrm{pitch}$.  For 64 µm pitch, $\lambda = 1.31$
µm, $f = 2$ mm: $dx < 41$ µm — much looser than 16 px/pitch.
The 16 px/pitch rule additionally guarantees the *spot* is
spatially resolved at the focal plane, which the slope-Nyquist
bound alone does not.

A 64 µm pitch at $dx = 1 \mu$m gives 64 pixels per lenslet — fine.
A 4 µm pitch at the same $dx$ gives four — useless.

### `create_periodic_phase_mask`: the workhorse

For a user-supplied phase cell of arbitrary periodicity,
`create_periodic_phase_mask` does the tile-and-resample.  It
nearest-neighbour resamples the cell's native pitch onto the
simulation grid and tiles periodically:

```python
# Tile an externally designed phase cell onto a 1024 x 1024 grid
T = la.create_periodic_phase_mask(
    N=1024,
    dx=0.3e-6,                # simulation pitch
    phase_cell=phi_cell,      # phase in radians, NxN
    cell_pixel_size=0.65e-6)  # native cell pitch
```

The function centres the cell on $(x = 0, y = 0)$.  If your design
intent is for the DOE to be laterally offset (aligned to a specific
emitter, or to a Zemax aperture centre), pre-shift the input field
with a linear-phase ramp or roll the cell before passing it.

When the simulation pitch is *larger* than the cell pitch, the
nearest-neighbour resampling silently aliases — a sub-pixel feature
on the design grid becomes a noise pattern on the sim grid.  For
finely structured cells, pre-average the complex transmission
$e^{i\phi}$ over each sim pixel before tiling.

---

## 6. Limits of scalar theory: when to escalate to RCWA

The thin-element approximation is exact for a zero-thickness phase
element with paraxial incidence.  It is approximate everywhere else.
Three regimes where the approximation visibly breaks down:

### 1. Period approaches wavelength

When $\Lambda \sim \lambda$ the propagating-order set shrinks (the
grating equation $\sin\theta_m = m\lambda/\Lambda$ kicks orders into
the evanescent zone), and the remaining orders carry the full
power.  The *set* of propagating orders is purely geometric — the
TEA recovers it exactly — but the *distribution of power among them*
depends on the in-grating wave equation: how each polarisation
couples to the ridge sidewalls, and how the modes inside the grating
re-radiate.  The TEA's polarisation-blind formulas miss this.
Designs in this regime (extreme-angle beam splitters, polarising
gratings) need rigorous coupled-wave analysis (RCWA).

### 2. High index contrast

A glass-to-air step is $\Delta n = 0.5$.  A semiconductor (Si, GaAs)
to air step is $\Delta n \approx 2.4$.  At high $\Delta n$ the
ridge sidewalls form a strong dielectric waveguide and the
near-field couples into modes that are not captured by a plane-wave
Fourier expansion.  The TEA undercounts these mode-coupled losses
by tens of percent at $\Delta n = 2$.  For meta-surfaces — which
are by construction high-contrast — the TEA is a sanity check, not
a design tool.

### 3. Deep gratings

A grating ridge taller than $\sim \lambda/\Delta n$ supports
multiple guided modes within itself and propagates them through
the ridge thickness before they re-radiate on the back side.  The
TEA replaces this entire internal propagation with a single phase
multiply at $z = 0^+$ — losing the in-ridge modal structure and
any interference between the modes.  Deep gratings used in
polarisers, retroreflectors, and X-ray optics need full RCWA.

### Why LumenAiry's "RCWA" is scalar — and was renamed

`thin_grating_efficiency_1d` (previously `rcwa_1d`) is an
*analytical scalar* thin-phase-grating formula, not the full
Rigorous Coupled-Wave Analysis algorithm.  It is correct and
energy-conserving for low-contrast gratings and grating periods
much larger than the wavelength, where the scalar approximation
holds.  For high-contrast ($n_\mathrm{ridge}/n_\mathrm{groove} \gtrsim 1.3$)
or sub-wavelength gratings, where polarisation and angle-of-incidence
effects are significant, the results are **approximate**.

The Fourier-space eigendecomposition required for a real RCWA
calculation — eigenmodes inside the grating, S-matrix interface
matching at the entrance and exit faces — is not yet implemented.
Reflection is assumed zero (valid for a lossless thin phase
grating), accurate in the scalar regime but wrong for the deep /
high-contrast regimes above.

The rename to `thin_grating_efficiency_1d` in v4.4 was a deliberate
**naming honesty** correction.  The previous name promised a
capability the function did not have; users picking it up from
autocomplete were likely to assume "RCWA" implied vector physics.
The new name advertises exactly what the function is: an analytical
scalar thin-grating formula.  Existing code that calls `rcwa_1d` is
still supported through a deprecation alias.

### When to escalate

If your DOE has any of:

- $\Lambda < 3\lambda$
- ridge depth $> \lambda$
- $\Delta n > 1$
- angle-of-incidence > 30°

the scalar TEA's predictions can be off by tens of percent and the
order distribution can shift qualitatively (orders that the TEA
fills can be empty in reality, and vice versa).  Validate against a
rigorous tool: open-source candidates include `grcwa`, `S4`,
`EMpy`'s RCWA module, and the commercial `RSoft DiffractMOD`.  For
deeply photonic structures (waveguide-coupled metasurfaces) move up
to FDTD: `meep`, `Lumerical FDTD`, `Tidy3D`.  LumenAiry will accept
the resulting diffraction-efficiency tables as inputs to a
non-uniform Dammann-style design pipeline; it does not do the
electromagnetic part.

---

## 7. DOE-aware propagation: the silent-drop pitfall

LumenAiry handles diffractive elements (DOEs, phase gratings,
metasurfaces) through **wave-domain multiplication by a complex
transmission function** — never through the ray tracer.  This
section documents the workflow pattern your simulation should
follow, and a silent-drop pitfall to avoid.

A thin DOE is modelled by:

```python
import lumenairy as la

# Build the complex transmission function exp(i*phi)
doe_mask = la.create_periodic_phase_mask(N, dx, phase_unit_cell, cell_pitch)

# Apply at the DOE plane
E = E * doe_mask
```

That single multiplication delivers every diffraction order with
the correct amplitude and phase, by Fourier decomposition of
$e^{i\phi}$ — no approximation, no per-order bookkeeping needed,
as derived in §1.

**Important:** if your prescription dict has a `Diffractive`
element in it, **do not pass it directly through** `apply_real_lens`,
`apply_real_lens_traced`, or `apply_real_lens_maslov` — they treat
unknown surface types as flat air-to-air and the diffraction phase
is silently dropped.  See the [Workflow](#workflow) subsection
below for the correct split-and-inject pattern.

### Workflow

Diffractive surfaces in a `.zmx` file are loaded as `Diffractive`
elements with no phase data.  Your simulation needs to:

1. **Detect** the `Diffractive` element in the prescription.
2. **Split** the propagation chain at the DOE position.
3. Run `apply_real_lens` (or `_traced`) on the **refractive-only**
   sub-prescription up to the DOE.
4. **Multiply** the field by the DOE's complex transmission at the
   DOE plane.
5. Run `apply_real_lens` on the refractive-only sub-prescription
   after the DOE.

A minimal example for a two-lens-plus-DOE forward path:

```python
import numpy as np
import lumenairy as la

# --- Load and split the prescription -----------------------------------
rx = la.load_zemax_zmx('my_system.zmx')

# Diffractive surfaces are loaded as 'Diffractive' elements with
# no phase data attached -- LumenAiry's .zmx loader does not
# parse Zemax's phase-polynomial PARM lines on DOE surfaces.
# Supply the phase profile yourself below.
#
# Find the index of the Diffractive element
doe_idx = next(i for i, e in enumerate(rx['elements'])
               if 'Diffractive' in (e.get('comment') or ''))

# Schema reminder: LumenAiry prescription dicts use
# `len(thicknesses) == len(elements) - 1` (each thickness sits
# between adjacent elements).  The split below preserves that
# invariant for both halves by dropping the gap immediately
# adjacent to the DOE; the wave-domain DOE event you apply
# below carries that gap's propagation inline.
rx_pre = {**rx, 'elements': rx['elements'][:doe_idx],
          'thicknesses': rx['thicknesses'][:doe_idx - 1]}
rx_post = {**rx, 'elements': rx['elements'][doe_idx + 1:],
           'thicknesses': rx['thicknesses'][doe_idx + 1:]}

# --- DOE phase profile -------------------------------------------------
# Either load a designed pattern from disk:
#   nf = la.load_phase_file('dammann_12x12.dat')
# Or generate one (Dammann-style uniform beam splitter):
nf, ff, (cell_dx, _) = la.makedammann2d(
    diforders=np.ones((12, 12)),
    periodx=71.51, periody=71.51, waveln=1.31,
    phaselevels=8, itr=3000, seed=42, plot=False)

# --- Forward propagation through the DOE event -------------------------
E = E_in
E = la.apply_real_lens(E, prescription=rx_pre, wavelength=wl, dx=dx)

# Wave-domain DOE: complex transmission, then per-pixel multiply
doe_mask = la.create_periodic_phase_mask(N, dx, np.angle(nf), cell_dx)
E = E * doe_mask                          # all orders applied at once

E = la.apply_real_lens(E, prescription=rx_post, wavelength=wl, dx=dx)
```

This is the pattern `tx_design_study_sim.py` follows internally for
the TX-design experiments documented in
[[Validation-and-Accuracy]].

### The silent-drop pitfall

If you instead pass the **full prescription** (including the
`Diffractive` element) to `apply_real_lens`:

```python
# WRONG — the DOE phase is silently dropped
E_out = la.apply_real_lens(E_in, rx_full, wavelength=wl, dx=dx)
```

…the function processes every element uniformly.  At the
`Diffractive` surface it sees `glass_before == glass_after == 'air'`,
computes $(n_2 - n_1)\cdot\mathrm{sag} = 0$, and applies **zero
phase**.  The ray-trace path of `apply_real_lens_traced` and
`apply_real_lens_maslov` does the same: the ray tracer accumulates
only geometric path length, with no grating phase.

**Symptom:** the call returns a finite, plausible-looking field,
but **the diffraction orders are gone**.  Power that should have
been split into the $m$-th order all stays in the zeroth-order
chief ray.  This is a quiet correctness failure, easy to miss in
the output.

The split-and-inject pattern above is the only correct workflow.

### Sign and centring conventions

- **Sign.**  Under the $e^{-i\omega t}$ time convention (see
  [[Theory-and-Conventions]]), LumenAiry's transmissive phase masks
  apply $T(\mathbf{r}) = e^{i\phi(\mathbf{r})}$ — the sign of $\phi$
  is whatever the design says, no implicit flip.  A converging lens
  has $\phi_\mathrm{lens}(r) = -k r^2 / (2f)$ (negative for positive
  $f$); a diverging lens has $\phi_\mathrm{lens}(r) = +k r^2 / (2f)$.
  Make sure your imported phase profile already carries the right
  sign — `create_periodic_phase_mask` does not negate it.
- **Centring.**  `create_periodic_phase_mask` centres the unit cell
  at the simulation grid origin $(x = 0, y = 0)$.  If the DOE
  should be laterally offset, pre-shift the input field with a
  linear-phase ramp or roll the cell.
- **Absolute phase.**  Shifting the DOE by $\Delta x$ multiplies
  the $m$-th order's coefficient by $e^{i 2\pi m \Delta x/\Lambda}$.
  For multi-emitter coherent systems, keep the centring consistent
  — every emitter must see the same DOE position.

### The pure-raytrace path: `apply_doe_phase_traced`

For purely geometric analyses (lens-design optimization, distortion
mapping, edge-frame chief-ray studies) where amplitude and
wave-domain phase are not needed, LumenAiry provides a thin-grating
direction-shift primitive:
[`apply_doe_phase_traced`](Function-Reference-Raytrace#apply_doe_phase_traced).
This *does* bend rays into diffraction orders — but only at the
bundle level, by adding $m\lambda / \Lambda$ to each ray's
transverse direction cosine:

```python
# Trace pre-grating optics
res_pre = la.trace(rays, surfaces[:DOE_IDX + 1], lam,
                   output_filter='last')

# Bend the bundle into one or more orders
split = la.apply_doe_phase_traced(res_pre.image_rays,
                                  order_x=mx_arr, order_y=my_arr,
                                  period_x=PERIOD,
                                  wavelength=lam)

# Continue tracing through post-grating optics
res_post = la.trace(split, surfaces[DOE_IDX + 1:], lam,
                    output_filter='last')
```

Use this for **geometric distortion** of edge-frame chief rays,
**lens-design optimisation** with diffraction orders in the merit
function, or **spot-size (geometric) analysis** at off-axis orders.

**Do not** use it when you need diffraction efficiency, amplitude
balance between orders, residual wavefront error, or thin-DOE
breakdown effects — those require the wave-leg split-and-inject
workflow.

---

## See also

- [[Diffractive-Optical-Elements]] — the original standalone wiki
  page; this chapter supersedes it.  The standalone page survives
  as a quick reference until the next wiki sweep retires it.
- [[Physics-IX-Polarization-and-Vector]] — for polarisation-
  sensitive metasurfaces and the Jones-matrix per-component DOE
  workflow.
- [[Physics-III-Free-Space-Propagation]] — the ASM that propagates
  the post-DOE field to the next plane.
- [[Function-Reference-Lenses]] — `apply_real_lens` and friends.
  The silent-drop pitfall is documented on each function's entry.
- [[Function-Reference-Raytrace]] — `apply_doe_phase_traced` for
  the geometric raytrace path.
- [[Theory-and-Conventions]] — sign and centring conventions in one
  page.
- `la.thin_grating_efficiency_1d`, `la.grating_efficiency_vs_wavelength`,
  `la.create_diffractive_lens`, `la.create_kinoform`,
  `la.create_fresnel_zone_plate`, `la.create_periodic_phase_mask`,
  `la.create_microlens_array`, `la.makedammann2d`,
  `la.apply_doe_phase_traced`.

---

## Appendix A. Detailed Fourier-coefficient calculation for the Dammann iteration

The IFTA loop in `makedammann2d` alternates between near-field and
far-field constraint projections.  This appendix lays out the
arithmetic for a single iteration and the convergence criteria
used.

Let $N$ be the design grid size (samples per period in each axis),
so the design array has $N \times N$ pixels representing one
period of the grating.  Let $T_n(x, y)$ be the near-field
transmission at iteration $n$ and $\hat{T}_n(m_x, m_y)$ its
$N \times N$ discrete Fourier transform — the truncated Fourier
series — so that $\hat{T}_n[m, m'] = c_{mm'}^{(n)}$.

**Step 1 — forward FFT.**  Compute

$$
\hat{T}_n(m_x, m_y) = \mathrm{FFT}_{N \times N}\{T_n(x, y)\}/\sqrt{N \cdot N}.
$$

The $1/\sqrt{N\cdot N}$ normalisation makes the transform unitary,
so the energy $\sum_{m_x, m_y}|\hat{T}_n|^2$ equals
$\sum_{x, y}|T_n|^2 = N^2$ for unit-modulus $T_n$.

**Step 2 — far-field constraint.**  Inside the target order set
$\mathcal{T}$ (the rectangle of orders the design is supposed to
populate), enforce uniform magnitude $a_\mathrm{target}$.  Outside
$\mathcal{T}$ the magnitude is left free.  The phase $\arg(\hat{T}_n)$
is *always* preserved:

$$
\hat{T}_n^{ \prime}(m_x, m_y) = \begin{cases}
a_\mathrm{target}  e^{i \arg \hat{T}_n}, & (m_x, m_y) \in \mathcal{T}, \\
\hat{T}_n(m_x, m_y), & \text{otherwise}.
\end{cases}
$$

The target magnitude $a_\mathrm{target}$ is renormalised each
iteration to preserve the total target-set energy from the
preceding iteration; this is the loop's variable that the
annealing schedule tightens.

**Step 3 — inverse FFT.**  Bring the modified far field back to
the near field:

$$
T_n^{ \prime}(x, y) = \mathrm{IFFT}_{N \times N}\{\hat{T}_n^{ \prime}\}\cdot\sqrt{N \cdot N}.
$$

**Step 4 — near-field constraint and phase quantisation.**
$T_n^{ \prime}$ in general has magnitude $\ne 1$ (the far-field
projection added energy outside $\mathcal{T}$ or removed energy
from $\mathcal{T}$).  Project back onto the unit-modulus, quantised
manifold:

$$
\phi_n^{ \prime}(x, y) = \arg(T_n^{ \prime}(x, y)),\qquad
\phi_n^{ q}(x, y) = \frac{2\pi}{L_n} \mathrm{round} \left(\frac{L_n \phi_n^{ \prime}}{2\pi}\right),
$$

where $L_n$ is the current phase-level count (starts at
$L_0 = 2^{p_\mathrm{steps}}\cdot p_\mathrm{levels}$ and anneals
down to $p_\mathrm{levels}$ at the final iteration).  The
quantised near field for the next iteration is

$$
T_{n+1} = (1 - \alpha_n) T_n + \alpha_n e^{i\phi_n^{ q}},
$$

with momentum coefficient $\alpha_n$ ramping from `nfmov` at
iteration 0 to 1 at the final iteration.  The blending lets the
search escape local minima early and lock in the discrete solution
late.

**Convergence diagnostics.**  Two scalar metrics:

- **Uniformity**: $\eta_\mathrm{uniform} = \min_\mathcal{T}|c_{mn}|^2 \big/ \max_\mathcal{T}|c_{mn}|^2$.  Target $\geq 0.95$.
- **Efficiency**: $\eta_\mathrm{efficiency} = \sum_\mathcal{T}|c_{mn}|^2 \big/ \sum_{\text{all}}|c_{mn}|^2$.  Target $\geq 0.8$ for an 8-level design with $|\mathcal{T}| \lesssim 100$ orders.

`makedammann2d` plots both metrics every `plot_every` iterations
when `plot=True`.  Convergence is typically reached in $\sim 10^3$
iterations for $|\mathcal{T}| \sim 25$ (5×5) at 8 phase levels, and
$\sim 10^4$ for $|\mathcal{T}| \sim 144$ (12×12).
