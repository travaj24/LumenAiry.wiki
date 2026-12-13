# Physics VIII — Diffractive Optical Elements

> Series chapter 8 of LumenAiry's physics textbook.
> Verified against LumenAiry **v5.14.3**.
> Companion chapters: [[Physics-II-Sources]] (or the
> nearest equivalent — diffraction integrals and apertures),
> [[Physics-IX-Polarization-and-Vector]], [[Theory-and-Conventions]].
>
> **This chapter is the canonical home for diffractive-optics theory and
> supersedes the standalone [[Diffractive-Optical-Elements]] page.**  That
> page now redirects here: all of its material (in particular the
> "single multiply captures every order correctly" argument and the
> silent-drop pitfall warning) lives below.
>
> For step-by-step *how-to* recipes (the split-and-inject pattern, the
> `apply_doe_phase_traced` raytrace path, end-to-end prescriptions) see the
> companion [[Guide-DOE-Workflows]] — this chapter owns the physics and
> derivations; the Guide owns the cookbook.  For the rigorous electromagnetic
> solvers that replace the scalar approximation when it breaks down (§6), see
> [[Function-Reference-RCWA]] and [[Function-Reference-PMM]].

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

**Why a sawtooth, physically?**  To monochromatic light, adding one
whole wave of optical path — exactly $2\pi$ of phase — anywhere on the
wavefront is *invisible*: a crest plus a full period is still a crest.
So every time the curved lens phase would have grown by one more
wavelength of optical-path-difference (OPD), you are free to "reset"
the glass thickness back to zero without changing the physics.  Do that
reset everywhere and a smooth lens that was, say, ten wavelengths deep
collapses into a stack of one-wavelength-deep blazed ramps — a
sawtooth.  That is the whole trick: trade depth you don't need for a
periodic ramp you can etch in a single shallow layer, and let
diffraction carry the recovered $9\lambda$ into the chosen order.

The catch is that "one whole wave" is *wavelength-specific*: the
$2\pi$ reset is exact only at the design wavelength.  Off-design, each
reset is no longer a clean whole wave, so the focus drifts — diffractive
lenses therefore have strong **chromatic dispersion**, and it runs
*opposite in sign* to ordinary refractive glass (longer wavelengths
focus *shorter*, not longer).  That is the seed of the off-design
**ghost foci** we quantify in §3, and the reason a diffractive and a
refractive element are sometimes paired to cancel each other's colour.

---

## 1. The thin-grating approximation and scalar efficiency

A **thin diffractive optical element** (DOE) is a physical surface
thin enough that we can model it as a discontinuous jump in optical
phase: light incident with complex amplitude
$E_\mathrm{before}(x, y; z=0^-)$ leaves with amplitude

$$
E_\mathrm{after}(x, y; z = 0^+) = T(x, y) E_\mathrm{before}(x, y; z = 0^-),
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

Before the algebra: **a periodic phase screen can only
redirect light into a discrete comb of angles** — the diffraction
orders — *because it repeats*.  A screen with no repeat (a smooth lens,
a random diffuser) sprays light into a continuum of directions; the
moment you make the screen periodic, the allowed output directions
collapse onto a comb whose spacing is set by the period.  The Fourier
series is just the bookkeeping that says how bright each comb tooth is
($|c_m|$) and what phase it carries ($\arg c_m$).  **When to reach for
this:** any time the element is periodic *and* thin, one FFT of
$e^{i\phi}$ hands you the complete set of orders — no ray launching, no
order-by-order accounting.

Consider a periodic phase profile of period $\Lambda$ in one
dimension:

$$
T(x) = e^{i \phi(x)},\quad \phi(x + \Lambda) = \phi(x).
$$

Because $T(x)$ is periodic, it admits a Fourier-series expansion

$$
T(x) = \sum_{m = -\infty}^{\infty} c_m e^{i (2\pi m / \Lambda) x},
\qquad c_m = \frac{1}{\Lambda} \int_0^{\Lambda} T(x) e^{-i (2\pi m/\Lambda) x} dx.
$$

When the incident field is a plane wave arriving at angle $\theta_0$,
its transverse (in-plane) wavenumber is $k_{x0} = k_0\sin\theta_0$, so
$E_\mathrm{before} = e^{i k_{x0} x}$ (suppressing the on-axis $z$-phase).
The DOE adds the periodic phase $\phi(x)$, and the field immediately
after is the sum

$$
E_\mathrm{after}(x) = \sum_m c_m e^{i (k_{x0} + 2\pi m/\Lambda) x}.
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
T(x, y) = \sum_{m, n} c_{mn} \exp \Big[i 2\pi\big(m x/\Lambda_x + n y/\Lambda_y\big)\Big],
$$

and each $(m, n)$ index labels a diffraction order with its own
amplitude and direction.

### Energy conservation

Because $|T|^2 = 1$ everywhere (the DOE is purely a phase element,
no absorption or reflection in the TEA), Parseval's theorem gives

$$
\sum_{m, n} |c_{mn}|^2 = \frac{1}{\Lambda_x \Lambda_y}
 \int_0^{\Lambda_x} \int_0^{\Lambda_y} |T(x, y)|^2 dx dy = 1.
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
c_0 = f e^{i \phi_r} + (1 - f) e^{i \phi_g},\qquad
c_{m \ne 0} = \frac{(e^{i\phi_r} - e^{i\phi_g}) (e^{-i 2\pi m f} - 1)}{-i 2\pi m}.
$$

The transmitted efficiency in order $m$ is $\eta_m = |c_m|^2$, and
$\sum_m \eta_m = 1$ exactly.  The zeroth coefficient
$c_0 = f e^{i\phi_r} + (1-f) e^{i\phi_g}$ is the $m\to 0$ (DC) limit of
the same closed form — an area-weighted average of the two unit phasors
— and matches the explicit zero-index patch in the source
(`thin_grating.py`).  In LumenAiry this is exposed as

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

`thin_grating_efficiency_1d` is the *analytical scalar* thin-grating
formula above.  It was renamed from the old `rcwa_1d` to advertise
exactly what it is (and stop implying it solves the full
electromagnetic problem — see §6).  Note that this rename did **not**
mean "LumenAiry has no real RCWA": a genuinely rigorous solver,
`rcwa_efficiency_1d` (real eigenmodes + S-matrix interface matching),
was added *separately* and ships in v5.14.3 — see §6 and
[[Function-Reference-RCWA]].  This function returns the
propagating-order efficiencies and a zero reflection vector under the
TEA.  To scan a single order over wavelength,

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
\boxed{ r_n = \sqrt{n \lambda f} }
$$

i.e. the zone areas $\pi(r_n^2 - r_{n-1}^2) = \pi\lambda f$ are
equal.

### Binary amplitude FZP

The classical FZP **blocks** every other zone:

$$
T_\mathrm{amp}(x, y) = \begin{cases} 1, & \lfloor r^2/(\lambda f)\rfloor \text{ even}, \\
0, & \text{otherwise}. \end{cases}
$$

This is the squared, periodic-in $r^2$ version of a binary
amplitude grating.  Fourier-decomposing in $r^2$ — see Goodman §7.4
for the derivation — gives a first-order focal-spot efficiency of
$1/\pi^2 \approx 10$%.  The rest of the light goes to higher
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
quadruples: $4/\pi^2 \approx 40$%.  This is a Rayleigh–Wood
phase-FZP, the first practical diffractive lens, and the lower
bound on phase-DOE efficiency.

The factor-of-four gain comes from removing the absorbing blocks.
It is the fundamental reason every modern DOE is a phase element.

### Code

```python
import lumenairy as la

# Binary amplitude FZP — Soret zone plate
T_amp = la.create_fresnel_zone_plate(
    N=512, dx=2e-6,
    focal_length=50e-3,
    wavelength=1.31e-6,
    binary=True,            # alternating zones blocked
    n_zones=None,           # extend to grid edge
)

# Binary phase FZP — Rayleigh-Wood
T_phase = la.create_fresnel_zone_plate(
    N=512, dx=2e-6,
    focal_length=50e-3,
    wavelength=1.31e-6,
    binary=False,           # alternating zones phase-flipped
    n_zones=64,             # finite outer aperture
)
```

`n_zones` truncates the zone plate to a finite outer radius

$$
r_\mathrm{max} = \sqrt{n_\mathrm{zones} \lambda f}.
$$

Leaving it
`None` extends the zones to the grid edge — convenient for
diagnostics but rarely a real lens.

### Sampling

The width of zone $n$ is

$$
\Delta r_n = r_n - r_{n-1} \approx \frac{1}{2}\sqrt{\lambda f / n},
$$

shrinking as $1/\sqrt{n}$ at the rim.  Sampling Nyquist demands
roughly two pixels per zone width at the outermost zone you care
about; this drives the grid pitch when you simulate a large-NA FZP.
For a 1 mm-radius FZP at $\lambda = 1.31 \mu\mathrm{m}$, $f = 50$ mm,
the outermost zone width is about 32 µm — comfortable for a
$dx = 2 \mu\mathrm{m}$ grid.  Push the same lens to $f = 5$ mm and the
outer zones are 3 µm wide — pixel-limited.

---

## 3. Kinoforms and continuous diffractive lenses

Two phase levels recover 40% efficiency.  More phase levels recover
more.  The **kinoform** (Lesem, Hirsch, & Jordan, 1969) is the
multi-level generalisation of the binary phase FZP: instead of two
phases $\lbrace0, \pi\rbrace$, the lens wraps the continuous lens phase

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
\boxed{ \eta_1 = \mathrm{sinc}^2 \left(\frac{1}{n_\mathrm{levels}}\right), }
$$

where $\mathrm{sinc}(x) = \sin(\pi x)/(\pi x)$ is the normalised
sinc.  The derivation is straightforward — Goodman §6.1 walks
through the staircase Fourier sum — and gives the table that
DOE designers carry in their heads:

**Why more levels help, physically.**  Each phase level is one tread of
a staircase approximating the ideal smooth blaze ramp.  The "missing
corners" between the ideal ramp and the staircase are exactly the
material that *should* have steered light into the first order; instead
that mismatch scatters into the unwanted orders, and the $\mathrm{sinc}^2$
law is precisely the size of the residual.  A useful rule to keep in
your head: **every doubling of the level count cuts the stray-light
fraction by roughly a factor of four**, since the residual scales as

$$
1-\mathrm{sinc}^2(1/n)\approx \frac{\pi^2}{3 n^2}.
$$

So 2→4→8→16 levels give
$\approx$ 40% → 81% → 95% → 99% into the first order, i.e.
59% → 19% → 5% → 1% stray.  The
trade is fabrication cost: more levels means more lithography
masks/etch steps (2-mask = 4 levels, 3-mask = 8, 4-mask = 16), which
is why the mask-count mapping appears in the builder guidance below.

| $n_\mathrm{levels}$ | $\eta_1$ | Common name |
|---|---|---|
| 2 | $4/\pi^2 \approx 40.5$% | Binary-phase FZP |
| 4 | $\approx 81.1$% | Two-mask grayscale |
| 8 | $\approx 95.0$% | Standard etched DOE |
| 16 | $\approx 98.7$% | High-fidelity DOE |
| 32 | $\approx 99.7$% | Photolith-limited |
| $\to\infty$ | 100% | Continuous-phase lens |

The continuous-phase limit is a **diffractive lens** that focuses
all of its light into the first order:

```python
T_continuous = la.create_diffractive_lens(
    N=512, dx=2e-6,
    focal_length=50e-3,
    wavelength=1.31e-6)
```

Mathematically `create_diffractive_lens` produces the same phase
function as `apply_thin_lens` — wrapped modulo $2\pi$ — and is the
ideal-DOE reference all the quantised cases are compared against.
The quantised version, at user-selectable level count, is

```python
T_kinoform = la.create_kinoform(
    N=512, dx=2e-6,
    focal_length=50e-3,
    wavelength=1.31e-6,
    n_levels=8)
```

Both `create_diffractive_lens` and `create_kinoform` (and
`create_fresnel_zone_plate`) accept a `center=(xc, yc)` keyword (metres)
that places the optical axis off-grid-centre — use it for off-axis or
emitter-aligned lenslets instead of pre-shifting the field by hand.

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
  $\pm 1$ symmetry is wanted.  At $\eta_1 \approx 40$% it is the
  baseline a kinoform should be 2x better than.
- **`create_fresnel_zone_plate(binary=True)`** — the Soret zone
  plate, a teaching aid more than a practical lens.

A useful empirical cross-check is the **peak-to-edge intensity
ratio** at the focal plane.  Comparing the trio on identical
4 mm-aperture inputs at $\lambda = 1.31 \mu\mathrm{m}$, $f = 50$ mm:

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
\text{minimise} \quad \sigma_{|c|}\big(\lbrace c_{mn} : (m, n) \in \text{target}\rbrace\big),
$$

is a constrained Fourier-coefficient problem: find a unit-modulus
$T(x, y)$ whose Fourier coefficients have prescribed magnitudes on
the target set.  Two issues make this non-trivial:

1. The constraint set is not linear (modulus constraint on $T$),
   and
2. The Fourier coefficients of a quantised-phase $T$ are not free
   parameters; they are coupled by the modulus and the discretisation.

**The idea, in plain terms.**  You want a phase screen whose Fourier
transform is a flat-topped grid of equal-bright spots.  You can't write
that down in closed form, so you play ping-pong between two rooms.  In
the *far-field room* you force the target spots to be equal-bright but
leave their phases untouched (you only care about brightness there).  In
the *near-field room* you force the screen back to a pure phase element
($|T| = 1$, no absorption) and snap it to the discrete etch levels you
can actually fabricate.  Neither room's constraint is satisfiable
exactly while obeying the other, so you bounce back and forth — roughly
$10^3$ times — and the design settles into something that satisfies
*both* rooms approximately.  Each bounce is a **projection onto a
constraint set**; that is all IFTA is.  **When to reach for it:** any
time you need a *uniform* array of spots — fan-out for optical
interconnects, structured-light projectors, parallel laser machining,
multi-detector illuminators.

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

# 5x5 uniform spot array at 1.31 um, 8 phase levels.
# Units are SI metres (since v4.14.2) -- 80 um -> 80e-6 m.
nf, ff, (cell_dx, cell_dy) = la.makedammann2d(
    periodx=80e-6, periody=80e-6,   # 80 um period each axis [m]
    waveln=1.31e-6,                 # 1.31 um design wavelength [m]
    wavsamp=0.5,                    # 0.5-wavelength sampling
    phaselevels=8,                  # final quantization
    phasesteps=4,                   # annealing schedule
    diforders=np.ones((5, 5)),      # 5x5 uniform array
    diffractionthr=0.25,            # "active order" intensity threshold
    nfmov=0.5,                      # near-field blending alpha_0 (Appendix A)
    itr=3000,
    seed=42,
    plot=False)                     # plot_every controls cadence when True

phase_cell = np.angle(nf)           # phase in radians
```

> **Units: SI metres since v4.14.2.**  `periodx`, `periody`, `waveln`
> and the returned `cell_pixel_size` are all in **metres**.  Passing the
> old micrometre values (`periodx=80`, `waveln=1.31`) still *works* — an
> `'auto'` legacy heuristic rescales anything larger than 1 mm by
> `1e-6` and emits a `DeprecationWarning` — but that path is deprecated.
> The escape hatch is the `_legacy_units` kwarg: `'auto'` (default),
> `'um'` (force the legacy ×`1e-6`, no warning), or `'SI'` (pass through
> unchanged — required for THz/MMW designs where a mm-scale period is
> physically real).  Inputs above **1 m** always raise `ValueError`
> regardless of mode.

The return tuple is `(nf, ff, (cell_dx, cell_dy))`: the complex
near-field (your DOE — `nf` for short throughout this chapter), the
complex far field at convergence (your spot pattern, `ff`), and the
physical pixel pitch of the near-field array (metres).  `np.angle(nf)`
is the real-valued phase cell — feed that to
`create_periodic_phase_mask` to render onto a simulation grid.

**Persisting a designed DOE.**  Pass `save_path='dammann_5x5.dat'` and
`makedammann2d` writes the final quantised phase (radians) to a
self-describing CSV — the same format `la.load_phase_file` reads back,
with a comment header carrying `cell_pixel_size`.  You can also call
`la.save_phase_file(path, np.angle(nf), cell_pixel_size=cell_dx)`
yourself, or round-trip the *complex* field through FITS with
`la.save_fits_field` / `la.load_fits_field` (astropy-backed) when you
need amplitude as well as phase.

### When to use Dammann vs a simple binary grating

A binary grating ($f = 0.5$, $\phi_r - \phi_g = \pi$) splits a beam
into the $\pm 1$ orders with $\sim 40$% each and a small $\pm 3, \pm 5$ tail.  Two orders, one symmetry: that is all you get from a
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

Design and verify a 5×5 spot array at $\lambda = 1.31 \mu\mathrm{m}$,
period $\Lambda = 80 \mu\mathrm{m}$.  The target order set is the 5×5
square centred on the origin; the design grid is automatically
sized to $\Lambda / (\text{wavsamp}\cdot\lambda) = 80 \mu\mathrm{m} / (0.5 \times 1.31 \mu\mathrm{m}) \approx 122$
samples per period (a dimensionless ratio — unchanged by the switch to
SI metres).

```python
import lumenairy as la
import numpy as np

# --- Design --- (SI metres: 80 um -> 80e-6 m, 1.31 um -> 1.31e-6 m)
nf, ff, (cell_dx, _) = la.makedammann2d(
    periodx=80e-6, periody=80e-6, waveln=1.31e-6, wavsamp=0.5,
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
better than $\pm 2$%).  The losses go into the $\pm 3$ and higher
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
$\lbrace0, \pi/4, \pi/2, \ldots, 7\pi/4\rbrace$.  Increasing the level count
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
slope-Nyquist bound comes from $\lvert\partial \phi / \partial x\rvert \cdot dx < \pi$ at the lenslet edge, which for a quadratic phase
$\phi = -k r^2 / (2f)$ evaluated at $r = \mathrm{pitch}/2$ gives
$dx < \lambda f / \mathrm{pitch}$.  For 64 µm pitch, $\lambda = 1.31$
µm, $f = 2$ mm: $dx < 41$ µm — much looser than 16 px/pitch.
The 16 px/pitch rule additionally guarantees the *spot* is
spatially resolved at the focal plane, which the slope-Nyquist
bound alone does not.

A 64 µm pitch at $dx = 1 \mu\mathrm{m}$ gives 64 pixels per lenslet — fine.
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
with a linear-phase ramp or roll the cell before passing it.  (The
lens-style builders — `create_diffractive_lens`, `create_kinoform`,
`create_fresnel_zone_plate` — instead take a `center=(xc, yc)` keyword
directly, so for those you do not need to roll anything.)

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

*Physically:* once the period is comparable to a wavelength, the grating
stops behaving like a thin printed mask and starts behaving like an
**array of tiny waveguides** — light bounces between adjacent ridges,
sampling their walls, before it escapes.  How much bounces and how it
escapes depends on the polarisation (a wave with its field along the
grooves sees the walls very differently from one across them) — and a
scalar phase screen, which carries no notion of polarisation, simply
cannot know.  Designs in this regime (extreme-angle beam splitters,
polarising gratings) need rigorous coupled-wave analysis (RCWA).

### 2. High index contrast

A glass-to-air step is $\Delta n = 0.5$.  A semiconductor (Si, GaAs)
to air step is $\Delta n \approx 2.4$.  At high $\Delta n$ the
ridge sidewalls form a strong dielectric waveguide and the
near-field couples into modes that are not captured by a plane-wave
Fourier expansion.  The TEA undercounts these mode-coupled losses
by tens of percent at $\Delta n = 2$.

*Physically:* a tall, high-index ridge sitting in air is a **little
optical fibre**.  Light that enters it gets trapped by total internal
reflection, sloshes around inside as guided modes, and re-radiates from
the far end in a pattern set by those modes — not by a single
instantaneous phase jump at the front face.  The bigger the index step,
the more strongly the ridge guides, and the more the simple "multiply by
$e^{i\phi}$" story breaks.  For meta-surfaces — which are by
construction high-contrast — the TEA is a sanity check, not
a design tool.

### 3. Deep gratings

A grating ridge taller than $\sim \lambda/\Delta n$ supports
multiple guided modes within itself and propagates them through
the ridge thickness before they re-radiate on the back side.  The
TEA replaces this entire internal propagation with a single phase
multiply at $z = 0^+$ — losing the in-ridge modal structure and
any interference between the modes.

*Physically:* in a deep grating the light spends **real time
propagating inside the ridge**.  Different internal modes travel at
different speeds, so by the time they reach the back face they have
fallen out of step and interfere — constructively for some
wavelengths/angles, destructively for others.  Collapsing all of that
into one instantaneous multiply at the front surface throws the
interference away entirely.  Deep gratings used in polarisers,
retroreflectors, and X-ray optics need full RCWA.

### `thin_grating_efficiency_1d` is scalar — but LumenAiry's RCWA is not

`thin_grating_efficiency_1d` (previously `rcwa_1d`) is an
*analytical scalar* thin-phase-grating formula, not the full
Rigorous Coupled-Wave Analysis algorithm.  It is correct and
energy-conserving for low-contrast gratings and grating periods
much larger than the wavelength, where the scalar approximation
holds.  For high-contrast ($n_\mathrm{ridge}/n_\mathrm{groove} \gtrsim 1.3$)
or sub-wavelength gratings, where polarisation and angle-of-incidence
effects are significant, its results are **approximate** — reflection
is assumed zero, which is exact in the scalar regime but wrong for the
deep / high-contrast regimes above.

It was renamed from `rcwa_1d` precisely to *stop* advertising itself as
a rigorous solver.  **That rename did not mean LumenAiry lacks real
RCWA.**  As of v5.14.3 the library ships two *native* rigorous Maxwell
solvers for periodic structures — the full Fourier-space
eigendecomposition (eigenmodes inside the grating, S-matrix interface
matching at the entrance and exit faces) that the scalar formula omits
is implemented, validated, and exposed at the top level.  When you hit
the limits above you escalate *within LumenAiry first*; external solvers
are now only optional cross-check oracles.

### Escalating within LumenAiry: native RCWA and PMM

Reach for these when any of the §6 red flags apply:

- $\Lambda < 3\lambda$ (near- or sub-wavelength period)
- ridge depth $> \lambda$ (deep grating)
- $\Delta n > 1$ (high index contrast / metals / semiconductors)
- angle-of-incidence $> 30^\circ$, or any polarisation-sensitive design

In these regimes the scalar TEA can be off by tens of percent and the
order distribution can shift qualitatively (orders the TEA fills can be
empty in reality, and vice versa).

**Native RCWA — the Fourier Modal Method.**  This is the workhorse
rigorous solver: it expands the field in Fourier harmonics, solves the
in-grating eigenvalue problem in each layer, and stitches layers
together with S-matrices (numerically stable, no exponential
overflow).  It returns *real* per-order reflection AND transmission
efficiencies, polarisation-resolved, with non-zero reflection.

```python
import lumenairy as la

# 1-D binary grating, rigorous — TM, high contrast, the regime the
# scalar formula cannot handle.  n_ridge/n_groove are INDICES here.
orders, R, T = la.rcwa_efficiency_1d(
    period=0.8e-6, n_ridge=2.4, n_groove=1.0,
    n_substrate=1.5, n_superstrate=1.0,
    depth=0.5e-6, duty_cycle=0.5, wavelength=1.31e-6,
    polarization='tm', n_orders=21, formulation='auto')
# formulation='auto' picks the Li inverse rule for TM / metals,
# the faster Laurent (direct) rule for TE / dielectrics.
```

For 2-D (crossed) gratings use `rcwa_efficiency_2d` (pass a sampled
permittivity cell `eps_cell`) or `rcwa_efficiency_2d_shapes` (analytic
shape form-factors); for anisotropic / liquid-crystal layers use
`rcwa_jones_1d` / `rcwa_jones_2d` (note: the Jones family takes the
**permittivity** $\varepsilon = n^2$, not the index $n$); for spectra,
`rcwa_efficiency_vs_wavelength`.  Arbitrary multi-region or
multi-level cells are built with `grating_segments` /
`binary_grating_segments` / `interdigitated_grating_segments`.  The
`RCWAStack` / `RCWAResult` OOP API wraps multilayer stacks, and
`rcwa_convergence` re-solves at a bumped harmonic count to flag
under-resolved truncation (a too-low `n_orders` can manufacture a
plausible-but-wrong resonance null).

**Native PMM — the Polynomial Modal Method** — is the library's
highest-accuracy grating engine.  It represents the in-grating field
with spectral-element polynomials instead of a truncated Fourier
series, so it has **no Gibbs / staircase floor** at the dielectric
walls.  Reach for it when RCWA's Fourier truncation struggles — sharp
high-contrast corners, deep gratings, and especially **slanted**
gratings (`pmm_efficiency_1d_slanted`), which RCWA models only as a
staircase.

```python
# Same grating, polynomial modal method (no Fourier-truncation floor)
orders, R, T = la.pmm_efficiency_1d(
    period=0.8e-6, n_ridge=2.4, n_groove=1.0,
    n_substrate=1.5, n_superstrate=1.0,
    depth=0.5e-6, duty_cycle=0.5, wavelength=1.31e-6,
    polarization='tm', degree=16)
```

`pmm_jones_1d`, `pmm_efficiency_2d`, `PMMStack`, and the slanted /
segment variants round out the family.  The O(1) diagnostic
`grating_convergence_class` / `classify_from_grating` predicts *how
fast* any modal method will converge at a given right-angle
permittivity corner before you commit to a solve.

Full signatures, formulation choices, convergence guidance, and the
OOP APIs live in [[Function-Reference-RCWA]] and
[[Function-Reference-PMM]].

**External solvers are now oracles, not the path.**  You no longer
leave LumenAiry to do the electromagnetics.  If you want an independent
cross-check, `grcwa` / `S4` / `inkstone` / `EMpy` (RCWA) and `meep` /
`Lumerical` / `Tidy3D` (FDTD, for waveguide-coupled metasurfaces) make
good reference oracles — but the rigorous per-order efficiencies now
come from `rcwa_*` / `pmm_*` directly, and LumenAiry can also still
*accept* externally computed efficiency tables as inputs to a
non-uniform Dammann-style design pipeline if you have them.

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

**Important:** if your prescription contains a diffractive surface,
**do not pass the full prescription directly through** `apply_real_lens`,
`apply_real_lens_traced`, or `apply_real_lens_maslov` — they treat a
diffractive surface as an ordinary refracting surface, see no index
change across it, and the diffraction phase is silently dropped.  See
the [Workflow](#workflow) subsection below for the correct
split-and-inject pattern.

### Workflow

The `.zmx` loader (`io/prescriptions_zemax.py`) does **not** model
diffractive behaviour: each element carries an `element_type` of only
`'surface'` or `'mirror'`, diffractive surfaces are loaded as ordinary
optical surfaces with no phase data, and there is no `'Diffractive'`
tag to detect.  The pattern below is therefore one **you** implement —
mark the DOE plane yourself (by surface index, comment text, or your own
convention), supply the phase profile, and split the chain at it:

1. **Identify** the DOE plane in the prescription (your own marker —
   the loader will not flag it for you).
2. **Split** the propagation chain at the DOE position.
3. Run `apply_real_lens` (or `_traced`) on the sub-prescription up to
   the DOE.
4. **Multiply** the field by the DOE's complex transmission at the
   DOE plane.
5. Run `apply_real_lens` on the sub-prescription after the DOE.

A minimal example for a two-lens-plus-DOE forward path:

```python
import numpy as np
import lumenairy as la

# --- Load and split the prescription -----------------------------------
rx = la.load_zemax_zmx('my_system.zmx')

# The .zmx loader does not tag diffractive surfaces (no 'Diffractive'
# element_type) and does not parse Zemax's phase-polynomial PARM lines,
# so you supply both the DOE location and its phase profile yourself.
# Here we assume you know which surface is the DOE (e.g. from its
# comment text or a fixed index in your own design):
doe_idx = my_doe_surface_index(rx)   # <-- your own marker logic

# Schema note: the prescription exposes BOTH 'thicknesses' (gaps between
# refracting surfaces only) and 'all_thicknesses' (gaps between ALL
# elements, including mirrors / coordinate breaks).  Use 'all_thicknesses'
# for an elements-aligned split so the invariant
# len(all_thicknesses) == len(elements) holds even when mirrors are
# present; the 'thicknesses'==len(elements)-1 relation is only true for
# a pure refracting chain.
all_t = rx.get('all_thicknesses', rx['thicknesses'])
rx_pre = {**rx, 'elements': rx['elements'][:doe_idx],
          'all_thicknesses': all_t[:doe_idx]}
rx_post = {**rx, 'elements': rx['elements'][doe_idx + 1:],
           'all_thicknesses': all_t[doe_idx + 1:]}

# --- DOE phase profile -------------------------------------------------
# Either load a designed pattern from disk:
#   nf = la.load_phase_file('dammann_12x12.dat')
# Or generate one (Dammann-style uniform beam splitter; SI metres):
nf, ff, (cell_dx, _) = la.makedammann2d(
    diforders=np.ones((12, 12)),
    periodx=71.51e-6, periody=71.51e-6, waveln=1.31e-6,
    phaselevels=8, itr=3000, seed=42, plot=False)

# --- Forward propagation through the DOE event -------------------------
E = E_in
E = la.apply_real_lens(E, prescription=rx_pre, wavelength=wl, dx=dx)

# Wave-domain DOE: complex transmission, then per-pixel multiply
doe_mask = la.create_periodic_phase_mask(N, dx, np.angle(nf), cell_dx)
E = E * doe_mask                          # all orders applied at once

E = la.apply_real_lens(E, prescription=rx_post, wavelength=wl, dx=dx)
```

This is the pattern `lens_design_study_sim.py` follows internally for
the lens-design experiments documented in
[[Validation-and-Accuracy]].

### The silent-drop pitfall

If you instead pass the **full prescription** (including the
DOE surface) to `apply_real_lens`:

```python
# WRONG — the DOE phase is silently dropped
E_out = la.apply_real_lens(E_in, rx_full, wavelength=wl, dx=dx)
```

…the function processes every element uniformly.  Because the loader
gave the diffractive surface no special type, it is handled like an
ordinary refracting surface: with no index change across it
(`glass_before == glass_after`), the computed
$(n_2 - n_1)\cdot\mathrm{sag} = 0$, and **zero phase** is applied.
The ray-trace path of `apply_real_lens_traced` and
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
  linear-phase ramp or roll the cell.  (The lens-style builders
  `create_diffractive_lens` / `create_kinoform` /
  `create_fresnel_zone_plate` take a `center=(xc, yc)` keyword instead,
  which is cleaner for off-axis lenslets.)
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

- [[Guide-DOE-Workflows]] — the companion *how-to* cookbook: the
  split-and-inject recipe, the `apply_doe_phase_traced` raytrace path,
  and end-to-end prescriptions.  This chapter owns the physics; the
  Guide owns the step-by-step recipes.
- [[Physics-XIII-RCWA-Fourier-Modal-Method]] — **how RCWA actually
  works**, from Bloch-Floquet harmonics to the per-layer eigenproblem
  and the S-matrix cascade (intuition + the solve math).
- [[Physics-XIV-PMM-Polynomial-Modal-Method]] — **how PMM actually
  works**: wall-snapped spectral elements (no Gibbs floor) and the
  slanted-wall coordinate-shear trick.
- [[Function-Reference-RCWA]] — the native rigorous Fourier Modal
  Method API: `rcwa_efficiency_1d/2d`, `rcwa_jones_*`, `RCWAStack`,
  convergence and segment builders (§6).
- [[Function-Reference-PMM]] — the native Polynomial Modal Method API
  (no Gibbs / staircase floor; slanted gratings): `pmm_efficiency_*`,
  `pmm_jones_*`, `PMMStack` (§6).
- [[Diffractive-Optical-Elements]] — the original standalone wiki
  page; **this chapter is its canonical replacement** and it now
  redirects here.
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
- **Related element families** (the broader `elements` package, not
  diffractive-specific): [[Function-Reference-Materials-and-Coatings]]
  (`coating_reflectance`, `quarter_wave_ar`, `broadband_ar_v_coat`),
  [[Function-Reference-Grating-Geometry]] (freeform sag and segment
  geometry builders), and the BSDF scatter models.
- `la.thin_grating_efficiency_1d`, `la.grating_efficiency_vs_wavelength`,
  `la.create_diffractive_lens`, `la.create_kinoform`,
  `la.create_fresnel_zone_plate`, `la.create_periodic_phase_mask`,
  `la.create_microlens_array`, `la.makedammann2d`,
  `la.save_phase_file`, `la.load_phase_file`, `la.load_fits_field`,
  `la.save_fits_field`, `la.apply_doe_phase_traced`,
  `la.rcwa_efficiency_1d`, `la.pmm_efficiency_1d`.

---

## Appendix A. Detailed Fourier-coefficient calculation for the Dammann iteration

The IFTA loop in `makedammann2d` alternates between near-field and
far-field constraint projections.  This appendix lays out the
arithmetic for a single iteration and the convergence criteria
used.

Let $N$ be the design grid size (samples per period in each axis),
so the design array has $N \times N$ pixels representing one
period of the grating.  Let $T_n(x, y)$ be the near-field
transmission at iteration $n$ and $\hat{T}\_n(m_x, m_y)$ its
$N \times N$ discrete Fourier transform — the truncated Fourier
series — so that $\hat{T}\_n[m, m'] = c\_{mm'}^{(n)}$.

**Step 1 — forward FFT.**  Compute

$$
\hat{T}_n(m_x, m_y) = \mathrm{FFT}_{N\times N}\lbrace T_n(x, y)\rbrace/\sqrt{N \cdot N}.
$$

The $1/\sqrt{N\cdot N}$ normalisation makes the transform unitary,
so for unit-modulus $T_n$ the energy is conserved:

$$
\sum_{m_x, m_y}|\hat{T}_n|^2 = \sum_{x, y}|T_n|^2 = N^2.
$$

**Step 2 — far-field constraint.**  Inside the target order set
$\mathcal{T}$ (the rectangle of orders the design is supposed to
populate), enforce uniform magnitude $a_\mathrm{target}$.  Outside
$\mathcal{T}$ the magnitude is left free.  The phase $\arg(\hat{T}_n)$
is *always* preserved:

$$
\hat{T}_n^{ \prime}(m_x, m_y) = \begin{cases}
a_\mathrm{target} e^{i \arg \hat{T}_n}, & (m_x, m_y) \in \mathcal{T}, \\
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
T_n^{ \prime}(x, y) = \mathrm{IFFT}_{N\times N}\lbrace\hat{T}_n^{ \prime}\rbrace\cdot\sqrt{N \cdot N}.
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
