# Physics IX — Polarization and Vector Diffraction

> Series chapter 9 of LumenAiry's physics textbook.
> Companion chapters: [[Physics-VIII-Diffractive-Optical-Elements]],
> [[Physics-X-Coherence-and-Polychromatic]],
> [[Theory-and-Conventions]].
>
> *Verified against LumenAiry v5.14.3 (`pip install lumenairy`).*

The first eight chapters of this textbook treat light as a complex
scalar field $E(x, y; z)$.  That is a deliberate, productive
shortcut: dropping the polarisation degree of freedom from
Maxwell's equations reduces a six-component vector-tensor problem
to a single scalar Helmholtz equation, and almost every practical
imaging system in the paraxial regime is well described by the
result.  This chapter rebuilds the missing degree of freedom and
shows where it matters.

There are three regimes you cannot treat scalarly:

1. **Polarisation-sensitive elements in a beam path** — polarisers,
   waveplates, Faraday rotators, anisotropic crystals, polarising
   beam splitters.  Even a low-NA imaging system needs a vector
   description if it has a waveplate in it.
2. **High-NA focusing**, roughly $\mathrm{NA} \gtrsim 0.6$.  At
   these convergence angles the longitudinal $E_z$ component
   becomes a comparable fraction of the transverse $E_x, E_y$
   components, and the focal-plane PSF becomes polarisation-
   dependent.  This is the Richards–Wolf regime.
3. **Sub-wavelength structures** — metasurfaces, photonic crystals,
   resonant gratings.  These couple polarisation through their
   sub-wavelength geometry, where the field varies on the scale of
   $\lambda$ itself and Jones calculus can no longer treat the element
   as a thin abstract matrix.  As of v5.14.3 LumenAiry handles this
   regime **natively** with rigorous solvers — a full Rigorous
   Coupled-Wave Analysis (Fourier Modal Method, S-matrix machinery,
   1-D and 2-D crossed gratings) in `lumenairy.elements.rcwa` and a
   Polynomial Modal Method (PMM) family — so you stay inside the
   library rather than escalating to an external tool.  In particular
   [`rcwa_jones_1d`](Function-Reference-RCWA) /
   [`rcwa_jones_2d`](Function-Reference-RCWA) compute a full
   $2 \times 2$ Jones matrix per diffraction order for a metasurface
   or birefringent grating — these are the rigorous, "measured"
   counterpart of the idealised Jones matrices in §1 and the natural
   source of the Jones-pupil formalism in §6.  Only deeply photonic,
   fully aperiodic FDTD work (e.g. an irregular nanostructure with no
   exploitable periodicity) is still left to an external tool.

We develop the first two regimes in detail here.  The third is the
subject of its own chapter — see [[Function-Reference-RCWA]] and
[[Function-Reference-PMM]] — and is cross-referenced where its
Jones output feeds the formalism below.

---

## 1. Jones vectors and Jones calculus

**Intuition first.**  A Jones vector is just *the two knobs* of a
light wave: how much of the wiggle is left–right (the $E_x$ knob)
versus up–down (the $E_y$ knob), and — hidden in the complex phase
of those two numbers — whether the two wiggles move *in step* (giving
slanted linear polarisation) or *out of step* (giving a corkscrewing
circular or elliptical polarisation).  A Jones *matrix* is then a
recipe that re-mixes those two knobs as the beam crosses one
component: a polariser turns one knob to zero, a waveplate retards
one relative to the other.  Concretely, this is nothing more than the
scalar complex amplitude of the first eight chapters *kept twice* —
so a `JonesField` is "a scalar field, twice, that talk to each other
only at polarising elements." Free space, lenses, and apertures act
on the two copies identically; only polarisation-mixing elements
couple them.

The simplest vector model adds one more complex amplitude to a
scalar field.  A monochromatic plane wave propagating along $+z$
has transverse electric-field components

$$
\mathbf{E}(\mathbf{r}, t) = \mathrm{Re} \left\lbrace
\begin{pmatrix} E_x \\ E_y \end{pmatrix} e^{i(k z - \omega t)} \right\rbrace,
$$

where $(E_x, E_y)$ are complex.  The two-component column
$\mathbf{J} = (E_x, E_y)^T$ is the **Jones vector**; the
electric-field $z$-component, set to zero by the transverse-wave
constraint $\nabla\cdot\mathbf{E} = 0$ in free space, is reinstated
in §3 for non-paraxial geometries.

For each point $(x, y)$ in a 2-D field cross-section, LumenAiry
stores a Jones vector: that is the entire content of a
[`JonesField`](Function-Reference-Polarization#jonesfield).

```python
import numpy as np
import lumenairy as la

# Linearly x-polarised plane wave
N, dx, wl = 512, 5e-6, 1550e-9
Ex = np.ones((N, N), dtype=complex)
Ey = np.zeros((N, N), dtype=complex)

jf = la.JonesField(Ex, Ey, dx)
```

The class wraps two $(N_y, N_x)$ arrays plus the same grid metadata
as a scalar field, and exposes propagation and element methods
that dispatch the underlying scalar routines to each component
independently — exactly the right thing for non-polarising elements
(lenses, apertures, free-space propagation).  Polarisation-mixing
elements get their own per-pixel $2 \times 2$ matrix multiply.

Beyond the default angular-spectrum `propagate`, a `JonesField`
exposes the full scalar propagator menu as bound methods that run on
both components: `sas_propagate` (Scalable Angular Spectrum, for a
beam that outgrows its grid; requires a square pitch `dx == dy`),
`propagate_fresnel`, `propagate_fraunhofer`, and `propagate_tilted`
(off-axis ASM — valid only for small carrier tilts $\lesssim 5^\circ$,
since it does not rotate the $(E_x, E_y)$ basis into the tilted frame).
The element methods `apply_spherical_lens`, `apply_real_lens`,
`apply_mask`, and `apply_aperture` round out the dispatch surface.
(The polarisation-mixing helpers — `apply_polarizer`,
`apply_polarizing_beam_splitter`, the waveplates — are module-level
functions that take a `JonesField`, not bound methods.)  All of the
bound methods mutate the field in place and return `self`, so calls
chain: `jf.propagate(...).stokes_parameters()`.

### Jones matrices

A linear, dispersionless, lossless optical element transforms a
Jones vector by a $2 \times 2$ complex matrix:

$$
\mathbf{J}_\mathrm{out}(x, y) = \mathbf{J}_\mathrm{matrix}(x, y) \mathbf{J}_\mathrm{in}(x, y).
$$

When the element is spatially uniform (e.g. a free-space waveplate),
$\mathbf{J}\_\mathrm{matrix}$ is a constant $2 \times 2$.  When it
varies spatially (e.g. a Pancharatnam–Berry metasurface, or a
spatially-patterned half-wave-plate array), it is a $(2, 2, N_y, N_x)$
tensor.

Three workhorse Jones matrices cover most of polarisation optics:

**Linear polariser** with transmission axis at angle $\theta$ from
$+x$:

$$
J_\mathrm{pol}(\theta) = \begin{pmatrix} \cos^2\theta & \cos\theta\sin\theta \\ \cos\theta\sin\theta & \sin^2\theta \end{pmatrix}.
$$

It projects $\mathbf{J}\_\mathrm{in}$ onto the transmission axis and
discards the orthogonal component.

**Linear retarder** (waveplate) with fast axis at angle $\theta$
and retardance $\phi$ between fast and slow axes.  Under the
library's $e^{-i\omega t}$ time-harmonic convention the slow
axis arrives later than the fast axis, so it picks up phase
$e^{-i\phi}$ for $\phi > 0$:

$$
J_\mathrm{ret}(\theta, \phi) = R(\theta) \begin{pmatrix} 1 & 0 \\ 0 & e^{-i\phi} \end{pmatrix} R(-\theta) = \begin{pmatrix} \cos^2\theta + e^{-i\phi}\sin^2\theta & \cos\theta\sin\theta (1 - e^{-i\phi}) \\ \cos\theta\sin\theta (1 - e^{-i\phi}) & \sin^2\theta + e^{-i\phi}\cos^2\theta \end{pmatrix}.
$$

The rotation $R(\theta)$ brings the fast axis to $+x'$ before
the diag is applied, and $R(-\theta)$ rotates back to the lab
frame.  The half-wave plate is $\phi = \pi$ (flips linear
polarisation through the fast axis), the quarter-wave plate
$\phi = \pi/2$ (converts between linear and circular).

**Rotator** by angle $\theta$:

$$
J_\mathrm{rot}(\theta) = \begin{pmatrix} \cos\theta & -\sin\theta \\ \sin\theta & \cos\theta \end{pmatrix}.
$$

A Faraday rotator implementing a 45° non-reciprocal rotation in a
magneto-optic crystal, for example.

### Code

LumenAiry exposes these in `lumenairy.elements.polarization`,
re-exported at top level:

```python
import lumenairy as la

# Linearly polarized input
E_scalar, _, _ = la.create_gaussian_beam(N, dx, sigma=1e-3, wavelength=wl)
jf = la.create_linear_polarized(E_scalar, dx, angle=0.0)   # x-polarised

# Linear polarizer
jf2 = la.apply_polarizer(jf, angle=np.pi / 4)              # 45 deg axis

# Half-wave plate at 22.5 deg -> rotates linear pol by 45 deg
jf3 = la.apply_half_wave_plate(jf, angle=np.pi / 8)

# Quarter-wave plate at 45 deg -> linear -> circular
jf4 = la.apply_quarter_wave_plate(jf, angle=np.pi / 4)

# Arbitrary Jones matrix (spatially uniform)
J_custom = np.array([[1, 1j], [1j, 1]]) / np.sqrt(2)
jf5 = la.apply_jones_matrix(jf, J_custom)

# Faraday rotator
jf6 = la.apply_rotator(jf, angle=np.pi / 4)

# Polarizing beam splitter: returns TWO complementary ports.
# transmitted carries the p-axis (here +x); reflected carries s (+y).
# Power is conserved exactly: |E_t|^2 + |E_r|^2 == |E_in|^2 per pixel.
jf_t, jf_r = la.apply_polarizing_beam_splitter(jf, angle=0.0)

# A real PBS with finite extinction (wanted:unwanted power ratio = 1000)
jf_t2, jf_r2 = la.apply_polarizing_beam_splitter(
    jf, angle_deg=0.0, extinction_ratio=1000.0)
```

For a *spatially-varying* Jones matrix (e.g. a meta-surface), pass
a callable that returns a per-pixel tensor.  `apply_jones_matrix`
accepts **either** the canonical $(2, 2, N_y, N_x)$ layout **or** the
$(N_y, N_x, 2, 2)$ layout that a `meshgrid`-based callable produces
naturally (the latter is transposed internally via `np.moveaxis`), so
you can write whichever is more convenient:

```python
def J_metasurface(X, Y):
    # Example: position-dependent rotation
    theta = np.arctan2(Y, X)
    c = np.cos(theta); s = np.sin(theta)
    J = np.empty((2, 2) + X.shape)
    J[0, 0] = c; J[0, 1] = -s
    J[1, 0] = s; J[1, 1] = c
    return J

jf_out = la.apply_jones_matrix(jf, J_metasurface)
```

### Sign conventions

LumenAiry uses $e^{-i\omega t}$ time dependence (see
[[Theory-and-Conventions]]).  Three consequences for the Jones
calculus:

- Right-handed circular polarisation, in the source frame
  (looking *along* the $+z$ propagation direction), is the Jones
  vector $(1, +i)/\sqrt{2}$.  Stokes-V uses the convention
  $V = -2 \mathrm{Im}\langle E_x E_y^\ast\rangle$ so that $V > 0$
  for RHC.  *IEEE convention* (used in RF / antenna engineering)
  uses the opposite-sign optical Stokes $V = +2 \mathrm{Im}\langle E_x E_y^\ast\rangle$ together with RCP = $(1, -i)/\sqrt{2}$ — both
  conventions then agree on physical handedness.  If you import
  IEEE-convention Jones vectors, conjugate them ($E_y \to -E_y$),
  or equivalently flip $V \to -V$ in the Stokes vector.  See
  [[Theory-and-Conventions#7-polarization]].
- A retarder's slow axis arrives *later* than the fast axis,
  picking up phase $e^{-i\phi}$ relative to the fast axis under
  $e^{-i\omega t}$ (positive $\phi$ is a positive *retardance*
  that delays the slow component).  This is the textbook
  convention (Born & Wolf §1.4.2) and is what LumenAiry's
  `apply_waveplate` implements.
- A quarter-wave plate at 45° converts $\mathbf{J} = (1, 0)$ into
  RHCP $(1, +i)/\sqrt{2}$ after global-phase normalisation, as
  expected from the textbook chain
  $R(45^\circ) \mathrm{diag}(1, e^{-i\pi/2}) R(-45^\circ) \cdot (1,0)^T = e^{-i\pi/4} (1, +i)/\sqrt{2}$.

If you import Jones vectors from a tool using the EE convention
$e^{+i\omega t}$, complex-conjugate them.

**Why you should care (the practical version).**  In a self-contained
LumenAiry pipeline the time-convention choice never surfaces — every
factory, element, and Stokes formula is mutually consistent.  The
convention only bites you in exactly two places: (a) when you *import*
a Jones vector from an antenna / RF tool (IEEE) or an EE solver
($e^{+i\omega t}$), and (b) when you read off the *sign* of $S_3$ /
the handedness.  The one rule that fixes both, in bold so you can act
without parsing the algebra above: **if your circular light comes out
the wrong handedness, conjugate $E_y$ (equivalently flip
$E_y \to -E_y$, or flip the sign of $S_3$).**  That single conjugation
reconciles any of the rival conventions with LumenAiry's.

---

## 2. Birefringence, retarders, and polarisers as elements

The Jones matrices in §1 are *idealised* representations of real
optical components.  This section closes the loop: how birefringent
materials produce them, how to construct LumenAiry source states
(linear, circular, elliptical), and how to analyse a Jones field
into Stokes parameters.

### Birefringence

A **uniaxial birefringent crystal** has two refractive indices
$n_o$ (ordinary) and $n_e$ (extraordinary), differing because the
crystal's anisotropic permittivity tensor has two distinct
eigenvalues.  Light polarised along the ordinary axis sees $n_o$;
light along the extraordinary axis sees $n_e$.  A plate of
thickness $d$ cut with its optic axis in the plane of the surface
imposes a phase difference

$$
\phi_\mathrm{ret} = \frac{2\pi}{\lambda} (n_e - n_o) d
$$

between the two polarisation components.  Different choices of
thickness give different retardances:

| Plate | Retardance | Effect on linear input at 45° |
|---|---|---|
| Quarter-wave (QWP) | $\pi/2$ | Linear → circular |
| Half-wave (HWP) | $\pi$ | Linear (45°) → linear (-45°) |
| Full-wave | $2\pi$ | No net effect (mod $2\pi$) |

A **Faraday rotator** uses the magneto-optic Faraday effect — a
DC magnetic field along $+z$ in a magneto-optic crystal mixes left-
and right-circular polarisations with different propagation
constants — to produce a *non-reciprocal* polarisation rotation.
The Jones matrix is `apply_rotator(angle)`, and the rotation is
the same direction whether light propagates forward or backward.
This is the basis of optical isolators.

**Modelling guidance.**  `apply_rotator(jf, +theta)` is a pure
rotation matrix in the lab frame; it is *reciprocal* in the sense
that the inverse operation $R(-\theta)$ undoes it.  A real Faraday
rotator is *not* reciprocal: a forward pass rotates by $+\theta$
and the backward pass rotates by $+\theta$ *again* in the lab frame
(not $-\theta$).  So if you build a forward-and-backward simulation
of an optical isolator, call `apply_rotator(jf, +theta)` on both
the forward and the backward legs — *do not* swap the sign on the
return path.  After the two passes the polarisation has rotated by
$2\theta = 90^\circ$ (for $\theta = 45^\circ$), which the downstream analyser
blocks.  This is the discipline the caller must enforce; the
library cannot tell whether the rotator you are calling represents
a reciprocal mechanical rotator (where the return leg uses
$-\theta$) or a non-reciprocal Faraday element.

A **polariser** is a strongly dichroic absorber or a polarising
beam splitter: one polarisation is transmitted; the orthogonal one
is absorbed or rejected.  The ideal Jones matrix is the projector
$J\_\mathrm{pol}(\theta)$ in §1.  A simple absorbing polariser
(`apply_polarizer`) keeps only the transmitted port and discards the
rest.  A **polarising beam splitter** instead *keeps both* — the p
(transmission-axis) component goes out one port and the orthogonal s
component out the other — so no power is thrown away.  Reach for
`apply_polarizing_beam_splitter(field, angle)` whenever you need both
complementary outputs (a balanced-detection or polarisation-diversity
setup); it returns `(transmitted, reflected)` with
$|E_t|^2 + |E_r|^2 = |E\_\mathrm{in}|^2$ enforced per pixel.  A real
PBS leaks a little of the wrong polarisation into each port; pass
`extinction_ratio` (the wanted:unwanted *power* ratio, e.g. `1000`) to
model that finite leakage while still conserving total power between
the two ports.  Note the reflected port is returned in the *same*
lab $(x, y)$ basis as the input (no handedness flip); apply your own
mirror coordinate flip if a specific reflection geometry needs it.

### Polarised sources

Three factories build common polarisation states from a scalar
amplitude envelope:

```python
import lumenairy as la

E_scalar, _, _ = la.create_gaussian_beam(N, dx, sigma=1e-3, wavelength=wl)

# Linear polarisation at angle theta from +x
jf_lin = la.create_linear_polarized(E_scalar, dx, angle=np.pi / 6)

# Right- or left-handed circular
jf_rhc = la.create_circular_polarized(E_scalar, dx, handedness='right')
jf_lhc = la.create_circular_polarized(E_scalar, dx, handedness='left')

# General elliptical polarisation
#   ellipticity chi in [-pi/4, pi/4]  (0 = linear, pi/4 = circular)
#   orientation psi in [-pi/2, pi/2]  (major-axis angle)
jf_ell = la.create_elliptical_polarized(
    E_scalar, dx, ellipticity=np.pi/8, orientation=np.pi/3)
```

The elliptical factory implements the standard parameterisation

$$
\mathbf{J} = \begin{pmatrix} \cos\psi & -\sin\psi \\ \sin\psi & \cos\psi \end{pmatrix}\begin{pmatrix}\cos\chi \\ i\sin\chi\end{pmatrix},
$$

so $\chi = 0$ gives linear at angle $\psi$, $|\chi| = \pi/4$ gives
circular, and intermediate values give an ellipse whose
**minor-to-major axis ratio is $|\tan\chi|$** ($0$ for linear, $1$ for
circular), oriented at $\psi$.  Equivalently the major-to-minor
(semi-major / semi-minor) ratio is $\cot|\chi| = 1/|\tan\chi|$, which
runs from $\infty$ (a degenerate line) down to $1$ (a circle) as
$|\chi|$ grows from $0$ to $\pi/4$ — the intuitive direction for an
axial ratio that must be $\ge 1$.

### Stokes parameters and degree of polarisation

The Jones representation describes a fully coherent vector field.
For partially coherent light, one wants a *second-moment*
description: the **Stokes parameters**

$$
\begin{aligned}
S_0 &= \langle |E_x|^2 + |E_y|^2 \rangle, \\
S_1 &= \langle |E_x|^2 - |E_y|^2 \rangle, \\
S_2 &= 2 \mathrm{Re}\langle E_x E_y^\ast \rangle, \\
S_3 &= -2 \mathrm{Im}\langle E_x E_y^\ast \rangle,
\end{aligned}
$$

where $\langle\cdot\rangle$ is an ensemble average.  For a coherent
JonesField the brackets drop and the Stokes parameters become
deterministic functions of $(E_x, E_y)$.  In LumenAiry:

```python
S = la.stokes_parameters(jf)        # dict with 'S0','S1','S2','S3'
dop = la.degree_of_polarization(jf)  # sqrt(S1^2+S2^2+S3^2)/S0
psi, chi = la.polarization_ellipse(jf)  # orientation, ellipticity per pixel
```

The relationships among $(S_1, S_2, S_3)$ and $(\psi, \chi)$ are
the standard Poincaré-sphere identities

$$
\tan 2\psi = S_2 / S_1,\qquad \sin 2\chi = S_3 / \sqrt{S_1^2 + S_2^2 + S_3^2}.
$$

For a fully coherent Jones field, $S_1^2 + S_2^2 + S_3^2 = S_0^2$
everywhere — the Stokes vector is on the surface of the Poincaré
sphere — and the **degree of polarisation**
$\mathrm{DOP} = \sqrt{S_1^2 + S_2^2 + S_3^2}/S_0$ is identically 1.
Values below 1 indicate partial coherence: a *real* light source
plus its propagation through real optics will not produce DOP < 1
unless you explicitly add stochastic phases.  See
[[Physics-X-Coherence-and-Polychromatic]].

---

## 3. Vector diffraction: where scalar theory fails

We claimed in [[Physics-I-Foundations]] that the scalar
approximation drops the coupling
$\nabla(\nabla\cdot\mathbf{E})$ from the vector wave equation.
That term is small when the index varies slowly, i.e. for paraxial
beams in homogeneous media.  Two things can make it large:

1. **The wavefront curves at large angles** to the optical axis,
   so the propagation direction varies appreciably across the field.
2. **The medium varies on scales comparable to $\lambda$**, e.g.
   at a sharp interface or in a metasurface.

The first regime — high-NA focusing — is the focus of this chapter
(§4 onward).  The second is handled rigorously inside LumenAiry by
the native `rcwa_*` and `pmm_*` solvers (their own chapter — see
[[Function-Reference-RCWA]] and [[Function-Reference-PMM]]), which
solve Maxwell's equations exactly for a periodic sub-wavelength
structure; `rcwa_jones_1d` / `rcwa_jones_2d` hand you back the full
Jones matrix per order.  No external escalation is required.

### The polarisation-dependent term in the diffraction integral

The scalar Rayleigh–Sommerfeld I integral

$$
E(\mathbf{r}) = \frac{1}{i\lambda} \iint_\Sigma E(\mathbf{r}') \frac{e^{i k s}}{s} \cos\chi dS'
$$

(with $s = |\mathbf{r} - \mathbf{r}'|$ and $\chi$ the angle from
the optical axis) carries a single obliquity factor $\cos\chi$.
The vector generalisation, derived from the Stratton–Chu integral
relations, replaces $\cos\chi$ with a $3 \times 3$ **dyadic Green's
function** that mixes the transverse components of $\mathbf{E}$ and
adds a longitudinal $E_z$ contribution that scales as

$$
E_z \sim \sin\chi \cdot E_\perp.
$$

At paraxial $\chi$, $\sin\chi \ll 1$ and $E_z$ is negligible
compared to $E\_\perp$.  At $\sin\chi = \mathrm{NA}$ approaching
unity, $E_z$ becomes comparable to $E\_\perp$ — and the focal-plane
intensity acquires a polarisation-dependent shape.

### When to escalate

A rough rule (numbers are approximate; specific values assume a
uniform linear-polarised input on a clear-aperture circular pupil
with no aberrations — vortex inputs, radial polarisation, or
strongly apodised pupils shift the table by tens of percent):

| NA | $E_z / E\_\perp$ at focus | Scalar PSF error |
|---|---|---|
| 0.1 | ~0.5% | Negligible |
| 0.3 | ~5% | <1% on Strehl |
| 0.5 | ~15% | ~3% on PSF FWHM |
| 0.7 | ~25% | ~10% on focal-spot ellipticity |
| 0.9 | ~45% | Qualitatively wrong |

(`debye_wolf_psf` against `la.compute_psf` on identical pupils is
the head-to-head test.)  Roughly: above $\mathrm{NA} \approx 0.5$,
**any** quantitative imaging question — Strehl, spot size,
ellipticity, depth of focus — needs the vector calculation.  Above
$\mathrm{NA} \approx 0.7$, the *shape* of the PSF in scalar theory
is wrong (a circular pupil makes a circular Airy disk; the real
focus is elongated along the input-polarisation direction).

### Where LumenAiry stops the scalar treatment

The scalar propagators (`angular_spectrum_propagate`,
`apply_real_lens`, `apply_thin_lens`) carry no polarisation
information.  A `JonesField` propagates each component through them
independently, which is correct for free-space propagation between
paraxial planes but **drops the longitudinal $E_z$**.  If you want
$E_z$, use the high-NA path in §4 or the vectorial-HFPI path in §5.

A useful diagnostic is the **scalar–vector difference image**:
propagate the same pupil through `apply_real_lens` (scalar) and
`debye_wolf_psf` (Richards–Wolf vector), and difference the focal
intensities normalised to the same total power.  At low NA the
difference is in the noise; at high NA, the difference is
asymmetric along the input-polarisation direction and proportional
to $|E_z|^2$.

### Polarisation is the next aberration

A useful mental model: **polarisation in a high-NA imaging system
is the next aberration after geometric/wavefront defects**.  A
diffraction-limited scalar PSF assumes a converging spherical
wavefront with uniform polarisation across the pupil.  At
$\mathrm{NA} = 0.9$ the pupil polarisation rotates by tens of
degrees from chief ray to marginal ray (the bending into a
spherical converging wave rotates the local polarisation through
the geometric "obliquity" angle), and that rotation is what
generates $E_z$.

The electric field always wiggles
*perpendicular* to the ray it rides on.  At low NA every ray is
nearly parallel to the axis, so every E-vector lies flat in the focal
plane and there is no $E_z$.  At high NA the marginal rays are tipped
steeply toward the focus — picture a fan of straws all pointing at one
spot on a table: to converge there, each straw must tip *up off the
table top*, and its tip rises out of the plane.  The light's
transverse E-vector tips the same way, and the out-of-plane piece of
each tipped vector is exactly $E_z$.  Tie it to a number you can hold:
at $\mathrm{NA} = 0.9$ the worst-case (marginal-ray) tip is
$\arcsin(0.9) \approx 64^\circ$, so the marginal E-vector is tipped two
thirds of the way to vertical — no wonder $E_z$ becomes a leading
contribution at the focus.

For the same reason, *radially polarised* and *azimuthally
polarised* input beams produce qualitatively different focal
patterns at high NA — a radially polarised input has its
polarisation always pointing toward the optical axis, so the
longitudinal $E_z$ contributions add coherently on-axis and
produce a much narrower focal spot than scalar theory predicts.
This is the canonical "tighter than diffraction" focus and is
explored in the §4 worked example.

---

## 4. Richards–Wolf high-NA focal fields

The **Richards–Wolf integral** (Richards & Wolf, 1959; Proc. R.
Soc. A **253**, 358–379) is the vectorial analogue of the
Rayleigh–Sommerfeld diffraction integral, specialised to the focal
region of an aplanatic objective.  It computes the *exact* electric
field $(E_x, E_y, E_z)$ near the focus from a pupil function and a
polarisation state.

### Physical picture

An aplanatic objective converts a parallel beam in pupil space
into a converging spherical wave in image space.  Each pupil point
$(x_p, y_p)$ maps to a ray converging on the focal point at
convergence angle $\theta = \arcsin(\rho_p/f)$, where
$\rho_p = \sqrt{x_p^2 + y_p^2}$ is the pupil radius and $f$ is the
focal length.  The Abbe sine condition fixes the radial mapping;
the **aplanatic apodisation** $\sqrt{\cos\theta}$ accounts for the
solid-angle element on the Gaussian reference sphere.

Intuitively, $\sqrt{\cos\theta}$ is an energy-dilution bookkeeping
factor: a ray heading out near the rim ($\theta \to \theta\_\mathrm{max}$)
spreads the same slice of power over a steeper, larger patch of the
reference sphere, so its *intensity* is diluted by $\cos\theta$ and
its *amplitude* — what the integral carries — by the square root of
that, $\sqrt{\cos\theta}$.  One subtlety for anyone comparing this
formula to the source: the implementation samples the pupil on a
Cartesian FFT grid, where the implicit area element is $dx_p dy_p$
rather than the solid angle $d\Omega$.  Folding in the Cartesian-to-
angular Jacobian ($\propto 1/\cos\theta$) flips the *effective* pupil
weight to $1/\sqrt{\cos\theta}$ (`vector_diffraction.py:152-163`), so
the code multiplies by $1/\sqrt{\cos\theta}$, not $\sqrt{\cos\theta}$.
The two are the same physics expressed in two coordinate systems — the
$\sqrt{\cos\theta}$ above is correct for the analytic solid-angle
integral; the $1/\sqrt{\cos\theta}$ in the source is correct for the
Cartesian-FFT discretisation of it.

The local polarisation of each ray on the reference sphere is
obtained by rotating the input polarisation through the
geometric obliquity — that is, the polarisation perpendicular to
the propagation direction is preserved as the ray bends toward the
focus.  This rotation is what produces the longitudinal component
$E_z$.

### The integral

Write the pupil as $\mathbf{P}(\rho_p, \phi_p) = P(\rho_p, \phi_p) \hat{\mathbf{p}}$, where $P$ is the (complex) scalar amplitude
including any aberration and $\hat{\mathbf{p}} = (p_x, p_y)$ is the
Jones vector of the input.  At the focal plane $z = 0$, the
electric field at focal coordinate $\mathbf{r}\_f = (x_f, y_f, z_f)$
is

$$
\mathbf{E}(\mathbf{r}_f) = \frac{-i k}{2\pi f} e^{+i k f} \iint_{\Omega} P(\rho_p, \phi_p) \sqrt{\cos\theta} \hat{\mathbf{e}}(\theta, \phi_p; \hat{\mathbf{p}}) e^{i k(\sin\theta (\cos\phi_p x_f + \sin\phi_p y_f) + \cos\theta z_f)} d\Omega,
$$

where $d\Omega = \sin\theta d\theta d\phi_p$ is the
solid-angle element on the Gaussian reference sphere
$0 \le \theta \le \theta\_\mathrm{max} = \arcsin(\mathrm{NA})$,
$0 \le \phi_p < 2\pi$, and
$\hat{\mathbf{e}}(\theta, \phi_p; \hat{\mathbf{p}})$ is the
unit polarisation vector of the converging ray.  For an input
Jones vector $(p_x, p_y)$, the three components of
$\hat{\mathbf{e}}$ work out (Leutenegger et al., 2006) to

$$
\begin{aligned}
\hat{e}_x &= p_x(\cos^2\phi_p \cos\theta + \sin^2\phi_p) + p_y \cos\phi_p\sin\phi_p (\cos\theta - 1), \\
\hat{e}_y &= p_x \cos\phi_p\sin\phi_p (\cos\theta - 1) + p_y(\sin^2\phi_p \cos\theta + \cos^2\phi_p), \\
\hat{e}_z &= -p_x \cos\phi_p \sin\theta - p_y \sin\phi_p \sin\theta.
\end{aligned}
$$

These collapse to expected limits.  For $\theta \to 0$:
$\hat{\mathbf{e}} \to (p_x, p_y, 0)$, the input polarisation
unchanged (no $E_z$).  For $\mathrm{NA} \to 1$, $\theta\_\mathrm{max} \to \pi/2$, and the $\sin\theta$ factor on $\hat{e}\_z$ peaks —
$E_z$ becomes comparable in magnitude to the transverse
components.

The scalar prefactor $-ik/(2\pi f) e^{+ikf}$ deserves two
notes, because both pieces were corrected in v4.11.2 and the new form
is what the code (`vector_diffraction.py:266`) actually applies.  The
**amplitude scales as $1/f$** (so intensity as $1/f^2$): a tighter
focus concentrates the same power into a smaller spot, which is the
physically correct direction — the pre-4.11.2 $\propto f$ form had a
1 m and a 1 cm focal length disagreeing by $10^4$ in Airy peak
intensity *the wrong way*.  The on-axis phase is $e^{+ikf}$, not
$e^{-ikf}$, to match the library's $\exp(-i\omega t)/\exp(+ikz)$
forward-propagation convention (CONVENTIONS.md §7); the old
$e^{-ikf}$ left a spurious $e^{-2ikf}$ mismatch when a Richards–Wolf
focal field was coherently superposed with a reference arm.  See
Appendix A.4 for the full derivation of this prefactor.

### Numerical recipe

LumenAiry computes the integral via 2-D FFT for each $z$ plane.
The pupil is decomposed into three vectorial pupil functions
$(P_x, P_y, P_z)$ — the integrand multipliers in front of each
component of $\hat{\mathbf{e}}$ — and each is propagated to the
focal plane by an FFT:

```python
import lumenairy as la
import numpy as np

# Build a clear-aperture pupil (no aberrations)
N_p, dx_p = 256, 5e-6
wl = 0.5e-6
NA = 0.9
f = 2e-3                # short focal length -> high convergence

x_p = (np.arange(N_p) - N_p / 2) * dx_p
X_p, Y_p = np.meshgrid(x_p, x_p)
R_p = np.sqrt(X_p**2 + Y_p**2)
pupil = (R_p <= f * NA).astype(complex)

# Compute the vector focal field.
# NOTE: we do NOT pass dx_focal -- the FFT fixes the focal pitch at
# wl*f/(N_focal*dx_pupil); any user dx_focal that differs only
# relabels the axes (and triggers a RuntimeWarning), so we let the
# natural pitch stand.
Ex, Ey, Ez, x_f, y_f = la.richards_wolf_focus(
    pupil, wavelength=wl, NA=NA, f=f, dx_pupil=dx_p,
    N_focal=256,
    z_planes=[0.0],
    polarization='x')

I_total = np.abs(Ex)**2 + np.abs(Ey)**2 + np.abs(Ez)**2
```

**Focal-plane pitch is FFT-fixed.**  `richards_wolf_focus` evaluates
the integral with a 2-D FFT, and an FFT can only resolve one focal
pitch: `dx_focal_fft = wavelength * f / (N_focal * dx_pupil)`.  The
function therefore *ignores* any caller-supplied `dx_focal` and always
uses that natural pitch, emitting a `RuntimeWarning` when the value
you passed differs from it by more than a part in $10^6$ — the
`dx_focal` kwarg only relabels the output axes, it cannot change the
sampling.  (Concretely, the call above has a natural pitch
$\approx 7.8\times10^{-7}$ m, whereas the old `wl/(4*NA)` value would
be $\approx 1.4\times10^{-7}$ m — a $\sim 5.6\times$ mismatch that
would just warn and be discarded, which is why we drop the kwarg.)
For a genuinely free focal pitch — finer than the FFT grid, or
zoomed onto a region of interest — use a Bluestein / matrix-Fourier
(chirp-z) propagator instead.

The other defaults: `N_focal = N_pupil`, and `z_planes = [0.0]`
(in-focus plane only).  Pass a list of $z$ values to get a 3-D PSF
stack.  (The docstring lists `dx_focal = lambda / (4*NA)` as a
"default", but as just explained it is never the operative pitch —
it is overwritten by the FFT-natural value.)

For just the intensity, the convenience wrapper

```python
psf, x_f, y_f = la.debye_wolf_psf(
    pupil, wavelength=wl, NA=NA, f=f, dx_pupil=dx_p,
    polarization='x')
```

squares and sums the three components in one call.

### Polarisation argument

`polarization` accepts the strings `'x'`, `'y'`, `'circular'`, or
a length-2 tuple of complex amplitudes for an arbitrary Jones
vector.  Three useful presets:

| Input | Result at focus |
|---|---|
| `'x'` | Bright spot elongated along $+x$, $E_z$ has two lobes along $\pm x$. |
| `'circular'` (RHCP) | Azimuthally symmetric PSF, on-axis $E_z = 0$. |
| `(1, -1)/np.sqrt(2)` (anti-diagonal linear) | PSF elongated along the input axis. |

**When to reach for which.**  Use `'x'` or `'y'` for a quick
scalar-vs-vector sanity check (the elongation tells you immediately
that the vector terms are active); use `'circular'` when you want an
azimuthally symmetric spot with *no* polarisation-induced PSF
elongation (the two linear elongations average out); and reach for
the radial / azimuthal *decompose-and-sum* recipe only when you
specifically want the tight longitudinal focus — it is the one preset
that buys you a sub-scalar axial spot, at the cost of running the
integral twice and summing.  For radial / azimuthal polarisations, see
the worked example below.

### Worked example: Richards–Wolf focus of a radially polarised beam

Radially polarised light has its electric vector pointing radially
outward at every point in the pupil.  When focused at high NA, the
radial components on opposite sides of the pupil bend toward each
other in $E_z$ but cancel in $E\_\perp$.  The result is an
**on-axis longitudinal $E_z$ peak** that is narrower than the
scalar diffraction limit — the canonical "tight focus" of vector
beams.

```python
import numpy as np
import lumenairy as la

# Pupil parameters
N_p, dx_p = 256, 5e-6
wl = 0.5e-6
NA = 0.95
f = 2e-3

# Build a radial-polarisation pupil: E_pupil(r, phi) = A(r) * r-hat,
# decomposed onto the linear-pol basis as
#   E_pupil = A(r) cos(phi) * x-hat  +  A(r) sin(phi) * y-hat
# By linearity of the Richards-Wolf integral, we can compute the
# focal field of each linear-pol component separately and sum the
# results.  richards_wolf_focus only accepts a single uniform input
# polarisation (`polarization='x'` or 'y'), so this decompose-and-
# sum pattern is how spatially-varying polarisations are handled.
x = (np.arange(N_p) - N_p / 2) * dx_p
X, Y = np.meshgrid(x, x)
R = np.sqrt(X**2 + Y**2)
mask = (R <= f * NA)

# Radial polarisation: scalar amplitude A(r) cos(phi) and A(r) sin(phi)
phi = np.arctan2(Y, X)
pupil_x = mask * np.cos(phi)   # amplitude of x-hat component
pupil_y = mask * np.sin(phi)   # amplitude of y-hat component

# Compute focal field for each component, then sum
Ex_1, Ey_1, Ez_1, x_f, y_f = la.richards_wolf_focus(
    pupil_x.astype(complex), wavelength=wl, NA=NA, f=f,
    dx_pupil=dx_p, polarization='x')
Ex_2, Ey_2, Ez_2, _, _ = la.richards_wolf_focus(
    pupil_y.astype(complex), wavelength=wl, NA=NA, f=f,
    dx_pupil=dx_p, polarization='y')

Ex = Ex_1 + Ex_2
Ey = Ey_1 + Ey_2
Ez = Ez_1 + Ez_2

I_x = np.abs(Ex)**2
I_y = np.abs(Ey)**2
I_z = np.abs(Ez)**2

# On-axis: I_x and I_y vanish, I_z peaks
N_f = Ex.shape[0]
on_axis = (N_f // 2, N_f // 2)
print(f"On-axis I_x: {I_x[on_axis]:.2e}")
print(f"On-axis I_y: {I_y[on_axis]:.2e}")
print(f"On-axis I_z: {I_z[on_axis]:.2e}")
# Expect I_z to be the dominant on-axis contribution
```

At NA = 0.95, the radial-polarisation focal spot has a *transverse*
FWHM of $\sim 0.43\lambda$, comparable to the linear-pol transverse
FWHM of $\sim 0.5\lambda$ (Airy-like, $\sim 0.61\lambda/\mathrm{NA} \approx 0.64\lambda$ for the first dark ring; the FWHM is
narrower).  The *axial* confinement is what makes radial polarisation
unique: FWHM along $z$ drops from $\sim 2\lambda$ (linear) to
$\sim 0.4\lambda$, a ~5× tighter focal volume.  The longitudinal
$E_z$ component dominates the focal intensity by $\sim 4\times$
over the transverse — almost the inverse of the scalar prediction.

The often-quoted $0.4\lambda$ "spot" for radial polarisation refers
to the **axial** FWHM, not a sub-diffraction-limit transverse spot.
The transverse improvement is modest; the axial improvement is the
headline number.

This is the principle behind super-resolution focusing for
two-photon microscopy and high-NA laser machining.

---

## 5. Vectorial HFPI for polarised cascaded systems

> **Obliquity model.**  By default, vectorial HFPI multiplies each
> path's Jones vector by a *scalar* obliquity factor inherited from the
> scalar HFPI dipole pattern (exact to better than 1% for paraxial
> cascades, but it under-rotates $E_z$ at $\theta \gtrsim 30^\circ$
> ray-bending segments).  Rigorous transverse-plane projection of
> $\mathbf{E}\_\mathrm{in}$ onto each new direction is available as an
> opt-in: pass `vector_projection=True` to
> `apply_vector_aperture_diffraction` (see below).  For a fully
> rigorous high-NA *focus*, prefer Richards–Wolf (§4), which carries
> $E_z$ explicitly.

The Richards–Wolf integral is the right tool for the *focal region*
of an aplanatic objective.  It is not the right tool for a
**cascaded** system — say, a chain of lenses, polarisers,
waveplates, and apertures with appreciable inter-element distances.
Three reasons:

1. RW is a focal-region calculation: it assumes a converging
   spherical reference sphere just outside the focal volume, not a
   propagating beam through a multi-element system.
2. RW does not handle intermediate polarising elements; the input
   Jones vector $(p_x, p_y)$ is fixed at the pupil.
3. RW is a single-shot FFT of a vectorial pupil; it does not let
   you propagate-then-polarise-then-propagate.

For cascaded systems, LumenAiry's **vectorial Huygens–Fresnel
Path Integration** (`lumenairy.propagators.vectorial_hfpi`) is the
right hammer.  It extends the scalar HFPI (see
[[Huygens-Fresnel-Path-Integration]]) by associating a Jones
vector $(E_x, E_y)$ with every Monte-Carlo path and using a
dipole-obliquity tensor for vector-correct secondary-source
amplitudes.

### When to use vectorial HFPI

**The one-line decision rule.**  Reach for **Richards–Wolf** when you
only care about the field in a small box around *one* focus (the
pupil-to-focus single shot).  Reach for **vectorial HFPI** when
polarising elements sit at *finite distances along a multi-element
path* and you must *propagate → polarise → propagate* — RW cannot
insert an element between the pupil and the focus, HFPI can put a
waveplate anywhere along the chain.  Everything in the list below is a
special case of that distinction.

- High-NA imaging where polarisation rotates strongly across the
  focal plane.
- Cascaded diffraction with polarising elements (waveplates,
  polarisers) interleaved between apertures.
- Birefringent elements in the system that have to be modeled as
  separated path segments.

For low-NA / unpolarised scalar fields, the scalar HFPI in
`lumenairy.propagators.hfpi` is faster and equivalent.  The
vectorial overhead is roughly 2×, the cost of carrying two
complex amplitudes per path instead of one.

### The `VectorPathBundle`

The data structure mirrors the scalar `PathBundle` with one extra
field per path: the Jones vector $(E_x, E_y)$ in the lab frame.

```python
@dataclass
class VectorPathBundle:
    positions: array (N, 3)
    directions: array (N, 3)
    Ex: array (N,) complex   # Jones x in lab frame
    Ey: array (N,) complex   # Jones y in lab frame
    opl: array (N,)
    alive: array (N,) bool
```

A path advances through free space exactly as in scalar HFPI:
its position updates, its OPL accumulates, and its Jones vector
picks up the propagation phase $e^{i k \Delta\mathrm{OPL}}$
*coherently* — both $E_x$ and $E_y$ multiplied by the same scalar
phase.

A path that re-emits at a diffracting aperture obeys the
m-theory dipole rule: the new secondary-source amplitude is
weighted by $\cos\theta\_\mathrm{new}$ (obliquity) and the Jones
vector is, by default, scalar-multiplied by the same obliquity factor.
The more rigorous treatment — projecting $\mathbf{E}\_\mathrm{in}$ onto
the new direction's transverse plane

$$
\mathbf{E}_\mathrm{trans} = \mathbf{E}_\mathrm{in} - (\mathbf{E}_\mathrm{in}\cdot\hat{\boldsymbol{\rho}}) \hat{\boldsymbol{\rho}},
$$

where $\hat{\boldsymbol{\rho}}$ is the propagation unit vector — is
available via `vector_projection=True` on
`apply_vector_aperture_diffraction`.  Because a `VectorPathBundle`
stores only the two transverse components $(E_x, E_y)$, the
unrepresentable longitudinal $E_z'$ piece of the projected vector is
dropped; for a focus where $E_z$ must be carried explicitly, use
Richards–Wolf (§4) instead.

A path that enters a polarising element is the only place
polarisation mixing happens: the Jones vector is multiplied by
the element's $2 \times 2$ Jones matrix in the lab frame.

### The workflow

```python
import numpy as np
import lumenairy as la

# Source: a uniformly x-polarised plane-wave pupil
N, dx = 512, 5e-6
wl = 0.5e-6
Ex_in = np.ones((N, N), dtype=complex)
Ey_in = np.zeros((N, N), dtype=complex)

# Launch 10^6 paths from the source plane
paths = la.init_vector_paths_from_field(
    Ex_in, Ey_in, dx,
    n_paths=int(1e6),
    wavelength=wl, rng=42,
    z_input_plane=0.0)

# Step 1: free-space hop to an aperture at z = 10 mm
paths = la.propagate_vector_to_plane(paths, z_target=10e-3, wavelength=wl)

# Step 2: aperture diffraction (paths outside aperture die; survivors
#         re-emit secondary sources with obliquity-weighted amplitudes)
paths = la.apply_vector_aperture_diffraction(
    paths, aperture_radius=2e-3, shape='circular',
    wavelength=wl, rng=42)

# Step 3: free-space hop to output at z = 20 mm
paths = la.propagate_vector_to_plane(paths, z_target=20e-3, wavelength=wl)

# Step 4: bin to a grid
Ex_out, Ey_out = la.accumulate_vector_to_grid(
    paths, Ny=N, Nx=N, dx=dx, output_dtype=complex)
```

The whole pipeline is wrapped as

```python
Ex_out, Ey_out = la.propagate_vector_hfpi_freespace_aperture(
    Ex_in, Ey_in, dx,
    z_to_aperture=10e-3,
    aperture_radius=2e-3,
    z_aperture_to_output=10e-3,
    wavelength=wl,
    n_paths=int(1e6),
    rng=42)
```

for the common single-aperture case.

### Inserting polarising elements

To insert a polariser or waveplate *between* path steps, write the
per-path Jones-matrix multiply directly on the bundle:

```python
# 45-degree polariser between two propagation steps
def apply_polariser_to_paths(paths, angle):
    c, s = np.cos(angle), np.sin(angle)
    # Project Jones vectors onto transmission axis
    Ex_new = c*c * paths.Ex + c*s * paths.Ey
    Ey_new = c*s * paths.Ex + s*s * paths.Ey
    return la.VectorPathBundle(
        positions=paths.positions,
        directions=paths.directions,
        Ex=Ex_new, Ey=Ey_new,
        opl=paths.opl, alive=paths.alive)

paths = apply_polariser_to_paths(paths, angle=np.pi/4)
```

Vectorial HFPI's flexibility lets you compose any chain of Jones
matrices and propagations.  The vector physics — obliquity at
secondary sources, propagation-phase tracking, and Jones-matrix
mixing — comes for free.

### Convergence and noise

The Monte-Carlo nature of HFPI means the output is *noisy* — Jones
components $E_x, E_y$ are accumulated from a finite number of
paths, and the intensity $|E_x|^2 + |E_y|^2$ has Poisson-like
relative variance $\sim 1/\sqrt{n\_\mathrm{paths per pixel}}$.
At $10^6$ paths on a $512 \times 512$ grid, you have $\sim 4$
paths per pixel and a relative intensity noise of $\sim 50$% —
acceptable for qualitative diffraction patterns, useless for
photometric work.  Push to $10^8$ paths for 5% noise on the same
grid, or coarsen the output grid (`output_grid=(128, 128)`) for
the same noise on a coarser sampling.

The Stokes parameters and DOP of the accumulated field are
correct to leading order in $1/\sqrt{n\_\mathrm{paths}}$.  In
particular, the DOP will appear *below* unity due to shot noise
even for fully coherent inputs; this is a sampling artefact, not
true depolarisation.

---

## 6. Polarisation-aware plotting and analysis

The analysis surface for vector fields adds two diagnostic
visualisations beyond the scalar intensity-map standard.

### Stokes-parameter visualisation

`plot_stokes(jones_field)` shows the four Stokes-parameter spatial
maps in a 2×2 grid.  $S_0$ is plotted on an intensity colour scale
(`inferno`), $S_1$ / $S_2$ / $S_3$ on a divergent scale centred on
zero (`RdBu_r`), so that positive and negative excursions are
immediately distinguishable:

```python
import lumenairy as la

# After some polarisation manipulation...
fig, axes = la.plot_stokes(jf, suptitle='After waveplate stack')
```

- $S_0$ (total intensity): always positive, shows the beam
  footprint.
- $S_1$ (H minus V): positive where $E_x$ dominates, negative
  where $E_y$ does.  Constant for a uniformly polarised beam.
- $S_2$ ($+45^\circ$ vs $-45^\circ$ linear): zero unless the polarisation
  has diagonal-linear content.
- $S_3$ (circular): positive for right-circular, negative for
  left-circular, zero for linear.

A perfectly uniformly polarised beam has $|S_1|, |S_2|, |S_3|$
maps that look like the $S_0$ map scaled and signed.  Spatial
variation in any of them indicates polarisation gradients.

### Polarisation-ellipse maps

`plot_polarization_ellipses(jones_field, n_ellipses=16)` overlays
a grid of local polarisation ellipses on the intensity image:

```python
fig, ax = la.plot_polarization_ellipses(
    jf, n_ellipses=16, ellipse_scale=0.8)
```

Each ellipse drawn at grid point $(x_i, y_j)$ has its axes
orientated and scaled by the polarisation ellipse $(\psi, \chi)$
at that point.  A linearly polarised region shows up as a line
segment (degenerate ellipse with zero short axis); a circularly
polarised region as a circle; an arbitrary elliptical polarisation
as an ellipse of intermediate eccentricity.

This is the most direct visualisation of the polarisation state
across a 2-D field.  Use it whenever a Stokes map suggests
spatial variation but you want to *see* what the variation looks
like — e.g. the ellipses around a focal spot of a high-NA radially
polarised beam form a rosette pattern around the on-axis
longitudinal $E_z$ spike.

### Jones pupil

The **Jones pupil** is the spatially-resolved $2 \times 2$ Jones
matrix at the exit pupil of a system.  Mapping the input
polarisation state $(p_x, p_y)$ through the system at every pupil
coordinate $(x, y)$ gives a function

$$
\mathbf{J}_\mathrm{pupil}(x, y) = \begin{pmatrix} J_{xx}(x, y) & J_{xy}(x, y) \\ J_{yx}(x, y) & J_{yy}(x, y) \end{pmatrix},
$$

with each $J\_{ij}$ a complex 2-D scalar map.  This is the
**polarisation aberration** of the system — the analogue of the
exit-pupil OPD map for a scalar system.

LumenAiry computes the Jones pupil by probing with two orthogonal
input polarisations:

```python
def my_system(jf):
    jf.apply_real_lens(prescription, wavelength=wl)
    jf.propagate(z=0.200, wavelength=wl)
    return jf

J, dx_out, dy_out = la.compute_jones_pupil(
    my_system, N=512, dx=5e-6, wavelength=1550e-9)
# J has shape (N, N, 2, 2): J[..., 0, 0] = J_xx, etc.

fig, axes = la.plot_jones_pupil(J, dx=dx_out, dy=dy_out)
```

`compute_jones_pupil` runs `my_system` twice (once with input
$(p_x, p_y) = (1, 0)$, once with $(0, 1)$ ) and stacks the outputs
into the full Jones matrix.  `plot_jones_pupil` shows amplitude and
phase maps of the four elements in a 2×4 grid (or 2×2 if you
disable amplitude or phase plotting).

The diagonal elements $J\_{xx}, J\_{yy}$ encode the "same-polarisation"
response — for a non-polarising system, $J\_{xx} = J\_{yy}$ and they
both look like the standard scalar exit-pupil amplitude/phase
map.  The off-diagonal elements $J\_{xy}, J\_{yx}$ encode
**polarisation crosstalk** — they vanish for a non-polarising
system, and grow with each polarising element in the chain or with
the obliquity-rotation in high-NA optics.

A useful design rule of thumb: aim for $|J\_{xy}|, |J\_{yx}| \le 0.01 \cdot |J\_{xx}|$ across the working aperture for a "polarisation-
neutral" imaging system.

#### Collapsing a Jones pupil to a Stokes / DOP image

The four complex maps of $\mathbf{J}\_\mathrm{pupil}$ are the complete
polarisation transfer function, but for a quick "what does this system
do to unpolarised light?" picture you usually want a single intensity
image and a degree-of-polarisation map.  Two pure-NumPy helpers in
`lumenairy.elements.polarization` close that loop:

```python
from lumenairy.elements.polarization import (
    jones_pupil_to_stokes_unpolarized, stokes_to_dop)

# J has shape (N, N, 2, 2) -- e.g. straight from compute_jones_pupil
stokes = jones_pupil_to_stokes_unpolarized(J)   # {'S0','S1','S2','S3'}
dop    = stokes_to_dop(stokes)                  # {'DOP','DOLP','DOCP'}
```

`jones_pupil_to_stokes_unpolarized(J)` returns the output Stokes maps
for an *unpolarised* input (the Mueller-matrix first column — the
intensity average of the x-input and y-input output Stokes), under the
library's $S_3 = -2 \mathrm{Im}(E_x E_y^\ast)$ sign.  `stokes_to_dop`
then turns that Stokes dict into degree-of-polarisation (`DOP`),
degree-of-*linear*-polarisation (`DOLP`), and degree-of-*circular*-
polarisation (`DOCP`) maps.  Because both are plain NumPy, they run
without a Qt / plotting backend and feed straight into your own
imshow.  Note these helpers live in the element module, not the
top-level `la.` namespace — import them by their module path as shown.

#### A measured Jones pupil from a metasurface

The Jones pupil above is *computed* by probing an idealised model with
two input polarisations.  For a real sub-wavelength element — a
metasurface or a birefringent grating — the rigorous source of the
*per-order* Jones matrix is the native RCWA solver:
[`rcwa_jones_1d`](Function-Reference-RCWA) (a binary grating whose
ridge and groove are full $3\times3$ permittivity tensors) and
[`rcwa_jones_2d`](Function-Reference-RCWA) return the zeroth-order
$2\times2$ Jones reflection matrix in the lab $(x,y)$ basis, plus the
per-order efficiencies for $E_x$- and $E_y$-incident waves.
`jones_retardance_diattenuation` then reduces that $2\times2$ matrix to
the physically interpretable retardance and diattenuation of the
element.  In other words, §1's idealised waveplate/polariser matrices
and this section's Jones pupil are the *abstractions*; `rcwa_jones_*`
is where a metasurface's actual Jones matrix comes from.  (Take care
with one convention: the Jones family takes the **permittivity**
$\varepsilon = n^2$ as its tensor argument, whereas the scalar
`rcwa_efficiency_1d` takes the refractive **index** $n$.)

---

## See also

- [[Physics-VIII-Diffractive-Optical-Elements]] — the scalar-DOE
  treatment whose limits we extend here for polarisation-sensitive
  elements.
- [[Physics-X-Coherence-and-Polychromatic]] — what happens when the
  Jones vectors of an ensemble are partially correlated (DOP < 1).
- [[Function-Reference-Polarization]] — the full API surface for
  `JonesField`, `apply_polarizer`, `apply_polarizing_beam_splitter`,
  waveplates, Stokes and DOP helpers.
- [[Function-Reference-RCWA]] — the native rigorous coupled-wave
  solvers (`rcwa_efficiency_1d/2d`, `rcwa_jones_1d/2d`, `RCWAStack`)
  that produce the per-order Jones matrices §6 consumes.
- [[Function-Reference-PMM]] — the Polynomial Modal Method family, the
  spectral-element alternative to RCWA for the same sub-wavelength
  regime.
- [[Huygens-Fresnel-Path-Integration]] — the scalar HFPI that the
  vectorial version of §5 extends.
- [[Theory-and-Conventions]] — sign convention, Stokes ordering,
  RHCP definition, all in one page.
- `la.JonesField`, `la.apply_jones_matrix`, `la.apply_polarizer`,
  `la.apply_polarizing_beam_splitter`, `la.apply_waveplate`,
  `la.apply_half_wave_plate`,
  `la.apply_quarter_wave_plate`, `la.apply_rotator`,
  `la.create_linear_polarized`, `la.create_circular_polarized`,
  `la.create_elliptical_polarized`, `la.stokes_parameters`,
  `la.degree_of_polarization`, `la.polarization_ellipse`,
  `la.richards_wolf_focus`, `la.debye_wolf_psf`,
  `la.VectorPathBundle`, `la.init_vector_paths_from_field`,
  `la.propagate_vector_to_plane`,
  `la.apply_vector_aperture_diffraction` (with `vector_projection=`),
  `la.accumulate_vector_to_grid`,
  `la.propagate_vector_hfpi_freespace_aperture`,
  `la.compute_jones_pupil`, `la.plot_jones_pupil`,
  `la.plot_stokes`, `la.plot_polarization_ellipses`,
  `la.rcwa_jones_1d`, `la.rcwa_jones_2d`,
  `la.jones_retardance_diattenuation`.
- From `lumenairy.elements.polarization` (not top-level `la.`):
  `jones_pupil_to_stokes_unpolarized`, `stokes_to_dop`.

---

## Appendix A. Full Richards–Wolf derivation from the angular spectrum of plane waves

This appendix builds the Richards–Wolf integral of §4 from first
principles, starting at the **angular spectrum decomposition** of a
vector field.  The aim is to make every step transparent — what is
approximated, what is exact, and where the various pieces
(aplanatic apodisation, polarisation rotation, Fourier kernel)
come from.

### A.1 Angular spectrum of a vector field

In a source-free homogeneous region, each Cartesian component of
$\mathbf{E}$ satisfies the scalar Helmholtz equation, so each can
be decomposed into plane waves:

$$
E_j(\mathbf{r}) = \iint \tilde{E}_j(k_x, k_y) e^{i(k_x x + k_y y + k_z z)} dk_x dk_y,\quad k_z = \sqrt{k^2 - k_x^2 - k_y^2}.
$$

The component amplitudes $(\tilde{E}\_x, \tilde{E}\_y, \tilde{E}\_z)$
are *not* independent: the transverse-wave constraint
$\nabla\cdot\mathbf{E} = 0$ requires $\mathbf{k}\cdot\tilde{\mathbf{E}} = 0$ for each plane-wave component, so

$$
\tilde{E}_z(k_x, k_y) = -\frac{k_x \tilde{E}_x + k_y \tilde{E}_y}{k_z}.
$$

Two amplitudes plus the transversality constraint give the third
— this is where the longitudinal $E_z$ comes from at high
$(k_x, k_y)$.

### A.2 Aplanatic objective mapping

An aplanatic objective by definition obeys the **Abbe sine
condition**: a pupil point at radius $\rho_p$ maps to a ray
converging on the focus at angle $\theta$ with

$$
\sin\theta = \rho_p / f.
$$

This is the *radial* coordinate mapping.  The *angular* coordinate
$\phi$ is preserved: $\phi\_\mathrm{pupil} = \phi\_\mathrm{focal}$.

The Abbe sine condition is more than a coordinate change.  It
encodes the **energy bookkeeping** between the pupil and the
Gaussian reference sphere.  Differentiating $\rho_p = f \sin\theta$
gives $d\rho_p = f\cos\theta d\theta$, so the pupil-plane area
element is

$$
dA_\mathrm{pupil} = \rho_p d\rho_p d\phi = f^2 \sin\theta \cos\theta d\theta d\phi.
$$

The area element on the reference sphere of radius $f$ is

$$
dA_\mathrm{sphere} = f^2 \sin\theta d\theta d\phi.
$$

The ratio is $dA\_\mathrm{pupil}/dA\_\mathrm{sphere} = \cos\theta$ —
the Jacobian of the pupil-to-sphere projection.  For the *power*
density $|E|^2$ to be conserved in this projection, the *amplitude*
must carry the square root.  Hence the **aplanatic apodisation
factor**

$$
A(\theta) = \sqrt{\cos\theta}.
$$

Without it, energy would not be conserved as $\theta \to \theta\_\mathrm{max}$.  See Wolf (1959) eq. 2.14 or Born & Wolf §8.8.

### A.3 Polarisation rotation on the reference sphere

The local polarisation of each plane-wave component on the
reference sphere is the rotation of the input pupil polarisation
that **preserves the transverse-wave constraint**.  Geometrically:
the input $(p_x, p_y)$ lies in the pupil plane; the converging ray
makes angle $\theta$ with the optical axis at azimuthal angle
$\phi_p$.  The rotation that takes the pupil normal $\hat{\mathbf{z}}$
into the ray direction can be decomposed into

1. an azimuthal rotation by $-\phi_p$ around $\hat{\mathbf{z}}$,
2. a polar tilt by $\theta$ around the (rotated) $\hat{\mathbf{y}}$ axis,
3. an azimuthal counter-rotation by $+\phi_p$.

Applying this composite rotation to $(p_x, p_y, 0)$ gives a
3-vector with the three components

$$
\begin{aligned}
\hat{e}_x &= p_x(\cos^2\phi_p \cos\theta + \sin^2\phi_p) + p_y \cos\phi_p\sin\phi_p (\cos\theta - 1), \\
\hat{e}_y &= p_x \cos\phi_p\sin\phi_p (\cos\theta - 1) + p_y(\sin^2\phi_p \cos\theta + \cos^2\phi_p), \\
\hat{e}_z &= -p_x \cos\phi_p \sin\theta - p_y \sin\phi_p \sin\theta.
\end{aligned}
$$

These are the polarisation weights in the integrand of the
Richards–Wolf integral, dependent on both the input Jones vector
$(p_x, p_y)$ and the pupil position $(\theta, \phi_p)$.  The
$\sin\theta$ factor on $\hat{e}\_z$ is the geometric source of the
longitudinal component.

### A.4 Reassembling the integral

Multiplying the input pupil amplitude $P(\rho_p, \phi_p)$ by the
aplanatic apodisation $\sqrt{\cos\theta}$ and the polarisation
weights $\hat{\mathbf{e}}$, and propagating each plane-wave
component to the focal point at $\mathbf{r}\_f$ via the kernel
$e^{i\mathbf{k}\cdot\mathbf{r}\_f}$ with $\mathbf{k} = k(\sin\theta\cos\phi_p, \sin\theta\sin\phi_p, \cos\theta)$, gives

$$
\mathbf{E}(\mathbf{r}_f) = \frac{-i k}{2\pi f} e^{+i k f} \iint_{\Omega} P(\rho_p, \phi_p)\sqrt{\cos\theta} \hat{\mathbf{e}} e^{i k(\sin\theta (\cos\phi_p x_f + \sin\phi_p y_f) + \cos\theta z_f)} d\Omega.
$$

The leading $-i k / (2\pi f) e^{+i k f}$ prefactor is the Fraunhofer
constant from the objective's far-field transform, with $e^{+i k f}$
the on-axis propagation phase to the focal point (matching the
library's $\exp(-i\omega t)/\exp(+ikz)$ convention; CONVENTIONS.md §7).
Two features are worth pinning down, because both were corrected in
v4.11.2 (`vector_diffraction.py:238-269`):

- **Amplitude scales as $1/f$** (intensity $\propto 1/f^2$): a tighter
  focus packs the same power into a smaller spot.  When the angular
  integral is evaluated by FFT over a Cartesian pupil grid, the change
  of variables $(\theta,\phi) \to (k_x, k_y)$ contributes a Jacobian
  $\propto 1/(k^2\cos\theta)$, and the pupil mapping $x_p = f\sin\theta$
  gives $dk_x = (k/f) dx_p$; the two net to the $1/f$ prefactor (times
  $dx_p^2$ for the discrete FFT).  The pre-4.11.2 $\propto f$ form had a
  1 m vs 1 cm focal length disagreeing by $10^4$ in Airy-peak intensity
  *in the wrong direction*.
- **On-axis phase is $e^{+ikf}$**, not $e^{-ikf}$.  The old $e^{-ikf}$
  was opposite-sign to every other forward propagator in the library
  (`angular_spectrum_propagate`, `fresnel_propagate`, …), so a
  Richards–Wolf focal field coherently superposed with a reference arm
  picked up a spurious $e^{-2ikf}$ mismatch.

### A.5 FFT implementation

In practice the integral is computed by discretising on a 2-D
pupil grid, multiplying by the aplanatic apodisation and the
polarisation weights, and taking the 2-D FFT.  For each focal-plane
defocus $z_f$ the defocus kernel $e^{i k z_f \cos\theta}$
multiplies the pupil before transformation.  Pad or crop to the
desired focal grid resolution, and FFT.

Code path in `richards_wolf_focus`:

1. Compute angular coordinates $(\theta, \phi_p)$ from the pupil
   grid via $\sin\theta = \rho_p/f$.
2. Build the three vectorial pupil functions $P_x, P_y, P_z$ by
   multiplying $P \cdot \sqrt{\cos\theta} \cdot \hat{e}\_{x, y, z}$.
3. For each $z_f$, multiply by the defocus kernel and 2-D FFT
   each component to get $(E_x, E_y, E_z)$ at the focal plane.

The grid spacing of the focal-plane output is fixed by the FFT at
$\lambda f / (N\_\mathrm{focal} \cdot dx\_\mathrm{pupil})$ (the
standard FFT pixel-pitch relation).  As noted in §4, a caller-supplied
`dx_focal` cannot override this — it only relabels the output axes
(and warns via `RuntimeWarning` when it disagrees); for a genuinely
free focal pitch use a Bluestein / matrix-Fourier propagator.

### A.6 Validity

The Richards–Wolf integral is **exact** within the assumptions
above.  The approximations are:

- **Debye approximation**: the integration domain is the angular
  range $[0, \theta\_\mathrm{max}]$ of the converging beam, not the
  full $4\pi$ sphere of all directions.  This is exact for an
  ideal aplanatic objective and a perfectly absorbing exterior;
  for a real objective with stray reflections, the missing
  $4\pi - \Omega\_\mathrm{aperture}$ contributions are usually
  negligible.
- **Aplanatic Abbe sine condition**: real high-NA objectives may
  deviate from this by a few percent at the edge of the field;
  for off-axis aberrations one uses a generalised vectorial
  diffraction integral with a position-dependent reference sphere.
  Richards–Wolf as implemented covers the on-axis aberrated case
  exactly (encode the aberration in the pupil amplitude $P$); for
  off-axis vector aberration the literature (e.g. Foreman et al.,
  J. Mod. Opt. **55**, 2008) gives the necessary extensions.
- **Scalar pupil**: $P(\rho_p, \phi_p)$ is treated as a scalar
  amplitude (with an externally-fixed Jones vector $(p_x, p_y)$ ).
  For a *spatially* polarised pupil (radial, azimuthal, vortex),
  decompose into the $x$- and $y$-polarised components and sum the
  two RW calculations (see the §4 worked example).
