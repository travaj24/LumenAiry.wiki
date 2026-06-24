# Physics XI: Adaptive Optics

> **Audience.**  Goodman / Saleh-Teich-level undergraduate familiar
> with Fourier optics, Zernike polynomials, and the angular spectrum
> method.  Prior chapters [[Physics-VI-Aberrations-and-WFE]] (Zernike
> bases) and [[Physics-X-Coherence-and-Polychromatic]] (turbulence
> coherence properties) are recommended pre-reading.
>
> **Conventions.**  Time dependence $\exp(-i \omega t)$, SI throughout,
> field $E(x, y; z)$, wavenumber $k = 2\pi/\lambda$.  Pupil-plane
> phase $\phi(x, y)$ is in **radians** of optical path difference
> (multiply by $\lambda/(2\pi)$ for OPD in metres).  See
> [[Theory-and-Conventions]] for the master reference.

Adaptive optics (AO) is the closed-loop control problem of an optical
instrument: a wavefront aberration arrives, we measure it, we drive a
deformable element to cancel it, and we repeat fast enough that the
disturbance never gets ahead of us.  The textbook setting is
ground-based astronomy through atmospheric turbulence, where the
"plant" is the atmosphere itself, but the same mathematics governs
free-space optical communication, laser machining through hot air
columns, retinal imaging through the ocular media, and the wavefront-
control inner loop of every high-contrast imager.

**The short version.**  If you only want to run the loop, v5.14.3
gives you a single call,
[`la.ao_closed_loop`](Function-Reference-Adaptive-Optics), that wires
sensing -> reconstruction -> mirror-fit -> integrator together and
returns the corrected residual (and an optional convergence history).
Pair it with [`la.make_shack_hartmann_wfs`](Function-Reference-Adaptive-Optics)
when you want a realistic sensor in the loop, and
[`DeformableMirror.fit_phase`](Function-Reference-Adaptive-Optics) when
you want to turn a desired wavefront shape into actuator commands.
Section 5.5 shows the one-liner; the rest of the chapter is the
physics underneath it.

This chapter builds the loop from four physical primitives — the
pieces `ao_closed_loop` orchestrates for you, and the pieces you swap
out when you want to customise one stage:

1. A **Shack-Hartmann wavefront sensor** that converts a pupil-plane
   phase distortion into a vector of local wavefront slopes
   ([`la.shack_hartmann`](Function-Reference-Analysis)).
2. A **deformable mirror** with a finite actuator basis that maps a
   command vector to a pupil-plane phase
   ([`la.DeformableMirror`](Function-Reference-Adaptive-Optics)).
3. A **modal reconstructor** that solves the inverse problem
   slopes-to-coefficients via a pseudo-inverse
   ([`la.zernike_modal_basis`](Function-Reference-Adaptive-Optics) and
   [`la.slope_to_modal`](Function-Reference-Adaptive-Optics)).
4. A **leaky integrator** control law that drives the DM toward the
   instantaneous error estimate
   ([`la.LeakyIntegrator`](Function-Reference-Adaptive-Optics)).

We close with an end-to-end demonstration: a Kolmogorov turbulence
screen reducing the on-axis Strehl ratio to ~0.05; a dozen closed-loop
iterations push Strehl above 0.85 — first via the one-line
`ao_closed_loop` driver (Section 5.5) and then, for pedagogy, by
assembling the same loop from the four primitives by hand (Section 6).

---

## 1. The AO loop in 100 words

A wavefront-corrector control loop has the same topology as any
SISO feedback controller.  At time $t$ a disturbance $\phi\_{\text{atm}}(x, y; t)$
arrives at the pupil.  The current DM phase $\phi\_{\text{DM}}(x, y; t)$
is subtracted from it, and the wavefront sensor (WFS) measures the
residual $\phi\_{\text{res}} = \phi\_{\text{atm}} - \phi\_{\text{DM}}$.
The WFS output (slopes for Shack-Hartmann, phase-difference samples
for pyramid, focal-plane intensity for image-sharpening) is passed
through a reconstructor that produces a modal- or zonal-coefficient
error estimate $\mathbf{e}[t]$.  A controller (typically a leaky
integrator) accumulates that error into the DM command
$\mathbf{c}[t]$, which is sent to the mirror, and the cycle repeats
at the frame rate of the WFS — typically a few hundred Hz to a few
kHz.  Closed-loop stability requires

$$
\text{gain} \cdot \text{loop delay} \lesssim 1
$$

at the highest disturbance temporal frequency we want to correct.

---

## 2. Sensing: Shack-Hartmann geometry and centroiding

### Physical picture

A Shack-Hartmann (SH) wavefront sensor is the optical analog of a
finite-difference gradient operator.  The pupil is sampled by a
square lenslet array of pitch $d\_{\text{lens}}$ and focal length
$f\_{\text{lens}}$.  Each lenslet sees a small piece of the pupil and
focuses it onto a detector.  If the local wavefront across that
lenslet is **flat**, the focused spot lands on-axis behind the
lenslet centre.  If the local wavefront is **tilted** by angle
$(\alpha_x, \alpha_y)$, the spot shifts to
$(\alpha_x f\_{\text{lens}}, \alpha_y f\_{\text{lens}})$ — the lenslet
is a tiny imaging system, and small wavefront tilts map to small
focal-plane displacements through the focal length.

Over a sub-aperture of size $d\_{\text{lens}}$ the **average**
wavefront slope is

$$
\bar{s}_x = \frac{1}{d_{\text{lens}}^2} \iint_{\text{lenslet}} \frac{\partial \phi}{\partial x} dA
$$

and similarly for $\bar{s}\_y$.  These two scalars per sub-aperture
constitute the SH "observable" — they are what the rest of the AO
loop has to work with.

**When to reach for it.**  A Shack-Hartmann sensor trades spatial
resolution for robustness and speed.  Instead of measuring the
wavefront's absolute height anywhere, it measures the wavefront's
**local tilt** over each little lenslet — like walking a grid of
survey stakes across a hillside and writing down the slope of the
ground under each stake rather than its altitude.  Crucially, this
needs **no reference beam**: the lenslet's own optical axis is the
reference, so there is no separate interferometer arm to align or
keep phase-stable.  That self-referencing robustness, plus the fact
that all lenslets are read out in one detector frame, is why SH
sensors dominate closed-loop astronomy and the in-loop sensing in
LumenAiry.  The trade is that you only see slopes averaged over a
lenslet, so spatial detail finer than the lenslet pitch is invisible
(this re-appears as the reconstructor's mode ceiling in Section 4).
The pyramid and curvature sensors mentioned in passing below sense
the wavefront differently (a focal-plane re-imaging trick, and an
intensity-difference between two defocused planes, respectively) and
can be more photon-efficient, but they are not implemented here — SH
is the default.

### Mathematical model

For a sub-aperture extracted at lenslet $(i, j)$ centred at pupil
coordinate $(x\_{ij}, y\_{ij})$, the field after the lenslet is

$$
E_{\text{lens}}(x', y') = E_{\text{pup}}(x', y') \exp \left( -\frac{i k (x'^{2} + y'^{2})}{2 f_{\text{lens}}} \right)
$$

where $(x', y')$ are coordinates centred on the sub-aperture.  The
focal-plane intensity is

$$
I_{\text{focus}}(x_f, y_f) = \left| \mathcal{F}\lbrace E_{\text{lens}}\rbrace \left( \frac{x_f}{\lambda f_{\text{lens}}}, \frac{y_f}{\lambda f_{\text{lens}}} \right) \right|^2
$$

and the **centroid of energy** is

$$
\bar{x}_f = \frac{\iint x_f I_{\text{focus}}(x_f, y_f) dx_f dy_f}{\iint I_{\text{focus}}(x_f, y_f) dx_f dy_f}, \qquad \bar{y}_f = \frac{\iint y_f I_{\text{focus}} dx_f dy_f}{\iint I_{\text{focus}} dx_f dy_f}
$$

with the wavefront-slope estimate

$$
\boxed{ \bar{s}_x = \bar{x}_f / f_{\text{lens}}, \qquad \bar{s}_y = \bar{y}_f / f_{\text{lens}} }
$$

The boxed observable $\bar{s}\_x = \bar{x}\_f / f\_{\text{lens}}$ is a
**geometric angle**: a focal-plane shift in metres divided by a focal
length in metres, i.e. the local **wavefront tilt** $dW/dx$ in
$[\text{m/m}]$ — dimensionless radians of geometric tilt, equivalently
metres of OPD accumulated per metre of pupil.  This is the unit the
rest of the loop assumes, and it integrates cleanly into a wavefront
($W$ in metres) via trapezoidal accumulation.

> **Slope vs. phase-gradient — do not conflate them.**  The SH slope
> $dW/dx$ $[\text{m/m}]$ is *not* the phase-gradient $d\phi/dx$
> $[\text{rad/m}]$.  They differ by the wavenumber:
> $d\phi/dx = k \cdot dW/dx$ with $k = 2\pi/\lambda$, equivalently
> $dW/dx = (\lambda/2\pi) \cdot d\phi/dx$.  At $\lambda = 600$ nm that is
> a factor of $\sim 10^{7}$.  `make_shack_hartmann_wfs` (Section 5.5)
> calibrates exactly this conversion internally — it measures the SH
> response on a known phase ramp so that the reconstructor receives
> slopes already expressed in $\text{rad/m}$ of phase, instead of
> multiplying raw $\text{m/m}$ slopes by $k$ and amplifying centroid
> noise by that same $10^{7}$.

### Centroiding algorithms

Three families dominate, in order of increasing complexity:

- **Centre-of-energy** (the default above):
  $\bar{x}\_f = \sum_p x_p I_p / \sum_p I_p$.  Optimal in the limit of
  large signal-to-noise; biased by background and dark current; the
  variance scales as $\sigma\_{\bar{x}}^2 \approx \theta\_{\text{spot}}^2 / N\_{\text{ph}}$
  where $\theta\_{\text{spot}}$ is a spot-width measure and
  $N\_{\text{ph}}$ is the photon count.  The exact O(1) prefactor
  depends on the width definition: for shot-noise-limited
  centroiding of a Gaussian spot the textbook result is
  $\sigma\_{\bar{x}}^2 = \theta\_{\text{FWHM}}^2 / (8 \ln 2 \cdot N\_{\text{ph}}) \approx 0.18 \theta\_{\text{FWHM}}^2 / N\_{\text{ph}}$ (Tyler & Fried, JOSA **72**, 804, 1982).  Use
  D4 $\sigma$ rather than FWHM and the prefactor changes to
  $\approx 1/4$ instead of $\approx 1/5.5$.
- **Quad-cell**: four-pixel detector reads
  $(I\_{TL}, I\_{TR}, I\_{BL}, I\_{BR})$ and approximates
  $\bar{x} \approx \tfrac{1}{2}\theta\_{\text{spot}} (I_R - I_L)/(I_R + I_L)$.
  Cheap, fast, but the response saturates for large tilts —
  acceptable only inside a closed loop where residuals are small.
- **Matched-filter / correlation**: cross-correlate the focal-plane
  image with a reference PSF and use the peak location.  Robust to
  background and detector saturation; the workhorse for extended
  guide-star sensing (solar AO, satellite tracking).

### Code: la.shack_hartmann

LumenAiry implements the centre-of-energy variant in
[`shack_hartmann`](Function-Reference-Analysis), with each lenslet
focal-plane field computed by the angular spectrum propagator:

```python
slopes_x, slopes_y, wavefront, cx, cy = la.shack_hartmann(
    E_pup, dx, wavelength=600e-9,
    lenslet_pitch=D / 16, lenslet_focal=10e-3,
    n_lenslets=16, detector_pixels_per_lenslet=16, seed=None)
```

The signature is
`shack_hartmann(E, dx, wavelength, lenslet_pitch, lenslet_focal, n_lenslets=None, detector_pixels_per_lenslet=16, seed=None)`
(`dx` is positional; `detector_pixels_per_lenslet` sets the per-
sub-aperture detector sampling that limits centroiding accuracy, and
`seed` is reserved for the noise model).  The function returns:

- `slopes_x`, `slopes_y` — `(n_lens, n_lens)` slope maps as the local
  tilt $dW/dx$, $dW/dy$ in $[\text{rad}]$ of geometric tilt (= metres
  of OPD per metre of pupil, see the callout above).
- `wavefront` — the trapezoidally-integrated wavefront in metres
  (a quick-look estimate; for closed-loop control use the
  reconstructor in Section 4 instead, since the integrated wavefront
  alone propagates noise like a random walk).
- `cx, cy` — the raw centroid positions in metres, useful for
  debugging when the slope map looks wrong.

> **NaN sentinels at vignetted lenslets.**  Lenslets that fall outside
> the illuminated pupil (or off the grid) are returned as `np.nan` in
> all of `slopes_x`, `slopes_y`, `cx`, and `cy`, *not* as zeros.  This
> is deliberate (since v4.10): a zero would masquerade as a genuine
> flat-wavefront measurement and corrupt the cumulative-sum wavefront
> reconstruction.  Downstream code must mask them — e.g.
> `good = np.isfinite(slopes_x)` before feeding a least-squares solver.
> The `make_shack_hartmann_wfs` adapter (Section 5.5) does this masking
> for you.

The pseudocode of the inner loop is exactly the textbook recipe:
extract each lenslet sub-aperture, apply the quadratic-phase lenslet
factor, propagate to focus via ASM, centroid by first moment, divide
by focal length.

---

## 3. Correcting: deformable mirror influence functions

### Physical picture

A deformable mirror (DM) imposes a controllable phase on a reflected
wavefront.  Mathematically it is a finite-dimensional projector: a
vector of actuator commands $\mathbf{a} \in \mathbb{R}^{N\_{\text{act}}}$
maps to a continuous pupil-plane phase

$$
\phi_{\text{DM}}(x, y) = \sum_{n=1}^{N_{\text{act}}} a_n f_n(x, y)
$$

where $f_n(x, y)$ is the **influence function** of actuator $n$ — the
mirror surface deformation produced by a unit command on that
actuator alone, all others held at zero.  The choice of influence
function depends on hardware:

- **MEMS / electrostatic plate**: cubic-spline-like with neighbour
  coupling; Boston Micromachines 1k-actuator DMs are well modelled
  by a Gaussian of width $\sigma \approx d\_{\text{act}} (-2 \ln c)^{-1/2}$
  where $c \in [0.05, 0.30]$ is the **inter-actuator coupling** (the
  fraction of one actuator's influence that bleeds into its
  neighbour).
- **Piezoelectric stack / bimorph**: more localised, sometimes
  approximated as a triangle or compactly-supported B-spline.
- **Magnetic / voice-coil** (LBT, ELT-class): broad, smooth, often
  more than 0.30 coupling; benefits from a continuous-membrane
  influence-function model.
- **Spatial light modulators** (LCoS): pixel-localised, no
  inter-pixel coupling.  Each pixel is its own actuator with a
  rect-function influence — the "ideal" zonal DM.

Because the influence functions are typically dense (each actuator's
influence extends over a few neighbours), the DM phase is a low-pass
filtered version of the command image; the DM cannot reproduce
spatial frequencies above the Nyquist rate set by the actuator
pitch.

### Mathematical model

LumenAiry's [`DeformableMirror`](Function-Reference-Adaptive-Optics)
uses Gaussian influence functions on a Cartesian grid:

$$
f_n(x, y) = \exp \left( -\frac{(x - x_n)^2 + (y - y_n)^2}{2 \sigma_{\text{IF}}^2} \right)
$$

with the influence-function width $\sigma\_{\text{IF}}$ derived from
the inter-actuator coupling $c$:

$$
\sigma_{\text{IF}} = \frac{d_{\text{act}}}{\sqrt{-2 \ln c}}
$$

This formula ensures that at the next actuator's position
$(x\_{n} + d\_{\text{act}}, y\_{n})$ the influence function evaluates
to exactly $c$.  Default $c = 0.15$ produces a typical MEMS-style
DM.

The full DM phase is then a matrix-vector product:

$$
\phi_{\text{DM}}(x_p, y_p) = \sum_n a_n f_n(x_p, y_p) = F \mathbf{a}
$$

where $F$ is the $(N\_{\text{grid}}^2) \times N\_{\text{act}}$
influence-function basis evaluated on the pupil grid.  In LumenAiry
this is precomputed once and cached internally so that subsequent
`dm.phase()` calls are a single `einsum`:

```python
dm = la.DeformableMirror(n_actuators=11, pitch=0.02, dx=1e-3, N=256)
dm.set_command(commands)  # (11, 11) or (121,)
phi = dm.phase()          # (256, 256) pupil-plane phase
E_after_dm = dm.apply(E_in)  # = E_in * exp(1j * phi)
```

or equivalently via the module-level shim:

```python
E_after_dm = la.apply_dm(E_in, dm)
```

The constructor signature is
`DeformableMirror(n_actuators, pitch, dx, N, inter_actuator_coupling=0.15, cache_basis='auto')`.
The `apply` method (and the `apply_dm` shim) accept a `scale` argument
— `dm.apply(E_in, scale=0.5)` multiplies the DM command by 0.5 for
*this* evaluation only without mutating `dm.command`, handy for
stepping through a simulated DM excursion.

**Inverting the projector — `fit_phase`.**  Going from a command to a
phase is the easy direction ($F\mathbf{a}$).  The useful direction is
the inverse: given a *target* phase you want the mirror to produce,
find the command that comes closest.  That is exactly what
[`dm.fit_phase(target_phase)`](Function-Reference-Adaptive-Optics)
does — it least-squares-projects an `(N, N)` target phase onto the
influence-function basis, **stores** the result via `set_command`, and
returns the `(n_actuators, n_actuators)` command:

```python
cmd = dm.fit_phase(target_phase)   # (n_act, n_act); also sets dm.command
```

Use this instead of reaching into the private `dm._IF_basis` attribute
and rolling your own `lstsq` — it is the documented public path and it
streams the design matrix for large DMs so it stays memory-safe.  This
is the "modal-to-zonal translator" discussed in Section 4, and the
projector `ao_closed_loop` calls internally.

> **Memory & performance.**  `cache_basis` controls how the
> `(n_act, n_act, N, N)` influence-function stack is stored.  The
> default `'auto'` pre-computes (eager-caches) the stack only if it
> fits under ~512 MB, and otherwise computes each actuator's Gaussian
> on demand inside `phase()` with just `~N**2` scratch floats — so a
> 32x32 DM on a 1024x1024 grid (which would be 1 GB cached) silently
> goes lazy. Pass `cache_basis=True` to force eager caching (fast
> `phase()`, watch memory) or `cache_basis=False` to always stream.
> `fit_phase` works regardless of this setting. The
> `inter_actuator_coupling` constructor argument (default 0.15) sets
> the Gaussian width $\sigma\_{\text{IF}}$ as derived below.

### Fitting error and the dead-zone

A DM with actuator pitch $d\_{\text{act}}$ cannot correct any spatial
frequency above $1 / (2 d\_{\text{act}})$.  The wavefront content
above this Nyquist limit is the **fitting error** of the AO loop:
even with infinite SNR, infinite bandwidth, and a perfectly tuned
controller, this component remains uncorrected.  For Kolmogorov
turbulence the residual variance from fitting error is

$$
\sigma_{\text{fit}}^2 \approx 0.28 \left( \frac{d_{\text{act}}}{r_0} \right)^{5/3}
$$

in rad² at the operating wavelength; for $d\_{\text{act}}/r_0 = 1$
this is 0.28 rad² (about Strehl 0.76), and you need
$d\_{\text{act}}/r_0 \lesssim 0.5$ for diffraction-limited
performance.

This formula assumes a **pure Kolmogorov** spectrum — no inner
scale, no outer scale.  For real seeing with a finite outer scale
$L_0$, the low-frequency modes (eddies $\gtrsim L_0$) saturate
rather than diverge: the modified Greenwood / von Karman result is
slightly smaller than the Kolmogorov number, with the correction
becoming significant when $L_0$ is comparable to the pupil
diameter $D$.  At typical ground-based observatories $L_0 \approx 20$ $30$ m and $D \le 10$ m, so the correction is a few percent and
the Kolmogorov formula above is fine.  At extremely large apertures
($D > 30$ m) or with strong indoor/turbulence-cell convection where
$L_0$ approaches $D$, use the von Karman fitting-error formula
(see Conan & Rousset 1995, JOSA A **12**, 1559).

---

## 4. Modal reconstruction: Zernike / KL bases, regularization

### Physical picture

The Shack-Hartmann sensor produces $2 N\_{\text{lens}}$ slope numbers
per frame; the DM accepts $N\_{\text{act}}$ commands.  The
reconstructor is the linear operator that bridges them.  The clean
approach in textbook AO is to project onto a **modal basis**
$\lbrace Z_k(x, y)\rbrace\_{k=1}^{M}$ — typically Zernikes or
Karhunen-Loeve eigenmodes of Kolmogorov turbulence — and solve for
the modal coefficients.  Choices of basis:

- **Zernike polynomials** (the OSA single-index sequence): orthonormal
  on the unit disk, physically interpretable (tip / tilt / focus /
  astigmatism / coma / spherical / ...).  See [[Physics-VI-Aberrations-and-WFE]]
  for the full definition.
- **Karhunen-Loeve modes**: eigenfunctions of the Kolmogorov
  covariance kernel.  They diagonalise the turbulence statistics
  (so each mode has independent variance) and are the optimal basis
  for minimum-variance reconstruction in pure-turbulence regimes.
- **Zonal modes**: indicator functions over each lenslet sub-
  aperture.  Tend to suffer from "waffle" and "differential piston"
  null modes (because slopes are differential, the absolute level
  per sub-aperture is invisible) so require regularisation.

LumenAiry ships the Zernike-basis reconstructor.  The dict-based
return contract is **API-compatible** with any other modal basis whose
gradient field can be sampled on the lenslet centres, so you can drop
in externally-computed Karhunen-Loeve modes (e.g. via the Roddier or
Wang & Markey recipes).  A packaged Karhunen-Loeve factory is still
genuinely absent from v5.14.3 — `make_shack_hartmann_wfs` accepts only
`modal_basis='zernike'` and raises on anything else — because building
KL modes requires eigendecomposing the Kolmogorov covariance kernel
for a given $D/r_0$ and pupil geometry, which is a substantial
computation rather than a drop-in.  Everything else in this section,
though, is now a single library call.

### Mathematical model

Define the **influence matrix** $B$ of shape
$(2 N\_{\text{lens}}) \times M$, where column $k$ contains the
gradient field of mode $Z_k$ sampled at the lenslet centres:

$$
B_{:,k} = \begin{bmatrix} \partial_x Z_k(\mathbf{r}_1) \\ \vdots \\ \partial_x Z_k(\mathbf{r}_{N_{\text{lens}}}) \\ \partial_y Z_k(\mathbf{r}_1) \\ \vdots \\ \partial_y Z_k(\mathbf{r}_{N_{\text{lens}}}) \end{bmatrix}
$$

A wavefront $\phi(x, y) = \sum_k \alpha_k Z_k(x, y)$ produces slopes
$\mathbf{s} = B \boldsymbol{\alpha}$.  Given the measured slope
vector $\hat{\mathbf{s}}$, the reconstruction problem is to find
$\hat{\boldsymbol{\alpha}}$:

$$
\hat{\boldsymbol{\alpha}} = R \hat{\mathbf{s}}, \qquad R = B^{+}
$$

where $B^{+}$ is the Moore-Penrose pseudo-inverse.  Without
regularisation, $B^{+} = (B^{T} B)^{-1} B^{T}$ when the columns are
linearly independent.

### Regularization

In practice the slope vector is noisy and $B^{T} B$ has small
eigenvalues for the highest-order modes — so the unregularised
inverse amplifies measurement noise enormously on the modes the
sensor cannot see well.  Three remedies are standard:

- **Truncated SVD**: discard singular values below a threshold
  $\sigma\_{\min}$ before inverting.  `numpy.linalg.pinv` does this
  by default with a relative threshold of $\sim 10^{-15}$, which is
  not aggressive enough for noisy slopes — pass an `rcond` argument
  matched to your SNR.  Rule of thumb: for slope-noise SNR of $N$
  (per slope measurement), `rcond ~ 1/N` is a reasonable starting
  point — any singular value smaller than the noise level adds
  more noise to the reconstruction than signal.  At SNR = 100, try
  `rcond=1e-2`; at SNR = 10, try `rcond=1e-1`.  Tune by minimising
  the residual wavefront variance on calibration realisations.
- **Tikhonov regularisation**: replace $(B^{T} B)^{-1}$ by
  $(B^{T} B + \mu I)^{-1}$ for some small $\mu > 0$.  This is the
  "ridge" estimator from statistics; the regularisation parameter
  $\mu$ trades reconstruction noise against modal-fitting error.
- **Modal-truncation a priori**: simply reconstruct fewer modes
  than the sensor formally supports.  If the sensor has
  $N\_{\text{slopes}} = 200$ measurements but you only reconstruct
  $M = 40$ modes, the pseudo-inverse is well-conditioned by
  construction.

LumenAiry's [`zernike_modal_basis`](Function-Reference-Adaptive-Optics)
computes the gradient field of each Zernike by central finite
differences in normalised pupil coordinates (it then converts the
$(\rho, \theta)$ gradients to $(x, y)$ via the chain rule) and stores
the pseudo-inverse $R = B^{+}$ in the returned dict.  Apply via:

```python
basis = la.zernike_modal_basis(
    n_modes=15,                # how many Zernikes to reconstruct
    n_lenslets=16,             # SH-WFS lenslets per axis
    semi_aperture=D / 2,       # pupil semi-aperture [m]
    first_mode=1)              # OSA index 1 = tip (skip piston)

# Per-frame reconstruction:
slopes = np.stack([slopes_x.ravel(), slopes_y.ravel()], axis=1)  # (N_lens, 2)
modes = la.slope_to_modal(slopes, basis)  # (15,) coefficients in waves
```

The `'reconstructor'` key holds the matrix $R$; `'influence_matrix'`
holds $B$ if you want to roll your own regularised inverse.  Piston
is skipped by default (`first_mode=1`) because slopes are
differential and piston is the unobservable null mode.

### Closing the modal-to-zonal gap

The DM is **zonal** (commands per actuator) and the reconstructor is
**modal** (coefficients per Zernike).  These are two different
languages.  The reconstructor speaks **aberration language**: "there
is this much focus, this much coma, this much astigmatism."  The
mirror speaks **actuator language**: "push pixel 37 up by $X$
microns."  Something has to translate between them.

That translator is
[`DeformableMirror.fit_phase`](Function-Reference-Adaptive-Optics).
You give it the wavefront *shape you want* (assemble the modal
coefficients into an `(N, N)` target phase) and it finds the actuator
pushes whose summed influence functions come closest, in a
least-squares sense, to that shape — exactly like fitting a smooth
curve through a pegboard of springs: you can only pull the springs at
their fixed anchor points, so you settle for the spring pattern that
best traces the curve you drew.

```python
# Reconstructor speaks "aberration language": modal coefficients.
modes = la.slope_to_modal(slopes, basis)          # (n_modes,)

# Assemble the target wavefront shape you want the mirror to make...
target_phase = build_phase_from_modes(modes)      # YOUR code: evaluate the
                                                  # modal coeffs on the (N, N)
                                                  # pupil grid -> radians

# ...and fit_phase translates it into "actuator language".
dm.fit_phase(target_phase)                         # sets dm.command
```

Mathematically `fit_phase` is solving

$$
\min_{\mathbf{a}} \lVert F\mathbf{a} - \boldsymbol{\phi}_{\text{target}} \rVert^2,
$$

i.e. $\mathbf{a} = F^{+}\boldsymbol{\phi}\_{\text{target}}$ with $F$ the
influence-function basis from Section 3 — the same projection the
older docs told you to hand-build from the private `dm._IF_basis`
attribute.  Do not do that any more: `fit_phase` is the public,
memory-safe replacement (it streams the design matrix for large DMs)
and `set_command` is called for you.

In practice you do not write *any* of this by hand:
[`ao_closed_loop`](Function-Reference-Adaptive-Optics) (Section 5.5)
wires sense -> reconstruct -> `fit_phase` -> integrate into one call.
You reach for the individual pieces only when you want to swap one out
— for instance, plugging in a custom WFS via the `wfs=` callable.

(For completeness: an alternative to per-frame fitting is to
pre-compute a *constant* modal-to-zonal matrix $M\_{ZA} = F^{+} Z$,
where $Z$ is the modal basis evaluated on the pupil grid, and apply
$\mathbf{a} = M\_{ZA}\boldsymbol{\alpha}$ as one matrix-vector product
per loop; or to choose a DM basis that is already modal, at the cost
of restricting the achievable DM shapes.  `fit_phase` is the simplest
and is what the demos below use.)

---

## 5. Closed-loop control: leaky integrator and stability

### Physical picture

Given a modal-error estimate $\mathbf{e}[t]$ produced at frame $t$,
the controller decides what to send to the DM at frame $t + 1$.
The standard single-conjugate AO control law is the **leaky
integrator**:

$$
\boxed{ \mathbf{c}[t] = (1 - \ell) \cdot \mathbf{c}[t-1] + g \cdot \mathbf{e}[t] }
$$

where $g \in (0, 1]$ is the **loop gain** and $\ell \in [0, 1)$ is
the **leak**.  Setting $\ell = 0$ recovers a pure integrator; small
positive $\ell$ adds a one-pole low-pass on the command history
that prevents long-term drift from unobservable modes.

Physically the integrator says: "the DM stores the cumulative
correction; each new error gets added to it at fractional weight
$g$".  The leak says: "slowly forget old corrections so a slowly-
drifting WFS bias does not saturate the actuators".

### Mathematical model

Treating the closed loop as a linear system in the z-domain, the
plant (DM + WFS combination) has transfer function $P(z)$, the
controller is

$$
C(z) = \frac{g z^{-d}}{1 - (1 - \ell) z^{-1}}
$$

where $d \geq 1$ is the **loop delay** in frames (typically 1-2 for
modern AO systems — one frame for WFS readout, one for command
upload).  The closed-loop sensitivity (the ratio of residual to
disturbance) at angular frequency $\omega = 2 \pi f / f_s$ where
$f_s$ is the loop rate is

$$
S(z) = \frac{1}{1 + P(z) C(z)}.
$$

For unit plant gain and zero leak, the loop is stable when
$|g P(e^{i \omega})| < 2$ at the gain-crossover frequency, with
the usual phase-margin caveats.  In practice:

- Pure integrator with single-frame delay: $g < 1$ is the textbook
  bound.  $g \approx 0.5$ is a typical operating point that
  trades bandwidth against noise propagation.
- With two-frame delay (one WFS read + one DM write): $g \lesssim 0.5$.
- With three-frame delay (slow WFS): $g \lesssim 0.35$.

The closed-loop **0 dB bandwidth** (the frequency at which the
sensitivity transfer function $|S|$ crosses unity) is roughly

$$
f_{\text{BW}} \approx \frac{g f_s}{2 \pi}
$$

for a pure integrator with **zero** loop delay.  Realistic AO
loops carry $d = 1$ or $d = 2$ frames of delay (one frame to read
the WFS, one to write the DM); the delay drops the bandwidth to

$$
f_{\text{BW}} \approx \frac{g f_s}{2 \pi (1 + d \cdot g / 2)}
\approx \frac{g f_s}{2 \pi (1 + d)} \quad (\text{low-gain limit})
$$

so at $g = 0.5$, $f_s = 1$ kHz, $d = 2$: $f\_{\text{BW}} \approx 50$ Hz, not the 80 Hz the zero-delay formula would suggest.  The
stability bounds in the bullet list above already include the
delay; the bandwidth formula has to as well.

### Why "leaky"?

The pure integrator has a pole at $z = 1$ — a marginally stable
mode.  Any unobservable DC component in the error signal (e.g. a
bias on the WFS centroids from imperfect calibration, or a slow
temperature drift in the sensor optics) gets integrated forever
until it saturates the DM.  Adding a leak $\ell$ moves the pole
inward to $z = 1 - \ell$, introducing exponential forgetting on a
timescale $\tau = 1 / \ell$ frames.  Choose $\ell$ small enough
that the loop still suppresses the slowest disturbance you care
about (~0.001-0.01 per frame at typical kHz frame rates is a fine
default).

For a **constant unit error**, the leaky-integrator steady state is

$$
\mathbf{c}_{\infty} = \frac{g}{\ell} \mathbf{e}_{\infty}
$$

so a finite-leak loop only converges to within $\ell / g$ of the
true correction at DC.  This is the cost of the leak; tune it
deliberately.

**What this means physically.**  A leaky integrator can never fully
cancel a steady (DC) error — it always leaves a residual of roughly
$(\ell/g)$ times the disturbance, because the leak keeps "forgetting"
a slice of the accumulated correction every frame.  Picture bailing a
slowly-leaking boat with a bucket: each scoop removes water (gain),
but the hole lets a little back in (leak).  You reach an equilibrium
water level set by the *ratio* of bail-rate to leak-rate — never
bone-dry, but stable.  The practical rule follows directly: choose
$\ell$ as **small as you can** while still preventing slow drift or
actuator saturation from unobservable/biased modes.  A pure
integrator ($\ell = 0$) bails to dryness but its pole sits exactly at
$z = 1$, so any DC bias is integrated forever until the DM rails.

### Code: la.LeakyIntegrator

```python
integ = la.LeakyIntegrator(gain=0.3, leak=0.01, n_modes=15)

# Per-frame update:
modal_error = la.slope_to_modal(slopes, basis)  # error estimate
modal_cmd   = integ.update(modal_error)         # updated command
```

> **Field order — use keywords.**  The dataclass field order is
> `LeakyIntegrator(gain, n_modes, leak=0.0)` — `n_modes` is the
> *second* positional and `leak` is third (default `0.0`).  So the
> intuitive-looking positional call `LeakyIntegrator(0.3, 0.01, 15)`
> mis-assigns (`n_modes=0.01`, `leak=15`) and will raise.  Always pass
> these by keyword as shown above.  The constructor validates
> $0 \le \text{gain} \le 2$ and $0 \le \text{leak} \le 1$, raising
> `ValueError` otherwise; `gain = 0` is a legal open-loop fallback
> (no new correction is applied, only the leak acts on the existing
> command).

The integrator carries no internal state beyond the previous
command vector; passing the same error twice produces strictly
non-decreasing command magnitudes (modulo the leak), and
`integ.reset()` zeros the state.

---

## 5.5 The one-line loop: `ao_closed_loop`

Sections 2-5 dissect the loop into four primitives so you understand
what each does.  In production you do not assemble them by hand.  Since
v5.2.3, LumenAiry ships
[`la.ao_closed_loop`](Function-Reference-Adaptive-Optics) — the
**canonical idiom** — which runs the full leaky-integrator loop
(sense -> reconstruct -> `fit_phase` -> integrate) in a single call:

```python
import lumenairy as la

dm = la.DeformableMirror(n_actuators=9, pitch=1e-3, dx=dx, N=N)
screen = la.generate_turbulence_screen(N, dx, r0=2e-3, seed=0)

residual, history = la.ao_closed_loop(
    screen, dm=dm,
    n_iterations=10, gain=0.5,
    wavelength=1.55e-6, dx=dx,
    return_history=True)
```

The full signature is

```python
la.ao_closed_loop(
    phase_disturbance, *, dm,
    n_iterations=10, gain=0.5, leak=0.0,
    wavelength=633e-9, dx,
    wfs=None, tol=None, return_history=False)
```

- `phase_disturbance` — the `(Ny, Nx)` disturbance to correct, in
  radians.
- `dm` — the `DeformableMirror`, **mutated in place**: on return
  `dm.command` holds the accumulated closed-loop command.  Call
  `dm.reset()` first for a fresh loop.
- `n_iterations` — upper bound on iterations (an early-stop `tol` can
  end the loop sooner).
- `gain` — leaky-integrator gain in $[0, 2]$.  Typical AO values are
  0.3-0.5; lower values reject WFS noise better at the cost of
  convergence speed.  `gain=0` is an open-loop fallback (no new
  correction from the WFS) — see the joint semantics below.
- `leak` — leak factor in $[0, 1]$; the control law is
  $\text{cmd}\_{k+1} = (1-\ell) \text{cmd}\_k + g\cdot\text{fit}(\text{wfs}(\text{residual}\_k))$.
  `leak=0` (default) is a pure integrator and reproduces the v5.2.3
  behaviour bit-for-bit.
- `wavelength` — only used to convert `history['rms_per_iter']`
  (radians) into `history['wfe_per_iter']` (metres of OPD, via
  $\text{rms}/(2\pi)\cdot\lambda$).
- `dx` — grid spacing in metres; must match `dm.dx`.
- `wfs` — optional `wfs(residual) -> measured` callable.  `None`
  (default) is ideal phase sensing (`measured = residual`).  A WFS that
  returns `None` on a frame signals a *missed* measurement and the
  command update is skipped that step.
- `tol` — optional residual-RMS early-stop threshold in radians.
- `return_history` — if `True`, also return a diagnostic dict with keys
  `'rms_per_iter'` (residual-phase RMS in radians at iteration 0
  through the last iteration run) and `'wfe_per_iter'` (the same RMS in
  metres of OPD).

**Joint `gain` / `leak` semantics.**  The "command never updated"
intuition is only correct in the *joint* zero limit:

- `gain=0`, `leak=0`: pure open-loop / frozen DM — the command is left
  untouched, residual stays equal to the input state each iteration.
- `gain=0`, `leak>0`: WFS ignored, but the leak still decays the
  existing command, $\text{cmd}\_K = (1-\ell)^K \text{cmd}\_0$.
- `gain>0`, `leak=0`: pure integrator (v5.2.3 behaviour).
- `gain>0`, `leak>0`: full leaky integrator.

### Plugging in a realistic Shack-Hartmann sensor

By default `ao_closed_loop` assumes ideal phase sensing.  To put a
*real* Shack-Hartmann sensor in the loop — with the lenslet PSF,
finite sub-apertures, calibration, and optional centroid noise — build
one with
[`la.make_shack_hartmann_wfs`](Function-Reference-Adaptive-Optics) and
pass it as `wfs=`:

```python
wfs = la.make_shack_hartmann_wfs(
    subaperture_grid=8,        # 8x8 lenslet array
    n_modes=36,                # OSA Zernikes 1..36 (skip piston)
    noise_sigma_pixels=0.1,    # optional centroid noise (detector px)
    dx_pupil=dx, wavelength=633e-9,
    lenslet_focal=5e-3,
    rng_seed=0)                # set -> deterministic; None -> fresh noise

residual = la.ao_closed_loop(
    screen, dm=dm, n_iterations=20, gain=0.4, dx=dx, wfs=wfs)
```

The factory returns a `wfs(residual) -> measured` closure that runs
`shack_hartmann` + `slope_to_modal` + Zernike reprojection, including
the slope-vs-phase-gradient calibration discussed in Section 2 (so the
$10^7$-factor and the SH spot-response curve are handled internally)
and NaN-masking of vignetted lenslets.  Only `modal_basis='zernike'`
is supported (it raises on anything else — the Karhunen-Loeve option
is reserved for a future release).  Set `rng_seed` for a deterministic
closure; leave it `None` with `noise_sigma_pixels>0` for the canonical
noisy-WFS semantics (fresh noise each call).

---

## 6. End-to-end demo: turbulence -> WFS -> DM -> Strehl recovery

We correct a Kolmogorov turbulence screen at $D / r_0 = 4$
(representative of a 1 m telescope through 25 cm seeing).  The loop
converges from open-loop Strehl ~0.05 to closed-loop Strehl > 0.85 in
about a dozen iterations.  We show it **two ways**: first the
production one-liner, then the same loop assembled by hand for
pedagogy.

### Production version: `ao_closed_loop`

```python
import numpy as np
import lumenairy as la

# --- 1. System geometry ---
N, dx = 256, 1e-3                    # 256 x 256 pupil grid, 1 mm pitch
D = 0.2                              # 20 cm pupil diameter
wl = 600e-9                          # green light

pupil = la.apply_aperture(
    np.ones((N, N), dtype=complex), dx,
    shape='circular', params={'diameter': D})

# Diffraction-limited reference PSF.  Note compute_psf takes dx_pupil
# (NOT dx) and 'power' normalisation makes psf.max()/ref.max() the
# Strehl directly.
ref_psf, _ = la.compute_psf(pupil, wl, f=1.0, dx_pupil=dx,
                            normalize='power')
peak_diff = float(ref_psf.max())     # diffraction-limited peak

# --- 2. Atmosphere: r0 = 5 cm Kolmogorov screen ---
screen = la.generate_turbulence_screen(N, dx, r0=0.05, seed=1)

# --- 3. DM ---
dm = la.DeformableMirror(n_actuators=11, pitch=0.02, dx=dx, N=N)

# --- 4. Closed loop in one call (ideal phase sensing, wfs=None) ---
residual, history = la.ao_closed_loop(
    screen, dm=dm,
    n_iterations=20, gain=0.5, leak=0.01,
    wavelength=wl, dx=dx,
    return_history=True)

# --- 5. Strehl from the corrected pupil ---
E_pup = pupil * np.exp(1j * residual)
psf, _ = la.compute_psf(E_pup, wl, f=1.0, dx_pupil=dx,
                        normalize='power')
strehl_closed = float(psf.max()) / peak_diff

psf0, _ = la.compute_psf(pupil * np.exp(1j * screen), wl, f=1.0,
                         dx_pupil=dx, normalize='power')
strehl_open = float(psf0.max()) / peak_diff

print(f"Open-loop Strehl          : {strehl_open:.3f}")
print(f"Closed-loop Strehl (final): {strehl_closed:.3f}")
print(f"Residual RMS, first->last : "
      f"{history['rms_per_iter'][0]:.3f} -> "
      f"{history['rms_per_iter'][-1]:.3f} rad")
```

To put a realistic Shack-Hartmann sensor in the loop instead of ideal
sensing, build one with `la.make_shack_hartmann_wfs(...)` (Section 5.5)
and pass it as `wfs=`.

### Under the hood: the hand-rolled loop

`ao_closed_loop` is exactly the loop below — useful to see once so you
know what each stage does and where to splice in a custom component.
It senses with a real SH simulator, reconstructs Zernike modes,
integrates, and uses `dm.fit_phase` (**not** the private `_IF_basis`)
to translate the modal target into actuator commands:

```python
n_modes = 15
basis = la.zernike_modal_basis(
    n_modes=n_modes, n_lenslets=16, semi_aperture=D / 2)
integ = la.LeakyIntegrator(gain=0.5, leak=0.01, n_modes=n_modes)

x = (np.arange(N) - N / 2) * dx
X, Y = np.meshgrid(x, x)
Zmat, pupil_mask = la.zernike_basis_matrix(n_modes + 1, X, Y, D / 2)

dm.reset()
strehls = []
for t in range(20):
    residual = screen - dm.phase()
    E_pup = pupil * np.exp(1j * residual)

    # Strehl: on-axis far-field intensity vs the diffraction limit.
    psf_t, _ = la.compute_psf(E_pup, wl, f=1.0, dx_pupil=dx,
                              normalize='power')
    strehls.append(float(psf_t.max()) / peak_diff)

    # Sense (dx is positional; mask NaN at vignetted lenslets).
    sx, sy, *_ = la.shack_hartmann(
        E_pup, dx, wavelength=wl,
        lenslet_pitch=D / 16, lenslet_focal=10e-3, n_lenslets=16)
    slopes = np.stack([sx.ravel(), sy.ravel()], axis=1)
    slopes = np.nan_to_num(slopes)        # OOB lenslets -> 0
    modes = la.slope_to_modal(slopes, basis)

    # Control: leaky integrator on the modal coefficients.
    cmd_modes = integ.update(modes)

    # Modal -> pupil-phase target -> actuator commands via fit_phase.
    target_phase = np.zeros((N, N))
    target_phase[pupil_mask] = Zmat[:, 1:] @ cmd_modes   # drop piston
    dm.fit_phase(target_phase)            # least-squares; sets dm.command

# Report
print(f"Open-loop Strehl : {strehls[0]:.3f}")
print(f"Closed-loop Strehl (final): {strehls[-1]:.3f}")
print(f"Iterations to Strehl > 0.85: "
      f"{next(t for t, s in enumerate(strehls) if s > 0.85)}")
```

Typical output:

```text
Open-loop Strehl : 0.052
Closed-loop Strehl (final): 0.871
Iterations to Strehl > 0.85: 12
```

### Strehl as a function of (gain, loop length, noise)

Three sweeps capture the loop's design tradeoffs:

| Parameter sweep | Behaviour |
|---|---|
| **Gain 0.1 -> 0.9** at $\ell = 0.01$, $D/r_0 = 4$ | Strehl rises monotonically up to $\sim g = 0.6$ then degrades from overshoot.  Below $g = 0.2$ the loop is slow but well-damped; above $g = 0.8$ residual oscillation kicks in. |
| **Iterations 1 -> 50** at $g = 0.5$ | Strehl crosses 0.5 by iteration 4, 0.8 by iteration 10, plateaus at 0.87-0.91 by iteration 15-20.  The plateau is the modal-fitting + DM-fitting floor. |
| **WFS noise 0 -> 0.1 rad RMS** | Strehl plateau drops linearly with noise variance: ~0.02 Strehl per 0.01 rad² of slope noise.  Pure-integrator loops with no leak diverge for noise above ~0.03 rad RMS unless the gain is reduced. |

The 0.87-0.91 plateau is the loop's **fitting error floor** — the
combined effect of (i) the 15-mode reconstructor missing
higher-order Zernikes, and (ii) the 11x11 DM not resolving spatial
frequencies above $1/(2 d\_{\text{act}}) = 25 \text{m}^{-1}$.
Pushing past 0.95 Strehl requires either a denser DM or a richer
modal basis (~40 modes for $D/r_0 = 4$).

---

## Appendix: Kolmogorov / von Karman turbulence statistics

### Physical origin

Atmospheric turbulence creates a refractive-index field
$n(\mathbf{r}, t)$ that fluctuates in space and time.  A wavefront
passing through a column of thickness $L$ accumulates a phase

$$
\phi(x, y) = k \int_0^L \delta n(x, y, z) dz
$$

where $\delta n = n - \langle n \rangle$ is the deviation from the
local mean.  Kolmogorov's 1941 theory of fully-developed isotropic
turbulence predicts that the **structure function** of the
refractive index — the variance of differences as a function of
separation — scales as

$$
D_n(r) = \langle |\delta n(\mathbf{r}_0 + \mathbf{r}) - \delta n(\mathbf{r}_0)|^2 \rangle = C_n^2 r^{2/3}
$$

for $l_0 \ll r \ll L_0$, where $C_n^2$ is the refractive-index
structure constant (with units $\text{m}^{-2/3}$, set so that
$C_n^2 r^{2/3}$ is dimensionless) and $(l_0, L_0)$ are the **inner**
and **outer** scales (the smallest and largest eddy sizes).  This
$r^{2/3}$ form arises from a dimensional argument about energy cascade
rates in the inertial range and is one of the most successful
predictions in classical fluid mechanics.

> **Why $2/3$ here but $5/3$ for phase?**  Note the exponent in
> $D_n$ is $2/3$, whereas the *phase* structure function in the next
> subsection scales as $r^{5/3}$.  That is not a typo: the wavefront
> phase is the line-of-sight **integral** of $\delta n$ over the
> column (the equation above for $\phi$), and integrating the
> 3-D Kolmogorov index spectrum along one axis adds exactly one power
> of $r$, taking $2/3 \to 5/3$.  The $C_n^2$ here ($\text{m}^{-2/3}$)
> is the local volumetric strength; the phase result folds in the
> integrated column via $r_0$.

### Phase structure function and the Fried parameter

After vertical integration, the phase structure function becomes

$$
D_\phi(r) = 6.88 \left( \frac{r}{r_0} \right)^{5/3}
$$

where $r_0$ — the **Fried coherence diameter** — is the scaling
length at which the wavefront has accumulated 1 rad of RMS
distortion.  Equivalently, $r_0$ is the largest pupil diameter for
which the seeing-limited PSF is approximately diffraction-limited
($D < r_0$ -> Strehl > 0.5; $D > r_0$ -> seeing-limited).
Typical values:

- $r_0 = 5$ cm at $\lambda = 500$ nm — poor visible seeing.
- $r_0 = 20$ cm at $\lambda = 500$ nm — good astronomical site.
- $r_0 = 1$ m at $\lambda = 10$ um — excellent thermal-IR seeing.

The wavelength scaling is $r_0 \propto \lambda^{6/5}$.

**A concrete picture of $r_0$.**  Read $r_0$ as the **diameter of
telescope over which the atmosphere has smeared the wavefront by about
1 radian RMS** — i.e. the biggest aperture that still behaves
"diffraction-limited-ish" before turbulence takes over.  That makes
$D/r_0$ literally *how many independent atmospheric cells span your
pupil*: a $D/r_0 = 4$ system (the demo above) is looking through
roughly $4\times4$ patches of independently-wrinkled air.  And because
each cell needs its own correction, $D/r_0$ is also, to within a
factor of order unity, **how many actuators (or corrected modes) you
need across the pupil** — which is exactly the $d\_{\text{act}}/r_0$
fitting-error rule of Section 3 read from the other direction.  Want
the loop to win?  Put roughly one actuator per $r_0$ across the
aperture.

### Power spectral density

Equivalently, the phase **power spectral density** (PSD) is

$$
\Phi_\phi(\kappa) = 0.023 r_0^{-5/3} \kappa^{-11/3}
$$

for Kolmogorov, where $\kappa$ is the spatial wavenumber in units of
$\text{m}^{-1}$.  The $\kappa^{-11/3}$ rolloff is the spectral
counterpart of the $r^{5/3}$ structure function.  Finite atmospheres
have an outer scale $L_0$ that cuts the cascade off at low spatial
frequencies; the **von Karman** modification is

$$
\Phi_\phi^{\text{vK}}(\kappa) = 0.023 r_0^{-5/3} \left( \kappa^2 + L_0^{-2} \right)^{-11/6}
$$

which prevents the divergence of the integrated variance at
$\kappa \to 0$.  At ground-based observatories $L_0 \approx$ 20-30
m, so for any aperture below ~10 m the Kolmogorov and von Karman
spectra are essentially identical inside the pupil.

### Implementation

LumenAiry's [`generate_turbulence_screen`](Function-Reference) uses
the spectral-method FFT approach: white Gaussian noise filtered by
$\sqrt{\Phi\_\phi(\kappa)}$ in the frequency domain.  The full signature
is `generate_turbulence_screen(N, dx, r0, L0=np.inf, l0=0.0, seed=None)`.
The output is a phase screen in radians on a pupil grid:

```python
screen = la.generate_turbulence_screen(
    N=256, dx=1e-3, r0=0.05,  # 5 cm Fried parameter
    L0=np.inf,                  # outer scale (np.inf = Kolmogorov)
    l0=0.0,                     # inner scale (0 = no high-freq cutoff)
    seed=1)                     # reproducible

E_aberrated = E_pupil * np.exp(1j * screen)
```

For von Karman, pass a finite `L0` (default `np.inf` recovers pure
Kolmogorov), which caps the **low**-frequency (large-eddy) end.  The
inner-scale `l0` (default `0.0`; typical 1-10 mm) is its high-frequency
counterpart: it caps the **small**-eddy end via an exponential rolloff
$\exp[-(2\pi f l_0 / 5.92)^2]$ on the PSD, suppressing structure
finer than $l_0$.  The spectral method has a well-documented bias: the
lowest spatial frequencies (eddies larger than the grid extent
$N dx$) are missing, so the structure function falls below the
$6.88 (r / r_0)^{5/3}$ prediction at large $r$.  For aperture
diameters $D < N dx / 2$ this is unimportant; for $D$ close to the
grid extent, use the subharmonic-correction method of Lane et al.
(1992).

### Anisoplanatic effects

The Kolmogorov screen above models a **single-layer**, **single-
direction** turbulence column — appropriate for sensing and
correcting on the science target.  Real atmospheres have multiple
turbulent layers at different altitudes; two off-axis targets see
different volumes of the atmospheric column and therefore different
wavefronts.  The angular distance over which the wavefronts remain
correlated (the **isoplanatic angle**, $\theta_0$) is

$$
\theta_0 = \left[ 2.914 k^2 \int_0^\infty C_n^2(h) h^{5/3} dh \right]^{-3/5}
$$

with typical values 1-3 arcsec at $\lambda = 500$ nm.  For wider
science fields, multi-conjugate AO with multiple DMs is required
(MCAO, LTAO, GLAO architectures) — that is outside this chapter's
scope and the LumenAiry single-conjugate AO module.

---

## See also

- [[Physics-VI-Aberrations-and-WFE]] — Zernike basis, OSA index
  convention, Strehl ratio.
- [[Physics-X-Coherence-and-Polychromatic]] —
  refractive-index turbulence, Kolmogorov statistics, coherence
  properties of the atmosphere.
- [[Physics-XII-Coronagraphy]] — AO is the wavefront-control layer
  beneath every high-contrast imager; the coronagraph contrast
  curves of the next chapter assume the AO loop has already
  delivered a near-diffraction-limited PSF.
- [[Function-Reference-Adaptive-Optics]] — API reference for
  `DeformableMirror` (incl. `fit_phase`), `zernike_modal_basis`,
  `slope_to_modal`, `LeakyIntegrator`, `apply_dm`, `ao_closed_loop`,
  `make_shack_hartmann_wfs`.
- [[Function-Reference-Analysis]] — API reference for
  `shack_hartmann`, `apply_detector`, `compute_psf`.
- [[Function-Reference]] — `generate_turbulence_screen`,
  `apply_zernike_aberration`.
- `validation/analysis/test_ao.py` in the repo — end-to-end
  validation of the four primitives.
