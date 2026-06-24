# Physics III - Free-Space Propagation

> *This is the long chapter.  Free-space diffraction is the single
> most-called family of operations in any wave-optics simulation, and
> the choice of propagator usually matters more than the choice of
> grid size.  We start at the decision tree, walk the propagator
> family from the exact (ASM, Rayleigh-Sommerfeld) through the paraxial
> (Fresnel, Fraunhofer) to the **scalable** and **arbitrary-grid**
> variants, and end at the `propagate()` dispatcher that wires them
> all together.  Cross-reference Goodman Ch.3-4 and Saleh-Teich Ch.4
> if you want a parallel textbook treatment.*

For the sign convention (`exp(-iωt)`), the grid convention
(square `(Ny, Nx)` with the centre at index `(N//2, N//2)`), and
the units (everything SI metres), see [[Physics-I-Foundations]] and
[[Theory-and-Conventions]].  Throughout this chapter
`E(x, y; z)` is a complex 2-D field on a centred grid of pitch
`dx`, `k = 2π/λ`, and the spatial-frequency variables conjugate to
`(x, y)` are `(k_x, k_y)` (or `(f_x, f_y) = (k_x, k_y)/(2π)`).

---

## 1. Choosing a propagator: the decision tree

Every diffraction formula in the family is a numerical approximation
to the same scalar wave equation

$$\nabla^2 E + k^2 E = 0,$$

specialised to "propagate this transverse field on plane $z=0$ to
plane $z=z_0$".  What differs is **what you approximate, where you
sample, and how well your discrete grid carries the wave**.  Three
dimensionless ratios decide the regime.

### 1.1 The three numbers that matter

**Fresnel number.**  For a field with characteristic transverse
scale $a$ (beam waist, aperture radius, or $L/2$ where $L = N \cdot dx$
is the grid extent), the Fresnel number is

$$F = \frac{a^2}{\lambda z}.$$

Physically, $F$ counts the number of Fresnel zones that fit inside
the aperture as seen from the observation point.  $F \gg 1$ is the
**near field** (geometric shadow of the aperture survives);
$F \sim 1$ is the **transition / classical Fresnel** regime
(visible fringes inside the geometric shadow);
$F \ll 1$ is the **far field / Fraunhofer** regime (the field has
become the Fourier transform of the aperture).

**Discrete-grid Fresnel ratio.**  The grid imposes a *second*
threshold that does not appear in textbook diffraction:

$$Q = \frac{z \lambda}{N dx^2} = \frac{\lambda z}{L dx}.$$

This is the ratio of the natural Fresnel pixel
$\lambda z/(N dx)$ to the input pitch `dx`.  When $Q < 1$, the plain ASM
transfer function is sampled with at least one cycle per pixel and
the algorithm is well-conditioned.  When $Q > 1$, the chirp

$$e^{i k z} \sqrt{1 - (\lambda f_x)^2 - (\lambda f_y)^2}$$

aliases on the grid:
adjacent transfer-function pixels differ by more than $\pi$ radians,
and the inverse FFT folds high-`f` components back into the
support of the field.  This is the regime where you need either
**band-limited ASM** (Matsushima-Shimobaba 2009) or **Scalable ASM**
(Heintzmann-Loetgering-Wechsler 2023).

*Intuition* — $Q$ is a sampling-budget gauge.  Of the three numbers
$Q$ is the most abstract, so picture it this way.  The ASM transfer
function is a chirp whose phase winds faster and faster toward the
spectrum edge; $Q$ measures how many $2\pi$ twists fall between two
adjacent FFT pixels at the worst (band-limit) edge.  $Q < 1$ means
under one twist per pixel - the grid can follow the chirp, like a
camera fast enough to freeze a spinning wheel.  $Q > 1$ means the
chirp out-runs the pixel grid and the wheel appears to spin
backwards (aliasing): high-frequency content folds back as fake
low-frequency rings.  Doubling $N$ or halving $z$ both buy you
sampling headroom and push $Q$ down - which is exactly the lever the
band-limit mask, SAS padding, and grid-zero-padding all pull.

**Talbot length.**  For a periodic input of period $d$, the field
self-images at integer multiples of

$$z_T = \frac{2 d^2}{\lambda}.$$

If you're propagating a grating, DOE, or a periodic phase mask and
your distance is comparable to $z_T$, beware: ASM will reproduce the
self-image exactly, but any anti-alias mask that clips the harmonics
of $1/d$ will visibly degrade the Talbot revival.  In that case
disable `bandlimit` (after verifying the field is well-contained on
the grid) or move to Rayleigh-Sommerfeld.

### 1.2 Sampling: when does plain ASM alias?

The discrete ASM transfer function is

$$H(f_x, f_y; z) = \exp \left(i k z \sqrt{1 - (\lambda f_x)^2 - (\lambda f_y)^2}\right),$$

sampled on the FFT
grid with pitch $\Delta f = 1/(N dx)$.  Two adjacent samples differ
in phase by approximately

$$
\Delta\phi \approx \left|\frac{\partial \phi}{\partial f_x}\right|\Delta f
 = \frac{2\pi z \lambda f_x}{N dx \sqrt{1 - (\lambda f_x)^2 - (\lambda f_y)^2}}.
$$

At the Nyquist edge $\lambda f_x \to 1$ this blows up, but the
*physical* support of a band-limited field at distance $z$ is the
cone $|f_x|, |f_y| < L / (2 \lambda z)$ (Matsushima-Shimobaba's
rectangular criterion).  Substituting that bandlimit edge into
the $\Delta\phi$ chain above, the worst-case sample-to-sample
phase jump on the bandlimit edge is

$$\Delta\phi_{\max} \sim \frac{2\pi \cdot L}{2 N dx} = \frac{\pi L}{N dx} \sim \pi\quad\text{when}\quad N dx^2 \gtrsim \lambda z,$$

(using $f_x = L/(2\lambda z)$ at the bandlimit edge so the
factor of 2 in the cone width converts the leading $2\pi$ into
$\pi$ at the threshold).  In short, ASM is *exactly* fine for
$Q \lesssim 1$ and aliases for $Q > 1$.
This is the threshold that drives the `bandlimit=True` default on
`la.angular_spectrum_propagate` and the existence of SAS for
$Q \gg 1$.

### 1.3 The decision tree

```mermaid
graph TD
  A[Have prescription?<br/>lens / aperture / DOE]
  A -->|Yes| P[Use chapter IV/VIII propagators<br/>maslov / gbd / hfpi / hf]
  A -->|No, just E_in + z| B{Fresnel number<br/>F = a^2/lambda*z}
  B -->|F < 0.1<br/>far field| C[fraunhofer_propagate]
  B -->|otherwise| D{Grid ratio<br/>Q = z*lambda/N*dx^2}
  D -->|Q <= 1<br/>well-sampled| E{Need arbitrary<br/>output grid?}
  D -->|Q > 1<br/>aliased ASM kernel| F{Need to preserve<br/>input grid?}
  E -->|No| G[angular_spectrum_propagate]
  E -->|Yes| H[angular_spectrum_propagate_mft]
  F -->|No, paraxial OK| I[scalable_angular_spectrum_propagate]
  F -->|Yes, near-field strict| J[rayleigh_sommerfeld_propagate]
  B -->|F ~ 0.1-3 AND<br/>z*N*dx^2 stable<br/>AND can resample| K[fresnel_propagate<br/>or fresnel_propagate_mft]
  G --> Z[Have a strong carrier tilt?<br/>angular_spectrum_propagate_tilted]
```

In words:

- **No prescription + far field** ($F < 0.1$): one FFT,
  `la.fraunhofer_propagate`.  Output grid is `dx_out = λz/(N·dx)`.
- **No prescription + near/intermediate + well-sampled ASM
  kernel** ($Q \lesssim 1$): `la.angular_spectrum_propagate`.  Output
  grid is the *input grid* (a property no other propagator in this
  chapter has).
- **No prescription + ASM aliases** ($Q \gtrsim 1$):
  `la.scalable_angular_spectrum_propagate` for paraxial-friendly
  fields (its output pitch is `λz/(pad·N·dx)`, so the beam fits even
  after long propagation), or `la.rayleigh_sommerfeld_propagate` if
  you need the exact Green's function in the near field without any
  paraxial assumption.
- **Anywhere you want an arbitrary output grid** (zoom into the
  Airy core; sample an off-axis PSF; coronagraph dark-hole):
  swap the `_propagate` for the `_mft` variant.
- **Strong carrier tilt** (off-axis beam centred away from
  $(f_x, f_y) = 0$): `la.angular_spectrum_propagate_tilted`
  demodulates the carrier first so the band-limit window covers the
  beam's actual support instead of the on-axis baseband.

The dispatcher `la.propagate(E, z=..., method='auto')` encodes
exactly this tree for the no-prescription branch.  Section 9 unpacks
its actual logic.  The prescription branch hands off to
[[Physics-IV-Lenses-and-Refraction]] and
[[Physics-VIII-Diffractive-Optical-Elements]].

### Regimes the tree does not address explicitly

Three regimes fall outside the simple tree above and need a
manual choice:

* **Rectangular grids** ($N_y \neq N_x$, $dy \neq dx$).  Each
  axis has its own $Q_y$ and $Q_x$; the dispatcher uses the
  larger of $N_y, N_x$ as the conservative bound.  If your
  beam is strongly anisotropic, evaluate per-axis $Q$ manually
  and consider running the MFT variants with explicit
  $dx\_\text{out}$ on each axis.

* **Tilted *and* far field** (large carrier *and* $F < 0.1$).
  `angular_spectrum_propagate_tilted` carries the demodulated
  baseband; you can chain it with `fraunhofer_propagate` on
  the demodulated field and re-modulate at the output.  Plain
  `fraunhofer_propagate` on a tilted input wraps the carrier
  off the grid.

* **Periodic-input near a Talbot revival.**  When the input is
  a grating of period $d$ and $z$ is comparable to
  $z_T = 2 d^2 / \lambda$ (§1.1), the bandlimit can clip the
  Talbot harmonics.  Disable `bandlimit` (after verifying the
  field is well-contained on the grid) or use Rayleigh-
  Sommerfeld with `bandlimit=False`.

### 1.4 What this chapter assumes you've internalised

- Plane-wave decomposition: $E(x, y) = \iint \tilde E(f_x, f_y) e^{i 2\pi (f_x x + f_y y)} df_x df_y$.
- The FFT delivers samples of $\tilde E$ on a discrete grid of pitch
  $\Delta f = 1/(N dx)$, *centred* by `fftshift`.
- Forward FFT carries $e^{-i 2\pi f x}$ kernel in NumPy's convention,
  i.e. the sign convention that pairs with our `exp(-iωt)` time
  factor so that a plane wave with positive $k_x$ has positive $f_x$
  in the spectrum.

If any of this feels shaky, return to Saleh-Teich Ch.4 or Goodman
Ch.2-3 before continuing.

---

## 2. Angular Spectrum Method (ASM): exact band-limited propagation

### Physical picture

A monochromatic field on a plane can always be written as a
superposition of plane waves, each of which propagates independently.
A plane wave with transverse wave-vector $(k_x, k_y)$ has the
longitudinal component

$$k_z(k_x, k_y) = \sqrt{k^2 - k_x^2 - k_y^2}$$

(real for $k_x^2 + k_y^2 < k^2$, imaginary above - the **evanescent**
modes).  Propagating that one plane wave by distance $z$ multiplies
it by $e^{i k_z z}$.  The Angular Spectrum Method does this for
every plane wave at once via the FFT.

This is **exact** within scalar diffraction theory.  No paraxial
approximation, no Fresnel approximation, no small-angle assumption.
It handles a 0.1 degree tilt and a 60 degree marginal ray with equal
fidelity.  The only fundamental limit is grid sampling: the FFT only
sees plane waves with $|f\_{x,y}| < 1/(2 dx)$, so you must choose
`dx` fine enough to resolve the highest spatial frequencies you care
about.

### Mathematical model

Let $\tilde E(f_x, f_y) = \mathcal F\lbrace E(x, y; 0)\rbrace$ be the Fourier
transform of the input field, and define the transfer function

$$\boxed{ H(f_x, f_y; z) = \exp \left(i z \sqrt{k^2 - (2\pi f_x)^2 - (2\pi f_y)^2}\right) }$$

The propagated field is

$$E(x, y; z) = \mathcal F^{-1} \left\lbrace \tilde E(f_x, f_y) \cdot H(f_x, f_y; z) \right\rbrace.$$

Two practical details:

1. **Evanescent waves.**  When $f_x^2 + f_y^2 > 1/\lambda^2$ the
   argument of the square root is negative and $k_z$ is purely
   imaginary, so the corresponding modes decay exponentially along
   $+z$.  In practice these modes are dead within a few wavelengths,
   so LumenAiry's transfer-function builder simply **zeros** the
   evanescent band ($k_z^2 \le 0 \Rightarrow H = 0$; see `asm.py`)
   rather than carrying the (numerically delicate) decaying
   exponential.  This is exact for any $z$ more than a few wavelengths
   and avoids amplifying the would-be-growing root under
   back-propagation.  If you genuinely need the sub-wavelength
   evanescent tail, use `rayleigh_sommerfeld_propagate`, which builds
   the kernel in real space (Section 5).
2. **Band-limit (Matsushima-Shimobaba 2009).**  At long $z$ the
   transfer function's phase varies faster than one cycle per pixel
   at the spectrum edges (Section 1.2), and the inverse FFT folds
   the over-sampled regions back into the support of the field.  The
   *rectangular* band-limit window is

   $$|f_x| < f_{x,\max} = \frac{L_x}{2\lambda |z|}, \qquad |f_y| < f_{y,\max} = \frac{L_y}{2\lambda |z|}$$

   with $L_x = N_x dx$, $L_y = N_y dy$.  Multiplying $H$ by the
   indicator of this rectangle restricts propagation to the modes
   whose discrete sampling is still safe.  In LumenAiry, this is the
   default (`bandlimit=True`); turn it off only when the field's
   support is small enough that you know it doesn't matter.

### Numerical recipe

```python
import lumenairy as la

E_out = la.angular_spectrum_propagate(
    E_in, z=10e-3, wavelength=1550e-9, dx=1e-6,
    bandlimit=True,
)
# E_out has the same (Ny, Nx) and dx as E_in.
```

**Inspecting the transfer function.**  Pass
`return_transfer_function=True` to get the field *and* the
(band-limited) transfer function $H$ back as a tuple, so you can
visualise the chirp, reuse $H$ at a fixed geometry, or roll your own
band-limit mask:

```python
E_out, H = la.angular_spectrum_propagate(
    E_in, z=10e-3, wavelength=1550e-9, dx=1e-6,
    return_transfer_function=True,
)
# H is the (Ny, Nx) complex transfer function actually applied.
```

**Cost.**  Two 2-D FFTs ($O(N^2 \log N)$ ) and one elementwise
multiply by the cached transfer function $H$.  On 4096^2 grids with
pyFFTW + 24 threads, expect ~150 ms; with CuPy on an A6000, ~10 ms.

**Memory.**  Roughly 3x the input array (input, FFT, $H$).  $H$ is
cached by `(shape, dx, λ, z, bandlimit, dtype)` so repeat calls at
the same geometry skip its construction.

**Batched ASM.**  To push a whole stack of fields the *same*
distance - e.g. the (Ex, Ey) components of a `JonesField`, or a
through-focus slice set that shares one geometry -
`lumenairy.propagators.asm.angular_spectrum_propagate_batch(E_stack,
z, wavelength, dx)` takes a `(B, Ny, Nx)` stack and runs one fused
forward/inverse FFT pair instead of `2*B` separate 2-D FFTs.  The
transfer function $H$ is built once and broadcast, which is ~30-60%
faster than looping the scalar propagator.  (It is reachable through
the `propagators.asm` module rather than the top-level namespace.)

**Partial coherence.**  ASM is a *coherent* propagator.  For a
partially-coherent (Schell-model) source, draw a Monte-Carlo ensemble
and push each realisation through a coherent propagator with
`la.propagate_ensemble(ensemble, dx=..., wavelength=...,
propagator='asm')`, which averages the per-realisation intensities to
recover $I(r) = \langle |E_k(r)|^2 \rangle_k$.  See
[[Partial-Coherence-Sources]].

**Worked example: round-trip recovers the field.**  ASM is
unitary on the propagating modes, so forward + backward by `z`
returns the input to FFT round-off:

```python
import numpy as np
import lumenairy as la

N, dx, wl = 1024, 0.5e-6, 1550e-9
x = (np.arange(N) - N/2) * dx
X, Y = np.meshgrid(x, x)
E0 = np.exp(-(X**2 + Y**2) / (50e-6)**2).astype(np.complex128)

E_z   = la.angular_spectrum_propagate(E0, z=+5e-3, wavelength=wl, dx=dx)
E_rt  = la.angular_spectrum_propagate(E_z, z=-5e-3, wavelength=wl, dx=dx)

rel = np.linalg.norm(E_rt - E0) / np.linalg.norm(E0)
print(f"ASM round-trip error: {rel:.2e}")   # ~ 1e-12 on complex128
```

The 1e-12 floor is the noise of two FFT pairs at complex128, not a
physical loss; running the same script at complex64 lands around
1e-6.

### See also

- [[Function-Reference-Propagation#angular_spectrum_propagate]] for
  the full call signature.
- Goodman, *Introduction to Fourier Optics* (3rd ed.), Sections 3.10
  and 4.2.
- Matsushima and Shimobaba (2009), "Band-limited angular spectrum
  method...", *Opt. Express* 17(22): 19662-19673.

---

## 3. Single-FFT Fresnel: paraxial transfer with grid rescaling

### Physical picture

Take the ASM transfer function and expand $k_z$ in the **paraxial**
limit (small angles, large $k_z$):

$$k_z = k \sqrt{1 - (k_x/k)^2 - (k_y/k)^2} \approx k - \frac{k_x^2 + k_y^2}{2k}.$$

Substitute back into $H$:

$$H_{\text{Fresnel}}(f_x, f_y; z) = e^{i k z} \exp \left(-i \pi \lambda z (f_x^2 + f_y^2)\right).$$

This is the **paraxial transfer function**.  It still gives a valid
ASM-style two-FFT propagation, but the algebraic simplification lets
us collapse the whole pipeline to a *single* FFT - at the price of
producing the field on a different output grid.

This three-line sketch loses the Green's-function step; **the
full derivation lives in [Appendix A](#appendix-a-deriving-fresnel-from-asm)**
of this chapter, which expands the square root to the next order
and traces through to the spatial-domain $h\_{\text{Fresnel}}(x, y; z) = e^{i k z}/(i \lambda z) \cdot e^{i k(x^2+y^2)/(2z)}$ form
used throughout.  Other chapters that need the Fresnel kernel
([Physics IV](Physics-IV-Lenses-and-Refraction) §1 for thin-lens
contrast, [Theory-and-Conventions](Theory-and-Conventions) §5 for
propagator-vs-real-lens distinctions) cite that appendix rather
than re-deriving.

### Mathematical model

Combining the two transforms with the quadratic chirp,

$$E(x_2, y_2; z) = \frac{e^{i k z}}{i \lambda z} e^{i k (x_2^2 + y_2^2)/(2z)} \iint E(x_1, y_1; 0) e^{i k (x_1^2 + y_1^2)/(2z)} e^{-i 2\pi (f_{x_2} x_1 + f_{y_2} y_1)} dx_1 dy_1,$$

with $(f\_{x_2}, f\_{y_2}) = (x_2, y_2)/(\lambda z)$.  This is the
classical Fresnel integral, and the FFT evaluates exactly this
expression with $(x_2, y_2)$ on the **rescaled grid**

$$\boxed{ dx_{\text{out}} = \frac{\lambda |z|}{N_x dx_{\text{in}}} }$$

(and analogously for $y$).  This is the same scaling that appears in
the FFT's natural frequency grid (`np.fft.fftfreq(N, d=dx) * λz`),
which is *not* an accident - the Fresnel integral *is* a Fourier
transform with this scaling.

The output grid expands as $z$ grows: small `z` keeps you near the
input pitch, large `z` zooms out.  Compare to ASM, which always
returns the input grid.

*Intuition - why does the grid grow, and why forward-only?*  Fresnel
trades a *fixed grid* for *fixed angular content*.  Because the
single FFT samples the field at output pixel pitch
$\lambda z/(N dx)$, the window automatically zooms out as you
propagate - like stepping back from a wall so a widening flashlight
beam still fits in frame.  ASM, by contrast, keeps the same window
and eventually lets the beam walk off the edge.  So: reach for
Fresnel precisely when your beam has diverged past the input window
and you do not mind resampling; reach for ASM when you must stay on a
fixed grid (e.g. multiplying by a fixed pupil mask at every plane).
One practical gotcha that the algebra hides: because the output pitch
$\lambda z/(N dx)$ is only meaningful for $z > 0$, `fresnel_propagate`
(like `fraunhofer_propagate`, `scalable_angular_spectrum_propagate`,
and `rayleigh_sommerfeld_propagate`) is **forward-only** and raises
`ValueError` on $z \le 0$.  Back-propagation must go through ASM,
which is why the `propagate()` auto-selector routes every $z < 0$ to
`'asm'` (Section 9).

### When to use Fresnel over ASM

- You're going far enough that the output beam has diverged past the
  input grid.  ASM would alias; Fresnel rescales the grid to
  accommodate the divergence.
- You only need the paraxial-valid moderate-NA regime (NA < ~0.1).
- You're happy to resample (or you'll feed the output into a
  downstream propagator that expects a particular pitch).
- One FFT is faster than ASM's two.

### Numerical recipe

```python
import lumenairy as la

E_out, dx_out, dy_out = la.fresnel_propagate(
    E_in, z=100e-3, wavelength=1550e-9, dx=1e-6,
)
# Triple return: field + new pitch.  Don't ignore dx_out!
```

**Cost.**  Two input-plane chirp multiplies + one FFT + one output-plane
chirp multiply.  About half the wall-time of ASM.

**Grid rescaling subtlety.**  At a typical 4096^2 grid, $dx = 1$ um,
$\lambda = 1550$ nm, $z = 100$ mm, the output pitch is
$dx\_{\text{out}} = 38$ um.  The output grid covers $\sim 155$ mm of
physical space.  This is great if your beam has diverged to fill
that, terrible if you just wanted to know the field inside a 1 mm
window (use `la.fresnel_propagate_mft` for that - Section 8).

**Validity boundary.**  Fresnel's paraxial $k_z$ expansion drops
the $\theta^4$ term of the radical $\sqrt{1 - \theta^2}$.  The
half-wave phase-error bound is therefore $z \theta^4 \lesssim 8\lambda/\pi$, i.e. for marginal-ray angle $\theta = \mathrm{NA}$ the distance budget is $z \lesssim \lambda / \mathrm{NA}^4$ (up to small order-unity prefactors).  A 0.1 NA system at 1550 nm tolerates Fresnel out to $\sim 16$ mm before the missing $\theta^4$ term dominates; at 0.3 NA the budget collapses to $\sim 200$ um.  For higher NA, use ASM or one of the asymptotic methods (Chapter VII).
[Appendix A](#appendix-a-deriving-fresnel-from-asm) derives this
$z\theta^4 \lesssim 8\lambda/\pi$ bound from the full Taylor
expansion of the radical.

### See also

- [[Function-Reference-Propagation#fresnel_propagate]].
- Saleh-Teich, *Fundamentals of Photonics* (2nd ed.), Section 4.1.
- Appendix A at the bottom of this chapter for the full derivation
  from the Helmholtz equation.

---

## 4. Fraunhofer (far field) and the Fourier-transform identity

### Physical picture

Continue past Fresnel into the far field: assume that not only does
$k_z$ admit the paraxial expansion, but the *input-plane* quadratic
chirp $e^{i k (x_1^2 + y_1^2)/(2z)}$ is approximately constant
across the input aperture.  This holds when

$$\frac{k a^2}{2 z} \ll 2\pi \quad\Leftrightarrow\quad \frac{a^2}{\lambda z} = F \ll 1.$$

In that limit the input chirp drops out and we land at the
remarkably clean identity:

$$\boxed{ E(x_2, y_2; z) = \frac{e^{i k z}}{i \lambda z} e^{i k (x_2^2 + y_2^2)/(2z)} \mathcal F\lbrace E(x_1, y_1; 0)\rbrace\Big|_{f_x = x_2/(\lambda z), f_y = y_2/(\lambda z)} }$$

**The far field is the Fourier transform of the aperture, with an
output-plane quadratic phase wrapper and a $1/(i\lambda z)$
amplitude prefactor.**  This is the single most-cited result of
classical Fourier optics; it's where the Airy disk, sinc functions
of slits, and PSFs of circular pupils all come from.

### Mathematical model

The output grid is the same rescaling as Fresnel,

$$dx_{\text{out}} = \frac{\lambda |z|}{N_x dx_{\text{in}}},$$

which is consistent: dropping the input chirp doesn't change *where*
the FFT samples, only what it samples.

### When to use Fraunhofer over Fresnel

- The Fresnel number $F$ is below ~0.1.  Below that, the dropped
  input chirp is genuinely negligible (its peak phase
  $\pi a^2 / (\lambda z) < 0.3$ rad).
- You're computing the focal-plane field of a converging beam
  (put the input field at the lens, set $z = f$, get the focal-plane
  PSF as a single FFT).  This is the classical lens-as-Fourier-
  transformer identity.
- You want a slightly faster and numerically more stable computation
  than Fresnel at large $z$ (one fewer chirp multiply, and the
  remaining ones have smaller arguments).

### Numerical recipe

```python
import lumenairy as la

E_far, dx_out, dy_out = la.fraunhofer_propagate(
    E_in, z=10.0, wavelength=1550e-9, dx=1e-6,
)
```

**Cost.**  One FFT + one elementwise multiply.  Cheapest propagator
in the chapter.

**Numerical stability.**  At very large $z$ the prefactor
$1/(i\lambda z)$ shrinks (intensity falls as $1/z^2$, which is the
inverse-square law you expect from a finite source viewed far away).
On complex128 this stays in range out to gigametre distances; on
complex64 you'll start losing dynamic range at around $z \sim 10^4$ m.

**Lens-PSF example.**  A 4 mm diameter pupil at $\lambda = 1550$ nm
focusing to $f = 10$ mm gives a focal-plane field on a grid of pitch

$$dx_{\text{out}} = 1550\text{e-9} \cdot 10\text{e-3} / (4096 \cdot 1\text{e-6}) = 3.78$$

nm/pixel.  That's *vastly* over-sampled if all you want is the Airy
core; the MFT variant in Section 8 lets you place the output grid
where you actually need samples.

### See also

- [[Function-Reference-Propagation#fraunhofer_propagate]].
- Goodman, *Introduction to Fourier Optics* (3rd ed.), Section 4.3.
- Section 8 for the MFT-zoom variant that places the output grid
  arbitrarily.

---

## 5. Rayleigh-Sommerfeld: the Green's-function convolution

### Physical picture

ASM and Fresnel work in *spatial-frequency* space: decompose the
field into plane waves and propagate each.  Rayleigh-Sommerfeld
works in *spatial* space directly: convolve the field with the
free-space Green's function for the Helmholtz equation.  The two are
mathematically equivalent in the continuous limit; on a discrete
grid they handle the near-field and aliasing-prone regimes
differently, and Rayleigh-Sommerfeld is preferred when you need the
exact Green's function with no band-limit smearing.

Concretely: where ASM asks *"what bundle of plane waves is this
field?"*, RS asks *"what does each point on the input plane
radiate?"*  It places a tiny spherical-wavelet emitter at every
input pixel (the Green's function $h$ above) and sums their
contributions at every output pixel - literally Huygens' principle
made discrete.  That is why RS shines in the near field (a few
wavelengths): it never approximates the wavelet, so it keeps the
steep, high-angle content that ASM's band-limit would trim.  The
price is the $2N \times 2N$ padded FFT (~4x ASM) because each
emitter reaches the *whole* output plane, so the convolution kernel
spans twice the grid in each direction.

### Mathematical model

The first Rayleigh-Sommerfeld solution is the convolution

$$E(x_2, y_2; z) = \iint E(x_1, y_1; 0) h(x_2 - x_1, y_2 - y_1; z) dx_1 dy_1$$

with the impulse response

$$\boxed{ h(x, y; z) = \frac{z}{2\pi r^2} \left(\frac{1}{r} - i k\right) e^{i k r},\qquad r = \sqrt{x^2 + y^2 + z^2} }$$

This is the gradient of the free-space Green's function,
$h = -\tfrac{1}{2\pi} \partial_z\left[e^{i k r}/r\right]$, and it
matches the kernel built in `rs.py` verbatim (Goodman, *Introduction
to Fourier Optics*, 3rd ed., eq. 3-43).  The $(1/r - ik)$ ordering
is load-bearing: the pre-v4.10 form $(ik - 1/r)$ is $-h$, so a field
propagated with the flipped sign comes back 180 degrees out of phase
and cannot be coherently summed with an ASM or Fresnel result.

The convolution is evaluated via FFT on a **zero-padded** $2N \times 2N$
grid to avoid the circular wrap-around that a plain FFT-convolution
would introduce.

### When to use RS over ASM

- **Near-field propagation** ($z$ a few wavelengths).  ASM's
  band-limit can suppress valid high-frequency content here;
  Rayleigh-Sommerfeld constructs the kernel without that filter.
- **Cross-validation**.  RS and ASM agree to machine precision when
  ASM uses `bandlimit=False`, so RS is a useful sanity check for
  ASM with band-limit on at intermediate $z$.
- **You want the literal Green's function** in your code path - e.g.
  for a textbook chapter, a verification suite, or to plug into a
  scatterer ensemble where each scatterer becomes a Green's-function
  source term.

### When *not* to use RS

- **Long $z$**.  The kernel chirp under-samples on the discrete grid
  at large $z$ (the same regime that drives ASM's band-limit).  Set
  `bandlimit=True` to suppress aliasing, but at that point you might
  as well be using ASM with its native band-limit.
- **Cost-sensitive loops**.  RS uses $2N \times 2N$ FFTs, so it's
  ~4x ASM's wall-time and ~6x its memory.  Reserve for cases where
  the Green's-function fidelity actually matters.

### Numerical recipe

```python
import lumenairy as la

E_out = la.rayleigh_sommerfeld_propagate(
    E_in, z=5e-6, wavelength=1550e-9, dx=200e-9,
    bandlimit=False,   # the default; near-field exact kernel
)
# E_out has the same (Ny, Nx) and dx as E_in.
```

**Cost.**  Two padded FFTs at $2N \times 2N$, kernel build, one
multiply.  ~4x ASM.  $H$ is cached on the input geometry the same
way as ASM.

**Edge artefacts.**  Even with zero-padding, sharp features at the
edge of the *physical* grid will leak fictitious diffraction; use a
super-Gaussian apodisation or zero-pad your input field before
calling RS.  This is the standard "boundary effect" of FFT-based
diffraction and isn't specific to RS - the same caveat applies to
ASM.

### What `bandlimit=False` artefacts look like

`bandlimit=False` is the default for `rayleigh_sommerfeld_propagate`
(its whole point is the exact near-field kernel) but is opt-in
on `angular_spectrum_propagate`.  When you flip it off on ASM at
$Q \gtrsim 1$ you typically see three artefacts:

1. **Concentric high-frequency rings at the field's transverse
   extent.**  The transfer-function chirp aliases on the
   half-Nyquist edge; on `imshow(np.abs(E_out))` they show up as
   $\sim \lambda/(2 dx)$-period structure modulating the
   smooth-beam envelope.
2. **Wrap-around copies of the beam.**  The FFT's periodic
   boundary returns aliased spectral content into the
   *opposite* grid edge — a small ghost of the beam appears at
   `(-x, -y)` even on perfectly centred inputs.
3. **A diffuse haze of $\sim 10^{-3}$ amplitude.**  Spectral
   content above the bandlimit cone but below Nyquist mixes
   into the IFFT and produces a low-amplitude noise floor that
   degrades Strehl by a few percent.

If you see any of those after disabling the bandlimit, you're
in the regime the bandlimit was designed to handle — either
turn it back on, pad the grid until $Q < 1$, or switch to RS /
SAS.

### See also

- [[Function-Reference-Propagation#rayleigh_sommerfeld_propagate]].
- Goodman, *Introduction to Fourier Optics* (3rd ed.), Section 3.5.
- Shen and Wang (2006), "Fast-Fourier-transform based numerical
  integration method for the Rayleigh-Sommerfeld diffraction
  formula", *Appl. Opt.* 45(6): 1102-1110.

---

## 6. Tilted / off-axis ASM: carrier removal

### Physical picture

Standard ASM assumes the field's spatial spectrum is centred on
$(f_x, f_y) = (0, 0)$.  In the band-limit window
$|f\_{x,y}| < L\_{x,y}/(2\lambda|z|)$ that means propagation efficiency
falls off as the beam tilts away from on-axis: a beam with a strong
*carrier* (mean propagation angle off-axis) puts most of its spectral
content near $(f\_{x,c}, f\_{y,c}) = (\sin\theta_x/\lambda, \sin\theta_y/\lambda)$, and the on-axis band-limit window doesn't
overlap the beam at all.  You end up zeroing the propagating field
entirely, or - if you turn off the band-limit - aliasing the off-
axis content into nonsense.

**The fix is carrier removal**: shift the beam to baseband before
propagation, propagate it with the shifted transfer function, then
re-modulate at the output.  In the demodulated frame the band-limit
window covers the beam's actual support, and the algorithm is back
to its on-axis sweet spot.

### Mathematical model

Define the carrier frequencies

$$f_{x,0} = \frac{\sin\theta_x}{\lambda}, \qquad f_{y,0} = \frac{\sin\theta_y}{\lambda}.$$

Demodulate the field:

$$E_{\text{demod}}(x, y) = E(x, y) e^{-i 2\pi (f_{x,0} x + f_{y,0} y)}.$$

The shifted ASM transfer function is

$$H_{\text{tilted}}(f_x, f_y; z) = \exp \left(i z \sqrt{k^2 - (2\pi(f_x + f_{x,0}))^2 - (2\pi(f_y + f_{y,0}))^2}\right),$$

which acknowledges that the baseband sample at $f_x = 0$ corresponds
to the original spectral location $f_x = f\_{x,0}$.  Apply the
Matsushima-Shimobaba band-limit to the **baseband** spectrum (the
demodulated beam's actual support, centred at zero) - the carrier
shift is baked into $H$ so the bandlimit window is on $|f_x|$, not on
$|f_x + f\_{x,0}|$.  Finally remodulate:

$$E(x, y; z) = E_{\text{prop,demod}}(x, y; z) e^{+i 2\pi (f_{x,0} x + f_{y,0} y)}.$$

For $\theta_x = \theta_y = 0$ this reduces to plain ASM.  For
non-zero tilts it keeps the field well-centred on the grid, avoiding
the walk-off that would happen if you tried to propagate a 20-degree-
tilted beam on a finite grid for any appreciable $z$.

### Numerical recipe

```python
import lumenairy as la

E_out = la.angular_spectrum_propagate_tilted(
    E_in, z=20e-3, wavelength=1550e-9, dx=1e-6,
    tilt_x=np.deg2rad(15.0), tilt_y=0.0,
    bandlimit=True,
)
# Same grid as plain ASM; tilt is built into H.
```

The `tilt_x` / `tilt_y` arguments are in **radians**.  If you would
rather pass degrees directly, the keyword-only convenience args
`tilt_x_deg=15.0` / `tilt_y_deg=0.0` accept degrees and override the
radian forms - so `tilt_x_deg=15.0` is exactly equivalent to
`tilt_x=np.deg2rad(15.0)`.

**Cost.**  Same as ASM: 2 FFTs + 2 elementwise carrier multiplies
(input demod + output remod).  Negligible overhead.

**When to use it.**  Anywhere a tilted beam matters: a 15 degree
prism output, an off-axis hologram readout, the field at one edge of
a wide field-of-view system.  If you don't supply a tilt the function
auto-falls-back to plain ASM, so it's safe to use as a default in
off-axis-aware codepaths.

**Limits.**  Still bounded by the grid Nyquist: $\sin\theta < \lambda/(2 dx)$.
For $\lambda = 1550$ nm and $dx = 1$ um that's 51 degrees - generous
in practice, but at very high obliquity you'll need a finer grid.

### See also

- [[Function-Reference-Propagation#angular_spectrum_propagate_tilted]].
- Matsushima (2010), "Shifted angular spectrum method for off-axis
  numerical propagation", *Opt. Express* 18(17): 18453-18463.

---

## 7. Scalable ASM (Heintzmann-Loetgering-Wechsler 2023)

### Physical picture

When $Q = z\lambda/(N dx^2) \gg 1$ (long propagation or coarse
input grid), the plain ASM transfer function aliases everywhere in
the spectrum simultaneously, and the input grid extent $L = N dx$
is no longer large enough to contain the diverged beam.  The
classical solutions both have problems:

- **Zero-pad the input** until $Q \to 1$.  This blows up $N$ by a
  factor of $\sqrt{Q}$ per axis; for $Q = 100$ that's a 10x grid in
  each direction, i.e. 100x memory and 100x FFT cost.  Quickly
  becomes infeasible.
- **Switch to plain Fresnel** and accept the rescaled output grid.
  But Fresnel uses the paraxial $k_z$ expansion, so the phase at
  large $z$ is wrong by $O(\theta^4)$ for any field with
  high-spatial-frequency content.

The **Scalable Angular Spectrum** method threads the needle.  It
precompensates the ASM-vs-Fresnel mismatch as a phase screen in
spatial-frequency space, then runs a Fresnel-style chirp + single
FFT.  The output ends up on a paraxial-Fresnel grid (so the diverged
beam fits), but the phase is corrected to ASM-quality accuracy by
the precompensation.  The catch: the precompensation is only valid
inside a band-limit region $W$ derived from the ASM-vs-Fresnel
agreement condition; outside $W$ the method drops modes (and reduces
gracefully to plain Fresnel as $z$ grows further).

### Mathematical model

The kernel is

$$E(x_2, y_2; z) = \frac{1}{i\lambda z} e^{i k (x_2^2 + y_2^2)/(2z)} \mathcal F \left\lbrace e^{i k (x_1^2 + y_1^2)/(2z)} \mathcal F^{-1}\lbrace\tilde E(f_x, f_y) \Delta H(f_x, f_y; z)\rbrace\right\rbrace$$

with the precompensation

$$\Delta H(f_x, f_y; z) = W(f_x, f_y; z) \exp \left(i k z \left[\sqrt{1 - (\lambda f_x)^2 - (\lambda f_y)^2} - \left(1 - \tfrac{1}{2}(\lambda f_x)^2 - \tfrac{1}{2}(\lambda f_y)^2\right)\right]\right).$$

The bracketed term is exactly $k_z(f_x, f_y) - k\_{z,\text{paraxial}}(f_x, f_y)$
divided by $k$ - the residual the paraxial expansion misses.

*Intuition* — $\Delta H$ is the phase screen Fresnel forgot.  Fresnel
keeps only the first two terms of the $\sqrt{ \cdot }$; SAS computes
the **full** square root, subtracts the Fresnel two-term version, and
stamps the leftover phase ($\Delta H$) onto the spectrum *before*
running the cheap single-FFT Fresnel step.  So you pay Fresnel's
grid-rescaling price (the diverged beam fits the output window) but
recover ASM-quality phase (no $\theta^4$ error) - the best of both.
The correction holds only inside the band-limit mask $W$; once $z$
grows so large that $W$ starves of modes, $\Delta H \to 1$ there and
SAS quietly degrades back to plain Fresnel.

The mask $W$ is the region where the Matsushima-Shimobaba-style
sampling inequalities hold for *both* the ASM and Fresnel pieces:

$$W = \left\lbrace (f_x, f_y) : \frac{(\lambda f_x)^2 \left(1 + t_x^2\right)}{t_x^2} + (\lambda f_y)^2 \le 1 \text{and the } x \leftrightarrow y \text{ analogue}\right\rbrace,$$

with $t_x = L\_{\text{pad}}/(2z) + |\lambda f_x|$ and $L\_{\text{pad}} = pad \cdot N \cdot dx$ the padded grid extent.  The output grid pitch
is

$$\boxed{ dx_{\text{out}} = \frac{\lambda z}{pad \cdot N \cdot dx} }$$

which is the Fresnel rescaling on the padded grid - exactly the
grid the diverged beam is supposed to live on.

The closed-form $z\_{\text{limit}}$ in the original paper bounds the
distance for which $W$ is still wide enough to keep the propagating
modes; beyond it, SAS reduces to plain Fresnel with the usual far-
field error.

### When to use SAS over ASM

- $Q > 1$ and you can't afford to zero-pad the input.
- You want the diverged beam to fit on the output grid without
  resampling.
- Your beam has enough off-paraxial content that plain Fresnel would
  give visibly wrong phase.

### Numerical recipe

```python
import lumenairy as la

E_out, dx_out, dy_out = la.scalable_angular_spectrum_propagate(
    E_in, z=1.0, wavelength=1550e-9, dx=1e-6,
    pad=2,
)
# Three returns: field + new pitch.  Same shape as input, new dx.
```

**Cost.**  Three FFTs at $pad \cdot N \times pad \cdot N$ (the
precompensation pair plus the Fresnel-style FFT) + chirp multiplies.
For $pad = 2$ this is roughly 8x ASM at the unpadded size, but ASM
at the unpadded size would alias - so the relevant comparison is to
ASM with the larger $\sqrt{Q}$-padded grid, where SAS wins by a
factor of $Q / pad^2$.

**Trade-off knobs.**

- `pad`: 2 is the paper's default and usually sufficient.  4 reduces
  aliasing further at 4x cost.
- `skip_final_phase=True`: drops the output-plane quadratic phase
  (the "carrier wavefront curvature").  Result has the correct
  *intensity* but wrong absolute phase.  Useful for intensity-only
  PSFs and ~30% faster.

**Worked example: a hard regime SAS handles cleanly.**  A 1 mm
aperture at $\lambda = 1550$ nm propagating 1 m.  With $L = 1$ mm, the
grid ratio is

$$Q = 1550\text{e-9} \cdot 1 / (1024 \cdot (1\text{e-6})^2) \approx 1.5\times 10^3.$$

Plain ASM needs $N \sim 30k$.  SAS at $N = 1024$, $pad = 2$ gives a pitch

$$dx_{\text{out}} = 1550\text{e-9} \cdot 1 / (2 \cdot 1024 \cdot 1\text{e-6}) = 0.76$$

um/pix, output extent 0.78 mm - exactly the right zoom to
view the divergent far field.

### See also

- [[Function-Reference-Propagation#scalable_angular_spectrum_propagate]].
- Heintzmann, Loetgering, Wechsler (2023), "Scalable angular
  spectrum propagation", *Optica* 10(11): 1407-1416.

---

## 8. MFT / Bluestein chirp-Z variants: arbitrary zoom and ROI

### Physical picture

All three of ASM, Fresnel, and Fraunhofer evaluate a Fourier
transform somewhere in their pipeline.  The FFT is fast but
inflexible: it samples the transform on a grid determined entirely
by the input grid ($dx\_\text{out} = \lambda z/(N \cdot dx\_\text{in})$ for Fresnel-style;
$dx\_\text{out} = dx\_\text{in}$ for ASM).  Often that's the wrong sampling.

*Intuition - the FFT is a fixed-zoom lens; the MFT is a zoom lens.*
The FFT always samples the focal plane at one specific magnification
set by your input grid.  The MFT/Bluestein transform lets you dial in
exactly the output pixel pitch (`dx_out`), grid size (`N_out`), and
even an off-axis centre (`centre_out`) you want, and pay only for the
pixels you actually keep.  That is why coronagraph dark-hole codes
live on it: they need ~1000x finer sampling at the Airy core than the
pupil ever required, and zero-padding the FFT to get there would be
astronomically wasteful.

**Two motivating cases:**

1. **Focal-plane zoom for high-contrast imaging.**  A coronagraph
   needs to sample the dark hole at $\lambda / (4D)$ to $\lambda / D$,
   even though the input pupil only requires $\sim D/N$ sampling.
   On a 4096^2 pupil with $D = 4$ m at $\lambda = 1550$ nm, the
   focal-plane FFT pitch is $\lambda f / (N \cdot D/N) = 0.38$
   um/pix - hugely oversampled for the dark hole.  We want a 16x16
   pixel grid at the Airy-core scale, not 4096^2 at sub-nm pitch.

2. **Region-of-interest sampling.**  We want the far field around an
   off-axis source (an exoplanet 1 arcsec from a star, a side-lobe of
   a diffraction pattern) at high resolution, without sampling the
   entire focal plane.

The **matrix Fourier transform** (MFT) family solves this by replacing
the FFT with a Bluestein chirp-Z transform that evaluates the DFT on
an arbitrary user-specified output grid.

### Mathematical model

The naive matrix Fourier transform writes the discrete-sum form of
the FT directly:

$$F(x_2, y_2) = \sum_{n_y = 0}^{N_y - 1}\sum_{n_x = 0}^{N_x - 1} E[n_y, n_x] e^{-i 2\pi \alpha_x (n_x - N_x/2)(k_x - k_{c,x})} e^{-i 2\pi \alpha_y (n_y - N_y/2)(k_y - k_{c,y})}$$

with $\alpha\_{x,y} = dx\_{\text{in}} \cdot dx\_{\text{out}} / (\lambda z)$,
$k\_{c,x} = N\_{\text{out},x}/2 - x_c/dx\_{\text{out}}$ (and the $y$
analogue), and $(x_c, y_c)$ the physical centre of the output grid.

Naively this costs $O(N\_{\text{in}}^2 N\_{\text{out}}^2)$ - feasible
for tiny output grids but prohibitive for arbitrary zoom.  The
**Bluestein chirp-Z transform** rewrites the sum as a convolution and
evaluates it via zero-padded FFT in $O((N + M)\log(N + M))$ per axis
(where $N = \max(N\_{\text{in}}, N\_{\text{out}})$ and $M$ is the
padded FFT length).  In practice this is comparable to ASM cost for
$N\_{\text{out}} \sim N\_{\text{in}}$, and substantially cheaper than
zero-padding the input until the natural FFT grid lands where you
want.

### The three MFT variants

- **`la.fraunhofer_propagate_mft`**: Bluestein the FT, multiply by the
  output quadratic phase $e^{i k (x_2^2 + y_2^2)/(2z)}$ and the
  $e^{ikz}/(i\lambda z)$ prefactor.  This is the workhorse of
  coronagraph and high-contrast imaging codes.
- **`la.fresnel_propagate_mft`**: same as Fraunhofer-MFT, but with the
  input-plane quadratic phase $e^{i k (x_1^2 + y_1^2)/(2z)}$ applied
  before the Bluestein.  Use when the Fresnel number is intermediate
  and dropping the input chirp would matter.
- **`la.angular_spectrum_propagate_mft`**: regular FFT of the input,
  multiply by the exact ASM transfer function $H$, *then* Bluestein
  the inverse FT onto the chosen output grid.  Use when (a) you need
  ASM-exact non-paraxial accuracy *and* (b) you want an arbitrary
  output grid - for example, a high-NA focal-plane zoom where Fresnel
  would lose phase fidelity.

### Numerical recipe

```python
import numpy as np, lumenairy as la

# 4096^2 pupil, 16x16 pixel Airy core
N_in   = 4096
dx_in  = 1e-6
lam    = 1550e-9
f      = 10e-3                  # 10 mm focal length

# Circular pupil
x = (np.arange(N_in) - N_in/2) * dx_in
X, Y = np.meshgrid(x, x)
pupil = (np.sqrt(X**2 + Y**2) < 2e-3).astype(np.complex128)

# Airy-core scale: lambda*f/D = 1550e-9*10e-3 / 4e-3 = 3.875 um.
# This is roughly the Airy *radius* (lambda f/D = lambda/(2 NA)),
# not the full Airy disk diameter (~2.44 * lambda f/D).
airy_scale_m = lam * f / 4e-3
N_out  = 16
dx_out = airy_scale_m / 4.0          # ~4 samples across the Airy core

E_airy = la.fraunhofer_propagate_mft(
    pupil, z=f, wavelength=lam,
    dx_in=dx_in, dx_out=dx_out, N_out=N_out,
)
# E_airy is a (16, 16) complex array sampled at the Airy core.
# Compare to: la.fraunhofer_propagate would give a (4096, 4096)
# array at 0.38 um/pix - vastly over-sampled for the same physics.
```

**Cost.**  Two padded FFTs at $\sim N\_{\text{in}} + N\_{\text{out}}$
size per axis.  For typical pupil-to-focal zoom $\sim N\_{\text{in}}$
dominates and the call is comparable in time to a single full-size
FFT.

**`centre_out` for off-axis sampling.**  Each `*_mft` accepts a
`centre_out=(x_c, y_c)` keyword: the physical $(x, y)$ centre of the
output grid in metres.  Set it to $(R, 0)$ to sample the far field
around an off-axis chief image at distance $R$ - the standard
coronagraph dark-hole geometry.

**Consistency check.**  When `dx_out == dx_in` and `N_out == N_in`
and `centre_out == (0, 0)`, the MFT result agrees with the
corresponding plain-FFT propagator to ~1e-12 (float64 round-off).
This is a useful unit test before relying on a focal-zoom result.

### Bridging grids between propagators

The MFT variants change the *output* pitch inside the propagation, but
sometimes you have a field on one grid and need it on another grid
*before* the next step - e.g. feeding a Fresnel output (pitch
$\lambda z/(N dx)$ ) into an ASM step that expects a particular pitch,
or vice versa.  `la.resample_field(E_in, dx_in, dx_out, N_out=None,
order=3)` is the grid-bridge helper: it interpolates both amplitude
and phase (via `scipy.ndimage.map_coordinates`) onto a new pitch and
returns `(E_out, dx_out)` so you can chain calls.

```python
# Re-grid a Fresnel output (dx_fres) onto a 1 um ASM grid:
E_asm_grid, dx = la.resample_field(E_fres, dx_in=dx_fres, dx_out=1e-6)
```

With `N_out=None` the output covers the same physical extent as the
input (`N_out = round(N_in * dx_in / dx_out)`).  It is the natural
companion to the tuple-returning Fresnel / Fraunhofer / SAS
propagators, which hand you a field on a pitch you did not choose.

### See also

- [[Function-Reference-Propagation#fraunhofer_propagate_mft]],
  [[Function-Reference-Propagation#fresnel_propagate_mft]],
  [[Function-Reference-Propagation#angular_spectrum_propagate_mft]].
- Soummer et al. (2007), "Fast computation of Lyot-style coronagraph
  propagation", *Opt. Express* 15(24): 15935-15951 - the original
  semi-analytical MFT paper that drives modern coronagraph codes.
- Bluestein (1968), "A linear filtering approach to the computation
  of discrete Fourier transform", *IEEE Trans. AU* 18(4): 451-455 -
  the chirp-Z transform itself.

---

## 9. The `propagate()` dispatcher: how `'auto'` decides

For most users, the right answer is "call `la.propagate(...)` and
let it pick".  The dispatcher in `lumenairy.propagators.dispatch`
encodes the decision tree from Section 1 with a couple of
extensions:

### The full call signature

```python
la.propagate(
    E_in, *,
    z=None, wavelength,
    dx,
    prescription=None,
    method='auto',
    accuracy='balanced',
    output_grid=None, output_dx=None,
    return_result=False,
    **method_kwargs,
)
```

`VALID_METHODS = ('auto', 'asm', 'sas', 'fresnel', 'fraunhofer',
'rs', 'maslov', 'asymptotic', 'gbd', 'hfpi', 'hf', 'mhs')`.

The free-space-relevant methods in this chapter are
`{'asm', 'sas', 'fresnel', 'fraunhofer', 'rs'}`.  The remaining
methods (`maslov`, `gbd`, `hfpi`, `hf`, `asymptotic`, `mhs`) only
fire when you pass a `prescription` and are covered in
[[Physics-IV-Lenses-and-Refraction]],
[[Physics-VII-Phase-Space-and-Asymptotic]], and
[[Physics-VIII-Diffractive-Optical-Elements]].

For the ASM family specifically there is a lighter-weight
auto-selector, `la.asm_propagate(E_in, z, wavelength, dx, ...)`, which
calls `which_propagator` internally and routes among the ASM-family
variants only - `ASM_FAMILY = ('asm', 'asm_tilted', 'asm_mft', 'sas',
'fresnel', 'fraunhofer')`.  It is the convenient entry point when you
already know you are inside the angular-spectrum world and just want
the right tilted / MFT / SAS variant chosen for you (it accepts
`tilt_x` / `tilt_y`, `output_dx` / `output_N`, and `bandlimit`).

### Auto-select logic (no prescription)

```
if z is None or z == 0:
    return 'asm'                # no-op fallback

if z < 0:
    return 'asm'                # back-propagation: Fresnel/Fraunhofer/SAS/RS
                                # are all forward-only and raise on z <= 0

N_max = max(Ny, Nx)
a     = 0.5 * dx * N_max
N_F   = a*a / (wavelength * |z|)              # Fresnel number
Q     = wavelength * |z| / (N_max * dx**2)    # grid Fresnel ratio

if N_F < 0.1:                   # far field
    return 'fraunhofer'
if Q > 1.0:                     # ASM kernel aliases on this grid
    return 'sas'
return 'asm'                    # everything else
```

The `z < 0` branch is load-bearing: `fresnel`, `fraunhofer`, `sas`,
and `rs` are all **forward-only** kernels that raise `ValueError` on
non-positive `z`, so the auto-selector routes *every* back-propagation
to ASM (the only auto-selectable kernel that runs both directions).
If you need a custom output pitch on a back-propagated field, call
`angular_spectrum_propagate_mft` directly.

When `Q > 1` the ASM transfer function chirps faster than the
FFT grid can sample (Section 1.2), so the dispatcher routes to
SAS (Section 7), which rescales the output pitch to
$\lambda z / (\mathrm{pad} \cdot N \cdot dx)$ and keeps the beam
on the grid.  Explicit `method='sas'` selection is also
supported.

The dispatcher uses `a = L/2 = N·dx/2` for the characteristic
aperture size, which is conservative: it assumes the field fills the
grid.  If your beam is smaller, the actual Fresnel number is smaller
and the far-field boundary kicks in sooner.

### Auto-select logic (with prescription)

This branch is documented in detail in
[[Physics-IV-Lenses-and-Refraction]] but lives in the same
dispatcher.  Quick summary:

1. **Any DOE / grating** in the events list `->` `'hfpi'`
   (Huygens-Fresnel path integration honours hard diffractive
   surfaces).
2. **Any aspheric surface** + `accuracy in ('balanced', 'accurate')`
   `->` `'gbd'` (Gaussian Beamlet Decomposition).
3. **Any hard aperture** + `accuracy == 'accurate'` `->` `'hf'`
   (Van-Vleck-corrected Huygens-Fresnel).
4. Otherwise `->` `'maslov'` (the fast paraxial-corrected analytic
   propagator).

### What `accuracy` does

The `accuracy` flag is a hint, not a hard switch, and it has *no
effect* when `method` is set explicitly.  For the free-space methods
in this chapter, `accuracy` is a no-op - they're already the right
asymptotic choice for their regime.  Where it matters is the
prescription branch, where it picks between Maslov / GBD / HF (see
Chapter IV).

### `return_result=True` to see what was picked

```python
res = la.propagate(
    E_in, z=10.0, wavelength=1550e-9, dx=1e-6,
    method='auto', return_result=True,
)
print(res.method)        # 'fraunhofer'   (far-field regime)
print(res.dx)            # output pitch, possibly != input dx
print(res.metadata)      # {'native_return': (E, dx_out, dy_out)}
E_out = res.field
```

`PropagationResult` is a small dataclass that bundles `field`, `dx`,
`wavelength`, `z`, `method`, and `metadata`.  Without
`return_result=True` you get the bare ndarray (or `(E, dx, dy)`
tuple for grid-rescaling propagators), preserving zero-overhead
fast loops.

`metadata` is **not** always empty.  For the bare-ndarray kernels
(`asm`, `rs`, tilted-ASM) it is `{}`; for the tuple-returning kernels
(`fresnel`, `fraunhofer`, `sas`) the dispatcher records the kernel's
raw output as `metadata={'native_return': (E, dx_out, dy_out)}`.  The
example above resolves to `'fraunhofer'` (a tuple kernel), so its
`metadata` carries the `native_return` triple.  Use an ASM-regime call
(moderate `z`, $Q \lesssim 1$) if you want a case where `metadata` is
genuinely `{}`.

### `which_propagator()` - inspect the decision without running it

If all you want is to *see* what `'auto'` would pick - for a notebook,
a design note, or a unit test - call the public dry-run selector
instead of running a full propagation:

```python
advice = la.which_propagator(E_in, z=10.0, wavelength=1550e-9, dx=1e-6)
print(advice)
# {'method': 'fraunhofer',
#  'reason': 'extreme far field; closed-form Fraunhofer is cheapest.',
#  'fresnel_number': ...}
```

It returns `{'method', 'reason', 'fresnel_number'}` and runs **no**
FFT.  Optional keyword args (`tilt_x`, `tilt_y`, `output_dx`,
`aperture_radius`, `verbose`) let it advise the tilted / MFT variants
too: a non-zero `output_dx` steers it to `'asm_mft'`, a non-zero tilt
to `'asm_tilted'`.

### Requesting a custom output grid via `output_grid` / `output_dx`

Passing `output_grid` or `output_dx` to `la.propagate` does **not**
just resample after the fact - it changes *which kernel runs*.  For
the ASM / Fresnel / Fraunhofer methods the dispatcher auto-promotes to
the corresponding Bluestein-MFT variant so the transform is evaluated
directly on your requested grid:

| `method` | with `output_grid`/`output_dx` runs |
| --- | --- |
| `'asm'` | `angular_spectrum_propagate_mft` (forward or back) |
| `'fresnel'` | `fresnel_propagate_mft` (forward-only) |
| `'fraunhofer'` | `fraunhofer_propagate_mft` (forward-only) |
| `'sas'` | raises `ValueError` - output pitch is fixed at $\lambda z/(pad N dx)$ |
| `'rs'` | raises `ValueError` - no MFT variant; use `'asm'` |

```python
# Zoom the far field onto a 256x256 grid at 50 nm/pixel:
E_zoom, dx_out, dy_out = la.propagate(
    E_in, z=10e-3, wavelength=1550e-9, dx=1e-6,
    method='fraunhofer', output_dx=50e-9, output_grid=(256, 50e-9),
)
```

`output_grid` is a `(N_out, dx_out)` tuple (or a `{'N': ..., 'dx': ...}`
dict); `output_dx` is the bare output pitch.  SAS and RS reject the
request because neither has a Bluestein form - the error message
points you at `method='asm'` (which auto-promotes to
`angular_spectrum_propagate_mft`) for explicit output-pitch sampling.

### Worked example: pure free-space auto-dispatch

This chapter owns the *free-space* branch, so the canonical worked
example is a bare field + distance with no prescription - the
dispatcher reads off the regime numbers and routes.

```python
import lumenairy as la
import numpy as np

# A diverging Gaussian beam on a 1024^2 grid
N, dx, wl = 1024, 1e-6, 1550e-9
x = (np.arange(N) - N/2) * dx
X, Y = np.meshgrid(x, x)
E_in = np.exp(-(X**2 + Y**2) / (30e-6)**2).astype(np.complex128)

# Same field, three distances -> three regimes:
for z in (2e-3, 0.5, -2e-3):
    res = la.propagate(E_in, z=z, wavelength=wl, dx=dx,
                       method='auto', return_result=True)
    print(f"z = {z:+.0e} m  ->  {res.method}")
# z = +2e-03 m  ->  asm          (Q <~ 1, near/intermediate field)
# z = +5e-01 m  ->  sas          (Q > 1, ASM kernel would alias)
# z = -2e-03 m  ->  asm          (back-propagation: forward-only kernels excluded)
```

The exact method depends on grid extent and `z` through the
Fresnel-number and `Q` thresholds (Section 1); shrink the grid or
push `z` further out and the same field will instead land on
`'fraunhofer'`.  Negative `z` always routes to `'asm'`, since the
other kernels are forward-only.

### And here's how a prescription routes

When you attach a `prescription` the same call hands off to the
lens-aware branch ([[Physics-IV-Lenses-and-Refraction]]).  Build a
singlet with `la.make_singlet(R1, R2, d, glass, aperture=...)` - note
it takes surface **radii of curvature** and **center thickness**, not
focal length or wavelength:

```python
# Plano-convex N-BK7 singlet: curved front (R1 = 10.3 mm), flat back,
# 2 mm thick, 4 mm clear aperture.
prescription = la.make_singlet(
    R1=10.3e-3, R2=float('inf'), d=2e-3,
    glass='N-BK7', aperture=4e-3,
)
res = la.propagate(E_in, dx=dx, wavelength=wl,
                   prescription=prescription,
                   method='auto', return_result=True)
print(res.method)   # -> 'maslov' (singlet: no aspherics / DOE / hard-aperture)
```

The full prescription-branch logic (Maslov / GBD / HF / HFPI) lives
in [[Physics-IV-Lenses-and-Refraction]].

### See also

- [[Function-Reference-Advanced-Propagators#propagate]].
- [[Partial-Coherence-Sources]] - `la.propagate_ensemble(...)` is the
  natural next step from coherent ASM: it pushes a Schell-model
  ensemble through any of these propagators and averages intensities
  to get the partial-coherence PSF.
- Source: `lumenairy/propagators/dispatch.py`.

---

## Appendix A: Deriving Fresnel from ASM

The Fresnel propagator follows from ASM by paraxial expansion of
$k_z$.  Start from the exact transfer function

$$H(f_x, f_y; z) = \exp \left(i z \sqrt{k^2 - (2\pi f_x)^2 - (2\pi f_y)^2}\right).$$

Factor out $k$:

$$H = e^{i k z} \exp \left(i k z \sqrt{1 - (\lambda f_x)^2 - (\lambda f_y)^2} - i k z\right) = e^{i k z} \exp \left(-i k z \left[1 - \sqrt{1 - (\lambda f_x)^2 - (\lambda f_y)^2}\right]\right).$$

Expand the square root for $(\lambda f_x)^2 + (\lambda f_y)^2 \ll 1$
(small-angle / paraxial):

$$\sqrt{1 - u} \approx 1 - \tfrac{1}{2} u - \tfrac{1}{8} u^2 - \cdots,\quad u = (\lambda f_x)^2 + (\lambda f_y)^2.$$

Keeping only the linear term in $u$:

$$H_{\text{Fresnel}}(f_x, f_y; z) \approx e^{i k z} e^{-i \pi \lambda z (f_x^2 + f_y^2)}.$$

This is the **Fresnel transfer function** in the spatial-frequency
domain.  The corresponding spatial-domain Green's function (its
inverse Fourier transform) is

$$h_{\text{Fresnel}}(x, y; z) = \frac{e^{i k z}}{i \lambda z} e^{i k (x^2 + y^2)/(2z)}.$$

Convolving the input field with $h\_{\text{Fresnel}}$ and expanding
the $(x_2 - x_1)^2$ binomial gives the single-FFT Fresnel formula in
Section 3:

$$E(x_2, y_2; z) = \frac{e^{i k z}}{i \lambda z} e^{i k (x_2^2 + y_2^2)/(2z)} \mathcal F \left\lbrace E(x_1, y_1) e^{i k (x_1^2 + y_1^2)/(2z)}\right\rbrace \Big|_{f_{x,y} = (x_2, y_2)/(\lambda z)}.$$

Dropping the input-plane chirp (valid when $k a^2 / (2z) \ll 2\pi$)
gives Fraunhofer.

The next correction, $-(1/8) u^2$, contributes the leading
non-paraxial phase error.  Its magnitude scales as
$\pi \lambda z (\lambda f)^4 / 8$; for the marginal ray of a NA $\theta$
beam this is $\pi z \theta^4 / (8 \lambda)$.  Requiring this leftover
phase to stay below ~1 radian, $\pi z \theta^4 / (8\lambda) \lesssim 1$,
gives the validity boundary $z \theta^4 \lesssim 8\lambda/\pi$ that
Section 3 cites - self-consistent with the $\theta^4$ scaling derived
here.

---

## Appendix B: Why the band-limit is rectangular

Matsushima and Shimobaba's derivation of the rectangular band-limit
follows from the discrete sampling of the ASM transfer function on
the FFT grid.  At distance $z$, two adjacent transfer-function
samples in $f_x$ differ in phase by

$$\Delta\phi_x(f_x, f_y) = \frac{\partial \phi}{\partial f_x} \Delta f = -\frac{2\pi z \lambda f_x}{\sqrt{1 - (\lambda f_x)^2 - (\lambda f_y)^2}} \cdot \frac{1}{N dx}.$$

For the discrete transfer function to be a Nyquist-safe sample of
the continuous one, we need $|\Delta\phi_x| < \pi$:

$$\frac{2 z \lambda |f_x|}{\sqrt{1 - (\lambda f_x)^2 - (\lambda f_y)^2}} < N dx = L_x.$$

In the *paraxial* limit (relevant because the worst-case mode is
the highest $f_x$ propagating mode, which is far from evanescent)
the denominator is ~1 and we get

$$|f_x| < \frac{L_x}{2 \lambda z}.$$

The same argument in $f_y$ gives the rectangular product
$|f_x| < L_x/(2\lambda z)$ AND $|f_y| < L_y/(2\lambda z)$.  This is
exactly the mask LumenAiry applies when `bandlimit=True`.

The *elliptical* alternative (Schuster et al.) replaces AND with a
single elliptical constraint that respects the actual cone of
propagating directions; it differs from the rectangular mask only at
the four corners of the spectrum where both $f_x$ and $f_y$ are near
their limits, and the difference is rarely measurable.  LumenAiry
uses the rectangular form for speed; you can roll the elliptical
version yourself by post-multiplying $H$ with the mask of your
choice.

---

## See also

- [[Physics-I-Foundations]] - sign conventions, units, scalar wave
  equation, Fourier-optics prerequisites.
- [[Physics-IV-Lenses-and-Refraction]] - the prescription-driven
  branch of `propagate()` (Maslov, GBD, HF, HFPI).
- [[Physics-VII-Phase-Space-and-Asymptotic]] - propagation
  through caustics where ray-OPD fails and Maslov / asymptotic
  methods take over.
- [[Physics-VIII-Diffractive-Optical-Elements]] - DOE-aware
  propagation, the HFPI path-integral framework.
- [[Theory-and-Conventions]] - the canonical sign / grid / unit
  reference.
- [[Function-Reference-Propagation]] - the per-function API doc for
  every method discussed here.
- [[Function-Reference-Advanced-Propagators]] - the dispatcher and
  the prescription-aware methods.
- [[Phase-Conventions-and-Inter-Library-Comparison]] - mapping
  LumenAiry's absolute-phase output to the chief-relative OPD
  convention used by some ray-trace tools.
- `lumenairy.propagators.propagation` - source.
- `lumenairy.propagators.dispatch` - dispatcher source.
