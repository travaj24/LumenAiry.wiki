# Physics I — Foundations of Coherent Optics

> Series chapter 1 of LumenAiry's physics textbook.
> Companion chapters: [[Physics-II-Sources]],
> [[Physics-III-Free-Space-Propagation]],
> [[Theory-and-Conventions]] (reference card).

The rest of this wiki is organised around *doing* — calling
functions, propagating fields, optimising prescriptions.  This
chapter is the bedrock those calls sit on.  We start from Maxwell's
equations, peel away approximations until we are left with the
scalar Helmholtz equation and its slowly-varying envelope, fix the
sign convention that the entire library obeys, work out what
"sampling an optical field" actually means on a regular grid,
nail down the units in which `|E|^2` becomes a power, walk through
the array-backend dispatch that lets the same code run on CPU and
GPU, and finally describe the two pieces of state the library
keeps about a beam: the `Source` and the `PropagationResult`.

If a single sentence summarises the chapter it is this: **every
field in LumenAiry is a complex ndarray on a centred regular grid,
indexed `(Ny, Nx)`, sampled at pitch `dx`, carrying the
time-harmonic dependence $e^{-i \omega t}$, and that is enough to
do all the optics.**

---

## 1. The scalar wave equation and the slowly-varying envelope

Coherent optics — the branch of physics in which laser beams,
holograms, telescopes, and lithography systems live — is the
classical limit of quantum electrodynamics in a regime where the
photon flux is so high that the field can be treated as a
deterministic complex amplitude rather than a Fock state.  The
governing equations are Maxwell's.  In a source-free, linear,
isotropic, non-magnetic medium with refractive index $n(\mathbf{r})$,

$$
\nabla \times \mathbf{E} = -\partial_t \mathbf{B},\quad
\nabla \times \mathbf{H} = \partial_t \mathbf{D},\quad
\nabla \cdot \mathbf{D} = 0,\quad
\nabla \cdot \mathbf{B} = 0,
$$

with $\mathbf{D} = \epsilon_0 n^2 \mathbf{E}$ and
$\mathbf{B} = \mu_0 \mathbf{H}$.  Taking the curl of the first
equation and using the second and the identity

$$
\nabla \times \nabla \times \mathbf{E} = \nabla(\nabla \cdot \mathbf{E}) - \nabla^2 \mathbf{E}
$$

yields the vector wave equation

$$
\nabla^2 \mathbf{E} - \frac{n^2}{c^2} \partial_t^2 \mathbf{E}
 = \nabla(\nabla \cdot \mathbf{E}).
$$

The right-hand side couples the three Cartesian components of
$\mathbf{E}$.  Using $\nabla\cdot\mathbf{D} = 0$ with
$\mathbf{D} = \epsilon_0 n^2 \mathbf{E}$ gives the identity

$$
\nabla\cdot\mathbf{E} = -2 \mathbf{E}\cdot\nabla\ln n,
\qquad \text{so}\qquad
\nabla(\nabla\cdot\mathbf{E}) \propto |\mathbf{E}|\cdot|\nabla\ln n|.
$$

Physically, that vector-coupling term $\nabla(\nabla\cdot\mathbf{E})$
is the polarization talking to itself: it is the field bending its
own direction because the medium's index changes underfoot.  It only
matters where $n$ changes appreciably *within a single wavelength* —
the sharp interface of a coating, a grating tooth, a metasurface
post.  In smooth media (air, bulk glass) the index is essentially
constant over a wavelength, the term vanishes, and each Cartesian
component of $\mathbf{E}$ marches along independently.  That
independence is exactly why one complex *scalar* field is enough to
do almost all of free-space optics.

When the refractive index varies slowly compared to the
wavelength — i.e. its gradient scale length is much larger than
$\lambda$ — that coupling term is small and each Cartesian
component of $\mathbf{E}$ separately satisfies the homogeneous
wave equation

$$
\nabla^2 E_j - \frac{n^2}{c^2} \partial_t^2 E_j = 0.
$$

This is the **scalar approximation**.  It is excellent for paraxial
beams in homogeneous media (free space, bulk glass, air at
sea-level), accurate to about a part in $10^4$ for marginal rays
at 60° in homogeneous regions, and it fails precisely where you
would expect: at sharp index boundaries (anti-reflection coatings,
gratings, metasurfaces) and at sub-wavelength features.  When you
need the full vector physics LumenAiry hands you off to
`lumenairy.propagators.vector_diffraction` (Richards–Wolf) or
`lumenairy.propagators.vectorial_hfpi`; everywhere else the scalar
field $E(\mathbf{r}, t)$ is the right object.

For monochromatic light, the field is

$$
E(\mathbf{r}, t) = \mathrm{Re}\lbrace E(\mathbf{r}) e^{-i \omega t} \rbrace.
$$

Substituting into the scalar wave equation collapses the time
dependence and leaves the **Helmholtz equation**

$$
\nabla^2 E(\mathbf{r}) + k^2 n^2(\mathbf{r}) E(\mathbf{r}) = 0,
\qquad k = 2\pi/\lambda,
$$

where $\lambda$ is the *vacuum* wavelength and $k$ the *vacuum*
wavenumber.  This is the equation every propagator in the library
solves — exactly, paraxially, or asymptotically, depending on
which one you call.

The third and final step that makes wave-optics simulations
tractable is the **slowly-varying envelope approximation** (SVEA).
A beam propagating mostly along $+z$ can be written as

$$
E(\mathbf{r}) = U(\mathbf{r}) e^{+i k z},
$$

where the envelope $U(\mathbf{r})$ varies slowly compared to one
wavelength, $|\partial_z U| \ll k |U|$.  Substituting and dropping
the small $\partial_z^2 U$ term yields the paraxial wave equation

$$
2 i k \partial_z U + \nabla_\perp^2 U = 0,
\qquad \nabla_\perp^2 = \partial_x^2 + \partial_y^2.
$$

Intuitively, the envelope $U$ is the beam's *shape* with its fast
carrier ripple $e^{ikz}$ peeled away.  Light oscillates millions of
times per millimetre; following every crest would be hopeless, so we
factor that out and watch only the slowly-deforming silhouette — a
spreading spot, a forming focus — the way you would track the
slowly-changing outline of a water-wave packet rather than each
individual ripple inside it.  SVEA is the statement that this
silhouette changes gently over a wavelength of travel, which is what
lets the paraxial equation drop the $\partial_z^2$ term.

LumenAiry stores `E` as the **complete** complex field (envelope
times carrier), so the angular spectrum method handles arbitrary
non-paraxial content within Nyquist.  The SVEA is invoked only by the
few explicitly paraxial helpers (the default `lens_model='paraxial'`
quadratic-phase model in `apply_thin_lens`, the ABCD utilities, the
Fresnel kernel).  `apply_thin_lens` also offers exact / sine-condition
models — `lens_model='nonparaxial'`, `'aplanatic'`, and `'local_only'`
— for high-NA work where the paraxial quadratic phase no longer
holds; and strictly, multiplying by a lens phase screen is a thin-
element transmittance, not a full SVEA propagation step in its own
right.  See Goodman, *Introduction to Fourier Optics*, chapter 2 for
the full derivation.

### Material indices

The Helmholtz equation needs $n(\mathbf{r})$, and the index of a real
glass depends on wavelength (dispersion).  You do not hard-code a
number; you look one up from the built-in registry:

```python
import lumenairy as la

n  = la.get_glass_index('N-BK7', 1.55e-6)          # -> ~1.5007 (real)
nc = la.get_glass_index_complex('N-BK7', 1.55e-6)  # -> n + 1j*kappa
la.list_glasses()                                   # every known name
la.search_glasses('SF')                             # fuzzy name search
```

`get_glass_index(glass_name, wavelength)` resolves in a fixed order:
`'air'` -> `1.0`; a registered callable; the built-in 3-term Sellmeier
fit from `SELLMEIER_COEFFICIENTS`; and only then, if you pass a
`(shelf, book, page)` tuple, the optional `refractiveindex.info`
database (the `[glass]` extra — *not* a hard dependency; the hard
deps are just numpy / scipy / matplotlib / psutil).  `GLASS_VALIDITY`
records each fit's wavelength range.

`get_glass_index_complex` returns $n + i\kappa$ following the library's
loss convention (CONVENTIONS.md §6–7): under the $e^{-i\omega t}$ time
factor, $\kappa > 0$ **means absorption**, and a slab of thickness $t$
attenuates the field amplitude by $\exp(-2\pi \kappa t / \lambda)$.
For a custom dispersion law beyond the registry, build a `Material`
and hand it to the propagator chain.

---

## 2. Sign and time conventions

There are two conventions for the time-harmonic factor.  Physics
and optics texts overwhelmingly use $e^{-i\omega t}$; electrical
engineering, control theory, and a handful of imaging libraries
(notably some MATLAB toolboxes) use $e^{+i \omega t}$.  The two are
related by complex conjugation: any field generated under one
convention becomes a valid field under the other after replacing
$E \to E^\ast$.  Sticking with one choice across an entire library
is essential; mixing them causes "off by a sign" bugs that look
like working code right up until a focal-shift measurement comes
out the wrong way.

**LumenAiry uses the physics convention** throughout:

$$
E(\mathbf{r}, t) = E(\mathbf{r}) e^{-i \omega t}.
$$

Three consequences follow immediately.

1. **A wave propagating in $+z$ carries the factor $e^{+i k z}$.**
   The angular spectrum kernel is

   $$
   H(k_x, k_y; z) = \exp \big(i z \sqrt{k^2 - k_x^2 - k_y^2} \big),
   $$

   with a *positive* sign in the exponent.

2. **A converging lens of focal length $f$ adds $\exp(-i k r^2/(2f))$.**
   The negative sign is opposite the EE convention.  In LumenAiry,
   `la.apply_thin_lens(E, f=f, wavelength=wl, dx=dx)` always
   produces a converging field for $f>0$.

3. **Right-handed circular polarization (looking into the source)
   is the Jones vector $(1, +i)/\sqrt{2}$.**  Stokes
   $S_3 > 0$ for RHCP.

Diagnostically, if a field imported from another tool propagates
the wrong way (e.g. the "image plane" gets *less* focused as you
march $z$ forward) the first thing to try is `E = np.conj(E)`.
The second is to flip the sign of any phase term you applied
manually.

### Mapping from common ray-trace tools

Optical-design packages mostly trace rays, not fields, so they do
not commit to a sign convention.  When they *do* surface a wave-
optics field — Zernike OPD maps, exit-pupil scalar amplitudes,
PSFs — they almost always present them in the **same physics
convention** the LumenAiry uses.  In practice the differences are
in coordinate orientations, not phase signs.

| Source tool | LumenAiry equivalent | Notes |
|---|---|---|
| Zemax OpticStudio Huygens PSF | `propagate_through_system(...)` exit-plane field | Same sign convention; Zemax positive Z is into the page, LumenAiry positive z is along propagation. |
| Zemax wavefront-map OPD `[waves]` | `opd = np.angle(E_pupil) * wl / (2*np.pi)` (or `la.wave_opd_2d(...)` for the windowed/unwrapped OPD-in-waves) | Multiply your OPD-in-waves by 2π and `exp(i·)` to recover the phase factor LumenAiry stores. |
| Code V WBE | `apply_real_lens_traced` output | Use `slant_correction=True` for normal-incidence parity. |
| OpticStudio polarization Jones map | `JonesField(Ex, Ey)` | Stokes ordering is identical. |
| HCIPy `Field` | `(E, dx)` pair | HCIPy stores `dx` on the grid; LumenAiry stores it on the call.  Same sign. |
| POPPy `Wavefront` | `(E, dx, wavelength)` triple | Same sign convention; POPPy is `(N, N)`, LumenAiry is `(Ny, Nx)`. |

The single-source-of-truth reference is
[[Theory-and-Conventions#1-sign-convention-exp-i-ω-t]] —
this chapter borrows from it.  When in doubt, re-read that page.

---

## 3. Sampling, grids, and Nyquist for optical fields

The field on a digital grid is a sampled approximation of the
continuous field.  Nothing breaks if you keep the sampling above
Nyquist; everything breaks (aliasing, spurious foci, energy
leaks) below it.  The grid contract is:

- **Shape `(Ny, Nx)`** — NumPy row-major, with `iy = 0` at the
  *top* of the array so `imshow(E)` displays a beam centred on the
  array centre with $+y$ pointing up after a `origin='lower'` flag.
- **Square pitch `dx`** by default; rectangular grids carry an
  optional `dy`.  All distances in metres.
- **Centred grid** — physical coordinate $x = 0$ at array index
  `Nx//2`.  Library helpers generate `x = (arange(Nx) - Nx/2)*dx`.
- **Periodic boundary** — the FFT treats the grid as one tile of
  an infinite periodic field.  Anti-aliasing protection is
  provided by Matsushima-Shimobaba (2009) bandlimiting (enabled
  by default in `angular_spectrum_propagate`).

### Spatial Nyquist

The continuous field can be decomposed into plane-wave
components $e^{i(k_x x + k_y y)}$ with transverse wavenumber
$k_\perp = \sqrt{k_x^2 + k_y^2}$.  A plane wave propagating at
angle $\theta$ from the optical axis has $k_\perp = k \sin\theta$,
i.e. a spatial frequency

$$
f_\perp = k_\perp / 2\pi = \sin\theta / \lambda.
$$

Nyquist demands two samples per period:

$$
\boxed{ dx \le \frac{\lambda}{2 \sin\theta_{\max}} }
$$

The maximum angle a grid with pitch `dx` can represent is

$$
\sin\theta_{\max} = \frac{\lambda}{2 dx}.
$$

Keep in mind: the pixel pitch `dx` is a ruler, and you
cannot measure a ripple finer than two pixels across — that is all
Nyquist is.  A steeply-tilted plane wave projects a *fast* transverse
ripple onto the grid (the steeper the tilt, the finer the ripple), so
the bound $dx \le \lambda/(2\sin\theta_{\max})$ is just "two pixels per
ripple at the steepest angle you actually care about."  Go below that
and the grid mis-reads a too-fine ripple as a coarser one travelling
the wrong way — the aliasing that turns into spurious foci and
wraparound rings.

At $\lambda = 1.55 \mu\mathrm{m}$ and $dx = 5 \mu\mathrm{m}$ the
grid handles tilts up to $\sin\theta_{\max} = 0.155$, i.e. ~8.9°
or NA 0.155 — fine for most paraxial work, marginal for fast
imaging lenses, useless for high-NA microscope objectives.  If
you need NA 0.7, you need $dx \le \lambda / 1.4 \approx \lambda/1.4$ — sub-wavelength pixels.

### Grid-extent and source aperture

For an aperture of half-width $a$ sitting on a grid of extent
$L = N dx$, the field's first diffraction null sits at
$\theta_1 \approx 1.22 \lambda / (2a)$ (circular aperture).
After a propagation distance $z$, the Airy disk has spread to
radius $r_1 \approx 1.22 \lambda z / (2a)$.  Two complementary
constraints follow:

- **Near-field constraint** — the grid must contain the aperture
  *and* its first few diffraction rings.  Rule of thumb:
  $L \ge 4a$.
- **Far-field constraint (Fresnel aliasing)** — the highest spatial
  frequency content $f_{\max} = a/(\lambda z)$ must satisfy
  $f_{\max} \le 1/(2 dx)$.  Equivalently
  $L \ge 2 \lambda z / dx$, which `angular_spectrum_propagate`
  enforces internally with the bandlimit mask.

A single dimensionless number summarises how hard the propagation is
pushing on the grid — the **Fresnel oversampling ratio**

$$
Q \equiv \frac{\lambda z}{N dx^2}
 = \frac{z}{z_\text{grid}},
\qquad z_\text{grid} = \frac{N dx^2}{\lambda},
$$

where $z_\text{grid} = L dx/\lambda$ is the distance at which a
beam filling the grid diffracts by one full pixel.  $Q \lesssim 1$ is
the comfortable band-limited-ASM regime: diffraction has not yet
outgrown the array.  As $Q$ climbs past $1$ the angular spectrum
spills outside the band-limit cone, the mask starts discarding real
power, and you should switch to the scaled-grid propagator (SAS) or
enlarge the grid.  We use $Q$ again in Section 7 as a one-line
diagnostic.

### Padding strategies

If your aperture barely fits the grid, ASM aliasing manifests as
"wraparound" rings on the opposite side of the array after
propagation.  The fix is zero-padding before the propagation and
cropping back afterwards:

```python
import numpy as np
import lumenairy as la

def propagate_with_padding(E, z, wl, dx, pad=2):
    """Pad by factor `pad` (default 2x), propagate, crop back."""
    Ny, Nx = E.shape
    Pad_y, Pad_x = Ny*pad, Nx*pad
    E_pad = np.zeros((Pad_y, Pad_x), dtype=E.dtype)
    E_pad[Pad_y//2 - Ny//2 : Pad_y//2 + Ny//2,
          Pad_x//2 - Nx//2 : Pad_x//2 + Nx//2] = E
    E_out = la.angular_spectrum_propagate(E_pad, z=z, wavelength=wl, dx=dx)
    return E_out[Pad_y//2 - Ny//2 : Pad_y//2 + Ny//2,
                 Pad_x//2 - Nx//2 : Pad_x//2 + Nx//2]
```

Doubling the grid quadruples the FFT cost.  When that hurts, use
the matrix-FFT propagators (`fresnel_propagate_mft`,
`angular_spectrum_propagate_mft`) which decouple input and output
grids: you sample only the part of the output plane you actually
care about.

Rule of thumb for *which fix to reach for*: **pad** when the beam
fills the grid and you genuinely need the full plane at the same
pitch — zero-padding just gives diffraction more empty room to spread
into.  Switch to the **MFT propagators** when you only need a small
output window (a tight focal spot, a single detector ROI) and
doubling the whole grid to get it would be wasteful — the matrix-FFT
samples exactly the output patch and pitch you ask for, no padding
required.

### Evanescent-wave guard rails

When $k_\perp > k$ the longitudinal wavenumber
$k_z = \sqrt{k^2 - k_\perp^2}$ is imaginary and the corresponding
plane-wave component is *evanescent* — it would decay exponentially
in a true near-field calculation.  On a propagating grid those
components are also exactly where sub-Nyquist numerical garbage lives.

LumenAiry handles this with a real-valued mask, not a complex square
root.  The ASM kernel forms $k_z^2 = k^2 - k_\perp^2$ as a real array,
builds the boolean mask `prop = kz_sq > 0`, takes the square root only
inside that propagating cone, and writes

$$
H(k_x,k_y;z) = \begin{cases}
 e^{ i k_z z}, & k_z^2 > 0 \quad(\text{propagating}) \\[2pt]
 0, & k_z^2 \le 0 \quad(\text{evanescent})
\end{cases}
$$

(see `asm.py`).  So evanescent components are **zeroed, not
exponentially decayed**, no complex `sqrt` is taken, and no `NaN` can
ever appear.  Turning off the band-limit with `bandlimit=False`
removes only the *Matsushima–Shimobaba (2009) far-field anti-aliasing
mask*; it does **not** re-enable evanescent decay — the
$k_\perp > k$ cone is zeroed regardless of `bandlimit`.  In other
words this transfer function never models evanescent fields at all.
For genuine sub-wavelength / near-field work where evanescent decay
carries physics, you need a different tool (a near-field Huygens–
Fresnel or full-vector propagator), not a flag on the ASM.  This is
the same "zeroed, not decayed" behaviour behind the band-limit
power-loss diagnostic in [Section 7](#7-worked-example-energy-conservation-through-the-asm).

### Anti-aliasing checklist

Before any propagation, ask three questions.

1. **Is `dx` small enough for the largest angle in the source?**
   Compute $\sin\theta_{\max} = \lambda/(2 dx)$ and confirm your
   beam's marginal ray is well inside it.

2. **Is $L = N dx$ large enough for the propagation distance?**
   Compute the Fresnel-aliasing bound
   $L \ge 2 \lambda z / dx$ for the smallest feature you care
   about.  When in doubt, zero-pad.

3. **Are the source amplitudes near the grid edge negligibly
   small?**  A field with non-zero support at $|x| = L/2$ has
   already wrapped around.  Apply a soft taper
   (`apply_gaussian_aperture`) or pad the grid.

See [[Physics-III-Free-Space-Propagation]] for the matched-grid
recipes used in practice.

---

## 4. Intensity, power, flux, and units

The complex amplitude `E(x, y)` carries the optical phase; the
intensity is

$$
I(x, y) = |E(x, y)|^2,
$$

in whatever units `E` was given in.  LumenAiry's source factories
default to **power-normalisation** for mode-family beams (HG, LG,
top-hat, annulus, fiber-mode) — the integrated intensity is unity:

$$
\iint I(x, y) dx dy = 1.
$$

The bare `create_gaussian_beam` defaults to **peak-normalisation**
(`normalize='peak'`) so the on-axis amplitude is 1, but
`normalize='power'` is also available and is preferred when
chaining or comparing.  On a discrete grid the integral becomes a
sum:

$$
P = \sum_{i,j} |E_{ij}|^2 \cdot dx dy.
$$

That's the function `la.beam_power(E, dx)` (with optional `dy`).
A photon flux follows from $\Phi = P / (\hbar \omega)$; a
photons-per-pixel-per-second from $I_{ij}\ dx\ dy / (\hbar\omega)$.

Common pitfalls.

- **Forgetting the `dx^2` factor.**  `np.sum(np.abs(E)**2)` gives
  you the *array* sum, not the power; multiply by the pixel area.

- **Mixing peak- and power-normalised beams.**  A peak-normalised
  Gaussian and a power-normalised Gaussian have the same shape
  but different absolute scales; if you add or interfere them
  without re-normalising, the cross terms will surprise you.
  When in doubt, always end with `E /= np.sqrt(la.beam_power(E, dx))`.

- **Resampling without re-normalising.**  Doubling `dx` halves
  the array but quadruples the per-pixel intensity if you want to
  preserve total power.  `la.resample_field` handles this for you;
  hand-rolled resamples often don't.

- **Calling intensity what you mean by irradiance.**  In strict
  radiometry, *intensity* is power per solid angle and *irradiance*
  is power per area.  LumenAiry follows the physics-optics
  convention where $|E|^2$ is called intensity and has units of
  power per area; the radiometric distinction is rarely needed and
  is documented explicitly in the few places it matters (e.g.
  `analysis/detector.py`).

For absolute power calibration in watts, the user scales `E` to
match a measured input power; the library does not impose a unit
on `|E|^2` other than "consistent with whatever `E` was passed in".

---

## 5. Backends: NumPy / CuPy / JAX / pyFFTW

LumenAiry runs on four array backends, dispatched on the type of
the input array.  You do not pick one ahead of time; you pass in
the array you have and the library does the right thing.

**Which one do I actually use?**  In practice, start with plain NumPy
arrays on the CPU and change nothing — that is the right answer for
the vast majority of work.  Hand the *same* functions a CuPy array
when grids grow past a few thousand pixels *and* you have an NVIDIA
GPU.  Hand them a JAX array only when you need gradients (e.g. to
optimise a prescription end-to-end).  You never `import` a backend and
you never branch on it: the *type of the array you pass in* decides,
and the library dispatches at that boundary.

| Backend | When it wins | Opt-in |
|---|---|---|
| **NumPy + pyFFTW** | Single-machine CPU; large grids (`N >= 256`). The pyFFTW path is multi-threaded with per-shape plan caching. | Default; install `pyfftw`. |
| **NumPy + scipy.fft** | Same as above but with `workers=-1` pocketfft. The automatic fallback when pyFFTW is absent, the grid is below `FFTW_MIN_SIZE`, or a plan has been blacklisted. | Set `lumenairy.propagators.propagation.USE_PYFFTW = False` (or `la.reset_fft_backend()` after clearing it). |
| **CuPy** | NVIDIA GPU; very large grids (`N >= 2048`) or batched calls. Sub-second 8k×8k ASM is routine on consumer hardware. | Pass a `cp.ndarray` in, or set `use_gpu=True` on factories. |
| **JAX** | Automatic differentiation for optimisation; XLA-jitted pipelines on CPU / GPU / TPU. | Pass a `jnp.ndarray` in. |

The dispatch entry point is `lumenairy.backend.array.array_namespace`:

```python
from lumenairy.backend import array_namespace, backend_name

def my_propagator(E, dx, wl, z):
    xp = array_namespace(E)            # numpy, cupy, or jax.numpy
    k = 2 * xp.pi / wl
    Ny, Nx = E.shape
    fx = xp.fft.fftfreq(Nx, dx)
    fy = xp.fft.fftfreq(Ny, dx)
    FX, FY = xp.meshgrid(fx, fy)
    Kz = xp.sqrt(xp.array(k**2 - (2*xp.pi*FX)**2 - (2*xp.pi*FY)**2 + 0j))
    H = xp.exp(1j * z * Kz)
    return xp.fft.ifft2(xp.fft.fft2(E) * H)
```

The same function takes a NumPy array and runs on the CPU, a CuPy
array and runs on the GPU, or a JAX array and gets `jit`/`grad`'d
for free.  Inside the library every propagator follows this
pattern.

### CPU thread control

`la.set_fft_threads(n)` pins the pyFFTW / scipy.fft thread pool:

```python
import lumenairy as la
la.set_fft_threads(8)          # 8 threads per call
la.set_fft_threads(None)        # restore affinity-aware default
```

Inside a `multiprocessing.Pool` you usually want
`la.set_fft_threads(1)` in each worker to avoid oversubscription
(N workers × N threads each = $N^2$ contention).  See
[[Function-Reference-Backend]] for the full list of knobs.

### Which path am I on? (diagnostics)

To confirm *which* FFT path a given array will actually take — without
running a propagation — call `fft_backend_for`:

```python
from lumenairy.backend import fft_backend_for, backend_name, to_numpy
import numpy as np

fft_backend_for(np.zeros((512, 512), complex))
# -> 'pyfftw'  ('scipy.fft' / 'numpy.fft' / 'cupy' / 'jax' otherwise)
```

For CPU NumPy arrays the selection order is fixed: **pyFFTW** (if
installed and `N >= FFTW_MIN_SIZE` and the shape is not blacklisted)
-> **scipy.fft** with `workers=-1` -> **numpy.fft** as the last
resort.  `backend_name(E)` reports the array backend itself
(`'numpy'` / `'cupy'` / `'jax'`).  When you need to move a field
across backends at an I/O boundary — say, pull a result off the GPU
to write a file — use `to_numpy(E)` and `to_backend(E, 'cupy')`
rather than touching CuPy/JAX directly.

### GPU memory

CuPy uses lazy device allocation.  An 8192×8192 complex128 field
costs 1 GiB on the device; the ASM allocates three of them.  Use
`la.array_bytes((Ny, Nx), 'complex128')` and
`la.print_memory_report(planned_cost_bytes=...)` to predict cost
before triggering OOMs.

### JAX-traced variants

Most propagators and elements work directly under `jax.jit` and
`jax.grad` provided the inputs are JAX arrays.  The library does
*not* re-import its modules under JAX — it dispatches at the
boundary, which keeps a single code path for all backends.  See
[[Function-Reference-Optimization]] for the canonical
"differentiable propagation through a real lens" recipe.

---

## 6. Data contracts: Field and Result

LumenAiry has two pieces of light-weight, opt-in state.  The
narrative below explains *why* they exist and how they fit into the
larger flow.  The **canonical API tables** for both dataclasses
live in [Function-Reference-Sources](Function-Reference-Sources#source);
treat that page as the single source of truth and report any drift
between this section and that page as a bug against the foundations
chapter (this page summarises; the reference defines).

### The smart `propagate` dispatcher

Underneath both pieces of state sits one entry point.  The top-level
`la.propagate(E, *, z=, wavelength=, dx=, method='auto', accuracy=, output_grid=, output_dx=, return_result=)`
is the function that `Source.propagate` wraps.  With `method='auto'`
it inspects the geometry and picks a member of `la.VALID_METHODS`
(`'asm'`, `'sas'`, `'fresnel'`, `'fraunhofer'`, `'rs'`, `'maslov'`,
`'asymptotic'`, `'gbd'`, `'hfpi'`, `'hf'`, `'mhs'`); supplying
`output_grid` / `output_dx` auto-promotes the ASM / Fresnel /
Fraunhofer members to their matrix-FFT variants.  To see the decision
*without* running it, call
`la.which_propagator(E, z, wavelength, dx)`, which returns
`{'method', 'reason', 'fresnel_number'}`.  The method-by-method
treatment lives in [[Physics-III-Free-Space-Propagation]] and
[[Function-Reference-Propagation]].

### The `Source` (bundled field + metadata)

The complex field on its own is just an ndarray; it does not
know its own pitch or wavelength.  When you want to carry that
metadata around, wrap the field in a `Source`:

```python
import lumenairy as la

src = la.Source.gaussian(
    w0=1e-3, N=1024, dx=5e-6, wavelength=1.55e-6,
    name='collimated probe',
)
print(src)
# Source(shape=(1024, 1024), dx=5e-06m, wavelength=1550.0nm,
#        source_point=(0.0, 0.0), name='collimated probe')

focused = src.propagate(method='asm', z=0.100)
psf_plane = focused.propagate(method='gbd', prescription=lens_rx)
print(psf_plane.name)        # 'collimated probe->asm->gbd'
```

A `Source` is a `@dataclass` holding:

| Field | Meaning |
|---|---|
| `E`   | Complex ndarray on `(Ny, Nx)` grid (NumPy / CuPy / JAX). |
| `dx`  | Sample spacing [m]. |
| `wavelength` | Vacuum wavelength [m]. |
| `source_point` | Object-plane $(x_0, y_0)$ used by asymptotic and LG-tensor propagators; ignored otherwise. |
| `name` | Optional human-readable label, threaded through descendants for trace-ability. |
| `dy` | Optional anamorphic y-pitch [m]; defaults to `dx` (square grid). Last field, so positional `Source(E, dx, wavelength)` still works. |

The dataclass is intentionally minimal — five user-facing fields
(`E`, `dx`, `wavelength`, `source_point`, `name`) plus the optional
anamorphic `dy`, i.e. essentially just the things every propagator
needs to know about a beam.  Anything else (a Zernike decomposition, a
measured aberration map, a calibration table) belongs in a sibling
object, not on the `Source`.

**When do I reach for each?**  A bare ndarray is perfectly fine for a
one-shot calculation.  Reach for a `Source` when you want the field to
*remember its own* `dx` and `wavelength` so you can chain
`.propagate()` calls without re-passing them — the metadata rides
along and the auto-generated `name` gives you a trace of what was
done.  Reach for a `PropagationResult` (next) when you need the audit
trail: every intermediate plane, the method used, the output pitch —
exactly what you want for a propagation movie or for debugging where
power went.

### The `PropagationResult` (what was actually done)

The bare `create_*` source helpers, the `propagate(...)` dispatcher,
and `angular_spectrum_propagate` return a *plain ndarray* by
default.  Pass `return_result=True` to those bare functions and you
get a `PropagationResult` instead; `Source.propagate`, by contrast,
returns a fresh `Source` (so you can keep chaining), not a
`PropagationResult`.  The result object carries:

| Field | Meaning |
|---|---|
| `field`   | The exit-plane complex field. |
| `dx`      | Sample spacing on the *output* grid. |
| `wavelength` | Wavelength used. |
| `z`       | Exit-plane z-coordinate (when meaningful). |
| `method`  | Method label (`'asm'`, `'gbd'`, `'mhs:gbd'`, ...). |
| `history` | List of `(label, field, dx)` for multi-stage propagators. |
| `intermediates` | Shorthand: `[h[1] for h in history]`. |
| `metadata` | Free-form dict for propagator-specific outputs. |
| `dy` | Output y-pitch [m]; defaults to `dx` for square-grid kernels. |

It also exposes the `dx_out` / `dy_out` aliases (matching the
`(E_out, dx_out, dy_out)` tuple-kernel naming) and a `labels()` helper
that returns the ordered plane labels from `history` (or `[]`).

`PropagationResult` has the property `shape`, defines `__iter__`
so that the two-tuple unpack `E, intermediates = result` works
(this is the backward-compatibility hook for the old
`propagate_through_system(...)` signature — "iterates" here is
strictly a 2-element tuple unpack, not a yielded sequence), and
has `__array__` so `np.asarray(result)` returns the field.  You
can also call `result.to_source()` to drop it back into a fresh
`Source` for chaining.

### Grid-preserving vs grid-changing returns

Some propagators preserve the input grid (ASM, GBD, MHS,
near-field Huygens–Fresnel); some change it (Fresnel-MFT and
Fraunhofer-MFT compute on a user-specified output grid; the
matrix-FFT propagators decouple input and output `dx`).  The
`PropagationResult.dx` *always* reflects the **output** sample
spacing, which is the spacing on the returned `field`.  In the
grid-preserving case it equals the input `dx`; in the
grid-changing case it equals the requested `output_dx`.  When
chaining with `Source.propagate(method='fresnel', z=z,
output_dx=new_dx)` — `'fresnel'` is the valid method string, and it
auto-promotes to the Fresnel-MFT kernel internally as soon as an
output grid is supplied — the returned `Source` carries `new_dx` so
the next call sees the correct pitch.

---

## 7. Worked example: energy conservation through the ASM

The cleanest sanity check on conventions and units is that free-
space propagation conserves power to machine precision.  This is a
direct consequence of the ASM transfer function being a
multiplication by a complex unit on every propagating mode — no
absorbing media, no aperture, the FFT is unitary, the IFFT is its
inverse.

Why this *must* hold, physically: propagation through free space only
rotates the phase of each plane-wave component around the unit circle
($|H| = 1$ for every propagating mode).  Rotating phases never touches
amplitudes, so total power is conserved down to floating-point round-
off.  The corollary is the useful part — when this check shows power
*dropping*, no physics has broken; it means some of your beam's plane-
wave components have fallen outside the band-limit cone (the
evanescent / aliasing zone, where $H$ is set to $0$, not $|H|=1$) and
were discarded.  A power drop is the simulation telling you the grid
is too coarse or too small, full stop.

```python
import numpy as np
import lumenairy as la

# ---- Source ----------------------------------------------------------
wl   = 1.55e-6
N    = 1024
dx   = 5e-6
w0   = 1.0e-3
sigma = w0 / np.sqrt(2)
E0, x, y = la.create_gaussian_beam(N, dx, wl, sigma=sigma,
                                    normalize='power')

# ---- Propagate -------------------------------------------------------
E1 = la.angular_spectrum_propagate(E0, z=0.250, wavelength=wl, dx=dx)

# ---- Power check -----------------------------------------------------
P0 = np.sum(np.abs(E0)**2) * dx**2
P1 = np.sum(np.abs(E1)**2) * dx**2

print(f'P0 = {P0:.15f}')
print(f'P1 = {P1:.15f}')
print(f'|P1 - P0| / P0 = {abs(P1 - P0) / P0:.2e}')
# |P1 - P0| / P0 = 4.3e-16   (i.e., 1 ULP)
```

If the relative power drift exceeds $\sim 10^{-12}$, you almost
certainly have one of three problems: the beam clipped the grid
edge (so power literally escaped through the periodic boundary —
look for support near $|x| = L/2$); the propagation distance
violated Fresnel sampling so the bandlimit zeroed out some of your
field; or you accidentally applied a non-unitary operation
(`np.fft.fft2` instead of `la.angular_spectrum_propagate`,
forgetting `ifftshift`).

The $10^{-16}$ relative error above holds only when the
band-limited modes are *empty* — i.e. the beam's angular
spectrum is fully contained inside the bandlimit cone.  When
that condition is violated (a too-narrow Gaussian, a propagation
distance large enough that diffraction has filled the grid),
the conservation check shows real power drop rather than
floating-point noise.  That is the cleanest single diagnostic
for "your $Q$ exceeded 1; switch to SAS or enlarge the grid":

```python
sigma_tight = 5e-6     # 5 um -- much smaller than 100 um above
E0 = la.create_gaussian_beam(N=N, dx=dx, wavelength=wl,
                              sigma=sigma_tight)[0]
P0 = np.sum(np.abs(E0)**2) * dx**2
E1 = la.angular_spectrum_propagate(E0, z=0.250, wavelength=wl, dx=dx)
P1 = np.sum(np.abs(E1)**2) * dx**2
print(f'|P1 - P0| / P0 = {abs(P1 - P0) / P0:.2e}')
# |P1 - P0| / P0 = 0.4   <- bandlimit ate 40% of the power.
# Q = wl * z / (N * dx**2) ~ 15 (>> 1; see Section 3) -> SAS or pad.
```

(That `Q = lambda z / (N * dx**2)` is the Fresnel oversampling ratio
defined in [Section 3](#3-sampling-grids-and-nyquist-for-optical-fields):
$Q \gg 1$ means diffraction has outgrown the grid, which is exactly the
condition under which the band-limit mask starts discarding real power.)

The same one-liner serves as the regression test for every new
propagator added to the library.  Add the **opposite-z round-trip
test** for extra confidence:

```python
E_back = la.angular_spectrum_propagate(E1, z=-0.250, wavelength=wl, dx=dx)
print('|E_back - E0|_inf =', np.max(np.abs(E_back - E0)))
# |E_back - E0|_inf = 6.7e-15
```

If propagation is unitary you should get the input back to ULP.
LumenAiry's regression suite enforces this as a hard ceiling at
$10^{-12}$ for every grid size that hits the pyFFTW path.

---

## Appendix A. Why square grids are the right default

Practical experience teaches that `Ny == Nx` and `dy == dx` is the
right *default* even though the library supports rectangular
grids.  Rectangular pitch breaks angular isotropy of the ASM, so
diffraction rings turn into ellipses; rectangular shape costs you
the convenience of using `N` as a single tuning parameter and
forces you to write `(Ny, Nx)` everywhere.  Pick one of the two:

- Use **square pitch, square shape** for almost everything.
- Use **square pitch, rectangular shape** when you have a strongly
  asymmetric source (e.g. a slot aperture).  Pass `(Ny, Nx)` to
  the source factories that accept it.
- Use **rectangular pitch** only if a hardware detector forces it
  on you, and pass `dy` explicitly to every function that takes it.

The library does not silently broadcast `dx` to `dy`.  If you
forget the `dy` kwarg on a function that needs it, you get the
square-pitch behaviour, which on a rectangular grid is a quiet
bug.  When working on rectangular pitch, audit your call sites.

## Appendix B. The FFT plan cache

`la.set_pyfftw_planner('FFTW_ESTIMATE' | 'FFTW_MEASURE' |
'FFTW_PATIENT' | 'FFTW_EXHAUSTIVE')` controls the planner.
`ESTIMATE` is the default — it picks a plan from heuristics and takes
microseconds.  `MEASURE` actually times candidate plans (seconds the
first time, re-used thereafter, cached in `~/.pyfftw_wisdom`); use for
batch jobs that re-use the same grid for thousands of iterations.
`PATIENT` and `EXHAUSTIVE` search progressively harder (and plan
progressively slower) and are rarely worth it outside a fixed-shape
production loop.

The plan cache is keyed on `(shape, dtype, direction, threads)`.
`la.warmup_fft_plans(shapes, dtype, threads)` pre-builds plans for
a sequence of shapes so the first real call is fast.

Two cache knobs matter after a memory crunch:

- `la.reset_fft_backend()` — clears the plan cache *and* the
  bad-shape blacklist, so big FFTs that fell back to scipy during a
  transient OOM can retry the fast pyFFTW path once the pressure is
  off.
- `la.set_fft_plan_cache_size(n)` — caps how many distinct plans stay
  resident (default 8).  Lower it when many shapes are churning
  through and the cached aligned workspaces are themselves the memory
  problem.

## Appendix C. Memory-safe operation sizing

The helpers in `lumenairy.memory` give a fast way to predict
whether an operation will fit in RAM before it runs.  The recipe:

```python
import lumenairy as la

shape = (8192, 8192)
cost = la.estimate_op_memory(shape, dtype='complex128', n_work_arrays=3)
la.print_memory_report(planned_cost_bytes=cost)
# Memory: 96.8 GB free / 128.0 GB total (24% used) -
#   planned op: 3.00 GB [OK]

batch = la.pick_batch_size(n_items=144,
                            cost_per_item=la.array_bytes(shape))
# batch == 24 on a 128 GB machine
```

`la.set_max_ram(value)` overrides the auto-detected RAM budget
(useful inside HPC cgroup containers where psutil under-reports).
See [[Function-Reference-Backend]] for the rest.

---

## See also

- [[Theory-and-Conventions]] — the single-page conventions
  reference card.
- [[Physics-II-Sources]] — the next chapter: how to build the
  fields this chapter describes.
- [[Physics-III-Free-Space-Propagation]] — putting the ASM
  through its paces.
- [[Function-Reference-Backend]] — `set_fft_threads`,
  `set_pyfftw_planner`, `array_namespace`, RAM helpers.
- [[Function-Reference-Sources]] — full API surface for
  source factories.
- [[Function-Reference-Propagation]] — `angular_spectrum_propagate`
  and friends.
- [[Function-Reference-Storage]] — `PropagationResult` serialisation.
- `lumenairy.angular_spectrum_propagate`, `lumenairy.beam_power`,
  `lumenairy.Source`, `lumenairy.PropagationResult`,
  `lumenairy.set_fft_threads`, `lumenairy.array_bytes`.
