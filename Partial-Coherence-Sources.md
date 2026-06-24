# Partial-Coherence Sources and the Mutual Coherence Function

> Verified against LumenAiry **v5.14.3**.
> Source modules: `lumenairy/sources/core.py`,
> `lumenairy/propagators/ensemble.py`,
> `lumenairy/analysis/coherence.py`.
> Companion chapters: [[Physics-X-Coherence-and-Polychromatic]],
> [[Function-Reference-Sources]], [[Theory-and-Conventions]].

Every other source in the library hands you **one** complex field — a
single, deterministic wavefront with a fixed phase at every pixel.  That
is a *fully coherent* beam: a laser, a single-mode fibre, an ideal point
source.  Real light is rarely so well behaved.  The light from a thermal
lamp, an LED, the Sun, or a multimode fibre is **partially coherent** —
and partial coherence cannot be written as one wavefront at all.  This
page documents the small family of LumenAiry tools that build, transport,
and analyse partially-coherent light: the Schell-model source factories,
the `PartialCoherenceMCF` container, the `propagate_ensemble` helper, and
the Köhler / extended-source imaging consumers.

All spatial inputs are SI metres and the library keeps the
$e^{-i\omega t}$ time convention throughout (see
[[Theory-and-Conventions]]).

---

## Why partial coherence

Imagine watching the electric field wiggle up and down
at two points on a wavefront, $\mathbf{r}\_1$ and $\mathbf{r}\_2$.  In a
perfectly *coherent* beam the two points wiggle in lockstep forever: know
the field at $\mathbf{r}\_1$ and you know it at $\mathbf{r}\_2$, for all
time.  In a perfectly *incoherent* beam every point dances to its own
private, uncorrelated tune: knowing one tells you nothing about its
neighbour.  Almost all real light sits **between** these two extremes —
two points "vibrate together" if they are closer than some characteristic
distance, the **coherence length** $\sigma_g$, and drift apart if they
are farther than that.

A laser has $\sigma_g$ far larger than the beam; the whole field marches
in step (coherent).  A frosted bulb has $\sigma_g$ of order a wavelength;
only immediate neighbours are correlated (nearly incoherent).  An LED or
a star lands in the middle.

**Why one wavefront cannot represent it.**  A single complex array
$E(\mathbf{r})$ encodes a single, fixed phase relationship between every
pair of points — that is the *definition* of coherent.  To capture
*partial* coherence you must describe a **statistical ensemble**: a whole
population of equally-likely instantaneous wavefronts whose phase
relationships are correlated only out to $\sigma_g$.  LumenAiry represents
that population literally, as a stack of independent realisations

$$
E_k(\mathbf{r}), \qquad k = 1, 2, \ldots, n_\mathrm{realizations},
$$

stored as a single `(n_realizations, Ny, Nx)` complex array.  The
physically observable quantity — the time-averaged intensity — is the
*ensemble average of the per-realisation intensities*:

$$
I_\mathrm{partial}(\mathbf{r}) = \big\langle |E_k(\mathbf{r})|^2 \big\rangle_k .
$$

This is the canonical Wolf result for a Schell-model source (Goodman,
*Statistical Optics*, §5.5; Mandel & Wolf, *Optical Coherence and Quantum
Optics*, §4.3).  You propagate **each** realisation coherently through
*any* ordinary propagator and then average intensities — the random
speckle of each individual realisation washes out, and what survives is
the true partially-coherent image.

**The two limits, as code-level knobs.**  For a Gaussian-Schell beam of
intensity-waist $w_0$ and coherence length $\sigma_g$:

| Limit | Coherence kernel | What you get |
|---|---|---|
| $\sigma_g \to \infty$ (specifically $\sigma_g \gg w_0$) | $\mu \to 1$ everywhere | a coherent Gaussian beam of waist $w_0$ (rank-1 MCF) |
| $\sigma_g \to 0$ (specifically $\sigma_g \ll dx$) | $\mu \to \delta$ | a fully incoherent disk (diagonal MCF) |

**When to reach for this page.**  Any time the illumination is *not* a
single coherent mode: speckle-reduction studies, LED / thermal
illumination, étendue-limited sources, microscope-condenser (Köhler)
imaging, lithography partial-coherence ($\sigma$-factor) modelling, or
turbulence-ensemble averaging.

---

## The Schell-model source factories

A **Schell-model** source is the workhorse model of partial coherence.
Its mutual coherence function factorises into a deterministic intensity
envelope times a *shift-invariant* complex coherence kernel that depends
only on the separation $\mathbf{r}\_1 - \mathbf{r}\_2$:

$$
J(\mathbf{r}_1, \mathbf{r}_2) = \sqrt{I(\mathbf{r}_1) I(\mathbf{r}_2)} 
\mu(\mathbf{r}_1 - \mathbf{r}_2),
\qquad
\mu(\Delta\mathbf{r}) = \exp\left(-\frac{|\Delta\mathbf{r}|^2}{2 \sigma_g^2}\right).
$$

The three factories below all synthesise an ensemble whose empirical
two-point correlation is exactly this Gaussian kernel.  Under the hood
each realisation is band-limited complex white noise filtered in
Fourier space by $H(\mathbf{k}) = \exp(-|\mathbf{k}|^2\sigma_g^2/4)$
(Goodman §5.5), so that the phase correlation reads

$$
\langle\phi(\mathbf{r}_1)\phi^\ast(\mathbf{r}_2)\rangle \propto
\exp\left(-\frac{|\mathbf{r}_1-\mathbf{r}_2|^2}{2\sigma_g^2}\right),
$$

then multiplied by the amplitude envelope $\sqrt{I(\mathbf{r})}$.

### Return contract (read this first)

All three factories share the same return contract, controlled by the
keyword-only `return_kind`:

- **`return_kind='ensemble'`** *(default)* — returns the 4-tuple
  `(E_ensemble, dx, dy, wavelength)`, where `E_ensemble` is a complex
  array of shape `(n_realizations, Ny, Nx)`.  This is the raw ensemble;
  you feed it to [`propagate_ensemble`](#propagating-partial-coherence-propagate_ensemble)
  or average intensities yourself.
- **`return_kind='mcf'`** — returns a
  [`PartialCoherenceMCF`](#the-partialcoherencemcf--mcf-class) instance
  (the dense or modal mutual coherence function) for inspection and
  analysis.

> **Migration note (v4.15.1).**  The pre-v4.15.1 single-field return
> `(E_2d, x, y)` is gone.  These factories now deliver *actual* partial
> coherence as an ensemble (or an MCF), never a collapsed single field.
> The one-release `DeprecationWarning` that flagged the change was
> retired in v4.16.1; the default path is now silent.

Common keyword-only knobs: `n_realizations` *(int, default 16)*, `dy`
*(default `dx`)*, `seed` *(int, for reproducible RNG)*, `dtype` *(complex
dtype of the ensemble; ignored on the `'mcf'` path, which is always
`complex128`)*, and the three MCF-builder pass-throughs `max_full_N`
*(default 64)*, `n_modes` *(default `None`)*, `energy_threshold`
*(default 0.99)* — see the MCF section for what those do.

### `create_gaussian_schell_source`

```python
create_gaussian_schell_source(
    *, N, dx, wavelength, w0, sigma_g,
    n_realizations=16, dy=None, seed=None, dtype=None,
    return_kind='ensemble', max_full_N=64, n_modes=None,
    energy_threshold=0.99)
```

The canonical Gaussian-Schell beam: a **Gaussian intensity envelope** of
$1/e^2$ *intensity* radius `w0` (so amplitude $\propto e^{-r^2/w_0^2}$)
times the **Gaussian coherence kernel** of width `sigma_g`.

**Parameters**

- **`N`** *(int)* — square grid size ($N\times N$).
- **`dx`** *(float)* — grid pitch in x [m].
- **`wavelength`** *(float)* — vacuum wavelength [m].
- **`w0`** *(float)* — Gaussian $1/e^2$ *intensity* radius of the beam
  envelope [m].  Must be positive and finite.
- **`sigma_g`** *(float)* — Gaussian transverse coherence length [m].
  Must be $> 0$.  `sigma_g >> w0` approaches the coherent limit;
  `sigma_g << dx` approaches the incoherent limit.

**Returns** — `(E_ensemble, dx, dy, wavelength)` by default, or a
`PartialCoherenceMCF` when `return_kind='mcf'`.

```python
import lumenairy as la

ens, dx, dy, wl = la.create_gaussian_schell_source(
    N=128, dx=2e-6, wavelength=633e-9,
    w0=20e-6, sigma_g=5e-6,
    n_realizations=64, seed=0)
ens.shape          # (64, 128, 128)
```

### `create_schell_model_source`

```python
create_schell_model_source(
    *, N, dx, wavelength, intensity_profile, coherence_length,
    n_realizations=16, dy=None, seed=None, dtype=None,
    return_kind='ensemble', max_full_N=64, n_modes=None,
    energy_threshold=0.99)
```

The generalisation of the Gaussian-Schell factory to an **arbitrary
intensity profile**.  You supply the time-averaged intensity map; the
factory imposes the same Gaussian coherence kernel on top of it.

**Parameters that differ from the Gaussian factory**

- **`intensity_profile`** *(ndarray `(N, N)`, real ≥ 0)* — the
  time-averaged source intensity $I(\mathbf{r})$.  Must match the grid
  shape exactly and be non-negative.  The ensemble amplitude is
  $\sqrt{I}$.
- **`coherence_length`** *(float)* — Gaussian transverse coherence
  length [m]; the role `sigma_g` plays above.  Must be $> 0$.

```python
import numpy as np, lumenairy as la

# Top-hat intensity with a soft edge, partially coherent.
x = (np.arange(128) - 64) * 2e-6
X, Y = np.meshgrid(x, x)
I = (X**2 + Y**2 < (40e-6)**2).astype(float)

ens, dx, dy, wl = la.create_schell_model_source(
    N=128, dx=2e-6, wavelength=633e-9,
    intensity_profile=I, coherence_length=8e-6,
    n_realizations=32, seed=1)
```

### `create_annular_incoherent_source`

```python
create_annular_incoherent_source(
    *, N, dx, wavelength, inner_radius, outer_radius,
    n_realizations=16, dy=None, seed=None, dtype=None,
    return_kind='ensemble', max_full_N=64, n_modes=None,
    energy_threshold=0.99)
```

A **spatially-incoherent ring** source — the classic off-axis annular
illuminator used in partial-coherence imaging and lithography.  Every
pixel inside the annulus carries an *independent* uniform $(-\pi, \pi)$
random phase, so the coherence kernel is a delta function at the pixel
scale (fully incoherent at the source plane).  The common amplitude is
the unit-norm annular indicator function (power normalised to 1 per
realisation).

**Parameters**

- **`inner_radius`** *(float, m)* — annulus inner radius; must be
  $\ge 0$.
- **`outer_radius`** *(float, m)* — annulus outer radius; must be
  finite and strictly $>$ `inner_radius`.

> ⚠️ **RADII here, DIAMETERS in the coherent twin — the API trap.**
> This *incoherent* factory takes keyword-only **radii** (`inner_radius`,
> `outer_radius`).  The deterministic *coherent* ring,
> [`create_annular_beam`](Function-Reference-Sources#create_annular_beam),
> takes **diameters** (`outer_diameter`, `inner_diameter`).  They are
> different physical objects — one is a single fixed-phase ring field,
> the other a random-phase incoherent ensemble — and they parameterise
> the geometry in different units.  Passing a diameter where a radius is
> expected silently doubles your ring.  Always name the keyword.

```python
import lumenairy as la

# Incoherent annular illuminator, 30-50 um radius ring.
ens, dx, dy, wl = la.create_annular_incoherent_source(
    N=128, dx=1e-6, wavelength=550e-9,
    inner_radius=30e-6, outer_radius=50e-6,
    n_realizations=48, seed=7)
```

---

## The `PartialCoherenceMCF` / `MCF` class

The **mutual coherence function** (MCF) is the single
object that *quantifies* partial coherence.  It answers one question for
every pair of points: "If I know the field at $\mathbf{r}\_1$, how
predictable is it at $\mathbf{r}\_2$?"  For a laser the answer is "totally
predictable, everywhere"; for thermal light it falls off as the two
points separate beyond the coherence length.  Formally,

$$
J(\mathbf{r}_1, \mathbf{r}_2) = \big\langle E(\mathbf{r}_1) E^\ast(\mathbf{r}_2)\big\rangle ,
$$

a Hermitian, positive-semidefinite two-point correlation.  Its diagonal
is the intensity, $I(\mathbf{r}) = J(\mathbf{r}, \mathbf{r})$, and its
normalised form is the **complex coherence factor**

$$
\mu(\mathbf{r}_1, \mathbf{r}_2) = \frac{J(\mathbf{r}_1, \mathbf{r}_2)}{\sqrt{I(\mathbf{r}_1) I(\mathbf{r}_2)}},
\qquad 0 \le |\mu| \le 1,
$$

with $|\mu| = 1$ fully coherent and $|\mu| = 0$ fully incoherent (the
bound is the Schwarz inequality).

`PartialCoherenceMCF` is the container for this object; `MCF` is a thin
top-level alias for the same class (`la.MCF is la.PartialCoherenceMCF`).

### Two storage forms — `from_ensemble`

```python
PartialCoherenceMCF.from_ensemble(
    ensemble, *, dx, dy, wavelength,
    max_full_N=64, n_modes=None, energy_threshold=0.99)
```

Builds an MCF from an `(n_realizations, Ny, Nx)` ensemble and **chooses
the storage form automatically** based on grid size — because the dense
MCF is an $(N\_\mathrm{pix} \times N\_\mathrm{pix})$ matrix and grows as the
*fourth* power of the linear grid size:

- **Dense (`J_full`)** — used when $N_y N_x \le$ `max_full_N`²
  (default `max_full_N=64`, i.e. up to $64\times64$ grids).  Stores the
  full $(N\_\mathrm{pix} \times N\_\mathrm{pix})$ matrix
  $J = \tfrac{1}{n_r} E\_\mathrm{mat}^{\mathsf H} E\_\mathrm{mat}$
  (Hermitian, positive-semidefinite).  Exact — every two-point query
  reads the matrix directly.
- **Modal (coherent-mode / Karhunen–Loève)** — used above that size.
  Instead of the dense matrix it stores the leading $K$ **coherent
  modes** and their eigenvalues, extracted via SVD of the ensemble
  matrix $E\_\mathrm{mat}$ of shape $(n_r, N\_\mathrm{pix})$ — never
  materialising the dense $J$.  The eigenmodes of
  $J = \tfrac{1}{n_r} E\_\mathrm{mat}^{\mathsf H} E\_\mathrm{mat}$ are the
  right-singular vectors of $E\_\mathrm{mat}$ and the eigenvalues are
  $s_i^2/n_r$.

**Truncation knobs (modal form only):**

- **`n_modes`** *(int or `None`)* — explicit rank $K$.  `None` (default)
  picks $K$ from `energy_threshold`.
- **`energy_threshold`** *(float, default 0.99)* — keep the smallest $K$
  whose cumulative eigenvalue mass reaches this fraction (the standard
  Karhunen–Loève 99% threshold).

### The Wolf / Mandel coherent-mode decomposition

The modal form is the physical content of the **coherent-mode
decomposition** (Wolf 1982, *JOSA* **72** 343; Mandel & Wolf §4.7): any
partially-coherent field can be written as an *incoherent* sum of a
discrete set of mutually-orthogonal *coherent* modes,

$$
J(\mathbf{r}_1, \mathbf{r}_2) \approx \sum_{k} \lambda_k \psi_k(\mathbf{r}_1) \psi_k^\ast(\mathbf{r}_2),
$$

where the $\psi_k$ are orthonormal modes and the $\lambda_k \ge 0$ are
their (descending) eigenvalue weights.  Physically: a partially-coherent
beam behaves like several independent lasers fired through the same
aperture at once.  A *coherent* beam has one dominant mode ($\lambda_1 \gg \lambda_{k>1}$, rank ≈ 1); a strongly *incoherent* beam spreads its
energy across many modes.

### Query methods

- **`intensity() -> ndarray (Ny, Nx)`** — the diagonal
  $I(\mathbf{r}) = J(\mathbf{r}, \mathbf{r})$.  In modal form this is
  $\sum_k \lambda_k |\psi_k(\mathbf{r})|^2$; in dense form it is
  `diag(J_full)` reshaped.
- **`coherence_at(ix1, iy1, ix2, iy2) -> complex`** — the complex
  coherence factor $\mu(\mathbf{r}\_1, \mathbf{r}\_2)$ between two grid
  points.  The index convention is `(ix, iy)` = **(column, row)**, so
  `(ix=0, iy=0)` is the top-left pixel.  Returns `0` if either point has
  zero intensity.
- **`coherent_modes() -> (modes, eigenvalues)`** — the
  $(K, N_y, N_x)$ orthonormal modes and the $(K,)$ descending
  eigenvalues.  In modal storage it returns the stored arrays directly;
  in dense storage it computes them on demand via a Hermitian
  eigendecomposition of `J_full`.

**Attributes:** `shape`, `dx`, `dy`, `wavelength`, `J_full` (dense form),
`modes` / `eigenvalues` (modal form), `n_realizations` (informational).

```python
import lumenairy as la
import numpy as np

# Small grid -> dense MCF; request it directly via return_kind='mcf'.
mcf = la.create_gaussian_schell_source(
    N=48, dx=4e-6, wavelength=633e-9,
    w0=60e-6, sigma_g=20e-6,
    n_realizations=200, seed=3, return_kind='mcf')

I = mcf.intensity()                       # (48, 48) intensity map
mu = mcf.coherence_at(24, 24, 30, 24)     # |mu| < 1: partially coherent
modes, lam = mcf.coherent_modes()         # KL modes, descending lambda_k
frac_in_mode0 = lam[0] / lam.sum()        # ~1 => nearly coherent
```

> **Inspection only (v4.15.x scope).**  The MCF object is consumable for
> intensity / two-point-coherence / coherent-mode *analysis*.  MCF-aware
> *transport* propagators (Köhler-/Hopkins-style coherent-mode
> propagation of $J$ through a system) are deferred to a later release;
> to push partial coherence through an optical system today, propagate
> the **ensemble** (next section).

---

## Propagating partial coherence: `propagate_ensemble`

```python
propagate_ensemble(
    ensemble, *, dx, wavelength,
    propagator='asm', propagator_kwargs=None,
    return_intensity=True, return_ensemble=False,
    show_progress=False, **kwargs)
```

Each realisation in the ensemble is a perfectly ordinary
coherent wavefront, so you push it through *any* coherent propagator
exactly as you would a laser beam — then you **average the intensities**
to recover the Wolf partial-coherence intensity

$$
I_\mathrm{partial}(\mathbf{r}) = \big\langle |E_k(\mathbf{r})|^2 \big\rangle_k .
$$

Individually each realisation is full of random speckle; the average over
realisations washes the speckle out and leaves the smooth,
partially-coherent image the real source would form.  `propagate_ensemble`
is the helper that does this loop — coherent propagators reject a 3-D
ensemble (they expect a single 2-D field), so this is the bridge.

**Parameters**

- **`ensemble`** *(ndarray, `(n_realizations, Ny, Nx)`, complex)* — a
  Schell-family ensemble (or any user-supplied equivalent).  Must have
  `ndim == 3`; the leading axis is the realisation index.
- **`propagator`** *(callable or `{'asm', 'fresnel', 'fraunhofer',
  'rs', 'sas'}`, default `'asm'`)* — the coherent 2-D propagator applied
  to each realisation.  A string looks up the canonical propagator from
  `lumenairy.propagators.propagation`; a callable must have signature
  `propagator(E, dx=dx, wavelength=wavelength, **kwargs) -> E_out` and
  may return a bare array, a `(E, dx_out, ...)` tuple, or a
  `PropagationResult` (only the leading field is consumed).
- **`propagator_kwargs`** *(dict, optional)* — extra kwargs forwarded to
  the propagator, merged with `**kwargs` (`propagator_kwargs` wins on
  collisions).  Must **not** contain `dx` or `wavelength` — those are
  passed only via the top-level kwargs, and a collision raises
  `ValueError`.
- **`return_intensity`** *(bool, default True)* — return
  `I_partial`, a real `(Ny, Nx)` array.
- **`return_ensemble`** *(bool, default False)* — also return the
  propagated ensemble `(n_realizations, Ny, Nx)`.  Costs
  `n_realizations * Ny * Nx * 16` bytes (complex128); off by default so
  the intensity-only path stays memory-efficient (it accumulates
  $|E_k|^2$ into one real array, never materialising the full output
  stack).
- **`**kwargs`** — additional propagator kwargs (e.g. `z=0.1` for
  free-space ASM).

**Returns**

- `I_partial` alone when only `return_intensity=True`.
- `(I_partial, ensemble_out)` when both flags are set.
- `ensemble_out` alone when `return_intensity=False, return_ensemble=True`.

**Raises** — `ValueError` if `ensemble.ndim != 3`, if it is empty
(`n_realizations == 0`), or if *both* return flags are False; `TypeError`
if `propagator` is neither a string nor a callable.  If the propagator
changes the output grid shape (e.g. SAS with an implicit rescale), it
raises rather than averaging mismatched grids — partial-coherence
averaging requires every realisation to land on the same output grid.

> **Backend preservation.**  CuPy / JAX ensembles keep their backend —
> the intensity accumulator runs on the same `xp` as the input.

```python
import numpy as np, lumenairy as la

ens, dx, dy, wl = la.create_gaussian_schell_source(
    N=128, dx=2e-6, wavelength=633e-9,
    w0=20e-6, sigma_g=5e-6,
    n_realizations=64, seed=0)

# Propagate the whole ensemble 10 cm via angular spectrum, average |E|^2.
I_partial = la.propagate_ensemble(
    ens, dx=dx, wavelength=wl, propagator='asm', z=0.1)
I_partial.shape          # (128, 128); real-valued

# Or a custom lens chain via a callable propagator:
def lens_chain(E, *, dx, wavelength, z=0.0):
    E1 = la.apply_thin_lens(E, f=50e-3, wavelength=wavelength, dx=dx)
    return la.angular_spectrum_propagate(E1, z, wavelength, dx)

I_focused = la.propagate_ensemble(
    ens, dx=dx, wavelength=wl, propagator=lens_chain, z=50e-3)
```

The intensity normalisation matches the standard Wolf result: each
realisation's $|E_k|^2$ is summed and divided by `n_realizations`, so a
Schell-model input satisfying $\langle|E_k|^2\rangle_k = I\_\mathrm{source}$
yields $\langle|E\_{\mathrm{out},k}|^2\rangle_k = I\_\mathrm{partial}$ at the
output.

---

## Downstream imaging consumers

Some imaging models build the partially-coherent image directly from a
*list of illumination directions* rather than from a noise ensemble.
These live in `lumenairy.analysis.coherence`.

### `mutual_coherence`

```python
mutual_coherence(fields, dx) -> (Gamma, x)
```

Compute the mutual coherence function $\Gamma$ from an ensemble of field
realisations along the central row ($y = 0$), for all pairs $(x_1, x_2)$:

$$
\Gamma(x_1, x_2) = \big\langle E(x_1) E^\ast(x_2)\big\rangle .
$$

**Parameters** — `fields` *(sequence of `(Ny, Nx)` complex arrays)*, the
ensemble of realisations; `dx` *(float, m)*, grid spacing.
**Returns** — `Gamma` *(`(Nx, Nx)` Hermitian matrix along the central
row)* and `x` *(`(Nx,)` coordinate array, m)*.  Unlike the full
`PartialCoherenceMCF`, this is a fast 1-D slice — handy for plotting a
coherence cross-section through the beam centre.

```python
import lumenairy as la

ens, dx, dy, wl = la.create_gaussian_schell_source(
    N=128, dx=2e-6, wavelength=633e-9,
    w0=20e-6, sigma_g=5e-6, n_realizations=200, seed=2)

Gamma, x = la.mutual_coherence(list(ens), dx=dx)
# |Gamma| falls off over ~sigma_g away from the diagonal.
```

### `koehler_image`

```python
koehler_image(
    object_field, prescription, wavelength, dx,
    condenser_NA=0.1, n_source_points=9, focal_length=None)
```

**The microscope-lamp trick.**  In **Köhler illumination** you image the
lamp filament onto the *pupil* (the condenser aperture), not onto the
specimen.  The upshot is that every point of the object is lit by the same
controlled *cone* of plane-wave directions, set by the condenser NA — the
specimen sees uniform, partially-coherent illumination instead of a
focused image of the filament.  `koehler_image` models this by summing the
coherent images formed by a set of **tilted plane waves** spanning the
condenser cone, weighted by an obliquity (uniform-radiance / Lambertian)
$\cos\theta$ factor and normalised by the total weight:

$$
I_\mathrm{image}(\mathbf{r}) = \frac{\sum_{\theta} \cos\theta \big| \mathcal{L}\lbrace E_\mathrm{obj} e^{i k(\sin\theta_x x + \sin\theta_y y)}\rbrace \big|^2}{\sum_{\theta} \cos\theta},
$$

where $\mathcal{L}$ is propagation through the lens prescription (via
`apply_real_lens`).

**Parameters**

- **`object_field`** *(complex `(N, N)`)* — the object's complex
  transmission (amplitude $\times$ phase).
- **`prescription`** *(dict)* — lens prescription for `apply_real_lens`
  (see [[Function-Reference-Prescriptions]]).
- **`condenser_NA`** *(float, default 0.1)* — numerical aperture of the
  condenser; sets the half-angle of the illumination cone
  ($\theta\_\mathrm{max} = \arcsin(\min(\mathrm{NA}, 0.999))$ ).
- **`n_source_points`** *(int, default 9)* — number of directions
  sampled across the condenser pupil per axis (up to
  $n^2$ evaluations on the grid, fewer inside the circular cone).
  More = better integration, slower.
- **`focal_length`** *(float, optional)* — back focal length; if given,
  the field is ASM-propagated to the image plane, otherwise returned at
  the lens exit vertex.

**Returns** — `I_image`, a real `(N, N)` partially-coherent intensity.

### `extended_source_image`

```python
extended_source_image(
    object_field, prescription, wavelength, dx,
    source_angles, source_weights=None, focal_length=None)
```

The **general** extended-source model: instead of a symmetric condenser
cone you pass an explicit *list of illumination angles* and optional
per-angle weights.  Each direction contributes a coherent sub-image and
the weighted incoherent sum is the result:

$$
I_\mathrm{image}(\mathbf{r}) = \sum_i w_i \big| \mathcal{L}\lbrace E_\mathrm{obj} e^{i k(\sin a_{x,i} x + \sin a_{y,i} y)}\rbrace \big|^2,
\qquad \textstyle\sum_i w_i = 1.
$$

**Parameters** — `source_angles` *(sequence of `(angle_x, angle_y)` in
rad)*, the illumination directions; `source_weights` *(sequence of float,
optional)*, relative intensities (default uniform, internally normalised
to sum 1); `focal_length` as above.  **Returns** — `I_image`, real
`(N, N)`.

**How the Schell factories feed these.**  The angle list and weights for
`extended_source_image` come straight out of
[`create_led_source`](#conventions-and-gotchas), which returns a
`(E, source_angles, x, y)` tuple — drop `source_angles` directly into the
`source_angles` argument:

```python
import lumenairy as la

# LED: uniform disk + a sampled emission cone.
E_led, source_angles, x, y = la.create_led_source(
    256, 1e-6, 1.31e-6, diameter=100e-6, divergence_angle=0.05)

I = la.extended_source_image(
    object_field=my_object,        # complex (256, 256)
    prescription=my_lens_rx,
    wavelength=1.31e-6, dx=1e-6,
    source_angles=source_angles,   # 37 angles from the LED cone
    focal_length=10e-3)
```

---

## Conventions and gotchas

### Correlation ordering and the time-convention sign

LumenAiry keeps the $e^{-i\omega t}$ time convention (see
[[Theory-and-Conventions]]).  The temporal coherence function is then

$$
\Gamma(\tau) = \langle E(t) E^\ast(t + \tau)\rangle,
$$

whose Fourier
transform is the (real, non-negative) power spectrum — consistent with
$\Gamma(\tau) \sim e^{+i\omega\tau}$ for a quasi-monochromatic field.
Both spatial-correlation builders enforce the matching ordering on the
*spatial* MCF:

$$
J(\mathbf{r}_1, \mathbf{r}_2) = \big\langle E(\mathbf{r}_1) E^\ast(\mathbf{r}_2)\big\rangle ,
\qquad
\Gamma(x_1, x_2) = \big\langle E(x_1) E^\ast(x_2)\big\rangle ,
$$

i.e. the **first** argument is un-conjugated and the **second** is
conjugated.  `mutual_coherence` builds

$$
\Gamma = \frac{1}{n} \mathrm{rows}^{\mathsf{T}} \mathrm{rows}^\ast,
$$

which realises exactly this
ordering ($\Gamma\_{ij} = \langle E(x_i) E^\ast(x_j)\rangle$).  Note that
`PartialCoherenceMCF.from_ensemble` instead builds

$$
J = \frac{1}{n_r} E_\mathrm{mat}^{\mathsf H} E_\mathrm{mat},
\qquad
J_{ab} = \langle E^\ast(\mathbf{r}_a) E(\mathbf{r}_b)\rangle,
$$

i.e. the
**conjugate transpose** of the convention above (first argument
conjugated).  This matters only for *phase-sensitive* consumers (the
argument of $\mu$, Wolf–Mandel imaging): $J$ and $\Gamma$ carry the
off-diagonal phases with opposite sign.  Both forms are Hermitian, so the
difference is *silent* in the intensity diagonal and in $|\mu|$ — only the
phase of $\mu$ betrays it, and a downstream phase comparison across the two
builders must account for the conjugation.

### `create_annular_incoherent_source` takes RADII, not diameters

Repeated because it bites: the incoherent ring factory uses keyword-only
**`inner_radius` / `outer_radius`**, whereas its coherent sibling
[`create_annular_beam`](Function-Reference-Sources#create_annular_beam)
uses **`outer_diameter` / `inner_diameter`**.  Same shape on screen,
factor-of-two different parameterisation, and entirely different physics
(random-phase incoherent ensemble vs. one deterministic coherent ring).
Always pass these by keyword.

### `create_led_source` is a 37-sample *uniform* cone, not Lambertian

```python
create_led_source(N, dx, wavelength, *, diameter, divergence_angle,
                  dy=None, x0=0, y0=0, dtype=None)
    -> (E, source_angles, x, y)
```

The LED model returns a **uniform-intensity disk** of the given
`diameter` (as a complex amplitude envelope) plus a list of suggested
`source_angles` covering the `divergence_angle` cone.  Two things to know:

- **37 samples, not 21.**  The cone is sampled on **3 concentric rings**
  plus the axial point: $1 + 6 + 12 + 18 = 37$ directions.  Size any
  output buffer for 37.
- **Uniform radiance, not Lambertian.**  The angles are sampled
  *uniformly* over the cone (concentric rings of equal angular step), and
  `extended_source_image` defaults every angle to **unit weight** — so
  this models a uniform-*radiance* disk in angle, **not** a true
  Lambertian ($I \propto \cos\theta$) emitter.  For a Lambertian profile,
  weight each returned angle by $\cos\big(\sqrt{a_x^2 + a_y^2}\big)$ in
  the downstream `source_weights`.  (`koehler_image`, by contrast, *does*
  apply a $\cos\theta$ obliquity weight internally.)

> **Legacy positional form.**  `create_led_source` accepts the
> pre-v4.14.2 positional ordering `(N, dx, diameter, divergence_angle,
> wavelength, ...)` for one release with a `DeprecationWarning`; the
> canonical form puts `wavelength` in the 3rd slot and makes `diameter` /
> `divergence_angle` keyword-only.  A scale-inversion guard rejects the
> easy mistake of calling it in the *new* order with positionals.

### Units, dtype, and reproducibility

All lengths are SI metres; `wavelength` is the vacuum wavelength.  The
ensemble dtype follows `dtype` (default library complex dtype) on the
`'ensemble'` path, but the MCF path always works in `complex128`.  Pass
`seed` to make the random ensemble reproducible — without it each call
draws a fresh RNG.

---

## See also

- [[Function-Reference-Sources]] — the full source-factory catalogue:
  coherent beams (`create_gaussian_beam`, `create_annular_beam`,
  `create_top_hat_beam`, `create_fiber_mode`), the `Source` dataclass and
  its `Source.gaussian_schell` / `Source.schell_model` partial-coherence
  classmethods (same ensemble / MCF return contract documented here).
- [[Physics-X-Coherence-and-Polychromatic]] — the coherence-theory
  physics chapter: temporal vs spatial coherence, the van Cittert–Zernike
  theorem, and polychromatic / broadband imaging.
- [[Function-Reference-Propagation]] — the coherent propagators
  (`angular_spectrum_propagate`, `fresnel_propagate`,
  `fraunhofer_propagate`, `rayleigh_sommerfeld_propagate`,
  `scalable_angular_spectrum_propagate`) that `propagate_ensemble`
  dispatches to by name.
- [[Physics-III-Free-Space-Propagation]] — the ASM theory behind
  per-realisation propagation.
- [[Function-Reference-Prescriptions]] — the lens-prescription dict
  consumed by `koehler_image` / `extended_source_image` via
  `apply_real_lens`.
- [[Function-Reference-Lenses]] — `apply_real_lens` and friends.
- [[Theory-and-Conventions]] — the $e^{-i\omega t}$ time convention, SI
  units, and the $\mathrm{Im}(\varepsilon) > 0 =$ loss sign that ground
  every quantity on this page.
- `la.create_gaussian_schell_source`, `la.create_schell_model_source`,
  `la.create_annular_incoherent_source`, `la.create_led_source`,
  `la.create_multi_field_sources`, `la.PartialCoherenceMCF` (alias
  `la.MCF`), `la.propagate_ensemble`, `la.mutual_coherence`,
  `la.koehler_image`, `la.extended_source_image`.
