# Theory and Conventions

This page is a single-source-of-truth for the math conventions
LumenAiry follows.  If a function's behaviour seems "off by a sign",
this is the first place to check.

## 1. Sign convention: `exp(-i ω t)`

**What a sign convention actually is.**  A sign convention is just a
bookkeeping choice for which way the clock hand spins in the complex
plane.  No measurable *intensity* depends on it — but every phase,
transfer function, and Jones vector in a calculation must use the
**same** choice, or the signs cancel the wrong way and you get a
mirror-image answer.  LumenAiry picks $e^{-i\omega t}$, the physics/optics
choice.  Three practical tells flow from it:

- A **converging** lens *adds* a **negative** quadratic phase.
- **Forward** propagation *multiplies* by $e^{+ikz}$.
- If a field came from a tool that uses $e^{+i\omega t}$ (most RF/EE
  software, some scalar-diffraction packages), taking its complex
  conjugate is the one-line fix that puts it in LumenAiry's frame.

Every complex field, transfer function, and phase-screen in
LumenAiry assumes the time-harmonic dependence

$$E(\mathbf{r}, t) = E(\mathbf{r}) e^{-i \omega t}$$

This is the **physics / optics** convention (as opposed to the
electrical-engineering $e^{+i\omega t}$).  Practical consequences:

- A wave propagating in `+z` carries a phase factor $e^{+ikz}$.
- A converging lens of focal length `f` adds the phase
  $e^{-ikr^2/(2f)}$ (note the **negative** exponent — opposite
  to the EE convention).
- A right-handed circularly polarized field is $(1, +i)/\sqrt{2}$,
  paired with Stokes $V = -2 \mathrm{Im}\langle E_x E_y^\ast\rangle > 0$
  for RHC.  This is the **physics / source-frame** convention
  (looking along $+z$ from source to receiver); the IEEE /
  antenna convention swaps the Jones-vector sign and the
  $V$-sign together (see §7).

If you import a field generated under the opposite convention,
take the complex conjugate first.

## 2. Units

Everything spatial is **SI metres**.  The library does not accept
nm, microns, or mm shortcuts; pass `1550e-9` not `1550` or `1.55`.

| Quantity | Unit |
|---|---|
| Wavelength `wavelength`, `wl` | metres |
| Pixel pitch `dx`, `dy` | metres |
| Propagation distance `z` | metres |
| Focal length `f` | metres |
| Surface curvature `c` | 1 / metres |
| Aperture / lens diameter | metres |
| Time `t` | seconds |
| Frequency $\omega$, `f_optical` | rad/s, Hz |
| Power | watts (intensity is $\lvert E\rvert^2$ in arbitrary units unless calibrated) |

Refractive indices are dimensionless.  Glass dispersion is
evaluated at the wavelength you pass — do not pre-multiply.

## 3. Coordinate system

- **Right-handed** with `+z` along the optical axis pointing in the
  direction of nominal propagation.
- Field arrays are shaped `(Ny, Nx)` (NumPy row-major).  Index
  `[iy, ix]` corresponds to physical `(y, x)` with `iy = 0` at
  the **top** of the array (matching `imshow`'s default origin).
- Grid is **centred** at `(N//2, N//2)` for even `N`.  The
  spatial extent in x is `(-N/2*dx, +N/2*dx)`; same for y.
- Off-axis sources / decentered lenses use `(x0, y0)` or `(xc, yc)`
  in metres, measured from the grid centre.

## 4. The Angular Spectrum Method

The wave-propagation workhorse.  Given the input field `E(x, y; z=0)`
and propagation distance `z`, the propagated field is

$$E(x, y; z) = \mathcal{F}^{-1} \big\lbrace \tilde{E}(k_x, k_y) \cdot H(k_x, k_y; z) \big\rbrace$$

with the **exact** transfer function

$$H(k_x, k_y; z) = \exp \left( i z \sqrt{k^2 - k_x^2 - k_y^2} \right)$$

where $k = 2\pi n/\lambda$ and `(k_x, k_y)` are the spatial-frequency
coordinates conjugate to `(x, y)`.

**What this means physically — and when to reach for it.**  Any field
can be written as a sum of *tilted plane waves* — its **angular
spectrum**, which is exactly what the forward FFT $\tilde{E}(k_x, k_y)$
gives you.  Each plane wave does just one thing as it crosses a gap of
length `z`: it picks up a travel phase set by how steeply it is tilted
(the longitudinal wavenumber $\sqrt{k^2 - k_x^2 - k_y^2}$).  So
propagating the whole field is a three-step recipe: **FFT** to find the
plane-wave content → **multiply** every plane wave by its travel phase
$H$ → **inverse FFT** to reassemble.  Because the square root is never
linearised, ASM is *exact within scalar theory* and handles steep rays
that a Fresnel/paraxial method would distort.  Reach for it for
near-to-mid-field propagation on a sampled grid; its only failure mode
is running out of grid (Nyquist/aliasing), which is exactly what the
bandlimit guard below addresses.

> **Tip.**  `angular_spectrum_propagate` is the low-level ASM kernel.
> For everyday use the convenience dispatcher
> `propagate(E, z=..., wavelength=..., dx=..., method=...)` picks an
> appropriate propagator for the geometry; pass `method='asm'` to pin
> ASM, or `method='auto'` (the default) to let it choose.  See
> [§9](#9-gratings-metasurfaces-and-rigorous-solvers--conventions) and
> the smart-dispatcher helpers `which_propagator`, `asm_propagate`,
> and `VALID_METHODS`.

Two important details:

1. **Evanescent waves.**  When $k_x^2 + k_y^2 > k^2$ the square root
   is imaginary and the corresponding plane-wave component decays
   exponentially.  Physically these are *plane waves tilted past 90°* —
   they cannot propagate forward and instead die off within a fraction
   of a wavelength, which is why they carry near-field (sub-wavelength)
   detail.  LumenAiry handles this with a `+0j` cast so you
   never get a NaN, and the decay is correctly reproduced.
2. **Bandlimit.**  At long propagation distances the highest-`k`
   components alias under the FFT's periodic boundary.  Pass
   `bandlimit=True` (the default) to apply the Matsushima-Shimobaba
   (2009) anti-aliasing mask.  Disable it only when you know your field's
   support is well inside the grid.

   *Why it's needed.*  The FFT secretly assumes the field **tiles
   periodically** — the grid is one cell of an infinite checkerboard.
   Over a long enough hop the steepest plane waves travel far enough
   sideways to wrap around the grid edge and reappear on the far side as
   fake (aliased) light.  The Matsushima–Shimobaba mask simply zeroes the
   plane-wave components that *would* wrap before they reach the edge,
   leaving the physically supported ones untouched.  Keep it on unless
   your beam stays comfortably inside the window.

The ASM is **exact within scalar diffraction theory** — there is
no paraxial approximation, no Fresnel approximation, no
small-angle assumption.  It works equally well for a 0.1° tilt and
a 60° marginal ray.  The only fundamental limit is grid sampling
(Nyquist).

## 5. Real lenses: phase screens vs. ray-traced phase

Three flavours of real-lens application live in
`lumenairy.elements.lenses` (re-exported at top level as
`lumenairy.apply_real_lens`, etc.).

**Which one do I reach for?**

- **Fast default → `apply_real_lens`** (phase screens + in-glass ASM).
  Good for most singlets and well-corrected systems.
- **Sub-nm OPD on doublets / strong aberration →
  `apply_real_lens_traced`** (per-pixel ray-launched OPD; 3–10× slower
  but exact through cemented multi-surface interfaces).
- **Near a caustic, or inside a JAX autodiff design loop →
  `apply_real_lens_maslov` / `apply_real_lens_maslov_jax`** (phase
  stays single-valued through a focus and is differentiable).

### `apply_real_lens` — multi-surface phase screens + in-glass ASM

Each refracting surface is modelled as a thin phase screen.  The
optical path difference added by the surface sag is

$$\mathrm{OPD}(x, y) = (n_2 - n_1) \mathrm{sag}(x, y)$$

and the library applies it as the phase screen
$\exp\big(-i k_0 \mathrm{OPD}\big)$, i.e.

$$\Delta\phi(x, y) = -(n_2 - n_1) \frac{2\pi}{\lambda} \mathrm{sag}(x, y).$$

The **minus sign is load-bearing**: under $e^{-i\omega t}$ / $e^{+ikz}$,
thicker glass must *retard* the wavefront, so more sag means *more
negative* phase.  This matches the canonical lens-phase row of `CONVENTIONS.md` §7
($\phi = -k n_\mathrm{substrate} \mathrm{sag}$) and the `E * exp(-1j * k0 * opd)` screen in
the kernel.

With `slant_correction=True` the OPD becomes the slant-corrected form

$$\mathrm{OPD}(x, y) = n_2 \frac{\mathrm{sag}(x, y)}{\cos\theta_t} - n_1 \frac{\mathrm{sag}(x, y)}{\cos\theta_i},$$

where $\theta_i,\theta_t$ are the local incidence/refraction angles
(reducing to the paraxial form at normal incidence).
Between successive surfaces the field propagates through the glass
with ASM at the **glass index** wavelength $\lambda/n$.

This is fast and matches geometric ray-trace OPD to better than
a few millilengths-of-wave for paraxial systems (the in-glass ASM
captures most of the obliquity physics that the paraxial sag
formula misses).

Two opt-in physical refinements are available: `fresnel=True`
multiplies by the s/p-averaged Fresnel transmission amplitude at each
interface (unpolarized power coefficient), and `absorption=True`
applies bulk attenuation $e^{-2\pi\kappa \mathrm{thickness}/\lambda}$ using the imaginary
part of the complex glass index (the $n + i\kappa$, $\kappa > 0$ = absorption
convention; see §6).

### `apply_real_lens_traced` — per-pixel ray-launched OPD

For each output pixel, a chief ray is launched, traced through every
surface in the prescription, and the geometric OPD is returned to
the wave path.  Slower, but accurate for highly aberrated systems
(short-focal aspheres, off-axis decenters, large field angles)
where `apply_real_lens`'s phase-screen model breaks down.  Use
`ray_subsample` to trade speed against detail (8 is a good default).

The plain `apply_real_lens_traced` is **not** differentiable through
the prescription (it uses Newton inversion).  A JAX-differentiable
twin, `apply_real_lens_traced_jax`, also exists: reach for it when you
want ray-traced OPD *inside* an autodiff design loop and you are away
from caustics (near a caustic, use the Maslov variant below).

### `apply_real_lens_maslov` — caustic-safe + differentiable

Uses Maslov's method (Chebyshev expansion in mixed
position/momentum space).

*Maslov in plain terms.*  Straight ray-OPD blows up at a focus or
caustic because many rays pile onto the same point, so "the phase at
this pixel" becomes multi-valued — there is no single number to write
down.  Maslov sidesteps this by doing part of the bookkeeping in
**momentum (ray-angle) space**, where the ray map stays single-valued
and smooth even as it folds over in position space.  That smoothness is
also what makes the method **differentiable**, which is why it is the
autodiff-friendly path.

The two reasons to reach for Maslov:

1. **Caustic-safe.**  Keeps the phase well-defined through
   caustics where straight ray-OPD would give a multivalued or
   singular phase.
2. **Differentiable end-to-end via JAX.**  The Chebyshev fit is
   a smooth function of the prescription parameters, so the
   companion `apply_real_lens_maslov_jax` is the path of choice
   inside an autodiff design-optimisation loop.  Neither
   `apply_real_lens` nor `apply_real_lens_traced` are
   differentiable through the prescription (the latter uses
   Newton inversion).

See Physics VII §3 and the [[Phase-Space Asymptotic Propagator]]
page for the full picture.

## 6. Glass dispersion

Refractive indices are resolved by
`lumenairy.glass.get_glass_index(glass_name, wavelength)`.  Most named
glasses work with **no external package** — the library ships a
built-in registry that is consulted *before* any online database.  The
resolution order is:

1. `glass_name == 'air'` (case-insensitive) → returns `1.0`.
2. The registry entry is a **callable** `f(wavelength_m)` → its real
   part is returned (user-supplied dispersion laws live here).
3. The entry is the `'__sellmeier__'` sentinel → the built-in **3-term
   Sellmeier** formula is evaluated from `SELLMEIER_COEFFICIENTS`
   (this covers N-BK7, fused silica, CaF₂, and the rest of the catalog).
4. The entry is a `(shelf, book, page)` tuple → dispatched to the
   optional [refractiveindex.info](https://refractiveindex.info)
   package, which raises `ImportError` if it is not installed.

So `refractiveindex` is an **optional `[glass]` extra**, not a hard
dependency (the hard deps are numpy / scipy / matplotlib / psutil).
Note the public argument name is `glass_name` (not `name`).

```python
import lumenairy as lm
n_bk7         = lm.get_glass_index('N-BK7', wavelength=1550e-9)   # built-in Sellmeier
n_si_complex  = lm.get_glass_index_complex('Si', wavelength=1550e-9)  # n + iκ
```

`get_glass_index_complex` returns $n + i\kappa$ with $\kappa > 0$ for an
absorbing (passive) medium; use the imaginary part for bulk attenuation,
which enters as the factor

$$e^{-2\pi\kappa \mathrm{thickness}/\lambda}.$$

This is the convention `apply_real_lens` uses with `absorption=True` (§5).

Helpers worth knowing, all top-level:

- `list_glasses()` — every registered glass name.
- `search_glasses(pattern)` — substring/fuzzy lookup (also used to
  suggest spellings when a name is not found).
- `GLASS_REGISTRY` — the `name → entry` dict.
- `SELLMEIER_COEFFICIENTS` — the built-in dispersion coefficients.
- `GLASS_VALIDITY` — per-glass Sellmeier validity ranges (v4.16.0); a
  wavelength outside the documented band emits a warning rather than
  silently extrapolating.
- the `Material` class — a higher-level wrapper bundling index +
  extinction for use in the coatings / RCWA / PMM subsystems (§9).

## 7. Polarization

Scalar fields are `complex ndarray` of shape `(Ny, Nx)`.  Vector
fields use the `JonesField` container in
`lumenairy.elements.polarization` (re-exported at top level as
`lumenairy.JonesField`), which carries an `Ex` and an `Ey` complex
array plus the same grid metadata.  The constructor signature is
`JonesField(Ex, Ey, dx, dy)`.  Scalar functions accept Jones fields
when they make sense (propagation, lenses, apertures);
polarization-changing optics live in their own functions
(`apply_polarizer`, `apply_waveplate`, `apply_jones_matrix`, …).

The transverse `(Ex, Ey)` pair is sufficient for the paraxial,
low-NA regime.  The **longitudinal `Ez` component** is negligible
there but grows important at high NA or inside a grating; it is
produced by the dedicated vector paths —
`lumenairy.propagators.vector_diffraction.richards_wolf_focus` returns
the full vector triple `(Ex, Ey, Ez, ...)` near a high-NA focus, and the RCWA/PMM internal-field
reconstruction returns `Ez` alongside `Ex, Ey` (see
[§9](#9-gratings-metasurfaces-and-rigorous-solvers--conventions) and
[[Internal-Field-Reconstruction]]).

The Stokes parameters use the ordering
`(S0, S1, S2, S3) = (I, Q, U, V)`.  Under the library's
$e^{-i\omega t}$ time-harmonic convention with RHC Jones vector
$(1, +i)/\sqrt{2}$, the consistent Stokes-V definition is

$$S_3 = V = -2 \mathrm{Im}\langle E_x E_y^\ast \rangle,$$

which gives $V > 0$ for RHC.

**Waveplate phase — an intentional decoupling.**  A waveplate's *slow*
axis applies $\exp(-i \delta)$ for retardance $\delta$ (the slow axis
is *delayed* under $e^{-i\omega t}$).  This sign is deliberately
**decoupled** from the propagator's $e^{+ik \mathrm{OPL}}$ and is
regression-pinned (CONVENTIONS.md §7, "Waveplate slow-axis phase"): the
waveplate sign and the $S_3 = -2 \mathrm{Im}\langle E_x E_y^\ast\rangle$
definition above are *mutually consistent*, so a closed Jones pipeline
gives correct intensities.  If the two signs look inconsistent in
isolation, that is by design — do not "fix" one without the other.

### Cross-convention table

Different communities pair the time-harmonic, RHCP Jones vector,
and Stokes-V definitions differently.  Every row below describes the
**identical physical wave**; nothing here changes what a detector
measures — only which sign your Stokes $V$ plot shows.  The one thing
you must do when importing foreign data is apply the single-line
translation rule (conjugate $E_y$, or flip $V$); after that everything
downstream is consistent.  All three rows below
describe the *same* physical handedness — they just label the
basis vectors and the Stokes coefficient with opposite signs.
Pick a row, stay on it, and use this table when interoperating
with data from another tool.

| | Time convention | RHCP Jones | Stokes $V$ | $V > 0$ means |
|---|---|---|---|---|
| **LumenAiry** | $e^{-i\omega t}$ | $(1, +i)/\sqrt{2}$ | $-2 \mathrm{Im}\langle E_x E_y^\ast\rangle$ | RHCP |
| **Born & Wolf, Hecht** (physics optics) | $e^{-i\omega t}$ | $(1, -i)/\sqrt{2}$ | $+2 \mathrm{Im}\langle E_x E_y^\ast\rangle$ | RHCP |
| **IEEE / antennas / RF** | $e^{+j\omega t}$ | $(1, -j)/\sqrt{2}$ | $+2 \mathrm{Im}\langle E_x E_y^\ast\rangle$ | RHCP |
| **POPPy, HCIPy, prysm** | $e^{-i\omega t}$ | $(1, -i)/\sqrt{2}$ | $+2 \mathrm{Im}\langle E_x E_y^\ast\rangle$ | RHCP |
| **Zemax** | $e^{-i\omega t}$ | $(1, +i)/\sqrt{2}$ | $-2 \mathrm{Im}\langle E_x E_y^\ast\rangle$ | RHCP |

LumenAiry's row matches Zemax (the "source-frame" optical-design
convention); the other three optical libraries plus IEEE use the
"opposite-handedness Jones label" convention.  This is a labelling
choice, not a physics disagreement — but the labels propagate
into every downstream Stokes plot.

**Translation rule.**  To import data following any of the
non-LumenAiry rows above, conjugate the Jones vector
($E_y \to -E_y$), or equivalently flip Stokes $V \to -V$.  After
the flip the field is in LumenAiry's row and feeds into the
library's polarization routines correctly.  Re-flip on export if
the downstream tool expects its own convention back.

Also note: Sections [1 Sign Conventions](#1-sign-convention-exp-i-ω-t)
and [Physics-IX §1](Physics-IX-Polarization-and-Vector#sign-conventions)
repeat this point in narrative form — this table is the canonical
reference; downstream chapters link here.

## 8. What is *not* assumed

- **No paraxial approximation** in propagation (ASM is exact within
  scalar theory).  Paraxial *models* appear only when you opt into a
  thin-element idealisation: `apply_thin_lens` defaults to
  `lens_model='paraxial'` (pass `lens_model='nonparaxial'` to lift it),
  and the ABCD ray-matrix tools (`system_abcd`, etc.) are paraxial by
  construction.
- **No small-tilt approximation** in propagation.  ASM handles
  arbitrary plane-wave content within the Nyquist limit.
- **No 1-of-`N//2` factor weirdness.**  Grids are FFT-shifted such
  that physical `x = 0` lives at array index `N//2` (consistent with
  how every lab plot of an aperture or PSF is displayed).

## 9. Gratings, metasurfaces, and rigorous solvers — conventions

Beyond scalar diffraction, LumenAiry ships *rigorous* vector solvers
for periodic structures.  These keep the same $e^{-i\omega t}$ / $e^{+ikz}$
sign world as the rest of the library, but they add a few conventions
of their own.

**Two solver families.**

- **RCWA (Rigorous Coupled-Wave / Fourier Modal Method)** —
  `rcwa_efficiency_1d` / `rcwa_efficiency_2d`, the Jones-matrix
  variants `rcwa_jones_1d` / `rcwa_jones_2d`, and the multilayer
  `RCWAStack`.  Expands the in-plane field in a Fourier (plane-wave)
  basis; the natural choice for smooth/lamellar gratings, anisotropic
  and liquid-crystal layers.  See [[Function-Reference-RCWA]].
- **PMM (Polynomial Modal Method)** —
  `pmm_efficiency_1d` / `pmm_efficiency_2d`, `pmm_jones_1d` /
  `pmm_jones_2d`, plus `PMMStack` / `PMM2DStack` and the
  slanted / segmented / graded variants.  A *non-Fourier* modal solver
  that converges without the staircase/Gibbs floor RCWA hits on sharp
  vertical sidewalls.  See [[Function-Reference-PMM]].

For scalar (thin-element) gratings there is also
`thin_grating_efficiency_1d` in `lumenairy.elements.thin_grating`, and
thin-film stacks live in the `coatings` TMM.

**Polarization aliases.**  The grating solvers speak **`te` / `tm`**;
the `coatings` TMM speaks **`s` / `p`**.  These are the *same physical
polarizations* and both aliases are accepted everywhere
(case-insensitive):

- `s` == `te` — **E perpendicular** to the plane of incidence.
- `p` == `tm` — **E in** the plane of incidence.

(Enforced by `rcwa._core._normalize_pol`; CONVENTIONS.md §7 grating-alias row.)

**Absorption / complex index.**  Materials use $n_\mathrm{complex} = n + i\kappa$
with $\kappa > 0$ **for absorption** (passive media) — the same convention
as `get_glass_index_complex` (§6).  The `Material` class is the
higher-level carrier of $(n, \kappa)$ for these solvers.

**Internal-field reconstruction & `Ez`.**  RCWA and PMM can reconstruct
the *field inside* the structure (not just far-field efficiencies),
returning the full vector triple including the longitudinal `Ez`.  The
1-D and 2-D out-of-plane reconstructions use deliberately *different*
`Ez` sign conventions (oracle-pinned: 1-D uses $H = +i u$, 2-D uses
$-i u$); do not assume they match without consulting
[[Internal-Field-Reconstruction]].

For partially coherent / extended sources feeding these solvers, see
[[Partial-Coherence-Sources]]; for the operator-algebra, materials,
geometry, and constraint helpers see
[[Function-Reference-Operator-Algebra]],
[[Function-Reference-Materials-and-Coatings]],
[[Function-Reference-Grating-Geometry]], and
[[Function-Reference-Constraints-and-Multi-Objective]].

## Sign-convention quick table

This page is the single-source-of-truth for math conventions, so the
relevant rows of `CONVENTIONS.md` §7 are mirrored here for quick
reference:

| Quantity | Convention | Meaning |
|---|---|---|
| Time | $e^{-i\omega t}$ | standard physics |
| Forward propagation | $e^{+i k z}$ | matches the time convention |
| Lens phase | $\phi = -k n_{\text{sub}} \mathrm{sag}$ | thicker glass *retards* (§5) |
| OPD sign | $\mathrm{OPD} > 0 \Rightarrow$ phase **advance** | wavefront leads the reference sphere |
| Waveplate slow axis | $\exp(-i \delta)$ | slow axis delayed; decoupled from the propagator (§7) |
| Stokes $V$ | $-2 \mathrm{Im}\langle E_x E_y^\ast\rangle$ | $V>0$ = RHCP (§7) |
| Refractive index | $n + i\kappa,\ \kappa > 0$ | $\kappa>0$ = absorption (§6) |
| Grating polarization | $s == te$, $p == tm$ | E ⟂ / E ∥ plane of incidence (§9) |

---

*Verified against LumenAiry **v5.14.3** (`pip install lumenairy`).*
