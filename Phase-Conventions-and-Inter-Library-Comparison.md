# Phase conventions and inter-library comparison

When comparing Lumenairy's complex-field outputs against other propagation
libraries — Zemax POP, OPDPy, LightPipes, prysm, diffractio, POPPy — the
intensities ($|E|^2$) match cleanly across the board, but the **phases**
sometimes don't.  The disagreement is almost always a smooth low-order
function of position (piston + tilt + defocus), not a physics
disagreement.  This page documents the convention Lumenairy uses, why
the difference appears, and how to convert between conventions.

[← back to Home](Home)

## TL;DR

**The everyday-language version.**  Two libraries can compute the *same*
light field and still print different phase maps — the way two people can
give the same location as either GPS coordinates or as a distance-and-bearing
from city hall.  Lumenairy reports the absolute phase a real detector at that
plane would actually see (the GPS reading).  Aberration tools like OPDPy and
Zemax wavefront operands report the phase *relative to* an ideal
perfect-imager reference sphere (the bearing-from-city-hall reading).  Neither
is wrong; they are two coordinate systems for the same physics, and you
convert between them with a single function, `apply_fresnel_curvature`.  Keep
this picture in mind and the rest of the page is just the detailed map.

Lumenairy returns the **absolute physical complex field** at the output
plane — the actual phase that a co-propagating plane-wave reference
(or a coherent receiver) would measure.  This is the convention shared
by LightPipes, prysm, POPPy, diffractio, Zemax POP, and the broader
Fresnel/ASM family of propagation libraries.

**Use this convention to model any real optical system.**  It is what
you want whenever the field will continue to propagate, will interfere
coherently with another field, or will be measured by a phase-sensitive
detector.

Other excellent tools — notably OPDPy and Zemax wavefront operands like
``OPDX`` and ``RWFE`` — instead return the field with the **chief-ray
OPL subtracted** and the natural Gaussian-beam wavefront curvature at
the image plane removed.  This is the same physical answer expressed
against a different (and very useful) reference: an idealised
"perfect imager" with a flat output wavefront.  It is purpose-built for
aberration analysis -- Strehl, RMS wavefront error, Zernike
decomposition, the standard quantities you compare against a flat
reference sphere.  The two outputs differ by exactly a Fresnel
quadratic phase

$$\exp\left(i \frac{k r^2}{2R}\right)$$

with $R = v - f$ for a thin-lens imager (predictable from
Gaussian-beam ABCD theory).  Each form is excellent for what it is
designed to do; you just need to know which form you have when
combining results across libraries.

> **Heuristic:** if the field will be (a) propagated further,
> (b) interfered with another field, or (c) measured by anything
> phase-sensitive, the absolute-phase form is what you want.  For
> intensity-only metrics (PSF, FWHM, encircled energy, MTF) the two
> forms give identical answers.  For aberration-against-flat-reference
> analysis (Strehl, RMS WFE, Zernike), the chief-relative form is the
> natural fit.

## What Lumenairy does

Lumenairy's `angular_spectrum_propagate` uses the **exact ASM kernel**

$$H(k_x, k_y) = e^{ i k_z z}, \qquad k_z = \sqrt{k^2 - k_x^2 - k_y^2}$$

This is the textbook angular-spectrum transfer function for the
Helmholtz equation; it accumulates the full physical phase
$k \cdot \mathrm{OPL}$ along every plane-wave component of the angular
spectrum.  (Strictly, the *real-space* Helmholtz Green's function
is $G(R) = e^{ikR}/(4\pi R)$ — the diverging spherical wave;
$H(k_x, k_y) = e^{i k_z z}$ is its transverse Fourier transform
applied as a per-plane-wave multiplier.)  When you compose
the ASM legs of a system (object → lens → image), the on-axis chief
phase comes out to

$$k \cdot (u + n \cdot t + v) \approx k \cdot \mathrm{OPL}_\mathrm{chief}$$

a large constant that wraps modulo $2\pi$.

`apply_real_lens_traced` adds the lens-body OPL on top per pixel
(via Newton ray-tracing), so the total field at the lens exit carries
the full lens-body OPL contribution as well.

This means Lumenairy's output `E(image_plane, r)` carries the *true*
phase the field would have at that plane, including any natural
Gaussian-beam wavefront curvature.

## Why a defocus appears against ray-trace-based libraries

Ray-trace-rooted aberration tools (OPDPy, Zemax wavefront operands
like `OPDX` and `RWFE`) work in a **chief-relative OPD** formalism.
They store

$$\mathrm{OPD}(\mathrm{ray}) = \mathrm{OPL}(\mathrm{ray}) - \mathrm{OPL}(\mathrm{chief\ ray})$$

and build the diffractive field at the image plane via FFT of
$\exp(2\pi i \mathrm{OPD}/\lambda)$.  The chief OPL is a large constant that gets
subtracted; the residual is the wavefront aberration you'd compare
against a perfect reference sphere.  This is the natural and
physically-meaningful quantity for Strehl ratio, RMS WFE, and Zernike
decomposition — and it's why these tools are excellent for their
intended use.

For propagating a finite-extent beam (a Gaussian, a top-hat, a real
laser mode) further through additional optics, the field also carries
Fresnel-diffraction phase that is not in the geometric OPL.  At the
conjugate image plane, a Gaussian beam still has finite waist and its
wavefront has curvature $R = v - f$ (from Gaussian-beam ABCD
propagation past the focal point).

A camera focused at infinity still produces a
*curved* (not flat) wavefront at its sensor, because a focused beam is
converging just before focus and diverging just after — the wavefront is
only momentarily flat exactly at the waist.  Here $R = v - f$ is literally the
radius of that residual *curvature bubble* left over at the image plane:
how much the converging/diverging cone is still bending the wavefront where
the detector sits.  Ray-trace OPD tools throw this curvature away **on
purpose**, because when you are grading a lens against an ideal sphere it is
a giant constant nuisance that swamps the tiny aberrations you care about.
Field-propagation tools **keep** it, because the very next optic downstream
physically feels that curvature and will refract the beam accordingly.  The
rigorous version below shows the bubble's radius depends only on the imaging
geometry, not on the input beam.

> **One-line derivation.**  The imaging-system ABCD matrix at
> the geometric image plane satisfies $B = 0$ (the lens
> equation).  For a Gaussian beam with input parameter
> $q\_\mathrm{in} = i z_R$ (waist at the front focal plane),
> ABCD propagation gives
> $1/q_3 = (C + D/q\_\mathrm{in}) / (A + B/q\_\mathrm{in}) = C/A + D/(A q\_\mathrm{in})$
> at $B = 0$.  For the standard imaging matrix
> $M = T(v) \cdot L(f) \cdot T(u)$ with the lens equation
> $B = u + v - uv/f = 0$, the ratio $C/A = 1/(v - f)$, so
> $\mathrm{Re}(1/q_3) = 1/(v - f)$, i.e. $R = v - f$ exactly,
> *regardless of the input beam's Rayleigh range*.  This is why
> the residual is geometry-only and independent of input waist —
> the input-beam terms collapse at $B = 0$.

Lumenairy's ASM and the broader Fresnel/ASM family carry this
curvature in `arg(E)` because they're optimised for downstream
propagation.  Ray-trace-rooted aberration tools omit it because their
purpose is wavefront-error analysis against a flat reference, where the
curvature would just be a large nuisance term.  Both choices are
correct for their respective use cases; the cross-library defocus
residual is just the predictable difference between those two
references.

## Verifying it's the convention, not a bug

The defocus residual against any chief-relative library should
be **independent of the input beam**: it is determined entirely by the
system geometry ($R = v - f$).

A 1 mm Gaussian and a 2 mm Gaussian propagated through the same
100 mm singlet at 1:1 conjugate both give the same residual $R \approx 107$
mm against OPDPy.  If you see the residual change with the beam, it's
not a convention difference — it's a real disagreement.

The "smoking gun" diagnostic plot:

![Phase residual diagnostic: pure quadratic, not random](images/diag_phase.png)

Top row: lumenairy ASM applied to a plane wave produces uniform output
phase exactly equal to $k z \bmod 2\pi$ (analytical), confirming the exact
ASM kernel $\exp(i k_z z)$ is correct.  Bottom-left: the unwrapped
1-D phase residual between Lumenairy and OPDPy along the centre row of
the image-plane field; the curve is a **clean parabola**.  Bottom-right:
the residual after subtracting a quadratic fit drops from RMS 16.9 rad
(linear fit) to 0.0008 rad (quadratic fit) — i.e., the disagreement is
*purely defocus*.  The parabola fit yields effective curvature
$R \approx 107$ mm, which tracks the Gaussian-beam ABCD prediction
$v - f$ to within the ~7% expected from the parabola-fit
windowing and the slight off-1:1 conjugate of this specific run.
At exact 1:1 ($v = 2f$) the prediction is $R = 100$ mm; if you
re-run with $v$ tuned to the exact lens-equation image plane the
fit and the prediction agree to the floating-point floor.

## Inter-library agreement

Empirical comparison: same setup (1 mm Gaussian propagated through a
thin lens of f = 100 mm at 1:1 conjugate, λ = 1310 nm, 256×256 @ 50 µm
grid).  Each library uses its own native ASM/Fresnel propagator; all
use the SAME thin-lens phase mask $\exp(-i k r^2/(2f))$ so only the
propagation conventions are compared.

![Multi-library convention comparison](images/fig_multilib.png)

The figure above shows intensity (top row) and phase (bottom row) at
the image plane from each library.  **Lumenairy, LightPipes, and prysm
all show the same concentric-ring Fresnel-curvature phase pattern** —
the natural Gaussian-beam wavefront curvature $R = v - f \approx 100$ mm at
the conjugate plane, predicted by Gaussian-beam ABCD theory.  POPPy
reproduces the same curvature on its automatically-rescaled output
grid (its native focal-zoom feature).  diffractio's `fft` propagator
maps to a Fraunhofer-style output grid sized for far-field analysis,
so on the displayed pupil-plane window the field appears compressed —
sampling its native output grid instead would show the same curvature
pattern.  All five libraries are in the absolute-phase convention.

| Library | Propagator | Time convention | Convention | Complex correlation vs Lumenairy (post-alignment) |
|---|---|---|---|---|
| **Lumenairy** | exact ASM $\exp(i k_z z)$ | $e^{-i\omega t}$ | absolute physical phase | (reference) |
| **prysm** | `Wavefront.free_space` (paraxial Fresnel ASM; *as of prysm v1.x*) | $e^{-i\omega t}$ | absolute physical phase | **1.00000** for this paraxial test (1 mm Gaussian, 100 mm propagation, NA ≲ 0.05).  prysm's paraxial Fresnel kernel $\exp(-i\pi\lambda z (f_x^2 + f_y^2))$ differs from LumenAiry's exact $\exp(ik_z z)$ by $\exp(iz(k_z - k + (k_x^2+k_y^2)/(2k)))$ per spatial-frequency component — relative error $\sim \lambda z \sin^4\theta / 8$.  At NA = 0.1 that's ~3 nrad (negligible); at NA = 0.5 that's ~2 rad (very significant).  Use prysm's form only in the paraxial regime where it is intended. |
| **LightPipes** | `Forvard` (exact ASM) | $e^{-i\omega t}$ | absolute physical phase | **0.996** (sub-pixel grid offset) |
| **POPPy** | `FresnelWavefront.propagate_fresnel` | $e^{-i\omega t}$ | absolute physical phase | qualitative match on its native (auto-rescaled) grid — see the diffractio/POPPy note below |
| **diffractio** | `Scalar_field_XY.fft` (single-FFT Fresnel) | $e^{-i\omega t}$ | grid-rescaling propagator | not directly comparable on same grid |
| **HCIPy** | `MatrixFourierTransform` family | $e^{-i\omega t}$ | absolute physical phase | (predicted to match; verify on round-trip) |
| **PROPER** (Krist et al.) | Fresnel diffraction with auto-grid | $e^{-i\omega t}$ | absolute physical phase | (predicted to match; convention compatible with Lumenairy) |
| **Zemax POP** | scalar Fresnel diffraction | $e^{+i\omega t}$ (default; configurable) | absolute physical phase, but conjugated time-convention | **conjugate before compare** -- pass through `E.conj()` then compare; otherwise OPD-fit residuals look like a "180° shift" that isn't physical |
| **Code V** (`POP` family) | scalar Fresnel diffraction | $e^{+i\omega t}$ | absolute physical phase | same conjugation note as Zemax POP |
| **OPDPy** | polynomial-OPD AS / Maslov | $e^{-i\omega t}$ | chief-relative (curvature subtracted) | **0.99996** after applying the $R = v - f$ Fresnel correction |
| **Zemax OPD operands** (e.g. `OPDX`, `RWFE`) | ray-trace OPD | n/a (real-valued OPD) | chief-relative | (analogous to OPDPy) |

**Time-convention note.**  Engineering tools (Zemax POP default,
Code V) ship with the IEEE $e^{+i\omega t}$ time convention.  A
direct field-by-field comparison against Lumenairy
($e^{-i\omega t}$) shows a *conjugated* phase that does **not**
show up as a defocus residual — it's a per-pixel sign flip on the
imaginary part.  Conjugate the imported field before any
phase-residual analysis.  Both Zemax POP and Code V have
preference toggles that switch the convention; if you can do that,
do it on the export side rather than the import side.

**Three independent libraries agree with Lumenairy on the absolute
physical phase**: prysm (1.00000 — exact agreement to float64
precision), LightPipes (0.996 — sub-pixel grid offset), and POPPy
(qualitative match on its native grid scale).  OPDPy after applying
the predicted Fresnel correction $R = v - f$ agrees at 0.99996 — the
only difference is the chief-OPL-subtraction convention, not physics.

### Grid-origin / half-pixel convention

The LightPipes correlation lands at **0.996, not 1.000**, because of a
*sub-pixel grid-origin* difference — not a physics disagreement.  Lumenairy
places the centre pixel of every array at coordinate $(0, 0)$ using the
convention

$$x = (\mathrm{arange}(N) - N/2) \Delta x$$

i.e. **no** $+0.5$
offset.  This same origin is shared by `angular_spectrum_propagate`, the MFT
family, and `apply_fresnel_curvature` (the last of which was explicitly
fixed in v4.10 to drop a spurious $+0.5$ that had produced a half-pixel
walk-off, visible as a small coma-like residual in OPDPy cross-checks).

In plain terms: if two libraries disagree on whether the array's centre sits
*on* a pixel or *between* two pixels, their fields are offset by a fraction
of a pixel, and a complex correlation reads slightly below 1.0 even though
the underlying physics is identical.  When you cross-validate a library that
uses a $+0.5$-shifted origin (centre between pixels), resample or re-grid it
onto the no $+0.5$ convention first; `resample_field` (above) assumes this
same centred grid, so it is the natural bridge.

A note on prysm (external-library behaviour, *as of prysm v1.x* — prysm's
API can drift independently of LumenAiry, so re-verify against your installed
version): prysm's `Wavefront.free_space` uses the **paraxial** Fresnel
transfer function $\exp(-i\pi\lambda z (f_x^2 + f_y^2))$ -- a fast,
well-tested form that's the right choice for the paraxial-imaging
applications prysm is built for.  For paraxial systems (small NA, slow
optics) prysm and Lumenairy agree to float64 precision once you restore the
constant carrier $\exp(i k z)$ that the paraxial form omits.  Lumenairy's
exact ASM kernel $\exp(i k_z z)$ exists for the high-NA / strongly-diverging
regimes where $\lambda z \sin^4\theta / 8$ per spatial-frequency component
becomes meaningful; for everything else prysm's paraxial form is faster and
equivalent.

**When to reach for which (the NA rule of thumb).**  In plain terms,
prysm's fast paraxial kernel and Lumenairy's exact kernel agree right up
until the beam diverges steeply — i.e. high NA / fast optics.  Below
NA ≈ 0.1 they are identical to float precision; near NA ≈ 0.5 they differ
by *radians*.  So: use the paraxial form for slow imaging systems, and use
Lumenairy's exact `angular_spectrum_propagate` (or, when the beam diverges
past the input window and plain ASM would need impractical zero-padding,
`scalable_angular_spectrum_propagate`) for fast / short-focal-length
systems.  See [[Function-Reference-Propagation]] for the full propagator
list and the regime guidance baked into `scalable_angular_spectrum_propagate`.

prysm also has `focus_fixed_sampling` for arbitrary-output-grid focal-zoom
-- the standard tool in coronagraph codes and one of the inspirations for
Lumenairy's `fresnel_propagate_mft` family (see [§MFT chief-pixel
centring](#mft-chief-pixel-centring) below).

A note on diffractio and POPPy: both libraries use single-FFT Fresnel /
Fraunhofer propagators that automatically rescale the output grid so that
the output pixel pitch becomes

$$\Delta x_\text{out} = \frac{\lambda z}{N \Delta x_\text{in}}$$

This is a feature -- it gives
automatic zoom into the focal region without manual padding, which is
exactly what you want for far-field PSF computation.  diffractio's
``WPM`` propagator additionally handles inhomogeneous media (volume
holograms, plasma channels, GRIN profiles) which Lumenairy currently
covers only via split-step phase screens.  POPPy's astropy-units
integration is great for astronomical wavelength-and-units
bookkeeping.  When pixel-by-pixel comparison against same-grid
libraries is needed, a resampling step bridges the conventions
cleanly: `resample_field(E_in, dx_in, dx_out, N_out=None, order=3)`
interpolates a complex field (amplitude and phase together, via cubic
`scipy.ndimage.map_coordinates` by default) from one centred grid onto
another, returning `(E_out, dx_out)` so you can chain it directly into a
same-grid comparison.  This is the concrete tool for landing a
grid-rescaling propagator's native output onto whatever common grid your
reference library uses.

## When to use which convention

| Use case | Want |
|---|---|
| Modelling a real optical system end-to-end | **absolute** (Lumenairy default) |
| Coherent receiver / heterodyne / interferometer / beam combining | **absolute** |
| Fibre coupling / coupling into a downstream optic | **absolute** |
| Continuing the propagation past the image plane (additional ASM legs) | **absolute** |
| Phase-sensitive detector simulation (Shack-Hartmann, 4-quad, holography) | **absolute** |
| Cross-validating with Zemax POP, LightPipes, prysm, diffractio, POPPy | absolute (matches Lumenairy default) |
| Compute PSF intensity, FWHM, RMS spot, encircled energy, MTF | either (intensities are identical) |
| Strehl ratio, RMS wavefront error against flat reference, Zernike decomposition | chief-relative (post-process the absolute field by subtracting the curvature) |
| Cross-validating with Zemax wavefront operands or OPDPy | apply the conversion below |

For real-world physics — TX/RX FSO, coronagraphs, interferometric
metrology, atmospheric turbulence, beam combining — the absolute-phase
convention is what you want.  For evaluating imaging quality against a
flat-reference wavefront (Strehl, RMS WFE, Zernike decomposition), the
chief-relative form is the natural fit — that's why the ray-trace-rooted
aberration tools provide it directly without you having to subtract
the curvature yourself.

## Converting between conventions

Lumenairy ships a utility that adds or removes the natural Fresnel
curvature: ``lumenairy.apply_fresnel_curvature``.

```python
import lumenairy as la

# Convert OPDPy / Zemax-OPD output to Lumenairy / LightPipes convention
# (add the natural curvature back).  R = image_distance - focal_length:
E_absolute = la.apply_fresnel_curvature(
    E_chief_relative, dx=dx_m, wavelength=wl_m, R=v_m - f_m
)

# Convert Lumenairy / LightPipes output to chief-relative
# (subtract the natural curvature):
E_chief_relative = la.apply_fresnel_curvature(
    E_absolute, dx=dx_m, wavelength=wl_m, R=v_m - f_m, sign=-1
)
```

For multi-element systems where $v - f$ is not a simple scalar, use
the wavefront radius of curvature predicted by Gaussian-beam ABCD
at the image plane.  The correct formula is

$$R = \frac{1}{\mathrm{Re}(1/q)} = \frac{|q|^2}{\mathrm{Re}(q)},$$

**not** $\mathrm{Re}(q)$ directly.  Under the standard convention
$q(z) = (z - z_0) + i z_R$, the wavefront radius and waist size
relate to $q$ via $1/q = 1/R - i \lambda/(\pi w^2)$, so $R$ comes
from inverting $\mathrm{Re}(1/q)$.  The shortcut $R \approx \mathrm{Re}(q)$ coincides with the correct formula only at the
waist itself (where $\mathrm{Im}(q) = 0$ and $R \to \infty$), so
it degrades exactly where this conversion is used.  For a
$w_0 = 0.5$ mm beam at 1:1 conjugates on a 100 mm lens the
shortcut errs by 2.7 %; for a 50 µm waist at NIR through a fast
singlet ($f = 5$ mm) it errs by nearly 4x.  See Saleh & Teich
§3.1.

> An earlier wiki revision recommended `Re(q_out)` directly; that
> reading is correct only at the waist and gives misleading
> numbers for any other plane.  Use the inversion form above.

## Polarisation conventions across libraries

This page covers **scalar** conventions only.  For vector /
polarisation-aware comparisons (RHCP Jones-vector sign, Stokes-V
sign, retarder fast-axis bookkeeping) see
[[Theory-and-Conventions#cross-convention-table]] for the
LumenAiry / Born-Wolf / IEEE / POPPy-HCIPy-prysm / Zemax mapping,
and [[Physics-IX-Polarization-and-Vector#sign-conventions]] for
the narrative-form discussion.

Quick summary: LumenAiry uses RHCP = $(1, +i)/\sqrt{2}$ paired
with Stokes $V = -2 \mathrm{Im}\langle E_x E_y^\ast\rangle$ (the
Zemax / optical-design convention).  Born-Wolf, IEEE, POPPy,
HCIPy, and prysm use the opposite-handedness Jones label
$(1, -i)/\sqrt{2}$ with $V = +2 \mathrm{Im}\langle E_x E_y^\ast\rangle$.
Both rows describe the same physical handedness — conjugate the
imported Jones vector ($E_y \to -E_y$, or flip $V \to -V$) to
move between them.

**Why the sign even differs.**  The handedness *label* is purely a naming
choice about where you stand: whether you sit behind the wave looking along
its direction of travel, or out in front looking back at the source.  The
physics is identical — the same screw of the electric field in space — only
the bookkeeping tag, $(1, +i)$ versus $(1, -i)$, flips.  Because nothing
physical changes, the conversion is always the same single operation: one
conjugation of the $y$-component, $E_y \to -E_y$ (equivalently $V \to -V$).
That is why the table above looks like an abstract sign flip and yet the fix
is a one-line code change.

## MFT chief-pixel centring

Lumenairy ships a **matrix-Fourier-transform (MFT) propagator family** that
samples the output field directly onto an arbitrary, user-chosen grid — a
Bluestein chirp-Z transform replaces the inverse FFT, so you get
focal-plane *zoom* without zero-padding the input pupil to enormous sizes.
This is the standard machinery in coronagraph / high-contrast-imaging codes
(and the role prysm's `focus_fixed_sampling` plays).  All three members
share the same calling convention — an output grid parameterised by
`dx_out` (output pixel pitch, in metres) and `N_out` (output grid size),
plus an optional `centre_out`:

- `fraunhofer_propagate_mft(E_in, z, wavelength, dx_in, dx_out, N_out, *, dy_in=None, dy_out=None, centre_out=(0.0, 0.0), use_gpu=False)`
  — far-field (skips the input-plane quadratic phase).
- `fresnel_propagate_mft(...)` — near-field counterpart (includes the
  input-plane quadratic phase).
- `angular_spectrum_propagate_mft(..., bandlimit=True, ...)` — exact ASM
  onto an arbitrary grid, for the high-NA / evanescent regime where the
  paraxial Fresnel assumption breaks.

In **all three**, `centre_out` is the **physical $(x, y)$ centre of the
output grid, in metres** — not a focal-pixel count.  The output coordinates
are

$$x_\text{out} = (j - N_\text{out}/2) \Delta x_\text{out} + x_c$$

so to
sample an off-axis region (an exoplanet / dark-hole location relative to the
stellar chief image) you pass the metric offset, e.g. `centre_out=(n*dx_out, 0.0)`
for an $n$-pixel shift.  All MFT outputs carry the same **absolute physical
phase** (including natural Fresnel curvature) as every other Lumenairy
propagator.

When comparing coronagraph dark-hole results across libraries, the
chief-pixel offset (whether the on-axis PSF lands on a single
pixel at $(N/2, N/2)$ or straddles a half-pixel gap) is a real
difference that can move features by exactly one focal-pixel.

| Library | MFT chief location |
|---|---|
| **LumenAiry** `fraunhofer_propagate_mft` | by default (`centre_out=(0, 0)`) the chief lands at the grid centre $(N/2, N/2)$; pass `centre_out=(x_c, y_c)` in **metres** — e.g. `(n*dx_out, 0.0)` for an $n$-pixel offset — to sample an off-axis region such as an exoplanet / dark-hole location. |
| **HCIPy** `MatrixFourierTransform` | chief at $(N/2, N/2)$ for even $N$; integer-pixel offset by changing the focal-plane grid origin. |
| **POPPy** `FraunhoferWavefront` (when used with MFT) | chief location depends on the `wavefront_centered` flag; verify per-instance. |

For dark-hole cross-validation, do a centre-bright Airy test
first: a clean Gaussian or clear-aperture pupil through MFT
should produce its peak at a single pixel, not split across two.
A half-pixel offset between two libraries shows up as exactly
one focal-pixel shift in any feature you measure downstream.

## See also

- [`apply_real_lens_traced`](Function-Reference-Lenses) — what
  Lumenairy's per-pixel ray-traced lens does to the carrier phase.
- [`angular_spectrum_propagate`](Function-Reference-Propagation) —
  the exact ASM kernel (with the `bandlimit=True` default that
  suppresses Fresnel aliasing).
- [`scalable_angular_spectrum_propagate`](Function-Reference-Propagation)
  (SAS) — the recommended propagator for the high-NA / long $z$ /
  strongly-diverging regime, where plain ASM would need impractical
  zero-padding to span the geometric cone of the beam.
- [`fraunhofer_propagate_mft` / `fresnel_propagate_mft` /
  `angular_spectrum_propagate_mft`](Function-Reference-Propagation) — the
  MFT family for arbitrary-output-grid focal zoom; all share the
  `centre_out=(x, y)`-in-metres convention.
- [`resample_field`](Function-Reference-Propagation) — bridge a
  grid-rescaling propagator (diffractio / POPPy) onto a common grid for
  pixel-by-pixel cross-library comparison.
- [`apply_fresnel_curvature`](Function-Reference-Propagation) — add or
  remove the natural Fresnel curvature to convert between the absolute and
  chief-relative phase conventions.
- [Theory and Conventions](Theory-and-Conventions) — sign of
  $\exp(-i\omega t)$, units, etc.

---

*Verified against LumenAiry v5.14.3.*
