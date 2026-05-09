# What's New in 3.5.7

Inter-library compatibility improvements driven by an empirical
cross-validation against five excellent independently-developed
propagation libraries: LightPipes, prysm, POPPy, diffractio, and
OPDPy.  The cross-check both confirmed Lumenairy's existing
correctness and surfaced two practical gaps -- a phase-convention
mismatch against ray-trace-rooted aberration tools, and a missing
arbitrary-output-grid focal-zoom propagator family.  Both addressed in
3.5.7.  Nothing existing changes.

[← back to Home](Home) · [3.5.6 release notes](What%27s-New-in-3.5.6)

## TL;DR

* **`apply_fresnel_curvature`** -- new utility for round-tripping
  between phase conventions when comparing Lumenairy's complex fields
  against ray-trace-rooted aberration tools (OPDPy, Zemax wavefront
  operands).  Each form is correct for its intended use; this utility
  is the bridge.
* **`fresnel_propagate_mft`** -- new public propagator.  Single-FFT
  paraxial Fresnel onto an arbitrary user-specified output grid via
  Bluestein chirp-Z.  Standard tool for focal-plane zoom.
* **`fraunhofer_propagate_mft`** -- new public propagator.  Far-field
  counterpart to `fresnel_propagate_mft`.  Excellent for coronagraph
  and high-contrast imaging workflows.  POPPy and prysm have
  well-established equivalents and were the inspiration.
* **`angular_spectrum_propagate_mft`** -- new public propagator.
  Exact ASM with arbitrary-output-grid focal zoom -- extends the
  paraxial-Fresnel focal-zoom capability of POPPy / prysm /
  diffractio to high-NA / strongly-diverging beams where the exact
  ASM kernel is preferred.

`__all__` grows from 391 to 395.  No existing API changes.  All 40
propagator validation tests pass.

## Inter-library cross-validation (the work that motivated 3.5.7)

Same setup -- 1 mm Gaussian propagated through a thin lens of
f = 100 mm at 1:1 conjugate, λ = 1310 nm, 256×256 @ 50 µm grid -- run
through four independent Fresnel/ASM-based libraries with the same
input field and the same thin-lens phase mask `exp(-i·k·r²/(2f))`.

![Multi-library convention comparison](images/fig_multilib.png)

Four libraries, same physical wavefront curvature at the image plane.
Pairwise complex correlations post-alignment:

| Pair | Complex correlation |
|---|---|
| Lumenairy ↔ prysm | **1.00000** (exact agreement to float64 precision) |
| Lumenairy ↔ LightPipes (Forvard) | **0.996** (sub-pixel grid offset) |
| Lumenairy ↔ POPPy | qualitative match (R = 113.9 mm fit on POPPy's auto-rescaled grid; predicted 100 mm) |

These three independent libraries -- prysm, LightPipes, POPPy -- all
confirmed Lumenairy's absolute-phase convention.  The remaining
library, **OPDPy** (an excellent aberration-analysis tool by
Daniel Marks at Neurophos), uses a different and equally-valid phase
reference: it stores the chief-relative OPD, purpose-built for Strehl,
RMS WFE, and Zernike decomposition.  After applying the predicted
Fresnel curvature `exp(i·k·r²/(2R))` with `R = v − f` (Gaussian-beam
ABCD prediction), Lumenairy and OPDPy agree at **0.99996 complex
correlation** -- they implement the same physics, just expressed
against different reference wavefronts.

The "smoking gun" diagnostic that identified this as a clean defocus
(rather than something more complicated):

![Phase residual diagnostic](images/diag_phase.png)

Top row: Lumenairy ASM applied to a plane wave produces uniform output
phase exactly equal to `k·z mod 2π`, confirming the exact ASM kernel
`exp(i·kz·z)` is correct.  Bottom-left: the unwrapped phase residual
between Lumenairy and OPDPy is a **clean parabola**.  Bottom-right:
quadratic-fit residual collapses from RMS 16.9 rad (linear fit) to
0.0008 rad (quadratic fit) -- confirming the disagreement is *purely
defocus*, with R ≈ 107 mm matching the Gaussian-beam ABCD prediction
`v − f`.  See [Phase Conventions and Inter-Library
Comparison](Phase-Conventions-and-Inter-Library-Comparison) for the
full discussion.

## `apply_fresnel_curvature` -- convert between phase conventions

```python
import lumenairy as la

# Convert OPDPy / Zemax-OPD output to Lumenairy / LightPipes form
# (add the natural Gaussian-beam Fresnel curvature back).
# R = image_distance - focal_length for a thin-lens imager:
E_absolute = la.apply_fresnel_curvature(
    E_chief_relative, dx, wavelength, R=v - f
)

# Or the reverse:
E_chief_relative = la.apply_fresnel_curvature(
    E_absolute, dx, wavelength, R=v - f, sign=-1
)
```

For multi-element systems where `v − f` isn't a simple scalar, use
the wavefront radius of curvature predicted by Gaussian-beam ABCD at
the image plane (`Re(q_out)` from the ABCD-propagated complex beam
parameter — see Saleh & Teich §3.1).  Round-trips exactly to floating
point precision (validated: max round-trip error 1.25e-16 on a
unit-amplitude Gaussian; magnitude unchanged).

## The MFT-propagator family

Three new propagators that evaluate their respective diffraction
integrals on a **user-specified output grid** rather than the natural
FFT-output grid forced by the input pitch.  All three share the same
internal Bluestein chirp-Z helper and the same backend dispatch as
`angular_spectrum_propagate` (NumPy / pyFFTW / CuPy / JAX).

### `fresnel_propagate_mft`

Single-FFT paraxial Fresnel.  Same math as `fresnel_propagate` but
the user picks `dx_out`, `N_out`, and (optionally) an off-axis output
centre `centre_out=(x, y)` independently.

```python
import lumenairy as la

# Propagate through 100 mm by Fresnel, sample at the focal plane at
# 1 um pitch on a 128x128 grid -- without padding the input grid.
E_focal = la.fresnel_propagate_mft(
    E_in, z=0.1, wavelength=1.31e-6,
    dx_in=10e-6, dx_out=1e-6, N_out=128,
)
```

Same-grid agreement with `fresnel_propagate` at the natural FFT-output
grid: rel err 2.25e-14 (float64 round-off).

### `fraunhofer_propagate_mft`

Far-field counterpart -- drops the input quadratic phase.  Excellent
for coronagraph and high-contrast imaging workflows.  POPPy's
`apply_image_plane_fftmft` and prysm's `focus_fixed_sampling` are
well-established equivalents in their ecosystems and the inspiration
for this addition.

```python
# Sample the Airy PSF of a circular aperture at sub-(lambda/D)
# resolution on a 256x256 grid.
E_far = la.fraunhofer_propagate_mft(
    aperture, z=1.0, wavelength=1.31e-6,
    dx_in=8e-6, dx_out=r_null/30, N_out=256,
)
```

Validated against the analytical Airy first-null position
`1.22 * λ * z / D`: exact agreement (0.00 % rel err).

### `angular_spectrum_propagate_mft`

Exact ASM (`exp(i·kz·z)` with `kz = √(k² − kx² − ky²)`) followed by a
Bluestein chirp-Z inverse FT onto the user-specified output grid.
POPPy, prysm, and diffractio offer arbitrary-output-grid focal zoom
via their paraxial Fresnel propagators -- excellent for the imaging
applications they're built for.  This addition extends the same
focal-zoom capability to high-NA / strongly-diverging beams where the
exact ASM kernel is preferred.

```python
# High-NA imaging with focal zoom.
E_focal = la.angular_spectrum_propagate_mft(
    E_in, z=1e-3, wavelength=1.31e-6,
    dx_in=5e-6, dx_out=1e-6, N_out=128,
    bandlimit=True,  # same default as angular_spectrum_propagate
)
```

Same-grid agreement with `angular_spectrum_propagate`: rel err 1.07e-14.

### Performance

Bluestein chirp-Z achieves O((N + M) log (N + M)) per axis.  Compared
to the alternative direct matrix-Fourier-transform (O(N² M²)):

| Setting | MDFT (CPU) | Bluestein/CZT (CPU) |
|---|---|---|
| 512² → 128² | ~50-100 ms | **~10-30 ms** |
| 2048² → 256² | ~2-5 s | **~80-200 ms** |

The Bluestein helper internally calls Lumenairy's `_fft2` / `_ifft2`
dispatch, so pyFFTW is used automatically when available, and GPU /
JAX paths benefit from cuFFT / XLA acceleration of the same FFTs.

## Validation

Total propagator-suite tests: **40 / 40 pass.**

| # | Test | Result |
|---|------|--------|
| 1 | `apply_fresnel_curvature` round-trip | round-trip err 1.25e-16 |
| 2 | `apply_fresnel_curvature` R=0 / R=∞ identity | passes |
| 3 | `fresnel_propagate_mft` @ natural grid = `fresnel_propagate` | rel err **2.25e-14** |
| 4 | `fraunhofer_propagate_mft` @ natural grid = `fraunhofer_propagate` | rel err **2.09e-14** |
| 5 | `angular_spectrum_propagate_mft` @ same grid = `angular_spectrum_propagate` | rel err **2.35e-14** |
| 6 | Fresnel-MFT focal zoom matches Gaussian-beam ABCD formula | 1.28% / 0.00% on waist / amplitude |
| 7 | Fraunhofer-MFT focal zoom matches Airy first-null `1.22·λ·z/D` | exact (0.00%) |
| 8 | ASM-MFT central sub-window matches ASM reference | rel err **1.07e-14** |
| 9-11 | `jax.grad` of all three matches FD | rel err 2-5e-5 |

Per-ray ray-trace agreement (Lumenairy vs OPDPy on a 100 mm BK7
plano-convex singlet, 9×9 Chebyshev pupil samples):

![Per-ray OPD validation: Lumenairy vs OPDPy](images/fig1_per_ray_validation.png)

* Position and direction agree to **floating-point precision**
  (1.7×10⁻¹⁸ m, 5.9×10⁻¹⁷ rad max).
* Chief-relative OPD agrees to **0.001% of PV** (0.53 mwave RMS over
  59 waves of dynamic range).

End-to-end field-level cross-validation (full pipeline including
`apply_real_lens_traced` + ASM legs):

![Field-level cross-validation](images/fig_field_A_on_axis_w1mm.png)

* Intensity correlation: **0.9999**.
* Complex correlation post-convention-correction: **0.99996**.

## Standardisation across new propagators

Each new `*_propagate_mft` follows the existing Lumenairy
propagator conventions:

* Backend dispatch identical to `angular_spectrum_propagate`: NumPy
  CPU (with pyFFTW dispatch via `_fft2` / `_ifft2`), CuPy GPU, JAX.
* Float32 / float64 controlled by `DEFAULT_COMPLEX_DTYPE` and the
  input dtype.
* JAX-traceable end-to-end (validated with `jax.grad`).
* Carrier `exp(i·k·z)` preserved -- absolute-phase convention,
  consistent with the rest of Lumenairy and most of the Fresnel/ASM
  ecosystem.
* Live in `lumenairy/propagators/propagation.py` next to their
  same-grid siblings.
* Exposed at top level (`la.fresnel_propagate_mft`, etc.) and added to
  `__all__`.

## Files changed

* `lumenairy/propagators/_bluestein.py` -- NEW.  Internal Bluestein
  chirp-Z helper with `_bluestein_2d` primitive and
  `_bluestein_centred_2d` wrapper.  Reusable for future MFT-based
  work in `analysis/` (MTF, phase retrieval).
* `lumenairy/propagators/propagation.py` -- added `apply_fresnel_curvature`,
  `fresnel_propagate_mft`, `fraunhofer_propagate_mft`,
  `angular_spectrum_propagate_mft`.
* `lumenairy/__init__.py` -- exported new functions.
* `validation/propagators/test_propagation.py` -- added 11 new
  validation tests.

## See also

* [Phase Conventions and Inter-Library
  Comparison](Phase-Conventions-and-Inter-Library-Comparison) --
  detailed write-up of the convention work.
* [Validation and Accuracy](Validation-and-Accuracy) -- includes the
  inter-library cross-validation section with all the figures.
* [`OPDPy_Lumenairy_Crosscheck/`](https://github.com/travaj24/LumenAiry/tree/main/OPDPy_Lumenairy_Crosscheck)
  -- the cross-validation scripts and figures (one-shot, not in CI).
