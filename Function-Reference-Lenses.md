# Function Reference — Lenses

The `lumenairy.lenses` module is the heart of the library: every
function takes a complex 2-D field and returns a modified field of
the same shape, advancing the wave through some kind of refractive
element.  This page documents every public function with full
parameter detail.

All functions accept `use_gpu=True` to run on a GPU when CuPy is
installed — either NVIDIA CUDA (`cupy-cuda12x`) or AMD ROCm
(`cupy-rocm-6-1`) wheels work identically since both expose the
same `cupy` namespace.  The input/output array type follows the
input (host -> host, device -> device).  Unless noted otherwise,
all spatial inputs are SI metres.

## Quick chooser

| You want… | Use |
|---|---|
| A paraxial / non-paraxial lens phase, no glass | [`apply_thin_lens`](#apply_thin_lens) |
| A thick spherical singlet | [`apply_spherical_lens`](#apply_spherical_lens) |
| A thick aspheric singlet (one element, conic + polynomial) | [`apply_aspheric_lens`](#apply_aspheric_lens) |
| A multi-surface real lens (singlet, doublet, triplet, …) | [`apply_real_lens`](#apply_real_lens) |
| The same, but with per-pixel ray-traced OPD (high-NA, off-axis) | [`apply_real_lens_traced`](#apply_real_lens_traced) |
| Same, but with caustic-region accuracy (Maslov method) | [`apply_real_lens_maslov`](#apply_real_lens_maslov) |
| Pre-flight: confirm prescription apertures fit inside the grid | [`check_grid_vs_apertures`](#check_grid_vs_apertures) |
| A cylindrical focus | [`apply_cylindrical_lens`](#apply_cylindrical_lens) |
| A GRIN rod | [`apply_grin_lens`](#apply_grin_lens) |
| An axicon (Bessel-beam generator) | [`apply_axicon`](#apply_axicon) |
| Just the geometric sag of a surface | [`surface_sag_general`](#surface_sag_general), [`surface_sag_biconic`](#surface_sag_biconic) |

---

## `apply_thin_lens`

```python
apply_thin_lens(E_in, f, wavelength, dx, dy=None, xc=0, yc=0,
                use_gpu=False, lens_model='paraxial')
```

Apply a single phase screen representing a thin lens — no
glass, no thickness, no surface sag.  Fast and ideal for
schoolbook configurations and sanity checks; reach for
`apply_real_lens` once you care about real-world tolerances.

**Parameters**

- **`E_in`** *(complex ndarray, shape `(Ny, Nx)`)* — input field.
- **`f`** *(float)* — focal length [m].  **Positive = converging**,
  negative = diverging.
- **`wavelength`** *(float)* — vacuum wavelength [m].
- **`dx`** *(float)* — pixel pitch in x [m].
- **`dy`** *(float, optional)* — pitch in y [m]; defaults to `dx`.
- **`xc`, `yc`** *(float)* — lens centre offset [m] for decentered
  optics.
- **`use_gpu`** *(bool)* — dispatch to CuPy if available.
- **`lens_model`** *(str)* — phase model.  One of:
  - `'paraxial'` — quadratic `phi = -k/(2f) * r²`.  Valid for
    `r/f < ~0.1` (half-angle < ~6°).
  - `'nonparaxial'` — exact spherical wavefront
    `phi = k * (f - sqrt(f² + r²))`.  Accurate to `r/f ~ 0.5`
    (~30°).
  - `'aplanatic'` — satisfies the Abbe sine condition.  Eliminates
    coma; best choice for imaging at finite angles.
  - `'local_only'` — pure local focus around `(xc, yc)` with the
    lateral-tilt component cancelled.  For micro-lens arrays.

**Returns** — `E_out`, complex ndarray of the same shape as `E_in`.

---

## `apply_spherical_lens`

```python
apply_spherical_lens(E_in, R1, R2, d, n_lens, wavelength, dx,
                     dy=None, aperture_diameter=None,
                     xc=0, yc=0, use_gpu=False)
```

Thick singlet with two spherical surfaces.  Computes the exact
optical-path difference through the glass element, naturally
including spherical aberration and all higher-order monochromatic
aberrations.  Use this when the lensmaker's equation is too crude
but you don't yet need a full prescription.

**Parameters**

- **`R1`** *(float)* — front-surface radius of curvature [m].
  Positive = centre of curvature on the *transmission* side
  (convex toward input).  `np.inf` for flat.
- **`R2`** *(float)* — back-surface radius [m].  Negative = centre
  of curvature on the *input* side (convex toward output).
  Biconvex: `R1 > 0, R2 < 0`.
- **`d`** *(float)* — centre thickness [m].
- **`n_lens`** *(float)* — refractive index at `wavelength`.
- **`aperture_diameter`** *(float, optional)* — clear aperture
  [m].  Default: derived from `R1`, `R2` (whichever is smaller
  bounds the surface).

OPD relative to the centre is `delta_phi = -k * (n - 1) * (sag1 - sag2)`,
which reduces to `-k/(2f) * h²` in the paraxial limit with
`1/f = (n-1)*(1/R1 - 1/R2)` (lensmaker's equation).

---

## `apply_aspheric_lens`

```python
apply_aspheric_lens(E_in, R1, R2, d, n_lens, wavelength, dx,
                    dy=None, k1=0, k2=0, A1=None, A2=None,
                    aperture_diameter=None, xc=0, yc=0,
                    use_gpu=False)
```

Thick singlet with conic + even-polynomial aspheric surfaces.
Each surface follows the standard sag equation

```
sag(h) = h² / (R * (1 + sqrt(1 - (1+k)*h²/R²)))
         + A4*h⁴ + A6*h⁶ + A8*h⁸ + A10*h¹⁰
```

**Aspheric-specific parameters**

- **`k1`, `k2`** *(float)* — conic constants for surfaces 1 and 2.
  `0` = sphere, `-1` = paraboloid, `< -1` = hyperboloid,
  `-1 < k < 0` = prolate ellipse, `> 0` = oblate ellipse.
- **`A1`, `A2`** *(dict or None)* — even polynomial coefficients,
  keyed by power.  `{4: 1.2e-7, 6: -3.4e-12}` adds `1.2e-7*h⁴ -
  3.4e-12*h⁶` to that surface's sag.

**Tip:** a plano-convex lens with the **curved side facing the
collimated input** and `k1 = -n_lens²` on the curved surface
satisfies the Cartesian-oval condition (air-to-glass refraction
with conic $K = -(n_2/n_1)^2$ is stigmatic for an object at
infinity).  This makes the *front surface* stigmatic; a small
residual third-order spherical from the flat back surface
remains but is much smaller than for a spherical-only lens.  For
the flat-side-first orientation the equivalent condition is
`k_back = -1/n_lens²` on the curved back surface.  At
$n_\mathrm{lens} = 1.5$, $K = -2.25$ for the front-curved layout.

With `k1=k2=0` and `A1=A2=None` this reduces to
`apply_spherical_lens`.

---

## `apply_real_lens`

```python
apply_real_lens(E_in, *, prescription, wavelength, dx,
                bandlimit=True, fresnel=False, slant_correction=False,
                absorption=False, seidel_correction=False,
                seidel_poly_order=6, progress=None, use_gpu=False,
                wave_propagator='asm', dy=None)
```

The flagship real-lens function.  Models a lens as a sequence of
refracting phase screens (one per surface) with angular-spectrum
propagation through the glass between them.  Captures exact
surface sag, in-glass diffraction, finite thicknesses, and
compound elements (doublets, triplets, …) in a single call.

> ⚠️ **Diffractive elements are silently dropped.**  If your
> prescription contains a `Diffractive` / DOE element, this function
> treats it as a flat air-to-air surface and applies zero phase —
> losing all diffraction-order content.  Split the chain at the DOE,
> propagate the refractive sub-prescriptions through `apply_real_lens`,
> and inject the DOE phase as a wave-domain multiply between segments.
> See [[Diffractive Optical Elements]] for the full pattern.

### Prescription dictionary

```python
prescription = {
    'name': 'Demo singlet',                # optional, for display
    'aperture_diameter': 0.025,            # global clear aperture [m]
    'stop_index': 0,                       # which surface holds the stop
    'surfaces': [
        {
            'radius': 0.0865,              # R [m]; np.inf for flat
            'conic': 0.0,                  # 0 = sphere
            'aspheric_coeffs': None,       # or {4: A4, 6: A6, ...}
            'glass_before': 'air',
            'glass_after':  'N-BK7',
            'clear_aperture': 0.025,       # optional, per-surface
            'decenter': (0.0, 0.0),        # optional, (dx, dy) [m]
            'tilt':     (0.0, 0.0),        # optional, (tx, ty) [rad]; tx adds linear sag +tx*x (equivalent to small-angle rotation about the +y axis)
            'form_error': None,            # optional, ndarray of sag [m]; injects a measured or synthetic per-surface form error (e.g. interferometric data, Zernike-fit residual) added to the analytic surface sag
        },
        # ... more surfaces ...
    ],
    'thicknesses': [0.005],                # spacing between surfaces [m]
}
```

`make_singlet`, `make_doublet`, `make_biconic`, `thorlabs_lens`,
and the various `load_*` functions in `lumenairy.prescriptions`
all return dicts in this format.

### Optional realism toggles

- **`fresnel=True`** — apply s/p-averaged Fresnel transmission at
  each surface using local angle of incidence.  Captures
  wavelength/index-dependent throughput (~4% loss per uncoated
  air-glass interface) and naturally handles complex refractive
  indices.
- **`slant_correction=True`** — replace the paraxial OPD
  `(n2 - n1) * sag` with the generalised
  `n2*sag/cos(theta_t) - n1*sag/cos(theta_i)` (accurate at larger
  angles).  Off by default because the in-glass ASM already
  encodes most obliquity physics; turn on for fast or off-axis
  systems where empirical RMS improves.
- **`absorption=True`** — apply bulk attenuation
  `exp(-2π κ d / λ)` between surfaces using the imaginary part
  of the in-medium index from `get_glass_index_complex`.
- **`seidel_correction=True`** — fit a 1-D ray-traced OPL fan to
  a radial polynomial and apply it as a corrective phase screen
  at the exit pupil.  ~3-5x improvement on cemented doublets at
  near-zero cost; can inject ~100 nm fit artefacts on already-
  good singlets, so it is gated by an internal 50 nm RMS
  threshold.  Recommended for `AC254*`-style achromats; leave off
  (or use `apply_real_lens_traced`) for plano-convex singlets.
- **`seidel_poly_order`** *(int, default 6)* — highest even power
  in the radial fit.  4 = classical Seidel; 6/8 add 6th and 8th
  order spherical; higher rarely helps (1-D sampling is the
  limit, not the basis).
- **`wave_propagator`** *(str, default `'asm'`)* — selects the
  propagator used between successive surfaces.  Valid values:
  - `'asm'` — exact angular-spectrum (default, the right choice
    for almost everything).
  - `'rs'` / `'rayleigh_sommerfeld'` — Rayleigh-Sommerfeld
    Green's-function convolution (largest-angle / very-near-field
    cases).  Compatible with `slant_correction=True`.
  - `'fresnel'` — paraxial Fresnel ASM.  Faster than full ASM but
    drops the $\theta^4$ correction; incompatible with
    `slant_correction=True`.
  - `'sas'` — scalable angular spectrum (Heintzmann-Loetgering-
    Wechsler 2023).  Use for very large grid-output spacings or
    grossly-tilted geometries; incompatible with `slant_correction=True`.

### Per-surface realism

Each surface in `surfaces` may include any of:

- **`clear_aperture`** *(float, m)* — vignetting radius for that
  surface.
- **`decenter`** *(`(dx, dy)`, m)* — lateral offset.
- **`tilt`** *(`(tx, ty)`, rad)* — small-angle tilt; adds a linear
  sag ramp `tx*x + ty*y`.
- **`form_error`** *(2-D ndarray, m)* — measured or synthetic
  figure-error map (must match the simulation grid shape).

### Aperture-stop placement

Set `stop_index` in the prescription to apply the global
`aperture_diameter` at any surface (not necessarily the entrance
pupil), as you would for an internal-stop system.

### GPU notes

`use_gpu=True` runs the entire phase-screen + in-glass ASM
pipeline on the device.  numexpr is skipped (CPU-only), but
CuPy's elementwise kernels and cuFFT-backed ASM keep the path
fully native.  Inputs are auto-promoted via `cp.asarray`; the
returned array is on the same device as the input.

---

## `apply_real_lens_traced`

```python
apply_real_lens_traced(E_in, *, prescription, wavelength, dx,
                       bandlimit=True, ray_subsample=8,
                       n_workers=None, progress=None,
                       min_coarse_samples_per_aperture=32,
                       on_undersample='error',
                       preserve_input_phase=True,
                       tilt_aware_rays=False,
                       parallel_amp=True,
                       parallel_amp_min_free_gb=48.0,
                       newton_amp_mask_rel=1e-4,
                       newton_mask_dilate_coarse_px=2,
                       inversion_method='newton',
                       fast_analytic_phase=False,
                       newton_fit='polynomial',
                       newton_poly_order=6,
                       use_gpu=False, amp_use_gpu=False,
                       wave_propagator='asm', dy=None)
```

The "no shortcuts" lens function.  For every pixel of the
simulation grid, a chief ray is launched and traced through
every surface of the prescription; the accumulated OPL per pixel
becomes the exit-plane phase, while the amplitude envelope
(vignetting, edge diffraction) comes from a single ASM
propagation of the entrance aperture.

This eliminates the uniform-glass-slab approximation that limits
`apply_real_lens` on cemented doublets and other multi-curved-
interface systems.  In practice the OPD agrees with a geometric
ray trace to the sampling limit of the grid, at the cost of one
ray trace per pixel (~3-10x slowdown vs. `apply_real_lens`).

> ⚠️ **Same diffractive-element silent-drop pitfall as `apply_real_lens`.**
> The ray tracer accumulates only geometric optical path length;
> diffractive surfaces have no grating period or order index in the
> prescription, so the chief-ray OPL across a `Diffractive` element
> is the zeroth-order OPL only — diffraction-order content is lost.
> Split the chain at the DOE; see [[Diffractive Optical Elements]].

### Critical sampling rule

```
dx <= lambda * f / aperture
```

where `f` is the back focal length and `aperture` is the pupil
diameter.  Coarser sampling makes `np.unwrap` lose cycles at the
pupil edge — wrong OPD at the rim.  Run
`lumenairy.analysis.check_opd_sampling` before a large traced
call to verify.  If you cannot afford the grid, fall back to
`apply_real_lens` with `seidel_correction=True`.

### Key parameters

- **`ray_subsample`** *(int, default 8)* — compute the ray-traced
  OPL on every Nth pixel and bilinearly interpolate to the full
  grid.  OPL is very smooth across the pupil so `8` typically
  loses < 1 nm fidelity at ~64x the speed.  Values: 1 (full
  resolution, slowest), 4 (high-fidelity production), 8 (default,
  great trade), 16 (fast survey work).
- **`min_coarse_samples_per_aperture`** *(int, default 32)* —
  guardrail.  After `ray_subsample`, the coarse grid must have at
  least this many samples spanning the aperture; below that the
  cubic-spline interpolation aliases.  Empirical at λ = 1.31 µm
  on a singlet:

  | coarse samples / ap | typical RMS phase |
  |---|---|
  | 64 | ~20 nm |
  | 32 (default safe) | ~85 nm |
  | 16 | ~350 nm (unusable) |

  Pass `0` to disable.
- **`on_undersample`** — `'error'` (default), `'warn'`, or
  `'silent'`.  Controls what happens if the guardrail trips.
  `'error'` raises `ValueError` with the safe `ray_subsample`
  value pre-computed for the current grid.
- **`preserve_input_phase`** *(bool, default True)* — if True,
  retains the input field's phase structure (source tilts, MLA /
  DOE phase modulation, off-axis wavefronts) and combines it with
  the ray-traced OPL correction.  This is the physically-correct
  default.  Set to False to substitute a synthetic plane-wave
  reference (lens-only OPL, no input-phase contribution).  Cost:
  ~20% extra at large N because
  `apply_real_lens` is run twice (once on input, once on a unit
  plane-wave reference).
- **`tilt_aware_rays`** *(bool, default False)* — derive each
  pixel's launch direction from the local input phase gradient
  ("input-aware ray launch").  Default `False`: when
  `preserve_input_phase=True`, consistent plane-wave references
  are required for the `delta_phase` correction to be mathematically
  clean.  Turn on only for rigorous off-axis lens characterisation
  with a single uniform input tilt; leave off for everything else.
- **`n_workers`** *(int, optional)* — process workers for the
  Newton inversion step.  Default uses
  `lumenairy.available_cpus()` (affinity-aware).  Pass `1` for
  serial (reproducible timings).
- **`inversion_method`** — `'newton'` (default, fast) or
  `'spline'` (more conservative, used as fallback if Newton
  diverges).
- **`fast_analytic_phase`** *(bool, default False)* — skip the
  `apply_real_lens` reference computation and use a closed-form
  thin-element phase as the analytic baseline.  Faster, slightly
  less accurate.
- **`newton_fit`** — `'polynomial'` (default, smooth) or
  `'spline'` (preserves local features).
- **`newton_poly_order`** *(int, default 6)* — polynomial degree
  used by the Newton wavefront fit when `newton_fit='polynomial'`.
- **`use_gpu`**, **`amp_use_gpu`** — independent GPU flags for
  the phase (ray-trace) and amplitude (ASM) legs.  The amplitude
  leg has its own flag because at very large N the ASM dominates
  and you may want it on GPU even if the rays run CPU.
- **`parallel_amp`** *(bool, default True)* — run the amplitude
  ASM in parallel with the ray-trace phase computation.  Set
  False if you are memory-constrained.
- **`parallel_amp_min_free_gb`** *(float, default 48.0)* — only
  spawn the parallel amplitude path if at least this much RAM is
  free.  Keeps the function from OOMing on memory-tight machines.
- **`newton_amp_mask_rel`** *(float, default 1e-4)* — relative
  intensity threshold for the Newton-inversion mask.  Pixels with
  `|E|² < newton_amp_mask_rel × max(|E|²)` are excluded from the
  ray-traced phase update; they keep the analytic baseline phase.
  Default 1e-4 (-40 dB) discards near-zero pixels where Newton
  would over-fit noise.  Lower for sharper aperture-edge OPDs;
  higher to be more conservative.
- **`newton_mask_dilate_coarse_px`** *(int, default 2)* — pixels
  to dilate the Newton mask by on the coarse grid before
  upsampling to the simulation grid.  Prevents the mask edge
  from clipping the Newton-fit polynomial inside the
  aperture-edge transition region.  Increase to 3-4 for very
  steep aperture rolls; leave at 2 for typical lenses.
- **`newton_max_iters`** *(int, optional)* — explicit cap on
  Newton iterations per pixel.  Default `None` uses the internal
  cap of 12 (matching `apply_real_lens_traced`'s OPD-extraction
  Newton; cf. Physics V §2 quotes 10 for the surface-intersect
  Newton, which is a different inner loop).  Lower to 6-8 for
  speed on well-converged systems; raise to 20-30 for severely
  aberrated geometries that need extra inner-loop steps.

### Limitations

- Assumes a roughly collimated input (rays launched parallel to z
  unless `tilt_aware_rays=True`).  For converging or highly tilted
  inputs, fall back to `apply_real_lens`.
- Replaces the wave's exit phase with the geometric OPL — correct
  by construction, but bypasses any wave-physics phase content
  that the ASM would have introduced (negligible for typical
  systems).
- Fresnel and absorption are **not** applied.  If you need them,
  combine with a separate `apply_real_lens(fresnel=True,
  absorption=True)` pass on a flat reference field and merge.

---

## `apply_real_lens_maslov`

```python
apply_real_lens_maslov(
    E_in, *, prescription, wavelength, dx,
    ray_field_samples=16, ray_pupil_samples=16,
    poly_order=4, n_v2=32, output_subsample=1,
    extract_linear_phase=True, chunk_v2=64,
    use_numexpr=None, integration_method='quadrature',
    stationary_newton_iter=12, stationary_newton_tol=1e-10,
    local_n_samples=8, local_window_sigma=3.0,
    collimated_input=False, normalize_output='power',
    verbose=False, progress=None,
)
```

Phase-space / Maslov-method propagator.  Traces a Chebyshev-node
grid of rays from the entrance plane to the exit plane, fits a
4-variable Chebyshev tensor-product polynomial to the back-map
`s1(s2, v2)` and the wavefront `OPD(s2, v2)`, then evaluates the
Maslov integral

> ⚠️ **Same diffractive-element silent-drop pitfall as `apply_real_lens`.**
> The polynomial fit is over geometric OPL — no grating phase or
> order-index information enters.  Don't pass a multi-element
> prescription containing a `Diffractive` element; split at the DOE
> and apply the wave-domain phase mask separately.  See
> [[Diffractive Optical Elements]].

```
E(s2) = ∫ E_in(s1(s2, v2)) * exp(2πi · OPD(s2, v2))
                            * |det(∂s1/∂v2)|  d²v2
```

at each output pixel.  Niche but indispensable when you propagate
**through a caustic** (e.g. a sharp focus inside the system) where
straight ray-OPD gives a multivalued or singular phase.

### Key parameters

- **`ray_field_samples`, `ray_pupil_samples`** *(int, default 16
  each)* — Chebyshev nodes along the entrance position and entrance
  direction axes.  Total rays = `field² * pupil² = 65 536` at the
  defaults.
- **`poly_order`** *(int, default 4)* — max total Chebyshev degree
  of the back-map / OPD fit.  4 = 70 coefficients (fast, accurate
  for refractive systems); 6 = 210 coefficients (captures strongly
  aberrated / diffractive systems).
- **`n_v2`** *(int, default 32)* — quadrature samples per axis in
  the v2 (direction-cosine) integral.  Validity bound: source
  waist ≥ entrance pupil diameter / `n_v2`.
- **`output_subsample`** *(int, default 1)* — evaluate the Maslov
  integral on every Nth pixel; bilinearly interpolate.  Use `4` or
  `8` for production at large N.
- **`extract_linear_phase`** *(bool, default True)* — pre-fit and
  drop the linear OPD component before the Chebyshev fit.  For
  refractive-only systems with strong off-axis tilt (off-axis field
  angles, decentered elements) this prevents the linear-ramp
  component from dominating the polynomial fit and improves
  residual accuracy.  For diffractive systems: the silent-drop
  caveat above means the *grating-order* phase is dropped entirely
  by this function; `extract_linear_phase` does *not* recover it.
  If you've manually labelled a single diffraction order and want
  its linear kick included in the post-Maslov fit, set this False
  and apply the order-specific linear phase outside the function.
- **`integration_method`** — `'quadrature'` (default) or
  `'stationary_phase'` (faster, less accurate near caustics).
- **`collimated_input`** *(bool, default False)* — assume zero
  input tilt globally (skips the local-tilt sampling step).
- **`normalize_output`** — `'power'` (default, energy-conserving),
  `'amplitude'`, or `'none'`.

This is a CPU-only prototype implementation; for very large grids
plan on `output_subsample = 4` or `8`.  GPU acceleration is on the
roadmap.

**References:** Kravtsov & Orlov, *Caustics, Catastrophes and Wave Fields*
(1999); Forbes & Alonso, *JOSA A* 15, 1341 (1998).

---

## `apply_cylindrical_lens`

```python
apply_cylindrical_lens(E_in, f, wavelength, dx, dy=None,
                       axis='x', xc=0, yc=0)
```

Cylindrical thin-lens phase that focuses in **one axis only** —
produces a line focus orthogonal to `axis`.

- **`axis`** — `'x'` applies `phi = -k/(2f) * (x - xc)²`
  (focuses in x), `'y'` is the transpose.

---

## `apply_grin_lens`

```python
apply_grin_lens(E_in, n0, g, d, wavelength, dx, dy=None,
                xc=0, yc=0)
```

Gradient-index (GRIN) rod with parabolic profile
`n(r) = n0 * (1 - g²/2 * r²)` — thin approximation.

- **`n0`** *(float)* — on-axis index.
- **`g`** *(float, 1/m)* — gradient constant.  Pitch `P = 2π / g`.
- **`d`** *(float, m)* — rod length.

Quarter-pitch (`g*d = π/2`) collimates a point source at the front
face; half-pitch (`g*d = π`) reimages 1:1 inverted.  Effective
focal length `f = 1 / (n0 * g² * d)` in the thin limit; exact
result `f = 1 / (n0 * g * sin(g*d))`.

---

## `apply_axicon`

```python
apply_axicon(E_in, alpha, n_axicon, wavelength, dx, dy=None,
             xc=0, yc=0)
```

Conical lens that imparts a phase **linear in radius**:
`phi(r) = -k * (n - 1) * alpha * r`.  Generates a Bessel-like
non-diffracting beam over a region of length `z_max ~ w0 / ((n-1)*alpha)`.

- **`alpha`** *(float, rad)* — physical half-angle of the cone.
  Typical 0.5°-5° (~0.009-0.087 rad).
- **`n_axicon`** *(float or str)* — refractive index, or a glass
  name (resolved via `get_glass_index`).

---

## `surface_sag_general`

```python
surface_sag_general(h_sq, R, conic=0.0, aspheric_coeffs=None)
```

Compute a single surface's signed sag at squared radial distance
`h_sq = x² + y²`.  The building block used by `apply_real_lens`,
`apply_aspheric_lens`, and the mirror module.

- **`R`** — radius of curvature [m]; `np.inf` for flat.
- **`conic`** — conic constant.
- **`aspheric_coeffs`** — `{4: A4, 6: A6, ...}` even polynomial
  coefficients.

Array-API polymorphic — accepts NumPy or CuPy `h_sq`, returns
the same type.  Uses an internal Numba kernel for the aspheric
sum when available.

## `surface_sag_biconic`

```python
surface_sag_biconic(X, Y, R_x, R_y=None, conic_x=0.0, conic_y=None,
                    aspheric_coeffs=None, aspheric_coeffs_y=None)
```

Generalises `surface_sag_general` to surfaces with different
curvatures along x and y.  Covers:

- **Biconic** (Zemax "Biconic"): independent `R_x`, `R_y`,
  `K_x`, `K_y`.
- **Cylindrical**: pass `R_y=inf` (focuses in x only) or
  `R_x=inf` (focuses in y only).
- **Toroidal** (approx., Zemax "Toroidal"): `R_x` = rotation-axis
  radius, `R_y` = cross-section radius.
- **Rotationally symmetric**: omit `R_y` to fall back to
  `surface_sag_general` with `h² = x² + y²`.

Aspheric coefficients may be given per-axis for fully general
freeform surfaces.

---

## `check_grid_vs_apertures`

```python
check_grid_vs_apertures(prescription, N, dx, *, safety_factor=1.0) -> list[tuple]
```

Pre-flight check that returns every prescription surface whose
`semi_diameter` exceeds `safety_factor * N * dx / 2` — i.e. whose
clear aperture extends beyond the simulation grid's half-extent.

Each tuple is `(label, semi_aperture_m, grid_semi_m, gap_m)`.  An
empty list means the grid is wide enough.

`apply_real_lens`, `apply_real_lens_traced`, and
`apply_real_lens_maslov` all run this check at entry and emit a
`UserWarning` if any surface fails it.  The warning fires once per
call site (Python's default warning filter dedups by source line),
so multi-element systems do not get spammed.

### Why this exists

If a surface's `semi_diameter` is larger than `N*dx/2`, the wave
leg silently truncates the field at the grid edge during ASM
propagation, dropping any energy the real hardware would have
transmitted.  Downstream this looks like a small uniform inward
centroid bias and missing power, indistinguishable from real
aberration unless you go looking for it.

### Use as an explicit pre-flight

```python
issues = op.check_grid_vs_apertures(prescription, N=8192, dx=1e-6,
                                     safety_factor=0.95)
if issues:
    for label, sd, gs, gap in issues:
        print(f"  {label}: semi={sd*1e3:.2f}mm exceeds 95%*grid_semi="
              f"{0.95*gs*1e3:.2f}mm by {gap*1e3:+.2f}mm")
```

`safety_factor` defaults to 1.0 (flag only outright over-spills).
Pass 0.95 to flag surfaces that come within 5% of the grid edge —
recommended for clean Gaussian-wing containment.

---

## JAX-traceable variants

The two main lens-application primitives have JAX twins that
support `jax.grad` and `jax.jit` for design-optimisation /
autodiff workflows:

### `apply_real_lens_traced_jax`

```python
apply_real_lens_traced_jax(E_in, prescription, wavelength, dx,
                            **kwargs) -> jax.Array
```

Functional / immutable JAX version of `apply_real_lens_traced`.
Same API; takes JAX arrays in / returns JAX arrays.  Used by the
gradient-based design-optimisation loops in
[[Function Reference Optimization]].  Validated against the
NumPy version to < 10 nm RMS OPD on a moderate singlet (see
`validation/test_lenses.py`).

### `apply_real_lens_maslov_jax`

```python
apply_real_lens_maslov_jax(E_in, prescription, wavelength, dx,
                            **kwargs) -> jax.Array
```

JAX version of `apply_real_lens_maslov`.  Agrees with
`apply_real_lens_traced_jax` to within `1e-12` away from caustics.

Both functions require `jax` installed (`pip install jax[cpu]`
or `jax[cuda]`).  They live alongside the NumPy versions and
default behaviour is unchanged for NumPy users.

---

## Utilities

### `recommend_grid_for_prescription`

```python
recommend_grid_for_prescription(
    prescription, wavelength,
    target_fwhm_px=16, max_resolution_um=0.1,
    sidelobe_level_db=-40,
) -> (int, float)
```

Suggest a `(N, dx)` pair that's safe for a given prescription
and wavelength.  Balances Airy-disk resolution (so the focal
spot is well-sampled) against aperture cover and aliasing.

| Param | Default | Description |
|---|---|---|
| `target_fwhm_px` | 16 | desired Airy-disk FWHM in pixels |
| `max_resolution_um` | 0.1 | coarsest acceptable pixel pitch (μm) |
| `sidelobe_level_db` | −40 | band-limit floor (dB) |

```python
N, dx = la.recommend_grid_for_prescription(
    my_singlet, wavelength=587.56e-9)
print(f'Grid: {N}x{N},  dx = {dx*1e6:.2f} um')
```

### `close_worker_pool`

```python
close_worker_pool() -> None
```

Close the ray-trace worker pool spawned by
`apply_real_lens_traced` / `apply_real_lens_maslov` when they
parallelise per-pixel traces across CPU cores.  Optional cleanup
at the end of a long-running batch loop; not normally required
since the pool is also released on interpreter shutdown.

---

## See also

- [[Function Reference]] — index of every public function across
  modules.
- [[Function Reference Raytrace]] — `trace_jax`, `JaxRayState` for
  JAX-traceable ray-trace primitives.
- [[Function Reference Backend]] — `array_namespace`,
  `to_backend`, FFT / RNG dispatch.
- [[Theory and Conventions]] — the math behind `apply_real_lens`'s
  per-surface OPD and in-glass ASM.
- The `validation/test_lenses.py` and
  `validation/real_lens_opd/` files in the repo are working
  examples for every option above.
