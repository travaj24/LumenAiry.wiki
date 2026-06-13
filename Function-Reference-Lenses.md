# Function Reference — Lenses

The `lumenairy.elements.lenses` module is the heart of the library:
every function takes a complex 2-D field and returns a modified field
of the same shape, advancing the wave through some kind of refractive
element.  Every function on this page is also re-exported at the top
level, so `lumenairy.apply_real_lens` and
`lumenairy.elements.lenses.apply_real_lens` are the same object.  (The
pre-reorg path `lumenairy.lenses` no longer exists.)  This page
documents every public function with full parameter detail.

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
| Pre-flight: get a recommended `(N, dx)` for a prescription | [`recommend_grid_for_prescription`](#recommend_grid_for_prescription) |
| A cylindrical focus | [`apply_cylindrical_lens`](#apply_cylindrical_lens) |
| A GRIN rod | [`apply_grin_lens`](#apply_grin_lens) |
| An axicon (Bessel-beam generator) | [`apply_axicon`](#apply_axicon) |
| Just the geometric sag of a surface | [`surface_sag_general`](#surface_sag_general), [`surface_sag_biconic`](#surface_sag_biconic) |

---

## `apply_thin_lens`

```python
apply_thin_lens(E_in, *, f, wavelength, dx, dy=None, xc=0, yc=0,
                use_gpu=False, lens_model='paraxial')
```

> **Keyword-only since v4.7.** Every argument past `E_in` is
> keyword-only (note the bare `*`).  A positional call like
> `apply_thin_lens(E, 0.1, 1.31e-6, 1e-6)` now raises `TypeError`;
> pass `f=`, `wavelength=`, and `dx=` by keyword.  This was a
> deliberate guard — `wavelength` and `dx` are both ~`1e-6`, so a
> positional swap used to silently produce a wrong but plausible
> field.

Apply a single phase screen representing a thin lens — no
glass, no thickness, no surface sag.  Fast and ideal for
schoolbook configurations and sanity checks; reach for
`apply_real_lens` once you care about real-world tolerances.

**Physical picture.** A real lens focuses light because glass slows
the wave down, and the glass is thickest at the centre.  A flat
wavefront entering the lens has its centre held back the most and
its edges held back the least, so the wavefront emerges curved into
a converging sphere.  A *thin* lens collapses that idea to its
essence: zero physical thickness, just a position-dependent time
delay stamped onto the wave as a pure phase multiply
`E_out = E_in · exp(iφ(x, y))`.  All four `lens_model` choices are
different ways to write that delay — they agree near the axis and
diverge at the rim.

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
  - `'paraxial'` — quadratic $\phi = -\tfrac{k}{2f}\, r^2$.  Valid for
    $r/f < {\sim}0.1$ (half-angle $< {\sim}6°$).  The textbook lens:
    reach for it on slow optics (f-number $\gg 1$) and on-axis sanity
    checks.
  - `'nonparaxial'` — exact spherical wavefront
    $\phi = k\,(f - \sqrt{f^2 + r^2})$.  Accurate to $r/f \sim 0.5$
    ($\sim 30°$).  Use it for fast lenses where the cone half-angle
    exceeds $\sim 6°$, so the quadratic underestimates the edge delay
    and would smear the focus.
  - `'aplanatic'` — satisfies the Abbe sine condition
    ($\sin\theta = r/f$), giving
    $\phi = -k f\,(1 - \sqrt{1 - r^2/f^2})$ for $r < |f|$.  Eliminates
    coma; reach for it when you image a *finite field* (not just the
    axis) and want off-axis points to stay sharp.
  - `'local_only'` — pure local focus around `(xc, yc)` with the
    lateral-tilt component cancelled.  For micro-lens arrays, where
    each lenslet must focus its sub-beam straight down rather than
    steering it sideways the way a decentered ordinary lens would.

**Returns** — `E_out`, complex ndarray of the same shape as `E_in`.

---

## `apply_spherical_lens`

```python
apply_spherical_lens(E_in, *, R1, R2, d, n_lens, wavelength, dx,
                     dy=None, aperture_diameter=None,
                     xc=0, yc=0, use_gpu=False)
```

> **Keyword-only since v4.7** — the bare `*` after `E_in` means every
> parameter (including `R1`, `R2`, `d`, `n_lens`, `wavelength`, `dx`)
> must be passed by keyword.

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

OPD relative to the centre is
$\Delta\phi = -k\,(n - 1)\,(\mathrm{sag}_1 - \mathrm{sag}_2)$, which
reduces to $-\tfrac{k}{2f}\, h^2$ in the paraxial limit with
$\tfrac{1}{f} = (n-1)\left(\tfrac{1}{R_1} - \tfrac{1}{R_2}\right)$
(lensmaker's equation).  Because the full signed sag is used (not its
quadratic approximation), the phase carries the lens's *real*
spherical aberration and every higher monochromatic order for free —
that is the whole reason to use this over `apply_thin_lens`.

---

## `apply_aspheric_lens`

```python
apply_aspheric_lens(E_in, *, R1, R2, d, n_lens, wavelength, dx,
                    dy=None, k1=0, k2=0, A1=None, A2=None,
                    aperture_diameter=None, xc=0, yc=0,
                    use_gpu=False)
```

> **Keyword-only since v4.7** — pass `R1`, `R2`, `d`, `n_lens`,
> `wavelength`, `dx` (and the rest) by keyword.

Thick singlet with conic + even-polynomial aspheric surfaces.
Each surface follows the standard sag equation

$$\mathrm{sag}(h) = \frac{h^2}{R\left(1 + \sqrt{1 - (1+k)\,h^2/R^2}\right)} + A_4 h^4 + A_6 h^6 + A_8 h^8 + A_{10} h^{10}$$

**Aspheric-specific parameters**

- **`k1`, `k2`** *(float)* — conic constants for surfaces 1 and 2.
  `0` = sphere, `-1` = paraboloid, `< -1` = hyperboloid,
  `-1 < k < 0` = prolate ellipse, `> 0` = oblate ellipse.
- **`A1`, `A2`** *(dict or None)* — even polynomial coefficients,
  keyed by power.  `{4: 1.2e-7, 6: -3.4e-12}` adds
  $1.2\times10^{-7}\,h^4 - 3.4\times10^{-12}\,h^6$ to that surface's
  sag.

**Tip:** a plano-convex lens with the **curved side facing the
collimated input** and $k_1 = -n_\mathrm{lens}^2$ on the curved
surface satisfies the Cartesian-oval condition (air-to-glass
refraction with conic $K = -(n_2/n_1)^2$ is stigmatic for an object at
infinity).  This makes the *front surface* stigmatic; a small
residual third-order spherical from the flat back surface
remains but is much smaller than for a spherical-only lens.  For
the flat-side-first orientation the equivalent condition is
$k_\mathrm{back} = -1/n_\mathrm{lens}^2$ on the curved back surface.
At $n_\mathrm{lens} = 1.5$, $K = -2.25$ for the front-curved layout.

With `k1=k2=0` and `A1=A2=None` this reduces to
`apply_spherical_lens`.

---

## `apply_real_lens`

```python
apply_real_lens(E_in, *, prescription, wavelength, dx, dy=None,
                bandlimit=True, fresnel=False, slant_correction=False,
                absorption=False, seidel_correction=False,
                seidel_poly_order=6, progress=None, use_gpu=False,
                wave_propagator=None, surface_frame=False)
```

> **`wave_propagator=None`** resolves to the library-wide default via
> `get_default_wave_propagator()` (still `'asm'` out of the box); pass
> an explicit string to override.  The `surface_frame` flag (v5.2+) is
> documented under *Field-frame vs surface-frame decenter / tilt*
> below.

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

> ⚠️ **Mirror surfaces now RAISE (not silently dropped).**  Since
> v4.13.0+, if the prescription contains a mirror — a surface with
> `glass_after='MIRROR'` or `is_mirror=True`, or a mirror entry in the
> `elements` list — `apply_real_lens` raises a `ValueError` instead of
> quietly treating it as a refractor (which would give the wrong sign
> and propagate along the unfolded-equivalent axis).  Walk folded
> designs segment-by-segment with
> `lumenairy.io.split_prescription_at_mirrors`, alternating
> `apply_real_lens` (each segment) with `apply_mirror` (each fold).
> Diffractive elements, by contrast, are *not* guarded — they are
> still silently dropped per the callout above.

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

The builders `make_singlet`, `make_doublet`, `make_biconic`, and
`thorlabs_lens` all return dicts in this format.  They live in
`lumenairy.io.prescriptions_builders` and are re-exported at the top
level (e.g. `lumenairy.make_singlet`).  The file loaders —
`load_zemax_zmx`, `load_codev_seq`, `load_quadoa_qos`, and
`load_zemax_prescription_data_txt` — live in `lumenairy.io` (also
re-exported top-level).  There is no `lumenairy.prescriptions` module.
See [[Function Reference Prescriptions]] for the full catalogue and
the prescription-dict schema.

### Optional realism toggles

The default model already captures surface sag, in-glass diffraction,
and finite thicknesses.  Each toggle below adds one more slice of
physical realism — here is *what it buys you and what it costs*, so
you only pay for what your analysis actually needs.

- **`fresnel=True`** — apply s/p-averaged Fresnel transmission at
  each surface using local angle of incidence.  Captures
  wavelength/index-dependent throughput (~4% loss per uncoated
  air-glass interface) and naturally handles complex refractive
  indices.  *Buys you:* the ~4% you actually lose at every uncoated
  glass-air interface — turn it on for throughput / radiometry / power
  budgets.  *Costs you:* nothing in accuracy of wavefront *shape*, so
  leave it off when you only care about phase / aberration.
- **`slant_correction=True`** — replace the paraxial OPD
  $(n_2 - n_1)\,\mathrm{sag}$ with the generalised
  $n_2\,\mathrm{sag}/\cos\theta_t - n_1\,\mathrm{sag}/\cos\theta_i$
  (a more honest path length through tilted glass at steep angles).
  Off by default because the in-glass ASM already encodes most
  obliquity physics, so this is a niche tweak — not a free win.  Turn
  it on for fast or off-axis systems (asymmetric meniscus, very steep
  asphere) where the empirical RMS measurably improves.
- **`absorption=True`** — apply bulk attenuation
  $\exp(-2\pi \kappa\, d / \lambda)$ between surfaces using the
  imaginary part $\kappa$ of the in-medium index from
  `get_glass_index_complex`.  *Buys you:* the dimming through lossy
  glass; *costs you:* nothing if the glass is transparent
  ($\kappa \approx 0$).
- **`seidel_correction=True`** — fit a 1-D ray-traced OPL fan to
  a radial polynomial and apply it as a corrective phase screen
  at the exit pupil.  This is a cheap patch for the residual
  spherical aberration the thin-element model misses on multi-curved
  systems: ~3-5x improvement on cemented doublets at near-zero cost.
  It can inject ~100 nm fit artefacts on already-good singlets, so it
  is *gated* by an internal 50 nm RMS threshold and skips itself when
  the thin-element model is already good enough.  Recommended for
  `AC254*`-style achromats; leave off for plano-convex singlets.  When
  you need uniformly high accuracy without the gating, reach for
  `apply_real_lens_traced` (per-pixel ray trace) or, near a focus,
  `apply_real_lens_maslov` instead.
- **`seidel_poly_order`** *(int, default 6)* — highest even power
  in the radial fit.  4 = classical Seidel; 6/8 add 6th and 8th
  order spherical; higher rarely helps (1-D sampling is the
  limit, not the basis).
- **`wave_propagator`** *(str or None, default `None`)* — selects the
  propagator used between successive surfaces.  `None` resolves to the
  library-wide default (`'asm'` unless changed via
  `set_default_wave_propagator`).  Valid explicit values:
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
- **`tilt`** *(`(tx, ty)`, rad)* — surface tilt.  In the default
  *field-frame* branch (`surface_frame=False`) this is a 2-tuple that
  adds a linear sag ramp `tx*x + ty*y` (the small-angle, alignment-
  tolerance form).  When `surface_frame=True`, `tilt` is read as the
  3-tuple `(theta_x, theta_y, theta_z)` of right-hand rotations about
  the $+x$, $+y$, $+z$ axes (see *CONVENTIONS.md*) and is applied as a
  true rigid-body rotation of the surface rather than a linear ramp.
- **`form_error`** *(2-D ndarray, m)* — measured or synthetic
  figure-error map added directly to the analytic surface sag (e.g.
  interferometric data or a Zernike-fit residual); must match the
  simulation grid shape.

### Field-frame vs surface-frame decenter / tilt (v5.2+)

A decentered or tilted surface can mean two physically different
things, and `surface_frame` picks between them:

- **`surface_frame=False`** *(default)* — the **field frame**.  The
  field's `(x, y)` grid is shifted by `decenter`, the axisymmetric sag
  is re-evaluated at the shifted radius, and `tilt` adds the linear
  ramp `tx*x + ty*y`.  This is the textbook small-tilt / small-
  decenter physics used for alignment-tolerance budgets, and is
  preserved bit-for-bit from the v3.x–v5.1 contract.
- **`surface_frame=True`** *(v5.2+)* — the **surface frame**.  Each
  surface's sag is evaluated in its own rigid-body-rotated local frame
  (Optiland / Zemax style): the field grid is mapped through the
  inverse transform — translate by `-decenter`, then apply the inverse
  rotation $R^{\mathsf{T}} = R_y(-t_y)\,R_x(-t_x)$ using the **full**
  rotation matrix (no small-angle linearisation) — and the sag is read
  at the resulting $(x_s, y_s)$.  The phase contribution is the same
  $-k_0\,(n_2 - n_1)\,\mathrm{sag}$; only *where* the sag is sampled
  changes.

Reach for `surface_frame=True` when the surface's curvature must
genuinely *rotate* with the element — off-axis aspheres, decentered
parabolas — not merely pick up a linear ramp.  Use the default
field-frame branch for the small-perturbation alignment regime.

### Freeform surfaces

`apply_real_lens` computes Forbes **Q-bfs** and **Q-con** freeform
departures inline (via `surface_sag_freeform`) and folds them into the
per-surface OPD, so a surface with `freeform_type='q_bfs'` or
`'q_con'` is handled correctly in this wave-optics path.  Any other
`freeform_type` value — `'xy_polynomial'`, `'zernike'`,
`'chebyshev'` — emits a `RuntimeWarning` and the freeform departure is
**dropped** from the phase (only the base conic + aspheric sag is
used).  For those surfaces, switch to `apply_real_lens_traced` (or
`apply_real_lens_maslov`), whose per-pixel ray trace honours every
`freeform_type`.  (Q-bfs / Q-con combined with a biconic `radius_y`
is also an unsupported edge case and warns.)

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
                       dy=None, bandlimit=True, ray_subsample=8,
                       n_workers=None, progress=None,
                       min_coarse_samples_per_aperture=32,
                       on_undersample='error',
                       preserve_input_phase=True,
                       tilt_aware_rays=False,
                       parallel_amp=True,
                       parallel_amp_min_free_gb=48.0,
                       newton_amp_mask_rel=1e-4,
                       newton_mask_dilate_coarse_px=2,
                       newton_max_iters=None,
                       inversion_method='newton',
                       fast_analytic_phase=False,
                       newton_fit='polynomial',
                       newton_poly_order=6,
                       use_gpu=False, amp_use_gpu=False,
                       wave_propagator=None)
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

$$dx \le \frac{\lambda\, f}{\text{aperture}}$$

where $f$ is the back focal length and `aperture` is the pupil
diameter.  Physically this just says the pixel pitch must resolve the
Airy fringe spacing at the focus — sample finer than the focal
ring-to-ring distance, or the phase-unwrap at the rim aliases.  Coarser sampling makes `np.unwrap` lose cycles at the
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

$$E(s_2) = \int E_\mathrm{in}\big(s_1(s_2, v_2)\big)\, e^{2\pi i\, \mathrm{OPD}(s_2, v_2)}\, \left|\det\frac{\partial s_1}{\partial v_2}\right| \, d^2 v_2$$

at each output pixel.  Niche but indispensable when you propagate
**through a caustic** (e.g. a sharp focus inside the system) where
straight ray-OPD gives a multivalued or singular phase.

**Why a phase-space method is needed at a caustic.**  At a sharp
focus many rays pile onto the *same* point, so "the OPD at this pixel"
is no longer single-valued — the ordinary ray-traced phase folds over
itself or blows up, and the focal region looks wrong.  The Maslov
method sidesteps this by integrating over launch *directions* in phase
space (position **and** angle, the variables $s$ and $v$ above) rather
than committing to one ray per pixel, so the result stays finite and
correct straight through the fold.  The analogy: instead of tracking a
single car and losing it when traffic merges, you integrate over a
whole lane of traffic as the cars come together — the flow is
well-defined even where individual trajectories cross.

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
apply_cylindrical_lens(E_in, *, f, wavelength, dx, dy=None,
                       axis='x', xc=0, yc=0, use_gpu=False)
```

> **Keyword-only since v4.7**, and **`use_gpu=False` added in
> v4.13.2** so the module's "all functions accept `use_gpu`" claim now
> holds.

Cylindrical thin-lens phase that focuses in **one axis only** —
produces a line focus orthogonal to `axis`.  Think of a glass rod
lying on the bench: it bends light that hits it across its width but
does nothing along its length, squeezing a round beam into a line.

- **`axis`** — `'x'` applies $\phi = -\tfrac{k}{2f}\,(x - x_c)^2$
  (focuses in x), `'y'` is the transpose.

---

## `apply_grin_lens`

```python
apply_grin_lens(E_in, *, n0, g, d, wavelength, dx, dy=None,
                xc=0, yc=0, use_gpu=False)
```

> **Keyword-only since v4.7**, and **`use_gpu=False` added in
> v4.13.2**.

Gradient-index (GRIN) rod with parabolic profile
$n(r) = n_0\,(1 - \tfrac{g^2}{2}\, r^2)$ — thin approximation.  Unlike
an ordinary lens, a GRIN rod is flat-faced: it focuses not by its
shape but because its glass is *denser on the axis than at the edge*,
so on-axis light is slowed more and the wavefront curves inward as it
travels down the rod — exactly the graded-density trick a mirage uses
to bend light through air.

- **`n0`** *(float)* — on-axis index.
- **`g`** *(float, 1/m)* — gradient constant.  Pitch $P = 2\pi / g$.
- **`d`** *(float, m)* — rod length.

Quarter-pitch ($gd = \pi/2$) collimates a point source at the front
face; half-pitch ($gd = \pi$) reimages 1:1 inverted.  Effective
focal length $f = 1/(n_0 g^2 d)$ in the thin limit; exact result
$f = 1/(n_0 g \sin(gd))$.

---

## `apply_axicon`

```python
apply_axicon(E_in, alpha, n_axicon, wavelength, dx, dy=None,
             xc=0, yc=0, use_gpu=False)
```

> **Stays positional** — `apply_axicon` is the one lens function
> *without* the keyword-only `*`, so `alpha`, `n_axicon`, `wavelength`,
> `dx` may be passed positionally.  It gained **`use_gpu=False`** in
> v4.13.2.

Conical lens that imparts a phase **linear in radius**:
$\phi(r) = -k\,(n - 1)\,\alpha\, r$.  Generates a Bessel-like
non-diffracting beam over a region of length
$z_\mathrm{max} \sim w_0 / ((n-1)\alpha)$.  Because every annulus of
the cone deflects light inward by the same fixed angle, rays from all
radii cross the axis along an extended *line* of foci instead of a
single point — that overlap is what builds the long, thin,
self-healing Bessel core.

- **`alpha`** *(float, rad)* — physical half-angle of the cone.
  Typical 0.5°-5° (~0.009-0.087 rad).
- **`n_axicon`** *(float or str)* — refractive index, or a glass
  name (resolved via `get_glass_index`).
- **`use_gpu`** *(bool)* — dispatch to CuPy if available (v4.13.2+).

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

> ⚠️ **Points outside the conic domain return `NaN` (since v4.10).**
> Where $(1+k)\,h^2/R^2 \ge 0.9999$ the conic surface is geometrically
> undefined (the sphere/conic has no real sag there), so the function
> returns `NaN` rather than a misleading flat-ring 0-sag value.  You
> must mask those pixels with an aperture before using the sag — an
> unmasked `NaN` will propagate through `exp(iφ)` and poison the whole
> field.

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

**The failure signature to recognise.**  In practice an over-spilled
aperture shows up as *slightly low total transmitted power* plus a
focal spot whose *centroid creeps inward by a fixed amount that does
not change with defocus*.  Because the offset is constant rather than
defocus-dependent, it is easy to misread as genuine coma or
astigmatism — right up until you run this check and discover the grid,
not the lens, was clipping the beam.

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

## `recommend_grid_for_prescription`

```python
recommend_grid_for_prescription(
    prescription, wavelength, *,
    source_waist=None, doe_orders_max=None, doe_period=None,
    doe_to_destination_distance=None, margin_ratio=1.05,
    samples_per_wavelength=4.0, samples_per_source_waist=6.0,
    round_n_to_power_of_two=True,
) -> dict
```

The pre-flight companion to `check_grid_vs_apertures`: where that
function *checks* a chosen grid, this one *recommends* one.  It answers
the two coupled sizing questions before a long ASM run — **how wide**
must the grid be, and **how fine** the pixel pitch — and returns a
**dict** of the result (not a `(N, dx)` tuple).

**How wide.**  The grid half-extent must contain the largest
`semi_diameter` in the prescription, optionally extended for DOE
diffraction-order spread: a corner order $m$ leaves the DOE at angle
$\theta = m\lambda/\Lambda$ and lands $m\lambda z/\Lambda$ off-axis at
the destination plane, so it must still fit inside $N\,dx/2$.

**How fine.**  The pixel pitch is bounded above by the wavelength's
effective Nyquist ($\lambda /$ `samples_per_wavelength`) and, if you
supply a `source_waist`, by the source-resolution bound
(`source_waist /` `samples_per_source_waist`).  The binding (smallest)
constraint sets `dx`.

Together these pin `N` (rounded up to a power of two for FFT
efficiency by default) and `dx` so that
$N\,dx/2 \ge$ `margin_ratio` $\times$ required-extent.

**Parameters**

- **`source_waist`** *(float, optional)* — source $1/e$ Gaussian waist
  [m]; adds the source-resolution bound on `dx`.
- **`doe_orders_max`** *(`(mx, my)`, optional)* — highest order index
  per axis to retain (e.g. `(5.5, 5.5)` for a 12×12 splitter's
  diagonal corner).  **All-or-none** with the next two.
- **`doe_period`** *(float or `(x, y)`, optional)* — grating period [m].
- **`doe_to_destination_distance`** *(float, optional)* — free-space
  distance [m] from the DOE plane to the destination being sized for.
- **`margin_ratio`** *(float, default 1.05)* — safety margin on the
  required grid semi (must be ≥ 1.0).
- **`samples_per_wavelength`** *(float, default 4.0)* — Nyquist is 2.0;
  4.0 leaves headroom for the ASM phase ramp.
- **`samples_per_source_waist`** *(float, default 6.0)* — minimum
  samples across one source waist.
- **`round_n_to_power_of_two`** *(bool, default True)* — round `N` up
  to the nearest power of two for fast FFTs.

**Returns** — a `dict` with keys `N`, `dx`, `grid_semi_m`,
`required_extent_m`, `limiting_aperture_m`, `limiting_aperture_label`,
`doe_extra_extent_m`, `dx_constraints`, `dx_limiting_constraint`,
`samples_per_wavelength`, and `margin_ratio`.  Raises `ValueError` if
the prescription has no resolvable aperture, or if the `doe_*` group is
only partially supplied.

```python
rec = la.recommend_grid_for_prescription(
    my_singlet, wavelength=587.56e-9, source_waist=4e-3)
N, dx = rec['N'], rec['dx']
print(f"Grid: {N}x{N},  dx = {dx*1e6:.2f} um "
      f"(limited by {rec['dx_limiting_constraint']})")
```

---

## JAX-traceable variants

The two main lens-application primitives have JAX twins that
support `jax.grad` and `jax.jit` for design-optimisation /
autodiff workflows:

### `apply_real_lens_traced_jax`

```python
apply_real_lens_traced_jax(E_in, *, prescription, wavelength, dx,
                           dy=None, ray_subsample=8, cheb_order=10,
                           newton_iters=12, amplitude='input',
                           bandlimit=True) -> jax.Array
```

Functional / immutable JAX version of `apply_real_lens_traced`: takes
JAX arrays in, returns JAX arrays, and is differentiable through
`E_in` under `jax.grad` / `jax.jit`.  Used by the gradient-based
design-optimisation loops in [[Function Reference Optimization]].
Validated against the NumPy version to < 10 nm RMS OPD on a moderate
singlet (see `validation/test_lenses.py`).

> **Not the same API as the NumPy `apply_real_lens_traced`.**  The JAX
> twin is keyword-only and takes a *small fixed* set of knobs
> (`ray_subsample`, `cheb_order`, `newton_iters`, `amplitude`,
> `bandlimit`) — there is **no `**kwargs`** passthrough, and none of
> the NumPy version's `newton_*` / `parallel_amp` / `inversion_method`
> tuning knobs are exposed.  The amplitude is treated as a thin OPD
> phase screen on top of `E_in` (like `apply_thin_lens`), not via a
> separate wave-optics amplitude propagation; for
> diffraction-amplitude-accurate forward simulation use the NumPy
> version.  `dy` is accepted for API symmetry but the traced JAX path
> currently requires `dy == dx`.

### `apply_real_lens_maslov_jax`

```python
apply_real_lens_maslov_jax(E_in, *, prescription, wavelength, dx,
                           dy=None, ray_subsample=8, cheb_order=10,
                           newton_iters=12, amplitude='input',
                           bandlimit=True) -> jax.Array
```

Differentiable Maslov-method real-lens propagator — the same fixed
parameter set as `apply_real_lens_traced_jax` (keyword-only, no
`**kwargs`), with a Maslov-index $-\pi/2$-per-fold correction added to
the geometric phase so it stays accurate into the caustic / focal
region.  This is the **differentiable caustic-safe path**: for
JAX-autodiff design loops that must propagate through an internal
focus, reach for this rather than the traced twin.  Agrees with
`apply_real_lens_traced_jax` to within `1e-12` away from caustics.

Both functions require `jax` installed (`pip install jax[cpu]`
or `jax[cuda]`).  They live alongside the NumPy versions and
default behaviour is unchanged for NumPy users.

---

## Utilities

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
- [[Function Reference Prescriptions]] — `make_singlet`,
  `make_doublet`, `thorlabs_lens`, the `load_*` loaders, and the full
  prescription-dict schema consumed by `apply_real_lens`.
- [[Function Reference Optimization]] — gradient-based design loops
  built on `apply_real_lens_traced_jax` / `apply_real_lens_maslov_jax`.
- [[Function Reference Raytrace]] — `trace_jax`, `JaxRayState` for
  JAX-traceable ray-trace primitives; `validate_prescription` and the
  geometric OPD fan behind `seidel_correction`.
- [[Function Reference Backend]] — `array_namespace`,
  `to_backend`, FFT / RNG dispatch.
- [[Theory and Conventions]] — the math behind `apply_real_lens`'s
  per-surface OPD and in-glass ASM.
- The `validation/test_lenses.py` and
  `validation/real_lens_opd/` files in the repo are working
  examples for every option above.
