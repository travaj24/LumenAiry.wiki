# What's New in 3.8.2

Adds two optional convention controls to
[`eval_image_plane_wfe`](Function-Reference-Analysis#eval_image_plane_wfe)
so the function can be aligned exactly with Zemax /
rayoptics / Optiland defaults during cross-library validation,
and can also report "best-focus" wavefront error -- the focus
a real lab tech finds by maximising spot intensity, which is
what published Strehl ratios implicitly assume.

> **The GUI is in beta.**  See
> [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29).

## Why this release

3.8.0's `eval_image_plane_wfe` reported WFE at the
**paraxial chief focus** with the reference sphere tangent at
the **last lens vertex**.  Both choices are mathematically
unambiguous but diverge from what every other peer library does
internally:

* Zemax `WavefrontMap` defaults to **paraxial chief focus** for
  the image plane but uses an **exit-pupil-tangent** reference
  sphere; users opt in to "Best Focus" via the analysis settings.
* rayoptics `eval_wavefront(opm, fld, wvl, foc=0)` uses paraxial
  focus + an exit-pupil-tangent sphere derived from
  `parax_data.fod.exp_dist`.
* Optiland's `OPD(strategy='chief_ray')` uses the same.

These differences explain almost all of the *raw* per-ray diff
that the cross-check repo
`OPDPy_Lumenairy_Crosscheck/xcheck_lens_variety.py` reports
between Lumenairy and the open-source peers (~5-10 % of OPD
RMS for normal singlets); after best-fit-defocus removal the
residual drops to < 1 %, but for users who want raw apples-to-
apples agreement up front, the new conventions in 3.8.2 let
Lumenairy match each peer library's internal sphere placement
exactly.

3.8.2 also exposes the **`'best_rms'`** focus -- the closed-form
shift that absorbs the defocus content of any aberrated lens.
That's the focus where Strehl ratio is highest, MTF is
sharpest, and a lab measurement would land if the user turned
the focus knob.  Reporting both `paraxial` and `best_rms`
distinguishes "how aberrated is the design at its nominal image
plane?" from "how aberrated is the design at its diffraction-
limited operating point?".

## image_plane parameter

```python
import lumenairy as la
WL = 587.56e-9
p = la.make_singlet(R1=51.68e-3, R2=float('inf'), d=4.1e-3,
                      glass='N-BK7', aperture=12e-3)
p['object_distance'] = 200e-3

# Default: paraxial focus -- matches Zemax / rayoptics / Optiland
wfe_par = la.eval_image_plane_wfe(p, WL, n_pupil=31)
print(f'paraxial:  PV={wfe_par.pv_waves:.4f}  RMS={wfe_par.rms_waves:.4f}')

# Best-RMS focus -- closed-form defocus subtraction
wfe_rms = la.eval_image_plane_wfe(p, WL, n_pupil=31,
                                    image_plane='best_rms')
print(f'best_rms:  PV={wfe_rms.pv_waves:.4f}  RMS={wfe_rms.rms_waves:.4f}')
print(f'shift = {(wfe_rms.img_d_m - wfe_rms.img_d_m_paraxial)*1e6:.1f} um')
```

For a plano-convex BK7 f=100 mm at 1:1 conjugates this gives:

```
paraxial:  PV=1.1637  RMS=0.5239
best_rms:  PV=0.3024  RMS=0.2025
shift = -1499.2 um
```

The image plane shifts ~1.5 mm closer to the lens, dropping RMS
~2.6×.  The `'best_pv'` option does the analogous minimisation
of peak-to-valley via `scipy.optimize.minimize_scalar` (with a
21-point coarse-scan fallback if scipy is unavailable).

### How `'best_rms'` works

Closed-form, no iteration:

1. Trace the same pupil grid as the paraxial pass (single trace).
2. Compute paraxial-focus WFE.
3. Fit `W ≈ c₀ + c₁·r²` to the per-ray OPD by least squares.
4. Convert `c₁` (waves) to a longitudinal image shift via

   $$\frac{1}{R'} = \frac{1}{R} + \frac{2 c_1 \lambda}{r_{\text{pupil}}^2}$$

   where `r_pupil` is the entrance-pupil semi-aperture.
5. Re-evaluate the ray-sphere intersection with the shifted
   radius `R'`.

The trace doesn't repeat; only the reference-sphere placement
changes.  Mathematically equivalent to subtracting the best-fit
defocus term from the paraxial-focus WFE -- but it returns the
WFE at the corresponding *image plane*, not just the
defocus-removed residual.  Strehl and MTF computed from this
WFE are therefore "what a real instrument at its best-focus
position would deliver."

## sphere_tangent parameter

```python
# Vertex-tangent sphere (default; same as 3.8.0/3.8.1)
wfe_v = la.eval_image_plane_wfe(p, WL, sphere_tangent='vertex')
print(f"R_sphere = {wfe_v.r_sphere_m*1e3:.3f} mm")  # 197.297 mm

# Exit-pupil-tangent sphere (Zemax / rayoptics / Optiland convention)
wfe_x = la.eval_image_plane_wfe(p, WL, sphere_tangent='exit_pupil')
print(f"R_sphere = {wfe_x.r_sphere_m*1e3:.3f} mm")  # 201.397 mm
```

Both produce essentially identical WFE numbers
(`PV diff < 1 mw` for this lens), because every chief-ray-
centred reference sphere passes through the chief with zero OPD
regardless of radius -- so the WFE is invariant to where on
the chief the sphere is tangent.  See
`OPDPy_Lumenairy_Crosscheck/CROSS_CHECK_METHODOLOGY.md` for the
geometric proof.

The reason to switch is consistency: when reporting `r_sphere_m`
in a paper or comparing against Zemax's "Reference Sphere Radius"
field, the exit-pupil convention is what the rest of the optical-
design community uses.

## New ImagePlaneWFE fields

`ImagePlaneWFE` gained four reporter fields so the conventions
used to produce the result are recoverable:

| Field | Description |
|---|---|
| `image_plane` | `'paraxial'` / `'best_rms'` / `'best_pv'` |
| `sphere_tangent` | `'vertex'` / `'exit_pupil'` |
| `r_sphere_m` | Signed reference-sphere radius actually used [m] |
| `img_d_m_paraxial` | Pre-shift paraxial image distance [m] |

Reading `(wfe.img_d_m - wfe.img_d_m_paraxial)` gives the
longitudinal best-focus shift directly in metres.

## Validation

`validation/analysis/test_image_plane_wfe.py` grew from 11 to
**18 checks**, adding:

* Default behaviour matches `image_plane='paraxial'` (back-compat).
* `best_rms` reduces RMS below paraxial for any aberrated lens.
* `best_pv` reduces PV below paraxial.
* `best_rms` records distinct `img_d_m` and `img_d_m_paraxial`.
* `sphere_tangent='exit_pupil'` rebases the sphere radius.
* `sphere_tangent` vertex vs exit_pupil produces WFEs that agree
  within FP noise (verifies the no-op claim).
* Invalid argument values raise `ValueError`.

All 18 pass, and the full 27-file validation suite is unchanged.

## Backwards compatibility

Fully back-compatible.  Default values of both new parameters
(`image_plane='paraxial'`, `sphere_tangent='vertex'`) reproduce
3.8.0 / 3.8.1 output bit-for-bit.  No changes to
`apply_real_lens_traced`, the `trace()` ray-trace primitive,
`first_order_data`, or `remove_low_order_aberrations`.  Saved
simulations from earlier releases are unaffected.

## Picking conventions for cross-library validation

When comparing Lumenairy against Zemax / rayoptics / Optiland on
the same lens, pass these on the Lumenairy side to match the
peer library exactly:

| Peer library | `image_plane` | `sphere_tangent` |
|---|---|---|
| Zemax `WavefrontMap` (default) | `'paraxial'` | `'exit_pupil'` |
| Zemax with "Best Focus" enabled | `'best_rms'` | `'exit_pupil'` |
| rayoptics `eval_wavefront(foc=0)` | `'paraxial'` | `'exit_pupil'` |
| Optiland `OPD(strategy='chief_ray')` | `'paraxial'` | `'exit_pupil'` |

If you don't pass these, the defaults (`'paraxial'`, `'vertex'`)
give the same numbers Lumenairy reported in 3.8.0 / 3.8.1, with
the small raw residual documented in
[`CROSS_CHECK_METHODOLOGY.md`](https://github.com/travaj24/OPDPy_Lumenairy_Crosscheck/blob/main/CROSS_CHECK_METHODOLOGY.md).
