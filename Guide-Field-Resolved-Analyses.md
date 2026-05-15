# Guide: Field-Resolved Analyses

In LumenAiry 4.4 eight classical lens-design analyses were lifted from the GUI's dock bodies to scriptable public API.  They live in `lumenairy.analysis.field` and are re-exported at the top level, so every one is callable as `la.<name>(...)`.  This guide walks you through them as a coherent set of recipes: distortion sweeps, footprint maps, spot diagrams, vignetting, real-ray field curvature, Petzval, and design sensitivity rankings.

Each analysis accepts either a **prescription dict** (the common case) or a **pre-built `Surface` list** (so the GUI docks can call the same public API while preserving their fold-aware geometry).  The image plane is appended automatically at the paraxial BFL unless you pass `image_distance=...` explicitly, or pass a surface list that already includes a tagged image plane.

---

## 1. What "field-resolved" means

The on-axis spot diagram of a singlet tells you about spherical aberration and on-axis defocus.  It tells you almost nothing about how the system will perform 5 degrees off-axis -- where coma, astigmatism, field curvature, distortion, and vignetting all kick in and the spot can degrade by 10x or more.

A **field-resolved analysis** evaluates the system at multiple field angles.  Per field angle, it traces a chief ray plus a fan or ring of marginal rays, and reports a quantity of interest:

* Distortion vs field (chief ray landing vs `f*tan(theta)` reference)
* Spot RMS / GEO radius vs field
* Vignetting fraction vs field (how many marginal rays survive)
* Sagittal / tangential focus shift vs field (real-ray field curvature)
* Petzval surface radius (paraxial reference for field curvature)
* Per-surface ray footprints vs field (clear-aperture compliance)
* Sensitivity of a merit function to each design variable

These are the bread-and-butter of lens design.  4.4 made them all available from a script so you can compose them with your own optimisation loops, batch sweeps, or comparison studies.  See [[Physics-VI-Aberrations-and-WFE]] for the underlying aberration theory.

---

## 2. `distortion_vs_field` and `distortion_grid`

Geometric distortion is the deviation of the actual chief-ray image height from the **rectilinear** reference $h_{\text{paraxial}} = f \tan\theta$.  Positive distortion = pincushion (image stretched outward), negative = barrel (image compressed inward), mixed = both signs across the sweep (typical of well-corrected wide-field lenses).

> **Wide-field / fisheye note.**  `distortion_vs_field` uses the
> rectilinear projection only.  Fisheye lenses are designed
> against a *different* reference (equidistant $h = f\theta$,
> equisolid $h = 2f \sin(\theta/2)$, stereographic $h = 2f \tan(\theta/2)$,
> orthographic $h = f \sin\theta$); their distortion against
> $f \tan\theta$ is dominated by the projection choice and isn't
> meaningful in isolation.  For fisheye work, compute the chief-ray
> heights directly and compare to the appropriate target projection.

```python
import numpy as np
import lumenairy as la

# Test target: plano-convex N-BK7 singlet, R1=50mm, t=3mm, D=10mm
presc = la.make_singlet(R1=50e-3, R2=np.inf, d=3e-3,
                          glass='N-BK7', aperture=10e-3)

d = la.distortion_vs_field(presc, wavelength=1.31e-6,
                            max_field_deg=5.0, n_points=21)

print(f'EFL = {d.efl * 1e3:.2f} mm, BFL = {d.bfl * 1e3:.2f} mm')
print(f'max |distortion| = {d.max_distortion_pct:.3f}%')
print(f'sign = {d.sign}')

# Per-point sweep
for theta, pct in zip(d.theta_deg, d.distortion_pct):
    print(f'  theta = {theta:5.2f} deg, distortion = {pct:+7.4f}%')
```

The returned `DistortionVsField` dataclass carries `theta_deg`, `h_chief` (actual chief-ray heights at the image plane), `h_paraxial` (the `f*tan(theta)` reference), `distortion_pct` (percent deviation), and the classification flag `sign` in `{'pincushion', 'barrel', 'mixed', 'unknown'}`.  The plano-convex singlet above comes out barrel-distorted; flipping the lens (`R1=inf, R2=-50mm`) gives pincushion.

**Interpretation:**

* **Pincushion** (positive distortion) -- image stretched radially outward.  *Heuristic:* common for objectives with the stop behind the lens; for symmetric / compound systems both signs can arise from element-by-element contributions, so use the heuristic for sanity-checking only.
* **Barrel** (negative distortion) -- image compressed radially inward.  *Heuristic:* common for objectives with the stop in front of the lens.
* **Mixed** -- the sign of the distortion curve changes across the field.  Well-corrected zoom lenses and photographic objectives are often designed this way to bring `max(|distortion|)` to a minimum.

For a 2-D distortion map (chief rays on an `n_grid x n_grid` mesh of field angles), use `la.distortion_grid`:

```python
g = la.distortion_grid(presc, wavelength=1.31e-6,
                        max_field_deg=5.0, n_grid=11)
# g['actual_x'], g['actual_y']:   chief-ray landings (n_grid, n_grid) [m]
# g['paraxial_x'], g['paraxial_y']: f*tan(theta) reference [m]
# g['theta_x_deg'], g['theta_y_deg']: axis angles [deg]
# g['efl'], g['bfl']: paraxial EFL/BFL [m]
```

Useful to plot as a deformed grid overlay (`paraxial` as faint grey, `actual` as solid black) -- the classic way to visualise distortion for a photographic lens.  NaN entries indicate field angles where the chief ray was vignetted.

---

## 3. `footprint_per_surface`

For every surface in the system, return the (x, y) coordinates of every alive ray at that surface (in the surface's local frame), grouped by field angle.  Used to verify vignetting compliance, identify clipping surfaces, or spot beams encroaching on a baffle.

```python
fp = la.footprint_per_surface(presc, wavelength=1.31e-6,
                               semi_aperture=5e-3,
                               fields_deg=(0.0, 2.5, 5.0),
                               num_rings=6, rays_per_ring=12)

# fp is a list of one dict per surface (lens surfaces + image plane)
for entry in fp:
    print(f"Surface {entry['surface_index']} ({entry['label']}, "
          f"semi-D = {entry['semi_diameter']*1e3:.2f} mm):")
    for f in entry['fields']:
        alive_x = f['x'][f['alive']]
        alive_y = f['y'][f['alive']]
        r_max = float(np.sqrt(alive_x**2 + alive_y**2).max()) if alive_x.size else 0
        print(f"  field={f['field_deg']:5.2f} deg: "
              f"{int(f['alive'].sum())}/{f['alive'].size} alive, "
              f"r_max = {r_max*1e3:.3f} mm")
```

The chief-ray plus concentric-ring sampling matches the convention used by `la.spot_diagram_vs_field` -- the two are easy to compare side-by-side.  Output is in **each surface's own local frame**, which for un-folded designs means simply `(x, y)` in the surface vertex's plane.  For world-frame folded designs (built via `la.world_surfaces_from_prescription`) the local frame is rotated; use `surf.world_origin + surf.world_R @ local` if you want world coordinates.

Typical workflow: build a footprint plot per surface, overlay the clear-aperture circle (`semi_diameter` value from the dict), and look for rays touching or crossing the boundary.  Marginal rays at the largest field that escape the clear aperture are vignetted -- exactly the rays that `la.relative_illumination` would count below.

If `image_distance` is unspecified the image plane is appended at the paraxial BFL.  The image-plane entry is always the last item in the returned list.

---

## 4. `spot_diagram_vs_field`

Trace concentric-ring spot diagrams at multiple field angles on a common image plane.  Returns the full `TraceResult` per field plus precomputed RMS and geometric-spot-radius metrics:

```python
sd = la.spot_diagram_vs_field(presc, wavelength=1.31e-6,
                               fields_deg=[0.0, 1.0, 2.0, 3.0],
                               semi_aperture=5e-3,
                               num_rings=6, rays_per_ring=12)

for entry in sd:
    print(f"field = {entry['field_deg']:.1f} deg:")
    print(f"  RMS radius  = {entry['rms_radius']*1e6:.2f} um")
    print(f"  GEO radius  = {entry['geo_radius']*1e6:.2f} um")
    print(f"  centroid    = ({entry['centroid'][0]*1e6:+.2f}, "
          f"{entry['centroid'][1]*1e6:+.2f}) um")
    # entry['result'] is the full TraceResult for further analysis
```

For visualisation, the underlying `TraceResult` has `image_rays.x`, `image_rays.y` (image-plane positions) and `image_rays.alive` (vignetting mask).  Plot one scatter per field, optionally with the Airy disc radius `1.22 * lambda * F_number` (where `F_number = f / D`) overlaid as a circle to see whether the spot is diffraction-limited.

`rms_radius` -- root-mean-square distance of all alive rays from their centroid (units: metres).  Sensitive to outliers; useful for ranking field points and characterising spot envelopes off-axis.

> **Spot RMS ≠ Marechal phase RMS.**  An earlier wiki revision
> said `rms_radius` "gives the Marechal Strehl estimate when
> squared".  That conflates two different physical quantities:
> Marechal's $S \approx \exp(-\sigma_\varphi^2)$ uses the RMS
> *wavefront-phase* error $\sigma_\varphi$ in radians, not the RMS
> spot radius in metres (and the prefactor is 1, not 2).  Squaring
> a length doesn't yield a dimensionless Strehl ratio.  For a
> Strehl estimate from wavefront data, use `strehl_marechal`
> (linear Marechal: $\exp(-\sigma_\varphi^2)$) or
> `strehl_phase_integral` (the full
> $\bigl|\,\tfrac{1}{A}\int e^{i\varphi}\,dA\,\bigr|^2$ integral);
> both live in [[Function-Reference-Analysis]].

`geo_radius` -- maximum distance from centroid to any alive ray.  Less aberration-sensitive; useful when you care about the actual spot envelope.

Both grow off-axis as soon as field-dependent aberrations (coma, astigmatism, field curvature) kick in.  The on-axis value is dominated by spherical aberration + defocus.

---

## 5. `sensitivity_ranking`

Central-difference sensitivity of a scalar merit function to each variable in a parameter vector.  Use this to **find which design variables matter** before throwing the system at a non-linear optimiser, or to rank tolerance assignments after a design is locked.

```python
def merit(x):
    """Build a system from x and return the on-axis spot RMS."""
    R1, R2, t = x
    p = la.make_singlet(R1=R1, R2=R2, d=t, glass='N-BK7', aperture=10e-3)
    sd = la.spot_diagram_vs_field(p, wavelength=1.31e-6,
                                    fields_deg=[0.0], semi_aperture=5e-3,
                                    num_rings=4, rays_per_ring=12)
    return float(sd[0]['rms_radius'])

x0 = [50e-3, -50e-3, 3e-3]
sr = la.sensitivity_ranking(merit, x0, labels=['R1', 'R2', 't'])

# Print in order of most -> least sensitive
for k in sr.order:
    print(f"{sr.labels[k]:>4}: dM/dx = {sr.derivative[k]:+.4e}, "
          f"|d * x / f0| = {sr.relative_sensitivity[k]:.4e}")
# R2: dM/dx = +1.2e-4, |d * x / f0| = 1.5
# R1: dM/dx = -8.1e-5, |d * x / f0| = 1.0
#  t: dM/dx = +2.5e-7, |d * x / f0| = 1.9e-4
```

The returned `SensitivityResult` dataclass carries:

* `labels` -- one name per variable (defaults to `['x0', 'x1', ...]`).
* `values` -- the operating point `x0`.
* `derivative` -- central-difference `d(merit)/d(var)` at the operating point.
* `relative_sensitivity` -- `|deriv * value / f0|`, a dimensionless rank metric that's robust to mixed-unit variables (radii in metres alongside thicknesses in metres, glass indices that are dimensionless, etc.).
* `base_value` -- `f(x0)`.
* `order` -- index array that sorts variables from most to least sensitive.

The step size is `|x_i| * eps_rel` (default `eps_rel=1e-3`) with an absolute floor of `eps_abs_floor=1e-9` for variables near zero.

**Caveat:** central-difference sensitivities are first-order linear estimates around `x0`.  For a strongly non-quadratic merit (caustics, sign flips) they can mislead.  If a "low sensitivity" variable surprises you in a downstream optimisation, double-check with a small perturbation manually.

---

## 6. `relative_illumination`

Geometric vignetting fraction vs field angle.  Launches a dense ring grid at the entrance pupil for each field, traces the bundle, and counts how many rays survive to the image plane.  Returns the survival fraction normalised by the on-axis transmission.

```python
ri = la.relative_illumination(presc, wavelength=1.31e-6,
                               fields_deg=[0.0, 1.0, 2.0, 3.0, 4.0, 5.0],
                               semi_aperture=5e-3,
                               num_rings=12, rays_per_ring=24)

for theta, frac in zip(ri.fields_deg, ri.relative_illumination):
    print(f'  theta = {theta:.1f} deg, RI = {frac:.4f}')
# theta = 0.0 deg, RI = 1.0000   (by construction)
# theta = 3.0 deg, RI = 0.9876
# theta = 5.0 deg, RI = 0.8421
```

The returned `RelativeIllumination` dataclass also carries `n_launched`, `n_transmitted`, and `transmission` (raw survival fraction, not yet normalised).

**Pure-geometric.**  This analysis does **not** include the cos⁴(θ) radiometric falloff.  The cos⁴ law derives from a *distant extended Lambertian source* (uniform sky, distant illuminator) imaged onto a flat focal plane — the four cosine factors come from aperture foreshortening, image foreshortening, inverse-distance-squared, and Lambertian emission.  For a finite-distance Lambertian source close to the lens, the falloff is more complicated than cos⁴; for a point source there is no Lambertian falloff at all (only geometric vignetting).  Apply the radiometric weighting separately, post-multiplication, when the assumption applies:

```python
total_illumination = ri.relative_illumination * np.cos(np.radians(ri.fields_deg)) ** 4
```

A wave-optics or vignetting-aware radiometry pipeline would compose these two.  See [[Physics-VI-Aberrations-and-WFE]] for the radiometric derivation.

---

## 7. `field_aberration_sweep` and `petzval_radius`

The real-ray companion to the paraxial `seidel_field_sweep`.  For each field angle, traces a **tangential** (meridional, contains the chief ray and the optical axis — y-axis here) fan and a **sagittal** (perpendicular to tangential, contains the chief ray — x-axis here) fan, sweeps the image plane axially around the paraxial BFL, and finds the z that minimises the RMS spread of each fan separately.  The difference between sagittal and tangential focus shifts is the **astigmatism**.

```python
fa = la.field_aberration_sweep(presc, wavelength=1.31e-6,
                                fields_deg=[0.0, 1.0, 2.0, 3.0, 5.0],
                                semi_aperture=5e-3,
                                n_z=51, n_fan=15)

for theta, sag, tan_, astig in zip(fa.fields_deg,
                                     fa.sagittal_focus_shift,
                                     fa.tangential_focus_shift,
                                     fa.astigmatism):
    print(f'theta={theta:.1f} deg: dz_sag={sag*1e6:+.2f}um, '
          f'dz_tan={tan_*1e6:+.2f}um, astig={astig*1e6:+.2f}um')

print(f'Petzval radius = {fa.petzval_radius * 1e3:.2f} mm')
```

The returned `FieldAberrationSweep` dataclass exposes:

* `sagittal_focus_shift` -- axial offset of sagittal-fan best focus from the paraxial image plane, per field [m].
* `tangential_focus_shift` -- same for the tangential fan [m].
* `astigmatism` -- `sagittal_focus_shift - tangential_focus_shift` per field [m].
* `petzval_radius` -- the paraxial Petzval surface radius [m] (same value `la.petzval_radius` would return).

`la.petzval_radius` computes the canonical paraxial Petzval radius directly from the prescription:

```
1 / R_p = sum_i (n2_i - n1_i) / (n1_i * n2_i * R_i)
```

over refracting surfaces.  Returns `+inf` for a Petzval-flat system (e.g. a glass plate with `R = inf`), and `nan` if any glass index can't be resolved from the registry.

```python
R_p = la.petzval_radius(presc, wavelength=1.31e-6)
print(f'Petzval radius = {R_p * 1e3:.2f} mm')
```

**Petzval vs real-ray field curvature.**  The Petzval surface is the paraxial limit -- the surface on which a stigmatic image would lie in a system that had been corrected for astigmatism.  The real-ray sagittal / tangential focus shifts include both the Petzval curvature **and** astigmatism contributions, so a system with significant astigmatism shows a Petzval surface lying between the two field-curvature curves.  The companion paraxial `la.seidel_field_sweep` gives the same quantities via the Hopkins S3/S4 sums; the two should agree at small field angles for well-corrected systems, with differences growing as higher-order aberrations enter.

For a flat-field photographic objective, the design goal is `R_p -> inf` AND `astigmatism -> 0` simultaneously -- ordinarily achieved by combining positive and negative elements of complementary Petzval contribution (a flat-field doublet, a Cooke triplet, etc.).

---

## 8. Cross-references

* [[Physics-V-Ray-Optics-and-Paraxial]] -- paraxial ray-transfer math, the `f*tan(theta)` reference, paraxial Petzval derivation, Hopkins / Seidel sums.
* [[Physics-VI-Aberrations-and-WFE]] -- third-order aberrations, the Seidel coefficients S1-S5, field-curvature interpretation, real-ray vs paraxial differences.
* [[Function-Reference-Analysis]] -- full signatures for `distortion_vs_field`, `distortion_grid`, `footprint_per_surface`, `spot_diagram_vs_field`, `sensitivity_ranking`, `relative_illumination`, `field_aberration_sweep`, `petzval_radius`, and the related Strehl helpers (`strehl_marechal`, `strehl_phase_integral`).
* [[Function-Reference-Raytrace]] -- ray-bundle constructors (`make_rings`, `make_fan`, `make_grid`), spot helpers (`spot_rms`, `spot_geo_radius`), through-focus tools (`through_focus_rms`, `find_best_focus`).
* [[Function-Reference-Prescriptions]] -- `make_singlet`, `load_zmx_prescription`, and other prescription builders.
* [[Guide-Folded-Designs]] -- when the system has a bent axis, build the surface list with `la.world_surfaces_from_prescription` and pass it as the `system` argument; every analysis in this guide auto-detects world frames and dispatches to `trace_world`.
* [[Theory-and-Conventions]] -- sign and unit conventions used throughout.
