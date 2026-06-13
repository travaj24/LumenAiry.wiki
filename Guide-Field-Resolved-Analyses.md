# Guide: Field-Resolved Analyses

In LumenAiry 4.4 eight classical lens-design analyses were lifted from the GUI's dock bodies to scriptable public API.  They live in `lumenairy.analysis.field` and are re-exported at the top level, so every one is callable as `la.<name>(...)`.  This guide walks you through them as a coherent set of recipes: distortion sweeps, footprint maps, spot diagrams, vignetting, real-ray field curvature, Petzval, and design sensitivity rankings.

> **Current as of v5.14.3.**  Every public name documented here still
> exists and re-exports at the top level.  Several *behaviours* were
> refined after the original 4.4 lift, and this page reflects the
> current code:
> * chief rays are now aimed through the **entrance pupil** for
>   mid-stop and rear-stop systems (v4.11.2 -- affects
>   `relative_illumination` and `field_aberration_sweep`);
> * the Petzval formula carries the correct **leading-minus** sign and
>   now handles **mirrors** (v4.10 sign fix / v4.13.2 Welford parity);
> * `distortion_grid` **raises a `ValueError`** for out-of-range
>   diagonal corner directions instead of silently returning NaN
>   (v4.12 / v5.0.1).

Each analysis accepts either a **prescription dict** (the common case) or a **pre-built `Surface` list** (so the GUI docks can call the same public API while preserving their fold-aware geometry).  The image plane is appended automatically at the paraxial BFL unless you pass `image_distance=...` explicitly, or pass a surface list that already includes a tagged image plane.

---

## 1. What "field-resolved" means

The on-axis spot diagram of a singlet tells you about spherical aberration and on-axis defocus.  It tells you almost nothing about how the system will perform 5 degrees off-axis -- where coma, astigmatism, field curvature, distortion, and vignetting all kick in and the spot can degrade by 10x or more.

**A concrete picture.**  Imagine photographing a brick wall.  Point the camera straight at it (on-axis) and the image is crisp: a star at the centre of the frame lands as a tiny dot.  Now swing the camera 5 degrees so the wall is off to one side.  That same dot smears into a little comet-tail (**coma**); it splits into two short line-foci that come to a sharp point at two *different* focus depths (**astigmatism**); the straight mortar lines bow gently (**distortion**); and the corners of the frame go dim (**vignetting**).  None of that shows up in the rosy on-axis number.  "Field-resolved" simply means we re-run the spot test at *each pointing angle* so we actually catch all of it, instead of trusting the single best-case measurement.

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

* **Pincushion** (positive distortion) -- image stretched radially outward.  *Everyday picture:* the image pinches inward toward the centre like the seams of a pincushion, so straight lines bow toward the middle of the frame; common for **telephoto** lenses.  *Heuristic:* common for objectives with the stop behind the lens; for symmetric / compound systems both signs can arise from element-by-element contributions, so use the heuristic for sanity-checking only.
* **Barrel** (negative distortion) -- image compressed radially inward.  *Everyday picture:* the image bulges outward like the side of a barrel, so straight lines bow away from the centre; common for **wide-angle / fisheye-ish** lenses.  *Heuristic:* common for objectives with the stop in front of the lens.
* **Mixed** -- the sign of the distortion curve changes across the field (a.k.a. **moustache** or **wave** distortion: barrel near the centre, pincushion at the edge or vice-versa).  Well-corrected zoom lenses and photographic objectives are deliberately designed this way so the worst-case `max(|distortion|)` over the whole field is as small as possible.

For a 2-D distortion map (chief rays on an `n_grid x n_grid` mesh of field angles), use `la.distortion_grid`:

```python
g = la.distortion_grid(presc, wavelength=1.31e-6,
                        max_field_deg=5.0, n_grid=11)
# g['actual_x'], g['actual_y']:   chief-ray landings (n_grid, n_grid) [m]
# g['paraxial_x'], g['paraxial_y']: f*tan(theta) reference [m]
# g['theta_x_deg'], g['theta_y_deg']: axis angles [deg]
# g['efl'], g['bfl']: paraxial EFL/BFL [m]
```

The returned `DistortionGrid` is a dataclass that is also subscriptable for back-compat with the 4.4 dict-return API, so `g['actual_x']` and `g.actual_x` are interchangeable (likewise `.keys()`, `.items()`, `.get()`).

Useful to plot as a deformed grid overlay (`paraxial` as faint grey, `actual` as solid black) -- the classic way to visualise distortion for a photographic lens.  NaN entries indicate *interior* field angles where the chief ray was vignetted.

> **Out-of-range corner directions raise (v4.12 / v5.0.1).**  Each cell
> launches a chief ray with direction cosines `L = sin(theta_x)`,
> `M = sin(theta_y)`.  At the diagonal corners of a wide grid these can
> satisfy `sin(theta_x)^2 + sin(theta_y)^2 >= 1 - 1e-12` -- the point
> where the longitudinal cosine `N <= 0` and the ray runs parallel to
> (or grazes past) the optical axis, so the image-plane transfer
> `t = z / N` blows up.  Rather than silently filling those cells with
> NaN, `distortion_grid` now **raises a `ValueError`** that names the
> offending `(theta_x, theta_y)` pairs.  This bites whenever
> `max_field_deg` approaches 45 deg (where `tx = ty = 45` gives
> `L^2 + M^2 = 1` exactly).  The fix is to **reduce `max_field_deg`
> below 45 deg**, or choose an `n_grid` whose diagonal corners stay
> inside the physical cone.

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

The returned list holds one `SurfaceFootprint` dataclass per surface, each carrying a list of `FieldFootprint` dataclasses (one per field angle).  Both classes are defined in `analysis.field` and re-exported at the top level (`la.SurfaceFootprint`, `la.FieldFootprint`), and support **both** dict-style subscript (`entry['fields'][0]['x']`, the 4.4 back-compat path) **and** attribute access (`entry.fields[0].x`), plus `.keys()`, `.items()`, and `.get()` -- so `entry['semi_diameter']` and `entry.semi_diameter` are the same thing.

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

Each entry is a `SpotDiagramField` dataclass (defined in `analysis.field`, re-exported at the top level as `la.SpotDiagramField`) supporting both `entry['rms_radius']` (4.4 dict back-compat) and `entry.rms_radius` access, plus `.keys()`, `.items()`, and `.get()`.

For visualisation, the underlying `TraceResult` has `image_rays.x`, `image_rays.y` (image-plane positions) and `image_rays.alive` (vignetting mask).  Plot one scatter per field, optionally with the Airy disc radius `1.22 * lambda * F_number` (where `F_number = f / D`) overlaid as a circle to see whether the spot is diffraction-limited.

`rms_radius` -- root-mean-square distance of all alive rays from their centroid (units: metres).  Sensitive to outliers; useful for ranking field points and characterising spot envelopes off-axis.

> **Spot RMS ≠ Marechal phase RMS.**  An earlier wiki revision
> said `rms_radius` "gives the Marechal Strehl estimate when
> squared".  That conflates two different physical quantities:
> Marechal's $S \approx \exp(-\sigma_\varphi^2)$ uses the RMS
> *wavefront-phase* error $\sigma_\varphi$ in radians, not the RMS
> spot radius in metres (and the prefactor is 1, not 2).  Squaring
> a length doesn't yield a dimensionless Strehl ratio.  For a
> Strehl estimate from wavefront data, use `strehl_marechal` or
> `strehl_phase_integral`, both of which live in
> [[Function-Reference-Analysis]].
>
> **Units gotcha.**  `strehl_marechal(rms_waves)` takes the RMS
> wavefront error in **waves** (not radians) and internally applies
>
> $$S \approx \exp\!\bigl(-(2\pi\sigma_{\text{waves}})^2\bigr),$$
>
> which is exactly $\exp(-\sigma_\varphi^2)$ with the phase RMS
> $\sigma_\varphi = 2\pi\sigma_{\text{waves}}$ in radians.  If you
> hand it a value already in *radians* you will be off by a factor
> of $(2\pi)^2$.  `strehl_phase_integral(pupil)` instead takes a
> complex pupil and evaluates the full integral
>
> $$S = \left|\frac{1}{A}\int e^{i\varphi}\,dA\right|^2,$$
>
> the exact small-aberration Strehl that avoids the peak-finding
> bias of `strehl_ratio` on asymmetric PSFs.

`geo_radius` -- maximum distance from centroid to any alive ray.  Less aberration-sensitive; useful when you care about the actual spot envelope.

Both grow off-axis as soon as field-dependent aberrations (coma, astigmatism, field curvature) kick in.  The on-axis value is dominated by spherical aberration + defocus.

---

## 5. `relative_illumination`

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

> **On-axis is normalised in for you.**  `relative_illumination` divides
> by the on-axis transmission to make the curve read 1.0 at theta = 0,
> so it **auto-prepends `0.0` to `fields_deg` if you didn't include it**
> -- the returned `fields_deg` will then start at 0.0 even when your
> input did not.  Edge case: if the on-axis bundle transmits *zero*
> rays (the system is fully vignetted even on-axis), the normalisation
> denominator is zero and the entire `relative_illumination` array comes
> back as **NaN**.  If you see all-NaN, widen the aperture, check the
> stop placement, or raise `num_rings` / `rays_per_ring` so the on-axis
> bundle survives.

> **Why chief rays aim at the entrance pupil (v4.11.2).**  Each field's
> chief ray is launched through the centre of the **entrance pupil** --
> the "effective hole" the system looks through, i.e. the image of the
> aperture stop as seen from object space -- not through the first glass
> vertex.  This matters for any system whose stop sits in the middle or
> at the back: if you instead launched the bundle at the front surface,
> the whole fan would be laterally offset from the real hole, so the
> on-axis fraction would wrongly dip below 1 and the vignetting curve
> would roll off far too early (rays slipping past the stop edge instead
> of being blocked).  Aiming through the EP centre keeps mid-stop and
> rear-stop systems vignetting correctly; for a front-stop system the
> entrance pupil sits at the first vertex so this is a no-op.

**Pure-geometric.**  This analysis does **not** include the cos⁴(θ) radiometric falloff.  The cos⁴ law derives from a *distant extended Lambertian source* (uniform sky, distant illuminator) imaged onto a flat focal plane — the four cosine factors come from aperture foreshortening, image foreshortening, inverse-distance-squared, and Lambertian emission.  For a finite-distance Lambertian source close to the lens, the falloff is more complicated than cos⁴; for a point source there is no Lambertian falloff at all (only geometric vignetting).  Apply the radiometric weighting separately, post-multiplication, when the assumption applies:

```python
total_illumination = ri.relative_illumination * np.cos(np.radians(ri.fields_deg)) ** 4
```

A wave-optics or vignetting-aware radiometry pipeline would compose these two.  See [[Physics-VI-Aberrations-and-WFE]] for the radiometric derivation.

---

## 6. `petzval_radius` and `field_aberration_sweep`

These two go together, paraxial-first then real-ray: `petzval_radius` is the cheap *paraxial primitive* (a single number from the prescription), and `field_aberration_sweep` is the *real-ray sweep* that traces actual fans and reports that same Petzval radius alongside the measured astigmatism.  We present them in that dependency order.

### `petzval_radius` -- the paraxial reference

`la.petzval_radius` computes the canonical paraxial Petzval surface radius directly from the prescription, using the Born & Wolf §4.4 sign convention:

$$\frac{1}{R_p} = -\sum_i \frac{n_{2,i} - n_{1,i}}{n_{1,i}\,n_{2,i}\,R_i}$$

The **leading minus sign** is per Born & Wolf §4.4: the Petzval surface curves *away* from a positive-power lens, so a positive `R_p` curves toward the object side and a negative `R_p` away from it.  (This matches the code, which returns `-1.0 / inv_R`; the pre-4.10 versions dropped the minus and reported the wrong-signed radius.)

The sum now runs over **refracting surfaces and mirrors**.  Mirrors are handled via the Welford convention `n_after = -n_before`, with a parity flag that flips the effective index sign for every leg downstream of an odd number of mirrors (v4.13.2) -- so Cassegrain, Schwarzschild, and other catadioptric / multi-mirror prescriptions now contribute correctly instead of being silently dropped.

```python
R_p = la.petzval_radius(presc, wavelength=1.31e-6)
print(f'Petzval radius = {R_p * 1e3:.2f} mm')
```

Returns `+inf` for a Petzval-flat system (e.g. a glass plate with `R = inf`, where the sum is exactly zero), and `nan` if any glass index can't be resolved from the registry.  On a glass-lookup failure the function also emits a **`RuntimeWarning`** (pointing at the GitHub issue tracker) *before* returning `nan` -- so the `nan` is accompanied by a warning, not silent; if you suppress warnings you may mistake the failure for a genuinely flat field.

**When to reach for Petzval vs the real-ray sweep.**  `petzval_radius`
is the number you check **first**: it tells you whether your basic glass
choice can *ever* give a flat field at all.  Flattening it requires
mixing positive and negative elements whose powers and indices make
$\sum \phi/n \approx 0$ -- you cannot flatten the field by bending a
single positive element, only by adding negative-power glass.  The
real-ray sagittal / tangential shifts (below) are what you check
**later**, once astigmatism matters, because a real sensor is *flat* and
you care where the two line-foci actually land on it.

> **Dome-and-cloth picture.**  Think of the Petzval surface as a curved
> *dome* that a perfectly-corrected (astigmatism-free) image would drape
> over.  **Astigmatism** is then the gap between **two cloth layers**
> that peel up off that dome: the sagittal focal surface and the
> tangential focal surface.  When astigmatism is zero the two layers
> coincide and sit exactly on the Petzval dome.  As astigmatism grows
> they both lift off the dome *on the same side* -- and classically the
> tangential layer lifts **three times** as far as the sagittal one
> ($z_T - z_P = 3\,(z_S - z_P)$).  So the order along the axis is
> Petzval dome, then sagittal surface, then tangential surface: the
> **sagittal** surface lies between the Petzval dome and the tangential
> surface, not the other way round.  (The Petzval dome is the reference
> the two field-curvature curves are measured *from*, so it sits at the
> inner edge of the pair, not between them.)

### `field_aberration_sweep` -- the real-ray sweep

The real-ray companion to the paraxial `seidel_field_sweep`.  For each field angle, it traces a **tangential** (meridional, contains the chief ray and the optical axis — y-axis here) fan and a **sagittal** (perpendicular to tangential, contains the chief ray — x-axis here) fan, sweeps the image plane axially around the paraxial BFL, and finds the z that minimises the RMS spread of each fan separately.  The difference between sagittal and tangential focus shifts is the **astigmatism**.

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

The call has three tunables beyond the rays themselves:

* `dz_search` -- half-width of the axial focus-search window [m], i.e. the sweep runs over `BFL ± dz_search`.  Defaults to `|BFL| / 20`.  Widen it if a strongly curved field pushes a high-field best-focus outside the default window (you will see the focus shift pin to the window edge); narrow it for a finer search near a well-corrected focus.
* `n_z` (default 51) -- number of axial samples in that search window.
* `n_fan` (default 15) -- rays per fan; an odd value is preferred so the chief ray is included.

Like `relative_illumination`, this sweep aims each field's chief ray through the **entrance-pupil centre** (v4.11.2), so mid-stop and rear-stop systems report the correct astigmatism; for a front-stop system this is a no-op.

**Petzval vs real-ray field curvature.**  The Petzval surface is the paraxial limit -- the surface on which a stigmatic image would lie in a system that had been corrected for astigmatism.  The real-ray sagittal / tangential focus shifts include both the Petzval curvature **and** astigmatism contributions, so a system with significant astigmatism shows the sagittal and tangential surfaces peeling off the Petzval surface on the same side -- the tangential one displaced three times as far as the sagittal (so the sagittal surface sits between the Petzval surface and the tangential surface; see the dome-and-cloth picture above).  The companion paraxial `la.seidel_field_sweep` gives the same quantities via the Hopkins S3/S4 sums; the two should agree at small field angles for well-corrected systems, with differences growing as higher-order aberrations enter.

For a flat-field photographic objective, the design goal is `R_p -> inf` AND `astigmatism -> 0` simultaneously -- ordinarily achieved by combining positive and negative elements of complementary Petzval contribution (a flat-field doublet, a Cooke triplet, etc.).

---

## 7. `sensitivity_ranking`

Unlike the analyses above -- each of which reports an *optical* quantity at every field angle -- `sensitivity_ranking` is a meta / optimization tool, so it lives at the end of the set.  It computes the central-difference sensitivity of a scalar merit function to each variable in a parameter vector.  Use it to **find which design variables matter** before throwing the system at a non-linear optimiser, or to rank tolerance assignments after a design is locked.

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

**What `relative_sensitivity` actually tells you.**  The quantity
$\lvert\,\partial M/\partial x \cdot x / M_0\,\rvert$ answers a single
plain-English question: *"if I nudge this variable by 1% of itself, by
what fraction does the merit move?"*  Because both the variable and the
merit are scaled out, it is a unit-free, apples-to-apples ranking -- a
radius in metres and a thickness in metres compete on equal footing, and
so does a dimensionless glass index.  Concretely, `rel = 1.5` means a 1%
change in that variable shifts the merit about 1.5%, so it is your
**tightest tolerance** and the first knob an optimiser should turn;
`rel = 2e-4` means the merit barely notices, so you can be sloppy with
that variable and loosen its manufacturing tolerance.

The step size is `|x_i| * eps_rel` (default `eps_rel=1e-3`) with an absolute floor of `eps_abs_floor=1e-9` for variables near zero.

**Caveat:** central-difference sensitivities are first-order linear estimates around `x0`.  For a strongly non-quadratic merit (caustics, sign flips) they can mislead.  If a "low sensitivity" variable surprises you in a downstream optimisation, double-check with a small perturbation manually.

---

## 8. Cross-references

* [[Physics-V-Ray-Optics-and-Paraxial]] -- paraxial ray-transfer math, the `f*tan(theta)` reference, paraxial Petzval derivation, Hopkins / Seidel sums.
* [[Physics-VI-Aberrations-and-WFE]] -- third-order aberrations, the Seidel coefficients S1-S5, field-curvature interpretation, real-ray vs paraxial differences.
* [[Function-Reference-Analysis]] -- full signatures for `distortion_vs_field`, `distortion_grid`, `footprint_per_surface`, `spot_diagram_vs_field`, `sensitivity_ranking`, `relative_illumination`, `field_aberration_sweep`, `petzval_radius`, and the related Strehl helpers (`strehl_marechal`, `strehl_phase_integral`).
* [[Function-Reference-Raytrace]] -- ray-bundle constructors (`make_rings`, `make_fan`, `make_grid`), spot helpers (`spot_rms`, `spot_geo_radius`), through-focus tools (`through_focus_rms`, `find_best_focus`).
* [[Function-Reference-Prescriptions]] -- `make_singlet`, `load_zemax_zmx`, and other prescription builders.
* [[Guide-Folded-Designs]] -- when the system has a bent axis, build the surface list with `la.world_surfaces_from_prescription` and pass it as the `system` argument; every analysis in this guide auto-detects world frames and dispatches to `trace_world`.
* [[Theory-and-Conventions]] -- sign and unit conventions used throughout.
