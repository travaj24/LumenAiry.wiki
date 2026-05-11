# What's New in 3.8.0

Image-plane wavefront-analysis release.  Adds three peer-library
features that have been missing from the public API up to now:

* [`eval_image_plane_wfe`](#eval_image_plane_wfe) — direct
  image-plane reference-sphere wavefront-error evaluation
  (textbook Zemax / Code V WFE convention).
* [`remove_low_order_aberrations`](#remove_low_order_aberrations) —
  best-fit subtraction of piston + tilt + defocus + r⁴ from a
  scattered OPD field, leaving only the genuinely-higher-order
  aberration content for cross-library / fabrication-residual
  diagnostics.
* [`first_order_data`](#first_order_data) — single-call paraxial
  first-order summary: EFL, BFL, FFL, EP/XP positions and radii,
  principal-plane offsets, working f-number, full ABCD matrix.

All three were validated against rayoptics + Optiland + OPDPy
across 13 lens forms.  See the cross-check methodology in
`OPDPy_Lumenairy_Crosscheck/CROSS_CHECK_METHODOLOGY.md`
(companion repo) for the design rationale, the per-lens
agreement table, and the "best-fit removed vs raw" diff
discussion.

> **The GUI is in beta.**  See
> [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29)
> for the desktop tool.

## Why this release

`apply_real_lens_traced` (since 3.1.x) returns OPL at the
last lens surface — the correct quantity for the ASM /
Fresnel propagators that consume it.  But for tasks like:

* PSF / MTF / Strehl from a ray-traced wavefront
* Zernike decomposition of the residual aberration
* Fabrication-tolerance budgeting (which aberrations have
  improved or degraded?)
* Cross-validation against other Python optical-design tools

what users actually want is the textbook **image-plane
wavefront error**, referenced to a sphere centered on the
chief image intersect.  That quantity is what every
aberration-theory textbook plots and what every commercial
tool (Zemax, Code V, OSLO) reports by default.  3.8.0
exposes it directly via `eval_image_plane_wfe`, alongside
the helper utilities you'd want around it.

## eval_image_plane_wfe

```python
import lumenairy as la

WL = 587.56e-9  # d-line
presc = la.make_singlet(R1=51.68e-3, R2=float('inf'),
                          d=4.1e-3, glass='N-BK7',
                          aperture=12e-3)
presc['object_distance'] = 200e-3   # 1:1 conjugates

wfe = la.eval_image_plane_wfe(presc, wavelength=WL, n_pupil=31)

print(f'PV:  {wfe.pv_waves:.4f} waves')   # ~1.16 (matches rayoptics)
print(f'RMS: {wfe.rms_waves:.4f} waves')  # ~0.52
print(f'Strehl (Marechal): {wfe.strehl:.4f}')

# Per-ray pupil coords and OPD:
import matplotlib.pyplot as plt
plt.scatter(wfe.px, wfe.py, c=wfe.opd_w, cmap='RdBu_r')
plt.colorbar(label='RS-OPD (waves)')
plt.gca().set_aspect('equal')
```

The function:

1. Builds surfaces from the prescription.
2. Derives the **finite-conjugate** image distance from the
   Gauss imaging equation + the system's principal-plane
   offsets (uses `first_order_data` internally).  For
   diverging singlets with virtual images, the image distance
   is negative; the formula handles both cases through a
   smallest-|t| root selector.
3. Traces a square `n_pupil × n_pupil` pupil grid clipped
   to the unit disk from the object plane through the lens
   to the last lens surface.
4. Solves the exact ray-sphere quadratic to find each ray's
   intersection with the image-plane reference sphere (sphere
   centered on the chief image intersect, radius = chief
   lens-exit-to-image distance).
5. Computes the OPL at the sphere ray-intersect, subtracts the
   chief OPL, sign-flips to match the rayoptics / Optiland
   convention (positive OPD at the marginal edge for an
   undercorrected singlet), and re-zeros on the chief.

The returned `ImagePlaneWFE` dataclass exposes:

| Attribute | Description |
|---|---|
| `px`, `py` | Per-ray normalised pupil coords |
| `opd_w` | Per-ray reference-sphere OPD (waves) |
| `alive` | `True` for rays that survived the trace |
| `chief_idx` | Index of the chief ray (OPD = 0 by construction) |
| `img_d_m` | Image distance used [m] |
| `pv_waves`, `rms_waves`, `strehl` | Aggregated summaries |

### Validation

`eval_image_plane_wfe` agrees with rayoptics' `eval_wavefront`
to within 2–5 % PV on spherical singlets and within 3 % on
fast f/2 systems.  After `remove_low_order_aberrations`, the
residual agreement is < 1 % of OPD RMS across all 13
validated lens forms.  See `validation/analysis/
test_image_plane_wfe.py` for the 11 in-tree checks.

## remove_low_order_aberrations

```python
resid = la.remove_low_order_aberrations(wfe.opd_w, wfe.px, wfe.py)
```

Fits

$$W(p_x, p_y) = c_0 + c_1 r^2 + c_2 p_x + c_3 p_y + c_4 r^4,
\quad r^2 = p_x^2 + p_y^2$$

by least squares and returns the residual.  Removes:

* piston (`c0`)
* x / y tilt (`c2`, `c3`)
* defocus (`c1`) — absorbs any chief-ray / image-plane
  / sphere-radius convention difference between libraries
* 4th-order spherical aberration (`c4`) — dominant for fast
  singlets; including it makes the residual a clean comparison
  metric across systems with very different SA content

Pass `include_r4=False` for the classic "piston + tilt +
defocus" three-mode removal.

The residual is what each ray-trace implementation is
**genuinely** computing in terms of higher-order aberration
content — the appropriate apples-to-apples cross-library
metric.  Conversely, the raw OPD difference between two
libraries' image-plane WFE outputs is dominated by
exit-pupil-placement / chief-ray-reference convention slop
that doesn't reflect any physical disagreement.

## first_order_data

```python
fod = la.first_order_data(presc, wavelength=WL)
print(fod.summary())
```

Outputs (for the plano-convex f=100 mm BK7 example):

```
First-order data:
  EFL = +100.0000 mm
  BFL = +97.2969 mm   (last vertex -> rear focus)
  FFL = +100.0000 mm   (first vertex -> front focus)
  f/# = 8.333
  EP  z=+0.0000 mm  radius=6.0000 mm
  XP  z=-4.1000 mm  radius=6.0000 mm
  H   (object PP, from surf 0)        = +0.0000 mm
  H'  (image  PP, from last surface) = -2.7031 mm
  Stop surface index = 0
```

Returned `FirstOrderData` fields:

| Field | Units | Description |
|---|---|---|
| `efl`, `bfl`, `ffl` | m | Focal lengths |
| `ep_z`, `ep_radius` | m | Entrance pupil position (from S0) and radius |
| `xp_z`, `xp_radius` | m | Exit pupil position (from last surface) and radius |
| `pp_object_z` | m | Object principal plane H, from S0 |
| `pp_image_z` | m | Image principal plane H', from last surface |
| `fnum` | — | Working f-number `efl / (2 * ep_radius)` |
| `abcd` | (2,2) | Full system ABCD matrix |
| `stop_index` | int | Aperture stop surface index |

For a plano-convex singlet with the curved surface facing
the object, H sits at the first vertex (the well-known
"thin-lens-like" location).  For a symmetric thick equiconvex,
H and H' are symmetric about the lens center.

Internally combines `system_abcd` + `compute_pupils` + the
standard `H = efl - ffl`, `H' = bfl - efl` principal-plane
relations.

## GUI integration

The Analysis tab's "System Summary" dock now appends an
**Image-plane WFE (on-axis)** block under the existing
EFL / BFL / NA / Airy / EP / XP listing, reporting the
new metrics live for the active prescription:

```
═══ Image-plane WFE (on-axis) ═══
  PV:               +1.1637 waves
  RMS:                0.5239 waves
  Strehl (Marechal):  0.0001
  Residual after best-fit (piston+tilt+defocus+r^4): 12.7 mw
```

The block appears automatically whenever the prescription has
a valid finite-conjugate object distance.  No new controls;
no workspace migration.  See
[GUI_CHANGELOG.md](https://github.com/travaj24/LumenAiry/blob/main/GUI_CHANGELOG.md)
for the dock-placement details.

## Backwards compatibility

No removals.  No changes to `apply_real_lens_traced`, the
`trace()` ray-trace primitive, or any pre-3.8 public API.
The three new functions are purely additive and live alongside
the existing `compute_pupils`, `system_abcd`,
`find_paraxial_focus`, `aberration_summary`, and
`zernike_decompose` helpers.

The companion 13-lens cross-check repo
`OPDPy_Lumenairy_Crosscheck/` documents the methodology and
serves as an integration-level regression baseline for future
releases.
