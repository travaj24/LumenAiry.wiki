# Function Reference — Prescriptions

The `lumenairy.io.prescriptions` module is the bridge between
LumenAiry's wave/ray optics engine and the rest of the optics
ecosystem.  It builds **prescription dicts** — the canonical data
format that `apply_real_lens`, `apply_real_lens_traced`, the ray
tracer, and the optimizer all consume — from three sources:

1. Hand-built singlets / doublets / cylindrical / biconic lenses.
2. The bundled Thorlabs catalog.
3. Imported Zemax (`.zmx`, `.txt`) and CodeV (`.seq`) files.

Plus exporters in the other direction.

Every public name on this page is also re-exported at the top
level, so `import lumenairy as lm; lm.make_singlet(...)` works
directly.  One exception called out below: `validate_prescription`
physically lives in `lumenairy.raytrace.trace` (re-exported at top
level) rather than in this module.

## The prescription dict format

Every public LumenAiry function that consumes a "lens" expects this
shape:

```python
{
    'name': 'Demo singlet',                # optional, for display
    'aperture_diameter': 0.025,            # global clear aperture [m]
    'stop_index': 0,                       # optional — which surface holds the stop
    'surfaces': [
        {
            'radius': 0.0865,              # R [m]; np.inf for flat
            'conic': 0.0,                  # 0 = sphere
            'aspheric_coeffs': None,       # or {4: A4, 6: A6, ...}
            'radius_y': None,              # biconic: independent y-axis radius
            'conic_y': None,
            'aspheric_coeffs_y': None,
            'glass_before': 'air',
            'glass_after':  'N-BK7',
            # Optional per-surface realism:
            'clear_aperture': 0.025,
            'decenter': (0.0, 0.0),
            'tilt':     (0.0, 0.0),
            'form_error': None,            # ndarray of additive sag [m]
        },
        # ... more surfaces ...
    ],
    'thicknesses': [0.005],                # spacing between adjacent surfaces [m]
}
```

Three things to notice:

- **Glass is a string, not a number.**  `'N-BK7'`, `'air'`,
  `'fused_silica'`, etc.  Indices are resolved at runtime from
  `lumenairy.glass.GLASS_REGISTRY` at the wavelength you are
  propagating.  This is what makes a single prescription work
  across wavelengths without recomputation.  *Why store the name
  and not a number?*  Every glass disperses — its refractive index
  changes with wavelength — so freezing a single measured index
  would lock the prescription to one colour.  Keeping the glass
  *name* lets the same dict be re-propagated at 1310 nm, 1550 nm,
  or any other line without rebuilding it: the engine looks up
  $n(\lambda)$ at propagation time.  This is the optics analogue of
  storing a *material* rather than a single measured number.
- **One surface = one refracting interface.**  A singlet has 2
  surfaces; a cemented doublet has 3 (front, cement junction,
  back); a triplet has 4.  Builders emit
  `len(thicknesses) == len(surfaces) - 1` (each entry is the gap
  *between* adjacent surfaces).  The canonical consumers
  (`validate_prescription`, `surfaces_from_prescription`) **also
  accept** the forward-thickness form
  `len(thicknesses) == len(surfaces)`, where each surface carries
  its own trailing thickness (the extra entry being the gap after
  the last surface).
- **Radius sign convention follows Zemax / CodeV.**  Positive `R`
  means the centre of curvature lies on the **transmission** side
  of the surface (so a biconvex lens has `R1 > 0, R2 < 0`).  Use
  `np.inf` (or `float('inf')`) for a flat surface.

For a biconic / toroidal / cylindrical surface, set `radius_y` /
`conic_y` / `aspheric_coeffs_y` to give that axis its own values;
omit them (or set to `None`) for a rotationally-symmetric surface.

## Quick chooser

| You want… | Use |
|---|---|
| Build a simple singlet | [`make_singlet`](#make_singlet) |
| Build a cemented doublet | [`make_doublet`](#make_doublet) |
| Build a cylindrical lens | [`make_cylindrical`](#make_cylindrical) |
| Build an anamorphic / biconic / toroidal element | [`make_biconic`](#make_biconic) |
| Build an off-axis parabola (OAP) mirror/lens | [`make_off_axis_parabola`](#make_off_axis_parabola) |
| Look up a Thorlabs catalog part | [`thorlabs_lens`](#thorlabs_lens) |
| List all bundled Thorlabs parts | [`THORLABS_CATALOG`](#thorlabs_catalog) |
| Import a Zemax `.zmx` file | [`load_zemax_zmx`](#load_zemax_zmx) |
| Import a Zemax "Prescription Data" `.txt` export | [`load_zemax_prescription_data_txt`](#load_zemax_prescription_data_txt) |
| Import a CodeV `.seq` file | [`load_codev_seq`](#load_codev_seq) |
| Import a Quadoa Optikos `.qos` file (best-effort) | [`load_quadoa_qos`](#load_quadoa_qos) |
| Export to Zemax `.zmx` | [`export_zemax_zmx`](#export_zemax_zmx) |
| Export to a Zemax-style readable lens-data text | [`export_zemax_lens_data`](#export_zemax_lens_data) |
| Export to CodeV `.seq` | [`export_codev_seq`](#export_codev_seq) |
| Export to Quadoa Optikos `.qos` (best-effort) | [`export_quadoa_qos`](#export_quadoa_qos) |
| Geometric self-similar scaling (unit conversion / fast fits) | [`scale_prescription`](#scale_prescription) |
| Fill in canonical-superset schema keys | [`normalize_prescription`](#normalize_prescription) |
| Validate a prescription dict ahead of an `apply_real_lens*` call | [`validate_prescription`](#validate_prescription) |
| Split a folded prescription at fold mirrors | [`split_prescription_at_mirrors`](#split_prescription_at_mirrors) |
| Quick predicate for "does this prescription contain mirrors?" | [`has_mirrors`](#has_mirrors) |
| Pretty-print a prescription | `lumenairy.prescription_summary` (in [[Function Reference Raytrace]]) |

---

## Builders

### `make_singlet`

```python
make_singlet(R1, R2, d, glass, aperture=25.4e-3, name=None) -> dict
```

Build a single-element prescription.

- **`R1`, `R2`** *(float, m)* — surface radii.  Use
  `float('inf')` (or `np.inf`) for flat.  Sign convention: `+R1`
  = convex front, `-R2` = convex back (biconvex).
- **`d`** *(float, m)* — centre thickness.
- **`glass`** *(str)* — name from `GLASS_REGISTRY` (`'N-BK7'`,
  `'fused_silica'`, `'CaF2'`, …).
- **`aperture`** *(float, default 25.4 mm)* — clear aperture
  diameter.
- **`name`** *(str, optional)* — human-readable label.

A few common shapes (BK7, 25.4 mm aperture):

```python
import numpy as np, lumenairy as lm
plano_convex = lm.make_singlet(R1=51.5e-3, R2=np.inf, d=4e-3,  glass='N-BK7')
biconvex     = lm.make_singlet(R1=60e-3,    R2=-60e-3, d=5e-3,  glass='N-BK7')
meniscus     = lm.make_singlet(R1=30e-3,    R2=80e-3,  d=4e-3,  glass='N-BK7')
plano_concav = lm.make_singlet(R1=np.inf,   R2=50e-3,  d=3e-3,  glass='N-BK7')
```

### `make_doublet`

```python
make_doublet(R1, R2, R3, d1, d2, glass1, glass2,
             aperture=25.4e-3, name=None) -> dict
```

Cemented (or air-spaced — set the gap via the prescription if you
need it later) achromatic doublet.

- **`R1`, `R2`, `R3`** — three surface radii [m]: front, cement
  junction, back.
- **`d1`, `d2`** — centre thicknesses of the two elements [m].
- **`glass1`, `glass2`** — typically a crown / flint pair (e.g.
  `'N-BAF10'`, `'N-SF6HT'`).

The cement-junction surface (`R2`) has `glass_before=glass1`,
`glass_after=glass2`.

### `make_cylindrical`

```python
make_cylindrical(R_focus, d, glass, axis='x',
                 aperture=25.4e-3, name=None) -> dict
```

Cylindrical lens — flat on one face, curved on the other, focuses
in **one axis only**.

- **`R_focus`** *(float, m)* — radius of the curved axis.
- **`axis`** — `'x'` (focuses in x, flat in y) or `'y'`
  (transposed).

The curved surface gets `radius_y = inf` (or vice-versa) so it
reads naturally through the biconic-aware sag code.  Used by
`apply_cylindrical_lens` (paraxial) and `apply_real_lens` (full
sag) alike.

### `make_biconic`

```python
make_biconic(R1_x, R1_y, R2_x, R2_y, d, glass,
             conic1_x=0.0, conic1_y=0.0,
             conic2_x=0.0, conic2_y=0.0,
             aperture=25.4e-3, name=None) -> dict
```

Anamorphic biconic / toroidal singlet: each surface has independent
x- and y-axis radii and conics.

$$
z(x,y) = \frac{C_x x^2}{1+\sqrt{1-(1+K_x) C_x^2 x^2}}
 + \frac{C_y y^2}{1+\sqrt{1-(1+K_y) C_y^2 y^2}}
$$

with curvature $C = 1/R$ and conic constant $K$ on each axis.
Physically, the two terms are just two cylinders' worth of sag
added back-to-back: an anamorphic surface curves differently
along $x$ and $y$, so a round input beam comes out elliptical
(or vice versa) — exactly what you want for circularising a
laser-diode beam or for anamorphic imaging.

Pass `inf` for any radius to make that axis flat.  If `R_y` equals
`R_x` and conics match, the surface reduces to rotationally-
symmetric — in that case use `make_singlet` for efficiency.

### `make_off_axis_parabola`

```python
make_off_axis_parabola(focal_length, off_axis_angle, clear_aperture, *,
                       glass='__MIRROR__', vertex_radius=None,
                       name=None) -> dict
```

Build a single-surface prescription for an **off-axis parabola
(OAP)** — the workhorse mirror of folded telescopes and beam
relays.

*What an OAP physically is.*  Take one big parent paraboloid
($z = r^2/4f$) and cut out a small piece that sits **off-centre**,
away from the vertex.  Because every parabola focuses an incoming
collimated beam to a single point (its focus), that off-centre
patch still focuses the beam — but now to a point that is *off to
the side*, so the beam is simultaneously **folded and focused**
with no on-axis obscuration (nothing blocks the converging cone).
That clean, unobstructed reflective focus is exactly why OAPs are
the standard choice for folding and relaying laser beams.

- **`focal_length`** *(float, m)* — parent-parabola effective
  focal length $f$.  Must be positive and finite.
- **`off_axis_angle`** *(float, rad)* — the **surface-normal**
  off-axis angle $\alpha$: the angle between the parent optical
  axis and the surface normal at the OAP centre.  Must lie in the
  open interval $(0, \pi/2)$.
- **`clear_aperture`** *(float, m)* — clear-aperture diameter at
  the OAP face.  Must be positive and finite.
- **`glass`** *(str, default `'__MIRROR__'`)* — the
  `'__MIRROR__'` sentinel marks the surface as reflective; pass a
  glass name (e.g. `'N-BK7'`) for a refractive parabolic element
  instead.
- **`vertex_radius`** *(float, optional)* — override the
  geometrically-derived vertex radius $R = 2f$.  Must be `None`
  or a positive finite value; zero / negative / non-finite values
  raise `ValueError`.
- **`name`** *(str, optional)* — label; defaults to
  `"OAP (f=…, theta=…)"`.

The geometry is fixed by the parent paraboloid.  Its sphere
best-fit at the apex gives vertex radius and conic

$$R = 2f, \qquad k = -1.$$

The surface normal at radial offset $r$ is tilted from the optical
axis by $\alpha$, where the local slope is

$$\tan\alpha = \mathrm{d}z/\mathrm{d}r = r/(2f).$$

Solving for the radial offset of the OAP centre on the
parent paraboloid gives the **decenter**

$$h = 2f \tan\alpha.$$

> **The one convention gotcha — `alpha` is HALF the catalog
> angle.**  By the law of reflection, a collimated chief ray
> entering parallel to the axis reflects through the focus at a
> *chief-ray fold angle* of $2\alpha$ (in → out).  Catalog OAPs
> (Thorlabs MPD-series, Edmund Optics) advertise that **fold
> angle** as their "off-axis angle".  So the popular **"90-degree
> OAP"** has a $90^\circ$ chief-ray fold and you pass
> `off_axis_angle = pi/4` (the surface-normal angle is half).  At
> $\alpha = \pi/4$ the decenter is $2f\tan(\pi/4) = 2f$ — finite
> and physical, in contrast to the (wrong) $f\tan(\pi/2) = \infty$
> you would get if you mistook $\alpha$ for the full fold.

> **Route OAPs through the *traced* path, never the paraxial
> one.**  The `tilt` field this builder writes is a **full
> surface-normal rotation**, consumed correctly only by
> `apply_real_lens_traced` (see [[Function Reference Lenses]],
> which applies a proper coordinate-frame rotation).  The paraxial
> `apply_real_lens`
> reads that tilt as a small-angle *linear sag ramp*
> ($\text{tilt}_x x + \text{tilt}_y y$), which diverges badly at
> OAP-scale fold angles (≈2 % error at 15°, ≈27 % at 45°,
> divergent at 90°) and gives a **silently-wrong OPD**.  Use
> `apply_real_lens_traced` (or `apply_real_lens_traced_jax`) for
> an OAP, or split the design at the mirror with
> [`split_prescription_at_mirrors`](#split_prescription_at_mirrors)
> and propagate the post-OAP leg with `apply_mirror`.

```python
import numpy as np, lumenairy as lm
# 90-degree-fold OAP (surface-normal angle = pi/4), f = 152.4 mm
oap = lm.make_off_axis_parabola(focal_length=152.4e-3,
                                off_axis_angle=np.pi / 4,
                                clear_aperture=50.8e-3)
# conic == -1.0 ; decenter == 2*f == 0.3048 m
```

---

## Catalog

### `thorlabs_lens`

```python
thorlabs_lens(part_number) -> dict
```

Look up a Thorlabs catalog part by part number and return a
prescription dict.

```python
lens = lm.thorlabs_lens('AC254-100-C')   # 100 mm achromat, C-coat
```

Raises `ValueError` if the part is unknown — the registry is
intentionally small and curated, not a wholesale Thorlabs database
clone.

### `THORLABS_CATALOG`

```python
from lumenairy import THORLABS_CATALOG
print(list(THORLABS_CATALOG.keys()))
```

Dict mapping part number → entry dict.  Each entry carries the
`type` (`'singlet'` or `'doublet'`), the radii, thicknesses, glass
names, and aperture — same fields the builders consume.

Currently bundled (1050–1700 nm C-coated):

- **Plano-convex singlets:** `LA1050-C` (f=100 mm, BK7),
  `LA1509-C` (f=200 mm), `LA1301-C` (f=250 mm).
- **Achromatic doublets:** `AC254-050-C` (f=50 mm),
  `AC254-100-C` (f=100 mm), `AC254-200-C` (f=200 mm).

PRs adding more parts (especially other coatings and 1" / 2"
dimensions) are welcome.

---

## Importers

### `load_zemax_zmx`

```python
load_zemax_zmx(filepath, surface_range=None, name=None) -> dict
```

Parse a Zemax `.zmx` sequential lens file.  Handles standard
spherical surfaces, even-aspheric (`EVENASPH`) surfaces, **and
Forbes Q-type freeforms** (`QBFS` / `QCON`); supports the
`STOP`/`STO` aperture-stop tag, glass-name resolution from the
`GLASS_REGISTRY`, and pickup-solve translation for common cases.
Forbes surfaces are emitted with the canonical freeform keys
`freeform_type`, `q_bfs_coeffs` / `q_con_coeffs`, and `r_max`,
consumed downstream by `surface_sag_q_bfs` / `surface_sag_q_con`.

- **`surface_range`** *(`(int, int)`, optional)* — restrict the
  imported surfaces to a Zemax surface-number range
  (inclusive).  Useful for extracting a single element from a
  larger system.  When `None` (the default), the parser
  **auto-detects** the first and last glass surfaces and imports
  everything between them.

Returns the full Zemax-loader schema:

```python
{
    'name', 'aperture_diameter',
    'surfaces', 'thicknesses',      # refracting only — feeds apply_real_lens
    'elements', 'all_thicknesses',  # full element list including mirrors
    'object_distance',              # source-plane-to-first-lens free-space gap [m]
    'coord_breaks',                 # list of decenter/tilt dicts (see below)
}
```

- **`object_distance`** is the free-space gap from the object /
  source plane to the first refracting surface (non-zero when the
  `.zmx` has dummy surfaces ahead of the first lens).  Wave-optics
  callers must apply this gap themselves — propagate the source
  field that distance before the first lens event.
- **`coord_breaks`** lists every `COORDBRK` (decenter / tilt) as a
  dict with `surf_num`, `decenter_x_m`, `decenter_y_m`,
  `tilt_x_deg`, `tilt_y_deg`, `tilt_z_deg`, `order`, and
  `thickness_m`, in `.zmx` surface order.  The breaks are excluded
  from the refraction-only `'surfaces'` list (which ASM consumes)
  but preserved here so the fold geometry survives a round-trip.

> **Note.**  A glass name not found in `GLASS_REGISTRY` raises a
> `UserWarning` (not an error) naming the offending glasses and
> showing how to register them, e.g.
> `GLASS_REGISTRY['GLASS_NAME'] = ('specs', 'CATALOG', 'PAGE')` —
> add the glass before calling `apply_real_lens`.

### `load_zemax_prescription_data_txt`

```python
load_zemax_prescription_data_txt(filepath, surface_range=None, name=None) -> dict
```

Parse a Zemax **Prescription Data** text export — the
tab-separated report from `Analyze → Reports → Prescription Data`.
This is often the easiest path because it gives the radius
directly (no curvature/pickup-solve logic) and is human-readable.

The parser:

- Auto-detects encoding (UTF-16 / UTF-16-LE / UTF-8 / latin-1).
- Reads the primary wavelength and lens units (`Millimeters`,
  `Centimeters`, `Meters`, `Inches`) from the header and
  converts radii / thicknesses / diameters to metres.
- Filters out `COORDBRK` rows (geometric transforms).
- Tags `MIRROR` surfaces in `'elements'` (so they are visible to
  the ray-trace path) but excludes them from the
  refraction-only `'surfaces'` list consumed by
  `apply_real_lens`.
- Reads the `Conic` column directly.

Returns a richer dict than `load_zemax_zmx`:

```python
{
    'name', 'aperture_diameter',
    'surfaces', 'thicknesses',          # refracting only — feeds apply_real_lens
    'elements', 'all_thicknesses',      # full element list including mirrors
    'object_distance',                  # source-plane-to-first-lens gap [m]
    'wavelength',                       # primary wavelength [m]
    'units',                            # original units string
}
```

`object_distance` is the free-space gap from the source / object
plane to the first refracting surface — wave-optics callers must
apply it themselves (the loader does not bake it into the field).
`COORDBRK` rows are filtered out of this text export's geometry,
so unlike `load_zemax_zmx` this loader does **not** return a
`coord_breaks` list; the same unknown-glass `UserWarning` is
raised when a glass is missing from `GLASS_REGISTRY`.

### `load_codev_seq`

```python
load_codev_seq(filepath, name=None) -> dict
```

Parse a CodeV `.seq` sequential lens file.  Returns the standard
prescription dict (`name`, `aperture_diameter`, `surfaces`,
`thicknesses`) plus, when the file carries them:

- **`wavelength`** *(float, m)* — recovered from the `WL` header
  line.
- **`stop_index`** *(int)* — the `STO`-tagged surface (0-based
  among refracting surfaces).
- **`back_focal_length`** *(float, m)* — recovered from the `SI`
  image-plane `THI`, or, for externally-authored files that encode
  it there, from the trailing surface's `THI`.  This makes
  `export_codev_seq → load_codev_seq` round-trips lossless and
  stops the BFL silently vanishing on read.

### `load_quadoa_qos`

```python
load_quadoa_qos(filepath, name=None) -> dict
```

Parse a Quadoa Optikos `.qos` JSON system file (lumenairy schema
version `QUADOA_SCHEMA_VERSION`).  Returns the standard
prescription dict — `name`, `aperture_diameter`, `surfaces`,
`thicknesses`, plus `wavelength`, `stop_index`, and
`back_focal_length` when present (the BFL is read from the JSON
`back_focal_length` field, or recovered from the trailing
surface's thickness otherwise) — and round-trips losslessly with
`export_quadoa_qos`.  Unknown JSON fields are preserved on each
surface under `surf['_extras']` so callers can introspect them.

> **Note.**  Quadoa's official schema is not fully publicly
> documented; this loader reads the lumenairy-defined JSON layout.
> Files written by Quadoa itself may need a thin shim until a
> reference `.qos` is supplied.

---

## Exporters

> **All four exporters share one calling convention.**
> `wavelength` is a **required keyword-only** argument (there is
> no default — you must say which wavelength you are encoding),
> and *every* argument after `path` is keyword-only (the `*` in
> the signature).  Each exporter also accepts the optional
> overrides `stop_surface`, `aperture_diameter`, and
> `back_focal_length`; when `stop_surface` is omitted it is
> resolved from the prescription's own `stop_index` (else the
> first `is_stop` surface, else surface 0).  The CodeV and Quadoa
> writers additionally take `units={'M','MM','IN'}`.

### `export_zemax_zmx`

```python
export_zemax_zmx(prescription, path, *, wavelength,
                 stop_surface=None, aperture_diameter=None,
                 back_focal_length=None, name=None)
```

Write a fully-formed `.zmx` file from a LumenAiry prescription —
including `SURF` blocks, glass tags, conic constants, and aspheric
coefficients.  The output opens directly in Zemax OpticStudio.
When the prescription carries the full `elements` + `coord_breaks`
lists (mirrors and folds), the writer emits matching `GLAS MIRROR`
/ `TYPE COORDBRK` entries so the fold geometry survives a
round-trip.

- **`wavelength`** *(float, m)* — **required**, keyword-only.
  Primary wavelength encoded in the `WAVE` block.
- **`stop_surface`** *(int, optional)* — 0-based stop index;
  defaults to the prescription's own stop.
- **`aperture_diameter`** *(float, optional)* — entrance-pupil
  diameter [m]; falls back to `prescription['aperture_diameter']`.
- **`back_focal_length`** *(float, optional)* — BFL [m] from the
  last surface to the image plane (default 0).
- **`name`** *(str, optional)* — header lens name.

### `export_zemax_lens_data`

```python
export_zemax_lens_data(prescription, path, *, wavelength,
                       stop_surface=None, aperture_diameter=None,
                       back_focal_length=None, description=None,
                       extra_notes=None)
```

Write a Zemax-style **lens-data text report** (the human-readable
equivalent of `Analyze → Reports → Prescription Data`).  Useful for
inclusion in design-review docs and PR descriptions where the
recipient doesn't have Zemax open.

- **`wavelength`** *(float, m)* — **required**, keyword-only;
  recorded in the file header.
- **`description`** *(str, optional)* — a free-form description
  line written near the top of the file.
- **`extra_notes`** *(list of str, optional)* — additional comment
  lines appended to the header block.

### `export_codev_seq`

```python
export_codev_seq(prescription, path, *, wavelength,
                 stop_surface=None, aperture_diameter=None,
                 back_focal_length=None, name=None, units='M')
```

Write a CodeV `.seq` file.  Round-trips through `load_codev_seq`.

- **`wavelength`** *(float, m)* — **required**, keyword-only;
  written on the `WL` header line.
- **`units`** *({'M','MM','IN'}, default `'M'`)* — library
  prescriptions are SI metres internally; `'MM'` / `'IN'` rescale
  the written values (and set the `DIM` line) on write, for
  handing files to CodeV users who work in those units.

### `export_quadoa_qos`

```python
export_quadoa_qos(prescription, path, *, wavelength,
                  stop_surface=None, aperture_diameter=None,
                  back_focal_length=None, name=None, units='M')
```

Write a Quadoa-Optikos-style `.qos` JSON system file.  The output
captures every field a lumenairy prescription holds — radii (incl.
biconic Y), conics, asphere coefficients (per axis), glasses on
both sides of each surface, thicknesses, semi-diameters, comments,
aperture diameter, stop index, wavelength, units.  Round-trips
losslessly through `load_quadoa_qos`.

- **`wavelength`** *(float, m)* — **required**, keyword-only.
- **`stop_surface`** *(int, optional)* — defaults to `None`,
  which resolves to the prescription's own `stop_index` (else the
  first `is_stop` surface, else surface 0); it is **not** forced
  to surface 0.
- **`units`** *({'M','MM','IN'}, default `'M'`)* — SI metres
  internally; `'MM'` / `'IN'` rescale the file body on write.

> **Caveat.**  Quadoa Optikos's official `.qos` schema is not
> fully publicly documented.  The file produced by this exporter
> uses a self-defined JSON layout (schema version
> `QUADOA_SCHEMA_VERSION = '1.0'`) intended for round-tripping
> inside lumenairy.  External Quadoa-readability is **not yet
> verified**; for verified interchange with Quadoa Optikos
> itself, validate against a known-good reference `.qos` first.

---

## Geometric scaling

### `scale_prescription`

```python
scale_prescription(prescription, factor) -> dict
```

Return a deep-copied prescription whose every linear dimension is
multiplied by `factor`.  Because wavelength is **not** scaled, the
scaled system has the same F-number, NA, paraxial magnification,
and diffraction-limited spot size in absolute units as the
original.

*Why this works.*  Maxwell's equations are scale-invariant only
*relative to the wavelength*: shrink every length by the same
factor **and** shrink $\lambda$ to match, and you get a perfect,
indistinguishable copy.  Here we deliberately scale the lengths
but hold $\lambda$ fixed, so the dimensionless ratios that set
imaging — F/#, NA, $\lambda/D$ — are all unchanged.  Identical
dimensionless ratios mean identical aberrations and (in absolute
units) the same diffraction-limited spot.  That is exactly why a
$0.25\times$ replica is a faithful — and far cheaper — stand-in
for smoke tests.

The function scales:

- `aperture_diameter` (top-level) and every `semi_diameter` on
  `elements` and `surfaces`.
- `object_distance`.
- Every entry in `thicknesses` and `all_thicknesses`.
- Every `radius` / `radius_y` on each surface and element.
- Each entry in `coord_breaks`'s `decenter_x_m`, `decenter_y_m`,
  and `thickness_m`.
- Every aspheric coefficient `A_n` as `A_n / factor**(n - 1)`, so
  the surface sag $\sum_n A_n h^n$ scales linearly with `factor`
  when `h` does.  This particular rescaling of $A_n$ is the *only*
  one that keeps each sag term growing in lockstep with the rest
  of the geometry: when $h \to \text{factor}\cdot h$, the term
  $A_n h^n$ picks up $\text{factor}^n$, so dividing $A_n$ by
  $\text{factor}^{ n-1}$ leaves a single net factor of
  $\text{factor}$ — exactly how every other length (radii,
  thicknesses) scales.

The function does **not** scale (these are dimensionless or
wavelength-relative): conic constants, glass names, tilt angles in
coord breaks, stop indices, wavelength metadata.

```python
import lumenairy as la
rx = la.make_singlet(50e-3, -50e-3, 4e-3, 'N-BK7', aperture=10e-3)
rx_small = la.scale_prescription(rx, 0.25)    # 25% replica
rx_mm    = la.scale_prescription(rx_mm_input, 1e-3)  # mm -> m
```

Use cases:

- **Unit conversion** — `factor=1e-3` converts a mm-built
  prescription to LumenAiry's SI-metres convention.
- **Fast asymptotic fits** — `fit_canonical_polynomials`,
  `aberration_tensor`, and `propagate_modal_asymptotic` scale the
  output pixel count for a given Nyquist with the system's
  physical extent; a 0.25× scale can be 4–16× cheaper per
  evaluation, useful when iterating an optimiser merit.
- **Geometrically-similar test fixtures** — build a small replica
  for smoke tests that mirrors the production design exactly up
  to the linear scale.

The scaled prescription round-trips through `apply_real_lens`,
`fit_canonical_polynomials`, and `aberration_tensor` identically
to the original up to the chosen scale.

---

## Schema normalisation and validation helpers

### `validate_prescription`

```python
validate_prescription(prescription, *, strict=True) \
    -> Optional[List[Tuple[str, str]]]
```

> **Source location.**  In v5.14.3 this function lives in
> `lumenairy/raytrace/trace.py` and is re-exported at the top
> level (`lumenairy.validate_prescription`) and via
> `lumenairy.raytrace` — *not* in the prescriptions submodule.
> Its natural sibling, `surfaces_from_prescription`, is on the
> [[Function Reference Raytrace]] page.  It is documented here for
> discoverability, but `import` it from `lumenairy` (or
> `lumenairy.raytrace`).

Validate that a prescription dict carries the keys
`surfaces_from_prescription` will consume.  It is the schema guard
that *prevents* cryptic `KeyError` / `IndexError` failures deep
inside a trace; `surfaces_from_prescription` calls it with
`strict=True` before any conversion.  (It is **not** auto-invoked
by the `apply_real_lens*` entry points — call it yourself if you
want to catch schema errors *before* a long propagation run.)

Checks performed:

- `prescription` is a dict carrying the required keys `'surfaces'`
  **and** `'thicknesses'` (both — not `'elements'`).
- `len(surfaces) >= 1`.
- `len(thicknesses)` is **either** `len(surfaces)` (each surface
  carries a forward thickness) **or** `len(surfaces) - 1` (the
  legacy between-surfaces convention); any other length is an
  error.  (Note this is more permissive than the builder default
  of exactly `len(surfaces) - 1`.)
- Each surface has a `radius` that is a real number or the
  `np.inf` flat-surface sentinel — a `NaN` radius is flagged
  (only the *radius* is NaN-checked, not the thicknesses).
- Each surface has `glass_before` and `glass_after`; `None` is
  taken as "air", but an **empty string** is flagged (it would
  otherwise round-trip silently as "AIR" through the index
  lookup).
- If present, `aperture_diameter` is positive and finite.

`strict=True` (the default) raises `ValueError` listing every
violation.  `strict=False` does **not** warn, repair, or drop
anything — it simply **returns the list of `(key, reason)` issue
tuples** (an empty list means the prescription is valid), letting
the caller decide whether to proceed.  For pre-validating a Zemax
import before a multi-hour optimiser run, `strict=True` is the
right choice; `strict=False` is the right choice when you want to
inspect or display the problems programmatically.

```python
from lumenairy import validate_prescription
issues = validate_prescription(rx, strict=False)
if issues:
    for key, reason in issues:
        print(f'{key}: {reason}')
```

### `normalize_prescription`

```python
normalize_prescription(prescription) -> dict
```

Return a deep-copy of `prescription` with the canonical superset
of schema keys populated (`surfaces`, `elements`, `thicknesses`,
`all_thicknesses`, plus optional metadata).  Use this when feeding
a hand-built dict into a function that expects the full Zemax-
loader-style schema -- e.g. monte_carlo_tolerancing perturbs only
`surfaces`, so on a hand-built `elements`-only dict it would
silently skip mirrors without this normalisation pass.

### `split_prescription_at_mirrors`

```python
split_prescription_at_mirrors(prescription) -> list[dict]
```

Split a folded-design prescription into per-segment legs at
every fold mirror.  Returns a list of dicts in propagation order;
each entry is either:

*Why you would ever need this.*  Walking the refractive-only
`'surfaces'` list propagates the field along the **unfolded
equivalent axis** — pretending all the mirrors were unwrapped into
one straight line.  That is fine for a *flat* fold of a scalar
on-axis field (a flat mirror is just a coordinate flip), but it
goes silently wrong the moment a mirror is **curved** (it focuses,
which the unfolded view ignores) or the field is
**polarization-sensitive** (reflection rotates the Jones vector
and flips the Poynting direction).  Splitting at the mirrors lets
you interleave `apply_real_lens` on each straight leg with
`apply_mirror` at each bend, so the focusing and beam-direction
physics stay explicit instead of being quietly flattened away.


- `{'kind': 'refractive', 'prescription': sub_rx}` -- a refracting-
  only sub-prescription consumable by `apply_real_lens`.
- `{'kind': 'mirror', 'element': mirror_dict}` -- the raw mirror
  element from `prescription['elements']`, ready to feed into
  `apply_mirror`.

Used by the wave-optics-through-fold workflow documented in
[[Guide-Folded-Designs]] §7.  A plain prescription with no
`elements` key is returned unchanged wrapped in a one-element
list, so the helper is safe to call unconditionally.

### `has_mirrors`

```python
has_mirrors(prescription) -> bool
```

Quick predicate -- True iff `prescription['elements']`
contains any entry with `element_type == 'mirror'`.  Useful as a
guard before deciding whether to call
`split_prescription_at_mirrors` or just pass the prescription
straight into `apply_real_lens`.

---

## Round-tripping with the optimizer

The typical workflow:

```python
import lumenairy as lm

# 1. Import an existing design
pres = lm.load_zemax_prescription_data_txt('vendor_design.txt')

# 2. Free up the parameters you want to tune
param = lm.DesignParameterization(
    pres,
    free_vars=[('surfaces', i, 'radius') for i in range(len(pres['surfaces']))],
    bounds=[(-0.5, 0.5)] * len(pres['surfaces']),
)

# 3. Optimise (see Function Reference: Optimization)
result = lm.design_optimize(param, [...], wavelength=1.31e-6)

# 4. Export the optimised prescription back to Zemax for review
lm.export_zemax_zmx(result.prescription, 'optimized.zmx',
                     wavelength=1.31e-6)
```

The exporter preserves enough metadata that re-importing
`optimized.zmx` round-trips bit-for-bit through
`load_zemax_zmx` (modulo glass-name capitalisation
differences, which both import paths normalise).

---

## See also

- [[Function Reference Lenses]] — `apply_real_lens` and friends,
  the consumers of the prescription dict.
- [[Function Reference Raytrace]] — `surfaces_from_prescription`,
  `prescription_summary`, `trace_prescription` for the ray-trace
  side.
- [[Function Reference Optimization]] — `DesignParameterization`,
  `MultiPrescriptionParameterization`, `design_optimize`.
- `lumenairy.glass.GLASS_REGISTRY` — the glass-name namespace
  every prescription draws from.
- `validation/test_prescriptions.py`,
  `validation/test_zemax_import.py`, `validation/test_codev_io.py`
  in the repo for round-trip tests.
