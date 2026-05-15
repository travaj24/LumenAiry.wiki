# Function Reference — Prescriptions

The `lumenairy.prescriptions` module is the bridge between
LumenAiry's wave/ray optics engine and the rest of the optics
ecosystem.  It builds **prescription dicts** — the canonical data
format that `apply_real_lens`, `apply_real_lens_traced`, the ray
tracer, and the optimizer all consume — from three sources:

1. Hand-built singlets / doublets / cylindrical / biconic lenses.
2. The bundled Thorlabs catalog.
3. Imported Zemax (`.zmx`, `.txt`) and CodeV (`.seq`) files.

Plus exporters in the other direction.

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
  across wavelengths without recomputation.
- **One surface = one refracting interface.**  A singlet has 2
  surfaces; a cemented doublet has 3 (front, cement junction,
  back); a triplet has 4.  `len(thicknesses) == len(surfaces) - 1`.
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
| Look up a Thorlabs catalog part | [`thorlabs_lens`](#thorlabs_lens) |
| List all bundled Thorlabs parts | [`THORLABS_CATALOG`](#thorlabs_catalog) |
| Import a Zemax `.zmx` file | [`load_zmx_prescription`](#load_zmx_prescription) |
| Import a Zemax "Prescription Data" `.txt` export | [`load_zemax_prescription_txt`](#load_zemax_prescription_txt) |
| Import a CodeV `.seq` file | [`load_codev_seq`](#load_codev_seq) |
| Import a Quadoa Optikos `.qos` file (best-effort) | [`load_quadoa_qos`](#load_quadoa_qos) |
| Export to Zemax `.zmx` | [`export_zemax_zmx`](#export_zemax_zmx) |
| Export to a Zemax-style readable lens-data text | [`export_zemax_lens_data`](#export_zemax_lens_data) |
| Export to CodeV `.seq` | [`export_codev_seq`](#export_codev_seq) |
| Export to Quadoa Optikos `.qos` (best-effort) | [`export_quadoa_qos`](#export_quadoa_qos) |
| Geometric self-similar scaling (unit conversion / fast fits) | [`scale_prescription`](#scale_prescription) |
| Fill in canonical-superset schema keys | [`normalize_prescription`](#normalize_prescription) |
| Validate a prescription dict ahead of an `apply_real_lens*` call | [`validate_prescription`](#validate_prescription) (4.7+) |
| Split a folded prescription at fold mirrors (4.8+) | [`split_prescription_at_mirrors`](#split_prescription_at_mirrors) |
| Quick predicate for "does this prescription contain mirrors?" (4.8+) | [`has_mirrors`](#has_mirrors) |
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

```
z(x, y) = C_x x² / (1 + sqrt(1 - (1+K_x) C_x² x²))
        + C_y y² / (1 + sqrt(1 - (1+K_y) C_y² y²))
```

Pass `inf` for any radius to make that axis flat.  If `R_y` equals
`R_x` and conics match, the surface reduces to rotationally-
symmetric — in that case use `make_singlet` for efficiency.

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

### `load_zmx_prescription`

```python
load_zmx_prescription(filepath, surface_range=None, name=None) -> dict
```

Parse a Zemax `.zmx` sequential lens file.  Handles standard
spherical surfaces and even-aspheric (`EVENASPH`) surfaces;
supports the `STOP`/`STO` aperture-stop tag, glass-name resolution
from the `GLASS_REGISTRY`, and pickup-solve translation for
common cases.

- **`surface_range`** *(`(int, int)`, optional)* — restrict the
  imported surfaces to a Zemax surface-number range
  (inclusive).  Useful for extracting a single element from a
  larger system.

### `load_zemax_prescription_txt`

```python
load_zemax_prescription_txt(filepath, surface_range=None, name=None) -> dict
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

Returns a richer dict than `load_zmx_prescription`:

```python
{
    'name', 'aperture_diameter',
    'surfaces', 'thicknesses',          # refracting only — feeds apply_real_lens
    'elements', 'all_thicknesses',      # full element list including mirrors
    'wavelength',                       # primary wavelength [m]
    'units',                            # original units string
}
```

### `load_codev_seq`

```python
load_codev_seq(filepath, name=None) -> dict
```

Parse a CodeV `.seq` sequential lens file.  Same output structure
as `load_zmx_prescription`.

### `load_quadoa_qos`

```python
load_quadoa_qos(filepath, name=None) -> dict
```

Parse a Quadoa Optikos `.qos` JSON system file (lumenairy schema
version `QUADOA_SCHEMA_VERSION`).  Returns the standard
prescription dict and round-trips losslessly with
`export_quadoa_qos`.  Unknown JSON fields are preserved on each
surface under `surf['_extras']` so callers can introspect them.

> **Note.**  Quadoa's official schema is not fully publicly
> documented; this loader reads the lumenairy-defined JSON layout.
> Files written by Quadoa itself may need a thin shim until a
> reference `.qos` is supplied.

---

## Exporters

### `export_zemax_zmx`

```python
export_zemax_zmx(prescription, path, wavelength=1.31e-6, ...)
```

Write a fully-formed `.zmx` file from a LumenAiry prescription —
including `SURF` blocks, glass tags, conic constants, and aspheric
coefficients.  The output opens directly in Zemax OpticStudio.

- **`wavelength`** *(float, m)* — primary wavelength to encode in
  the `WAVE` block.

### `export_zemax_lens_data`

```python
export_zemax_lens_data(prescription, path, wavelength=1.31e-6, ...)
```

Write a Zemax-style **lens-data text report** (the human-readable
equivalent of `Analyze → Reports → Prescription Data`).  Useful for
inclusion in design-review docs and PR descriptions where the
recipient doesn't have Zemax open.

### `export_codev_seq`

```python
export_codev_seq(prescription, path, wavelength=1.31e-6, ...)
```

Write a CodeV `.seq` file.  Round-trips through `load_codev_seq`.

### `export_quadoa_qos`

```python
export_quadoa_qos(prescription, path, wavelength=1.31e-6,
                  stop_surface=0, aperture_diameter=None,
                  back_focal_length=None, name=None, units='M')
```

Write a Quadoa-Optikos-style `.qos` JSON system file.  The output
captures every field a lumenairy prescription holds — radii (incl.
biconic Y), conics, asphere coefficients (per axis), glasses on
both sides of each surface, thicknesses, semi-diameters, comments,
aperture diameter, stop index, wavelength, units.  Round-trips
losslessly through `load_quadoa_qos`.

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

The function scales:

- `aperture_diameter` (top-level) and every `semi_diameter` on
  `elements` and `surfaces`.
- `object_distance`.
- Every entry in `thicknesses` and `all_thicknesses`.
- Every `radius` / `radius_y` on each surface and element.
- Each entry in `coord_breaks`'s `decenter_x_m`, `decenter_y_m`,
  and `thickness_m`.
- Every aspheric coefficient `A_n` as `A_n / factor**(n - 1)`, so
  the surface sag `Σ_n A_n h^n` scales linearly with `factor`
  when `h` does.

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
validate_prescription(prescription, *, strict=True) -> None
```

(4.7+) Validate that a prescription dict carries the keys
`surfaces_from_prescription` will consume.  Called internally by
`surfaces_from_prescription` and the `apply_real_lens*` family;
also publicly callable when you want to catch schema errors
*before* a long propagation run.  Raises `ValueError` with a
descriptive message on:

- empty dicts (`{}`);
- missing required keys (`'surfaces'` or `'elements'`);
- `len(thicknesses) != len(surfaces) - 1` mismatches;
- NaN / non-finite radii or thicknesses;
- non-positive `aperture_diameter`;
- empty glass-name strings (would round-trip silently through
  refractive-index lookup as "AIR" before this check).

`strict=True` (default) raises on all violations; `strict=False`
emits warnings and tries to repair where possible (drops NaN
surfaces, defaults missing apertures to the largest semi-diameter).
For pre-validating a Zemax import before a multi-hour optimiser
run, `strict=True` is the right choice.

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

(4.8+) Split a folded-design prescription into per-segment legs at
every fold mirror.  Returns a list of dicts in propagation order;
each entry is either:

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

(4.8+) Quick predicate -- True iff `prescription['elements']`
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
pres = lm.load_zemax_prescription_txt('vendor_design.txt')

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
`load_zmx_prescription` (modulo glass-name capitalisation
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
