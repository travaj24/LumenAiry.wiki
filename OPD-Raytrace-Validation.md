# OPD Ray-Trace Validation

This page documents the cross-library validation of Lumenairy's
geometric ray-tracer (`apply_real_lens_traced` and the underlying
`trace()` primitive) against **four** independent reference
implementations:

| Reference | Type | What it provides |
|---|---|---|
| **OPDPy** | wraps rayoptics' sequential trace | chief-relative OPL at the lens exit; same algorithm family as rayoptics |
| **rayoptics** | mature open-source design tool | image-plane reference-sphere OPD via `eval_wavefront`; the Python-ecosystem reference |
| **Optiland** | independent open-source trace engine | image-plane RS-OPD via the `OPD` class; algorithmically independent of rayoptics |
| **Zemax OpticStudio** | commercial industry standard (Pro/Premium) | wavefront map via the ZOS-API; the textbook reference every Python tool benchmarks against |

The validation script lives in the companion repo
[`OPDPy_Lumenairy_Crosscheck/xcheck_lens_variety.py`](https://github.com/travaj24/OPDPy_Lumenairy_Crosscheck/blob/main/xcheck_lens_variety.py)
along with its methodology document
[`CROSS_CHECK_METHODOLOGY.md`](https://github.com/travaj24/OPDPy_Lumenairy_Crosscheck/blob/main/CROSS_CHECK_METHODOLOGY.md)
which derives the two OPD conventions, the
`conv_a_to_rs_opd` exact ray-sphere conversion, and the
"best-fit (piston + tilt + defocus + r⁴) removed" apples-to-
apples comparison metric.

> **The GUI is in beta.**  See
> [LumenAiry Designer (GUI Beta)](LumenAiry-Designer-%28GUI-Beta%29).

## Headline results

### Conv-A — lens-exit chief-relative OPL (machine precision)

Lumenairy and OPDPy use the same convention (OPL of each ray at
the last lens surface relative to the chief).  Their agreement
is at **machine precision (~10⁻¹¹ % of OPD RMS)** across all 13
lens forms — two independent implementations of the same trace
algorithm producing bit-comparable output.  This is the strongest
single validation of the ray-tracer itself.

### Conv-B — image-plane reference-sphere OPD (5-way comparison)

Lumenairy's lens-exit OPL is converted to image-plane RS-OPD via
an exact ray-sphere intersection (see methodology doc).  After
best-fit (piston + tilt + defocus + r⁴) removal — which absorbs
each library's choice of reference sphere placement, chief-ray
position, and image-plane location — Lumenairy agrees with
**every** peer library at the **< 1 % of OPD RMS** level across
the 12 well-behaved lens forms (L5 biconcave is a virtual-image
corner case; see per-lens notes below).

![Image-plane RS-OPD per lens — 5-way summary](images/fig_variety_summary.png)

Left panel: image-plane RS-OPD RMS per source (Lumenairy → RS,
rayoptics, Optiland, Zemax) plus the Lum-vs-rayoptics diff RMS.
Right panel: the headline machine-precision Lum-vs-OPDPy
lens-exit OPL diff (~10⁻⁴ µwaves across all 13 lenses, ~12
orders of magnitude below the OPD RMS).

## Multi-library Gaussian-beam cross-check

A separate cross-check
([`xcheck_multilib.py`](https://github.com/travaj24/OPDPy_Lumenairy_Crosscheck/blob/main/xcheck_multilib.py))
propagates a Gaussian beam through a thin lens using **five**
different Python diffraction libraries on the same grid and
plots the resulting image-plane intensity profiles:

![Five-library Gaussian-through-thin-lens comparison](images/fig_multilib.png)

All five libraries (Lumenairy, LightPipes, Diffractio, prysm, POPPY)
produce essentially identical image-plane intensity profiles
(correlation > 0.999); the apparent complex-field correlation of
~0.08 before alignment is documented as a **convention** difference
(absolute-phase carrier vs chief-relative reduced OPD), not a
physics disagreement — see the
[Phase Conventions and Inter-Library Comparison](Phase-Conventions-and-Inter-Library-Comparison)
wiki page.

## Per-lens figures

Each per-lens figure follows the same 4-row layout:

* **Row 1** — tangential & sagittal ray fans (5-source overlay)
  plus a 2-D wavefront map of Lumenairy → RS.
* **Rows 2 / 3** — diff scatter plots of Lumenairy vs each peer
  library (rayoptics, Optiland, Zemax) in two modes: row 2 is
  **raw**, row 3 is **best-fit (piston + tilt + defocus + r⁴)
  removed** (the apples-to-apples cross-library agreement).
* **Bottom text panel** — per-source PV / RMS, Lum-vs-peer raw +
  best-fit RMS, and the machine-precision Conv-A Lum-vs-OPDPy
  diff in two columns.

### L1 — Plano-convex BK7 spherical (f = 100 mm, 1:1)

The reference case — single curved surface, flat back, f/8.

![L1 plano-convex BK7](images/fig_variety_L1_pc_spherical.png)

### L2 — Plano-convex aplanatic (K = −1/n²)

Same geometry as L1 with a conic on the curved surface.  Should
show substantially less spherical aberration than L1; verifies
conic-section handling.

![L2 aplanatic plano-convex](images/fig_variety_L2_pc_aplanatic.png)

### L3 — Equiconvex BK7 (f = 100 mm, 1:1)

Two curved refracting surfaces; specifically exposes the
back-surface-sag term in the lens-exit → image-plane RS
conversion.

![L3 equiconvex BK7](images/fig_variety_L3_equiconvex.png)

### L4 — BK7 / N-SF2 cemented achromat

Multi-element with a glass-glass interface in the middle.

![L4 achromat](images/fig_variety_L4_achromat.png)

### L5 — Symmetric biconcave BK7 (f ≈ −100 mm, virtual image)

Diverging singlet — the paraxial image is **virtual** (≈67 mm in
front of the lens).  Tests the signed-`img_d_m` path through
the conversion and the smallest-|t| root selection.  Optiland
does not accept negative gap between last surface and image
plane, so it ends up on the wrong side of the lens; this is the
one case where Optiland disagrees with everyone else.

![L5 biconcave (diverging singlet)](images/fig_variety_L5_biconcave.png)

### L6 — Positive meniscus BK7 (R₁ = 30, R₂ = 60)

Strongly bent lens with both surfaces convex in the same
direction.  Tests asymmetric back-vs-front sag.

![L6 meniscus](images/fig_variety_L6_meniscus.png)

### L7 — Aspheric BK7 (K = −0.5, A4 = 10⁻⁶ mm⁻³)

Even-asphere polynomial term; surfaced a unit-convention
difference in Optiland's `coefficients` indexing (must pass
`[0, A4]` so A4 lands at the r⁴ slot, not r²).

![L7 aspheric BK7](images/fig_variety_L7_aspheric.png)

### L8 — Thick equiconvex BK7 (R = ±80 mm, t = 30 mm)

Thick-lens limit where the principal planes are well-separated
from the vertices.  Tests that the conversion uses the actual
lens-exit z, not an idealised thin-lens reference.

![L8 thick equiconvex](images/fig_variety_L8_thick.png)

### L9 — Fast plano-convex (f = 30 mm, f/2)

High-NA case — `(r/f)` is no longer small.  Tests the **exact**
ray-sphere intersection vs the paraxial `r²/(2R)` approximation
that fails here by ~25 %.  After best-fit removal the residual
~200 mw RMS is the genuine higher-order content disagreement
between trace engines.

![L9 fast f/2 plano-convex](images/fig_variety_L9_fast_f2.png)

### L10 — Convex-plano (flat front, curved back)

Flipped L1 — the classic "bent the wrong way" SA case.  Shows
more spherical aberration than L1 at the same focal length;
tests that the sign of the back-surface sag flips correctly.

![L10 convex-plano BK7](images/fig_variety_L10_convex_plano.png)

### L11 — Thin equiconvex BK7 (t = 0.5 mm)

L3 with t = 0.5 mm instead of 4.1 mm.  Thin-lens limit — the
sag-induced asymmetries shrink to nothing; tests that the
conversion handles tiny lens thickness cleanly.

![L11 thin equiconvex](images/fig_variety_L11_thin.png)

### L12 — Air-gap doublet (2 × PCX BK7, 5 mm gap)

Multi-element compound system with an internal air gap.  Tests
a 4-surface trace and the prescription-builder support for
non-cemented elements.

![L12 air-gap doublet](images/fig_variety_L12_airgap_doublet.png)

### L13 — Infinity-conjugate plano-convex

Object at 1 km ≈ ∞; the standard "collimated input, focus at
back focal plane" case.  Reveals a slight reduction in Conv-A
precision (10⁻¹¹ → 10⁻⁷ % of OPD RMS) from FP roundoff over the
very long object-side air integration.  Still excellent.

![L13 infinity conjugate](images/fig_variety_L13_infinity.png)

## How to reproduce

```bash
cd OPDPy_Lumenairy_Crosscheck
python xcheck_lens_variety.py
```

Requires:
* Lumenairy 3.8.2+ (for `eval_image_plane_wfe`)
* OPDPy 0.1.0+
* rayoptics 0.9.8+
* Optiland 0.6.0+
* (optional) ZOSPy 2.1.5+ with Zemax OpticStudio Pro/Premium for
  the 5th-source Zemax column (requires Python 3.10–3.13 since
  ZOSPy's `pythonnet` dependency doesn't yet have 3.14 wheels)

Runtime: ~3 min for 13 lenses × 4 sources at N_pupil = 31×31;
~5 min when the Zemax 5th source is enabled.

## See also

* [Validation and Accuracy](Validation-and-Accuracy) — the
  primary index of Lumenairy's in-tree validation suite (27
  files, ~300 numerical tests).
* [What's New in 3.8.0](What's-New-in-3.8.0) — introduced
  `eval_image_plane_wfe`, `remove_low_order_aberrations`,
  `first_order_data` for image-plane wavefront analysis.
* [What's New in 3.8.2](What's-New-in-3.8.2) — added
  `image_plane='paraxial'|'best_rms'|'best_pv'` and
  `sphere_tangent='vertex'|'exit_pupil'` for cross-library
  convention matching.
* [Phase Conventions and Inter-Library Comparison](Phase-Conventions-and-Inter-Library-Comparison)
  — explains the absolute-phase vs chief-relative OPD
  convention difference that shows up in the multi-library
  Gaussian-beam comparison.
