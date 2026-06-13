# Guide: Folded Designs End-to-End

LumenAiry 4.5 added first-class support for **world-frame** ray tracing.  This means you can finally take a Zemax `.zmx` with `COORDBRK` surfaces in it -- a periscope, an off-axis parabola, a 45-degree fold mirror, an unobscured telescope -- and ray-trace it from a script without manually reconciling Zemax's signed-thickness convention with your own bookkeeping.

This guide walks you through the full workflow: load (or build) a folded prescription, convert it to world-frame surfaces, trace rays through the bent axis, and find the paraxial focus -- all in world coordinates.

---

## 1. What's a "folded design"?

A **folded design** is any sequential optical system where the optical axis is not a single straight line.  Typical examples:

* **Periscopes** -- a flat fold mirror redirects the chief ray by 90 degrees or some other tilt.
* **Risley prisms** -- a pair of rotating refractive wedges that steer the chief ray.  Different physics (refraction, not reflection) but the same world-frame bookkeeping (decentered/tilted elements).
* **Off-axis parabolas** -- the parent paraboloid is decentered relative to the chief ray, so the chief ray hits the mirror off-axis and reflects at a non-trivial angle.
* **Schiefspiegler / unobscured telescopes** -- multiple mirrors at small tilts to keep the obscuration out of the beam path.
* **Beam-conditioning chains** -- a series of relay lenses with mirrors and decenters between them.

In Zemax these are represented by special `COORDBRK` surfaces that rotate and/or translate the local coordinate frame between optical surfaces.  LumenAiry stores them as entries in `prescription['coord_breaks']`, each with `tilt_x_deg`, `tilt_y_deg`, `tilt_z_deg`, `decenter_x_m`, `decenter_y_m`, `order` (the Zemax PARM 6 convention: 0 = decenter then tilt, 1 = tilt then decenter), and `thickness_m` (the post-break gap, equivalent to Zemax's DISZ).

**Two coordinate paradigms in LumenAiry:**

* **Local-frame tracing** (`la.trace`) -- each surface advances rays by `thickness` along its own local +z.  Works for any straight-axis design, fails for folds because there's no way to express the tilt of one surface relative to another.
* **World-frame tracing** (`la.trace_world`) -- 4.5+.  Each surface carries `world_origin` (a 3-vector in metres) and `world_R` (a 3x3 local-to-world rotation matrix).  Rays propagate between surfaces in world coordinates; the surface's own intersection / refraction / reflection step is computed in its local frame, then transformed back.

The math behind both is identical -- they agree to numerical precision on un-folded designs -- but only `trace_world` handles bent axes.  See [[Physics-V-Ray-Optics-and-Paraxial]] for the underlying ray-transfer math and how reflections are handled at an oblique mirror.

---

## 2. Loading a folded `.zmx`

Use `la.load_zemax_zmx` exactly as you would for a straight design.  It auto-detects `COORDBRK` surfaces, extracts the decenter/tilt PARM values, and populates a `coord_breaks` list.  Mirrors (`GLAS MIRROR` in Zemax) are tagged with `is_mirror=True` and their post-mirror thicknesses are preserved with the Zemax sign convention (negative thickness after a mirror means "the next gap is travelled in the reversed-z direction in the local frame", which world-frame tracing handles correctly).

```python
import lumenairy as la

presc = la.load_zemax_zmx('my_periscope.zmx')

# What you get back:
print(list(presc.keys()))
# ['name', 'aperture_diameter', 'surfaces', 'thicknesses',
#  'elements', 'all_thicknesses', 'object_distance', 'coord_breaks']

# coord_breaks: list of dicts in surface-number order
for cb in presc['coord_breaks']:
    print(cb)
# {'surf_num': 10, 'decenter_x_m': 0.0, 'decenter_y_m': 0.0,
#  'tilt_x_deg': 45.0, 'tilt_y_deg': 0.0, 'tilt_z_deg': 0.0,
#  'order': 0, 'thickness_m': 0.0}
# {'surf_num': 20, 'decenter_x_m': 0.0, 'decenter_y_m': 0.0,
#  'tilt_x_deg': 45.0, 'tilt_y_deg': 0.0, 'tilt_z_deg': 0.0,
#  'order': 0, 'thickness_m': -0.05}

# elements: full sequential list including mirrors (element_type='mirror')
mirrors = [e for e in presc['elements'] if e['element_type'] == 'mirror']
```

Key fields populated by the loader:

| Field | Meaning |
|---|---|
| `surfaces` | Refracting-only surfaces (for `apply_real_lens` -- wave-optics path). |
| `thicknesses` | Gaps between refracting surfaces. |
| `elements` | Full sequential list including mirrors and their surface numbers. |
| `coord_breaks` | List of `COORDBRK` entries; empty `[]` if no folds. |
| `all_thicknesses` | Gaps between ALL elements (refracting + mirror). |
| `object_distance` | Distance from the stop/source plane to the first refracting surface. |

> **Loader-specific key sets.**  The eight keys above are exactly
> what `load_zemax_zmx` returns.  The text-prescription loader
> `la.load_zemax_prescription_data_txt` returns a *different* set: it
> shares `name`, `aperture_diameter`, `surfaces`, `thicknesses`,
> `elements`, `all_thicknesses`, and `object_distance`, but it has
> **no `coord_breaks`** (the PRESCRIPTION DATA text export carries no
> COORDBRK rows) and instead adds `wavelength` and `units` from the
> header.  If you need a single predictable schema regardless of the
> source, run the dict through `la.normalize_prescription` first — it
> fills the canonical superset (both `surfaces`/`elements`, both
> thickness lists, and the optional metadata keys with safe defaults).

**Sign and unit conventions:**  All distances are in **metres**, regardless of the `.zmx` file's `UNIT` keyword (mm, cm, inches, m -- the loader normalises).  All tilts are in **degrees** (matching the Zemax convention).  Decenters are in metres.

---

## 3. Building one by hand

You don't need a `.zmx` -- a hand-built dict works identically.  The format mirrors what the loader produces: a `surfaces` list, a parallel `thicknesses` list, and an optional `coord_breaks` list.  The key trick is to assign explicit `surf_num` values so the world-frame builder can interleave the surfaces and coord-breaks in the right order.

**Worked example: 45-degree periscope.**  Plano-convex N-BK7 singlet at the front, a flat fold mirror 50 mm downstream, and a detector plane 50 mm post-fold in the +y direction.

```python
import numpy as np
import lumenairy as la

periscope = {
    'surfaces': [
        # 1: Front of singlet (R=50mm, air->N-BK7)
        {'radius': 50e-3, 'glass_before': 'air',
         'glass_after': 'N-BK7', 'surf_num': 1},
        # 2: Back of singlet (flat, N-BK7->air)
        {'radius': float('inf'), 'glass_before': 'N-BK7',
         'glass_after': 'air', 'surf_num': 2},
        # 15: Fold mirror (flat, tagged via glass_after='MIRROR')
        {'radius': float('inf'), 'glass_before': 'air',
         'glass_after': 'MIRROR', 'surf_num': 15},
        # 25: Detector (flat air-air, image plane)
        {'radius': float('inf'), 'glass_before': 'air',
         'glass_after': 'air', 'surf_num': 25},
    ],
    'thicknesses': [
        3e-3,    # singlet center thickness
        0.05,    # 50 mm gap to fold mirror
        0.0,     # mirror is at zero thickness w.r.t. its own break
        0.0,     # detector
    ],
    'aperture_diameter': 0.010,
    'coord_breaks': [
        # Tilt the frame 45 deg about x (inbound to the mirror)
        {'surf_num': 10, 'tilt_x_deg': 45.0, 'order': 0,
         'thickness_m': 0.0},
        # After the mirror, tilt 45 deg again about x and travel -50 mm
        # along the (now folded) +z so the detector ends up 50 mm
        # downstream in world +y.
        {'surf_num': 20, 'tilt_x_deg': 45.0, 'order': 0,
         'thickness_m': -0.05},
    ],
}
```

A few things to notice:

1. **`glass_after='MIRROR'` is a marker**, not a glass.  4.5's `surfaces_from_prescription` recognises the string and sets `is_mirror=True` automatically, replacing `glass_after` with `glass_before` (because reflection doesn't change the surrounding medium).  You can also set `is_mirror=True` explicitly.
2. **`surf_num` values don't have to be contiguous.**  The world-frame builder sorts events by `surf_num`, so leaving gaps lets you insert future surfaces without renumbering.
3. **The Zemax-signed `thickness_m = -0.05`** on the second coord-break is the canonical "post-mirror reversed thickness" -- in Zemax, after a mirror the +z direction flips, so a 50 mm gap is encoded as `-50` in the surface table.  `world_surfaces_from_prescription` knows about this convention and applies it correctly.
4. **The `order` field** matches Zemax PARM 6: `0` (default) = decenter then tilt, `1` = tilt then decenter.  For pure tilts (no decenter) this makes no difference.

To replace the flat fold with an off-axis parabola, you'd swap surface 15 to `{'radius': -0.2, 'glass_after': 'MIRROR', 'conic': -1.0, 'surf_num': 15}` -- a concave parabolic mirror with vertex 50 mm downstream of the singlet, tilted 45 degrees by the surrounding coord-breaks.

---

## 4. Converting to world-frame surfaces

Once the dict is built (loaded or hand-rolled), call `la.world_surfaces_from_prescription` to get a list of `Surface` objects with their world-frame metadata populated.

```python
wsurfs = la.world_surfaces_from_prescription(periscope)
```

What `world_surfaces_from_prescription` does:

1. Calls `surfaces_from_prescription(presc)` to get base `Surface` objects (with `radius`, `glass_before/after`, `is_mirror`, `thickness`, `surf_num`, etc.).
2. Builds an interleaved event list of `(surf_num, kind, payload)` tuples mixing optical surfaces and `coord_breaks` entries.
3. Walks the events in `surf_num` order, maintaining a running `(origin, R)` pair (3-vector + 3x3 rotation).  Each coord-break updates the frame using the Zemax PARM convention; each optical surface inherits the current `(origin, R)`, gets cloned, has its `world_origin` and `world_R` populated, and is appended to the output.  After an optical surface, the cursor advances by that surface's `thickness` along the new local +z.

Inspecting the output:

```python
for i, s in enumerate(wsurfs):
    print(f's{i} ({s.label}, surf_num={s.surf_num}, is_mirror={s.is_mirror}):')
    print(f'  world_origin = {s.world_origin * 1e3} mm')
    print(f'  world_R[:, 2] (local +z) = {s.world_R[:, 2]}')

# s0 (S1, surf_num=1, is_mirror=False):
#   world_origin = [0. 0. 0.] mm
#   world_R[:, 2] (local +z) = [0. 0. 1.]
# s1 (S2, surf_num=2, is_mirror=False):
#   world_origin = [0. 0. 3.] mm
#   world_R[:, 2] (local +z) = [0. 0. 1.]
# s2 (S3, surf_num=15, is_mirror=True):
#   world_origin = [0.  0. 53.] mm
#   world_R[:, 2] (local +z) = [0.        0.70710678 0.70710678]
# s3 (S4, surf_num=25, is_mirror=False):
#   world_origin = [0. 50. 53.] mm
#   world_R[:, 2] (local +z) = [0. 1. 0.]
```

The mirror sits at `(0, 0, 53 mm)`; the detector ends up at `(0, 50 mm, 53 mm)`, 50 mm post-fold in world +y.  The detector's local +z points along world +y -- that's the bent axis.

For an un-folded prescription (no `coord_breaks`, or an empty list), the result is identical to `la.surfaces_from_prescription`, except each surface gets an identity `world_R` and a cumulative `(0, 0, z)` origin populated.  That's harmless: `trace_world` and `trace` give identical results on straight-axis designs.

---

## 5. Tracing rays through the bent axis

`la.trace_world(rays, world_surfaces, wavelength)` is the workhorse.  The input rays are expressed in **world coordinates**; the output `TraceResult` carries ray history in each surface's **local frame** (one entry per surface).

```python
chief = la.make_ray(x=0.0, y=0.0, L=0.0, M=0.0, wavelength=1.31e-6)
result = la.trace_world(chief, wsurfs, 1.31e-6)

# Image-plane ray bundle (in the detector's local frame)
rb = result.image_rays
print(f'local (x, y, z) = ({rb.x[0]*1e3:.3f}, '
      f'{rb.y[0]*1e3:.3f}, {rb.z[0]*1e3:.3f}) mm')
```

The image-plane ray's `(x, y, z)` is given in the **detector's local frame**, where local +z is normal to the detector and local +x / +y span the detector face.  To get the ray's world position, apply the detector's frame transform:

```python
det = wsurfs[-1]
local_pos = np.array([rb.x[0], rb.y[0], rb.z[0]])
world_pos = det.world_origin + det.world_R @ local_pos
print(f'world position = {world_pos * 1e3} mm')
# world position = [0. 50.  53.] mm
```

The same pattern works for ray directions: `world_dir = det.world_R @ np.array([rb.L[0], rb.M[0], rb.N[0]])`.

For a bundle of marginal rays at multiple field angles, use `la.make_rings`, `la.make_fan`, or `la.make_grid` to build the ray bundle, then trace exactly as above.

```python
rays = la.make_rings(semi_aperture=4e-3, num_rings=3, rays_per_ring=8,
                     field_angle=0.0, wavelength=1.31e-6)
result = la.trace_world(rays, wsurfs, 1.31e-6)
print(f'{int(result.image_rays.alive.sum())} of {rays.alive.size} rays survived')
```

---

## 6. Paraxial focus in world coordinates

For designs where you need the **paraxial image location** -- e.g. to place a detector, to seed a through-focus scan, or to feed a wave-optics propagator -- use `la.paraxial_focus_world`.  It traces a chief ray and a paraxial-marginal ray through the world surfaces, finds the closest-approach point between the two emergent rays, and returns the focus position and the image-plane normal direction.

```python
focus, normal = la.paraxial_focus_world(wsurfs, 1.31e-6)
print(f'paraxial image @ {focus * 1e3} mm in world coords')
print(f'image-plane normal = {normal}')
# paraxial image @ [ 0.    47.2  53.  ] mm in world coords
# image-plane normal = [0. 1. 0.]
```

For the periscope, the paraxial focus lands at world
`(0, ~47.2 mm, 53 mm)`.  Working through the geometry for a
plano-convex BK7 singlet (R₁ = 50 mm, R₂ = ∞, t = 3 mm) at
λ = 1.31 µm where n ≈ 1.504:

| Quantity | Value |
|---|---|
| EFL = R₁ / (n − 1) | 99.17 mm |
| H′ offset from back vertex | −1.99 mm (inside the lens) |
| BFL = EFL + H′_offset | 97.17 mm |
| Post-fold distance to focus | BFL − 50 mm gap = **47.17 mm** |

The image-plane normal points along world +y — the post-fold
direction.  The naïve "EFL − thickness − gap" mental shortcut
gives 46.17 mm and is off by ~1 mm because it double-counts the
principal-plane offset (the EFL is already measured from the
front principal plane, which sits ~2 mm inside the lens behind
the back vertex).  For a thick singlet use BFL minus the
post-back-vertex gap, or trust the function's traced result.

> An earlier wiki revision printed `46.32 mm` here, derived from
> the EFL − thickness − gap shortcut.  The correct number is
> ~47.2 mm; the function returns the traced value directly.

This function is **robust to mirror reflections and Zemax-signed thicknesses** because it uses actual ray traces, not paraxial matrix multiplication.  Any sign-convention issues in the prescription are reconciled by the ray tracer itself.

By default the marginal ray is launched at 1/10 of the smallest finite semi-diameter in the surface list, which gives a strict paraxial result without numerical-conditioning problems.  If no surface declares a finite `semi_diameter`, the fallback is a fixed **1 mm** launch height (`aperture_radius = 1e-3`) — it does *not* read the top-level `aperture_diameter`.  Because the smallest finite semi-diameter wins, an intermediate stop that is narrower than the entrance pupil sets the marginal-ray height automatically, which is usually what you want (the limiting aperture sets the actual marginal ray).  If you specifically want a higher sample for aberration sensitivity — or a fold prescription has no finite semi-diameters at all and you don't want the 1 mm default — override with `aperture_radius=...`.

> **Why 1/10 and not the full aperture?**  The closest-approach focus is only "paraxial" if the marginal ray stays close enough to the axis that spherical aberration doesn't bend it.  Think of it like measuring the slope of a curve: you want a small enough step that you're reading the tangent, not the chord.  At 1/10 of the limiting semi-diameter the ray is well inside the paraxial zone yet far enough from the axis that the chief-vs-marginal convergence is numerically well-conditioned (two nearly-parallel rays give an ill-posed closest-approach solve).  Launch it at the full aperture instead and you'd be measuring the *aberrated* crossing, not the Gaussian image.

For aberrated systems (large field or fast lenses) the closest-approach point will be perturbed from the true geometric image.  As a rough magnitude: an f/2 system at λ/14 RMS WFE (Maréchal-diffraction-limited) puts the closest-approach paraxial focus ~5–20 µm from the best-RMS focus, scaling with `(f/#)² · λ` and the spherical-aberration coefficient; an f/8 well-corrected lens stays within ~1 µm.  Use `la.through_focus_rms` or `la.find_best_focus` if you need the best-RMS image plane instead.

---

## 7. Wave optics through a fold

Ray tracing is half the story.  For coherent simulation through a
fold mirror — e.g. a free-space optical link with a periscope, or
any OVMM-style architecture with off-axis routing — the wave-optics
path needs explicit handling at the mirror.  Calling
`apply_real_lens` directly on a folded `.zmx` prescription would
silently propagate the *unfolded-equivalent* path and drop the
mirror's curvature phase (if any) along with the world-frame
axis change.  Starting in 4.8 the library raises a `ValueError`
in that case unless the caller opts in to the unfolded equivalent.

The right pattern is `split_prescription_at_mirrors`:

```python
rx = la.load_zemax_zmx('periscope.zmx')
legs = la.split_prescription_at_mirrors(rx)

E = E_in
for leg in legs:
    if leg['kind'] == 'refractive':
        E = la.apply_real_lens(
            E, prescription=leg['prescription'],
            wavelength=wl, dx=dx)
    else:  # mirror
        m = leg['element']
        # The mirror element stores a half-width 'semi_diameter' (m);
        # apply_mirror wants a full clear-aperture *diameter*, so double it.
        sd = m.get('semi_diameter')
        ap = 2.0 * sd if sd else None
        # leg['distance_in'] / leg['distance_out'] (v5.4.6) are the
        # propagation gaps INTO and OUT OF this fold; use them to ASM-
        # propagate the field to the mirror plane and away again.
        E = la.propagate(E, z=leg['distance_in'], wavelength=wl, dx=dx)
        E = la.apply_mirror(
            E, wavelength=wl, dx=dx,
            radius=m.get('radius'),
            conic=m.get('conic', 0.0),
            aperture_diameter=ap)
        E = la.propagate(E, z=leg['distance_out'], wavelength=wl, dx=dx)
```

**What's in each leg.**  `split_prescription_at_mirrors` returns a
list in propagation order.  A refractive leg is
`{'kind': 'refractive', 'prescription': sub_rx}`, where `sub_rx` is
the minimal `{'surfaces', 'thicknesses', 'aperture_diameter', 'name'}`
dict that `apply_real_lens` consumes.  A mirror leg is
`{'kind': 'mirror', 'element': m, 'distance_in': d_in,
'distance_out': d_out}`.  The `distance_in` / `distance_out` gaps
(added in **v5.4.6**) are the free-space distances from the previous
element *to* the mirror and *from* the mirror to the next element,
in metres — propagate by those before and after the reflection so the
field arrives at, and leaves, the mirror plane at the right defocus.
(Earlier releases dropped these gaps, which forced callers to
re-derive the geometry from `all_thicknesses` by hand.)

**Aperture key gotcha.**  The mirror element `m` stores its clear
aperture as `m['semi_diameter']` — a **half-width in metres**, the
same convention as every refractive surface.  `apply_mirror`'s
`aperture_diameter` kwarg expects a full *diameter*, so pass
`2 * m['semi_diameter']`.  There is no `clear_aperture` key on the
element; reaching for one returns `None` and silently disables the
aperture clip.

For a *flat* fold mirror, `apply_mirror` returns the field
unchanged apart from the aperture clip — the propagation direction
flips but the complex-amplitude distribution is unaffected in its
own local +z frame.  For a *curved* fold mirror the focusing phase
is applied.  Neither case automatically rotates the field's
coordinate frame; if your post-fold leg needs to be visualised in
world coordinates, apply the same `world_R` rotation you get from
`world_surfaces_from_prescription` (the ray-side counterpart).

**Polarisation at fold mirrors.**  The scalar `apply_mirror`
applies only the sag (focusing) phase — it has no notion of a
coating.  Since **v5.4.6** the library does ship a Jones-aware
mirror: `JonesField.apply_mirror(wavelength, **kwargs)` dispatches
the scalar `apply_mirror` to both the `Ex` and `Ey` components and
forwards the field's own `dy` for anamorphic grids:

```python
jf = la.JonesField(Ex, Ey, dx)          # two-component (Ex, Ey) field
jf.apply_mirror(wl, radius=R, conic=0.0, aperture_diameter=ap)
```

This is exact for the *phase* part of an **ideal** (phase-only)
fold.  It does **not** model a metallic coating's distinct
$R_s$ / $R_p$ Fresnel amplitudes and phases — for that, build the
2×2 Jones reflection matrix and apply it with
`la.apply_jones_matrix(jf, J)`.  Note also the physical subtlety:
a real reflection reverses the propagation direction and therefore
inverts circular-polarization handedness ($S_3 \to -S_3$);
`JonesField.apply_mirror` leaves the `(Ex, Ey)` basis untouched, so
the caller owns any handedness / world-frame convention (the same
caveat that applies to the scalar path's `world_R`).

**Acknowledging the unfolded equivalent.**  If every mirror in
your design is flat *and* you only care about scalar on-axis
fields, the unfolded-equivalent treatment is physically correct
and faster:

```python
rx['allow_unfolded_equivalent'] = True
E_out = la.apply_real_lens(E_in, prescription=rx,
                            wavelength=wl, dx=dx)
```

But check the `has_mirrors(rx)` predicate first if you're working
from an unknown `.zmx`, and use the split-and-apply pattern by
default — it generalises cleanly to curved mirrors and Jones
handling, where the unfolded equivalent breaks down.

---

## 8. Common pitfalls

1. **Forgetting Zemax-signed post-mirror thicknesses.**  After a mirror in Zemax, the surface-table thickness is encoded as **negative** to express that the +z direction has flipped.  If you build a folded prescription by hand and omit the negative sign, the next coord-break will translate the cursor in the wrong direction.  `world_surfaces_from_prescription` respects the sign correctly; the bug is on the prescription-build side.
2. **Mismatched `surf_num` ordering.**  The world-frame builder sorts events by `surf_num` before walking them.  If you give your coord-breaks higher `surf_num` than the surfaces they're supposed to modify, the break is applied after the wrong surface.  Use the surface-number gaps in the periscope example as a template: optical surfaces at 1, 2, 15, 25; coord-breaks at 10 and 20 (in between).  If you load from a `.zmx` the numbering is already correct -- Zemax assigns surface numbers in order.
3. **Mirror flag from `glass_after`.**  `surfaces_from_prescription` sets `is_mirror=True` either when `ps.get('is_mirror', False)` is set explicitly or when `glass_after` is the marker string `'MIRROR'`.  Both forms work; the `.zmx` loader uses the explicit flag, while hand-built dicts can use either.
4. **Trying to use `la.trace` on world-frame surfaces.**  `trace` advances rays along each surface's `thickness` in the local frame and ignores `world_origin` / `world_R`.  On a folded prescription this gives wrong answers because the local frames aren't consistent across the fold.  Always use `trace_world` for surfaces produced by `world_surfaces_from_prescription`.
5. **Forgetting to map local -> world** when consuming `image_rays`.  The image-plane ray bundle is in the detector's local frame.  If you compare positions to a target in world coordinates, apply `world_origin + world_R @ local` first.

---

## See also

* [[Physics-V-Ray-Optics-and-Paraxial]] -- ray-transfer math, reflection at oblique mirrors, paraxial-focus convergence.
* [[Function-Reference-Raytrace]] -- full signatures for `trace_world`, `world_surfaces_from_prescription`, `paraxial_focus_world`, `make_rings`, `make_fan`, `apply_doe_phase_traced`.
* [[Function-Reference-Prescriptions]] -- `load_zemax_zmx`, `make_singlet`, and other prescription builders.
* [[Diffractive-Optical-Elements]] -- for systems that include a diffractive surface alongside the fold, see the split-and-inject pattern.
* [[Theory-and-Conventions]] -- sign and unit conventions (SI, `exp(-i*omega*t)`).
