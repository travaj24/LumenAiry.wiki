# Function Reference — Coronagraphs

LumenAiry ships a small set of canonical coronagraph building
blocks: focal-plane occulters (classical Lyot mask, scalar
vortex), downstream pupil filters (Lyot stop), and
entrance-pupil apodizers.  They live in
[`lumenairy.elements`](Function-Reference#optical-elements-lumenairy-elements)
and are exposed at the top level (`la.apply_lyot_focal_plane_mask`,
`la.apply_vortex_phase_mask`, `la.apply_lyot_stop`,
`la.apply_apodized_pupil`).

Each helper is a **transmission filter**: it takes a complex field
on a centred grid, returns the same-shape field with the
appropriate amplitude / phase modulation applied.  No
renormalisation — energy blocked by a mask or shaped by an
apodiser is removed from the field, matching the physical
behaviour of the corresponding hardware.

> **Why these are easy.**  The hard part of a coronagraph
> simulation is sampling the diffracted starlight at the focal
> plane at sub-`λ·f/D` resolution.  That falls naturally on the
> [`fraunhofer_propagate_mft`](Function-Reference-Propagation#fraunhofer_propagate_mft)
> machinery; with the MFT family in place these helpers are
> ~10-line analytical filters that compose cleanly.

## Quick chooser

| You want… | Use |
|---|---|
| Block the on-axis stellar core (classical Lyot occulter, hard or soft edge) | [`apply_lyot_focal_plane_mask`](#apply_lyot_focal_plane_mask) |
| Scalar vortex phase mask (charge `l`) at the focal plane | [`apply_vortex_phase_mask`](#apply_vortex_phase_mask) |
| Annular Lyot stop in the downstream pupil | [`apply_lyot_stop`](#apply_lyot_stop) |
| Entrance-pupil graded-transmission apodiser (`cos²`, Gaussian, Sonine, …) | [`apply_apodized_pupil`](#apply_apodized_pupil) |
| Resample focal-plane field at sub-`λ·f/D` resolution | [`fraunhofer_propagate_mft`](Function-Reference-Propagation#fraunhofer_propagate_mft) |

---

## End-to-end pipeline

A canonical vortex+Lyot coronagraph evaluation, written in the
LumenAiry idiom:

```python
import numpy as np
import lumenairy as la

N, dx = 256, 8e-6                # entrance-pupil grid
wl = 1.31e-6                     # wavelength
D = 0.8 * N * dx                 # entrance pupil diameter
f = 0.1                          # 100 mm equivalent focal length

# 1. Build the entrance pupil and (optionally) apodise it.
E_pup = np.ones((N, N), dtype=np.complex128)
E_pup = la.apply_aperture(E_pup, dx,
                            shape='circular', params={'diameter': D})
# Comment in for an APLC-style apodisation:
# E_pup = la.apply_apodized_pupil(E_pup, dx, diameter=D,
#                                   apodization='cos2')

# 2. Forward propagate to the focal plane with sub-lam/D sampling
#    via Fraunhofer-MFT.
dx_focal = wl * f / (N * dx)               # natural focal pitch
E_foc = la.fraunhofer_propagate_mft(
    E_pup, f, wl, dx, dx_focal, N)

# 3. Apply the focal-plane mask -- choose ONE of:
E_foc = la.apply_vortex_phase_mask(E_foc, dx_focal, charge=2)
# E_foc = la.apply_lyot_focal_plane_mask(E_foc, dx_focal,
#                                          mask_diameter=4 * (wl * f / D),
#                                          profile='hard')
# (4 lambda*f/D, the standard Lyot-occulter size; dx_focal = lambda*f/(N*dx)
# is the natural focal pitch, distinct from lambda*f/D.)

# 4. Back to the pupil plane.
E_back = la.fraunhofer_propagate_mft(
    E_foc, f, wl, dx_focal, dx, N)

# 5. Filter through the Lyot stop.
E_lyot = la.apply_lyot_stop(E_back, dx, outer_diameter=0.85 * D)

# 6. Forward propagate to the final imaging plane and measure
#    contrast.
psf, dx_psf = la.compute_psf(E_lyot, wl, f, dx, normalize='none')
ref_psf, _ = la.compute_psf(E_pup, wl, f, dx, normalize='none')
print(f'on-axis intensity ratio: '
      f'{psf.max() / ref_psf.max():.3e}')
```

For a charge-2 vortex + 0.85 D Lyot stop **on a 256×256 grid via
`fraunhofer_propagate_mft`**, the on-axis intensity ratio is
suppressed by 2-3 orders of magnitude relative to the
un-coronagraphed pupil.  This is sampling-limited, not
architecture-limited: the theoretical contrast of an ideal
charge-2 vortex on a clean circular pupil approaches the float64
floor (~10⁻¹²) when the focal plane is oversampled by 4-8×;
realistic hardware floors (chromatic vortex retardance,
fabrication errors) put real-world space-coronagraph designs in
the 10⁻⁸ to 10⁻¹⁰ band (see Mawet et al. 2010 for charge-2
chromatic limits).  Raising the Lyot stop to 0.95 D and the
vortex to charge 4 yields ~5-6 orders of contrast in this same
demo at small inner working angles.  See
[`validation/elements/test_elements.py`](https://github.com/travaj24/LumenAiry/blob/main/validation/elements/test_elements.py)
for the test-harness version of the above.

---

## `apply_lyot_focal_plane_mask`

```python
apply_lyot_focal_plane_mask(E_in, dx, mask_diameter, *,
                            profile='hard', sigma=None,
                            xc=0.0, yc=0.0, dy=None) -> E_out
```

Focal-plane occulter — the classical Lyot mask.  Blocks the
on-axis stellar PSF core, leaving diffracted starlight to
propagate through the downstream Lyot stop.

| Parameter | Description |
|---|---|
| `E_in` | Complex `(Ny, Nx)` focal-plane field. |
| `dx` | Focal-plane grid spacing [m]. |
| `mask_diameter` | Diameter of the occulting mask [m].  Coronagraphs typically size in units of `λ·f/D` — 2-4 `λ·f/D` for ground-based, smaller for space. |
| `profile` | `'hard'` (default), `'gaussian'`, or `'sin2'`.  See below. |
| `sigma` | Gaussian width [m] for `profile='gaussian'`.  Defaults to `mask_diameter / 6`. |
| `xc`, `yc` | Mask centre [m]. |
| `dy` | y-pitch [m].  Defaults to `dx`. |

**Profile shapes**

| `profile` | Transmission `T(r)` | When to use |
|---|---|---|
| `'hard'` | `0` inside, `1` outside | Reference classical Lyot.  Introduces Gibbs ringing into the Lyot pupil → limits final contrast. |
| `'gaussian'` | `1 - exp(-r² / (2 σ²))` | Smooth-edged mask.  Trades inner working angle for cleaner final contrast.  Approximates the Roddier-style band-limited mask. |
| `'sin2'` | `sin²(π r / D)` inside, `1` outside | Simple band-limited mask in the Kuchner-Traub family.  Smooth transition at the edge. |

Energy blocked by the mask is removed (not renormalised).

---

## `apply_vortex_phase_mask`

```python
apply_vortex_phase_mask(E_in, dx, *, charge=2,
                        xc=0.0, yc=0.0, dy=None) -> E_out
```

Scalar focal-plane vortex.  Applies an azimuthal phase
`exp(i · l · θ)` where `l = charge` and `θ` is the polar angle
around `(xc, yc)`.

Combined with a downstream Lyot stop this is the
**vector-/scalar-vortex coronagraph** — the standard architecture
for high-contrast imaging at small inner working angles.

| Parameter | Description |
|---|---|
| `E_in` | Complex `(Ny, Nx)` focal-plane field. |
| `dx` | Focal-plane grid spacing [m]. |
| `charge` | Topological charge `l`.  Even charges (2, 4, 6, 8, …) produce nulls at the chief; charge 2 (AGPM design [Mawet et al. 2005]) and charge 4 are the standard astronomical values. |
| `xc`, `yc` | Vortex centre [m]. |
| `dy` | y-pitch [m]. |

**Notes**

- Amplitude is unchanged (pure phase mask); the energy
  redistribution happens at the downstream Lyot stop.
- The phase at the exact centre (`r = 0`) is mathematically
  undefined; this routine sets it to zero.  The simulated mask
  still aliases slightly even at very fine grids — the
  central-pixel ambiguity is $\ell$-fold for charge $\ell$ (a
  charge-2 vortex has 2-fold ambiguity at $r = 0$; charge-4
  has 4-fold), so higher charges benefit more from oversampling.
  Use an oversampled focal-plane sampling
  ([`fraunhofer_propagate_mft`](Function-Reference-Propagation#fraunhofer_propagate_mft)
  with a small `dx_out`) to minimise the alias.
- Sign convention follows the rest of the library:
  ``exp(-i ω t)`` time dependence, ``θ = atan2(y - yc, x - xc)``.
- **Charge vs throughput.**  Higher even charges deepen the
  on-axis null (cleaner contrast at small angular separations)
  at the cost of a larger inner working angle (IWA) and lower
  off-axis throughput.  Rough scaling on a clear circular pupil:
  IWA scales roughly linearly in $\ell/2$; the off-axis PSF-peak
  intensity throughput at separation $\alpha < \alpha_\mathrm{IWA}$
  scales as $(\alpha/\alpha_\mathrm{IWA})^{2(\ell-1)}$ for $\ell \ge 2$
  even — so a charge-4 vortex has $\alpha^6$ off-axis suppression
  rather than $\alpha^2$.  For ground-based AO-corrected
  observation choose charge 2 for maximum off-axis throughput;
  for space-based deeper-contrast targets choose charge 4 or 6
  and accept the IWA penalty.  See [[Physics-XII-Coronagraphy]]
  for the convention disambiguation (three different "throughput"
  scalings appear in the literature).

---

## `apply_lyot_stop`

```python
apply_lyot_stop(E_in, dx, *, outer_diameter, inner_diameter=0.0,
                xc=0.0, yc=0.0, dy=None) -> E_out
```

Downstream pupil annular aperture used in the pupil plane
following a coronagraphic focal-plane mask.  Functionally
equivalent to
[`apply_aperture(..., shape='annular', ...)`](Function-Reference#optical-elements-lumenairy-elements)
but named to match coronagraph literature and given a more
ergonomic kwarg surface.

| Parameter | Description |
|---|---|
| `E_in` | Complex `(Ny, Nx)` pupil-plane field. |
| `dx` | Pupil-plane grid spacing [m]. |
| `outer_diameter` | Stop outer diameter [m].  Typically 0.85-0.95 × entrance pupil. |
| `inner_diameter` | Optional central obstruction [m].  Use for systems with secondary obscurations, or for tight contrast tuning. |
| `xc`, `yc` | Stop centre [m]. |
| `dy` | y-pitch [m]. |

Rule of thumb: for a hard-edge focal plane mask use
`outer = 0.85 D`, `inner = 0`; for a vortex coronagraph use
`outer = 0.95 D` and the same `inner = 0`.  Specialty designs
(shaped-pupil, APLC) need design-specific stops; build them
directly via
[`apply_aperture`](Function-Reference#optical-elements-lumenairy-elements)
with a custom mask.

---

## `apply_apodized_pupil`

```python
apply_apodized_pupil(E_in, dx, diameter, *,
                     apodization='cos2', exponent=2,
                     sigma=None, xc=0.0, yc=0.0,
                     dy=None) -> E_out
```

Entrance-pupil apodiser.  Replaces the hard-edge pupil with a
smooth amplitude distribution that suppresses the high-frequency
diffraction wings of the PSF.  Used at the entrance pupil of
apodized-pupil Lyot coronagraphs (APLC, Soummer 2005) and
shaped-pupil coronagraphs (Kasdin et al. 2003) — a simpler-to-
evaluate analog of the optimal Kasdin / Soummer apodisations.

| `apodization` | Profile (with `ρ = 2 r / D ∈ [0, 1]`, zero outside) | Notes |
|---|---|---|
| `'cos2'` (default) | `T(ρ) = cos²(π/2 · ρ)` | Hanning-window-style soft edge.  First null at ~1.5 `λ·f/D`, sidelobes ~30 dB below peak. |
| `'cos_power'` | `T(ρ) = cosⁿ(π/2 · ρ)` with `n = exponent` | Higher `n` ⇒ smoother edge, fainter sidelobes, wider core. |
| `'gaussian'` | `T(ρ) = exp(-(r / σ)² / 2)` | Pure Gaussian (Strehl-optimal for a fixed-area pupil).  Requires `sigma`. |
| `'sonine'` | `T(ρ) = (1 - ρ²)^exponent` | Sonine / Bracewell family.  `exponent = 1` is the simple Bartlett taper. |

Energy removed by the apodisation is NOT renormalised.

> **Optimal apodisation.**  These analytic profiles are starting
> points, not optimal in the Kasdin / Soummer / Vanderbei sense.
> For target contrast curves use these baselines and refine with
> the prolate-spheroidal or shaped-pupil designs from the
> coronagraph-design literature.

---

## See also

- [[Function Reference Propagation]] — the **MFT family**
  (`fresnel_propagate_mft`, `fraunhofer_propagate_mft`,
  `angular_spectrum_propagate_mft`) is what makes
  coronagraph-grid propagation tractable.  Without them you'd
  need to zero-pad the input pupil by the coronagraph-zoom
  factor.
- [[Function Reference Analysis]] — `compute_psf`,
  `radial_power_bands` (encircled energy → contrast curves),
  `polychromatic_psf` (chromatic broadband contrast).
- [[Function Reference]] — the optical-elements table at the
  top level for everything else (apertures, masks, Zernike,
  turbulence).
- `validation/elements/test_elements.py` — the test that
  demonstrates >100x on-axis suppression for a charge-2 vortex
  + 0.85 D Lyot stop.

## References

[1] **Lyot, B.** (1939). The study of the solar corona without
   an eclipse. *Monthly Notices RAS* **99**, 580.
[2] **Mawet, D., Riaud, P., Absil, O., Surdej, J.** (2005).
   Annular Groove Phase Mask Coronagraph.  *ApJ* **633**, 1191.
[3] **Soummer, R.** (2005).  Apodized Pupil Lyot Coronagraphs for
   Arbitrary Telescope Apertures.  *ApJ* **618**, L161.
[4] **Kasdin, N.J., Vanderbei, R.J., Spergel, D.N., Littman, M.G.**
   (2003).  Extrasolar planet finding via optimal apodized-pupil
   and shaped-pupil coronagraphs.  *ApJ* **582**, 1147.
[5] **Soummer, R., Pueyo, L., Sivaramakrishnan, A., Vanderbei, R.J.**
   (2007).  Fast computation of Lyot-style coronagraph
   propagation. *Opt. Express* **15**, 15935.  (The matrix-Fourier-
   transform approach that the MFT propagator family implements.)
