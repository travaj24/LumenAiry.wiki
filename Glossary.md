# Glossary and conceptual cheat-sheets

A one-page reference for the LumenAiry vocabulary and decision tree
for the most-asked questions in the issue tracker.

## When to use which propagator?

| Regime / question | Use |
|---|---|
| **Near-field / general-purpose** (`z << L² / (N·λ)`) | [`angular_spectrum_propagate`](Function-Reference-Propagation#angular_spectrum_propagate) — the workhorse.  Exact within scalar diffraction theory. |
| **Paraxial, fast, natural-FFT grid** | [`fresnel_propagate`](Function-Reference-Propagation#fresnel_propagate).  Single FFT, ~3× faster than ASM, but the output grid spacing is forced to `λ z / (N · dx)`. |
| **Far field, drop the quadratic phase** | [`fraunhofer_propagate`](Function-Reference-Propagation#fraunhofer_propagate).  Same as Fresnel but skips the input-plane quadratic — assumed negligible at large `z`. |
| **Few-wavelength near field, no aliasing tolerance** | [`rayleigh_sommerfeld_propagate`](Function-Reference-Propagation#rayleigh_sommerfeld_propagate).  Direct convolution with the Green's function; ~4× ASM cost. |
| **Long propagation distance / extreme aspect ratio** | [`scalable_angular_spectrum_propagate`](Function-Reference-Propagation) (SAS).  Three-FFT kernel with variable output pitch. |
| **Off-axis / tilted ASM** | [`angular_spectrum_propagate_tilted`](Function-Reference-Propagation). |
| **Focal-plane zoom at arbitrary sampling / centre** | [The MFT family](Function-Reference-Propagation#arbitrary-output-grid-propagators-mft-family): `fresnel_propagate_mft`, `fraunhofer_propagate_mft`, `angular_spectrum_propagate_mft`.  Bluestein chirp-Z under the hood. |
| **Compound system → image plane, automatic dispatch** | `propagate(E, prescription=...)` (see [[Function Reference Advanced Propagators]]). |
| **Highly-aberrated lens with caustic crossings** | [`apply_real_lens_maslov`](Function-Reference-Lenses) — `-π/2` per caustic via Maslov index. |
| **Specialty: rough-surface / partially-coherent stack** | [`propagate_hfpi`](Function-Reference-Advanced-Propagators) (Huygens-Fresnel Path Integration). |
| **Specialty: very large grids via patches** | [`propagate_subaperture_asymptotic`](Function-Reference-Advanced-Propagators). |

## Sign and unit conventions, in one block

- **Time dependence:** `exp(-i ω t)`.  A converging wave has phase
  that decreases with radius.
- **Spatial units:** SI metres for everything.  Vacuum wavelengths
  in metres.
- **Angles:** radians, measured CCW from +x.
- **Stokes ordering:** `(S0, S1, S2, S3) = (I, Q, U, V)`.
  Right-circular polarisation = `+V`, Jones vector `(1, +i)/√2`.
- **Aperture / lens radius signs:** Positive R means centre-of-
  curvature on the transmission side (Zemax / CodeV convention).
  Biconvex lens: `R1 > 0, R2 < 0`.
- **Field arrays:** shape `(Ny, Nx)`, centred at pixel `(Ny//2, Nx//2)`
  at coordinate `(0, 0)`.

## How does "focal-plane zoom" actually work?

The natural-FFT propagator (`fresnel_propagate` / `fraunhofer_propagate`)
forces output sampling

```
dx_out = λ · z / (N · dx_in)
```

That's set by the discrete FFT — you can't ask for finer sampling
without zero-padding the input.  Zero-padding by factor `k` gives `k×`
finer output sampling but `k²×` memory cost.

The **MFT family** (`fresnel_propagate_mft` etc.) sidesteps this by
using a Bluestein chirp-Z transform instead of an FFT for the forward
step.  This lets you specify the output grid (`dx_out`, `N_out`,
`centre_out`) independently of the input grid.  Cost: `O((N + M)
log(N + M))` per axis vs `O(N² log N)` for the FFT — about the same
for `N ≈ M`, dramatically cheaper than the zero-padding approach
for `M << N` or `M >> N`.

When to use MFT: **whenever your output plane needs sampling that
isn't the natural FFT pitch.**  In practice that's: PSF inspection
(sub-`λ·f/D` core sampling), coronagraph pipelines (focal-plane
mask + back-propagation), off-axis-region inspection (`centre_out`
≠ 0), broadband detector simulation (each wavelength's natural
pitch differs).

## ASM vs Fresnel vs Fraunhofer: in 30 seconds

| Property | ASM | Fresnel | Fraunhofer |
|---|---|---|---|
| FFT count | 2 | 1 | 1 |
| Output grid spacing | same as input | `λ·z / (N·dx)` | `λ·z / (N·dx)` |
| Paraxial approximation | NO | YES (`r² << z²`) | YES (same as Fresnel) |
| Includes quadratic input phase | N/A | YES | NO |
| Best for | general, near-field, high-NA | paraxial mid-field | true far-field (Fresnel #  ≪ 1) |
| Aliasing protection | `bandlimit=True` default | none | none |

## Polarization vocabulary

- **`JonesField`** — 2-component complex field on a 2-D grid.
  Represents fully-polarised light.
- **Jones matrix** — 2×2 complex matrix that mixes Ex / Ey.  Applied
  via `apply_jones_matrix`.
- **Mueller matrix** — 4×4 real matrix on Stokes vectors; LumenAiry
  doesn't ship a dedicated Mueller path but you can build it via
  `stokes_parameters(apply_jones_matrix(jf, J))` for any Jones J.
- **Stokes parameters** — `(S0, S1, S2, S3)` = `(I, Q, U, V)`
  representing intensity and three polarisation differences.
  Right-circular = `+V`.
- **DOP** — degree of polarisation, `√(S1² + S2² + S3²) / S0`.

## Field-aberration vocabulary

- **Lens-exit OPL** (Conv-A) — chief-relative OPL at the last lens
  vertex.  What `apply_real_lens_traced` returns.  The right input
  for downstream ASM propagation through air.
- **Image-plane reference-sphere OPD** (Conv-B) — wavefront error at
  the image plane, referenced to a sphere of radius `img_d_m`
  centred on the chief image point.  The "textbook" Zemax /
  rayoptics / Optiland convention.  Computed by
  `eval_image_plane_wfe`.
- **Paraxial focus** — the image plane derived from the Gauss
  imaging equation `1/v - 1/u = 1/f` + principal-plane offsets.
- **Best-RMS focus** — the image plane that minimises WFE RMS.  Where
  a lab tech aligns by maximising spot intensity.  Available via
  `eval_image_plane_wfe(image_plane='best_rms')`.

## Coronagraph vocabulary

- **Lyot coronagraph** — the classical architecture: pupil → focal-
  plane occulter (Lyot mask) → pupil → Lyot stop (annular pupil
  filter) → image.
- **Vortex coronagraph** — replaces the occulter with a vortex
  phase mask `exp(i·l·θ)`; charge `l = 2, 4, 6, 8` are the standard
  values.  Better inner working angle than Lyot.
- **Lyot stop** — annular pupil filter downstream of the focal-plane
  mask.  Outer = 0.85–0.95 × entrance-pupil diameter.
- **APLC (Apodised-Pupil Lyot Coronagraph)** — adds an entrance-
  pupil apodiser that smooths the pupil edge, suppressing the PSF
  diffraction wings before the Lyot mask sees them.

## Adaptive optics vocabulary

- **r₀** (Fried parameter) — coherence diameter of the atmospheric
  phase screen.  Smaller r₀ = stronger turbulence.  Ground-based
  visible-light values are typically 5-20 cm.
- **L₀** (outer scale) — largest turbulence eddy size.  `np.inf` for
  pure Kolmogorov, finite for von Kármán.
- **WFS** (wavefront sensor) — typically Shack-Hartmann; outputs
  slopes that get reconstructed into modal coefficients.
- **DM** (deformable mirror) — actuator-grid mirror that applies a
  correcting phase.  LumenAiry's `DeformableMirror` is
  Gaussian-influence-function on a Cartesian grid.
- **Closed loop** — sensor → reconstructor → integrator → DM.
  Repeats every WFS frame.

## See also

- [[Theory and Conventions]] — full mathematical derivations.
- [[Migration Guide]] — bridge from POPPy / HCIPy / prysm / Optiland.
- [[Function Reference]] — the API index.
