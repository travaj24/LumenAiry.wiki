# Glossary and conceptual cheat-sheets

A one-page reference for the LumenAiry vocabulary and decision tree
for the most-asked questions in the issue tracker.

## When to use which propagator?

**The one-line intuition.** The headline test $z \ll L^2/(N\lambda)$ is just
the *near-field* condition in disguise: if the propagation distance `z`
is short compared to (aperture-size)² / wavelength, the wave has **not
yet spread into a far-field diffraction pattern**, every plane-wave
component still matters, and the angular spectrum method (ASM) re-sums
all of them *exactly* — making it the safe default.  The cheaper
single-FFT methods are approximations that assume the wave is already
mostly forward-going: **ASM = re-sum every plane wave exactly;
Fresnel / Fraunhofer = drop the steep angles and assume a paraxial,
already-spreading wave.**

| Regime / question | Use |
|---|---|
| **Near-field / general-purpose** ($z \ll L^2/(N\lambda)$ ) | [`angular_spectrum_propagate`](Function-Reference-Propagation#angular_spectrum_propagate) — the workhorse.  Exact within scalar diffraction theory. |
| **Paraxial, fast, natural-FFT grid** | [`fresnel_propagate`](Function-Reference-Propagation#fresnel_propagate).  Single FFT, ~3× faster than ASM, but the output grid spacing is forced to $\lambda z/(N \cdot dx)$. |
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

- **Time dependence:** $\exp(-i \omega t)$.  A converging wave has phase
  that decreases with radius.
- **Spatial units:** SI metres for everything.  Vacuum wavelengths
  in metres.
- **Angles:** radians, measured CCW from +x.
- **Stokes ordering:** `(S0, S1, S2, S3) = (I, Q, U, V)`.
  Right-circular polarisation = `+V`, Jones vector $(1, +i)/\sqrt{2}$.
- **Aperture / lens radius signs:** Positive R means centre-of-
  curvature on the transmission side (Zemax / CodeV convention).
  Biconvex lens: $R_1 > 0, R_2 < 0$.
- **Field arrays:** shape `(Ny, Nx)`, centred at pixel `(Ny//2, Nx//2)`
  at coordinate `(0, 0)`.

## How does "focal-plane zoom" actually work?

**The camera analogy.** Think of the natural-FFT propagator as a camera
with a **fixed zoom and a fixed frame**: you get whatever pixel pitch the
transform hands you (`λ·z / (N·dx)`), and the only way to zoom in is to
make the input grid bigger by zero-padding — which is wasteful.  The
**MFT** (Bluestein chirp-Z) is a camera with **continuous zoom and pan**:
you dial in exactly the output pixel pitch, number of pixels, and centre
you want, and it computes only those pixels.  Why you would ever want
this beyond cost: to Nyquist-sample a diffraction-limited PSF core you
need a few pixels across $\lambda f/D$, which is *far finer* than the natural
FFT pitch — the FFT either can't reach it or wastes a giant zero-padded
grid getting there.

The natural-FFT propagator (`fresnel_propagate` / `fraunhofer_propagate`)
forces output sampling

$$dx_{\mathrm{out}} = \frac{\lambda z}{N \cdot dx_{\mathrm{in}}}$$

That's set by the discrete FFT — you can't ask for finer sampling
without zero-padding the input.  Zero-padding by factor `k` gives `k×`
finer output sampling but `k²×` memory cost.

The **MFT family** (`fresnel_propagate_mft` etc.) sidesteps this by
using a Bluestein chirp-Z transform instead of an FFT for the forward
step.  This lets you specify the output grid (`dx_out`, `N_out`,
`centre_out`) independently of the input grid.  Cost (per axis):
`O((N + M) log(N + M))` for MFT vs `O(N log N)` for the FFT — for
2D outputs, square both numbers.  Roughly comparable when `N ≈ M`,
dramatically cheaper than the zero-padded FFT equivalent
(`O((N·k)² log(N·k))` for `k×`-finer sampling) for `M << N` or
`M >> N`.

When to use MFT: **whenever your output plane needs sampling that
isn't the natural FFT pitch.**  In practice that's: PSF inspection
(sub $\lambda f/D$ core sampling), coronagraph pipelines (focal-plane
mask + back-propagation), off-axis-region inspection (`centre_out`
$\ne 0$), broadband detector simulation (each wavelength's natural
pitch differs).

## ASM vs Fresnel vs Fraunhofer: in 30 seconds

| Property | ASM | Fresnel | Fraunhofer |
|---|---|---|---|
| FFT count | 2 | 1 | 1 |
| Output grid spacing | same as input | $\lambda z/(N \cdot dx)$ | $\lambda z/(N \cdot dx)$ |
| Paraxial approximation | NO | YES ($r^2 \ll z^2$) | YES (same as Fresnel) |
| Includes quadratic input phase | N/A | YES | NO |
| Best for | general, near-field, high-NA | paraxial mid-field | true far-field (Fresnel number $\ll 1$) |
| Aliasing protection | `bandlimit=True` default | none | none |

## Polarization vocabulary

- **`JonesField`** — 2-component complex field on a 2-D grid.
  Represents fully-polarised light.
- **Jones matrix** — 2×2 complex matrix that mixes Ex / Ey.  Applied
  via `apply_jones_matrix`.
- **Mueller matrix** — 4×4 real matrix on Stokes vectors.  For
  **non-depolarising** elements LumenAiry builds a Mueller via
  `stokes_parameters(apply_jones_matrix(jf, J))` for any Jones
  $J$.  *What "depolarising" physically means:* a Jones matrix can
  only **rotate, retard, or attenuate** a fully-polarised beam — it can
  never turn polarised light into *partially* polarised light.  Real
  surfaces that scatter, or that average over a spread of micro-
  orientations (ground glass, rough metal, a partial polariser smeared
  across the beam), genuinely **reduce the degree of polarisation**, so
  they cannot be captured by a single Jones matrix and need the bigger
  4×4 Mueller / coherency-matrix bookkeeping (or a weighted ensemble of
  Jones).  *Where LumenAiry sits:* it is a **non-depolarising,
  single-Jones** library today, but it does ship the simplest
  Stokes-from-Jones helpers — `jones_pupil_to_stokes_unpolarized(J)`
  (the unpolarised-input output Stokes, i.e. Mueller column 0, from a
  Jones pupil), `stokes_to_dop` (returns DOP / DOLP / DOCP),
  `degree_of_polarization`, and `polarization_ellipse`.  Only the
  *general depolarising* Mueller is out of scope.
- **Stokes parameters** — `(S0, S1, S2, S3)` = `(I, Q, U, V)`
  representing intensity and three polarisation differences.
  Right-circular = `+V` under LumenAiry's physics/optics
  convention with Jones vector $(1, +i)/\sqrt{2}$.  The IEEE /
  antenna-engineering convention assigns the opposite handedness
  to RHCP.  **Why you should care:** this IEEE-vs-optics disagreement
  is the single most common source of a **flipped $S_3$ (V) sign bug**
  when porting results between an antenna/radar codebase and an optics
  codebase — always confirm which convention the *other* tool uses
  before comparing $S_3$.  See
  [[Theory-and-Conventions#cross-convention-table]] for the
  full mapping between LumenAiry, Born-Wolf, IEEE, and other
  optical libraries.
- **DOP** — degree of polarisation, $\sqrt{S_1^2 + S_2^2 + S_3^2}/S_0$.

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
  imaging equation $1/v - 1/u = 1/f$ + principal-plane offsets.
- **Best-RMS focus** — the image plane that minimises WFE RMS.  Where
  a lab tech aligns by maximising spot intensity.  Available via
  `eval_image_plane_wfe(image_plane='best_rms')`.

## Grating / metasurface analysis vocabulary

**The escalation ladder.** Scalar diffraction (ASM, Fresnel, Fraunhofer,
`thin_grating_efficiency_1d`) treats a grating as a thin phase/amplitude
screen — fast, but it silently fails once feature sizes approach the
wavelength, the structure is deep, the index contrast is high, or
polarization, near-field coupling and evanescent orders start to matter.
When that happens you **escalate within LumenAiry first** to a *rigorous*
solver that actually solves Maxwell's equations inside the structure.
External solvers (S4, inkstone, grcwa, EMpy, Meep, RSoft, Lumerical) are
now **optional cross-check oracles only** — the rigorous machinery ships
in-house in v5.14.3.  See [[Function-Reference-RCWA]] and
[[Function-Reference-PMM]] for the full API; here are the words.

- **RCWA** (Rigorous Coupled-Wave Analysis) — the **Fourier Modal
  Method**.  Expands the field as a Fourier series in the periodic
  direction(s), turns Maxwell's equations into an eigenproblem per
  layer, and stitches layers with an S-matrix.  This is a *genuinely
  rigorous* solver in v5.14.3, **not** the legacy scalar stand-in.
  Workhorses: `rcwa_efficiency_1d` / `rcwa_efficiency_2d` (per-order
  diffraction efficiencies), `rcwa_efficiency_2d_shapes` (analytic
  shapes), `rcwa_jones_1d` / `rcwa_jones_2d` (the complex 2×2 Jones
  transfer matrix), the `*_vs_wavelength` sweep variants, and the
  unified `RCWAStack` / `RCWAResult` OOP API.  Best for *Manhattan*
  geometries (rectangular ridges, pillars, holes) where the Fourier
  series converges quickly.

- **PMM** (Polynomial Modal Method) — a *non-Fourier* spectral-element
  modal solver.  Instead of Fourier harmonics it uses piecewise
  polynomials across sub-intervals, so it has **no Gibbs/staircase
  accuracy floor at sharp dielectric steps** and handles **slanted**
  sidewalls and **graded / segmented** profiles cleanly — exactly the
  cases where RCWA's Fourier series struggles.  Reach for it when a
  grating is **slanted, blazed, or has a vertical step that RCWA can't
  resolve without huge order counts.**  Public family:
  `pmm_efficiency_1d` (+ `_segments`, `_slanted`, `_vs_wavelength`),
  `pmm_jones_1d` (+ `_segments`, `_slanted`, `_slanted_segments`,
  `_vs_wavelength`), `pmm_efficiency_2d` (+ `_cell`, `_cell_vs_wavelength`,
  `_vs_wavelength`, `_staggered`), `pmm_jones_2d`, the `PMMStack` /
  `PMM2DStack` classes, plus differentiable `*_jax` twins.

- **TE/TM vs s/p** — same physics, two naming conventions.  The 1-D
  RCWA/PMM entry points take `polarization="te"` / `"tm"` (TE = E-field
  along the grating grooves, TM = H-field along the grooves); these are
  the `s` and `p` aliases of the vector chapters.  Always confirm which
  one the *other* tool you are comparing against calls "s".

- **Internal-field reconstruction** — beyond far-field efficiencies, the
  rigorous solvers can reconstruct the **E and H fields *inside* the
  layered structure** (per-layer modal amplitudes from the gap-free
  S-matrix), the flagship v5.14.3 capability.  Handle:
  `RCWAResult.internal_field(z, component=...)`.  Use it to *see* where
  light is absorbed or resonantly trapped, not just how much exits each
  order.  See [[Internal-Field-Reconstruction]].

## Coronagraph vocabulary

- **Lyot coronagraph** — the classical architecture: pupil → focal-
  plane occulter (focal-plane mask, FPM → `apply_lyot_focal_plane_mask`)
  → pupil → Lyot stop (annular pupil filter → `apply_lyot_stop`) →
  image.
- **Vortex coronagraph** — replaces the occulter with a vortex
  phase mask $\exp(i l \theta)$ (`apply_vortex_phase_mask`); charge
  $l = 2, 4, 6, 8$ are the standard values.  Better inner working angle
  than Lyot.
- **Lyot stop** — annular pupil filter downstream of the focal-plane
  mask (`apply_lyot_stop`).  Outer diameter = 0.85–0.95 × entrance-pupil
  diameter (rejects the FPM's diffraction wings).  Inner diameter
  (central obscuration) is typically 0.05–0.20 × entrance-pupil
  diameter on VLT-style setups and is the parameter that primarily
  sets the inner working angle vs throughput trade-off.
- **APLC (Apodised-Pupil Lyot Coronagraph)** — adds an entrance-
  pupil apodiser (`apply_apodized_pupil`) that smooths the pupil edge,
  suppressing the PSF diffraction wings before the FPM sees them.

## Adaptive optics vocabulary

- **r₀** (Fried parameter) — coherence diameter of the atmospheric
  phase screen.  Smaller r₀ = stronger turbulence.  Ground-based
  visible-light values are typically 5-20 cm.
- **L₀** (outer scale) — largest turbulence eddy size.  `np.inf` for
  pure Kolmogorov, finite for von Kármán.
- **WFS** (wavefront sensor) — typically Shack-Hartmann (most
  ground-based night-time AO).  Other architectures: **pyramid
  sensors** (extreme AO + coronagraph-paired systems), **curvature
  sensors** (legacy), **Zernike phase-contrast / Roddier sensors**
  (low-order sensing).  Outputs
  slopes that get reconstructed into modal coefficients.
- **DM** (deformable mirror) — actuator-grid mirror that applies a
  correcting phase.  LumenAiry's `DeformableMirror` is
  Gaussian-influence-function on a Cartesian grid.
- **Closed loop** — sensor → reconstructor → integrator → DM.
  Repeats every WFS frame.

**What LumenAiry actually gives you.** Beyond the definitions above, the
library ships a *runnable* closed loop, so these are the concrete handles
to reach for: `shack_hartmann` and `make_shack_hartmann_wfs` (the sensor),
`zernike_modal_basis` (the mode set), `slope_to_modal` (the slopes →
modal-coefficients reconstructor), `LeakyIntegrator` (the temporal
controller), `DeformableMirror` with `DeformableMirror.fit_phase` and
`apply_dm` (the corrector), and `ao_closed_loop` (the whole sensor →
reconstruct → integrate → DM loop in one call).

## Acronyms used across the wiki

A non-exhaustive index of acronyms used in the physics chapters,
guides, and function reference.  Click the per-page link to find
the term in context.

| Acronym | Expansion | Where defined |
|---|---|---|
| ASM | Angular Spectrum Method | [[Physics-III-Free-Space-Propagation]] |
| BFL / EFL / FFL | Back / Effective / Front Focal Length | [[Physics-V-Ray-Optics-and-Paraxial]] |
| CGH | Computer-Generated Hologram | [[Physics-VIII-Diffractive-Optical-Elements]] |
| Dammann | Dammann grating (binary-phase beam splitter) | [[Physics-VIII-Diffractive-Optical-Elements#4-dammann-gratings-and-beam-splitters]] |
| DM | Deformable Mirror | [[Physics-XI-Adaptive-Optics]] |
| DOE | Diffractive Optical Element | [[Physics-VIII-Diffractive-Optical-Elements]] |
| DOP | Degree Of Polarisation | this page |
| FDE / FDTD | Finite-Difference Eigenmode / Time-Domain | (external — optional cross-check only; for rigorous gratings use the in-house RCWA/PMM below) |
| FOV | Field Of View | [[Physics-V-Ray-Optics-and-Paraxial]] |
| FPM | Focal-Plane Mask (coronagraph occulter) | this page |
| FZP | Fresnel Zone Plate | [[Physics-VIII-Diffractive-Optical-Elements]] |
| GBD | Gaussian Beamlet Decomposition | [[Gaussian-Beamlet-Decomposition]] |
| HFPI | Huygens-Fresnel Path Integration | [[Huygens-Fresnel-Path-Integration]] |
| IFR | Internal-Field Reconstruction (per-layer modal E/H inside a grating stack) | [[Internal-Field-Reconstruction]] |
| IFTA | Iterative Fourier-Transform Algorithm | [[Physics-VIII-Diffractive-Optical-Elements#4-dammann-gratings-and-beam-splitters]] |
| IWA / OWA | Inner / Outer Working Angle | [[Physics-XII-Coronagraphy]] |
| KL | Karhunen-Loeve modes | [[Physics-XI-Adaptive-Optics]] |
| LG / HG | Laguerre-Gauss / Hermite-Gauss | [[Physics-II-Sources]] |
| MFT | Matrix Fourier Transform (Bluestein chirp-Z) | [[Function-Reference-Propagation#arbitrary-output-grid-propagators-mft-family]] |
| MHS | Multi-Huygens Surface | [[Multi-Huygens-Surface-and-Patches]] |
| MTF / OTF / PSF | Modulation Transfer Function / Optical Transfer Function / Point Spread Function | [[Physics-X-Coherence-and-Polychromatic]] |
| NA | Numerical Aperture | [[Theory-and-Conventions]] |
| OPD / OPL | Optical Path Difference / Optical Path Length | [[Physics-VI-Aberrations-and-WFE]] |
| PIAA | Phase-Induced Amplitude Apodisation | [[Physics-XII-Coronagraphy]] |
| PSF | Point Spread Function | [[Physics-X-Coherence-and-Polychromatic]] |
| PV / RMS | Peak-to-Valley / Root-Mean-Square | [[Physics-VI-Aberrations-and-WFE]] |
| PMM | Polynomial Modal Method (non-Fourier rigorous grating solver, in-house) | [[Function-Reference-PMM]] |
| RCWA | Rigorous Coupled-Wave Analysis (Fourier Modal Method, in-house — rigorous, 1-D + 2-D) | [[Function-Reference-RCWA]] |
| RS | Rayleigh-Sommerfeld | [[Physics-III-Free-Space-Propagation]] |
| RW | Richards-Wolf integral | [[Physics-IX-Polarization-and-Vector#4-richardswolf-high-na-focal-fields]] |
| SAS | Scalable Angular Spectrum (Heintzmann-Loetgering-Wechsler 2023) | [[Physics-III-Free-Space-Propagation]] |
| VCC | Vector Vortex Coronagraph | [[Physics-XII-Coronagraphy]] |

Sub-field specialty terms (Seidel coefficients, Strehl /
Maréchal, Airy disc, pincushion / barrel distortion, Petzval
radius, sagittal vs tangential focus, étendue, principal planes,
Greenwood frequency, isoplanatic angle, fitting / servo error,
modal vs zonal AO control, beamlet bundle, complex source point,
asymptotic limit) are defined inline in their primary chapters.
Search the wiki for the term to find the canonical definition.

## See also

- [[Theory and Conventions]] — full mathematical derivations.
- [[Migration Guide]] — bridge from POPPy / HCIPy / prysm / Optiland.
- [[Function Reference]] — the API index.
