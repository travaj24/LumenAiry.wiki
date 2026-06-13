# Function Reference

Complete index of every function and class exported from
`lumenairy`.  Modules with deep API surfaces have their own
detail pages; smaller modules are listed inline with short
descriptions.

> **Sign and unit conventions in one line:** `exp(-i ω t)`, SI
> metres for everything spatial, vacuum wavelengths in metres,
> grids `(Ny, Nx)` centred at `(N//2, N//2)`.  See
> [[Theory and Conventions]] for the full rules.

## By tier — what to read first

The library is organised in tiers that mirror a typical
end-to-end workflow:

| Tier | Pages | When |
|---|---|---|
| **Build a system** | [[Function Reference Sources]] · [[Function Reference Prescriptions]] · [[Function Reference Lenses]] | Defining the optical system (sources, prescriptions, lens elements). |
| **Propagate** | [[Function Reference Propagation]] · [[Function Reference Advanced Propagators]] · [[Function Reference Asymptotic]] | Free-space propagation (ASM / Fresnel / Fraunhofer) and the specialty propagators (GBD, HFPI, MHS, sub-aperture). |
| **Trace** | [[Function Reference Raytrace]] | Geometric ray-trace, ABCD, Seidel, spot / fan, first-order data, JAX-traceable trace. |
| **Gratings / metasurfaces** | [[Function Reference RCWA]] · [[Function Reference PMM]] | Rigorous vector grating solvers — RCWA (Fourier Modal Method) and PMM (Polynomial Modal Method, no-floor for metals / TM), plus the scalar thin-grating quick estimate. |
| **Analyze** | [[Function Reference Analysis]] · [[Function Reference Polarization]] · [[Function Reference Through-Focus]] | Beam metrics, Strehl, PSF/MTF, Zernike, image-plane WFE, polarisation analysis, through-focus + tolerancing. |
| **Optimise** | [[Function Reference Optimization]] · [[Function Reference Operator Algebra]] · [[Function Reference Constraints and Multi-Objective]] | `design_optimize`, merit-term library, JAX-traceable variants, multi-objective + constraint handling. |
| **Persist** | [[Function Reference Storage]] | Unified HDF5 / Zarr field storage. |
| **Backend** | [[Function Reference Backend]] | NumPy / CuPy / JAX dispatch, FFT helpers, backend-aware RNG. |
| **Memory** | [[Function Reference Memory]] | RAM budgeting, batch-size selection, pyFFTW plan / thread tuning. |

## Detail pages

- **[[Function Reference Lenses]]** — every refractive element:
  `apply_thin_lens`, `apply_spherical_lens`, `apply_aspheric_lens`,
  `apply_real_lens`, `apply_real_lens_traced` *(plus the
  `_jax` variant for autodiff)*, `apply_real_lens_maslov` *(plus
  `_jax`)*, `apply_cylindrical_lens`, `apply_grin_lens`,
  `apply_axicon`, surface-sag helpers, `check_grid_vs_apertures`
  pre-flight, `recommend_grid_for_prescription` (auto-sized grid
  from EFL / aperture / wavelength), `close_worker_pool` (release
  the persistent traced-lens worker pool at shutdown).
- **[[Function Reference Propagation]]** — classical free-space:
  ASM, tilted ASM, Fresnel, Fraunhofer, Rayleigh-Sommerfeld,
  Scalable-ASM, resampling, FFT / cache backend control.
- **[[Function Reference Advanced Propagators]]** —
  specialty propagators: smart dispatcher `propagate(...)`,
  Gaussian Beamlet Decomposition (`propagate_gbd_*`),
  Huygens-Fresnel Path Integration (`propagate_hfpi_*`), vector
  HFPI for polarised fields, sub-aperture patch decomposition,
  multi-Huygens-surface pipelines (`MhsPipeline`), and the
  Van-Vleck-corrected Huygens-Fresnel propagator.
- **[[Function Reference Sources]]** — Gaussian / HG / LG modes,
  tilted plane waves, point sources, top-hat, annular, fiber, LED,
  Bessel.
- **[[Function Reference Analysis]]** — beam metrics, Strehl,
  PSF/MTF, OPD extraction, Zernike decomposition, image-plane
  reference-sphere WFE, best-fit low-order aberration removal.
- **[[Function Reference Raytrace]]** — sequential ray tracer
  (`trace`, `trace_prescription`, `raytrace_system`), Seidel
  coefficients (`seidel_wfe`, `seidel_field_sweep`,
  `seidel_coefficients`), ABCD (`system_abcd`, `lens_abcd`),
  paraxial first-order data (`first_order_data`,
  `find_paraxial_focus`, `find_stop`, `compute_pupils`,
  `refocus`), spot diagrams and ray fans, prescription helpers
  (`find_lenses`, `surfaces_from_elements`,
  `surfaces_from_prescription`), world-frame tracing for folded
  designs (`world_surfaces_from_prescription`, `trace_world`,
  `paraxial_focus_world`), grating diffraction-order shift
  (`apply_doe_phase_traced`), JAX-traceable trace (`trace_jax`,
  `JaxRayState`, conversion utilities).
- **[[Function Reference Optimization]]** — `design_optimize` plus
  the merit-term zoo (focal length, Strehl, RMS wavefront,
  match-ideal-system, Zernike-coefficient, **`LGAberrationMerit`**,
  tolerance-aware, …) and the parameterization classes.
- **[[Function Reference Asymptotic]]** — phase-space asymptotic
  propagator: `fit_canonical_polynomials`, `aberration_tensor`,
  `propagate_modal_asymptotic`, `LGAberrationMerit`, plus LG / HG
  basis utilities and Wick moments.  See also the conceptual
  overview at [[Phase-Space Asymptotic Propagator]].
- **[[Function Reference Polarization]]** — `JonesField`, Jones
  matrices, polarizers, waveplates, Stokes / DOP / ellipse
  analysis.
- **[[Function Reference Prescriptions]]** — prescription dict
  format, builders (`make_singlet`, `make_doublet`,
  `make_cylindrical`, `make_biconic`), Thorlabs catalog, Zemax
  `.zmx` / `.txt` and CodeV `.seq` import-export.
- **[[Function Reference Through-Focus]]** — through-focus scan,
  best-focus search, `Perturbation` / `apply_perturbations`,
  `tolerancing_sweep`, `monte_carlo_tolerancing`.
- **[[Function Reference Storage]]** — unified HDF5 / Zarr API,
  `append_plane`, `load_planes`, `JonesField` persistence,
  `TempFieldStore`.
- **[[Function Reference Backend]]** — `array_namespace`,
  `is_numpy_array` / `is_cupy_array` / `is_jax_array`,
  `to_numpy` / `to_backend`, backend-aware FFT helpers,
  `RandomState`, `CUPY_AVAILABLE` / `JAX_AVAILABLE` flags.
- **[[Function Reference Memory]]** — `set_max_ram`,
  `available_memory_bytes`, `memory_info`, `estimate_op_memory`,
  `pick_batch_size`, `print_memory_report`,
  `set_pyfftw_planner`, `warmup_fft_plans`, `set_fft_threads`.
- **[[Function Reference Coronagraphs]]** — Lyot focal-plane
  mask, scalar vortex, Lyot stop, entrance-pupil apodizer.  Pair
  with the MFT propagator family for the focal-plane-zoom
  pipeline.
- **[[Function Reference Adaptive Optics]]** — `DeformableMirror`
  (Gaussian-IF actuator grid), `zernike_modal_basis` /
  `slope_to_modal` (SH-WFS reconstructor), `LeakyIntegrator`
  (closed-loop control law).  Compose with `shack_hartmann` and
  `generate_turbulence_screen` for end-to-end AO simulation.
- **[[Function Reference RCWA]]** — the native rigorous
  Fourier-Modal-Method grating solver: `rcwa_efficiency_1d/2d`,
  `rcwa_jones_1d/2d`, `RCWAStack` / `RCWAResult`, S-matrix /
  eigenmode machinery, the Li inverse rule, segment builders, and
  order-convergence / extrapolation helpers.
- **[[Function Reference PMM]]** — the native Polynomial Modal
  Method (non-Fourier, no accuracy floor): `pmm_efficiency_1d`,
  `pmm_jones_1d/2d`, slanted / segmented variants, `PMMStack` /
  `PMM2DStack`, and the `grating_convergence_class` corner-singularity
  diagnostic.  See also **[[Internal-Field-Reconstruction]]** for
  per-layer modal-amplitude recovery and
  **[[Partial-Coherence-Sources]]** for partially-coherent grating
  illumination.
- **[[Function Reference Materials and Coatings]]** — the
  `Material` dispersive-table class, glass registry, thin-film
  transfer-matrix coatings, and AR / V-coat designers.
- **[[Function Reference Grating Geometry]]** — `SegmentStackGeometry`
  and the one-object cross-section builder that exports to every
  solver family.
- **[[Function Reference Operator Algebra]]** — the composable
  field-operator algebra (`lumenairy.algebra`) used to assemble
  systems from primitives.
- **[[Function Reference Constraints and Multi-Objective]]** —
  constraint terms and multi-objective (Pareto) optimisation on
  top of `design_optimize`.

The remaining modules are summarised below.

---

## Optical elements (`lumenairy.elements`)

| Function | What it does |
|---|---|
| `apply_mirror(E_in, R, wavelength, dx, ...)` | Curved-mirror phase (radius `R`); positive `R` = concave / converging.  For mirrors, "positive R" means centre-of-curvature on the **reflection side** — equivalent to the source side for forward-propagating light, the Zemax mirror convention.  This is a different rule from the refractive-surface "transmission side" rule in [[Glossary]] §"Sign and unit conventions". |
| `apply_aperture(E_in, dx, shape, params={...}, ...)` | Hard aperture stop.  `shape` is `'circular'`, `'square'`, `'annular'`, or `'custom'`; `params` is a dict with shape-specific keys (e.g. `{'diameter': D}` for circular, `{'inner': r1, 'outer': r2}` for annular, `{'width_x': L, 'width_y': L}` for rectangular).  An older positional `size=` form is accepted as an alias for the diameter; new code should use the explicit `params={}` dict to make the shape-key relationship clear. |
| `apply_gaussian_aperture(E_in, dx, w, ...)` | Soft Gaussian apodisation of width `w`. |
| `apply_mask(E_in, mask)` | Multiply by an arbitrary complex mask (DOE, attenuator, polarizer pattern). |
| `zernike(n, m, rho, theta)` | Single Zernike `Z_n^m` evaluated on polar coords (alias of `analysis.zernike_polynomial` for ergonomics). |
| `apply_zernike_aberration(E_in, dx, aperture, coeffs)` | Apply a Zernike-coefficient aberration map as a phase screen. |
| `generate_turbulence_screen(N, dx, r0, L0, ...)` | Synthetic atmospheric phase screen via Kolmogorov / von Kármán PSD.  Returned as a real radian array — apply as `E_out = E_in * np.exp(1j * screen)`.  For polychromatic sims, regenerate the screen scaled by `λ_ref / λ` for each wavelength rather than reusing a single wrapped screen — the mod-$2\pi$ wrapping at one wavelength is not the mod-$2\pi$ wrapping at another, so naive reuse aliases. |
| `apply_lyot_focal_plane_mask(E_in, dx, mask_diameter, profile='hard'/'gaussian'/'sin2')` | Focal-plane occulter (classical Lyot mask). |
| `apply_vortex_phase_mask(E_in, dx, charge=2)` | Scalar vortex phase mask. |
| `apply_lyot_stop(E_in, dx, outer_diameter, inner_diameter=0)` | Downstream pupil annulus. |
| `apply_apodized_pupil(E_in, dx, diameter, apodization='cos2'/'cos_power'/'gaussian'/'sonine')` | Entrance-pupil apodiser. |

## Polarization (`lumenairy.polarization`)

See **[[Function Reference Polarization]]** for the deep page.
Covers `JonesField`, Jones matrices, polarizers, waveplates, the
polarized-source helpers, and Stokes / DOP / polarization-ellipse
analysis.

## Vector diffraction (`lumenairy.vector_diffraction`)

| Function | What it does |
|---|---|
| `richards_wolf_focus(pupil, wavelength, NA, f, dx_pupil, N_focal=None, dx_focal=None, z_planes=None, polarization='x')` | High-NA vector focal-field computation per the Richards-Wolf integrals.  Returns the full `(Ex, Ey, Ez)` complex focal field plus `(x_focal, y_focal)` coordinates.  **Why use it at high NA:** at small NA the focused light is nearly a flat sheet, so a scalar PSF is fine.  But a high-NA lens bends rays through steep angles, and tilting an electric-field arrow tips part of it along the optical axis — a real **longitudinal $E_z$** component appears, and the focal spot stops being round (it elongates along the input polarisation).  Richards-Wolf integrates over those steep angles to capture exactly this vector effect; the scalar Debye-Wolf PSF cannot. |
| `debye_wolf_psf(pupil, wavelength, NA, f, dx_pupil, ...)` | Debye-Wolf PSF for an idealised pupil (the scalar high-aperture diffraction integral). |

## Partial coherence (`lumenairy.coherence`)

| Function | What it does |
|---|---|
| `koehler_image(object_field, illumination_NA, ...)` | Köhler-illumination imaging through a system; integrates over an angular spectrum of source angles. |
| `extended_source_image(source_field, source_angles, ...)` | General partial-coherence imaging from a sampled extended source. |
| `mutual_coherence(fields, dx)` | Mutual coherence matrix $\Gamma(\mathbf{r}_1, \mathbf{r}_2) = \langle E(\mathbf{r}_1) E^*(\mathbf{r}_2)\rangle$ along the central row $y = 0$.  Returns `(Γ, x)` with `Γ.shape = (N_x, N_x)`.  Restricted to the central row for memory (full 2-D Γ would be `N_y · N_x · N_y · N_x`); see [[Physics-X-Coherence-and-Polychromatic#computing-gamma-from-an-ensemble]] for the rationale. |

## Detector / wavefront sensing (`lumenairy.detector`)

| Function | What it does |
|---|---|
| `apply_detector(E, pixel_pitch, fill_factor, dark_current, ...)` | Pixelate, integrate, and add detector noise to a field's intensity. |
| `shack_hartmann(E, dx, lenslet_pitch, lenslet_f, ...)` | Simulate a Shack-Hartmann sensor and return centroid offsets. |

## Thin-film coatings (`lumenairy.coatings`)

| Function | What it does |
|---|---|
| `coating_reflectance(stack, wavelength, angle, polarization)` | Multilayer transfer-matrix reflectance / transmittance. |
| `coating_reflectance_jax(...)` | JAX-differentiable twin of `coating_reflectance` for coating-design optimisation. |
| `quarter_wave_ar(n_substrate, wavelength_center)` | Single-layer quarter-wave AR film (returns `[(n_layer, thickness)]` with $n_\text{layer}=\sqrt{n_\text{sub}}$, ambient-side first). |
| `broadband_ar_v_coat(n_substrate, wavelength_center)` | 2-layer **V-coat** AR design — a low-index (MgF₂-like, $n{=}1.38$) layer on the air side over a high-index (TiO₂-like, $n{=}2.3$) layer next to the substrate.  Returns `[(n, d)]` layers in `coating_reflectance` order (ambient-side first — load-bearing: substrate-first would model an HR stack instead).  **Intuition:** like noise-cancelling headphones for light — the second reflection comes back exactly out of phase with the first and the two cancel, killing the surface reflection at the design wavelength. |
| `get_coating_material_index(material, wavelength)` | Thin-film coating-material index from the bundled `COATING_MATERIAL_REGISTRY` (dielectric AR/HR materials, with validity-range warnings). |

## Interferometry (`lumenairy.interferometry`)

| Function | What it does |
|---|---|
| `simulate_interferogram(E_test, E_ref, dx, tilt=0.0)` | Two-beam interferogram intensity. |
| `phase_shift_extract(frames, method='4-step')` | N-step phase-shifting interferometry. |
| `fringe_spacing(opd, wavelength, axis='x')` | Local fringe period. |

## Freeform surfaces (`lumenairy.freeform`)

| Function | What it does |
|---|---|
| `surface_sag_xy_polynomial(X, Y, R=inf, conic=0.0, xy_coeffs=…, ...)` | Base conic plus polynomial freeform departure $\sum C_{ij}\,x^i y^j$. |
| `surface_sag_zernike_freeform(X, Y, R=inf, conic=0.0, zernike_coeffs=…, ...)` | Base conic plus a Zernike-coefficient sum applied as additive sag. |
| `surface_sag_chebyshev(X, Y, R=inf, conic=0.0, cheb_coeffs=…, ...)` | Base conic plus Chebyshev-tensor freeform departure. |
| `surface_sag_q_bfs(X, Y, *, radius, coefficients, r_max, dx, dy=None, ...)` | Forbes **Q-bfs** (best-fit-sphere-subtracted) asphere, $z(r)=z_\text{bfs}(r)+u^2(1-u^2)\sum_m a_m Q_m^\text{bfs}(u^2)$ with $u=r/r_\text{max}$.  The Forbes basis describes the *departure from the best-fit sphere*, which keeps the coefficients small and physically meaningful (slope-bounded), making it the numerically robust way to specify steep aspheres. |
| `surface_sag_q_con(X, Y, *, radius, conic, coefficients, r_max, dx, dy=None, ...)` | Forbes **Q-con** (conic-subtracted) asphere, $z(r)=z_\text{conic}(r)+u^4\sum_m a_m Q_m^\text{con}(u^2)$. |
| `surface_sag_freeform(X, Y, surface_dict)` | Dispatcher: reads the `freeform_type` key (`'xy_polynomial'`, `'zernike'`, `'chebyshev'`, `'q_bfs'`, `'q_con'`) and forwards to the matching function above.  For `'q_bfs'`/`'q_con'` the dict **must** carry `r_max` (the Forbes basis is defined on $u=r/r_\text{max}$). |

## Ghost analysis (`lumenairy.ghost`)

| Function | What it does |
|---|---|
| `enumerate_ghost_paths(n_surfaces)` | All unique 2-bounce ghost reflection paths for `n_surfaces` refracting surfaces — returns a list of `(i, j)` index pairs (`i < j`: light reflects off surface `j` back to `i`, reflects again, then continues to the detector). |
| `ghost_analysis(prescription, wavelength, ...)` | Trace each ghost path and return the resulting intensity at the image plane (Fresnel-product upper-bound magnitudes). |
| `non_sequential_stray_light(prescription, wavelength, *, n_rays=21, semi_aperture=None, top_n=10, bsdf_model=None, seed=None, verbose=True)` | Combined ghost + surface-scatter stray-light report — the single design-review entry point that wraps `ghost_analysis` and adds an optional `BSDFModel` scatter contribution. |
| `retrace_ghost_path(prescription, path, wavelength, *, semi_aperture, n_rays=64, image_plane_z=None, bsdf_model=None)` | Explicitly retrace one ghost `path` (a list of `(surface_index, 'REFLECT'/'TRANSMIT')` steps): launches a ray fan, branches at each surface, and returns actual image-plane spot statistics rather than a magnitude upper bound. |

## BSDF surface scatter (`lumenairy.bsdf`)

| Symbol | Role |
|---|---|
| `BSDFModel`, `LambertianBSDF`, `GaussianBSDF`, `HarveyShackBSDF` | Plug-in scatter models. |
| `make_bsdf(kind, **params)` | Factory. |
| `sample_scatter_rays(bsdf, n_rays, ...)` | Monte-Carlo sampler for stray-light analysis. |

## Gratings and metasurfaces — three engines

LumenAiry ships **three** grating engines, in increasing
rigour and cost.  Reach for them in this order:

- **Thin-grating (scalar)** — the *quick estimate*.  Treats the
  grating as a flat phase stencil (a stained-glass window: the
  light just picks up a position-dependent phase as it passes
  through).  No interface matching, so reflection is forced to
  zero and the answer is only exact in the shallow, low-contrast,
  pure-phase limit.  Microseconds per call; use it for first-cut
  order budgets and DOE sanity checks.
- **RCWA / Fourier Modal Method** — the *rigorous workhorse*.
  Solves Maxwell's equations exactly inside a periodic cell by
  expanding the field in Fourier harmonics and matching S-matrix
  interfaces, so reflection, absorption, polarisation conversion,
  and deep / high-contrast / metallic gratings are all handled
  correctly.  Reach for it for any real metasurface, wire-grid,
  or resonant grating.
- **PMM / Polynomial Modal Method** — the *non-Fourier
  specialist*.  Same rigour as RCWA but expands each homogeneous
  sub-region in polynomials instead of Fourier harmonics, so it
  has **no Gibbs ringing at the walls** and converges
  *spectrally* with the polynomial degree.  Reach for it when
  RCWA struggles: lossy metals, very high index contrast, and TM
  polarisation, where Fourier truncation converges painfully
  slowly.  One-liner: **RCWA is the default; PMM is the
  metal/TM/high-contrast escape hatch with no accuracy floor.**

> External solvers (S4, inkstone, grcwa, EMpy, Meep, RSoft,
> Lumerical) are now only **optional cross-check oracles** — the
> native `rcwa_*` / `pmm_*` engines are rigorous and
> differentiable.  Escalate *within* LumenAiry first.

### Thin-grating (scalar) (`lumenairy.elements.thin_grating`)

| Function | What it does |
|---|---|
| `thin_grating_efficiency_1d(period, n_ridge, n_groove, n_substrate, n_superstrate, depth, duty_cycle, wavelength, angle=0.0, polarization='te', n_orders=11)` | **Scalar thin-grating approximation** of per-order diffraction efficiency.  Treats the grating as a pure phase object $t(x)=\exp\!\big(i k_0 (n-n_\mathrm{sub})\,\text{depth}\big)$ that flips between the ridge and groove value across one period, then takes Fourier coefficients.  Returns `(orders, R_eff, T_eff)` — `R_eff` is **always zero** (no interface matching), and `T_eff` sums to ~1 by energy conservation only while every retained order propagates.  `polarization` is validated but ignored by the scalar model.  Exact only in the shallow, low-contrast limit — escalate to `rcwa_efficiency_1d` for anything deep/high-contrast/metallic. |
| `grating_efficiency_vs_wavelength(period, n_ridge, n_groove, n_substrate, n_superstrate, depth, duty_cycle, wavelengths, order=1, polarization='te', n_orders=11)` | Sweep `thin_grating_efficiency_1d`'s transmitted efficiency for a **single** diffraction `order` across a wavelength array; returns a 1-D efficiency array (one value per wavelength).  Raises if `|order| > n_orders`. |

### RCWA — Fourier Modal Method (`lumenairy.elements.rcwa`)

Rigorous vector coupled-wave analysis: S-matrix interface
matching, eigenmode layer solves, and the Li inverse rule for
correct factorisation at high-contrast TM walls.  See
**[[Function Reference RCWA]]** for the full per-function detail,
conventions, and convergence guidance.

| Symbol | What it does |
|---|---|
| `rcwa_efficiency_1d(period, n_ridge, n_groove, n_substrate, n_superstrate, depth, duty_cycle, wavelength, *, angle=0.0, polarization='te', n_orders=11, formulation='auto', ...)` | Rigorous 1-D binary-grating per-order efficiencies; returns `(orders, R_eff, T_eff)`.  Backend-dispatched (NumPy / CuPy / JAX-differentiable).  `formulation='auto'` picks the Li inverse rule for TM / metals, Laurent's direct rule otherwise.  **Takes refractive index `n`** (the Jones family takes permittivity `eps = n**2`). |
| `rcwa_efficiency_vs_wavelength(...)` | Wavelength sweep of `rcwa_efficiency_1d`. |
| `rcwa_efficiency_2d(...)`, `rcwa_efficiency_2d_shapes(...)`, `rcwa_efficiency_2d_vs_wavelength(...)` | Rigorous 2-D (crossed / patterned) grating efficiencies — analytic rectangle or arbitrary shape list. |
| `prepare_rcwa_2d(...)` → `PreparedRCWA2D` | Pre-factor the 2-D eigenmode problem once, then re-solve cheaply across sources / sweeps. |
| `rcwa_jones_1d(...)`, `rcwa_jones_1d_segments(...)`, `rcwa_jones_2d(...)` | Zeroth-order **Jones** reflection / transmission matrices (polarisation conversion, retardance, diattenuation).  **Take permittivity `eps`.** |
| `rcwa_jones_vs_wavelength(...)`, `rcwa_jones_vs_wavelength_segments(...)` | Dispersive Jones sweeps. |
| `grating_segments(widths, materials)`, `binary_grating_segments(duty_cycle, eps_ridge, eps_groove)`, `interdigitated_grating_segments(...)` | Segment-list builders for arbitrary piecewise-uniform 1-D profiles. |
| `reflective_outcoupling(jones_reflection, *, qwp_angle=None)`, `jones_retardance_diattenuation(jones_reflection)`, `uniaxial_tensor(n_o, n_e, theta, *, phi=0.0)` | Jones post-processing + uniaxial-crystal permittivity tensor builder. |
| `RCWAStack(period, *, period_y=None, n_superstrate=1.0, n_substrate=1.0, n_orders=11, ...)` | Builder/solver for a **multi-layer** 1-D or 2-D stack: `.add_layer(thickness, *, eps=…/eps_cell=…/eps_tensor_cell=…/shapes=…)`, `.set_source(wavelength, theta=…)`, `.solve()` → `RCWAResult`. |
| `RCWAResult` | Solved-stack result: `.efficiencies()` → `(orders, R, T)`, plus zeroth-order Jones and (optionally) retained internal fields. |
| `rcwa_convergence(solver, *, order_params=('n_orders',), bump=4, atol=1e-3, ...)`, `rcwa_extrapolate(values, *, n_orders=None, method='richardson')` | Automated order-convergence sweep + Richardson extrapolation to the infinite-order limit. |
| `rcwa_efficiency_1d_jax(...)` | Deprecated alias — `rcwa_efficiency_1d` is itself JAX-differentiable when fed JAX arrays. |
| `set_blas_threads(n)`, `rcwa_blas_threads()` | Thread control for the dense eigen / linear-algebra core. |

### PMM — Polynomial Modal Method (`lumenairy.elements.pmm`)

Non-Fourier rigorous modal solver (subsectional spectral
elements; Edee 2011).  Converges spectrally in the polynomial
`degree` with no wall-Gibbs and no accuracy floor — the
metal / high-contrast / TM escape hatch.  See
**[[Function Reference PMM]]** for the full detail.

| Symbol | What it does |
|---|---|
| `pmm_efficiency_1d(period, n_ridge, n_groove, n_substrate, n_superstrate, depth, duty_cycle, wavelength, *, angle=0.0, polarization='te', degree=16, elements_per_region=1, grade=True, far_field_orders=21, stabilize=True)` | Rigorous 1-D per-order efficiencies by PMM; returns `(orders, R_eff, T_eff)`.  Raise `degree` for accuracy (spectral knob), `elements_per_region` (with `grade=True`) to resolve metal-corner singularities. |
| `pmm_jones_1d(...)`, `pmm_jones_1d_segments(...)` | 1-D zeroth-order Jones matrices by PMM. |
| `pmm_efficiency_1d_slanted(...)`, `pmm_jones_1d_slanted(...)`, `pmm_jones_1d_slanted_segments(...)` | **Slanted-wall** gratings via a covariant coordinate metric (Li-1999) — PMM's spectral edge over staircased RCWA for blazed / slanted profiles. |
| `pmm_efficiency_1d_segments(...)`, `pmm_graded_segments(profile, n_segments=16)` | Arbitrary piecewise-uniform / graded-index 1-D profiles (graded-index sliced into uniform segments). |
| `pmm_1d(...)` | Low-level single-call PMM driver. |
| `pmm_efficiency_1d_vs_wavelength(...)`, `pmm_jones_1d_vs_wavelength(...)`, `pmm_jones_1d_segments_vs_wavelength(...)` | Dispersive PMM sweeps. |
| `pmm_efficiency_2d(period_x, period_y, eps_pillar, eps_host, x_bounds, y_bounds, n_substrate, n_superstrate, depth, wavelength, *, degree=11, n_orders=11, ...)`, `pmm_efficiency_2d_cell(...)` | Hybrid 2-D PMM for a separable rectangular pillar (Fourier-floored). |
| `pmm_jones_2d(...)` | Full-3×3 anisotropic 2-D Jones solver (including the first 2-D out-of-plane PMM). |
| `pmm_efficiency_2d_staggered(...)` | No-floor staggered 2-D PMM. |
| `prepare_pmm_2d(...)` / `prepare_pmm_2d_cell(...)` → `PreparedPMM2D` | Pre-factored 2-D PMM for sweeps. |
| `pmm_efficiency_2d_vs_wavelength(...)`, `pmm_efficiency_2d_cell_vs_wavelength(...)` | Dispersive 2-D PMM sweeps. |
| `PMMStack(...)`, `PMM2DStack(...)` | Multi-layer PMM stack builders (JAX-differentiable twins). |
| `grating_convergence_class(eps_quadrants)`, `classify_from_grating(...)` | $O(1)$ corner-singularity diagnostic (Li & Granet 2011): predicts whether and how fast *any* modal method converges at a right-angle grating edge, returning the singularity exponent `tau`, the convergence type (I/II/III), and a predicted algebraic decay rate. |

## Multi-configuration / afocal (`lumenairy.multiconfig`)

| Symbol | Role |
|---|---|
| `Configuration(prescription, **overrides)` | One configuration in a multi-config system. |
| `multi_config_merit(configs, merit_fn)` | Combined merit across configurations. |
| `create_zoom_configs(prescription, focal_lengths)` | Build configs for a zoom system. |
| `afocal_angular_magnification(prescription, wavelength)` | Angular magnification of an afocal system. |
| `beam_expander_prescription(M, f1, glass='N-BK7', ...)` | Build a Galilean / Keplerian beam expander prescription. |
| `keplerian_telescope(M, f1)` | Two-lens Keplerian telescope. |

## Through-focus / tolerancing (`lumenairy.through_focus`)

See **[[Function Reference Through-Focus]]** for the deep page.

## Hybrid wave/ray design optimization (`lumenairy.optimize`)

See **[[Function Reference Optimization]]** for the deep page.

## Lens prescriptions (`lumenairy.prescriptions`)

| Function | What it does |
|---|---|
| `make_singlet(R1, R2, d, glass, aperture=25.4e-3, name=None)` | Build a single-element prescription from explicit surface radii.  Convert from a target EFL via $1/f = (n-1)(1/R_1 - 1/R_2)$.  See [Function Reference Prescriptions](Function-Reference-Prescriptions#make_singlet). |
| `make_doublet(R1, R2, R3, d1, d2, glass1, glass2, aperture, name=None)` | Air-spaced or cemented doublet (three radii). |
| `make_cylindrical(R_focus, d, glass, axis='x', aperture, name=None)` | Cylindrical (line-focus) lens. |
| `make_biconic(R1_x, R1_y, R2_x, R2_y, d, glass, ..., aperture, name=None)` | Biconic / toric lens. |
| `thorlabs_lens(part_number)` | Look up a Thorlabs catalog part by part number, returning a prescription dict.  (No wavelength argument — the catalog geometry is wavelength-independent; supply the wavelength later at propagation time.) |
| `make_off_axis_parabola(focal_length, off_axis_angle, clear_aperture, *, glass='__MIRROR__', vertex_radius=None, name=None)` | Build an off-axis parabola (OAP) prescription for the **traced** raytrace path; the `tilt` it writes is the full surface-normal angle, so route it through `apply_real_lens_traced`, not the paraxial `apply_real_lens`. |
| `THORLABS_CATALOG` | Dict of all bundled parts. |
| `load_zemax_zmx(path)`, `load_zemax_prescription_data_txt(path)` | Import Zemax `.zmx` and Prescription-Data `.txt`. |
| `export_zemax_lens_data(prescription, path)`, `export_zemax_zmx(prescription, path)` | Export to Zemax. |
| `load_codev_seq(path)`, `export_codev_seq(prescription, path)` | CodeV `.seq` round-trip. |
| `load_quadoa_qos(path)`, `export_quadoa_qos(prescription, path)` | Quadoa `.qos` round-trip; export currently writes the geometry-only subset (no aspheric / freeform fields). |
| `scale_prescription(prescription, factor)` | Geometric self-similar rescale (all radii / thicknesses / apertures multiplied by `factor`).  Use for unit conversion (`factor=1e-3` for mm→m input) or focal-length-target fast-fits. |
| `normalize_prescription(prescription)` | Canonicalise a prescription dict into the library's internal shape (reconciles the `make_*` factory keys with the Zemax-loader keys). |
| `has_mirrors(prescription)` | `True` iff the prescription contains a reflective surface. |
| `split_prescription_at_mirrors(prescription)` | Split a folded design into per-segment sub-prescriptions at each mirror — the bookkeeping that lets a sequential propagator walk a reflective system. |

See **[[Function Reference Prescriptions]]** for the prescription
dict format, full parameter detail, and round-trip examples.

## DOE / I/O (`lumenairy.doe`)

| Function | What it does |
|---|---|
| `create_periodic_phase_mask(N, dx, phase_cell, cell_pixel_size)` | Tile a user-supplied complex `phase_cell` (NxN, radians) at its native `cell_pixel_size` onto the simulation grid. |
| `create_microlens_array(N, dx, pitch, focal_length, ...)` | MLA built from `apply_thin_lens(local_only)`. |
| `create_diffractive_lens(N, dx, focal_length, wavelength)` | Continuous-phase $\exp(-ikr^2/2f)$ thin-lens equivalent — the kinoform $n \to \infty$ limit. |
| `create_kinoform(N, dx, focal_length, wavelength, n_levels=8)` | Multi-level quantized phase profile (etched DOE / SLM). First-order efficiency = $\mathrm{sinc}^2(1/n_\mathrm{levels})$. |
| `create_fresnel_zone_plate(N, dx, focal_length, wavelength, binary=True, n_zones=None)` | Classical amplitude FZP (`binary=True`, ~10% efficiency) or Rayleigh-Wood phase FZP (`binary=False`, ~40%). |
| `makedammann2d(N, dx, beam_count, period, ...)` | Generate a 2-D Dammann grating phase. |
| `load_phase_file(path)`, `save_phase_file(path, phase)` | Plain-text or NumPy phase round-trip. |
| `load_fits_field(path)`, `save_fits_field(path, E)` | FITS round-trip (requires `[fits]` extra). |

> See **[[Diffractive Optical Elements]]** for how DOEs flow through
> the simulation, the split-and-inject workflow pattern, and the
> silent-drop pitfall to avoid when passing prescriptions containing
> a `Diffractive` element to `apply_real_lens` / `apply_real_lens_traced` /
> `apply_real_lens_maslov`.

## Phase retrieval (`lumenairy.phase_retrieval`)

| Function | What it does |
|---|---|
| `gerchberg_saxton(target_intensity, source_intensity, n_iter, ...)` | Classical GS algorithm. |
| `error_reduction(target, support, n_iter, ...)` | Real-space error-reduction algorithm. |
| `hybrid_input_output(target, support, n_iter, beta=0.9, ...)` | Fienup HIO. |

## Code generation (`lumenairy.codegen`)

| Function | What it does |
|---|---|
| `generate_simulation_script(prescription, output_path, ...)` | Emit a standalone Python script that reproduces a simulation. |
| `generate_script_from_zmx(zmx_path, output_path, ...)` | One-shot convert `.zmx` → standalone script. |
| `generate_script_from_txt(txt_path, output_path, ...)` | Same for `.txt`. |

## Glass catalog (`lumenairy.glass`)

| Symbol | Role |
|---|---|
| `get_glass_index(glass_name, wavelength)` | Real refractive index.  Resolves a **built-in registry first** (in order: `'air'` → 1.0; a callable entry; the built-in 3-term Sellmeier from `SELLMEIER_COEFFICIENTS`); only a `(shelf, book, page)` tuple entry dispatches to the optional external `refractiveindex` database.  Raises a spelling-suggesting `ValueError` for an unknown name. |
| `get_glass_index_complex(glass_name, wavelength)` | Complex index `n + i κ` (`κ > 0` = absorption, the public lossy convention). |
| `list_glasses()`, `search_glasses(pattern)` | Enumerate / substring-search the registry. |
| `GLASS_REGISTRY` | Dict of all registered materials (Schott, Ohara, Hoya, IR materials). |
| `SELLMEIER_COEFFICIENTS`, `GLASS_VALIDITY` | Built-in 3-term Sellmeier coefficient table and per-glass documented wavelength-validity ranges (out-of-range lookups warn). |

> The `refractiveindex` package is the **optional `[glass]` extra**,
> not a hard dependency.  The hard runtime deps are just
> `numpy` / `scipy` / `matplotlib` / `psutil`; everything in the
> built-in registry resolves without it.  For fully tabulated
> dispersive materials beyond the registry, build a
> [`Material`](#materials-and-grating-geometry-lumenairyelements)
> from a CSV.

## Materials and grating geometry (`lumenairy.elements`)

The grating / metasurface engines (RCWA and PMM) share a common
material and cross-section vocabulary.  See
**[[Function Reference Materials and Coatings]]** and
**[[Function Reference Grating Geometry]]** for the deep pages.

| Symbol | Role |
|---|---|
| `Material(wavelengths, n, k=None, *, name=None)` | A tabulated dispersive material — a `wl → ε` callable that linearly interpolates `(n, k)` and raises (no silent extrapolation) outside the table.  `.index(wl)` returns the public lossy index `n + i k` (`k ≥ 0`) for the `n_substrate` / `n_superstrate` slots.  `Material.from_csv(path, *, wl_unit=…)` loads a `wavelength, n[, k]` table (`wl_unit=1e-6` for a µm column).  Feed the `Material` instance straight in as the dispersive permittivity callable — `RCWAStack.add_layer(..., eps=material)` — for wavelength sweeps. |
| `SegmentStackGeometry(period=…)` | Builder for a segmented `(x, z)` cross-section with geometry operations (`add_ridges`, conformal `coat`, interface liners, `fill`) that exports to **any** solver family (`to_pmm_stack`, `to_rcwa_stack`, …) from one object — define the device once, solve it three ways. |
| `BACKGROUND` | Sentinel string (`"__background__"`) for the unfilled / ambient region in a `SegmentStackGeometry`. |

## System propagation (`lumenairy.system`)

| Function | What it does |
|---|---|
| `propagate_through_system(E_in, prescription, wavelength, dx, ...)` | End-to-end: prescription input → image-plane output, with all per-surface phase screens, in-glass ASM, optional Fresnel/absorption, and optional ray-trace correction. |
| `evaluate(prescription, source, *, method='asm', use_gpu=False, ...)` | One-call ergonomic entry: a prescription dict (from a `make_*` builder or a `.zmx` loader) plus a `Source` → `PropagationResult`.  Reads the field, grid spacing, and wavelength straight off the `Source`, so it collapses load-prescription + build-input-field + propagate into a single call. |

## Storage (`lumenairy.storage`)

See **[[Function Reference Storage]]** for the deep page — unified
HDF5 / Zarr API, multi-plane append/load, JonesField persistence,
`TempFieldStore`, and the backwards-compatible aliases.

## Memory-aware batching (`lumenairy.memory`)

| Function | What it does |
|---|---|
| `available_memory_bytes()`, `total_memory_bytes()`, `memory_info()`, `format_bytes(n)` | RAM introspection (uses `psutil` if installed, falls back). |
| `bytes_per_element(dtype)`, `array_bytes(shape, dtype)`, `estimate_op_memory(op, shape, dtype)` | Predict the memory cost of an operation. |
| `pick_batch_size(...)`, `should_split(...)` | Decide whether to chunk an operation. |
| `print_memory_report()` | Pretty memory snapshot. |
| `get_ram_budget()`, `set_max_ram(bytes)` | Read/write the library-wide RAM budget. |

## Plotting (`lumenairy.plotting`)

Convenience wrappers around matplotlib that use the library's
coordinate convention.

| Function | What it does |
|---|---|
| `plot_intensity(E, dx, ax=None, title=None, log=False, ...)` | `|E|²` on physical coordinates. |
| `plot_phase(E, dx, ax=None, ...)` | Wrapped or unwrapped phase. |
| `plot_amplitude_phase(E, dx, ...)` | Side-by-side `|E|` and phase. |
| `plot_field(E, dx, ...)` | HSV-coloured complex field (hue = phase, value = amplitude). |
| `plot_cross_section(E, dx, axis='y', ...)` | Slice through the centre. |
| `plot_planes_grid(planes, ...)` | Multi-panel z-stack. |
| `plot_psf(psf, dx, ...)`, `plot_mtf(mtf, dx_psf, wavelength, f, ...)` | PSF/MTF presets. |
| `plot_stokes(JF, ...)`, `plot_polarization_ellipses(JF, ...)`, `plot_jones_pupil(JF, ...)`, `compute_jones_pupil(...)` | Polarization plots. |
| `plot_beam_profile(E, dx, ...)` | 1-D centred profile with D4σ width annotation. |
| `plot_lens_layout(prescription, ...)` | Cross-section layout of a lens prescription (surfaces, glass, ray bundle). |
| `plot_wavefront(...)`, `plot_opd_fan(...)`, `plot_opd_summary(...)` | Exit-pupil wavefront-error map, OPD ray-fan curves, and a combined OPD summary panel — the classic lens-design aberration plots. |
| `abbe_diagram(...)`, `plot_glass_map(...)` | Abbe diagram / glass map ($n_d$ vs Abbe number $V_d$) for glass selection. |

## Backend introspection

Top-level constants and helpers for runtime backend selection:

| Symbol | Meaning |
|---|---|
| `PYFFTW_AVAILABLE`, `CUPY_AVAILABLE`, `NUMEXPR_AVAILABLE` | True iff the optional package is importable. |
| `available_cpus()` | Affinity-aware CPU count (respects cgroup, taskset, Windows mask). |
| `set_fft_threads(N)`, `set_fft_fallback(bool)`, `reset_fft_backend()` | FFT thread / fallback control. |
| `DEFAULT_COMPLEX_DTYPE`, `set_default_complex_dtype(dtype)`, `get_default_complex_dtype()` | Complex64 / complex128 switch.  **Global process state** — every subsequent call inherits the value.  No `with`-context-manager variant yet (planned); reset explicitly with `set_default_complex_dtype(np.complex128)` after a single-precision block. |

## Progress reporting (`lumenairy.progress`)

| Symbol | Role |
|---|---|
| `ProgressCallback(fn)` | Wrap a user callable as a uniform progress hook. |
| `ProgressScaler(callback, weight, offset)` | Scale a child callback's `fraction` into a sub-range of the parent. |
| `call_progress(callback, phase, fraction, note)` | Internal helper used by long-running functions. |

---

## See also

- [[Home]]
- [[Installation]]
- [[Quickstart]]
- [[Glossary]] — definitions for the acronyms and specialist
  terms used throughout the API surface (DOE, FZP, MFT, SAS,
  Maslov, Petzval, Lyot, étendue, …).
- [[Theory and Conventions]]
- [[Tutorial-First-Propagation]]
- [[Phase-Conventions-and-Inter-Library-Comparison]] — when
  comparing against Zemax / POPPy / prysm / HCIPy outputs.
- [[Validation-and-Accuracy]] — per-function tolerance numbers
  with the corresponding `test_*.py` file.
- [[Function Reference RCWA]] · [[Function Reference PMM]] ·
  [[Internal-Field-Reconstruction]] · [[Partial-Coherence-Sources]] ·
  [[Function Reference Materials and Coatings]] ·
  [[Function Reference Grating Geometry]] ·
  [[Function Reference Operator Algebra]] ·
  [[Function Reference Constraints and Multi-Objective]]

---

*Verified against LumenAiry v5.14.3 (`pip install lumenairy`;
Python 3.10+).  Every signature, default, and return type on this
page was checked against the v5.14.3 `__all__` and module
sources.*
