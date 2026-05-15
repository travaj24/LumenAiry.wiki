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
| **Analyze** | [[Function Reference Analysis]] · [[Function Reference Polarization]] · [[Function Reference Through-Focus]] | Beam metrics, Strehl, PSF/MTF, Zernike, image-plane WFE, polarisation analysis, through-focus + tolerancing. |
| **Optimise** | [[Function Reference Optimization]] | `design_optimize`, merit-term library, JAX-traceable variants. |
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
| `richards_wolf_focus(pupil_jones, NA, wavelength, ...)` | High-NA vector focal-field computation per Richards-Wolf integrals. |
| `debye_wolf_psf(NA, wavelength, ...)` | Debye-Wolf PSF for an idealised pupil. |

## Partial coherence (`lumenairy.coherence`)

| Function | What it does |
|---|---|
| `koehler_image(object_field, illumination_NA, ...)` | Köhler-illumination imaging through a system; integrates over an angular spectrum of source angles. |
| `extended_source_image(source_field, source_angles, ...)` | General partial-coherence imaging from a sampled extended source. |
| `mutual_coherence(fields, dx)` | Mutual coherence matrix $\Gamma(\mathbf{r}_1, \mathbf{r}_2) = \langle E(\mathbf{r}_1) E^*(\mathbf{r}_2)\rangle$ along the central row $y = 0$.  Returns `(Γ, x)` with `Γ.shape = (N_x, N_x)`.  Restricted to the central row for memory (full 2-D Γ would be `N_y · N_x · N_y · N_x`); see [[Physics-X-Coherence-and-Polychromatic#mutual_coherence]] for the rationale. |

## Detector / wavefront sensing (`lumenairy.detector`)

| Function | What it does |
|---|---|
| `apply_detector(E, pixel_pitch, fill_factor, dark_current, ...)` | Pixelate, integrate, and add detector noise to a field's intensity. |
| `shack_hartmann(E, dx, lenslet_pitch, lenslet_f, ...)` | Simulate a Shack-Hartmann sensor and return centroid offsets. |

## Thin-film coatings (`lumenairy.coatings`)

| Function | What it does |
|---|---|
| `coating_reflectance(stack, wavelength, angle, polarization)` | Multilayer transfer-matrix reflectance / transmittance. |
| `quarter_wave_ar(n_substrate, wavelength)` | Single-layer quarter-wave AR film (designed by index). |
| `broadband_ar_v_coat(n_substrate, wavelength_range)` | The legacy name confusingly combines two coating types: a true **V-coat** is a narrow-band 2-3-layer AR with a V-shaped reflectance notch at a design wavelength, while a **broadband AR (BBAR)** uses 4+ layers for ~3% reflectance across hundreds of nm.  The current function implements the BBAR variant — the "v_coat" suffix is a misnomer kept for back-compat.  Use `bbar_coating()` (4.7+ alias) in new code; `broadband_ar_v_coat` will be deprecated in 5.0. |

## Interferometry (`lumenairy.interferometry`)

| Function | What it does |
|---|---|
| `simulate_interferogram(E_test, E_ref, dx, tilt=0.0)` | Two-beam interferogram intensity. |
| `phase_shift_extract(frames, method='4-step')` | N-step phase-shifting interferometry. |
| `fringe_spacing(opd, wavelength, axis='x')` | Local fringe period. |

## Freeform surfaces (`lumenairy.freeform`)

| Function | What it does |
|---|---|
| `surface_sag_xy_polynomial(X, Y, coeffs)` | Polynomial freeform sag `Σ C_ij x^i y^j`. |
| `surface_sag_zernike_freeform(X, Y, aperture, coeffs)` | Zernike-coefficient sum applied as additive sag. |
| `surface_sag_chebyshev(X, Y, aperture, coeffs)` | Chebyshev-tensor freeform sag. |
| `surface_sag_freeform(X, Y, kind, **params)` | Dispatcher for the three above. |

## Ghost analysis (`lumenairy.ghost`)

| Function | What it does |
|---|---|
| `enumerate_ghost_paths(prescription, max_bounces=2)` | All double-bounce ghost paths through an optical system. |
| `ghost_analysis(prescription, wavelength, ...)` | Trace each ghost path and return the resulting intensity at the image plane. |

## BSDF surface scatter (`lumenairy.bsdf`)

| Symbol | Role |
|---|---|
| `BSDFModel`, `LambertianBSDF`, `GaussianBSDF`, `HarveyShackBSDF` | Plug-in scatter models. |
| `make_bsdf(kind, **params)` | Factory. |
| `sample_scatter_rays(bsdf, n_rays, ...)` | Monte-Carlo sampler for stray-light analysis. |

## RCWA gratings (`lumenairy.rcwa`)

| Function | What it does |
|---|---|
| `thin_grating_efficiency_1d(phase_levels, *, wavelength, period, orders, ...)` | **Scalar thin-grating approximation** of per-order diffraction efficiency (no S-matrix interface matching).  Renamed from `rcwa_1d` in 4.4 because the implementation has always been the scalar approximation, not genuine RCWA.  For 1-D rigorous coupled-wave analysis, use an external tool (S4, inkstone, grcwa). |
| `grating_efficiency_vs_wavelength(phase_levels, *, period, wavelengths, orders, ...)` | Sweep `thin_grating_efficiency_1d` across a wavelength array; returns per-order × per-wavelength efficiency. |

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
| `thorlabs_lens(part_number, wavelength)` | Look up a Thorlabs catalog part by part number. |
| `THORLABS_CATALOG` | Dict of all bundled parts. |
| `load_zmx_prescription(path)`, `load_zemax_prescription_txt(path)` | Import Zemax `.zmx` and `.txt`. |
| `export_zemax_lens_data(prescription, path)`, `export_zemax_zmx(prescription, path)` | Export to Zemax. |
| `load_codev_seq(path)`, `export_codev_seq(prescription, path)` | CodeV `.seq` round-trip. |
| `load_quadoa_qos(path)`, `export_quadoa_qos(prescription, path)` | Quadoa `.qos` round-trip; export currently writes the geometry-only subset (no aspheric / freeform fields). |
| `scale_prescription(prescription, factor)` | Geometric self-similar rescale (all radii / thicknesses / apertures multiplied by `factor`).  Use for unit conversion (`factor=1e-3` for mm→m input) or focal-length-target fast-fits. |

See **[[Function Reference Prescriptions]]** for the prescription
dict format, full parameter detail, and round-trip examples.

## DOE / I/O (`lumenairy.doe`)

| Function | What it does |
|---|---|
| `create_periodic_phase_mask(N, dx, phase_cell, cell_pixel_size)` | Tile a user-supplied complex `phase_cell` (NxN, radians) at its native `cell_pixel_size` onto the simulation grid. |
| `create_microlens_array(N, dx, pitch, focal_length, ...)` | MLA built from `apply_thin_lens(local_only)`. |
| `create_diffractive_lens(N, dx_m, focal_length_m, wavelength_m)` | Continuous-phase $\exp(-ikr^2/2f)$ thin-lens equivalent — the kinoform $n \to \infty$ limit. |
| `create_kinoform(N, dx_m, focal_length_m, wavelength_m, n_levels=8)` | Multi-level quantized phase profile (etched DOE / SLM). First-order efficiency = $\mathrm{sinc}^2(1/n_\mathrm{levels})$. |
| `create_fresnel_zone_plate(N, dx_m, focal_length_m, wavelength_m, binary=True, n_zones=None)` | Classical amplitude FZP (`binary=True`, ~10% efficiency) or Rayleigh-Wood phase FZP (`binary=False`, ~40%). |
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
| `get_glass_index(name, wavelength)` | Real refractive index. |
| `get_glass_index_complex(name, wavelength)` | `n + i κ`. |
| `GLASS_REGISTRY` | Dict of all registered materials (Schott, Ohara, Hoya, IR materials). |

## System propagation (`lumenairy.system`)

| Function | What it does |
|---|---|
| `propagate_through_system(E_in, prescription, wavelength, dx, ...)` | End-to-end: prescription input → image-plane output, with all per-surface phase screens, in-glass ASM, optional Fresnel/absorption, and optional ray-trace correction. |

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
