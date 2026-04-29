# Function Reference

Complete index of every function and class exported from
`lumenairy`.  Modules with deep API surfaces have their own
detail pages (linked below); the rest are listed inline with
short descriptions.

> **Sign and unit conventions in one line:** `exp(-i ω t)`, SI
> metres for everything spatial, vacuum wavelengths in metres,
> grids `(Ny, Nx)` centred at `(N//2, N//2)`.  See
> [[Theory and Conventions]] for the full rules.

## Detail pages

- **[[Function Reference Lenses]]** — every refractive element:
  `apply_thin_lens`, `apply_spherical_lens`, `apply_aspheric_lens`,
  `apply_real_lens`, `apply_real_lens_traced`,
  `apply_real_lens_maslov`, `apply_cylindrical_lens`,
  `apply_grin_lens`, `apply_axicon`, plus the surface-sag helpers.
- **[[Function Reference Propagation]]** — ASM, tilted ASM,
  Fresnel, Fraunhofer, Rayleigh-Sommerfeld, Scalable-ASM,
  resampling, plus FFT/cache backend control.
- **[[Function Reference Sources]]** — Gaussian / HG / LG modes,
  tilted plane waves, point sources, top-hat, annular, fiber, LED,
  Bessel.
- **[[Function Reference Analysis]]** — beam metrics, Strehl,
  PSF/MTF, OPD extraction, Zernike decomposition.
- **[[Function Reference Raytrace]]** — sequential ray tracer,
  Seidel coefficients, ABCD, spot diagrams, ray fans,
  through-focus.

The remaining modules are summarised below.

---

## Optical elements (`lumenairy.elements`)

| Function | What it does |
|---|---|
| `apply_mirror(E_in, R, wavelength, dx, ...)` | Curved-mirror phase (radius `R`); positive `R` = concave / converging. |
| `apply_aperture(E_in, dx, shape, size, ...)` | Hard aperture stop.  `shape` is `'circular'`, `'square'`, `'annular'`, or `'custom'`. |
| `apply_gaussian_aperture(E_in, dx, w, ...)` | Soft Gaussian apodisation of width `w`. |
| `apply_mask(E_in, mask)` | Multiply by an arbitrary complex mask (DOE, attenuator, polarizer pattern). |
| `zernike(n, m, rho, theta)` | Single Zernike `Z_n^m` evaluated on polar coords (alias of `analysis.zernike_polynomial` for ergonomics). |
| `apply_zernike_aberration(E_in, dx, aperture, coeffs)` | Apply a Zernike-coefficient aberration map as a phase screen. |
| `generate_turbulence_screen(N, dx, r0, L0, ...)` | Synthetic atmospheric phase screen via Kolmogorov / von Karman PSD. |

## Polarization (`lumenairy.polarization`)

| Symbol | Role |
|---|---|
| `JonesField(Ex, Ey, dx, wavelength)` | Container for a vector field; same grid as a scalar field, but two complex components. |
| `apply_jones_matrix(JF, J)` | Multiply by a 2×2 Jones matrix, optionally varying spatially. |
| `apply_polarizer(JF, axis_deg)` | Linear polarizer at the given axis. |
| `apply_waveplate(JF, retardance_rad, axis_deg)` | General linear retarder. |
| `apply_half_wave_plate(JF, axis_deg)`, `apply_quarter_wave_plate(JF, axis_deg)` | Convenience wrappers. |
| `apply_rotator(JF, angle_deg)` | Polarization rotator. |
| `create_linear_polarized(N, dx, wavelength, axis_deg)` | Construct a linearly-polarized plane wave. |
| `create_circular_polarized(N, dx, wavelength, handedness)` | Right- or left-handed circular state. |
| `create_elliptical_polarized(N, dx, wavelength, axis_deg, ellipticity)` | Arbitrary elliptical state. |
| `stokes_parameters(JF)` | `(S0, S1, S2, S3)` per pixel. |
| `degree_of_polarization(JF)` | `√(S1² + S2² + S3²) / S0`. |
| `polarization_ellipse(JF)` | Ellipse parameters `(a, b, ψ, χ)` per pixel. |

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
| `mutual_coherence(E_list, weights)` | Mutual coherence function from a list of field samples. |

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
| `broadband_ar_v_coat(n_substrate, wavelength_range)` | V-coat broadband AR design. |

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
| `rcwa_1d(grating_profile, wavelength, angle, n_orders, ...)` | Rigorous coupled-wave analysis of a 1-D grating. |
| `grating_efficiency_vs_wavelength(grating, wavelengths, ...)` | Sweep wavelength and return per-order efficiency. |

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

| Symbol | Role |
|---|---|
| `single_plane_metrics(E, dx, ...)` | RMS spot, Strehl, encircled energy at one z-plane. |
| `diffraction_limited_peak(...)` | Reference Airy peak for Strehl normalisation. |
| `through_focus_scan(E_in, prescription, z_range, ...)` | Sweep z, compute per-plane metrics. |
| `find_best_focus(scan_result)` | Locate the z that maximises Strehl / minimises RMS. |
| `plot_through_focus(scan_result, ax=None)` | Standard plot. |
| `ThroughFocusResult` | Dataclass returned by `through_focus_scan`. |
| `Perturbation(kind, surface_idx, value)` | Description of a tolerance perturbation. |
| `apply_perturbations(prescription, perturbations)` | Return a perturbed copy of a prescription. |
| `tolerancing_sweep(prescription, perturbations, ...)` | Deterministic sensitivity sweep. |
| `monte_carlo_tolerancing(prescription, distributions, n_trials, ...)` | Random sampling over perturbation distributions. |

## Hybrid wave/ray design optimization (`lumenairy.optimize`)

The optimizer is built from composable **merit terms**.  Build a
`CompositeMerit` from any subset, attach it to a
`DesignParameterization`, and call `design_optimize`.

| Symbol | Role |
|---|---|
| `DesignParameterization(prescription, free_params)` | Maps a flat parameter vector to a perturbed prescription. |
| `MultiPrescriptionParameterization(...)` | Same for multi-element / multi-config systems. |
| `MeritTerm` | Abstract base class. |
| `FocalLengthMerit`, `BackFocalLengthMerit`, `MaxFNumberMerit`, `MinBackFocalLengthMerit` | Geometric targets. |
| `SphericalSeidelMerit`, `StrehlMerit`, `RMSWavefrontMerit`, `SpotSizeMerit` | Image-quality terms. |
| `ChromaticFocalShiftMerit` | Axial colour. |
| `MatchIdealThinLensMerit`, `MatchIdealSystemMerit`, `MatchTargetOPDMerit` | Pull a real prescription toward an ideal target. |
| `ZernikeCoefficientMerit` | Constrain individual Zernike modes of the wavefront. |
| `MultiWavelengthMerit`, `MultiFieldMerit` | Average a child term over wavelengths / field angles. |
| `MinThicknessMerit`, `MaxThicknessMerit` | Manufacturability bounds. |
| `ToleranceAwareMerit(child, perturbations, ...)` | Wraps a child merit so the optimizer minimises the worst-case metric over the given perturbations. |
| `CompositeMerit(terms, weights)` | Sum weighted children. |
| `CallableMerit(callable)` | User-defined Python callable wrapped as a merit term. |
| `EvaluationContext` | Per-call cache passed through the optimizer (avoids re-tracing for repeat metrics). |
| `DesignResult` | Returned by `design_optimize`: `prescription`, `params`, `merit`, `history`. |
| `design_optimize(parameterization, merit, method='LBFGS', ...)` | Run the optimizer. |

## Lens prescriptions (`lumenairy.prescriptions`)

| Function | What it does |
|---|---|
| `make_singlet(focal_length, glass, diameter, shape, wavelength)` | Build a single-element prescription.  `shape`: `'plano-convex'`, `'biconvex'`, `'meniscus'`, etc. |
| `make_doublet(focal_length, glasses, diameter, ...)` | Air-spaced or cemented doublet. |
| `make_cylindrical(focal_length, glass, ...)` | Cylindrical (line-focus) lens. |
| `make_biconic(R_x, R_y, ...)` | Biconic / toric lens. |
| `thorlabs_lens(part_number, wavelength)` | Look up a Thorlabs catalog part by part number. |
| `THORLABS_CATALOG` | Dict of all bundled parts. |
| `load_zmx_prescription(path)`, `load_zemax_prescription_txt(path)` | Import Zemax `.zmx` and `.txt`. |
| `export_zemax_lens_data(prescription, path)`, `export_zemax_zmx(prescription, path)` | Export to Zemax. |
| `load_codev_seq(path)`, `export_codev_seq(prescription, path)` | CODE V `.seq` round-trip. |

## DOE / I/O (`lumenairy.doe`)

| Function | What it does |
|---|---|
| `create_periodic_phase_mask(N, dx, period, depth, ...)` | Periodic phase mask (binary or sinusoidal). |
| `create_microlens_array(N, dx, pitch, focal_length, ...)` | MLA built from `apply_thin_lens(local_only)`. |
| `makedammann2d(N, dx, beam_count, period, ...)` | Generate a 2-D Dammann grating phase. |
| `load_phase_file(path)`, `save_phase_file(path, phase)` | Plain-text or NumPy phase round-trip. |
| `load_fits_field(path)`, `save_fits_field(path, E)` | FITS round-trip (requires `[fits]` extra). |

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

Unified HDF5 / Zarr backend.  Works with any storage path; the
backend is auto-selected by extension or set globally.

| Function | What it does |
|---|---|
| `set_storage_backend('hdf5' \| 'zarr')`, `get_storage_backend()` | Global backend switch. |
| `default_extension()` | Returns `'.h5'` or `'.zarr'`. |
| `append_plane(path, label, E, metadata=None)` | Append one z-plane of a field stack (constant-memory writer). |
| `load_planes(path)`, `list_planes(path)`, `load_plane_by_label(path, label)`, `load_plane_slice(path, slc)` | Read accessors. |
| `write_sim_metadata(path, dict)`, `read_sim_metadata(path)` | Top-level run metadata. |
| `save_field_h5`, `load_field_h5`, `save_planes_h5`, `load_planes_h5`, `save_jones_field_h5`, `load_jones_field_h5`, `append_plane_h5`, `list_h5_contents` | HDF5-only direct helpers (`[hdf5]` extra required). |
| `TempFieldStore` | Context-managed scratch store that auto-deletes. |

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
| `DEFAULT_COMPLEX_DTYPE`, `set_default_complex_dtype(dtype)`, `get_default_complex_dtype()` | Complex64 / complex128 switch. |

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
- [[Theory and Conventions]]
- [[Tutorial: First Propagation]]
