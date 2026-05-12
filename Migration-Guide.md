# Migration guide — from POPPy / HCIPy / prysm / Optiland to LumenAiry

A function-by-function mapping for users arriving from the other
Python optics ecosystems.  LumenAiry's design draws from all four
peer libraries; this page is the bridge for users who already think
in one of their idioms.

> The mappings below are not strict equivalences — each library has
> its own design choices, conventions, and edge cases.  Where the
> mapping is approximate or has caveats, a short note explains.

## Quick scan: who is each library best at?

| Library | What it excels at | LumenAiry mapping |
|---|---|---|
| **POPPy** | Astronomical Fourier optics, named telescope models, coronagraph templates | [`apply_real_lens`](Function-Reference-Lenses) + [MFT family](Function-Reference-Propagation#arbitrary-output-grid-propagators-mft-family) + [coronagraph templates](Function-Reference-Coronagraphs) |
| **HCIPy** | Full HCI suite (coronagraphs, AO, atmospheric simulation, control loops) | [coronagraph templates](Function-Reference-Coronagraphs) + [AO primitives](Function-Reference-Adaptive-Optics) + `generate_turbulence_screen` |
| **prysm** | PSF/MTF quality, matrix-DFT focus zoom, OPD-from-Zernike workflows | [`compute_psf`/`compute_mtf`](Function-Reference-Analysis) + [`fraunhofer_propagate_mft`](Function-Reference-Propagation#fraunhofer_propagate_mft) + Zernike helpers |
| **Optiland** | Open-source sequential ray-tracing, lens design, optimisation | [Sequential ray trace](Function-Reference-Raytrace) + [`design_optimize`](Function-Reference-Optimization) |
| **rayoptics** | Paraxial-first sequential ray-trace, image-plane diagnostics | [`first_order_data`](Function-Reference-Raytrace) + `seidel_coefficients` + [`eval_image_plane_wfe`](Function-Reference-Analysis) |

## POPPy → LumenAiry

| POPPy concept | LumenAiry equivalent | Notes |
|---|---|---|
| `poppy.OpticalSystem` | A list of `apply_*` calls or `propagate_through_system(prescription, ...)` | LumenAiry is more imperative; build the chain explicitly. |
| `poppy.Wavefront` | A complex 2-D ndarray (NumPy / CuPy / JAX) + separate `dx`, `wavelength` floats | LumenAiry deliberately exposes the array; no wrapper class. |
| `poppy.CircularAperture` | [`apply_aperture(..., shape='circular', params={'diameter': D})`](Function-Reference#optical-elements-lumenairy-elements) | |
| `poppy.SquareAperture` | `apply_aperture(..., shape='rectangular', params={'width_x': L, 'width_y': L})` | |
| `poppy.FQPM_FFT_aligner` | [`fraunhofer_propagate_mft`](Function-Reference-Propagation#fraunhofer_propagate_mft) with custom `centre_out` | MFT is the standard tool for coronagraph alignment in LumenAiry. |
| `poppy.ZernikeWFE` | [`apply_zernike_aberration`](Function-Reference#optical-elements-lumenairy-elements) | LumenAiry uses OSA / ANSI ordering by default; convert from Noll via `zernike_index_to_nm`. |
| `poppy.coronagraph.LyotCoronagraph` | [`apply_lyot_focal_plane_mask`](Function-Reference-Coronagraphs#apply_lyot_focal_plane_mask) + [`apply_lyot_stop`](Function-Reference-Coronagraphs#apply_lyot_stop) | LumenAiry exposes the components, not a single class. |
| `poppy.FresnelOpticalSystem.propagate_fresnel` | [`fresnel_propagate`](Function-Reference-Propagation#fresnel_propagate) or [`fresnel_propagate_mft`](Function-Reference-Propagation#fresnel_propagate_mft) | The MFT variant when you want non-natural output sampling. |
| `poppy.HexagonAperture` | Build via `apply_mask` with a hand-rolled hex pattern | Hex apertures aren't currently a LumenAiry primitive. |
| Filter, source, photon-flux setup | Not modelled directly; LumenAiry fields are unitless complex amplitudes | Use `apply_detector` to convert at the end. |

## HCIPy → LumenAiry

| HCIPy concept | LumenAiry equivalent | Notes |
|---|---|---|
| `Grid` / `CartesianGrid` / `make_pupil_grid` | The implicit ``(arange(N) - N/2) * dx`` grid + the user-managed `dx` float | LumenAiry's grids are conventional pixel-centred Cartesian; no Grid object. |
| `Wavefront` | NumPy / CuPy / JAX ndarray + separate `dx`, `wavelength` | Same as the POPPy mapping. |
| `Apodizer`, `make_circular_aperture` | [`apply_aperture`](Function-Reference#optical-elements-lumenairy-elements) / [`apply_apodized_pupil`](Function-Reference-Coronagraphs#apply_apodized_pupil) | |
| `VortexCoronagraph` | [`apply_vortex_phase_mask`](Function-Reference-Coronagraphs#apply_vortex_phase_mask) + Lyot stop + MFT propagators | See the [end-to-end coronagraph pipeline](Function-Reference-Coronagraphs#end-to-end-pipeline). |
| `DeformableMirror` | [`DeformableMirror`](Function-Reference-Adaptive-Optics#deformablemirror) | LumenAiry's is Gaussian-IF only; HCIPy's `make_actuator_basis` produces wider influence-function options. |
| `ShackHartmannWavefrontSensor` | [`shack_hartmann`](Function-Reference-Analysis) | LumenAiry's is a function, not a class. |
| `Integrator`, `IntegratorController` | [`LeakyIntegrator`](Function-Reference-Adaptive-Optics#leakyintegrator) | LumenAiry has a single-mode-vector integrator; for higher-order controllers (Kalman, predictive) implement them on top. |
| `make_atmospheric_layer`, `make_kolmogorov_atmosphere` | [`generate_turbulence_screen`](Function-Reference#optical-elements-lumenairy-elements) | LumenAiry produces a single phase screen; for multi-layer atmospheres, sum or sequentially propagate through several. |
| `ZernikeBasis`, `ModeBasis` | [`zernike_modal_basis`](Function-Reference-Adaptive-Optics#zernike_modal_basis) for the AO-reconstructor use; `zernike_polynomial` / `zernike_basis_matrix` for analysis | LumenAiry's basis lives close to the SH-WFS reconstructor for design reasons; the analysis helpers in `lumenairy.analysis` are independent. |
| `OpticalElement.forward` / `.backward` | Each `apply_*` is forward-only; for backward propagate run the inverse field manually (negative z, conjugate phase, etc.) | |

## prysm → LumenAiry

| prysm concept | LumenAiry equivalent | Notes |
|---|---|---|
| `prysm.RichData` / Pupil objects | Complex ndarray + separate `dx`, `wavelength` | |
| `prysm.PSF` | Output of [`compute_psf`](Function-Reference-Analysis#compute_psf) | |
| `prysm.MTF` | [`compute_mtf`](Function-Reference-Analysis#compute_mtf) + [`mtf_radial`](Function-Reference-Analysis#mtf_radial) | |
| `prysm.focus_fixed_sampling` (matrix DFT focal zoom) | [`fraunhofer_propagate_mft`](Function-Reference-Propagation#fraunhofer_propagate_mft) | LumenAiry's MFT is Bluestein chirp-Z (faster than direct MDFT for `N > ~256`). |
| `prysm.geometry.circle` | [`apply_aperture(..., 'circular')`](Function-Reference#optical-elements-lumenairy-elements) | |
| `prysm.fringezernike.FringeZernike` | [`zernike_polynomial`](Function-Reference-Analysis) (OSA-indexed) -- convert via `zernike_index_to_nm` | LumenAiry uses OSA / ANSI ordering; prysm's Fringe ordering differs. |
| Strehl ratio from peak PSF | [`strehl_ratio`](Function-Reference-Analysis#strehl_ratio) or `ImagePlaneWFE.strehl` | |
| Polychromatic MTF | [`polychromatic_psf`](Function-Reference-Analysis#polychromatic_psf) -> `compute_mtf` | The polychromatic OTF is just `compute_otf(polychromatic_psf)`. |

## Optiland → LumenAiry

| Optiland concept | LumenAiry equivalent | Notes |
|---|---|---|
| `Optic` / `OpticalSystem` | Prescription dict (`make_singlet`, `make_doublet`, ...) or `load_zmx_prescription` | |
| `analysis.OPD` | [`eval_image_plane_wfe`](Function-Reference-Analysis#eval_image_plane_wfe) for image-plane RS-OPD; [`apply_real_lens_traced`](Function-Reference-Lenses#apply_real_lens_traced) for lens-exit OPL. | |
| `analysis.spot_diagram` | [`spot_diagram`](Function-Reference-Raytrace) | |
| `analysis.SeidelCoefficients` | [`seidel_coefficients`](Function-Reference-Raytrace) (on-axis) -- off-axis Seidel scaling is not yet a primitive in LumenAiry | |
| `optic.set_aperture` | Build directly into the prescription dict: `p['aperture_diameter'] = D` | |
| `samples=N_pupil` | `n_pupil=N` kwarg on `eval_image_plane_wfe` | |
| Optimisation merit functions | LumenAiry's hybrid wave/ray optimiser ([`design_optimize`](Function-Reference-Optimization)) is functionally analogous; the merit-term catalogue overlaps. | |

## rayoptics → LumenAiry

| rayoptics concept | LumenAiry equivalent | Notes |
|---|---|---|
| `opm = open_model(...)`, `parax_data` | [`first_order_data(surfaces, wavelength)`](Function-Reference-Raytrace) | |
| `eval_wavefront(opm, fld, wvl, foc=0)` | [`eval_image_plane_wfe(prescription, wavelength, image_plane='paraxial')`](Function-Reference-Analysis#eval_image_plane_wfe) | rayoptics's `foc=0` corresponds to LumenAiry's `image_plane='paraxial'`. |
| `Optical.first_order_data` | [`first_order_data`](Function-Reference-Raytrace) | |
| Off-axis field via `fld=(Hx, Hy)` | LumenAiry: `field=(Hx, Hy), field_max_m=...` *(off-axis support added in 4.0)* | |
| Default exit-pupil-tangent reference sphere | LumenAiry: `sphere_tangent='exit_pupil'` | LumenAiry defaults to `'vertex'`; pass `'exit_pupil'` to match rayoptics. |

---

## Things LumenAiry has that the peers don't

The mappings flow the other way too.  LumenAiry-only capabilities
worth migrating *toward* once you arrive:

- **Phase-space asymptotic propagator** with LG-tensor merit term --
  see [[Phase-Space Asymptotic Propagator]] and
  [[Function Reference Asymptotic]].
- **JAX-traceable lens / ray-trace / propagation** end-to-end (for
  autodiff-driven optimisation).  See `apply_real_lens_traced_jax`,
  `trace_jax`, `JaxMeritTerm`.
- **GBD / HFPI / MHS / sub-aperture** specialty propagators for
  edge cases plain ASM can't handle -- see
  [[Function Reference Advanced Propagators]].
- **Image-plane reference-sphere WFE** with three focus conventions
  (`'paraxial'` / `'best_rms'` / `'best_pv'`) and two
  sphere-tangent conventions (`'vertex'` / `'exit_pupil'`) so the
  same call can match Zemax / rayoptics / Optiland exactly --
  see [`eval_image_plane_wfe`](Function-Reference-Analysis#eval_image_plane_wfe).
- **Quadoa / Zemax / CodeV import-export** round-trip for the
  prescription dict -- see [[Function Reference Prescriptions]].
- **GPU (CUDA + ROCm) + JAX backends** auto-selected per call via
  `lumenairy.backend.array_namespace`; same code runs on all three.

## See also

- [[Home]] -- the headline feature list.
- [[Glossary]] -- the conceptual cheat-sheet (ASM vs MFT vs
  Fresnel vs RS, when to use which).
- [[Validation and Accuracy]] -- cross-library numerical
  agreement matrix.
