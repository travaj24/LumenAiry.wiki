# Migration guide — from POPPy / HCIPy / prysm / Optiland / rayoptics to LumenAiry

A function-by-function mapping for users arriving from the other
Python optics ecosystems.  LumenAiry's design draws from these
peer libraries; this page is the bridge for users who already think
in one of their idioms.

PROPER (Krist et al., heavily used in NASA mission design for
WFIRST/Roman / HabEx / LUVOIR) is not currently mapped here —
PROPER's Fortran/IDL-rooted conventions warrant their own dedicated
guide; see [[Phase-Conventions-and-Inter-Library-Comparison]] for
the conventions-only comparison.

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
| **rayoptics** | Paraxial-first sequential ray-trace, image-plane diagnostics | [`first_order_data`](Function-Reference-Raytrace#first_order_data) + [`seidel_coefficients`](Function-Reference-Raytrace#seidel_coefficients) + [`eval_image_plane_wfe`](Function-Reference-Analysis#eval_image_plane_wfe) |

## POPPy → LumenAiry

| POPPy concept | LumenAiry equivalent | Notes |
|---|---|---|
| `poppy.OpticalSystem` | A list of `apply_*` calls or `propagate_through_system(prescription, ...)` | LumenAiry is more imperative; build the chain explicitly. |
| `poppy.Wavefront` | A complex 2-D ndarray (NumPy / CuPy / JAX) + separate `dx`, `wavelength` floats | LumenAiry deliberately exposes the array; no wrapper class. |
| `poppy.CircularAperture` | [`apply_aperture(..., shape='circular', params={'diameter': D})`](Function-Reference#optical-elements-lumenairy-elements) | |
| `poppy.SquareAperture` | `apply_aperture(..., shape='rectangular', params={'width_x': L, 'width_y': L})` | |
| `poppy.FQPM_FFT_aligner` | [`fraunhofer_propagate_mft`](Function-Reference-Propagation#fraunhofer_propagate_mft) with custom `centre_out` | MFT is the standard tool for coronagraph alignment in LumenAiry. |
| `poppy.ZernikeWFE` | [`apply_zernike_aberration`](Function-Reference#optical-elements-lumenairy-elements) | LumenAiry uses OSA / ANSI ordering by default; convert from POPPy's Noll ordering by remapping the coefficient vector index-by-index (`noll_to_osa = [0, 2, 1, 5, 3, 4, ...]`).  The `zernike_index_to_nm` helper converts a single index from OSA single-index form into the $(n, m)$ pair used in the radial-polynomial formula; it does *not* do the Noll→OSA permutation -- write the permutation lookup table by hand or via a per-index loop. |
| `poppy.coronagraph.LyotCoronagraph` | [`apply_lyot_focal_plane_mask`](Function-Reference-Coronagraphs#apply_lyot_focal_plane_mask) + [`apply_lyot_stop`](Function-Reference-Coronagraphs#apply_lyot_stop) | LumenAiry exposes the components, not a single class. |
| `poppy.FresnelOpticalSystem.propagate_fresnel` | [`fresnel_propagate`](Function-Reference-Propagation#fresnel_propagate) or [`fresnel_propagate_mft`](Function-Reference-Propagation#fresnel_propagate_mft) | The MFT variant when you want non-natural output sampling. |
| `poppy.HexagonAperture` | Build via `apply_mask` with a hand-rolled hex pattern; see [Optical-element factories: hex aperture recipe](#hex-aperture-recipe) below | Hex apertures aren't currently a LumenAiry primitive; the hand-rolled three-line recipe below is the recommended workaround. |
| Filter, source, photon-flux setup | Not modelled directly; LumenAiry fields are unitless complex amplitudes (so $\int \lvert E\rvert^2\,dA$ is the "power" and can be rescaled by the caller to match a physical photon flux) | Use `apply_detector` to convert to photon count at the end of the pipeline; users coming from POPPy's `astropy.units`-based bookkeeping should explicitly track their physical unit choices since LumenAiry won't. |

#### Hex aperture recipe

Hex apertures aren't a LumenAiry primitive yet, but a flat-top
regular hexagon is a few lines of NumPy:

```python
def hex_aperture(N, dx, *, diameter):
    """Flat-topped regular hexagon, inscribed in the given diameter."""
    x = (np.arange(N) - N // 2) * dx
    X, Y = np.meshgrid(x, x)
    R = diameter / 2
    # Six bounding planes at 60° apart.
    cond = (
        (np.abs(Y) <= R * np.sqrt(3) / 2)
        & (np.abs(0.5 * Y + np.sqrt(3) / 2 * X) <= R * np.sqrt(3) / 2)
        & (np.abs(0.5 * Y - np.sqrt(3) / 2 * X) <= R * np.sqrt(3) / 2)
    )
    return cond.astype(complex)

mask = hex_aperture(N=1024, dx=10e-6, diameter=10e-3)
E = E * mask
```

Pointy-topped variant: swap the cosines/sines, or rotate the grid
30° before applying.  For an N-segment phased hex array (JWST,
HabEx-style), tile this with `apply_apodized_pupil` and per-segment
piston/tilt.  Promoted to a built-in `apply_aperture(shape='hex')`
is on the roadmap.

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
| `make_atmospheric_layer`, `make_kolmogorov_atmosphere` | [`generate_turbulence_screen`](Function-Reference#optical-elements-lumenairy-elements) | LumenAiry produces a single phase screen.  **For multi-layer atmospheres choose the right model:** sequentially propagate through layered screens with free-space between them (correct multi-layer, captures scintillation) — *not* "sum the screens onto a single plane" (thin-screen approximation, valid only for short baselines + small layer separations).  See the [HCIPy multi-layer atmosphere mapping](#hcipy-multi-layer-atmosphere) below. |
| `ZernikeBasis`, `ModeBasis` | [`zernike_modal_basis`](Function-Reference-Adaptive-Optics#zernike_modal_basis) for the AO-reconstructor use; `zernike_polynomial` / `zernike_basis_matrix` for analysis | LumenAiry's basis lives close to the SH-WFS reconstructor for design reasons; the analysis helpers in `lumenairy.analysis` are independent. |
| `OpticalElement.forward` / `.backward` | Each `apply_*` is forward-only; for **lossless** propagation you can run the inverse via `bandlimit=False` + `z=-z`, but ASM with `bandlimit=True` is non-invertible (the bandlimit mask discards information).  See note below. |

### HCIPy backward propagation note

HCIPy's `OpticalElement.backward(wf)` runs the adjoint of the
forward operator.  In LumenAiry the equivalent depends on whether
you used `bandlimit=True` (default) or not:

```python
# Forward propagation:
E_at_z = la.angular_spectrum_propagate(
    E_in, z=z, wavelength=wl, dx=dx, bandlimit=True)

# Inverse propagation (recovers E_in from E_at_z exactly only with
# bandlimit=False AND no evanescent-mode clipping):
E_back = la.angular_spectrum_propagate(
    E_at_z, z=-z, wavelength=wl, dx=dx, bandlimit=False)

# With bandlimit=True the inverse is the *pseudo*-inverse: the
# masked-out high-k components don't return.  For round-trip
# identity (testing) use bandlimit=False.
```

### HCIPy multi-layer atmosphere

For multi-layer atmospheres, two physically distinct models:

```python
# Correct multi-layer (sequential propagation with finite altitude
# separations -- captures scintillation):
E = E_in
for screen, h in zip(layer_screens, layer_altitudes):
    E = E * np.exp(1j * screen)
    if h > 0:
        E = la.angular_spectrum_propagate(
            E, z=h, wavelength=wl, dx=dx)

# Thin-screen approximation (sum the screens onto a single plane;
# valid only when the inter-layer separations are short compared
# to the Talbot length of the relevant spatial frequencies):
phi_total = sum(layer_screens)
E = E_in * np.exp(1j * phi_total)
```

HCIPy's `AtmosphericModel` uses sequential propagation by default;
match that with the loop above.  The thin-screen short-cut is
faster but discards scintillation, which matters for free-space
optical communication and for stellar amplitude scintillation
("twinkle") studies.

## prysm → LumenAiry

| prysm concept | LumenAiry equivalent | Notes |
|---|---|---|
| `prysm.RichData` / Pupil objects | Complex ndarray + separate `dx`, `wavelength` | |
| `prysm.PSF` | Output of [`compute_psf`](Function-Reference-Analysis#compute_psf) | |
| `prysm.MTF` | [`compute_mtf`](Function-Reference-Analysis#compute_mtf) + [`mtf_radial`](Function-Reference-Analysis#mtf_radial) | |
| `prysm.focus_fixed_sampling` (matrix DFT focal zoom) | [`fraunhofer_propagate_mft`](Function-Reference-Propagation#fraunhofer_propagate_mft) | LumenAiry's MFT is Bluestein chirp-Z ($O(N^2 \log N)$ vs direct MDFT's $O(N^2 K^2)$).  Crossover where Bluestein wins is $N \approx 16$ in practice; by $N = 256$ Bluestein is faster by 4+ orders of magnitude.  Use direct MDFT only if you need to inspect the matrix explicitly. |
| `prysm.Wavefront.free_space` (paraxial Fresnel ASM) | [`angular_spectrum_propagate`](Function-Reference-Propagation#angular_spectrum_propagate) (exact ASM) or [`fresnel_propagate`](Function-Reference-Propagation#fresnel_propagate) (paraxial Fresnel) | prysm's `free_space` is the paraxial-Fresnel form; LumenAiry's default ASM is the exact form (no paraxial approximation).  For fast f/# systems the two differ; see [[Phase-Conventions-and-Inter-Library-Comparison]] for a quantitative bound. |
| `prysm.geometry.circle` | [`apply_aperture(..., 'circular')`](Function-Reference#optical-elements-lumenairy-elements) | |
| `prysm.fringezernike.FringeZernike` | [`zernike_polynomial`](Function-Reference-Analysis) (OSA-indexed) -- use `zernike_index_to_nm(j_osa) -> (n, m)` to get the radial / azimuthal indices from an OSA single-index `j`.  prysm's Fringe ordering differs from OSA; build a permutation table by hand (Fringe→OSA) before remapping coefficients. |
| Strehl ratio from peak PSF | [`strehl_ratio`](Function-Reference-Analysis#strehl_ratio) or `ImagePlaneWFE.strehl` | |
| Polychromatic MTF | [`polychromatic_psf`](Function-Reference-Analysis#polychromatic_psf) -> `compute_mtf` | The polychromatic OTF is just `compute_otf(polychromatic_psf)`. |

## Optiland → LumenAiry

| Optiland concept | LumenAiry equivalent | Notes |
|---|---|---|
| `OpticalSystem` / `add_surface` | [`make_singlet`](Function-Reference-Prescriptions#make_singlet) + [`make_doublet`](Function-Reference-Prescriptions#make_doublet) or a hand-built `dict` with `'surfaces'` + `'thicknesses'` | LumenAiry's prescription is a plain dict; no class chain. |
| `OpticalSystem.trace(rays)` | [`trace(rays, surfaces, wavelength)`](Function-Reference-Raytrace) | Both follow the same sequential-surface ray-trace algorithm. |
| `OpticalSystem.spot_diagram(field, wavelength)` | [`spot_diagram(prescription, field, wavelength)`](Function-Reference-Raytrace) | |
| `OpticalSystem.wavefront(field, wavelength)` | [`eval_image_plane_wfe(prescription, wavelength)`](Function-Reference-Analysis#eval_image_plane_wfe) | Optiland's default reference sphere is exit-pupil-tangent; LumenAiry defaults to `'vertex'` — pass `sphere_tangent='exit_pupil'` to match. |
| `OpticalSystem.seidel_terms` | [`seidel_coefficients`](Function-Reference-Raytrace) | |
| `OpticalSystem.optimize` | [`design_optimize`](Function-Reference-Optimization) | LumenAiry's merit-term zoo lives in `lumenairy.optimize`. |
| `OpticalSystem.save_zmx` | [`export_zemax_zmx`](Function-Reference-Prescriptions#export_zemax_zmx) | |

Full Optiland API reference: <https://optiland.readthedocs.io/>.

## rayoptics → LumenAiry

| rayoptics concept | LumenAiry equivalent | Notes |
|---|---|---|
| `opm = open_model(...)`, `parax_data` | [`first_order_data(surfaces, wavelength)`](Function-Reference-Raytrace) | |
| `eval_wavefront(opm, fld, wvl, foc=0)` | [`eval_image_plane_wfe(prescription, wavelength, image_plane='paraxial')`](Function-Reference-Analysis#eval_image_plane_wfe) | rayoptics's `foc=0` corresponds to LumenAiry's `image_plane='paraxial'`. |
| `Optical.first_order_data` | [`first_order_data`](Function-Reference-Raytrace) | |
| Off-axis field via `fld=(Hx, Hy)` | LumenAiry: `field=(Hx, Hy), field_max_m=...` | |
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
