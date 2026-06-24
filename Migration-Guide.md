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
| **Zemax / OpticStudio** | Sequential lens prescriptions (`.zmx` / Prescription-Data text) | [`load_zemax_zmx`](Function-Reference-Prescriptions) / [`export_zemax_zmx`](Function-Reference-Prescriptions#export_zemax_zmx) -- import a `.zmx`, then use any of the rows above |

## POPPy → LumenAiry

| POPPy concept | LumenAiry equivalent | Notes |
|---|---|---|
| `poppy.OpticalSystem` | A list of `apply_*` calls or `propagate_through_system(prescription, ...)` | LumenAiry is more imperative; build the chain explicitly. |
| `poppy.Wavefront` | A complex 2-D ndarray (NumPy / CuPy / JAX) + separate `dx`, `wavelength` floats | LumenAiry deliberately exposes the array; no wrapper class. |
| `poppy.CircularAperture` | [`apply_aperture(..., shape='circular', params={'diameter': D})`](Function-Reference#optical-elements-lumenairyelements) | |
| `poppy.SquareAperture` | `apply_aperture(..., shape='rectangular', params={'width_x': L, 'width_y': L})` | |
| `poppy.FQPM_FFT_aligner` | [`fraunhofer_propagate_mft`](Function-Reference-Propagation#fraunhofer_propagate_mft) with custom `centre_out` | MFT is the standard tool for coronagraph alignment in LumenAiry. |
| `poppy.ZernikeWFE` | [`apply_zernike_aberration`](Function-Reference#optical-elements-lumenairyelements) | `apply_zernike_aberration(E_in, dx, coefficients, aperture_radius, dy=None)` takes `coefficients` as a **dict keyed by `(n, m)` tuples**, each value in **waves** -- *not* an OSA single-index coefficient vector.  So the Noll→OSA index permutation never enters this call.  Instead, map each POPPy Noll index $j$ to its $(n, m)$ pair (use `zernike_index_to_nm` after a Noll→OSA single-index lookup, or a direct Noll → $(n,m)$ table) and assign the coefficient: `{(n, m): waves}`.  **Unit caveat:** POPPy `ZernikeWFE` coefficients are typically in **metres of OPD**, while this function expects **waves** -- divide by `wavelength` first.  (The `noll_to_osa` index-vector remapping advice belongs only to the analysis-side `zernike_decompose` / `zernike_basis_matrix` path, which *does* return an index-ordered vector.) |
| `poppy.coronagraph.LyotCoronagraph` | [`apply_lyot_focal_plane_mask`](Function-Reference-Coronagraphs#apply_lyot_focal_plane_mask) + [`apply_lyot_stop`](Function-Reference-Coronagraphs#apply_lyot_stop) | LumenAiry exposes the components, not a single class. |
| `poppy.FresnelOpticalSystem.propagate_fresnel` | [`fresnel_propagate`](Function-Reference-Propagation#fresnel_propagate) or [`fresnel_propagate_mft`](Function-Reference-Propagation#fresnel_propagate_mft) | The MFT variant when you want non-natural output sampling. |
| `poppy.HexagonAperture` | Build via `apply_mask` with a hand-rolled hex pattern; see [Optical-element factories: hex aperture recipe](#hex-aperture-recipe) below | Hex apertures aren't currently a LumenAiry primitive; the hand-rolled three-line recipe below is the recommended workaround. |
| Filter, source, photon-flux setup | Not modelled directly; LumenAiry fields are unitless complex amplitudes (so $\int \lvert E\rvert^2 dA$ is the "power" and can be rescaled by the caller to match a physical photon flux) | Use `apply_detector` to convert to photon count at the end of the pipeline; users coming from POPPy's `astropy.units`-based bookkeeping should explicitly track their physical unit choices since LumenAiry won't. |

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
| `Apodizer`, `make_circular_aperture` | [`apply_aperture`](Function-Reference#optical-elements-lumenairyelements) / [`apply_apodized_pupil`](Function-Reference-Coronagraphs#apply_apodized_pupil) | |
| `VortexCoronagraph` | [`apply_vortex_phase_mask`](Function-Reference-Coronagraphs#apply_vortex_phase_mask) + Lyot stop + MFT propagators | See the [end-to-end coronagraph pipeline](Function-Reference-Coronagraphs#end-to-end-pipeline). |
| `DeformableMirror` | [`DeformableMirror`](Function-Reference-Adaptive-Optics#deformablemirror) | LumenAiry's is Gaussian-IF only; HCIPy's `make_actuator_basis` produces wider influence-function options. |
| `ShackHartmannWavefrontSensor` | [`shack_hartmann`](Function-Reference-Analysis) | LumenAiry's is a function, not a class. |
| `Integrator`, `IntegratorController` | [`LeakyIntegrator`](Function-Reference-Adaptive-Optics#leakyintegrator) | LumenAiry has a single-mode-vector integrator; for higher-order controllers (Kalman, predictive) implement them on top. |
| `make_atmospheric_layer`, `make_kolmogorov_atmosphere` | [`generate_turbulence_screen`](Function-Reference#optical-elements-lumenairyelements) | LumenAiry produces a single phase screen.  **For multi-layer atmospheres choose the right model:** sequentially propagate through layered screens with free-space between them (correct multi-layer, captures scintillation) — *not* "sum the screens onto a single plane" (thin-screen approximation, valid only for short baselines + small layer separations).  See the [HCIPy multi-layer atmosphere mapping](#hcipy-multi-layer-atmosphere) below. |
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

**Why the bandlimit mask makes ASM non-invertible.**  The
bandlimit mask zeroes the spatial frequencies that would otherwise
grow evanescently or alias over the distance $z$.  Those components
carry real information about the field, so once discarded they
cannot be regrown by propagating backward -- like erasing the high
notes from a recording: playing the tape backward does not restore
them.  Use `bandlimit=False` only for short, lossless round-trips
where nothing actually needed clipping (so the mask would have been
all-ones anyway); for any real long-haul propagation, the forward
step is genuinely lossy and there is no exact inverse.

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

**The physical picture (why the separations matter).**
Turbulence high in the atmosphere imprints *phase* ripples on the
wavefront.  As that light then travels the remaining kilometres
down to the ground, those phase ripples interfere and convert into
*amplitude* ripples -- the bright/dark patches you see as
twinkling (scintillation).  Summing every screen onto a single
plane skips the travel *between* layers, so the phase never gets a
chance to turn into amplitude -- which is exactly why the
thin-screen shortcut loses scintillation.  The
`if h > 0: angular_spectrum_propagate(...)` step in the correct
loop above is that missing travel.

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
| `prysm.MTF` | [`compute_mtf`](Function-Reference-Analysis#compute_otf--compute_mtf) + [`mtf_radial`](Function-Reference-Analysis#mtf_radial) | |
| `prysm.focus_fixed_sampling` (matrix DFT focal zoom) | [`fraunhofer_propagate_mft`](Function-Reference-Propagation#fraunhofer_propagate_mft) | LumenAiry's MFT is Bluestein chirp-Z ($O(N^2 \log N)$ vs direct MDFT's $O(N^2 K^2)$ ).  Crossover where Bluestein wins is $N \approx 16$ in practice; by $N = 256$ Bluestein is faster by 4+ orders of magnitude.  Use direct MDFT only if you need to inspect the matrix explicitly.  **What this does physically:** both compute the *same* focal-plane field on an arbitrary output grid -- a focal *zoom*.  Bluestein just gets there by reusing FFTs instead of a dense matrix multiply, so it stays fast as the output grid grows.  Reach for the MFT family whenever you want to zoom into the PSF core at fine sampling without padding the whole pupil array (the plain FFT ties your focal-plane sampling to the pupil array size; the MFT decouples them). |
| `prysm.Wavefront.free_space` (paraxial Fresnel ASM) | [`angular_spectrum_propagate`](Function-Reference-Propagation#angular_spectrum_propagate) (exact ASM) or [`fresnel_propagate`](Function-Reference-Propagation#fresnel_propagate) (paraxial Fresnel) | prysm's `free_space` is the paraxial-Fresnel form; LumenAiry's default ASM is the exact form (no paraxial approximation).  **When does the difference matter?**  The two agree for slow optics (small ray angles); they diverge for fast (low f/#) beams where rays leave the axis at large angles, because the paraxial form drops the angle-dependent phase that the exact ASM keeps.  Rule of thumb: if your half-cone angle exceeds ~15--20 degrees (roughly NA $\gtrsim 0.3$, f/# $\lesssim 1.7$), prefer the exact ASM.  See [[Phase-Conventions-and-Inter-Library-Comparison]] for a quantitative bound. |
| `prysm.geometry.circle` | [`apply_aperture(..., 'circular')`](Function-Reference#optical-elements-lumenairyelements) | |
| `prysm.fringezernike.FringeZernike` | [`zernike_polynomial(n, m, rho, theta)`](Function-Reference-Analysis) (takes $(n, m)$ orders; OSA/Noll **rms-normalised**) -- it is called with the radial/azimuthal orders directly, not a single index, and is normalised so its rms over the unit disk is 1.  To go from a single Fringe index to the $(n, m)$ pair, build a Fringe→OSA permutation table by hand (prysm's Fringe ordering differs from OSA), then `zernike_index_to_nm(j_osa) -> (n, m)`. |
| Strehl ratio from peak PSF | [`strehl_ratio`](Function-Reference-Analysis#strehl_ratio) (top-level export) or the `ImagePlaneWFE.strehl` property (verified: `image_plane_wfe.py`) | `ImagePlaneWFE.strehl` is the Maréchal-approximation Strehl $\exp(-(2\pi \mathrm{RMS})^2)$ computed from the reference-sphere RMS, not from a true peak-PSF ratio. |
| Polychromatic MTF | [`polychromatic_psf`](Function-Reference-Analysis#polychromatic_psf) -> `compute_mtf` | The polychromatic OTF is just `compute_otf(polychromatic_psf)`. |

## Optiland → LumenAiry

| Optiland concept | LumenAiry equivalent | Notes |
|---|---|---|
| `OpticalSystem` / `add_surface` | [`make_singlet`](Function-Reference-Prescriptions#make_singlet) + [`make_doublet`](Function-Reference-Prescriptions#make_doublet) or a hand-built `dict` with `'surfaces'` + `'thicknesses'` | LumenAiry's prescription is a plain dict; no class chain. |
| `OpticalSystem.trace(rays)` | [`trace(rays, surfaces, wavelength)`](Function-Reference-Raytrace) | Both follow the same sequential-surface ray-trace algorithm. |
| `OpticalSystem.spot_diagram(field, wavelength)` | [`spot_diagram(result)`](Function-Reference-Raytrace#spot_diagram) (plots a `TraceResult` -- `trace(...)` first) or, for the one-call prescription+field workflow, [`spot_diagram_vs_field(system, wavelength, fields_deg)`](Function-Reference-Raytrace) | `spot_diagram` is a plotter that consumes a trace result; `spot_diagram_vs_field` traces several field angles onto a common image plane in one call. |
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

## Zemax / OpticStudio (.zmx / .txt) → LumenAiry

Most rayoptics / Optiland / OpticStudio users arrive carrying a
`.zmx` file rather than a hand-built prescription, so LumenAiry can
ingest and emit OpticStudio sequential files directly -- no external
converter needed.

| Zemax artefact | LumenAiry equivalent | Notes |
|---|---|---|
| `.zmx` sequential lens file | [`load_zemax_zmx(filepath, surface_range=None, name=None)`](Function-Reference-Prescriptions) | Returns a prescription `dict` ready for `apply_real_lens` / `propagate_through_system`.  Handles spherical, even-aspheric (EVENASPH), and Forbes Q-type freeform (QBFS/QCON) surfaces. |
| *Analyze → Reports → Prescription Data* text export | [`load_zemax_prescription_data_txt(filepath, surface_range=None, name=None)`](Function-Reference-Prescriptions) | Same output structure as `load_zemax_zmx`, so the two loaders are interchangeable; tolerates the UTF-16 encoding OpticStudio emits. |
| Save prescription back to OpticStudio | [`export_zemax_zmx(prescription, path, *, wavelength, stop_surface=None, aperture_diameter=None, back_focal_length=None, name=None)`](Function-Reference-Prescriptions#export_zemax_zmx) | Writes a minimal sequential `.zmx` (surface table, one wavelength, on-axis field); `wavelength` is required (keyword-only).  You may need to fix up glass catalogs / aperture conventions after opening. |
| Lens-data-only text dump | [`export_zemax_lens_data`](Function-Reference-Prescriptions) | Surface-table text without the full file scaffold. |
| CodeV `.seq` round-trip | [`export_codev_seq`](Function-Reference-Prescriptions) | For users bridging through CODE V. |
| Quadoa `.qos` round-trip | [`export_quadoa_qos`](Function-Reference-Prescriptions) | For users bridging through Quadoa. |

Because `load_zemax_zmx` and `load_zemax_prescription_data_txt`
produce the same prescription `dict` consumed everywhere else in
this guide, importing a `.zmx` is the fastest on-ramp for the whole
ray-trace / WFE / optimisation stack -- start here, then follow the
**Optiland → LumenAiry** or **rayoptics → LumenAiry** rows above.

> **OPDPy is intentionally out of scope here.**  OPDPy (HFPI / POP-
> style scalar field propagation) is used inside the project as a
> cross-validation *oracle* for LumenAiry's image-plane WFE (see
> [[Phase-Conventions-and-Inter-Library-Comparison]]), not as a peer
> library that users migrate *from* with a public function-to-
> function mapping.  If you are porting an OPDPy workflow, the
> closest LumenAiry analogues are `apply_real_lens_traced` /
> [`eval_image_plane_wfe`](Function-Reference-Analysis#eval_image_plane_wfe)
> for OPD, plus the [propagators](Function-Reference-Propagation) for
> the field-marching steps.

---

## Things LumenAiry has that the peers don't

The mappings flow the other way too.  LumenAiry-only capabilities
worth migrating *toward* once you arrive, grouped into the **physics**
none of the peers solve and the **tooling** (I/O, backends, autodiff)
that wraps it.

### Unique physics

- **Rigorous vector grating / metasurface solvers** -- full-vector
  RCWA (the Fourier Modal Method, with the Li inverse rule,
  S-matrix / eigenmode machinery, and out-of-plane / conical mounts)
  *and* the non-Fourier PMM (Polynomial / pseudo-spectral Modal
  Method), for 1-D and 2-D crossed gratings, metals, and
  anisotropic / liquid-crystal layers.  None of POPPy / HCIPy /
  prysm / Optiland / rayoptics ship a rigorous coupled-wave solver
  at all -- this is the single strongest peer-distinguishing
  subsystem.  Entry points: `rcwa_efficiency_1d` / `rcwa_efficiency_2d`,
  `rcwa_jones_1d` / `rcwa_jones_2d`, `RCWAStack`; `pmm_efficiency_1d`
  / `pmm_efficiency_2d`, `pmm_jones_1d` / `pmm_jones_2d`,
  `PMMStack` / `PMM2DStack`.  Both solvers also have
  **internal-field reconstruction** (the full field *inside* the
  grating layers, not just far-field orders) -- see
  [[Function-Reference-RCWA]] and [[Function-Reference-PMM]].
- **Phase-space asymptotic propagator** with LG-tensor merit term --
  see [[Phase-Space Asymptotic Propagator]] and
  [[Function Reference Asymptotic]].
- **GBD / HFPI / MHS / sub-aperture** specialty propagators for
  edge cases plain ASM can't handle -- see
  [[Function Reference Advanced Propagators]].
- **Image-plane reference-sphere WFE** with three focus conventions
  (`'paraxial'` / `'best_rms'` / `'best_pv'`) and two
  sphere-tangent conventions (`'vertex'` / `'exit_pupil'`) so the
  same call can match Zemax / rayoptics / Optiland exactly --
  see [`eval_image_plane_wfe`](Function-Reference-Analysis#eval_image_plane_wfe).

### Unique tooling (I/O, backends, autodiff)

- **End-to-end JAX-traceable optical stack** -- lens, ray-trace, and
  free-space propagation are all differentiable, so an entire system
  (`propagate_through_system_jax`) plugs straight into
  gradient-based design.  The optimisation loop itself is native:
  [`design_optimize`](Function-Reference-Optimization) (and
  `design_optimize_multi_objective`) drive a merit-term zoo that
  includes JAX terms such as `make_lg_aberration_merit_jax` and
  `JaxMeritTerm`.  Lower-level differentiable primitives:
  `apply_real_lens_traced_jax`, `trace_jax`.  The grating solvers
  are differentiable too (`rcwa_efficiency_1d_jax`,
  `pmm_efficiency_1d_jax`), so metasurface efficiency can sit inside
  the same autodiff merit.
- **Quadoa / Zemax / CodeV import-export** round-trip for the
  prescription dict -- `load_zemax_zmx`, `export_zemax_zmx`,
  `export_codev_seq`, `export_quadoa_qos`; see
  [[Function Reference Prescriptions]] and the **Zemax /
  OpticStudio** section above.
- **GPU (CUDA + ROCm) + JAX backends** auto-selected per call via
  `lumenairy.backend.array_namespace`; same code runs on all three.

## See also

- [[Home]] -- the headline feature list.
- [[Glossary]] -- the conceptual cheat-sheet (ASM vs MFT vs
  Fresnel vs RS, when to use which).
- [[Validation and Accuracy]] -- cross-library numerical
  agreement matrix.
