# Gaussian Beamlet Decomposition (GBD)

GBD represents an arbitrary complex field as a sum of overlapping
Gaussian beamlets that are each propagated analytically. It is
the lumenairy answer to "I want to propagate a field through a
stack of refractive optics with curved surfaces, but ASM is
under-sampled for the steep marginal-ray angles I have."

[← back to Function Reference](Function-Reference)

## Why beamlets

Angular Spectrum (ASM) propagates by FFT-multiply-IFFT. It
becomes inaccurate when the field carries significant power at
angles past the bandlimit `lambda / (2 dx)`. To correctly
sample a fan of strongly-converging chief rays + their per-ray
Gaussian envelopes, ASM needs a pixel pitch fine enough to resolve
the highest spatial frequency present — which in tight focusing
or wide-FOV imaging means a colossal grid.

GBD sidesteps the bandlimit. Each beamlet has its own analytic
ABCD-matrix propagator: the propagation step is exact regardless
of the beamlet's tilt. Reconstructing the field at the destination
plane is then just a coherent sum.

## When to use GBD

| You want... | GBD vs alternatives |
|---|---|
| Propagation through a refractive system with NA above `~0.3` and a simulation grid that can't resolve the tilted spatial frequencies | **GBD** |
| Aberration analysis of a lens prescription where you need PSF / MTF at multiple field points without rebuilding the field | **GBD** with `propagate_gbd_through_prescription` |
| A pure-ASM problem (collimated through paraxial optics) | ASM is much faster |
| Diffraction by a hard aperture | ASM, or HFPI for first-principles validation |
| Tight-focus imaging at NA > 0.7 | Richards-Wolf vector model |

## Quickstart

```python
import lumenairy as la
import numpy as np

# Source: 1 mm 1/e^2 Gaussian
N, dx, wavelength = 256, 8e-6, 1.31e-6
x = (np.arange(N) - N/2) * dx
X, Y = np.meshgrid(x, x)
w0 = 0.5e-3
E_in = np.exp(-(X**2 + Y**2) / w0**2).astype(np.complex128)

# Propagate 100 mm through free space via GBD.  Recommended for
# converging or strongly-tilted geometries; for this collimated
# case ASM is ~5x faster but GBD agrees to sub-1% peak intensity.
E_out = la.propagate_gbd(
    E_in, z=100e-3, wavelength=wavelength, dx=dx,
    waist_factor=1.0,    # beamlet 1/e^2 = waist_factor * dx (default 1.0)
    sample_step=1,       # one beamlet per grid pixel; 2-4 for speed
    chunk_beamlets=4096, # memory knob; default fine for most cases
)
```

The legacy `propagate_gbd_freespace(E_in, dx, *, z=..., wavelength=...)`
order is preserved — but new code should use the canonical-order
`propagate_gbd` shown above.

## Algorithm in three steps

1. **`decompose_field_to_beamlets(E_in, dx, wavelength, ...)`**
   Place a Gaussian centred at every grid pixel (or every Nth
   pixel if `sample_step > 1`). Solve a linear system for the
   complex amplitudes that reconstruct `E_in` to within numerical
   precision. Returns a `BeamletBundle` (positions, directions,
   waists, complex amplitudes).
2. **Propagate each beamlet** through the system using its ABCD
   matrix. For free-space:
   `propagate_beamlets_freespace(bundle, z_distance, wavelength)`.
   For a thin lens: `apply_thin_lens_to_beamlets(bundle, f, ...)`.
   For an arbitrary prescription:
   `apply_abcd_to_beamlets(bundle, ABCD, ...)`.
3. **`reconstruct_field_from_beamlets(bundle, Ny, Nx, dx, ...)`**
   Sum the beamlets onto an output grid.

For the common end-to-end "free space → optics → free space"
case, `propagate_gbd_through_prescription(E_in, prescription, ...)`
walks the steps for you.

## Knobs

| Knob | What it controls | Default | Tradeoff |
|---|---|---|---|
| `sample_step` | One beamlet every Nth pixel | 1 | Larger = faster but loses high-spatial-frequency content |
| `waist_factor` | Beamlet 1/e^2 width relative to `dx * sample_step` | 1.0 | Smaller = sharper basis; larger = more overlap and conditioning |
| `chunk_beamlets` | How many beamlets in flight per ABCD apply | 4096 | Memory vs throughput |
| `output_dx` | Output grid spacing | same as input | Useful for far-field densification |

## What GBD is NOT good at

* **Hard apertures.** A beamlet does not stop at an aperture
  edge; you must apply the aperture mask before decomposition or
  in a post-step. Even then, the beamlet edge spills over the
  aperture by `~waist`. For diffraction by hard apertures, ASM
  or HFPI is the correct tool.
* **Diffractive surfaces with multiple orders.** Each beamlet is
  a single propagating mode; a diffractive surface that splits
  one input into many orders requires beamlet-multiplication
  at the surface, which the current GBD path does not do.
  Combine with `apply_doe_phase_traced` (ray-side) for that case.
* **High-fidelity polarisation.** The current GBD is scalar.

## API summary

| Function | Purpose |
|---|---|
| `propagate_gbd(E, z, wavelength, dx, **kwargs)` | Canonical-order free-space GBD (recommended). |
| `propagate_gbd_freespace(E, dx, *, z, wavelength, ...)` | Legacy signature; same physics. |
| `propagate_gbd_thin_lens(E, dx, ...)` | Through a thin lens. |
| `propagate_gbd_through_prescription(E, prescription, ...)` | Walk the prescription elementwise. |
| `decompose_field_to_beamlets`, `propagate_beamlets_freespace`, `apply_thin_lens_to_beamlets`, `apply_abcd_to_beamlets`, `reconstruct_field_from_beamlets` | Lower-level building blocks. |
| `BeamletBundle` | Container for a beamlet ensemble. |

## Validation

`test_gbd.py` covers:
* Free-space round-trip recovers input to within numerical
  precision.
* GBD vs ASM agreement for paraxial converging beam.
* Tilted-Gaussian propagation matches analytic ABCD.
* Through-prescription GBD agreement with `apply_real_lens_traced`
  on a moderate-NA singlet.
