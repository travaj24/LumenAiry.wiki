# Installation

LumenAiry is a pure-Python package; the only required dependencies
are NumPy, SciPy, matplotlib, and `refractiveindex`.  Everything else
(GPU, fast FFTs, Numba, GUI, file formats) is opt-in via
`pip install` extras.

The Python package itself is named lowercase (`import lumenairy`);
the project name **LumenAiry** is the brand / display form.

## Requirements

- **Python** the source distribution declares `requires-python =
  ">=3.9"`, but **CI only validates Python 3.11, 3.12, and 3.13**
  — that's the supported set in practice.  3.9 and 3.10 may work
  but are not part of the test matrix; report issues anyway and
  Andrew will check before next release.  3.14 is not yet covered
  by CI; pin to 3.11-3.13 for now.
- **OS** the test matrix runs on Ubuntu (`ubuntu-latest`) and
  Windows (`windows-latest`).  macOS is not in CI today; mac
  installs work but are validated only by ad-hoc developer runs.
  ROCm-GPU (AMD) installs need a Linux host with a working ROCm
  driver stack.
- A working NumPy/SciPy install — if you don't have one yet, a
  fresh `python -m venv` followed by `pip install numpy scipy` is
  enough.

## From PyPI (when published)

LumenAiry is currently distributed via this GitHub repository.  PyPI
publication is on the roadmap; once available the canonical command
will be:

```bash
pip install lumenairy[all,gui,dev]
```

## From source (current path)

```bash
git clone https://github.com/travaj24/LumenAiry.git
cd LumenAiry                    # repo directory name matches the URL
python -m venv .venv
. .venv/bin/activate            # Windows: .venv\Scripts\activate
pip install -e ".[all,dev]"     # CPU + tests; add [gui] and/or [gpu] below
# For the Optical Designer:    pip install -e ".[gui]"
# For CUDA / ROCm acceleration: pip install -e ".[gpu]"
```

> **Filesystem-case note:** the repo directory is `LumenAiry` (capital L and A),
> matching the GitHub URL.  On case-sensitive filesystems (Linux,
> default macOS) `cd lumenairy` or `cd Lumenairy` will fail with
> "No such file or directory".  Earlier wiki revisions used the
> lowercase package name `Lumenairy` for the `cd` target, which
> only happened to work on Windows.

The `-e` (editable) flag is the recommended development install:
edits to `lumenairy/*.py` take effect on the next `import` without
re-running `pip install`.

## Picking the right extras

| Extra | Pulls in | When you need it |
|---|---|---|
| (none) | numpy, scipy, matplotlib, refractiveindex | Bare-bones wave + ray + glass |
| `[fft]` | pyFFTW | 2-3x faster FFTs (with plan caching) for production runs |
| `[perf]` | numexpr | Fused phase-screen multiplies — lower peak memory in `apply_real_lens` |
| `[numba]` | numba | JIT-compiled aspheric coefficient sums and Chebyshev evaluators |
| `[gpu]` | cupy | CUDA / ROCm GPU backend (`use_gpu=True` flags become live) |
| `[hdf5]` | h5py | Save/load fields and per-plane traces to HDF5 |
| `[zarr]` | zarr | Same, in chunked Zarr format |
| `[fits]` | astropy | `load_fits_field`, `save_fits_field` |
| `[gui]` | PySide6, pyvista, pyvistaqt, h5py | Optical Designer GUI |
| `[all]` | everything except `[gui]` and `[gpu]` | One-shot install for non-GPU CPU-only users.  The exclusion of `[gpu]` is deliberate (CuPy is a multi-hundred-MB download and ROCm/CUDA-version-specific); a user calling `use_gpu=True` after `[all]`-only install will hit `ImportError: cupy not found`.  Add `[gpu]` explicitly. |
| `[dev]` | pytest, pytest-cov | Running the `pytest`-based unit suite in `tests/unit/`.  The `validation/` suite uses its own minimal harness in `validation/_harness.py` and does **not** require pytest. |

For most workflows: `pip install -e ".[all,dev]"` is the right
default.  Add `[gpu]` if you have a CUDA GPU and want to flip
`use_gpu=True`.  Add `[gui]` if you want the Optical Designer.

**Conda / mamba.**  Users on conda-managed environments can
install CuPy together with the CUDA toolkit via
`conda install -c conda-forge cupy` (often easier than the pip
path on shared HPC machines), then `pip install -e .` in the
LumenAiry source tree for the package itself.  No `environment.yml`
is shipped with the repo today — file an issue if you'd find one
useful.

## GPU setup

LumenAiry's GPU path is driven entirely through CuPy's Array-API
namespace — no custom CUDA kernels, no explicit stream / event /
plan management — so any backend CuPy supports comes along for
free.  In practice that means both NVIDIA (CUDA) and AMD (ROCm /
HIP) GPUs work out of the box; pick the wheel that matches your
hardware.

**NVIDIA (CUDA).**  The `[gpu]` extra installs `cupy>=11.0`, but
you must install the **CUDA Toolkit version that matches your
driver** separately — follow
https://docs.cupy.dev/en/stable/install.html.  Install the
matching wheel directly to avoid the meta-package ambiguity, e.g.

```bash
pip install cupy-cuda12x       # CUDA 12.x
pip install cupy-cuda11x       # CUDA 11.x
```

**AMD (ROCm).**  Install the ROCm-flavored CuPy wheel that
matches your installed ROCm version; everything else is identical
to the CUDA path because both wheels expose the same `cupy`
namespace.  Wheel names track the ROCm minor-version line and
the published wheels lag the ROCm release line; **check
[PyPI](https://pypi.org/) for the highest-numbered
`cupy-rocm-X-Y` package that matches your ROCm install** rather
than relying on the version pin below:

```bash
pip install cupy-rocm-6-1      # ROCm 6.1.x (verify on PyPI first; -6-0 also published)
pip install cupy-rocm-5-0      # ROCm 5.x
```

Confirmed working: gfx90a / MI200, gfx942 / MI300X, RDNA3
consumer cards (7900-series).  See
https://docs.cupy.dev/en/stable/install.html#using-cupy-on-amd-gpu-experimental
for the ROCm support matrix and known issues.

**Intel (oneAPI / SYCL).**  Not yet — CuPy doesn't ship an oneAPI
build, so the `use_gpu=True` path won't activate on Arc / Data
Center GPU Max hardware today.  Options if you have Intel GPU
silicon: (1) install the SYCL build of NumPy (`dpnp`) and run the
CPU path — it transparently offloads many ops; (2) JAX with the
Intel XPU plugin works for the JAX-backed propagators
(`apply_real_lens_traced_jax`, `through_focus_scan_jax`) but
won't drive the `use_gpu=True` CuPy paths.

Once CuPy (CUDA or ROCm) imports successfully,
`lumenairy.CUPY_AVAILABLE` will be `True` and any function with a
`use_gpu=True` flag dispatches to the GPU.  Verify with:

```bash
python -c "import cupy; print(cupy.show_config())"
```

## Verifying the install

```bash
python -c "import lumenairy; print(lumenairy.__version__)"
# (whatever PyPI's latest is — see the badge on the README)
```

To run the full validation suite (~2 minutes):

```bash
python validation/run_all.py
```

A passing run ends with `ALL N files passed.`  Per-file output is
suppressed by default; use `--quiet` for just the summary or pass
specific test names to run a subset:

```bash
python validation/run_all.py test_lenses test_propagation
```

## Common install snags

- **`pyfftw` build fails on Windows** — the wheel sometimes lags
  the latest Python.  Either install a slightly older Python (3.12)
  or skip the `[fft]` extra; the library falls back through
  `scipy.fft` (often 2-3× faster than `numpy.fft` for non-power-
  of-2 sizes, same API, no compilation needed) to `numpy.fft`.
- **`refractiveindex` not found** — it's listed as a hard
  dependency; double-check `pip install -e .` actually completed
  (re-run with `-v` if you're not sure).
- **Qt platform plugin error on `[gui]`** — Linux users often
  need `libxcb-cursor0`; Windows usually "just works" once PySide6
  is installed.
- **`cupy` import succeeds but everything is slow** — confirm
  CUDA / ROCm toolkit version matches the cupy build you
  installed (`cupy.show_config()`).
- **AMD GPU not detected by `cupy-rocm-*`** — ROCm needs the user
  in the `render` and `video` groups on Linux, and
  `HSA_OVERRIDE_GFX_VERSION` may need setting for consumer RDNA
  cards (e.g. `export HSA_OVERRIDE_GFX_VERSION=11.0.0` for a
  7900-series).  Verify the GPU is visible with
  `rocminfo | grep gfx` before debugging CuPy.
