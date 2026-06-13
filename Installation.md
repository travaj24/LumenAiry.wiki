# Installation

LumenAiry is a pure-Python package published on
[PyPI](https://pypi.org/project/lumenairy/) (Production/Stable).
**Core dependencies (always installed): `numpy`, `scipy`,
`matplotlib`, `psutil`.**  Everything else (GPU, fast FFTs, Numba,
GUI, file formats, extended glass catalogs, JAX, multi-objective
optimisation) is opt-in via `pip install` extras.

The Python package itself is named lowercase (`import lumenairy`);
the project name **LumenAiry** is the brand / display form.

> Why `psutil` is in the core set: the library sizes its batch /
> chunk allocations from how much RAM the machine actually has
> free.  `psutil` is how it reads that number.  If `psutil` is
> missing it does not crash — it silently assumes a conservative
> 4 GB free, which can mis-size batches on a large machine (too
> small, leaving the box idle) or a small one (too large, risking
> an out-of-memory). It is cheap and always installed for that
> reason.

## Supported platforms

Three CI workflows exercise different slices of the matrix.  The
declared floor (`requires-python = ">=3.10"`) is genuinely tested,
not just declared:

| Workflow | Python | OS | What it runs |
|---|---|---|---|
| `unit-tests.yml` | 3.10 – 3.13 | Ubuntu | Fast unit suite (`-m "not integration"`) + `ruff` on every PR |
| `validate.yml` | 3.11 – 3.13 | Ubuntu **+** Windows | Full physics-validation suite (subprocess per file) |
| `publish.yml` verify-gate | 3.10 – 3.13 | Ubuntu | Re-runs the unit suite on the release tag before the PyPI upload |

In short: **supported and CI-tested on Python 3.10–3.13**.  The
full physics matrix covers 3.11–3.13 on Ubuntu and Windows; the
unit suite and the PyPI publish-verify gate additionally exercise
3.10 (the declared floor) on Ubuntu.  **3.14 is not yet covered**
— it was dropped from the classifiers because the optional
accelerators (numba, jax, pyfftw) do not yet publish 3.14 wheels;
the CI matrix grows first, then the classifier returns.

macOS is not in CI today; mac installs work but are validated only
by ad-hoc developer runs.  AMD/ROCm GPU installs need a Linux host
with a working ROCm driver stack.

## From PyPI (recommended)

LumenAiry is published on PyPI, so the everyday install is a single
`pip` command.  The canonical one-shot install — CPU acceleration
plus the test tooling — is:

```bash
pip install "lumenairy[all,dev]"
```

Add `[gui]` for the Optical Designer and/or `[gpu]` for a
CUDA/ROCm card as needed (these are deliberately left out of
`[all]`; see [Picking the right extras](#picking-the-right-extras)):

```bash
pip install "lumenairy[all,dev,gui]"      # + Optical Designer
pip install "lumenairy[all,dev,gpu]"      # + CUDA/ROCm GPU backend
```

If you only ever propagate beams and trace rays, plain
`pip install lumenairy` (core only) is enough.

## Developer install (from source)

Use the PyPI install above for everyday use.  Reach for the
editable source install only if you are **modifying the library
itself** or need a **specific commit / branch**:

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

The `-e` (editable) flag is what makes this a development install:
your edits to `lumenairy/*.py` take effect on the next `import`
without re-running `pip install`.  Choose source over PyPI **only**
when you are changing the library or pinning a commit; for normal
use the PyPI wheel is faster to install and identical to use.

**Requirements-file path.** If you prefer requirements files to
extras, the repo ships maintained mirrors of the pyproject groups:
`pip install -r requirements.txt` (core dependencies plus a
commented block of the optional groups to uncomment as needed),
and `pip install -r requirements.txt -r requirements-gui.txt` for
the Designer.

## Picking the right extras

**Which one do I actually need?**  Frame the choice by the
question you are really asking rather than by the dependency name:

- **"I just want to propagate beams and trace rays."** Install
  nothing extra — the core (`numpy`/`scipy`/`matplotlib`/`psutil`)
  is enough.
- **"My run is slow and CPU-bound."** Reach for `[fft]`, `[perf]`,
  and/or `[numba]`. They speed up the FFT, the phase-screen
  multiply, and the aspheric/Chebyshev math respectively. Add them
  only when something is actually slow — they are pure speedups,
  not new features.
- **"I have a GPU and big grids."** Reach for `[gpu]` *only* if you
  have a CUDA/ROCm card **and** your grids are large (roughly
  ≥ 2048). For small grids the cost of copying the array to the
  device and back outweighs the GPU's speed, so the CPU path wins.
- **"I need an exotic catalog glass."** Reach for `[glass]`. The
  common glasses ship built-in (bundled Sellmeier coefficients);
  `[glass]` is only for the extended catalogs.  Internally
  `get_glass_index(glass_name, wavelength)` resolves in order:
  `'air'` → 1.0, then a user-registered callable, then the
  built-in 3-term Sellmeier from `SELLMEIER_COEFFICIENTS`, and
  only as a last resort the optional `refractiveindex`
  `(shelf, book, page)` database — so common glasses never need
  the extra. (Full API: [[Function-Reference-Materials-and-Coatings]].)
- **"I want the Designer GUI / autodiff / Pareto optimisation /
  file formats."** `[gui]`, `[jax]`, `[multi_objective]`,
  `[hdf5]`/`[zarr]`/`[fits]` respectively.

| Extra | Pulls in | When you need it |
|---|---|---|
| (none) | numpy, scipy, matplotlib, psutil | Bare-bones wave + ray + common-catalog glass |
| `[fft]` | pyFFTW | 2-3x faster FFTs (with plan caching) for production runs |
| `[perf]` | numexpr | Fused phase-screen multiplies — lower peak memory in `apply_real_lens` |
| `[numba]` | numba | JIT-compiled aspheric coefficient sums and Chebyshev evaluators |
| `[gpu]` | cupy>=14.0 | CUDA / ROCm GPU backend (`use_gpu=True` flags become live). The `>=14.0` floor is required because `cupy.linalg.eig` (cuSOLVER `geev`) only exists since CuPy v14 |
| `[glass]` | refractiveindex | Extended glass-catalog lookups (Hikari, Sumita, formula-3 CDGM); common catalog glasses already work via bundled Sellmeier coefficients without it |
| `[jax]` | jax (CPU) | Automatic differentiation + JIT (XLA) for the `*_jax` propagators (`apply_real_lens_traced_jax`, `through_focus_scan_jax`) |
| `[jax-gpu]` | jax[cuda12] | Same, on NVIDIA via JAX (independent of the `[gpu]`/CuPy path) |
| `[multi_objective]` | pymoo | Multi-objective NSGA-II Pareto optimisation (`lumenairy.optimize.multi_objective`); not bundled in `[all]` because its transitive deps (autograd, deap, cma) are heavy |
| `[hdf5]` | h5py, filelock | Save/load fields and per-plane traces to HDF5 |
| `[zarr]` | zarr, filelock | Same, in chunked Zarr format (Python ≥ 3.11; zarr v3 drops 3.10) |
| `[fits]` | astropy | `load_fits_field`, `save_fits_field` |
| `[gui]` | PySide6, pyvista, pyvistaqt, h5py | Optical Designer GUI. After installing, launch it with the `lumenairy-designer` command (installed as a console script) |
| `[all]` | everything except `[gui]`, `[gpu]`, and `[multi_objective]` | One-shot install for non-GPU CPU-only users.  The exclusion of `[gpu]` is deliberate (CuPy is a multi-hundred-MB download and ROCm/CUDA-version-specific); a user calling `use_gpu=True` after `[all]`-only install will hit `ImportError: cupy not found`.  Add `[gpu]` explicitly. `[multi_objective]` is also excluded because its deps are heavy |
| `[dev]` | pytest, pytest-cov, pytest-benchmark | Running the `pytest`-based suites. `pytest` defaults to the fast unit suite (`tests/unit`, `-m "not integration"`); the full physics validation runs via `python validation/run_all.py` or `pytest -m integration` |

For most workflows: `pip install "lumenairy[all,dev]"` is the
right default.  Add `[gpu]` if you have a CUDA/ROCm GPU and want
to flip `use_gpu=True`.  Add `[gui]` if you want the Optical
Designer — then launch it with `lumenairy-designer`.

**Conda / mamba.**  Users on conda-managed environments can
install CuPy together with the CUDA toolkit via
`conda install -c conda-forge cupy` (often easier than the pip
path on shared HPC machines), then `pip install lumenairy` (or
`pip install -e .` in the source tree) for the package itself.  No
`environment.yml` is shipped with the repo today — file an issue
if you'd find one useful.

## GPU setup

LumenAiry's GPU path is driven entirely through CuPy's Array-API
namespace — no custom CUDA kernels, no explicit stream / event /
plan management — so any backend CuPy supports comes along for
free.  In practice that means both NVIDIA (CUDA) and AMD (ROCm /
HIP) GPUs work out of the box; pick the wheel that matches your
hardware.

Why the GPU path is so portable: because LumenAiry never writes
raw CUDA kernels — it dispatches every array operation through
CuPy's Array-API namespace — anything CuPy itself supports
(NVIDIA CUDA, AMD ROCm/HIP) works unchanged.  There are no
separate code paths to maintain or worry about; you are really
just choosing the right CuPy wheel for your driver.

**NVIDIA (CUDA).**  The `[gpu]` extra installs `cupy>=14.0` (the
`>=14.0` floor is required because `cupy.linalg.eig`, backed by
cuSOLVER `geev`, only exists since CuPy v14), but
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

To run the full physics-validation suite (several minutes — it
runs each of the ~35 `test_*.py` files, ~700 physics assertions
total, in its own subprocess with a 600 s per-file timeout):

```bash
python validation/run_all.py
```

A passing run ends with `ALL N files passed.`  Per-file output is
suppressed by default; use `--quiet` for just the summary or pass
specific test names to run a subset:

```bash
python validation/run_all.py test_lenses test_propagation
```

If you installed `[dev]`, `pytest` defaults to the fast unit suite
(`tests/unit`, run with `-m "not integration"`); the full physics
validation runs via `python validation/run_all.py` or, as a pytest
subprocess wrapper, `pytest -m integration`.

## Common install snags

- **`pyfftw` build fails on Windows** — the wheel sometimes lags
  the latest Python.  Either install a slightly older Python (3.12)
  or skip the `[fft]` extra; the library falls back through
  `scipy.fft` (often 2-3× faster than `numpy.fft` for non-power-
  of-2 sizes, same API, no compilation needed) to `numpy.fft`.
- **`refractiveindex` not found** — it is the optional `[glass]`
  extra, not a core dependency. Install it with
  `pip install "lumenairy[glass]"` if you need the extended
  catalogs (Hikari, Sumita, formula-3 CDGM). Common-catalog
  glasses work without it: when `refractiveindex` is absent,
  `glass.py` transparently falls back to the bundled
  `SELLMEIER_COEFFICIENTS`; only un-bundled `(shelf, book, page)`
  tuple lookups raise `ImportError` on first use. (See
  [[Function-Reference-Materials-and-Coatings]] for `get_glass_index`,
  `get_glass_index_complex`, `list_glasses`, `search_glasses`,
  and the `Material` class.)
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

---

*Verified against LumenAiry v5.14.3.*
