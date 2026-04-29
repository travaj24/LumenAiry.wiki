# Installation

LumenAiry is a pure-Python package; the only required dependencies
are NumPy, SciPy, matplotlib, and `refractiveindex`.  Everything else
(GPU, fast FFTs, Numba, GUI, file formats) is opt-in via
`pip install` extras.

The Python package itself is named lowercase (`import lumenairy`);
the project name **LumenAiry** is the brand / display form.

## Requirements

- **Python** 3.9 or newer (CI tests 3.11, 3.12, 3.13)
- **OS** Linux, macOS, Windows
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
cd Lumenairy
python -m venv .venv
. .venv/bin/activate            # Windows: .venv\Scripts\activate
pip install -e ".[all,dev,gui]"
```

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
| `[gpu]` | cupy | CUDA GPU backend (`use_gpu=True` flags become live) |
| `[hdf5]` | h5py | Save/load fields and per-plane traces to HDF5 |
| `[zarr]` | zarr | Same, in chunked Zarr format |
| `[fits]` | astropy | `load_fits_field`, `save_fits_field` |
| `[gui]` | PySide6, pyvista, pyvistaqt, h5py | Optical Designer GUI |
| `[all]` | everything except `[gui]` and `[gpu]` | One-shot install for non-GPU users |
| `[dev]` | pytest, pytest-cov | Running the validation suite |

For most workflows: `pip install -e ".[all,dev]"` is the right
default.  Add `[gpu]` if you have a CUDA GPU and want to flip
`use_gpu=True`.  Add `[gui]` if you want the Optical Designer.

## GPU setup

The `[gpu]` extra installs `cupy>=11.0`, but you must install the
**CUDA Toolkit version that matches your driver** separately —
follow https://docs.cupy.dev/en/stable/install.html.  Once cupy
imports successfully, `lumenairy.CUPY_AVAILABLE` will be `True`
and any function with a `use_gpu=True` flag will dispatch to the
GPU.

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
  or skip the `[fft]` extra; the library falls back to NumPy FFTs.
- **`refractiveindex` not found** — it's listed as a hard
  dependency; double-check `pip install -e .` actually completed
  (re-run with `-v` if you're not sure).
- **Qt platform plugin error on `[gui]`** — Linux users often
  need `libxcb-cursor0`; Windows usually "just works" once PySide6
  is installed.
- **`cupy` import succeeds but everything is slow** — confirm
  CUDA toolkit version matches the cupy build you installed
  (`cupy.show_config()`).
