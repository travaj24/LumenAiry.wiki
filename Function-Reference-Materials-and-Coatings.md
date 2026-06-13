# Function Reference — Materials, Coatings and Glass

> Verified against LumenAiry **v5.14.3**.
> Source modules: `lumenairy/elements/materials.py`,
> `lumenairy/elements/coatings.py`, `lumenairy/glass.py`.
> Companion theory: [[Theory and Conventions]],
> [[Physics VIII Diffractive Optical Elements]].

Before you can trace a single ray you have to answer two physical
questions about every piece of stuff the light passes through:
**how fast does light go in here**, and **how much of it sticks to the
walls and never comes back out?**  The first answer is the real
refractive index $n$ (the wave slows to $c/n$); the second is the
extinction coefficient $\kappa$ (the wave's amplitude decays as it
goes).  This page is the library's *index answer book*: the lookup
tables, dispersion fits, and thin-film stack calculators that turn a
glass name or a vendor data sheet into the $n$, $\kappa$, and
$\varepsilon = (n + i\kappa)^2$ that every propagator, lens, and
grating solver actually consumes.

Everything documented here is re-exported at the top level, so
`lumenairy.get_glass_index` and `lumenairy.glass.get_glass_index`
are the same object; likewise `lumenairy.Material`,
`lumenairy.coating_reflectance`, and so on.

**The loss-sign convention that bites.**  Throughout LumenAiry the
complex refractive index is $n_\mathrm{complex} = n + i\kappa$ with the
**public, user-facing $\kappa \ge 0$ meaning absorption** (a passive,
lossy medium).  This pairs with the library-wide $e^{-i\omega t}$ time
convention and $\mathrm{Im}(\varepsilon) > 0 =$ loss.  A
positive-imaginary part is *gain*, not loss, only at the internal
solver layer where the sign is flipped on purpose — at this API you
always pass and receive $\kappa \ge 0$ for absorbing materials.  See
[[Theory and Conventions]] for the full table.

## Quick chooser

| You want… | Use |
|---|---|
| Turn a vendor $n$/$k$ CSV into a dispersive material | [`Material.from_csv`](#material) |
| A callable `wl -> eps` to feed a grating-solver layer | [`Material`](#material) |
| The complex index at one wavelength for an `n_substrate` slot | [`Material.index`](#materialindex) |
| The real index of a named catalogue glass | [`get_glass_index`](#get_glass_index) |
| The complex index $n + i\kappa$ of a named glass | [`get_glass_index_complex`](#get_glass_index_complex) |
| Browse / search the glass catalogue | [`list_glasses`](#list_glasses-and-search_glasses), [`search_glasses`](#list_glasses-and-search_glasses) |
| A single-layer quarter-wave AR design | [`quarter_wave_ar`](#quarter_wave_ar) |
| A 2-layer broadband V-coat AR design | [`broadband_ar_v_coat`](#broadband_ar_v_coat) |
| R / T / phase of an arbitrary multilayer stack | [`coating_reflectance`](#coating_reflectance) |
| The same, differentiable w.r.t. layer thickness | [`coating_reflectance_jax`](#coating_reflectance_jax) |
| The index of a thin-film coating material | [`get_coating_material_index`](#get_coating_material_index) |

---

## `Material`

```python
Material(wavelengths, n, k=None, *, name=None)
```

**The intuition.**  A real glass or metal does not have *one* refractive
index — it has a whole *table* of index vs colour, because a wave of one
colour and a wave of another travel at slightly different speeds in the
same material (dispersion).  `Material` is that table, wrapped so the
rest of the library never has to care that it *is* a table: it becomes a
single callable `wl -> eps`.  Hand it a wavelength and it hands back the
permittivity at that colour by interpolating its tabulated $n$ and $k$.
Drop it into a wavelength sweep and every colour automatically gets the
right glass — no more re-writing the same `np.interp` loader in every
project.

**Construction.**  `wavelengths` is the 1-D wavelength grid **in metres**
(at least two points, strictly increasing after the internal sort);
`n` is the matching real-index array; `k` is the matching extinction
array (defaults to all-zeros, i.e. lossless).  All three must be the
same shape and finite.  The constructor sorts by wavelength, rejects
duplicate wavelengths, and stores `self.wl`, `self.n`, `self.k`,
`self.name`.

> **Loss convention.**  `k` is the **public $k \ge 0$ lossy**
> extinction coefficient.  A `Material` returns
> $\varepsilon = (n + i k)^2$, so $k > 0$ gives $\mathrm{Im}(\varepsilon) > 0$
> — absorption under the $e^{-i\omega t}$ convention.

**Calling it: `material(wl) -> complex`.**  The `__call__` returns the
**permittivity** at a scalar wavelength:

$$\varepsilon(\lambda) = \bigl(n(\lambda) + i\,k(\lambda)\bigr)^2 .$$

Interpolation is **linear in $n$ and in $k$ separately** (not in
$\varepsilon$), matching the convention every solver sweep in the
library expects.  A wavelength outside the tabulated range
**raises `ValueError`** — there is *no silent extrapolation*, because a
dispersion table extrapolated past its data is physically meaningless
(and a common source of quietly-wrong results).

This `wl -> eps` contract is exactly what the rigorous grating solvers
accept for a dispersive layer: `RCWAStack.add_layer(thickness, eps=cu)`,
`PMMStack` / `PMM2DStack` segments, the `*_vs_wavelength` entry points,
and the `materials={...}` dicts consumed by the stack builders.

```python
import numpy as np
from lumenairy import Material

# A two-point lossy table (e.g. a metal near 1.55 um)
au = Material(
    wavelengths=np.array([1.50e-6, 1.60e-6]),
    n=np.array([0.52, 0.55]),
    k=np.array([10.7, 11.5]),
    name='Au-demo',
)
eps_1p55 = au(1.55e-6)          # complex permittivity, interpolated
# -> feed straight into a solver:
#    stack.add_layer(70e-9, eps=au)   # dispersive layer, swept automatically
```

### `Material.index`

```python
Material.index(wl) -> complex
```

Returns the **complex refractive index** $n + i k$ (not $\varepsilon$)
at a scalar wavelength, with the same $k \ge 0$ lossy convention and the
same out-of-range `ValueError` guard (it re-uses `__call__`'s range
check).  This is the form the solver `n_substrate` / `n_superstrate`
half-space slots want — those slots take an *index*, while a layer's
`eps=` slot takes the *permittivity* from `__call__`.

```python
n_sub = au.index(1.55e-6)       # n + i k for an n_substrate= slot
```

### `Material.from_csv`

```python
Material.from_csv(path, *, wl_unit=1.0, name=None,
                  delimiter=None, skip_header=0) -> Material
```

**The intuition.**  Every coating vendor and every entry on
refractiveindex.info hands you the same thing: a little text file with a
wavelength column and one or two index columns.  `from_csv` turns that
file into a plug-in `Material` in one line, so a measured or downloaded
$n$/$k$ table becomes a first-class library material with no glue code.

- **`wl_unit`** scales the wavelength column to metres: `1e-6` for a
  micron column, `1e-9` for a nanometre column, `1.0` (default) if the
  file is already in metres.  This is the single most common mistake —
  set it to match your file's wavelength units.
- **`delimiter`** — `None` (default) splits on commas-or-whitespace
  (commas are replaced by spaces first), so the same call reads CSV and
  whitespace tables; pass an explicit delimiter to override.
- **`skip_header`** — number of leading rows to skip outright.  Beyond
  that, any line that fails to parse as numbers (headers, comments) is
  **silently skipped**, so a stray header row will not crash the load.
- Each kept row must have **at least two** numeric columns
  (`wavelength, n`); a third column is read as `k`, and a missing third
  column defaults to `k = 0` (lossless).  Fewer than two parsable rows
  raises `ValueError`.
- `name` defaults to `str(path)`.

```python
from lumenairy import Material
cu = Material.from_csv("McPeak_Cu.csv", wl_unit=1e-6, name="Cu")  # um column
stack.add_layer(70e-9, eps=cu)        # dispersive, lossy copper layer
```

---

## `get_glass_index`

```python
get_glass_index(glass_name, wavelength) -> float
```

**The intuition.**  Where `Material` is *your* table, `get_glass_index`
is the *cabinet of named, pre-stocked glasses* — N-BK7, fused silica,
the SF flints, the lanthanum crowns.  Ask for a glass by its catalogue
name and a wavelength (in metres) and you get back the real refractive
index $n$ at that colour.

**Resolution order** (the lookup tries each rung in turn):

1. **`'air'`** (case-insensitive) → returns `1.0` immediately, before any
   registry lookup.
2. **A callable** registered in `GLASS_REGISTRY[name]` → called with the
   wavelength in metres; the real part of its return is used (so a
   callable may return a `complex` $n + i\kappa$ and the real-only API
   strips $\kappa$).  No validity warning — a custom callable owns its
   own valid band.
3. **The `'__sellmeier__'` sentinel** → evaluates the bundled 3-term
   Sellmeier fit from `SELLMEIER_COEFFICIENTS` (pure float math, no
   network, no optional package).
4. **The `'__polynomial__'` sentinel** → evaluates the bundled
   refractiveindex.info *formula-3* polynomial fit from
   `POLYNOMIAL_COEFFICIENTS`.
5. **A `(shelf, book, page)` tuple** → dispatches to the optional
   `refractiveindex` package for a live (cached) refractiveindex.info
   lookup.  If that package is **not** installed but bundled Sellmeier or
   polynomial coefficients exist for the same name, those are used as a
   fallback; otherwise a clear `ImportError` (or `NotImplementedError`
   for a known-but-not-yet-bundled formula-3 glass) is raised.

**What Sellmeier actually is, physically.**  The Sellmeier formula is
nothing more than a smooth curve fit to the universal fact that a
transparent glass's index *rises toward the blue* (and steepens as you
approach the material's UV absorption resonances).  Each term has a
resonance pole; far from the poles the curve is gentle, which is why one
3-term fit covers the whole visible-to-near-IR band of a typical glass:

$$
n^2(\lambda) - 1 = \sum_{i=1}^{3} \frac{B_i\,\lambda^2}{\lambda^2 - C_i},
\qquad \lambda \text{ in } \mu\mathrm{m},\ C_i \text{ in } \mu\mathrm{m}^2 .
$$

`SELLMEIER_COEFFICIENTS[name]` stores each glass as
`((B1, B2, B3), (C1, C2, C3))` with the $C_i$ pre-squared into
$\mu\mathrm{m}^2$.  The formula-3 polynomial variant (used by the
Hikari / Sumita / some CDGM catalogues) instead fits
$n^2 = c_0 + \sum_i c_i\,\lambda^{p_i}$ with mixed exponents.

**Validity ranges.**  Each glass's documented fit band lives in
`GLASS_VALIDITY[name]` as `(lambda_min, lambda_max)` in metres.  Asking
for a wavelength **outside** that band still returns a value (extrapolation
is occasionally useful for design exploration) but emits a one-shot
`UserWarning` — the fit has no physical meaning past its resonances, and
an extrapolated Sellmeier can return a non-physical $n < 1$ or even a
negative $n^2$ (which raises). Glasses with no `GLASS_VALIDITY` entry
default to `(0.0, inf)` and never warn.

> **The optional `[glass]` extra.**  The `(shelf, book, page)` tuple rung
> needs `pip install refractiveindex` (or `pip install lumenairy[glass]`).
> Everything with bundled Sellmeier / polynomial coefficients works with
> **zero** optional dependencies — only catalogue glasses that lack a
> bundled fit require the extra.

```python
from lumenairy import get_glass_index
n = get_glass_index('N-BK7', 587.6e-9)   # d-line -> 1.5168...

# Register a custom dispersion in one line (Cauchy A + B/lam^2):
from lumenairy.glass import GLASS_REGISTRY
GLASS_REGISTRY['MY_GLASS'] = lambda wl: 1.5 + 1e-2 / (wl * 1e6) ** 2
get_glass_index('MY_GLASS', 1.31e-6)
```

A name that is not in the registry raises `ValueError` with a
*"Did you mean…?"* suggestion list built from a substring search and a
`difflib` spell-check fallback.

---

## `get_glass_index_complex`

```python
get_glass_index_complex(glass_name, wavelength) -> complex
```

The lossy sibling of `get_glass_index`: returns $n + i\kappa$ with the
**$\kappa > 0 =$ absorption** convention.  Same resolution order, with
two wrinkles:

- A **callable** registry entry that returns a `complex` value has its
  $\kappa$ **preserved** — this is how you model an absorbing or
  active material with one user function.
- The **Sellmeier / polynomial / sentinel** paths carry no extinction
  data, so they return $\kappa = 0$ explicitly.  A **tuple** path tries
  refractiveindex.info for $\kappa$; when the database has no extinction
  for that entry (common for SCHOTT `specs` glasses), it warns once and
  falls back to $\kappa = 0$ — the lossless approximation — so a caller
  that asked for complex-$n$ (e.g. `apply_real_lens(absorption=True)`)
  knows it did not get real loss data.

**Using $\kappa$.**  The imaginary part feeds bulk attenuation over a
path length $d$:

$$
\frac{I(d)}{I(0)} = \exp\!\left(-\frac{4\pi\kappa\,d}{\lambda}\right)
\quad\Longleftrightarrow\quad
\frac{|E(d)|}{|E(0)|} = \exp\!\left(-\frac{2\pi\kappa\,d}{\lambda}\right).
$$

```python
from lumenairy import get_glass_index_complex
nc = get_glass_index_complex('N-BK7', 1.31e-6)   # ~1.5036 + ~0j (kappa ~ 0)
kappa = nc.imag
```

---

## `list_glasses` and `search_glasses`

```python
list_glasses() -> list[str]
search_glasses(pattern) -> list[str]
```

**The intuition.**  These two are how you *browse the cabinet*.
`list_glasses()` returns every registered glass name, sorted (excluding
the internal `__...__` markers) — ideal for an auto-complete list or for
printing the menu on a typo.  `search_glasses(pattern)` narrows the
cabinet by a **case-insensitive substring**: `search_glasses('LASF')`
returns every lanthanum-flint glass, `search_glasses('SF')` every heavy
flint.

```python
from lumenairy import list_glasses, search_glasses
search_glasses('LASF')   # ['E-LASF016', 'J-LASF09A', 'N-LASF31A', 'N-LASF40', ...]
```

### The registry data structures

These three module-level dicts are the catalogue itself; all are
re-exported at the top level and may be edited in place to add or
override a glass.

| Object | What it holds |
|---|---|
| `GLASS_REGISTRY` | `name -> entry`, where `entry` is a `(shelf, book, page)` refractiveindex.info tuple, a `callable(wl_m) -> n`/`complex`, the `'__sellmeier__'` / `'__polynomial__'` sentinel, or an internal marker. The single source of truth for *which* lookup path a name takes. |
| `SELLMEIER_COEFFICIENTS` | `name -> ((B1, B2, B3), (C1, C2, C3))` 3-term Sellmeier fits ($C_i$ in $\mu\mathrm{m}^2$). The no-dependency fallback for the bundled Schott / Ohara / CDGM crowns and flints. |
| `GLASS_VALIDITY` | `name -> (lambda_min, lambda_max)` in metres — the documented fit band. Out-of-band lookups warn (once per glass/wavelength). |

A module-load consistency check enforces that every `'__sellmeier__'` /
`'__polynomial__'` flag has a coefficient row, every coefficient row and
every validity entry has a registry entry, and every validity tuple is
well-formed — so the catalogue can never silently drift.

```python
from lumenairy.glass import GLASS_REGISTRY, SELLMEIER_COEFFICIENTS
# Add a tuple-style glass (needs the [glass] extra to resolve):
GLASS_REGISTRY['SPECIAL'] = ('specs', 'SCHOTT-optical', 'N-SF66')
# Or a no-dependency Sellmeier glass:
GLASS_REGISTRY['MY_CROWN'] = '__sellmeier__'
SELLMEIER_COEFFICIENTS['MY_CROWN'] = ((1.03, 0.23, 1.01),
                                      (6.0e-3, 2.0e-2, 103.6))
```

---

## Thin-film coatings

A bare glass-air interface reflects roughly $\bigl(\tfrac{n-1}{n+1}\bigr)^2 \approx 4\%$
of the light — and a multi-element lens with a dozen such interfaces can
throw away a third of its throughput in surface reflections alone. A
**thin-film coating** kills those reflections (an *AR* coat) or boosts
them (an *HR* mirror) by exploiting interference between the reflections
off the front and back faces of one or more sub-wavelength films.

**The quarter-wave AR film is noise-cancelling headphones for light.**
Coat the glass with a film exactly a quarter-wavelength thick (optically)
whose index is the geometric mean of air and glass. The reflection off
the *front* of the film and the reflection off the *back* of the film
then come back **exactly half a wave out of phase**, and — because the
mean-index choice makes them equal in amplitude — they cancel. Just as a
headphone plays the inverse of the noise so the two sum to silence, the
film plays the inverse reflection so the two sum to (near) zero reflected
light at the design wavelength.

### `coating_reflectance`

```python
coating_reflectance(layers, wavelengths, angle=0.0,
                    n_substrate=1.52, n_ambient=1.0,
                    polarization='avg')
    -> (R, T, phase_r)
```

The **transfer-matrix method (TMM)** workhorse: the exact reflectance
$R$, transmittance $T$, and reflection phase of an arbitrary multilayer
stack vs wavelength and angle of incidence.

- **`layers`** — a list of `(n, d)` pairs, `n` the (possibly **complex**)
  refractive index and `d` the **physical** thickness in metres.
  **Ordered from the ambient side inward** — the first entry is the
  outermost layer (the one the light hits first). This ordering is
  load-bearing: feeding an AR design substrate-first models a different
  stack.
- **`wavelengths`** — scalar or array of vacuum wavelengths [m]. Scalar
  in → scalar `(R, T, phase_r)` out; array in → arrays out.
- **`angle`** — angle of incidence [rad] in the ambient medium
  (default `0.0`, normal incidence).
- **`n_substrate`** *(default `1.52`)*, **`n_ambient`** *(default `1.0`)*
  — the bounding half-spaces (real or complex).
- **`polarization`** — `'s'`, `'p'`, or `'avg'` (default, the energy
  average of s and p).

**The math.** Each layer $j$ contributes a $2\times2$ characteristic
matrix

$$
M_j =
\begin{bmatrix}
\cos\delta_j & -\,i\,\sin\delta_j / \eta_j \\[2pt]
-\,i\,\eta_j \sin\delta_j & \cos\delta_j
\end{bmatrix},
\qquad
\delta_j = \frac{2\pi\,n_j\,d_j\,\cos\theta_j}{\lambda},
$$

with the phase thickness $\delta_j$ and the polarization-dependent
admittance $\eta_j$ ($\eta = n\cos\theta$ for s-pol, $n/\cos\theta$ for
p-pol). The full stack matrix $M = \prod_j M_j$ closes against the
substrate and ambient admittances to give the amplitude reflection /
transmission coefficients.

**Complex-Snell (v5.6).** The wall-normal $\cos\theta$ is fixed by the
conserved Snell invariant $n_0 \sin\theta_0$ and carried as a *complex*
number on the decaying-evanescent branch $\mathrm{Im}(n_j\cos\theta_j) \ge 0$.
This means two physically important regimes are handled **exactly**:

- **Lossy / metallic layers** — a complex $n$ is no longer truncated, so
  metal mirrors and metal-dielectric hybrids get physically correct
  absorbing-layer phase and $R$/$T$.
- **TIR / frustrated TIR** — past the critical angle $\cos\theta$ goes
  imaginary, the $\cos/\sin$ become $\cosh/\sinh$, and a totally
  reflecting interface correctly returns $R \to 1$, $T \to 0$ (the
  high-AOI polarizing-beam-splitter case).

For a fully **real-index, sub-critical** stack — the everyday
transparent AR / HR design — $\cos\theta$ is real and the result is
**bit-identical** to the pre-v5.6 real-Snell path.

```python
from lumenairy import coating_reflectance, quarter_wave_ar
import numpy as np

wl = np.linspace(0.4e-6, 0.7e-6, 301)
ar = quarter_wave_ar(n_substrate=1.52, wavelength_center=0.55e-6)
R, T, phase = coating_reflectance(ar, wl, n_substrate=1.52)
print(R.min())     # ~0 near 550 nm; energy conserved R + T ~ 1
```

### `quarter_wave_ar`

```python
quarter_wave_ar(n_substrate, wavelength_center) -> [(n_layer, d)]
```

Designs the canonical **single-layer quarter-wave AR**: one film of the
ideal mean index $n_\mathrm{layer} = \sqrt{n_\mathrm{substrate}}$ at a
quarter-wave optical thickness
$d = \lambda_\mathrm{center} / (4\,n_\mathrm{layer})$. Returns a one-element
`[(n_layer, d)]` list in `coating_reflectance` order (ambient-side first
— unobservable for a single layer, but stated so multilayer callers
agree). This is the textbook MgF$_2$-like AR; it nulls the reflection at
exactly one wavelength.

### `broadband_ar_v_coat`

```python
broadband_ar_v_coat(n_substrate, wavelength_center) -> [(n, d), (n, d)]
```

A simple **2-layer V-coat** for broader-band use. Returns two quarter-wave
layers in `coating_reflectance` order, **ambient-side first**:

1. a **low-index** MgF$_2$-like layer ($n_L = 1.38$) on the air side, then
2. a **high-index** TiO$_2$-like layer ($n_H = 2.3$) next to the substrate,

with thicknesses $d_L = \lambda_c/(4 n_L)$ and $d_H = \lambda_c/(4 n_H)$.

> **The order is load-bearing.** Feeding this list to
> `coating_reflectance` *substrate-first* would model an HR stack, not an
> AR V-coat — pinned by a 550 nm round-trip test. The name "V-coat" is
> the shape of its reflectance curve: a narrow V dipping to near-zero at
> the design wavelength, the broadband cousin of the single quarter-wave
> dip.

### `get_coating_material_index`

```python
get_coating_material_index(material, wavelength) -> float | ndarray
```

**The intuition.** Bulk optical glasses and thin-film coating materials
are *different cabinets*. The substances you sputter as a coating —
MgF$_2$, SiO$_2$, TiO$_2$, Ta$_2$O$_5$, HfO$_2$, … — are not in the bulk
`GLASS_REGISTRY` in a thin-film-relevant way, so they get their own index
book: `COATING_MATERIAL_REGISTRY`. This function is its accessor.

- **`material`** — a key in `COATING_MATERIAL_REGISTRY` (`KeyError` with a
  known-materials list otherwise).
- **`wavelength`** — scalar (→ `float`) or array (→ `ndarray`) of vacuum
  wavelengths [m].
- **Returns** the **real** refractive index. If the material has a
  `'sellmeier'` entry the dispersion is computed; otherwise the flat
  `'n_constant'` value (quoted at `'ref_wavelength'`, always 550 nm for
  the bundled visible-band designs) is returned.
- Wavelengths outside the material's documented `'range'` emit a
  `UserWarning` (the value is still returned); NaN or negative
  wavelengths each warn as well (the Sellmeier form is sign-symmetric,
  so a negative wavelength is computed at $|\lambda|$ and flagged as a
  probable unit error).

```python
from lumenairy import get_coating_material_index, COATING_MATERIAL_REGISTRY
n_mgf2 = get_coating_material_index('MgF2', 0.55e-6)   # ~1.38, dispersive
sorted(COATING_MATERIAL_REGISTRY)   # ['Al2O3','CaF2','CeO2','HfO2',...]
```

`COATING_MATERIAL_REGISTRY[name]` is a dict carrying `'n_constant'`,
`'ref_wavelength'`, `'range'`, and (for the top dielectrics) a
`'sellmeier'` tuple in the same $((B_1,B_2,B_3),(C_1,C_2,C_3))$ form as
`SELLMEIER_COEFFICIENTS`. Edit it in place to add a material or override a
range.

---

## Differentiable coatings — `coating_reflectance_jax`

```python
coating_reflectance_jax(layers, wavelength, angle=0.0,
                        n_substrate=1.52, n_ambient=1.0,
                        polarization='avg') -> jax.Array
```

**The intuition.** Computing the reflectance of a *given* stack tells you
where you are; what you really want, for design, is the **slope** of
reflectance versus each layer's thickness — *which way, and how much, to
nudge each film to push the reflection toward zero.* `coating_reflectance_jax`
returns the reflectance through a JAX-differentiable Abelès transfer-matrix
product, so wrapping it in `jax.grad` hands you exactly those slopes and an
optimizer can dial an AR / HR / band-pass stack to its target by gradient
descent — no finite-difference probing.

- **Differentiable w.r.t. the layer thicknesses.** Pass the thicknesses
  as `jax.numpy` scalars/arrays and `jax.grad` flows through the matrix
  product. The Snell-angle chain uses the conserved invariant
  $n_0\sin\theta_0$ over the *concrete* indices and angle (which do not
  depend on the differentiated thicknesses), carrying the same complex
  $\cos\theta$ on the decaying-evanescent branch as
  `coating_reflectance`, so lossy / metal layers and TIR are handled
  correctly here too.
- **Returns** a scalar `R` (the average over `polarization`, the power
  reflectance at the single `wavelength`) — not the `(R, T, phase)`
  triple of the NumPy version. The parameters otherwise mirror
  `coating_reflectance` (`layers` ambient-side first; `polarization`
  one of `'s'` / `'p'` / `'avg'`).
- **Requires the optional `jax` extra** (`pip install lumenairy[jax]`);
  it raises a clear `ImportError` otherwise. For non-differentiable
  evaluation use `coating_reflectance`.

To use it inside the library's optimizer, wrap it in a
`lumenairy.optimize.JaxMeritTerm` with `needs_ray=False` (the coating
merit has no geometric ray leg) and minimise against a target reflectance.

```python
import jax, jax.numpy as jnp
from lumenairy import coating_reflectance_jax

def loss(d):                      # d = single AR layer thickness
    layers = [(jnp.sqrt(1.52), d)]
    return coating_reflectance_jax(layers, 0.55e-6, n_substrate=1.52)

g = jax.grad(loss)(jnp.asarray(0.55e-6 / (4 * 1.232)))   # dR/dd
```

---

## See also

- [[Function Reference RCWA]] — the rigorous Fourier-Modal-Method grating
  solver whose `RCWAStack.add_layer(thickness, eps=…)` consumes a
  `Material` callable directly; takes refractive index $n$ for the
  efficiency family and permittivity $\varepsilon = n^2$ for the Jones
  family.
- [[Function Reference PMM]] — the Polynomial Modal Method solver
  (no accuracy floor for metals / TM); its segments and `materials={...}`
  dicts also accept a `Material`.
- [[Function-Reference-Grating-Geometry]] — segment / shape builders that
  pair material indices with grating geometry.
- [[Function Reference Lenses]] — `apply_real_lens(fresnel=…, absorption=…)`,
  whose per-surface throughput and bulk loss are driven by
  `get_glass_index_complex`; surfaces carry `glass_before` / `glass_after`
  names resolved through this registry.
- [[Function Reference Prescriptions]] — where glass names are attached to
  lens surfaces.
- [[Function Reference Optimization]] — `JaxMeritTerm` and the
  gradient-based design loops that consume `coating_reflectance_jax`.
- [[Physics VIII Diffractive Optical Elements]] — the thin-grating /
  metasurface physics that uses these material indices.
- [[Theory and Conventions]] — the $e^{-i\omega t}$ time convention,
  $n = n + i\kappa$ with $\kappa \ge 0$ loss, $\mathrm{Im}(\varepsilon) > 0$
  loss, and SI units that govern every quantity on this page.
