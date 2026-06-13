# Function Reference — Constraints & Multi-Objective Optimization

> Verified against LumenAiry **v5.14.3**.
> Source modules: `lumenairy/optimize/context.py`,
> `lumenairy/optimize/multi_objective.py`,
> `lumenairy/optimize/parameterizations.py`,
> `lumenairy/optimize/driver.py`.

The bread-and-butter optimizer ([[Function Reference Optimization]])
collapses every design goal into a single weighted *merit* and walks
downhill.  That is the right tool when your goals are negotiable —
"smaller spot is better, closer focal length is better, and I'm happy
to trade a little of one for the other."  This page documents the two
escape hatches for when that picture breaks down:

- a **`Constraint`** is a *hard wall* — a quantity the optimizer may
  approach but must never cross (a manufacturing minimum, a packaging
  maximum);
- **`design_optimize_multi_objective`** returns a **whole menu** of
  non-dominated designs (the Pareto front) instead of one compromise,
  so you can browse the trade-off rather than pre-commit to weights.

It also covers two supporting pieces: **`RawParameterization`** (drive
the optimizer with a bare free-vector when there is no lens
prescription — RCWA / coatings / metasurfaces), and the **wave-propagator
registry** (`register_wave_propagator`, `WAVE_PROPAGATOR_REGISTRY`) that
teaches `design_optimize` new wave physics without forking the library.

Every public symbol on this page is re-exported at the top level, so
`lumenairy.Constraint` and
`lumenairy.optimize.Constraint` are the same object.

## Quick chooser

| You want… | Use |
|---|---|
| A *true* physical / manufacturing limit the design may never cross | [`Constraint`](#the-constraint-class) + `constraints=` |
| A *preference* (closer is better, but not forbidden) | a soft merit term — see [[Function Reference Optimization]] |
| The whole trade-off menu, not one weighted compromise | [`design_optimize_multi_objective`](#design_optimize_multi_objective) |
| Probe whether the Pareto backend is installed | [`PYMOO_AVAILABLE`](#optional-dependency-pymoo) |
| Optimize a design that has **no** lens prescription (RCWA / coating / metasurface) | [`RawParameterization`](#rawparameterization) |
| Plug a custom wave model into the optimizer | [`register_wave_propagator`](#custom-wave-propagator-registry) |

---

## Soft penalties vs hard constraints

**Physical picture.**  The merit-term zoo nudges a design with *springs*.
Each term is a soft penalty — the further a quantity drifts from its
target, the harder the spring pulls back, but the spring can always be
stretched if doing so buys a bigger reward somewhere else.  A
`MinThicknessMerit` set to "at least 0.5 mm" with a tiny weight will let
the optimizer thin an edge to 0.3 mm if that sharpens the focus enough.
A spring discourages; it does not forbid.

A **`Constraint`** is a *wall*.  The optimizer can slide *along* the
wall — surfaces sitting exactly at the minimum edge thickness are
allowed — but it can never pass through it.  Reach for a wall when the
limit is non-negotiable: a minimum edge thickness the fab simply cannot
grind below, a maximum diameter that must fit the housing, a back focal
length the mechanical design has already committed to.  Reach for a
spring when the limit is really a preference.

**The rigorous part.**  A `Constraint` wraps a scalar callable
$f(x)$ and a closed interval, and enforces

$$\mathrm{lb} \le f(x) \le \mathrm{ub}$$

as a *hard* constraint via
[`scipy.optimize.NonlinearConstraint`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.NonlinearConstraint.html),
threaded through `scipy.optimize.minimize`.  This is fundamentally
different from the merit terms' soft pattern
$w \cdot \max(0,\; x - \mathrm{threshold})^2$: the soft penalty merely
adds curvature to the objective, while the hard constraint reshapes the
*feasible set* the optimizer is allowed to explore.

> ⚠️ **Only two SciPy methods honour hard constraints.**  Hard
> constraints are enforced exactly only by `method='SLSQP'` and
> `method='trust-constr'`.  They are **not** supported by the default
> `'L-BFGS-B'`, nor by Powell / Nelder-Mead / the global methods
> (differential evolution, basin-hopping, dual annealing).  Passing a
> non-empty `constraints=` with any other method raises a clear
> `ValueError` up front (recommending SLSQP / trust-constr) rather than
> silently dropping the wall — see `_METHODS_SUPPORTING_CONSTRAINTS =
> ('SLSQP', 'trust-constr')` in `context.py`.  SLSQP is the right pick
> for small-to-medium problems with smooth merits; trust-constr for
> larger or non-smooth ones.

---

## The `Constraint` class

```python
Constraint(fun, lb=None, ub=None, label='', jac=None)
```

A `@dataclass` (in `lumenairy/optimize/context.py`) wrapping one scalar
callable plus inclusive bounds.

**Fields**

- **`fun`** *(callable `f(x) -> float`)* — receives the current
  parameter vector and returns the constraint quantity as a **scalar**
  (Python `float` / `int` / 0-d ndarray).  Vector-valued returns are
  *not* supported (see the scalar-only contract below).
- **`lb`** *(float or None, default `None`)* — inclusive lower bound on
  `f(x)`.  `None` means $-\infty$.
- **`ub`** *(float or None, default `None`)* — inclusive upper bound on
  `f(x)`.  `None` means $+\infty$.  At least one of `lb` / `ub` must be
  supplied — `Constraint(fun, lb=None, ub=None)` raises `ValueError`
  (an unbounded constraint is a no-op).
- **`label`** *(str, default `''`)* — human-readable tag (e.g.
  `'BFL >= 5 mm'`) that appears in progress-callback messages.
- **`jac`** *(callable or None, default `None`)* — analytic Jacobian of
  `f` w.r.t. `x`, passed straight through to `NonlinearConstraint`.
  `None` falls back to scipy's finite-difference Jacobian.

`Constraint.to_scipy()` builds the
`scipy.optimize.NonlinearConstraint` (mapping `lb=None`/`ub=None` to
$\mp\infty$); you rarely call it yourself — `design_optimize` calls it
for every constraint in `constraints=`.

### The scalar-return contract

`fun` **must** return a scalar.  This is not cosmetic: the pymoo Pareto
wrapper coerces each constraint result with `float(...)`, which raises
`TypeError: only length-1 arrays can be converted to Python scalars` on
a `(K,)`-shaped ndarray.  If you have a genuinely vector-valued
condition, either reduce it to one scalar (e.g. `np.max(...)` over the
components) or split it into *K* separate `Constraint` objects, one per
component.

The shape check is **opt-in** via `.validate()`:

```python
Constraint.validate() -> None
```

It probes `fun(np.zeros(1))` and raises `TypeError` if the return is an
ndarray with shape $\neq$ `()`.  It is *not* run automatically: prior
to v4.16.2 the probe ran inside `__post_init__`, but for a BFL-style
`fun` that internally calls `system_abcd` / `apply_real_lens` it triggered
a *full ray-trace on every `Constraint(...)` construction* (once per
set-up, once per parallel-worker fork), with the exception swallowed
silently.  Now you opt in explicitly after construction.  If `fun`
raises on the synthetic `np.zeros(1)` probe (e.g. it requires a
specific parameter-vector shape), the check is skipped silently — it is
best-effort by design.

### Pickle-safety for parallel workers

**Why it matters.**  Two paths fan a `Constraint` out across processes:
`scipy.optimize.differential_evolution(..., workers>1)` and the
joblib-parallelised finite-difference gradient.  Both pickle the
callable to ship it to a worker, so a non-picklable `fun` fails at the
first parallel evaluation with `PicklingError`.

`Constraint.__post_init__` runs a direct `pickle.dumps(self.fun)` probe
and emits a `UserWarning` if it fails — catching not just lambdas but
also closures (`def inner(x): ...`) and
`functools.partial(lambda x: ..., ...)`, none of which a naive
`__name__ == '<lambda>'` check would catch.  The warning is friendly,
not fatal: **single-process SLSQP / trust-constr works fine with
non-picklable callables.**  For the parallel paths, define `fun` as a
module-level function (or `functools.partial` on a module-level
function), which pickles cleanly.

> **Migration note.**  Constructing any `Constraint` also emits a
> one-cycle `DeprecationWarning` recording that `__post_init__` no
> longer auto-probes `fun(np.zeros(1))` (since v4.16.2); the latch fires
> at most once per process so a loop building many constraints will not
> flood the channel.  Silence it via
> `warnings.filterwarnings('ignore', category=DeprecationWarning,
> module='lumenairy.optimize.core')`.

### Worked snippet

Require the back focal length to stay at least 5 mm while the optimizer
sharpens the spot — using a module-level function so the constraint
survives parallel workers:

```python
import numpy as np
import lumenairy as la
from lumenairy.optimize import Constraint

template = la.thorlabs_lens('AC254-100-C')
param = la.DesignParameterization(
    template,
    free_vars=[('surfaces', 0, 'radius'), ('surfaces', 2, 'radius')],
    bounds=[(50e-3, 80e-3), (-300e-3, -50e-3)])

def bfl_at_least_5mm(x):
    pres = param.build(x)
    _abcd, _efl, bfl, _ffl = la.system_abcd_prescription(
        pres, 587.56e-9)
    return float(bfl)            # scalar — honours the contract

c = Constraint(fun=bfl_at_least_5mm, lb=5e-3, ub=None,
               label='BFL >= 5 mm')

result = la.design_optimize(
    param, merit_terms=[la.SpotSizeMerit(max_rms_radius=5e-6, weight=1.0)],
    wavelength=587.56e-9, method='SLSQP',   # SLSQP honours the wall
    constraints=[c])

best = result.prescription                  # plug straight into apply_real_lens
```

`design_optimize` returns a `DesignResult` (see
[[Function Reference Optimization]]); the chosen prescription comes back
on its `result.prescription` field and feeds directly into
[`apply_real_lens`](Function-Reference-Lenses#apply_real_lens).

---

## Pareto fronts: when there is no single best design

**Physical picture.**  Suppose you want a *small* spot **and** an *exact*
focal length **and** *low* weight.  These usually fight: shrinking the
spot pushes the focal length off, trimming weight reintroduces
aberration.  There is no single winner — improving one objective
worsens another.

The conventional fix is to weight the goals into one merit
($\text{merit} = w_1 \cdot \text{spot} + w_2 \cdot |{\Delta}f| + \dots$)
and optimize that.  But the weights *secretly bias the answer*: you've
chosen the trade-off before you've seen what trade-offs are even on the
table.  **Pareto optimization** refuses to choose for you.  It returns
the whole **menu** of *non-dominated* designs, and you browse and pick.

**The math.**  Design $a$ **dominates** design $b$ when $a$ is at least
as good as $b$ in *every* objective and strictly better in *at least
one*:

$$
a \succ b \iff
\big(\forall j:\; F_j(a) \le F_j(b)\big)
\;\wedge\;
\big(\exists j:\; F_j(a) < F_j(b)\big),
$$

with every objective $F_j$ written as a *minimization* (negate gains).
The **Pareto front** is the set of designs that no other design
dominates — each is the best achievable for *some* trade-off weighting,
and moving between them necessarily sacrifices one objective to gain
another.  LumenAiry finds this set with **NSGA-II** (Non-dominated
Sorting Genetic Algorithm II) via the optional **pymoo** backend: a
*population* of candidate designs is evolved over a number of
*generations*, each generation sorted into non-domination ranks and bred
(simulated binary crossover + polynomial mutation) toward the front.

---

## `design_optimize_multi_objective`

```python
design_optimize_multi_objective(
    merits, x0, bounds, *,
    n_generations=100, pop_size=50, seed=None,
    constraints=None, progress=None, verbose=False,
) -> ParetoResult
```

Find the Pareto front of a multi-objective design problem by wrapping
pymoo's NSGA-II (in `lumenairy/optimize/multi_objective.py`).

**Parameters**

- **`merits`** *(sequence of callable)* — each `m(x) -> float` maps the
  parameter vector to a scalar to **minimise**.  Use the negation
  pattern (`lambda x: -gain(x)`) for maximisation objectives.  Must
  contain **at least 2** entries — a single objective should use
  [`design_optimize`](Function-Reference-Optimization#design_optimize)
  instead, and `len(merits) < 2` raises `ValueError`.
- **`x0`** *(array-like)* — starting vector.  NSGA-II samples a whole
  *population* rather than refining one point, so `x0` is used only to
  infer `n_params` and sanity-check against `bounds`.
- **`bounds`** *(sequence of `(lower, upper)`)* — one **finite** pair
  per parameter; `len(bounds)` must equal `len(x0)`.  NSGA-II *requires*
  finite bounds (it seeds the initial population and clips mutation
  steps with them).  A non-pair, non-finite, or `lb >= ub` interval
  raises `ValueError`.
- **`n_generations`** *(int, default 100)* — generation count.  Doubling
  it roughly doubles Pareto-front density on convex problems; non-convex
  problems may need 200–500.
- **`pop_size`** *(int, default 50)* — population size.  pymoo recommends
  `pop_size >= 4 * n_params` for a stable front; the default 50 covers
  ~12 free variables.
- **`seed`** *(int, optional)* — NSGA-II is stochastic; set `seed` for a
  deterministic, reproducible search.
- **`constraints`** *(sequence of `Constraint`, optional)* — each
  `Constraint` is translated into pymoo's $g(x) \le 0$ inequality form:
  a lower bound becomes $g_{\mathrm{lb}}(x) = \mathrm{lb} - f(x) \le 0$
  and an upper bound becomes $g_{\mathrm{ub}}(x) = f(x) - \mathrm{ub}
  \le 0$.  Solutions that violate any constraint are pushed to the back
  by pymoo's **feasibility-first** ranking (see below).
- **`progress`** *(callable, optional)* — `progress(stage, frac, msg)`
  invoked per generation with `stage='design_optimize_multi_objective'`
  and `frac = gen / n_generations`.  Matches the
  [`ProgressCallback`](Function-Reference#progress-reporting-lumenairyprogress)
  protocol.
- **`verbose`** *(bool, default False)* — forwarded to pymoo's
  `minimize(verbose=...)`.

**Robustness.**  Inside the wrapper, a merit (or constraint) call that
raises `TypeError` / `ValueError` / `RuntimeError` / `ZeroDivisionError`
/ `OverflowError` on a degenerate candidate is caught and the offending
entry is set to `1e18` — a large but finite value that NSGA-II's ranking
naturally dominates away, so one bad prescription cannot crash a
multi-hour run.

### `ParetoResult`

The return value is a `@dataclass`:

| Field | Type / shape | Meaning |
|---|---|---|
| `X` | `(n_solutions, n_params)` | parameter vectors of the Pareto-optimal designs |
| `F` | `(n_solutions, n_merits)` | merit values at each solution (row-aligned with `X`) |
| `n_evaluations` | `int` | total merit-function evaluations during the search |
| `n_generations` | `int` | generations actually run |
| `pymoo_result` | `Any` | raw pymoo `Result` for advanced inspection (population history, diagnostics); `None` if pymoo wasn't used |
| `constraint_violations` | `ndarray` or `None` | per-solution max constraint violation (`CV`); `None` when no constraints were supplied |

`X` and `F` are normalised to 2-D even when the front collapses to a
single solution (pymoo can return 1-D in that case).

**Feasibility-first ranking.**  When you pass `constraints=`,
`constraint_violations[i]` is the maximum constraint violation of
solution $i$.  Solutions with `CV > 0` violate at least one wall; pymoo's
default ranking sorts all feasible solutions ahead of all infeasible
ones, so the *front* of the returned set is feasible whenever feasible
designs exist.

### Plugging a chosen row back into a lens

`X[i]` is a raw parameter vector — feed it through the same
parameterization you optimized against to rebuild a prescription, then
hand that to `apply_real_lens`:

```python
import numpy as np
import lumenairy as la
from lumenairy.optimize.multi_objective import (
    design_optimize_multi_objective,
)

template = la.thorlabs_lens('AC254-100-C')
template['aperture_diameter'] = 10e-3
param = la.DesignParameterization(
    template,
    free_vars=[('surfaces', 0, 'radius'), ('surfaces', 1, 'radius')],
    bounds=[(50e-3, 80e-3), (-60e-3, -30e-3)])

def spot_size(x):        # minimise
    ...                  # evaluate RMS spot at this x
    return spot_rms

def focal_err(x):        # minimise
    ...
    return abs(efl - 100e-3)

res = design_optimize_multi_objective(
    merits=[spot_size, focal_err],
    x0=param.initial_values(), bounds=param.bounds,
    n_generations=80, pop_size=40, seed=42)

# Browse the menu, pick the knee, rebuild a real lens:
i = int(np.argmin(res.F[:, 0] + res.F[:, 1]))   # e.g. balance the two
pres = param.build(res.X[i])
E_out = la.apply_real_lens(E_in, prescription=pres,
                           wavelength=587.56e-9, dx=2e-6)
```

---

## Optional dependency: pymoo

**Intuition.**  The genetic-algorithm machinery (NSGA-II) lives in the
third-party **pymoo** package, which is *not* installed with the base
library — most LumenAiry users never touch Pareto optimization, so it
would be dead weight in the default install.

The module imports **unconditionally**, so

```python
from lumenairy.optimize.multi_objective import design_optimize_multi_objective
```

never fails on its own.  The actual pymoo import is **deferred** to the
first call: only when you *call* `design_optimize_multi_objective`
without pymoo present do you get a clear `ImportError` with the install
hint.  Probe the availability cheaply at runtime with the module-level
flag:

```python
PYMOO_AVAILABLE: bool      # = importlib.util.find_spec('pymoo') is not None
```

```python
import lumenairy as la
if not la.PYMOO_AVAILABLE:
    raise SystemExit("pip install lumenairy[multi_objective]")
```

Install with `pip install lumenairy[multi_objective]` (or directly
`pip install pymoo>=0.6`).

---

## `RawParameterization`

```python
RawParameterization(x0, bounds=None, scale_floor=None)
```

**Intuition.**  `DesignParameterization` maps a flat vector *onto a real
lens prescription* — each slot of `x` is a path like
`('surfaces', 0, 'radius')` into a surfaces/thicknesses dict, and
`build(x)` returns a prescription a ray-trace can chew on.  But what if
there *is* no lens?  When you're optimizing a **rigorous element** — an
RCWA stack, a thin-film coating, a metasurface — the design variables
are layer thicknesses, grating duty cycles, meta-atom radii; there's no
`radius` and no sensible ABCD focal length.  `RawParameterization` is
the prescription-free path: hand it just the starting vector and let
the merit read the raw parameters directly.

`build(x)` returns the minimal stub

```python
{'_raw_params': np.asarray(x, dtype=np.float64),
 'aperture_diameter': None}
```

— note the **absence of `'surfaces'`**.  The wave leg's
`pres.get('aperture_diameter')` falls back to the grid default, and the
merit reads its raw vector off `ctx.x` (the current parameter vector,
populated by `design_optimize` on `EvaluationContext`).

**Pairs with `needs_ray=False`.**  The geometric ray leg has no meaning
without a prescription, so a `RawParameterization` must be used with
merit terms that set `needs_ray=False` (the
[`MeritTerm`](Function-Reference-Optimization#the-merit-term-zoo) opt-out flag
that skips the system-ABCD / EFL / BFL / Seidel leg).  Pairing it with a
`needs_ray=True` merit raises a clear error in `design_optimize`.

**Fields**

- **`x0`** *(array-like of float)* — starting parameter vector; also
  defines `n_params` (`= x0.size`).  Ravelled to 1-D on construction.
- **`bounds`** *(list of `(lower, upper)` or None, default `None`)* —
  per-parameter bounds for bounded scipy solvers.  `len(bounds)` must
  equal `x0.size` or construction raises `ValueError`.
- **`scale_floor`** *(None | scalar | array, default `None`)* —
  per-parameter absolute finite-difference step floor used by the
  driver's FD-Hessian estimator.  `None` defaults to `1e-6` everywhere
  (a parameter near zero would otherwise collapse its FD step to
  sub-eps noise).  A scalar broadcasts; an array must have length
  `n_params`.

`initial_values()` returns a copy of `x0`; `n_params` is `int(x0.size)`.

```python
import numpy as np
import lumenairy as la

# 6 free layer thicknesses for a coating stack — no lens template.
param = la.RawParameterization(
    x0=np.full(6, 80e-9),
    bounds=[(20e-9, 300e-9)] * 6)

# Pair with a wave-only merit that reads ctx.x and sets needs_ray=False
# (e.g. an RCWA reflectance target).  See Function Reference Optimization.
```

---

## Custom wave-propagator registry

**Intuition.**  `design_optimize` runs a *wave leg* — it propagates a
field through the candidate design each evaluation so that wave-domain
merits (focal-spot Strehl, RMS wavefront) have something to read.  By
default that leg is `apply_real_lens` (registry name `'real_lens'`).
But the physics is not hard-wired: the registry lets you **teach the
optimizer new wave physics without forking the library**.  Register a
callable under a name, then select it by name — your THz solver, your
custom beamlet propagator, your RCWA forward model all drop in.

`WAVE_PROPAGATOR_REGISTRY` is the lookup table (a plain `dict` keyed by
name); `register_wave_propagator` adds an entry; `unregister_wave_propagator`
removes one.  They live in `lumenairy/optimize/driver.py` and are
re-exported top-level.

```python
WAVE_PROPAGATOR_REGISTRY: Dict[str, Callable]

register_wave_propagator(name: str, fn: Callable) -> None
unregister_wave_propagator(name: str) -> None
```

The registered callable must match the signature

```python
fn(E0, pres, *, wavelength, dx, N, wp_kwargs, opts) -> E_exit
```

where `wp_kwargs` is a mutable dict the function may `.pop` its own
options from, and `opts` carries `design_optimize`-internal flags
(`wave_traced`, `ray_subsample`, …).  It returns the post-element field
on the `(Ny, Nx, dx)` grid the wave-leg merits expect.

The default registry ships five propagators — `'real_lens'`, `'gbd'`,
`'hf'`, `'hfpi'`, `'asymptotic'` — wrapping `apply_real_lens` (or
`apply_real_lens_traced` when `opts['wave_traced']` is set), the Gaussian
beamlet propagator, Huygens–Fresnel, HFPI, and the modal-asymptotic
propagator respectively.

Select a propagator with `design_optimize(..., wave_propagator='<name>')`:

```python
import lumenairy as la

def my_thz_propagator(E0, pres, *, wavelength, dx, N, wp_kwargs, opts):
    # ... custom forward model returning the exit field ...
    return E_exit

la.register_wave_propagator('thz_np', my_thz_propagator)

result = la.design_optimize(
    param, merit_terms=[...], wavelength=300e-6,
    wave_propagator='thz_np',
    wave_propagator_kwargs={...})        # popped inside the callable
```

> ⚠️ **Routing is via `design_optimize(wave_propagator=...)`, NOT via
> any `EvaluationContext.method` field.**  `EvaluationContext` has no
> `method` attribute (see its definition in `context.py`); propagator
> selection happens *only* through the `wave_propagator=` argument that
> indexes `WAVE_PROPAGATOR_REGISTRY`.  An earlier wiki phrasing that
> implied an `EvaluationContext.method` switch was wrong and is
> corrected here.

> **Two different `wave_propagator` arguments — don't conflate them.**
> The optimizer's `design_optimize(wave_propagator=...)` takes a
> **registry name** (`'real_lens'`, `'gbd'`, …) and selects *which whole
> forward model* runs the wave leg.  The unrelated
> [`apply_real_lens(wave_propagator=...)`](Function-Reference-Lenses#apply_real_lens)
> argument takes a **between-surface propagation method** string
> (`'asm'`, `'rs'`, `'fresnel'`, `'sas'`) and chooses how the field is
> advanced through the glass *inside* one `apply_real_lens` call.  Same
> keyword name, different namespace.

### Convention reminders

The wave leg honours the library-wide conventions
([[Theory and Conventions]], `CONVENTIONS.md`): the
$\exp(-i\,\omega t)$ time convention with forward propagation
$\exp(+i\,k z)$, SI units throughout (metres, radians), and
$\mathrm{Im}(\varepsilon) > 0$ = loss (so a lossy coating layer carries a
positive imaginary permittivity, equivalently a positive imaginary
index $\kappa$).  A custom propagator that returns a field on a
*different* sign or unit convention will silently mismatch the
wave-domain merits — match the house convention.

---

## See also

- [[Function Reference Optimization]] — the parent reference:
  `design_optimize`, `DesignParameterization`,
  `MultiPrescriptionParameterization`, the full `MeritTerm` zoo,
  `EvaluationContext`, and `DesignResult`.
- [[Function Reference Prescriptions]] — `make_singlet`,
  `thorlabs_lens`, the `load_*` loaders, and the prescription-dict
  schema that `DesignParameterization.build(x)` produces.
- [[Function Reference Lenses]] — `apply_real_lens` and friends, the
  forward model the wave leg drives (and the namesake but unrelated
  `apply_real_lens(wave_propagator='asm'|...)` argument).
- [[Function Reference Raytrace]] — `system_abcd` and the geometric
  primitives behind BFL / EFL constraint callables.
- [[Function Reference RCWA]], [[Function Reference PMM]] — the
  rigorous-element solvers a `RawParameterization` / custom
  wave-propagator merit typically drives.
- [[Physics VIII Diffractive Optical Elements]] — the diffractive
  physics chapter; rigorous-element optimization replaces the scalar
  thin-element approximation when it breaks down.
- [[Theory and Conventions]] — sign, unit, and loss conventions every
  custom propagator must honour.
