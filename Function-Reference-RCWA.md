# Function Reference — RCWA (Rigorous Coupled-Wave Analysis / Fourier Modal Method)

> Verified against LumenAiry **v5.14.3**.
> Sidebar section: *Rigorous Gratings (RCWA / PMM)*.
> Source: `lumenairy/elements/rcwa/` (`oned.py`, `twod.py`, `_core.py`,
> `stack.py`).  Every public name on this page is re-exported at the top
> level, so `lumenairy.rcwa_efficiency_1d` and
> `lumenairy.elements.rcwa.rcwa_efficiency_1d` are the same object.

The `lumenairy.elements.rcwa` module is the library's **native, rigorous
electromagnetic grating solver**.  Where the thin-element model (see
[[Physics-VIII-Diffractive-Optical-Elements]]) treats a grating as an
infinitely thin phase screen, RCWA solves Maxwell's equations exactly for
a periodic structure of finite depth — capturing reflection, in-grating
propagation, metal loss, and full polarization coupling.

> **Want to understand *how* the solve works?**  [[Physics-XIII-RCWA-Fourier-Modal-Method]]
> is a from-scratch, intuition-first walkthrough of the algorithm —
> Bloch-Floquet harmonics, the per-layer eigenproblem, Li's inverse rule,
> and the S-matrix cascade — with the math shown. Read it before (or
> alongside) this API reference.

> **CORRECTION (read first).**  Several older wiki pages and docstrings
> say *"real RCWA is not implemented — use S4 / inkstone / grcwa."*  As
> of **v5.14.3 that text is STALE.**  A genuinely rigorous solver
> (real eigenmodes inside the grating + S-matrix interface matching)
> ships natively and is documented here.  External solvers
> (`grcwa`, `S4`, `inkstone`, `EMpy`) are now optional *cross-check
> oracles*, not the path.  The stale claims live on
> [[Diffractive-Optical-Elements]], [[Function-Reference]],
> [[Function-Reference-Analysis]], [[Validation-and-Accuracy]] and
> [[Glossary]]; treat [[Physics-VIII-Diffractive-Optical-Elements]] §6
> and this page as the source of truth.

---

## 1. What RCWA is, and why escalate to it

**The water-wave picture.**  Imagine a long swell rolling over a seabed
that is corrugated with a regular ripple of spacing $\Lambda$.  The
single incoming crest does not pass straight through — it splits into a
fan of outgoing crests, each leaving at a *fixed* angle set by the
ripple spacing.  Those fixed-angle beams are the **diffraction orders**.
Some energy is transmitted forward, some bounces *back*, and (if the
seabed is lossy) some is absorbed.  RCWA is the bookkeeping that tells
you, exactly, how much energy ends up in each order on each side.

The scalar thin-element approximation (TEA) can place the orders — the
grating equation $\sin\theta_m = \sin\theta_0 + m\lambda/\Lambda$ is
purely geometric — but it is **blind** to three things that decide *how
bright* each order is:

- **Reflection.**  A thin phase screen transmits everything; a real
  high-index ridge reflects a sizeable fraction.
- **Finite depth.**  Light spends real time propagating *inside* a deep
  grating, where internal modes interfere.
- **Polarization & metal loss.**  A wave with its field along the
  grooves sees the walls very differently from one across them; a metal
  grating absorbs.  A scalar phase carries no polarization.

**When to reach for RCWA** (any one is a red flag for the TEA — see
[[Physics-VIII-Diffractive-Optical-Elements]] §6):

| Regime | Threshold |
|---|---|
| Near- or sub-wavelength period | $\Lambda \lesssim 3\lambda$ |
| Deep grating | ridge depth $> \lambda$ |
| High index contrast / metals / semiconductors | $\Delta n > 1$ |
| Steep or polarization-sensitive | angle $> 30^\circ$, or any polariser |

In these regimes the TEA can be off by tens of percent and the order
*distribution* can flip qualitatively.  For the still-higher-accuracy
spectral-element engine with no Fourier-truncation floor (and the only
rigorous **slanted**-wall solver), see the sibling
[[Function-Reference-PMM]].

---

## 2. How it works under the hood

RCWA (a.k.a. the Fourier Modal Method) is three physical steps.  Here is
each in plain language, then the math.

**Step 1 — Fourier harmonics (write the field as a comb of plane
waves).**  Because the structure repeats with period $\Lambda$, any
field in it is a sum of plane waves whose transverse wavenumbers are
locked to a discrete comb,

$$k_{x,m} = k_{x0} + m \frac{2\pi}{\Lambda},\qquad m = -M,\dots,+M,$$

with $k\_{x0} = k_0 n\_\text{sup}\sin\theta_0$.  We keep a finite window
of $2M+1$ harmonics; `n_orders` $= M$ is the **master accuracy knob**.
More harmonics resolve the walls more finely in real space.

**Step 2 — eigenmodes in the layer (find the structure's natural
modes).**  Inside a patterned layer the harmonics couple through the
permittivity's Fourier (Toeplitz) matrix $[\varepsilon]$.
Diagonalising the resulting $\Omega^2$ coupling operator yields the
layer's natural modes and their propagation constants $\lambda_q$ — a
dense, non-Hermitian eigenproblem of size $\sim 2N$ ($N = 2M+1$ in 1-D).

**Step 3 — interface matching with the S-matrix (stitch layers without
blowing up).**  Modes are matched across each interface and cascaded
through the stack using the **Redheffer star product** of scattering
matrices.  Unlike a transfer-matrix cascade, the S-matrix keeps every
exponential in the *decaying* direction, so a thick or strongly
evanescent layer never overflows.  The propagator uses
$\exp(-\lambda_q k_0 L)$ with $\mathrm{Re}(\lambda_q)\ge 0$ (forward
branch), which is why deep gratings are numerically stable.

The internal-field reconstruction (`internal_field`, §6) references the
forward amplitude to each layer's **top** and the backward amplitude to
its **bottom**, so both exponents stay $\le 0$.

---

## 3. The Fourier-factorization problem (Laurent vs Li / inverse rule)

This single choice is the most important convergence lever in RCWA.

At a vertical dielectric wall, the field component
*normal* to the wall ($E_x$ for a wall running along $y$) jumps
discontinuously, while the displacement $D_x = \varepsilon E_x$ stays
continuous.  If you Fourier-multiply $\varepsilon\cdot E_x$ naively —
the **Laurent / direct rule**, $[\varepsilon] E$ — you are
multiplying two functions that are *both* discontinuous at the same
point, and the truncated series converges painfully slowly (Gibbs
ringing right where the physics lives).  This bites hardest for **TM
polarization and metals**, where $E_x$ is large at the wall.

**Li's inverse rule** fixes it by factorizing the *continuous* product:
form $[1/\varepsilon]$ and invert it,
$\big([1/\varepsilon]\big)^{-1}$, so the discontinuity is handled
analytically.  Same physics, but the series now converges fast.  For
**TE** (E along the grooves, tangential everywhere) the wall-normal
operator never enters, so Laurent and Li are *identical* and Laurent is
chosen for speed.

### `formulation` choices

| Value | 1-D (`rcwa_efficiency_1d`) | 2-D (`rcwa_efficiency_2d`) | Meaning |
|---|---|---|---|
| `'auto'` | default | (alias of `'li'`) | Li for TM / metals, Laurent for TE / dielectrics |
| `'laurent'` | yes | **default** | Direct rule everywhere; fast for low-contrast dielectric |
| `'li'` | yes | yes (`'fff'` is an alias) | Inverse rule on the wall-normal component (Li 1996/1997) |
| `'fff_nv'` | — | yes | Normal-vector FFF (Schuster 2007), arbitrary wall orientation |

In 1-D, `formulation` is one of `'auto'`, `'laurent'`, `'li'`; `'auto'`
picks `'li'` for TM or when any index is metallic.  An explicit
`'laurent'` + TM is *permitted* but converges slowly — and for **metals
may not converge at any reachable order count**; treat it as a
factorization-study mode only.

In 2-D, `'li'`/`'fff'` is the **Li-1997 sequential rule** for
axis-aligned crossed gratings: each in-plane $E$-component takes the
inverse rule along its own (wall-normal) axis and the direct rule along
the other, and the $E_z$ elimination uses the **direct-rule**
$[\varepsilon]$ because $E_z$ is tangential to every vertical
wall.

> **v5.14.1 z-rule fix (audit F1).**  Pre-v5.14.1, the 2-D `'li'` path
> applied the *inverse* rule to the $E_z$ elimination — the wrong Li
> factorization for a z-invariant layer.  It overestimated metal-stripe
> absorptance by up to $+0.35$ (silent on lossy cells, where the energy
> guard cannot fire) and was *less* accurate than `'laurent'` on
> dielectrics.  **Any 2-D `'li'`/`'fff'`/`'auto'` result on a lossy cell
> computed before v5.14.1 should be re-run.**  The analytic-shape solver
> (`rcwa_efficiency_2d_shapes`) had the identical bug and the identical
> fix.

`'fff_nv'` assembles the in-plane permittivity as a full
$2\times2$ tensor from the local wall-normal field $N(x,y)$, applying
the inverse rule along the (spatially varying) normal — the Li-1996
factorization generalised to *curved* walls.

> **`fff_nv` curved-wall caveat.**  The diagonal normal/tangential
> projection (the dominant convergence win) is validated for
> **axis-aligned / separable** features and genuinely beats `'li'` /
> `'laurent'` on a metal stripe.  The off-diagonal cross term
> $C\_{xy} = -\Delta [N_x N_y]$ (nonzero only on **curved**
> boundaries — disks, ellipses) is **NOT validated**: on a lossy metal
> disk it mis-splits the absorptance by $\sim 50$% (a lossless-trap
> failure — $R+T+A$ still closes but the per-channel split is wrong).  A
> non-separable geometry therefore **raises** `ValueError`; use `'li'`
> or `'laurent'` for curved walls (both rigorous there).  An expert who
> needs only $R$ may pass `allow_nonseparable_nv=True` to downgrade the
> raise to a warning.  `'fff_nv'` is NumPy / CuPy only and skips the
> `symmetry` fast path.

### ASR — Granet adaptive spatial resolution (a low-order accelerator)

The 1-D solvers also offer `asr_eta` (Granet 1999): a matched
coordinate stretch $f(u) = 1 - \eta\_\mathrm{asr}\cos(\cdots)$ that
clusters the Fourier harmonics at the grating walls.

- **When it helps:** slowly-convergent cases — lossy-metal / high-
  contrast TM, deep gratings — reaching a target accuracy at far fewer
  orders (e.g. ~10× lower TM error at `n_orders=12` on a gold grating;
  ASR at 12 orders can beat the uniform method at 24).  Validated sweet
  spot `asr_eta` $\in [0.5, 0.8]$.
- **When it does NOT help:** ASR has an accuracy **floor** ($\sim 10^{-4}$
  for TM) and its error is *non-monotonic* in `n_orders`.  For easy /
  well-converged geometries the uniform method is already below that
  floor.  It is a **low-to-moderate-order** method (the bridge becomes
  ill-conditioned as `n_orders` grows; a conditioning warning fires at
  high order).
- `asr_eta = 0.0` (default) is **bit-identical** to a call without the
  argument.  Combined with `formulation='li'` this is the
  matched-coordinate FFF.  **Normal incidence only** (raises for
  `angle != 0`); NumPy / CuPy only (raises on the JAX path).
  `asr_samples` (default 16384) sets the $u$-grid sample count, used
  only when `asr_eta > 0`.

---

## 4. 1-D gratings: scalar efficiencies and anisotropic Jones

### `rcwa_efficiency_1d`

```python
rcwa_efficiency_1d(period, n_ridge, n_groove, n_substrate, n_superstrate,
                   depth, duty_cycle, wavelength, *, angle=0.0, theta=None,
                   polarization='te', n_orders=11, formulation='auto',
                   stabilize=False, asr_eta=0.0, asr_samples=16384,
                   use_gpu=False)
```

Rigorous per-order reflection and transmission efficiencies of a 1-D
**binary** grating: a layer of ridge (fraction `duty_cycle`) and groove,
between a `n_superstrate` incidence half-space and an `n_substrate`
transmission half-space.

**Parameters**

- **`period`** *(float)* — grating period [m].
- **`n_ridge`, `n_groove`** *(complex)* — refractive **indices**
  ($n = n + i\kappa$, $\kappa > 0$ for loss) of the patterned regions.
- **`n_substrate`, `n_superstrate`** *(complex)* — transmission (below)
  and incidence (above) half-space indices.
- **`depth`** *(float)* — layer thickness [m].
- **`duty_cycle`** *(float)* — ridge fraction in $[0, 1]$.
- **`wavelength`** *(float)* — vacuum wavelength [m].
- **`angle`** *(float)* — polar incidence angle from the normal [rad],
  in the plane of periodicity (planar mounting).  `theta` is accepted
  as a cross-suite alias and **wins** when both are given.
- **`polarization`** *(str)* — `'te'` (= `'s'`, E along grooves / $y$)
  or `'tm'` (= `'p'`).  Case-insensitive; aliases per
  [[Theory-and-Conventions]].
- **`n_orders`** *(int, default 11)* — retained orders per side; total
  harmonics $2 n\_\mathrm{orders}+1$.
- **`formulation`** *(str, default `'auto'`)* — see §3.
- **`stabilize`** *(bool, default False)* — see §7.

**Returns** — `(orders, R_eff, T_eff)`: `orders` is the ascending
$(2 n\_\mathrm{orders}+1,)$ integer index array; `R_eff`, `T_eff` are
the per-order reflected / transmitted efficiencies (evanescent orders
are 0).

> ⚠️ **Convention trap: this scalar entry point takes the refractive
> INDEX $n$, but the Jones family below takes the PERMITTIVITY
> $\varepsilon = n^2$.**  A wrong-convention value is *silently
> accepted* (e.g. `n=2.1` read as `eps=2.1`).  Pass $n$ here and $n^2$
> to the Jones functions.

```python
import lumenairy as la

# TM, high-contrast (the regime the scalar TEA cannot handle)
orders, R, T = la.rcwa_efficiency_1d(
    period=0.8e-6, n_ridge=2.4, n_groove=1.0,
    n_substrate=1.5, n_superstrate=1.0,
    depth=0.5e-6, duty_cycle=0.5, wavelength=1.31e-6,
    polarization='tm', n_orders=21, formulation='auto')
```

The single routine is **backend-dispatched**: it returns NumPy arrays by
default, CuPy arrays with `use_gpu=True` (or a CuPy input), and
differentiable JAX arrays when any index / geometry argument is a JAX
array (see §8).

### `rcwa_efficiency_vs_wavelength`

```python
rcwa_efficiency_vs_wavelength(period, n_ridge, n_groove, n_substrate,
                              n_superstrate, depth, duty_cycle, wavelengths,
                              *, order=1, angle=0.0, theta=None,
                              polarization='te', n_orders=11,
                              formulation='auto', quantity='transmitted',
                              stabilize=False)
```

The spectral companion: efficiency of a **single** `order` (default
$+1$) across a wavelength sweep, mirroring
`grating_efficiency_vs_wavelength` but with the full vector solver.
`quantity` is `'transmitted'` (default) or `'reflected'`.  Scalar indices
are assumed dispersionless across the sweep; for dispersive media call
`rcwa_efficiency_1d` per wavelength with wavelength-specific indices.
Returns an `eff` array matching `wavelengths` (0 where the order is
evanescent, `NaN` for any wavelength that hits a numerical instability —
flagged in a summary warning).  JAX inputs raise (use `jax.vmap` over
`rcwa_efficiency_1d` for a differentiable sweep).

### The anisotropic Jones family

A birefringent or liquid-crystal grating does not
merely diffract — it **rotates and retards** the polarization, because
its permittivity is a *tensor* whose in-plane block couples the TE and TM
channels.  The right output is therefore not a pair of scalar
efficiencies but a $2\times2$ **Jones matrix**, the reflection
operator in the lab $(x,y)$ basis.

#### `rcwa_jones_1d`

```python
rcwa_jones_1d(period, eps_ridge, eps_groove, n_substrate, n_superstrate,
              depth, duty_cycle, wavelength, *, angle=0.0, theta=None,
              n_orders=11, use_gpu=False)
```

Binary grating whose ridge and groove are full $3\times3$
**permittivity tensors** (pass `scalar * np.eye(3)` for an isotropic
region; build LC tensors with `uniaxial_tensor`).  In-plane tensors keep
the fast path; out-of-plane (full $3\times3$) tensors route through the
v5.11.0 general solver.

**Returns** — `(orders, R_eff, T_eff, jones_reflection)`: `R_eff`,
`T_eff` are $(2, 2 n\_\mathrm{orders}+1)$ (row 0 = response to incident
$E_x$, row 1 to incident $E_y$); `jones_reflection` is the $(2,2)$
zeroth-order Jones reflection (columns = responses to incident
$E_x$ / $E_y$, rows = $[E_x; E_y]$ reflected) in the public
$e^{-i\omega t}$ convention.

> ⚠️ **`eps_ridge`/`eps_groove` are PERMITTIVITY $\varepsilon = n^2$**
> (public convention $\mathrm{Im}(\varepsilon) > 0$ for loss), not index.

#### `rcwa_jones_1d_segments`

```python
rcwa_jones_1d_segments(period, segments, n_substrate, n_superstrate,
                       depth, wavelength, *, angle=0.0, theta=None,
                       n_orders=11, use_gpu=False)
```

The arbitrary-profile generalisation: one layer partitioned into
consecutive `segments` along $x$ — covering multi-level staircases
(blazed-grating approximations), arbitrary multi-region cells, and mixed
isotropic / LC regions.  `segments` is a list of
`(width_fraction, eps)`; the `width_fraction` values (each in $(0, 1]$)
must sum to 1 within $10^{-6}$, and each `eps` is a complex scalar
(taken as `scalar * I(3)`), an in-plane $(3,3)$ tensor, or a full
out-of-plane $(3,3)$ tensor.  Same return contract as `rcwa_jones_1d`.

#### Segment builders

```python
grating_segments(widths, materials)
binary_grating_segments(duty_cycle, eps_ridge, eps_groove)
interdigitated_grating_segments(tooth_widths, gap_width,
                                tooth_materials, gap_material)
```

- **`grating_segments`** — build a `segments` list from per-region
  relative `widths` (any positive units; normalized so the period sums
  to 1) and matching per-region `materials` (scalar or $(3,3)$ tensor).
- **`binary_grating_segments`** — the two-region ridge/groove case
  (`duty_cycle` in $(0,1)$ ), i.e. the `rcwa_jones_1d` geometry expressed
  for the segment solver.
- **`interdigitated_grating_segments`** — the
  *tooth | gap | tooth | gap | …* device pattern: each tooth (its own
  width + material) separated by a `gap_width` gap of `gap_material`.

#### `uniaxial_tensor`

```python
uniaxial_tensor(n_o, n_e, theta, *, phi=0.0)
```

The rotated uniaxial $(3,3)$ permittivity tensor (a liquid-crystal /
birefringent layer).  The director starts along $+z$ with
$\varepsilon\_\text{diag} = \mathrm{diag}(n_o^2, n_o^2, n_e^2)$, is tilted
by polar angle `theta` from $+z$ toward $+x$, then rotated azimuthally by
`phi` about $+z$, so the returned tensor is

$$\varepsilon = R \varepsilon_\text{diag} R^{\mathsf T}, \qquad R = R_z(\phi) R_y(\theta).$$

Setting `theta` $= \pi/2$ puts the director in the $x$ – $y$ plane (the
in-plane-rotating LC), giving a full in-plane block with
$\varepsilon\_{zz} = n_o^2$.  `n_o`, `n_e` are the ordinary /
extraordinary indices ($n + i\kappa$ for loss).

#### Reflective-Jones device helpers

A grating's $(2,2)$ Jones reflection can be turned into a tunable
polarization device.

```python
reflective_outcoupling(jones_reflection, *, qwp_angle=None)
```

Cross-port (out-coupled) power fraction of the reflective-Jones device
**PBS → QWP\@45 → grating → QWP\@45 → PBS**.  The in-coupling PBS launches
$x$-polarized light, a quarter-wave plate (fast axis at `qwp_angle`,
default $45^\circ$) converts it, the grating reflects it ($J$), the wave
passes back through the QWP, and the out-coupling PBS routes the
orthogonal ($y$) component to the side port.  Returns
$|[Q J Q]\_{yx}|^2$.  For a lossless grating whose retardance $\Gamma$ is
aligned to TE/TM this equals $\cos^2(\Gamma/2)$, so tuning the grating's
retardance (e.g. via an LC fill) modulates the side-port power.
Backend-agnostic: a NumPy/CuPy Jones returns a Python float; a JAX Jones
returns a traced scalar so `jax.grad` flows through.

```python
jones_retardance_diattenuation(jones_reflection)
```

Polar decomposition $J = U H$ (unitary retarder $U$, Hermitian
diattenuator $H$) via the SVD.  Returns
`(retardance, diattenuation, fast_axis_rad)`: the retardance is the
retarder-eigenpolarization phase difference (rad, in $(-\pi, \pi]$) —
for a TE/TM-aligned grating, $\arg(r\_\text{TM}) - \arg(r\_\text{TE})$;
the diattenuation is $(T\_{\max} - T\_{\min})/(T\_{\max} + T\_{\min})$ of the
intensity eigentransmittances (0 = none, 1 = ideal polariser); and
`fast_axis_rad` is the orientation of the maximum-transmittance input
eigenpolarization.

```python
import lumenairy as la
import numpy as np

# In-plane-rotating LC director at 30 deg (theta = pi/2 -> in-plane)
eps_ridge = la.uniaxial_tensor(n_o=1.5, n_e=1.7, theta=np.pi/2,
                               phi=np.deg2rad(30))
eps_groove = 1.0 ** 2 * np.eye(3)

orders, R, T, J = la.rcwa_jones_1d(
    period=0.5e-6, eps_ridge=eps_ridge, eps_groove=eps_groove,
    n_substrate=1.5, n_superstrate=1.0,
    depth=1.0e-6, duty_cycle=0.5, wavelength=1.31e-6, n_orders=15)

side = la.reflective_outcoupling(J)                 # tunable side-port power
gamma, diatt, axis = la.jones_retardance_diattenuation(J)
```

#### Dispersive Jones spectral sweeps

```python
rcwa_jones_vs_wavelength(period, eps_ridge, eps_groove, n_substrate,
                         n_superstrate, depth, duty_cycle, wavelengths,
                         *, angle=0.0, theta=None, n_orders=11)

rcwa_jones_vs_wavelength_segments(period, segments, n_substrate,
                                  n_superstrate, depth, wavelengths,
                                  *, angle=0.0, theta=None, n_orders=11)
```

The Jones companions to `rcwa_efficiency_vs_wavelength`, but
**dispersion-aware**: each of `eps_ridge`/`eps_groove`/`n_substrate`/
`n_superstrate` (or each segment's `eps`) may be a fixed value *or* a
callable `wl -> value` — so pass $n(\lambda)$ / $\varepsilon(\lambda)$
closures (e.g. from the bundled `refractiveindex` database).  Each
returns `(wavelengths, jones, R_total, T_total)`: `jones` is
$(N\_\text{wl}, 2, 2)$ zeroth-order reflection, and `R_total`/`T_total`
are $(N\_\text{wl}, 2)$ order-summed efficiencies per incident
polarization (column 0 = incident $E_x$, 1 = $E_y$).  Scalar
wavelength → scalar (un-batched) output.

---

## 5. 2-D crossed gratings and analytic shapes

A 2-D array of pillars or holes diffracts the
incoming beam into a *2-D lattice* of orders $(m, n)$ — a grid of spots
rather than a fan.  Tilt the incidence off-axis (conical mounting,
`theta`, `phi`) and the whole grid tilts with it.

### `rcwa_efficiency_2d`

```python
rcwa_efficiency_2d(period_x, period_y, eps_cell, n_substrate, n_superstrate,
                   depth, wavelength, *, theta=0.0, phi=0.0,
                   polarization='te', n_orders_x=5, n_orders_y=5,
                   formulation='laurent', truncation='rectangular',
                   stabilize=False, symmetry=False, use_gpu=False,
                   allow_nonseparable_nv=False)
```

A single patterned layer of permittivity `eps_cell` — a $(S_x, S_y)$
array sampled over one unit cell (public $\mathrm{Im}(\varepsilon) > 0$;
$S_x$ / $S_y$ must comfortably exceed $4 n\_{\mathrm{orders},x,y}$ to
avoid Fourier aliasing).

**Key parameters**

- **`period_x`, `period_y`** *(float)* — lattice periods [m].
- **`theta`, `phi`** *(float)* — polar angle from $+z$ and azimuth from
  $+x$ [rad] of the incident plane wave (conical mounting).
- **`n_orders_x`, `n_orders_y`** *(int, default 5)* — retained orders
  per side per axis ($5 \to 11\times11 = 121$ harmonics).
- **`formulation`** — `'laurent'` (default), `'li'`/`'fff'`, or
  `'fff_nv'` (see §3).
- **`truncation`** *(str, default `'rectangular'`)* — `'rectangular'`
  keeps the full $(2M_x+1)(2M_y+1)$ box; **`'circular'`** (Lalanne 1997)
  keeps only the orders inside the inscribed reciprocal circle — the
  same target accuracy at fewer harmonics (and less $O(N^3)$ eig work),
  since the corner orders are wasted.  The returned `orders` length $N$
  shrinks accordingly.
- **`symmetry`** *(bool, default False)* — even-parity speedup.  When
  the cell is centro-symmetric **and** incidence is normal
  (`theta == 0`), the whole single-layer solve runs in the even-parity
  subspace ($2N \to \sim N$): a ~2–4× end-to-end speedup that grows with
  `n_orders`.  Gated on the exact precondition; otherwise it
  transparently falls back to the full solve (result always correct).
  Efficiencies match the `symmetry=False` path to $\sim10^{-12}$ but not
  bit-for-bit.  NumPy / CuPy only.

**Returns** — an `Efficiency2D` (a `tuple` subclass): unpacks exactly as
`(orders, R_eff, T_eff)` where `orders` is $(N, 2)$ index pairs $(m, n)$
and `R_eff`/`T_eff` are $(N,)$ per-order efficiencies, but also carries a
`.dof` attribute (the modal eigenproblem dimension $2N$ — the cross-suite
accuracy-vs-cost metric).

```python
import lumenairy as la
import numpy as np

# A square lattice of high-index pillars in air, sampled on a cell.
S = 64
eps_cell = np.ones((S, S), dtype=complex)
xx, yy = np.meshgrid(np.arange(S), np.arange(S))
pillar = (xx - S/2) ** 2 + (yy - S/2) ** 2 < (S/4) ** 2
eps_cell[pillar] = 3.5 ** 2

orders, R, T = la.rcwa_efficiency_2d(
    period_x=0.7e-6, period_y=0.7e-6, eps_cell=eps_cell,
    n_substrate=1.5, n_superstrate=1.0, depth=0.4e-6, wavelength=1.31e-6,
    theta=0.0, n_orders_x=7, n_orders_y=7,
    truncation='circular', symmetry=True)
```

### `rcwa_efficiency_2d_shapes`

```python
rcwa_efficiency_2d_shapes(period_x, period_y, eps_background, shapes,
                          n_substrate, n_superstrate, depth, wavelength,
                          *, theta=0.0, phi=0.0, polarization='te',
                          n_orders_x=5, n_orders_y=5,
                          truncation='rectangular', use_gpu=False)
```

The same physics, but the patterned layer is described **analytically** —
a background permittivity `eps_background` overlaid with `shapes`, using
exact closed-form Fourier form factors instead of a pixel grid.  No pixel
aliasing, so the permittivity spectrum is exact and convergence is clean.
`shapes` is a list of dicts, painted in order over the background:

```python
{'shape': 'rectangle', 'eps': 3.5**2, 'size': (wx, wy), 'center': (cx, cy)}
{'shape': 'disk',      'eps': 3.5**2, 'radius': r,       'center': (cx, cy)}
{'shape': 'ellipse',   'eps': 3.5**2, 'semi_axes': (ax, ay), 'center': (cx, cy)}
```

(all geometry in metres).  The in-plane operator uses the analytic
$[\varepsilon]$; the $E_z$ elimination uses the direct rule
$\big([\varepsilon]\big)^{-1}$ (the v5.14.1 z-rule fix, §3).
Returns the same `Efficiency2D` as `rcwa_efficiency_2d`.  NumPy / CuPy
only (the Bessel form factors are host `scipy.special`); no JAX path.

### `rcwa_jones_2d`

```python
rcwa_jones_2d(period_x, period_y, eps_tensor_cell, n_substrate,
              n_superstrate, depth, wavelength, *, theta=0.0, phi=0.0,
              n_orders_x=5, n_orders_y=5, use_gpu=False, symmetry=False)
```

The 2-D anisotropic case: `eps_tensor_cell` is an $(S_x, S_y, 3, 3)$
per-pixel permittivity tensor field.  Returns
`(orders, R_eff, T_eff, jones_reflection)` with `R_eff`/`T_eff` of shape
$(2, N)$ (row 0 = incident $E_x$, row 1 = $E_y$) and the $(2,2)$
zeroth-order Jones reflection.  Uses the direct (Laurent) tensor
factorization, exactly energy-conserving for a lossless tensor and best
for smooth / dielectric anisotropic media (LC cells).  **Out-of-plane**
tensors ($\varepsilon\_{xz}, \varepsilon\_{yz}, \dots \ne 0$ — tilted
uniaxials, magneto-optic media) are supported since v5.14.1 (requires
$|\varepsilon\_{zz}| > 0$ everywhere; NumPy / CuPy only for the off-plane
mode).

### `prepare_rcwa_2d` / `PreparedRCWA2D` (assemble once, sweep many)

```python
prepare_rcwa_2d(period_x, period_y, eps_cell, n_substrate, n_superstrate,
                depth, *, theta=0.0, phi=0.0, polarization='te',
                n_orders_x=5, n_orders_y=5, formulation='laurent',
                truncation='rectangular', symmetry=False, use_gpu=False,
                allow_nonseparable_nv=False) -> PreparedRCWA2D
```

For a **non-dispersive** wavelength sweep at a **fixed** $(\theta, \phi)$,
the permittivity factorization, harmonic order set, and incident
plane-wave vector are all independent of $k_0$.  `prepare_rcwa_2d`
assembles that wavelength-invariant part *once*; the returned
`PreparedRCWA2D.solve(wavelength)` then runs only the per-wavelength eig
and S-matrix cascade, matching `rcwa_efficiency_2d` at that wavelength to
$\sim10^{-13}$.  NumPy / CuPy only (for a differentiable sweep use
`jax.vmap` over `rcwa_efficiency_2d`).  The convenience wrapper

```python
rcwa_efficiency_2d_vs_wavelength(period_x, period_y, eps_cell, n_substrate,
                                 n_superstrate, depth, wavelengths, *,
                                 theta=0.0, phi=0.0, polarization='te',
                                 n_orders_x=5, n_orders_y=5,
                                 formulation='laurent',
                                 truncation='rectangular', symmetry=False,
                                 use_gpu=False, allow_nonseparable_nv=False)
```

does the prepare-and-loop for you, returning
`(orders, R, T)` with `R`, `T` of shape $(N\_\text{wl}, N)$ (a row of
`NaN` for any wavelength that hits an instability).  For a **dispersive**
material the factorization is not reusable — call `rcwa_efficiency_2d`
per wavelength with the wavelength-specific indices.

---

## 6. Multi-layer metasurface stacks (`RCWAStack` / `RCWAResult`)

Real metasurfaces are *stacks* — a patterned layer on
a spacer on a mirror on a substrate — and the inter-layer interference is
usually the whole point of the device.  `RCWAStack` is a fluent builder
for those stacks; `RCWAResult` is the rich result object it returns.

### `RCWAStack` — the builder

```python
RCWAStack(period, *, period_y=None, n_superstrate=1.0, n_substrate=1.0,
          n_orders=11, n_orders_y=None, use_gpu=False)
```

Omitting both `period_y` and `n_orders_y` makes a **1-D** (mono-periodic)
stack; supplying either makes a **2-D** crossed stack.  The builder
methods return `self`, so they chain.

**Layer builders**

```python
add_layer(thickness, *, eps=None, eps_cell=None, eps_tensor_cell=None,
          shapes=None, eps_background=None, formulation='laurent')
```

Append a layer — provide **exactly one** of:
`eps` (scalar uniform spacer); `eps_cell` $(S_x, S_y)$ (isotropic
patterned, FFT-sampled); `eps_tensor_cell` $(S_x, S_y, 3, 3)$
(anisotropic); or `shapes` + `eps_background` (analytic shape form
factors).  Permittivities are public ($\mathrm{Im}(\varepsilon) > 0$).
Each may be a **callable** `wl -> value` for a dispersive material (then
the stack must be solved with `solve_vs_wavelength`).  `formulation`
`'li'`/`'fff'` (Li-1997 sequential rule) applies to an isotropic
`eps_cell` layer only.

```python
add_graded_layer(thickness, profile, *, n_slices=8, rule='midpoint')
```

A continuously-graded $\varepsilon(z)$ layer (carrier-accumulation / ENZ
layers, thermo-optic gradients, tapered etches), auto-sliced into
`n_slices` thin layers.  `profile(zeta)` returns the permittivity at
fractional depth `zeta` $\in [0, 1]$ (0 = top); a scalar return makes a
uniform slice, a $(S_x, S_y)$ array an isotropic cell, a
$(S_x, S_y, 3, 3)$ array a tensor cell.  `rule` is `'midpoint'` (default)
or `'trapezoid'`.

```python
add_tapered_grating(thickness, *, eps_ridge, eps_groove, duty_bottom,
                    duty_top=None, n_slices=12, n_x=256, shear=0.0)
add_tapered_ridges(thickness, *, ridges, eps_groove, n_slices=12,
                   n_x=256, n_y=None)
add_tapered_pillars(thickness, *, pillars, eps_host, n_slices=8,
                    n_x=None, n_y=None)
```

Fabrication-realism builders.  `add_tapered_grating` is a 1-D grating
with **slanted (trapezoidal)** sidewalls — the ridge duty varies linearly
from `duty_top` to `duty_bottom`; `duty_top == duty_bottom` is the usual
vertical grating.  `shear` makes **sheared (parallelogram)** walls: the
ridge centre shifts laterally by `shear` periods top-to-bottom, so a
30° slanted-wall binary grating is
`shear = depth*tan(0.524)/period` with `duty_top=duty_bottom`
(staircase accuracy $\sim10^{-3}$ at 16–32 slices).  `add_tapered_ridges`
is the multi-ridge generalisation (`ridges` = list of
`(center, w_top, w_bottom, eps)` in metres, each tapering about its own
fixed centre); `add_tapered_pillars` is the 2-D pillar version.

> **For genuinely slanted walls without a staircase**, the polynomial
> modal method's `pmm_efficiency_1d_slanted` is the rigorous solver —
> RCWA approximates a slant as a z-staircase.  See
> [[Function-Reference-PMM]].

**Source & solve**

```python
set_source(wavelength, *, theta=None, phi=0.0, angle=None)
solve(*, retain_internal=False, stabilize=False, symmetry=False) -> RCWAResult
solve_vs_wavelength(wavelengths, *, stabilize=False)
```

`set_source` sets the incident plane wave (vacuum `wavelength` [m], polar
`theta` and azimuth `phi` [rad]; `angle` is the cross-suite alias for
`theta`, and `theta` wins when both are given).  The stack always returns
the full zeroth-order Jones response (the reaction to both incident $E_x$
and $E_y$), so no incident polarization is selected here.

`solve` returns an `RCWAResult`.  `retain_internal=True` additionally
keeps the per-layer modes and cumulative partial S-matrices needed to
reconstruct the in-structure field (`internal_field`, `layer_absorption`)
— at the cost of an extra $O(n\_\text{layers})$ star sweep and the
per-layer $2N\times2N$ matrices (NumPy / CuPy only).  `symmetry=True`
attempts the even-parity fast path at normal incidence when every layer
is centro-symmetric about one common centre (~4.5× on a 4-layer stack);
any failed precondition falls back bit-identically.

`solve_vs_wavelength` sweeps, materialising any dispersive
(`wl -> value`) layer per wavelength.  Returns
`(orders, R, T, jones)` with `R`, `T` of shape $(N\_\text{wl}, 2, N)$ (TE
row 0, TM row 1) and `jones` of shape $(N\_\text{wl}, 2, 2)$.

```python
import lumenairy as la

stack = la.RCWAStack(period=1.0e-6, n_superstrate=1.0,
                     n_substrate=1.5, n_orders=11)
stack.add_layer(0.1e-6, eps=2.1 ** 2)            # uniform spacer
stack.add_layer(0.2e-6, eps_cell=cell)           # patterned layer
res = stack.set_source(0.633e-6, theta=0.2).solve(retain_internal=True)

orders, R, T = res.efficiencies()
A = res.absorptance()                            # (2,), >= 0 for passive media
```

### `RCWAResult` — the result object

| Accessor | Returns |
|---|---|
| `efficiencies()` | `(orders, R, T)` — `R`, `T` are $(2, N)$ (row 0 = incident $E_x$, 1 = $E_y$); `orders` is $(N, 2)$ (2-D) or $(N,)$ (1-D) |
| `absorptance()` | $(2,)$ — $1 - \sum R - \sum T$ per incident polarization ($\ge 0$ for passive media) |
| `jones_reflection()` / `jones_transmission()` | $(2,2)$ complex zeroth-order Jones matrices |
| `apply_reflection(jones_field)` | apply the zeroth-order (specular) Jones reflection to a `JonesField` |
| `to_jones_field(nx, ny, dx, ...)` | a `JonesField` from one diffraction order |
| `to_multiorder_field(nx, ny, dx, ...)` | full diffracted field as a superposition of propagating orders |
| `per_order_amplitudes(port)` | per-order complex tangential amplitudes + transverse $k$-vectors |
| `internal_field(z, ...)` | the E/H near field *inside* the structure |
| `layer_absorption(...)` | absorbed fraction broken down per layer |

**Bridging into the polarization pipeline.**  `to_jones_field` builds a
`JonesField` (see [[Function-Reference-Polarization]]) from a single
order: `order=None` (default) is the uniform specular field, a non-zero
order is a tilted carrier $\exp(i(k\_{x,m}x + k\_{y,m}y))$ ready for
`propagate_tilted`.  `normalize='power'` (default) scales the carrier so
$|E_x|^2+|E_y|^2$ equals the order's diffraction *efficiency* (the
energy-correct field), versus `'field'` which deposits the raw
tangential boundary amplitude.

```python
to_jones_field(nx, ny, dx, *, incident=(1.0, 0.0), port='reflection',
               order=None, normalize='power', dy=None)
to_multiorder_field(nx, ny, dx, *, incident=(1.0, 0.0), port='reflection',
                    orders=None, normalize='power', filter='none', dy=None)
```

For a strongly diffracting cell (deflector / grating coupler / metalens)
most power is in non-zero orders, so use `to_multiorder_field`, which sums

$$E(x,y) = \sum_m A_m \exp\big(i(k_{x,m}x + k_{y,m}y)\big)$$

over the propagating orders (default: all with $\mathrm{Re}(k_z) > 0$).
`filter='lanczos'`
multiplies each order by the Lanczos sigma factor
$\mathrm{sinc}(m/(M_x{+}1)) \mathrm{sinc}(n/(M_y{+}1))$ to suppress the
Gibbs ringing of a truncated reconstruction (a visualisation aid, not
energy-exact).

> **Caveat on raw amplitudes.**  `per_order_amplitudes` returns the raw
> *tangential* field amplitudes, so $|E\_{x,m}|^2 + |E\_{y,m}|^2$ is **not**
> the order's efficiency — recovering it needs the Poynting flux weight
> $\mathrm{Re}(k\_{z,m}/k\_{z,\text{inc}})$, the longitudinal component
> $|a\_{z,m}|^2$ with $a_z = -(k_x E_x + k_y E_y)/k_z$, and the incident
> $|E|^2$.  `to_multiorder_field(normalize='power')` applies all three
> for you.

**Near-field reconstruction.**

```python
internal_field(z, *, component='all', nx=64, ny=None, dx=None, dy=None,
               layer=None, incident=(1.0, 0.0), filter='none')
layer_absorption(*, nx=64, ny=None, nz_per_layer=8)
```

`internal_field` reconstructs the real-space E and/or H field **inside**
the structure (requires `solve(retain_internal=True)`).  `z` is the depth
[m] from the **top** of the stack (or, with `layer=i`, local depth inside
layer $i$).  Returns a dict
`{'Ex','Ey','Ez','Hx','Hy','Hz'}` (per `component` — `'E'`, `'H'`, or
`'all'`), each an $(n_z, n_y, n_x)$ complex array (the $n_y$ axis drops
for a 1-D stack), plus the `'z'`, `'x'`, `'y'` axes, in the public
$e^{-i\omega t}$ convention.  `layer_absorption` attributes the total
absorptance to each layer (integrating the local loss density
$\mathrm{Im}(\varepsilon)|E|^2$ for scalar layers, the full quadratic
form $\mathrm{Im}(E^\ast\cdot\varepsilon\cdot E)$ for tensor layers),
returning a $(2, n\_\text{layers})$ array whose rows sum to
`absorptance()`.  (Raises for analytic-shape layers.)

---

## 7. Trusting the result: convergence, stability, accuracy

Too few harmonics can fabricate a *plausible but
wrong* answer — most dangerously a fake deep reflection null at a sharp,
high-Q resonance.  The order count is the master accuracy knob; these
tools verify you turned it high enough.

### `rcwa_convergence` (the solve-twice check)

```python
rcwa_convergence(solver, *, order_params=('n_orders',), bump=4, atol=1e-3,
                 warn=True, **kwargs)
```

Solves at the requested harmonic count **and** a higher one (each name in
`order_params` bumped by `bump`), compares the per-order efficiencies, and
warns if the largest change exceeds `atol`.  `solver` is an RCWA
efficiency entry point (`rcwa_efficiency_1d`, `rcwa_efficiency_2d`,
`rcwa_jones_1d`, …) **or** a configured `RCWAStack`.  For a callable,
pass the geometry through `**kwargs` and set `order_params` to its
harmonic-count argument names (`('n_orders',)` for 1-D,
`('n_orders_x', 'n_orders_y')` for 2-D).  Returns
`(result, report)` where `result` is the *higher*-resolution solve (the
more trustworthy of the two) and `report` is a dict with `converged`,
`delta` (max per-order change), `delta_sum_R`/`delta_sum_T`, and the two
truncations.

```python
import lumenairy as la

(orders, R, T), report = la.rcwa_convergence(
    la.rcwa_efficiency_1d, order_params=('n_orders',), bump=8,
    period=0.8e-6, n_ridge=2.4, n_groove=1.0, n_substrate=1.5,
    n_superstrate=1.0, depth=0.5e-6, duty_cycle=0.5, wavelength=1.31e-6,
    polarization='tm', n_orders=21)
assert report['converged'], report
```

### `rcwa_extrapolate` (the Richardson / Shanks limit)

```python
rcwa_extrapolate(values, *, n_orders=None, method='richardson')
```

Extrapolate a slowly-converging quantity toward its
$n\_\mathrm{orders}\to\infty$ limit from $\ge 3$ finite-`n_orders`
samples.  `'richardson'` (default) assumes the **algebraic** tail
$s(N) = L + C N^{-p}$ typical of Fourier-truncated RCWA (sharp
permittivity steps give $p \sim 1$); it solves $p$ from the last three
samples and returns the intercept $L$ — requires `n_orders` (the counts
the samples were taken at).  `'shanks'` applies the iterated Shanks
(epsilon) transform, exact for a **geometric** tail $s_k = L + A r^k$
(the exponential convergence of a spectral / PMM solver); index-based, so
`n_orders` is optional.

> Extrapolation assumes a **monotonically** converging sequence.  A
> metallic cell with sharp corners under rectangular truncation can wiggle
> and make either estimator overshoot — treat the result as an *estimate*
> and cross-check against a direct higher $N$ solve.

### `stabilize=` (self-healing for measure-zero blow-ups)

The large-period / high-contrast instability is a near-singular
layer↔region mode-match at a *measure-zero, erratic* set of `n_orders`:
clean truncations sit immediately next to bad ones (`n_orders` itself can
blow up while `n_orders + 1` conserves energy to $10^{-6}$), and going
*higher* is not monotonically safer.  With `stabilize=False` (default,
bit-for-bit backward compatible) the energy guard **raises immediately**.
With `stabilize=True` the solver searches nearby truncations
(`n_orders + {0, 1, 2, 3, 4, 6, 8}` in 1-D; nearest-first in both
directions in 2-D / the stack) and returns the first energy-conserving
solve (so the retained order count may differ from the request); it
raises only if none conserve.  The `RCWAStack.solve(stabilize=True)`
variant instead guards against **isolated-resonance** single-order spikes
in resonant metal multilayers: it re-solves over a short window at or
below the requested count and returns the per-order *consensus* solve,
warning (and returning the requested `n_orders`) if no flat plateau
forms.  NumPy / CuPy only.

### The energy-conservation guard and the loss sign

A passive structure cannot reflect + transmit more than what enters, so
$\sum R + \sum T \gg 1$ per incident polarization signals a numerical
blow-up; the internal `_check_energy` guard raises an `_EnergyError`
(a `ValueError` subclass) rather than silently returning a non-physical
result.  A *provably lossless* solve that violates the exact closure
$\sum R + \sum T = 1$ beyond $\sim 10^{-6}$ but below the 5% tripwire
emits an `_EnergyWarning` (the audited *silent window* where the
per-order answers are wrong even though no hard error fires) — the
`stabilize` ladders treat that as a failed attempt.

**The public loss convention is $\mathrm{Im}(\varepsilon) > 0$ = loss**
(equivalently $n = n + i\kappa$, $\kappa > 0$), under the
$e^{-i\omega t}$ time convention (see [[Theory-and-Conventions]]).
Internally the eigenmode / S-matrix core runs in the engineering
$e^{+i\omega t}$ gauge (where a passive absorber has
$\mathrm{Im}(\varepsilon) < 0$), so every public permittivity is
**conjugated** on the way in and the field conjugated back on the way
out.  This loss-sign bridge is what guarantees **`absorptance()` is
non-negative** for passive media: a passive structure gives
$\sum R + \sum T \le 1$, so $A = 1 - \sum R - \sum T \ge 0$.

---

## 8. Backends and performance

The cost is dominated by an $O(N^3)$ dense
non-Hermitian eigensolve **per layer**, where $N$ grows with the order
count ($N = 2M+1$ in 1-D, $\sim(2M_x+1)(2M_y+1)$ in 2-D).  So `n_orders`
is the master knob for *both* accuracy and runtime — doubling it makes
the solve roughly $8\times$ heavier per layer.

**NumPy (default).**  Every entry point returns NumPy arrays by default.

**CuPy GPU (`use_gpu=True`).**  Runs the dense eig and the S-matrix BLAS3
on the device.  Input/output array type follows the input (host → host,
device → device).  CuPy-only-with-no-JAX paths: the analytic-shape solver,
ASR, the 2-D `'fff_nv'` normal-vector formulation, and the even-parity
`symmetry` fast path.

**JAX (automatic, differentiable).**  When **any** geometry/index argument
of `rcwa_efficiency_1d`, `rcwa_efficiency_2d`, `rcwa_jones_1d`,
`rcwa_jones_1d_segments`, or `rcwa_jones_2d` is a JAX array, the routine
auto-dispatches to a differentiable JAX backend — the path used for
gradient-based metasurface inverse design (`jax.grad` /
`jax.value_and_grad`).  The non-Hermitian-eig custom VJP provides
validated **first-order** gradients (matched to complex finite
differences); second derivatives (`jax.hessian`) are **not** validated.
JAX is unavailable for the analytic-shape solver, ASR, `'fff_nv'`, the
sweep wrappers, and the off-plane (full $3\times3$) tensor mode (whose
forward-mode flux selection is a host `argsort`).  The deprecated
`rcwa_efficiency_1d_jax` (deprecated since v5.5.1, slated for removal in
v6.0.0) is now a thin wrapper that
promotes its inputs to `jax.numpy` and forwards to `rcwa_efficiency_1d` —
call `rcwa_efficiency_1d` with `jax.numpy` arguments directly instead.

```python
import jax, jax.numpy as jnp
import lumenairy as la

def loss(depth):
    orders, R, T = la.rcwa_efficiency_1d(
        period=0.8e-6, n_ridge=jnp.asarray(2.4 + 0j),
        n_groove=jnp.asarray(1.0 + 0j), n_substrate=jnp.asarray(1.5 + 0j),
        n_superstrate=jnp.asarray(1.0 + 0j), depth=depth,
        duty_cycle=0.5, wavelength=jnp.asarray(1.31e-6),
        polarization='te', n_orders=15)
    return -T[orders == 1][0]                 # maximise +1-order transmission

g = jax.grad(loss)(jnp.asarray(0.5e-6))       # differentiable w.r.t. depth
```

### BLAS-thread tuning

```python
set_blas_threads(n)                  # cap the BLAS pool on this thread
rcwa_blas_threads(n)                 # context manager (scoped cap)
```

On a thread-oversubscribed many-core box the dense (largely serial)
`zgeev` eigensolver and the S-matrix BLAS3 **contend** for cores.  Capping
the BLAS pool (the measured optimum is $\sim 2$) gives a modest ~2–3×
speedup at moderate truncation, with **no change to the numbers**.
`set_blas_threads(None)` restores the default; `rcwa_blas_threads(n)` caps
it within a `with` block and restores the prior setting on exit.  Both are
thread-local (concurrent solves with different caps don't interfere) and
have no effect on the JAX path (XLA manages its own threads).

```python
import lumenairy as la

with la.rcwa_blas_threads(2):
    orders, R, T = la.rcwa_efficiency_1d(
        period=0.8e-6, n_ridge=0.18 + 3.4j, n_groove=1.0,   # a metal (Au)
        n_substrate=1.5, n_superstrate=1.0, depth=0.1e-6,
        duty_cycle=0.5, wavelength=1.31e-6, polarization='tm',
        n_orders=64, formulation='li')
```

---

## See also

- [[Physics-VIII-Diffractive-Optical-Elements]] — the diffractive-optics
  theory chapter; §6 derives *when* the scalar TEA breaks down and you
  must escalate to RCWA / PMM.
- [[Function-Reference-PMM]] — the native **Polynomial Modal Method**: no
  Gibbs / staircase floor, and the only rigorous **slanted**-wall solver
  (`pmm_efficiency_1d_slanted`); `pmm_efficiency_*`, `pmm_jones_*`,
  `PMMStack`, and the `grating_convergence_class` diagnostic.
- [[Function-Reference-Grating-Geometry]] — freeform sag and the segment
  geometry builders that feed `shapes` / `eps_cell`.
- [[Function-Reference-Polarization]] — `JonesField`,
  `apply_jones_matrix`, `propagate_tilted` — the pipeline that
  `RCWAResult.to_jones_field` / `to_multiorder_field` feed into.
- [[Physics-IX-Polarization-and-Vector]] — the Jones / Stokes formalism
  behind `rcwa_jones_*` and `uniaxial_tensor`.
- [[Function-Reference-Backend]] — `array_namespace`, `to_backend`, and
  the NumPy / CuPy / JAX dispatch the RCWA solvers ride on.
- [[Theory-and-Conventions]] — the $e^{-i\omega t}$ time convention,
  SI units, $\mathrm{Im}(\varepsilon) > 0$ = loss, and the
  `te`/`tm` ↔ `s`/`p` polarization aliases.
- `la.thin_grating_efficiency_1d` (the *scalar* thin-grating formula,
  formerly `rcwa_1d`) — the fast approximation RCWA replaces when the §1
  red flags apply.
