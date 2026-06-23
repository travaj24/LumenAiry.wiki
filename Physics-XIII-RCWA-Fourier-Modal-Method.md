# Physics XIII: RCWA — How the Fourier Modal Method Solves a Grating

> **Audience.**  This chapter assumes you know what a plane wave is and
> have met a Fourier series, but it assumes *nothing* about numerical
> electromagnetics.  The goal is that by the end you can picture, step by
> step, how `rcwa_efficiency_1d` turns a drawing of a nanostructure into a
> table of diffraction efficiencies — and could sketch the math on a
> whiteboard.
>
> **Conventions.**  Time dependence $e^{-i\omega t}$, a wave going forward
> ($+z$) carries $e^{+ikz}$, SI units, and a lossy material has
> $\mathrm{Im}(\varepsilon) > 0$.  These match [[Theory-and-Conventions]]
> and the rest of the library, so you can swap `rcwa_*` for `pmm_*` on the
> same geometry and compare. The API is documented in
> [[Function-Reference-RCWA]]; this page is the *why*.

---

## 1. The question RCWA answers

Shine a plane wave on a structure that **repeats** in one direction — a
row of ridges, a stack of patterned films, a metal slit array — and the
light leaves in a small **fan of discrete beams**.  RCWA (Rigorous
Coupled-Wave Analysis, also called the **Fourier Modal Method**) answers,
*exactly within Maxwell's equations*:

- **Where** does each outgoing beam go (its angle)?
- **How much** power lands in each one (reflected and transmitted)?
- **How much** is swallowed as heat inside the structure?

"Rigorous" is the load-bearing word.  The scalar thin-element model on
[[Physics-VIII-Diffractive-Optical-Elements]] pretends a grating is an
infinitely thin phase stamp; it ignores reflection, finite depth, metal
loss, and polarization.  RCWA keeps all of it.  The price is that instead
of one FFT you solve a small eigenvalue problem per layer — which is what
the rest of this page unpacks.

---

## 2. Why the light comes out in a comb (Bloch–Floquet)

The single most important fact about a periodic structure is a symmetry
statement.  If the permittivity satisfies
$\varepsilon(x + \Lambda, z) = \varepsilon(x, z)$ for period $\Lambda$,
then **Bloch–Floquet's theorem** says the field can only be the incident
phase ramp times something *with the same period*:

$$
E(x, z) = e^{i k_{x0} x}\, u(x, z), \qquad u(x + \Lambda, z) = u(x, z),
$$

where $k_{x0} = k_0\, n_\mathrm{sup} \sin\theta_0$ is the incident
transverse wavenumber.  Fourier-expanding the periodic part $u$ turns
that into a **comb of plane waves**, one per integer order $m$:

$$
k_{x,m} = k_{x0} + m\,\frac{2\pi}{\Lambda}, \qquad m = 0, \pm 1, \pm 2, \dots
$$

That is the whole origin of diffraction orders.  Each $k_{x,m}$ that is
small enough to be a real propagating direction leaves at the angle set
by the **grating equation**,

$$
n_t \sin\theta_m = n_i \sin\theta_0 + m\,\frac{\lambda}{\Lambda},
$$

and the ones too large to propagate ($|k_{x,m}| > k_0 n$) are
**evanescent** — they cling to the surface and decay, but RCWA still
tracks them because they store energy and shape the near field.

**The intuition.**  Periodicity *quantizes* the exit directions the way a
guitar string's fixed ends quantize its allowed notes.  Pick how many
teeth of the comb to keep — `n_orders` per side, so $2\,n_\mathrm{orders}+1$
harmonics total — and you have chosen your numerical resolution. More
orders resolve sharper features of the structure; fewer is faster.

---

## 3. The big idea: trade *space* for *harmonics*

RCWA never stores the field on a spatial grid.  It stores the **vector of
Fourier-harmonic amplitudes** $\mathbf{s}(z) = [\dots, S_{-1}, S_0, S_{1},
\dots]^{\mathsf T}$ — the brightness and phase of each comb tooth — and
asks how that vector evolves as light marches down through the device in
$z$.

This is the same move as describing a square pulse by its Fourier series
instead of by its samples: a handful of coefficients captures a smooth
function beautifully (and, as §6 warns, captures a *jump* only with care).

The recipe has four moves, each a section below:

1. **Slice** the device into layers that don't change with depth (§4).
2. In each layer, **diagonalize** Maxwell into natural modes (§5–6).
3. **Stitch** the layers with a numerically safe scattering matrix (§7).
4. **Project** the result back onto outgoing plane waves to read off the
   efficiencies (§8).

---

## 4. Step 1 — Slice the device into uniform layers

Any device is approximated as a stack of layers, each **invariant along
$z$** within its own thickness: a uniform film, a binary grating (ridge /
groove), a patterned cell.  A sloped or curved profile is staircased into
thin layers (PMM on [[Physics-XIV-PMM-Polynomial-Modal-Method]] avoids
this staircase; that is its headline advantage).

Within one layer the permittivity depends only on $x$, so $\varepsilon(x)$
has a Fourier series.  RCWA stores it as a **convolution matrix** — a
Toeplitz matrix $\llbracket \varepsilon \rrbracket$ whose entry
$(m, p)$ is the Fourier coefficient $\hat{\varepsilon}_{m-p}$:

$$
\llbracket \varepsilon \rrbracket_{m,p} = \hat{\varepsilon}_{m-p},
\qquad
\hat{\varepsilon}_{k} = \frac{1}{\Lambda}\int_0^{\Lambda}
\varepsilon(x)\, e^{-i k (2\pi/\Lambda) x}\, dx.
$$

Multiplying by this matrix is exactly "multiply the field by
$\varepsilon(x)$" expressed in the comb basis (a product in real space is
a convolution of Fourier coefficients — hence the name).

---

## 5. Step 2 — Inside a layer, Maxwell becomes an eigenvalue problem

Here is the heart of the method, shown for the cleanest case (1-D grating,
TE / s-polarization, where the electric field $E_y$ points along the
grooves).  Start from the scalar Helmholtz equation inside the layer,

$$
\frac{\partial^2 E_y}{\partial x^2} + \frac{\partial^2 E_y}{\partial z^2}
+ k_0^2\, \varepsilon(x)\, E_y = 0,
$$

and substitute the Bloch comb
$E_y = \sum_m S_m(z)\, e^{i k_{x,m} x}$.  The $x$-derivative pulls down a
factor $-k_{x,m}^2$ on each harmonic, and $\varepsilon(x) E_y$ becomes the
convolution-matrix product.  Collecting the coefficient of each
$e^{i k_{x,m} x}$ leaves a set of **coupled ordinary differential
equations in $z$** — "coupled-wave" is the C and W in RCWA:

$$
\frac{d^2 \mathbf{s}}{dz^2}
= -\,k_0^2\,\big(\llbracket \varepsilon \rrbracket - \mathbf{K}_x^2\big)\,\mathbf{s},
\qquad
\mathbf{K}_x = \frac{1}{k_0}\,\mathrm{diag}(k_{x,0}, k_{x,1}, \dots).
$$

The harmonics are coupled **only** through the off-diagonal entries of
$\llbracket \varepsilon \rrbracket$ — i.e. only because the grating mixes
plane waves.  A uniform layer has a diagonal $\llbracket \varepsilon
\rrbracket$ and the equations decouple into ordinary plane waves, exactly
as they should.

Because the matrix on the right is constant in $z$, this is solved by
**diagonalizing it once**:

$$
\big(\llbracket \varepsilon \rrbracket - \mathbf{K}_x^2\big)\,\mathbf{w}_q
= \Big(\frac{k_{z,q}}{k_0}\Big)^2 \mathbf{w}_q .
$$

That eigenproblem is the entire physics of the layer:

- Each **eigenvector** $\mathbf{w}_q$ is a *layer mode* — a fixed pattern
  of harmonic amplitudes that propagates up and down the layer **without
  changing shape**, only acquiring phase. It is the periodic-medium analog
  of a single plane wave in free space.
- Each **eigenvalue** gives that mode's vertical wavenumber $k_{z,q}$.
  A real $k_{z,q}$ is a mode that travels; an imaginary one is a mode that
  decays — a trapped, evanescent resonance of the structure.

Inside the layer the full field is just a weighted sum of these modes,
each marching with its own $e^{\pm i k_{z,q} z}$:

$$
\mathbf{s}(z) = \sum_q \mathbf{w}_q \Big( c_q^{+}\, e^{+i k_{z,q} z}
+ c_q^{-}\, e^{-i k_{z,q} z}\Big).
$$

**The intuition.**  Free space has one obvious "natural wave" in a given
direction: a plane wave. A *periodic* medium has its own private set of
natural waves — the eigenmodes — which are blends of several plane waves
locked together by the grating. Diagonalizing the coupling matrix is how
you find them. In the library this is a dense non-Hermitian
`eig` (LAPACK `zgeev`); for the full 2-D / TM system the tangential field
is the pair $[\mathbf{S}_x;\mathbf{S}_y]$ and the matrix is $2N \times 2N$.

---

## 6. Step 2½ — The Fourier-factorization trap (Li's inverse rule)

For TE the recipe above converges quickly. For **TM** (magnetic field
along the grooves, electric field crossing the walls) the naive version
converges painfully slowly, and getting this right is the single subtlest
point in RCWA.

The reason is a clash of discontinuities. At a vertical wall the
**wall-normal** electric field $E_x$ jumps (it is the *displacement*
$D_x = \varepsilon E_x$ that stays continuous). You are therefore
Fourier-multiplying two functions, $\varepsilon$ and $E_x$, that jump at
the **same** $x$. Truncated Fourier series handle that product badly — the
Gibbs overshoot of one lands right on the discontinuity of the other.

Li's **inverse rule** (1996) is the fix: for the wall-normal component you
must not multiply by $\llbracket \varepsilon \rrbracket$; you multiply by
the **inverse of the convolution matrix of $1/\varepsilon$**,

$$
\llbracket\, 1/\varepsilon \,\rrbracket^{-1}
\quad\text{(wall-normal, fast)}
\qquad\text{vs.}\qquad
\llbracket \varepsilon \rrbracket
\quad\text{(wall-tangential, fine)} .
$$

These two matrices have the same infinite-order limit but *very* different
truncation behaviour, and using the right one for each field component
restores fast convergence. LumenAiry picks the correct rule automatically
(`formulation='auto'`); the wall-tangential $E_y$ keeps the Laurent rule,
the wall-normal $E_x$ gets the inverse rule, and for curved or
non-axis-aligned shapes it can switch to the normal-vector field
factorization. This is the deepest reason PMM exists: by snapping its mesh
onto the walls (next chapter) it sidesteps the factorization problem
entirely.

---

## 7. Step 3 — Connect the layers with a scattering matrix

Each layer now knows its own modes. To get the device response you impose
the two boundary conditions Maxwell demands at every interface: the
**tangential electric and magnetic fields are continuous**. Writing those
conditions for the up-going and down-going mode amplitudes on either side
of an interface gives a linear relation, and chaining all the interfaces
and layer phases composes the whole stack.

The naive way to chain them — a transfer matrix — multiplies the growing
$e^{+|k_z| z}$ of an evanescent mode by the decaying $e^{-|k_z| z}$ of its
partner, and in a thick or lossy layer those factors overflow to
$\pm\infty$ and the answer drowns in round-off. RCWA instead uses the
**scattering matrix (S-matrix)** combined with the **Redheffer star
product** $\star$:

$$
\mathbf{S}_\mathrm{total}
= \mathbf{S}_1 \star \mathbf{S}_2 \star \cdots \star \mathbf{S}_L .
$$

An S-matrix relates the waves *entering* a block to the waves *leaving*
it (reflection and transmission blocks), so every exponential that ever
appears is a **decay**, $e^{-|k_z| L}$ with $L > 0$ — never a growth. That
single reordering makes the cascade **unconditionally stable** for any
thickness. (LumenAiry adds a tiny self-healing nudge, `stabilize=`, for the
measure-zero case where a mode sits exactly at a Wood anomaly and the
denominator would otherwise vanish.)

**The intuition.**  A transfer matrix is "given the field at the bottom,
extrapolate to the top" — and extrapolating an exponentially growing thing
is numerically suicidal. The S-matrix is "given what goes *in* from both
ends, report what comes *out*" — and what comes out is always bounded.
Same physics, survivable arithmetic.

---

## 8. Step 4 — Read off the answer

The total S-matrix maps the incident wave (a single comb tooth, order
$0$, in the input medium) to the up-going amplitudes in the superstrate
(reflection) and the down-going amplitudes in the substrate
(transmission). Those are amplitudes of **honest plane waves** in uniform
media, so each carries a power set by its real vertical wavenumber:

$$
R_m = \frac{\mathrm{Re}(k_{z,m}^\mathrm{sup})}{k_{z,0}^\mathrm{inc}}\,|r_m|^2,
\qquad
T_m = \frac{\mathrm{Re}(k_{z,m}^\mathrm{sub})}{k_{z,0}^\mathrm{inc}}\,|t_m|^2 .
$$

The factor $\mathrm{Re}(k_{z,m})$ is the cosine-of-angle that projects the
plane wave's flux onto $z$; evanescent orders have $\mathrm{Re}(k_{z,m})=0$
and carry no far-field power, exactly as physics requires. What is left
over is absorption,

$$
A = 1 - \sum_m R_m - \sum_m T_m \;\ge\; 0,
$$

which is non-negative precisely because $\mathrm{Im}(\varepsilon) > 0$ is
loss in our convention. `RCWAResult` hands all of this back —
`efficiencies()`, `absorptance()`, the zeroth-order Jones matrix — and can
also reconstruct the field *inside* the stack (see
[[Internal-Field-Reconstruction]]).

---

## 9. What controls accuracy and cost

Everything traces back to one knob: **the order count $N = 2\,n_\mathrm{orders}+1$.**

- **Accuracy.** More orders = finer real-space resolution of the walls.
  Smooth, low-contrast structures converge in a handful of orders; sharp
  metal corners and TM polarization need many (the corner field is
  mathematically singular). `rcwa_convergence` solves at two order counts
  and compares; `rcwa_extrapolate` pushes a Richardson/Shanks limit.
- **Cost.** The per-layer eigensolve is a dense $O(N^3)$ operation, and it
  dominates. Doubling `n_orders` roughly octuples the runtime. This is why
  the order count is *the* accuracy-versus-speed dial, and why the analytic
  uniform-layer shortcut (no `eig` for a plain film) matters.
- **A warning.** Too few orders can fabricate a *plausible but wrong*
  answer — a deep reflection null that is really an under-resolved
  resonance. Always converge a result you intend to trust.

---

## 10. The whole method in one picture

```python
import lumenairy as la

# A high-contrast TM grating — exactly where the inverse rule earns its keep.
orders, R, T = la.rcwa_efficiency_1d(
    period=0.8e-6, n_ridge=2.4, n_groove=1.0,
    n_substrate=1.5, n_superstrate=1.0,
    depth=0.5e-6, duty_cycle=0.5, wavelength=1.31e-6,
    polarization='tm', n_orders=21)        # 21 -> 43 harmonics

# orders[k] is the integer m; R[k]/T[k] the power into reflected/transmitted
# order m. Sum(R)+Sum(T)+absorptance == 1.
print("zeroth-order transmission:", T[orders.tolist().index(0)])
```

Behind that one call: build $\llbracket\varepsilon\rrbracket$ for the
ridge/groove layer (§4); diagonalize $\llbracket\varepsilon\rrbracket -
\mathbf{K}_x^2$ to get the layer modes, using the inverse rule for TM
(§5–6); star-multiply the superstrate, grating, and substrate S-matrices
(§7); project onto the Rayleigh orders and weight by $\mathrm{Re}(k_z)$
(§8). That is RCWA, end to end.

---

## See also

- [[Function-Reference-RCWA]] — the full API: `rcwa_efficiency_1d/2d`,
  `rcwa_jones_*`, `RCWAStack` / `RCWAResult`, convergence helpers.
- [[Physics-XIV-PMM-Polynomial-Modal-Method]] — the companion method that
  replaces the Fourier comb with wall-snapped polynomials, killing the
  Gibbs / inverse-rule problem of §6 (at the cost of a denser grid).
- [[Internal-Field-Reconstruction]] — turning the layer modes back into the
  real $E$/$H$ field *inside* the device, and where the light is absorbed.
- [[Physics-VIII-Diffractive-Optical-Elements]] §6 — *when* the scalar
  thin-element model breaks down and you must escalate to a rigorous solver.
- [[Theory-and-Conventions]] — the $e^{-i\omega t}$ time convention,
  $\mathrm{Im}(\varepsilon) > 0$ loss sign, and forward-$e^{+ikz}$ rule
  every equation here obeys.
