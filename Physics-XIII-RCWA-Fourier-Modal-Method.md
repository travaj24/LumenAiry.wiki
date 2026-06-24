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
loss, and polarization.  RCWA keeps all of it — it solves the full vector
Maxwell equations in the periodic structure, approximating *nothing* except
the number of Fourier terms it keeps.  The price is that instead of one FFT
you solve a small eigenvalue problem per layer, which is what the rest of
this page unpacks. The method is built from four ideas, and it is worth
naming them up front because everything below is one of these four:
periodicity makes the light a *comb* (§2), a comb is best tracked by its
*harmonic amplitudes* (§3), each layer has *natural modes* you find by
diagonalizing one matrix (§5), and layers are *chained* by a scattering
matrix that never overflows (§7).

---

## 2. Why the light comes out in a comb (Bloch–Floquet)

The single most important fact about a periodic structure is a symmetry
statement.  Suppose the permittivity is periodic with period $\Lambda$,

$$
\varepsilon(x + \Lambda, z) = \varepsilon(x, z).
$$

Then **Bloch–Floquet's theorem** says the field cannot be arbitrary: it must
be the incident phase ramp times something *with the same period as the
structure*,

$$
E(x, z) = e^{i k_{x0} x} u(x, z), \qquad u(x + \Lambda, z) = u(x, z),
$$

where $k\_{x0} = k_0 n\_\mathrm{sup} \sin\theta_0$ is the incident
transverse wavenumber.  This is the same principle that gives a crystal its
electron bands — a wave in a periodic medium inherits the medium's
periodicity, up to an overall phase slope set by how the wave came in.
Fourier-expanding the periodic part $u$ then turns the field into a **comb
of plane waves**, one tooth per integer order $m$:

$$
k_{x,m} = k_{x0} + m \frac{2\pi}{\Lambda}, \qquad m = 0, \pm 1, \pm 2, \dots
$$

That comb *is* the origin of diffraction orders. Each tooth is a plane wave
whose sideways wavenumber is the incident one plus an integer number of
"kicks" of size $2\pi/\Lambda$ — the grating can only ever change a wave's
transverse momentum in these fixed quanta. Each $k\_{x,m}$ small enough to be
a real propagating direction leaves at the angle set by the **grating
equation**,

$$
n_t \sin\theta_m = n_i \sin\theta_0 + m \frac{\lambda}{\Lambda},
$$

and the ones too large to propagate ($|k\_{x,m}| > k_0 n$) are
**evanescent** — they cling to the surface and decay exponentially away from
it. RCWA tracks them anyway, and it must: although they carry no power to the
far field, they store energy near the structure and shape how the
propagating orders exchange power, so dropping them would corrupt the very
answers you *can* measure.

Periodicity *quantizes* the exit directions the way a guitar string's fixed
ends quantize its allowed notes. Pick how many teeth of the comb to keep —
`n_orders` per side, so $2 n\_\mathrm{orders}+1$ harmonics total — and you
have chosen your numerical resolution. More orders resolve sharper features
of the structure; fewer is faster. That one integer is the master knob the
whole method turns on (§9).

---

## 3. The big idea: trade *space* for *harmonics*

RCWA never stores the field on a spatial grid.  It stores the **vector of
Fourier-harmonic amplitudes**,

$$
\mathbf{s}(z) = [\dots, S_{-1}, S_0, S_{1}, \dots]^{\mathsf T},
$$

the brightness and phase of each comb tooth, and asks one question: how does
that vector evolve as light marches down through the device in $z$?

This is the same move as describing a square pulse by its Fourier series
instead of by its samples — a handful of coefficients captures a smooth
function beautifully (and, as §6 warns, captures a *jump* only with care).
The advantage is that periodicity has already told us the field is *exactly*
this comb, so storing the comb is not an approximation in $x$ at all; the
only approximation is truncating the list to finitely many teeth.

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
this staircase; that is its headline advantage). The reason for slicing is
that the hard part — finding a layer's modes — is only easy when the
cross-section does not change with depth, so each mode keeps its shape as it
marches.

Within one layer the permittivity depends only on $x$, so $\varepsilon(x)$
has a Fourier series. RCWA stores it as a **convolution matrix** — a Toeplitz
matrix $[\varepsilon]$ whose entry $(m, p)$ is the Fourier coefficient
$\hat{\varepsilon}\_{m-p}$:

$$
[ \varepsilon ]_{m,p} = \hat{\varepsilon}_{m-p},
\qquad
\hat{\varepsilon}_{k} = \frac{1}{\Lambda}\int_0^{\Lambda}
\varepsilon(x) e^{-i k (2\pi/\Lambda) x} dx.
$$

Why a matrix, and why this one? Because *multiplying* two functions in real
space becomes *convolving* their Fourier coefficients — and a convolution,
written in the comb basis, is exactly a multiply by a Toeplitz matrix. So
"multiply the field by $\varepsilon(x)$" — an operation RCWA needs
constantly, since $\varepsilon$ appears in Maxwell's equations — turns into
"hit the amplitude vector with $[\varepsilon]$." The off-diagonal entries of
that matrix are precisely the bookkeeping of *how the grating scatters one
comb tooth into another*; a uniform layer has only a diagonal $[\varepsilon]$
and scatters nothing between orders. In the library the coefficients
$\hat{\varepsilon}\_k$ are obtained by FFT of a finely sampled period (fine
enough that the sampling itself is not the bottleneck), so the matrix is
quick to build even for an intricate profile.

---

## 5. Step 2 — Inside a layer, Maxwell becomes an eigenvalue problem

Here is the heart of the method, shown for the cleanest case (1-D grating,
TE / s-polarization, where the electric field $E_y$ points along the
grooves).  Start from the scalar Helmholtz equation inside the layer,

$$
\frac{\partial^2 E_y}{\partial x^2} + \frac{\partial^2 E_y}{\partial z^2} +
k_0^2 \varepsilon(x) E_y = 0,
$$

and substitute the Bloch comb $E_y = \sum_m S_m(z) e^{i k\_{x,m} x}$.  The
$x$-derivative pulls down a factor $-k\_{x,m}^2$ on each harmonic, and the
product $\varepsilon(x) E_y$ becomes the convolution-matrix product of §4.
Collecting the coefficient of each $e^{i k\_{x,m} x}$ leaves a set of
**coupled ordinary differential equations in $z$** — "coupled-wave" is the C
and W in RCWA:

$$
\frac{d^2 \mathbf{s}}{dz^2}
= - k_0^2 \big([ \varepsilon ] - \mathbf{K}_x^2\big) \mathbf{s},
\qquad
\mathbf{K}_x = \frac{1}{k_0} \mathrm{diag}(k_{x,0}, k_{x,1}, \dots).
$$

The harmonics are coupled **only** through the off-diagonal entries of
$[\varepsilon]$ — i.e. only because the grating mixes plane waves. A uniform
layer has a diagonal $[\varepsilon]$ and the equations decouple into ordinary
plane waves, exactly as they should.

Because the matrix on the right is constant in $z$, the whole layer is solved
by **diagonalizing it once**. Diagonalizing means finding the special
amplitude patterns that this matrix only *scales* (does not reshape); for
each such pattern the coupled equations collapse to a single one-dimensional
wave equation in $z$, which is trivial to march:

$$
\big([ \varepsilon ] - \mathbf{K}_x^2\big) \mathbf{w}_q
= \Big(\frac{k_{z,q}}{k_0}\Big)^2 \mathbf{w}_q .
$$

That eigenproblem is the entire physics of the layer:

- Each **eigenvector** $\mathbf{w}\_q$ is a *layer mode* — a fixed pattern
  of harmonic amplitudes that propagates up and down the layer **without
  changing shape**, only acquiring phase. It is the periodic-medium analog
  of a single plane wave in free space.
- Each **eigenvalue** gives that mode's vertical wavenumber $k\_{z,q}$.
  A real $k\_{z,q}$ is a mode that travels; an imaginary one is a mode that
  decays — a trapped, evanescent resonance of the structure.

Inside the layer the full field is just a weighted sum of these modes, each
marching with its own $e^{\pm i k\_{z,q} z}$:

$$
\mathbf{s}(z) = \sum_q \mathbf{w}_q \Big( c_q^{+} e^{+i k_{z,q} z} +
c_q^{-} e^{-i k_{z,q} z}\Big).
$$

The picture to hold onto: free space has one obvious "natural wave" in a
given direction, a plane wave. A *periodic* medium has its own private set of
natural waves — the eigenmodes — which are blends of several plane waves
locked together by the grating, travelling as a unit. Diagonalizing the
coupling matrix is simply how you find that private set. In the library this
is a dense, non-Hermitian eigensolve (LAPACK `zgeev`); for the full 2-D or TM
system the tangential field is a *pair* of components and the matrix doubles
to $2N \times 2N$, assembled as a product $\mathbf{P}\mathbf{Q}$ of two
physical blocks (one carrying $\varepsilon$, one carrying the wavenumbers)
whose structure is what the next section is really about. A genuinely uniform
film is detected and short-circuited — its modes are plane waves known in
closed form, so RCWA skips the eigensolve entirely for plain layers.

---

## 6. Step 2½ — The Fourier-factorization trap (Li's inverse rule)

For TE the recipe above converges quickly. For **TM** (magnetic field
along the grooves, electric field crossing the walls) the naive version
converges painfully slowly, and getting this right is the single subtlest
point in RCWA — worth slowing down for, because it is also the precise reason
the companion method PMM exists.

The trouble is a collision of discontinuities. At a vertical wall the
**wall-normal** electric field $E_x$ jumps from one side to the other (it is
the *displacement* $D_x = \varepsilon E_x$ that stays continuous, because
$\varepsilon$ jumps the opposite way). So when the equations ask you to form
the product $\varepsilon \cdot E_x$ in the comb basis, you are multiplying
two functions that jump at the **same** value of $x$. Truncated Fourier
series handle that case especially badly: the Gibbs overshoot of one factor
lands exactly on the discontinuity of the other, and their product converges
at a crawl no matter how many orders you add.

Li's **inverse rule** (1996) is the fix, and the idea behind it is worth
stating plainly: *factor the product through the quantity that stays
continuous.* Rather than building $D_x$ as the product $[\varepsilon]$ times $E_x$
(multiplying via the convolution matrix of $\varepsilon$), you build the
wall-normal relationship using the **inverse of the convolution matrix of
$1/\varepsilon$**. Because $1/\varepsilon$ and $E_x$ no longer jump in a way
that fights — the combination is tied to the continuous $D_x$ — the truncated
series converge fast:

$$
[ 1/\varepsilon ]^{-1}
\quad\text{(wall-normal, fast)}
\qquad\text{vs.}\qquad
[ \varepsilon ]
\quad\text{(wall-tangential, fine)} .
$$

These two matrices share the same infinite-order limit but have *very*
different truncation behaviour, and the whole art is using the right one for
each field component: the wall-**tangential** $E_y$ (continuous across the
wall) keeps the ordinary rule $[\varepsilon]$, while the wall-**normal** $E_x$
(discontinuous) gets the inverse rule. LumenAiry makes this choice
automatically (`formulation='auto'`): it switches on the inverse rule for TM,
and — a detail textbooks often skip — also for **metals even in TE**, where
the steep field gradients at a conductor make the tangential product
ill-behaved too. (`formulation='laurent'` or `'li'` force the choice by
hand.)

A scope note, since the principle generalizes. In a *1-D* grating every wall
is parallel to one axis, so "wall-normal" simply means the $x$-direction and
the rule above is the whole story. In a *2-D* cell a wall can run at any
angle, and you need to apply the inverse rule along the *local* normal of a
slanted or curved edge — the **normal-vector factorization** (Schuster 2007),
available as `formulation='fff_nv'` in the 2-D solvers
`rcwa_efficiency_2d` / `rcwa_jones_2d`. It is the same insight (factor
through the continuous component) wearing direction-aware clothing. Either
way, this factorization machinery is the deepest reason PMM exists: by
snapping its mesh onto the walls (next chapter) PMM puts every discontinuity
on an element boundary and sidesteps the Fourier-factorization problem
entirely.

---

## 7. Step 3 — Connect the layers with a scattering matrix

Each layer now knows its own modes. To get the device response you impose
the two boundary conditions Maxwell demands at every interface: the
**tangential electric and magnetic fields are continuous**. Writing those
conditions for the up-going and down-going mode amplitudes on either side
of an interface gives a linear relation, and chaining all the interfaces
and layer phases composes the whole stack.

The naive way to chain them — a transfer matrix — courts numerical disaster.
A transfer matrix propagates the field from the bottom of a layer to the top,
which means it multiplies the growing $e^{+|k_z| z}$ of an evanescent mode by
the decaying $e^{-|k_z| z}$ of its partner; in a thick or lossy layer those
factors overflow to $\pm\infty$ and the finite answer drowns in the round-off
between two near-infinite numbers. RCWA instead uses the **scattering matrix
(S-matrix)** combined with the **Redheffer star product** $\star$:

$$
\mathbf{S}_\mathrm{total}
= \mathbf{S}_1 \star \mathbf{S}_2 \star \cdots \star \mathbf{S}_L .
$$

The fix is a change of what the matrix *represents*. A transfer matrix says
"given the field at the bottom, extrapolate to the top" — and extrapolating
an exponentially growing thing is numerically suicidal. An S-matrix says
"given the waves coming *in* from both ends, report the waves going *out*" —
and what comes out is always bounded, so every exponential that ever appears
is a **decay** $e^{-|k_z| L}$ with $L > 0$, never a growth. The Redheffer
star product is just the rule for combining two such input-output blocks into
one. Same physics, survivable arithmetic, and the cascade is
**unconditionally stable** for any thickness. (LumenAiry composes each
interface and each pure-propagation step as its own S-matrix, which keeps the
big evanescent reflection blocks of a high-contrast interface from ever
leaking into the propagating orders.)

A separate, gentler hazard is a **Wood anomaly** — a wavelength/angle where
a diffraction order is exactly grazing, so its $k_z \to 0$ and a denominator
threatens to vanish. RCWA handles this in two ways that are easy to confuse:
it automatically nudges the wavelength a hair off an *exact* anomaly (a
measure-zero coincidence), and, separately, the opt-in `stabilize=True`
re-solves at a few neighbouring order counts and keeps the one that conserves
energy — useful on large-period or very high-contrast gratings where simply
adding orders is *not* monotonically safer. Neither changes the physics; both
just route around an ill-conditioned coincidence.

---

## 8. Step 4 — Read off the answer

The total S-matrix maps the incident wave (a single comb tooth, order
$0$, in the input medium) to the up-going amplitudes in the superstrate
(reflection) and the down-going amplitudes in the substrate
(transmission). Those are amplitudes of **honest plane waves** in uniform
media, so each carries a power set by its real vertical wavenumber:

$$
R_m = \frac{\mathrm{Re}(k_{z,m}^\mathrm{sup})}{k_{z,0}^\mathrm{inc}} |r_m|^2,
\qquad
T_m = \frac{\mathrm{Re}(k_{z,m}^\mathrm{sub})}{k_{z,0}^\mathrm{inc}} |t_m|^2 .
$$

The factor $\mathrm{Re}(k\_{z,m})$ is the cosine-of-angle that projects the
plane wave's flux onto the $z$-axis: a beam leaving at a steep angle carries
less power *straight down* than its amplitude alone suggests, and this factor
accounts for it. Evanescent orders have $\mathrm{Re}(k\_{z,m}) = 0$ and so
carry no far-field power, exactly as physics requires — they are masked to
zero in the table. (At oblique TM incidence the incident wave also tilts, and
the library divides by the matching incident-flux factor so the totals still
land on one.) What is left over after summing the propagating orders is
absorption,

$$
A = 1 - \sum_m R_m - \sum_m T_m \ge 0,
$$

which is non-negative precisely because $\mathrm{Im}(\varepsilon) > 0$ is
loss in our convention. `RCWAResult` hands all of this back —
`efficiencies()`, `absorptance()`, the zeroth-order Jones matrix — and can
also reconstruct the field *inside* the stack (see
[[Internal-Field-Reconstruction]]).

---

## 9. What controls accuracy and cost

Everything traces back to one knob: **the order count $N = 2 n\_\mathrm{orders}+1$.**

- **Accuracy.** More orders = finer real-space resolution of the walls.
  Smooth, low-contrast structures converge in a handful of orders; sharp
  metal corners and TM polarization need many, because the corner field is
  mathematically singular and a comb resolves a singularity only slowly.
- **Cost.** The per-layer eigensolve is a dense $O(N^3)$ operation, and it
  dominates. Doubling `n_orders` roughly octuples the runtime. This is why
  the order count is *the* accuracy-versus-speed dial, and why the analytic
  uniform-layer shortcut (no eigensolve for a plain film) matters so much in
  a multilayer stack.
- **How to know you have enough.** Do not trust a single solve, and — this is
  the subtle part — do not trust energy conservation alone. A scattering
  matrix conserves energy *by construction*, so an under-resolved grating can
  report a tidy $\sum R + \sum T = 1$ while the split *between orders* is
  badly wrong, even fabricating a deep reflection null that is really just an
  unresolved resonance. The honest check is to vary the resolution and watch
  the *per-order* numbers: `rcwa_convergence` solves at `n_orders` and
  `n_orders + bump` and reports the largest per-order change, while
  `rcwa_extrapolate` pushes a Richardson or Shanks limit from several order
  counts. Always converge a result you intend to trust.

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

Behind that one call, the four steps of this chapter run in order: build the
convolution matrix $[\varepsilon]$ for the ridge/groove layer (§4);
diagonalize $[\varepsilon] - \mathbf{K}\_x^2$ to get the layer modes, using
the inverse rule for TM (§5–6); star-multiply the superstrate, grating, and
substrate S-matrices (§7); and project onto the Rayleigh orders, weighting
each by $\mathrm{Re}(k_z)$ to turn amplitudes into powers (§8). That is RCWA,
end to end.

---

## See also

- [[Function-Reference-RCWA]] — the full API: `rcwa_efficiency_1d/2d`,
  `rcwa_jones_*`, `RCWAStack` / `RCWAResult`, convergence helpers.
- [[Physics-XIV-PMM-Polynomial-Modal-Method]] — the companion method that
  replaces the Fourier comb with wall-snapped polynomials, killing the
  Gibbs / inverse-rule problem of §6 (at the cost of a denser grid).
- [[Internal-Field-Reconstruction]] — turning the layer modes back into the
  real $E$ and $H$ field *inside* the device, and where the light is absorbed.
- [[Physics-VIII-Diffractive-Optical-Elements]] §6 — *when* the scalar
  thin-element model breaks down and you must escalate to a rigorous solver.
- [[Theory-and-Conventions]] — the $e^{-i\omega t}$ time convention,
  $\mathrm{Im}(\varepsilon) > 0$ loss sign, and forward $e^{+ikz}$ rule
  every equation here obeys.
