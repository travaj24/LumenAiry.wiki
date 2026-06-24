# Physics XIV: PMM — How the Polynomial Modal Method Solves a Grating

> **Audience.**  Read [[Physics-XIII-RCWA-Fourier-Modal-Method]] first.
> PMM solves the *same* problem as RCWA — light on a periodic structure,
> where does it go — and shares the same back half (layer modes stitched by
> a scattering matrix). The only thing that changes is **how each layer's
> modes are found**, and that one change fixes RCWA's hardest failure mode.
> This page is the *why*; the API is in [[Function-Reference-PMM]].
>
> **Conventions.**  Same as the rest of the library: $e^{-i\omega t}$,
> forward wave $e^{+ikz}$, $\mathrm{Im}(\varepsilon) > 0$ is loss. Because
> the conventions match RCWA exactly, you can run `pmm_*` and `rcwa_*` on
> the same grating and difference them order by order — which is how the
> library cross-checks both.

---

## 1. The problem PMM is built to solve

RCWA represents the field across one period as a **Fourier comb** — a sum
of plane waves (§3 of the previous chapter). That is elegant when the
structure is smooth, but a grating is the opposite of smooth: at a ridge
wall the permittivity jumps from glass to air in zero distance.

Representing a *step* with a finite sum of *sine waves* is the textbook
recipe for the **Gibbs phenomenon**. Add as many sine waves as you like and
the reconstructed step still overshoots by about 9% right next to the jump,
then rings as it settles. The overshoot never shrinks — more terms only
squeeze the ripples *closer* to the wall without lowering them. In a grating
solver that ringing is not cosmetic: it means the permittivity the solver
actually "sees" near a wall is wrong by a fixed amount no matter how many
orders you keep, and that error puts a **hard floor** on accuracy.

The floor is worst exactly where the interesting devices live: sharp walls,
high index contrast, metals, and **TM polarization** (electric field
crossing the wall, where the field itself jumps). RCWA can fight the floor
down with Li's inverse rule (previous chapter, §6), but the rule is a
careful patch over a basis that is fundamentally mismatched to a step.

PMM (the **Polynomial Modal Method**, a spectral-element method) removes
the problem at the source by choosing a basis that *respects the wall*
instead of fighting it.

---

## 2. The big idea: cut at the walls, fit smooth pieces

A square wave is hard to build from sines. But it is **trivial** to build
from two flat pieces — provided you are allowed to put the seam exactly at
the jump. That single permission is the entire idea of PMM:

1. **Cut** the period $[0, \Lambda]$ at every material wall, into a few
   **homogeneous segments** (inside each segment $\varepsilon$ is constant).
2. Inside each segment, represent the field by a **smooth high-order
   polynomial** — not a global sine series.
3. Demand the physically correct matching **at the seams**.

The payoff is structural. No single basis function ever straddles a
discontinuity, so there is **no Gibbs ringing in $x$** and **no
Fourier-truncation floor**. Every function PMM ever has to approximate — the
field inside one segment — is genuinely smooth, and smooth functions are
what polynomials are superb at. The accuracy then improves *spectrally*
(exponentially) as you raise the polynomial `degree`, the same way Gaussian
quadrature nails a smooth integrand with a handful of points.

The contrast with RCWA is the whole story. RCWA insists on one global
alphabet (plane waves) and spends its effort spelling out a wall it can
never quite write. PMM uses a local alphabet per segment and writes "a wall
is a wall" *exactly, by construction*, on the segment boundary.

---

## 3. Step 1 — Lay down the spectral-element mesh

Inside one segment the field is sampled at a special set of points: the
**Gauss–Lobatto–Legendre (GLL) nodes** — for polynomial degree $d$ they are
the $d+1$ points consisting of the two segment endpoints plus the $d-1$
interior roots of $P_d'$, the derivative of the degree $d$ Legendre
polynomial. (In the source, `_gll_nodes_weights(degree)` returns exactly
these nodes and their quadrature weights.) A function is then stored not as
a formula but as its **values at the nodes**, reconstructed by the Lagrange
interpolating polynomials $\ell_j$:

$$
f(x) \approx \sum_{j=0}^{d} f(x_j) \ell_j(x),
\qquad \ell_j(x_i) = \delta_{ij}.
$$

Two design choices in that node set are doing real work, and both are worth
understanding because they are *why* PMM is stable where a naive polynomial
fit would explode.

**Why GLL nodes and not evenly spaced ones.**  Fit a high-degree polynomial
through equally spaced points and it develops violent swings near the ends —
the **Runge phenomenon**, the polynomial cousin of Gibbs. Clustering the
nodes toward the segment edges (which GLL nodes do automatically) cancels
those swings and keeps the interpolation well-behaved up to very high
degree. So the same instinct that ruins a Fourier fit at a jump would ruin a
polynomial fit at the ends — and GLL spacing is the cure.

**Why the endpoints are included.**  A GLL set always contains both ends of
the segment. That is not a detail; it is the mechanism that lets neighbouring
segments be *glued*. The last node of one segment and the first node of the
next are the **same physical point**, so making the two polynomials agree
there is a single shared value, not an extra equation (this is what makes
§5's continuity automatic). The endpoints are the fence-posts that segments
share.

On top of this, LumenAiry can **grade** the elements (`grade=True`, the
default), clustering them toward the walls using a Chebyshev–Lobatto map
where a lossy metal corner makes the field mathematically singular. That is
where resolution actually needs to be spent, and grading puts it there
instead of wasting nodes in the smooth interior.

With the field stored as nodal values, calculus becomes linear algebra.
Differentiating a polynomial that is pinned to its node values is an *exact*
operation, and it is the same operation for every function on the grid — so
it can be precomputed once as a matrix. The **differentiation matrix**
$\mathbf{D}$ holds the derivative of every Lagrange basis function evaluated
at every node (LumenAiry builds it in stable barycentric form,
`_lagrange_derivative_matrix`):

$$
\mathbf{D}_{ij} = \ell_j'(x_i),
\qquad\text{so}\qquad
f'(x_i) \approx \sum_j \mathbf{D}_{ij} f(x_j) .
$$

This one matrix is what turns Maxwell's $x$-derivatives into matrix
multiplications — and because it is exact on polynomials, it carries no
discretization error of its own on the smooth pieces PMM feeds it.

A note on what "spectral convergence" buys you. RCWA's error falls
*algebraically* — roughly like a fixed power of $1/N$ in the number of
orders, so halving the error can mean doubling the harmonics (and the
eigensolve is $O(N^3)$ work). PMM's error on a smooth segment falls
*exponentially* in the `degree` — each extra node can multiply the accuracy,
not just add a slice. That is why a hard, high-contrast case that RCWA chases
with hundreds of orders often falls to PMM at a `degree` of one or two dozen.

---

## 4. Step 2 — Maxwell becomes a nodal eigenvalue problem

The goal is identical to RCWA's §5: find the **layer modes** — the field
patterns $\mathbf{w}\_q$ that propagate down the layer in $z$ acquiring only
phase $e^{\pm i k\_{z,q} z}$. Start from the same TE Helmholtz equation,

$$
\begin{aligned}
\frac{\partial^2 E_y}{\partial x^2} + k_0^2 \varepsilon(x) E_y
&= - \frac{\partial^2 E_y}{\partial z^2} \\
&= \Big(\frac{k_z}{k_0}\Big)^2 k_0^2 E_y .
\end{aligned}
$$

but now discretize the $\partial_x^2$ with the differentiation matrix
instead of with $-k\_{x,m}^2$ on Fourier harmonics. On the stacked nodal
vector (all nodes of all segments) the transverse operator becomes a matrix
$\mathbf{D}^{(2)} = \mathbf{D}\mathbf{D}$, and — here is the crucial
difference from RCWA — **the permittivity is just its value at each node**,
a diagonal matrix $\mathrm{diag}(\varepsilon_i)$:

$$
\Big( \tfrac{1}{k_0^2} \mathbf{D}^{(2)} + \mathrm{diag}(\varepsilon_i) \Big)
\mathbf{w}_q = \Big(\frac{k_{z,q}}{k_0}\Big)^2 \mathbf{w}_q .
$$

Compare that diagonal $\mathrm{diag}(\varepsilon_i)$ with RCWA's dense
**convolution matrix** $[\varepsilon]$. In the Fourier world, multiplying by
$\varepsilon(x)$ couples every order to every other and forces the Li
inverse-rule decision; in the nodal world, multiplying by $\varepsilon(x)$
is "multiply each node's value by the permittivity sitting at that node" —
no convolution, no overshoot, no rule to choose. **That diagonal is the
entire win.** It is possible only because the mesh was cut at the walls, so
within any one segment $\varepsilon$ really is a single constant.

Diagonalizing this operator is, as in RCWA, the whole physics of the layer:
each eigenvector $\mathbf{w}\_q$ is a self-consistent field pattern that
marches in $z$ without changing shape, and each eigenvalue gives that mode's
vertical wavenumber $k\_{z,q}$ (real = travels, imaginary = evanescent).

**What the library actually assembles.**  The strong-form picture above is
the right intuition, but the engine uses the Galerkin *weak* form — it
multiplies the equation by test functions and integrates, using the GLL
nodes as the quadrature points. That turns the single operator into a small
family of named matrices, and writing them out is worthwhile because it shows
*why TM is handled differently from TE*:

$$
\begin{aligned}
\text{TE:}\quad (\mathbf{P}_\varepsilon - \mathbf{L}/k_0^2) \mathbf{w}_q
  &= q^2 \mathbf{S}_0 \mathbf{w}_q, \\
\text{TM:}\quad (\mathbf{S}_0 - \mathbf{L}_{1/\varepsilon}/k_0^2) \mathbf{w}_q
  &= q^2 \mathbf{P}_{1/\varepsilon} \mathbf{w}_q,
\end{aligned}
\qquad q = \frac{k_{z,q}}{k_0}.
$$

Here $\mathbf{S}\_0$ is the **mass matrix** (diagonal, just the GLL
quadrature weights — that is the reward for sampling at the quadrature
nodes), $\mathbf{L}$ is the **stiffness matrix** built from the
differentiation matrix ($\mathbf{D}^\mathsf{T} \mathrm{diag}(w) \mathbf{D}$),
$\mathbf{P}\_\varepsilon$ weights the mass by $\varepsilon$, and the two TM
operators $\mathbf{L}\_{1/\varepsilon}$ and $\mathbf{P}\_{1/\varepsilon}$
weight stiffness and mass by $1/\varepsilon$. The reason TM carries those
$1/\varepsilon$ factors is the same physics that forces Li's inverse rule in
RCWA — the wall-normal field couples through $1/\varepsilon$ — but here it is
*exact*, because $1/\varepsilon$ is constant on each element and the integral
has no jump to mis-handle (more in §5). The solve is a generalized
eigenproblem; the library folds it to a standard one
($\mathbf{B}^{-1}\mathbf{A}$ via an LU factorization, `_fast_geig`) and falls
back to a robust QZ solver when a metal corner makes the mass side
ill-conditioned.

For 1-D PMM this system is genuinely nodal and carries **no accuracy
floor**; on hard cases the dense `eig` is typically *smaller* than RCWA's for
the same accuracy, because each node is worth an exponential amount of
resolution rather than an algebraic one.

---

## 5. Step 3 — Stitch the segments at the seams

A polynomial inside segment $A$ and a polynomial inside segment $B$ only
become *one field* if they agree at the shared wall in the way Maxwell
demands: the field is **continuous**, and the correct **flux** is continuous
across the seam. PMM imposes both — and the elegant part is that it barely
has to *do* anything to impose them.

**Continuity of the field is free.**  Because each segment's GLL set includes
its endpoints, the last node of $A$ and the first node of $B$ are the same
degree of freedom (§3). They carry one shared value, so the match
$E_y^{(A)} = E_y^{(B)}$ at the seam holds by construction — there is no
equation to add.

**Continuity of the flux is also free — it is a *natural* boundary
condition.**  This is the quietly beautiful part of the weak form. When you
integrate the operator against test functions, the flux term at an element
boundary appears as a boundary integral that two neighbouring elements
contribute to with opposite sign. Assemble them and the interior boundary
terms **cancel automatically**, which is exactly the statement "the flux
leaving $A$ equals the flux entering $B$." You never write the flux
condition down; it falls out of summing the elements. For TE the matched
quantity is $\partial E_y/\partial x$; for TM it is the
permittivity-weighted derivative $(1/\varepsilon) \partial H_y/\partial x$,
and because the seam sits exactly on the wall the $1/\varepsilon$ weight is a
clean per-element constant — the jump is represented *exactly* rather than
smeared.

That last sentence is the punchline of the whole method. The single hardest
trick in RCWA — Li's inverse rule, an entire piece of machinery invented to
multiply two functions that jump at the same place — PMM gets **for free**,
just by putting the mesh boundary on the wall and letting the weak form match
the $1/\varepsilon$-weighted flux there. No Fourier convolution, no Gibbs
overshoot, no rule to select: the discontinuity was handled by *where the
mesh is*, not by a clever matrix.

Assembling every segment's nodal operator together with these (automatic)
seam conditions gives the **layer's global eigenproblem** of §4, whose
eigenvectors are the period's modes.

---

## 6. Step 4 — Same scattering-matrix cascade in z

From here PMM and RCWA are identical, which is why the two can share an
entire back end. Each layer's modes are matched to its neighbours by
continuity of the tangential $E$ and $H$ fields, and the layers are composed
with the numerically stable **Redheffer star product** of scattering
matrices:

$$
\mathbf{S}_\mathrm{total}
= \mathbf{S}_1 \star \mathbf{S}_2 \star \cdots \star \mathbf{S}_L .
$$

The reason for the scattering matrix (rather than a transfer matrix) is the
same survival argument spelled out in
[[Physics-XIII-RCWA-Fourier-Modal-Method]] §7: an S-matrix relates the waves
*entering* a stack to the waves *leaving* it, so every exponential that ever
appears is a **decay** $e^{-|k_z| L}$ and the cascade can never overflow, no
matter how thick or lossy the layer. Finally the modal amplitudes are
**projected back onto outgoing plane waves** — the Rayleigh orders — to read
off per-order reflection $R_m$ and transmission $T_m$, with absorption fixed
by energy balance,

$$
A = 1 - \sum_m R_m - \sum_m T_m .
$$

Because the Rayleigh orders are the same Bloch comb RCWA uses, PMM returns
the *same* per-order table — just computed through a floor-free basis. That
shared output is what makes the order-by-order cross-check in the
conventions note possible.

---

## 7. Slanted walls: the inclined-coordinate trick

A blazed or tilted grating has **diagonal** side-walls. RCWA must staircase
such a wall into many thin layers, each a small spurious reflection source —
slow, and noisy in a way that is hard to converge away. PMM does something
far more elegant: it **shears its coordinates** to follow the slant.

Introduce a sheared coordinate that runs *along* the tilted wall,

$$
u = x - \tan(\alpha) z,
$$

where $\alpha$ is the slant angle. In the $(u, z)$ frame the diagonal wall
becomes a **vertical** wall — and a vertical wall is the easy case PMM
already solves *exactly in a single layer*. The price of the coordinate
change is that Maxwell's equations pick up extra cross-terms, because
distance in the new frame is measured with a tilted ruler. The bookkeeping
for that tilted ruler is what physicists call a **metric**: a small set of
factors that record how the sheared axes stretch and lean relative to the
lab frame, so that "the divergence of $D$ is zero" still means the right
thing after the shear.

Concretely the modal problem stops being a plain eigenproblem and becomes a
**quadratic** one in the propagation constant,

$$
(\mathbf{A}_1 + q \mathbf{A}_c + q^2 \mathbf{A}_2) \boldsymbol\phi = 0,
\qquad q = \frac{k_{z}}{k_0},
$$

where the middle term $\mathbf{A}\_c$ is the convection the shear introduces
and $\mathbf{A}\_1$ carries a $\sec^2(\alpha)$ factor — the metric stretch.
LumenAiry linearizes this to a standard generalized eigenproblem
(`_sem_modes_slant`) and selects the physical forward modes by the sign of
their $z$-directed power. The library has two ways to assemble it: a direct
**convection** form, and a **covariant** form (after Li's 1999
oblique-coordinate factorization, `factorization='auto'` picks it for any
slanted cell) that keeps even TM **spectrally** accurate — reaching roughly
$10^{-7}$ wall-normal error by a `degree` in the low 20s, where the plain
convection form plateaus near $10^{-4}$.

The one caveat is conditioning: that $\sec^2(\alpha)$ grows with tilt, so a
very steep slant eventually needs more care (the library validates the
covariant path to about $60^\circ$ and the convection path to about
$75^\circ$, and routes a nominally "vertical" grating below
$\approx 0.06^\circ$ back to the exact vertical solver, where the shear would
be a near-identity that only adds noise). But for ordinary blaze angles a
slanted grating is solved in **one** exact layer instead of a tall
staircase.

The lesson generalizes well beyond gratings: don't fight the geometry —
change coordinates until the hard problem *looks* like the easy one you can
already do, solve it there, and transform back.

---

## 8. Trusting the answer: convergence and the per-order check

Spectral convergence is a promise about *smooth* problems, and a real
grating can hand PMM an un-smooth one — a metal corner, where the field is
genuinely singular and even the best polynomial basis slows from exponential
to algebraic convergence. So PMM does not just solve once and hope; it has a
built-in way to know whether the `degree` you asked for is enough.

The temptation is to trust **energy conservation**: if reflected plus
transmitted power sums to one (for a lossless grating), surely the answer is
converged? It is not — and this is a trap worth naming. A scattering matrix
conserves energy *by construction*, so an under-resolved basis can return a
beautifully balanced $R + T = 1$ while the split *between orders* is wrong by
tens of percent. Energy balance is necessary, not sufficient.

LumenAiry's `stabilize=True` therefore checks the thing that actually matters
(`_stabilize_scalar`): it solves at a small ladder of increasing degrees,
keeps only the **passive** ones ($R + T \le 1$ to tolerance), and locks onto
the largest cluster of degrees that agree with each other **order by order**,
not merely in total power. If the degree you requested sits in that
consensus cluster, you get it; otherwise the library steps up until the
per-order answer stops moving. For genuinely lossless structures it also
prefers the cluster member closest to exact energy closure, so two marginal
degrees cannot quietly corroborate a wrong answer. The practical advice is
simple: on a hard, high-contrast, or metallic grating, raise `degree` (and
turn on `grade` so corner elements get the resolution), and let the per-order
check confirm the result has actually settled.

---

## 9. PMM vs RCWA: which natural basis fits your geometry

Both are rigorous Maxwell solvers and share conventions, so the choice is
purely about *which discretization matches your structure*:

| Your structure / regime | Prefer | Why |
|---|---|---|
| Metals, high index contrast, lossy corners | **PMM** | Spectral convergence with graded corner elements; no inverse-rule floor |
| **TM** polarization at a sharp wall | **PMM** | The wall lives on an element boundary, so no Gibbs and the $1/\varepsilon$ flux match is exact |
| **Slanted / blazed** side-walls | **PMM** | Coordinate shear solves the tilt in one exact layer (§7) |
| A gold-standard 1-D reference | **PMM** | No accuracy floor; cross-checks RCWA order by order |
| Curved / non-axis-aligned 2-D shapes | **RCWA** | Analytic form-factors and a normal-vector factorization; PMM-2D resolves only axis-aligned rectangles geometrically |
| Large dense 2-D pixel-art metasurfaces | **RCWA** | A sampled smooth profile would make nearly every pixel a PMM wall |
| A fast first pass / broad survey | **RCWA** | Lower per-solve cost at modest accuracy |

A useful workflow: survey with RCWA, then confirm the tricky cases with PMM
as the high-accuracy referee on the *same* grating — same conventions, same
orders, so the two tables subtract directly.

---

## 10. The whole method in one picture

```python
import numpy as np, lumenairy as la

# Same TM high-contrast grating as the RCWA chapter — but solved on a
# wall-snapped spectral-element mesh, no Fourier-truncation floor.
orders, R, T = la.pmm_efficiency_1d(
    period=0.8e-6, n_ridge=2.4, n_groove=1.0,
    n_substrate=1.5, n_superstrate=1.0,
    depth=0.5e-6, duty_cycle=0.5, wavelength=1.31e-6,
    polarization='tm', degree=16)          # raise `degree` for more accuracy

print("zeroth-order transmission:", T[orders.tolist().index(0)])
```

Behind that one call, the four steps of this chapter run in order: cut the
period at the ridge walls into homogeneous segments and lay GLL nodes in each
(§3); build the nodal eigenproblem from the differentiation matrix and the
per-node permittivity — diagonal, no convolution — and let the shared
endpoints and weak form stitch the segments into the layer's modes (§4–5);
star-multiply the superstrate / grating / substrate S-matrices and project
onto the Rayleigh orders (§6); and, with `stabilize=True`, confirm the
per-order result has actually converged (§8). For a blazed grating, swap the
vertical mesh for the sheared frame of §7 via `pmm_efficiency_1d_slanted`.
Raising `degree` drives the error down exponentially — there is no Fourier
floor to hit.

---

## See also

- [[Function-Reference-PMM]] — the full API: `pmm_efficiency_1d/2d`,
  `pmm_jones_*`, slanted / segmented variants, `PMMStack` / `PMM2DStack`,
  and the corner-convergence classifiers.
- [[Physics-XIII-RCWA-Fourier-Modal-Method]] — the Fourier-comb companion;
  read it first for the shared back half (layer modes, S-matrix cascade,
  Rayleigh projection).
- [[Internal-Field-Reconstruction]] — turning PMM's layer modes back into
  the real $E$ and $H$ field inside the device, on a Gibbs-free nodal grid,
  plus per-layer and per-material absorption.
- [[Physics-VIII-Diffractive-Optical-Elements]] §6 — *when* the scalar
  thin-element model breaks and a rigorous solver is required.
- [[Theory-and-Conventions]] — the sign and unit conventions every equation
  on this page obeys.
