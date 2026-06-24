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
recipe for the **Gibbs phenomenon** — a stubborn overshoot that rings near
the jump and never disappears, only gets pushed around as you add terms.
That ringing puts a **floor** on RCWA's accuracy at sharp, high-contrast,
metallic, or TM-polarized walls, and forces the inverse-rule machinery of
the previous chapter to paper over it.

PMM (the **Polynomial Modal Method**, a spectral-element method) removes
the problem at the source by choosing a basis that *respects the wall*.

---

## 2. The big idea: cut at the walls, fit smooth pieces

A square wave is hard to build from sines. But it is **trivial** to build
from two flat pieces — if you are allowed to put the seam exactly at the
jump. That is the entire idea of PMM:

1. **Cut** the period $[0, \Lambda]$ at every material wall, into a few
   **homogeneous segments** (inside each segment $\varepsilon$ is constant).
2. Inside each segment, represent the field by a **smooth high-order
   polynomial** — not a global sine series.
3. Demand the physically correct matching **at the seams**.

Because no single basis function ever straddles a discontinuity, there is
**no Gibbs ringing in $x$** and **no Fourier-truncation floor**. The
accuracy improves *spectrally* — exponentially — as you raise the
polynomial `degree`, the same way Gaussian quadrature nails a smooth
integrand with a handful of points.

RCWA insists on one global alphabet (plane waves) and
spends its effort spelling out a wall it can never quite write. PMM uses a
local alphabet per segment and writes "a wall is a wall" exactly, by
construction, on the segment boundary.

---

## 3. Step 1 — Lay down the spectral-element mesh

Inside one segment the field is sampled at a special set of points: the
**Gauss–Lobatto–Legendre (GLL) nodes**, the $d+1$ points for polynomial
degree $d$ that include both endpoints and are clustered toward the edges.
A function is then represented by its **values at the nodes**, interpolated
by Lagrange polynomials $\ell_j$:

$$
f(x) \approx \sum_{j=0}^{d} f(x_j) \ell_j(x),
\qquad \ell_j(x_i) = \delta_{ij}.
$$

GLL nodes (rather than evenly spaced ones) are what make the interpolation
stable at high degree — even spacing would give the Runge oscillation, the
polynomial cousin of Gibbs. LumenAiry can additionally **grade** the
elements (`grade=True`), clustering them toward the walls where a lossy
metal corner makes the field blow up; that is where you want resolution
spent.

Differentiation on this grid is exact and is just a matrix multiply. The
**differentiation matrix** $\mathbf{D}$ carries the derivative of every
Lagrange basis function evaluated at every node:

$$
\mathbf{D}_{ij} = \ell_j'(x_i),
\qquad\text{so}\qquad
f'(x_i) \approx \sum_j \mathbf{D}_{ij} f(x_j) .
$$

This single matrix is what turns Maxwell's $x$-derivatives into linear
algebra.

---

## 4. Step 2 — Maxwell becomes a nodal eigenvalue problem

The goal is identical to RCWA's §5: find the **layer modes** — the field
patterns $\mathbf{w}_q$ that propagate down the layer in $z$ acquiring only
phase $e^{\pm i k_{z,q} z}$. Take the same TE Helmholtz equation,

$$
\begin{aligned}
\frac{\partial^2 E_y}{\partial x^2} + k_0^2 \varepsilon(x) E_y
&= - \frac{\partial^2 E_y}{\partial z^2} \\
&= \Big(\frac{k_z}{k_0}\Big)^2 k_0^2 E_y .
\end{aligned}
$$

but now discretize the $\partial_x^2$ with the differentiation matrix
instead of with $-k_{x,m}^2$ on Fourier harmonics. On the stacked nodal
vector $\mathbf{E}_y$ (all nodes of all segments), the transverse operator
becomes a matrix $\mathbf{D}^{(2)} = \mathbf{D}\mathbf{D}$, and the
permittivity is just its value at each node — a **diagonal** matrix
$\mathrm{diag}(\varepsilon_i)$, with no convolution and no inverse-rule
subtlety, because within a segment $\varepsilon$ is constant:

$$
\Big( \tfrac{1}{k_0^2} \mathbf{D}^{(2)} + \mathrm{diag}(\varepsilon_i) \Big)
\mathbf{w}_q = \Big(\frac{k_{z,q}}{k_0}\Big)^2 \mathbf{w}_q .
$$

This is the same *kind* of eigenproblem as RCWA — eigenvectors are the
layer modes, eigenvalues are the modal vertical wavenumbers — but it lives
in the **nodal basis**, and because each segment is homogeneous the matrix
is built from clean local blocks. (For 1-D PMM the system is genuinely
nodal and carries **no accuracy floor**; the dense `eig` is typically
*smaller* than RCWA's for the same accuracy on hard cases.)

---

## 5. Step 3 — Stitch the segments at the seams

A polynomial inside segment $A$ and a polynomial inside segment $B$ only
become *one field* if they agree at the shared wall. PMM imposes exactly
the conditions Maxwell requires there:

- the field is **continuous**, $E_y^{(A)} = E_y^{(B)}$ at the seam;
- the correct flux is **continuous** across it — for TM this is where the
  permittivity-weighted derivative is matched, and crucially PMM matches it
  *on the element boundary that coincides with the wall*, so the jump is
  represented exactly rather than smeared.

Assembling every segment's nodal operator together with these seam
conditions gives the **layer's global eigenproblem**, whose eigenvectors
are the period's modes. Note what did **not** happen: there was no
Fourier convolution, no Gibbs overshoot, and no inverse rule to choose —
the discontinuity was handled by *where the mesh is*, not by a clever
matrix.

---

## 6. Step 4 — Same scattering-matrix cascade in z

From here PMM and RCWA are identical. Each layer's modes are matched to its
neighbours by continuity of the tangential $E$ and $H$ fields, and the
layers are composed with the numerically stable **Redheffer star product**
of scattering matrices,

$$
\mathbf{S}_\mathrm{total}
= \mathbf{S}_1 \star \mathbf{S}_2 \star \cdots \star \mathbf{S}_L ,
$$

so that every exponential is a decay $e^{-|k_z| L}$ and the cascade never
overflows (the same argument as [[Physics-XIII-RCWA-Fourier-Modal-Method]]
§7). Finally the modal amplitudes are **projected back onto outgoing plane
waves** — the Rayleigh orders — to read off per-order reflection $R_m$ and
transmission $T_m$, with absorption fixed by the energy balance

$$
A = 1 - \sum_m R_m - \sum_m T_m .
$$

Because the orders are the same Bloch comb, you get the *same* table RCWA
returns, just computed through a floor-free basis.

---

## 7. Slanted walls: the inclined-coordinate trick

A blazed or tilted grating has **diagonal** side-walls. RCWA must
staircase such a wall into many thin layers, each a small reflection
source — slow and noisy. PMM does something far more elegant: it **shears
its coordinates** to follow the slant.

Introduce a sheared coordinate that runs *along* the tilted wall,

$$
u = x - \tan(\alpha) z,
$$

where $\alpha$ is the slant angle. In the $(u, z)$ frame the diagonal wall
becomes a **vertical** wall — and a vertical wall is the easy case PMM
already solves *exactly in a single layer*. The price is that Maxwell's
equations pick up extra cross-terms from the coordinate change (formally, a
non-trivial metric in the sheared frame; the covariant formulation keeps it
spectrally accurate). The conditioning grows like $\sec^2(\alpha)$, so very
steep slants eventually need care, but for ordinary blaze angles a slanted
grating is solved in **one** exact layer instead of a tall staircase.

Don't fight the geometry — change coordinates until the
hard problem *looks* like the easy one you can already do, solve it there,
and transform back.

---

## 8. PMM vs RCWA: which natural basis fits your geometry

Both are rigorous Maxwell solvers and share conventions, so the choice is
purely about *which discretization matches your structure*:

| Your structure / regime | Prefer | Why |
|---|---|---|
| Metals, high index contrast, lossy corners | **PMM** | Spectral convergence with graded corner elements; no inverse-rule floor |
| **TM** polarization at a sharp wall | **PMM** | The wall lives on an element boundary, so no Gibbs |
| **Slanted / blazed** side-walls | **PMM** | Coordinate shear solves the tilt in one exact layer (§7) |
| A gold-standard 1-D reference | **PMM** | No accuracy floor; cross-checks RCWA |
| Curved / non-axis-aligned 2-D shapes | **RCWA** | Analytic form-factors; PMM-2D resolves only axis-aligned rectangles geometrically |
| Large dense 2-D pixel-art metasurfaces | **RCWA** | A sampled smooth profile would make nearly every pixel a PMM wall |
| A fast first pass / broad survey | **RCWA** | Lower per-solve cost at modest accuracy |

A useful workflow: survey with RCWA, then confirm the tricky cases with PMM
as the high-accuracy referee on the *same* grating.

---

## 9. The whole method in one picture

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

Behind that one call: cut the period at the ridge walls into homogeneous
segments and lay GLL nodes in each (§3); build the nodal eigenproblem from
the differentiation matrix and the per-node permittivity, then stitch the
segments with seam continuity to get the layer modes (§4–5); star-multiply
the superstrate / grating / substrate S-matrices and project onto the
Rayleigh orders (§6). For a blazed grating, swap `degree` geometry for the
sheared frame of §7 via `pmm_efficiency_1d_slanted`. Raising `degree`
drives the error down exponentially — there is no Fourier floor to hit.

---

## See also

- [[Function-Reference-PMM]] — the full API: `pmm_efficiency_1d/2d`,
  `pmm_jones_*`, slanted / segmented variants, `PMMStack` / `PMM2DStack`,
  and the corner-convergence classifiers.
- [[Physics-XIII-RCWA-Fourier-Modal-Method]] — the Fourier-comb companion;
  read it first for the shared back half (layer modes, S-matrix cascade,
  Rayleigh projection).
- [[Internal-Field-Reconstruction]] — turning PMM's layer modes back into
  the real $E$/$H$ field inside the device, on a Gibbs-free nodal grid,
  plus per-layer and per-material absorption.
- [[Physics-VIII-Diffractive-Optical-Elements]] §6 — *when* the scalar
  thin-element model breaks and a rigorous solver is required.
- [[Theory-and-Conventions]] — the sign and unit conventions every equation
  on this page obeys.
