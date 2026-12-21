# Enrichment of the sparse-grid space {#enrichment_page}

This module extends the Galerkin space of LoAdSG by one known function `g`, an approximate solution or
eigenfunction. The sparse grid then only has to compute the correction `u − α g`. This implements
the outlook of the dissertation (Chapter 7): physically motivated approximations (e.g. Hartree–Fock)
are integrated into the solution space, and the sparse-grid method acts as their correction.

All classes are header-only and live in `library/source/enrichment/`. The Doxygen group is
`enrichment`.

```cpp
#include "../source/sparseEXPDE.h"
#include "../source/enrichment/enrichment.h"
```

---

## 1. Mathematical description

### 1.1 Enriched space and block system

Let `V_D = span{φ_p}` be the prewavelet space (Diskretisierung 2/4) and `a(·,·)` the bilinear form
`a(u,v) = ∫ ∇u·∇v + κ u v`. With one enrichment function `g`

```text
V+ = V_D ⊕ span{g},        u+ = Σ_p c_p φ_p + α g .
```

Galerkin on `V+` (trial = test space, so the problem stays symmetric and variational) gives

```text
| A     A_g  | | c |   | b   |        (A_g)_p = a(φ_p, g)
|            | |   | = |     |        A_gg    = a(g, g)
| A_g^T A_gg | | α |   | b_g |        b_g     = f(g)
```

`A` is the existing matrix-free operator (semi-orthogonal form `a^so` on `V_D × V_D`). Every entry that
involves `g` uses the exact form `a`, because `g` has global support. For the generalised eigenvalue
problem the mass matrix is enriched in the same way, `B+` with `(B_g)_p = (φ_p, g)` and `B_gg = (g, g)`.

### 1.2 Gradient form and load form

Both forms compute the same number. They differ in what has to be known about `g` and how well the
quadrature behaves.

| form | entry | needs | class |
|---|---|---|---|
| gradient form | `∫ ∇φ_p·∇g + κ φ_p g` | `g`, `∇g` | `addCouplingVector` (one stencil at a time), `MatrixVectorEnriched` |
| load form | `∫ (−Δg + κ g) φ_p` | `g`, `−Δg`, `κ` | `EnrichmentCouplingMC` |

The two forms are equal because `φ_p ∈ H¹_0` (integration by parts). In the load form the coupling
vector is a right-hand side. For an exact eigenfunction, `−Δg + κg = λ g` holds pointwise. The load
form therefore reproduces `A_g = λ B_g` to rounding, and in the hydrogen case the Coulomb singularity
cancels inside the integrand.

### 1.3 Error

For exact Galerkin, the min–max principle gives `λ ≤ λ+ ≤ min(λ_D, λ_g)`, and

```text
λ+ − λ  ≲  inf_α inf_{w ∈ V_D} || (ψ − α g) − w ||_a² .
```

The sparse grid only has to resolve the correction `ψ − α g`. If `g` carries the cusp, the correction
has better mixed regularity. If `g` decays correctly, the truncation error of the box `[−s,s]^d` is
driven by the correction instead of `ψ`. With `a^so` the bounds are not guaranteed; the analysis of
"semi-orthogonal block + exact coupling" is open.

### 1.4 Boundary: `g ∈ H¹_0` or not

* `g` vanishes on `∂[0,1]^d` (test problems): `A_gg` is the integral over the unit cube.
  `MatrixVectorEnriched` computes it (`bilinearForm()`).
* `g` does not vanish on the boundary (hydrogen: `g = e^{−|y|}` on `[−s,s]³`): the problem is posed on
  `ℝ^d`, and `V_D` (extended by zero) is a subspace of `H¹(ℝ^d)`. The coupling entries are still
  integrals over `supp φ_p ⊂ [0,1]^d`, but `A_gg` and `B_gg` are integrals over `ℝ^d`. Set them
  analytically with `MatrixVectorEnriched::setAgg`; `HydrogenSlaterEnrichment::Agg()` / `Bgg()` provide them.

### 1.5 Two different shifts (eigenvalue problem)

* **Operator shift `ĉ`** (part of the problem): `Ĥ → Ĥ + ĉ I` makes the operator positive definite. It
  changes the eigenvalues, not the eigenvectors. Discretely it acts through the mass matrix,
  `A = A_H + ĉ B`. In the code it is part of `κ` (`var_coeff`), so it automatically enters `A_g`
  (via `StencilMC::enrich_integrand`) and must also enter `A_gg` (`HydrogenSlaterEnrichment::shift`).
* **Inverse-iteration shift `μ`** (part of the solver): `(A − μB) ω = B v`. It does not change the
  problem; it controls which eigenpair is found and how fast. It is applied to the whole enriched
  pencil: `A+ − μ B+`, i.e. `A_g − μ B_g` and `A_gg − μ B_gg`. The Rayleigh quotient uses `A+` and `B+`
  without `μ`.

Hydrogen scaling (as in `solve_schroedinger_hydro_simple.cpp`): `−Δ_x u + κ u = λ u` on `[0,1]³` with
`κ = −8s/|2x−1| + ĉ`, so `λ = 8s² E + ĉ` and `E = (λ − ĉ)/(8s²)`.

---

## 2. Design

Each building block does one job:

| question | who | where |
|---|---|---|
| what is integrated at a point `x`? | the stencil: `enrich_integrand(phi, g, x)`, `enrich_integrand_pair(v, w, x)` | `Poisson`, `HelmHoltz` (`Stencil.h`), `StencilMC` (`StencilMC.h`) |
| where (integration region)? | the prewavelet itself (its support cells), or `UnitCube` for `a(g,g)` | `Prewavelet.h`, `CellQuadrature.h` |
| how (quadrature rule)? | the integration type | `GaussIntegration`, `MonteCarloIntegration` |
| loop over grid points / unit cube (one stencil) | `addCouplingVector()`, `bilinearForm()` | `EnrichmentAssembly.h` |
| all entries of `A+`, multiplication, preconditioner | `MatrixVectorEnriched` | `MatrixVectorEnriched.h` |
| vector `(c, α)` with `r = r − b` etc. | `EnrichedVector` | `EnrichedVector.h` |
| solver | `cgEnriched` | `EnrichedCG.h` |
| enriched operators in the existing eigenvalue solver | `EnrichedMatrixVector` | `EnrichedMatrixVector.h` |

The stencil classes know nothing about loops or quadrature. The integration types know nothing about
prewavelets: they integrate a lambda over the cells of a region (`integrate(region, f)`). The bilinear
form is the sum of its stencils: `MatrixVectorEnriched` calls `addCouplingVector` once per stencil, as
`lhs.addStencil(poisson)` does for the matrix.

`MatrixVectorEnriched` takes the matrix `A` and the enrichment function `g`. Its constructor computes
`A_g`, `A_gg` and the block-Jacobi preconditioner (`1/diag(A)`, `1/A_gg`); `multiplication(x, y)` then
only applies them. If `A` is a stencil (Poisson, HelmHoltz), it also gives the coupling. If `A` is a
`LocalStiffnessMatrices` object (`lhs`), the stencils it consists of are passed after the integration type.

### Files

| file | content |
|---|---|
| `Prewavelet.h` | `Prewavelet1D`, `Prewavelet`: `φ_p` as an evaluable function (value, gradient, support cells, hat representation) |
| `CellQuadrature.h` | `CellQuadrature` (`integrate(region, f)`), `GaussIntegration`, `MonteCarloIntegration`, `UnitCube` |
| `EnrichmentAssembly.h` | `addCouplingVector()`: one stencil's part of `A_g` (also load vectors), computed via nodal hats; `addCouplingVectorDirect()`: reference version per prewavelet; `CornerHat`, `CachedFunction`; `bilinearForm(stencil, v, w)`: its part of `a(v, w)` (`A_gg`, `B_gg`, `f(g) = a(u, g)`, later `a(g_i, g_j)`) |
| `EnrichedVector.h` | `EnrichedVector` with expression templates (`EnrichedExpr`), `product()` |
| `MatrixVectorEnriched.h` | `MatrixVectorEnriched<Matrix, G, Integration>`: `y = A+ x` and preconditioner |
| `EnrichedCG.h` | `cgEnriched()`: CG for any operator with `multiplication` / `preconditioner` |
| `EnrichedMatrixVector.h` | `EnrichedMatrixVector`: replaces `MatrixVectorHomogen` in `Power::power_inverse_shifted`; `Preconditioning` for enriched operators (`diag(A)`, `A_gg`) |
| `EnrichmentFunctions.h` | `PeakEnrichment` (any `D`), `HydrogenSlaterEnrichment` (`D = 3`) |
| `EnrichmentCouplingMC.h` | load-form implementation with hat caching (recommended for hydrogen) |
| `enrichment.h` | umbrella header, Doxygen group |

Changes outside the folder:

* `stencils/Stencil.h`: `Poisson` and `HelmHoltz` got `enrich_integrand(phi, g, x)` / `enrich_integrand_pair(v, w, x)`.
* `stencils/StencilMC.h`: `StencilMC` got the same two methods (`κ φ_p g`, `κ v w`).
* `MatrixVectorMultiplication/EnrichmentCouplingMC.h`: now only forwards to `enrichment/`.
* `applications/power_method.h`: `power_inverse_shifted` and `solve_shifted_system` take the matrix and
  vector type as template parameters (deduced, existing calls are unchanged). The two loops over the
  diagonal are now `allEntriesPositive()` / `invertEntries()`; the algorithm is unchanged.
* `docs/Doxyfile`: this page added to `INPUT`.

### Prewavelet

`φ_p(x) = Π_d ψ_{i_d,t_d}(x_d)`. The 1D prewavelet on level `t` (`h = 2^{−t}`, `x = i h`) is a combination
of nodal hats `v_y` of the same level, with the same coefficients as `IndexDimension::nextFiveP`:

```text
t = 1           : v_x
inner           : 0.1 v_{x−2h} − 0.6 v_{x−h} + v_x − 0.6 v_{x+h} + 0.1 v_{x+2h}
left  boundary  :                               0.9 v_x − 0.6 v_{x+h} + 0.1 v_{x+2h}
right boundary  : 0.1 v_{x−2h} − 0.6 v_{x−h} + 0.9 v_x
```

`ψ` is linear on the cells `[x + k h, x + (k+1) h]` of its support (6 cells inside, 4 at the boundary).
Integration runs cell by cell, so the quadrature never crosses a kink. Constructing a `Prewavelet` takes
about 35 ns (3D), which is negligible next to an integration over its support (about 1e-4 s). A
stateless evaluation would have to rebuild the stencil at every quadrature point and is about 2×
slower.

### Assembly via nodal hats

`addCouplingVector()` does not integrate every prewavelet separately. Depth by depth:

1. the prewavelets of depth `T` need the nodal hats `v_J` of level `T` in their stencils (`φ_p = Σ_J c_J v_J`);
2. these hats live on cells of width `h_T`. Every cell is integrated once, for all its `2^D` corner hats at
   the same time (`CornerHat`), with one evaluation of `g` per quadrature point (`CachedFunction`,
   `CellQuadrature::integrateCellMulti`);
3. `a_S(v_J, g)` is the sum of its cell parts, and `a_S(φ_p, g) = Σ_J c_J a_S(v_J, g)`.

An interior cell lies in the support of `3^D` prewavelets of its depth, so `g` is evaluated up to `3^D`
times less often. Near the boundary and on coarse depths (level 1 and 2 in a direction) a cell is shared
by fewer prewavelets; measured with MC (c = 100): 5.1× fewer evaluations in 2D (level 8, 9.4·10⁷ → 1.8·10⁷)
and 5.7× in 3D (level 5, 3.3·10⁷ → 5.7·10⁶). Every cell is integrated with the same rule as before, so the
result equals the direct version `addCouplingVectorDirect()` up to rounding (test 9).

| D, level, DOFs | stencil, integration | direct | via hats | speed-up |
|---|---|---|---|---|
| 2, 8, 4097 | Poisson, Gauss(1, 1/64) | 0.44 s | 0.07 s | 6.2× |
| 2, 8, 4097 | HelmHoltz, Gauss(1, 1/64) | 0.28 s | 0.06 s | 5.0× |
| 2, 8, 4097 | Poisson, MC (c = 100) | 1.89 s | 0.28 s | 6.7× |
| 3, 5, 1023 | Poisson, Gauss(1, 1/64) | 131 s | 18.6 s | 7.0× |
| 3, 5, 1023 | HelmHoltz, Gauss(1, 1/64) | 76 s | 13.3 s | 5.7× |
| 3, 5, 1023 | Poisson, MC (c = 100) | 0.77 s | 0.10 s | 7.5× |

(2 OpenMP threads; relative difference between the versions ≤ 2e-14.) In 3D,
`maxWidth = 1/64` is expensive on coarse cells (`32³` sub-cells per cell); choose it as coarse as the
function allows.

### Integration types

* **`GaussIntegration(subdivisions, maxWidth)`**: tensor 4-point Gauss–Legendre on each cell.
  * `subdivisions` splits every cell uniformly.
  * `maxWidth` splits each cell into parts of width `≤ maxWidth`. Fine cells stay cheap and coarse cells
    resolve the integrand. This is needed for peaked functions (e.g. `1/64` for the peak with `β = 100`).
  * Exact for piecewise polynomial integrands whose kinks lie on the (sub-)cell boundaries.
* **`MonteCarloIntegration(grid, c, seed)`**: the sample count per cell follows `StencilMC`,
  `n = c · max(1, dofs · |cell|)`. Two details were necessary in the tests:
  * Volume-dependent count: with a fixed count per cell, the coarse cells dominate and the error stays
    at about 18% on all levels.
  * One fixed point pool for all cells (common random numbers), with every point used together with
    its `2^D` reflections `u_d → 1 − u_d`. The rule is then exact for multilinear integrands, and the
    noise largely cancels in the zero-mean prewavelet.
  * Deterministic for a fixed seed and independent of the number of threads and ranks.

### Load form (`EnrichmentCouplingMC`)

* It writes `φ_p = Σ_J c_J v_J` and integrates every nodal hat only once per depth (cache), with
  importance sampling from the hat itself (`x_d = c_d + h_d (U1 + U2 − 1)`).
* It applies the extra factor `c_center` to hats around `(1/2, …, 1/2)`.
* It evaluates `−Δg + κg` and `g` on the same samples.
* The `Gauss` mode (`gaussMaxWidth`) is for smooth functions and tests.

---

## 3. Usage

### 3.1 Linear system with `A+` (Poisson, `mainfiles/enrichment_poisson.cpp`)

```cpp
Poisson poisson(grid);
MatrixVectorHomogen m(grid, mgrid, 1, 0);                      // (1, 1) with MPI
const GaussIntegration gauss(1, 1.0 / 64);

VectorSparseG b(grid);                                         // b_p = a(φ_p, u) = f(φ_p)
b = 0.0;
addCouplingVector(grid, poisson, u, gauss, b);

MatrixVectorEnriched<Poisson, PeakEnrichment, GaussIntegration> A_plus(grid, m, poisson, g, gauss);
EnrichedVector x(grid), b_plus(grid);
b_plus.c = b;
b_plus.alpha = bilinearForm(poisson, u, g, gauss);             // f(g) = a(u, g)
int it = cgEnriched(A_plus, x, b_plus, 1e-10);
// solution: u+ = Σ x.c_p φ_p + x.alpha g
```

`cgEnriched` is generic in the vector type. The example solves the standard system with the same CG
(`VectorSparseG` and a small `StandardOperator` with the same interface, defined in the example).

### 3.2 Coupling blocks for hydrogen (load form, recommended)

```cpp
HydrogenSlaterEnrichment g(border, /*zeta*/1.0, shiftvalue);   // same shift as in var_coeff
EnrichmentCouplingMC<HydrogenSlaterEnrichment, double(*)(double*)>
        coupling(grid, g, &var_coeff, mc_samples, 10, seed);
VectorSparseG Ag(grid), Bg(grid);
coupling.assemble(Ag, Bg);
double Agg = g.Agg(), Bgg = g.Bgg();                            // over R^3, analytic

// use them in the enriched operator
A_plus.setCoupling(Ag, Agg);
```

### 3.3 Variable coefficient and eigenvalue problem

```cpp
// A = lhs (StencilMC + Poisson): the coupling is the sum of its stencils
MatrixVectorEnriched<LocalStiffnessMatricesDynamicDistribution, G, GaussIntegration>
        A_plus(grid, m, lhs, g, GaussIntegration(1, 1.0 / 64), poisson, stencilVarCoeff);
// B = mass matrix
MatrixVectorEnriched<LocalStiffnessMatricesDynamicDistribution, G, GaussIntegration>
        B_plus(grid, m, rhs, g, GaussIntegration(1, 1.0 / 64), helm_holtz);
// g does not vanish on the boundary (hydrogen): self terms over R^3
A_plus.setAgg(g.Agg());
B_plus.setAgg(g.Bgg());
```

`A+` and `B+` are all that the inverse iteration needs: `(A+ − μB+) ω = B+ v` and the Rayleigh quotient
`⟨v, A+ v⟩ / ⟨v, B+ v⟩`.

### 3.4 Inverse iteration with the existing solver

`Power::power_inverse_shifted` runs unchanged on the enriched space. `EnrichedMatrixVector` takes the
place of `MatrixVectorHomogen`, the vector is an `EnrichedVector`, and `A+`, `B+` take the place of the
stencils (with `std::ref`, so the solver does not copy them):

```cpp
EnrichedMatrixVector m_plus;
EnrichedVector x(grid);
x.c = x0;              // e.g. the eigenvector on V_D, or 0
x.alpha = 1.0;         // start with g
Power::power_inverse_shifted(eps, cg_eps, shift, x, eigenvalue, iterations, avg_cg,
                             m_plus, std::ref(A_plus), std::ref(B_plus), true, duration);
// u+ = Σ x.c_p φ_p + x.alpha g,  eigenvalue = Galerkin eigenvalue on V_D ⊕ span{g}
```

* The inner CG applies `A+ − μ B+`; its Jacobi preconditioner is `(diag(A), A_gg) − μ (diag(B), B_gg)`
  (`Preconditioning` specialisation in `EnrichedMatrixVector.h`, via `MatrixVectorEnriched::diagonal`).
* Norms and inner products of the solver are Euclidean in `(c, α)`, as they are in `c` for the standard
  space. The Rayleigh quotient uses `A+` and `B+`.
* With `rightoperator = false`, `B+` is the identity on `(c, α)`.

---

## 4. Accuracy and validation

`mainfiles/enrichment_tests.cpp` (serial, prints PASS/FAIL; exit code = number of failures):

| # | test | 2D | 3D |
|---|---|---|---|
| 1 | `Prewavelet::value` = `calcNodalByPrew(e_p)` at all grid points | 2e-16 | 2e-16 |
| 2 | derivative vs finite differences | 4e-9 | 4e-9 |
| 3 | 1D L²-orthogonality across levels | 2e-17 | 2e-17 |
| 4a | `addCouplingVector` with `g = φ_q` vs column `A e_q` of the library's Poisson matrix | 6e-15 | 3e-15 |
| 4b | the same for the mass matrix (`HelmHoltz`) | 5e-16 | 1e-15 |
| 4c | `bilinearForm(poisson, φ_q, φ_r)` vs matrix entry `e_rᵀ A e_q` | 3e-16 | 5e-16 |
| 4d | `bilinearForm(mass, φ_q, φ_r)` vs matrix entry `e_rᵀ B e_q` | 3e-16 | 7e-16 |
| 5 | gradient form vs load form (Gauss), `A_g` and `B_g`, peak | 5e-12 | 6e-12 |
| 6 | `MonteCarloIntegration` (c = 100) vs Gauss on the finest level | 1.4e-2 | 2.7e-2 |
| 7b | hydrogen, gradient form Gauss(8): `‖A_g − λB_g‖/‖A_g‖`, ζ = 1, level 4 | – | 3e-3 |
| 7c/d | hydrogen, load form (MC) vs Gauss(8) reference, `A_g` / `B_g` | – | 2.1e-2 |
| 7e | hydrogen, load form: `‖A_g − λB_g‖/‖A_g‖` | – | 2e-14 |
| 7f | hydrogen, gradient form with MC vs Gauss(8) (information only) | – | 0.24 |
| 8a | `MatrixVectorEnriched` + `cgEnriched`, `g = u`: `|α − 1|` | 1e-15 | 0 |
| 8b | the same: relative energy error | 2e-8 | 2e-8 |
| 9 | `addCouplingVector` (via hats) vs `addCouplingVectorDirect`, Gauss and MC | < 1e-12 | < 1e-12 |

Test 4 is the key consistency check. Because of Lemma 1, `a^so = a` for constant coefficients, so
`addCouplingVector` must reproduce columns of the existing matrices exactly. It does, to machine precision.
Convention (dual vector, `product(x, A_g) = a(u_x, g)`) and scaling are therefore identical to
`MatrixVectorHomogen`.

`mainfiles/enrichment_poisson.cpp` (2D, `−Δu = f`, peak `β = 100`; relative energy error, exact via
`‖u − u_h‖²_a = a(u,u) − xᵀb`):

| level | DOFs | `V_D` | `V_D + g` (β_g = 70) | α | `V_D + g` (g = u) |
|---|---|---|---|---|---|
| 2 | 17 | 8.2e-1 | 1.9e-1 | 1.05 | ~1e-7 |
| 5 | 321 | 2.2e-1 | 6.7e-2 | 1.24 | ~1e-7 |
| 9 | 9217 | 1.5e-2 | 4.7e-3 | 1.27 | ~1e-7 |

With an imperfect `g`, the enriched error is 3.2× smaller on every level. With `g = u`, `α = 1` and the
error sits at the floor of the subtraction formula (about 1e-6 to 1e-7).

### Accuracy: which variant for which problem

| problem | recommended | why |
|---|---|---|
| smooth `g`, constant or smooth `κ` | `MatrixVectorEnriched` + `GaussIntegration(1, maxWidth)` | deterministic, matches the library matrices exactly |
| hydrogen (Coulomb `κ`, peaked Slater `g`) | `EnrichmentCouplingMC` (load form, MC) → `MatrixVectorEnriched::setCoupling` | about 2% vs reference at c = 100; `A_g = λB_g` exact for ζ = 1 |
| hydrogen, reference values | `MatrixVectorEnriched` + `GaussIntegration(8)` | 0.3%, but expensive (`32³` points per cell) |
| hydrogen with `MatrixVectorEnriched` + `MonteCarloIntegration` | **not recommended yet** | 24% (level 4) to 43% (level 5) off; see below |

Why the gradient form with MC fails for hydrogen: the `κ` part `∫ κ φ_p g` (`−8s/r` times a Slater
function of width about 0.13 in unit coordinates) dominates the error (47% vs 12% for the Poisson
part, level 5). Uniform sampling of coarse cells (width 0.5) hits the small region where the integrand
lives too rarely; 10× more samples only gives 43% → 24%. Refining the cells geometrically towards the
singular point did not help (tested with 6, 10 and 14 bisections; error unchanged), so the problem is
the resolution of the peak, not the singularity itself. The load form avoids both: the `1/r` terms of
`−Δg` and `κ g` cancel pointwise, and the hats are importance-sampled. Possible remedies are importance
sampling from `|g|` in the cells, or a radial/Duffy-type transformation around the centre.

---

## 5. Building and running

The dimension is set in `source/abbrevi.h` (`#define DimensionSparseGrid`).

```sh
cd library && mkdir build_enrichment && cd build_enrichment
# tests (D = 2 or 3; test 7 only for D = 3), serial
cmake -DOPENMP_ON=ON -DMAIN_FILE=mainfiles/enrichment_tests.cpp .. && make -j8 && ./run
# Poisson example, recommended D = 2:  ./run [beta] [beta_g] [shift_g] [level_start] [level_end]
cmake -DOPENMP_ON=ON -DMAIN_FILE=mainfiles/enrichment_poisson.cpp .. && make -j8 && ./run 100 70 0 2 9
# Laplace eigenvalue problem, inverse iteration on V_D and V_D + span{g} (section 3.4), D = 2 or 3:
#   ./run [sine|peak] [beta_g] [c_g] [shift] [level_start] [level_end] [verbose 0/1]
cmake -DOPENMP_ON=ON -DMAIN_FILE=mainfiles/enrichment_eigenvalue.cpp .. && make -j8 && ./run peak 0 0.5
# hydrogen coupling (load form), D = 3:  ./run [zeta] [level_start] [level_end] [operator tests 0/1]
cmake -DOPENMP_ON=ON -DMPI_ON=ON -DMAIN_FILE=mainfiles/test_enrichment_coupling_hydro.cpp .. && make -j8
mpirun -np 4 ./run 1.0 2 7 1
```

**Serial runs:** `MatrixVectorHomogen(grid, mgrid, 1, 0)` (`mpi_on = false`) applies `Poisson` and
`HelmHoltz` serially. The Monte Carlo local stiffness matrices (`LocalStiffnessMatricesDynamicDistribution`)
need MPI.

---

## 6. Limitations and open points

* **One function:** only one enrichment function (`α` is a scalar). Several functions (Hartree–Fock
  orbitals, ionic terms for H₂) need an `m × m` block and a vector `α`. `addCouplingVector` can simply be
  called once per function, plus the `g_i`–`g_j` terms.
* **Hydrogen with gradient form and MC:** see "Accuracy". For hydrogen use `EnrichmentCouplingMC`.
* **Inverse iteration:** `power_inverse_shifted` works on the enriched space (section 3.4), but it has not
  been run yet. The other functions of `Power` (`power_inverse`, `power_max`, …) still take
  `VectorSparseG` and `MatrixVectorHomogen` only.
* **Definiteness:** `A+` is SPD only if `g ∉ V_D`. If `g` is almost representable in `V_D` (fine levels,
  smooth `g`), the Schur complement `A_gg − A_gᵀ A⁻¹ A_g` tends to 0 and CG slows down. Inaccurate
  coupling blocks can even make `A+` indefinite: with too coarse a quadrature, the CG reported
  non-positive curvature. Compute `A_g`, `A_gg` and `b` with the same, sufficiently accurate quadrature.
* **Adaptive grids:** `Prewavelet` and `addCouplingVector` work point by point and should therefore apply
  unchanged to locally adaptive grids, but this is not tested yet.
* **MPI:** every rank computes the full coupling vectors (deterministic, so no communication is needed,
  but it is redundant work).
* **Convergence theory:** semi-orthogonal `A` combined with exact coupling is not analysed yet.
