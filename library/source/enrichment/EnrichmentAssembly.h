/**
 * @file EnrichmentAssembly.h
 * @ingroup enrichment
 * @brief Assembly of the coupling vector \f$(a_S(\varphi_p,g))_p\f$ and the bilinear form \f$a_S(v,w)\f$ of one stencil \f$S\f$.
 *
 * The stencil says **what** is integrated at a point (`enrich_integrand(phi, g, x)`,
 * `enrich_integrand_pair(v, w, x)`), the prewavelet gives the **region** (its support cells), and the
 * integration type gives the **rule**. The bilinear form is the sum of its stencils: call the functions
 * once per stencil and add up, as for the matrix (`lhs.addStencil(poisson)`).
 *
 * Besides the coupling of an enrichment function, addCouplingVector() also assembles the load vector of a
 * known function \f$u\f$: \f$a(\varphi_p,u)=f(\varphi_p)\f$ for \f$f=-\Delta u+\kappa u\f$.
 */

#ifndef LOADSG_ENRICHMENTASSEMBLY_H
#define LOADSG_ENRICHMENTASSEMBLY_H

#include <array>
#include <cstdint>
#include <map>
#include <unordered_map>
#include <vector>

#include "../extemp/vector.h"
#include "../sgrid/sparseGrid.h"
#include "CellQuadrature.h"
#include "Prewavelet.h"


/**
 * @ingroup enrichment
 * @brief Nodal hat \f$v_J\f$ of level \f$T\f$ restricted to one cell of width \f$h_T\f$; corner \p corner of the cell.
 *
 * On the cell \f$[l,l+h]\f$ the hat of the corner with bit \f$b_d\f$ is \f$\prod_d\lambda_d\f$, \f$\lambda_d=(l_d+h_d-x_d)/h_d\f$
 * for \f$b_d=0\f$ and \f$(x_d-l_d)/h_d\f$ for \f$b_d=1\f$. Has value() and gradient(), so it can be passed to the
 * stencils' `enrich_integrand` like a Prewavelet. Only valid inside the cell.
 */
struct CornerHat {
    const double *left;    ///< lower left corner of the cell
    const double *h;       ///< cell width (= mesh width of the level)
    int corner;            ///< bit d set: the hat sits at the right end in direction d

    double lambda(const double *x, int d) const {
        return ((corner >> d) & 1) ? (x[d] - left[d]) / h[d] : (left[d] + h[d] - x[d]) / h[d];
    }

    double value(const double *x) const {
        double v = 1.0;
        for (int d = 0; d < DimensionSparseGrid; d++) v *= lambda(x, d);
        return v;
    }

    void gradient(const double *x, double *grad) const {
        double l[DimensionSparseGrid];
        for (int d = 0; d < DimensionSparseGrid; d++) l[d] = lambda(x, d);
        for (int d = 0; d < DimensionSparseGrid; d++) {
            grad[d] = (((corner >> d) & 1) ? 1.0 : -1.0) / h[d];
            for (int e = 0; e < DimensionSparseGrid; e++) if (e != d) grad[d] *= l[e];
        }
    }
};


/**
 * @ingroup enrichment
 * @brief Wrapper that evaluates a function only once per point: repeated calls of value() / gradient()
 *        with the same \f$x\f$ return the stored result. One object per thread.
 *
 * In a cell all \f$2^D\f$ corner hats are integrated with the same quadrature points; the stencil calls
 * \f$g\f$ for every corner, but \f$g\f$ (exp, sqrt, ...) is evaluated only once.
 */
template<class G>
class CachedFunction {
public:
    explicit CachedFunction(const G &g_) : g(g_) {}

    double value(const double *x) const {
        if (!hasValue || !same(x, xValue)) {
            copy(x, xValue);
            val = g.value(x);
            hasValue = true;
        }
        return val;
    }

    void gradient(const double *x, double *grad) const {
        if (!hasGradient || !same(x, xGradient)) {
            copy(x, xGradient);
            g.gradient(x, gradient_);
            hasGradient = true;
        }
        for (int d = 0; d < DimensionSparseGrid; d++) grad[d] = gradient_[d];
    }

private:
    static bool same(const double *a, const double *b) {
        for (int d = 0; d < DimensionSparseGrid; d++) if (a[d] != b[d]) return false;
        return true;
    }
    static void copy(const double *a, double *b) {
        for (int d = 0; d < DimensionSparseGrid; d++) b[d] = a[d];
    }

    const G &g;
    mutable bool hasValue = false, hasGradient = false;
    mutable double xValue[DimensionSparseGrid], xGradient[DimensionSparseGrid];
    mutable double val = 0.0, gradient_[DimensionSparseGrid];
};


/**
 * @ingroup enrichment
 * @brief \f$\mathrm{out}_p \mathrel{+}= a_S(\varphi_p,g)\f$ for all active points \f$p\f$ (\f$S\f$ = stencil).
 *
 * Computed via the nodal hats, depth by depth:
 * 1. the prewavelets of depth \f$T\f$ need the hats \f$v_J\f$ of level \f$T\f$ in their stencils
 *    (\f$\varphi_p=\sum_J c_Jv_J\f$, Prewavelet1D);
 * 2. these hats live on cells of width \f$h_T\f$; every cell is integrated once, for all its \f$2^D\f$ corner
 *    hats at the same time and with one evaluation of \f$g\f$ per quadrature point (CachedFunction);
 * 3. \f$a_S(v_J,g)\f$ = sum of the cell parts, \f$a_S(\varphi_p,g)=\sum_Jc_J\,a_S(v_J,g)\f$.
 *
 * An interior cell lies in the support of \f$3^D\f$ prewavelets of its depth, so \f$g\f$ is evaluated up to
 * \f$3^D\f$ times less often than with addCouplingVectorDirect() (measured: about 5x in 2D and 3D, since cells
 * near the boundary and on coarse depths are shared by fewer prewavelets). Every cell is integrated with the
 * same rule in both versions, so the results agree up to rounding.
 *
 * @tparam Stencil Poisson, HelmHoltz, StencilMC (any class with `enrich_integrand`)
 * @tparam G function with `value(const double*)` (and `gradient(const double*, double*)` for Poisson)
 * @tparam Integration GaussIntegration, MonteCarloIntegration
 * @param grid sparse grid
 * @param stencil stencil
 * @param g function
 * @param integration integration type
 * @param[in,out] out dual vector; the stencil's part is added (set out = 0 before the first stencil)
 */
template<class Stencil, class G, class Integration>
void addCouplingVector(AdaptiveSparseGrid &grid, Stencil &stencil, const G &g, const Integration &integration,
                       VectorSparseG &out) {
    using Key = std::array<long, DimensionSparseGrid>;
    struct KeyHash {
        size_t operator()(const Key &k) const {
            uint64_t h = 1469598103934665603ULL;
            for (int d = 0; d < DimensionSparseGrid; d++)
                h ^= static_cast<uint64_t>(k[d]) + 0x9E3779B97F4A7C15ULL + (h << 6) + (h >> 2);
            return static_cast<size_t>(h);
        }
    };
    const int corners = 1 << DimensionSparseGrid;

    // ---- active points grouped by depth ---------------------------------------------------------
    std::map<std::array<int, DimensionSparseGrid>, std::vector<unsigned long>> pointsOfDepth;
    for (unsigned long k = 0; k < grid.getMaximalOccupiedSecondTable(); k++) {
        if (!grid.getActiveTable()[k]) continue;
        IndexDimension I = grid.getIndexOfTable(k);
        std::array<int, DimensionSparseGrid> T{};
        for (int d = 0; d < DimensionSparseGrid; d++) T[d] = I.getDepth(d);
        pointsOfDepth[T].push_back(k);
    }

    for (auto &entry : pointsOfDepth) {
        const std::array<int, DimensionSparseGrid> &T = entry.first;
        const std::vector<unsigned long> &points = entry.second;
        double h[DimensionSparseGrid];
        for (int d = 0; d < DimensionSparseGrid; d++) h[d] = 1.0 / double(1L << T[d]);

        // 1. 1D prewavelets of the points and the hats they need
        std::vector<std::array<Prewavelet1D, DimensionSparseGrid>> psi(points.size());
        std::unordered_map<Key, long, KeyHash> hatId;
        std::vector<Key> hats;
        for (size_t i = 0; i < points.size(); i++) {
            IndexDimension I = grid.getIndexOfTable(points[i]);
            for (int d = 0; d < DimensionSparseGrid; d++) psi[i][d] = Prewavelet1D::fromCoordinate(I.coordinate(d), T[d]);
            int pos[DimensionSparseGrid] = {0};
            while (true) {
                Key key;
                for (int d = 0; d < DimensionSparseGrid; d++)
                    key[d] = psi[i][d].getIndex() + psi[i][d].hatOffset(pos[d]);
                if (hatId.emplace(key, long(hats.size())).second) hats.push_back(key);
                int d = 0;
                while (d < DimensionSparseGrid && ++pos[d] == psi[i][d].getNumberOfHats()) { pos[d] = 0; ++d; }
                if (d == DimensionSparseGrid) break;
            }
        }

        // 2. cells of the hats (cell k = [k h, (k+1) h]); corner c of cell k is the hat k + bits(c)
        std::unordered_map<Key, long, KeyHash> cellId;
        std::vector<Key> cells;
        for (const Key &J : hats)
            for (int c = 0; c < corners; c++) {
                Key k;
                for (int d = 0; d < DimensionSparseGrid; d++) k[d] = J[d] - 1 + ((c >> d) & 1);
                if (cellId.emplace(k, long(cells.size())).second) cells.push_back(k);
            }
        std::vector<std::array<long, 64>> cornerHat(cells.size());
        for (size_t ci = 0; ci < cells.size(); ci++)
            for (int c = 0; c < corners; c++) {
                Key J;
                for (int d = 0; d < DimensionSparseGrid; d++) J[d] = cells[ci][d] + ((c >> d) & 1);
                auto it = hatId.find(J);
                cornerHat[ci][c] = (it == hatId.end()) ? -1 : it->second;   // boundary hats are not needed
            }

        //    integrate every cell once for all its corner hats
        std::vector<std::array<double, 64>> cellValue(cells.size());
#pragma omp parallel for schedule(dynamic)
        for (long ci = 0; ci < long(cells.size()); ci++) {
            double left[DimensionSparseGrid];
            for (int d = 0; d < DimensionSparseGrid; d++) left[d] = double(cells[ci][d]) * h[d];
            CachedFunction<G> gc(g);                                       // one per thread and cell
            integration.integrateCellMulti(left, h, [&](double *x, double *vals) {
                for (int c = 0; c < corners; c++)
                    vals[c] = (cornerHat[ci][c] < 0) ? 0.0
                              : stencil.enrich_integrand(CornerHat{left, h, c}, gc, x);
            }, corners, cellValue[ci].data());
        }

        // 3. hat integrals a_S(v_J, g) = sum over its cells
        std::vector<double> hatValue(hats.size(), 0.0);
        for (size_t ci = 0; ci < cells.size(); ci++)
            for (int c = 0; c < corners; c++)
                if (cornerHat[ci][c] >= 0) hatValue[cornerHat[ci][c]] += cellValue[ci][c];

        //    prewavelets: a_S(phi_p, g) = sum_J c_J a_S(v_J, g)
#pragma omp parallel for schedule(static)
        for (long i = 0; i < long(points.size()); i++) {
            double value = 0.0;
            int pos[DimensionSparseGrid] = {0};
            while (true) {
                Key key;
                double coeff = 1.0;
                for (int d = 0; d < DimensionSparseGrid; d++) {
                    key[d] = psi[i][d].getIndex() + psi[i][d].hatOffset(pos[d]);
                    coeff *= psi[i][d].hatCoefficient(pos[d]);
                }
                value += coeff * hatValue[hatId.at(key)];
                int d = 0;
                while (d < DimensionSparseGrid && ++pos[d] == psi[i][d].getNumberOfHats()) { pos[d] = 0; ++d; }
                if (d == DimensionSparseGrid) break;
            }
            out.setValue(points[i], out.getValue(points[i]) + value);
        }
    }
}


/**
 * @ingroup enrichment
 * @brief Reference version of addCouplingVector(): every prewavelet is integrated directly over its
 *        support cells. Same result up to rounding, about \f$3^D\f$ times more evaluations of \f$g\f$; kept for tests.
 */
template<class Stencil, class G, class Integration>
void addCouplingVectorDirect(AdaptiveSparseGrid &grid, Stencil &stencil, const G &g, const Integration &integration,
                             VectorSparseG &out) {
    const long size = long(grid.getMaximalOccupiedSecondTable());
#pragma omp parallel for schedule(dynamic)
    for (long k = 0; k < size; k++) {
        if (!grid.getActiveTable()[k]) continue;
        Prewavelet phi(grid.getIndexOfTable(k));                 // region = supp(phi_p)
        const double value = integration.integrate(phi, [&](double *x) {
            return stencil.enrich_integrand(phi, g, x);
        });
        out.setValue(k, out.getValue(k) + value);                // distinct k per thread
    }
}


/**
 * @ingroup enrichment
 * @brief The stencil's part of the bilinear form of two functions,
 *        \f$a_S(v,w)=\int_{[0,1]^D}\mathrm{stencil.enrich\_integrand\_pair}(v,w,x)\,dx\f$.
 *
 * Gives \f$A_{gg}=a(g,g)\f$, \f$B_{gg}\f$ (HelmHoltz), the right-hand side \f$f(g)=a(u,g)\f$ of a test problem,
 * and later the entries \f$a(g_i,g_j)\f$ of several enrichment functions. Sum over the stencils of the form.
 *
 * Correct for \f$v,w\in H^1_0([0,1]^D)\f$. If they do not vanish on the boundary (hydrogen), the form is an
 * integral over \f$\mathbb R^D\f$ and must be given analytically (MatrixVectorEnriched::setAgg).
 *
 * @tparam Stencil Poisson, HelmHoltz, StencilMC (any class with `enrich_integrand_pair`)
 * @tparam V function with `value(const double*)` (and `gradient(const double*, double*)` for Poisson)
 * @tparam W function with `value(const double*)` (and `gradient(const double*, double*)` for Poisson)
 * @tparam Integration GaussIntegration, MonteCarloIntegration
 * @param cellsPerDirection the unit cube is split into cellsPerDirection\f$^D\f$ cells
 */
template<class Stencil, class V, class W, class Integration>
double bilinearForm(Stencil &stencil, const V &v, const W &w, const Integration &integration,
                    int cellsPerDirection = 64) {
    return integration.integrateParallel(UnitCube{cellsPerDirection}, [&](double *x) {
        return stencil.enrich_integrand_pair(v, w, x);
    });
}

#endif //LOADSG_ENRICHMENTASSEMBLY_H
