/**
 * @file CellQuadrature.h
 * @ingroup enrichment
 * @brief Integration types for the enrichment: composite Gauss and Monte Carlo, cell by cell.
 *
 * An integration type integrates a function \f$f(x)\f$ (any callable `double(double*)`, typically a lambda)
 * over the cells of a **region**. A region is any object with
 * @code
 *   long numberOfCells() const;
 *   void cell(long c, double* left, double* width) const;   // geometry of cell c
 * @endcode
 * Regions used here: a Prewavelet (cells of \f$\mathrm{supp}\,\varphi_p\f$, on which \f$\varphi_p\f$ is
 * multilinear) and UnitCube (\f$[0,1]^D\f$ in \f$n^D\f$ cells).
 *
 * The integration type only knows the rule on one cell: a fixed set of reference points/weights on
 * \f$[0,1]^D\f$, built once and mapped to every cell. Integration is read-only, therefore thread-safe and
 * deterministic.
 */

#ifndef LOADSG_CELLQUADRATURE_H
#define LOADSG_CELLQUADRATURE_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <vector>

#include "../sgrid/sparseGrid.h"


/**
 * @ingroup enrichment
 * @brief Region \f$[0,1]^D\f$ split into \f$n^D\f$ equal cells (e.g. for \f$a(g,g)\f$).
 */
struct UnitCube {
    int n;     ///< cells per direction

    long numberOfCells() const {
        long m = 1;
        for (int d = 0; d < DimensionSparseGrid; d++) m *= n;
        return m;
    }

    void cell(long c, double *left, double *width) const {
        for (int d = 0; d < DimensionSparseGrid; d++) {
            width[d] = 1.0 / n;
            left[d] = double(c % n) * width[d];
            c /= n;
        }
    }
};


/**
 * @ingroup enrichment
 * @brief Base class: a quadrature rule on the reference cell \f$[0,1]^D\f$, applied cell by cell.
 */
class CellQuadrature {
public:
    /**
     * @brief \f$\int_{\mathrm{region}} f\,dx = \sum_c\int_{\mathrm{cell}_c} f\,dx\f$.
     * @tparam Region type with numberOfCells() and cell() (Prewavelet, UnitCube, ...)
     * @tparam F callable `double(double*)`
     */
    template<class Region, class F>
    double integrate(const Region &region, const F &f) const {
        double sum = 0.0, left[DimensionSparseGrid], width[DimensionSparseGrid];
        const long n = region.numberOfCells();
        for (long c = 0; c < n; c++) {
            region.cell(c, left, width);
            sum += integrateCell(left, width, f);
        }
        return sum;
    }

    /**
     * @brief As integrate(), but the cells are distributed over OpenMP threads.
     *
     * For single large integrals (e.g. \f$a(g,g)\f$ over the unit cube). Do not call it from inside a
     * parallel region; use integrate() there.
     */
    template<class Region, class F>
    double integrateParallel(const Region &region, const F &f) const {
        double sum = 0.0;
        const long n = region.numberOfCells();
#pragma omp parallel for schedule(static) reduction(+:sum)
        for (long c = 0; c < n; c++) {
            double left[DimensionSparseGrid], width[DimensionSparseGrid];
            region.cell(c, left, width);
            sum += integrateCell(left, width, f);
        }
        return sum;
    }

    /**
     * @brief Integrate \p f over one cell.
     *
     * If maxWidth() > 0, the cell is first split into \f$\lceil\mathrm{width}_d/\mathrm{maxWidth}\rceil\f$ equal
     * parts per direction and the rule is applied on every part. Fine cells stay cheap, coarse cells
     * resolve the integrand (needed for peaked functions).
     * @param left lower left corner
     * @param width edge lengths
     */
    template<class F>
    double integrateCell(const double *left, const double *width, const F &f) const {
        if (maxSubcellWidth <= 0.0) return integrateBox(left, width, f);
        int m[DimensionSparseGrid];
        double w[DimensionSparseGrid], l[DimensionSparseGrid];
        for (int d = 0; d < DimensionSparseGrid; d++) {
            m[d] = std::max(1, int(std::ceil(width[d] / maxSubcellWidth - 1e-12)));
            w[d] = width[d] / m[d];
        }
        int idx[DimensionSparseGrid] = {0};
        double sum = 0.0;
        while (true) {
            for (int d = 0; d < DimensionSparseGrid; d++) l[d] = left[d] + idx[d] * w[d];
            sum += integrateBox(l, w, f);
            int d = 0;
            while (d < DimensionSparseGrid && ++idx[d] == m[d]) {
                idx[d] = 0;
                ++d;
            }
            if (d == DimensionSparseGrid) break;
        }
        return sum;
    }

    /**
     * @brief Apply the reference rule on one box (no splitting).
     * @param left lower left corner
     * @param width edge lengths
     */
    template<class F>
    double integrateBox(const double *left, const double *width, const F &f) const {
        double vol = 1.0, sum = 0.0, x[DimensionSparseGrid];
        for (int d = 0; d < DimensionSparseGrid; d++) vol *= width[d];
        const size_t n = pointsForCell(vol);
        const double wEqual = 1.0 / double(n);
        for (size_t j = 0; j < n; j++) {
            for (int d = 0; d < DimensionSparseGrid; d++) x[d] = left[d] + width[d] * points[j][d];
            sum += (equalWeights ? wEqual : weights[j]) * f(x);
        }
        return vol * sum;
    }

    /**
     * @brief As integrateCell(), but for \p n integrands at once: \f$\mathrm{result}_i=\int_{\mathrm{cell}} f_i\,dx\f$.
     *
     * \p f is called once per quadrature point as `f(x, vals)` and fills `vals[0..n-1]`. Used to integrate
     * all \f$2^D\f$ nodal hats of a cell with one evaluation of the enrichment function per point.
     * @param n number of integrands (at most 64)
     * @param[out] result integrals (overwritten)
     */
    template<class F>
    void integrateCellMulti(const double *left, const double *width, const F &f, int n, double *result) const {
        for (int i = 0; i < n; i++) result[i] = 0.0;
        if (maxSubcellWidth <= 0.0) {
            integrateBoxMulti(left, width, f, n, result);
            return;
        }
        int m[DimensionSparseGrid];
        double w[DimensionSparseGrid], l[DimensionSparseGrid];
        for (int d = 0; d < DimensionSparseGrid; d++) {
            m[d] = std::max(1, int(std::ceil(width[d] / maxSubcellWidth - 1e-12)));
            w[d] = width[d] / m[d];
        }
        int idx[DimensionSparseGrid] = {0};
        while (true) {
            for (int d = 0; d < DimensionSparseGrid; d++) l[d] = left[d] + idx[d] * w[d];
            integrateBoxMulti(l, w, f, n, result);
            int d = 0;
            while (d < DimensionSparseGrid && ++idx[d] == m[d]) {
                idx[d] = 0;
                ++d;
            }
            if (d == DimensionSparseGrid) break;
        }
    }

    /// reference rule on one box for \p n integrands; the integrals are ADDED to \p result
    template<class F>
    void integrateBoxMulti(const double *left, const double *width, const F &f, int n, double *result) const {
        double vol = 1.0, x[DimensionSparseGrid], vals[64], sum[64];
        for (int d = 0; d < DimensionSparseGrid; d++) vol *= width[d];
        for (int i = 0; i < n; i++) sum[i] = 0.0;
        const size_t np = pointsForCell(vol);
        const double wEqual = 1.0 / double(np);
        for (size_t j = 0; j < np; j++) {
            for (int d = 0; d < DimensionSparseGrid; d++) x[d] = left[d] + width[d] * points[j][d];
            f(x, vals);
            const double wj = equalWeights ? wEqual : weights[j];
            for (int i = 0; i < n; i++) sum[i] += wj * vals[i];
        }
        for (int i = 0; i < n; i++) result[i] += vol * sum[i];
    }

    /// maximal width of a sub-cell (0: cells are not split)
    double maxWidth() const { return maxSubcellWidth; }

    /// number of reference points that are used on a cell of volume \p vol
    size_t pointsForCell(double vol) const {
        if (samplesPerUnitVolume <= 0.0) return points.size();
        const size_t group = size_t(1) << DimensionSparseGrid;
        size_t n = size_t(std::max(double(minPoints), samplesPerUnitVolume * vol));
        n = ((n + group - 1) / group) * group;
        return std::min(n, points.size());
    }

protected:
    std::vector<std::array<double, DimensionSparseGrid>> points;   ///< reference points in \f$[0,1]^D\f$
    std::vector<double> weights;                                    ///< weights (sum 1), unused if equalWeights
    bool equalWeights = false;                                      ///< all used points have weight 1/n
    double samplesPerUnitVolume = 0.0;                              ///< 0: always use all points
    size_t minPoints = 0;                                           ///< lower bound for pointsForCell()
    double maxSubcellWidth = 0.0;                                   ///< 0: no splitting of cells
};


/**
 * @ingroup enrichment
 * @brief Composite 4-point Gauss–Legendre rule (tensor product), exact for polynomials of degree 7
 *        per direction on each sub-cell.
 *
 * Deterministic and very accurate for smooth integrands; exact for piecewise polynomial integrands
 * whose kinks lie on the (sub-)cell boundaries (e.g. \f$g=\varphi_q\f$). For peaked functions set maxWidth.
 */
class GaussIntegration : public CellQuadrature {
public:
    /**
     * @param subdivisions each cell is split into this many parts per direction
     *        (\f$4\cdot\f$subdivisions points per direction and cell)
     * @param maxWidth_ additionally split every cell into parts of width \f$\le\f$ maxWidth_ (0: off).
     *        Recommended for peaked functions, e.g. 1/64 for the peak with \f$\beta=100\f$.
     */
    explicit GaussIntegration(int subdivisions = 1, double maxWidth_ = 0.0) {
        maxSubcellWidth = maxWidth_;
        const double gx[4] = {0.0694318442029737, 0.3300094782075719, 0.6699905217924281, 0.9305681557970263};
        const double gw[4] = {0.1739274225687269, 0.3260725774312731, 0.3260725774312731, 0.1739274225687269};
        std::vector<double> x1, w1;
        for (int s = 0; s < subdivisions; s++)
            for (int q = 0; q < 4; q++) {
                x1.push_back((s + gx[q]) / subdivisions);
                w1.push_back(gw[q] / subdivisions);
            }
        int idx[DimensionSparseGrid] = {0};
        while (true) {
            std::array<double, DimensionSparseGrid> p;
            double w = 1.0;
            for (int d = 0; d < DimensionSparseGrid; d++) {
                p[d] = x1[idx[d]];
                w *= w1[idx[d]];
            }
            points.push_back(p);
            weights.push_back(w);
            int d = 0;
            while (d < DimensionSparseGrid && ++idx[d] == int(x1.size())) {
                idx[d] = 0;
                ++d;
            }
            if (d == DimensionSparseGrid) break;
        }
    }
};


/**
 * @ingroup enrichment
 * @brief Monte Carlo rule with the sample-count heuristic of StencilMC.
 *
 * On a cell of volume \f$|C|\f$ the first
 * \f[ n(C)=\max\bigl(c,\; c\cdot\mathrm{dofs}\cdot|C|\bigr) \f]
 * points of a fixed pool are used (rounded to whole reflection groups, capped by the pool size).
 *
 * Two design decisions, both found necessary in tests (2D, peak function, see enrichment README):
 * - **Volume-dependent count**: with a fixed number per cell the coarse cells dominate the error,
 *   which then stays at ~18% on all levels; with \f$n\propto|C|\f$ it decreases with the level.
 * - **Common random numbers + reflections**: every random point \f$u\f$ is used together with its
 *   \f$2^D\f$ reflections \f$u_d\to1-u_d\f$, and the same pool is used on every cell. The rule is exact for
 *   multilinear integrands, and the noise largely cancels in the zero-mean prewavelet.
 *
 * Deterministic for a fixed seed; independent of the number of threads/ranks.
 *
 * @warning Uniform sampling per cell resolves strongly peaked integrands poorly in coarse cells
 *          (hydrogen: Slater function of width ~0.13 in unit coordinates, cells of width 0.5). There the
 *          load form EnrichmentCouplingMC (importance sampling from the hats, extra samples at the centre)
 *          is much more accurate, see README.md.
 */
class MonteCarloIntegration : public CellQuadrature {
public:
    /**
     * @param grid sparse grid, its number of DOFs enters the sample count
     * @param c samples per cell of volume 1/dofs (same meaning as mc_samples in StencilMC)
     * @param seed seed of the point pool
     * @param maxSamplesPerCell size limit of the pool
     */
    MonteCarloIntegration(AdaptiveSparseGrid &grid, int c = 100, unsigned int seed = 0,
                          size_t maxSamplesPerCell = 2000000) {
        equalWeights = true;
        samplesPerUnitVolume = double(c) * double(grid.getDOFS());
        minPoints = size_t(c);
        const size_t group = size_t(1) << DimensionSparseGrid;
        const double maxVol = std::pow(0.5, DimensionSparseGrid);        // coarsest prewavelet cell
        const size_t poolSize = std::min(maxSamplesPerCell,
                                         size_t(std::max(double(minPoints), samplesPerUnitVolume * maxVol)) + group);

        std::mt19937_64 gen(seed);
        std::uniform_real_distribution<double> U(0.0, 1.0);
        while (points.size() < poolSize) {
            std::array<double, DimensionSparseGrid> u;
            for (int d = 0; d < DimensionSparseGrid; d++) u[d] = U(gen);
            for (size_t r = 0; r < group; r++) {
                std::array<double, DimensionSparseGrid> p;
                for (int d = 0; d < DimensionSparseGrid; d++) p[d] = ((r >> d) & 1) ? 1.0 - u[d] : u[d];
                points.push_back(p);
            }
        }
    }
};

#endif //LOADSG_CELLQUADRATURE_H
