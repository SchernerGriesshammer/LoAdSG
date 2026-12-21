/**
 * @file EnrichmentCouplingMC.h
 * @ingroup enrichment
 * @brief Reference implementation of the coupling blocks in **load form** (hat caching, MC or Gauss).
 *
 * Computes, for all active points \f$p\f$,
 * \f[ (A_g)_p = \int (-\Delta g + \kappa g)\,\varphi_p\,dx,\qquad (B_g)_p = \int g\,\varphi_p\,dx, \f]
 * i.e. \f$a(\varphi_p,g)\f$ after integration by parts (\f$\varphi_p\in H^1_0\f$).
 *
 * Compared with the gradient form (addCouplingVector(), MatrixVectorEnriched) this class
 * - needs \f$-\Delta g\f$ instead of \f$\nabla g\f$, and the coefficient \f$\kappa\f$ as a function,
 * - writes \f$\varphi_p=\sum_J c_J v_J\f$ (nodal hats of level \f$T(p)\f$, Prewavelet1D) and integrates every
 *   hat only once per depth (cache), with importance sampling from the hat (\f$x_d=c_d+h_d(U_1+U_2-1)\f$),
 * - evaluates \f$f_A\f$ and \f$f_B\f$ on the same samples: for an exact eigenfunction \f$f_A=\lambda f_B\f$
 *   pointwise, hence \f$A_g=\lambda B_g\f$ to rounding, independently of the MC noise (sanity check),
 * - uses the same reference samples for all hats of one depth (common random numbers; the noise
 *   cancels in the zero-mean prewavelet), seeds depend only on (seed, depth): reproducible and
 *   independent of threads and MPI ranks.
 *
 * Sample count per hat (as StencilMC): \f$n=c\max(1,\mathrm{dofs}\cdot|\mathrm{supp}\,v|)\f$, times
 * \f$c_{center}\f$ if the hat support contains \f$(1/2,\dots,1/2)\f$ (Coulomb singularity), capped by max_samples.
 *
 * The vectors can be handed to MatrixVectorEnriched::setCoupling().
 *
 * Validation (3D): exact polynomial reference ~1e-3 (MC noise, 1/sqrt(N)); hydrogen with
 * \f$\zeta=1\f$: \f$\|A_g-\lambda B_g\|/\|A_g\|\approx10^{-13}\f$.
 */

#ifndef LOADSG_ENRICHMENTCOUPLINGMC_H
#define LOADSG_ENRICHMENTCOUPLINGMC_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <random>
#include <unordered_map>
#include <vector>
#include <limits>

#include "../extemp/vector.h"
#include "../sgrid/sparseGrid.h"
#include "../sgrid/depth.h"
#include "Prewavelet.h"
#include "EnrichmentFunctions.h"
#include "../stencils/SingularPart.h"
#include <type_traits>


/**
 * @ingroup enrichment
 * @brief Coupling vectors \f$A_g\f$, \f$B_g\f$ in load form, see EnrichmentCouplingMC.h.
 * @tparam Enrichment function with `value(const double*)` and `minusLaplace(const double*)`
 *         (unit-cube coordinates)
 * @tparam Coefficient callable `double(double*)`, e.g. `&var_coeff`; must be EXACTLY the coefficient of
 *         \f$A\f$ (same cutoff, same shift), otherwise \f$A^+\f$ is inconsistent
 */
template<class Enrichment, class Coefficient>
class EnrichmentCouplingMC {
public:
    /**
     * @param grid_ sparse grid
     * @param g_ enrichment function (kept by reference)
     * @param kappa_ coefficient of the Helmholtz term
     * @param c_ base number of samples (mc_samples of StencilMC)
     * @param c_center_ extra factor for hats around the centre
     * @param seed_ seed
     */
    EnrichmentCouplingMC(AdaptiveSparseGrid &grid_, const Enrichment &g_, const Coefficient &kappa_,
                         int c_ = 100, int c_center_ = 10, unsigned int seed_ = 0)
            : grid(grid_), g(g_), kappa(kappa_), c(c_), c_center(c_center_), seed(seed_) {}

    int c;                         ///< base number of samples, same meaning as mc_samples in StencilMC
    int c_center;                  ///< extra factor for hats around the singularity
    long max_samples = 10000000;   ///< hard cap per hat
    long min_samples = 16;         ///< lower bound per hat

    /// quadrature per hat: MonteCarlo (default, singular functions) or Gauss (smooth functions, tests)
    enum Quadrature { MonteCarlo, Gauss };
    Quadrature quadrature = MonteCarlo;      ///< quadrature per hat
    bool radialCentre = true;                ///< MC: hats whose support contains the centre use integrateHatCentre
    double radialFraction = 0.5;             ///< integrateHatCentre: share of radial samples (rest uniform)
    /// known singular part of kappa (same as in StencilMC); if enabled, hats whose support contains the centre use
    /// the singularity subtraction (integrateHatSubtract, takes precedence over radialCentre). 3D only.
    SingularPart singular;
    double gaussMaxWidth = 1.0 / 64.0;       ///< Gauss: maximal width of a sub-interval

    /**
     * @brief Assemble both coupling vectors.
     * @param[out] Ag \f$(a(\varphi_p,g))_p\f$ on active points, 0 elsewhere
     * @param[out] Bg \f$(\int\varphi_p g)_p\f$ on active points, 0 elsewhere
     */
    void assemble(VectorSparseG &Ag, VectorSparseG &Bg);

    /**
     * @brief Cell-based assembly with **the same sample points as StencilMC** (consistent with the matrix A).
     *
     * Every hat integral is split into its \f$2^D\f$ support cells; in each cell
     * \f$\int_Z(-\Delta g+\kappa g)v_a\f$ and \f$\int_Z g\,v_a\f$ are computed for all corners \f$a\f$ at once with the
     * points of `sampler.forEachCellSample` (same generator, order and number as StencilMC::integration). Cells that
     * touch the centre use the singularity subtraction if `singular.enabled` (exact
     * \f$g(c)\int_Z(q_g/(\beta r)+s)\f$ for the corner at \f$c\f$, bounded rest with the same points). Only the support
     * cells of the hats of active points are visited, so it works unchanged on adaptive grids.
     * @tparam Sampler StencilMC (forEachCellSample); its coefficient must be kappa, and radialCentre must be off
     *         unless its singular part is enabled (otherwise the points differ in the centre cells)
     */
    template<class Sampler>
    void assembleCellBased(VectorSparseG &Ag, VectorSparseG &Bg, const Sampler &sampler);

    /// total number of function evaluations (MC samples or Gauss points) in the last assemble
    long getTotalSamples() const { return totalSamples; }

    /// number of distinct hat integrals evaluated in the last call of assemble
    long getNumberOfHats() const { return numberOfHats; }

private:
    using HatKey = std::array<long, DimensionSparseGrid>;   // integer index of the hat centre on level T

    struct HatKeyHash {
        size_t operator()(const HatKey &k) const {
            uint64_t h = 1469598103934665603ULL;
            for (int d = 0; d < DimensionSparseGrid; d++) {
                h ^= static_cast<uint64_t>(k[d]) + 0x9E3779B97F4A7C15ULL + (h << 6) + (h >> 2);
            }
            return static_cast<size_t>(h);
        }
    };

    struct HatValue { double intA; double intB; };

    long numberOfSamples(const double *centre, const double *h) const;

    /// returns the number of function evaluations
    long integrateHat(const int *T, const HatKey &key, double &intA, double &intB) const;

    long integrateHatGauss(const double *centre, const double *h, double &intA, double &intB) const;

    long integrateHatCentre(const double *centre, const double *h, long n, std::mt19937_64 &gen,
                            double &intA, double &intB) const;

    long integrateHatSubtract(const double *centre, const double *h, long n, std::mt19937_64 &gen,
                              double &intA, double &intB) const;

    AdaptiveSparseGrid &grid;
    const Enrichment &g;
    Coefficient kappa;
    unsigned int seed;
    int dofs = 0;

    long totalSamples = 0;
    long numberOfHats = 0;
};


template<class Enrichment, class Coefficient>
long EnrichmentCouplingMC<Enrichment, Coefficient>::numberOfSamples(const double *centre, const double *h) const {
    double vol = 1.0;
    bool containsCentre = true;
    for (int d = 0; d < DimensionSparseGrid; d++) {
        vol *= 2.0 * h[d];
        if (std::abs(centre[d] - 0.5) >= h[d]) containsCentre = false;
    }
    double n = double(c) * std::max(1.0, double(dofs) * vol);
    if (containsCentre) n *= double(c_center);
    long nl = static_cast<long>(n);
    nl = std::max(nl, min_samples);
    nl = std::min(nl, max_samples);
    return nl;
}


template<class Enrichment, class Coefficient>
long EnrichmentCouplingMC<Enrichment, Coefficient>::integrateHatGauss(const double *centre, const double *h,
                                                                       double &intA, double &intB) const {
    // 4-point Gauss-Legendre on [-1,1]
    static const double gx[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526};
    static const double gw[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};

    // 1D nodes and weights (including the hat value) per direction
    std::vector<double> xs[DimensionSparseGrid], ws[DimensionSparseGrid];
    for (int d = 0; d < DimensionSparseGrid; d++) {
        const int m = std::max(1, int(std::ceil(h[d] / gaussMaxWidth - 1e-12)));
        const double w = h[d] / double(m);
        for (int side = 0; side < 2; side++) {                 // [c-h, c] and [c, c+h]
            const double a0 = centre[d] - h[d] + side * h[d];
            for (int s = 0; s < m; s++) {
                const double a = a0 + s * w;
                for (int q = 0; q < 4; q++) {
                    const double x = a + 0.5 * w * (gx[q] + 1.0);
                    const double hat = 1.0 - std::abs(x - centre[d]) / h[d];
                    xs[d].push_back(x);
                    ws[d].push_back(0.5 * w * gw[q] * hat);
                }
            }
        }
    }

    double sumA = 0.0, sumB = 0.0;
    double x[DimensionSparseGrid];
    size_t pos[DimensionSparseGrid] = {0};
    long count = 0;
    while (true) {
        double weight = 1.0;
        for (int d = 0; d < DimensionSparseGrid; d++) { x[d] = xs[d][pos[d]]; weight *= ws[d][pos[d]]; }
        const double gxv = g.value(x);
        sumA += weight * (g.minusLaplace(x) + kappa(x) * gxv);
        sumB += weight * gxv;
        ++count;
        int d = 0;
        while (d < DimensionSparseGrid && ++pos[d] == xs[d].size()) { pos[d] = 0; ++d; }
        if (d == DimensionSparseGrid) break;
    }
    intA = sumA;
    intB = sumB;
    return count;
}


template<class Enrichment, class Coefficient>
long EnrichmentCouplingMC<Enrichment, Coefficient>::integrateHat(const int *T, const HatKey &key,
                                                                  double &intA, double &intB) const {
    double centre[DimensionSparseGrid];
    double h[DimensionSparseGrid];
    double jacobian = 1.0;
    for (int d = 0; d < DimensionSparseGrid; d++) {
        h[d] = 1.0 / double(1L << T[d]);
        centre[d] = double(key[d]) * h[d];
        jacobian *= h[d];          // int_{-1}^{1} (1-|t|) dt = 1
    }

    if (quadrature == Gauss) return integrateHatGauss(centre, h, intA, intB);

    const long n = numberOfSamples(centre, h);

    // Deterministic seed from (seed, T) only: all hats of one depth use the SAME reference
    // samples t_j (common random numbers). Interior prewavelets have zero mean
    // (0.1 - 0.6 + 1 - 0.6 + 0.1 = 0), so int f phi_p is a difference of hat integrals;
    // with shared samples the MC noise cancels in that difference instead of being amplified.
    // Reproducible, thread- and rank-independent.
    std::vector<uint32_t> seedData;
    seedData.reserve(1 + DimensionSparseGrid);
    seedData.push_back(seed);
    for (int d = 0; d < DimensionSparseGrid; d++) seedData.push_back(static_cast<uint32_t>(T[d]));
    std::seed_seq seq(seedData.begin(), seedData.end());
    std::mt19937_64 gen(seq);
    std::uniform_real_distribution<double> U(0.0, 1.0);

    if (singular.enabled && DimensionSparseGrid == 3) {
        bool containsCentre = true;
        for (int d = 0; d < DimensionSparseGrid; d++)
            if (std::abs(centre[d] - 0.5) >= h[d]) containsCentre = false;
        if (containsCentre) return integrateHatSubtract(centre, h, n, gen, intA, intB);
    }

    if (radialCentre) {
        bool containsCentre = true;
        for (int d = 0; d < DimensionSparseGrid; d++)
            if (std::abs(centre[d] - 0.5) >= h[d]) containsCentre = false;
        if (containsCentre) return integrateHatCentre(centre, h, n, gen, intA, intB);
    }

    // Kahan-free but numerically harmless: n <= 1e7, values are O(1) in unit scaling
    double sumA = 0.0, sumB = 0.0;
    double x[DimensionSparseGrid];
    for (long j = 0; j < n; j++) {
        for (int d = 0; d < DimensionSparseGrid; d++) {
            const double tri = U(gen) + U(gen) - 1.0;        // density (1-|tri|) on [-1,1]
            x[d] = centre[d] + h[d] * tri;
        }
        const double gx = g.value(x);
        sumA += g.minusLaplace(x) + kappa(x) * gx;          // f_A = -Lap g + kappa g
        sumB += gx;                                         // f_B = g
    }

    intA = jacobian * sumA / double(n);
    intB = jacobian * sumB / double(n);
    return n;
}


/**
 * Hat whose support contains the centre z = (1/2,...,1/2) (Coulomb singularity of kappa and -Lap g):
 * the support is split by the planes x_d = z_d into 2^D boxes Z_k, each with z as a corner. In every box
 * int_{Z_k} f v dx is estimated with the defensive mixture p = (1-f) p_unif + f p_rad (f = radialFraction),
 * p_unif = 1/|Z_k|, p_rad = 1/(|Omega| R(omega) r^{D-1}) around the corner z (omega uniform on the orthant
 * pointing into Z_k, |Omega| = |S^{D-1}|/2^D, r ~ U(0, R(omega)), R(omega) = min_d a_d/omega_d), weight f v / p.
 * For f ~ 1/r the weighted integrand is bounded; unbiased for every f. kappa and g are only evaluated.
 * n samples in total (n / 2^D per box, at least 1).
 */
template<class Enrichment, class Coefficient>
long EnrichmentCouplingMC<Enrichment, Coefficient>::integrateHatCentre(const double *centre, const double *h, long n,
                                                                         std::mt19937_64 &gen,
                                                                         double &intA, double &intB) const {
    constexpr int D = DimensionSparseGrid;
    const double omega = 2.0 * std::pow(M_PI, 0.5 * D) / std::tgamma(0.5 * D) / double(1 << D);
    const long m = std::max(1L, n / long(1 << D));
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::normal_distribution<double> N(0.0, 1.0);

    double sumA = 0.0, sumB = 0.0;
    long count = 0;
    for (int k = 0; k < (1 << D); k++) {
        double sgn[D], a[D], vol = 1.0;
        bool empty = false;
        for (int d = 0; d < D; d++) {
            sgn[d] = ((k >> d) & 1) ? 1.0 : -1.0;
            a[d] = (sgn[d] > 0) ? (centre[d] + h[d] - 0.5) : (0.5 - (centre[d] - h[d]));
            if (a[d] <= 0.0) empty = true;
            vol *= a[d];
        }
        if (empty) continue;

        auto pRadial = [&](const double *y) {
            double r2 = 0.0;
            for (int d = 0; d < D; d++) r2 += y[d] * y[d];
            const double r = std::sqrt(r2);
            if (r <= 0.0) return std::numeric_limits<double>::infinity();
            double R = std::numeric_limits<double>::infinity();
            for (int d = 0; d < D; d++) if (y[d] > 0.0) R = std::min(R, a[d] * r / y[d]);
            return 1.0 / (omega * R * std::pow(r, D - 1));
        };

        double boxA = 0.0, boxB = 0.0;
        for (long j = 0; j < m; j++) {
            double y[D];
            if (U(gen) < radialFraction) {
                double w[D], norm2;
                do {
                    norm2 = 0.0;
                    for (int d = 0; d < D; d++) { w[d] = std::abs(N(gen)); norm2 += w[d] * w[d]; }
                } while (norm2 == 0.0);
                const double norm = std::sqrt(norm2);
                double R = std::numeric_limits<double>::infinity();
                for (int d = 0; d < D; d++) { w[d] /= norm; if (w[d] > 0.0) R = std::min(R, a[d] / w[d]); }
                const double r = U(gen) * R;
                for (int d = 0; d < D; d++) y[d] = r * w[d];
            } else {
                for (int d = 0; d < D; d++) y[d] = U(gen) * a[d];
            }
            const double p = (1.0 - radialFraction) / vol + radialFraction * pRadial(y);
            double x[D], hat = 1.0;
            for (int d = 0; d < D; d++) {
                x[d] = 0.5 + sgn[d] * y[d];
                hat *= std::max(0.0, 1.0 - std::abs(x[d] - centre[d]) / h[d]);
            }
            const double gx = g.value(x);
            boxA += (g.minusLaplace(x) + kappa(x) * gx) * hat / p;
            boxB += gx * hat / p;
        }
        sumA += boxA / double(m);
        sumB += boxB / double(m);
        count += m;
    }
    intA = sumA;
    intB = sumB;
    return count;
}


/// @cond INTERNAL
template<class E, class = void> struct HasMinusLaplaceSingular : std::false_type {};
template<class E> struct HasMinusLaplaceSingular<E, std::void_t<decltype(std::declval<const E &>().minusLaplaceSingular())>>
        : std::true_type {};
/// @endcond

/**
 * Singularity subtraction for a hat whose support contains the centre c = (1/2,...,1/2). The support is split at
 * c into 2^D boxes Z_k (c is a corner of each). Singular part of f_A = (-Lap g + kappa g) v:
 *   h(x) = ( q_g / (beta|x-c|) + s(x) ) * g(c) v(c),
 * with s = singular (kappa) and q_g = g.minusLaplaceSingular() (-Lap g = q_g g/(beta r) + regular; 0 if g has no
 * such method). int_{Z_k} h is exact (closed form), int_{Z_k} (f_A - h) has a bounded integrand and is integrated by
 * uniform MC (n / 2^D samples per box). B_g = int g v is bounded and uses the same samples.
 */
template<class Enrichment, class Coefficient>
long EnrichmentCouplingMC<Enrichment, Coefficient>::integrateHatSubtract(const double *centre, const double *h, long n,
                                                                           std::mt19937_64 &gen,
                                                                           double &intA, double &intB) const {
    constexpr int D = DimensionSparseGrid;
    double qg = 0.0;
    if constexpr (HasMinusLaplaceSingular<Enrichment>::value) qg = g.minusLaplaceSingular();

    double c[D], vc = 1.0;
    for (int d = 0; d < D; d++) {
        c[d] = 0.5;
        vc *= std::max(0.0, 1.0 - std::abs(0.5 - centre[d]) / h[d]);
    }
    const double gc = g.value(c);
    const long m = std::max(1L, n / long(1 << D));
    std::uniform_real_distribution<double> U(0.0, 1.0);

    double sumA = 0.0, sumB = 0.0;
    long count = 0;
    for (int k = 0; k < (1 << D); k++) {
        double sgn[D], a[D], vol = 1.0;
        bool empty = false;
        for (int d = 0; d < D; d++) {
            sgn[d] = ((k >> d) & 1) ? 1.0 : -1.0;
            a[d] = (sgn[d] > 0) ? (centre[d] + h[d] - 0.5) : (0.5 - (centre[d] - h[d]));
            if (a[d] <= 0.0) empty = true;
            vol *= a[d];
        }
        if (empty) continue;
        // exact part: int_Z h = g(c) v(c) ( q_g int 1/(beta r) + int s )
        const double exactA = gc * vc * (qg * singular.boxInverseDistance(a) + singular.boxIntegral(a));

        double boxA = 0.0, boxB = 0.0;
        for (long j = 0; j < m; j++) {
            double x[D], hat = 1.0;
            for (int d = 0; d < D; d++) {
                x[d] = 0.5 + sgn[d] * U(gen) * a[d];
                hat *= std::max(0.0, 1.0 - std::abs(x[d] - centre[d]) / h[d]);
            }
            const double gx = g.value(x);
            const double hx = (qg * SingularPart::inverseDistance(x, singular.beta) + singular.value(x)) * gc * vc;
            boxA += (g.minusLaplace(x) + kappa(x) * gx) * hat - hx;
            boxB += gx * hat;
        }
        sumA += vol * boxA / double(m) + exactA;
        sumB += vol * boxB / double(m);
        count += m;
    }
    intA = sumA;
    intB = sumB;
    return count;
}


template<class Enrichment, class Coefficient>
template<class Sampler>
void EnrichmentCouplingMC<Enrichment, Coefficient>::assembleCellBased(VectorSparseG &Ag, VectorSparseG &Bg,
                                                                     const Sampler &sampler) {
    constexpr int D = DimensionSparseGrid;
    constexpr int corners = 1 << D;
    Ag = 0.0;
    Bg = 0.0;
    dofs = grid.getDOFS();
    totalSamples = 0;
    numberOfHats = 0;

    double qg = 0.0;
    if constexpr (HasMinusLaplaceSingular<Enrichment>::value) qg = g.minusLaplaceSingular();

    // ---- 1. group active points by depth -------------------------------------------------
    std::map<std::array<int, D>, std::vector<unsigned long>> pointsOfDepth;
    for (unsigned long k = 0; k < grid.getMaximalOccupiedSecondTable(); k++) {
        if (!grid.getActiveTable()[k]) continue;
        IndexDimension I = grid.getIndexOfTable(k);
        std::array<int, D> T{};
        bool inner = true;
        for (int d = 0; d < D; d++) {
            T[d] = I.getDepth(d);
            if (T[d] < 1) inner = false;
        }
        if (inner) pointsOfDepth[T].push_back(k);
    }

    for (auto &entry : pointsOfDepth) {
        const int *T = entry.first.data();
        const std::vector<unsigned long> &points = entry.second;
        double h[D];
        for (int d = 0; d < D; d++) h[d] = 1.0 / double(1L << T[d]);

        // ---- 2a. hats of the prewavelets (as in assemble) ---------------------------------
        std::vector<std::array<Prewavelet1D, D>> stencils(points.size());
        std::vector<HatKey> pointIndex(points.size());
        std::unordered_map<HatKey, long, HatKeyHash> hatId;
        std::vector<HatKey> hats;
        for (size_t i = 0; i < points.size(); i++) {
            IndexDimension I = grid.getIndexOfTable(points[i]);
            for (int d = 0; d < D; d++) {
                const long idx = std::lround(I.coordinate(d) * double(1L << T[d]));
                pointIndex[i][d] = idx;
                stencils[i][d] = Prewavelet1D(idx, T[d]);
            }
            int pos[D] = {0};
            while (true) {
                HatKey key;
                for (int d = 0; d < D; d++) key[d] = pointIndex[i][d] + stencils[i][d].hatOffset(pos[d]);
                if (hatId.find(key) == hatId.end()) {
                    hatId.emplace(key, long(hats.size()));
                    hats.push_back(key);
                }
                int d = 0;
                while (d < D && ++pos[d] == stencils[i][d].getNumberOfHats()) { pos[d] = 0; ++d; }
                if (d == D) break;
            }
        }

        // ---- 2b. support cells of the hats (cell index = left corner / h), inside [0,1]^D ----
        std::unordered_map<HatKey, long, HatKeyHash> cellId;
        std::vector<HatKey> cells;
        for (const HatKey &key : hats) {
            for (int o = 0; o < corners; o++) {
                HatKey ck;
                bool inside = true;
                for (int d = 0; d < D; d++) {
                    ck[d] = key[d] - (((o >> d) & 1) ? 0 : 1);          // bit 0: cell left of the node
                    if (ck[d] < 0 || ck[d] >= (1L << T[d])) inside = false;
                }
                if (inside && cellId.find(ck) == cellId.end()) {
                    cellId.emplace(ck, long(cells.size()));
                    cells.push_back(ck);
                }
            }
        }

        // ---- 2c. per cell: loads for all corners with the StencilMC points ----------------
        //          MPI: cells distributed round-robin over the ranks, summed with MPI_Allreduce
        //          (the points depend only on (seed, cell), so the result does not depend on the distribution)
        int mpiRank = 0, mpiSize = 1;
#ifdef MY_MPI_ON
        MPI_Comm_rank(MPI_COMM_WORLD, &mpiRank);
        MPI_Comm_size(MPI_COMM_WORLD, &mpiSize);
#endif
        std::vector<std::array<double, corners>> cellA(cells.size()), cellB(cells.size());
        for (size_t ic = 0; ic < cells.size(); ic++) { cellA[ic].fill(0.0); cellB[ic].fill(0.0); }
        long samplesHere = 0;
#pragma omp parallel for schedule(dynamic) reduction(+:samplesHere)
        for (long ic = 0; ic < long(cells.size()); ic++) {
            if (ic % mpiSize != mpiRank) continue;
            int depthCell[D];
            double left[D], right[D], vol = 1.0;
            bool touchesCentre = true;
            int centreCorner = 0;
            for (int d = 0; d < D; d++) {
                depthCell[d] = T[d] + 1;                                // CellDimension: width 2^{-(depth-1)}
                left[d] = double(cells[ic][d]) * h[d];
                right[d] = left[d] + h[d];
                vol *= h[d];
                if (left[d] > 0.5 || right[d] < 0.5) touchesCentre = false;
                if (right[d] == 0.5) centreCorner |= (1 << d);
            }
            const bool subtract = singular.enabled && touchesCentre && D == 3;
            double c[D];
            for (int d = 0; d < D; d++) c[d] = 0.5;
            const double gc = subtract ? g.value(c) : 0.0;

            std::array<double, corners> sA{}, sB{};
            const int n = sampler.forEachCellSample(depthCell, left, right, [&](double *x) {
                double lin[D][2];
                for (int d = 0; d < D; d++) {
                    lin[d][1] = (x[d] - left[d]) / h[d];
                    lin[d][0] = 1.0 - lin[d][1];
                }
                const double gx = g.value(x);
                const double fA = g.minusLaplace(x) + kappa(x) * gx;
                const double sing = subtract ? (qg * SingularPart::inverseDistance(x, singular.beta) + singular.value(x)) * gc
                                             : 0.0;
                for (int a = 0; a < corners; a++) {
                    double v = 1.0;
                    for (int d = 0; d < D; d++) v *= lin[d][(a >> d) & 1];
                    sA[a] += fA * v;
                    sB[a] += gx * v;
                }
                if (subtract) {
                    double vc = 1.0;                                   // v_{centreCorner}(x), corner value 1 at c
                    for (int d = 0; d < D; d++) vc *= lin[d][(centreCorner >> d) & 1];
                    (void) vc;
                    sA[centreCorner] -= sing;                          // subtract s(x) g(c) v_c(c), v_c(c) = 1
                }
            });
            for (int a = 0; a < corners; a++) {
                cellA[ic][a] = vol * sA[a] / double(n);
                cellB[ic][a] = vol * sB[a] / double(n);
            }
            if (subtract) {
                double a3[D];
                for (int d = 0; d < D; d++) a3[d] = h[d];
                cellA[ic][centreCorner] += gc * (qg * singular.boxInverseDistance(a3) + singular.boxIntegral(a3));
            }
            samplesHere += n;
        }
#ifdef MY_MPI_ON
        if (mpiSize > 1) {
            static_assert(sizeof(std::array<double, corners>) == corners * sizeof(double), "array layout");
            MPI_Allreduce(MPI_IN_PLACE, cellA.data(), int(cells.size() * corners), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, cellB.data(), int(cells.size() * corners), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, &samplesHere, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
        }
#endif
        totalSamples += samplesHere;
        numberOfHats += long(hats.size());

        // ---- 2d. hat integrals = sum over the support cells --------------------------------
        std::vector<HatValue> hatValues(hats.size());
        for (size_t j = 0; j < hats.size(); j++) {
            double vA = 0.0, vB = 0.0;
            for (int o = 0; o < corners; o++) {
                HatKey ck;
                int corner = 0;
                for (int d = 0; d < D; d++) {
                    const int bit = (o >> d) & 1;
                    ck[d] = hats[j][d] - (bit ? 0 : 1);
                    if (!bit) corner |= (1 << d);                     // node is the right corner of a left cell
                }
                auto it = cellId.find(ck);
                if (it == cellId.end()) continue;
                vA += cellA[it->second][corner];
                vB += cellB[it->second][corner];
            }
            hatValues[j] = {vA, vB};
        }

        // ---- 2e. prewavelet = sum_J c_J * hat_J ---------------------------------------------
#pragma omp parallel for schedule(static)
        for (long i = 0; i < long(points.size()); i++) {
            double valA = 0.0, valB = 0.0;
            int pos[D] = {0};
            while (true) {
                HatKey key;
                double coeff = 1.0;
                for (int d = 0; d < D; d++) {
                    key[d] = pointIndex[i][d] + stencils[i][d].hatOffset(pos[d]);
                    coeff *= stencils[i][d].hatCoefficient(pos[d]);
                }
                const HatValue &hv = hatValues[hatId.at(key)];
                valA += coeff * hv.intA;
                valB += coeff * hv.intB;
                int d = 0;
                while (d < D && ++pos[d] == stencils[i][d].getNumberOfHats()) { pos[d] = 0; ++d; }
                if (d == D) break;
            }
            Ag.setValue(points[i], valA);
            Bg.setValue(points[i], valB);
        }
    }
}


template<class Enrichment, class Coefficient>
void EnrichmentCouplingMC<Enrichment, Coefficient>::assemble(VectorSparseG &Ag, VectorSparseG &Bg) {
    Ag = 0.0;
    Bg = 0.0;
    dofs = grid.getDOFS();
    totalSamples = 0;
    numberOfHats = 0;

    // ---- 1. group active points by depth -------------------------------------------------
    std::map<std::array<int, DimensionSparseGrid>, std::vector<unsigned long>> pointsOfDepth;
    for (unsigned long k = 0; k < grid.getMaximalOccupiedSecondTable(); k++) {
        if (!grid.getActiveTable()[k]) continue;
        IndexDimension I = grid.getIndexOfTable(k);
        std::array<int, DimensionSparseGrid> T{};
        bool inner = true;
        for (int d = 0; d < DimensionSparseGrid; d++) {
            T[d] = I.getDepth(d);
            if (T[d] < 1) inner = false;          // boundary points carry no prewavelet
        }
        if (inner) pointsOfDepth[T].push_back(k);
    }

    // ---- 2. per depth: collect hats, integrate them, combine to prewavelets ---------------
    for (auto &entry : pointsOfDepth) {
        const int *T = entry.first.data();
        const std::vector<unsigned long> &points = entry.second;

        // 2a. integer indices of the points and their 1D stencils
        std::vector<std::array<Prewavelet1D, DimensionSparseGrid>> stencils(points.size());
        std::vector<HatKey> pointIndex(points.size());

        std::unordered_map<HatKey, long, HatKeyHash> hatId;
        std::vector<HatKey> hats;

        for (size_t i = 0; i < points.size(); i++) {
            IndexDimension I = grid.getIndexOfTable(points[i]);
            for (int d = 0; d < DimensionSparseGrid; d++) {
                const long idx = std::lround(I.coordinate(d) * double(1L << T[d]));
                pointIndex[i][d] = idx;
                stencils[i][d] = Prewavelet1D(idx, T[d]);
            }

            // tensor product loop over the 1D stencils -> hat centres
            int pos[DimensionSparseGrid] = {0};
            while (true) {
                HatKey key;
                for (int d = 0; d < DimensionSparseGrid; d++)
                    key[d] = pointIndex[i][d] + stencils[i][d].hatOffset(pos[d]);
                if (hatId.find(key) == hatId.end()) {
                    hatId.emplace(key, long(hats.size()));
                    hats.push_back(key);
                }
                int d = 0;
                while (d < DimensionSparseGrid && ++pos[d] == stencils[i][d].getNumberOfHats()) { pos[d] = 0; ++d; }
                if (d == DimensionSparseGrid) break;
            }
        }

        // 2b. Monte Carlo for every distinct hat (embarrassingly parallel)
        std::vector<HatValue> hatValues(hats.size());
        long samplesHere = 0;
#pragma omp parallel for schedule(dynamic) reduction(+:samplesHere)
        for (long j = 0; j < long(hats.size()); j++) {
            double intA, intB;
            samplesHere += integrateHat(T, hats[j], intA, intB);
            hatValues[j] = {intA, intB};
        }
        totalSamples += samplesHere;
        numberOfHats += long(hats.size());

        // 2c. prewavelet = sum_J c_J * hat_J (distinct k per iteration -> no race)
#pragma omp parallel for schedule(static)
        for (long i = 0; i < long(points.size()); i++) {
            double valA = 0.0, valB = 0.0;
            int pos[DimensionSparseGrid] = {0};
            while (true) {
                HatKey key;
                double coeff = 1.0;
                for (int d = 0; d < DimensionSparseGrid; d++) {
                    key[d] = pointIndex[i][d] + stencils[i][d].hatOffset(pos[d]);
                    coeff *= stencils[i][d].hatCoefficient(pos[d]);
                }
                const HatValue &hv = hatValues[hatId.at(key)];
                valA += coeff * hv.intA;
                valB += coeff * hv.intB;

                int d = 0;
                while (d < DimensionSparseGrid && ++pos[d] == stencils[i][d].getNumberOfHats()) { pos[d] = 0; ++d; }
                if (d == DimensionSparseGrid) break;
            }
            Ag.setValue(points[i], valA);
            Bg.setValue(points[i], valB);
        }
    }
}




#endif //LOADSG_ENRICHMENTCOUPLINGMC_H
