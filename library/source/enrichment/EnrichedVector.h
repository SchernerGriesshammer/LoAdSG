/**
 * @file EnrichedVector.h
 * @ingroup enrichment
 * @brief Vector \f$(c,\alpha)\f$ of the enriched space \f$V_D\oplus\mathrm{span}\{g\}\f$ with expression templates.
 *
 * @code
 *   r = r - b;          x = x + tau * d;          d = -1.0 * h + beta * d;          product(r, h);
 * @endcode
 * The \f$c\f$ part reuses the expression templates of VectorSparseG (evaluated entry by entry in one pass,
 * no temporary vectors); \f$\alpha\f$ is evaluated directly.
 *
 * @warning As for VectorSparseG, expressions hold references to their operands: assign them directly,
 *          do not store them (`auto e = x + tau * d;` and later use is undefined).
 */

#ifndef LOADSG_ENRICHEDVECTOR_H
#define LOADSG_ENRICHEDVECTOR_H

#include <type_traits>

#include "../extemp/vector.h"


/**
 * @ingroup enrichment
 * @brief Expression of an enriched vector: \p E is the VectorSparseG expression of \f$c\f$, \f$\alpha\f$ is evaluated.
 */
template<class E>
struct EnrichedExpr {
    E c;            ///< expression of the sparse-grid part
    double alpha;   ///< value of the enrichment coefficient
};


/**
 * @ingroup enrichment
 * @brief Enriched vector: prewavelet coefficients \f$c\f$ and enrichment coefficient \f$\alpha\f$,
 *        \f$u^+=\sum_p c_p\varphi_p+\alpha g\f$.
 */
struct EnrichedVector {
    VectorSparseG c;       ///< prewavelet coefficients (or dual values)
    double alpha = 0.0;    ///< coefficient of the enrichment function

    explicit EnrichedVector(AdaptiveSparseGrid &grid) : c(grid) { c = 0.0; }

    explicit EnrichedVector(AdaptiveSparseGrid *grid) : c(grid) { c = 0.0; }

    /// x = expression (one pass over the entries)
    template<class E>
    EnrichedVector &operator=(const EnrichedExpr<E> &e) {
        c = e.c;
        alpha = e.alpha;
        return *this;
    }

    /// copy the values of \p v
    EnrichedVector &operator=(EnrichedVector &v) {
        c = v.c;
        alpha = v.alpha;
        return *this;
    }

    /// set all entries (including \f$\alpha\f$) to \p value
    EnrichedVector &operator=(double value) {
        c = value;
        alpha = value;
        return *this;
    }

    /// grid of the sparse-grid part
    AdaptiveSparseGrid *getSparseGrid() { return c.getSparseGrid(); }
};


/// @cond INTERNAL
template<class T> struct IsEnriched : std::false_type {};
template<> struct IsEnriched<EnrichedVector> : std::true_type {};
template<class E> struct IsEnriched<EnrichedExpr<E>> : std::true_type {};
/// @endcond

/// @ingroup enrichment
/// \f$x+y\f$ for enriched vectors/expressions
template<class X, class Y, class = std::enable_if_t<IsEnriched<X>::value && IsEnriched<Y>::value>>
inline auto operator+(const X &x, const Y &y) {
    return EnrichedExpr<decltype(x.c + y.c)>{x.c + y.c, x.alpha + y.alpha};
}

/// @ingroup enrichment
/// \f$x-y\f$ for enriched vectors/expressions
template<class X, class Y, class = std::enable_if_t<IsEnriched<X>::value && IsEnriched<Y>::value>>
inline auto operator-(const X &x, const Y &y) {
    return EnrichedExpr<decltype(x.c - y.c)>{x.c - y.c, x.alpha - y.alpha};
}

/// @ingroup enrichment
/// \f$s\,x\f$ for an enriched vector/expression
template<class X, class = std::enable_if_t<IsEnriched<X>::value>>
inline auto operator*(double s, const X &x) {
    return EnrichedExpr<decltype(s * x.c)>{s * x.c, s * x.alpha};
}

/// @ingroup enrichment
/// \f$x\,s\f$ for an enriched vector/expression
template<class X, class = std::enable_if_t<IsEnriched<X>::value>>
inline auto operator*(const X &x, double s) { return s * x; }

/// @ingroup enrichment
/// \f$x/s\f$ for an enriched vector/expression
template<class X, class = std::enable_if_t<IsEnriched<X>::value>>
inline auto operator/(const X &x, double s) {
    return EnrichedExpr<decltype(x.c / s)>{x.c / s, x.alpha / s};
}

/// @ingroup enrichment
/// entry-by-entry product \f$x\odot y\f$ (e.g. a diagonal preconditioner, `h = r * D_inv`)
template<class X, class Y, class = std::enable_if_t<IsEnriched<X>::value && IsEnriched<Y>::value>>
inline auto operator*(const X &x, const Y &y) {
    return EnrichedExpr<decltype(x.c * y.c)>{x.c * y.c, x.alpha * y.alpha};
}

/// @ingroup enrichment
/// Euclidean inner product \f$x_c^Ty_c+x_\alpha y_\alpha\f$
inline double product(EnrichedVector &x, EnrichedVector &y) {
    return product(x.c, y.c) + x.alpha * y.alpha;
}

/// @ingroup enrichment
/// true if every active entry of \p z and \f$\alpha\f$ are positive (used by Power::power_inverse_shifted)
inline bool allEntriesPositive(EnrichedVector &z) {
    AdaptiveSparseGrid *grid = z.getSparseGrid();
    for (unsigned long k = 0; k < grid->getMaximalOccupiedSecondTable(); k++) {
        if (grid->getActiveTable()[k] && z.c.getValue(k) <= 0.0) return false;
    }
    return z.alpha > 0.0;
}

/// @ingroup enrichment
/// \f$D^{-1}=1/z\f$ entry by entry, including \f$\alpha\f$ (used by Power::power_inverse_shifted)
inline void invertEntries(EnrichedVector &z, EnrichedVector &D_inv) {
    AdaptiveSparseGrid *grid = z.getSparseGrid();
    D_inv = 0.0;
    for (unsigned long k = 0; k < grid->getMaximalOccupiedSecondTable(); k++) {
        if (grid->getActiveTable()[k]) D_inv.c.setValue(k, 1.0 / z.c.getValue(k));
    }
    D_inv.alpha = 1.0 / z.alpha;
}

#endif //LOADSG_ENRICHEDVECTOR_H
