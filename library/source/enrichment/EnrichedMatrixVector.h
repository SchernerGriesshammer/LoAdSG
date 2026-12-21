/**
 * @file EnrichedMatrixVector.h
 * @ingroup enrichment
 * @brief Matrix-vector multiplication on the enriched space \f$V_D\oplus\mathrm{span}\{g\}\f$ for the
 *        existing solvers (Power::power_inverse_shifted).
 */

#ifndef LOADSG_ENRICHEDMATRIXVECTOR_H
#define LOADSG_ENRICHEDMATRIXVECTOR_H

#include <functional>

#include "../applications/cg_method.h"
#include "EnrichedVector.h"


/**
 * @ingroup enrichment
 * @brief Takes the place of MatrixVectorHomogen when a solver works on the enriched space.
 *
 * A solver applies an operator as `matrix.multiplication<Stencil>(x, y, stencil)`. Here the vectors are
 * EnrichedVector \f$(c,\alpha)\f$ and the "stencils" are the enriched operators \f$A^+\f$, \f$B^+\f$
 * (MatrixVectorEnriched), passed with `std::ref` so that the solver does not copy them. The diagonal for the
 * Jacobi preconditioner, \f$(\mathrm{diag}(A),A_{gg})\f$, comes from the specialisation of Preconditioning
 * below.
 *
 * Inverse iteration for \f$A^+u=\lambda B^+u\f$, e.g. hydrogen (see README, section 3.4):
 * @code
 *   MatrixVectorEnriched<...> A_plus(grid, m, lhs, g, integration, poisson, stencilVarCoeff);
 *   MatrixVectorEnriched<...> B_plus(grid, m, rhs, g, integration, helm_holtz);
 *   A_plus.setAgg(g.Agg());  B_plus.setAgg(g.Bgg());
 *
 *   EnrichedMatrixVector m_plus;
 *   EnrichedVector x(grid);  x.c = x0;  x.alpha = 1.0;
 *   Power::power_inverse_shifted(eps, cg_eps, shift, x, eigenvalue, iterations, avg_cg,
 *                                m_plus, std::ref(A_plus), std::ref(B_plus), true, duration);
 *   // eigenfunction: u+ = sum_p x.c_p phi_p + x.alpha g
 * @endcode
 *
 * @note The solver's inner products are Euclidean in \f$(c,\alpha)\f$, as they are in \f$c\f$ for the
 *       standard space. The Rayleigh quotient uses \f$A^+\f$ and \f$B^+\f$ and is therefore the Galerkin
 *       eigenvalue on \f$V_D\oplus\mathrm{span}\{g\}\f$.
 */
class EnrichedMatrixVector {
public:
    /// \f$y=\mathrm{op}\,x\f$; \p op is a `std::reference_wrapper` to a MatrixVectorEnriched (\f$A^+\f$ or \f$B^+\f$)
    template<class Operator>
    void multiplication(EnrichedVector &x, EnrichedVector &y, Operator &op) {
        op.get().multiplication(x, y);
    }
};


/**
 * @ingroup enrichment
 * @brief Diagonal of an enriched operator, \f$z=(\mathrm{diag}(A),A_{gg})\f$, for the Jacobi preconditioner of
 *        Power::power_inverse_shifted.
 */
template<class Operator>
class Preconditioning<std::reference_wrapper<Operator>> {
public:
    Preconditioning(EnrichedVector &z, std::reference_wrapper<Operator> op, bool = false) {
        op.get().diagonal(z);
    }
};

#endif //LOADSG_ENRICHEDMATRIXVECTOR_H
