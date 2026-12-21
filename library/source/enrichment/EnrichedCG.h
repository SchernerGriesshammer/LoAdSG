/**
 * @file EnrichedCG.h
 * @ingroup enrichment
 * @brief Preconditioned CG for any operator with `multiplication(x, y)` and `preconditioner(r, h)`.
 */

#ifndef LOADSG_ENRICHEDCG_H
#define LOADSG_ENRICHEDCG_H

#include <iostream>

#include "EnrichedVector.h"


/**
 * @ingroup enrichment
 * @brief Preconditioned CG for \f$Ax=b\f$; stops when \f$(r,P^{-1}r)<\varepsilon^2(r_0,P^{-1}r_0)\f$.
 *
 * Generic in the vector type: works for EnrichedVector with MatrixVectorEnriched (\f$A^+\f$) and for
 * VectorSparseG with any operator of the same interface (e.g. to compare with the standard space).
 *
 * @tparam Operator class with `void multiplication(Vector& x, Vector& y)` (\f$y=Ax\f$),
 *         `void preconditioner(Vector& r, Vector& h)` (\f$h=P^{-1}r\f$) and `AdaptiveSparseGrid& getGrid()`
 * @tparam Vector EnrichedVector or VectorSparseG
 * @param op operator
 * @param[in,out] x initial guess / solution
 * @param b right-hand side
 * @param eps relative tolerance
 * @param max_iterations maximal number of iterations
 * @return number of iterations
 *
 * @note \f$A^+\f$ is SPD only as long as \f$g\notin V_D\f$, and only if the coupling entries are accurate. A
 *       non-positive curvature \f$(d,Ad)\le0\f$ stops the iteration with a warning.
 */
template<class Operator, class Vector>
int cgEnriched(Operator &op, Vector &x, Vector &b, double eps = 1e-10, int max_iterations = 1000) {
    AdaptiveSparseGrid &grid = op.getGrid();
    Vector r(grid), h(grid), d(grid), q(grid);

    op.multiplication(x, r);
    r = r - b;                          // r = A x - b
    op.preconditioner(r, h);            // h = P^{-1} r
    d = -1.0 * h;
    double delta = product(r, h);
    const double delta0 = delta;

    int k = 0;
    while (k < max_iterations && delta > eps * eps * delta0) {
        ++k;
        grid.WorkOnHangingNodes = false;
        op.multiplication(d, q);        // q = A d
        const double dq = product(d, q);
        if (dq <= 0.0) {
            std::cout << "WARNING cgEnriched: non-positive curvature (g almost in V_D or inaccurate coupling?), "
                         "CG stopped." << std::endl;
            break;
        }
        const double tau = delta / dq;
        x = x + tau * d;
        r = r + tau * q;
        op.preconditioner(r, h);
        const double delta_new = product(r, h);
        const double beta = delta_new / delta;
        delta = delta_new;
        d = -1.0 * h + beta * d;
    }
    return k;
}

#endif //LOADSG_ENRICHEDCG_H
