/**
 * @file lobpcg.h
 * @brief LOBPCG (Locally Optimal Block Preconditioned Conjugate Gradient, Knyazev 2001) for the smallest
 *        eigenpair of \f$Ax=\lambda Mx\f$, block size 1.
 *
 * Templated like Power::power_inverse_shifted: the matrix class only needs
 * `multiplication<Stencil>(Vector&, Vector&, Stencil&)` and the vector class the expression templates of
 * VectorSparseG (`x = a*y + b*z`, `x = r * D_inv`, `product(x, y)`). It works unchanged on
 * - the standard space \f$V_D\f$: MatrixVectorHomogen, VectorSparseG, stencils (e.g. Poisson, HelmHoltz);
 * - the enriched space \f$V_D\oplus\mathrm{span}\{g\}\f$: EnrichedMatrixVector, EnrichedVector and the
 *   enriched operators passed with `std::ref`.
 *
 * Per iteration (x is M-normalised, \f$\lambda=x^TAx\f$):
 * 1. residual \f$r=Ax-\lambda Mx\f$, preconditioned residual \f$w=Tr\f$ with the Jacobi preconditioner
 *    \f$T=\mathrm{diag}(A-\sigma M)^{-1}\f$ (\f$\sigma\f$ = `precond_shift`, 0: \f$T=\mathrm{diag}(A)^{-1}\f$);
 * 2. \f$w\f$ and the search direction \f$p\f$ are M-orthonormalised against \f$x\f$ (Gram-Schmidt);
 * 3. Rayleigh-Ritz on \f$\mathrm{span}\{x,w,p\}\f$: smallest eigenpair \f$(\theta,c)\f$ of the 3x3 problem
 *    \f$S^TASc=\theta S^TMSc\f$;
 * 4. \f$p\leftarrow c_1w+c_2p\f$, \f$x\leftarrow c_0x+p\f$; \f$Ax,Mx,Ap,Mp\f$ are updated by the same linear
 *    combinations, so one iteration costs one product with A and one with M (for \f$w\f$).
 *
 * Unlike the inverse iteration there is no inner linear solve and no shift has to be chosen below
 * \f$\lambda_1\f$: the method minimises the Rayleigh quotient, so \f$\lambda_k\f$ decreases monotonically to
 * \f$\lambda_1\f$ (given a start vector not M-orthogonal to the eigenvector).
 */

#ifndef LOADSG_LOBPCG_H
#define LOADSG_LOBPCG_H

#include <cmath>
#include <iomanip>
#include <iostream>
#include <sys/time.h>

#include "power_method.h"   // Preconditioning, allEntriesPositive, invertEntries


/// @cond INTERNAL
namespace lobpcg_detail {

/// smallest eigenpair of the symmetric n x n matrix C (n <= 3) by cyclic Jacobi rotations
inline void symmetricSmallestEigenpair(int n, double C[3][3], double &theta, double v[3]) {
    double V[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    for (int sweep = 0; sweep < 50; sweep++) {
        double off = 0.0, diag = 0.0;
        for (int i = 0; i < n; i++) {
            diag += C[i][i] * C[i][i];
            for (int j = i + 1; j < n; j++) off += C[i][j] * C[i][j];
        }
        if (off <= 1e-32 * diag) break;
        for (int p = 0; p < n; p++)
            for (int q = p + 1; q < n; q++) {
                if (C[p][q] == 0.0) continue;
                double tau = (C[q][q] - C[p][p]) / (2.0 * C[p][q]);
                double t = (tau >= 0 ? 1.0 : -1.0) / (std::abs(tau) + std::sqrt(1.0 + tau * tau));
                double c = 1.0 / std::sqrt(1.0 + t * t), s = t * c;
                for (int k = 0; k < n; k++) {       // C := C J
                    double ckp = C[k][p], ckq = C[k][q];
                    C[k][p] = c * ckp - s * ckq;
                    C[k][q] = s * ckp + c * ckq;
                }
                for (int k = 0; k < n; k++) {       // C := J^T C
                    double cpk = C[p][k], cqk = C[q][k];
                    C[p][k] = c * cpk - s * cqk;
                    C[q][k] = s * cpk + c * cqk;
                }
                for (int k = 0; k < n; k++) {       // V := V J
                    double vkp = V[k][p], vkq = V[k][q];
                    V[k][p] = c * vkp - s * vkq;
                    V[k][q] = s * vkp + c * vkq;
                }
            }
    }
    int imin = 0;
    for (int i = 1; i < n; i++) if (C[i][i] < C[imin][imin]) imin = i;
    theta = C[imin][imin];
    for (int i = 0; i < n; i++) v[i] = V[i][imin];
}

/// smallest eigenpair of G_A c = theta G_M c (n <= 3, G_M s.p.d.) via Cholesky G_M = L L^T.
/// c is G_M-normalised. Returns false if G_M is not (numerically) positive definite.
inline bool generalizedSmallestEigenpair(int n, double GA[3][3], double GM[3][3], double &theta, double c[3]) {
    double L[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    for (int j = 0; j < n; j++) {
        double s = GM[j][j];
        for (int k = 0; k < j; k++) s -= L[j][k] * L[j][k];
        if (s <= 1e-14 * GM[j][j]) return false;
        L[j][j] = std::sqrt(s);
        for (int i = j + 1; i < n; i++) {
            double t = GM[i][j];
            for (int k = 0; k < j; k++) t -= L[i][k] * L[j][k];
            L[i][j] = t / L[j][j];
        }
    }
    // C = L^{-1} G_A L^{-T}
    double Y[3][3], C[3][3];
    for (int col = 0; col < n; col++)               // Y = L^{-1} G_A
        for (int i = 0; i < n; i++) {
            double t = GA[i][col];
            for (int k = 0; k < i; k++) t -= L[i][k] * Y[k][col];
            Y[i][col] = t / L[i][i];
        }
    for (int row = 0; row < n; row++)               // C = Y L^{-T}, i.e. C^T = L^{-1} Y^T
        for (int i = 0; i < n; i++) {
            double t = Y[row][i];
            for (int k = 0; k < i; k++) t -= L[i][k] * C[row][k];
            C[row][i] = t / L[i][i];
        }
    for (int i = 0; i < n; i++)                     // symmetrise against rounding
        for (int j = i + 1; j < n; j++) C[i][j] = C[j][i] = 0.5 * (C[i][j] + C[j][i]);

    double v[3];
    symmetricSmallestEigenpair(n, C, theta, v);
    for (int i = n - 1; i >= 0; i--) {              // c = L^{-T} v
        double t = v[i];
        for (int k = i + 1; k < n; k++) t -= L[k][i] * c[k];
        c[i] = t / L[i][i];
    }
    return true;
}

} // namespace lobpcg_detail
/// @endcond


/**
 * @brief LOBPCG for the smallest eigenpair of \f$Ax=\lambda Mx\f$ (block size 1, Jacobi preconditioner).
 *
 * @param eps stopping criterion on the eigenvalue: \f$|\lambda_k-\lambda_{k-1}|<\varepsilon\f$ ...
 * @param res_tol ... and preconditioned residual \f$\sqrt{r^TTr/\lambda}<\f$ res_tol
 * @param x in: initial guess (must not be M-orthogonal to the eigenvector), out: M-normalised eigenvector
 * @param eigenvalue out: Rayleigh quotient \f$x^TAx/x^TMx\f$
 * @param iterations out: number of LOBPCG iterations
 * @param matrix MatrixVectorHomogen or EnrichedMatrixVector
 * @param lhs operator A (stencil, or `std::ref` to an enriched operator)
 * @param rhs operator M
 * @param rightoperator if false, M is replaced by the identity
 * @param duration out: wall-clock time in seconds (including the setup of the preconditioner)
 * @param precond_shift \f$\sigma\f$ in \f$T=\mathrm{diag}(A-\sigma M)^{-1}\f$; falls back to
 *        \f$\mathrm{diag}(A)^{-1}\f$ if the shifted diagonal is not positive
 * @param max_iterations maximal number of iterations
 * @param verbose one line per iteration (rank 0)
 * @param residual out (optional): \f$\|Ax-\lambda Mx\|_2\f$ of the returned vector, recomputed with fresh
 *        matrix-vector products
 * @return true if the stopping criterion was met
 */
template<class Stencil_left, class Stencil_right, class Matrix, class Vector>
bool lobpcg(double eps, double res_tol, Vector &x, double &eigenvalue, int &iterations,
            Matrix &matrix, Stencil_left lhs, Stencil_right rhs, bool rightoperator, double &duration,
            double precond_shift = 0.0, int max_iterations = 200, bool verbose = true,
            double *residual = nullptr) {

    int rank = 0;
#ifdef MY_MPI_ON
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif

    AdaptiveSparseGrid *grid = x.getSparseGrid();
    Vector z(grid), zM(grid), D_inv(grid);
    Vector Ax(grid), Mx(grid), r(grid);
    Vector w(grid), Aw(grid), Mw(grid);
    Vector p(grid), Ap(grid), Mp(grid);

    struct timeval begin, end;
    gettimeofday(&begin, 0);

    auto applyA = [&](Vector &v, Vector &out) {
        out = 0.0;
        matrix.template multiplication<Stencil_left>(v, out, lhs);
    };
    auto applyM = [&](Vector &v, Vector &out) {
        if (rightoperator) {
            out = 0.0;
            matrix.template multiplication<Stencil_right>(v, out, rhs);
        } else {
            out = v;
        }
    };

    // ---- Jacobi preconditioner T = diag(A - sigma*M)^{-1} (as in Power::power_inverse_shifted) ----
    Preconditioning<Stencil_left> preconditioning(z, lhs);
    if (precond_shift != 0.0) {
        if (rightoperator) {
            Preconditioning<Stencil_right> preconditioning_right(zM, rhs);
        } else {
            zM = 1.0;
        }
        r = z - precond_shift * zM;
        if (allEntriesPositive(r)) {
            z = r;
        } else if (rank == 0) {
            std::cout << "WARNING (lobpcg): diag(A) - shift*diag(M) is not positive, using diag(A)." << std::endl;
        }
    }
    invertEntries(z, D_inv);

    // ---- start: x := x / ||x||_M, lambda = x^T A x ----
    applyA(x, Ax);
    applyM(x, Mx);
    double nrm = std::sqrt(product(x, Mx));
    x = x / nrm;
    Ax = Ax / nrm;
    Mx = Mx / nrm;
    double lambda = product(x, Ax);
    double lambda_old = lambda;

    bool have_p = false;
    bool converged = false;
    int k = 0;

    for (int it = 1; it <= max_iterations; it++) {
        k = it;

        // ---- residual and preconditioned residual ----
        r = Ax - lambda * Mx;
        w = r * D_inv;
        const double res_T = std::sqrt(std::abs(product(r, w)) / std::abs(lambda));

        // ---- w: M-orthogonal to x, M-normalised ----
        applyA(w, Aw);
        applyM(w, Mw);
        double xMw = product(x, Mw);
        w = w - xMw * x;
        Aw = Aw - xMw * Ax;
        Mw = Mw - xMw * Mx;
        double wnorm = std::sqrt(std::abs(product(w, Mw)));
        if (wnorm == 0.0) { converged = true; break; }
        w = w / wnorm;
        Aw = Aw / wnorm;
        Mw = Mw / wnorm;

        // ---- p: M-orthogonal to x and w, M-normalised; dropped if (nearly) dependent ----
        bool use_p = have_p;
        if (use_p) {
            double pnorm0 = std::sqrt(std::abs(product(p, Mp)));
            double xMp = product(x, Mp), wMp = product(w, Mp);
            p = p - xMp * x - wMp * w;
            Ap = Ap - xMp * Ax - wMp * Aw;
            Mp = Mp - xMp * Mx - wMp * Mw;
            double pnorm = std::sqrt(std::abs(product(p, Mp)));
            if (pnorm <= 1e-10 * pnorm0) {
                use_p = false;
            } else {
                p = p / pnorm;
                Ap = Ap / pnorm;
                Mp = Mp / pnorm;
            }
        }

        // ---- Rayleigh-Ritz on span{x, w, p} ----
        const int n = use_p ? 3 : 2;
        double GA[3][3], GM[3][3];
        GA[0][0] = product(x, Ax);
        GA[0][1] = GA[1][0] = product(x, Aw);
        GA[1][1] = product(w, Aw);
        GM[0][0] = product(x, Mx);
        GM[0][1] = GM[1][0] = product(x, Mw);
        GM[1][1] = product(w, Mw);
        if (use_p) {
            GA[0][2] = GA[2][0] = product(x, Ap);
            GA[1][2] = GA[2][1] = product(w, Ap);
            GA[2][2] = product(p, Ap);
            GM[0][2] = GM[2][0] = product(x, Mp);
            GM[1][2] = GM[2][1] = product(w, Mp);
            GM[2][2] = product(p, Mp);
        }
        double theta = 0.0, c[3] = {0.0, 0.0, 0.0};
        bool ok = lobpcg_detail::generalizedSmallestEigenpair(n, GA, GM, theta, c);
        if (!ok && use_p) {             // restart without p
            use_p = false;
            ok = lobpcg_detail::generalizedSmallestEigenpair(2, GA, GM, theta, c);
            c[2] = 0.0;
        }
        if (!ok) {
            if (rank == 0) std::cout << "WARNING (lobpcg): Gram matrix not positive definite, stopped." << std::endl;
            break;
        }

        // ---- update: p := c1 w + c2 p,  x := c0 x + p ----
        if (use_p) {
            p = c[1] * w + c[2] * p;
            Ap = c[1] * Aw + c[2] * Ap;
            Mp = c[1] * Mw + c[2] * Mp;
        } else {
            p = c[1] * w;
            Ap = c[1] * Aw;
            Mp = c[1] * Mw;
        }
        have_p = true;
        x = c[0] * x + p;
        Ax = c[0] * Ax + Ap;
        Mx = c[0] * Mx + Mp;

        // re-normalise against drift of the implicit updates
        nrm = std::sqrt(product(x, Mx));
        x = x / nrm;
        Ax = Ax / nrm;
        Mx = Mx / nrm;
        lambda = product(x, Ax);

        const double change = std::abs(lambda - lambda_old);
        if (verbose && rank == 0)
            std::cout << "\tLOBPCG Iteration " << it
                      << "\t eigenvalue " << std::scientific << std::setprecision(12) << lambda
                      << "\t abs(lambda_old-lambda) " << std::setprecision(3) << change
                      << "\t res_T " << res_T
                      << "\t basis " << n
                      << std::defaultfloat << std::setprecision(6) << std::endl;
        lambda_old = lambda;

        if (change < eps && res_T < res_tol) { converged = true; break; }
    }

    gettimeofday(&end, 0);
    duration = (end.tv_sec - begin.tv_sec) + (end.tv_usec - begin.tv_usec) * 1e-6;

    // fresh products for the returned pair (not timed)
    applyA(x, Ax);
    applyM(x, Mx);
    eigenvalue = product(x, Ax) / product(x, Mx);
    if (residual) {
        r = Ax - eigenvalue * Mx;
        *residual = std::sqrt(product(r, r));
    }
    iterations = k;
    return converged;
}

#endif // LOADSG_LOBPCG_H
