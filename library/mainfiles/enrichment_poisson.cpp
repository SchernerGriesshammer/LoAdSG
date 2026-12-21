/**
 * @file enrichment_poisson.cpp
 * @ingroup enrichment
 * @brief Example: CG with the enriched operator \f$A^+\f$ instead of \f$A\f$ for \f$-\Delta u=f\f$ (2D recommended).
 *
 * Exact solution (sharp peak, hard for sparse grids):
 * \f$u(x)=4^D\prod_d x_d(1-x_d)\exp(-\beta|x-x_0|^2)\f$, \f$x_0=(0.35,0.6,\dots)\f$.
 * Enrichment \f$g\f$: the same shape with \f$\beta_g\f$ and the centre shifted by shift_g
 * (\f$\beta_g=\beta\f$, shift_g = 0: \f$g=u\f$, expected \f$\alpha=1\f$ and zero error on every level).
 *
 * - MatrixVectorEnriched takes \f$A\f$ (Poisson) and \f$g\f$ and computes \f$A_g\f$, \f$A_{gg}\f$ and the preconditioner.
 * - Load vector \f$b_p=f(\varphi_p)=a(\varphi_p,u)\f$: addCouplingVector() with \f$u\f$.
 * - \f$b_g=a(u,g)\f$, \f$a(u,u)\f$: bilinearForm() with the Poisson stencil.
 * - Both systems are solved with the same cgEnriched (standard space: VectorSparseG with StandardOperator).
 * All integrals: Gauss with sub-cells of width \f$\le 1/64\f$.
 *
 * Error measure without point evaluation: for constant coefficients the semi-orthogonal discretisation
 * is the exact Galerkin method (Lemma 1), so \f$\|u-u_h\|_a^2=a(u,u)-x^Tb\f$ for \f$V_D\f$ and for
 * \f$V_D\oplus\mathrm{span}\{g\}\f$.
 *
 * Runs serially (Poisson is applied on the fly) and with MPI.
 *
 * Usage: `./run [beta] [beta_g] [shift_g] [level_start] [level_end]`, default `100 70 0 2 9`.
 */

#include "../source/sparseEXPDE.h"
#include "../source/iterator/depthIterator.h"
#include "../source/applications/cg_method.h"
#include "../source/enrichment/enrichment.h"

#include <string>
#include <sys/time.h>


/// standard space: y = A x with Jacobi preconditioner, same interface as MatrixVectorEnriched
template<class Matrix>
struct StandardOperator {
    AdaptiveSparseGrid &grid;
    MatrixVectorHomogen &m;
    Matrix &A;
    VectorSparseG D_inv;

    StandardOperator(AdaptiveSparseGrid &grid_, MatrixVectorHomogen &m_, Matrix &A_)
            : grid(grid_), m(m_), A(A_), D_inv(grid_) {
        VectorSparseG z(grid);
        Preconditioning<Matrix> preconditioning(z, A);
        D_inv = 0.0;
        for (unsigned long k = 0; k < grid.getMaximalOccupiedSecondTable(); k++)
            if (grid.getActiveTable()[k]) D_inv.setValue(k, 1.0 / z.getValue(k));
    }

    void multiplication(VectorSparseG &x, VectorSparseG &y) {
        y = 0.0;
        m.multiplication<Matrix>(x, y, A);
    }

    void preconditioner(VectorSparseG &r, VectorSparseG &h) { h = r * D_inv; }

    AdaptiveSparseGrid &getGrid() { return grid; }
};


static double wallTime() {
    struct timeval t;
    gettimeofday(&t, 0);
    return t.tv_sec + t.tv_usec * 1e-6;
}


int main(int argc, char **argv) {

    int rank = 0;
#ifdef MY_MPI_ON
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif

    const double beta = (argc > 1) ? atof(argv[1]) : 100.0;
    const double beta_g = (argc > 2) ? atof(argv[2]) : 70.0;
    const double shift_g = (argc > 3) ? atof(argv[3]) : 0.0;
    const int level_start = (argc > 4) ? atoi(argv[4]) : 2;
    const int level_end = (argc > 5) ? atoi(argv[5]) : 9;
    const double cg_eps = 1e-10;

    double centre_u[DimensionSparseGrid], centre_g[DimensionSparseGrid];
    for (int d = 0; d < DimensionSparseGrid; d++) {
        centre_u[d] = (d == 0) ? 0.35 : 0.6;
        centre_g[d] = centre_u[d] + shift_g;
    }
    // Only ONE enrichment function: g. u is the exact solution of the test problem; it has the same type
    // only because both are peaks with value() and gradient(). u never enters the space V_D + span{g};
    // it is used for the right-hand side (f = -Lap u, so f(phi_p) = a(phi_p, u)) and for the error.
    PeakEnrichment u(beta, centre_u);      // exact solution (test problem), NOT an enrichment
    PeakEnrichment g(beta_g, centre_g);    // the enrichment function

    const GaussIntegration gauss(1, 1.0 / 64.0);

    // ---- scalars over (0,1)^D with the Poisson stencil:  a(v,w) = int grad v . grad w ----------
    // a_uu = a(u,u): needed for the error ||u - u_h||_a^2 = a(u,u) - x^T b
    // b_g  = a(u,g) = f(g): right-hand side of the enrichment row
    // (the scalars do not depend on the sparse grid; Poisson only needs some grid to be constructed)
    IndexDimension rootPoint;
    AdaptiveSparseGrid coarseGrid;
    coarseGrid.AddRecursiveSonsOfPoint(rootPoint, 1);
    Poisson poissonForm(coarseGrid);
    const double a_uu = bilinearForm(poissonForm, u, u, gauss);
    const double b_g = bilinearForm(poissonForm, u, g, gauss);

    if (rank == 0) {
        cout << "Poisson on (0,1)^" << DimensionSparseGrid << ", CG with A^+ (enriched) vs A" << endl;
        cout << "u: beta = " << beta << ",  g: beta_g = " << beta_g << ", centre shifted by " << shift_g << endl;
        cout << "a(u,u) = " << a_uu << ",  b_g = a(u,g) = " << b_g << endl << endl;
        cout << "level\tDOFS\t|e|_a/|u|_a V_D\tCG\t|e|_a/|u|_a V_D+g\tCG\talpha\t\tgain\ttime[s]" << endl;
    }

    for (int level = level_start; level <= level_end; level++) {
        IndexDimension centerPoint;
        AdaptiveSparseGrid grid;
        grid.AddRecursiveSonsOfPoint(centerPoint, level);

        MultiLevelAdaptiveSparseGrid mgrid(&grid);
#ifdef MY_MPI_ON
        MatrixVectorHomogen m(grid, mgrid, 1, 1);
#else
        MatrixVectorHomogen m(grid, mgrid, 1, 0);   // mpi_on = false: serial stencil application
#endif
        Poisson poisson(grid);

        const double t0 = wallTime();

        // load vector b_p = f(phi_p). Since f = -Lap u, f(phi_p) = a(phi_p, u), so the coupling
        // routine applied to the exact solution u gives the right-hand side. This is NOT a second
        // enrichment; in a real problem b would be assembled from f.
        VectorSparseG b(grid);
        b = 0.0;
        addCouplingVector(grid, poisson, u, gauss, b);

        // 1. standard space: A c = b
        StandardOperator<Poisson> A(grid, m, poisson);
        VectorSparseG x_std(grid);
        x_std = 0.0;
        const int it_std = cgEnriched(A, x_std, b, cg_eps);
        const double err_std = std::sqrt(std::max(a_uu - product(x_std, b), 0.0) / a_uu);

        // 2. enriched space with the enrichment function g: A^+ (c, alpha) = (b, b_g)
        MatrixVectorEnriched<Poisson, PeakEnrichment, GaussIntegration> A_plus(grid, m, poisson, g, gauss);
        EnrichedVector x_plus(grid), b_plus(grid);
        b_plus.c = b;
        b_plus.alpha = b_g;
        const int it_plus = cgEnriched(A_plus, x_plus, b_plus, cg_eps);
        const double err_plus = std::sqrt(std::max(a_uu - product(x_plus, b_plus), 0.0) / a_uu);

        const double time = wallTime() - t0;

        if (rank == 0) {
            cout << level << "\t" << grid.getDOFS()
                 << std::scientific << std::setprecision(3)
                 << "\t" << err_std << "\t\t" << it_std
                 << "\t" << err_plus << "\t\t" << it_plus
                 << "\t" << std::setprecision(6) << x_plus.alpha << "\t" << std::fixed << std::setprecision(1);
            if (err_plus > 1e-6 * err_std) cout << err_std / err_plus;
            else cout << ">1e6";
            cout << "\t" << std::setprecision(2) << time << std::defaultfloat << endl;
        }
    }

#ifdef MY_MPI_ON
    MPI_Finalize();
#endif
    return 0;
}
