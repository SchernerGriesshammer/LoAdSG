/**
 * @file lobpcg_eigenvalue.cpp
 * @brief Comparison LOBPCG vs. shifted inverse iteration for \f$-\Delta u=\lambda u\f$ on \f$(0,1)^D\f$,
 *        on \f$V_D\f$ and on the enriched space \f$V_D\oplus\mathrm{span}\{g\}\f$.
 *
 * Same setting as enrichment_eigenvalue.cpp (exact \f$\lambda_1=D\pi^2\f$); per level four runs from the
 * same start vectors (\f$V_D\f$: interpolant of \f$g\f$, enriched: \f$g\f$ itself):
 * - inverse iteration Power::power_inverse_shifted (shift \f$\sigma\f$, Jacobi-preconditioned inner CG);
 * - lobpcg (Jacobi preconditioner \f$\mathrm{diag}(A-\sigma_P M)^{-1}\f$, no inner solve).
 *
 * Columns: eigenvalue error \f$\lambda-\lambda_1\f$, iterations, number of products with A or M ("mv"),
 * wall-clock time of the solver.
 *
 * Usage: `./run [sine|peak] [beta_g] [c_g] [shift] [level_start] [level_end] [verbose 0/1] [cg_eps]
 *         [lobpcg_res_tol] [precond_shift] [enriched 0-3]`,
 * default `peak 0 0.5 0.8*D*pi^2 2 8 0 1e-14 1e-8 0 3`; enriched: 0 only V_D, 1 + g, 2 + g~ = g - I_D g (stable), 3 both.
 */

#include "../source/sparseEXPDE.h"
#include "../source/iterator/depthIterator.h"
#include "../source/applications/power_method.h"
#include "../source/applications/lobpcg.h"
#include "../source/enrichment/enrichment.h"

#include <string>
#include <cstring>
#include <iomanip>
#include <sys/time.h>


/// exact ground state \f$g=\prod_d\sin(\pi x_d)\f$ as enrichment function (as in enrichment_eigenvalue.cpp)
struct SineEnrichment {
    double value(const double *x) const {
        double v = 1.0;
        for (int d = 0; d < DimensionSparseGrid; d++) v *= std::sin(M_PI * x[d]);
        return v;
    }

    void gradient(const double *x, double *grad) const {
        for (int d = 0; d < DimensionSparseGrid; d++) {
            double rest = 1.0;
            for (int e = 0; e < DimensionSparseGrid; e++) if (e != d) rest *= std::sin(M_PI * x[e]);
            grad[d] = M_PI * std::cos(M_PI * x[d]) * rest;
        }
    }

    double minusLaplace(const double *x) const { return DimensionSparseGrid * M_PI * M_PI * value(x); }
};


/// products with A or M of Power::power_inverse_shifted (shift != 0): per outer iteration
/// 1 (y = M x) + 2 (initial CG residual) + 2 per CG iteration + 2 (Rayleigh quotient); plus 2 at the start
static double mvInverse(int it, double avg_cg) { return 2.0 + it * (5.0 + 2.0 * avg_cg); }

/// products with A or M of lobpcg: 2 at the start, 2 per iteration (A w, M w)
static double mvLobpcg(int it) { return 2.0 + 2.0 * it; }


template<class G>
void runLevels(const G &g, const GaussIntegration &gauss, double shift, int level_start, int level_end,
               bool verbose, int num_tasks, int rank, double cg_eps, double res_tol, double precond_shift, int enriched) {

    const double eps = 1e-10;
    const double lambda_exact = DimensionSparseGrid * M_PI * M_PI;

    if (rank == 0) {
        cout << "lambda_1 = D*pi^2 = " << std::setprecision(12) << lambda_exact << ",  shift (inverse) = " << shift
             << ",  precond_shift (LOBPCG) = " << precond_shift << ",  cg_eps = " << cg_eps
             << ",  res_tol = " << res_tol << std::setprecision(6) << endl << endl;
        cout << "space\tlevel\tDOFS\t| inverse: err\tit\tcg/it\tmv\tt[s]\t| LOBPCG: err\tit\tmv\tt[s]\tres\t| speedup"
             << endl;
    }

    for (int level = level_start; level <= level_end; level++) {
        AdaptiveSparseGrid grid;
        IndexDimension centerPoint;
        grid.AddRecursiveSonsOfPoint(centerPoint, level);
        MultiLevelAdaptiveSparseGrid mgrid(&grid);
        MatrixVectorHomogen m(grid, mgrid, true, num_tasks > 1);

        Poisson poisson(grid);
        HelmHoltz mass(grid);

        // start vector V_D: interpolant of g
        VectorSparseG g_nodal(grid), x0(grid);
        double xc[DimensionSparseGrid];
        for (unsigned long i = 0; i < grid.getMaximalOccupiedSecondTable(); i++) {
            IndexDimension I = grid.getIndexOfTable(i);
            for (int d = 0; d < DimensionSparseGrid; d++) xc[d] = I.coordinate(d);
            g_nodal.setValue(i, g.value(xc));
        }
        x0 = 0.0;
        calcPrewByNodal(x0, g_nodal);

        auto printRow = [&](const char *space, double l_inv, int it_inv, double cg_inv, double t_inv,
                            double l_lob, int it_lob, double t_lob, double res_lob, bool conv) {
            if (rank != 0) return;
            cout << space << "\t" << level << "\t" << grid.getDOFS()
                 << std::scientific << std::setprecision(3)
                 << "\t| " << l_inv - lambda_exact << "\t" << it_inv
                 << "\t" << std::fixed << std::setprecision(1) << cg_inv
                 << "\t" << std::setprecision(0) << mvInverse(it_inv, cg_inv)
                 << "\t" << std::scientific << std::setprecision(2) << t_inv
                 << "\t| " << std::setprecision(3) << l_lob - lambda_exact << "\t" << it_lob << (conv ? "" : "!")
                 << "\t" << std::fixed << std::setprecision(0) << mvLobpcg(it_lob)
                 << "\t" << std::scientific << std::setprecision(2) << t_lob
                 << "\t" << res_lob
                 << "\t| " << std::fixed << std::setprecision(2) << t_inv / t_lob
                 << std::defaultfloat << std::setprecision(6) << endl;
        };

        // ---- V_D ----
        {
            VectorSparseG x(grid);
            double l_inv = 0, cg_inv = 0, t_inv = 0, l_lob = 0, t_lob = 0, res_lob = 0;
            int it_inv = 0, it_lob = 0;

            x = x0;
            Power::power_inverse_shifted<Poisson, HelmHoltz>(eps, cg_eps, shift, x, l_inv, it_inv, cg_inv,
                                                             m, poisson, mass, true, t_inv, 50, verbose);
            x = x0;
            bool conv = lobpcg<Poisson, HelmHoltz>(eps, res_tol, x, l_lob, it_lob, m, poisson, mass, true, t_lob,
                                                   precond_shift, 500, verbose, &res_lob);
            printRow("V_D", l_inv, it_inv, cg_inv, t_inv, l_lob, it_lob, t_lob, res_lob, conv);
        }

        // ---- V_D + span{g} (variant 0) and stable V_D + span{g - I_D g} (variant 1) ----
        for (int stable = 0; stable <= 1; stable++) {
            if (!(enriched & (1 << stable))) continue;
            MatrixVectorEnriched<Poisson, G, GaussIntegration> A_plus(grid, m, poisson, g, gauss);
            MatrixVectorEnriched<HelmHoltz, G, GaussIntegration> B_plus(grid, m, mass, g, gauss);
            if (stable) {                       // g~ = g - v, v = I_D g = x0
                A_plus.subtractFromEnrichment(x0);
                B_plus.subtractFromEnrichment(x0);
            }
            EnrichedMatrixVector m_plus;
            EnrichedVector x(grid);

            double l_inv = 0, cg_inv = 0, t_inv = 0, l_lob = 0, t_lob = 0, res_lob = 0;
            int it_inv = 0, it_lob = 0;

            // start: g, i.e. (c, alpha) = (0, 1), stable: (c', alpha) = (v, 1)
            auto start = [&]() {
                if (stable) x.c = x0;
                else x.c = 0.0;
                x.alpha = 1.0;
            };
            start();
            Power::power_inverse_shifted(eps, cg_eps, shift, x, l_inv, it_inv, cg_inv,
                                         m_plus, std::ref(A_plus), std::ref(B_plus), true, t_inv, 50, verbose);
            start();
            bool conv = lobpcg(eps, res_tol, x, l_lob, it_lob, m_plus, std::ref(A_plus), std::ref(B_plus), true,
                               t_lob, precond_shift, 500, verbose, &res_lob);
            printRow(stable ? "V_D+g~" : "V_D+g", l_inv, it_inv, cg_inv, t_inv, l_lob, it_lob, t_lob, res_lob, conv);
        }
    }
}


int main(int argc, char **argv) {

    int rank = 0;
    int num_tasks = 1;
#ifdef MY_MPI_ON
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &num_tasks);
#endif
    if (rank != 0) cout.rdbuf(nullptr);

    const bool sine = (argc > 1) && std::strcmp(argv[1], "sine") == 0;
    const double beta_g = (argc > 2) ? atof(argv[2]) : 0.0;
    const double c_g = (argc > 3) ? atof(argv[3]) : 0.5;
    const double shift = (argc > 4) ? atof(argv[4]) : 0.8 * DimensionSparseGrid * M_PI * M_PI;
    const int level_start = (argc > 5) ? atoi(argv[5]) : 2;
    const int level_end = (argc > 6) ? atoi(argv[6]) : 8;
    const bool verbose = (argc > 7) && atoi(argv[7]) != 0;
    const double cg_eps = (argc > 8) ? atof(argv[8]) : 1e-14;
    const double res_tol = (argc > 9) ? atof(argv[9]) : 1e-8;
    const double precond_shift = (argc > 10) ? atof(argv[10]) : 0.0;
    const int enriched = (argc > 11) ? atoi(argv[11]) : 3;  // bit 0: V_D+g, bit 1: V_D+g~ (stable)

    const GaussIntegration gauss(2, (!sine && beta_g > 0.0) ? 1.0 / 64.0 : 0.0);

    if (rank == 0) {
        cout << "-Lap u = lambda u on (0,1)^" << DimensionSparseGrid
             << ", LOBPCG vs. shifted inverse iteration on V_D and on V_D + span{g}" << endl;
        if (sine) cout << "g = prod sin(pi x_d) (exact eigenfunction)" << endl;
        else cout << "g = peak, beta_g = " << beta_g << ", centre " << c_g
                  << (beta_g == 0.0 ? " (bubble 4^D prod x(1-x))" : "") << endl;
    }

    if (sine) {
        SineEnrichment g;
        runLevels(g, gauss, shift, level_start, level_end, verbose, num_tasks, rank, cg_eps, res_tol, precond_shift, enriched);
    } else {
        PeakEnrichment g(beta_g, c_g);
        runLevels(g, gauss, shift, level_start, level_end, verbose, num_tasks, rank, cg_eps, res_tol, precond_shift, enriched);
    }

#ifdef MY_MPI_ON
    MPI_Finalize();
#endif
    return 0;
}
