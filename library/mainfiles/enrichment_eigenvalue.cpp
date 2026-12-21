/**
 * @file enrichment_eigenvalue.cpp
 * @ingroup enrichment
 * @brief Example: shifted inverse iteration on the enriched space \f$V_D\oplus\mathrm{span}\{g\}\f$
 *        ("Variante 1": the solver is unchanged, only the matrix-vector multiplication knows the enrichment).
 *
 * Problem: \f$-\Delta u=\lambda u\f$ on \f$(0,1)^D\f$, \f$u=0\f$ on the boundary (any dimension, set in
 * source/abbrevi.h). Smallest eigenvalue \f$\lambda_1=D\pi^2\f$, \f$u_1=\prod_d\sin(\pi x_d)\f$.
 *
 * Per level the same Power::power_inverse_shifted is called twice:
 * 1. standard space \f$V_D\f$: MatrixVectorHomogen, VectorSparseG, stencils Poisson (A) and HelmHoltz (M);
 * 2. enriched space: EnrichedMatrixVector, EnrichedVector, and the enriched operators \f$A^+\f$, \f$B^+\f$
 *    (MatrixVectorEnriched, passed with std::ref) in place of the stencils.
 *
 * Enrichment function \f$g\f$ (first argument):
 * - `sine`: \f$g=u_1\f$, the exact eigenfunction. Expected: \f$\lambda^+=D\pi^2\f$ up to quadrature on every
 *   level, the eigenvector is (almost) pure \f$g\f$ (\f$c\approx0\f$).
 * - `peak`: PeakEnrichment \f$4^D\prod_d x_d(1-x_d)\exp(-\beta_g|x-x_0|^2)\f$, \f$x_0=(c_g,\dots,c_g)\f$.
 *   \f$\beta_g=0\f$ is the bubble \f$4^D\prod_d x_d(1-x_d)\f$ (Rayleigh quotient \f$10D\f$), an imperfect \f$g\f$.
 *
 * Checks printed per level (exact Galerkin for constant coefficients, Lemma 1):
 * \f$\lambda_1\le\lambda^+\le\min(\lambda_D,\lambda_g)\f$, with \f$\lambda_g=a(g,g)/(g,g)\f$.
 *
 * Starting vectors: \f$V_D\f$ starts from the interpolant of \f$g\f$, \f$V_D\oplus g\f$ from \f$g\f$ itself
 * (\f$c=0,\ \alpha=1\f$).
 *
 * stable = 1 (default; Stable GFEM, Babuška & Banerjee 2012): enrich with \f$\tilde g=g-I_Dg\f$ instead of \f$g\f$, where
 * \f$v=I_Dg\f$ is the sparse-grid interpolant (prewavelet coefficients). Same space, same \f$\lambda^+\f$; the blocks
 * are transformed algebraically (MatrixVectorEnriched::subtractFromEnrichment). Start: \f$c'=v,\ \alpha=1\f$ (= \f$g\f$);
 * the \f$\alpha\f$ share is reported in the coordinates of \f$g\f$, \f$c=c'-\alpha v\f$.
 *
 * Result file: everything printed on the screen is also written to library/results/
 * `<date>_<time>_enrichment_eigenvalue_<D>d_<g>_<variant>.txt`, which starts with a short list of the problem and
 * the methods used.
 *
 * Usage: `./run [sine|peak] [beta_g] [c_g] [shift] [level_start] [level_end] [verbose 0/1] [cg_eps] [stable 0/1]`,
 * default `peak 0 0.5 0.8*D*pi^2 2 8 0 1e-12 1`.
 */

#include "../source/sparseEXPDE.h"
#include "../source/iterator/depthIterator.h"
#include "../source/applications/power_method.h"
#include "../source/enrichment/enrichment.h"

#include <string>
#include <cstring>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <ctime>
#include <sys/time.h>
#include <sys/stat.h>


/// @ingroup enrichment
/// exact ground state \f$g=\prod_d\sin(\pi x_d)\f$ of \f$-\Delta\f$ on \f$(0,1)^D\f$ as enrichment function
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


/// streambuf that writes to two streambufs (screen and result file)
class TeeBuf : public std::streambuf {
public:
    TeeBuf(std::streambuf *a_, std::streambuf *b_) : a(a_), b(b_) {}

protected:
    int overflow(int c) override {
        if (c == EOF) return !EOF;
        const int ra = a->sputc(c), rb = b->sputc(c);
        return (ra == EOF || rb == EOF) ? EOF : c;
    }

    int sync() override { return (a->pubsync() == 0 && b->pubsync() == 0) ? 0 : -1; }

private:
    std::streambuf *a, *b;
};


/// library/results, derived from the location of this source file
static std::string resultsDir() {
    const std::string file(__FILE__);
    const size_t pos = file.rfind("/mainfiles/");
    return (pos == std::string::npos) ? std::string("results") : file.substr(0, pos) + "/results";
}


static double wallTime() {
    struct timeval t;
    gettimeofday(&t, 0);
    return t.tv_sec + t.tv_usec * 1e-6;
}


/// run all levels with the enrichment function \p g
template<class G>
void runLevels(const G &g, const GaussIntegration &gauss, double shift, int level_start, int level_end,
               bool verbose, int num_tasks, int rank, double cg_eps, bool stable) {

    const double eps = 1e-10;       // outer (power) iteration (also in the result file header)
    const double lambda_exact = DimensionSparseGrid * M_PI * M_PI;

    // Rayleigh quotient of g, lambda_g = a(g,g) / (g,g); independent of the sparse grid
    IndexDimension rootPoint;
    AdaptiveSparseGrid coarseGrid;
    coarseGrid.AddRecursiveSonsOfPoint(rootPoint, 1);
    Poisson poissonForm(coarseGrid);
    HelmHoltz massForm(coarseGrid);
    const double lambda_g = bilinearForm(poissonForm, g, g, gauss) / bilinearForm(massForm, g, g, gauss);

    if (rank == 0) {
        cout << "lambda_1 = D*pi^2 = " << std::setprecision(12) << lambda_exact
             << ",  lambda_g = a(g,g)/(g,g) = " << lambda_g << ",  shift = " << shift
             << std::setprecision(6) << endl << endl;
        cout << "level\tDOFS\tlambda_D-lambda_1\tit/cg\tlambda+-lambda_1\tit/cg\tgain\t|alpha|/|x|"
                "\tmin-max\tt_assembly[s]\tt_iter[s]" << endl;
    }

    for (int level = level_start; level <= level_end; level++) {
        AdaptiveSparseGrid grid;
        IndexDimension centerPoint;
        grid.AddRecursiveSonsOfPoint(centerPoint, level);
        MultiLevelAdaptiveSparseGrid mgrid(&grid);
        MatrixVectorHomogen m(grid, mgrid, true, num_tasks > 1);

        Poisson poisson(grid);  // A
        HelmHoltz mass(grid);   // M

        // ---- 1. standard space V_D, start: interpolant of g ---------------------------------
        VectorSparseG g_nodal(grid), x_std(grid);
        double xc[DimensionSparseGrid];
        for (unsigned long i = 0; i < grid.getMaximalOccupiedSecondTable(); i++) {
            IndexDimension I = grid.getIndexOfTable(i);
            for (int d = 0; d < DimensionSparseGrid; d++) xc[d] = I.coordinate(d);
            g_nodal.setValue(i, g.value(xc));
        }
        x_std = 0.0;
        calcPrewByNodal(x_std, g_nodal);
        VectorSparseG v(grid);   // v = I_D g (prewavelet coefficients), kept for the stable enrichment
        v = x_std;

        double lambda_D = 0.0, cg_D = 0.0, t_D = 0.0;
        int it_D = 0;
        Power::power_inverse_shifted<Poisson, HelmHoltz>(eps, cg_eps, shift, x_std, lambda_D, it_D, cg_D,
                                                         m, poisson, mass, true, t_D, 50, verbose);

        // ---- 2. enriched space V_D + span{g}, start: g (c = 0, alpha = 1) --------------------
        //         stable: V_D + span{g - v}, start: g = (g - v) + v, i.e. c' = v, alpha = 1
        const double t0 = wallTime();
        MatrixVectorEnriched<Poisson, G, GaussIntegration> A_plus(grid, m, poisson, g, gauss);
        MatrixVectorEnriched<HelmHoltz, G, GaussIntegration> B_plus(grid, m, mass, g, gauss);
        if (stable) {
            A_plus.subtractFromEnrichment(v);
            B_plus.subtractFromEnrichment(v);
        }
        const double t_assembly = wallTime() - t0;

        EnrichedMatrixVector m_plus;
        EnrichedVector x_plus(grid);
        if (stable) x_plus.c = v;
        else x_plus.c = 0.0;
        x_plus.alpha = 1.0;

        double lambda_plus = 0.0, cg_plus = 0.0, t_plus = 0.0;
        int it_plus = 0;
        Power::power_inverse_shifted(eps, cg_eps, shift, x_plus, lambda_plus, it_plus, cg_plus,
                                     m_plus, std::ref(A_plus), std::ref(B_plus), true, t_plus, 50, verbose);

        // ---- output -------------------------------------------------------------------------
        const double err_D = lambda_D - lambda_exact;
        const double err_plus = lambda_plus - lambda_exact;
        // alpha share in the coordinates of g (stable: c = c' - alpha v)
        EnrichedVector x_g(grid);
        x_g = x_plus;
        if (stable) x_g.c = x_plus.c - x_plus.alpha * v;
        const double alpha_share = std::abs(x_g.alpha) / std::sqrt(product(x_g, x_g));
        // lambda_1 <= lambda+ <= min(lambda_D, lambda_g), up to the outer tolerance
        const double tol = 1e-8 * lambda_exact;
        const bool minmax = (err_plus > -tol) && (lambda_plus < std::min(lambda_D, lambda_g) + tol);

        if (rank == 0) {
            cout << level << "\t" << grid.getDOFS()
                 << std::scientific << std::setprecision(3)
                 << "\t" << err_D << "\t\t" << it_D << "/" << std::fixed << std::setprecision(1) << cg_D
                 << std::scientific << std::setprecision(3)
                 << "\t" << err_plus << "\t\t" << it_plus << "/" << std::fixed << std::setprecision(1) << cg_plus
                 << "\t";
            // below 1e-12 relative, lambda+ is exact up to quadrature/rounding (it can even lie slightly below lambda_1)
            if (std::abs(err_plus) > 1e-12 * lambda_exact) cout << err_D / err_plus;
            else cout << "exact";
            cout << "\t" << std::setprecision(4) << alpha_share
                 << "\t\t" << (minmax ? "ok" : "VIOLATED")
                 << "\t" << std::setprecision(2) << t_assembly << "\t\t" << t_D + t_plus
                 << std::defaultfloat << std::setprecision(6) << endl;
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
    const double cg_eps = (argc > 8) ? atof(argv[8]) : 1e-12;   // inner CG: stop when (r, P^{-1} r) < cg_eps (absolute)
    const bool stable = (argc > 9) ? atoi(argv[9]) != 0 : true; // enrich with g - I_D g (1, default) or g (0)

    // smooth g: two Gauss sub-cells per direction; peaked g: sub-cells of width <= 1/64
    const double maxWidth = (!sine && beta_g > 0.0) ? 1.0 / 64.0 : 0.0;
    const GaussIntegration gauss(2, maxWidth);

    // ---- result file: library/results/<date>_<time>_enrichment_eigenvalue_<D>d_<g>_<variant>.txt ----------
    std::ofstream resultFile;
    TeeBuf *tee = nullptr;
    std::streambuf *screen = cout.rdbuf();
    if (rank == 0) {
        const std::string dir = resultsDir();
        mkdir(dir.c_str(), 0755);
        const std::time_t now = std::time(nullptr);
        char stamp[32], date[32];
        std::strftime(stamp, sizeof(stamp), "%Y-%m-%d_%H%M%S", std::localtime(&now));
        std::strftime(date, sizeof(date), "%Y-%m-%d %H:%M:%S", std::localtime(&now));
        std::ostringstream gname;
        if (sine) gname << "sine";
        else gname << "peak" << beta_g;
        const std::string fileName = dir + "/" + stamp + "_enrichment_eigenvalue_" + std::to_string(DimensionSparseGrid)
                                     + "d_" + gname.str() + (stable ? "_stable" : "_plain") + ".txt";
        resultFile.open(fileName);
        if (!resultFile) {
            cout << "WARNING: cannot write result file " << fileName << endl;
        } else {
            std::string cmd;
            for (int i = 0; i < argc; i++) cmd += std::string(i ? " " : "") + argv[i];
            int threads = 1;
#ifdef _OPENMP
            threads = omp_get_max_threads();
#endif
            resultFile << "# Run: mainfiles/enrichment_eigenvalue.cpp, " << date << endl
                       << "# Command: " << cmd << endl
                       << "#" << endl
                       << "# Problem" << endl
                       << "# - -Lap u = lambda u on (0,1)^" << DimensionSparseGrid << ", u = 0 on the boundary" << endl
                       << "# - smallest eigenvalue lambda_1 = D*pi^2, eigenfunction prod sin(pi x_d)" << endl
                       << "#" << endl
                       << "# Methods" << endl
                       << "# - discretisation: regular sparse grid, prewavelets, levels " << level_start << "-" << level_end
                       << "; A = Poisson stencil, M = HelmHoltz (mass), exact Galerkin for constant coefficients" << endl
                       << "# - enrichment function g: ";
            if (sine) resultFile << "prod sin(pi x_d) (exact eigenfunction)";
            else resultFile << "PeakEnrichment beta_g = " << beta_g << ", centre " << c_g
                            << (beta_g == 0.0 ? " (bubble 4^D prod x(1-x))" : "");
            resultFile << endl
                       << "# - enriched space: " << (stable
                               ? "V_D + span{g - I_D g} (stable variant; blocks transformed algebraically, "
                                 "MatrixVectorEnriched::subtractFromEnrichment; start c' = I_D g, alpha = 1)"
                               : "V_D + span{g} (start c = 0, alpha = 1)") << endl
                       << "# - coupling A_g, B_g: gradient form, GaussIntegration(2, maxWidth = " << maxWidth
                       << ") on the support cells; A_gg, B_gg: bilinearForm on UnitCube{64}" << endl
                       << "# - eigenvalue solver: Power::power_inverse_shifted (shifted inverse iteration), shift mu = "
                       << shift << ", outer eps = 1e-10, max 50 iterations; V_D starts from the interpolant I_D g" << endl
                       << "# - inner solver: PCG with Jacobi preconditioner diag(A+) - mu diag(B+), absolute stop "
                          "(r, P^-1 r) < cg_eps = " << cg_eps << endl
                       << "# - enriched operators via EnrichedMatrixVector / EnrichedVector (solver unchanged)" << endl
                       << "# - parallel: " << num_tasks << " MPI task(s), " << threads << " OpenMP thread(s)" << endl
                       << "#" << endl;
            tee = new TeeBuf(screen, resultFile.rdbuf());
            cout.rdbuf(tee);
        }
    }

    if (rank == 0) {
        cout << "-Lap u = lambda u on (0,1)^" << DimensionSparseGrid
             << ", shifted inverse iteration on V_D and on V_D + span{g}"
             << (stable ? " (stable: enrichment g - I_D g)" : "") << endl;
        if (sine) cout << "g = prod sin(pi x_d) (exact eigenfunction)" << endl;
        else cout << "g = peak, beta_g = " << beta_g << ", centre " << c_g
                  << (beta_g == 0.0 ? " (bubble 4^D prod x(1-x))" : "") << endl;
    }

    if (sine) {
        SineEnrichment g;
        runLevels(g, gauss, shift, level_start, level_end, verbose, num_tasks, rank, cg_eps, stable);
    } else {
        PeakEnrichment g(beta_g, c_g);
        runLevels(g, gauss, shift, level_start, level_end, verbose, num_tasks, rank, cg_eps, stable);
    }

    if (tee) {
        cout.flush();
        cout.rdbuf(screen);
        delete tee;
        resultFile.close();
    }

#ifdef MY_MPI_ON
    MPI_Finalize();
#endif
    return 0;
}
