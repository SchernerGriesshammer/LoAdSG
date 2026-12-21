/**
 * @file enrichment_helium.cpp
 * @ingroup enrichment
 * @brief Helium ground state (6D, two electrons): eigenvalue problem on \f$V_D\f$ and on the enriched space
 *        \f$V_D\oplus\mathrm{span}\{\tilde g\}\f$, \f$\tilde g=g-I_Dg\f$, with the product of Slater orbitals
 *        \f$g=e^{-\zeta(|y_1|+|y_2|)}\f$ (HeliumSlaterEnrichment).
 *
 * Hamiltonian (atomic units, nucleus Z = 2 fixed at the origin, no symmetry imposed):
 * \f$H=-\frac12\Delta_{y_1}-\frac12\Delta_{y_2}-\frac2{|y_1|}-\frac2{|y_2|}+\frac1{|y_1-y_2|}\f$,
 * reference energy \f$E=-2.903724377\f$ (Pekeris / Drake).
 *
 * Scaling as in matrix_schroedinger_6d.cpp: box \f$[-s,s]^6\f$, \f$y_i=s(2x_i-1)\f$, multiplied by \f$8s^2\f$:
 * \f$-\Delta_x u+\kappa u=\lambda u\f$ on \f$[0,1]^6\f$ with
 * \f$\kappa=-16s/|2x_1-1|-16s/|2x_2-1|+4s/|x_1-x_2|+\hat c\f$ (each 1/r cut off at CUTCOEFF), \f$E=(\lambda-\hat c)/(8s^2)\f$.
 * Default \f$\hat c=0\f$: neither solver needs a positive definite A. LOBPCG minimises the Rayleigh quotient and
 * the inverse iteration solves with \f$A-\mu M\f$; both only need \f$\mu<\lambda_1\f$, then \f$A-\mu M\f$ and its
 * diagonal (Jacobi preconditioner) are positive. Without \f$\hat c\f$ the Monte Carlo integration of
 * \f$\kappa\f$ does not carry the noise of the large constant \f$\hat c\int\varphi\psi\f$ into A.
 * A = Poisson + StencilMC(\f$\kappa\f$) as LocalStiffnessMatricesDynamicDistribution, B = HelmHoltz (mass).
 *
 * Enrichment as in enrichment_hydrogen.cpp:
 * - \f$A_g,B_g\f$: load form \f$\int(-\Delta g+\kappa g)v\f$, cell-based with the same sample points as StencilMC
 *   (EnrichmentCouplingMC::assembleCellBased); default randomised QMC (shifted Halton). No singularity subtraction:
 *   in 6D the singularities lie on the 3D planes \f$x_1=c\f$, \f$x_2=c\f$, \f$x_1=x_2\f$, SingularPart handles only a point in 3D.
 * - \f$A_{gg},B_{gg}\f$: analytic over \f$\mathbb R^6\f$ (HeliumSlaterEnrichment::Agg/Bgg).
 * - stable = 1: \f$\tilde g=g-I_Dg\f$ via MatrixVectorEnriched::subtractFromEnrichment(v).
 * Eigenvalue solver: Power::power_inverse_shifted or LOBPCG, inner/preconditioner Jacobi.
 *
 * Result file: all screen output is also written to library/results/
 * `<date>_<time>_enrichment_helium_zeta<zeta>_<variant>.txt`, starting with the problem and methods.
 *
 * Needs '#define DimensionSparseGrid 6' (separate build copy of source/), MPI with at least mv_procs + 1 processes.
 *
 * Usage: `./run [zeta] [shift] [level_start] [level_end] [cg_eps] [stable 0/1] [verbose 0/1] [mc_samples] [c_center]
 *         [qmc 0/1] [lobpcg 0/1] [seed] [c_hat] [mv_procs]`,
 * default `1.6875 1.2*8s^2*E_ref 2 4 1e-12 1 0 100 1000 1 0 649454244 0 2` (mu = lambda_ref - 0.2*8s^2|E_ref|).
 */

#include "../source/sparseEXPDE.h"
#include "../source/iterator/depthIterator.h"
#include "../source/applications/power_method.h"
#include "../source/applications/lobpcg.h"
#include "../source/enrichment/enrichment.h"

#include <string>
#include <cstring>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <ctime>
#include <sys/time.h>
#include <sys/stat.h>

static_assert(DimensionSparseGrid == 6, "enrichment_helium.cpp needs '#define DimensionSparseGrid 6' in source/abbrevi.h");


// ---- problem parameters (scaling as in matrix_schroedinger_6d.cpp) -----------------------------------------
const double border = 7.5;                       // s, physical box [-s,s]^6
const double CUTCOEFF = 1e4;                     // cutoff of each 1/r
int mc_samples = 100;                            // StencilMC and EnrichmentCouplingMC (8th argument)
int c_center = StencilMC<double (*)(double *)>::c_center_default;   // factor for the cells touching (1/2,...,1/2)
unsigned int seed = 649454244;                   // StencilMC sample points (12th argument)
const double rhs_factor = 8.0 * border * border; // 8 s^2
const double eig_exp = -2.903724377;             // reference energy of helium (infinite nuclear mass)
double shiftvalue = 0.0;                         // c_hat (13th argument), default 0
double lambda_exact = 0.0;                       // reference lambda = 8 s^2 E_ref + c_hat

/// energy from the discrete eigenvalue
inline double energy(double lambda) { return (lambda - shiftvalue) / rhs_factor; }

/// min(1/|2 x_i - 1|, CUTCOEFF) for electron i
static inline double invCore(const double *x, int i) {
    double r = 0.0;
    for (int d = 3 * i; d < 3 * i + 3; d++) {
        const double c = 2.0 * x[d] - 1.0;
        r += c * c;
    }
    r = sqrt(r);
    return (r > 1e-15) ? min(1.0 / r, CUTCOEFF) : CUTCOEFF;
}

/// min(1/|x_1 - x_2|, CUTCOEFF)
static inline double invElectrons(const double *x) {
    double r = 0.0;
    for (int d = 0; d < 3; d++) {
        const double c = x[d] - x[d + 3];
        r += c * c;
    }
    r = sqrt(r);
    return (r > 1e-15) ? min(1.0 / r, CUTCOEFF) : CUTCOEFF;
}

/// coefficient of the Helmholtz term: kappa = 8 s^2 (-2/|y_1| - 2/|y_2| + 1/|y_1 - y_2|) + c_hat
double var_coeff(double *coordinates) {
    return -16.0 * border * (invCore(coordinates, 0) + invCore(coordinates, 1))
           + 4.0 * border * invElectrons(coordinates) + shiftvalue;
}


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

/// library/results, derived from the location of this source file. The 6D build compiles a copy of source/ and
/// mainfiles/ inside library/ (e.g. library/build_enrichment_helium/src/mainfiles/), so the outermost "/library/" of
/// the path is used first; the results still land in library/results.
static std::string resultsDir() {
    const std::string file(__FILE__);
    const size_t lib = file.find("/library/");
    if (lib != std::string::npos) return file.substr(0, lib) + "/library/results";
    const size_t pos = file.rfind("/mainfiles/");
    return (pos == std::string::npos) ? std::string("results") : file.substr(0, pos) + "/results";
}

static double wallTime() {
    struct timeval t;
    gettimeofday(&t, 0);
    return t.tv_sec + t.tv_usec * 1e-6;
}


int main(int argc, char **argv) {

    int rank = 0;
    int num_tasks = 1;
#ifdef MY_MPI_ON
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &num_tasks);
#else
    static_assert(false, "enrichment_helium.cpp needs MPI (cmake -DMPI_ON=ON)");
#endif
    if (rank != 0) cout.rdbuf(nullptr);

    if (argc > 13) shiftvalue = atof(argv[13]);
    lambda_exact = rhs_factor * eig_exp + shiftvalue;

    const int numberMVprocesses = (argc > 14) ? atoi(argv[14]) : 2;
    const int numberLSprocesses = num_tasks - numberMVprocesses;
    if (numberLSprocesses < 1 || numberMVprocesses < 1) {
        if (rank == 0) cout << "ERROR: needs at least mv_procs + 1 MPI processes (mv_procs = " << numberMVprocesses
                            << "), e.g. mpirun -np 4 ./run" << endl;
        MPI_Finalize();
        return 1;
    }

    const double zeta = (argc > 1) ? atof(argv[1]) : 27.0 / 16.0;
    const double shift = (argc > 2) ? atof(argv[2]) : lambda_exact + 0.2 * rhs_factor * eig_exp;   // mu < lambda_1
    const int level_start = (argc > 3) ? atoi(argv[3]) : 2;
    const int level_end = (argc > 4) ? atoi(argv[4]) : 4;
    const double cg_eps = (argc > 5) ? atof(argv[5]) : 1e-12;   // inner CG: (r, P^{-1} r) < cg_eps (absolute)
    const bool stable = (argc > 6) ? atoi(argv[6]) != 0 : true;  // enrich with g - I_D g (1) or g (0)
    const bool verbose = (argc > 7) && atoi(argv[7]) != 0;
    if (argc > 8) mc_samples = atoi(argv[8]);
    if (argc > 9) c_center = atoi(argv[9]);
    const bool qmc = (argc > 10) ? atoi(argv[10]) != 0 : true;  // randomised QMC (shifted Halton) in the StencilMC cells
    const bool useLobpcg = (argc > 11) && atoi(argv[11]) != 0;  // eigenvalue solver: 0 inverse iteration, 1 LOBPCG
    if (argc > 12) seed = static_cast<unsigned int>(atol(argv[12]));
    const double res_tol = 1e-8;                                 // LOBPCG: preconditioned residual
    const double eps = 1e-10;                                    // outer iteration
    const int max_iterations = 50;

    HeliumSlaterEnrichment g(border, zeta, shiftvalue);

    // ---- result file ------------------------------------------------------------------------------------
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
        std::ostringstream zname;
        zname << zeta;
        const std::string fileName = dir + "/" + stamp + "_enrichment_helium_zeta" + zname.str()
                                     + (stable ? "_stable" : "_plain") + (useLobpcg ? "_lobpcg" : "_inviter") + ".txt";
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
            resultFile << "# Run: mainfiles/enrichment_helium.cpp, " << date << endl
                       << "# Command: " << cmd << " (" << num_tasks << " MPI processes)" << endl
                       << "#" << endl
                       << "# Problem" << endl
                       << "# - helium ground state (6D, two electrons, nucleus Z = 2 at the origin, no symmetry imposed),"
                          " -1/2 Lap_1 - 1/2 Lap_2 - 2/|y1| - 2/|y2| + 1/|y1-y2|, reference E = " << std::setprecision(10)
                       << eig_exp << std::setprecision(6) << endl
                       << "# - scaled to [0,1]^6 (box [-s,s]^6, s = " << border << "): -Lap_x u + kappa u = lambda u, "
                          "kappa = -16s/|2x1-1| - 16s/|2x2-1| + 4s/|x1-x2| + c_hat, each 1/r cut off at " << CUTCOEFF << endl
                       << "# - c_hat = " << shiftvalue << (shiftvalue == 0.0 ? " (no operator shift; only mu < lambda_1 is needed)" : "")
                       << "; E = (lambda - c_hat)/(8 s^2); reference lambda = " << lambda_exact << endl
                       << "#" << endl
                       << "# Methods" << endl
                       << "# - discretisation: regular sparse grid, prewavelets, levels " << level_start << "-" << level_end
                       << "; A = Poisson + StencilMC(kappa) (" << mc_samples << " samples, seed " << seed
                       << ", x" << c_center << " in the cells touching (1/2,...,1/2), per-cell generator"
                       << (qmc ? ", RANDOMISED QMC (Halton, random shift per cell)" : ", pseudo-random MC")
                       << ", uniform in all cells, no singularity subtraction) as LocalStiffnessMatricesDynamicDistribution, "
                          "B = HelmHoltz (mass)" << endl
                       << "# - enrichment function g = exp(-zeta (|y1| + |y2|)), zeta = " << zeta
                       << " (E_g = zeta^2 - 27 zeta/8 = " << g.energy() << "; no electron-electron cusp)" << endl
                       << "# - enriched space: " << (stable
                               ? "V_D + span{g - I_D g} (stable variant; blocks transformed algebraically, "
                                 "MatrixVectorEnriched::subtractFromEnrichment, v = prewavelet coefficients of I_D g; "
                                 "start c' = v, alpha = 1)"
                               : "V_D + span{g} (start c = 0, alpha = 1)") << endl
                       << "# - coupling A_g, B_g: load form (-Lap g + kappa g, v), CELL-BASED with the same sample points as "
                          "StencilMC (EnrichmentCouplingMC::assembleCellBased); A_gg, B_gg analytic over R^6" << endl
                       << (useLobpcg ? "# - eigenvalue solver: LOBPCG (lobpcg.h, block size 1, Jacobi diag(A - mu B)^-1, res_tol = 1e-8), mu = "
                                     : "# - eigenvalue solver: Power::power_inverse_shifted (shifted inverse iteration), shift mu = ")
                       << shift << ", outer eps = " << eps << ", max " << max_iterations
                       << " iterations; V_D starts from the interpolant I_D g" << endl
                       << "# - inner solver: PCG with Jacobi preconditioner diag(A+) - mu diag(B+), absolute stop "
                          "(r, P^-1 r) < cg_eps = " << cg_eps << endl
                       << "# - enriched operators via EnrichedMatrixVector / EnrichedVector (solver unchanged)" << endl
                       << "# - parallel: " << num_tasks << " MPI processes (" << numberMVprocesses << " matrix-vector, "
                       << numberLSprocesses << " local stiffness matrices), " << threads << " OpenMP thread(s)" << endl
                       << "#" << endl;
            tee = new TeeBuf(screen, resultFile.rdbuf());
            cout.rdbuf(tee);
        }
    }

    if (rank == 0) {
        cout << "Helium (6D), " << (useLobpcg ? "LOBPCG" : "shifted inverse iteration")
             << " on V_D and on V_D + span{g" << (stable ? " - I_D g}" : "}") << ", zeta = " << zeta << endl;
        cout << "lambda_ref = " << lambda_exact << ",  lambda_g = A_gg/B_gg = " << g.rayleigh()
             << " (E_g = " << g.energy() << "),  shift = " << shift << endl << endl;
        cout << "level\tDOFS\tE_D-E_ref\tit/cg\tE+ -E_ref\tit/cg\tgain\t|alpha|/|x|\tE+"
                "\t\tt_coupling[s]\tt_iter_D[s]\tt_iter+[s]" << endl;
    }

    using Op = MatrixVectorEnriched<LocalStiffnessMatricesDynamicDistribution, HeliumSlaterEnrichment, GaussIntegration>;

    for (int level = level_start; level <= level_end; level++) {
        IndexDimension centerPoint;
        AdaptiveSparseGrid grid;
        grid.AddRecursiveSonsOfPoint(centerPoint, level);
        MultiLevelAdaptiveSparseGrid mgrid(&grid);
        MatrixVectorHomogen m(grid, mgrid, 1, 1);

        Poisson poisson(grid);
        HelmHoltz helm_holtz(grid);
        StencilMC<double (*)(double *)> stencilVarCoeff(grid, &var_coeff, mc_samples, seed);
        stencilVarCoeff.c_center = c_center;
        stencilVarCoeff.qmc = qmc;
        stencilVarCoeff.radialCentre = false;   // uniform points everywhere, the same as in the cell-based coupling
        LocalStiffnessMatricesDynamicDistribution lhs(grid, stencilVarCoeff, numberLSprocesses);
        lhs.addStencil(poisson);
        LocalStiffnessMatricesDynamicDistribution rhs(grid, helm_holtz, numberLSprocesses);

        // v = I_D g (prewavelet coefficients); start vector of V_D and shift of the enrichment
        VectorSparseG g_nodal(grid), v(grid), x_std(grid);
        double xc[DimensionSparseGrid];
        for (unsigned long i = 0; i < grid.getMaximalOccupiedSecondTable(); i++) {
            IndexDimension I = grid.getIndexOfTable(i);
            for (int d = 0; d < DimensionSparseGrid; d++) xc[d] = I.coordinate(d);
            g_nodal.setValue(i, g.value(xc));
        }
        v = 0.0;
        calcPrewByNodal(v, g_nodal);

        // ---- 1. standard space V_D ----------------------------------------------------------------------
        x_std = v;
        double lambda_D = 0.0, cg_D = 0.0, t_D = 0.0;
        int it_D = 0;
        if (useLobpcg) {
            lobpcg<LocalStiffnessMatricesDynamicDistribution, LocalStiffnessMatricesDynamicDistribution>(
                    eps, res_tol, x_std, lambda_D, it_D, m, lhs, rhs, true, t_D, shift, 500, verbose);
        } else {
            Power::power_inverse_shifted<LocalStiffnessMatricesDynamicDistribution, LocalStiffnessMatricesDynamicDistribution>(
                    eps, cg_eps, shift, x_std, lambda_D, it_D, cg_D, m, lhs, rhs, true, t_D, max_iterations, verbose);
        }

        // ---- 2. enriched space --------------------------------------------------------------------------
        const double t0 = wallTime();
        VectorSparseG Ag(grid), Bg(grid);
        EnrichmentCouplingMC<HeliumSlaterEnrichment, double (*)(double *)>
                coupling(grid, g, &var_coeff, mc_samples, 10, seed);
        coupling.radialCentre = false;
        coupling.assembleCellBased(Ag, Bg, stencilVarCoeff);
        Op A_plus(grid, m, lhs, g, GaussIntegration(), Op::GivenCoupling{}, Ag, g.Agg());
        Op B_plus(grid, m, rhs, g, GaussIntegration(), Op::GivenCoupling{}, Bg, g.Bgg());
        if (stable) {
            A_plus.subtractFromEnrichment(v);
            B_plus.subtractFromEnrichment(v);
        }
        const double t_coupling = wallTime() - t0;

        EnrichedMatrixVector m_plus;
        EnrichedVector x_plus(grid);
        if (stable) x_plus.c = v;      // g = (g - v) + v
        else x_plus.c = 0.0;
        x_plus.alpha = 1.0;

        double lambda_plus = 0.0, cg_plus = 0.0, t_plus = 0.0;
        int it_plus = 0;
        if (useLobpcg) {
            lobpcg(eps, res_tol, x_plus, lambda_plus, it_plus, m_plus, std::ref(A_plus), std::ref(B_plus), true, t_plus,
                   shift, 500, verbose);
        } else {
            Power::power_inverse_shifted(eps, cg_eps, shift, x_plus, lambda_plus, it_plus, cg_plus,
                                         m_plus, std::ref(A_plus), std::ref(B_plus), true, t_plus, max_iterations, verbose);
        }

        // ---- output -------------------------------------------------------------------------------------
        const double err_D = energy(lambda_D) - eig_exp;
        const double err_plus = energy(lambda_plus) - eig_exp;
        EnrichedVector x_g(grid);      // coordinates of g: c = c' - alpha v
        x_g = x_plus;
        if (stable) x_g.c = x_plus.c - x_plus.alpha * v;
        const double alpha_share = std::abs(x_g.alpha) / std::sqrt(product(x_g, x_g));

        if (rank == 0) {
            cout << level << "\t" << grid.getDOFS()
                 << std::scientific << std::setprecision(3)
                 << "\t" << err_D << "\t" << it_D << "/" << std::fixed << std::setprecision(1) << cg_D
                 << std::scientific << std::setprecision(3)
                 << "\t" << err_plus << "\t" << it_plus << "/" << std::fixed << std::setprecision(1) << cg_plus
                 << "\t";
            if (std::abs(err_plus) > 1e-14) cout << std::setprecision(1) << std::abs(err_D / err_plus);
            else cout << "exact";
            cout << "\t" << std::setprecision(4) << alpha_share
                 << "\t\t" << std::setprecision(8) << energy(lambda_plus)
                 << "\t" << std::setprecision(2) << t_coupling << "\t\t" << t_D << "\t\t" << t_plus
                 << std::defaultfloat << std::setprecision(6) << endl;
        }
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
