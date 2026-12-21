/**
 * @file enrichment_hydrogen.cpp
 * @ingroup enrichment
 * @brief Hydrogen ground state: shifted inverse iteration on \f$V_D\f$ and on the enriched space
 *        \f$V_D\oplus\mathrm{span}\{\tilde g\}\f$, \f$\tilde g=g-I_Dg\f$, with the Slater function \f$g=e^{-\zeta|y|}\f$.
 *
 * Problem and scaling as in schroedinger_main/solve_schroedinger_hydro_simple.cpp (3D, MPI):
 * \f$-\Delta_x u+\kappa u=\lambda u\f$ on \f$[0,1]^3\f$ (physical box \f$[-s,s]^3\f$, \f$y=s(2x-1)\f$),
 * \f$\kappa=-8s/|2x-1|+\hat c\f$ (cut off at CUTCOEFF), \f$E=(\lambda-\hat c)/(8s^2)\f$, exact \f$E=-1/2\f$.
 * Default \f$\hat c=0\f$ (15th argument): LOBPCG minimises the Rayleigh quotient and needs no positive definite A;
 * only \f$\mu<\lambda_1\f$ is needed, so that the Jacobi preconditioner \f$\mathrm{diag}(A-\mu M)^{-1}\f$ (and
 * \f$A-\mu M\f$ in the inverse iteration) is positive. Without \f$\hat c\f$ the Monte Carlo integration of \f$\kappa\f$
 * does not carry the noise of \f$\hat c\int\varphi\psi\f$ into A. Earlier runs used \f$\hat c=(0.9+1)\cdot0.5\cdot8s^2=855\f$.
 * A = Poisson + StencilMC(\f$\kappa\f$) as LocalStiffnessMatricesDynamicDistribution, B = HelmHoltz (mass).
 *
 * Enrichment (README, "Accuracy": load form recommended for hydrogen):
 * - \f$A_g,B_g\f$: EnrichmentCouplingMC (load form, MC with importance sampling, same \f$\kappa\f$ as A);
 * - \f$A_{gg},B_{gg}\f$: analytic over \f$\mathbb R^3\f$ (HydrogenSlaterEnrichment::Agg/Bgg; g does not vanish on the
 *   boundary of the box);
 * - stable = 1: \f$\tilde g=g-I_Dg\f$, blocks transformed with MatrixVectorEnriched::subtractFromEnrichment(v),
 *   \f$v\f$ = prewavelet coefficients of the interpolant \f$I_Dg\f$ (same space, better conditioned).
 * Solver: Power::power_inverse_shifted, unchanged, for both spaces (EnrichedMatrixVector / EnrichedVector).
 *
 * \f$\zeta=1\f$: \f$g\f$ is the exact eigenfunction (up to the box), \f$A_g=\lambda B_g\f$ to rounding in the load form.
 *
 * Result file: all screen output is also written to library/results/
 * `<date>_<time>_enrichment_hydrogen_zeta<zeta>_<variant>.txt`, starting with the problem and methods.
 *
 * Needs MPI with at least 3 processes (2 for the matrix-vector multiplication, the rest for the local stiffness
 * matrices), e.g. `mpirun -np 4 ./run`.
 *
 * Usage: `./run [zeta] [shift] [level_start] [level_end] [cg_eps] [stable 0/1] [verbose 0/1] [mc_samples] [c_center] [subtract 0/1] [cellcoupling 0/1] [seed] [qmc 0/1] [lobpcg 0/1] [c_hat]`,
 * default `1.0 lambda_exact-0.1*8s^2 2 6 1e-12 1 0 100 1000 1 1 649454244 0 1 0` (shift mu = -270 below lambda_1 = -225 for c_hat = 0). cellcoupling = 1: A_g, B_g cell-based with the same sample
 * points as StencilMC (EnrichmentCouplingMC::assembleCellBased); 0: per hat with hat sampling. subtract = 1: singularity subtraction (SingularPart) in the
 * StencilMC centre cells and in the coupling hats at the centre (lambda_exact = -0.5*8s^2 + c_hat = -225 + c_hat).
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

static_assert(DimensionSparseGrid == 3, "enrichment_hydrogen.cpp needs '#define DimensionSparseGrid 3' in source/abbrevi.h");


// ---- problem parameters, identical to solve_schroedinger_hydro_simple.cpp ----------------------------------
const double border = 7.5;                       // s, physical box [-s,s]^3
const double CUTCOEFF = 1e4;                     // cutoff of 1/r
int mc_samples = 100;                            // StencilMC and EnrichmentCouplingMC (8th argument)
int c_center = StencilMC<double (*)(double *)>::c_center_default;   // StencilMC factor for the centre cells (9th argument)
unsigned int seed = 649454244;                   // StencilMC and EnrichmentCouplingMC (12th argument)
const double varc_factor = -8.0 * border;
const double rhs_factor = 8.0 * border * border; // 8 s^2
const double eig_exp = -0.5;                     // exact energy
double shiftvalue = 0.0;                         // operator shift c_hat (15th argument), default 0
double lambda_exact = eig_exp * rhs_factor;      // lambda for E = -1/2: 8 s^2 E + c_hat, set in main

/// energy from the discrete eigenvalue
inline double energy(double lambda) { return (lambda - shiftvalue) / rhs_factor; }

/// coefficient of the Helmholtz term, identical to solve_schroedinger_hydro_simple.cpp
double var_coeff(double *coordinates) {
    double r = 0;
    for (int i = 0; i < DimensionSparseGrid; i++) {
        double ci = 2. * coordinates[i] - 1.;
        r += ci * ci;
    }
    r = sqrt(r);
    double result = (r > 1e-15) ? min(1. / r, CUTCOEFF) : CUTCOEFF;
    return varc_factor * result + shiftvalue;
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


int main(int argc, char **argv) {

    int rank = 0;
    int num_tasks = 1;
#ifdef MY_MPI_ON
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &num_tasks);
#else
    static_assert(false, "enrichment_hydrogen.cpp needs MPI (cmake -DMPI_ON=ON)");
#endif
    if (rank != 0) cout.rdbuf(nullptr);

    const int numberMVprocesses = 2;
    const int numberLSprocesses = num_tasks - numberMVprocesses;
    if (numberLSprocesses < 1) {
        if (rank == 0) cout << "ERROR: needs at least 3 MPI processes, e.g. mpirun -np 4 ./run" << endl;
        MPI_Finalize();
        return 1;
    }

    const double zeta = (argc > 1) ? atof(argv[1]) : 1.0;
    if (argc > 15) shiftvalue = atof(argv[15]);
    lambda_exact = eig_exp * rhs_factor + shiftvalue;
    const double shift = (argc > 2) ? atof(argv[2]) : lambda_exact + 0.2 * eig_exp * rhs_factor;   // mu < lambda_1
    const int level_start = (argc > 3) ? atoi(argv[3]) : 2;
    const int level_end = (argc > 4) ? atoi(argv[4]) : 6;
    const double cg_eps = (argc > 5) ? atof(argv[5]) : 1e-12;   // inner CG: (r, P^{-1} r) < cg_eps (absolute)
    const bool stable = (argc > 6) ? atoi(argv[6]) != 0 : true;  // enrich with g - I_D g (1) or g (0)
    const bool verbose = (argc > 7) && atoi(argv[7]) != 0;
    if (argc > 8) mc_samples = atoi(argv[8]);
    if (argc > 9) c_center = atoi(argv[9]);
    const bool subtract = (argc > 10) ? atoi(argv[10]) != 0 : true;
    const bool cellCoupling = (argc > 11) ? atoi(argv[11]) != 0 : true;
    if (argc > 12) seed = static_cast<unsigned int>(atol(argv[12]));
    const bool qmc = (argc > 13) && atoi(argv[13]) != 0;   // randomised QMC (shifted Halton) in the StencilMC cells
    const bool useLobpcg = (argc > 14) ? atoi(argv[14]) != 0 : true;   // eigenvalue solver: 0 inverse iteration, 1 LOBPCG
    const double res_tol = 1e-8;                                 // LOBPCG: preconditioned residual
    SingularPart singularPart;              // kappa = varc_factor * min(1/|2x-1|, CUTCOEFF) + shiftvalue
    singularPart.enabled = subtract;
    singularPart.sigma = varc_factor;
    singularPart.beta = 2.0;
    singularPart.cut = CUTCOEFF;
    const double eps = 1e-10;                                    // outer iteration
    const int max_iterations = 50;

    HydrogenSlaterEnrichment g(border, zeta, shiftvalue);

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
        const std::string fileName = dir + "/" + stamp + "_enrichment_hydrogen_zeta" + zname.str()
                                     + (stable ? "_stable" : "_plain") + ".txt";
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
            resultFile << "# Run: mainfiles/enrichment_hydrogen.cpp, " << date << endl
                       << "# Command: " << cmd << " (" << num_tasks << " MPI processes)" << endl
                       << "#" << endl
                       << "# Problem" << endl
                       << "# - hydrogen ground state, -1/2 Lap psi - 1/|y| psi = E psi, exact E = -0.5" << endl
                       << "# - scaled to [0,1]^3 (box [-s,s]^3, s = " << border << "): -Lap_x u + kappa u = lambda u, "
                          "kappa = -8s/|2x-1| + c_hat, c_hat = " << shiftvalue
                       << (shiftvalue == 0.0 ? " (no operator shift; only mu < lambda_1 is needed)" : "")
                       << ", 1/r cut off at " << CUTCOEFF << endl
                       << "# - E = (lambda - c_hat)/(8 s^2); exact lambda = " << lambda_exact << endl
                       << "#" << endl
                       << "# Methods" << endl
                       << "# - discretisation: regular sparse grid, prewavelets, levels " << level_start << "-" << level_end
                       << "; A = Poisson + StencilMC(kappa) (Monte Carlo, " << mc_samples << " samples, seed " << seed
                       << ", x" << c_center
                       << " in the cells touching the centre, per-cell generator"
                       << (qmc ? ", RANDOMISED QMC (Halton, random shift per cell)" : ", pseudo-random MC")
                       << (subtract ? ", centre cells: singularity subtraction f(c) int s exact + bounded rest by MC"
                                    : ", centre cells: radial importance sampling")
                       << ") as LocalStiffnessMatricesDynamicDistribution, "
                          "B = HelmHoltz (mass)" << endl
                       << "# - enrichment function g = exp(-zeta |y|), zeta = " << zeta
                       << (zeta == 1.0 ? " (exact eigenfunction up to the box)" : "") << endl
                       << "# - enriched space: " << (stable
                               ? "V_D + span{g - I_D g} (stable variant; blocks transformed algebraically, "
                                 "MatrixVectorEnriched::subtractFromEnrichment, v = prewavelet coefficients of I_D g; "
                                 "start c' = v, alpha = 1)"
                               : "V_D + span{g} (start c = 0, alpha = 1)") << endl
                       << "# - coupling A_g, B_g: load form, EnrichmentCouplingMC (MC, importance sampling from the hats, "
                       << mc_samples << " samples, x10 at the centre, same kappa as A"
                       << (cellCoupling ? "; CELL-BASED with the same sample points as StencilMC (assembleCellBased)"
                                        : "; per hat, hat sampling")
                       << (subtract ? "; cells/hats at the centre: singularity subtraction (q_g/r + s) g(c) v(c) exact + bounded rest"
                                    : "")
                       << "); A_gg, B_gg analytic over R^3" << endl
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
        cout << "Hydrogen, " << (useLobpcg ? "LOBPCG" : "shifted inverse iteration")
             << " on V_D and on V_D + span{g"
             << (stable ? " - I_D g}" : "}") << ", zeta = " << zeta << endl;
        cout << "lambda_exact = " << lambda_exact << ",  lambda_g = A_gg/B_gg = " << g.rayleigh()
             << " (E_g = " << g.energy() << "),  shift = " << shift << endl << endl;
        cout << "level\tDOFS\tE_D+0.5\t\tit/cg\tE+ +0.5\t\tit/cg\tgain\t|alpha|/|x|"
                "\tt_coupling[s]\tt_iter_D[s]\tt_iter+[s]" << endl;
    }

    using Op = MatrixVectorEnriched<LocalStiffnessMatricesDynamicDistribution, HydrogenSlaterEnrichment, GaussIntegration>;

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
        stencilVarCoeff.singular = singularPart;
        stencilVarCoeff.qmc = qmc;
        if (cellCoupling && !subtract) stencilVarCoeff.radialCentre = false;   // same points as the coupling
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
        EnrichmentCouplingMC<HydrogenSlaterEnrichment, double (*)(double *)>
                coupling(grid, g, &var_coeff, mc_samples, 10, seed);
        coupling.radialCentre = false;
        coupling.singular = singularPart;
        if (cellCoupling) coupling.assembleCellBased(Ag, Bg, stencilVarCoeff);
        else coupling.assemble(Ag, Bg);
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
                 << "\t\t" << std::setprecision(2) << t_coupling << "\t\t" << t_D << "\t\t" << t_plus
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
