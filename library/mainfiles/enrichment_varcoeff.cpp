/**
 * @file enrichment_varcoeff.cpp
 * @ingroup enrichment
 * @brief Separation test for the enriched inverse iteration: smooth variable coefficient, all integrals exact
 *        (no Monte Carlo, no singularity).
 *
 * Problem: \f$-\Delta u+\kappa u=\lambda u\f$ on \f$(0,1)^D\f$, \f$u=0\f$ on the boundary,
 * \f$\kappa(x)=\prod_d(1-x_d^2)\f$ (smooth, separable, positive).
 * - V_D block: Poisson + VariableCoefficientMass (analytic cell integrals of \f$\kappa\f$, semi-orthogonal form
 *   a^so) as LocalStiffnessMatricesDynamicDistribution; B = HelmHoltz (mass).
 * - Coupling A_g, B_g and A_gg, B_gg: gradient form with GaussIntegration (exact for these polynomial integrands),
 *   stencils Poisson + KappaForm (\f$\kappa\varphi g\f$), HelmHoltz.
 * - g = bubble \f$4^D\prod_d x_d(1-x_d)\f$ (PeakEnrichment, beta = 0); stable variant \f$\tilde g=g-I_Dg\f$.
 *
 * Without quadrature noise only a^so with variable coefficient and the mix "a^so block + exact coupling" remain:
 * clean O(h^2) with \f$\tilde g\f$ means the hydrogen floor comes from the quadrature; a floor here means a^so /
 * the block mix. Reference eigenvalue: V_D + span{g~} on level_ref.
 *
 * Diagnostics per level (consistency of the blocks): \f$v^TAv/A_{gg}-1\f$ and \f$v^TA_g/A_{gg}-1\f$ with
 * \f$v=I_Dg\f$; both must tend to 0 (checks the normalisation of VariableCoefficientMass against the coupling).
 *
 * Needs MPI with at least 3 processes (local stiffness matrices), e.g. `mpirun -np 4 ./run`.
 * Usage: `./run [shift] [level_start] [level_end] [level_ref] [cg_eps] [exact|mc] [mc_samples]`,
 * default `0.8*D*pi^2 2 8 level_end+2 1e-14 exact 100`. With `mc` the kappa block uses StencilMC on the comparison
 * levels (reference stays exact), to see the effect of the quadrature alone.
 * Result file: library/results/<date>_<time>_enrichment_varcoeff_<D>d.txt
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
#include <vector>
#include <ctime>
#include <sys/time.h>
#include <sys/stat.h>


/// coefficient kappa(x) = prod_d (1 - x_d^2), the same as in VariableCoefficientMass
inline double kappaValue(const double *x) {
    double k = 1.0;
    for (int d = 0; d < DimensionSparseGrid; d++) k *= 1.0 - x[d] * x[d];
    return k;
}

/// kappa for StencilMC (signature double(double*))
double kappaMC(double *x) { return kappaValue(x); }

/// quadrature of the kappa block of A: false = VariableCoefficientMass (exact), true = StencilMC (Monte Carlo)
bool useMC = false;
int mcSamples = 100;
const unsigned int mcSeed = 649454244;

/// kappa part of the bilinear form for the coupling (gradient form): kappa * v * w
struct KappaForm {
    template<class Phi, class G>
    double enrich_integrand(const Phi &phi, const G &g, double *x) { return kappaValue(x) * phi.value(x) * g.value(x); }

    template<class V, class W>
    double enrich_integrand_pair(const V &v, const W &w, double *x) { return kappaValue(x) * v.value(x) * w.value(x); }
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


struct LevelResult {
    int level;
    long dofs;
    double lambda_D, lambda_g, lambda_gt;
    int it_D, it_g, it_gt;
    double cg_D, cg_g, cg_gt;
    double diag_vAv, diag_vAg;
};

using LSM = LocalStiffnessMatricesDynamicDistribution;
using Op = MatrixVectorEnriched<LSM, PeakEnrichment, GaussIntegration>;
using OpB = MatrixVectorEnriched<LSM, PeakEnrichment, GaussIntegration>;

/// solve one level: V_D, V_D + g, V_D + g~
LevelResult solveLevel(int level, double shift, double cg_eps, int numberLSprocesses, bool onlyStable, bool mc) {
    const double eps = 1e-12;
    const int max_iterations = 100;
    LevelResult res{};
    res.level = level;

    IndexDimension centerPoint;
    AdaptiveSparseGrid grid;
    grid.AddRecursiveSonsOfPoint(centerPoint, level);
    MultiLevelAdaptiveSparseGrid mgrid(&grid);
    MatrixVectorHomogen m(grid, mgrid, 1, 1);
    res.dofs = grid.getDOFS();

    Poisson poisson(grid);
    HelmHoltz mass(grid);
    VariableCoefficientMass vcm(grid);
    StencilMC<double (*)(double *)> stencilMC(grid, &kappaMC, mcSamples, mcSeed);
    stencilMC.c_center = 1;            // smooth kappa: plain uniform MC everywhere
    stencilMC.radialCentre = false;
    LSM lhs(grid, mc ? static_cast<StencilTemplate &>(stencilMC) : static_cast<StencilTemplate &>(vcm), numberLSprocesses);
    lhs.addStencil(poisson);
    LSM rhs(grid, mass, numberLSprocesses);
    KappaForm kappaForm;

    PeakEnrichment g(0.0, 0.5);                    // bubble 4^D prod x(1-x)
    const GaussIntegration gauss(1);               // exact for the polynomial integrands per cell

    VectorSparseG g_nodal(grid), v(grid);
    double xc[DimensionSparseGrid];
    for (unsigned long i = 0; i < grid.getMaximalOccupiedSecondTable(); i++) {
        IndexDimension I = grid.getIndexOfTable(i);
        for (int d = 0; d < DimensionSparseGrid; d++) xc[d] = I.coordinate(d);
        g_nodal.setValue(i, g.value(xc));
    }
    v = 0.0;
    calcPrewByNodal(v, g_nodal);

    // V_D
    if (!onlyStable) {
        VectorSparseG x(grid);
        x = v;
        double t = 0.0;
        Power::power_inverse_shifted<LSM, LSM>(eps, cg_eps, shift, x, res.lambda_D, res.it_D, res.cg_D,
                                               m, lhs, rhs, true, t, max_iterations, false);
    }

    EnrichedMatrixVector m_plus;
    for (int variant = (onlyStable ? 1 : 0); variant < 2; variant++) {
        Op A_plus(grid, m, lhs, g, gauss, poisson, kappaForm);
        OpB B_plus(grid, m, rhs, g, gauss, mass);
        if (variant == 0 && !onlyStable) {
            // diagnostics with the untransformed blocks
            VectorSparseG Av(grid);
            Av = 0.0;
            m.multiplication(v, Av, lhs);
            res.diag_vAv = product(v, Av) / A_plus.getAgg() - 1.0;
            res.diag_vAg = product(v, A_plus.getAg()) / A_plus.getAgg() - 1.0;
        }
        EnrichedVector x(grid);
        if (variant == 1) {
            A_plus.subtractFromEnrichment(v);
            B_plus.subtractFromEnrichment(v);
            x.c = v;
        } else {
            x.c = 0.0;
        }
        x.alpha = 1.0;
        double lambda = 0.0, cg = 0.0, t = 0.0;
        int it = 0;
        Power::power_inverse_shifted(eps, cg_eps, shift, x, lambda, it, cg, m_plus, std::ref(A_plus), std::ref(B_plus),
                                     true, t, max_iterations, false);
        if (variant == 0) { res.lambda_g = lambda; res.it_g = it; res.cg_g = cg; }
        else { res.lambda_gt = lambda; res.it_gt = it; res.cg_gt = cg; }
    }
    return res;
}


int main(int argc, char **argv) {
    int rank = 0, num_tasks = 1;
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &num_tasks);
    if (rank != 0) cout.rdbuf(nullptr);
    const int numberLSprocesses = num_tasks - 2;
    if (numberLSprocesses < 1) {
        if (rank == 0) cout << "ERROR: needs at least 3 MPI processes" << endl;
        MPI_Finalize();
        return 1;
    }

    const double shift = (argc > 1) ? atof(argv[1]) : 0.8 * DimensionSparseGrid * M_PI * M_PI;
    const int level_start = (argc > 2) ? atoi(argv[2]) : 2;
    const int level_end = (argc > 3) ? atoi(argv[3]) : 8;
    const int level_ref = (argc > 4) ? atoi(argv[4]) : level_end + 2;
    const double cg_eps = (argc > 5) ? atof(argv[5]) : 1e-14;
    useMC = (argc > 6) && std::strcmp(argv[6], "mc") == 0;
    if (argc > 7) mcSamples = atoi(argv[7]);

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
        const std::string fileName = dir + "/" + stamp + "_enrichment_varcoeff_" + std::to_string(DimensionSparseGrid) + "d" + (useMC ? "_mc" + std::to_string(mcSamples) : std::string("_exact")) + ".txt";
        resultFile.open(fileName);
        if (resultFile) {
            std::string cmd;
            for (int i = 0; i < argc; i++) cmd += std::string(i ? " " : "") + argv[i];
            int threads = 1;
#ifdef _OPENMP
            threads = omp_get_max_threads();
#endif
            resultFile << "# Run: mainfiles/enrichment_varcoeff.cpp, " << date << endl
                       << "# Command: " << cmd << " (" << num_tasks << " MPI processes)" << endl
                       << "#" << endl
                       << "# Problem" << endl
                       << "# - -Lap u + kappa u = lambda u on (0,1)^" << DimensionSparseGrid
                       << ", u = 0 on the boundary, kappa(x) = prod_d (1 - x_d^2) (smooth, no singularity)" << endl
                       << "# - smallest eigenvalue; reference = V_D + span{g~} on level " << level_ref << endl
                       << "#" << endl
                       << "# Methods" << endl
                       << "# - discretisation: regular sparse grid, prewavelets, levels " << level_start << "-" << level_end
                       << "; A = Poisson + " << (useMC ? "StencilMC (Monte Carlo, c = " + std::to_string(mcSamples) + ", c_center = 1, no importance sampling, seed per cell)"
                                                   : std::string("VariableCoefficientMass (analytic cell integrals)"))
                       << ", semi-orthogonal a^so, as LocalStiffnessMatricesDynamicDistribution, B = HelmHoltz" << endl
                       << "# - reference level always with exact quadrature (VariableCoefficientMass)" << endl
                       << "# - enrichment g = bubble 4^D prod x(1-x); spaces V_D, V_D + span{g}, V_D + span{g - I_D g}" << endl
                       << "# - coupling A_g, B_g, A_gg, B_gg: gradient form, GaussIntegration(1) (exact for these polynomials), "
                          "stencils Poisson + kappa*v*w, HelmHoltz" << endl
                       << "# - eigenvalue solver: Power::power_inverse_shifted, shift mu = " << shift
                       << ", outer eps = 1e-12; inner PCG Jacobi, absolute cg_eps = " << cg_eps << endl
                       << "# - diagnostics: vAv/A_gg-1 and vA_g/A_gg-1 with v = I_D g (block consistency, -> 0)" << endl
                       << "# - parallel: " << num_tasks << " MPI processes, " << threads << " OpenMP thread(s)" << endl
                       << "#" << endl;
            tee = new TeeBuf(screen, resultFile.rdbuf());
            cout.rdbuf(tee);
        }
    }

    if (rank == 0) cout << "reference level " << level_ref << " ..." << endl;
    const LevelResult ref = solveLevel(level_ref, shift, cg_eps, numberLSprocesses, true, false);   // exact quadrature
    const double lambda_ref = ref.lambda_gt;
    if (rank == 0) {
        cout << "lambda_ref = " << std::setprecision(15) << lambda_ref << std::setprecision(6)
             << " (V_D + g~, level " << level_ref << ", " << ref.dofs << " DOFs)" << endl << endl;
        cout << "level\tDOFS\terr_D\t\tit/cg\terr_g\t\tit/cg\terr_g~\t\tit/cg\tlam_g-lam_g~\tvAv/Agg-1\tvAg/Agg-1" << endl;
    }

    for (int level = level_start; level <= level_end; level++) {
        const LevelResult r = solveLevel(level, shift, cg_eps, numberLSprocesses, false, useMC);
        if (rank == 0) {
            cout << r.level << "\t" << r.dofs << std::scientific << std::setprecision(3)
                 << "\t" << r.lambda_D - lambda_ref << "\t" << r.it_D << "/" << std::fixed << std::setprecision(1) << r.cg_D
                 << std::scientific << std::setprecision(3)
                 << "\t" << r.lambda_g - lambda_ref << "\t" << r.it_g << "/" << std::fixed << std::setprecision(1) << r.cg_g
                 << std::scientific << std::setprecision(3)
                 << "\t" << r.lambda_gt - lambda_ref << "\t" << r.it_gt << "/" << std::fixed << std::setprecision(1) << r.cg_gt
                 << std::scientific << std::setprecision(3)
                 << "\t" << r.lambda_g - r.lambda_gt << "\t" << r.diag_vAv << "\t" << r.diag_vAg
                 << std::defaultfloat << std::setprecision(6) << endl;
        }
    }

    if (tee) {
        cout.flush();
        cout.rdbuf(screen);
        delete tee;
        resultFile.close();
    }
    MPI_Finalize();
    return 0;
}
