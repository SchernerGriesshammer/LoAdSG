/**
 * @file singular_coeff_cg.cpp
 * @brief Linear test -Lap u + kappa u = f on (0,1)^D with a singular coefficient, CG on the regular sparse grid
 *        (no enrichment). Question: does the semi-orthogonal discretisation a^so lose its rate when kappa is not in
 *        M^infty (bounded mixed derivatives)?
 *
 * Set-up as in helmholtz_variable_coeff.cpp:
 * - exact solution u = prod_d sin(pi x_d), -Lap u = D pi^2 u
 * - right-hand side built discretely: f = M * I(-Lap u) + A_kappa * I(u)
 *   (M = HelmHoltz, A_kappa = local stiffness matrices of StencilMC with kappa, I = interpolant in prewavelets)
 * - solve (Poisson + A_kappa) x = f with Jacobi-preconditioned CG (cgEnriched), error of the nodal values against u (L_infty, L2, H1)
 *
 * Coefficients (first argument):
 * - `centre`: kappa = 1/|x - c|, c = (1/2,...,1/2) (interior singularity, on a grid point; like hydrogen)
 * - `offgrid`: kappa = 1/|x - c|, c = (0.3,...,0.3) (singularity between grid points)
 * - `corner`: kappa = 1/|x|^2 (as in helmholtz_variable_coeff.cpp, singular at the corner x = 0)
 * - `smooth`: kappa = prod_d (1 - x_d^2) (in M^infty, reference rate)
 * StencilMC: c = mc_samples, cells touching (1/2,...,1/2) get c_center more samples and radial importance sampling.
 *
 * Needs MPI (local stiffness matrices), e.g. `mpirun -np 4 ./run`.
 * Usage: `./run [centre|offgrid|corner|smooth] [level_start] [level_end] [mc_samples] [cg_eps] [j] [c_center]`,
 * default `centre 1 9 100 1e-10 1 100`; kappa cut off at kappa_max = 1e6. Result file: library/results/<date>_<time>_singular_coeff_cg_<D>d_<kappa>.txt
 */

#include "../source/sparseEXPDE.h"
#include "../source/enrichment/enrichment.h"   // cgEnriched (preconditioned CG)

#include <string>
#include <cstring>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <ctime>
#include <sys/time.h>
#include <sys/stat.h>

double CUTCOEFF = 1e6;              // kappa_max, as in the dissertation (ch. 6.1)
double jfactor = 1.0;               // kappa_j = j / |x - c| (dissertation: j = 1, 100, 1000)
int kappaType = 0;                  // 0 centre, 1 offgrid, 2 corner, 3 smooth

double kappa(double *x) {
    if (kappaType == 3) {
        double k = 1.0;
        for (int d = 0; d < DimensionSparseGrid; d++) k *= 1.0 - x[d] * x[d];
        return k;
    }
    if (kappaType == 2) {
        double s = 0.0;
        for (int d = 0; d < DimensionSparseGrid; d++) s += x[d] * x[d];
        return (s > 1e-30) ? std::min(1.0 / s, CUTCOEFF) : CUTCOEFF;
    }
    const double c = (kappaType == 0) ? 0.5 : 0.3;
    double r2 = 0.0;
    for (int d = 0; d < DimensionSparseGrid; d++) r2 += (x[d] - c) * (x[d] - c);
    const double r = std::sqrt(r2);
    return (r > 1e-15) ? std::min(jfactor / r, CUTCOEFF) : CUTCOEFF;
}

/// y = A x with Jacobi preconditioner 1/diag(A), interface of cgEnriched
template<class Matrix>
struct JacobiOperator {
    AdaptiveSparseGrid &grid;
    MatrixVectorHomogen &m;
    Matrix &A;
    VectorSparseG D_inv;

    JacobiOperator(AdaptiveSparseGrid &grid_, MatrixVectorHomogen &m_, Matrix &A_) : grid(grid_), m(m_), A(A_), D_inv(grid_) {
        VectorSparseG z(grid);
        Preconditioning<Matrix> preconditioning(z, A);   // z = diag(A)
        D_inv = 0.0;
        for (unsigned long k = 0; k < grid.getMaximalOccupiedSecondTable(); k++)
            if (grid.getActiveTable()[k]) D_inv.setValue(k, 1.0 / z.getValue(k));
    }

    void multiplication(VectorSparseG &x, VectorSparseG &y) {
        y = 0.0;
        m.multiplication(x, y, A);
    }

    void preconditioner(VectorSparseG &r, VectorSparseG &h) { h = r * D_inv; }

    AdaptiveSparseGrid &getGrid() { return grid; }
};

double sin_func(const IndexDimension &I) {
    double val = 1.0;
    for (int d = 0; d < DimensionSparseGrid; d++) val *= sin(M_PI * I.coordinate(d));
    return val;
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

int main(int argc, char **argv) {
    int rank = 0, num_tasks = 1;
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &num_tasks);
    if (rank != 0) cout.rdbuf(nullptr);
    const int numberLSprocesses = num_tasks - 1;
    if (numberLSprocesses < 1) {
        if (rank == 0) cout << "ERROR: needs at least 2 MPI processes" << endl;
        MPI_Finalize();
        return 1;
    }

    const std::string kname = (argc > 1) ? argv[1] : "centre";
    if (kname == "centre") kappaType = 0;
    else if (kname == "offgrid") kappaType = 1;
    else if (kname == "corner") kappaType = 2;
    else if (kname == "smooth") kappaType = 3;
    else {
        if (rank == 0) cout << "unknown coefficient " << kname << endl;
        MPI_Finalize();
        return 1;
    }
    const int level_start = (argc > 2) ? atoi(argv[2]) : 1;
    const int level_end = (argc > 3) ? atoi(argv[3]) : 9;
    const int mc_samples = (argc > 4) ? atoi(argv[4]) : 100;
    const double cg_eps = (argc > 5) ? atof(argv[5]) : 1e-10;
    if (argc > 6) jfactor = atof(argv[6]);
    const int c_center = (argc > 7) ? atoi(argv[7]) : 100;
    const unsigned int seed = 649454244;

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
        const std::string fileName = dir + "/" + stamp + "_singular_coeff_cg_" + std::to_string(DimensionSparseGrid)
                                     + "d_" + kname + ".txt";
        resultFile.open(fileName);
        if (resultFile) {
            std::string cmd;
            for (int i = 0; i < argc; i++) cmd += std::string(i ? " " : "") + argv[i];
            int threads = 1;
#ifdef _OPENMP
            threads = omp_get_max_threads();
#endif
            const char *kdesc[4] = {"j/|x - (1/2,...,1/2)| (interior singularity on a grid point, as kappa_j in the dissertation ch. 6.1)",
                                    "j/|x - (0.3,...,0.3)| (interior singularity between grid points)",
                                    "1/|x|^2 (singular at the corner x = 0)",
                                    "prod_d (1 - x_d^2) (smooth, in M^infty)"};
            resultFile << "# Run: mainfiles/singular_coeff_cg.cpp, " << date << endl
                       << "# Command: " << cmd << " (" << num_tasks << " MPI processes)" << endl
                       << "#" << endl
                       << "# Problem" << endl
                       << "# - -Lap u + kappa u = f on (0,1)^" << DimensionSparseGrid << ", u = 0 on the boundary, linear (no eigenvalue problem, no enrichment)" << endl
                       << "# - kappa = " << kdesc[kappaType] << ", j = " << jfactor << ", cut off at kappa_max = " << CUTCOEFF << endl
                       << "# - exact solution u = prod_d sin(pi x_d)" << endl
                       << "#" << endl
                       << "# Methods" << endl
                       << "# - regular sparse grid, prewavelets, levels " << level_start << "-" << level_end
                       << "; A = Poisson + StencilMC(kappa) (semi-orthogonal a^so) as LocalStiffnessMatricesDynamicDistribution" << endl
                       << "# - StencilMC: c = " << mc_samples << ", seed " << seed
                       << ", cells touching (1/2,...,1/2): x c_center = " << c_center << " and radial importance sampling (integrationCentre)" << endl
                       << "# - right-hand side discrete, as in helmholtz_variable_coeff.cpp: f = M I(-Lap u) + A_kappa I(u)" << endl
                       << "# - solver: Jacobi-preconditioned CG (cgEnriched, P = diag(A)), relative stop (r,P^-1 r) < eps^2 (r0,P^-1 r0), eps = " << cg_eps << "; errors against the interpolant I_D u (nodal values, as in the dissertation): L_infty, L2, H1 (incl. L2 part)" << endl
                       << "# - parallel: " << num_tasks << " MPI processes (1 matrix-vector, " << numberLSprocesses
                       << " local stiffness matrices), " << threads << " OpenMP thread(s)" << endl
                       << "#" << endl;
            tee = new TeeBuf(screen, resultFile.rdbuf());
            cout.rdbuf(tee);
        }
    }

    if (rank == 0) {
        cout << "-Lap u + kappa u = f, kappa = " << kname << ", j = " << jfactor << ", u = prod sin(pi x_d)" << endl;
        cout << "level\tDOFS\tL_infty\t\trate\tL2\t\trate\tH1\t\trate\tCG" << endl;
    }

    double linf_old = 0.0, l2_old = 0.0, h1_old = 0.0;
    IndexDimension centerPoint;
    for (int level = level_start; level <= level_end; level++) {
        AdaptiveSparseGrid grid;
        grid.AddRecursiveSonsOfPoint(centerPoint, level);
        MultiLevelAdaptiveSparseGrid mgrid(&grid);
        MatrixVectorHomogen m(grid, mgrid, true, true);

        VectorSparseG u(grid), f_vec(grid), lap(grid), prew(grid), cu(grid), Mlap(grid);
        u = 0.0;
        lap = 0.0;
        for (unsigned long i = 0; i < grid.getMaximalOccupiedSecondTable(); i++) {
            if (!grid.getActiveTable()[i]) continue;
            IndexDimension I = grid.getIndexOfTable(i);
            const double val = sin_func(I);
            u.setValue(i, val);
            lap.setValue(i, DimensionSparseGrid * M_PI * M_PI * val);
        }

        HelmHoltz helmHoltz(grid);
        Poisson poisson(grid);
        StencilMC<double (*)(double *)> stencilVarCoeff(grid, &kappa, mc_samples, seed);
        stencilVarCoeff.c_center = c_center;
        LocalStiffnessMatricesDynamicDistribution lsm(grid, stencilVarCoeff, numberLSprocesses);

        // f = A_kappa I(u) + M I(-Lap u)
        prew = 0.0;
        calcPrewByNodal(prew, u);
        cu = 0.0;
        m.multiplication(prew, cu, lsm);
        prew = 0.0;
        calcPrewByNodal(prew, lap);
        Mlap = 0.0;
        m.multiplication(prew, Mlap, helmHoltz);
        f_vec = Mlap + cu;

        lsm.addStencil(poisson);
        // Jacobi-preconditioned CG (CG::solveHomogen does not apply its preconditioner)
        JacobiOperator<LocalStiffnessMatricesDynamicDistribution> op(grid, m, lsm);
        prew = 0.0;
        const int iterations = cgEnriched(op, prew, f_vec, cg_eps, 10000);

        grid.WorkOnHangingNodes = false;
        VectorSparseG w(grid), d(grid);
        w = 0.0;
        calcNodalByPrew(prew, w);
        d = u - w;
        const double linf = L_infty(d);
        L2 L2_(grid, mgrid);
        const double l2 = L2_.getValue(d);
        H1 h1(grid, mgrid);
        const double h1v = l2 + h1.getValue(d);

        if (rank == 0) {
            auto rate = [](double o, double n) { return (o > 0.0 && n > 0.0) ? o / n : 0.0; };
            cout << level << "\t" << grid.getDOFS() << std::scientific << std::setprecision(3)
                 << "\t" << linf << "\t" << std::fixed << std::setprecision(2) << rate(linf_old, linf)
                 << std::scientific << std::setprecision(3) << "\t" << l2 << "\t" << std::fixed << std::setprecision(2) << rate(l2_old, l2)
                 << std::scientific << std::setprecision(3) << "\t" << h1v << "\t" << std::fixed << std::setprecision(2) << rate(h1_old, h1v)
                 << "\t" << iterations << std::defaultfloat << std::setprecision(6) << endl;
        }
        linf_old = linf;
        l2_old = l2;
        h1_old = h1v;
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
