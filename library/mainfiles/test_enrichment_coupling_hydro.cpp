//
// test_enrichment_coupling_hydro.cpp
//
// Checks for the coupling blocks A_g, B_g of the enrichment (EnrichmentCouplingMC.h)
// for the hydrogen atom. Same scaling and coefficient as solve_schroedinger_hydro_simple.cpp:
//
//   -Lap_x u + kappa u = lambda u   on [0,1]^3,
//   kappa = -8 s / |2x-1| + shiftvalue,   lambda = 8 s^2 (E + 0.5 (1+shiftfactor)).
//
// Tests (per level)
//   1. zeta = 1 (exact eigenfunction):  || A_g - lambda B_g || / || A_g ||   ~ rounding
//   2. B_g against the existing mass mat-vec applied to the prewavelet interpolant of g:
//        || B_g - B * g_D || / || B_g ||  -> 0 with the interpolation error
//   3. g_D^T B_g -> B_gg  and  g_D^T A_g -> A_gg   (analytic values, box truncation ~e^{-15})
//   4. g_D^T A g_D (existing operator)  vs  g_D^T A_g  (new coupling): same limit A_gg
//

#include "../source/sparseEXPDE.h"
#include "../source/iterator/depthIterator.h"
#include "../source/applications/power_method.h"
#include "../source/enrichment/enrichment.h"

#include <string>
#include <sys/time.h>


double border = 7.5;
const double CUTCOEFF = 1e4;
const int mc_samples = 100;

const double varc_factor = -8.0 * border;
const double rhs_factor = 8.0 * border * border;
const double eig_exp = -0.5;
const double shiftfactor = 0.9;
const double shiftvalue = (shiftfactor + 1) * (-1) * eig_exp * rhs_factor;   // operator shift c_hat


// identical to solve_schroedinger_hydro_simple.cpp
double var_coeff(double *coordinates) {
    double r = 0;
    for (int i = 0; i < DimensionSparseGrid; i++) {
        double ci = 2. * coordinates[i] - 1.;
        r += ci * ci;
    }
    r = sqrt(r);

    double result = CUTCOEFF;
    if (r > 1e-15) result = min(1. / r, CUTCOEFF);
    else result = CUTCOEFF;

    result = varc_factor * result;
    result += shiftvalue;
    return result;
}


// ---- exact reference: g = prod_d x_d (1 - x_d), kappa = const ---------------------------
// a(phi_p, g) = sum_d [int psi' b']_d prod_{e!=d} [int psi b]_e + k0 prod_d [int psi b]_d
// with int psi' b' = -int psi b'' = 2 int psi  (b = x(1-x), psi in H^1_0).
struct BubbleEnrichment {
    double value(const double *x) const {
        double v = 1.0;
        for (int d = 0; d < DimensionSparseGrid; d++) v *= x[d] * (1.0 - x[d]);
        return v;
    }
    double minusLaplace(const double *x) const {
        double s = 0.0;
        for (int d = 0; d < DimensionSparseGrid; d++) {
            double p = 2.0;
            for (int e = 0; e < DimensionSparseGrid; e++) if (e != d) p *= x[e] * (1.0 - x[e]);
            s += p;
        }
        return s;
    }
};

const double bubble_k0 = 3.0;
double const_coeff(double *) { return bubble_k0; }

// exact int psi(x) w(x) dx for the 1D prewavelet (index i on level t), w polynomial of degree <= 2;
// hat * w is cubic on each half of the hat support, so Simpson is exact
template<class W>
double exactPrewavelet1D(long i, int t, W w) {
    Prewavelet1D st(i, t);
    const double h = 1.0 / double(1L << t);
    double sum = 0.0;
    for (int k = 0; k < st.getNumberOfHats(); k++) {
        const double c = st.hatCentre(k);
        auto simpson = [&](double a, double b, double ha, double hb) {
            const double m = 0.5 * (a + b);
            return (b - a) / 6.0 * (ha * w(a) + 4.0 * 0.5 * (ha + hb) * w(m) + hb * w(b));
        };
        sum += st.hatCoefficient(k) * (simpson(c - h, c, 0.0, 1.0) + simpson(c, c + h, 1.0, 0.0));
    }
    return sum;
}

void bubbleTest(int level, unsigned int seed) {
    IndexDimension centerPoint;
    AdaptiveSparseGrid grid;
    grid.AddRecursiveSonsOfPoint(centerPoint, level);

    BubbleEnrichment b;
    VectorSparseG Ag(grid), Bg(grid), Aex(grid), Bex(grid);
    EnrichmentCouplingMC<BubbleEnrichment, double (*)(double *)> coupling(grid, b, &const_coeff, mc_samples, 1, seed);
    coupling.assemble(Ag, Bg);

    Aex = 0.0; Bex = 0.0;
    for (unsigned long k = 0; k < grid.getMaximalOccupiedSecondTable(); k++) {
        if (!grid.getActiveTable()[k]) continue;
        IndexDimension I = grid.getIndexOfTable(k);
        double Ib[DimensionSparseGrid], I1[DimensionSparseGrid];
        bool inner = true;
        for (int d = 0; d < DimensionSparseGrid; d++) {
            const int t = I.getDepth(d);
            if (t < 1) { inner = false; break; }
            const long i = std::lround(I.coordinate(d) * double(1L << t));
            Ib[d] = exactPrewavelet1D(i, t, [](double x) { return x * (1.0 - x); });
            I1[d] = exactPrewavelet1D(i, t, [](double) { return 1.0; });
        }
        if (!inner) continue;
        double prodB = 1.0;
        for (int d = 0; d < DimensionSparseGrid; d++) prodB *= Ib[d];
        double stiff = 0.0;
        for (int d = 0; d < DimensionSparseGrid; d++) {
            double p = 2.0 * I1[d];
            for (int e = 0; e < DimensionSparseGrid; e++) if (e != d) p *= Ib[e];
            stiff += p;
        }
        Bex.setValue(k, prodB);
        Aex.setValue(k, stiff + bubble_k0 * prodB);
    }
    VectorSparseG diff(grid);
    diff = Ag - Aex;
    const double errA = sqrt(product(diff, diff) / product(Aex, Aex));
    diff = Bg - Bex;
    const double errB = sqrt(product(diff, diff) / product(Bex, Bex));
    // interpolant: g_D^T B_g -> int g^2 = (1/30)^d
    VectorSparseG u(grid), gD(grid);
    for (unsigned long i = 0; i < grid.getMaximalOccupiedSecondTable(); i++) {
        IndexDimension I = grid.getIndexOfTable(i);
        double x[DimensionSparseGrid];
        for (int d = 0; d < DimensionSparseGrid; d++) x[d] = I.coordinate(d);
        u.setValue(i, b.value(x));
    }
    calcPrewByNodal(gD, u);
    const double g2 = std::pow(1.0 / 30.0, DimensionSparseGrid);

    cout << level << "\t" << grid.getDOFS() << "\t|Ag-Aex|/|Aex| = " << std::scientific << std::setprecision(3)
         << errA << "\t|Bg-Bex|/|Bex| = " << errB
         << "\tgD.Bex/int(g^2)-1 = " << product(gD, Bex) / g2 - 1.0
         << "\tgD.Bg/int(g^2)-1 = " << product(gD, Bg) / g2 - 1.0 << std::defaultfloat << endl;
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
#endif
    int numberMVprocesses = 2;
    int numberLSprocesses = num_tasks - numberMVprocesses;

    const unsigned int seed = 649454244;
    const double zeta = (argc > 1) ? atof(argv[1]) : 1.0;
    const int level_start = (argc > 2) ? atoi(argv[2]) : 2;
    const int level_end = (argc > 3) ? atoi(argv[3]) : 7;
    const bool withOperatorTests = (argc > 4) ? atoi(argv[4]) != 0 : true;

    HydrogenSlaterEnrichment g(border, zeta, shiftvalue);

    // test 0: exact reference for a polynomial enrichment (checks prewavelet stencil + assembly)
    if (rank == 0) {
        cout << "Test 0: g = prod x(1-x), kappa = " << bubble_k0 << ", exact 1D Simpson reference" << endl;
        for (int level = level_start; level <= std::min(level_end, 6); level++) bubbleTest(level, seed);
        cout << endl;
    }

    if (rank == 0) {
        cout << "Enrichment coupling test, hydrogen, s = " << border << ", zeta = " << zeta << endl;
        cout << "shift c_hat = " << shiftvalue << endl;
        cout << "B_gg = " << std::scientific << std::setprecision(10) << g.Bgg()
             << "   A_gg = " << g.Agg()
             << "   A_gg/B_gg = " << g.rayleigh()
             << "   E_g = " << g.energy() << std::defaultfloat << endl;
        cout << "exact discrete eigenvalue for E = -0.5: " << 0.5 * shiftfactor * rhs_factor << endl << endl;
        cout << "level\tDOFS\thats\tsamples\ttime[s]\t|Ag-lam*Bg|/|Ag|\t|Bg-B*gD|/|Bg|"
                "\tgD.Bg/Bgg-1\tgD.Ag/Agg-1\tgD.A.gD/Agg-1" << endl;
    }

    for (int level = level_start; level <= level_end; level++) {

        IndexDimension centerPoint;
        AdaptiveSparseGrid grid;
        grid.AddRecursiveSonsOfPoint(centerPoint, level);

        // ---- new coupling blocks ----------------------------------------------------------
        VectorSparseG Ag(grid), Bg(grid);
        EnrichmentCouplingMC<HydrogenSlaterEnrichment, double (*)(double *)>
                coupling(grid, g, &var_coeff, mc_samples, 10, seed);

        double t0 = wallTime();
        coupling.assemble(Ag, Bg);
        double t_assemble = wallTime() - t0;

        const double normA = sqrt(product(Ag, Ag));
        const double normB = sqrt(product(Bg, Bg));

        // test 1: A_g = lambda_g B_g (exact only for zeta = 1)
        VectorSparseG diff(grid);
        diff = Ag - g.rayleigh() * Bg;
        const double test1 = sqrt(product(diff, diff)) / normA;

        // prewavelet interpolant g_D of g
        VectorSparseG u(grid), gD(grid);
        for (unsigned long i = 0; i < grid.getMaximalOccupiedSecondTable(); i++) {
            IndexDimension I = grid.getIndexOfTable(i);
            double x[DimensionSparseGrid];
            for (int d = 0; d < DimensionSparseGrid; d++) x[d] = I.coordinate(d);
            u.setValue(i, g.value(x));
        }
        calcPrewByNodal(gD, u);

        // test 3: g_D^T B_g -> B_gg, g_D^T A_g -> A_gg
        const double test3B = product(gD, Bg) / g.Bgg() - 1.0;
        const double test3A = product(gD, Ag) / g.Agg() - 1.0;

        // test 2: B_g vs the library's mass matrix (HelmHoltz) applied to g_D
#ifdef MY_MPI_ON
        MultiLevelAdaptiveSparseGrid mgrid(&grid);
        MatrixVectorHomogen m(grid, mgrid, 1, 1);
#else
        MultiLevelAdaptiveSparseGrid mgrid(&grid);
        MatrixVectorHomogen m(grid, mgrid, 1, 0);   // mpi_on = false: serial
#endif
        HelmHoltz helm_holtz(grid);
        VectorSparseG BgD(grid);
        m.multiplication<HelmHoltz>(gD, BgD, helm_holtz);
        diff = Bg - BgD;
        const double test2 = sqrt(product(diff, diff)) / normB;

        // test 4 uses the MC local stiffness matrices, which require MPI
        double test4 = -1.0;
#ifdef MY_MPI_ON
        if (withOperatorTests) {
            // test 4: existing operator A, g_D^T A g_D
            Poisson poisson(grid);
            StencilMC<double (*)(double *)> stencilVarCoeff(grid, &var_coeff, mc_samples, seed);
            LocalStiffnessMatricesDynamicDistribution lhs(grid, stencilVarCoeff, numberLSprocesses);
            lhs.addStencil(poisson);
            VectorSparseG AgD(grid);
            m.multiplication(gD, AgD, lhs);
            test4 = product(gD, AgD) / g.Agg() - 1.0;
        }
#endif

        if (rank == 0) {
            cout << level << "\t" << grid.getDOFS() << "\t" << coupling.getNumberOfHats()
                 << "\t" << coupling.getTotalSamples()
                 << "\t" << std::fixed << std::setprecision(2) << t_assemble
                 << std::scientific << std::setprecision(3)
                 << "\t" << test1 << "\t\t" << test2
                 << "\t" << test3B << "\t" << test3A << "\t" << test4
                 << std::defaultfloat << endl;
        }
    }

#ifdef MY_MPI_ON
    MPI_Finalize();
#endif
    return 0;
}
