/**
 * @file enrichment_tests.cpp
 * @ingroup enrichment
 * @brief Tests of the enrichment module (any dimension; test 7 only for D = 3). Runs serially.
 *
 * 1. Prewavelet::value equals the library's basis transformation: \f$\varphi_p(q)\f$ = calcNodalByPrew(\f$e_p\f$)(q)
 * 2. Prewavelet1D::derivative equals finite differences inside the cells
 * 3. 1D \f$L^2\f$-orthogonality across levels, \f$\int\psi_{i,t}\psi_{j,s}=0\f$ for \f$t\ne s\f$
 * 4. addCouplingVector with \f$g=\varphi_q\f$ reproduces the columns \f$Ae_q\f$ (Poisson) and \f$Be_q\f$ (HelmHoltz) of the
 *    library's matrices (exact quadrature, constant coefficients: \f$a^{so}=a\f$); bilinearForm(\f$\varphi_q,\varphi_r\f$)
 *    equals the matrix entries \f$e_r^TAe_q\f$ and \f$e_r^TBe_q\f$
 * 5. addCouplingVector (gradient form, Gauss) equals EnrichmentCouplingMC (load form, Gauss) for a peak
 * 6. addCouplingVector with MonteCarloIntegration converges to the Gauss result
 * 8. MatrixVectorEnriched + cgEnriched solve the enriched Poisson system; with g = u: alpha = 1, zero error
 * 9. addCouplingVector (via nodal hats) equals addCouplingVectorDirect (per prewavelet), Gauss and MC
 * 7. (3D) hydrogen: gradient of HydrogenSlaterEnrichment; Gauss(8) reference of \f$A_g,B_g\f$ (gradient form)
 *    satisfies \f$A_g\approx\lambda B_g\f$; the load form EnrichmentCouplingMC (MC) agrees with it; the
 *    gradient form with MonteCarloIntegration is reported for information (known limitation)
 *
 * Usage: `./run`  (prints PASS/FAIL per test, exit code = number of failed tests)
 */

#include "../source/sparseEXPDE.h"
#include "../source/iterator/depthIterator.h"
#include "../source/enrichment/enrichment.h"

#include <string>

static int failures = 0;

static void report(const std::string &name, double value, double tolerance) {
    const bool ok = value <= tolerance;
    if (!ok) failures++;
    cout << (ok ? "PASS  " : "FAIL  ") << name << ": " << std::scientific << std::setprecision(3) << value
         << "  (tolerance " << tolerance << ")" << std::defaultfloat << endl;
}

static double relDiff(VectorSparseG &a, VectorSparseG &b, VectorSparseG &tmp) {
    tmp = a - b;
    const double nb = product(b, b);
    return std::sqrt(product(tmp, tmp) / (nb > 0 ? nb : 1.0));
}

double zero_coeff(double *) { return 0.0; }

#if DimensionSparseGrid == 3
const double s_box = 7.5;
const double rhs_factor = 8.0 * s_box * s_box;
const double shiftvalue = 1.9 * 0.5 * rhs_factor;
double hydrogen_coeff(double *x) {      // as var_coeff in solve_schroedinger_hydro_simple.cpp
    double r = 0;
    for (int i = 0; i < DimensionSparseGrid; i++) r += (2. * x[i] - 1.) * (2. * x[i] - 1.);
    r = sqrt(r);
    const double inv = (r > 1e-15) ? std::min(1. / r, 1e4) : 1e4;
    return -8.0 * s_box * inv + shiftvalue;
}
#endif


int main() {
    cout << "Enrichment module tests, D = " << DimensionSparseGrid << endl << endl;

    // ---- 1. prewavelet values vs calcNodalByPrew -----------------------------------------------
    {
        double maxErr = 0.0;
        for (int level = 2; level <= 4; level++) {
            IndexDimension c;
            AdaptiveSparseGrid grid;
            grid.AddRecursiveSonsOfPoint(c, level);
            VectorSparseG e(grid), u(grid);
            for (unsigned long p = 0; p < grid.getMaximalOccupiedSecondTable(); p++) {
                if (!grid.getActiveTable()[p]) continue;
                e = 0.0;
                e.setValue(p, 1.0);
                u = 0.0;
                calcNodalByPrew(e, u);
                Prewavelet phi(grid.getIndexOfTable(p));
                for (unsigned long q = 0; q < grid.getMaximalOccupiedSecondTable(); q++) {
                    IndexDimension Q = grid.getIndexOfTable(q);
                    double x[DimensionSparseGrid];
                    for (int d = 0; d < DimensionSparseGrid; d++) x[d] = Q.coordinate(d);
                    maxErr = std::max(maxErr, std::abs(phi.value(x) - u.getValue(q)));
                }
            }
        }
        report("1 prewavelet values vs calcNodalByPrew (levels 2-4)", maxErr, 1e-12);
    }

    // ---- 2. derivative vs finite differences ----------------------------------------------------
    {
        double maxErr = 0.0;
        for (int t = 1; t <= 6; t++)
            for (long i = 1; i < (1L << t); i += 2) {
                Prewavelet1D psi(i, t);
                for (int c = 0; c < psi.numberOfCells(); c++) {
                    const double m = psi.cellLeft(c) + 0.5 * psi.meshwidth(), e = 1e-6 * psi.meshwidth();
                    const double fd = (psi.value(m + e) - psi.value(m - e)) / (2 * e);
                    maxErr = std::max(maxErr, std::abs(fd - psi.derivative(m)) * psi.meshwidth());
                }
            }
        report("2 derivative vs finite differences (scaled by h)", maxErr, 1e-6);
    }

    // ---- 3. 1D L2-orthogonality across levels ----------------------------------------------------
    {
        double maxOrth = 0.0;
        for (int t = 1; t <= 6; t++)
            for (int s = 1; s <= 6; s++) {
                if (t == s) continue;
                for (long i = 1; i < (1L << t); i += 2)
                    for (long j = 1; j < (1L << s); j += 2) {
                        Prewavelet1D a(i, t), b(j, s);
                        const Prewavelet1D &fine = (t > s) ? a : b;
                        double integral = 0.0;
                        for (int c = 0; c < fine.numberOfCells(); c++) {
                            const double l = fine.cellLeft(c), w = fine.meshwidth();
                            const double g1 = l + w * (0.5 - 0.5 / std::sqrt(3.0));
                            const double g2 = l + w * (0.5 + 0.5 / std::sqrt(3.0));
                            integral += 0.5 * w * (a.value(g1) * b.value(g1) + a.value(g2) * b.value(g2));
                        }
                        maxOrth = std::max(maxOrth, std::abs(integral));
                    }
            }
        report("3 1D L2-orthogonality across levels", maxOrth, 1e-14);
    }

    // ---- 4. g = phi_q reproduces the column A e_q of the Poisson matrix --------------------------
    {
        const int level = (DimensionSparseGrid == 2) ? 5 : 4;
        IndexDimension c;
        AdaptiveSparseGrid grid;
        grid.AddRecursiveSonsOfPoint(c, level);
        MultiLevelAdaptiveSparseGrid mgrid(&grid);
        MatrixVectorHomogen m(grid, mgrid, 1, 0);
        Poisson poisson(grid);
        HelmHoltz mass(grid);
        VectorSparseG e(grid), Ae(grid), tmp(grid);

        double maxRel = 0.0, maxRelMass = 0.0;
        int tested = 0;
        for (unsigned long q = 0; q < grid.getMaximalOccupiedSecondTable(); q++) {
            if (!grid.getActiveTable()[q]) continue;
            IndexDimension Q = grid.getIndexOfTable(q);
            bool coarse = true;      // kinks of phi_q on the 1/4 mesh: GaussIntegration(2) is exact
            for (int d = 0; d < DimensionSparseGrid; d++) if (Q.getDepth(d) > 2) coarse = false;
            if (!coarse) continue;

            Prewavelet phi_q(Q);
            VectorSparseG column(grid);
            column = 0.0;
            addCouplingVector(grid, poisson, phi_q, GaussIntegration(2), column);

            e = 0.0;
            e.setValue(q, 1.0);
            Ae = 0.0;
            m.multiplication<Poisson>(e, Ae, poisson);
            maxRel = std::max(maxRel, relDiff(column, Ae, tmp));

            VectorSparseG columnMass(grid);
            columnMass = 0.0;
            addCouplingVector(grid, mass, phi_q, GaussIntegration(2), columnMass);
            Ae = 0.0;
            m.multiplication<HelmHoltz>(e, Ae, mass);
            maxRelMass = std::max(maxRelMass, relDiff(columnMass, Ae, tmp));
            tested++;
        }
        report("4a coupling(g = phi_q) vs A e_q, Poisson, " + std::to_string(tested) + " columns, level "
               + std::to_string(level), maxRel, 1e-10);
        report("4b coupling(g = phi_q) vs B e_q, HelmHoltz, " + std::to_string(tested) + " columns, level "
               + std::to_string(level), maxRelMass, 1e-10);

        // 4c: bilinearForm(phi_q, phi_r) = e_r^T A e_q and e_r^T B e_q for coarse q, r
        //     (kinks on the 1/4 mesh: 4 cells per direction, GaussIntegration(2) is exact)
        double maxEntry = 0.0, maxEntryMass = 0.0, scale = 0.0;
        std::vector<unsigned long> coarse;
        for (unsigned long q = 0; q < grid.getMaximalOccupiedSecondTable(); q++) {
            if (!grid.getActiveTable()[q]) continue;
            IndexDimension Q = grid.getIndexOfTable(q);
            bool isCoarse = true;
            for (int d = 0; d < DimensionSparseGrid; d++) if (Q.getDepth(d) > 2) isCoarse = false;
            if (isCoarse) coarse.push_back(q);
        }
        VectorSparseG Be(grid);
        for (unsigned long q : coarse) {
            Prewavelet phi_q(grid.getIndexOfTable(q));
            e = 0.0;
            e.setValue(q, 1.0);
            Ae = 0.0;
            Be = 0.0;
            m.multiplication<Poisson>(e, Ae, poisson);
            m.multiplication<HelmHoltz>(e, Be, mass);
            for (unsigned long r : coarse) {
                Prewavelet phi_r(grid.getIndexOfTable(r));
                const double aqr = bilinearForm(poisson, phi_q, phi_r, GaussIntegration(2), 4);
                const double bqr = bilinearForm(mass, phi_q, phi_r, GaussIntegration(2), 4);
                maxEntry = std::max(maxEntry, std::abs(aqr - Ae.getValue(r)));
                maxEntryMass = std::max(maxEntryMass, std::abs(bqr - Be.getValue(r)) / std::max(std::abs(Be.getValue(q)), 1e-300));
                scale = std::max(scale, std::abs(Ae.getValue(q)));
            }
        }
        report("4c bilinearForm(phi_q, phi_r) vs e_r^T A e_q (Poisson, relative to max diagonal)", maxEntry / scale, 1e-12);
        report("4d bilinearForm(phi_q, phi_r) vs e_r^T B e_q (HelmHoltz, relative to diagonal)", maxEntryMass, 1e-12);
    }

    // ---- 5./6. gradient form vs load form, MC convergence ----------------------------------------
    {
        double centre[DimensionSparseGrid];
        for (int d = 0; d < DimensionSparseGrid; d++) centre[d] = (d == 0) ? 0.35 : 0.6;
        PeakEnrichment g(70.0, centre);
        double maxGauss = 0.0;
        std::vector<double> mcErr;
        const int levelEnd = (DimensionSparseGrid == 2) ? 7 : 5;
        for (int level = 2; level <= levelEnd; level++) {
            IndexDimension c;
            AdaptiveSparseGrid grid;
            grid.AddRecursiveSonsOfPoint(c, level);
            Poisson poisson(grid);
            HelmHoltz mass(grid);
            VectorSparseG Aref(grid), Bref(grid), tmp(grid);

            EnrichmentCouplingMC<PeakEnrichment, double (*)(double *)> ref(grid, g, &zero_coeff);
            ref.quadrature = ref.Gauss;
            ref.assemble(Aref, Bref);

            const GaussIntegration gauss(1, 1.0 / 64.0);
            VectorSparseG Ag(grid), Bg(grid), Amc(grid);
            Ag = 0.0;
            Bg = 0.0;
            Amc = 0.0;
            addCouplingVector(grid, poisson, g, gauss, Ag);
            addCouplingVector(grid, mass, g, gauss, Bg);
            maxGauss = std::max(maxGauss, relDiff(Ag, Aref, tmp));
            maxGauss = std::max(maxGauss, relDiff(Bg, Bref, tmp));

            addCouplingVector(grid, poisson, g, MonteCarloIntegration(grid, 100, 1234u), Amc);
            mcErr.push_back(relDiff(Amc, Ag, tmp));
        }
        report("5 gradient form (Gauss) vs load form (EnrichmentCouplingMC, Gauss), A_g and B_g", maxGauss, 1e-5);
        cout << "      6 MC (c = 100) vs Gauss, levels 2-" << levelEnd << ":";
        for (double v : mcErr) cout << " " << std::scientific << std::setprecision(2) << v;
        cout << std::defaultfloat << endl;
        report("6 MC error on the finest level", mcErr.back(), 5e-2);
    }

    // ---- 8. MatrixVectorEnriched + cgEnriched, g = u: alpha = 1 and zero energy error ------------
    {
        double centre[DimensionSparseGrid];
        for (int d = 0; d < DimensionSparseGrid; d++) centre[d] = (d == 0) ? 0.35 : 0.6;
        PeakEnrichment u(100.0, centre);
        const int level = (DimensionSparseGrid == 2) ? 5 : 3;
        IndexDimension c;
        AdaptiveSparseGrid grid;
        grid.AddRecursiveSonsOfPoint(c, level);
        MultiLevelAdaptiveSparseGrid mgrid(&grid);
        MatrixVectorHomogen m(grid, mgrid, 1, 0);
        Poisson poisson(grid);
        const GaussIntegration gauss(1, 1.0 / 64.0);

        MatrixVectorEnriched<Poisson, PeakEnrichment, GaussIntegration> A_plus(grid, m, poisson, u, gauss);
        EnrichedVector x(grid), b(grid);
        addCouplingVector(grid, poisson, u, gauss, b.c);      // b_p = a(phi_p, u) = f(phi_p)
        b.alpha = A_plus.getAgg();                            // f(g) = a(u, u) for g = u
        cgEnriched(A_plus, x, b, 1e-12);
        const double err2 = A_plus.getAgg() - product(x, b);  // ||u - u+||_a^2 = a(u,u) - x^T b
        report("8a MatrixVectorEnriched + cgEnriched, g = u: |alpha - 1|", std::abs(x.alpha - 1.0), 1e-8);
        report("8b MatrixVectorEnriched + cgEnriched, g = u: relative energy error",
               std::sqrt(std::abs(err2) / A_plus.getAgg()), 1e-5);
    }

    // ---- 9. assembly via nodal hats == direct assembly per prewavelet ------------------------------
    {
        double centre[DimensionSparseGrid];
        for (int d = 0; d < DimensionSparseGrid; d++) centre[d] = (d == 0) ? 0.35 : 0.6;
        PeakEnrichment g(70.0, centre);
        IndexDimension c;
        AdaptiveSparseGrid grid;
        grid.AddRecursiveSonsOfPoint(c, (DimensionSparseGrid == 2) ? 6 : 4);
        Poisson poisson(grid);
        HelmHoltz mass(grid);
        VectorSparseG a(grid), b(grid), tmp(grid);
        double maxDiff = 0.0;
        auto check = [&](auto &stencil, const auto &integration) {
            a = 0.0;
            b = 0.0;
            addCouplingVectorDirect(grid, stencil, g, integration, a);
            addCouplingVector(grid, stencil, g, integration, b);
            maxDiff = std::max(maxDiff, relDiff(b, a, tmp));
        };
        check(poisson, GaussIntegration(1, 1.0 / 16.0));
        check(mass, GaussIntegration(1, 1.0 / 16.0));
        check(poisson, MonteCarloIntegration(grid, 100, 7u));
        report("9 coupling via nodal hats vs direct per prewavelet (Gauss, MC)", maxDiff, 1e-12);
    }

#if DimensionSparseGrid == 3
    // ---- 7. hydrogen ----------------------------------------------------------------------------
    {
        HydrogenSlaterEnrichment g(s_box, 1.0, shiftvalue);

        // gradient vs finite differences of value
        double maxGrad = 0.0;
        std::mt19937 gen(7);
        std::uniform_real_distribution<double> U(0.0, 1.0);
        for (int k = 0; k < 1000; k++) {
            double x[3], grad[3];
            for (int d = 0; d < 3; d++) x[d] = U(gen);
            g.gradient(x, grad);
            for (int d = 0; d < 3; d++) {
                double xp[3] = {x[0], x[1], x[2]}, xm[3] = {x[0], x[1], x[2]};
                const double e = 1e-6;
                xp[d] += e;
                xm[d] -= e;
                const double fd = (g.value(xp) - g.value(xm)) / (2 * e);
                maxGrad = std::max(maxGrad, std::abs(fd - grad[d]) / (2 * g.zeta * g.s * g.value(x) + 1e-300));
            }
        }
        report("7a hydrogen gradient vs finite differences (relative to |grad g|)", maxGrad, 1e-5);

        IndexDimension c;
        AdaptiveSparseGrid grid;
        grid.AddRecursiveSonsOfPoint(c, 4);
        Poisson poisson(grid);
        HelmHoltz mass(grid);
        StencilMC<double (*)(double *)> stencilVarCoeff(grid, &hydrogen_coeff, 100, 1234);
        VectorSparseG Aload(grid), Bload(grid), tmp(grid);

        // reference: gradient form with Gauss, 8 subdivisions per cell
        const GaussIntegration gauss8(8);
        VectorSparseG refA(grid), refB(grid);
        refA = 0.0;
        refB = 0.0;
        addCouplingVector(grid, poisson, g, gauss8, refA);
        addCouplingVector(grid, stencilVarCoeff, g, gauss8, refA);
        addCouplingVector(grid, mass, g, gauss8, refB);
        tmp = refA - g.rayleigh() * refB;
        report("7b hydrogen, Gauss(8) gradient form: |A_g - lambda B_g|/|A_g|, zeta = 1, level 4",
               std::sqrt(product(tmp, tmp) / product(refA, refA)), 2e-2);

        // load form (EnrichmentCouplingMC, MC) against the reference
        EnrichmentCouplingMC<HydrogenSlaterEnrichment, double (*)(double *)> load(grid, g, &hydrogen_coeff, 100, 10, 1234);
        load.assemble(Aload, Bload);
        report("7c hydrogen A_g: load form (MC) vs Gauss(8) reference", relDiff(Aload, refA, tmp), 5e-2);
        report("7d hydrogen B_g: load form (MC) vs Gauss(8) reference", relDiff(Bload, refB, tmp), 5e-2);
        tmp = Aload - g.rayleigh() * Bload;
        report("7e hydrogen load form: |A_g - lambda B_g|/|A_g| (exact by construction)",
               std::sqrt(product(tmp, tmp) / product(Aload, Aload)), 1e-10);

        // known limitation: gradient form with MonteCarloIntegration (information only)
        VectorSparseG mcA(grid);
        mcA = 0.0;
        const MonteCarloIntegration mc(grid, 100, 1234u);
        addCouplingVector(grid, poisson, g, mc, mcA);
        addCouplingVector(grid, stencilVarCoeff, g, mc, mcA);
        cout << "INFO  7f hydrogen A_g: gradient form (MC, c = 100) vs Gauss(8) reference: " << std::scientific
             << std::setprecision(3) << relDiff(mcA, refA, tmp) << std::defaultfloat
             << "  (known limitation, see README)" << endl;
    }
#endif

    cout << endl << (failures == 0 ? "all tests passed" : std::to_string(failures) + " test(s) FAILED") << endl;
    return failures;
}
