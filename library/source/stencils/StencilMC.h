//
// Created by to35jepo on 9/19/24.
//

#ifndef RUN_STENCILMC_H
#define RUN_STENCILMC_H


#include <random>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <limits>
#include <algorithm>
#include "Stencil.h"
#include "SingularPart.h"


template <typename F>
class StencilMC: public StencilTemplate{

public:

    /**
     * @param seed_ base seed; >= 0: reproducible. The samples of a cell depend only on (seed, cell), not on
     *              the order in which the cells are integrated, the OpenMP thread or the MPI process.
     *              -1: a random base seed (not reproducible).
     */
    StencilMC(AdaptiveSparseGrid& grid_, const F &varCoeff_, int c_,int seed_ = -1) : StencilTemplate(grid_), varCoeff(varCoeff_), c(c_){
        dofs=grid.getDOFS();
        baseSeed = (seed_ >= 0) ? static_cast<unsigned int>(seed_) : rd();
    };

    /// @name Enrichment (see source/enrichment)
    /// @{

    /**
     * @brief Integrand of the coupling entry \f$\int\kappa\,\varphi_p\,g\,dx\f$ at the point \p x
     *        (\f$\kappa\f$ = varCoeff, the same coefficient as in the local stiffness matrices).
     * @tparam Phi prewavelet type (Prewavelet), needs `value(const double*)`
     * @tparam G enrichment function, needs `value(const double*)`
     * @ingroup enrichment
     */
    template<class Phi, class G>
    inline double enrich_integrand(const Phi &phi, const G &g, double *x) {
        return varCoeff(x) * phi.value(x) * g.value(x);
    }

    /**
     * @brief Integrand of \f$\int\kappa\,v\,w\,dx\f$ at the point \p x (bilinear form of two functions).
     * @tparam V function with `value(const double*)`
     * @tparam W function with `value(const double*)`
     * @ingroup enrichment
     */
    template<class V, class W>
    inline double enrich_integrand_pair(const V &v, const W &w, double *x) {
        return varCoeff(x) * v.value(x) * w.value(x);
    }
    /// @}


    int c=1;
    static constexpr int c_center_default = 1000;
    int c_center=c_center_default;   ///< sample factor for the cells that touch the centre (1/2,...,1/2)
    bool radialCentre = true;        ///< centre cells: radial importance sampling (integrationCentre) instead of uniform
    double radialFraction = 0.5;     ///< centre cells: share of radial samples, the rest uniform (defensive mixture)
    /// known singular part of varCoeff; if enabled, the centre cells use the singularity subtraction
    /// (integrationSubtract, takes precedence over radialCentre). 3D only.
    SingularPart singular;
    /// sample points: false = pseudo-random (MC), true = randomly shifted Halton (randomised QMC), see generatePoints
    bool qmc = false;


    inline double integration(CellDimension& cell, CellIndexDirection& dirP, CellIndexDirection& dirQ){
        FunctionClass functionClass(cell,dirP,dirQ);
        double value = 1.0;

        int numberMC = 1;
        int l=0;

        for(int d=0; d<DimensionSparseGrid;d++){
            l+=cell.getDepth(d)-1;

        }


        int vol_cell= POW2(unsigned (l));


        if(vol_cell>dofs) numberMC=1;
        else numberMC= dofs/vol_cell;

        numberMC*=c;


        // cells whose closure contains the centre (1/2,...,1/2) (Coulomb singularity): c_center times more samples
        bool touchesCentre = true;
        for (int d=0; d<DimensionSparseGrid;d++)
        {
            if (cell.getLeftBoundary(d) > 0.5 || cell.getRightBoundary(d) < 0.5)
            {
                touchesCentre = false;
                break;
            }
        }
        if (touchesCentre) numberMC*=c_center;

        if (touchesCentre && singular.enabled && DimensionSparseGrid == 3) {
            double mean = 0.0;
            if (integrationSubtract(cell, functionClass, numberMC, mean)) return (1.0/vol_cell)*mean;
        }

        if (touchesCentre && radialCentre) {
            double mean = 0.0;
            if (integrationCentre(cell, functionClass, numberMC, mean)) return (1.0/vol_cell)*mean;
            // centre not at a corner of the cell: uniform sampling below
        }







        double sum=0.0;

        // generator of this cell: same samples for all (dirP, dirQ) of the cell, independent of threads/ranks
        {
            int depth[DimensionSparseGrid];
            double left[DimensionSparseGrid], right[DimensionSparseGrid];
            cellGeometry(cell, depth, left, right);
            generatePoints(depth, left, right, numberMC, [&](double *x) {
                sum += varCoeff(x) * functionClass.evaluation(x);
            });
        }
        value = (1.0/vol_cell)*(sum/double(numberMC));

        return value;



    }

    /**
     * @brief Importance sampling in a cell that has the centre \f$c=(1/2,\dots,1/2)\f$ (Coulomb singularity) as a
     *        corner. The coefficient varCoeff is not changed; it is only evaluated at other points.
     *
     * Samples from the mixture \f$p=(1-f)\,p_{\rm unif}+f\,p_{\rm rad}\f$, \f$f\f$ = radialFraction, with
     * \f$p_{\rm unif}=1/|Z|\f$ and the radial density around the corner
     * \f$p_{\rm rad}(x)=1/(|\Omega|\,R(\omega)\,r^{D-1})\f$: direction \f$\omega\f$ uniform on the unit-sphere orthant
     * pointing into the cell (\f$|\Omega|=|S^{D-1}|/2^D\f$), radius \f$r\sim U(0,R(\omega))\f$,
     * \f$R(\omega)=\min_d h_d/\omega_d\f$ (distance to the cell boundary). For \f$\kappa\sim1/r\f$ the weighted integrand
     * \f$\kappa\,\varphi_p\varphi_q/p\f$ is bounded; the estimator is unbiased for every \f$\kappa\f$. The uniform part
     * keeps it robust for strongly anisotropic cells (defensive importance sampling).
     * Same per-cell generator as integration(), hence reproducible.
     * @param[out] mean estimate of \f$\frac1{|Z|}\int_Z\kappa\,\varphi_p\varphi_q\,dx\f$ (what the uniform mean estimates)
     * @return false if the centre is not a corner of the cell (then nothing is computed)
     */
    /**
     * @brief Singularity subtraction in a cell \f$Z\f$ with the centre \f$c\f$ as a corner:
     * \f[ \int_Z\kappa f = f(c)\int_Z s + \int_Z\bigl(\kappa f - s\,f(c)\bigr),\qquad f=v_P v_Q, \f]
     * \f$s\f$ = singular (SingularPart), first term exact (closed form), second term bounded, uniform MC with the
     * per-cell generator. varCoeff is only evaluated, not changed.
     * @param[out] mean estimate of \f$\frac1{|Z|}\int_Z\kappa f\f$ (what the uniform mean estimates)
     * @return false if the centre is not a corner of the cell
     */
    template<class FC>
    inline bool integrationSubtract(CellDimension& cell, FC& functionClass, int numberMC, double& mean){
        constexpr int D = DimensionSparseGrid;
        double a[D], centre[D], vol = 1.0;
        for (int d = 0; d < D; d++) {
            const double l = cell.getLeftBoundary(d), r = cell.getRightBoundary(d);
            if (l != 0.5 && r != 0.5) return false;
            a[d] = r - l;
            vol *= a[d];
            centre[d] = 0.5;
        }
        const double fc = functionClass.evaluation(centre);
        const double exactPart = (fc != 0.0) ? fc * singular.boxIntegral(a) / vol : 0.0;

        double sum = 0.0;
        int depthC[D];
        double leftC[D], rightC[D];
        cellGeometry(cell, depthC, leftC, rightC);
        generatePoints(depthC, leftC, rightC, numberMC, [&](double *x) {
            sum += varCoeff(x) * functionClass.evaluation(x) - singular.value(x) * fc;
        });
        mean = sum / double(numberMC) + exactPart;
        return true;
    }

    template<class FC>
    inline bool integrationCentre(CellDimension& cell, FC& functionClass, int numberMC, double& mean){
        constexpr int D = DimensionSparseGrid;
        double corner[D], sgn[D], h[D], vol = 1.0;
        for (int d = 0; d < D; d++) {
            h[d] = cell.getRightBoundary(d) - cell.getLeftBoundary(d);
            vol *= h[d];
            if (cell.getLeftBoundary(d) == 0.5) { corner[d] = 0.5; sgn[d] = 1.0; }
            else if (cell.getRightBoundary(d) == 0.5) { corner[d] = 0.5; sgn[d] = -1.0; }
            else return false;
        }
        // |Omega| = surface of the unit sphere in R^D / 2^D
        const double omega = 2.0 * std::pow(M_PI, 0.5 * D) / std::tgamma(0.5 * D) / double(1 << D);

        // radial density at local coordinates y = sgn (x - corner) >= 0
        auto pRadial = [&](const double *y) {
            double r2 = 0.0;
            for (int d = 0; d < D; d++) r2 += y[d] * y[d];
            const double r = std::sqrt(r2);
            if (r <= 0.0) return std::numeric_limits<double>::infinity();
            double R = std::numeric_limits<double>::infinity();
            for (int d = 0; d < D; d++) if (y[d] > 0.0) R = std::min(R, h[d] * r / y[d]);
            return 1.0 / (omega * R * std::pow(r, D - 1));
        };

        std::mt19937 gen = cellGenerator(cell);
        std::uniform_real_distribution<double> U(0.0, 1.0);
        std::normal_distribution<double> N(0.0, 1.0);

        double sum = 0.0;
        for (int j = 0; j < numberMC; j++) {
            double y[D];
            if (U(gen) < radialFraction) {
                double w[D], norm2;
                do {
                    norm2 = 0.0;
                    for (int d = 0; d < D; d++) { w[d] = std::abs(N(gen)); norm2 += w[d] * w[d]; }
                } while (norm2 == 0.0);
                const double norm = std::sqrt(norm2);
                double R = std::numeric_limits<double>::infinity();
                for (int d = 0; d < D; d++) { w[d] /= norm; if (w[d] > 0.0) R = std::min(R, h[d] / w[d]); }
                const double r = U(gen) * R;
                for (int d = 0; d < D; d++) y[d] = r * w[d];
            } else {
                for (int d = 0; d < D; d++) y[d] = U(gen) * h[d];
            }
            const double p = (1.0 - radialFraction) / vol + radialFraction * pRadial(y);
            double x[D];
            for (int d = 0; d < D; d++) x[d] = corner[d] + sgn[d] * y[d];
            sum += varCoeff(x) * functionClass.evaluation(x) / (p * vol);
        }
        mean = sum / double(numberMC);
        return true;
    }
    class FunctionClass{


    public:
        FunctionClass (CellDimension& cell_, CellIndexDirection& dirP_, CellIndexDirection &dirQ_): cell(cell_),dirP(dirP_),dirQ(dirQ_){

            for(int i=0; i<DimensionSparseGrid; i++){
                double h = cell.getRightBoundary(i)-cell.getLeftBoundary(i);

                meshwidth[i]=h;

            }

        }
        double evaluation(double* x){






            double value = 1.0;

            for(int i = 0; i < DimensionSparseGrid; ++i )
            {

                // === Muliply by the first base function ===
                if(dirP.getDirection(i)==Left){
                    // p(x) = (x-b)/(a-b)=(b-x)/h
                    value *= (cell.getRightBoundary(i)-x[i]) / (meshwidth[i]);

                }else{
                    // p(x) = (x-a)/(b-a)
                    value *= (x[i] - cell.getLeftBoundary(i)) / (meshwidth[i]);
                }

                // === Muliply by the second base function ===
                if(dirQ.getDirection(i)==Left){
                    // p(x) = (x-b)/(a-b)=(b-x)/h
                    value *= (cell.getRightBoundary(i)-x[i]) / (meshwidth[i]);


                }else{
                    // p(x) = (x-a)/(b-a)
                    value *= (x[i] - cell.getLeftBoundary(i)) / (meshwidth[i]);
                }


            }





            return value;
        };






    private:

        double meshwidth[DimensionSparseGrid];
        CellDimension cell;
        CellIndexDirection dirP;
        CellIndexDirection dirQ;


    };
    F varCoeff;
    int dofs;
    std::random_device rd;
    std::uniform_real_distribution<> dist[DimensionSparseGrid];
    unsigned int baseSeed = 0;   ///< base seed of the per-cell generators

    /// generator seeded from (baseSeed, depth and left boundary of the cell); thread-safe, reproducible
    std::mt19937 cellGenerator(CellDimension &cell) const {
        int depth[DimensionSparseGrid];
        double left[DimensionSparseGrid];
        for (int d = 0; d < DimensionSparseGrid; d++) {
            depth[d] = cell.getDepth(d);
            left[d] = cell.getLeftBoundary(d);
        }
        return cellGeneratorFrom(depth, left);
    }

public:
    /// generator of the cell with depth \p depth and left boundary \p left (same as cellGenerator(cell))
    std::mt19937 cellGeneratorFrom(const int *depth, const double *left) const {
        auto mix = [](uint64_t h, uint64_t v) { return h ^ (v + 0x9E3779B97F4A7C15ULL + (h << 6) + (h >> 2)); };
        uint64_t h = 1469598103934665603ULL ^ uint64_t(baseSeed);
        for (int d = 0; d < DimensionSparseGrid; d++) {
            h = mix(h, uint64_t(int64_t(depth[d])));
            const double lb = left[d];
            uint64_t bits;
            std::memcpy(&bits, &lb, sizeof(bits));
            h = mix(h, bits);
        }
        std::seed_seq seq{uint32_t(h), uint32_t(h >> 32)};
        return std::mt19937(seq);
    }

    /// number of samples integration() uses in the cell (same formula: c * max(1, dofs/2^l), x c_center at the centre)
    int samplesForCell(const int *depth, const double *left, const double *right) const {
        int l = 0;
        for (int d = 0; d < DimensionSparseGrid; d++) l += depth[d] - 1;
        const int vol_cell = POW2(unsigned(l));
        int numberMC = (vol_cell > dofs) ? 1 : dofs / vol_cell;
        numberMC *= c;
        bool touchesCentre = true;
        for (int d = 0; d < DimensionSparseGrid; d++)
            if (left[d] > 0.5 || right[d] < 0.5) touchesCentre = false;
        if (touchesCentre) numberMC *= c_center;
        return numberMC;
    }

    /**
     * @brief Calls \p callback(x) for exactly the uniform sample points integration() uses in the cell (same generator,
     *        same order, same number). Cell of depth \p depth = cell of width \f$2^{-(t_d-1)}\f$ (CellDimension
     *        convention), i.e. the support cells of nodal hats of level \f$t_d-1\f$. Valid for the uniform and the
     *        subtraction path of integration(), not for the radial importance sampling (radialCentre without singular).
     * @return number of samples
     */
    template<class Callback>
    int forEachCellSample(const int *depth, const double *left, const double *right, Callback callback) const {
        const int n = samplesForCell(depth, left, right);
        generatePoints(depth, left, right, n, callback);
        return n;
    }

    /// point set of the cell: qmc = false: pseudo-random uniform (per-cell generator);
    /// qmc = true: randomly shifted Halton sequence (bases 2, 3, 5, ...; shift from the per-cell generator,
    /// Cranley-Patterson randomisation, unbiased). The only place where sample points are made (integration(),
    /// integrationSubtract(), forEachCellSample()), so A and a cell-based coupling always use the same points.
    template<class Callback>
    void generatePoints(const int *depth, const double *left, const double *right, int n, Callback callback) const {
        std::mt19937 gen = cellGeneratorFrom(depth, left);
        double x[DimensionSparseGrid];
        if (!qmc) {
            for (int j = 0; j < n; j++) {
                for (int d = 0; d < DimensionSparseGrid; d++) x[d] = std::uniform_real_distribution<>(left[d], right[d])(gen);
                callback(x);
            }
            return;
        }
        static const int primes[12] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
        double shift[DimensionSparseGrid];
        for (int d = 0; d < DimensionSparseGrid; d++) shift[d] = std::uniform_real_distribution<>(0.0, 1.0)(gen);
        for (int j = 0; j < n; j++) {
            for (int d = 0; d < DimensionSparseGrid; d++) {
                double u = radicalInverse(unsigned(j + 1), primes[d]) + shift[d];
                if (u >= 1.0) u -= 1.0;
                x[d] = left[d] + u * (right[d] - left[d]);
            }
            callback(x);
        }
    }

    static double radicalInverse(unsigned j, int base) {
        double inv = 1.0 / base, f = inv, r = 0.0;
        while (j > 0) {
            r += f * double(j % unsigned(base));
            j /= unsigned(base);
            f *= inv;
        }
        return r;
    }

    static void cellGeometry(CellDimension &cell, int *depth, double *left, double *right) {
        for (int d = 0; d < DimensionSparseGrid; d++) {
            depth[d] = cell.getDepth(d);
            left[d] = cell.getLeftBoundary(d);
            right[d] = cell.getRightBoundary(d);
        }
    }

    /// coefficient (black box)
    double coefficient(double *x) const { return varCoeff(x); }
};


template <typename F>
class RHS_MC: public StencilTemplate{

public:

    RHS_MC(AdaptiveSparseGrid& grid_, const F &varCoeff_, int c_) : StencilTemplate(grid_), varCoeff(varCoeff_), c(c_){
        dofs=grid.getDOFS();
        gen =std::mt19937(rd());
    };


    int c=1;


    inline double integration(CellDimension& cell, CellIndexDirection& dirP, CellIndexDirection& dirQ){
        FunctionClass functionClass(cell,dirP,dirQ);
        double value = 1.0;

        int numberMC = 1;
        int l=0;

        for(int d=0; d<DimensionSparseGrid;d++){
            l+=cell.getDepth(d)-1;

        }


        int vol_cell= POW2(unsigned (l));


        if(vol_cell>dofs) numberMC=1;
        else numberMC= dofs/vol_cell;

        numberMC*=c;







        double sum=0.0;


        for(int j=0; j<numberMC;j++){
            double x[DimensionSparseGrid];
            for(int d=0;d<DimensionSparseGrid;d++){
                x[d]=std::uniform_real_distribution<>(cell.getLeftBoundary(d),cell.getRightBoundary(d))(gen);
            }
            double vC = varCoeff(x)*functionClass.evaluation(x);

            sum+=vC;
        }
        value = (1.0/vol_cell)*(sum/double(numberMC));

        return value;



    }
    class FunctionClass{


    public:
        FunctionClass (CellDimension& cell_, CellIndexDirection& dirP_, CellIndexDirection &dirQ_): cell(cell_),dirP(dirP_),dirQ(dirQ_){

            for(int i=0; i<DimensionSparseGrid; i++){
                double h = cell.getRightBoundary(i)-cell.getLeftBoundary(i);

                meshwidth[i]=h;

            }

        }
        double evaluation(double* x){

            double value = 1.0;

            for(int i = 0; i < DimensionSparseGrid; ++i )
            {

                // === Muliply by the first base function ===
                if(dirP.getDirection(i)==Left){
                    // p(x) = (x-b)/(a-b)=(b-x)/h
                    value *= (cell.getRightBoundary(i)-x[i]) / (meshwidth[i]);

                }else{
                    // p(x) = (x-a)/(b-a)
                    value *= (x[i] - cell.getLeftBoundary(i)) / (meshwidth[i]);
                }

                // === Muliply by the second base function ===
                if(dirQ.getDirection(i)==Left){
                    // p(x) = (x-b)/(a-b)=(b-x)/h
                    value *= (cell.getRightBoundary(i)-x[i]) / (meshwidth[i]);


                }else{
                    // p(x) = (x-a)/(b-a)
                    value *= (x[i] - cell.getLeftBoundary(i)) / (meshwidth[i]);
                }


            }





            return value;
        };






    private:

        double meshwidth[DimensionSparseGrid];
        CellDimension cell;
        CellIndexDirection dirP;
        CellIndexDirection dirQ;


    };
    F varCoeff;
    int dofs;
    std::random_device rd;
    std::uniform_real_distribution<> dist[DimensionSparseGrid];
    std::mt19937 gen;
};


#endif //RUN_STENCILMC_H
