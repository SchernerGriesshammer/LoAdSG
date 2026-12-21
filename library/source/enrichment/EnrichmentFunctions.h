/**
 * @file EnrichmentFunctions.h
 * @ingroup enrichment
 * @brief Enrichment functions \f$g\f$: a smooth peak (tests, any dimension), the hydrogen Slater function (3D) and
 *        the helium product of Slater orbitals (6D).
 *
 * Interface of an enrichment function (coordinates of the unit cube \f$[0,1]^D\f$):
 * @code
 *   double value(const double* x) const;                   // g(x)            (always)
 *   void   gradient(const double* x, double* grad) const;  // grad g(x)       (MatrixVectorEnriched, gradient form)
 *   double minusLaplace(const double* x) const;            // -Lap g(x)       (EnrichmentCouplingMC, load form)
 * @endcode
 */

#ifndef LOADSG_ENRICHMENTFUNCTIONS_H
#define LOADSG_ENRICHMENTFUNCTIONS_H

#include <algorithm>
#include <cmath>


/**
 * @ingroup enrichment
 * @brief Peak \f$u(x)=4^D\prod_d x_d(1-x_d)\,\exp(-\beta|x-x_0|^2)\f$, in \f$H^1_0([0,1]^D)\f$.
 *
 * Sharp for large \f$\beta\f$ and therefore hard for sparse grids. Used as exact solution and, with other
 * \f$\beta\f$ or \f$x_0\f$, as (imperfect) enrichment function in the Poisson example.
 */
struct PeakEnrichment {
    double beta;                          ///< width parameter
    double x0[DimensionSparseGrid];       ///< centre

    /// centre \f$x_0=(c,\dots,c)\f$
    PeakEnrichment(double beta_, double c) : beta(beta_) {
        for (int d = 0; d < DimensionSparseGrid; d++) x0[d] = c;
    }

    /// arbitrary centre (array of length DimensionSparseGrid)
    PeakEnrichment(double beta_, const double *centre) : beta(beta_) {
        for (int d = 0; d < DimensionSparseGrid; d++) x0[d] = centre[d];
    }

    double value(const double *x) const {
        double B = 1.0, r2 = 0.0;
        for (int d = 0; d < DimensionSparseGrid; d++) {
            B *= 4.0 * x[d] * (1.0 - x[d]);
            r2 += (x[d] - x0[d]) * (x[d] - x0[d]);
        }
        return B * std::exp(-beta * r2);
    }

    void gradient(const double *x, double *grad) const {
        double b[DimensionSparseGrid], r2 = 0.0;
        for (int d = 0; d < DimensionSparseGrid; d++) {
            b[d] = 4.0 * x[d] * (1.0 - x[d]);
            r2 += (x[d] - x0[d]) * (x[d] - x0[d]);
        }
        const double G = std::exp(-beta * r2);
        double B = 1.0;
        for (int d = 0; d < DimensionSparseGrid; d++) B *= b[d];
        for (int d = 0; d < DimensionSparseGrid; d++) {
            double rest = 1.0;
            for (int e = 0; e < DimensionSparseGrid; e++) if (e != d) rest *= b[e];
            const double dB = 4.0 * (1.0 - 2.0 * x[d]) * rest;
            grad[d] = dB * G + B * (-2.0 * beta * (x[d] - x0[d])) * G;
        }
    }

    /// \f$-\Delta(BG) = -(G\Delta B + 2\nabla B\cdot\nabla G + B\Delta G)\f$
    double minusLaplace(const double *x) const {
        double b[DimensionSparseGrid], r2 = 0.0;
        for (int d = 0; d < DimensionSparseGrid; d++) {
            b[d] = 4.0 * x[d] * (1.0 - x[d]);
            r2 += (x[d] - x0[d]) * (x[d] - x0[d]);
        }
        const double G = std::exp(-beta * r2);
        double B = 1.0;
        for (int d = 0; d < DimensionSparseGrid; d++) B *= b[d];

        double lapB = 0.0, gradBgradG = 0.0;
        for (int d = 0; d < DimensionSparseGrid; d++) {
            double rest = 1.0;
            for (int e = 0; e < DimensionSparseGrid; e++) if (e != d) rest *= b[e];
            lapB += -8.0 * rest;
            gradBgradG += 4.0 * (1.0 - 2.0 * x[d]) * rest * (-2.0 * beta * (x[d] - x0[d]) * G);
        }
        const double lapG = (4.0 * beta * beta * r2 - 2.0 * beta * DimensionSparseGrid) * G;
        return -(G * lapB + 2.0 * gradBgradG + B * lapG);
    }
};


#if DimensionSparseGrid == 3
/**
 * @ingroup enrichment
 * @brief Slater function for the hydrogen atom, \f$g = e^{-\zeta|y|}\f$, \f$y=s(2x-1)\f$ (3D only).
 *
 * Scaling as in solve_schroedinger_hydro_simple.cpp: on \f$[0,1]^3\f$ the operator is
 * \f$-\Delta_x + \kappa\f$ with \f$\kappa = -8s/|2x-1| + \hat c\f$ (the shift \f$\hat c\f$ = shiftvalue).
 * \f$\zeta=1\f$ is the exact ground state (up to normalisation).
 *
 * - \f$\nabla_x g = -2\zeta s\,\frac{2x-1}{|2x-1|}\,g\f$, bounded (\f$|\nabla_x g|=2\zeta s\,g\f$)
 * - \f$-\Delta_x g = (-4s^2\zeta^2 + 8s\zeta/|2x-1|)\,g\f$
 *
 * Self terms over \f$\mathbb R^3\f$ (\f$g\f$ does not vanish on \f$\partial[0,1]^3\f$; \f$dx=dy/(2s)^3\f$):
 * \f[ B_{gg}=\frac{\pi}{\zeta^3(2s)^3},\qquad A_{gg}=B_{gg}\,(4s^2\zeta^2-8s^2\zeta+\hat c),\qquad
 *     \frac{A_{gg}}{B_{gg}} = 8s^2\Bigl(\frac{\zeta^2}{2}-\zeta\Bigr)+\hat c. \f]
 * The potential cutoff (CUTCOEFF) is ignored in \f$A_{gg}\f$; its effect is \f$O(\mathrm{CUTCOEFF}^{-2})\f$.
 */
struct HydrogenSlaterEnrichment {
    double s;       ///< half width of the physical box \f$[-s,s]^3\f$
    double zeta;    ///< Slater exponent
    double shift;   ///< operator shift \f$\hat c\f$, the same constant that is added in var_coeff

    HydrogenSlaterEnrichment(double s_, double zeta_, double shift_) : s(s_), zeta(zeta_), shift(shift_) {}

    /// \f$|2x-1|\f$
    inline double rUnit(const double *x) const {
        double r = 0.0;
        for (int d = 0; d < DimensionSparseGrid; d++) {
            const double cd = 2.0 * x[d] - 1.0;
            r += cd * cd;
        }
        return std::sqrt(r);
    }

    inline double value(const double *x) const { return std::exp(-zeta * s * rUnit(x)); }

    inline void gradient(const double *x, double *grad) const {
        const double r = rUnit(x);
        const double gx = std::exp(-zeta * s * r);
        for (int d = 0; d < DimensionSparseGrid; d++)
            grad[d] = (r > 1e-15) ? -2.0 * zeta * s * (2.0 * x[d] - 1.0) / r * gx : 0.0;
    }

    inline double minusLaplace(const double *x) const {
        const double r = std::max(rUnit(x), 1e-15);   // r = 0 has probability zero
        return (-4.0 * s * s * zeta * zeta + 8.0 * s * zeta / r) * std::exp(-zeta * s * r);
    }

    /// singular strength of \f$-\Delta_x g\f$: \f$-\Delta_x g = 8s\zeta\,g/|2x-1| + \text{regular}\f$ (for the
    /// singularity subtraction in EnrichmentCouplingMC; distance scaling beta = 2)
    inline double minusLaplaceSingular() const { return 8.0 * s * zeta; }

    /// \f$B_{gg}=\int_{\mathbb R^3} g^2\,dx\f$
    inline double Bgg() const { return M_PI / (zeta * zeta * zeta * 8.0 * s * s * s); }

    /// \f$A_{gg}=\int_{\mathbb R^3}|\nabla g|^2+\kappa g^2\,dx\f$ (without cutoff)
    inline double Agg() const { return Bgg() * (4.0 * s * s * zeta * zeta - 8.0 * s * s * zeta + shift); }

    /// discrete eigenvalue that corresponds to \f$g\f$ alone, \f$A_{gg}/B_{gg}\f$
    inline double rayleigh() const { return Agg() / Bgg(); }

    /// energy (atomic units) that corresponds to \f$g\f$ alone, \f$\zeta^2/2-\zeta\f$
    inline double energy() const { return 0.5 * zeta * zeta - zeta; }
};
#endif // DimensionSparseGrid == 3


#if DimensionSparseGrid == 6
/**
 * @ingroup enrichment
 * @brief Product of Slater orbitals for the helium atom, \f$g = e^{-\zeta(|y_1|+|y_2|)}\f$,
 *        \f$y_i=s(2x_i-1)\f$, \f$x=(x_1,x_2)\in[0,1]^6\f$ (6D only).
 *
 * Scaling as in matrix_schroedinger_6d.cpp: on \f$[0,1]^6\f$ the operator is \f$-\Delta_x+\kappa\f$ with
 * \f$\kappa = -16s/|2x_1-1| - 16s/|2x_2-1| + 4s/|x_1-x_2| + \hat c\f$, \f$E=(\lambda-\hat c)/(8s^2)\f$.
 * \f$\zeta=27/16\f$ is the variational optimum of this ansatz (\f$E=-729/256\approx-2.8477\f$). The ansatz has the
 * electron-nucleus cusps, but not the electron-electron cusp at \f$x_1=x_2\f$.
 *
 * With \f$r_i=|2x_i-1|\f$:
 * - \f$\partial_{x_{i,d}} g = -2\zeta s\,(2x_{i,d}-1)/r_i\;g\f$
 * - \f$-\Delta_x g = \sum_i(-4s^2\zeta^2 + 8s\zeta/r_i)\,g\f$
 *
 * Self terms over \f$\mathbb R^6\f$ (\f$dx=dy/(2s)^6\f$):
 * \f[ B_{gg}=\Bigl(\frac{\pi}{\zeta^3(2s)^3}\Bigr)^2,\qquad
 *     \frac{A_{gg}}{B_{gg}} = 8s^2\Bigl(\zeta^2-\frac{27}{8}\zeta\Bigr)+\hat c, \f]
 * from \f$E(\zeta)=\zeta^2-2Z\zeta+\frac58\zeta\f$ (kinetic, nuclear attraction \f$Z=2\f$, electron repulsion).
 * The potential cutoffs (CUTCOEFF) are ignored in \f$A_{gg}\f$.
 */
struct HeliumSlaterEnrichment {
    double s;       ///< half width of the physical box \f$[-s,s]^6\f$
    double zeta;    ///< Slater exponent (effective nuclear charge)
    double shift;   ///< operator shift \f$\hat c\f$, the same constant that is added in var_coeff

    HeliumSlaterEnrichment(double s_, double zeta_, double shift_) : s(s_), zeta(zeta_), shift(shift_) {}

    /// \f$|2x_i-1|\f$ of electron \p i (coordinates 3i, 3i+1, 3i+2)
    inline double rUnit(const double *x, int i) const {
        double r = 0.0;
        for (int d = 3 * i; d < 3 * i + 3; d++) {
            const double cd = 2.0 * x[d] - 1.0;
            r += cd * cd;
        }
        return std::sqrt(r);
    }

    inline double value(const double *x) const { return std::exp(-zeta * s * (rUnit(x, 0) + rUnit(x, 1))); }

    inline void gradient(const double *x, double *grad) const {
        const double r[2] = {rUnit(x, 0), rUnit(x, 1)};
        const double gx = std::exp(-zeta * s * (r[0] + r[1]));
        for (int d = 0; d < 6; d++) {
            const double ri = r[d / 3];
            grad[d] = (ri > 1e-15) ? -2.0 * zeta * s * (2.0 * x[d] - 1.0) / ri * gx : 0.0;
        }
    }

    inline double minusLaplace(const double *x) const {
        const double r0 = std::max(rUnit(x, 0), 1e-15), r1 = std::max(rUnit(x, 1), 1e-15);   // r = 0: probability 0
        return (-8.0 * s * s * zeta * zeta + 8.0 * s * zeta * (1.0 / r0 + 1.0 / r1)) * std::exp(-zeta * s * (r0 + r1));
    }

    /// \f$B_{gg}=\int_{\mathbb R^6} g^2\,dx\f$
    inline double Bgg() const {
        const double b1 = M_PI / (zeta * zeta * zeta * 8.0 * s * s * s);
        return b1 * b1;
    }

    /// \f$A_{gg}=\int_{\mathbb R^6}|\nabla g|^2+\kappa g^2\,dx\f$ (without cutoff)
    inline double Agg() const { return Bgg() * (8.0 * s * s * energy() + shift); }

    /// discrete eigenvalue that corresponds to \f$g\f$ alone, \f$A_{gg}/B_{gg}\f$
    inline double rayleigh() const { return Agg() / Bgg(); }

    /// energy (atomic units) that corresponds to \f$g\f$ alone, \f$\zeta^2-27\zeta/8\f$
    inline double energy() const { return zeta * zeta - 27.0 / 8.0 * zeta; }
};
#endif // DimensionSparseGrid == 6

#endif //LOADSG_ENRICHMENTFUNCTIONS_H
