/**
 * @file SingularPart.h
 * @brief Known singular part of a coefficient, \f$s(x)=\sigma\min\bigl(1/(\beta|x-c|),\,K\bigr)\f$ with
 *        \f$c=(1/2,\dots,1/2)\f$, and its exact integral over a box with a corner at \f$c\f$ (3D).
 *
 * Used for the singularity subtraction in StencilMC and EnrichmentCouplingMC: in a cell \f$Z\f$ with corner
 * \f$c\f$,
 * \f[ \int_Z \kappa f = f(c)\int_Z s\;+\;\int_Z\bigl(\kappa f - s\,f(c)\bigr), \f]
 * the first integral is exact, the second has a bounded integrand (\f$\kappa-s\f$ regular, \f$f-f(c)=O(|x-c|)\f$)
 * and is integrated by MC. The coefficient \f$\kappa\f$ itself is not changed (only evaluated).
 *
 * Hydrogen (solve_schroedinger_hydro_simple.cpp): \f$\kappa=-8s\min(1/|2x-1|,K)+\hat c\f$, i.e.
 * \f$\sigma=-8s\f$, \f$\beta=2\f$, \f$K\f$ = CUTCOEFF.
 */

#ifndef LOADSG_SINGULARPART_H
#define LOADSG_SINGULARPART_H

#include <cmath>
#include <algorithm>

/// \f$\int_0^a\int_0^b\int_0^c (x^2+y^2+z^2)^{-1/2}\,dz\,dy\,dx\f$ (closed form)
inline double boxIntegralInverseDistance3D(double a, double b, double c) {
    const double d = std::sqrt(a * a + b * b + c * c);
    return b * c * std::log((a + d) / std::sqrt(b * b + c * c))
           + a * c * std::log((b + d) / std::sqrt(a * a + c * c))
           + a * b * std::log((c + d) / std::sqrt(a * a + b * b))
           - 0.5 * a * a * std::atan(b * c / (a * d))
           - 0.5 * b * b * std::atan(a * c / (b * d))
           - 0.5 * c * c * std::atan(a * b / (c * d));
}

struct SingularPart {
    bool enabled = false;   ///< singularity subtraction on/off
    double sigma = 0.0;     ///< strength
    double beta = 2.0;      ///< scaling of the distance (hydrogen: |2x-1| = 2|x-c|)
    double cut = 1e300;     ///< cutoff K of 1/(beta r)

    /// \f$1/(\beta|x-c|)\f$ without cutoff (for singular parts of other functions, e.g. \f$-\Delta g\f$)
    static double inverseDistance(const double *x, double beta) {
        double r2 = 0.0;
        for (int d = 0; d < DimensionSparseGrid; d++) r2 += (x[d] - 0.5) * (x[d] - 0.5);
        const double r = std::sqrt(r2);
        return (r > 1e-300) ? 1.0 / (beta * r) : 1e300;
    }

    /// \f$s(x)=\sigma\min(1/(\beta|x-c|),K)\f$
    double value(const double *x) const { return sigma * std::min(inverseDistance(x, beta), cut); }

    /// \f$\int_Z 1/(\beta|x-c|)\,dx\f$ over the box with corner \f$c\f$ and side lengths \p a (no cutoff, 3D)
    double boxInverseDistance(const double *a) const {
        return boxIntegralInverseDistance3D(a[0], a[1], a[2]) / beta;
    }

    /// \f$\int_Z s\,dx\f$ over the box with corner \f$c\f$ and side lengths \p a (3D); the cutoff is taken into
    /// account if its ball \f$|x-c|<1/(\beta K)\f$ lies inside the box (otherwise it is ignored, O(K^{-2}))
    double boxIntegral(const double *a) const {
        double I = boxInverseDistance(a);
        const double rho0 = 1.0 / (beta * cut);
        if (rho0 < std::min(a[0], std::min(a[1], a[2])))
            I -= 0.5 * M_PI * (rho0 * rho0 / (2.0 * beta) - cut * rho0 * rho0 * rho0 / 3.0);   // octant of the ball
        return sigma * I;
    }
};

#endif //LOADSG_SINGULARPART_H
