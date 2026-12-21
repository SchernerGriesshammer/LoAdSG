/**
 * @file Prewavelet.h
 * @ingroup enrichment
 * @brief Prewavelet basis functions \f$\varphi_p\f$ as evaluable functions (value, gradient, support cells).
 *
 * The prewavelet of an inner grid point \f$p=(i_d 2^{-t_d})_{d}\f$ with depth \f$T(p)=(t_d)_d\f$
 * is the tensor product of 1D prewavelets,
 * \f[ \varphi_p(x) = \prod_{d=1}^{D} \psi_{i_d,t_d}(x_d). \f]
 * The 1D prewavelet on level \f$t\f$ (\f$h=2^{-t}\f$, point \f$x=ih\f$, \f$i\f$ odd) is a linear combination of
 * the nodal hats \f$v_y(s)=\max(0,1-|s-y|/h)\f$ of the same level:
 *
 * | case                         | \f$\psi_{i,t}\f$ |
 * |------------------------------|------------------|
 * | \f$t=1\f$                    | \f$v_x\f$ |
 * | inner, \f$1<i<2^t-1\f$       | \f$0.1v_{x-2h}-0.6v_{x-h}+v_x-0.6v_{x+h}+0.1v_{x+2h}\f$ |
 * | left boundary, \f$i=1\f$     | \f$0.9v_x-0.6v_{x+h}+0.1v_{x+2h}\f$ |
 * | right boundary, \f$i=2^t-1\f$| \f$0.1v_{x-2h}-0.6v_{x-h}+0.9v_x\f$ |
 *
 * These are the coefficients of IndexDimension::nextFiveP (homogeneous Dirichlet conditions; hats on the
 * boundary are dropped). Verified against calcNodalByPrew to machine precision.
 *
 * \f$\psi\f$ is linear on the cells \f$[x+kh,\,x+(k+1)h]\f$ of its support (6 cells inside, 4 at the boundary,
 * 2 for \f$t=1\f$). Integration routines loop over these cells, so the quadrature never crosses a kink.
 *
 * Constructing a Prewavelet costs about 35 ns (3D) and stores everything needed for the evaluation;
 * compared with an integration over its support (~1e-4 s) this is negligible.
 */

#ifndef LOADSG_PREWAVELET_H
#define LOADSG_PREWAVELET_H

#include <array>
#include <cmath>

#include "../indices/index.h"


/**
 * @ingroup enrichment
 * @brief One-dimensional prewavelet \f$\psi_{i,t}\f$ with homogeneous Dirichlet boundary conditions.
 */
class Prewavelet1D {
public:
    /// maximal number of nodal hats in the representation
    static const int maxHats = 5;

    /// default: the prewavelet of level 1 (the hat at 1/2)
    Prewavelet1D() : Prewavelet1D(1, 1) {}

    /**
     * @param index_ odd index \f$i\f$ of the point, \f$x=i\,2^{-t}\f$, \f$1\le i\le 2^t-1\f$
     * @param depth_ level \f$t\ge 1\f$
     */
    Prewavelet1D(long index_, int depth_) : index(index_), depth(depth_) {
        h = 1.0 / double(1L << depth);
        x = double(index) * h;

        const long lastIndex = (1L << depth) - 1;          // last inner index on this level
        const bool hasLeft = index > 1;                    // x - h is an inner point
        const bool hasRight = index < lastIndex;           // x + h is an inner point
        const double centre = (depth > 1 && !(hasLeft && hasRight)) ? 0.9 : 1.0;

        if (hasLeft) {
            addHat(-2, 0.1);
            addHat(-1, -0.6);
        }
        addHat(0, centre);
        if (hasRight) {
            addHat(1, -0.6);
            addHat(2, 0.1);
        }
    }

    /**
     * @brief Construct from the coordinate of a grid point.
     * @param coordinate coordinate \f$x\in(0,1)\f$ as returned by IndexDimension::coordinate(d)
     * @param depth level \f$t\ge1\f$ as returned by IndexDimension::getDepth(d)
     */
    static Prewavelet1D fromCoordinate(double coordinate, int depth) {
        return Prewavelet1D(std::lround(coordinate * double(1L << depth)), depth);
    }

    /// @name Evaluation
    /// @{

    /// value \f$\psi(s)\f$
    double value(double s) const {
        double v = 0.0;
        for (int k = 0; k < numberOfHats; k++) {
            const double r = std::abs(s - hatCentre(k)) / h;
            if (r < 1.0) v += coefficient[k] * (1.0 - r);
        }
        return v;
    }

    /// derivative \f$\psi'(s)\f$; at a kink the right-sided derivative is returned
    double derivative(double s) const {
        double v = 0.0;
        for (int k = 0; k < numberOfHats; k++) {
            const double r = (s - hatCentre(k)) / h;
            if (r >= -1.0 && r < 0.0) v += coefficient[k] / h;        // rising flank
            else if (r >= 0.0 && r < 1.0) v -= coefficient[k] / h;    // falling flank
        }
        return v;
    }
    /// @}

    /// @name Support and cells
    /// @{

    /// left end of the support
    double supportLeft() const { return x + (offset[0] - 1) * h; }

    /// right end of the support
    double supportRight() const { return x + (offset[numberOfHats - 1] + 1) * h; }

    /// true if \f$s\f$ lies in the open support
    bool inSupport(double s) const { return s > supportLeft() && s < supportRight(); }

    /// number of cells of width \f$h\f$ on which \f$\psi\f$ is linear
    int numberOfCells() const { return offset[numberOfHats - 1] - offset[0] + 2; }

    /// left end of cell \p c, \f$0\le c<\f$ numberOfCells()
    double cellLeft(int c) const { return supportLeft() + c * h; }
    /// @}

    /// @name Representation by nodal hats of level t
    /// @{
    int getNumberOfHats() const { return numberOfHats; }                     ///< number of hats (1, 3 or 5)
    int hatOffset(int k) const { return offset[k]; }                         ///< centre of hat k is x + offset*h
    double hatCentre(int k) const { return x + offset[k] * h; }             ///< centre of hat k
    double hatCoefficient(int k) const { return coefficient[k]; }           ///< coefficient of hat k
    /// @}

    double coordinate() const { return x; }     ///< coordinate \f$x=ih\f$ of the point
    double meshwidth() const { return h; }      ///< \f$h=2^{-t}\f$
    int getDepth() const { return depth; }      ///< level \f$t\f$
    long getIndex() const { return index; }     ///< odd index \f$i\f$

private:
    void addHat(int o, double c) {
        offset[numberOfHats] = o;
        coefficient[numberOfHats] = c;
        ++numberOfHats;
    }

    long index = 1;
    int depth = 1;
    double h = 0.5;
    double x = 0.5;
    int numberOfHats = 0;
    int offset[maxHats] = {0};
    double coefficient[maxHats] = {0.0};
};


/**
 * @ingroup enrichment
 * @brief Prewavelet \f$\varphi_p=\prod_d\psi_{i_d,t_d}\f$ of a grid point as an evaluable function.
 *
 * Satisfies the interface expected from an enrichment function (value(), gradient()), so a
 * prewavelet can itself be used as enrichment function, e.g. to test that Enrichment reproduces
 * a column of the stiffness matrix.
 */
class Prewavelet {
public:
    /// prewavelet of an inner grid point (all depths \f$\ge 1\f$)
    explicit Prewavelet(const IndexDimension &I) {
        for (int d = 0; d < DimensionSparseGrid; d++)
            psi[d] = Prewavelet1D::fromCoordinate(I.coordinate(d), I.getDepth(d));
    }

    /// tensor product of given 1D prewavelets
    explicit Prewavelet(const std::array<Prewavelet1D, DimensionSparseGrid> &psi_) : psi(psi_) {}

    /// value \f$\varphi_p(x)\f$
    double value(const double *x) const {
        double v = 1.0;
        for (int d = 0; d < DimensionSparseGrid; d++) {
            v *= psi[d].value(x[d]);
            if (v == 0.0) return 0.0;
        }
        return v;
    }

    /// partial derivative \f$\partial_d\varphi_p(x)=\psi_d'(x_d)\prod_{e\ne d}\psi_e(x_e)\f$
    double partialDerivative(const double *x, int d) const {
        double v = psi[d].derivative(x[d]);
        for (int e = 0; e < DimensionSparseGrid; e++)
            if (e != d) v *= psi[e].value(x[e]);
        return v;
    }

    /// gradient \f$\nabla\varphi_p(x)\f$, written to \p grad (length DimensionSparseGrid)
    void gradient(const double *x, double *grad) const {
        double val[DimensionSparseGrid];
        for (int d = 0; d < DimensionSparseGrid; d++) val[d] = psi[d].value(x[d]);
        for (int d = 0; d < DimensionSparseGrid; d++) {
            grad[d] = psi[d].derivative(x[d]);
            for (int e = 0; e < DimensionSparseGrid; e++)
                if (e != d) grad[d] *= val[e];
        }
    }

    /// true if \p x lies in the open support
    bool inSupport(const double *x) const {
        for (int d = 0; d < DimensionSparseGrid; d++)
            if (!psi[d].inSupport(x[d])) return false;
        return true;
    }

    /// number of cells of the support (tensor product of the 1D cells)
    long numberOfCells() const {
        long n = 1;
        for (int d = 0; d < DimensionSparseGrid; d++) n *= psi[d].numberOfCells();
        return n;
    }

    /**
     * @brief Geometry of cell \p c of the support.
     * @param c cell number, \f$0\le c<\f$ numberOfCells()
     * @param[out] left lower left corner of the cell
     * @param[out] width edge lengths of the cell
     */
    void cell(long c, double *left, double *width) const {
        for (int d = 0; d < DimensionSparseGrid; d++) {
            const int n = psi[d].numberOfCells();
            left[d] = psi[d].cellLeft(int(c % n));
            width[d] = psi[d].meshwidth();
            c /= n;
        }
    }

    /// 1D prewavelet in direction \p d
    const Prewavelet1D &direction(int d) const { return psi[d]; }

private:
    std::array<Prewavelet1D, DimensionSparseGrid> psi;
};

#endif //LOADSG_PREWAVELET_H
