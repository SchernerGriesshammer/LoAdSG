/**
 * @file MatrixVectorEnriched.h
 * @ingroup enrichment
 * @brief Enriched matrix-vector multiplication \f$y=A^+x\f$ on \f$V_D\oplus\mathrm{span}\{g\}\f$.
 */

#ifndef LOADSG_MATRIXVECTORENRICHED_H
#define LOADSG_MATRIXVECTORENRICHED_H

#include "../extemp/vector.h"
#include "../MatrixVectorMultiplication/MatrixVectorHomogen.h"
#include "../applications/cg_method.h"
#include "EnrichmentAssembly.h"
#include "EnrichedVector.h"


/**
 * @ingroup enrichment
 * @brief \f$y=A^+x\f$ with
 * \f[ A^+=\begin{pmatrix} A & A_g\\ A_g^T & A_{gg}\end{pmatrix},\qquad (A_g)_p=a(\varphi_p,g),\quad A_{gg}=a(g,g). \f]
 *
 * Input: the matrix \f$A\f$ and the enrichment function \f$g\f$. The constructor computes all entries
 * (\f$A_g\f$, \f$A_{gg}\f$) and the block-Jacobi preconditioner; multiplication() only applies them.
 *
 * - If \f$A\f$ is a stencil (Poisson, HelmHoltz), it also gives the coupling entries.
 * - If \f$A\f$ is a LocalStiffnessMatrices object (e.g. `lhs` = StencilMC + Poisson), pass the stencils it
 *   consists of after the integration type; the coupling is the sum of their parts.
 *
 * The same class gives \f$B^+\f$ for the generalized eigenvalue problem (\f$A\f$ = mass matrix, HelmHoltz).
 *
 * @code
 *   // Poisson
 *   MatrixVectorEnriched<Poisson, PeakEnrichment, GaussIntegration>
 *           A_plus(grid, m, poisson, g, GaussIntegration(1, 1.0 / 64));
 *   // variable coefficient: A = lhs, coupling from its stencils
 *   MatrixVectorEnriched<LocalStiffnessMatricesDynamicDistribution, G, GaussIntegration>
 *           A_plus(grid, m, lhs, g, GaussIntegration(1, 1.0 / 64), poisson, stencilVarCoeff);
 *   A_plus.setAgg(analytic_a_gg);           // if g does not vanish on the boundary
 *   int it = cgEnriched(A_plus, x, b);
 * @endcode
 *
 * @tparam Matrix anything MatrixVectorHomogen::multiplication and Preconditioning accept
 * @tparam G enrichment function, `value(const double*)` and `gradient(const double*, double*)`
 * @tparam Integration GaussIntegration or MonteCarloIntegration
 *
 * @warning For the hydrogen atom the coupling in gradient form with MonteCarloIntegration is not accurate
 *          (see README, "Accuracy"); use GaussIntegration with subdivisions, or the load-form vectors of
 *          EnrichmentCouplingMC (setCoupling()).
 */
template<class Matrix, class G, class Integration>
class MatrixVectorEnriched {
public:
    /**
     * @param grid_ sparse grid
     * @param m_ matrix-vector multiplication of the sparse grid
     * @param A_ matrix \f$A\f$
     * @param g_ enrichment function (kept by reference, must outlive the object)
     * @param integration_ integration type for the coupling entries
     * @param parts stencils of \f$A\f$ for the coupling; empty: \f$A\f$ itself is the stencil
     * @param cellsPerDirection_ cells per direction for \f$a(g,g)\f$ over the unit cube
     */
    template<class... Stencils>
    MatrixVectorEnriched(AdaptiveSparseGrid &grid_, MatrixVectorHomogen &m_, Matrix &A_, const G &g_,
                         const Integration &integration_, Stencils &... parts)
            : grid(grid_), m(m_), A(A_), g(g_), integration(integration_), Ag(grid_), diagA(grid_), D_inv(grid_) {
        // 1. coupling entries A_g and A_gg, stencil by stencil
        Ag = 0.0;
        if constexpr (sizeof...(parts) == 0) addCoupling(A);
        else (addCoupling(parts), ...);

        // 2. block Jacobi: 1/diag(A) on the sparse-grid part, 1/A_gg on alpha
        Preconditioning<Matrix> preconditioning(diagA, A);  // diagA = diag(A)
        D_inv = 0.0;
        for (unsigned long k = 0; k < grid.getMaximalOccupiedSecondTable(); k++)
            if (grid.getActiveTable()[k]) D_inv.setValue(k, 1.0 / diagA.getValue(k));
        updateSchur();
    }

    /// tag for the constructor with given coupling entries
    struct GivenCoupling {};

    /**
     * @brief Constructor with given coupling entries (no quadrature), e.g. the load-form vectors of
     *        EnrichmentCouplingMC and the analytic \f$a(g,g)\f$ (hydrogen). Use this when \f$A\f$ is a
     *        LocalStiffnessMatrices object whose stencils cannot (or should not) compute the gradient form.
     * @code
     *   using Op = MatrixVectorEnriched<LocalStiffnessMatricesDynamicDistribution, G, GaussIntegration>;
     *   Op A_plus(grid, m, lhs, g, GaussIntegration(), Op::GivenCoupling{}, Ag, g.Agg());
     * @endcode
     */
    MatrixVectorEnriched(AdaptiveSparseGrid &grid_, MatrixVectorHomogen &m_, Matrix &A_, const G &g_,
                         const Integration &integration_, GivenCoupling, VectorSparseG &Ag_, double Agg_)
            : grid(grid_), m(m_), A(A_), g(g_), integration(integration_), Ag(grid_), diagA(grid_), D_inv(grid_) {
        Ag = Ag_;
        Agg = Agg_;
        Preconditioning<Matrix> preconditioning(diagA, A);  // diagA = diag(A)
        D_inv = 0.0;
        for (unsigned long k = 0; k < grid.getMaximalOccupiedSecondTable(); k++)
            if (grid.getActiveTable()[k]) D_inv.setValue(k, 1.0 / diagA.getValue(k));
        updateSchur();
    }

    /// \f$y=A^+x\f$
    void multiplication(EnrichedVector &x, EnrichedVector &y) {
        y.c = 0.0;
        m.multiplication<Matrix>(x.c, y.c, A);              // A c
        y.c = y.c + x.alpha * Ag;                           // + A_g alpha
        y.alpha = product(Ag, x.c) + Agg * x.alpha;         // A_g^T c + A_gg alpha
    }

    /// \f$h=P^{-1}r\f$ (block Jacobi; \f$\alpha\f$ entry see alphaDiagonal())
    void preconditioner(EnrichedVector &r, EnrichedVector &h) {
        h.c = r.c * D_inv;
        h.alpha = r.alpha / alphaDiagonal();
    }

    /// \f$z=(\mathrm{diag}(A),d_\alpha)\f$ for the Jacobi preconditioner of the inverse iteration,
    /// \f$d_\alpha\f$ = alphaDiagonal() (\f$A_{gg}\f$, or \f$\tilde S\f$ with useSchurPreconditioner())
    void diagonal(EnrichedVector &z) {
        z.c = diagA;
        z.alpha = alphaDiagonal();
    }

    /**
     * @brief Use \f$\tilde S=A_{gg}-A_g^T\,\mathrm{diag}(A)^{-1}A_g\f$ instead of \f$A_{gg}\f$ for the \f$\alpha\f$ entry of
     *        the (still diagonal) preconditioner.
     *
     * \f$\tilde S\f$ approximates the Schur complement \f$S=A_{gg}-A_g^TA^{-1}A_g=\|g-\Pi_Dg\|_a^2\f$, which tends to 0
     * when \f$g\f$ becomes representable in \f$V_D\f$; \f$A_{gg}\f$ then overestimates the \f$\alpha\f$ entry. The
     * coupling itself (off-diagonal blocks) is still not part of the preconditioner.
     * In Power::power_inverse_shifted the shift is applied as \f$\tilde S_A-\mu\tilde S_B\f$ (diagonal of \f$A^+\f$
     * minus \f$\mu\f$ times diagonal of \f$B^+\f$), which only approximates the Schur complement of \f$A^+-\mu B^+\f$.
     * If \f$\tilde S\le0\f$ (\f$\mathrm{diag}(A)^{-1}\f$ is no bound for \f$A^{-1}\f$), \f$A_{gg}\f$ is used.
     */
    void useSchurPreconditioner(bool on = true) { schur = on; }

    /// \f$\alpha\f$ entry of the diagonal preconditioner: \f$\tilde S\f$ if enabled and positive, else \f$A_{gg}\f$
    double alphaDiagonal() const {
        const double S = Agg - AgDinvAg;
        return (schur && S > 0.0) ? S : Agg;
    }

    /// \f$\tilde S=A_{gg}-A_g^T\,\mathrm{diag}(A)^{-1}A_g\f$ (approximate Schur complement)
    double getSchur() const { return Agg - AgDinvAg; }

    /// set \f$a(g,g)\f$, e.g. the analytic value over \f$\mathbb R^D\f$ (hydrogen)
    void setAgg(double value) { Agg = value; }

    /// replace the coupling by given values, e.g. the load-form vectors of EnrichmentCouplingMC
    void setCoupling(VectorSparseG &Ag_, double Agg_) {
        Ag = Ag_;
        Agg = Agg_;
        updateSchur();
    }

    /**
     * @brief Replace the enrichment function \f$g\f$ by \f$\tilde g=g-v\f$, \f$v\in V_D\f$ given by its coefficients
     *        (e.g. the sparse-grid interpolant \f$I_Dg\f$), as in the Stable GFEM (Babuška & Banerjee 2012).
     *
     * The blocks are transformed algebraically, without new quadrature (\f$A\f$ is the matrix of this object):
     * \f[ A_{\tilde g}=A_g-Av,\qquad A_{\tilde g\tilde g}=A_{gg}-2v^TA_g+v^TAv. \f]
     * \f$V_D\oplus\mathrm{span}\{\tilde g\}=V_D\oplus\mathrm{span}\{g\}\f$, so the Galerkin solution is unchanged; only the
     * coordinates change: \f$u^+=\sum_p c'_p\varphi_p+\alpha\tilde g\f$ with \f$c=c'-\alpha v\f$ in terms of \f$g\f$.
     * Call it with the same \p v for \f$A^+\f$ and \f$B^+\f$. Call setAgg()/setCoupling() before, not after.
     */
    void subtractFromEnrichment(VectorSparseG &v) {
        VectorSparseG Av(grid);
        Av = 0.0;
        m.multiplication<Matrix>(v, Av, A);
        Agg = Agg - 2.0 * product(v, Ag) + product(v, Av);
        Ag = Ag - Av;
        updateSchur();
    }

    VectorSparseG &getAg() { return Ag; }                ///< \f$A_g\f$ (dual vector)
    double getAgg() const { return Agg; }                  ///< \f$a(g,g)\f$
    AdaptiveSparseGrid &getGrid() { return grid; }         ///< grid (used by cgEnriched)

private:
    /// \f$A_g^T\,\mathrm{diag}(A)^{-1}A_g\f$
    void updateSchur() {
        AgDinvAg = 0.0;
        for (unsigned long k = 0; k < grid.getMaximalOccupiedSecondTable(); k++)
            if (grid.getActiveTable()[k]) AgDinvAg += Ag.getValue(k) * Ag.getValue(k) * D_inv.getValue(k);
    }

    template<class Stencil>
    void addCoupling(Stencil &stencil) {
        addCouplingVector(grid, stencil, g, integration, Ag);
        Agg += bilinearForm(stencil, g, g, integration);
    }

    AdaptiveSparseGrid &grid;
    MatrixVectorHomogen &m;
    Matrix &A;
    const G &g;
    Integration integration;
    VectorSparseG Ag;
    double Agg = 0.0;
    VectorSparseG diagA;
    VectorSparseG D_inv;
    double AgDinvAg = 0.0;     ///< \f$A_g^T\,\mathrm{diag}(A)^{-1}A_g\f$
    bool schur = false;        ///< use \f$\tilde S\f$ for the \f$\alpha\f$ entry of the preconditioner
};

#endif //LOADSG_MATRIXVECTORENRICHED_H
