/**
 * @file enrichment.h
 * @ingroup enrichment
 * @brief Umbrella header of the enrichment module; include this file in a main file.
 *
 * @code
 *   #include "../source/sparseEXPDE.h"
 *   #include "../source/enrichment/enrichment.h"
 * @endcode
 */

/**
 * @defgroup enrichment Enrichment of the sparse-grid space
 * @brief Galerkin discretisation on \f$V_D\oplus\mathrm{span}\{g\}\f$ with an approximate solution or
 *        eigenfunction \f$g\f$; the sparse grid computes the correction.
 *
 * Enriched system
 * \f[ \begin{pmatrix} A & A_g\\ A_g^T & A_{gg}\end{pmatrix}\begin{pmatrix} c\\ \alpha\end{pmatrix}
 *     = \begin{pmatrix} b\\ b_g\end{pmatrix},\qquad (A_g)_p = a(\varphi_p,g),\ A_{gg}=a(g,g),\ b_g=f(g). \f]
 *
 * Building blocks
 * - Prewavelet / Prewavelet1D: \f$\varphi_p\f$ as evaluable function; also the integration region (its support cells)
 * - stencil methods `enrich_integrand` / `enrich_integrand_pair` in Poisson, HelmHoltz, StencilMC:
 *   **what** is integrated at a point
 * - GaussIntegration / MonteCarloIntegration (CellQuadrature), UnitCube: **how** (rule per cell)
 * - addCouplingVector(), bilinearForm(): one stencil's part of \f$A_g\f$ and of \f$a(v,w)\f$ (e.g. \f$A_{gg}\f$)
 * - MatrixVectorEnriched: takes \f$A\f$ and \f$g\f$, computes all entries, \f$y=A^+x\f$ and preconditioner
 * - EnrichedVector (with expression templates), cgEnriched: CG on the enriched space
 * - EnrichedMatrixVector: replaces MatrixVectorHomogen in Power::power_inverse_shifted (eigenvalue problem on \f$V_D\oplus\mathrm{span}\{g\}\f$)
 * - EnrichmentCouplingMC: coupling in load form (recommended for hydrogen)
 * - PeakEnrichment, HydrogenSlaterEnrichment: enrichment functions
 *
 * See the page @ref enrichment_page (source/enrichment/README.md) for the mathematical description,
 * usage and validation.
 */

#ifndef LOADSG_ENRICHMENT_MODULE_H
#define LOADSG_ENRICHMENT_MODULE_H

#include "Prewavelet.h"
#include "CellQuadrature.h"
#include "EnrichmentAssembly.h"
#include "EnrichedVector.h"
#include "MatrixVectorEnriched.h"
#include "EnrichedCG.h"
#include "EnrichedMatrixVector.h"
#include "EnrichmentFunctions.h"
#include "EnrichmentCouplingMC.h"

#endif //LOADSG_ENRICHMENT_MODULE_H
