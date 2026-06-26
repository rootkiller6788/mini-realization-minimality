#ifndef POD_DEIM_H
#define POD_DEIM_H

#include "pod_core.h"

/* ============================================================================
 * Discrete Empirical Interpolation Method (DEIM)
 *
 * For nonlinear ROMs, evaluating f(Φ x_r) still costs O(n) because
 * the nonlinearity must be evaluated at all n full-order grid points,
 * even though x_r has only r ≪ n components. DEIM (Chaturantabut &
 * Sorensen, 2010) addresses this by approximating the nonlinear term
 * using only a small subset of "magic points."
 *
 *   f(Φ x_r) ≈ U_f c(x_r)
 *
 * where U_f is a POD basis for the nonlinear snapshots f(x(t_i)),
 * and c(x_r) is determined by interpolation at m selected indices.
 *
 * The result: O(m) cost per ROM step instead of O(n).
 *
 * References:
 *   Chaturantabut & Sorensen (2010) — DEIM, SIAM J. Sci. Comput.
 *   Barrault et al. (2004) — EIM (predecessor in French literature)
 *   Grepl & Patera (2005) — Empirical interpolation for RB methods
 * ============================================================================ */

/* ============================================================================
 * L1: DEIM Data Structures
 * ============================================================================ */

/* DEIM interpolation data.
 *
 * Given a nonlinear function f: R^n → R^n (e.g., f(x) = (x·∇)x for N-S),
 * the DEIM approximation is:
 *   f̂(x) = U · (P^T U)^{-1} · P^T f(x)
 *
 * where U ∈ R^{n×m} is the POD basis of nonlinear snapshots,
 * P ∈ R^{n×m} picks m interpolation indices,
 * so only m components of f need to be evaluated. */
typedef struct {
    double** U_f;           /* POD basis for the nonlinear term (n × m) */
    int* interpolation_pts; /* Selected magic point indices (length m) */
    int m;                  /* Number of interpolation points */
    int n;                  /* Full-order dimension */
    double** PTU_inv;       /* Precomputed (P^T U)^{-1} (m × m) */
    bool precomputed;
} DEIMData;

/* ============================================================================
 * L5: DEIM Construction
 * ============================================================================ */

/* Build DEIM approximation from snapshots of the nonlinear term.
 *
 * Input:
 *   f_snapshots: snapshots of f(x(t_i)), shape (n × m_snap)
 *   m: desired number of interpolation points
 *
 * Output:
 *   U_f: POD basis for f_snapshots (n × m)
 *   interpolation_pts: selected indices (length m)
 *
 * Algorithm (Chaturantabut & Sorensen, 2010):
 *   1. Compute POD basis U_f from f_snapshots
 *   2. Select first magic point: argmax |U_f[:, 0]|
 *   3. For j = 2..m:
 *        Compute r = U_f[:, j] - U_f[:, 0:j-1] c
 *        Select next point: argmax |r|
 *   This greedy selection minimizes the interpolation error. */
DEIMData* pod_deim_build(const double** f_snapshots, int n, int m_snap, int m);

/* Alternative: build DEIM from precomputed POD basis of nonlinear term.
 * Only performs the greedy point selection. */
DEIMData* pod_deim_from_basis(const double** U_f_basis, int n, int m);

void pod_deim_free(DEIMData* deim);

/* ============================================================================
 * L5: DEIM Evaluation
 * ============================================================================ */

/* Evaluate the DEIM approximation of f(x) for a given full state.
 *
 * Steps:
 *   1. Evaluate f only at the m interpolation points: f_P = P^T f(x)
 *   2. Solve for coefficients: c = (P^T U)^{-1} f_P
 *   3. Reconstruct full approximation: f̂ = U c
 *
 * Cost: O(m) function evaluations + O(n m) matrix multiplication.
 * This replaces the O(n) full evaluation at all grid points. */
void pod_deim_evaluate(const DEIMData* deim,
                       const double* x_full, int n,
                       void (*f_full)(const double*, int, double*),
                       double* f_approx);

/* Evaluate DEIM for a vector-valued nonlinearity f: R^n → R^{n×d}.
 * Useful when f has multiple components (e.g., multiple species in
 * a reaction-diffusion system). */
void pod_deim_evaluate_multi(const DEIMData* deim,
                             const double* x_full, int n, int d,
                             void (*f_multi)(const double*, int, int, double**),
                             double** f_approx);

/* Get the coefficient vector c(x_r) = (P^T U)^{-1} P^T f(Φ x_r).
 * This is the "reduced representation" of the nonlinear term. */
void pod_deim_coefficients(const DEIMData* deim,
                           const double* x_r, int r,
                           const double** phi, int n,
                           void (*f_full)(const double*, int, double*),
                           double* c);

/* ============================================================================
 * L5: DEIM + POD-Galerkin ROM (Combined)
 * ============================================================================ */

/* ROM nonlinear term evaluation using DEIM acceleration.
 *
 * Standard POD-Galerkin: f_r(a) = Φ^T f(Φ a)   costs O(n)
 * DEIM-accelerated:      f_r(a) ≈ Φ^T U_f (P^T U_f)^{-1} P^T f(Φ a)
 *                        = W_deim · f_P(Φ a)
 * where W_deim = Φ^T U_f (P^T U_f)^{-1} is precomputed (r × m). */
typedef struct {
    PODBasis* basis;         /* State POD basis Φ (n × r) */
    DEIMData* deim;          /* Nonlinear term DEIM (n × m) */
    double** W_deim;         /* Precomputed DEIM-Galerkin matrix (r × m) */
    int r;                   /* State reduced order */
    int m;                   /* Nonlinear DEIM order */
    int n;                   /* Full order */
} DEIMROM;

/* Build a DEIM-accelerated ROM.
 * Precomputes W = Φ^T U_f (P^T U_f)^{-1} for O(m) online cost per step. */
DEIMROM* pod_deim_rom_build(const PODBasis* state_basis,
                            const DEIMData* deim);

void pod_deim_rom_free(DEIMROM* drom);

/* Evaluate the ROM nonlinear term using DEIM approximation.
 * f_r(a) = W_deim · f_P(Φ a), cost O(m) instead of O(n). */
void pod_deim_rom_evaluate_f(const DEIMROM* drom,
                             const double* x_r,
                             void (*f_full)(const double*, int, double*),
                             double* f_r);

/* One step of the DEIM-accelerated ROM:
 * a_{k+1} = a_k + dt * (W_deim · f_P(Φ a_k) + B_r u_k) */
void pod_deim_rom_step(DEIMROM* drom,
                       const double* a, const double* u,
                       double dt, double* a_next,
                       const double** B_r, int p,
                       void (*f_full)(const double*, int, double*),
                       PODIntegrationMethod method);

/* ============================================================================
 * L4: DEIM Error Analysis
 * ============================================================================ */

/* Compute the interpolation error at the magic points.
 * This measures how well the DEIM basis captures the nonlinear term
 * at the full-order level. */
double pod_deim_interpolation_error(const DEIMData* deim,
                                    const double** f_test, int n, int m_test);

/* Compute the condition number of P^T U.
 * Well-conditioned means the interpolation is numerically stable.
 * κ = σ_max(P^T U) / σ_min(P^T U)
 * Should be checked during DEIM construction. */
double pod_deim_condition(const DEIMData* deim);

/* Theoretical DEIM error bound.
 * ‖f(x) - f̂(x)‖ ≤ ‖(P^T U)^{-1}‖ · ‖(I - U U^T) f(x)‖
 * The bound decomposes into: (interpolation stability) × (POD truncation).
 * Reference: Chaturantabut & Sorensen (2010), Lemma 3.2. */
double pod_deim_error_bound(const DEIMData* deim,
                            const double* x, int n,
                            void (*f_full)(const double*, int, double*));

/* ============================================================================
 * L5: DEIM Utilities
 * ============================================================================ */

/* Print DEIM configuration and statistics. */
void pod_deim_print(const DEIMData* deim);

/* Get the magic point indices (for visualization/mesh marking). */
const int* pod_deim_magic_points(const DEIMData* deim, int* m_out);

/* Q-DEIM: QR factorization with column pivoting for point selection.
 * Alternative algorithm that selects magic points using QR.
 * Often more robust than the standard greedy algorithm. */
DEIMData* pod_qdeim_build(const double** U_f, int n, int m);

#endif /* POD_DEIM_H */
