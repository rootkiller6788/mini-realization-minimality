#ifndef LYAPUNOV_H
#define LYAPUNOV_H

#include "state_space.h"

/* ============================================================================
 * Lyapunov Equation Solvers
 *
 * The Lyapunov equation is the matrix equation:
 *
 *   A X + X A' + Q = 0    (continuous-time, standard form)
 *   A X A' - X + Q = 0    (discrete-time, Stein equation)
 *
 * where A ∈ ℝⁿˣⁿ is typically the system matrix (must be stable for unique
 * solution) and Q ∈ ℝⁿˣⁿ is symmetric (usually Q = B B' for controllability
 * Gramian or Q = C' C for observability Gramian).
 *
 * The unique solution X exists and is positive semi-definite iff A is stable
 * (all eigenvalues have negative real parts in continuous-time, or magnitude
 * < 1 in discrete-time).
 *
 * Algorithms implemented:
 *   - Bartels-Stewart algorithm (Schur decomposition + back-substitution)
 *   - Hammarling's method (Cholesky factor of solution directly)
 *   - Sign-function method (matrix sign function iteration)
 *   - ADI iteration (Alternating Direction Implicit, for large sparse systems)
 *
 * Key References:
 *   Bartels, R.H. & Stewart, G.W. "Solution of the Matrix Equation AX + XB = C"
 *     Communications of the ACM, 1972
 *   Hammarling, S.J. "Numerical Solution of the Stable, Non-negative Definite
 *     Lyapunov Equation" IMA J. Numerical Analysis, 1982
 *   Gajić, Z. & Qureshi, M.T.J. "Lyapunov Matrix Equation in System Stability
 *     and Control" Academic Press, 1995
 * ============================================================================ */

/* --- L1: Core Data Structures --- */

/** Solver configuration */
typedef enum {
    LYAP_SOLVER_BARTELS_STEWART = 0,  /* Default: Schur + back-substitution */
    LYAP_SOLVER_HAMMARLING = 1,       /* Cholesky factor method */
    LYAP_SOLVER_SIGN_FUNCTION = 2,    /* Matrix sign function iteration */
    LYAP_SOLVER_ADI = 3               /* Alternating Direction Implicit */
} LyapSolverMethod;

/** Solver parameters and convergence control */
typedef struct {
    LyapSolverMethod method;
    int max_iterations;     /* maximum iterations for iterative methods */
    double tolerance;       /* convergence tolerance (residual norm) */
    int adi_shifts_count;   /* number of ADI shift parameters */
    double* adi_shifts;     /* ADI shift parameters (for ADI method) */
    bool use_cholesky;      /* compute Cholesky factor instead of full X */
    bool verbose;           /* print convergence info */
} LyapOptions;

/** Result of Lyapunov equation solve */
typedef struct {
    double* X;              /* n×n solution matrix (or Cholesky factor L) */
    int n;
    int iterations;         /* actually used iterations */
    double residual_norm;   /* ||A X + X A' + Q||_F */
    double relative_error;  /* estimated relative error */
    bool converged;
} LyapResult;

/* --- L2: Core Operations --- */

/** Solve continuous-time Lyapunov equation: A X + X A' + Q = 0
 *
 *  @param A    n×n system matrix (must be stable for unique solution)
 *  @param Q    n×n symmetric right-hand side matrix
 *  @param n    dimension
 *  @param opts solver options (NULL for defaults)
 *  @return     solution structure (caller must free via lyap_result_free) */
LyapResult* lyap_solve_continuous(const double* A, const double* Q, int n,
                                   const LyapOptions* opts);

/** Solve discrete-time Lyapunov (Stein) equation: A X A' - X + Q = 0 */
LyapResult* lyap_solve_discrete(const double* A, const double* Q, int n,
                                 const LyapOptions* opts);

/** Solve adjoint Lyapunov: A' X + X A + Q = 0
 *  (for observability Gramian: set Q = C' C) */
LyapResult* lyap_solve_continuous_adjoint(const double* A, const double* Q, int n,
                                           const LyapOptions* opts);

/** Free LyapResult */
void lyap_result_free(LyapResult* result);

/** Create default LyapOptions */
LyapOptions lyap_options_default(void);

/* --- L3: Mathematical Structure Operations --- */

/** Bartels-Stewart algorithm:
 *  1. Compute real Schur decomposition A = U T U'
 *  2. Transform Q → U' Q U
 *  3. Solve T Y + Y T' = -Q' (back-substitution in Schur form)
 *  4. X = U Y U' */
LyapResult* lyap_bartels_stewart(const double* A, const double* Q, int n,
                                  const LyapOptions* opts);

/** Hammarling's method: computes Cholesky factor L such that X = L L'
 *  directly from the Schur form, avoiding full matrix formation.
 *  Numerically superior for near-singular Gramians. */
LyapResult* lyap_hammarling(const double* A, const double* Q, int n,
                             const LyapOptions* opts);

/** Matrix sign function method for large-scale systems:
 *  Computes X via the sign function of the Hamiltonian matrix.
 *  Advantage: parallelizable, suitable for GPU. */
LyapResult* lyap_sign_function(const double* A, const double* B_mat, int n,
                                const LyapOptions* opts);

/** ADI iteration for large sparse systems:
 *  X_{k+1} = (A - p_k I)^{-1} (A + p_k I) X_k (A' + p_k I) (A' - p_k I)^{-1}
 *  + 2 Re(p_k) (A - p_k I)^{-1} B B' (A' - p_k I)^{-1} */
LyapResult* lyap_adi_iteration(const double* A, const double* B_mat, int n,
                                const LyapOptions* opts);

/** Compute the residual of the Lyapunov equation: R = A X + X A' + Q */
double lyap_residual(const double* A, const double* X, const double* Q, int n);

/** Check if A is stable (necessary condition for unique Lyapunov solution) */
bool lyap_check_stability(const double* A, int n);

/** Compute optimal ADI shift parameters using Penzl's heuristic */
double* lyap_adi_shifts_penzl(const double* A, int n, int num_shifts);

/** Generalized Lyapunov equation: A X E' + E X A' + Q = 0
 *  (for descriptor systems: E ẋ = A x + B u) */
LyapResult* lyap_solve_generalized(const double* A, const double* E,
                                    const double* Q, int n,
                                    const LyapOptions* opts);

/** Solve sparse Lyapunov equation using low-rank ADI (LR-ADI)
 *  Returns low-rank factor Z such that X ≈ Z Z' */
LyapResult* lyap_solve_low_rank_adi(const double* A, const double* B_mat,
                                     int n, int m, int rank_target,
                                     const LyapOptions* opts);

#endif /* LYAPUNOV_H */
