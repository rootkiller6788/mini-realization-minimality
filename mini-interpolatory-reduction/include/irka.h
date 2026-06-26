/*
 * irka.h — Iterative Rational Krylov Algorithm (IRKA)
 *
 * L1 Definitions:
 *   - IRKA: An iterative algorithm for H₂-optimal model reduction
 *     that alternates between (a) constructing a reduced model via
 *     rational Krylov interpolation at current shifts, and (b) updating
 *     shifts to the mirror images of the reduced model's poles.
 *
 *   - H₂ norm of transfer function H(s):
 *       ‖H‖_{H₂}² = (1/2π) ∫_{-∞}^{∞} |H(iω)|² dω
 *     For stable systems: ‖H‖_{H₂}² = trace(C P Cᵀ) = trace(Bᵀ Q B)
 *     where P and Q are controllability and observability Gramians.
 *
 *   - H₂-optimal reduction: Find Ĥ(s) of order r minimizing ‖H − Ĥ‖_{H₂}.
 *
 * L2 Core Concepts:
 *   - Interpolatory H₂ optimality conditions (Meier-Luenberger 1967,
 *     Wilson 1970, Gugercin-Antoulas-Beattie 2008):
 *     Ĥ(s) is H₂-optimal iff:
 *       1. Ĥ(−λ̂ᵢ) = H(−λ̂ᵢ)     (interpolation at mirror images)
 *       2. Ĥ'(−λ̂ᵢ) = H'(−λ̂ᵢ)   (derivative interpolation)
 *     where λ̂ᵢ are the poles of the reduced model.
 *
 *   - IRKA iteration:
 *     1. Choose initial shifts σᵢ (or let σᵢ = −λ̂ᵢ from previous iterate)
 *     2. Build V via rational Krylov at σᵢ
 *     3. Build W via rational Krylov at σᵢ (two-sided)
 *     4. Compute reduced model: Â = (WᵀV)⁻¹WᵀAV, B̂ = (WᵀV)⁻¹WᵀB, Ĉ = CV
 *     5. Compute new shifts: σᵢ ← −λ̂ᵢ (mirror images of reduced poles)
 *     6. Go to 2 until convergence.
 *
 * L3 Mathematical Structures:
 *   - Gramian equations: AP + PAᵀ + BBᵀ = 0, AᵀQ + QA + CᵀC = 0
 *   - H₂ norm formula: ‖H‖_{H₂}² = trace(C P Cᵀ)
 *   - Interpolation at mirror images: Ĥ(−λ̂ᵢ) = H(−λ̂ᵢ)
 *
 * L4 Fundamental Theorems:
 *   - **Wilson Conditions (1970/1974)**: Necessary conditions for H₂-opt.
 *   - **Gugercin-Antoulas-Beattie Theorem (2008)**: Under mild conditions,
 *     IRKA converges to a local H₂-optimum. At fixed points of IRKA,
 *     the Wilson conditions are satisfied.
 *   - **Flagg-Beattie-Gugercin (2012)**: Convergence theory for IRKA —
 *     each iteration decreases the H₂ error (monotonic in many cases).
 *
 * L5 Algorithms/Methods:
 *   - IRKA for SISO systems
 *   - TSIA (Two-Sided Iteration Algorithm) for symmetric systems
 *   - IRKA for MIMO (tangential IRKA)
 *   - Adaptive shift selection heuristics
 *
 * Reference: Gugercin, Antoulas, Beattie — "H₂ Model Reduction for
 *            Large-Scale Linear Dynamical Systems" (SIAM J. Matrix Anal. 2008)
 * Courses: MIT 6.242, Stanford CME 302, Virginia Tech AOE 5984, ETH 227-0225
 */

#ifndef IRKA_H
#define IRKA_H

#include "interpolatory_reduction.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ── IRKA Configuration ──────────────────────────────────────── */

typedef struct {
    int     max_iterations;   /* maximum IRKA iterations (default: 100) */
    real_t  tolerance;        /* convergence tolerance on shift change (default: 1e-10) */
    int     restart_interval; /* restart every N iterations (0 = no restart) */
    int     verbose;          /* print iteration info (0=quiet, 1=normal, 2=debug) */
    int     init_method;      /* 0=linear spacing, 1=logarithmic, 2=mirror of eigenvalues */
} IrkaConfig;

/*
 * irka_config_default
 *   Fill IrkaConfig with sensible defaults.
 */
void irka_config_default(IrkaConfig* cfg);

/* ── Core IRKA Algorithm ─────────────────────────────────────── */

/*
 * irka_reduce
 *   Perform H₂-optimal model reduction via the Iterative Rational
 *   Krylov Algorithm (IRKA).
 *
 *   This is the main entry point for IRKA-based reduction.
 *
 *   Algorithm:
 *     1. Choose initial shifts (see irka_initialize_shifts)
 *     2. while not converged:
 *        a. Build V and W via rational Krylov at current shifts
 *        b. Compute reduced model (Â, B̂, Ĉ) via Petrov-Galerkin projection
 *        c. Compute eigenvalues of Â (reduced poles λ̂ᵢ)
 *        d. Set new shifts: σᵢ ← −λ̂ᵢ (for stable original, use Re(λ̂ᵢ) < 0 poles)
 *        e. Check convergence: ‖σ_new − σ_old‖ < tol
 *
 *   Parameters:
 *     sys:    original state-space system (stable SISO)
 *     order:  desired reduced order r
 *     cfg:    IRKA configuration
 *     model:  output reduced model (allocated by caller)
 *     iter_used: output — number of iterations performed
 *
 *   Returns: 0 on success, -1 on error.
 */
int irka_reduce(const StateSpace* sys, int order,
                const IrkaConfig* cfg, ReducedModel* model,
                int* iter_used);

/*
 * irka_reduce_two_sided
 *   Two-sided IRKA: constructs both right (V) and left (W) projection
 *   bases for Petrov-Galerkin projection.
 *
 *   Matches twice as many moments as one-sided IRKA at the same order,
 *   typically converging faster.
 *
 *   For symmetric systems (A = Aᵀ, C = Bᵀ), one-sided suffices
 *   (Galerkin projection with V = W).
 */
int irka_reduce_two_sided(const StateSpace* sys, int order,
                           const IrkaConfig* cfg, ReducedModel* model,
                           int* iter_used);

/* ── IRKA Sub-Steps (exposed for analysis) ───────────────────── */

/*
 * irka_initialize_shifts
 *   Generate initial interpolation points for IRKA.
 *
 *   Methods:
 *     0: linearly spaced in [ω_min, ω_max] on the imaginary axis
 *        (or real axis for real shifts)
 *     1: logarithmically spaced
 *     2: mirror images of eigenvalues of an initial reduced model
 *        (e.g., via balanced truncation or Arnoldi)
 *
 *   For r odd: adds one infinite shift (σ = ∞, matched via Padé-Arnoldi).
 *
 *   Parameters:
 *     shifts:    output array of r complex shifts
 *     r:         number of shifts
 *     method:    0, 1, or 2
 *     freq_range: [f_min, f_max] for methods 0,1
 *     A_evals:    eigenvalues of A (for method 2, r dominant eigenvalues)
 */
void irka_initialize_shifts(complex_t* shifts, int r, int method,
                             const real_t* freq_range,
                             const complex_t* A_evals);

/*
 * irka_update_shifts
 *   Update shifts to the mirror images of reduced model poles.
 *
 *   For continuous-time stable systems:
 *     σ_new[i] = −conj(λ̂ᵢ)   where Re(λ̂ᵢ) < 0
 *
 *   The mirror-image condition is the key to H₂ optimality.
 *
 *   Parameters:
 *     model:     reduced model (provides Â whose eigenvalues are λ̂ᵢ)
 *     shifts:    input/output — old shifts replaced by new shifts
 *     r:         number of shifts
 *     change:    output — ‖σ_new − σ_old‖ (convergence metric)
 */
real_t irka_update_shifts(const ReducedModel* model,
                           complex_t* shifts, int r);

/*
 * irka_check_convergence
 *   Check whether IRKA has converged by verifying the Wilson conditions:
 *
 *     1. ‖Ĥ(−λ̂ᵢ) − H(−λ̂ᵢ)‖ < tol   (interpolation)
 *     2. ‖Ĥ'(−λ̂ᵢ) − H'(−λ̂ᵢ)‖ < tol (Hermite interpolation)
 *
 *   Parameters:
 *     sys:        original system
 *     model:      reduced model
 *     tol:        convergence tolerance
 *     max_res:    output — max residual among all conditions
 *
 *   Returns: 1 if converged, 0 if not, -1 on error.
 */
int irka_check_convergence(const StateSpace* sys,
                            const ReducedModel* model,
                            real_t tol, real_t* max_res);

/* ── H₂ Error Computation ────────────────────────────────────── */

/*
 * compute_h2_error
 *   Compute ‖H − Ĥ‖_{H₂}, the H₂ norm of the error system.
 *
 *   For stable systems, the error system E(s) = H(s) − Ĥ(s) can be
 *   realized as:
 *     A_e = [A  0 ], B_e = [B ], C_e = [C  −Ĉ], D_e = D − D̂
 *           [0  Âr]        [B̂]
 *
 *   Then ‖E‖_{H₂}² = trace(Cₑ Pₑ Cₑᵀ) where Pₑ solves AₑPₑ + PₑAₑᵀ + BₑBₑᵀ = 0.
 *
 *   Uses the low-rank Lyapunov solver.
 *
 *   Complexity: O((n+r)³) for dense solve.
 */
real_t compute_h2_error(const StateSpace* sys, const ReducedModel* model);

/*
 * compute_h2_norm
 *   Compute ‖H‖_{H₂} for a single state-space system.
 *
 *   For stable systems: solve AP + PAᵀ + BBᵀ = 0,
 *   then ‖H‖_{H₂}² = trace(CPCᵀ).
 */
real_t compute_h2_norm(const StateSpace* sys);

/*
 * compute_relative_h2_error
 *   Compute ‖H − Ĥ‖_{H₂} / ‖H‖_{H₂}.
 *
 *   This gives a physically meaningful relative error measure.
 */
real_t compute_relative_h2_error(const StateSpace* sys,
                                  const ReducedModel* model);

/* ── TSIA: Two-Sided Iteration Algorithm (Symmetric) ──────────── */

/*
 * tsia_reduce
 *   Two-Sided Iteration Algorithm for H₂-optimal reduction of
 *   symmetric systems (A = Aᵀ, C = Bᵀ).
 *
 *   For symmetric systems, TSIA exploits the symmetry to reduce
 *   computational cost. Only one Krylov basis (V = W) is needed,
 *   and the reduced model preserves symmetry.
 *
 *   Algorithm: same as IRKA but with V = W (Galerkin projection).
 */
int tsia_reduce(const StateSpace* sys, int order,
                const IrkaConfig* cfg, ReducedModel* model,
                int* iter_used);

/* ── IRKA with Adaptive Shifts ────────────────────────────────── */

/*
 * irka_reduce_adaptive
 *   IRKA with automatic shift selection, growing the reduced order
 *   until the H₂ error drops below a target.
 *
 *   Starts with r = 2 and doubles until error < target or max_order.
 *
 *   Parameters:
 *     target_h2_error:  desired relative H₂ error
 *     max_order:        maximum allowed reduced order
 */
int irka_reduce_adaptive(const StateSpace* sys,
                          const IrkaConfig* cfg,
                          real_t target_h2_error,
                          int max_order,
                          ReducedModel* model,
                          int* actual_order);

#ifdef __cplusplus
}
#endif

#endif /* IRKA_H */
