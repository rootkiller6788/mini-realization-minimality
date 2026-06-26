/*
 * interpolatory_reduction.h — Model Order Reduction by Interpolation
 *
 * L1 Definitions:
 *   - Interpolatory Model Reduction: Given a linear dynamical system
 *     Σ: E·ẋ = A·x + B·u,  y = C·x + D·u
 *     with transfer function H(s) = C(sE−A)⁻¹B + D,
 *     find a reduced system Σ̂: Ê·ẋ̂ = Â·x̂ + B̂·u,  ŷ = Ĉ·x̂ + D̂·u
 *     such that Ĥ(σᵢ) = H(σᵢ) at selected interpolation points σᵢ.
 *
 *   - Projection-based Reduction: Choose V (right projection) and W (left projection)
 *     such that the reduced system is:
 *       Â = WᵀAV,  B̂ = WᵀB,  Ĉ = CV,  D̂ = D
 *     with Petrov-Galerkin condition: WᵀV = I.
 *
 *   - Moment: The k-th moment of H(s) at σ is
 *       ηₖ(σ) = C(σE−A)⁻⁽ᵏ⁺¹⁾B
 *     (for σ = ∞, the moments are the Markov parameters: CAᵏB).
 *
 * L2 Core Concepts:
 *   - Moment matching at infinity (Padé approximation via Krylov subspace)
 *   - Moment matching at finite points (rational Krylov subspace)
 *   - One-sided vs. two-sided projection methods
 *   - Interpolatory Petrov-Galerkin projection
 *   - H₂ optimality conditions (Wilson conditions)
 *
 * L3 Mathematical Structures:
 *   - State-space quadruple (A, B, C, D) representing linear time-invariant system
 *   - Transfer function as proper rational matrix function
 *   - Krylov subspace: Kₖ(A, b) = span{b, Ab, ..., Aᵏ⁻¹b}
 *   - Rational Krylov subspace: Kₖ((σI−A)⁻¹, (σI−A)⁻¹b)
 *
 * L4 Fundamental Theorems:
 *   - Grimme's Theorem (1997): If V spans a Krylov subspace Kₖ(A⁻¹, A⁻¹B),
 *     then the reduced model matches 2k moments.
 *   - Villemagne & Skelton: Two-sided methods match twice as many moments
 *     as one-sided methods of the same order.
 *   - H₂ optimality necessary conditions (Meier & Luenberger 1967,
 *     Wilson 1970): The reduced model is H₂-optimal iff its transfer
 *     function interpolates the original and its derivative at the
 *     mirror images of the reduced poles.
 *
 * Reference: Antoulas, Beattie, Gugercin — "Interpolatory Model Reduction" (2020)
 *            Antoulas — "Approximation of Large-Scale Dynamical Systems" (2005)
 * Courses: MIT 6.241/6.242, Stanford AA203, ETH 227-0225, Cambridge 4F12
 */

#ifndef INTERPOLATORY_REDUCTION_H
#define INTERPOLATORY_REDUCTION_H

#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <complex.h>

/* ── CMPLX compatibility (MSYS2/MinGW C11 complex support) ──── */
#ifndef CMPLX
#define CMPLX(r, i) ((double complex)((double)(r) + _Complex_I * (double)(i)))
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* ── Real vs Complex mode ───────────────────────────────────── */
typedef double real_t;
typedef double complex complex_t;

/* ── Dense Matrix (core linear algebra) ─────────────────────── */
typedef struct {
    real_t* data;   /* column-major storage: data[i + j*rows] */
    int     rows;
    int     cols;
} Matrix;

/* ── State-Space Realization ────────────────────────────────── */
typedef struct {
    Matrix A;       /* system matrix      (n × n) */
    Matrix B;       /* input matrix       (n × m) */
    Matrix C;       /* output matrix      (p × n) */
    Matrix D;       /* feedthrough matrix (p × m) */
    int    n;       /* state dimension */
    int    m;       /* input dimension */
    int    p;       /* output dimension */
} StateSpace;

/* ── Reduced-Order Model ────────────────────────────────────── */
typedef struct {
    Matrix Ar;      /* reduced system matrix (r × r) */
    Matrix Br;      /* reduced input matrix  (r × m) */
    Matrix Cr;      /* reduced output matrix (p × r) */
    Matrix Dr;      /* feedthrough (same as original) */
    int    r;       /* reduced order */
    int    m;       /* input dimension */
    int    p;       /* output dimension */

    /* Projection matrices (for backward transformation) */
    Matrix V;       /* right projection  (n × r)  */
    Matrix W;       /* left projection   (n × r)  */
} ReducedModel;

/* ── Interpolation Point Configuration ──────────────────────── */
typedef struct {
    complex_t* shifts;     /* interpolation points σᵢ */
    int        n_shifts;   /* number of points */
    int        order;      /* moments matched per point (usually 1 or 2) */
} InterpConfig;

/* ── Core API: Interpolatory Reduction ──────────────────────── */

/*
 * interpolatory_reduce_siso
 *   Perform one-sided interpolatory reduction for SISO systems.
 *
 *   Constructs V = [ (σ₁I−A)⁻¹B | (σ₂I−A)⁻¹B | ... | (σₖI−A)⁻¹B ]
 *   and projects: Â = VᵀAV (with W = V, i.e., Galerkin projection).
 *
 *   Theorem (Grimme 1997): Each column (σᵢI−A)⁻¹B in V ensures
 *   that Ĥ(σᵢ) = H(σᵢ); i.e., the reduced model interpolates
 *   the original transfer function at σᵢ.
 *
 *   Complexity: O(r · n²) dominated by shifted solves.
 *
 *   Parameters:
 *     sys:   original state-space system (SISO: m = p = 1)
 *     cfg:   interpolation point configuration
 *     model: output reduced model (allocated by caller, r = cfg->n_shifts)
 *
 *   Returns: 0 on success, -1 on error (singular matrix, memory, etc.)
 */
int interpolatory_reduce_siso(const StateSpace* sys,
                               const InterpConfig* cfg,
                               ReducedModel* model);

/*
 * interpolatory_reduce_mimo_tangential
 *   Perform tangential interpolatory reduction for MIMO systems.
 *
 *   Constructs rational Krylov subspaces with tangential directions r̂ᵢ:
 *     vᵢ = (σᵢE−A)⁻¹B·r̂ᵢ
 *   and left tangential directions ℓ̂ᵢ:
 *     wᵢ = (σᵢE−A)⁻ᵀCᵀ·ℓ̂ᵢ
 *
 *   Theorem (Gallivan, Vandendorpe, Van Dooren 2004): Tangential
 *   interpolation matches the transfer function along selected
 *   input-output directions at each shift.
 *
 *   Complexity: O(r · n² + r² · n) for two-sided tangential method.
 */
int interpolatory_reduce_mimo_tangential(const StateSpace* sys,
                                          const InterpConfig* cfg,
                                          const complex_t* r_hat,
                                          const complex_t* l_hat,
                                          ReducedModel* model);

/*
 * interpolatory_reduce_two_sided
 *   Two-sided interpolatory reduction matching twice the moments
 *   of the one-sided method at the same reduced order.
 *
 *   Uses right Krylov basis V and left Krylov basis W:
 *     V = span of rational Krylov with right-hand side B
 *     W = span of rational Krylov with right-hand side Cᵀ
 *   Projects: Â = WᵀAV (with WᵀV = I enforced via biorthogonalization).
 *
 *   Theorem (Villemagne & Skelton 1987): A two-sided method of
 *   order r matches 2r moments versus r moments for one-sided.
 */
int interpolatory_reduce_two_sided(const StateSpace* sys,
                                    const InterpConfig* cfg,
                                    ReducedModel* model);

/* ── Transfer Function Evaluation ────────────────────────────── */

/*
 * transfer_function_evaluate
 *   Evaluate H(s) = C(sI−A)⁻¹B + D at a complex frequency s.
 *
 *   For SISO systems (m = p = 1): returns scalar complex value.
 *   For MIMO systems: fills H matrix (p × m, row-major).
 *
 *   Computed by solving (sI−A)X = B, then H = CX + D.
 *
 *   Complexity: O(n³) for dense solve, O(n) for sparse/structured.
 *
 *   Parameters:
 *     sys: state-space realization
 *     s:   complex frequency point
 *     H:   output transfer matrix (p × m, allocated by caller)
 *
 *   Returns: 0 on success, -1 on failure.
 */
int transfer_function_evaluate(const StateSpace* sys,
                                complex_t s,
                                complex_t* H);

/*
 * transfer_function_error
 *   Compute ‖Ĥ(s) − H(s)‖ at frequency s.
 *   Returns the Frobenius norm of the error matrix.
 *
 *   Useful for verifying interpolation conditions:
 *     If the reduced model interpolates at σ, then error(σ) → 0.
 */
real_t transfer_function_error(const StateSpace* sys,
                                const ReducedModel* model,
                                complex_t s);

/* ── Memory Management ──────────────────────────────────────── */

Matrix   matrix_alloc(int rows, int cols);
void     matrix_free(Matrix* m);
void     matrix_set_zero(Matrix* m);
void     matrix_copy(const Matrix* src, Matrix* dst);
void     matrix_print(const Matrix* m, const char* name);

StateSpace    ss_alloc(int n, int m, int p);
void          ss_free(StateSpace* sys);
void          ss_print(const StateSpace* sys, const char* name);

ReducedModel  reduced_model_alloc(int r, int m, int p, int n_orig);
void          reduced_model_free(ReducedModel* model);
void          reduced_model_print(const ReducedModel* model, const char* name);

#ifdef __cplusplus
}
#endif

#endif /* INTERPOLATORY_REDUCTION_H */
