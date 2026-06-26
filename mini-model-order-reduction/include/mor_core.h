/**
 * @file mor_core.h
 * @brief Model Order Reduction: Core Definitions, Structures, and Fundamental Laws
 *
 * Knowledge: L1 Definitions, L2 Core Concepts, L3 Math Structures, L4 Fundamental Laws
 * References: Antoulas 2005, Moore 1981, Glover 1984, Zhou-Doyle-Glover 1996
 * Courses: MIT 6.241, Stanford CMX310, ETH 227-0432, Cambridge Part II Control
 */

#ifndef MOR_CORE_H
#define MOR_CORE_H
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L3: Mathematical Structures
 * =================================================================== */

/** Continuous-time LTI state-space: dx/dt = A x + B u,  y = C x + D u */
typedef struct {
    int n, m, p;
    double *A, *B, *C, *D;
} LTISystem;

/** Discrete-time LTI: x_{k+1} = A x_k + B u_k,  y_k = C x_k + D u_k */
typedef struct {
    int n, m, p;
    double *A, *B, *C, *D;
    double Ts;
} DTLTISystem;

/** Controllability Gramian: A P + P A^T + B B^T = 0 (continuous-time) */
typedef struct {
    int n;
    double *P;
    bool is_posdef;
    double cond;
} ControllabilityGramian;

/** Observability Gramian: A^T Q + Q A + C^T C = 0 (continuous-time) */
typedef struct {
    int n;
    double *Q;
    bool is_posdef;
    double cond;
} ObservabilityGramian;

/**
 * Hankel singular values: sigma_i = sqrt(lambda_i(P Q))
 * Sorted descending. Invariant under state transformations.
 * Number of non-zero HSVs equals the McMillan degree.
 */
typedef struct {
    int n;
    double *sigma;
    double *cum_energy;
    double energy_sum;
} HankelSingularValues;

/** Error system: G_e(s) = G(s) - G_r(s) */
typedef struct {
    int n_full, n_reduced, m, p;
    double *A_aug, *B_aug, *C_aug;
} ErrorSystem;

/* ===================================================================
 * L1: Core Definitions -- Reduction Method Taxonomy
 * =================================================================== */

typedef enum {
    MOR_BALANCED_TRUNCATION      = 0,
    MOR_BALANCED_RESIDUALIZATION = 1,
    MOR_PROPER_ORTHOGONAL_DECOMP = 2,
    MOR_KRYLOV_SUBSPACE          = 3,
    MOR_RATIONAL_INTERPOLATION   = 4,
    MOR_MODAL_TRUNCATION         = 5,
    MOR_SINGULAR_PERTURBATION    = 6,
    MOR_HANKEL_NORM              = 7,
    MOR_TPWL                     = 8,
    MOR_DEIM                     = 9,
    MOR_COUNT
} MORMethod;

const char *mor_method_name(MORMethod m);

typedef struct {
    MORMethod method;
    int original_order;
    int reduced_order;
    LTISystem *reduced_system;
    double hinf_error_bound;
    double hinf_error_actual;
    double h2_error;
    double energy_retention;
    bool stability_preserved;
    double *projection_V;
    double *projection_W;
    double *hankel_sv;
} ReductionResult;

/* ===================================================================
 * L2: Core Concepts -- Transfer Functions, Norms, System Properties
 * =================================================================== */

/** G(s) = C (sI - A)^{-1} B + D at complex frequency s */
int mor_transfer_eval(const LTISystem *sys, double s_re, double s_im,
                      double *G_re, double *G_im);

/** H-infinity norm: ||G||_inf = sup_omega sigma_max(G(j omega)) */
double mor_hinf_norm(const LTISystem *sys, double tol);

/** H-2 norm: ||G||_2^2 = trace(C P C^T) = trace(B^T Q B) */
double mor_h2_norm(const LTISystem *sys);

/** Check if A is Hurwitz: Re(lambda_i(A)) < 0 for all i */
bool mor_is_stable(const LTISystem *sys);

/** Check controllability: rank([B AB ... A^{n-1}B]) == n */
bool mor_is_controllable(const LTISystem *sys, double tol);

/** Check observability: rank([C; CA; ...; CA^{n-1}]) == n */
bool mor_is_observable(const LTISystem *sys, double tol);

/** McMillan degree = number of non-zero Hankel singular values */
int mor_mcmillan_degree(const LTISystem *sys, double tol);

/** Frequency response G(j omega_k) for k = 0..n_freqs-1 */
int mor_freq_response(const LTISystem *sys, const double *omega,
                      int n_freqs, double *response);

/** Markov parameters: H_k = C A^k B for k = 0..K-1 */
int mor_markov_parameters(const LTISystem *sys, int K, double *H);

/** Impulse response: y(t) = C e^{A t} B at time t */
int mor_impulse_response(const LTISystem *sys, double t, double *y);

/** Step response: y(t) = C A^{-1} (e^{A t} - I) B at time t */
int mor_step_response(const LTISystem *sys, double t, double *y);

/** Compute controllability matrix [B AB ... A^{n-1}B] */
int mor_ctrb_matrix(const LTISystem *sys, double *Ctrb);

/** Compute observability matrix [C; CA; ...; CA^{n-1}] */
int mor_obsv_matrix(const LTISystem *sys, double *Obsv);

/* ===================================================================
 * L4: Fundamental Laws -- Lyapunov Equations and Error Bounds
 * =================================================================== */

/**
 * Bartels-Stewart algorithm for A X + X A^T + Q = 0
 * O(n^3). Unique solution iff lambda_i(A) + lambda_j(A) != 0 for all i,j.
 */
int mor_lyap_continuous(const double *A, const double *Q, int n, double *X);

/** Discrete-time Lyapunov: A X A^T - X + Q = 0 */
int mor_lyap_discrete(const double *A, const double *Q, int n, double *X);

/** Controllability Gramian: A P + P A^T + B B^T = 0 */
int mor_gramian_controllability(const LTISystem *sys,
                                ControllabilityGramian *gram);

/** Observability Gramian: A^T Q + Q A + C^T C = 0 */
int mor_gramian_observability(const LTISystem *sys,
                              ObservabilityGramian *gram);

/** Hankel singular values from Gramians via Cholesky + eigenvalue */
int mor_hankel_singular_values(const double *P, const double *Q, int n,
                                HankelSingularValues *hsv);

/** Enns-Glover bound: ||G - G_r||_inf <= 2 sum_{i=r+1}^n sigma_i */
double mor_hinf_error_bound(const HankelSingularValues *hsv, int r);

/** H-2 error bound: ||G - G_r||_2^2 <= 2 sum_{i=r+1}^n sigma_i^2 */
double mor_h2_error_bound(const HankelSingularValues *hsv, int r);

/** Compute the cross-Gramian X: A X + X A + B C = 0 (square systems) */
int mor_cross_gramian(const LTISystem *sys, double *X);

/* ===================================================================
 * Matrix Utilities
 * =================================================================== */

void mor_matmul(const double *A, const double *B, double *C,
                int m, int k, int n);
void mor_transpose(const double *A, double *B, int m, int n);
void mor_eye(double *A, int n);
void mor_matcopy(const double *A, double *B, int m, int n);
void mor_matscl(double *A, double alpha, int m, int n);
void mor_matadd(const double *A, const double *B, double *C, int m, int n);
void mor_matsub(const double *A, const double *B, double *C, int m, int n);
double mor_frobenius_norm(const double *A, int m, int n);
double mor_vec_norm2(const double *x, int n);
double mor_vec_dot(const double *x, const double *y, int n);
double mor_spectral_radius(const double *A, int n, int max_iter, double tol);
int mor_linear_solve(double *A, double *b, int n);
int mor_lu_factor(double *A, int n, int *piv, int *sign);
void mor_lu_solve(const double *A, const int *piv, const double *b,
                  int n, double *x);
int mor_mat_inv(double *A, int n);

/** QR decomposition via Householder reflections: A = Q R */
int mor_qr_decomp(double *A, int m, int n, double *tau);

/** Form Q from Householder reflectors */
int mor_qr_form_Q(const double *A, int m, int n, const double *tau, double *Q);

/** Singular value decomposition (Golub-Reinsch) */
int mor_svd(double *A, int m, int n, double *S, double *U, double *Vt);

/** Symmetric eigenvalue decomposition (QL algorithm) */
int mor_symeig(double *A, int n, double *eigvals, double *eigvecs);

/** Cholesky decomposition: A = L L^T, A n x n SPD */
int mor_cholesky(const double *A, int n, double *L);

/** Real Schur decomposition: A = Q T Q^T */
int mor_schur(double *A, int n, double *T, double *Q);

/** Allocators */
LTISystem *mor_system_alloc(int n, int m, int p);
void mor_system_free(LTISystem *sys);
DTLTISystem *mor_dt_system_alloc(int n, int m, int p);
void mor_dt_system_free(DTLTISystem *sys);
ReductionResult *mor_reduction_result_alloc(int n, int r);
void mor_reduction_result_free(ReductionResult *res);
HankelSingularValues *mor_hsv_alloc(int n);
void mor_hsv_free(HankelSingularValues *hsv);
ErrorSystem *mor_error_system_alloc(int n_full, int n_red, int m, int p);
void mor_error_system_free(ErrorSystem *esys);

#ifdef __cplusplus
}
#endif

#endif /* MOR_CORE_H */
