#ifndef GRAMIAN_H
#define GRAMIAN_H

#include "state_space.h"

/* ============================================================================
 * Controllability and Observability Gramians
 *
 * Definition (Controllability Gramian):
 *   The controllability Gramian W_c of a stable LTI system is the unique
 *   positive semi-definite solution to the Lyapunov equation:
 *
 *     A W_c + W_c A' + B B' = 0
 *
 *   Equivalently: W_c = ∫₀^∞ e^(At) B B' e^(A't) dt
 *
 *   Interpretation: W_c(i,j) measures how much energy is needed to transfer
 *   the state from 0 to a point along direction (i,j). A small singular value
 *   of W_c means the corresponding state direction is "hard to reach."
 *
 * Definition (Observability Gramian):
 *   The observability Gramian W_o of a stable LTI system is the unique
 *   positive semi-definite solution to the Lyapunov equation:
 *
 *     A' W_o + W_o A + C' C = 0
 *
 *   Equivalently: W_o = ∫₀^∞ e^(A't) C' C e^(At) dt
 *
 *   Interpretation: W_o(i,j) measures how much output energy is produced
 *   by the state component in direction (i,j). A small singular value of
 *   W_o means the corresponding state direction is "hard to observe."
 *
 * Key References:
 *   Lyapunov, A.M. "The General Problem of the Stability of Motion" (1892)
 *   Kalman, R.E. "Contributions to the theory of optimal control"
 *     Bol. Soc. Mat. Mexicana, 1960
 *   Moore, B.C. "Principal Component Analysis in Linear Systems:
 *     Controllability, Observability, and Model Reduction"
 *     IEEE Trans. Auto. Control, 1981 (seminal balanced truncation paper)
 * ============================================================================ */

/* --- L1: Core Data Structures --- */

/** Controllability Gramian with its full eigensystem */
typedef struct {
    double* W;          /* n×n Gramian matrix, row-major */
    int n;              /* state dimension */
    double* eigenvalues;    /* eigenvalues of W (sorted descending) */
    double* eigenvectors;   /* eigenvectors, column-major, n×n */
    double* sqrt_W;         /* square root of W (for SR method) */
    double trace;           /* trace(W) = sum of eigenvalues */
    double condition_number; /* cond(W) = λ_max / λ_min */
    double* cholesky_L;     /* lower-triangular Cholesky factor */
    bool is_positive_definite;
} Gramian;

/** Cross-Gramian for SISO systems: solves A X + X A + B C = 0 */
typedef struct {
    double* X;          /* n×n cross-Gramian matrix */
    int n;
    double* eigenvalues;
} CrossGramian;

/** Empirical Gramians computed from simulation data
 *  Reference: Lall, Marsden, Glavaski "A subspace approach to balanced
 *  truncation for model reduction of nonlinear control systems"
 *  Int. J. Robust Nonlinear Control, 2002 */
typedef struct {
    double* W_c;        /* empirical controllability Gramian */
    double* W_o;        /* empirical observability Gramian */
    int n;
    int num_snapshots;  /* number of simulation snapshots used */
} EmpiricalGramian;

/** Gramian pair (W_c, W_o) for balanced truncation */
typedef struct {
    Gramian* Wc;        /* controllability Gramian */
    Gramian* Wo;        /* observability Gramian */
    double* product;    /* W_c * W_o (for computing Hankel singular values) */
    int n;
} GramianPair;

/* --- L2: Core Operations --- */

/** Compute controllability Gramian via Lyapunov equation */
Gramian* gramian_compute_controllability(const LTISystem* sys);

/** Compute observability Gramian via Lyapunov equation */
Gramian* gramian_compute_observability(const LTISystem* sys);

/** Compute both Gramians at once and return as a pair */
GramianPair* gramian_pair_compute(const LTISystem* sys);

/** Free a single Gramian */
void gramian_free(Gramian* G);

/** Free a Gramian pair */
void gramian_pair_free(GramianPair* gp);

/** Print Gramian matrix and its eigenvalues */
void gramian_print(const Gramian* G, const char* name);

/* --- L3: Mathematical Structure Operations --- */

/** Compute eigenvalue decomposition of W (via symmetric QR) */
bool gramian_eigendecompose(Gramian* G);

/** Compute Cholesky factorization W = L L' */
bool gramian_cholesky(Gramian* G);

/** Compute square root of W via Cholesky + eigendecomposition */
bool gramian_sqrt(Gramian* G);

/** Compute trace(W) */
double gramian_trace(const Gramian* G);

/** Compute condition number = λ_max / λ_min */
double gramian_condition(const Gramian* G);

/** Compute cross-Gramian for SISO systems */
CrossGramian* cross_gramian_compute(const LTISystem* sys);
void cross_gramian_free(CrossGramian* cg);

/** Compute empirical Gramians from simulation data
 *  (applicable to nonlinear systems via linearization) */
EmpiricalGramian* empirical_gramian_compute(
    double (*f)(double t, const double* x, const double* u, double* dx),
    double (*h)(double t, const double* x, double* y),
    int n, int m, int p,
    const double* x0, double dt, double t_final);
void empirical_gramian_free(EmpiricalGramian* eg);

/** Solve discrete-time Lyapunov equation: A W A' - W + B B' = 0 */
Gramian* gramian_compute_discrete_controllability(const DTLTISystem* dsys);

/** Solve discrete-time observability Lyapunov: A' W A - W + C' C = 0 */
Gramian* gramian_compute_discrete_observability(const DTLTISystem* dsys);

/** Check if Gramian satisfies the Lyapunov equation (residual check) */
double gramian_residual_controllability(const Gramian* G, const LTISystem* sys);
double gramian_residual_observability(const Gramian* G, const LTISystem* sys);

/** Compute the minimum energy to reach state direction v:
 *  E_min = v' W_c^{-1} v (controllability energy) */
double gramian_energy_to_reach(const Gramian* Wc, const double* v, int n);

/** Compute the observation energy for state direction v:
 *  E_obs = v' W_o v (observability energy) */
double gramian_observation_energy(const Gramian* Wo, const double* v, int n);

#endif /* GRAMIAN_H */
