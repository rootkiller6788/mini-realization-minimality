#ifndef HANKEL_SVD_H
#define HANKEL_SVD_H

#include "state_space.h"
#include "gramian.h"

/* ============================================================================
 * Hankel Singular Values and Singular Value Decomposition
 *
 * Definition (Hankel Singular Values):
 *   The Hankel singular values (HSV) σ₁, σ₂, ..., σₙ of a stable LTI system
 *   are the square roots of the eigenvalues of the product of the
 *   controllability and observability Gramians:
 *
 *     σᵢ = √(λᵢ(W_c W_o))  for i = 1, ..., n
 *
 *   where λᵢ denotes the i-th eigenvalue. Convention: σ₁ ≥ σ₂ ≥ ... ≥ σₙ > 0.
 *
 *   The HSVs are:
 *     - Similarity invariant: independent of state-space basis choice
 *     - Ordered: σ₁ ≥ σ₂ ≥ ... ≥ σₙ > 0 (for minimal systems)
 *     - Bounded: σᵢ ≤ ‖G‖_∞ (Hankel norm ≤ H∞ norm)
 *     - Decay rate: determines approximation quality in balanced truncation
 *
 * Key References:
 *   Adamjan, Arov, Krein "Analytic properties of Schmidt pairs for a
 *     Hankel operator..." Math. USSR Sbornik, 1971
 *   Glover, K. "All optimal Hankel-norm approximations of linear
 *     multivariable systems..." Int. J. Control, 1984
 *   Antoulas, A.C. "Approximation of Large-Scale Dynamical Systems"
 *     SIAM, 2005 — Ch. 7 on SVD methods
 * ============================================================================ */

/* --- L1: Core Data Structures --- */

/** Hankel singular value decomposition result */
typedef struct {
    double* sigma;          /* Hankel singular values σ₁ ≥ σ₂ ≥ ... ≥ σₙ */
    int n;                  /* number of HSVs (original system order) */
    double* U;              /* left singular vectors of W_c^{1/2} W_o^{1/2} */
    double* V;              /* right singular vectors */
    double hankel_norm;     /* ‖H‖ = σ₁ (the largest HSV) */
    double sum_hsv;         /* Σ σᵢ (sum of all HSVs) */
    double energy_fraction; /* (Σ_{i=1}^r σᵢ) / (Σ σᵢ) for a given r */
    int r;                  /* reduced order corresponding to energy_fraction */
} HankelSVD;

/** Truncation decision metrics */
typedef struct {
    double* sigma;          /* all Hankel singular values */
    int n;                  /* original order */
    int r;                  /* recommended reduced order */
    double energy_retained; /* fraction of energy retained (0 to 1) */
    double error_bound;     /* Glover's bound: 2 Σ_{i=r+1}^n σᵢ */
    double relative_error;  /* error bound / σ₁ */
    double decay_rate;      /* estimated σ_{i+1}/σ_i ratio */
} TruncationMetric;

/** SVD computation result with diagnostics */
typedef struct {
    double* S;              /* singular values (min(m,n) length) */
    double* U;              /* left singular vectors (m×m) */
    double* VT;             /* right singular vectors transposed (n×n) */
    int m, n;
    int rank;               /* numerical rank (tol-based) */
    double condition_number; /* σ₁ / σ_min */
    bool converged;
} SVDResult;

/* --- L2: Core Operations --- */

/** Compute Hankel singular values from Gramian pair */
HankelSVD* hankel_svd_compute(const GramianPair* gp);

/** Compute Hankel singular values directly from an LTI system */
HankelSVD* hankel_svd_from_system(const LTISystem* sys);

/** Free HankelSVD result */
void hankel_svd_free(HankelSVD* hsvd);

/** Print Hankel singular values in a formatted table */
void hankel_svd_print(const HankelSVD* hsvd);

/* --- L3: Mathematical Structure Operations --- */

/** Compute SVD of a general m×n matrix A = U S V'
 *  using Golub-Reinsch algorithm (QR-iteration based) */
SVDResult* svd_compute(const double* A, int m, int n);
void svd_result_free(SVDResult* svd);

/** Compute truncated SVD: keep only k largest singular values */
SVDResult* svd_truncated(const double* A, int m, int n, int k);

/** Determine recommended reduced order based on energy criterion:
 *  Choose smallest r such that Σ_{i=1}^r σᵢ / Σ σᵢ ≥ energy_threshold */
TruncationMetric* hankel_energy_truncation(const HankelSVD* hsvd,
                                            double energy_threshold);

/** Determine reduced order based on decay rate:
 *  truncate when σ_r / σ_1 < threshold */
TruncationMetric* hankel_decay_truncation(const HankelSVD* hsvd,
                                           double threshold);

/** Determine reduced order based on error bound:
 *  choose smallest r such that 2 Σ_{i=r+1}^n σᵢ ≤ error_tol */
TruncationMetric* hankel_error_truncation(const HankelSVD* hsvd,
                                           double error_tol);

/** Free TruncationMetric */
void truncation_metric_free(TruncationMetric* tm);

/** Compute the Hankel norm of the system = σ₁ */
double hankel_norm(const HankelSVD* hsvd);

/** Compute Hankel operator approximation error:
 *  ‖H - H_r‖ = σ_{r+1} (the (r+1)-th HSV is the Hankel norm error) */
double hankel_approximation_error(const HankelSVD* hsvd, int r);

/** Compute Glover's H∞ error bound for balanced truncation:
 *  ‖G - G_r‖_∞ ≤ 2 Σ_{i=r+1}^n σᵢ */
double glover_error_bound(const HankelSVD* hsvd, int r);

/** Compute the balanced truncation error lower bound:
 *  ‖G - G_r‖_∞ ≥ σ_{r+1} */
double error_lower_bound(const HankelSVD* hsvd, int r);

/** Compute the frequency-limited Hankel singular values
 *  Reference: Gawronski & Juang "Model reduction in limited time and
 *  frequency intervals" Int. J. Systems Science, 1990 */
HankelSVD* hankel_svd_frequency_limited(const LTISystem* sys,
                                         double omega_min, double omega_max);

/** Compute time-limited Hankel singular values */
HankelSVD* hankel_svd_time_limited(const LTISystem* sys,
                                    double t_min, double t_max);

/** Compute the cross-Gramian based HSVs (SISO only):
 *  σᵢ = |λᵢ(X)| where X solves A X + X A + B C = 0 */
HankelSVD* hankel_svd_from_cross_gramian(const CrossGramian* cg);

/** Compare two Hankel SVD results and compute relative difference */
double hankel_svd_compare(const HankelSVD* a, const HankelSVD* b);

/** Implicitly restarted Arnoldi for estimating few largest HSVs
 *  (for large-scale systems where full SVD is impractical) */
HankelSVD* hankel_svd_arnoldi(const LTISystem* sys, int k_desired);

#endif /* HANKEL_SVD_H */
