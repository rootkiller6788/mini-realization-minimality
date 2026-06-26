#ifndef BALANCE_TRUNCATION_H
#define BALANCE_TRUNCATION_H

#include "state_space.h"
#include "gramian.h"
#include "hankel_svd.h"

/* ============================================================================
 * Balanced Truncation Model Order Reduction
 *
 * Balanced Truncation (Moore, 1981) is the gold standard for model order
 * reduction of stable LTI systems. The key insight is that the state-space
 * basis should be chosen so that states that are "hard to reach" and "hard
 * to observe" simultaneously are the ones that should be discarded.
 *
 * Algorithm Overview:
 *   1. Compute controllability Gramian W_c and observability Gramian W_o
 *      by solving Lyapunov equations.
 *   2. Compute Cholesky factors: W_c = L_c L_c^T, W_o = L_o L_o^T.
 *   3. Compute SVD of L_o^T L_c = U Sigma V^T (Hankel singular values).
 *   4. Construct balancing transformation T from the SVD factors.
 *   5. Apply T to get balanced system.
 *   6. Truncate states corresponding to the smallest HSVs.
 *
 * Error Bound (Glover, 1984):
 *   If the original system G has Hankel singular values sigma_1 >= ... >= sigma_n > 0,
 *   and G_r is the r-th order balanced truncation, then:
 *
 *     sigma_{r+1} <= ||G - G_r||_inf <= 2 * sum_{i=r+1}^n sigma_i
 *
 *   This is an a-priori error bound; no need for simulation to estimate error!
 *
 * Key References:
 *   Moore, B.C. "Principal Component Analysis in Linear Systems..."
 *     IEEE Trans. Auto. Control, AC-26(1):17-32, 1981
 *   Glover, K. "All optimal Hankel-norm approximations..."
 *     Int. J. Control, 39(6):1115-1193, 1984
 *   Laub, A.J., Heath, M.T., Paige, C.C., Ward, R.C. "Computation of system
 *     balancing transformations..." IEEE Trans. Auto. Control, 1987
 *   Antoulas, A.C. "Approximation of Large-Scale Dynamical Systems"
 *     SIAM, 2005
 * ============================================================================ */

/* --- L1: Core Data Structures --- */

/** Balanced truncation result */
typedef struct {
    LTISystem* reduced;
    LTISystem* balanced;
    double* sigma;
    int n;
    int r;
    double* T;
    double* T_inv;
    double error_bound;
    double actual_error;
    double energy_retained;
} BalancedTruncation;

/** Balanced truncation options */
typedef struct {
    int r;
    double energy_threshold;
    double error_tolerance;
    bool use_sr_method;
    bool preserve_D;
    bool compute_error;
    int error_freq_points;
    bool enforce_stability;
} BTOptions;

/** Comparison result between original and reduced system */
typedef struct {
    int r;
    double hinf_error;
    double hinf_bound;
    double h2_error;
    double hankel_error;
    double* freq_points;
    double* freq_response_orig;
    double* freq_response_red;
    int n_freq;
} BTComparison;

/** Mode truncation based on DC gain matching */
typedef struct {
    LTISystem* reduced;
    int n, r;
    double dc_gain_error;
    bool dc_matched;
} DCMatchedReduction;

/** Singular perturbation approximation result */
typedef struct {
    LTISystem* reduced;
    int n, r;
    bool preserves_steady_state;
} SingularPerturbation;

/* --- L2: Core Operations --- */

BTOptions bt_options_default(void);

BalancedTruncation* balanced_truncation(const LTISystem* sys,
                                         const BTOptions* opts);

void bt_result_free(BalancedTruncation* bt);

void bt_print(const BalancedTruncation* bt);

/* --- L3: Mathematical Structure Operations --- */

BalancedTruncation* bt_square_root(const LTISystem* sys, int r);

BalancedTruncation* bt_direct(const LTISystem* sys, int r);

LTISystem* bt_balanced_realization(const LTISystem* sys);

SingularPerturbation* bt_singular_perturbation(const LTISystem* sys, int r);
void sp_result_free(SingularPerturbation* sp);

DCMatchedReduction* bt_dc_matched_truncation(const LTISystem* sys, int r);
void dcm_result_free(DCMatchedReduction* dcm);

BTComparison* bt_compare_systems(const LTISystem* orig, const LTISystem* reduced,
                                  double omega_min, double omega_max, int n_freq);
void bt_comparison_free(BTComparison* cmp);
void bt_comparison_print(const BTComparison* cmp);

int bt_auto_order(const LTISystem* sys, double energy_threshold);

double bt_hinf_error(const LTISystem* orig, const LTISystem* reduced,
                     double tol, int max_iter);
double bt_h2_error(const LTISystem* orig, const LTISystem* reduced);

LTISystem* bt_random_stable_system(int n, int m, int p);

LTISystem* bt_benchmark_heat_equation(int n);
LTISystem* bt_benchmark_cd_player(void);
LTISystem* bt_benchmark_building(int n_floors);

#endif /* BALANCE_TRUNCATION_H */
