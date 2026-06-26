#ifndef MODEL_REDUCTION_H
#define MODEL_REDUCTION_H

#include "state_space.h"
#include "gramian.h"
#include "hankel_svd.h"
#include "balance_truncation.h"

/* Model Reduction Framework - unified interface to multiple methods:
 * Balanced Truncation, Singular Perturbation, POD, Krylov, Modal Truncation
 * Reference: Antoulas, SIAM 2005; Benner et al., SIAM Review 2015 */

typedef enum {
    MR_BALANCED_TRUNCATION = 0,
    MR_SINGULAR_PERTURBATION = 1,
    MR_HANKEL_NORM = 2,
    MR_POD = 3,
    MR_KRYLOV = 4,
    MR_MODAL_TRUNCATION = 5,
    MR_DC_MATCHED = 6,
    MR_FREQUENCY_WEIGHTED_BT = 7,
    MR_TIME_LIMITED_BT = 8
} ReductionMethod;

typedef struct {
    ReductionMethod method;
    int r;
    double tolerance;
    double energy_threshold;
    int krylov_moments;
    double frequency_center;
    bool enforce_stability;
    bool verbose;
} ReductionConfig;

typedef struct {
    LTISystem* reduced;
    ReductionMethod method_used;
    int n, r;
    double reduction_ratio;
    double hinf_error_bound;
    double h2_error_bound;
    double computation_time_ms;
    double* frequency_response_orig;
    double* frequency_response_red;
    int n_freq;
    bool stable;
    bool converged;
} ReductionResult;

typedef struct {
    ReductionMethod recommended;
    double score;
    char reason[256];
} MethodRecommendation;

typedef struct {
    int n_original;
    int n_freq;
    double* freq_points;
    int n_methods;
    ReductionResult** results;
    ReductionMethod* methods;
} MethodComparison;

ReductionConfig reduction_config_default(void);
ReductionResult* model_reduce(const LTISystem* sys, const ReductionConfig* config);
void reduction_result_free(ReductionResult* rr);
MethodRecommendation model_recommend_method(const LTISystem* sys, int r, double tolerance);
MethodComparison* model_compare_methods(const LTISystem* sys, const ReductionMethod* methods, int n_methods, int r);
void method_comparison_free(MethodComparison* mc);
void method_comparison_print(const MethodComparison* mc);
ReductionResult* pod_reduce(const double* X_snapshots, int n_states, int n_snapshots, int r);
ReductionResult* krylov_reduce(const LTISystem* sys, int k, double expansion_point);
ReductionResult* modal_truncation_reduce(const LTISystem* sys, int r);
double* modal_dominance(const LTISystem* sys, int* ranking);
int model_auto_order(const LTISystem* sys, const ReductionConfig* config);
bool model_verify_error(const LTISystem* orig, const LTISystem* reduced, double hinf_tol, double h2_tol);
void reduction_result_print(const ReductionResult* rr);

#endif
