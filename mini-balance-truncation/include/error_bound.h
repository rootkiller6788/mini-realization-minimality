#ifndef ERROR_BOUND_H
#define ERROR_BOUND_H

#include "state_space.h"
#include "hankel_svd.h"
#include "balance_truncation.h"

/* Error Bounds for Model Order Reduction
 * L4.1 Glover H-inf Error Bound (1984):
 *   sigma_{r+1} <= ||G - G_r||_inf <= 2 * sum_{i=r+1}^n sigma_i
 * L4.2 Enns Frequency-Weighted Error Bound (1984)
 * L4.3 H2 Error Bound (Gugercin & Antoulas, 2004)
 * L4.4 Stability Preservation Theorem (Pernebo & Silverman, 1982)
 */

typedef struct {
    double glover_upper_bound;
    double glover_lower_bound;
    double h2_error_bound;
    double relative_hinf_bound;
    double relative_h2_bound;
    int r;
    int n;
    double* sigma;
    double* sigma_truncated;
    double* cumulative_upper_bound;
    int n_cumulative;
} ErrorBoundReport;

typedef struct {
    double weighted_bound;
    double* weighted_hsv;
    int n;
    double omega_min, omega_max;
} FreqWeightedErrorBound;

typedef struct {
    double l2_error;
    double linf_error;
    double steady_state_error;
    double overshoot_error;
    double settling_time_error;
    double* t;
    double* e;
    int n_samples;
} TimeDomainError;

ErrorBoundReport* error_bound_compute(const HankelSVD* hsvd, int r);
void error_bound_report_free(ErrorBoundReport* report);
void error_bound_report_print(const ErrorBoundReport* report);
double error_bound_h2(const HankelSVD* hsvd, int r, double h2_norm_orig);
FreqWeightedErrorBound* error_bound_frequency_weighted(const LTISystem* sys, int r, const LTISystem* Wi, const LTISystem* Wo);
void freq_weighted_bound_free(FreqWeightedErrorBound* fwb);
double error_bound_tightness(const BalancedTruncation* bt);
TimeDomainError* error_time_domain(const LTISystem* orig, const LTISystem* reduced, const double* x0, const double* u, double dt, double t_final);
void time_domain_error_free(TimeDomainError* tde);
double error_gap_metric(const LTISystem* orig, const LTISystem* reduced, int n_freq);
bool error_check_stability_preservation(const HankelSVD* hsvd, int r);
double error_nu_gap(const LTISystem* G1, const LTISystem* G2, int n_freq);

#endif