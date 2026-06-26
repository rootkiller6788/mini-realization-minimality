/**
 * @file minimal_realization.h
 * @brief Unified API for minimal realization theory and computation
 *
 * Minimal Realization Theory — a cornerstone of linear systems theory
 * that answers: "What is the smallest state-space model that produces
 * a given input-output behavior?"
 *
 * Key results unified in this header:
 *
 * Theorem 1 (Kalman, 1963):
 *   A realization (A,B,C,D) is minimal iff it is both controllable
 *   and observable.
 *
 * Theorem 2 (Gilbert, 1963):
 *   Any two minimal realizations of the same transfer function are
 *   related by a similarity transformation (unique up to basis change).
 *
 * Theorem 3 (Ho-Kalman, 1966):
 *   An infinite sequence of Markov parameters has a finite-dimensional
 *   realization iff the Hankel matrix has finite rank. The minimal
 *   order equals the rank.
 *
 * Theorem 4 (Moore, 1981):
 *   Balanced truncation of order r preserves stability and the error
 *   is bounded by twice the sum of truncated Hankel singular values.
 *
 * Reference: Antsaklis & Michel, "A Linear Systems Primer" (2007)
 * Reference: Kailath, "Linear Systems" (1980)
 * Reference: Zhou, Doyle & Glover, "Robust and Optimal Control" (1996)
 *
 * Course alignment:
 *   MIT 6.241/6.242 - Realization theory cornerstone
 *   Stanford AA203/AA215A - From realization to model reduction
 *   ETH 227-0216/227-0220 - Complete realization pipeline
 *   Caltech CDS 110/210 - State-space geometric approach
 *   Cambridge 4F2/4F3 - Classical to modern realization
 */

#ifndef MINI_MINIMAL_REALIZATION_H
#define MINI_MINIMAL_REALIZATION_H

#include "state_space.h"
#include "controllability.h"
#include "observability.h"
#include "kalman_decomposition.h"
#include "hankel_realization.h"
#include "balanced_realization.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Library version information.
 */
#define MINI_MINIMAL_REALIZATION_VERSION_MAJOR 1
#define MINI_MINIMAL_REALIZATION_VERSION_MINOR 0
#define MINI_MINIMAL_REALIZATION_VERSION_PATCH 1

const char *mini_minimal_realization_version(void);

/* ---------------------------------------------------------------------------
 * High-level minimal realization API
 * ------------------------------------------------------------------------- */

/**
 * Compute a minimal realization from an arbitrary state-space model.
 *
 * This is the "one-stop" function that:
 *  1. Checks if the system is already minimal (early exit).
 *  2. If not, performs Kalman decomposition.
 *  3. Extracts the controllable/observable subsystem.
 *  4. Returns the minimal realization.
 *
 * @param sys input state-space model (any realization)
 * @param minimal output minimal realization (allocated internally)
 * @return 0 on success, -1 on error
 */
int minimal_realization(const ss_model_t *sys, ss_model_t *minimal);

/**
 * Compute a minimal realization from transfer function data (SISO).
 *
 * Given numerator and denominator polynomials, this function:
 *  1. Constructs a canonical realization (controller or observer form).
 *  2. Checks and reduces to minimal if necessary.
 *
 * @param tf SISO transfer function
 * @param minimal output state-space model
 * @return 0 on success
 */
int minimal_realization_from_tf(const tf_siso_t *tf, ss_model_t *minimal);

/**
 * Compute a minimal realization from Markov parameters (impulse response).
 *
 * Uses the Ho-Kalman algorithm with automatic order determination.
 *
 * @param markov Markov parameters h_1, h_2, ... (length 2*max_order)
 * @param max_order bound on expected system order
 * @param minimal output minimal realization
 * @return actual order, or -1 on error
 */
int minimal_realization_from_markov(const double *markov, size_t max_order,
                                     ss_model_t *minimal);

/* ---------------------------------------------------------------------------
 * Realization comparison
 * ------------------------------------------------------------------------- */

/**
 * Check if two state-space realizations are equivalent
 * (same transfer function).
 *
 * For SISO systems, compares Markov parameters up to order 2n
 * where n = max(n1, n2).
 *
 * @return 1 if equivalent, 0 if not
 */
int realizations_equivalent(const ss_model_t *sys1, const ss_model_t *sys2,
                            double tol);

/**
 * Compute the similarity transformation between two minimal realizations
 * of the same system. Returns T such that A2 = T A1 T^{-1}, etc.
 *
 * Uses the generalized controllability/observability matrix approach.
 *
 * @return 0 on success, -1 if systems not equivalent or not minimal
 */
int similarity_transform(const ss_model_t *sys1, const ss_model_t *sys2,
                          matrix_t *T);

/* ---------------------------------------------------------------------------
 * McMillan degree
 * ------------------------------------------------------------------------- */

/**
 * Compute the McMillan degree of a transfer function (the order of
 * its minimal realization).
 *
 * For SISO: number of poles (after pole-zero cancellation).
 * For MIMO: sum of pole degrees in Smith-McMillan form.
 *
 * @param tf SISO transfer function
 * @return McMillan degree, or -1 on error
 */
int mcmillan_degree_siso(const tf_siso_t *tf);

/**
 * Compute the McMillan degree from Markov parameters via Hankel rank.
 * @return McMillan degree
 */
int mcmillan_degree_markov(const double *markov, size_t max_order, double tol);

#ifdef __cplusplus
}
#endif

#endif /* MINI_MINIMAL_REALIZATION_H */
