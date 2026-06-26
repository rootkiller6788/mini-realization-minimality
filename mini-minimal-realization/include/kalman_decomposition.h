/**
 * @file kalman_decomposition.h
 * @brief Kalman canonical decomposition of LTI state-space systems
 *
 * Every LTI system can be decomposed into four subsystems via a
 * similarity transformation T:
 *
 *   ┌───────┬───────┬───────┬───────┐
 *   │ A_co  │  0    │  *    │  0    │  ← controllable + observable
 *   │ A_21  │ A_co_ │ A_23  │ A_24  │  ← controllable + not observable
 *   │  0    │  0    │ A_co_ │  0    │  ← not controllable + observable
 *   │  0    │  0    │ A_43  │ A_co_ │  ← not controllable + not observable
 *   └───────┴───────┴───────┴───────┘
 *
 *   B = [B_co; B_co_; 0; 0]
 *   C = [C_co, 0, C_co_, 0]
 *
 * The transfer function depends ONLY on the co-part (minimal realization).
 *
 * Theorem (Kalman, 1963): A realization is minimal iff it is both
 * completely controllable and completely observable.
 *
 * Reference: Kalman, "Mathematical description of linear dynamical
 *            systems" (1963)
 * Reference: Gilbert, "Controllability and observability in
 *            multivariable control systems" (1963)
 * Reference: Antsaklis & Michel, "A Linear Systems Primer" (2007), Ch.4
 *
 * Course alignment:
 *   MIT 6.241 - Kalman decomposition theorem
 *   Stanford AA203 - Minimal realization theory
 *   Berkeley ME 232 - Canonical decomposition
 *   Caltech CDS 110 - State-space geometry
 *   ETH 227-0216 - Structural properties
 */

#ifndef MINI_MINIMAL_REALIZATION_KALMAN_DECOMPOSITION_H
#define MINI_MINIMAL_REALIZATION_KALMAN_DECOMPOSITION_H

#include "state_space.h"

#ifdef __cplusplus
extern "C" {
#endif

/** Subspace types in Kalman decomposition */
typedef enum {
    SUBSPACE_CO = 0,   /* controllable & observable */
    SUBSPACE_CO_BAR,   /* controllable & unobservable */
    SUBSPACE_CBAR_O,   /* uncontrollable & observable */
    SUBSPACE_CBAR_OBAR /* uncontrollable & unobservable */
} kalman_subspace_t;

/** Result of Kalman decomposition */
typedef struct {
    ss_model_t transformed;   /* Transformed system in canonical form */
    matrix_t   T;             /* Similarity transform: x̄ = T x */
    matrix_t   T_inv;         /* Inverse transform: x = T^{-1} x̄ */
    size_t     dim_co;        /* Dimension of co-subspace (minimal order) */
    size_t     dim_co_bar;    /* Dimension of controllable/unobservable */
    size_t     dim_cbar_o;    /* Dimension of uncontrollable/observable */
    size_t     dim_cbar_obar; /* Dimension of uncontrollable/unobservable */
} kalman_decomp_t;

/* ---------------------------------------------------------------------------
 * Kalman decomposition
 * ------------------------------------------------------------------------- */

/**
 * Compute the Kalman canonical decomposition of an LTI system.
 *
 * Algorithm (sequential subspace intersection):
 *  1. Find controllable subspace C via controllability matrix columns.
 *  2. Find unobservable subspace Ō via observability matrix nullspace.
 *  3. Partition state space into four subspaces by intersecting C and Ō.
 *  4. Build similarity transformation T from the subspace bases.
 *
 * Complexity: O(n^3)
 *
 * @param sys state-space model
 * @param result output decomposition struct (allocated by caller via
 *               kalman_decomp_alloc)
 * @return 0 on success, -1 on error
 */
int kalman_decompose(const ss_model_t *sys, kalman_decomp_t *result);

/**
 * Allocate a kalman_decomp_t structure for a system of order n,m,p.
 */
kalman_decomp_t kalman_decomp_alloc(size_t n, size_t m, size_t p);

/**
 * Free all memory in a kalman_decomp_t.
 */
void kalman_decomp_free(kalman_decomp_t *kd);

/**
 * Extract the minimal realization (co-part) from a Kalman decomposition.
 *
 * The resulting system (A_co, B_co, C_co, D) has the same transfer
 * function as the original system but with minimal state dimension.
 *
 * @param kd Kalman decomposition result
 * @param min_sys output minimal system (allocated by caller)
 * @return 0 on success
 */
int kalman_extract_minimal(const kalman_decomp_t *kd, ss_model_t *min_sys);

/**
 * Verify that the extracted subsystem is indeed minimal
 * (controllable + observable).
 * @return 1 if minimal, 0 otherwise
 */
int kalman_verify_minimality(const kalman_decomp_t *kd, double tol);

/* ---------------------------------------------------------------------------
 * Gilbert's realization algorithm
 * ------------------------------------------------------------------------- */

/**
 * Gilbert's method for constructing a state-space realization from a
 * transfer function matrix (MIMO).
 *
 * Given G(s) with partial fraction expansion:
 *   G(s) = D + ∑_{i=1}^r R_i / (s - λ_i)
 *
 * where each residue matrix R_i has rank ρ_i, factor R_i = C_i B_i,
 * construct a realization of order n = ∑ ρ_i.
 *
 * This realization is minimal if the poles λ_i are distinct.
 *
 * @param poles array of r distinct poles
 * @param residues array of r residue matrices (p×m)
 * @param r number of poles
 * @param sys output state-space realization
 * @return 0 on success
 */
int gilbert_realization(const double complex *poles,
                         const matrix_t *residues,
                         size_t r, ss_model_t *sys);

/* ---------------------------------------------------------------------------
 * Minimality check utilities
 * ------------------------------------------------------------------------- */

/**
 * Check if a given realization is minimal via Kalman rank test.
 * Returns 1 if minimal (both controllable and observable), 0 otherwise.
 */
int is_minimal(const ss_model_t *sys, double tol);

/**
 * Compute the minimal order of a system directly from the
 * controllability and observability matrices without full decomposition.
 *
 * Returns the rank of the product C * O (the Hankel matrix approach).
 */
size_t minimal_order(const ss_model_t *sys, double tol);

/**
 * Reduce a non-minimal system to a minimal one by removing
 * uncontrollable and unobservable states using Kalman decomposition.
 *
 * @param sys input system (freed on success, caller should not reuse)
 * @param min_sys output minimal system (allocated by this function)
 * @return 0 on success
 */
int minimal_reduce(ss_model_t *sys, ss_model_t *min_sys, double tol);

#ifdef __cplusplus
}
#endif

#endif /* MINI_MINIMAL_REALIZATION_KALMAN_DECOMPOSITION_H */
