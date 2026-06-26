/**
 * @file state_space.h
 * @brief State-space model data structures and basic operations
 *
 * Defines the fundamental data types for linear time-invariant (LTI)
 * state-space systems and their core operations.
 *
 * A state-space system is defined as:
 *   ẋ(t) = A x(t) + B u(t)
 *   y(t) = C x(t) + D u(t)
 *
 * where x ∈ R^n, u ∈ R^m, y ∈ R^p.
 *
 * Reference: Kailath, "Linear Systems" (1980), Chapter 2
 * Reference: Chen, "Linear System Theory and Design" (1999), Chapter 3
 *
 * Course alignment:
 *   MIT 6.241 - Dynamic Systems and Control
 *   Stanford AA203 - Optimal and Learning-based Control
 *   ETH 227-0216 - Control Systems II
 */

#ifndef MINI_MINIMAL_REALIZATION_STATE_SPACE_H
#define MINI_MINIMAL_REALIZATION_STATE_SPACE_H

#include <stddef.h>
#include <stdint.h>
#include <complex.h>
/* Prevent macro I from complex.h conflicting with matrix variable names */
#undef I

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * Matrix type (dense, column-major storage)
 * ------------------------------------------------------------------------- */

/** Dense real matrix with column-major storage */
typedef struct {
    double *data;
    size_t  rows;
    size_t  cols;
    size_t  ld;      /* leading dimension >= rows */
    int     owned;   /* 1 = owns data, 0 = borrowed view */
} matrix_t;

/** Dense complex matrix */
typedef struct {
    double complex *data;
    size_t rows, cols, ld;
    int    owned;
} cmatrix_t;

/* ---------------------------------------------------------------------------
 * State-space model (continuous-time LTI)
 * ------------------------------------------------------------------------- */

/** Continuous/discrete-time LTI state-space model */
typedef struct {
    matrix_t A;   /* System matrix (n×n) */
    matrix_t B;   /* Input matrix (n×m) */
    matrix_t C;   /* Output matrix (p×n) */
    matrix_t D;   /* Feedthrough matrix (p×m) */
    size_t   n;   /* State dimension */
    size_t   m;   /* Number of inputs */
    size_t   p;   /* Number of outputs */
    int      is_dt; /* 0=CT, 1=DT */
} ss_model_t;

/* ---------------------------------------------------------------------------
 * Transfer function (SISO)
 * ------------------------------------------------------------------------- */

/** Polynomial: coeff[0]*s^degree + ... + coeff[degree] */
typedef struct {
    double *coeff;
    size_t  degree;
} polynomial_t;

/** SISO transfer function G(s) = gain * num(s) / den(s) */
typedef struct {
    polynomial_t num;
    polynomial_t den;
    double       gain;
} tf_siso_t;

/* ---------------------------------------------------------------------------
 * Matrix allocation / freeing
 * ------------------------------------------------------------------------- */

matrix_t matrix_alloc(size_t rows, size_t cols);
matrix_t matrix_view(double *data, size_t rows, size_t cols, size_t ld);
void     matrix_free(matrix_t *mat);
matrix_t matrix_copy(const matrix_t *src);
void     matrix_zero(matrix_t *A);

static inline double matrix_get(const matrix_t *A, size_t i, size_t j) {
    return A->data[j * A->ld + i];
}
static inline void matrix_set(const matrix_t *A, size_t i, size_t j, double val) {
    A->data[j * A->ld + i] = val;
}

/* ---------------------------------------------------------------------------
 * Matrix arithmetic
 * ------------------------------------------------------------------------- */

int    matrix_add(const matrix_t *A, const matrix_t *B, matrix_t *C);
int    matrix_sub(const matrix_t *A, const matrix_t *B, matrix_t *C);
int    matrix_mul(const matrix_t *A, const matrix_t *B, matrix_t *C);
void   matrix_scale(matrix_t *A, double alpha);
int    matrix_transpose(const matrix_t *A, matrix_t *B);
double matrix_frobenius_norm(const matrix_t *A);
int    matrix_set_identity(matrix_t *A);

/* ---------------------------------------------------------------------------
 * Linear algebra: rank, solve, inverse, eigenvalues
 * ------------------------------------------------------------------------- */

size_t matrix_rank(const matrix_t *A, double tol);
int    matrix_solve(matrix_t *A, matrix_t *b, matrix_t *x);
int    matrix_invert(matrix_t *A, matrix_t *inv);
int    matrix_eigenvalues(matrix_t *A, double *eig_real, double *eig_imag,
                          size_t max_iter);
int    matrix_is_hurwitz(const matrix_t *A, double tol, size_t max_iter);
int    matrix_is_schur(const matrix_t *A, double tol, size_t max_iter);

/* ---------------------------------------------------------------------------
 * Lyapunov equation solver
 * ------------------------------------------------------------------------- */

/** Solve A P + P A^T + Q = 0 (continuous-time Lyapunov) using Bartels-Stewart */
int lyapunov_solve_ct(const matrix_t *A, const matrix_t *Q, matrix_t *P);

/** Solve A P A^T - P + Q = 0 (discrete-time Lyapunov) */
int lyapunov_solve_dt(const matrix_t *A, const matrix_t *Q, matrix_t *P);

/* ---------------------------------------------------------------------------
 * State-space operations
 * ------------------------------------------------------------------------- */

ss_model_t ss_model_alloc(size_t n, size_t m, size_t p);
void       ss_model_free(ss_model_t *sys);
int        ss_to_tf_siso(const ss_model_t *sys, polynomial_t *num, polynomial_t *den);
double     ss_impulse_response(const ss_model_t *sys, double t);
int        ss_simulate_rk4(const ss_model_t *sys, const double *x0,
                           const double *u, double t0, double tf,
                           size_t n_steps, matrix_t *x_out, matrix_t *y_out);
void       ss_model_print(const ss_model_t *sys);

/* ---------------------------------------------------------------------------
 * Polynomial operations
 * ------------------------------------------------------------------------- */

polynomial_t polynomial_alloc(size_t degree);
void         polynomial_free(polynomial_t *p);
double       polynomial_eval(const polynomial_t *p, double x);
void         polynomial_mul(const polynomial_t *p, const polynomial_t *q, polynomial_t *r);
int          polynomial_add(const polynomial_t *p, const polynomial_t *q, polynomial_t *r);
int          polynomial_roots(const polynomial_t *p, double *roots_real,
                              double *roots_imag);

/* ---------------------------------------------------------------------------
 * Matrix exponential (utility, used across modules)
 * ------------------------------------------------------------------------- */

/**
 * Compute exp(A*t) via Taylor series with scaling and squaring.
 * For use in controllability/observability Gramian computation
 * and impulse response evaluation.
 */
void matrix_exp_taylor(const matrix_t *A, double t, matrix_t *expAt);

#ifdef __cplusplus
}
#endif

#endif /* MINI_MINIMAL_REALIZATION_STATE_SPACE_H */
