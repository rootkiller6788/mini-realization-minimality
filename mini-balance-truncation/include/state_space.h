#ifndef STATE_SPACE_H
#define STATE_SPACE_H

#include <stdbool.h>
#include <stddef.h>

/* ============================================================================
 * State-Space Representation for Linear Time-Invariant (LTI) Systems
 *
 * Canonical form:
 *   ẋ(t) = A x(t) + B u(t)        (state equation)
 *   y(t) = C x(t) + D u(t)        (output equation)
 *
 * where:
 *   x ∈ ℝⁿ  – state vector
 *   u ∈ ℝᵐ  – input vector
 *   y ∈ ℝᵖ  – output vector
 *   A ∈ ℝⁿˣⁿ – system/dynamics matrix
 *   B ∈ ℝⁿˣᵐ – input matrix
 *   C ∈ ℝᵖˣⁿ – output matrix
 *   D ∈ ℝᵖˣᵐ – feedthrough/direct-transmission matrix
 *
 * References:
 *   Kalman, R.E. "Mathematical Description of Linear Dynamical Systems" (1963)
 *   Gilbert, E.G. "Controllability and Observability in Multivariable Control
 *     Systems" SIAM J. Control, 1963
 *   Zhou, Doyle, Glover "Robust and Optimal Control" (1996), Ch. 3
 * ============================================================================ */

/* --- L1: Core Data Structures --- */

/** LTI state-space system (A, B, C, D) with dimensions n, m, p */
typedef struct {
    double* A;      /* n×n system matrix, row-major */
    double* B;      /* n×m input matrix, row-major */
    double* C;      /* p×n output matrix, row-major */
    double* D;      /* p×m feedthrough matrix, row-major */
    int n;          /* state dimension */
    int m;          /* input dimension */
    int p;          /* output dimension */
} LTISystem;

/** Eigenvalue/eigenvector pair for stability analysis */
typedef struct {
    double real;        /* real part of eigenvalue */
    double imag;        /* imaginary part of eigenvalue */
    double* eigenvector; /* associated eigenvector (length n) */
} EigenPair;

/** Discrete-time state-space system */
typedef struct {
    double* A;      /* n×n state transition matrix */
    double* B;      /* n×m input matrix */
    double* C;      /* p×n output matrix */
    double* D;      /* p×m feedthrough matrix */
    int n, m, p;
    double dt;      /* sampling period */
} DTLTISystem;

/** System property flags for classification */
typedef enum {
    SYS_STABLE          = 1 << 0,  /* All eigenvalues of A have negative real parts */
    SYS_CONTROLLABLE    = 1 << 1,  /* Rank(ctrb(A,B)) = n */
    SYS_OBSERVABLE      = 1 << 2,  /* Rank(obsv(A,C)) = n */
    SYS_MINIMAL         = 1 << 3,  /* Both controllable and observable */
    SYS_SYMMETRIC       = 1 << 4,  /* A = A' */
    SYS_STRICTLY_PROPER = 1 << 5,  /* D = 0 */
    SYS_SISO            = 1 << 6,  /* Single-input single-output (m=1,p=1) */
    SYS_MIMO            = 1 << 7   /* Multi-input multi-output (m>1 or p>1) */
} SystemProperty;

/** Canonical realization forms */
typedef enum {
    REALIZATION_CONTROLLER,     /* Controller canonical form */
    REALIZATION_OBSERVER,       /* Observer canonical form */
    REALIZATION_MODAL,          /* Modal (diagonal) form */
    REALIZATION_BALANCED,       /* Balanced realization (Moore 1981) */
    REALIZATION_JORDAN,         /* Jordan canonical form */
    REALIZATION_CONTROLLABILITY_STAIRCASE, /* Staircase form */
    REALIZATION_OBSERVABILITY_STAIRCASE    /* Staircase form */
} RealizationForm;

/* --- L2: Core Operations --- */

/** Create an empty LTI system with given dimensions */
LTISystem* lti_create(int n, int m, int p);

/** Create a copy of an LTI system */
LTISystem* lti_clone(const LTISystem* sys);

/** Free all memory associated with an LTI system */
void lti_free(LTISystem* sys);

/** Set matrix element with bounds checking */
void lti_set_A(LTISystem* sys, int i, int j, double val);
void lti_set_B(LTISystem* sys, int i, int j, double val);
void lti_set_C(LTISystem* sys, int i, int j, double val);
void lti_set_D(LTISystem* sys, int i, int j, double val);
double lti_get_A(const LTISystem* sys, int i, int j);
double lti_get_B(const LTISystem* sys, int i, int j);
double lti_get_C(const LTISystem* sys, int i, int j);
double lti_get_D(const LTISystem* sys, int i, int j);

/* --- L3: Mathematical Structure Operations --- */

/** Convert between continuous and discrete time via Tustin/bilinear transform */
DTLTISystem* lti_to_discrete(const LTISystem* sys, double dt);
LTISystem* lti_to_continuous(const DTLTISystem* dsys);

/** Similarity transformation: (A,B,C,D) → (T⁻¹AT, T⁻¹B, CT, D) */
LTISystem* lti_similarity_transform(const LTISystem* sys, const double* T);

/** Compute the controllability matrix C = [B AB A²B ... Aⁿ⁻¹B] */
double* lti_controllability_matrix(const LTISystem* sys, int* rows, int* cols);

/** Compute the observability matrix O = [C; CA; CA²; ...; CAⁿ⁻¹] */
double* lti_observability_matrix(const LTISystem* sys, int* rows, int* cols);

/** Compute the rank of the controllability matrix */
int lti_controllability_rank(const LTISystem* sys);

/** Compute the rank of the observability matrix */
int lti_observability_rank(const LTISystem* sys);

/** Check if system is stable (all eigenvalues in left half-plane) */
bool lti_is_stable(const LTISystem* sys);

/** Check if system is minimal (controllable + observable) */
bool lti_is_minimal(const LTISystem* sys);

/** Get system properties as a bitmask */
int lti_get_properties(const LTISystem* sys);

/** Print system matrices in human-readable format */
void lti_print(const LTISystem* sys);

/** Compute the transfer function evaluated at a complex frequency s */
bool lti_transfer_function(const LTISystem* sys, double s_real, double s_imag,
                           double* G_real, double* G_imag);

/** Compute frequency response at a given angular frequency ω */
bool lti_frequency_response(const LTISystem* sys, double omega,
                            double* mag, double* phase);

/** Compute the H-infinity norm of the system via bisection */
double lti_hinf_norm(const LTISystem* sys, double tol, int max_iter);

/** Compute the H2 norm of the system */
double lti_h2_norm(const LTISystem* sys);

/** Convert to controller canonical form (requires controllability) */
LTISystem* lti_to_controller_form(const LTISystem* sys);

/** Convert to observer canonical form (requires observability) */
LTISystem* lti_to_observer_form(const LTISystem* sys);

/** Compute the matrix exponential e^(At) at time t */
double* lti_matrix_exponential(const LTISystem* sys, double t);

/** Simulate the system response from initial state x0 with input u(t) */
double* lti_simulate(const LTISystem* sys, const double* x0,
                     const double* u, int u_len,
                     double dt, double t_final,
                     int* steps_out);

/** Compute the step response of the system */
typedef struct {
    double* t;      /* time vector */
    double* y;      /* output for each time step (y_len = steps * p) */
    int steps;      /* number of time steps */
    int p;          /* output dimension */
} StepResponse;

StepResponse* lti_step_response(const LTISystem* sys, double t_final, int steps);
void step_response_free(StepResponse* resp);

/** Compute the impulse response of the system */
typedef struct {
    double* t;
    double* y;
    int steps;
    int p;
} ImpulseResponse;

ImpulseResponse* lti_impulse_response(const LTISystem* sys, double t_final, int steps);
void impulse_response_free(ImpulseResponse* resp);

/** Compute the controllability staircase form (for minimality analysis) */
LTISystem* lti_controllability_staircase(const LTISystem* sys);

/** Compute the observability staircase form (for minimality analysis) */
LTISystem* lti_observability_staircase(const LTISystem* sys);

/** Kalman decomposition: decompose into controllable+observable parts */
typedef struct {
    LTISystem* co;   /* controllable and observable subsystem */
    LTISystem* co_;  /* controllable but unobservable */
    LTISystem* c_o;  /* uncontrollable but observable */
    LTISystem* c_o_; /* uncontrollable and unobservable */
    double* T;       /* transformation matrix */
} KalmanDecomposition;

KalmanDecomposition* lti_kalman_decomposition(const LTISystem* sys);
void kalman_decomposition_free(KalmanDecomposition* kd);

/** Minimal realization: extract the controllable+observable subsystem */
LTISystem* lti_minimal_realization(const LTISystem* sys);

/** Compute McMillan degree (order of minimal realization) */
int lti_mcmillan_degree(const LTISystem* sys);

/** Compute system poles (eigenvalues of A) using QR algorithm */
bool lti_poles(const LTISystem* sys, double* real_parts, double* imag_parts);

/** Compute transmission zeros */
int lti_transmission_zeros(const LTISystem* sys, double* z_real, double* z_imag);

/* --- Discrete-time system operations --- */

DTLTISystem* dt_lti_create(int n, int m, int p, double dt);
void dt_lti_free(DTLTISystem* dsys);
bool dt_lti_is_stable(const DTLTISystem* dsys);

#endif /* STATE_SPACE_H */
