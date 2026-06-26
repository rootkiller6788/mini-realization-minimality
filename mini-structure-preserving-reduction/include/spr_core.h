#ifndef SPR_CORE_H
#define SPR_CORE_H

#include <stdbool.h>
#include <stddef.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==============================================================
 * spr_core.h - Structure-Preserving Model Reduction Core Types
 *
 * Structure-Preserving Reduction (SPR):
 *   Given a full-order dynamical system of order n, find a
 *   reduced-order system of order r << n such that the reduced
 *   system preserves specific structural properties of the
 *   original (e.g., stability, passivity, Hamiltonian structure,
 *   Lagrangian structure, symmetry, positivity).
 *
 * General descriptor form (linear time-invariant):
 *   E*dx/dt = A*x + B*u
 *   y       = C*x + D*u
 *
 * For standard state-space: E = I (identity).
 *
 * References:
 *   Antoulas (2005) Approximation of Large-Scale Dynamical Systems
 *   Benner, Gugercin, Willcox (2015) SIAM Review, Model Reduction
 *   Besselink et al. (2014) Structure-Preserving Model Reduction
 *   van der Schaft & Jeltsema (2014) Port-Hamiltonian Systems Theory
 *   Freund (2003) Acta Numerica, Model Reduction Methods
 * ============================================================== */

/* ==============================================================
 * L1 - Core Definitions: Data Types and Structures
 * ============================================================== */

/* --- Structure Type Classification --- */
typedef enum {
    SPR_STRUCT_NONE          = 0,  /* No specific structure */
    SPR_STRUCT_SECOND_ORDER  = 1,  /* Mq'' + Dq' + Kq = Fu */
    SPR_STRUCT_HAMILTONIAN   = 2,  /* Port-Hamiltonian: x' = (J-R)Qx + Bu */
    SPR_STRUCT_SYMMETRIC     = 3,  /* A = A^T */
    SPR_STRUCT_PASSIVE       = 4,  /* Positive real / energy dissipative */
    SPR_STRUCT_SKEW_SYMM     = 5,  /* A = -A^T, lossless */
    SPR_STRUCT_RECIPROCAL    = 6,  /* Reciprocity: symmetric transfer function */
    SPR_STRUCT_POSITIVE      = 7,  /* Positive system: x0 >= 0 => x(t) >= 0 */
    SPR_STRUCT_CYCLIC        = 8   /* Cyclic / periodic structure */
} SPR_StructureType;

/* --- Input/Output Mode --- */
typedef enum {
    SPR_MODE_SISO = 0,  /* Single-Input Single-Output */
    SPR_MODE_MIMO = 1,  /* Multi-Input Multi-Output */
    SPR_MODE_SIMO = 2,  /* Single-Input Multi-Output */
    SPR_MODE_MISO = 3   /* Multi-Input Single-Output */
} SPR_IOMode;

/* --- Matrix (row-major, flat array) --- */
typedef struct {
    double *data;
    int rows;
    int cols;
} SPR_Matrix;

/* --- Vector --- */
typedef struct {
    double *data;
    int size;
} SPR_Vector;

/* --- Sparse Matrix (COO format) --- */
typedef struct {
    int    *row_idx;
    int    *col_idx;
    double *values;
    int    nnz;
    int    rows;
    int    cols;
} SPR_SparseMatrix;

/* --- Descriptor System (E x' = A x + B u) --- */
typedef struct {
    char            *name;
    SPR_StructureType struct_type;
    int              n;           /* System order */
    int              m;           /* Number of inputs */
    int              p;           /* Number of outputs */
    SPR_Matrix      *E;           /* n x n descriptor (NULL = identity) */
    SPR_Matrix      *A;           /* n x n system matrix */
    SPR_Matrix      *B;           /* n x m input matrix */
    SPR_Matrix      *C;           /* p x n output matrix */
    SPR_Matrix      *D;           /* p x m feedthrough */
    bool             is_descriptor;
    bool             is_CT;       /* Continuous-time flag */
    double           dt;          /* Sampling time (discrete) */
} SPR_System;

/* --- Reduced-Order Model --- */
typedef struct {
    char           *name;
    SPR_System     *full_order;   /* Pointer to original full-order system */
    int             r;            /* Reduced order (r < n) */
    SPR_Matrix     *V;            /* n x r right projection basis */
    SPR_Matrix     *W;            /* n x r left projection basis */
    SPR_Matrix     *Er;           /* r x r reduced E */
    SPR_Matrix     *Ar;           /* r x r reduced A */
    SPR_Matrix     *Br;           /* r x m reduced B */
    SPR_Matrix     *Cr;           /* p x r reduced C */
    SPR_Matrix     *Dr;           /* p x m reduced D */
    double          error_bound;  /* ||G - Gr||_inf error bound */
    int             preserved;    /* Bitmask of preserved structures */
} SPR_ReducedModel;

/* --- Gramian Pair --- */
typedef struct {
    SPR_Matrix *P;               /* Controllability Gramian (n x n) */
    SPR_Matrix *Q;               /* Observability Gramian (n x n) */
    double     *hankel_sv;       /* Hankel singular values (size n) */
    int         n;
} SPR_GramianPair;

/* --- Second-Order System: M q'' + D q' + K q = F u, y = Cq q + Cv q' --- */
typedef struct {
    char       *name;
    SPR_Matrix *M;               /* n2 x n2 mass matrix (positive definite) */
    SPR_Matrix *D;               /* n2 x n2 damping matrix */
    SPR_Matrix *K;               /* n2 x n2 stiffness matrix */
    SPR_Matrix *F;               /* n2 x m input matrix */
    SPR_Matrix *Cq;              /* p x n2 position output matrix */
    SPR_Matrix *Cv;              /* p x n2 velocity output matrix */
    int         n2;              /* Number of generalized coordinates */
    int         m;               /* Number of inputs */
    int         p;               /* Number of outputs */
} SPR_SO_System;

/* --- Port-Hamiltonian System: x' = (J - R) Q x + B u, y = B^T Q x --- */
typedef struct {
    char       *name;
    SPR_Matrix *J;               /* n x n skew-symmetric (energy routing) */
    SPR_Matrix *R;               /* n x n symm. pos-semidef (dissipation) */
    SPR_Matrix *Q;               /* n x n symm. pos-def (energy/Hamiltonian) */
    SPR_Matrix *B;               /* n x m input/output matrix */
    int         n;
    int         m;
} SPR_PH_System;

/* --- Structure Preservation Bitmask --- */
#define SPR_PRESERVE_STABILITY       (1 << 0)
#define SPR_PRESERVE_PASSIVITY       (1 << 1)
#define SPR_PRESERVE_SYMMETRY        (1 << 2)
#define SPR_PRESERVE_SECOND_ORDER    (1 << 3)
#define SPR_PRESERVE_HAMILTONIAN     (1 << 4)
#define SPR_PRESERVE_POSITIVE        (1 << 5)
#define SPR_PRESERVE_SYMPLECTIC      (1 << 6)
#define SPR_PRESERVE_RECIPROCAL      (1 << 7)
#define SPR_PRESERVE_LAGRANGE        (1 << 8)
#define SPR_PRESERVE_CAUSALITY       (1 << 9)
#define SPR_PRESERVE_DISSIPATIVITY   (1 << 10)
#define SPR_PRESERVE_MINIMALITY      (1 << 11)

/* ==============================================================
 * Matrix Operations API
 * ============================================================== */

SPR_Matrix* spr_matrix_create(int rows, int cols);
SPR_Matrix* spr_matrix_create_from_data(int rows, int cols, const double *data);
void        spr_matrix_free(SPR_Matrix *m);
SPR_Matrix* spr_matrix_copy(const SPR_Matrix *m);
void        spr_matrix_set(SPR_Matrix *m, int row, int col, double val);
double      spr_matrix_get(const SPR_Matrix *m, int row, int col);
void        spr_matrix_fill(SPR_Matrix *m, double val);
SPR_Matrix* spr_matrix_eye(int n);
SPR_Matrix* spr_matrix_zeros(int rows, int cols);
SPR_Matrix* spr_matrix_add(const SPR_Matrix *a, const SPR_Matrix *b);
SPR_Matrix* spr_matrix_sub(const SPR_Matrix *a, const SPR_Matrix *b);
SPR_Matrix* spr_matrix_mul(const SPR_Matrix *a, const SPR_Matrix *b);
SPR_Matrix* spr_matrix_scale(const SPR_Matrix *m, double scalar);
SPR_Matrix* spr_matrix_transpose(const SPR_Matrix *m);
SPR_Matrix* spr_matrix_inv_2x2(const SPR_Matrix *m);
SPR_Matrix* spr_matrix_inv_3x3(const SPR_Matrix *m);
double      spr_matrix_det_2x2(const SPR_Matrix *m);
double      spr_matrix_det_3x3(const SPR_Matrix *m);
double      spr_matrix_trace(const SPR_Matrix *m);
double      spr_matrix_norm_frobenius(const SPR_Matrix *m);
double      spr_matrix_norm_2(const SPR_Matrix *m);
void        spr_matrix_print(const SPR_Matrix *m, const char *name);
int         spr_matrix_rank(const SPR_Matrix *m, double tol);
void        spr_matrix_qr(SPR_Matrix *Q, SPR_Matrix *R, const SPR_Matrix *A);
void        spr_matrix_svd(SPR_Matrix *U, double *S, SPR_Matrix *Vt, const SPR_Matrix *A);
int         spr_matrix_cholesky(SPR_Matrix *L, const SPR_Matrix *A);
SPR_Matrix* spr_matrix_sylvester(const SPR_Matrix *A, const SPR_Matrix *B, const SPR_Matrix *C);
SPR_Matrix* spr_matrix_lyapunov(const SPR_Matrix *A, const SPR_Matrix *Q);
void        spr_matrix_eigen_2x2(double *real_ev, double *imag_ev, const SPR_Matrix *A);
void        spr_matrix_eigen_3x3(double *real_ev, double *imag_ev, const SPR_Matrix *A);
bool        spr_matrix_is_symmetric(const SPR_Matrix *m, double tol);
bool        spr_matrix_is_skew_symmetric(const SPR_Matrix *m, double tol);
bool        spr_matrix_is_positive_definite(const SPR_Matrix *m, double tol);
bool        spr_matrix_is_positive_semidef(const SPR_Matrix *m, double tol);
bool        spr_matrix_is_orthogonal(const SPR_Matrix *m, double tol);
double      spr_matrix_max_eigenvalue(const SPR_Matrix *A);
double      spr_matrix_min_eigenvalue(const SPR_Matrix *A);

/* --- Vector Operations --- */
SPR_Vector* spr_vector_create(int size);
void        spr_vector_free(SPR_Vector *v);
void        spr_vector_set(SPR_Vector *v, int idx, double val);
double      spr_vector_get(const SPR_Vector *v, int idx);
double      spr_vector_norm(const SPR_Vector *v);
double      spr_vector_dot(const SPR_Vector *a, const SPR_Vector *b);
SPR_Vector* spr_vector_add(const SPR_Vector *a, const SPR_Vector *b);
void        spr_vector_print(const SPR_Vector *v, const char *name);
SPR_Matrix* spr_matrix_vec_mul(const SPR_Matrix *A, const SPR_Vector *x);

/* ==============================================================
 * System API
 * ============================================================== */

SPR_System* spr_system_create(const char *name, SPR_StructureType type,
                               int n, int m, int p);
void        spr_system_free(SPR_System *sys);
SPR_System* spr_system_copy(const SPR_System *sys);
void        spr_system_print(const SPR_System *sys);
int         spr_system_order(const SPR_System *sys);
bool        spr_system_is_stable(const SPR_System *sys);
bool        spr_system_is_passive(const SPR_System *sys);
double      spr_system_h2_norm(const SPR_System *sys);
double      spr_system_hinf_norm(const SPR_System *sys);
double      spr_system_dc_gain(const SPR_System *sys, int out_ch, int in_ch);

SPR_System* spr_system_mass_spring_damper(const char *name, int dof,
                                           const double *m, const double *d,
                                           const double *k);
SPR_System* spr_system_port_hamiltonian(const char *name, int n, int m);
SPR_System* spr_system_rlc_circuit(const char *name, int nodes,
                                    const double *R, const double *L,
                                    const double *C);

SPR_StructureType spr_system_detect_structure(const SPR_System *sys);
bool  spr_system_is_second_order(const SPR_System *sys);
bool  spr_system_is_hamiltonian(const SPR_System *sys);
bool  spr_system_is_symmetric(const SPR_System *sys);
bool  spr_system_is_reciprocal(const SPR_System *sys);

/* ==============================================================
 * Reduced Model API
 * ============================================================== */

SPR_ReducedModel* spr_reduced_create(const char *name, SPR_System *full,
                                      int r);
void              spr_reduced_free(SPR_ReducedModel *rom);
void              spr_reduced_print(const SPR_ReducedModel *rom);
int               spr_reduced_order(const SPR_ReducedModel *rom);
bool              spr_reduced_check_structure(const SPR_ReducedModel *rom,
                                               int expected_preserved);
double            spr_reduced_compute_error(const SPR_ReducedModel *rom);

/* ==============================================================
 * Gramian API
 * ============================================================== */

SPR_GramianPair* spr_gramian_create(int n);
void             spr_gramian_free(SPR_GramianPair *gp);
int              spr_gramian_compute(SPR_GramianPair *gp, const SPR_System *sys);
void             spr_gramian_sort_hsv(SPR_GramianPair *gp);
void             spr_gramian_print_hsv(const SPR_GramianPair *gp);

#endif /* SPR_CORE_H */
