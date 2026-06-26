/**
 * hankel_matrix.h — Hankel matrix data structures and core operations
 *
 * A Hankel matrix H has constant anti-diagonals: H_{i,j} = h_{i+j}.
 * In control theory, the Hankel matrix of Markov parameters
 * H_{i,j} = C A^{i+j-2} B encodes the input-output mapping.
 *
 * References:
 *   - Glover, K. (1984). "All optimal Hankel-norm approximations of linear
 *     multivariable systems and their L∞-error bounds." Int. J. Control.
 *   - Adamjan, Arov, Krein (1971). "Infinite Hankel matrices..."
 *   - Zhou, Doyle, Glover (1996). Robust and Optimal Control, Prentice Hall.
 *   - Antoulas, A.C. (2005). Approximation of Large-Scale Dynamical Systems.
 *
 * Knowledge Level: L1 (Definitions), L2 (Core Concepts), L3 (Math Structures)
 */

#ifndef HANKEL_MATRIX_H
#define HANKEL_MATRIX_H

#include <stddef.h>
#include <stdint.h>
#include <complex.h>

/* ──── Core Data Structures ──────────────────────────────────────────── */

/**
 * hankel_dense_t — Dense storage of a Hankel matrix.
 *
 * Since Hankel matrices are determined by their first row and last column,
 * we store the generating vector of length (2n-1).
 * H_{i,j} = gen[i + j]  for 0 <= i < rows, 0 <= j < cols.
 */
typedef struct {
    size_t rows;
    size_t cols;
    double *gen;       /* generating vector: gen[k] = h_k for k = 0..rows+cols-2 */
} hankel_dense_t;

/**
 * hankel_block_t — Block-Hankel matrix for MIMO systems.
 *
 * Each block is p×m, where p=#outputs, m=#inputs.
 * The (i,j) block is the Markov parameter C A^{i+j-2} B.
 * Block structure: data is stored as N blocks, each of size p*m,
 * where N = block_rows + block_cols - 1.
 */
typedef struct {
    size_t block_rows;  /* number of block rows (Hankel depth) */
    size_t block_cols;  /* number of block columns */
    size_t p;           /* output dimension */
    size_t m;           /* input dimension */
    double *data;       /* flattened blocks: data[k*p*m] is k-th Markov param */
} hankel_block_t;

/**
 * hankel_toeplitz_embedding_t — Toeplitz embedding for fast multiplication.
 *
 * A Hankel matrix H of size n×n can be embedded in a (2n-1)×(2n-1) circulant
 * matrix for O(n log n) matrix-vector products via FFT.
 * The circulant is defined by its first column c:
 *   H*x = first n entries of IFFT( FFT(c) .* FFT([x; zeros(n-1,1)]) )
 */
typedef struct {
    size_t n;
    size_t embed_n;     /* embedded size = 2*n - 1 */
    double *circulant_c; /* first column of circulant embedding */
} hankel_toeplitz_embed_t;

/**
 * hankel_schur_t — Schur-form of a Hankel matrix.
 *
 * The real Schur decomposition H = Q T Q^T with T quasi-upper-triangular.
 * Used in optimal Hankel norm approximation (Glover 1984) to separate
 * stable and anti-stable parts.
 */
typedef struct {
    size_t n;
    double *Q;     /* orthogonal matrix, n×n column-major */
    double *T;     /* quasi-upper-triangular (real Schur form), n×n column-major */
} hankel_schur_t;

/**
 * hankel_svd_t — Singular value decomposition of a Hankel matrix.
 *
 * H = U * Sigma * V^T
 * Hankel singular values are the diagonal entries of Sigma.
 * These are fundamental: they measure the "energy" of each state.
 */
typedef struct {
    size_t m;          /* rows of H */
    size_t n;          /* cols of H */
    size_t r;          /* numerical rank */
    double *U;         /* left singular vectors, m×r column-major */
    double *S;         /* singular values, length r, sorted descending */
    double *Vt;        /* right singular vectors transposed, r×n row-major */
} hankel_svd_t;

/* ──── Lifecycle Functions ───────────────────────────────────────────── */

hankel_dense_t *hankel_dense_alloc(size_t rows, size_t cols);
void hankel_dense_free(hankel_dense_t *H);
hankel_dense_t *hankel_dense_copy(const hankel_dense_t *H);

hankel_block_t *hankel_block_alloc(size_t block_rows, size_t block_cols,
                                     size_t p, size_t m);
void hankel_block_free(hankel_block_t *Hb);

hankel_schur_t *hankel_schur_alloc(size_t n);
void hankel_schur_free(hankel_schur_t *S);

hankel_svd_t *hankel_svd_alloc(size_t m, size_t n, size_t r);
void hankel_svd_free(hankel_svd_t *svd);

/* ──── Construction Functions ────────────────────────────────────────── */

hankel_dense_t *hankel_from_markov(const double *markov, size_t n_par,
                                    size_t rows, size_t cols);

hankel_block_t *hankel_from_state_space(const double *A, const double *B,
                                         const double *C,
                                         size_t n, size_t m, size_t p,
                                         size_t depth);

hankel_dense_t *hankel_to_dense(const hankel_block_t *Hb);

/**
 * hankel_from_sequence — Build Hankel from a sequence (palindromic generator).
 *
 * Given values a_0, a_1, ..., a_{N-1}, construct a square n×n Hankel
 * matrix where gen[k] = a_k.  Requires N >= 2n-1.
 */
hankel_dense_t *hankel_from_sequence(const double *seq, size_t seq_len, size_t n);

/* ──── Matrix Operations ─────────────────────────────────────────────── */

void hankel_matvec(const hankel_dense_t *H, const double *x, double *y);
double hankel_get(const hankel_dense_t *H, size_t i, size_t j);
void hankel_set(hankel_dense_t *H, size_t i, size_t j, double val);
double hankel_frobenius(const hankel_dense_t *H);

/**
 * hankel_trace — Trace of a square Hankel matrix.
 *
 * tr(H) = Σ_{i=0}^{n-1} gen[2i]  (since diagonal entries use even indices)
 */
double hankel_trace(const hankel_dense_t *H);

size_t hankel_rank(const hankel_dense_t *H, double tol);

int hankel_schur_decompose(const hankel_dense_t *H, hankel_schur_t *out);

/**
 * hankel_svd — Compute thin SVD of a Hankel matrix.
 *
 * For a Hankel matrix H, computes H = U Σ V^T.
 * Uses Golub-Kahan bidiagonalization + implicit QR.
 *
 * @param H    Dense (not necessarily square) Hankel matrix.
 * @param svd  Allocated SVD structure (r pre-specified as min(m,n)).
 * @return     0 on success.
 */
int hankel_svd(const hankel_dense_t *H, hankel_svd_t *svd);

int hankel_eigenvalues(const hankel_dense_t *H, double *eig_r, double *eig_i);

/* ──── Block Hankel Operations ──────────────────────────────────────── */

const double *hankel_block_get_markov(const hankel_block_t *Hb, size_t k);
void hankel_block_to_2d(const hankel_block_t *Hb, double *dense);
void hankel_shift(hankel_dense_t *H);

/**
 * hankel_shiftsvd — Compute SVD of shifted Hankel matrix H_shift.
 *
 * H_shift has generator gen_shift[k] = gen[k+1].
 * This is used in Ho-Kalman realization: H_shift = O A C.
 *
 * @param H    Original Hankel matrix.
 * @param svd  SVD of the shifted Hankel (U Σ V^T of H_shift).
 * @return     0 on success.
 */
int hankel_shiftsvd(const hankel_dense_t *H, hankel_svd_t *svd);

/**
 * hankel_compare_norm — Compute ||H1 - H2||_2 (spectral norm estimate).
 *
 * Uses power iteration for the largest singular value of the difference.
 *
 * @param H1     First Hankel matrix.
 * @param H2     Second Hankel matrix.
 * @param n_iter Number of power iterations (default: 50).
 * @param tol    Convergence tolerance.
 * @return       Estimated spectral norm of H1 - H2.
 */
double hankel_compare_norm(const hankel_dense_t *H1, const hankel_dense_t *H2,
                           int n_iter, double tol);

#endif /* HANKEL_MATRIX_H */
