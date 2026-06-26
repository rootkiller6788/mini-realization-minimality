#include "krylov_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

/*
 * L1: Memory Management
 */

ksp_matrix_t ksp_matrix_alloc(size_t m, size_t n)
{
    ksp_matrix_t M;
    M.m = m; M.n = n; M.owns_data = 1;
    if (m > 0 && n > 0) {
        M.data = (double *)calloc(m * n, sizeof(double));
        if (!M.data) { M.m = 0; M.n = 0; }
    } else {
        M.data = NULL;
    }
    return M;
}

void ksp_matrix_free(ksp_matrix_t *M)
{
    if (M && M->data && M->owns_data) {
        free(M->data);
        M->data = NULL;
    }
    if (M) { M->m = 0; M->n = 0; }
}

ksp_matrix_t ksp_matrix_copy(const ksp_matrix_t *src)
{
    ksp_matrix_t dst = ksp_matrix_alloc(src->m, src->n);
    if (dst.data && src->data)
        memcpy(dst.data, src->data, src->m * src->n * sizeof(double));
    return dst;
}

ksp_vector_t ksp_vector_alloc(size_t n)
{
    ksp_vector_t v;
    v.n = n; v.owns_data = 1;
    if (n > 0) {
        v.data = (double *)calloc(n, sizeof(double));
        if (!v.data) v.n = 0;
    } else {
        v.data = NULL;
    }
    return v;
}

void ksp_vector_free(ksp_vector_t *v)
{
    if (v && v->data && v->owns_data) {
        free(v->data);
        v->data = NULL;
    }
    if (v) v->n = 0;
}

void ksp_vector_copy_to(const ksp_vector_t *src, ksp_vector_t *dst)
{
    if (src && dst && src->data && dst->data && src->n == dst->n)
        memcpy(dst->data, src->data, src->n * sizeof(double));
}

void ksp_matrix_set_zero(ksp_matrix_t *M)
{
    if (M && M->data)
        memset(M->data, 0, M->m * M->n * sizeof(double));
}

void ksp_vector_set_zero(ksp_vector_t *v)
{
    if (v && v->data)
        memset(v->data, 0, v->n * sizeof(double));
}

void ksp_vector_set(ksp_vector_t *v, const double *data)
{
    if (v && v->data && data)
        memcpy(v->data, data, v->n * sizeof(double));
}

double ksp_vector_dot(const ksp_vector_t *a, const ksp_vector_t *b)
{
    if (!a || !b || !a->data || !b->data || a->n != b->n) return 0.0;
    double s = 0.0;
    for (size_t i = 0; i < a->n; i++)
        s += a->data[i] * b->data[i];
    return s;
}

double ksp_vector_norm2(const ksp_vector_t *v)
{
    if (!v || !v->data) return 0.0;
    double s = 0.0;
    for (size_t i = 0; i < v->n; i++)
        s += v->data[i] * v->data[i];
    return sqrt(s);
}

void ksp_vector_scale(ksp_vector_t *v, double alpha)
{
    if (!v || !v->data) return;
    for (size_t i = 0; i < v->n; i++)
        v->data[i] *= alpha;
}

void ksp_vector_axpy(double alpha, const ksp_vector_t *x, ksp_vector_t *y)
{
    if (!x || !y || !x->data || !y->data || x->n != y->n) return;
    for (size_t i = 0; i < y->n; i++)
        y->data[i] += alpha * x->data[i];
}

void ksp_matvec(const ksp_matrix_t *A, const ksp_vector_t *x, ksp_vector_t *y)
{
    if (!A || !x || !y || !A->data || !x->data || !y->data) return;
    if (A->n != x->n || A->m != y->n) return;
    ksp_vector_set_zero(y);
    for (size_t j = 0; j < A->n; j++) {
        double xj = x->data[j];
        for (size_t i = 0; i < A->m; i++)
            y->data[i] += A->data[i + j * A->m] * xj;
    }
}

void ksp_matmul(const ksp_matrix_t *A, const ksp_matrix_t *B, ksp_matrix_t *C)
{
    if (!A || !B || !C || !A->data || !B->data || !C->data) return;
    if (A->n != B->m || A->m != C->m || B->n != C->n) return;
    ksp_matrix_set_zero(C);
    size_t m = A->m, kk = A->n, n = B->n;
    for (size_t j = 0; j < n; j++) {
        for (size_t l = 0; l < kk; l++) {
            double blj = B->data[l + j * B->m];
            for (size_t i = 0; i < m; i++)
                C->data[i + j * C->m] += A->data[i + l * A->m] * blj;
        }
    }
}

void ksp_matmul_at_b(const ksp_matrix_t *A, const ksp_matrix_t *B, ksp_matrix_t *C)
{
    if (!A || !B || !C || !A->data || !B->data || !C->data) return;
    if (A->m != B->m || A->n != C->m || B->n != C->n) return;
    ksp_matrix_set_zero(C);
    size_t mi = A->m, m = A->n, n = B->n;
    for (size_t j = 0; j < n; j++) {
        for (size_t i = 0; i < mi; i++) {
            double bij = B->data[i + j * B->m];
            for (size_t l = 0; l < m; l++)
                C->data[l + j * C->m] += A->data[i + l * A->m] * bij;
        }
    }
}

void ksp_gram_schmidt(ksp_vector_t *w, const ksp_matrix_t *V, size_t k,
                      ksp_vector_t *h)
{
    if (!w || !V || !h || !w->data || !V->data || !h->data) return;
    for (size_t j = 0; j < k; j++) {
        double dot = 0.0;
        for (size_t i = 0; i < w->n; i++)
            dot += V->data[i + j * V->m] * w->data[i];
        h->data[j] = dot;
        for (size_t i = 0; i < w->n; i++)
            w->data[i] -= dot * V->data[i + j * V->m];
    }
}

void ksp_gram_schmidt_iter(ksp_vector_t *w, const ksp_matrix_t *V,
                           size_t k, ksp_vector_t *h)
{
    if (!w || !V || !h || !w->data || !V->data || !h->data) return;
    for (size_t j = 0; j < k; j++) {
        double dot = 0.0;
        for (size_t i = 0; i < w->n; i++)
            dot += V->data[i + j * V->m] * w->data[i];
        h->data[j] = dot;
        for (size_t i = 0; i < w->n; i++)
            w->data[i] -= dot * V->data[i + j * V->m];
    }
}

size_t ksp_dimension(size_t k, size_t grade)
{
    return (k < grade) ? k : grade;
}

int ksp_is_invariant(const ksp_matrix_t *A, const ksp_krylov_basis_t *K)
{
    if (!A || !K || !A->data || !K->V.data || K->k == 0) return 0;
    size_t n = A->m, k = K->k;
    ksp_vector_t w = ksp_vector_alloc(n);
    ksp_vector_t vk;
    vk.data = K->V.data + (k - 1) * K->V.m;
    vk.n = n; vk.owns_data = 0;
    ksp_matvec(A, &vk, &w);
    ksp_vector_t h = ksp_vector_alloc(k);
    ksp_gram_schmidt_iter(&w, &K->V, k, &h);
    double rn = ksp_vector_norm2(&w);
    int inv = (rn < 1e-10);
    ksp_vector_free(&w);
    ksp_vector_free(&h);
    return inv;
}

double ksp_orthogonality_error(const ksp_matrix_t *V)
{
    if (!V || !V->data) return 1.0;
    size_t n = V->m, k = V->n;
    double max_off = 0.0, max_de = 0.0;
    for (size_t j = 0; j < k; j++) {
        for (size_t i = j + 1; i < k; i++) {
            double dot = 0.0;
            for (size_t r = 0; r < n; r++)
                dot += V->data[r + j * n] * V->data[r + i * n];
            if (fabs(dot) > max_off) max_off = fabs(dot);
        }
        double ns = 0.0;
        for (size_t r = 0; r < n; r++) {
            double vv = V->data[r + j * n];
            ns += vv * vv;
        }
        double e = fabs(ns - 1.0);
        if (e > max_de) max_de = e;
    }
    return (max_off > max_de) ? max_off : max_de;
}

size_t ksp_grade(const ksp_matrix_t *A, const ksp_vector_t *b, double tol)
{
    if (!A || !b || !A->data || !b->data) return 0;
    if (A->m != A->n || A->n != b->n) return 0;
    size_t n = A->m;
    ksp_vector_t vp = ksp_vector_alloc(n);
    ksp_vector_t vc = ksp_vector_alloc(n);
    ksp_vector_copy_to(b, &vp);
    double bnorm = ksp_vector_norm2(&vp);
    if (bnorm < tol) {
        ksp_vector_free(&vp); ksp_vector_free(&vc);
        return 0;
    }
    for (size_t d = 1; d <= n; d++) {
        ksp_matvec(A, &vp, &vc);
        double cnorm = ksp_vector_norm2(&vc);
        if (cnorm < tol) {
            ksp_vector_free(&vp); ksp_vector_free(&vc);
            return d;
        }
        double dot = ksp_vector_dot(&vp, &vc);
        double ca = dot / (bnorm * cnorm);
        if (fabs(ca) > (1.0 - tol)) {
            ksp_vector_t res = ksp_vector_alloc(n);
            ksp_vector_copy_to(&vc, &res);
            double alpha = dot / (bnorm * bnorm);
            for (size_t i = 0; i < n; i++)
                res.data[i] -= alpha * vp.data[i];
            double rn = ksp_vector_norm2(&res);
            ksp_vector_free(&res);
            if (rn < tol * cnorm) {
                ksp_vector_free(&vp); ksp_vector_free(&vc);
                return d;
            }
        }
        ksp_vector_copy_to(&vc, &vp);
        bnorm = cnorm;
    }
    ksp_vector_free(&vp); ksp_vector_free(&vc);
    return n;
}

void ksp_rayleigh_quotient(const ksp_matrix_t *A, const ksp_matrix_t *V,
                           ksp_matrix_t *T)
{
    if (!A || !V || !T || !A->data || !V->data || !T->data) return;
    size_t n = A->m, k = V->n;
    ksp_matrix_t AV = ksp_matrix_alloc(n, k);
    ksp_matmul(A, V, &AV);
    ksp_matmul_at_b(V, &AV, T);
    ksp_matrix_free(&AV);
}

double ksp_transfer_function_eval(const ksp_realization_t *sys,
                                  double s_real, double s_imag)
{
    (void)s_imag;
    if (!sys || !sys->A.data || sys->n == 0 || sys->m == 0 || sys->p == 0)
        return 0.0;
    size_t n = sys->n;
    double tmag = 0.0;
    for (size_t col = 0; col < sys->m; col++) {
        ksp_matrix_t M = ksp_matrix_alloc(n, n);
        for (size_t j = 0; j < n; j++) {
            for (size_t i = 0; i < n; i++)
                M.data[i + j * n] = -sys->A.data[i + j * n];
            M.data[j + j * n] += s_real;
        }
        ksp_vector_t rhs = ksp_vector_alloc(n);
        for (size_t i = 0; i < n; i++)
            rhs.data[i] = sys->B.data[i + col * n];
        for (size_t k = 0; k < n; k++) {
            size_t pv = k;
            double mv = fabs(M.data[k + k * n]);
            for (size_t i = k + 1; i < n; i++) {
                double v = fabs(M.data[i + k * n]);
                if (v > mv) { mv = v; pv = i; }
            }
            if (mv < 1e-15) {
                ksp_matrix_free(&M); ksp_vector_free(&rhs);
                return 0.0;
            }
            if (pv != k) {
                for (size_t j = 0; j < n; j++) {
                    double t = M.data[k + j * n];
                    M.data[k + j * n] = M.data[pv + j * n];
                    M.data[pv + j * n] = t;
                }
                double t = rhs.data[k];
                rhs.data[k] = rhs.data[pv];
                rhs.data[pv] = t;
            }
            for (size_t i = k + 1; i < n; i++) {
                double f = M.data[i + k * n] / M.data[k + k * n];
                rhs.data[i] -= f * rhs.data[k];
                for (size_t j = k; j < n; j++)
                    M.data[i + j * n] -= f * M.data[k + j * n];
            }
        }
        for (size_t k = n; k > 0; k--) {
            size_t i = k - 1;
            double s = rhs.data[i];
            for (size_t j = i + 1; j < n; j++)
                s -= M.data[i + j * n] * rhs.data[j];
            rhs.data[i] = s / M.data[i + i * n];
        }
        double y = 0.0;
        for (size_t i = 0; i < n; i++)
            y += sys->C.data[col + i * sys->p] * rhs.data[i];
        tmag += y * y;
        ksp_matrix_free(&M);
        ksp_vector_free(&rhs);
    }
    return sqrt(tmag);
}
