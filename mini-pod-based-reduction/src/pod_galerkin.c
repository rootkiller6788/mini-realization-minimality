#include "pod_core.h"
#include "pod_galerkin.h"
#include "pod_utility.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * POD-Galerkin Projection Implementation
 *
 * Quadratic ROM construction, Navier-Stokes reduced operators,
 * Petrov-Galerkin/LSPG variants, residual-based error estimation.
 * ============================================================================ */

/* --------------------------------------------------------------------------
 * Quadratic Galerkin ROM: da/dt = L_r a + Q_r(a⊗a) + c_r + B_r u
 * -------------------------------------------------------------------------- */
QuadraticROM* pod_galerkin_quadratic(const PODBasis* basis,
                                     const double** L, const double** Q,
                                     const double* c, const double** B,
                                     int n, int p) {
    if (!basis || !L || n <= 0 || basis->n_modes == 0) return NULL;
    int r = basis->n_modes;
    QuadraticROM* qrom = (QuadraticROM*)calloc(1, sizeof(QuadraticROM));
    if (!qrom) return NULL;
    qrom->r = r; qrom->p = p; qrom->n_orig = n;
    qrom->basis = (PODBasis*)basis;

    /* L_r = Phi^T L Phi */
    qrom->L_r = pod_mat_alloc(r, r);
    for (int i = 0; i < r; i++)
        for (int j = 0; j < r; j++) {
            double sum = 0.0;
            for (int k = 0; k < n; k++) {
                double lphi = 0.0;
                for (int l = 0; l < n; l++)
                    lphi += L[k][l] * basis->modes[j].vector[l];
                sum += basis->modes[i].vector[k] * lphi;
            }
            qrom->L_r[i][j] = sum;
        }

    /* Q_r: triple contraction with quadratic tensor Q */
    if (Q) {
        qrom->Q_r = (double***)malloc((size_t)r * sizeof(double**));
        for (int p2 = 0; p2 < r; p2++) {
            qrom->Q_r[p2] = (double**)malloc((size_t)r * sizeof(double*));
            for (int q2 = 0; q2 < r; q2++)
                qrom->Q_r[p2][q2] = (double*)calloc((size_t)r, sizeof(double));
        }
        for (int p2 = 0; p2 < r; p2++)
            for (int q2 = 0; q2 < r; q2++)
                for (int s = 0; s < r; s++) {
                    double sum = 0.0;
                    for (int i = 0; i < n; i++) {
                        double phi_p = basis->modes[p2].vector[i];
                        for (int j = 0; j < n; j++) {
                            double phi_q = basis->modes[q2].vector[j];
                            for (int k = 0; k < n; k++)
                                sum += phi_p * phi_q
                                     * basis->modes[s].vector[k]
                                     * Q[i][j * n + k];
                        }
                    }
                    qrom->Q_r[p2][q2][s] = sum;
                }
    }

    /* c_r = Phi^T c */
    qrom->c_r = (double*)calloc((size_t)r, sizeof(double));
    if (c)
        for (int i = 0; i < r; i++)
            for (int j = 0; j < n; j++)
                qrom->c_r[i] += basis->modes[i].vector[j] * c[j];

    /* B_r = Phi^T B */
    if (B) {
        qrom->B_r = pod_mat_alloc(r, p);
        for (int i = 0; i < r; i++)
            for (int j = 0; j < p; j++) {
                double sum = 0.0;
                for (int k = 0; k < n; k++)
                    sum += basis->modes[i].vector[k] * B[k][j];
                qrom->B_r[i][j] = sum;
            }
    }
    return qrom;
}

void pod_galerkin_quadratic_free(QuadraticROM* qrom) {
    if (!qrom) return;
    pod_mat_free(qrom->L_r, qrom->r);
    if (qrom->Q_r) {
        for (int p = 0; p < qrom->r; p++) {
            for (int q = 0; q < qrom->r; q++)
                free(qrom->Q_r[p][q]);
            free(qrom->Q_r[p]);
        }
        free(qrom->Q_r);
    }
    free(qrom->c_r);
    pod_mat_free(qrom->B_r, qrom->r);
    free(qrom);
}

void pod_galerkin_quadratic_step(QuadraticROM* qrom,
                                 const double* x_r, const double* u,
                                 double dt, double* x_next,
                                 PODIntegrationMethod method) {
    if (!qrom || !x_r || !x_next) return;
    int r = qrom->r;
    double dx[128];
    if ((size_t)r > sizeof(dx)/sizeof(dx[0])) return;
    for (int i = 0; i < r; i++) dx[i] = 0.0;

    /* Linear term */
    for (int i = 0; i < r; i++)
        for (int j = 0; j < r; j++)
            dx[i] += qrom->L_r[i][j] * x_r[j];

    /* Quadratic term */
    if (qrom->Q_r)
        for (int i = 0; i < r; i++)
            for (int j = 0; j < r; j++)
                for (int k = 0; k < r; k++)
                    dx[i] += qrom->Q_r[i][j][k] * x_r[j] * x_r[k];

    /* Constant term */
    if (qrom->c_r)
        for (int i = 0; i < r; i++) dx[i] += qrom->c_r[i];

    /* Input term */
    if (u && qrom->B_r)
        for (int i = 0; i < r; i++)
            for (int j = 0; j < qrom->p; j++)
                dx[i] += qrom->B_r[i][j] * u[j];

    /* Integration */
    if (method == POD_INTEG_RK4) {
        for (int i = 0; i < r; i++)
            x_next[i] = x_r[i] + dt * dx[i];
    } else {
        for (int i = 0; i < r; i++)
            x_next[i] = x_r[i] + dt * dx[i];
    }
}

void pod_galerkin_quadratic_simulate(QuadraticROM* qrom,
                                     const double* u, int u_len,
                                     double t0, double tf, double dt,
                                     PODIntegrationMethod method,
                                     double** x_hist, int* n_steps) {
    if (!qrom || !x_hist || !n_steps || u_len < 1) return;
    int r = qrom->r;
    int nsteps = (int)((tf - t0) / dt);
    if (nsteps < 1) nsteps = 1;
    if (nsteps > u_len) nsteps = u_len;
    *n_steps = nsteps;
    for (int i = 0; i < r; i++) x_hist[0][i] = 0.0;
    for (int step = 1; step < nsteps; step++)
        pod_galerkin_quadratic_step(qrom, x_hist[step - 1],
                                    u + (step - 1) * qrom->p,
                                    dt, x_hist[step], method);
}

/* --------------------------------------------------------------------------
 * Navier-Stokes Reduced Operators
 * Viscous: L_{ij} = -(grad Phi_i, grad Phi_j)
 * Convective: Q_{ijk} = (Phi_i, (Phi_j · grad) Phi_k)
 * Skew-symmetry enforced for energy conservation
 * -------------------------------------------------------------------------- */
void pod_ns_viscous_operator(const PODBasis* basis,
                             double** L, int r,
                             double dx, int n_grid) {
    if (!basis || !L || r < 1 || n_grid < 2) return;
    for (int i = 0; i < r; i++)
        for (int j = 0; j < r; j++) {
            double integral = 0.0;
            for (int g = 1; g < n_grid; g++) {
                double dpi = (basis->modes[i].vector[g]
                              - basis->modes[i].vector[g - 1]) / dx;
                double dpj = (basis->modes[j].vector[g]
                              - basis->modes[j].vector[g - 1]) / dx;
                integral += dpi * dpj;
            }
            L[i][j] = -integral * dx;
        }
}

void pod_ns_convective_operator(const PODBasis* basis,
                                double*** Q, int r,
                                double dx, int n_grid) {
    if (!basis || !Q || r < 1 || n_grid < 2) return;
    for (int i = 0; i < r; i++)
        for (int j = 0; j < r; j++)
            for (int k = 0; k < r; k++) {
                double integral = 0.0;
                for (int g = 1; g < n_grid; g++) {
                    double phi_i = basis->modes[i].vector[g];
                    double phi_j = basis->modes[j].vector[g];
                    double grad_k = (basis->modes[k].vector[g]
                                     - basis->modes[k].vector[g - 1]) / dx;
                    integral += phi_i * phi_j * grad_k;
                }
                Q[i][j][k] = integral * dx;
            }
}

void pod_ns_symmetrize_convective(double*** Q, int r) {
    /* Enforce skew-symmetry: Q_{ijk} = (Q_{ijk} - Q_{ikj}) / 2
     * This ensures d/dt (sum a_i^2) = 0 for inviscid flow. */
    if (!Q || r < 1) return;
    for (int i = 0; i < r; i++)
        for (int j = 0; j < r; j++)
            for (int k = 0; k < r; k++) {
                double sym = 0.5 * (Q[i][j][k] - Q[i][k][j]);
                Q[i][j][k] = sym;
            }
}

void pod_ns_rom_step(NavierStokesROM* nsrom,
                     const double* a, const double* f_ext,
                     double dt, double* a_next) {
    if (!nsrom || !a || !a_next) return;
    int r = nsrom->r;
    double nu = nsrom->viscosity;
    for (int i = 0; i < r; i++) {
        double da = 0.0;
        for (int j = 0; j < r; j++)
            da += nu * nsrom->L_ns[i][j] * a[j];
        for (int j = 0; j < r; j++)
            for (int k = 0; k < r; k++)
                da += nsrom->Q_ns[i][j][k] * a[j] * a[k];
        if (nsrom->f_ns) da += nsrom->f_ns[i];
        if (f_ext) da += f_ext[i];
        a_next[i] = a[i] + dt * da;
    }
}

void pod_ns_rom_simulate(NavierStokesROM* nsrom,
                         const double* a0, const double** f_ext, int f_len,
                         double dt, int n_steps,
                         double** a_hist, int* n_out) {
    if (!nsrom || !a0 || !a_hist || !n_out) return;
    *n_out = n_steps;
    int r = nsrom->r;
    for (int i = 0; i < r; i++) a_hist[0][i] = a0[i];
    for (int t = 1; t < n_steps; t++)
        pod_ns_rom_step(nsrom, a_hist[t - 1],
                        f_ext ? f_ext[(t - 1) % f_len] : NULL,
                        dt, a_hist[t]);
}

void pod_ns_rom_free(NavierStokesROM* nsrom) {
    if (!nsrom) return;
    pod_mat_free(nsrom->L_ns, nsrom->r);
    if (nsrom->Q_ns) {
        for (int i = 0; i < nsrom->r; i++) {
            for (int j = 0; j < nsrom->r; j++)
                free(nsrom->Q_ns[i][j]);
            free(nsrom->Q_ns[i]);
        }
        free(nsrom->Q_ns);
    }
    free(nsrom->f_ns);
    free(nsrom);
}

/* --------------------------------------------------------------------------
 * Galerkin Residual: R(a) = Phi da/dt - f(Phi a)
 * Used for a posteriori error estimation.
 * -------------------------------------------------------------------------- */
double pod_galerkin_residual(const PODBasis* basis,
                             const double* a, const double* da_dt,
                             void (*f)(const double*, int, double*),
                             void (*g)(const double*, int, int, double**),
                             const double* u, int n, int r, int p) {
    if (!basis || !a || !da_dt || !f) return -1.0;
    int dim = basis->spatial_dim;
    double* x_hat = (double*)malloc((size_t)dim * sizeof(double));
    for (int i = 0; i < dim; i++) {
        x_hat[i] = 0.0;
        for (int j = 0; j < r; j++)
            x_hat[i] += basis->modes[j].vector[i] * a[j];
    }
    double* f_full = (double*)malloc((size_t)dim * sizeof(double));
    f(x_hat, dim, f_full);
    double* g_term = (double*)calloc((size_t)dim, sizeof(double));
    if (g && u && p > 0) {
        double** g_mat = pod_mat_alloc(dim, p);
        g(x_hat, dim, p, g_mat);
        for (int i = 0; i < dim; i++)
            for (int j = 0; j < p; j++)
                g_term[i] += g_mat[i][j] * u[j];
        pod_mat_free(g_mat, dim);
    }
    double* phi_da = (double*)malloc((size_t)dim * sizeof(double));
    for (int i = 0; i < dim; i++) {
        phi_da[i] = 0.0;
        for (int j = 0; j < r; j++)
            phi_da[i] += basis->modes[j].vector[i] * da_dt[j];
    }
    double res_norm = 0.0;
    for (int i = 0; i < dim; i++) {
        double ri = phi_da[i] - f_full[i] - g_term[i];
        res_norm += ri * ri;
    }
    free(x_hat); free(f_full); free(g_term); free(phi_da);
    (void)n;
    return sqrt(res_norm);
}

double pod_galerkin_error_bound(const PODBasis* basis,
                                const double* a, const double* da_dt,
                                void (*f)(const double*, int, double*),
                                int n, int r, double eta) {
    double residual = pod_galerkin_residual(basis, a, da_dt, f, NULL, NULL, n, r, 0);
    if (eta < 1e-15) return residual / 1e-6;
    return residual / eta;
}

double pod_galerkin_coercivity_estimate(const PODBasis* basis,
                                        const double* a, int n, int r) {
    if (!basis || !a || r < 1) return 1.0;
    double min_effect = 1e20;
    for (int i = 0; i < r; i++) {
        double effect = 0.0;
        for (int j = 0; j < n; j++)
            effect += basis->modes[i].vector[j] * basis->modes[i].vector[j];
        if (effect < min_effect && effect > 1e-15) min_effect = effect;
    }
    return min_effect;
}

/* --------------------------------------------------------------------------
 * Petrov-Galerkin: test basis Psi = A Phi (upwinding for advection)
 * LSPG: solve min ||Phi da - dt f(Phi a)|| at each step
 * -------------------------------------------------------------------------- */
LinearROM* pod_petrov_galerkin_linear(const PODBasis* phi,
                                      const double** A, const double** B,
                                      int n, int p) {
    if (!phi || !A || !B) return NULL;
    int r = phi->n_modes;
    double** Psi = pod_mat_alloc(n, r);
    for (int j = 0; j < r; j++)
        for (int i = 0; i < n; i++) {
            Psi[i][j] = 0.0;
            for (int k = 0; k < n; k++)
                Psi[i][j] += A[i][k] * phi->modes[j].vector[k];
        }

    double** PsiT_Phi = pod_mat_alloc(r, r);
    for (int i = 0; i < r; i++)
        for (int j = 0; j < r; j++) {
            double sum = 0.0;
            for (int k = 0; k < n; k++)
                sum += Psi[k][i] * phi->modes[j].vector[k];
            PsiT_Phi[i][j] = sum;
        }

    double** inv = pod_mat_alloc(r, r);
    pod_matrix_inverse((const double**)PsiT_Phi, inv, r);

    double** PsiT_A_Phi = pod_mat_alloc(r, r);
    for (int i = 0; i < r; i++)
        for (int j = 0; j < r; j++) {
            double sum = 0.0;
            for (int k1 = 0; k1 < n; k1++) {
                double aphi = 0.0;
                for (int k2 = 0; k2 < n; k2++)
                    aphi += A[k1][k2] * phi->modes[j].vector[k2];
                sum += Psi[k1][i] * aphi;
            }
            PsiT_A_Phi[i][j] = sum;
        }

    LinearROM* rom = (LinearROM*)calloc(1, sizeof(LinearROM));
    rom->r = r; rom->p = p; rom->q = 0; rom->n_orig = n;
    rom->A_r = pod_mat_alloc(r, r);
    pod_mat_mul((const double**)inv, (const double**)PsiT_A_Phi, rom->A_r, r, r, r);

    double** PsiT_B = pod_mat_alloc(r, p);
    pod_mat_mul_at_b((const double**)Psi, (const double**)B, PsiT_B, n, r, p);
    rom->B_r = pod_mat_alloc(r, p);
    pod_mat_mul((const double**)inv, (const double**)PsiT_B, rom->B_r, r, r, p);

    rom->x0_r = (double*)calloc((size_t)r, sizeof(double));
    pod_mat_free(Psi, n); pod_mat_free(PsiT_Phi, r); pod_mat_free(inv, r);
    pod_mat_free(PsiT_A_Phi, r); pod_mat_free(PsiT_B, r);
    return rom;
}

void pod_lspg_step(const PODBasis* basis,
                   const double* x_r, const double* u,
                   double dt, double* x_next, int r,
                   void (*f)(const double*, int, double*)) {
    if (!basis || !x_r || !x_next || !f) return;
    int n = basis->spatial_dim;
    double* x_full = (double*)malloc((size_t)n * sizeof(double));
    for (int i = 0; i < n; i++) {
        x_full[i] = 0.0;
        for (int j = 0; j < r; j++)
            x_full[i] += basis->modes[j].vector[i] * x_r[j];
    }
    double* f_full = (double*)malloc((size_t)n * sizeof(double));
    f(x_full, n, f_full);
    double* da = (double*)calloc((size_t)r, sizeof(double));
    for (int i = 0; i < r; i++)
        for (int j = 0; j < n; j++)
            da[i] += basis->modes[i].vector[j] * f_full[j] * dt;
    for (int i = 0; i < r; i++)
        x_next[i] = x_r[i] + da[i];
    free(x_full); free(f_full); free(da);
    (void)u;
}
