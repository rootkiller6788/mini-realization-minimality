#ifndef POD_GALERKIN_H
#define POD_GALERKIN_H

#include "pod_core.h"

/* ============================================================================
 * POD-Galerkin Projection for Dynamical Systems
 *
 * Constructs ROMs for nonlinear dynamical systems via Galerkin projection:
 *
 *   Full:    dx/dt = f(x) + g(x) u
 *   Reduced: dx_r/dt = Φ^T f(Φ x_r) + Φ^T g(Φ x_r) u
 *
 * For the Navier-Stokes equations, this yields the classic POD-Galerkin
 * ROM used in turbulence modeling (Holmes, Lumley, Berkooz, 1996).
 *
 * References:
 *   Holmes, Lumley, Berkooz (1996) — Turbulence, Coherent Structures
 *   Noack, Morzynski, Tadmor (2011) — Reduced-Order Modelling for Flow Control
 *   Carlberg, Farhat et al. (2013) — GNAT: Nonlinear model reduction
 * ============================================================================ */

/* ============================================================================
 * L3: Galerkin Projection Mathematics
 *
 * The Galerkin condition: for test functions w ∈ span{Φ_1,...,Φ_k},
 * the residual r(x_r) = Φ dx_r/dt - f(Φ x_r) must be orthogonal to w.
 * This yields:  dx_r/dt = Φ^T f(Φ x_r)
 *
 * For quadratic nonlinearities f(x) = Q(x, x) + L x + c:
 *   f_r(a) = Q_r(a, a) + L_r a + c_r
 * where Q_r, L_r, c_r are precomputed reduced tensors.
 * ============================================================================ */

/* ============================================================================
 * L5: Galerkin Projection for Polynomial Nonlinear Systems
 * ============================================================================ */

/* Quadratic Galerkin ROM coefficients.
 *
 * For a quadratic system:  dx/dt = L x + Q(x⊗x) + B u
 * where Q ∈ R^{n × n²} is the quadratic tensor (n × n² matrix).
 *
 * The reduced quadratic tensor Q_r is precomputed:
 *   Q_r[a,b,c] = Σ_{i,j,k} Φ_{i,a} Φ_{j,b} Φ_{k,c} Q_{i,(j-1)*n+k}
 * This eliminates the need for O(n²) operations at each ROM step. */
typedef struct {
    double** L_r;           /* Reduced linear operator (r × r) */
    double*** Q_r;          /* Reduced quadratic tensor (r × r × r) */
    double* c_r;            /* Reduced constant term (r) */
    double** B_r;           /* Reduced input matrix (r × p) */
    int r;                  /* Reduced order */
    int p;                  /* Number of inputs */
    int n_orig;             /* Full order */
    PODBasis* basis;        /* POD basis (n × r) */
} QuadraticROM;

/* Construct quadratic ROM from full-order operators.
 * Precomputes Q_r[a,b,c] = Σ Φ_{i,a} Φ_{j,b} Φ_{k,c} Q_{i, (j-1)*n + k}
 * O(n² r + n r³) offline cost. */
QuadraticROM* pod_galerkin_quadratic(const PODBasis* basis,
                                     const double** L,   /* Linear: n × n */
                                     const double** Q,   /* Quadratic: n × n² */
                                     const double* c,    /* Constant: n */
                                     const double** B,   /* Input: n × p */
                                     int n, int p);

void pod_galerkin_quadratic_free(QuadraticROM* qrom);

/* Simulate the quadratic ROM one time step.
 * dx_r/dt = L_r x_r + Q_r(x_r ⊗ x_r) + c_r + B_r u
 * Uses O(r³) per step (dominated by Q_r(a, a) contraction). */
void pod_galerkin_quadratic_step(QuadraticROM* qrom,
                                 const double* x_r, const double* u,
                                 double dt, double* x_next,
                                 PODIntegrationMethod method);

/* Simulate quadratic ROM over a time horizon.
 * Returns state trajectory in reduced coordinates. */
void pod_galerkin_quadratic_simulate(QuadraticROM* qrom,
                                     const double* u, int u_len,
                                     double t0, double tf, double dt,
                                     PODIntegrationMethod method,
                                     double** x_hist, int* n_steps);

/* ============================================================================
 * L4: Navier-Stokes POD-Galerkin (canonical example)
 *
 * For incompressible Navier-Stokes:
 *   ∂u/∂t + (u·∇)u = -∇p + ν ∇²u + f
 *
 * The convective term is a quadratic form: C(u,u) where
 * C(a,b) = (a·∇)b projected onto the divergence-free space.
 *
 * POD-Galerkin gives the classical system:
 *   da_i/dt = ν Σ_j L_{ij} a_j + Σ_{j,k} Q_{ijk} a_j a_k + f_i
 *
 * This is the form derived by Holmes, Lumley, Berkooz (1996),
 * which captures energy cascade and coherent structure dynamics.
 * ============================================================================ */

/* Construct Navier-Stokes reduced operators from POD modes and viscosity.
 *
 * L_{ij} = (Φ_i, ∇² Φ_j)          (viscous dissipation coupling)
 * Q_{ijk} = (Φ_i, (Φ_j · ∇) Φ_k)  (convective coupling)
 * f_i = (Φ_i, f)                   (forcing projection)
 *
 * These precomputed tensors make the ROM O(r³) per time step instead
 * of O(n³) for the full Navier-Stokes solve. */
typedef struct {
    double** L_ns;          /* Viscous operator (r × r) */
    double*** Q_ns;         /* Convective tensor (r × r × r) */
    double* f_ns;           /* Forcing projection (r) */
    int r;
    double viscosity;       /* ν */
    PODBasis* basis;
} NavierStokesROM;

/* Compute the viscous operator: L_{ij} = ∫ Φ_i · ∇²Φ_j dΩ.
 * Using gradient form (integration by parts):
 *   L_{ij} = -∫ ∇Φ_i : ∇Φ_j dΩ = -(∇Φ_i, ∇Φ_j)
 * This avoids computing second derivatives.
 *
 * The gradient inner product is approximated via finite differences
 * on the POD mode vectors. */
void pod_ns_viscous_operator(const PODBasis* basis,
                             double** L, int r,
                             double dx, int n_grid);

/* Compute the convective operator: Q_{ijk} = ∫ Φ_i · (Φ_j · ∇)Φ_k dΩ.
 * The gradient ∇Φ_k is computed via finite differences.
 * Skew-symmetry property: Q_{ijk} = -Q_{ikj} (energy conservation
 * for inviscid flow). This property should be enforced numerically. */
void pod_ns_convective_operator(const PODBasis* basis,
                                double*** Q, int r,
                                double dx, int n_grid);

/* Symmetrize the convective tensor to enforce energy conservation.
 * Q̃_{ijk} = (Q_{ijk} - Q_{ikj}) / 2
 * This ensures d/dt (Σ a_i²) = 0 for ν = 0, f = 0. */
void pod_ns_symmetrize_convective(double*** Q, int r);

/* Simulate the Navier-Stokes ROM:
 * da_i/dt = ν Σ_j L_{ij} a_j + Σ_{j,k} Q_{ijk} a_j a_k + f_i */
void pod_ns_rom_step(NavierStokesROM* nsrom,
                     const double* a, const double* f_ext,
                     double dt, double* a_next);

void pod_ns_rom_simulate(NavierStokesROM* nsrom,
                         const double* a0, const double** f_ext, int f_len,
                         double dt, int n_steps,
                         double** a_hist, int* n_out);

void pod_ns_rom_free(NavierStokesROM* nsrom);

/* ============================================================================
 * L4: Error Analysis for Galerkin ROM
 * ============================================================================ */

/* Compute the residual of the ROM at a given reduced state.
 * R(a) = Φ da/dt - f(Φ a) - g(Φ a) u
 * The norm of the residual indicates ROM fidelity. */
double pod_galerkin_residual(const PODBasis* basis,
                             const double* a, const double* da_dt,
                             void (*f)(const double*, int, double*),
                             void (*g)(const double*, int, int, double**),
                             const double* u, int n, int r, int p);

/* A posteriori error bound for POD-Galerkin based on residual.
 * ‖x - Φ x_r‖ ≤ C(r) · ‖R(x_r)‖ / η
 * where η is a stability constant (coercivity lower bound).
 * Reference: Veroy & Patera (2005), Haasdonk & Ohlberger (2008). */
double pod_galerkin_error_bound(const PODBasis* basis,
                                const double* a, const double* da_dt,
                                void (*f)(const double*, int, double*),
                                int n, int r, double coercivity_lb);

/* Estimate coercivity constant η = min_{v} (∇f(Φa) v, v) / ‖v‖².
 * Approximated via power iteration on the reduced Jacobian. */
double pod_galerkin_coercivity_estimate(const PODBasis* basis,
                                        const double* a, int n, int r);

/* ============================================================================
 * L5: Petrov-Galerkin Variant (Least-Squares POD)
 *
 * Standard Galerkin uses test = trial space (Φ).
 * Petrov-Galerkin uses different test space Ψ ≠ Φ for better stability.
 * For hyperbolic problems, Ψ = A Φ (or its approximation) can provide
 * numerical stabilization. This is the Least-Squares Petrov-Galerkin
 * (LSPG) method (Carlberg, Farhat et al., 2013).
 * ============================================================================ */

/* Construct a Petrov-Galerkin ROM where test basis Ψ ≠ trial basis Φ.
 * Ψ = A Φ provides upwinding for advection-dominated problems. */
LinearROM* pod_petrov_galerkin_linear(const PODBasis* phi,
                                      const double** A, const double** B,
                                      int n, int p);

/* LSPG projection: at each time step, solve a small least-squares problem
 * for the reduced state increment.
 * dx_r = argmin ‖Φ dx_r - f(Φ x_r) dt‖²  */
void pod_lspg_step(const PODBasis* basis,
                   const double* x_r, const double* u,
                   double dt, double* x_next, int r,
                   void (*f)(const double*, int, double*));

#endif /* POD_GALERKIN_H */
