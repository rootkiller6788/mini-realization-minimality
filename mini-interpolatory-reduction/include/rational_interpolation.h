/*
 * rational_interpolation.h — Rational Interpolation Framework
 *
 * L1 Definitions:
 *   - Rational function: R(s) = N(s)/D(s) = numerator polynomial / denominator polynomial
 *   - Proper rational: deg(N) ≤ deg(D)
 *   - Strictly proper: deg(N) < deg(D)
 *   - McMillan degree: minimal state-space dimension needed to realize R(s)
 *   - Interpolation condition: R(σᵢ) = fᵢ  (Lagrange interpolation at complex points)
 *
 * L2 Core Concepts:
 *   - Lagrange interpolation: given n+1 points (σᵢ, fᵢ), find polynomial P(s) with P(σᵢ)=fᵢ
 *   - Barycentric formula: numerically stable evaluation of Lagrange interpolant
 *   - Hermite interpolation: matches both function value AND derivatives at each point
 *   - Rational interpolation: find R(s)=N(s)/D(s) matching given values
 *   - Loewner matrix: captures interpolation data; its rank reveals McMillan degree
 *
 * L3 Mathematical Structures:
 *   - Lagrange basis polynomials: ℓⱼ(s) = Π_{k≠j} (s−σₖ)/(σⱼ−σₖ)
 *   - Barycentric weights: wⱼ = 1/Π_{k≠j}(σⱼ−σₖ)
 *   - Divided differences table for Newton form
 *   - Loewner matrix L: L_{ij} = (fᵢ − gⱼ)/(σᵢ − μⱼ)
 *     where (σᵢ, fᵢ) are right data and (μⱼ, gⱼ) are left data
 *   - Cauchy matrix: C_{ij} = 1/(sᵢ − tⱼ)
 *
 * L4 Fundamental Theorems:
 *   - **Uniqueness**: Given n+1 distinct points, there exists a unique
 *     polynomial of degree ≤ n interpolating them.
 *
 *   - **Loewner Realization** (Mayo & Antoulas, 2007): Given 2N samples
 *     H(s₁), ..., H(s₂N), the Loewner matrix L and shifted Loewner matrix Lₛ
 *     satisfy Lₛ = L·diag(sᵢ), and if (L, Lₛ) is a regular pencil,
 *     a minimal realization of order rank(L) is:
 *       A = −Lₛ\L,  B = L\V,  C = W,  D = H(∞)
 *
 *   - **Cauchy Interpolation**: The rational interpolation problem
 *     R(σᵢ) = wᵢ, i=1..n, has solution R(s) = Σᵢ wᵢ/(s−σᵢ) / Σᵢ 1/(s−σᵢ)
 *     (up to normalization).
 *
 * Reference: Antoulas, Beattie, Gugercin (2020) §4-5
 *            Trefethen — "Approximation Theory and Approximation Practice" (2013)
 * Courses: MIT 6.245, Stanford CME 302, ETH 227-0430, Oxford Numerical Analysis
 */

#ifndef RATIONAL_INTERPOLATION_H
#define RATIONAL_INTERPOLATION_H

#include "interpolatory_reduction.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ── Polynomial Interpolation ────────────────────────────────── */

/*
 * lagrange_interpolate
 *   Evaluate the Lagrange polynomial interpolant at a query point s.
 *
 *   Given n+1 nodes (σᵢ, fᵢ), the interpolant is:
 *     P(s) = Σᵢ₌₀ⁿ fᵢ · Π_{j≠i} (s−σⱼ)/(σᵢ−σⱼ)
 *
 *   Complexity: O(n) using the first barycentric formula.
 *
 *   Parameters:
 *     nodes:  n+1 distinct complex interpolation nodes
 *     values: n+1 complex function values at nodes
 *     n:      number of nodes minus 1 (degree bound = n)
 *     s:      query point
 *
 *   Returns: P(s)
 */
complex_t lagrange_interpolate(const complex_t* nodes,
                                const complex_t* values,
                                int n, complex_t s);

/*
 * barycentric_interpolate
 *   Evaluate using the second (barycentric) formula:
 *     P(s) = [Σᵢ wᵢ fᵢ/(s−σᵢ)] / [Σᵢ wᵢ/(s−σᵢ)]
 *   where wᵢ = 1/Π_{j≠i}(σᵢ−σⱼ) are precomputed barycentric weights.
 *
 *   Numerically stable for nodes in the complex plane.
 *   O(n) per evaluation after O(n²) weight precomputation.
 *
 *   Parameters:
 *     nodes, values: as above
 *     weights:        precomputed barycentric weights (wᵢ)
 *     n:              number of nodes minus 1
 *     s:              query point
 */
complex_t barycentric_interpolate(const complex_t* nodes,
                                   const complex_t* values,
                                   const complex_t* weights,
                                   int n, complex_t s);

/*
 * compute_barycentric_weights
 *   Precompute the barycentric weights wᵢ for given nodes.
 *   O(n²) one-time cost; enables O(n) evaluation thereafter.
 */
void compute_barycentric_weights(const complex_t* nodes, int n,
                                  complex_t* weights);

/*
 * hermite_interpolate
 *   Hermite interpolation: given values AND derivative values at each node.
 *
 *   For n+1 nodes each with multiplicity mᵢ (value + mᵢ−1 derivatives),
 *   the generalized Lagrange basis is used (Hermite-Lagrange form).
 *
 *   This corresponds to matching higher moments in model reduction.
 *
 *   Complexity: O(N²) where N = Σ mᵢ is total data count.
 *
 *   Parameters:
 *     nodes:     array of N distinct nodes
 *     values:    function values at each node
 *     derivs:    derivative values (dᵏf/dsᵏ at node i)
 *     mults:     multiplicity at each node
 *     n_nodes:   number of distinct nodes
 *     s:         query point
 */
complex_t hermite_interpolate(const complex_t* nodes,
                               const complex_t* values,
                               const complex_t** derivs,
                               const int* mults,
                               int n_nodes, complex_t s);

/* ── Rational Interpolation via Linearized Form ──────────────── */

/*
 * rational_interpolate_linearized
 *   Find R(s) = N(s)/D(s) interpolating given data via solving the
 *   linearized rational interpolation equations.
 *
 *   Given (σᵢ, fᵢ) for i = 0..n, find coefficients aⱼ, bⱼ such that:
 *     Σⱼ₌₀ⁿ aⱼ σᵢʲ = fᵢ · Σⱼ₌₀ᵈ bⱼ σᵢʲ
 *
 *   This is solved as a homogeneous linear system with normalization.
 *
 *   Complexity: O(n³) for dense solve.
 *
 *   Returns: degree of denominator (actual rational degree achieved).
 */
int rational_interpolate_linearized(const complex_t* nodes,
                                     const complex_t* values,
                                     int n, int d,
                                     complex_t* num_coeffs,
                                     complex_t* den_coeffs);

/* ── Loewner Framework (Data-Driven Interpolation) ───────────── */

/*
 * loewner_matrix_build
 *   Build the Loewner matrix L from right data (σᵢ, vᵢ) and
 *   left data (μⱼ, wⱼ):
 *     L_{ij} = (vᵢ − wⱼ) / (σᵢ − μⱼ)
 *
 *   For transfer function samples: right = H(σᵢ), left = H(μⱼ).
 *
 *   The rank of L reveals the McMillan degree of the underlying system.
 *
 *   Complexity: O(N_r · N_l).
 *
 *   Parameters:
 *     sigma, v:  N_r right interpolation points and values
 *     mu, w:     N_l left interpolation points and values
 *     N_r, N_l:  number of right/left data points
 *     L_mat:     output Loewner matrix (N_r × N_l), caller-allocated
 */
int loewner_matrix_build(const complex_t* sigma, const complex_t* v, int N_r,
                          const complex_t* mu, const complex_t* w, int N_l,
                          Matrix* L_mat);

/*
 * shifted_loewner_matrix_build
 *   Build the shifted Loewner matrix Lₛ:
 *     (Lₛ)_{ij} = (σᵢ·vᵢ − μⱼ·wⱼ) / (σᵢ − μⱼ)
 *
 *   Together with L, this forms the Loewner pencil (L, Lₛ) which
 *   encodes a state-space realization.
 *
 *   Theorem (Antoulas-Anderson 1986, Mayo-Antoulas 2007):
 *   If rank(L) = k, then (A = −Lₛ\L, B, C) is a minimal realization
 *   of order k that interpolates all given data.
 */
int shifted_loewner_matrix_build(const complex_t* sigma, const complex_t* v,
                                  int N_r, const complex_t* mu,
                                  const complex_t* w, int N_l,
                                  Matrix* Ls_mat);

/*
 * loewner_realization
 *   Build a minimal state-space realization from Loewner data via SVD.
 *
 *   Steps:
 *     1. Compute SVD: L = Y Σ X*
 *     2. Truncate to rank k (largest k singular values)
 *     3. Form: A = −Yₖ* Lₛ Xₖ Σₖ⁻¹
 *              B = Yₖ* V
 *              C = W Xₖ
 *   where V are right values, W are left values (row vector).
 *
 *   This is the data-driven Loewner framework for model reduction —
 *   directly from transfer function measurements to state-space model.
 *
 *   Complexity: O(N³) for SVD with N = max(N_r, N_l).
 */
int loewner_realization(const complex_t* sigma, const complex_t* v, int N_r,
                         const complex_t* mu, const complex_t* w, int N_l,
                         int target_order, StateSpace* sys_out);

/* ── Vector Fitting-Style Interpolation ──────────────────────── */

/*
 * vector_fitting_interpolate
 *   Given measured frequency response data H(iωₖ) at frequencies ωₖ,
 *   construct a rational approximation via the Sanathanan-Koerner
 *   (SK) iteration, also known as vector fitting (Gustavsen & Semlyen, 1999).
 *
 *   SK Iteration:
 *     1. Choose initial poles αⱼ (e.g., linearly spaced in frequency band)
 *     2. Solve overdetermined linear system for residues rⱼ:
 *          Σⱼ rⱼ/(iωₖ − αⱼ) + d ≈ H(iωₖ) · [Σⱼ 1/(iωₖ − αⱼ) + 1]
 *     3. New poles = zeros of Σⱼ rⱼ/(s − αⱼ) + 1
 *     4. Repeat until convergence.
 *
 *   This is widely used in power systems, EMI/EMC, and VLSI modeling.
 *
 *   Parameters:
 *     freqs:        frequency points (real, radians/sec)
 *     H_values:     measured frequency response values at each freq
 *     n_freqs:      number of frequency samples
 *     n_poles:      desired number of poles (order)
 *     max_iters:    maximum SK iterations
 *     tol:          convergence tolerance
 *     poles_out:    output poles (n_poles, complex conjugate pairs)
 *     residues_out: output residues (n_poles)
 *     D_out, E_out: D term and optional E term (direct feedthrough)
 *
 *   Returns: actual number of poles used.
 */
int vector_fitting_interpolate(const real_t* freqs,
                                const complex_t* H_values,
                                int n_freqs, int n_poles,
                                int max_iters, real_t tol,
                                complex_t* poles_out,
                                complex_t* residues_out,
                                complex_t* D_out, complex_t* E_out);

#ifdef __cplusplus
}
#endif

#endif /* RATIONAL_INTERPOLATION_H */
