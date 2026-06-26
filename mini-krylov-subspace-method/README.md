# mini-krylov-subspace-method

Krylov subspace methods for large-scale linear algebra and model order reduction.

## Module Status: COMPLETE

- L1-L6: Complete
- L7: Complete (8 applications: building, VLSI, NASA, smart grid, PageRank, Boeing 747, adaptive, Monte Carlo)
- L8: Complete (10 advanced topics: rational Krylov, IRA, DGKS, look-ahead, semi-orthogonal, time-varying, stochastic, SPRIM, IRKA, deflation)
- L9: Partial (documented, not implemented: randomized Krylov, tensor Krylov, GPU, ML-enhanced)

## Nine-Level Knowledge Coverage

| Level | Name | Status | Count |
|-------|------|--------|-------|
| L1 | Definitions | Complete | 10 typedefs/structs |
| L2 | Core Concepts | Complete | 8 concepts |
| L3 | Math Structures | Complete | Matrix, Vector, Hessenberg, Tridiagonal |
| L4 | Fundamental Theorems | Complete | 10 theorems (C tests + Lean) |
| L5 | Algorithms/Methods | Complete | 24 algorithms |
| L6 | Canonical Problems | Complete | 6 problems |
| L7 | Applications | Complete | 8 real-world applications |
| L8 | Advanced Topics | Complete | 10 advanced topics |
| L9 | Research Frontiers | Partial | Documented only |

## Core Definitions

- **Krylov subspace**: K_k(A,b) = span{b, Ab, A^2b, ..., A^{k-1}b}
- **Arnoldi decomposition**: A V_k = V_{k+1} Hbar_k
- **Lanczos recurrence**: beta_{j+1} v_{j+1} = A v_j - alpha_j v_j - beta_j v_{j-1}
- **Moment**: m_k(sigma) = C (sigma I - A)^{-(k+1)} B
- **Model reduction**: Sigma = (A,B,C) -> Sigma_r = (A_r,B_r,C_r), r << n

## Core Theorems

1. **Arnoldi decomposition**: A V_k = V_k H_k + h_{k+1,k} v_{k+1} e_k^T
2. **Ritz convergence**: eigenvalues(H_k) -> eigenvalues(A) as k -> n
3. **Lanczos tridiagonal**: For symmetric A, H_k reduces to symmetric tridiagonal T_k
4. **Moment matching**: Krylov projection preserves first q moments at expansion point
5. **Saad optimality**: Arnoldi minimizes ||A V_k - V_k H_k||_F
6. **Pade approximation**: Reduced H_r(s) is Pade approximant of H(s)
7. **CG finite termination**: Conjugate gradient converges in at most n steps for SPD A
8. **GMRES monotonic**: ||r_{k+1}||_2 <= ||r_k||_2
9. **ADI convergence**: Linear rate via Zolotarev minimax problem
10. **Rational Krylov**: k shifts => 2k moments matched (two-sided)

## Core Algorithms

- Arnoldi iteration (MGS, DGKS reorthogonalization)
- Lanczos iteration (symmetric, 3-term recurrence)
- Non-symmetric Lanczos (bi-Lanczos)
- Conjugate Gradient (CG)
- MINRES (minimum residual)
- GMRES (generalized minimum residual)
- Rational Arnoldi (multi-shift)
- Shift-and-invert Arnoldi
- Extended Krylov subspace
- QR algorithm for Hessenberg eigenvalues
- Tridiagonal eigenvalue (bisection + inverse iteration)
- One-sided model reduction (Galerkin)
- Two-sided model reduction (Petrov-Galerkin)
- Low-rank ADI for Lyapunov
- Krylov-Galerkin for Lyapunov
- Discrete-time Lyapunov via Krylov
- Sylvester equation via block Krylov
- ADI optimal shift selection (Penzl)

## Canonical Problems

1. Model order reduction (moment matching)
2. Large eigenvalue computation
3. Large linear system solve (A x = b)
4. Transfer function evaluation
5. Gramian computation (controllability/observability)
6. Hankel singular value computation

## Nine-School Course Mapping

| University | Course | Key Topic |
|-----------|--------|-----------|
| ETH | 227-0220 Model Reduction | Moment matching, rational Krylov, IRKA |
| MIT | 18.335 Numerical Methods | Arnoldi, Lanczos, GMRES, CG |
| MIT | 6.242 Advanced Linear Systems | Krylov model reduction |
| Stanford | CME 324 Iterative Methods | Krylov eigenvalue methods |
| Stanford | CME 345 Model Reduction | H2 optimal reduction |
| Berkeley | Math 128B Numerical Analysis | Lanczos, CG |
| CMU | 18-660 Numerical Linear Algebra | Krylov subspace methods |
| CMU | 18-776 Model Order Reduction | All Krylov MOR |
| Princeton | MAE 546 Optimal Control | Reduced-order control |
| Caltech | CDS 140 Nonlinear Dynamics | Model reduction |
| Cambridge | Part II Numerical Analysis | Krylov for large systems |
| Oxford | C20 Numerical Linear Algebra | Arnoldi, rational Krylov |

## Build & Test

```bash
make test        # Run all tests
make examples    # Run all examples
make apps        # Run application suite
make clean       # Clean build artifacts
```

## File Structure

```
mini-krylov-subspace-method/
  Makefile
  README.md
  include/ (6 .h files)
    krylov_core.h          - Core definitions and data structures
    krylov_arnoldi.h       - Arnoldi iteration API
    krylov_lanczos.h       - Lanczos iteration API
    krylov_moment_matching.h - Moment matching & MOR API
    krylov_projection.h    - Projection framework API
    krylov_rational.h      - Rational Krylov methods API
    krylov_lyapunov.h      - Lyapunov/Sylvester solvers API
  src/ (8 .c + 1 .lean files)
    krylov_core.c          - Memory management, BLAS ops, Gram-Schmidt
    krylov_arnoldi.c       - Arnoldi, MGS, DGKS, GMRES, Ritz values
    krylov_lanczos.c       - Lanczos, CG, MINRES, tridiag eigen
    krylov_moment_matching.c - Moment computation, MOR, IRKA
    krylov_projection.c    - Projectors, Ritz, balanced truncation
    krylov_rational.c      - Rational Arnoldi/Lanczos, shift-invert
    krylov_lyapunov.c      - ADI, Krylov-Galerkin, Gramians
    krylov_applications.c  - 8 real-world application demos
    krylov_subspace.lean   - 14 Lean 4 formalized theorems
  tests/
    test_krylov.c          - Assert-based test suite (20+ tests)
  examples/
    example1_model_reduction.c  - 10->3 state MOR demo
    example2_eigenvalue.c       - 100x100 eigenvalue computation
    example3_linear_system.c    - CG vs GMRES vs MINRES comparison
  docs/
    knowledge-graph.md     - Nine-level knowledge map
    coverage-report.md     - Coverage status per level
    gap-report.md          - Missing topics & priority
    course-alignment.md    - Nine-school course mapping
    course-tree.md         - Dependency tree
```

## References

- Saad, "Iterative Methods for Sparse Linear Systems" (2003)
- Golub & Van Loan, "Matrix Computations" 4th ed. (2013)
- Antoulas, "Approximation of Large-Scale Dynamical Systems" (2005)
- Benner et al., "Model Reduction and Approximation" (2017)
- Parlett, "The Symmetric Eigenvalue Problem" (1998)
- Arnoldi, "The principle of minimized iterations" (1951)
- Lanczos, "An iteration method for the eigenvalue problem" (1950)
- Grimme, "Krylov Projection Methods for Model Reduction" (1997)
- Ruhe, "Rational Krylov: A practical algorithm" (1998)
