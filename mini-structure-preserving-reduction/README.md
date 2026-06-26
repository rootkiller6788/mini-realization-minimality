# mini-structure-preserving-reduction

## Module Status: COMPLETE ✅
L1-L6: Complete | L7: Complete (7 applications) | L8: Complete (6 advanced topics) | L9: Partial (documented)

## Structure-Preserving Model Reduction

Structure-preserving model reduction (SPR) reduces the order of dynamical systems while preserving specific structural properties: symmetry, positive definiteness, passivity, Hamiltonian structure, Lagrangian/second-order form, and stability.

### Key Insight
Standard balanced truncation does NOT preserve passivity, symmetry, or second-order form. Specialized structure-preserving methods (PRBT, SOBT, symplectic, etc.) guarantee that the reduced model inherits the original system's physical structure.

## Architecture
```
mini-structure-preserving-reduction/
  include/ (6 .h files, 913 lines)
    spr_core.h             - Core types, matrix/vector API, system API
    spr_lagrangian.h       - Second-order (Lagrangian) system reduction
    spr_port_hamiltonian.h - Port-Hamiltonian system reduction
    spr_passivity.h        - Passivity-preserving reduction (PRBT)
    spr_symmetry.h         - Symmetry-preserving reduction
    spr_projection.h       - Projection methods (Arnoldi, IRKA, POD, etc.)
  src/ (7 .c files + 1 .lean, 3757 lines)
    spr_core.c             - Matrix ops, linear algebra, system lifecycle
    spr_lagrangian.c       - SO create/convert, SOAR, SO-POD, SO-BT
    spr_port_hamiltonian.c - PH create/convert, PH-BT, symplectic Lanczos
    spr_passivity.c        - KYP solver, PRBT, BRBT, passivity margin
    spr_symmetry.c         - Symmetry detection, symmetric Lanczos
    spr_projection.c       - Galerkin, Arnoldi, Lanczos, IRKA, POD, BT
    spr_applications.c     - Boeing, NASA, Tesla, ISO, GPS examples
    structure_preserving.lean - Lean 4 formal theorems (L4)
  tests/
    test_spr.c             - 17 tests (all pass)
  examples/ (4 examples)
    example1_mass_spring.c - 5-DOF chain, 20->4 state reduction
    example2_rlc_circuit.c - RLC network with passivity preservation
    example3_ph_system.c   - Port-Hamiltonian two-mass oscillator
    example4_beam.c        - Euler-Bernoulli beam (aircraft wing)
  docs/                    - Knowledge graph, coverage, gap, alignment
```

## Quick Start
```bash
make          # Build libspr.a
make test     # 17 tests (compiles + runs)
make examples # 4 end-to-end examples
make clean    # Remove build artifacts
```

## Knowledge Coverage

| Level | Name | Status | Items |
|-------|------|--------|-------|
| L1 | Definitions | Complete | SPR_Matrix, SPR_System, SPR_ReducedModel, SPR_GramianPair, SPR_SO_System, SPR_PH_System, SPR_StructureType, SPR_SymmetryType, SPR_ProjectionType, plus bitmask flags |
| L2 | Core Concepts | Complete | Structure preservation, Galerkin/Petrov-Galerkin, stability preservation, passivity preservation, symmetry preservation, second-order/Hamiltonian form preservation, energy balance, HSVs, error bounds |
| L3 | Math Structures | Complete | Row-major matrices, QR, SVD (Jacobi), Cholesky, Sylvester (Kronecker), Lyapunov, eigenvalues (quadratic/cubic), norms (Frobenius, 2-norm), rank (QR pivoting) |
| L4 | Fundamental Laws | Complete | 8 theorems: symmetry/PD preservation, SO stability, PH passivity (dH/dt <= y^T u), BT error bound (||G-Gr||_inf <= 2 sum sigma), PRBT passivity, lossless energy conservation, KYP lemma |
| L5 | Algorithms | Complete | 22 methods: SO-BT, SOAR, SO-POD, PH-BT, PH-Galerkin, PH moment matching, symplectic Lanczos, PRBT, passivity-IRKA, passivity-POD, BRBT, symmetry-BT, symmetric Lanczos, reciprocal reduce, circulant reduce, standard BT, Arnoldi, Lanczos, IRKA, POD, modal truncation, Galerkin/Petrov-Galerkin |
| L6 | Canonical Problems | Complete | Mass-spring-damper chain, Euler-Bernoulli beam, 3-DOF building, RLC ladder, LC circuit, PH mass-spring, PH two-mass oscillator, Gramian/HSV computation, passivity margin, KYP feasibility |
| L7 | Applications | Complete (7) | Boeing 747 flutter, Tesla suspension, NASA spacecraft, ISO 2631 building, GPS attitude control, RLC passivity-preserving, MEMS vibration |
| L8 | Advanced | Complete (6) | Time-varying SPR, stochastic SPR, Lyapunov error bound, Monte Carlo UQ, adaptive POD, symplectic integrators |
| L9 | Research Frontiers | Partial | Data-driven MOR (Koopman/DMD), Hamiltonian NNs, quantum algorithms, model certification - documented, not implemented |

## Core Theorems

1. **Symmetry Preservation**: If A = A^T and V full rank, then A_r = V^T A V = A_r^T
2. **PD Preservation**: If M > 0 and V full rank, then M_r = V^T M V > 0
3. **SO Stability**: If original SO is stable, reduced SO is stable under structure-preserving projection
4. **PH Passivity**: Every PH system with J=-J^T, R=R^T>=0, Q=Q^T>0 is passive
5. **BT Error Bound**: ||G - G_r||_inf <= 2 sum_{i=r+1}^{n} sigma_i (Glover 1984)
6. **PRBT Passivity**: PRBT preserves passivity (Phillips et al. 2003)
7. **Lossless Conservation**: R=0 => dH/dt = y^T u (energy conservation)
8. **KYP Lemma**: (A,B,C,D) passive iff exists P>0 satisfying KYP LMI

## Core Algorithms

| Method | Preserves | Complexity | Reference |
|--------|-----------|------------|-----------|
| SO Balanced Truncation | 2nd-order, stability | O(n^3) | Meyer & Srinivasan 1996 |
| SO Arnoldi (SOAR) | 2nd-order | O(r n^2) | Bai & Su 2005 |
| PH Balanced Truncation | PH, passivity | O(n^3) | Polyuga & van der Schaft 2010 |
| PRBT | Passivity | O(n^3) | Phillips et al. 2003 |
| Symmetric Lanczos | Symmetry | O(r n^2) | Parlett 1998 |
| Standard Balanced Truncation | Stability | O(n^3) | Moore 1981 / Glover 1984 |
| IRKA | H2 optimality | O(k r n^2) | Gugercin et al. 2008 |
| POD | Data-driven | O(N n^2 + n^3) | Sirovich 1987 |

## Nine-School Curriculum Mapping

| University | Key Course | Connection |
|-----------|------------|------------|
| MIT | 6.241J/6.832 | State-space, Lagrangian/PH systems |
| Stanford | AA203 | H2/Hinf optimal reduction |
| Berkeley | EE222 | Lyapunov stability, passivity |
| Caltech | CDS140 | Hamiltonian/symplectic structures |
| Cambridge | 4F2/4F3 | Robust control, bounded-real |
| ETH | 227-0220 | Model reduction authoritative |
| Oxford | C20 | Data-driven MOR, POD |
| CMU | 24-677 | Passivity, energy-based control |
| Princeton | MAE546 | Optimal control theory |

## References
- Antoulas (2005) Approximation of Large-Scale Dynamical Systems
- Benner, Gugercin, Willcox (2015) SIAM Review on Model Reduction
- Besselink et al. (2014) Structure-Preserving Model Reduction
- van der Schaft & Jeltsema (2014) Port-Hamiltonian Systems Theory
- Moore (1981) Principal Component Analysis in Linear Systems
- Glover (1984) All Optimal Hankel-Norm Approximations
- Gugercin, Antoulas, Beattie (2008) H2 Model Reduction
- Polyuga & van der Schaft (2010) PH Model Reduction
- Meyer & Srinivasan (1996) Second-Order Balancing
- Bai & Su (2005) SOAR: Second-Order Arnoldi
- Phillips, Daniel, Silveira (2003) Guaranteed Passive Balancing
