# mini-hankel-norm-approximation

Optimal Hankel norm approximation for model order reduction of linear systems.

## Module Status: COMPLETE

- **L1**: Complete (10 definitions)
- **L2**: Complete (8 core concepts)
- **L3**: Complete (10 mathematical structures)
- **L4**: Complete (8 theorems with C + Lean verification)
- **L5**: Complete (10 algorithms)
- **L6**: Complete (3 canonical problems)
- **L7**: Partial+ (2 applications: Boeing 747, NASA)
- **L8**: Partial+ (1/3 advanced topics implemented)
- **L9**: Partial (2 research topics documented)

## Core Definitions

- **Hankel matrix**: H_{i,j} = h_{i+j}, generated from Markov parameters
- **Hankel operator**: Maps past inputs to future outputs, Gamma = O C
- **Hankel singular values**: sigma_k = sqrt(lambda_k(PQ))
- **Controllability Gramian P**: A P A^T - P + B B^T = 0
- **Observability Gramian Q**: A^T Q A - Q + C^T C = 0
- **Balanced realization**: P = Q = diag(sigma_1, ..., sigma_n)
- **Reduced model**: Order-r system minimizing ||G - G_r||_H

## Core Theorems

### Nehari Theorem (1957)
inf_{X in H_infinity-} ||G - X||_infinity = ||Gamma||_H = sigma_1

### AAK Theorem (Adamjan-Arov-Krein, 1971)
min_{rank(G_r) <= r} ||G - G_r||_H = sigma_{r+1}

### Glover L-infinity Bound (1984)
||G - G_r||_infinity <= 2 * sum_{k=r+1}^n sigma_k

### HSV Similarity Invariance
Hankel singular values are invariant under state-space similarity transformation.

### Nehari Lower Bound
For any reduced system of order r: ||G - G_r||_infinity >= sigma_{r+1}

## Core Algorithms

| Algorithm | Complexity | Reference |
|-----------|-----------|-----------|
| Glover optimal Hankel approx | O(n^3) | Glover (1984) |
| Bartels-Stewart Lyapunov | O(n^3) | Bartels & Stewart (1972) |
| Square-root balancing | O(n^3) | Laub et al. (1987) |
| Balanced truncation | O(n^3) | Moore (1981) |
| Nehari problem solver | O(n^3) | Nehari (1957) |
| Matrix sign function | O(n^3 log kappa) | Higham (2008) |

## Canonical Problems

1. Model reduction: 4-state SISO to 2-state (example_model_reduction.c)
2. Nehari anti-causal approximation (example_nehari.c)
3. Boeing 747 flutter model reduction (example_boeing747.c)

## Course Alignment

| School | Course | Key Topics |
|--------|--------|------------|
| MIT | 6.241J, 16.323 | State-space, Lyapunov, optimal control |
| Stanford | AA203, EE363 | Hankel minimization, convex optimization |
| Berkeley | EE221A, EE222 | HSV, balanced realizations |
| CMU | 18-771, 24-677 | System norms, error bounds |
| Princeton | MAE 546 | Nehari problem, estimation |
| Caltech | CDS110, CDS140 | Operator theory, spectral analysis |
| Cambridge | 4F3, 4F2 | Robust control, model reduction |
| Oxford | B4, C20 | Predictive control, data-driven |
| ETH | 227-0220 | Model reduction, numerical algorithms |

## Building

gcc -std=c11 -Wall -Wextra -O2 -g -Iinclude tests/test_hankel_approx.c -Lbuild -lhankel -lm -o build/test_hankel_approx
gcc -std=c11 -Wall -Wextra -O2 -g -Iinclude tests/test_hankel_matrix.c -Lbuild -lhankel -lm -o build/test_hankel_matrix
gcc -std=c11 -Wall -Wextra -O2 -g -Iinclude tests/test_hankel_svd.c -Lbuild -lhankel -lm -o build/test_hankel_svd
Running tests...
=== test_hankel_approx ===
  HSV: 1.529465 1.385443 0.781706 0.000000
  Hankel norm: 0.000000
  Reduced order: 2
PASS: test_hankel_approx
Running tests...
=== test_hankel_approx ===
  HSV: 1.529465 1.385443 0.781706 0.000000
  Hankel norm: 0.000000
  Reduced order: 2
PASS: test_hankel_approx
make: Nothing to be done for 'examples'.
rm -rf build

## File Structure



## References

- Glover, K. (1984). All optimal Hankel-norm approximations. Int. J. Control, 39(6), 1115-1193.
- Adamjan, Arov, Krein (1971). Infinite Hankel matrices. Math. USSR Sbornik, 15(1), 31-73.
- Zhou, Doyle, Glover (1996). Robust and Optimal Control. Prentice Hall.
- Antoulas, A.C. (2005). Approximation of Large-Scale Dynamical Systems. SIAM.
- Bartels & Stewart (1972). Solution of AX+XB=C. Comm. ACM, 15(9), 820-826.
- Laub, Heath, Paige, Ward (1987). System balancing transformations. IEEE TAC, 32(2), 115-122.
- Moore, B.C. (1981). Principal component analysis in linear systems. IEEE TAC, 26(1), 17-32.
