# Mini Realization & Minimality

A collection of **from-scratch, zero-dependency C implementations** of realization theory and model order reduction (MOR) for linear dynamical systems. Each module maps to MIT (and other top-tier university) courses, bridging theory and practice by translating textbook equations into runnable C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|------------|--------|-------------|
| [mini-minimal-realization](mini-minimal-realization/) | Controllability/observability analysis, Kalman canonical decomposition, Ho-Kalman algorithm, balanced realizations, state-space models | MIT 6.241J, MIT 6.242 |
| [mini-balance-truncation](mini-balance-truncation/) | Controllability/observability Gramians, Lyapunov equation solvers, Hankel singular values, balanced truncation, error bounds | MIT 6.241J, Stanford CME 345 |
| [mini-hankel-norm-approximation](mini-hankel-norm-approximation/) | Hankel operators, Hankel matrix, Nehari problem, AAK theorem, Glover's optimal Hankel norm approximation | MIT 6.241J, Stanford CME 345 |
| [mini-krylov-subspace-method](mini-krylov-subspace-method/) | Arnoldi iteration, Lanczos iteration, rational Krylov, Krylov-based Lyapunov solvers, moment matching, projection-based MOR | MIT 18.335, Stanford CME 345 |
| [mini-model-order-reduction](mini-model-order-reduction/) | Balanced truncation, Krylov subspace MOR, modal truncation, singular perturbation approximation, POD-based reduction (unified framework) | MIT 6.241J, Stanford CME 345 |
| [mini-interpolatory-reduction](mini-interpolatory-reduction/) | Moment matching theory, rational interpolation, tangential interpolation, IRKA (Iterative Rational Krylov Algorithm), H₂-optimal reduction | MIT 18.335, Virginia Tech AOE 5984 |
| [mini-pod-based-reduction](mini-pod-based-reduction/) | Proper Orthogonal Decomposition (POD), snapshot collection, POD-Galerkin projection, DEIM (Discrete Empirical Interpolation Method), reduced-order models | MIT 18.336, Stanford CME 345 |
| [mini-structure-preserving-reduction](mini-structure-preserving-reduction/) | Lagrangian systems, passivity-preserving MOR, port-Hamiltonian systems, symmetry-preserving projection methods | MIT 6.241J, ETH Control Theory |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `demos/`, `tests/`
- **Theory-to-code mapping** — every module maps textbook theorems (AAK, Glover, Kalman, Lyapunov) to numerical implementations
- **Practical demos** — reduced-order controllers, ROM validation, error-bound computation, frequency-response comparison

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-minimal-realization
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-realization-minimality/
├── mini-minimal-realization/         # Minimal realization & Kalman decomposition
├── mini-balance-truncation/          # Balanced truncation with Gramians & error bounds
├── mini-hankel-norm-approximation/   # Optimal Hankel norm approximation (Glover 1984)
├── mini-krylov-subspace-method/      # Arnoldi, Lanczos & rational Krylov methods
├── mini-model-order-reduction/       # Unified MOR framework (balanced, Krylov, modal, POD)
├── mini-interpolatory-reduction/     # Moment matching, IRKA & H₂-optimal reduction
├── mini-pod-based-reduction/         # POD snapshot method, Galerkin projection & DEIM
└── mini-structure-preserving-reduction/ # Lagrangian, port-Hamiltonian & passivity-preserving MOR
```

## License

MIT
