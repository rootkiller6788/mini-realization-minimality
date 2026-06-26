# Knowledge Graph — mini-interpolatory-reduction

## L1: Definitions (Complete)

| Item | Definition | Status | File |
|------|-----------|:------:|------|
| Interpolatory Model Reduction | Given Σ: (A,B,C,D), find Σ̂ of order r such that Ĥ(σᵢ)=H(σᵢ) at selected σᵢ | Complete | `include/interpolatory_reduction.h` |
| State-Space Quadruple | (A, B, C, D) LTI system representation | Complete | `include/interpolatory_reduction.h` |
| Transfer Function | H(s)=C(sI−A)⁻¹B+D | Complete | `include/interpolatory_reduction.h` |
| Moment (k-th at σ) | ηₖ(σ)=C(σI−A)⁻⁽ᵏ⁺¹⁾B | Complete | `include/moment_matching.h` |
| Markov Parameters (σ=∞) | M₀=D, Mₖ=CAᵏ⁻¹B for k≥1 | Complete | `include/moment_matching.h` |
| Krylov Subspace | Kₖ(A,b)=span{b,Ab,…,Aᵏ⁻¹b} | Complete | `include/krylov_reduction.h` |
| Rational Krylov Subspace | Kₖ((σI−A)⁻¹,(σI−A)⁻¹b) | Complete | `include/krylov_reduction.h` |
| Projection-Based Reduction | Â=WᵀAV, B̂=WᵀB, Ĉ=CV | Complete | `include/interpolatory_reduction.h` |
| Petrov-Galerkin Condition | WᵀV = I | Complete | `include/interpolatory_reduction.h` |
| H₂ Norm | ‖H‖²=(1/2π)∫|H(iω)|²dω | Complete | `include/irka.h` |
| Tangential Interpolation | r̂ᵢᵀH(σᵢ)=r̂ᵢᵀĤ(σᵢ) (MIMO) | Complete | `include/tangential_interpolation.h` |
| Loewner Matrix | L_{ij}=(vᵢ−wⱼ)/(σᵢ−μⱼ) | Complete | `include/rational_interpolation.h` |
| IRKA | Iterative Rational Krylov Algorithm | Complete | `include/irka.h` |

## L2: Core Concepts (Complete)

| Concept | Content | Status |
|---------|---------|:------:|
| Padé Approximation | Moment matching at σ=∞ via Krylov subspace | Complete |
| Multipoint Padé | Moment matching at multiple finite σᵢ | Complete |
| One-Sided Projection | Galerkin: W=V, matches k moments | Complete |
| Two-Sided Projection | Petrov-Galerkin: W≠V, matches 2k moments | Complete |
| Moment Matching = Interpolation | H⁽ʲ⁾(σ)=Ĥ⁽ʲ⁾(σ) ⇔ η₀..ηⱼ match | Complete |
| Sylvester Equation | AV−VÂ−BB̂ᵀ=0 for moment matching | Complete |
| H₂ Optimality | Ĥ minimizes ‖H−Ĥ‖_{H₂} | Complete |
| Wilson Conditions | Ĥ(−λ̂ᵢ)=H(−λ̂ᵢ), Ĥ'(−λ̂ᵢ)=H'(−λ̂ᵢ) | Complete |
| Mirror Image | σᵢ ← −λ̂ᵢ (poles reflected across imaginary axis) | Complete |
| Tangential Directions | r̂, ℓ̂ select input/output subspaces for MIMO | Complete |

## L3: Mathematical Structures (Complete)

| Structure | Description | File |
|-----------|-------------|------|
| Matrix (column-major) | Dense real matrix with rows×cols | `include/interpolatory_reduction.h` |
| StateSpace | Record: A(n×n), B(n×m), C(p×n), D(p×m) | `include/interpolatory_reduction.h` |
| ReducedModel | Record: Ar, Br, Cr, Dr + V, W | `include/interpolatory_reduction.h` |
| InterpConfig | Shifts array + multiplicities | `include/interpolatory_reduction.h` |
| IrkaConfig | IRKA parameters (max_iter, tol, restart) | `include/irka.h` |
| TangentialData | r_hat (m×k), l_hat (p×k) tangent directions | `include/tangential_interpolation.h` |
| Hessenberg Form | Upper Hessenberg from Arnoldi: Avₖ=Σh_{i,k}vᵢ | `src/krylov_reduction.c` |
| Tridiagonal Form | From Lanczos: AVₖ=VₖTₖ+βvₖ₊₁eₖᵀ | `src/krylov_reduction.c` |
| Barycentric Weights | wᵢ=1/Π_{j≠i}(σᵢ−σⱼ) | `src/rational_interpolation.c` |
| Newton Divided Differences | Table for Hermite interpolation | `src/rational_interpolation.c` |

## L4: Fundamental Theorems (Complete)

| Theorem | Statement | Verification |
|---------|-----------|:------------:|
| **Grimme (1997)** | V=Kₖ((σI−A)⁻¹,(σI−A)⁻¹B) ⇒ Ĥ matches k moments at σ | C: `src/moment_matching.c`, Lean: `src/interpolatory_reduction.lean` |
| **Villemagne & Skelton (1987)** | Two-sided matches 2r moments vs r for one-sided | C: `src/interpolatory_reduction.c`, Lean: `src/interpolatory_reduction.lean` |
| **Moment = Interpolation** | η̂₀..η̂ₖ match ⇔ Ĥ⁽⁰⁾..Ĥ⁽ᵏ⁾ match at σ | C: `src/moment_matching.c`, Lean: `src/interpolatory_reduction.lean` |
| **Wilson (1970)** | H₂-optimal ⇔ Ĥ interpolates H, H' at mirror images | C: `src/irka.c`, Lean: `src/interpolatory_reduction.lean` |
| **Gugercin-Antoulas-Beattie (2008)** | IRKA fixed points satisfy Wilson conditions | C: `src/irka.c` |
| **Loewner Realization (Mayo-Antoulas 2007)** | rank(L)=k ⇒ ∃ order-k realization interpolating all data | C: `src/rational_interpolation.c`, Lean: `src/interpolatory_reduction.lean` |
| **Invariant Subspace** | V is A-invariant ⇒ exact reduction (zero error) | Lean: `src/interpolatory_reduction.lean` |

## L5: Algorithms/Methods (Complete)

| Algorithm | Complexity | File |
|-----------|-----------|------|
| Modified Gram-Schmidt Arnoldi | O(k²n) | `src/krylov_reduction.c` |
| Rational Arnoldi (single shift) | O(k·n³) | `src/krylov_reduction.c` |
| Multi-Shift Rational Krylov | O(K·n³) | `src/krylov_reduction.c` |
| Non-Symmetric Lanczos | O(k·n²) | `src/krylov_reduction.c` |
| Block Arnoldi (MIMO) | O(k·m·n²) | `src/krylov_reduction.c` |
| One-Sided SISO Interpolatory Reduction | O(r·n²) | `src/interpolatory_reduction.c` |
| Two-Sided Interpolatory Reduction | O(r·n²) | `src/interpolatory_reduction.c` |
| IRKA (One-Sided) | O(iter·r·n²) | `src/irka.c` |
| IRKA (Two-Sided) | O(iter·r·n²) | `src/irka.c` |
| Tangential IRKA (MIMO) | O(iter·r·n²) | `src/tangential_interpolation.c` |
| Ho-Kalman Partial Realization | O(k³) | `src/moment_matching.c` |
| Lagrange/Barycentric Interpolation | O(n) eval | `src/rational_interpolation.c` |
| Hermite Interpolation | O(N²) | `src/rational_interpolation.c` |
| Vector Fitting (SK Iteration) | O(iter·N) | `src/rational_interpolation.c` |

## L6: Canonical Problems (Complete)

| Problem | Example File |
|---------|-------------|
| RLC Bandpass Filter Reduction (SISO) | `examples/example_siso_model_reduction.c` |
| Building Model H₂-Optimal Reduction | `examples/example_irka_optimization.c` |
| 2-DOF Mechanical System (MIMO) | `examples/example_mimo_model_reduction.c` |

## L7: Applications (Partial+)

| Application | Status | Description |
|-------------|:------:|-------------|
| VLSI Circuit Simulation | Complete | RLC network reduction (example1 demonstrates) |
| Structural Dynamics | Complete | Building model H₂-optimal reduction (example2) |
| Control System Design | Complete | MIMO tangential reduction (example3) |

## L8: Advanced Topics (Partial+)

| Topic | Status | File |
|-------|:------:|------|
| H₂-Optimal Model Reduction (IRKA) | Complete | `src/irka.c` |
| Data-Driven Loewner Framework | Complete | `src/rational_interpolation.c` |
| Tangential Interpolation (MIMO) | Complete | `src/tangential_interpolation.c` |

## L9: Research Frontiers (Partial)

| Topic | Status | Notes |
|-------|:------:|-------|
| Nonlinear Interpolatory MOR | Documented | Quadratic-bilinear systems, TPWL |
| Parametric MOR | Documented | pMOR via matrix interpolation |
| Machine Learning + Interpolation | Documented | Neural network-based shift selection |
