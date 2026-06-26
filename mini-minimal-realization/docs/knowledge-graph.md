# Knowledge Graph: Minimal Realization

## L1 — Definitions
- **State-space realization**: Matrices (A,B,C,D) representing I/O behavior: G(s)=C(sI-A)^(-1)B+D
- **Minimal realization**: State-space realization with smallest possible state dimension
- **McMillan degree**: Order of minimal realization (=rank of Hankel matrix)
- **Markov parameters**: h_k = C A^(k-1) B (for k≥1), h_0 = D
- **Transfer function**: G(s) = num(s)/den(s) for SISO
- **Similarity transformation**: T such that (A',B',C') = (TAT^(-1),TB,CT^(-1))
- **Hankel matrix**: H_ij = h_(i+j-1)
- **Gramian**: Solution to Lyapunov equation quantifying controllability/observability energy

## L2 — Core Concepts
- **Controllability**: Ability to steer state to any target in finite time
- **Observability**: Ability to reconstruct initial state from output measurements
- **Kalman rank condition**: C=[B,AB,...,A^(n-1)B] has rank n ⇔ controllable
- **PBH test**: rank([λI-A B])=n for all λ ⇔ controllable
- **Duality**: (A,B) controllable ⇔ (A^T,B^T) observable
- **Stabilizability**: Uncontrollable modes must be stable
- **Detectability**: Unobservable modes must be stable
- **Hankel singular values**: σ_i = √λ_i(W_c W_o), quantifies state importance
- **Balanced realization**: W_c = W_o = diag(σ_i)
- **Model order reduction**: Removing states with small HSVs

## L3 — Mathematical Structures
- **State-space model (A,B,C,D)**: Continuous-time LTI ẋ=Ax+Bu, y=Cx+Du
- **Controllability matrix C**: n × n·m
- **Observability matrix O**: n·p × n
- **Block-Hankel matrix**: H_ij = C A^(i+j-2) B
- **Controllability Gramian W_c**: A W_c + W_c A^T + B B^T = 0
- **Observability Gramian W_o**: A^T W_o + W_o A + C^T C = 0
- **Companion matrix**: Controller canonical form for SISO
- **Lyapunov equation**: A P + P A^T + Q = 0
- **Kronecker product**: A⊗B for vectorization

## L4 — Fundamental Laws
- **Kalman's theorem (1963)**: Minimal ⇔ controllable + observable
- **Gilbert's theorem (1963)**: Any two minimal realizations are similarity-equivalent
- **Ho-Kalman theorem (1966)**: Realization exists ⇔ Hankel matrix has finite rank
- **Moore's theorem (1981)**: Balanced truncation preserves stability
- **Glover's theorem (1984)**: ‖G-G_r‖_∞ ≤ 2 Σ_(i=r+1)^n σ_i
- **Kronecker invariants**: Controllability/observability indices are invariant

## L5 — Algorithms/Methods
- Kalman decomposition via subspace intersection
- Ho-Kalman realization from Markov parameters
- ERA (Eigensystem Realization Algorithm) for noisy data
- Square-root balanced realization (Laub et al.)
- Balanced truncation for model order reduction
- Leverrier-Faddeev for transfer function computation
- QR algorithm for eigenvalue computation
- Lyapunov equation via Kronecker product
- Gaussian elimination with partial pivoting for rank

## L6 — Canonical Problems
- Spring-mass-damper → 2nd-order minimal realization
- DC motor → 2nd-order with Ho-Kalman verification
- RLC circuit → balanced truncation demonstration
- Quadcopter pitch axis → non-minimal to minimal reduction
- Parallel oscillators → unobservable mode detection
- Integrator chain → controllability/observability testing

## L7 — Applications
- **Aerospace**: Quadcopter attitude control (pitch dynamics)
- **Automotive**: DC motor servo control (Toyota throttle actuator)
- **Electronics**: RLC circuit (Tesla power electronics filtering)
- **Robotics**: Joint-level dynamics modeling (spaceX robotic arm)
- **Process control**: Reduced-order models for MPC (supplier chemical plants)

## L8 — Advanced Topics
- Balanced truncation with H∞ error bounds
- ERA for stochastic system identification
- Hankel norm approximation (Glover optimal)
- Time-varying realization theory
- Positive real (passive) realization for circuit synthesis

## L9 — Research Frontiers
- Large-scale model reduction (Proper Orthogonal Decomposition)
- Machine learning for system identification (neural ODEs)
- Quantum control realization
- Nonlinear balanced truncation
- Data-driven realization (Dynamic Mode Decomposition)
