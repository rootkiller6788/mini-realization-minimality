# Course Alignment — mini-model-order-reduction

## Nine-School Curriculum Mapping

### MIT
**6.241 Dynamic Systems & Control**
- State-space representations [matched: LTISystem, DTLTISystem]
- Controllability and observability [matched: mor_is_controllable, mor_is_observable]
- Lyapunov equations and Gramians [matched: mor_gramian_*]
- Balanced realizations [matched: mor_balance]
- Model reduction via balanced truncation [matched: mor_balanced_truncation]

**6.842 Advanced Complexity Theory**
- N/A (computation theory, not control)

### Stanford
**CMX 310 Model Reduction (formerly CME 345)**
- SVD-based methods [matched: mor_svd, mor_pod_svd]
- Proper Orthogonal Decomposition [matched: mor_pod_snapshots]
- Balanced truncation [matched: mor_balance, mor_balanced_truncation]
- Krylov subspace methods [matched: mor_arnoldi_block]
- Rational interpolation / IRKA [matched: mor_rational_arnoldi, mor_irka]
- Error bounds and analysis [matched: mor_hinf_error_bound, mor_h2_error_bound]

### Berkeley
**CS271 / ME233 Advanced Control**
- Linear quadratic regulation foundations [prerequisite]
- Gramian-based reduction [matched: mor_gramian_*]
- H-infinity control theory [related: mor_hinf_norm]

### CMU
**24-774 Control of Large-Scale Systems**
- POD-Galerkin reduction [matched: mor_pod_galerkin]
- Snapshot-based methods [matched: mor_generate_impulse_snapshots]
- Balanced POD [matched: mor_balanced_pod]
- Frequency-weighted reduction [matched: mor_frequency_weighted_bt]

### Princeton
**COS 551 Advanced Topics in Control Theory**
- H-2 optimal model reduction [matched: mor_irka]
- Moment matching theory [matched: mor_verify_moment_matching]
- Rational Krylov methods [matched: mor_rational_arnoldi]

### Caltech
**CDS 110 Introduction to Control Theory**
- Modal analysis [matched: mor_eigen_decompose, mor_modal_truncation]
- Time-scale separation [matched: mor_timescale_separation]
- Singular perturbation [matched: mor_singular_perturbation]
- Stability analysis [matched: mor_is_stable]

### Cambridge
**Part II Control Theory**
- Hankel operators and singular values [matched: HankelSingularValues]
- Balanced realizations [matched: BalancedRealization]
- Model approximation theory [matched: mor_hinf_error_bound]
- Cross Gramian [matched: mor_cross_gramian]

### Oxford
**Advanced Control Theory**
- Structure-preserving reduction [matched: mor_second_order_modal]
- Frequency-domain methods [matched: mor_freq_response]
- Parametric MOR [matched: mor_pod_grassmann_interp]

### ETH Zurich
**227-0432 Model Order Reduction**
- Comprehensive MOR survey [matched: all methods]
- Krylov subspace techniques [matched: mor_krylov.*]
- POD and SVD methods [matched: mor_pod.*]
- Balanced truncation variants [matched: mor_balanced.*]
- Modal and singular perturbation [matched: mor_modal.*]

## Key Textbooks Covered
- Antoulas, "Approximation of Large-Scale Dynamical Systems" (SIAM 2005)
- Zhou, Doyle, Glover, "Robust and Optimal Control" (1996)
- Kokotovic, Khalil, O'Reilly, "Singular Perturbation Methods" (SIAM 1999)
- Holmes, Lumley, Berkooz, "Turbulence, Coherent Structures..." (Cambridge 1996)
