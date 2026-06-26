# Course Alignment: Minimal Realization

## MIT (6.241/6.242)
| Topic | MIT Chapter | Implementation |
|-------|-------------|----------------|
| Kalman rank condition | 6.241, Lec 11-12 | controllability_analysis.c |
| PBH test | 6.241, Lec 13 | is_controllable_pbh() |
| Observability | 6.241, Lec 14-15 | observability_analysis.c |
| Kalman decomposition | 6.241, Lec 16 | kalman_decomposition.c |
| Minimal realization | 6.241, Lec 17-18 | minimal_realization_core.c |
| Balanced truncation | 6.242, Lec 5-6 | balanced_realization.c |

## Stanford (AA203/AA215A)
| Topic | Course Section | Implementation |
|-------|---------------|----------------|
| Controllability Gramians | AA203 §6 | controllability_gramian() |
| Ho-Kalman algorithm | AA203 §9 | hankel_realization.c |
| ERA for system ID | AA203 §10 | era_siso() |
| Model order reduction | AA215A §4-5 | balanced_truncation() |

## ETH (227-0216/227-0220)
| Topic | Course Section | Implementation |
|-------|---------------|----------------|
| State-space models | 227-0216 §2 | state_space.c / state_space.h |
| Kalman decomposition | 227-0216 §5 | kalman_decompose() |
| Hankel singular values | 227-0220 §3 | hankel_singular_values() |
| Balanced realization | 227-0220 §4 | balanced_realization() |

## Caltech (CDS 110/210)
| Topic | Course Section | Implementation |
|-------|---------------|----------------|
| Reachability & controllability | CDS 110 §5.2 | controllability_matrix() |
| State reconstruction | CDS 110 §6.3 | state_reconstruct() |
| Geometric approach | CDS 210 §3 | kalman_decompose() |

## Cambridge (4F2/4F3)
| Topic | Course Section | Implementation |
|-------|---------------|----------------|
| Transfer function realization | 4F2 §3-4 | ss_to_tf_siso() |
| Minimality conditions | 4F2 §5 | is_minimal() |
| Balanced model reduction | 4F3 §4 | balanced_truncation() |
