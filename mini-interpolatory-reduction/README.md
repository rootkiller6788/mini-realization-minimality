# mini-interpolatory-reduction — Knowledge Coverage Report

## Module Status: COMPLETE ✅

- L1-L6: Complete
- L7: Partial+ (3 applications: VLSI circuit simulation, structural dynamics, control system design)
- L8: Partial+ (3 advanced topics: H₂-optimal IRKA, Loewner framework, tangential interpolation)
- L9: Partial (documented, not implemented)

---

## 九层知识覆盖

| Level | 名称 | 覆盖 | 条目 |
|-------|------|:----:|------|
| **L1** | Definitions | Complete | StateSpace, ReducedModel, Moment, Krylov subspace, H₂ norm, tangential interpolation, Loewner, IRKA, Projection, Petrov-Galerkin (13 definitions) |
| **L2** | Core Concepts | Complete | Padé approximation, multipoint Padé, one-sided/two-sided projection, Sylvester equation connection, H₂ optimality, Wilson conditions, mirror image, tangential directions |
| **L3** | Mathematical Structures | Complete | Matrix (col-major), StateSpace quadruple, ReducedModel, Hessenberg, tridiagonal, barycentric weights, Newton divided differences, block Hessenberg |
| **L4** | Fundamental Theorems | Complete | Grimme (1997), Villemagne-Skelton (1987), Moment=Interpolation, Wilson (1970), Gugercin-Antoulas-Beattie (2008), Loewner Realization, Invariant Subspace |
| **L5** | Algorithms/Methods | Complete | MGS Arnoldi, Rational Arnoldi, Multi-shift RK, Lanczos, Block Arnoldi, IRKA (1-sided/2-sided), Tangential IRKA, Ho-Kalman, Lagrange/Barycentric, Hermite, Vector Fitting, Sylvester residual (14 algorithms) |
| **L6** | Canonical Problems | Complete | RLC bandpass filter, building model, 2-DOF mechanical system (3 examples) |
| **L7** | Applications | Partial+ | VLSI circuit simulation, structural dynamics, control system design |
| **L8** | Advanced Topics | Partial+ | H₂-optimal reduction (IRKA), Loewner framework, tangential interpolation for MIMO |
| **L9** | Research Frontiers | Partial | Documented: nonlinear MOR, parametric MOR, ML+interpolation |

---

## 核心定义

| 定义 | 类型 | 文件 |
|------|------|------|
| StateSpace | typedef struct | include/interpolatory_reduction.h |
| ReducedModel | typedef struct | include/interpolatory_reduction.h |
| Matrix | typedef struct | include/interpolatory_reduction.h |
| InterpConfig | typedef struct | include/interpolatory_reduction.h |
| IrkaConfig | typedef struct | include/irka.h |
| TangentialData | typedef struct | include/tangential_interpolation.h |
| Moment (k-th at σ) | function | include/moment_matching.h |
| Krylov Subspace | function | include/krylov_reduction.h |

---

## 核心定理

| 定理 | 实现 | 来源 |
|------|:----:|------|
| **Grimme's Theorem**: Rational Krylov projection matches k moments at σ | src/moment_matching.c, src/krylov_reduction.c | Grimme (PhD thesis, UIUC, 1997) |
| **Villemagne-Skelton**: Two-sided matches 2r moments vs r for one-sided | src/interpolatory_reduction.c | Villemagne & Skelton (Int. J. Control, 1987) |
| **Moment = Interpolation**: H⁽ʲ⁾(σ)=Ĥ⁽ʲ⁾(σ) ⇔ η₀..ηⱼ match | src/moment_matching.c | Antoulas §11 |
| **Wilson H₂ Conditions**: Ĥ(−λ̂ᵢ)=H(−λ̂ᵢ), Ĥ'(−λ̂ᵢ)=H'(−λ̂ᵢ) | src/irka.c | Wilson (Proc. IEE, 1970) |
| **GAB Theorem**: IRKA fixed points satisfy Wilson conditions | src/irka.c | Gugercin, Antoulas, Beattie (SIMAX, 2008) |
| **Loewner Realization**: rank(L)=k ⇒ ∃ order-k minimal realization | src/rational_interpolation.c | Mayo & Antoulas (2007) |
| **Invariant Subspace**: V A-invariant ⇒ exact reduction (zero error) | src/interpolatory_reduction.lean | Standard |

---

## 核心算法

| 算法 | 复杂度 | 文件 |
|------|--------|------|
| Modified Gram-Schmidt Arnoldi | O(k²n) | src/krylov_reduction.c |
| Rational Arnoldi (single shift) | O(kn³) | src/krylov_reduction.c |
| Multi-Shift Rational Krylov | O(Kn³) | src/krylov_reduction.c |
| Non-Symmetric Lanczos | O(kn²) | src/krylov_reduction.c |
| Block Arnoldi (MIMO) | O(k·m·n²) | src/krylov_reduction.c |
| One-Sided SISO Reduction | O(rn²) | src/interpolatory_reduction.c |
| Two-Sided Reduction | O(rn²) | src/interpolatory_reduction.c |
| IRKA (One-Sided) | O(iter·rn²) | src/irka.c |
| IRKA (Two-Sided) | O(iter·rn²) | src/irka.c |
| Tangential IRKA (MIMO) | O(iter·rn²) | src/tangential_interpolation.c |
| Ho-Kalman Partial Realization | O(k³) | src/moment_matching.c |
| Lagrange/Barycentric Interpolation | O(n) | src/rational_interpolation.c |
| Hermite Interpolation | O(N²) | src/rational_interpolation.c |
| Vector Fitting (SK Iteration) | O(iter·N) | src/rational_interpolation.c |

---

## 经典问题

| 问题 | 示例文件 |
|------|---------|
| RLC Bandpass Filter (4th→2nd order) | examples/example_siso_model_reduction.c |
| Building Model IRKA (6th→2nd order) | examples/example_irka_optimization.c |
| 2-DOF Mechanical System MIMO (4th→2nd order) | examples/example_mimo_model_reduction.c |

---

## 九校课程映射

| 学校 | 课程 | 覆盖内容 |
|------|------|---------|
| **MIT** | 6.241/6.242 Dynamic Systems & Control | Krylov MOR, H₂/H∞ design |
| **Stanford** | AA203, CME 302 | Data-driven modeling, Krylov methods |
| **Berkeley** | Math 221 | Arnoldi/Lanczos iterations |
| **CMU** | 24-771 Linear Control | MOR fundamentals |
| **Princeton** | MAE 546 | Optimal control, reduction |
| **Caltech** | CDS 110 | State-space methods |
| **Cambridge** | 4F12 | System identification/realization |
| **Oxford** | Numerical Analysis | Rational interpolation |
| **ETH** | 227-0225 Model Order Reduction | Full MOR pipeline |

---

## 编译与测试

```bash
make          # 编译库
make test     # 运行 20 个 assert-based 测试
make examples # 编译所有示例
```

---

## 文件统计

| 类别 | 文件数 | 行数 |
|------|:------:|------|
| include/ | 6 | 1,426 |
| src/ (.c) | 6 | 4,052 |
| src/ (.lean) | 1 | 170 |
| tests/ | 1 | 490 |
| examples/ | 3 | 450 |
| docs/ | 5 | 300 |
| **总计 (include/ + src/)** | **13** | **5,648** ≥ 3,000 ✅ |
