# Mini Realization & Minimality（迷你实现与最小性）

**从零开始、零依赖的 C 语言实现**，涵盖线性动力系统的实现理论和模型降阶（MOR）。每个模块对应 MIT（及其他顶尖大学）的一门或多门课程，将教材中的定理与公式转化为可运行的 C 代码，实现理论与实践的桥接。

## 子模块总览

| 子模块 | 主题 | 参考课程 |
|--------|------|----------|
| [mini-minimal-realization](mini-minimal-realization/) | 能控性与能观性分析、Kalman 典范分解、Ho-Kalman 算法、平衡实现、状态空间模型 | MIT 6.241J, MIT 6.242 |
| [mini-balance-truncation](mini-balance-truncation/) | 能控/能观 Gramian 矩阵、Lyapunov 方程求解器、Hankel 奇异值、平衡截断法、误差界 | MIT 6.241J, Stanford CME 345 |
| [mini-hankel-norm-approximation](mini-hankel-norm-approximation/) | Hankel 算子、Hankel 矩阵、Nehari 问题、AAK 定理、Glover 最优 Hankel 范数逼近 | MIT 6.241J, Stanford CME 345 |
| [mini-krylov-subspace-method](mini-krylov-subspace-method/) | Arnoldi 迭代、Lanczos 迭代、有理 Krylov 方法、Krylov-Lyapunov 求解器、矩匹配、投影降阶 | MIT 18.335, Stanford CME 345 |
| [mini-model-order-reduction](mini-model-order-reduction/) | 平衡截断、Krylov 子空间降阶、模态截断、奇异摄动逼近、POD 降阶（统一框架）| MIT 6.241J, Stanford CME 345 |
| [mini-interpolatory-reduction](mini-interpolatory-reduction/) | 矩匹配理论、有理插值、切向插值、IRKA（迭代有理 Krylov 算法）、H₂ 最优降阶 | MIT 18.335, Virginia Tech AOE 5984 |
| [mini-pod-based-reduction](mini-pod-based-reduction/) | 本征正交分解（POD）、快照采集、POD-Galerkin 投影、DEIM（离散经验插值法）、降阶模型构建 | MIT 18.336, Stanford CME 345 |
| [mini-structure-preserving-reduction](mini-structure-preserving-reduction/) | Lagrangian 系统、无源性保持降阶、端口-Hamilton 系统、对称性保持投影方法 | MIT 6.241J, ETH 控制理论 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`demos/`、`tests/`
- **理论到代码的映射** — 每个模块将教材定理（AAK、Glover、Kalman、Lyapunov）映射为数值实现
- **实用演示程序** — 降阶控制器、ROM 验证、误差界计算、频响对比

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-minimal-realization
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-realization-minimality/
├── mini-minimal-realization/         # 最小实现与 Kalman 分解
├── mini-balance-truncation/          # 平衡截断法（含 Gramian 矩阵与误差界）
├── mini-hankel-norm-approximation/   # 最优 Hankel 范数逼近（Glover 1984）
├── mini-krylov-subspace-method/      # Arnoldi、Lanczos 及有理 Krylov 方法
├── mini-model-order-reduction/       # 统一 MOR 框架（平衡、Krylov、模态、POD）
├── mini-interpolatory-reduction/     # 矩匹配、IRKA 与 H₂ 最优降阶
├── mini-pod-based-reduction/         # POD 快照法、Galerkin 投影与 DEIM
└── mini-structure-preserving-reduction/ # Lagrangian、端口-Hamilton 与无源性保持降阶
```

## 许可证

MIT
