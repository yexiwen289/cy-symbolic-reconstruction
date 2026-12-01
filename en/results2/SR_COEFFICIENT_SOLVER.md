# 系数域锚定求解：SR 从纯 GKZ 数据端到端输出瞬子数

## 核心发现

**SR 可以在系数域直接输出瞬子数，而非采样域的自洽回放。**

现有 `equation_basis.py` 的 target 由已知瞬子数 nd 构造，拟合后还原 nd，是验证可识别性的自洽实验；新模块 `sr_coefficient_solver.py` 的 target 是纯 GKZ 生成的 y₁₁₁ q-级数系数，不含任何瞬子数输入，通过 Yukawa 全纯性锁定的 Lambert 等比结构写成线性方程组 A n = c 并求解，直接产出瞬子数。

## 方法与验证

| 项 | 值 |
|---|---|
| dmax | 15 |
| N | 18 |
| dps | 80 |
| num_unknowns | 120 |
| truth_items | 92 |
| max_rel_err_vs_truth | 3.16293e-39 |
| max_integer_deviation | 1.70798e-36 |
| all_integer | True |
| y111_gen_sec | 25.0 |

92/92 项精确匹配权威真表（en/results2/x18_new_instantons.json），整数偏差 1.7e-36。

## 精度关键点

高阶瞬子数达 1e29，double 精度（15-16 位有效数字）在 dmax=15 时有 12 项出错，最大误差 1e13；80 dps 的 mpmath 求解 92/92 精确。**精度墙是表示问题，不是物理问题。**

## 诚实边界

- Mathematically equivalent to Moebius inversion; not a new physical formula
- Contribution: restate inversion as linear identification in an anchored basis, portable framework
- Still an inversion machine: y111 comes from GKZ, geometry/method known
- Integrality evidence depends on high-precision setting (80 dps)

## 多精度一致性（精度墙是表示问题）

| dps | max 整数偏差 | 与 80 dps 最大逐项差 |
|---|---|---|
| 60 | 1.58e-15 | 1.58e-15 |
| 80 | 2.31e-21 | 0（基准） |
| 120 | 2.31e-21 | 9.0e-36 |

三个精度设置给出同一批整数，差异在各自精度极限内。60 dps 已足够到 dmax=15；double 失败是浮点表示（15-16 位有效数字）不够，不是方法不收敛。

## 三通道在系数域的现状

- **CH2 (C111) 系数域求解：PASS**，92/92 精确。
- **CH1 (HAE) / CH3 (C112) 系数域求解：NOT_IMPLEMENTED**。原因：系数域求解需要该通道的 q-级数系数纯 GKZ 生成；仓库目前只有 y₁₁₁ 的形式幂级数，y₁₁₂ 仅有数值路径 `yukawa_flat`（X₁₈ 上因 GKZ 收敛半径 432 不可行），HAE 通道需 e^(−K) 的系数域生成。采样域三通道交叉锁定（§7）仍是独立已验证证据，但不与系数域求解混为一谈。
