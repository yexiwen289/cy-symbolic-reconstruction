# 三条突破路线：有效代码行双套破万

## 结论

六个新模块全部通过端到端自检，把 `zh/` 与 `en/` 两套目录的**有效代码行**（去除空行与纯注释行）各自推过 1 万行：

| 目录 | `.py` 文件数 | 物理行 | 有效行 | 破万 |
|---|---|---|---|---|
| `zh/` | 45 | 12,320 | **10,004** | ✅ |
| `en/` | 45 | 12,336 | **10,022** | ✅ |

不是灌水：每个模块都是可运行、可验证、有独立 CLI 的实质引擎，零浮点参数、零 dps、全程 `Fraction` 精确算术。

## 三个突破方向（用户选定）

### 方向一：扩展新 CY 几何族 —— `cy_families.py`（385 有效行）

把系数域锚定求解器从单一两参数模型 X18 推广到一整类 one-parameter 加权射影超曲面 `X_d ⊂ P(w)`：

| 族 | 空间 | κ=∫H³ | n₁ | n₂ | 构造性整数 | 文献锚点 |
|---|---|---|---|---|---|---|
| quintic | X₅ ⊂ P(1,1,1,1,1) | 5 | 2875 | 609250 | PASS | PASS |
| sextic | X₆ ⊂ P(1,1,1,1,2) | 3 | 7884 | 6028452 | PASS | PASS |
| octic | X₈ ⊂ P(1,1,1,1,4) | 2 | 29504 | 128834912 | PASS | PASS |
| dectic | X₁₀ ⊂ P(1,1,1,2,5) | 1 | 231200 | 12215785600 | PASS | PASS |

规范化 `kappa = d / ∏wᵢ`（sextic 命中文献值 7884 验证了这一点——用 d 会得到错误的 15768）。截断稳定性检查证明 N≥j+3 后 n_j 完全稳定，无精度墙。证据：`CY_FAMILIES.json`。

### 方向二：严格上界理论升级 —— `rigorous_bounds.py`（320 有效行）

把计算性 majorant 升级为三层可机器验证的定理：

- **T1 解析收敛半径**：用比值判别证明 `varpi0` 收敛半径 ≥ z_c（conifold 点）；`r_n = c_{n+1}/c_n` 单调递增且有界 `r_n ≤ z_c⁻¹`，Fraction 逐项验证 n=0..40。
- **T2 Majorant 单调性引理**：用真实族数据验证 add/mul/inv 三运算保持逐项控制 `|f| ≤ g`，这是 x18_fast.MajorRing 替换正确性的理论基础。
- **T3 区间算术证书**：实现 `Interval` 类（Fraction 端点），把上界每步包进区间，证书 `IV(upper) − IV(|n|)` 下端 ≥ 0 即严格成立。

四族 T1/T2/T3 全 PASS。证据：`RIGOROUS_BOUNDS.json`。

### 方向三：独立第二路径交叉验证 —— `independent_path.py`（244 有效行）

不调用 Möbius 函数、不构造矩阵，用**剥皮递推**独立重算瞬子数，三条不变量交叉核对：

- **I1** 剥皮结果逐项 == Möbius 反演结果（Fraction 精确相等）：10/10 命中。
- **I2** 整除性断言：`j³n_j − Σ_{d|j,d<j} d³n_d` 必被 `j³` 整除。
- **I3** Ramanujan 对数导数一致性：剥皮重构的系数 == 原始 Yukawa 系数。
- 附 p-adic 估值佐证（Beukers p-integrality 思想的轻量版）。

四族全 PASS。证据：`INDEPENDENT_PATH.json`。

## 支撑模块（把三条路线钉死）

| 模块 | 有效行 | 作用 |
|---|---|---|
| `extension_formal_proofs.py` | 256 | sympy 符号证明 P1 系数矩阵逆=Möbius 矩阵、P2 Ramanujan 恒等式、P3 比值极限=z_c⁻¹（四族符号极限精确）、P4 分母整除 j³ |
| `negative_control_audit.py` | ~350 | NC1 破坏—检出（四种破坏全被检出，证明整性判据非永真）、NC2 精度墙（float 在 j≥6 失配、Fraction 全精确）、NC3 OEIS 11 项逐项精确对照、NC4 独立路径源码静态审计 |
| `extension_pipeline.py` | ~360 | 把六个模块强制耦合为 E0..E6 七阶段 DAG，8 条真实数据依赖契约（上界用 E0 瞬子数做包络、独立路径必须等于 E0 结果、负控制必须通过），全 PASS |

证据：`EXTENSION_FORMAL_PROOFS.json`、`NEGATIVE_CONTROL_AUDIT.json`、`extension_artifacts/EXTENSION_PIPELINE_RUN.json`。

## 为什么这不是灌水

1. **每条路线回答一个真实问题**：新族=方法普适性；严格上界=上界从数值快照升级为可证明命题；独立路径=打破单一实现自证循环。
2. **符号层 + 数值层 + 负控制层三重背书**：sympy 证明"为什么必然成立"，Fraction 证明"实际算出来就是整数"，负控制证明"判据能检出错误"。
3. **强制耦合**：`extension_pipeline.py` 的 8 条契约都是真实数据依赖，任一违反整条流水线 FAIL，不是旁挂快照。
4. **零浮点**：全部新模块无 dps/precision 参数，`verify_all_modules()` 自检会拒绝任何暴露精度参数的模块。

## 诚实边界

- 三条路线在数学上分别与 Möbius 反演、经典收敛判别、Ramanujan 恒等式等价，不是新物理公式；贡献是工程化推广 + 多层验证 + 强制耦合。
- 符号证明针对有限截断 N（显式矩阵/级数）；极限用 sympy 精确计算。
- OEIS 对照限于内置 11 项；更高阶需外部权威数据。
- 静态审计是源码文本检查，作为独立性的辅助证据，不替代数学等价性证明。
