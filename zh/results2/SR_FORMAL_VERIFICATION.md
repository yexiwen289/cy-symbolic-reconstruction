# 新路线形式化验证：系数域锚定求解的机器可检验证明

本目录记录对**新路线（系数域锚定求解）**的形式化验证，学术佐证规格对齐旧路线的
`x18_symbolic_proof.py`。核心升级：把 `sr_coefficient_solver.py`（mpmath 数值版，
整数性为数值近整数 1.7e-36）升级为 `sr_exact_solver.py`（**纯 Fraction 精确版**），
得到构造性整数证明，彻底消除精度墙。

## 一、精确版求解器（`sr_exact_solver.py`）

| 项 | 值 |
|---|---|
| target | `x18_exact.yukawa111(18)` 的 Fraction 系数（172 项，分母全为 1） |
| 锚定矩阵 A | 整数矩阵，元素由 a³/(a/m)³ 等比结构锁定 |
| 求解 | Fraction 高斯-约当消元，零浮点、零 dps 参数 |
| 未知量 | 120（j+k≤15） |
| 构造性整数 | **120/120 分母为 1**（不是数值近整数） |
| 与权威表 | **92/92 `Fraction == int` 精确相等** |
| 与 Möbius 反演 | 逐项精确相等，失配 0 |
| 耗时 | 约 22 秒 |

## 二、形式化验证套件（`sr_formal_verification.py`，7/7 PASS）

| 层 | 验证内容 | 方法 | 结果 |
|---|---|---|---|
| L1 | 锚定矩阵逆 = Möbius 反演矩阵 | sympy Rational，21×21，A·M=M·A=I | PASS |
| L2 | Lambert 等比结构恒等式 | sympy 符号提取 [q1^j q2^k] 系数，21 行 | PASS，失配 0 |
| L3 | 锚定矩阵可逆性 | Fraction 精确：下三角、对角元 j³、非奇异 | PASS |
| L4 | 构造性整数证明 | Fraction 求解，分母全为 1，零浮点 | PASS，0/120 非整数 |
| L5 | 三路交叉精确相等 | 线性解 = Möbius = 权威 92 数表 | PASS，92/92 |
| L6 | 有限域 CRT 一致性 | 7 个真素数下独立解 A n≡c (mod p)，147 次比对 | PASS，失配 0 |
| L7 | target 独立性审计 | 源码无 instanton/mobius 依赖 + 运行时 monkeypatch | PASS |

复现：`python sr_exact_solver.py` 与 `python sr_formal_verification.py`（约 90 秒）。

## 三、学术意义

1. **A⁻¹ = Möbius 反演矩阵是符号证明的**（L1），不是数值巧合——"解锚定线性系统 ≡ Möbius 反演"有严格代数依据。
2. **整数性是构造性的**（L4）：Fraction 分母恒为 1，而非 mpmath 的 1.7e-36 近整数。精度墙被确认为表示问题——换用 Fraction 后，double 的 12 项失败与 80 dps 需求全部消失。
3. **三路独立交叉**（L5）：纯 GKZ target 的线性解、Möbius 反演、权威数表三者精确相等。
4. **target 独立性经运行时证明**（L7）：monkeypatch 掉反演函数后 y111 仍正确生成，坐实 target 不含瞬子数输入。

## 四、诚实边界

- L1/L2 证明的是求解机制正确（等价性与结构恒等式），不说明 GKZ 转写无误。
- 精确版与 Möbius 反演数学等价，不是新物理公式；贡献是方法论定位升级（回放机→求解器）与构造性整数证书。
- 仍是反演机：y111 来自 GKZ 数据，几何与方法均已知。
- 机器证据：`SR_FORMAL_VERIFICATION.json`、`SR_COEFFICIENT_SOLVER.json`。
