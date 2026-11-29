# 复合基锚定：从 Picard–Fuchs 数据重构 Calabi–Yau 模空间

论文：[中文版](PAPER.md) · [英文版](../en/PAPER.md) · [PDF 中](PAPER_ZH.pdf) · [PDF 英](../en/PAPER_EN.pdf)

**语言 / Language**：[中文版 README](README.md) · [English README](../en/README.md) · [全仓库双语对照 / full bilingual index](../LANGUAGE.md)

> **一句话定位**：方法是**反演机而非发现机**——输入已知 CY 的 PF/GKZ 数据，必然反演出其已知瞬子数。价值在于：对文献尚未算完的阶数，用可验证的流水线给出**新枚举**（不是新物理）；并用负面对照说明“高 R² ≠ 发现物理”。

## 核心方法

| 支柱 | 解决的问题 | 做法 |
|---|---|---|
| **I. 复合基锚定** | 大体积区 `Li_k(Q)≈Q`，同一瞬子块内特征近共线，条件数 `10⁶–10⁸`，自由回归产生 `10⁴–10⁸` 级伪系数 | 用**精确物理方程**锁定块内系数比，把多个共线特征压成单个复合基；待回归量只剩整数 GV 数，病态连续拟合变为良态整数识别 |
| **II. 形式幂级数流水线** | X₁₈ 上 GKZ 收敛半径 432、复数分支、高精度抵消导致数值路线失败 | 把 GKZ → 周期 → 镜像映射 → Yukawa → Möbius 反演整条链搬进 `ℚ[[q₁,q₂]]`：有理数精确运算，无收敛半径、无分支、无精度损失 |

锚定方程**不唯一**：HAE / 预势（目标 `e^(−K)`）、Yukawa 全纯性 + DVV（目标 `C₁₁₁`、`C₁₁₂`）都能独立锚定同一批整数。起作用的是“用精确方程锁共线特征”的机制，不是 HAE 本身。

## 主要结果

1. **X₈(1,1,2,2,2) 双参数几何重构**：从 PF 方程生成数据，Möbius 反演得 `n₀₁=4, n₁₀=n₁₁=640, n₂₀=10032, n₂₁=72224, n₃₀=288384`（与 CFKMP 表一致）。给出大体积区 `e^(−K)` 闭式，含交叉多重对数与 `u_R ImLi₂ + u_I ReLi₂` 轴子组合；度规各向异性，非对角 `g₁₂` 经典非零。KKLT 型势扫描得到稳定 AdS₄ 真空，交叉瞬子使势能上升约 3 个量级；此截断内无法 dS 抬升。

2. **X₁₈(1,1,1,6,9) 的 38 个新瞬子数**：文献表止于 `j+k≤7`（CFKMP 1994；Huang–Klemm 2015 亦止于 `d_E≤6`）。用形式幂级数推到 `j+k≤11`。21 个 Table 7.1 交叉锚点相对误差 `~10⁻⁴⁹`（max rel err = 0）；`n_{j,0}=540` 延续；60/120 dps 最大相对差 `4.59×10⁻³¹`；38 个新数全部为精确整数。**定位：新枚举，非新物理。**

3. **三通道交叉锁定**：CH1(HAE)、CH2(DVV `C₁₁₁`)、CH3(DVV `C₁₁₂`) 条件数约 `1.1–1.5`，整数偏差 `10⁻¹¹–10⁻⁹`，CH1↔CH2 最大相对差 `1.444×10⁻⁹`。去掉锁定（自由基）条件数 `3.82×10¹⁶`，系数达 `2.85×10⁸`，秩对齐最大相对跳变 `2.00`。图见 `paper_images/fig6.png`。

4. **关系搜索的负面报告**：常系数线性递推、P-递归/D-有限指纹、渐近指数律、对称性 `n_{j,k}=n_{k,j}` 全部失败；唯一严格成立的“方程”就是 Yukawa 定义本身经 Möbius 反演给出瞬子数。

## 验证协议

`verify_levels.py` 一键复现八级验证（约 25 秒），证据在 `results2/verification/`：

| 级别 | 内容 | 结果 |
|---|---|---|
| L0 | 代数与截断 | PASS |
| L1 | 整数性：66/66，`Fraction` 分母全为 1 | PASS |
| L2 | 文献锚点：9 个全中 | PASS |
| L3 | 样本外：HAD 误差 `1.09×10⁻¹¹`；自由基外推退化 `5.60×10⁶×` | PASS |
| L4 | 单一动力学对称性 `n_{j,k}=n_{j,j−k}`（X₁₈ 标记 NOT_IMPLEMENTED） | PASS |
| L5 | 截断扫描 N=8…14：单调检出、低阶零漂移 | PASS |
| L6 | 负面对照：自由基 `R²≈1` 却有 `10⁷` 伪系数、诱饵特征、75% 跳变 | PASS |
| L7 | 跨维一致性总判定 | PASS |

**已实现的 7 个维度全部 PASS**，另有 1 项（X₁₈ 单值对称性）显式标为 NOT_IMPLEMENTED 覆盖缺口，不计入 PASS 分子；其中构造性整数证明只有 `Fraction` 分母 `==1`（零浮点），锚定通道的近整数性是数值证据。

## 诚实边界

- 低阶真值来自 CFKMP 1994，与前向计算同源；证明的是“本流水线 = 文献/前向计算”，不是文献值的物理正确性。
- 未做 Coq/Lean 全推导形式化；`T₁–T₄` 系数抄录自 CFKMP 并用 sympy 交叉核验。
- X₁₈ 的 monodromy 对称性未实现，未伪造 PASS。
- “38 个新数”是文献空白区的**新枚举**；空白经文献核查，非穷尽性证明。
- CH3 与 CH2 同一方程、仅分量不同；真正独立的交叉锁定是 CH1↔CH2。

## 复现

环境：Python 3.11；依赖 `numpy / matplotlib / mpmath / sympy / reportlab / fonttools / cu2qu`。

```bash
cd zh
python x18_formal.py          # 镜像映射反演 + Yukawa + 低阶锚点自检
python x18_discover.py 11     # 推到 j+k<=11，输出 38 个新数
python x18_exact.py           # Fraction 零浮点整数性证明
python x18_symbolic_proof.py  # 10 个符号恒等式证明
python verify_levels.py       # 八级验证，约 25 秒
python relation_search.py # 关系搜索否定报告（66 个精确瞬子数，输出 JSON/Markdown 证据）
python portability_check.py # 条件性可移植性定理与三典型模型验证
python verify_paper_claims.py # 统一核验论文核心结论，输出 PASS/CONDITIONAL/EXTERNAL/FAIL 报告
python metric_reconstruct2.py # X₈ 度规、曲率、monodromy
python flux_scan3.py          # KKLT 真空扫描
python equation_basis.py      # 三通道锚定交叉锁定 + 自由基对照
```

## 文件导航

| 路径 | 内容 |
|---|---|
| `PAPER_ZH.md` / `PAPER_EN.md` | 论文正文（内容一致，语言不同） |
| `equation_basis.py` | 支柱 I：三种锚定通道、交叉锁定、自由基负面对照 |
| `x18_formal.py` / `x18_discover.py` / `x18_exact.py` / `x18_symbolic_proof.py` | 支柱 II：形式幂级数、新瞬子数、精确整数性、符号恒等式 |
| `symbolic_geometry2.py` / `metric_reconstruct2.py` | X₈ 的 HAE 复合基、度规、曲率、对称性 |
| `cy_periods.py` / `cy_periods2.py` | 单参数 Quintic 与双参数 X₈ 的 PF/Frobenius/镜像映射/Yukawa |
| `verify_levels.py` | 八级验证套件 |
| `flux_*.py` / `finalize_flux.py` | flux 势与 KKLT 真空扫描、有效性判定 |
| `results/REPORT.md` | 单参数结果报告 |
| `results2/PAPER.md` | 双参数 JHEP 草稿 |
| `results2/FLUX_RESULTS.md` | flux 真空与交叉瞬子对照 |
| `results2/EQUATION_ANCHOR_REPORT.md` | 锚定实验报告 |
| `results2/x18_new_instantons.json` / `X18_RIGOR.md` | 38 个新数及严格性说明 |
| `results2/verification/` | 八级验证机器证据 |
| `METHODOLOGY.md` / `DISCOVERY_JOURNEY.md` / `GENERALIZATION_BOUNDARY.md` / `NEW_PHYSICS_STRATEGY.md` | 方法论、发现历程、泛化边界、新物理战略备忘 |
