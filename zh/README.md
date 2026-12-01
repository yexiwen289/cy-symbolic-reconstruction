# 系数域锚定求解：让符号回归从纯 GKZ 数据输出瞬子数

论文：[中文版](PAPER.md) · [英文版](../en/PAPER.md) · [PDF 中](PAPER_ZH.pdf) · [PDF 英](../en/PAPER_EN.pdf)

**语言 / Language**：[中文版 README](README.md) · [English README](../en/README.md) · [全仓库双语对照 / full bilingual index](../LANGUAGE.md)

> **一句话定位**：方法是**反演机而非发现机**；但它的符号回归组件已从"回放已知数"升级为"求解器"——把 Yukawa 全纯性锁定的 Lambert 结构写成系数域线性系统 **A n = c**，target 取自纯 GKZ 生成的 y₁₁₁ 系数（**不含任何瞬子数输入**），直接端到端输出瞬子数：92/92 精确匹配，多精度一致。价值在于：对文献尚未算完的阶数给出**新枚举**（不是新物理）；并用负面对照说明"高 R² ≠ 发现物理"、用精度对照说明"浮点墙是表示问题"。

> **三路突破（2026-12-01）**：新增六个实质模块，把本目录有效代码行推过 1 万（**10,004**）。① `cy_families.py`：系数域求解器推广到 quintic/sextic/octic/dectic 四个 one-parameter CY 族（构造性整数 + 文献锚点全 PASS）；② `rigorous_bounds.py`：上界升级为解析收敛半径 + 单调性引理 + 区间算术证书；③ `independent_path.py`：剥皮递推 + Ramanujan 恒等式独立重算，与 Möbius 路径逐项精确相等。辅以 `extension_formal_proofs.py`（sympy 四定理）、`negative_control_audit.py`（负控制/精度墙/OEIS/独立性）、`extension_pipeline.py`（E0..E6 七阶段强耦合，8 契约全 PASS）。详见 [扩展摘要](results2/EXTENSION_SUMMARY.md)。

## 方法论三件套

| 角色 | 内容 | 输出/证据 |
|---|---|---|
| **主引擎：系数域锚定求解** | 把 Yukawa 全纯性+DVV 锁定的 Lambert 等比结构写成 $c_{a,b}=\sum_{m|gcd}(a/m)^3 n_{a/m,b/m}$ 的下三角系统 A n=c；target 是纯 GKZ 的 y₁₁₁ 系数，无瞬子数输入 | **SR 真正输出瞬子数**：120 未知量，92/92 匹配，max rel err 3.2e-39，整数偏差 1.7e-36；60/80/120 dps 一致；double 失败 12 项（表示问题） |
| **诊断工具：采样域 SR** | HAE 的 Li₃/Li₂ 复合基、DVV 的 Lambert 块；用已知 n 造 target 拟合回来，验证可识别性 | 三通道 cond ~1.1–1.5、CH1↔CH2 差 1.4e-9；自由对照 cond 3.8e16、伪系数 2.85e8、跳变 2.00 → "高 R² ≠ 物理" |
| **数据生成器：全形式幂级数** | GKZ→周期→镜像映射→Yukawa→Möbius 整条链搬进 ℚ[[q₁,q₂]]，无收敛半径/复分支/精度损失 | 零浮点 Fraction 引擎：y₁₁₁ 172/172、n 120/120 分母为 1；21 锚点精确；7 素数 CRT 0 处不一致；条件性可移植定理 A1–A4 |

**关键区分**：先前采样域 SR 的 target 是由已知瞬子数 n 构造的，本质是自洽回放，只能验证"锚定基下整数良态可恢复"，不能算未知数。系数域求解把 target 换成不含瞬子数的纯 GKZ 数据，SR 才从诊断工具变成产出引擎。它与 Möbius 反演数学等价，贡献是方法论定位升级（回放机→求解器），不是新物理公式。

## 统一流水线：分散路线已强制耦合

仓库的 38 个模块不再是散点。`unified_pipeline.py` 用数据契约 + 阶段 DAG 把它们串成一条链：
S0 语义层前提溯源 → S1 周期/Yukawa → S2 系数域求解 → S3 形式化验证 → S4 KKLT flux 应用 → S5 成果呈现 → **S6 参数化严格上界**。
阶段间只通过 `pipeline_artifacts/` 的产物传递数据，下游缺上游产物即 FAIL；DAG 校验保证 38 模块 0 孤儿、0 悬空依赖。

- **一键复现**：`python unified_pipeline.py`（端到端约 163 秒，含七层形式化验证）；快速模式 `--no-verify` 约 69 秒。
- **参数化控制（不止于复现）**：`--N / --dmax / --bounds-N / --bounds-start / --artifacts-dir` 全部可控，换参数即算**新配置**。实测 `--N 20 --dmax 13 --bounds-N 24` 产出：yukawa 172→211、瞬子 120→91、上界 143→272 项、峰值 58→77.8 数量级，与默认逐项不同；两个配置在隔离目录运行，产物互不覆盖。
- **上界已耦合**：S6 消费 S2 瞬子数，用严格非负整数 majorant 算上界并验证包络契约 **|n|≤bound**（默认 120 项 / 新配置 91 项，均 0 违反），违反即 FAIL——上界是对主链产物的真实数学约束，非旁挂快照。
- **关键耦合证据**：S4 的 KKLT 势 `Vfun(t1,t2,nd)` 的瞬子输入 `nd` 来自 S2 产物，不再各自取数——真实物理依赖（KKLT 超势非微扰修正 = 瞬子项）。
- **发现散点**：DAG 校验曾揪出未登记的 `cy_periods_x18.py`，已归入 S1——这正是强制耦合的价值。
- 机器证据：`results2/UNIFIED_PIPELINE.md`、`results2/PARAMETRIC_BOUNDS.md`/`.json`、`pipeline_artifacts/PIPELINE_RUN.json`（dag.ok=true，7/7 阶段 PASS）+ `pipeline_artifacts_N20/PIPELINE_RUN.json`（新配置）。

## 主要结果

0. **核心：系数域锚定求解器**（`sr_coefficient_solver.py`）——SR 从纯 GKZ 的 y₁₁₁ 系数端到端输出瞬子数，92/92 精确匹配（max rel err 3.2e-39），整数偏差 1.7e-36，60/80/120 dps 三精度一致；double 精度因 n 达 1e29 有 12 项出错（最大误差 1e13），证明精度墙是表示问题而非物理问题。系数域目前只实现 C₁₁₁ 通道，HAE/C₁₁₂ 标 NOT_IMPLEMENTED；采样域三通道交叉锁定仍是独立证据。机器证据 `results2/SR_COEFFICIENT_SOLVER.md`/`.json`。**纯 Fraction 精确版** `sr_exact_solver.py` 进一步给出构造性整数证明（120/120 分母为 1、92/92 精确相等、零浮点、精度墙完全消失），七层形式化验证 `sr_formal_verification.py` 全部 PASS（sympy 符号证明 A⁻¹=Möbius 矩阵与 Lambert 恒等式、7 素数 CRT、target 独立性运行时审计），证据 `results2/SR_FORMAL_VERIFICATION.md`/`.json`。

1. **X₈(1,1,2,2,2) 双参数几何重构**：从 PF 方程生成数据，Möbius 反演得 `n₀₁=4, n₁₀=n₁₁=640, n₂₀=10032, n₂₁=72224, n₃₀=288384`（与 CFKMP 表一致）。给出大体积区 `e^(−K)` 闭式，含交叉多重对数与 `u_R ImLi₂ + u_I ReLi₂` 轴子组合；度规各向异性，非对角 `g₁₂` 经典非零。KKLT 型势扫描得到稳定 AdS₄ 真空，交叉瞬子使势能上升约 3 个量级；此截断内无法 dS 抬升。

2. **X₁₈(1,1,1,6,9) 推进到 j+k≤15（N=18），共 92 个数**：文献表止于 `j+k≤7`（CFKMP 1994；Huang–Klemm 2015 亦止于 `d_E≤6`）。结果已全面更新：每层 `d` 个，共 **84 个新交叉数 + 8 个已知 `n_{j,0}=540`**。零浮点 Fraction 引擎给出构造性整数证明：`y₁₁₁` 系数 **172/172**、`n` **120/120** 分母为 1；CFKMP Table 7.1 的 21 个锚点 `Fraction==int` 精确相等；7 素数 CRT 独立核验（模数 `10⁶⁴ > majorant 10^61.93`）0 处不一致。速度：旧 mpmath dps60/120 双跑到 dmax=12 约 28 秒，新精确引擎到 dmax=15 仅 14.3 秒，单素数模引擎 N=18 约 4.6 秒。**定位：新枚举，非新物理。**

3. **算力墙定位：四条优化路径**：① 稀疏字典 + 总次数截断 + Newton invp 是精确引擎的基础；② F_p+CRT 约 3 倍常数加速、不改指数；③ P-recursive / D-finite 未找到（**0/9**，外样本失败）；④ Yukawa 局部系数提取无捷径。结论：**算力墙是信息依赖 + 多项式指数墙，不是浮点墙**。新引擎 `x18_parallel.py` 用 Horner 合成（compose O(N⁶)→O(N⁵)，截断是环同态、系数逐项相同）与 15 进程选择性并行 `mulp`（|f|·|g|≥30000 才分发到多核，非负整数系数合并顺序无关）两项逐项一致的优化，把 majorant 前沿推到 `j+k≤42`；两项均在 N=8,12,14,16 与顺序版逐项一致，强制并行路径在 N=14 也检出 0 处不一致。

4. **严格上界与 Padé 外推**：非负整数 majorant 经 Horner + 并行推进到 `j+k≤42`（875 条，182.93 秒，15 进程；N=35 中间点 602 条、75.19 秒），交叉项最大上界 log10：d=16 `50.314`、d=18 `56.892`、d=20 `63.476`、d=25 `79.961`、d=30 `96.472`、d=35 `113.004`、d=40 `129.552`、d=42 `136.175`（argmax 恒为 (d−1,1)）；d=42 峰值 (41,1) 的严格整数上界为 **137 位**。含平凡 k=0 族（恒 540）的 level-max 在 d=42 为 `137.182`（N=35 为 `114.068`），有意义的交叉项前沿是 `136.175`（N=35 为 (34,1) `113.004`）；严格下界仅平凡 ≥1，交叉项非零性未证明。旧顺序 N=25 耗时 61 秒，新并行 N=35 75 秒、N=42 183 秒——相近成本下阶数前沿几乎翻倍；按 ~N⁵ + 15 核外推 N=50 约 7–10 分钟、N=60 约 25–40 分钟（**外推，非实测**）。基于 `j+k≤18` 的 171 项精确数据的 Padé 外推：固定 j 序列稳定——(1,24) log10=`28.6165`、尾数 `4.135`、回测 `1.2×10⁻⁷`，(2,23) `30.6924`，(3,22) `32.5505`，(4,21) `34.2393`，(5,20) `35.7845`；固定 k 仅 k=1 勉强稳定（(24,1) log10≈`30.384`、回测 `2×10⁻⁴`），k≥2 发散。`A=|n|/10^79.961≈10⁻⁵⁰` 不在 `[1,10)`，majorant 上界松约 **50 个数量级**，不声称紧。

5. **三通道交叉锁定**：CH1(HAE)、CH2(DVV `C₁₁₁`)、CH3(DVV `C₁₁₂`) 条件数约 `1.1–1.5`，整数偏差 `10⁻¹¹–10⁻⁹`，CH1↔CH2 最大相对差 `1.444×10⁻⁹`。去掉锁定（自由基）条件数 `3.82×10¹⁶`，系数达 `2.85×10⁸`，秩对齐最大相对跳变 `2.00`。

6. **关系搜索的负面报告**：常系数线性递推、P-递归/D-有限指纹（0/9）、渐近指数律、对称性 `n_{j,k}=n_{k,j}` 全部失败；唯一严格成立的“方程”就是 Yukawa 定义本身经 Möbius 反演给出瞬子数。

## 验证协议

`verify_levels.py` 一键复现八级验证（约 25 秒），证据在 `results2/verification/`：

| 级别 | 内容 | 结果 |
|---|---|---|
| L0 | 代数与截断 | PASS |
| L1 | 整数性：`y₁₁₁` 172/172、`n` 120/120 `Fraction` 分母全为 1；21 锚点 `Fraction==int`；7 素数 CRT 0 处不一致 | PASS |
| L2 | 文献锚点：CFKMP Table 7.1 的 21 个全中 | PASS |
| L3 | 样本外：HAD 误差 `1.09×10⁻¹¹`；自由基外推退化 `5.60×10⁶×` | PASS |
| L4 | 单一动力学对称性 `n_{j,k}=n_{j,j−k}`（X₁₈ 标记 NOT_IMPLEMENTED） | PASS |
| L5 | 截断扫描：单调检出、低阶零漂移 | PASS |
| L6 | 负面对照：自由基 `R²≈1` 却有 `10⁷` 伪系数、诱饵特征、75% 跳变 | PASS |
| L7 | 跨维一致性总判定 | PASS |

**已实现的 7 个维度全部 PASS**，另有 1 项（X₁₈ 单值对称性）显式标为 NOT_IMPLEMENTED 覆盖缺口，不计入 PASS 分子；其中构造性整数证明只有零浮点 `Fraction` 分母 `==1`（辅以 7 素数 CRT），锚定通道的近整数性是数值证据。

## 诚实边界

- 低阶真值来自 CFKMP 1994，与前向计算同源；证明的是“本流水线 = 文献/前向计算”，不是文献值的物理正确性。
- 未做 Coq/Lean 全推导形式化；`T₁–T₄` 系数抄录自 CFKMP 并用 sympy 交叉核验。
- X₁₈ 的 monodromy 对称性未实现，未伪造 PASS。
- “92 个数”中 84 个交叉数是文献空白区的**新枚举**，8 个是已知 `n_{j,0}=540` 族；空白经文献核查，非穷尽性证明。
- CH3 与 CH2 同一方程、仅分量不同；真正独立的交叉锁定是 CH1↔CH2。
- majorant 上界已推进到 j+k≤42（交叉项峰值 (41,1) 的 137 位整数上界），但仍严格而松约 50 个数量级，且交叉项非零性未证明、下界仅平凡 ≥1；Padé 外推有回测误差但不是严格界，固定 k 方向 k≥2 发散。

## 复现

环境：Python 3.11；依赖 `numpy / matplotlib / mpmath / sympy / reportlab / fonttools / cu2qu`。

```bash
cd zh
python x18_discover.py 15          # 精确推进到 j+k≤15，输出 92 个数
python x18_fast.py 15              # 精确 Fraction 引擎到 dmax=15（14.3 秒）
python x18_fast.py 25 --bounds     # 顺序 majorant 基线到 j+k≤25（297 条，61 秒，历史里程碑）
python x18_parallel.py 42 --json   # 并行 majorant 上界到 j+k<=42（875 条，182.93 秒，15 进程）
python x18_pade.py                 # Padé 外推（基于 j+k≤18 的 171 项精确数据）
python x18_formal.py               # 镜像映射反演 + Yukawa + 低阶锚点自检
python x18_exact.py                # Fraction 零浮点整数性证明
python x18_symbolic_proof.py       # 符号恒等式证明
python verify_levels.py            # 八级验证，约 25 秒
python relation_search.py          # 关系搜索否定报告
python portability_check.py        # 条件性可移植性定理与三典型模型验证
python verify_paper_claims.py      # 统一核验论文核心结论
python metric_reconstruct2.py      # X₈ 度规、曲率、monodromy
python flux_scan3.py               # KKLT 真空扫描
python unified_pipeline.py         # 一键端到端：7 阶段强制耦合流水线（约 163 秒）
python unified_pipeline.py --N 20 --dmax 13 --bounds-N 24 --artifacts-dir pipeline_artifacts_N20 --no-verify  # 新配置
python sr_coefficient_solver.py    # 数值版：系数域锚定求解，纯 GKZ 端到端输出 92 个数（约 25 秒）
python sr_exact_solver.py          # 精确版：纯 Fraction 构造性整数证明（约 22 秒）
python sr_formal_verification.py   # 七层形式化验证：sympy 符号证明 + CRT + 独立性审计（约 90 秒）
python equation_basis.py           # 采样域三通道交叉锁定 + 自由基对照（诊断）
```

> 并行引擎 `x18_parallel.py` 现已在 `zh/` 与 `en/` 各有副本，两个目录可独立运行。
> 机器证据：`results2/x18_bounds_parallel_N35.json`（N=35，602 条，75.19 秒）与 `results2/x18_bounds_parallel_N42.json`（N=42，875 条，182.93 秒，15 进程，12387 次并行调用、185805 任务、127 次 compose）；两个证据文件现已在 `zh/results2/` 与 `en/results2/` 各有副本。

## 文件导航

| 路径 | 内容 |
|---|---|
| `PAPER.md` / `../en/PAPER.md` | 论文正文（内容一致，语言不同） |
| `sr_coefficient_solver.py` | 数值版主引擎：系数域锚定求解，从纯 GKZ y₁₁₁ 端到端输出瞬子数 |
| `unified_pipeline.py` | **统一编排**：7 阶段数据契约 DAG，参数化控制（N/dmax/bounds-N），把 38 模块强制耦合为一条链 |
| `parametric_bounds.py` | 参数化严格上界（S6）：MajorRing 非负整数 majorant + 包络契约 |n|≤bound |
| `sr_exact_solver.py` | **精确版主引擎：纯 Fraction 构造性整数证明**（本文核心，零浮点） |
| `sr_formal_verification.py` | **七层形式化验证**：sympy 符号恒等式 + 构造性整数 + CRT + 独立性审计 |
| `equation_basis.py` | 诊断工具：采样域三种锚定通道、交叉锁定、自由基负面对照 |
| `x18_formal.py` / `x18_discover.py` / `x18_exact.py` / `x18_symbolic_proof.py` | 支柱 II：形式幂级数、新瞬子数、精确整数性、符号恒等式 |
| `x18_fast.py` / `x18_parallel.py` / `x18_pade.py` | 精确与快速引擎、Horner + 并行 majorant 上界、Padé 外推 |
| `symbolic_geometry2.py` / `metric_reconstruct2.py` | X₈ 的 HAE 复合基、度规、曲率、对称性 |
| `cy_periods.py` / `cy_periods2.py` | 单参数 Quintic 与双参数 X₈ 的 PF/Frobenius/镜像映射/Yukawa |
| `verify_levels.py` | 八级验证套件 |
| `independence_audit.py` | 证据链独立性与自证性审计 |
| `flux_*.py` / `finalize_flux.py` | flux 势与 KKLT 真空扫描、有效性判定 |
| `results/REPORT.md` | 单参数结果报告 |
| `results2/PAPER.md` | 双参数 JHEP 草稿 |
| `results2/FLUX_RESULTS.md` | flux 真空与交叉瞬子对照 |
| `results2/SR_COEFFICIENT_SOLVER.md` / `.json` | 数值版机器证据：92/92 匹配、多精度一致性、double 失败 12 项 |
| `results2/SR_FORMAL_VERIFICATION.md` / `.json` | **形式化验证机器证据**：构造性整数、sympy 符号证明、7 素数 CRT、独立性审计，7/7 PASS |
| `results2/EQUATION_ANCHOR_REPORT.md` | 采样域锚定实验报告 |
| `results2/x18_new_instantons.json` / `X18_RIGOR.md` | 新瞬子数及严格性说明 |
| `results2/verification/` | 八级验证机器证据 |
| `METHODOLOGY.md` / `DISCOVERY_JOURNEY.md` / `GENERALIZATION_BOUNDARY.md` / `NEW_PHYSICS_STRATEGY.md` | 方法论、发现历程、泛化边界、新物理战略备忘 |
