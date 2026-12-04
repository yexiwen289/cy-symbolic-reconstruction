# cy-symbolic-reconstruction

> 选择一个语言版本 / Select a language version:

| 语言 / Language | README | 论文 / Paper |
|---|---|---|
| 中文 | **[README 中文版](zh/README.md)** | [论文](zh/PAPER.md) · [PDF](zh/PAPER_ZH.pdf) |
| English | **[README (English)](en/README.md)** | [Paper](en/PAPER.md) · [PDF](en/PAPER_EN.pdf) |

全部代码、文档与资产分别放入 `zh/` 与 `en/` 两个目录，两目录同名同构、可独立使用。根目录仅保留本入口、索引与 `.gitignore`。完整对照见 [LANGUAGE.md](LANGUAGE.md)。

All code, docs, and assets live inside `zh/` and `en/` with identical names and structure; each is self-contained. The root keeps only this switcher, the index, and `.gitignore`. See [LANGUAGE.md](LANGUAGE.md) for the full index.

> **核心结果（2026-12）**：符号回归从采样域的"自洽回放"升级为系数域的"端到端求解器"——`sr_coefficient_solver.py` 从纯 GKZ 的 y₁₁₁ 系数解 A n = c，输出 92/92 精确匹配的瞬子数。详见各语言 README 与论文 §5/§4。

> **学术佐证补完（2026-12-01）**：新路线新增纯 Fraction 精确版 `sr_exact_solver.py`（构造性整数证明，120/120 分母为 1）与七层形式化验证 `sr_formal_verification.py`（sympy 符号证明 A⁻¹=Möbius 矩阵与 Lambert 恒等式、7 素数 CRT、target 独立性审计，7/7 PASS）。详见 `results2/SR_FORMAL_VERIFICATION.md`。

> **参数化上界耦合（2026-12-01）**：严格上界已作为 S6 阶段耦合进统一流水线（现 7 阶段），并加精确参数化控制（`--N/--dmax/--bounds-N/--artifacts-dir`）。实测新配置 N=20/dmax=13/bounds-N=24 产出与默认逐项不同的新结果，包络契约 |n|≤bound 两种配置均 0 违反。详见 `results2/PARAMETRIC_BOUNDS.md`。

> **三路突破 + 有效行破万（2026-12-01）**：新增六个实质模块，把 `zh/` 与 `en/` 的有效代码行分别推到 **10,004 / 10,022**。① `cy_families.py` 把系数域求解器推广到 quintic/sextic/octic/dectic 四个 one-parameter CY 族（构造性整数 + 文献锚点全 PASS）；② `rigorous_bounds.py` 把上界升级为解析收敛半径 + 单调性引理 + 区间算术证书；③ `independent_path.py` 用剥皮递推 + Ramanujan 恒等式独立重算，与 Möbius 路径逐项精确相等。辅以 `extension_formal_proofs.py`（sympy 四定理）、`negative_control_audit.py`（负控制/精度墙/OEIS/独立性）、`extension_pipeline.py`（E0..E6 七阶段强耦合，8 契约全 PASS）。详见 `zh/results2/EXTENSION_SUMMARY.md` 与 `en/results2/EXTENSION_SUMMARY.md`。

> **体系闭环（2026-12-04）**：三项判定全部实证收束。① **精确上界融入 HAESR = 2B**：上界与精确值同源（同一公式两种环，79 系数 |c|≤B、0 违反），但精确值进定解端 `An=c`、上界只能进验解端 `|n|≤B`；实测中位松度 1899×、作回归硬约束不激活（紧界 oracle 才有 392× 增益），故不替换主求解器、改作可证区间证书（`bounded_sr.py`）。② **缠绕形态解码 = 成功**：每个 `n_{j,k}` 解码为曲线类 `[C]=j[C1]+k[C2]` + 张量权重 `(j³,j²k,jk²,k³)` + m 重覆盖塔；78 形态重建 79/79（流水线内 121/121）精确回到 GKZ y₁₁₁，接入 S7 阶段（`wrapping_morphology.py`），并生成交互式图谱 **`缠绕形态图谱.html`**。③ **全局模空间拓扑 = 4C 跳过**（信息不完备，按指令不死磕）。主流水线扩为 **8 阶段**（0 孤儿），新建教科书 **`TEXTBOOK/`**（12 章 + 附录，从易到难）。详见 `zh/PAPER.md` §13、英文版 §14。
