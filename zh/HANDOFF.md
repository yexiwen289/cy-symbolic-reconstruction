# 项目交接 — Calabi–Yau 模空间的符号重构

## 状态

项目在当前意义上是完整的：所有声称的结果都可复现，边界明确。X18 当前前沿：**92 个新瞬子数**，`8≤j+k≤15`（84 个交叉数 + 8 个已知族），精确 Fraction 证明（172/172 个 Yukawa 系数与 120/120 个瞬子数分母为 1），7 素数 CRT 交叉核验 0 处不一致。严格 majorant 上界前沿已推进到 `j+k≤42`（875 条，N=42 耗时 183 秒；N=35 为 602 条、75 秒），交叉项峰值 (41,1) log10=`136.175`、137 位整数上界；含平凡 k=0 族的 level-max `137.182` 只是平凡族的上界，k=0 恒 540。

## 已有资产

- `x18_exact.py` — 零浮点 Fraction 引擎（构造性整数性证明）。
- `x18_discover.py` — 精确发现驱动；`--modular` / `--mpmath` 交叉核验。
- `x18_fast.py` — 稀疏 F_p 引擎、CRT、顺序 majorant 上界（`--bounds`，到 `j+k≤25`，历史基线）。
- `x18_parallel.py`（当前位于 `../en/x18_parallel.py`）— Horner 合成 + 15 进程选择性并行 `mulp` 的 majorant 上界引擎：compose 从 O(N⁶) 降到 O(N⁵)，截断是环同态、系数逐项相同；|f|·|g|≥30000 才分发到多核，非负整数系数合并顺序无关；在 N=8,12,14,16 与顺序版逐项一致。
- `x18_pade.py` — 精确 Fraction Padé 外推。
- `results2/` — 全部机器证据与四份 X18 报告。
- `PAPER.md` / `README.md` — 重写后的双语文档。

## 明确不声称的内容

- 无新物理；只是文献空白区的新枚举。
- 无 Coq/Lean 层面的引擎语义形式化。
- X18 monodromy 对称性未实现（`NOT_IMPLEMENTED`）。
- 无 P-recursive 递推，无局部 Yukawa 系数提取。
- Padé 估计是数值证据而非证明；交叉项非零性未证明，严格下界仍只有平凡 ≥1；即使 majorant 推进到 `j+k≤42`，上界仍松约 50 个数量级、不声称紧。

## 起点

运行 `python x18_discover.py 15` 得到精确结果；再运行 `python x18_fast.py 25 --bounds`（顺序基线）、`python x18_parallel.py 42 --json`（并行前沿到 `j+k≤42`，875 条）与 `python x18_pade.py` 查看精确前沿之外。并行引擎当前位于 `../en/x18_parallel.py`，从 `zh/` 运行时相应使用 `python ../en/x18_parallel.py 42 --json`；机器证据为 `results2/x18_bounds_parallel_N35.json` 与 `results2/x18_bounds_parallel_N42.json`（现位于 `../en/results2/`）。
