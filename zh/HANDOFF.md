# 项目交接 — Calabi–Yau 模空间的符号重构

## 状态

项目在当前意义上是完整的：所有声称的结果都可复现，边界明确。X18 当前前沿：**92 个新瞬子数**，`8≤j+k≤15`（84 个交叉数 + 8 个已知族），精确 Fraction 证明（172/172 个 Yukawa 系数与 120/120 个瞬子数分母为 1），7 素数 CRT 交叉核验 0 处不一致。

## 已有资产

- `x18_exact.py` — 零浮点 Fraction 引擎（构造性整数性证明）。
- `x18_discover.py` — 精确发现驱动；`--modular` / `--mpmath` 交叉核验。
- `x18_fast.py` — 稀疏 F_p 引擎、CRT、majorant 上界（`--bounds`）。
- `x18_pade.py` — 精确 Fraction Padé 外推。
- `results2/` — 全部机器证据与四份 X18 报告。
- `PAPER.md` / `README.md` — 重写后的双语文档。

## 明确不声称的内容

- 无新物理；只是文献空白区的新枚举。
- 无 Coq/Lean 层面的引擎语义形式化。
- X18 monodromy 对称性未实现（`NOT_IMPLEMENTED`）。
- 无 P-recursive 递推，无局部 Yukawa 系数提取。
- Padé 估计是数值证据而非证明；交叉项严格下界仍只有平凡值。

## 起点

运行 `python x18_discover.py 15` 得到精确结果；再运行 `python x18_fast.py 25 --bounds` 与 `python x18_pade.py` 查看精确前沿之外。
