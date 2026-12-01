# 论文核心结论机器核验

总判定：**PASS_WITH_BOUNDARIES**

代码可核验结论：15；条件性结论：1；外部/解释性结论：2；失败：0。

| ID | 结论 | 状态 |
|---|---|---|
| C1 | X18 new instantons (recomputed 38 terms subset of 92-term authority, exact match) | PASS |
| C2 | 21 个 CFKMP Table 7.1 交叉锚点 | PASS |
| C3 | X18 精确整数性（Fraction 分母为 1，零浮点） | PASS |
| C4 | X18 精度、截断阶与 n_{j,0}=540 收敛 | PASS |
| C5 | X8 低阶 GV 瞬子数与 CFKMP 表一致 | PASS |
| C6 | X8 的 e^{-K} 闭式、HAE 块与外推验证 | PASS |
| C7 | X8 度规各向异性、单值群与量子对称性 | PASS |
| C8 | KKLT flux 稳定 AdS4 真空与交叉瞬子能量抬升 | PASS |
| C9 | 三通道锚定同一批 GV 整数；自由基对照病态 | PASS |
| C10 | 八级验证协议 L0–L7 全部通过 | PASS |
| C11 | X18 单值对称性未实现，不伪造 PASS | PASS |
| C12 | 关系搜索否定报告：无独立预测方程 | PASS |
| C13 | 本地路径可复现：无硬编码 /workspace | PASS |
| C14 | 未在仓库中提供 Coq/Lean/Agda 全形式化文件 | PASS |
| E1 | 文献空白区（j+k≥8 未被发表表格列出） | EXTERNAL |
| E2 | 新枚举而非新物理 | EXTERNAL |
| E3 | 形式幂级数框架对其他 GKZ 系统的可移植性 | CONDITIONAL_PASS |

## 说明

- `PASS`：由重新计算或交付的机器证据直接支撑。
- `CONDITIONAL_PASS`：条件性泛化定理与典型模型已由代码验证；条件不满足时不可外推。
- `EXTERNAL`：依赖外部文献或解释性定位；代码不单独证明。
- 详细数值证据见 `PAPER_CLAIM_VERIFICATION.json`。
