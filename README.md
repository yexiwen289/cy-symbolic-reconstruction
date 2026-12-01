# cy-symbolic-reconstruction

> 选择一个语言版本 / Select a language version:

| 语言 / Language | README | 论文 / Paper |
|---|---|---|
| 中文 | **[README 中文版](zh/README.md)** | [论文](zh/PAPER.md) · [PDF](zh/PAPER_ZH.pdf) |
| English | **[README (English)](en/README.md)** | [Paper](en/PAPER.md) · [PDF](en/PAPER_EN.pdf) |

全部代码、文档与资产分别放入 `zh/` 与 `en/` 两个目录，两目录同名同构、可独立使用。根目录仅保留本入口、索引与 `.gitignore`。完整对照见 [LANGUAGE.md](LANGUAGE.md)。

All code, docs, and assets live inside `zh/` and `en/` with identical names and structure; each is self-contained. The root keeps only this switcher, the index, and `.gitignore`. See [LANGUAGE.md](LANGUAGE.md) for the full index.

> **核心结果（2026-12）**：符号回归从采样域的"自洽回放"升级为系数域的"端到端求解器"——`sr_coefficient_solver.py` 从纯 GKZ 的 y₁₁₁ 系数解 A n = c，输出 92/92 精确匹配的瞬子数。详见各语言 README 与论文 §5/§4。
