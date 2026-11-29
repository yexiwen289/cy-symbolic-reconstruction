# 语言版本说明 / Language Versions

根目录 `README.md` 为**语言切换入口**；全部文本按语言分入 `zh/` 与 `en/` 两个目录，内部同名同构。二进制资产（PDF、DOCX、PNG、JSON、TXT 日志）为语言中立数据，保留在根目录及原有 `results*/`、`build/` 路径。

The root `README.md` is a **language switcher**. All text files are organized into `zh/` and `en/` with identical names and structure. Binary assets (PDF, DOCX, PNG, JSON, TXT logs) are language-neutral and remain at the root and in the original `results*/` / `build/` paths.

## 约定 / Convention

- **中文目录 `zh/`**：所有中文版代码、文档、论文、报告。
- **英文目录 `en/`**：所有英文版代码、文档、论文、报告。
- **代码**：`zh/<name>.py` 与 `en/<name>.py` 的可执行代码 AST 完全一致（已校验：25 组 / 50 个副本，0 差异），仅注释与 docstring 语言不同；根目录 `*.py` 为原始规范文件。
- **语言切换**：根目录 [README.md](README.md) → [中文](zh/README.md) / [English](en/README.md)；两个语言版 README 顶部也互相链接。

- **`zh/`**: all Chinese code, docs, papers, reports.
- **`en/`**: all English code, docs, papers, reports.
- **Code**: `zh/<name>.py` and `en/<name>.py` have identical executable ASTs (verified: 25 groups / 50 copies, 0 differences); only comment and docstring language differs. Root `*.py` are canonical originals.
- **Switcher**: root [README.md](README.md) → [中文](zh/README.md) / [English](en/README.md); each language README also links to the other.

## 文档对照 / Document pairs

| 中文 / Chinese | 英文 / English |
|---|---|
| `zh/README.md` | `en/README.md` |
| `zh/PAPER.md` | `en/PAPER.md` |
| `zh/build/PAPER.build.md` | `en/build/PAPER.build.md` |
| `zh/DISCOVERY_JOURNEY.md` | `en/DISCOVERY_JOURNEY.md` |
| `zh/GENERALIZATION_BOUNDARY.md` | `en/GENERALIZATION_BOUNDARY.md` |
| `zh/HANDOFF.md` | `en/HANDOFF.md` |
| `zh/METHODOLOGY.md` | `en/METHODOLOGY.md` |
| `zh/NEW_PHYSICS_STRATEGY.md` | `en/NEW_PHYSICS_STRATEGY.md` |
| `zh/results/REPORT.md` | `en/results/REPORT.md` |
| `zh/results2/EQUATION_ANCHOR_REPORT.md` | `en/results2/EQUATION_ANCHOR_REPORT.md` |
| `zh/results2/FLUX_RESULTS.md` | `en/results2/FLUX_RESULTS.md` |
| `zh/results2/PAPER.md` | `en/results2/PAPER.md` |
| `zh/results2/X18_NEW_INSTANTONS.md` | `en/results2/X18_NEW_INSTANTONS.md` |
| `zh/results2/X18_RIGOR.md` | `en/results2/X18_RIGOR.md` |
| `zh/results2/X18_STRUCTURE_SEARCH.md` | `en/results2/X18_STRUCTURE_SEARCH.md` |
| `zh/results2/verification/VERIFICATION_REPORT.md` | `en/results2/verification/VERIFICATION_REPORT.md` |

## 代码对照 / Code pairs

`zh/<name>.py` ↔ `en/<name>.py`：

`build_pdf`, `cy_periods`, `cy_periods2`, `cy_periods_x18`, `equation_basis`, `finalize_flux`, `flux_final`, `flux_final_run`, `flux_light`, `flux_plot3`, `flux_scan3`, `flux_vacua`, `flux_vacua2`, `flux_vacua_run`, `metric_reconstruct`, `metric_reconstruct2`, `semantic_l1_l2`, `semantic_l3`, `symbolic_geometry`, `symbolic_geometry2`, `verify_levels`, `x18_discover`, `x18_exact`, `x18_formal`, `x18_symbolic_proof`.
