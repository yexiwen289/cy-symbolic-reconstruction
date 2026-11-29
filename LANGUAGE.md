# 语言版本说明 / Language Versions

本仓库所有文本文件均提供中英双版。二进制资产（PDF、DOCX、PNG、JSON、TXT 日志）为语言中立数据，不重复生成。

All text files in this repository are provided in Chinese and English. Binary assets (PDF, DOCX, PNG, JSON, TXT logs) are language-neutral data and are not duplicated.

## 约定 / Convention

- **文档**：中文原文保留原文件名；英文版为 `<原名>_EN.md`。原本即为英文的文档，其中文版为 `<原名>_ZH.md`。`PAPER_ZH.md` 与 `PAPER_EN.md`、`build/PAPER_ZH.build.md` 与 `build/PAPER_EN.build.md` 本身即为双语对。`README.md` 为中文主文件，另有 `README_ZH.md`（同文副本）与 `README_EN.md`（英文版）。
- **代码**：每个 `*.py` 保留原文件，并生成 `<原名>_zh.py`（中文注释/docstring）与 `<原名>_en.py`（英文注释/docstring）。三者的可执行代码 AST 完全一致（已校验，25 组 / 50 个副本，0 差异）；差异仅限注释与 docstring 的自然语言。

- **Docs**: the Chinese original keeps its filename; the English version is `<base>_EN.md`. For originally English documents, the Chinese version is `<base>_ZH.md`. `PAPER_ZH.md` / `PAPER_EN.md` and `build/PAPER_ZH.build.md` / `build/PAPER_EN.build.md` are themselves bilingual pairs. `README.md` is the Chinese main file, with `README_ZH.md` (identical copy) and `README_EN.md` (English translation).
- **Code**: each `*.py` keeps the original, plus `<base>_zh.py` (Chinese comments/docstrings) and `<base>_en.py` (English comments/docstrings). Executable ASTs are identical across all three (verified: 25 groups / 50 copies, 0 differences); only comment and docstring language differs.

## 文档对照 / Document pairs

| 中文 / Chinese | 英文 / English |
|---|---|
| `README.md` / `README_ZH.md` | `README_EN.md` |
| `PAPER_ZH.md` | `PAPER_EN.md` |
| `build/PAPER_ZH.build.md` | `build/PAPER_EN.build.md` |
| `DISCOVERY_JOURNEY.md` | `DISCOVERY_JOURNEY_EN.md` |
| `GENERALIZATION_BOUNDARY.md` | `GENERALIZATION_BOUNDARY_EN.md` |
| `HANDOFF.md` | `HANDOFF_EN.md` |
| `METHODOLOGY.md` | `METHODOLOGY_EN.md` |
| `NEW_PHYSICS_STRATEGY.md` | `NEW_PHYSICS_STRATEGY_EN.md` |
| `results/REPORT.md` | `results/REPORT_EN.md` |
| `results2/EQUATION_ANCHOR_REPORT.md` | `results2/EQUATION_ANCHOR_REPORT_EN.md` |
| `results2/FLUX_RESULTS.md` | `results2/FLUX_RESULTS_EN.md` |
| `results2/PAPER_ZH.md` | `results2/PAPER.md` |
| `results2/X18_NEW_INSTANTONS.md` | `results2/X18_NEW_INSTANTONS_EN.md` |
| `results2/X18_RIGOR.md` | `results2/X18_RIGOR_EN.md` |
| `results2/X18_STRUCTURE_SEARCH.md` | `results2/X18_STRUCTURE_SEARCH_EN.md` |
| `results2/verification/VERIFICATION_REPORT.md` | `results2/verification/VERIFICATION_REPORT_EN.md` |

## 代码对照 / Code pairs

`build_pdf`, `cy_periods`, `cy_periods2`, `cy_periods_x18`, `equation_basis`, `finalize_flux`, `flux_final`, `flux_final_run`, `flux_light`, `flux_plot3`, `flux_scan3`, `flux_vacua`, `flux_vacua2`, `flux_vacua_run`, `metric_reconstruct`, `metric_reconstruct2`, `semantic_l1_l2`, `semantic_l3`, `symbolic_geometry`, `symbolic_geometry2`, `verify_levels`, `x18_discover`, `x18_exact`, `x18_formal`, `x18_symbolic_proof` — each has `原名.py` / `原名_zh.py` / `原名_en.py`.
