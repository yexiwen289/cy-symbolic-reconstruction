# 语言版本说明 / Language Versions

根目录只保留 `README.md`（语言切换入口）、`LANGUAGE.md`（索引）与 `.gitignore`；全部代码、文档及所需资产分别装入 `zh/` 与 `en/`，两目录同名同构、可独立使用（2026-12-01 已核验：核心引擎与全部结果文件在两目录各有副本，仅语言 PDF 文件名不同）。

The root keeps only `README.md` (language switcher), `LANGUAGE.md` (index), and `.gitignore`. All code, docs, and required assets live inside `zh/` and `en/` with identical names and structure; each directory is self-contained.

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
| `zh/results2/SR_COEFFICIENT_SOLVER.md` | `en/results2/SR_COEFFICIENT_SOLVER.md` |
| `zh/results2/SR_FORMAL_VERIFICATION.md` | `en/results2/SR_FORMAL_VERIFICATION.md` |
| `zh/results2/UNIFIED_PIPELINE.md` | `en/results2/UNIFIED_PIPELINE.md` |
| `zh/results2/PARAMETRIC_BOUNDS.md` | `en/results2/PARAMETRIC_BOUNDS.md` |
| `zh/results2/EQUATION_ANCHOR_REPORT.md` | `en/results2/EQUATION_ANCHOR_REPORT.md` |
| `zh/results2/FLUX_RESULTS.md` | `en/results2/FLUX_RESULTS.md` |
| `zh/results2/PAPER.md` | `en/results2/PAPER.md` |
| `zh/results2/X18_NEW_INSTANTONS.md` | `en/results2/X18_NEW_INSTANTONS.md` |
| `zh/results2/X18_RIGOR.md` | `en/results2/X18_RIGOR.md` |
| `zh/results2/X18_STRUCTURE_SEARCH.md` | `en/results2/X18_STRUCTURE_SEARCH.md` |
| `zh/results2/verification/VERIFICATION_REPORT.md` | `en/results2/verification/VERIFICATION_REPORT.md` |

## 代码对照 / Code pairs

`zh/<name>.py` ↔ `en/<name>.py`：

`unified_pipeline` (8-stage force-coupling orchestrator incl. S7 morphology), `wrapping_morphology` (per-number wrapping morphology decode + completeness check), `bounded_sr` (upper-bound-into-HAESR feasibility audit, branch 2B), `export_morphology_data` / `build_morphology_html` (interactive morphology atlas), `parametric_bounds` (parametric rigorous bounds), `sr_coefficient_solver` (numerical engine), `sr_exact_solver` (exact engine), `sr_formal_verification` (formal verification suite), `cy_families` (one-parameter CY family engine), `rigorous_bounds` (analytic radius + monotonicity + interval certificates), `independent_path` (peeling + Ramanujan cross-check), `extension_formal_proofs` (sympy theorems P1–P4), `negative_control_audit` (sabotage/precision-wall/OEIS/independence), `extension_pipeline` (E0–E6 extension DAG), `build_pdf`, `cy_periods`, `cy_periods2`, `cy_periods_x18`, `equation_basis`, `finalize_flux`, `flux_final`, `flux_final_run`, `flux_light`, `flux_plot3`, `flux_scan3`, `flux_vacua`, `flux_vacua2`, `flux_vacua_run`, `metric_reconstruct`, `metric_reconstruct2`, `semantic_l1_l2`, `semantic_l3`, `symbolic_geometry`, `symbolic_geometry2`, `verify_levels`, `x18_discover`, `x18_exact`, `x18_fast`, `x18_formal`, `x18_interval`, `x18_pade`, `x18_parallel`, `x18_symbolic_proof`.
