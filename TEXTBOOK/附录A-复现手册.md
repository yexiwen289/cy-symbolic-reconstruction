# 附录 A　复现手册

## A.1 一键复现整条流水线

```bash
cd zh
python3 unified_pipeline.py --N 18 --dmax 15 --bounds-N 18
```

预期：8 阶段全 PASS，产物写入 `pipeline_artifacts/`。
关键产物：`PIPELINE_RUN.json`（all_pass=true）、`morphology.json`（S7）。

## A.2 缠绕形态（第 9 章）

```bash
python3 wrapping_morphology.py --N 18 --dmax 12 --json results2/WRAPPING_MORPHOLOGY.json
python3 export_morphology_data.py          # 导出 92 形态
python3 build_morphology_html.py           # 生成交互图谱
```

打开 `缠绕形态图谱.html`，点任意格子查看该数字的曲线类、张量权重、覆盖塔。

## A.3 上界融入审计（第 8 章）

```bash
python3 bounded_sr.py --json results2/BOUNDED_SR_FEASIBILITY.json
```

预期输出：分支 2B、松界不激活、紧界 oracle 增益 ~392×、负控制检出。

## A.4 核心验证

```bash
python3 sr_formal_verification.py          # L1–L7 七层
python3 verify_paper_claims.py             # 14 PASS/1 COND/2 EXT/0 FAIL
python3 negative_control_audit.py --dmax 8 # 负控制 + 精度墙
```

## A.5 产物索引

| 产物 | 路径 | 内容 |
|---|---|---|
| 权威瞬子数（92） | `*/results2/x18_new_instantons.json` | 新枚举数据表 |
| 缠绕形态数据 | `*/results2/MORPHOLOGY_DATA.json` | 92 形态 |
| 形态验证报告 | `*/results2/WRAPPING_MORPHOLOGY.json` | 79/79 重建 |
| 上界审计 | `*/results2/BOUNDED_SR_FEASIBILITY.json` | 分支 2B 证据 |
| 交互图谱 | `缠绕形态图谱.html` | 可点击的形态可视化 |
| 流水线运行 | `zh/pipeline_artifacts/PIPELINE_RUN.json` | 8 阶段全 PASS |

## A.6 双套目录说明

`zh/` 与 `en/` 是镜像双语目录，核心引擎模块逻辑同构。
代码注释共享中文（项目惯例），差异体现在论文/文档层。
教科书位于仓库根目录 `TEXTBOOK/`，只读，不修改任何代码。
