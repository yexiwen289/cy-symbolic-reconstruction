# 统一流水线：把分散路线强制耦合为一条数据依赖链

## 问题与解法

仓库曾有 37 个 Python 模块，看似分散成多条独立路线。根因是：每个模块各自从
`cy_periods2.prepare_instantons()` / `x18_formal.yukawa111()` 直接取数，没有统一入口，
也没有声明"消费谁、产出谁"——**物理上是一条链，工程上却是散点**。

`unified_pipeline.py` 用**数据契约 + 阶段 DAG** 强制耦合：阶段间只通过共享产物目录
`pipeline_artifacts/` 传递数据；每个阶段声明 consumes/produces；下游若上游产物缺失即 FAIL。
耦合是**可检验的文件依赖**，不是表面 import。

## 七阶段 DAG（7 条路线 → 一条链）

| 阶段 | 路线 | 消费 | 产出 |
|---|---|---|---|
| S0 premises | 语义层前提溯源（semantic_l1_l2 / semantic_l3） | — | premises.json |
| S1 periods | 周期与 Yukawa（x18_formal / x18_exact / cy_periods* / symbolic_geometry* / metric_reconstruct*） | premises | yukawa.json（172 系数） |
| S2 solve | 系数域求解主引擎（sr_exact / sr_coefficient / x18_discover / x18_fast / x18_parallel / x18_pade） | yukawa | instantons.json（120 数） |
| S3 verify | 形式化验证（sr_formal_verification / verify_levels / portability_check / independence_audit / x18_symbolic_proof / verify_paper_claims / equation_basis） | yukawa + instantons | verification.json（7/7 PASS） |
| S4 apply | KKLT flux 应用（flux_* 9 模块） | instantons | application.json |
| S5 present | 成果呈现（relation_search / render_magnitude_field / build_pdf） | instantons + verification | presentation.json |
| **S6 bounds** | **参数化严格上界（parametric_bounds / x18_fast / x18_parallel / x18_pade）** | instantons | bounds.json（含 |n|≤bound 包络检验） |

## 强制耦合的硬证据

1. **DAG 校验**：7 阶段、38 模块全部登记、0 孤儿、0 悬空依赖（`PIPELINE_RUN.json` 的 `dag.ok=true`）。
   校验曾暴露 `cy_periods_x18.py` 未登记——正是强制耦合发现的散点，已归入 S1。
2. **产物逐阶段流转**：每个产物记录消费的上游阶段，如 `instantons.json.consumes_yukawa=S1_periods`、
   `application.json.consumes_instantons=S2_solve`。
3. **关键物理耦合点**：S4 的 KKLT 势能 `Vfun(t1,t2,nd)` 的输入 `nd` 来自 S2 产物
   （`nd_from_pipeline=8`，`eK_at_sample=48.42`），不再各自调用 `prepare_instantons()`。
   这是真实物理依赖——KKLT 超势的非微扰修正就是瞬子项。
4. **端到端 PASS**：`python unified_pipeline.py` 跑通全部 7 阶段（含 S3 七层形式化验证），163 秒。
5. **参数化控制 + 上界耦合（本轮新增）**：`PipelineConfig` 让 N/dmax/bounds-N/start 全可控；S6 上界消费 S2 瞬子数并验证包络契约 |n|≤bound（默认 120 项 / 新配置 91 项均 0 违反）。实测新配置 N=20/dmax=13/bounds-N=24 产出与默认逐项不同（yukawa 172→211、瞬子 120→91、上界 143→272 项、峰值 58→77.8 数量级），证明能算新结果而非快照回放。详见 `PARAMETRIC_BOUNDS.md`。

## 耦合实现方式（诚实说明）

耦合通过**统一编排层的适配器**实现：各模块保留原有函数接口，`unified_pipeline.py` 的
`stage_*` 适配器调用它们并把结果写入/读出共享产物。没有逐个改写 37 个模块的源码——
这样既建立了统一入口与数据契约，又不破坏每个模块独立可运行性。快速模式
`python unified_pipeline.py --no-verify` 跳过耗时的 S3（约 66 秒）。

## 边界

- 这是**工作流耦合**：统一入口 + 数据契约 + DAG 校验，把散点串成可复现流水线；
  不是把物理无关的东西硬拼 import。
- flux 消费瞬子数、semantic 溯源前提，都有真实物理/逻辑依据，本就是主链节点。
- `build_pdf.py` 仅登记为 S5 可选末端节点（本交付不含 PDF 构建）。
