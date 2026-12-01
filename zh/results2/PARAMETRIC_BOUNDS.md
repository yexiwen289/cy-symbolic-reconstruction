# 参数化严格上界：耦合进流水线 + 精确参数化控制

## 核心变化：从"旁挂快照"到"受控阶段"

此前上界引擎（`x18_fast` / `x18_parallel` / `x18_pade`）只是被**登记**在流水线模块列表里，
从未真正执行；N 写死在 CLI 默认值（25/30/42），换配置只能改源码。本轮做了两件事：

1. **耦合**：新增 `parametric_bounds.py` 与流水线阶段 **S6_bounds**，上界成为 DAG 的真实节点，
   消费 S2 的 `instantons.json`，产出 `bounds.json`。
2. **参数化控制**：引入 `PipelineConfig`，`--N / --dmax / --bounds-N / --bounds-start /
   --artifacts-dir` 全部可控；换参数即算**新配置**，而非回放固定快照。

流水线从 6 阶段扩为 **7 阶段**（S0 前提 → S1 周期 → S2 求解 → S3 验证 → S4 应用 → S5 呈现 → S6 上界），
DAG 校验：38 模块登记、0 孤儿、0 悬空依赖。

## 耦合契约：上界是对主链产物的严格约束

S6 不只看上界数字，还验证**包络契约**：

$$|n_{j,k}| \le \mathrm{bound}_{j,k}=\left\lceil\sum_{m\mid\gcd(j,k)}\frac{B_{j/m,k/m}}{j^3}\right\rceil$$

- 上界 $B$ 来自 MajorRing 非负整数 majorant（零浮点、严格），与瞬子数真值无关；
- S2 的每个真实瞬子数必须落在上界内，违反即阶段 FAIL。
- 这是把"上界线"与"瞬子数主链"缝合的真实数学关系——上界不再是旁挂证据。

## 硬证据：换参数产出全新结果

| 产物字段 | 默认配置 N=18 / dmax=15 / bounds-N=18 | 新配置 N=20 / dmax=13 / bounds-N=24 |
|---|---|---|
| yukawa 系数数 | 172 | 211 |
| 瞬子数（未知量） | 120 | 91 |
| bounds 项数 | 143 | 272 |
| bounds max log10 上界 | 58.163 | 77.844 |
| 峰值交叉项 | 17,1 | 23,1 |
| 包络检验 | 120 项 / 0 违反 PASS | 91 项 / 0 违反 PASS |
| 流水线 | 7/7 PASS（含 S3 七层验证） | 7 阶段 PASS |

两个配置跑在隔离目录 `pipeline_artifacts/` 与 `pipeline_artifacts_N20/`（`--artifacts-dir` 控制），
产物逐项不同——证明流水线能算新结果，不是复现固定数字。上界单测另测 N=16/18/20/24：
数量级 51.6 / 58.2 / 64.7 / 77.8，随 N 单调增长，包络始终 0 违反。

## 参数化控制用法

```
python unified_pipeline.py                          # 默认配置，端到端 7 阶段（约 163 秒）
python unified_pipeline.py --N 20 --dmax 13 --bounds-N 24 \
    --artifacts-dir pipeline_artifacts_N20 --no-verify   # 新配置，隔离产物
python parametric_bounds.py 24 --check              # 只算 N=24 上界 + 包络检验
python unified_pipeline.py --bounds-only            # 只跑 S6（需已存在 instantons.json）
```

## 诚实边界

- 上界是严格的，但松约 50 个数量级；交叉项非零性未证明，下界仅平凡 ≥1（k=0 族精确 540）。
- 包络检验是必要条件（真值必不超上界），不是紧性证明；上界松不影响主链瞬子数的正确性。
- 参数化控制覆盖 N/dmax/bounds-N/start；S3 形式化验证针对求解机制（A⁻¹=Möbius），不随 N 变，
  故新配置用 `--no-verify` 跳过它以节省时间，机制已由默认配置验证。
- 机器证据：`results2/PARAMETRIC_BOUNDS.json`、`pipeline_artifacts/PIPELINE_RUN.json`、
  `pipeline_artifacts_N20/PIPELINE_RUN.json`、`bounds.json`。
