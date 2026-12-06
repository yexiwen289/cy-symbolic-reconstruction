# 模空间驱动的全流水线：`--moduli` 从验解镜头升级为全流水线参数

## 1. 问题

改造前，`--moduli` 只被 S8/S9（泛用约束验解）认，前 8 个阶段全部写死 X18：

| 阶段 | 改造前的数据源（写死 X18） |
|---|---|
| S1_periods | 直接调 `x18_exact.yukawa111(N)` |
| S2_solve | 直接调 `sr_exact_solver.solve_and_certify`（内部 X18） |
| S3_verify | `sr_formal_verification`（120 未知量、权威 92 表、X18 CRT） |
| S4_apply | 写死 X18 文献瞬子值 `nd_cfmp={(1,1):-1080,...}` |
| S6_bounds | `parametric_bounds`（X18 MajorRing） |
| S7_morphology | `crosscheck_reconstruction` 内部 `x18_exact.yukawa111` |

因此换 `--moduli` 只改变验解镜头，前 8 个阶段的产物一模一样——不是真正"指定模空间跑全流水线"。

## 2. 为什么抽象拓扑类不能驱动流水线

抽象拓扑表示 `(h¹˙¹, 复维数)` **无法生成 Yukawa 系数**：同一拓扑下有无数 CY 族，GKZ 电荷、超几何系数、镜像映射各不相同。一个模空间要能产出全套数值，必须携带真实的 GKZ/周期数据。

仓库里具备完整 GKZ 数据、能真正算出结果的模空间只有 5 个：

| 键 | 表示 |  rank | p | 经典项 C111(0) |
|---|---|---|---|---|
| `quintic` | X₅ ⊂ P⁴ | 1 | 3 | 5 |
| `sextic` | X₆ ⊂ P(1,1,1,1,2) | 1 | 3 | 3 |
| `octic` | X₈ ⊂ P(1,1,1,1,4) | 1 | 3 | 2 |
| `dectic` | X₁₀ ⊂ P(1,1,1,2,5) | 1 | 3 | 1 |
| `X18` | X18(1,1,1,6,9) CICY | 2 | 3 | 9 |

`CY4_h11_1` / `CY5_h11_1` 这类纯表示**没有对应真实族**，只能做验解镜头，后端显式拒绝它们驱动流水线（诚实边界，不伪造数据）。

别名兼容：`CY3_h11_1 → quintic`，`CY3_h11_2 → X18`。

## 3. 实现：统一模空间后端

新增 `moduli_backend.py`，统一接口：

```
get_backend(key) → ModuliBackend
  .yukawa_coeffs(N)   → {(j,k): Fraction}   去常数项的 Yukawa 系数
  .classical()        → Fraction            Yukawa 经典项
  .instantons(N,dmax) → {(j,k): Fraction}   构造性整数瞬子数
  .upper_bounds(N,dmax)→ {"j,k": int}        严格整数上界
  .envelope_check(...) → 包络契约 |n|<=bound
  .rep_name()         → 表示名（S8/S9 用）
  .as_dict()
```

**统一口径**：所有系数/瞬子数都用两参数键 `(j,k)`；单参数族映射到 `(j,0)`（k 恒 0），与现有 `yukawa.json`/`instantons.json` 的 `"j,k"` 格式完全兼容——下游阶段无需改数据格式。

**零浮点**：全程 `Fraction`，构造性整数，无 `np.float`。

新增 `moduli_verify.py`：把七层形式化验证泛化到任意族（符号 A·M=I、Lambert 恒等式、可逆性、构造性整数、三路交叉、有限域 CRT、target 独立性）。X18 保留原 `sr_formal_verification`（含权威表三路交叉），其它族走通用版。

## 4. 改造后的流水线

10 个阶段全部从 `--moduli` 后端取数：

- **S1**：`yukawa.json` 由后端 GKZ 数据现算，记录 `moduli`/`classical_yukawa`
- **S2**：`instantons.json` 由后端系数域 Möbius 反演求解
- **S3**：X18 用原七层套件，其它族用 `moduli_verify` 七层
- **S4**：flux/Kähler 势能的瞬子输入完全来自 S2 产物，**删除写死的文献值**；单参数族一路 Kähler 通道，两参数族两场
- **S6**：X18 用 MajorRing 上界，其它族用后端 majorant 反演上界
- **S7**：X18 用原重建交叉验证，其它族用后端 GKZ 系数独立重建比对 + 负控制
- **S8/S9**：表示名由后端 `rep_name()` 解析（别名也生效），记录 `moduli`

## 5. 验证：切换 `--moduli` 真的改变全部产物

同一流水线，两次运行（N=12, dmax=8），产物对比：

| 产物字段 | X18 | quintic |
|---|---|---|
| rank | 2 | 1 |
| Yukawa 系数数 | 78 | 12 |
| 瞬子数 | 36 | 8 |
| 经典项 | 9 | 5 |
| 低阶 n_(1,0) | 540 | 2875 |
| n_(1,1) | −1080 | （无 k>0） |
| Kähler 通道数 | 2 | 1 |
| eK 采样值 | 48.4235 | 15.7115 |

`instantons.json` 逐项不同——证明**不是快照回放**，而是全流水线真正针对指定模空间运行。

另有 `results2/MODULI_QUINTIC/` 存 quintic 完整 10 阶段产物（含 `MODULI_VERIFY.json`），双语各一份，可直接查看。

## 6. 用法

```bash
# 指定 quintic 跑全套（含 S3 验证）
python unified_pipeline.py --moduli quintic --artifacts-dir results2/MODULI_QUINTIC

# 其它族
python unified_pipeline.py --moduli sextic
python unified_pipeline.py --moduli octic
python unified_pipeline.py --moduli dectic

# X18（默认，保持原行为）
python unified_pipeline.py --moduli X18

# 无数据族会显式拒绝
python moduli_backend.py --moduli CY4_h11_1   # ValueError: 无真实 GKZ 数据
```

## 7. 诚实边界

1. 本工作**不是**"从拓扑表示自动构造任意模空间"——那需要 GKZ 电荷输入，属于新模空间发现，不在本流水线范围内。
2. 5 个族之外的新模空间要接入，需先提供其 GKZ/周期数据（超曲面权重或 CICY 配置），再在 `moduli_backend.FAMILIES` 注册。
3. 单参数族的 S4 是单通道 Kähler 势采样，与两参数 KKLT flux 势能物理内容不同，按 rank 诚实切换，不伪造两场结构。
4. X18 在 dmax 边界的高阶键有截断效应（Möbius 反演缺高阶项）；内圈（留 N−3 余量）全整，流水线验解均在内圈口径。
5. 新增/改造的 3 个模块（`moduli_backend.py`、`moduli_verify.py`、`unified_pipeline.py`）中英双语 token 完全同构，各自独立运行、复现全部结果。
