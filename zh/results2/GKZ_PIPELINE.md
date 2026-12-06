# GKZ 原生引擎接入主流水线

**状态：已接入，zh/en 双语同步，10 阶段全 PASS**

## 接入方式（最小侵入）

不改 10 个阶段内部一行代码。做法是新增一个实现**相同后端接口**的 GKZ backend，由新参数注入：

```
--gkz "5,-1,-1,-1,-1,-1"     # 电荷向量；给定后覆盖 --moduli
```

数据链：

```
--gkz 电荷  →  _backend(cfg)  →  moduli_backend.get_backend("gkz:...")
                                  →  gkz_backend.GKZBackend  →  gkz_native（零族表引擎）
                                  →  S1..S9 全部从电荷从零取数
```

关键点：`moduli_backend.get_backend()` 识别 `gkz:` 前缀并委托，因此 **S3 形式化验证的七层套件也透明地跑在 GKZ 数据源上**（它的 `make_backend` 走同一工厂）。

## 改动清单

| 文件 | 改动 |
|---|---|
| `gkz_native.py`（新） | 零族表引擎：PF 递推、周期、镜像、Yukawa、瞬子数全从电荷派生 |
| `verify_gkz_native.py`（新） | 验证层：外部锚点 + 族扫描整性自筛 |
| `gkz_backend.py`（新） | 把引擎包装成与 ModuliBackend 同接口的后端 |
| `moduli_backend.py` | `get_backend` 识别 `gkz:` 前缀并委托 |
| `unified_pipeline.py` | `PipelineConfig` 加 `gkz` 字段、`--gkz` 参数、`_backend` 路由；DAG 登记 3 个新模块 |

zh/en 两侧对称改动，5 个改动模块去字符串后 AST 完全一致（代码 token 同构）。

## 验证结果

`python3.11 unified_pipeline.py --gkz "5,-1,-1,-1,-1,-1" --N 12 --dmax 9`：

- 10/10 阶段 PASS，elapsed ≈ 0.8s
- 8 个下游产物全部标记 `data_source: gkz_native (zero family table)`
- S3 七层验证 7/7 PASS（A·M=I、Lambert 恒等式、可逆性、构造性整数、三路交叉、有限域 CRT、target 独立性）
- 对照实验：换 `--gkz "8,-1,-1,-1,-1,-4"` → n₁ 从 2875 变为 29504，证明产物由电荷驱动而非固定回放

en 侧同命令同样 10/10 PASS。

## 意义

--moduli 给出的是"从预置族表里选一个"；--gkz 给出的是"从电荷从零造一个"。
后者不再依赖 quintic/sextic/octic/dectic/X18 的任何硬编码周期公式或瞬子数常量——
引擎只认整数向量，整性由 Fraction 分母判据自筛。

## 边界

- 仅 one-parameter 电荷（单正分量）。两参数 CICY（X18 类）需电荷矩阵 + 多元 Yukawa，未纳入本次接入。
- 伪整数电荷（$h^{1,1}>1$ 的奇点族）会在 n₅ 破功；整性筛选须验到 n₅ 以上。
