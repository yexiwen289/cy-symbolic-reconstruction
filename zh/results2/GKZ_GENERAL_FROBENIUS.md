# General 两参数引擎：Frobenius 周期层（general）+ Yukawa 层边界

## 本轮结论（一句话）

把两参数引擎从 CFKMP 的 K3-fibration 专用骨架，向 general special geometry
推进了一大步：**Frobenius 周期层已实现为全 general**（输入任意 HKTY 两参数
GKZ 电荷，允许每个电荷多正分量），在 X18 上逐项精确重现 CFKMP。但把周期推到
**整数瞬子数**还需要交数张量 κ 与 GKZ 判别式（fan/三角剖分）这两项拓宽输入——
这就是"输入不够就拓宽直到决定张量"所指的张量。

## 已交付（可复现、已验证）

### 1. `gkz_frobenius.py`：general Frobenius 周期引擎

输入：HKTY (4.2) 约定的两个电荷行（长度相同、Σ=0、允许多正分量）。
例如 X18：`-6,3,2,0,0,0,1;0,0,0,1,1,1,-3`。

输出（全 Fraction、零浮点、无族名/次数表/瞬子锚点）：

- 主周期 `c(n1,n2) = Γ(1-<a0,n>)/Π_{i>0}Γ(1+<a_i,n>)`，来自电荷列 `a_i=(l¹_i,l²_i)`；
- log 周期 `S_k = Σ c(n)·A_k(n)`，`A_k = -l^k_0 H(-<a0,n>) - Σ_{i>0} l^k_i H(<a_i,n>)`；
- 镜像映射 `t_k = S_k/w0`。

覆盖：加权超曲面与 CICY（多正分量），不再要求"每电荷恰一个正分量"。

### 2. 外部锚点核对：`verify_gkz_frobenius.py`（4/4 PASS）

X18 电荷逐项重现 CFKMP/HKTY 已发表周期：

| 量 | 键 | 期望 | 引擎输出 | PASS |
|---|---|---|---|---|
| w0 | (1,0) | 60 | 60 | ✓ |
| w0 | (3,1) | 24504480 | 24504480 | ✓ |
| S1 | (3,1) | 185835696 | 185835696 | ✓ |
| S2 | (3,1) | -73513440 | -73513440 | ✓ |

截断阶稳定性：N=4 与 N=6 在低阶逐项一致。

## 为什么旧骨架换电荷后非整数（已查明根因）

现有 `gkz_two_param.py` 的 K111 用 CFKMP T1..T4 组合。经代数分解，其分子为

```
P = A1 + B1/d2 + (1/3 + d2·Δ1·w1·3/d2 相关项)·B1   （含 w1 依赖）
K111 = [d2²(P+144·w1·Q)³ - D·Q³/(3(1-Δ2 w2))] / (D·w0²),  Q=B1
```

其中 `P=A1+B1/d2+144·w1·B1` 的 `w1` 依赖，以及判别式 `D=(1+Δ1 w1)^d2-
Δ2·Δ1^d2 w1^d2 w2` 的指数 `d2=3`，都是 **K3-fibration 纤维度数特异结构**，
不是 general 的 κ-张量缩并。数值验证：

| 电荷 | d1,d2 | Δ1,Δ2 | 全整数 |
|---|---|---|---|
| X18 (6,-1,-2,-3);(3,-1,-1,-1) | 6,3 | 432,27 | ✓ |
| X8 (4,-1,-1,-1,-1);(2,-1,-1) | 4,2 | 256,4 | ✗ |
| bicubic 型 (3,-1,-1,-1);(2,-1,-1) | 3,2 | 27,4 | ✗ |
| 交换序 | 3,6 | 27,432 | ✗ |

结论：非整数不是"瞬子数不整数"（拓扑计数必为整数），而是**把这些电荷套进了
不属于它们的 K3-fibration Yukawa 函数形式**，产出的是 junk，应拒绝而非输出。

## general Yukawa 层的真实边界（下一步）

general special geometry（HKTY (5.18)）给出：

```
K_{t̃i t̃j t̃k}(t̃) = (1/w0²) Σ_{l,m,n} (∂x_l/∂t̃_i)(∂x_m/∂t̃_j)(∂x_n/∂t̃_k) K_{x_l x_m x_n}(x)
```

其中 algebraic Yukawa `K_{x_l x_m x_n}` 在 large radius 的常数项就是交数张量
κ_{ijk}。要把 general Frobenius 周期推到整数瞬子数，必须显式输入：

1. **交数张量** κ_{111}, κ_{112}, κ_{122}, κ_{222}（4 个整数）——决定 Yukawa 的经典归一化；
2. **GKZ 判别式 / fan 三角剖分数据**——决定 algebraic Yukawa 的分母极点结构；
3. 由 (1)(2) + Frobenius 周期 → 完整 Yukawa 张量 → 镜像映射反演 → 二元 Möbius 反演 → 整数。

单参数情形这三项都退化：`κ=degree`、`判别式=1-zc⁻¹z`、`Jacobian=1+zΦ'`，
已被 `gkz_native.py` 全 general 实现（quintic 2875、bicubic 1053 等全整数）。
两参数的 κ 与判别式不再是电荷的单一函数，必须由上述拓宽输入给定。

## 双语与 DAG

- `zh/gkz_frobenius.py` / `en/gkz_frobenius.py`：代码 token 1537/1537 同构，零中文残留；
- `zh/verify_gkz_frobenius.py` / `en/verify_gkz_frobenius.py`：token 290/290 同构；
- `unified_pipeline.py`（zh/en）DAG S1 登记 `gkz_frobenius.py`、S3 登记
  `verify_gkz_frobenius.py`，无孤儿模块。
