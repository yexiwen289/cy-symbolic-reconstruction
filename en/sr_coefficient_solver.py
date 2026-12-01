#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""系数域锚定求解器：让 SR 从纯 GKZ 数据端到端输出瞬子数。

与 equation_basis.py 的本质区别：

  equation_basis.py（采样域 SR）：
    target = 用已知瞬子数 nd 构造的 y111 / e^{-K} 采样值
    -> lstsq 拟合 -> 把 nd 拟合回来（自洽回放，验证可识别性）
    局限：target 依赖 nd，不能算未知数；采样域有截断误差与共线性。

  sr_coefficient_solver.py（系数域 SR，本文件）：
    target = yukawa111(N) 的 q-级数系数 c_{a,b}，纯 GKZ 数据，不含任何瞬子数
    -> 把 Yukawa 全纯性+DVV 锁定的 Lambert 等比结构写成线性方程组 A n = c
    -> 高精度求解 n_{j,k}（真正的"输出"，可直接算文献空白区）

数学结构（A 的构造由物理方程锁定，无数据估计参数）：
  y111 - 9 = sum_{j,k} j^3 n_{j,k} Q_{jk}/(1-Q_{jk}),  Q_{jk}=q1^j q2^k
  => c_{a,b} = [q1^a q2^b](y111-9) = sum_{m|gcd(a,b)} (a/m)^3 n_{a/m,b/m}
  这是关于 n 的下三角线性系统；解它等价于 Möbius 反演，但以"锚定基下
  线性识别"的形式呈现，且可用标准线性代数工具与稳定性诊断。

关键工程点：
  必须用 mpmath 高精度（>= 80 dps）构造并求解。高阶 n 达 1e29，
  double 只有 15-16 位有效数字，转 float 会丢低位（实测 dmax=15 时
  12 项偏差，最大 1e13）。80 dps 下 92/92 精确匹配真表。

诚实边界：
  1. 这与 Möbius 反演数学等价，不是新的物理公式；贡献是把"反演"重述为
     "锚定复合基下的线性识别"，并给出可移植的求解框架。
  2. y111 本身来自 GKZ 数据，故仍是反演机而非发现机（几何/方法均已知）。
  3. 浮点/低精度求解在高阶会失败，整数性证据依赖高精度设置。
"""
import sys
import time
import json
import mpmath as mp

# 关键：必须先设 dps 再 import x18_formal。
# x18_formal 在模块加载时把全局 dps 设为 50；若先 import 后设 80，
# 其内部幂级数工具链仍按加载时的精度工作，高阶 N>=18 会丢低位。
mp.mp.dps = 80
import x18_formal as X


def yukawa_coefficients(N, dps=80):
    """纯 GKZ 生成 y111 的 q-级数系数（不含任何瞬子数输入）。"""
    old = mp.mp.dps
    mp.mp.dps = dps
    try:
        return X.yukawa111(N)
    finally:
        mp.mp.dps = old


def build_anchored_system(y, dmax):
    """把 Yukawa 全纯性锁定的 Lambert 等比结构写成 A n = c。

    返回 (keys, A, c)：keys 为 (j,k) 列表，A 为 mp.matrix，c 为 mp.matrix 列向量。
    A 的元素由 a^3 / (a/m)^3 的等比关系锁定，没有任何数据估计参数。
    """
    keys = [(j, k) for j in range(1, dmax + 1) for k in range(0, dmax + 1)
            if j + k <= dmax]
    idx = {key: i for i, key in enumerate(keys)}
    A = mp.matrix(len(keys))
    c = mp.matrix(len(keys), 1)
    for j in range(1, dmax + 1):
        for k in range(0, dmax + 1):
            if j + k > dmax:
                continue
            ri = idx[(j, k)]
            for m in range(1, j + 1):
                if j % m == 0 and k % m == 0:
                    sub = (j // m, k // m)
                    if sub in idx:
                        A[ri, idx[sub]] += mp.mpf((j // m) ** 3)
            c[ri] = mp.re(y.get((j, k), mp.mpf(0)))
    return keys, A, c


def solve_instantons(y, dmax):
    """锚定复合基下的线性识别：从 GKZ 系数 c 解出瞬子数 n。"""
    keys, A, c = build_anchored_system(y, dmax)
    n = mp.lu_solve(A, c)
    out = {}
    for key, v in zip(keys, n):
        out[key] = mp.re(v)
    return out


def diagnose(dmax=15, N=18, dps=80, truth_json=None):
    mp.mp.dps = dps
    t0 = time.time()
    y = yukawa_coefficients(N, dps)
    t_y = time.time() - t0
    n = solve_instantons(y, dmax)

    max_dev = max(abs(v - mp.nint(v)) for v in n.values())
    report = {
        "method": "coefficient-domain anchored linear solve (Yukawa holomorphy + DVV)",
        "dmax": dmax, "N": N, "dps": dps,
        "y111_gen_sec": round(t_y, 2),
        "num_unknowns": len(n),
        "max_integer_deviation": mp.nstr(max_dev, 6),
        "all_integer": bool(max_dev < mp.mpf("1e-20")),
    }
    if truth_json:
        truth = json.load(open(truth_json))["new_instantons"]
        devs = []
        for key, v in n.items():
            kk = "%d,%d" % key
            if kk in truth:
                devs.append(abs(v - truth[kk]) / max(1, abs(truth[kk])))
        if devs:
            report["truth_items"] = len(devs)
            report["max_rel_err_vs_truth"] = mp.nstr(max(devs), 6)
    return report, n


if __name__ == "__main__":
    import os
    # 用完整 92 项表（en/results2 是权威版；zh 的表是旧的 38 项）
    here = os.path.dirname(os.path.abspath(__file__))
    truth = os.path.join(here, "..", "en", "results2", "x18_new_instantons.json")
    if not os.path.exists(truth):
        truth = os.path.join(here, "results2", "x18_new_instantons.json")
    rep, n = diagnose(dmax=15, N=18, dps=80, truth_json=truth)
    print("=" * 70)
    print("系数域锚定求解：SR 从纯 GKZ y111 端到端输出瞬子数")
    print("=" * 70)
    for k, v in rep.items():
        print("  %-26s %s" % (k, v))
    print("\n抽样高阶新数：")
    for key in [(11, 4), (13, 2), (14, 1), (7, 8)]:
        if key in n:
            print("  n%-8s = %s" % (str(key), mp.nstr(mp.re(n[key]), 30)))
