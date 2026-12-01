#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""系数域锚定求解器 —— 纯精确 Fraction 版（构造性整数证明）。

与 sr_coefficient_solver.py（mpmath 数值版）的区别：
  数值版：target = mpmath y111 系数，80 dps  lu_solve，整数性为数值近整数 1.7e-36。
  本模块：target = x18_exact 的 Fraction y111 系数（分母==1），A 为整数矩阵，
          用 Fraction 高斯消元精确求解，n 的每个分母必须为 1 —— 构造性整数证明，
          零浮点、零 dps 参数，彻底消除精度墙。

数学结构（A 的构造由 Yukawa 全纯性 + DVV 锁定，无数据估计参数）：
  y111 - 9 = sum_{j,k} j^3 n_{j,k} Q_{jk}/(1-Q_{jk}),  Q_{jk}=q1^j q2^k
  => c_{a,b} = [q1^a q2^b](y111-9) = sum_{m|gcd(a,b)} (a/m)^3 n_{a/m,b/m}
  写成 A n = c：A[(j,k),(j/m,k/m)] += (j/m)^3,  c[(j,k)] = [q1^j q2^k](y111-9)。
  这是下三角整数系统；其逆恰为 Möbius 反演矩阵（由 sr_formal_verification.py
  以 sympy 符号证明 A·M = I）。

诚实边界：
  1. 与 Möbius 反演数学等价，不是新物理公式；贡献是把反演重述为锚定基下的
     精确线性识别，并给出构造性整数证书。
  2. y111 来自 GKZ 数据，仍是反演机而非发现机。
  3. target 的精确整数性来自 x18_exact 的 Fraction 引擎（零浮点）。
"""
from fractions import Fraction as F

import x18_exact as E


def keys_for(dmax):
    """未知量 (j,k) 的指标集：j>=1, k>=0, j+k<=dmax。"""
    return [(j, k) for j in range(1, dmax + 1)
            for k in range(0, dmax + 1) if j + k <= dmax]


def build_exact_system(y, dmax):
    """用精确整数构造锚定系统 A n = c。

    返回 (keys, A, c)：A 为 list[list[Fraction]]（实际全为整数），
    c 为 list[Fraction]（取自 Fraction y111 系数）。
    """
    keys = keys_for(dmax)
    idx = {key: i for i, key in enumerate(keys)}
    m = len(keys)
    A = [[F(0)] * m for _ in range(m)]
    c = [F(0)] * m
    for j, k in keys:
        ri = idx[(j, k)]
        for d in range(1, j + 1):
            if j % d == 0 and k % d == 0:
                sub = (j // d, k // d)
                if sub in idx:
                    A[ri][idx[sub]] += F((j // d) ** 3)
        c[ri] = y.get((j, k), F(0))
    return keys, A, c


def solve_exact(A, c):
    """Fraction 高斯-约当消元，精确求解 A n = c（无主元扰动、无精度损失）。

    返回 n 列表（Fraction）。若 A 奇异则抛 ValueError。
    """
    m = len(c)
    # 增广矩阵：A | c
    aug = [list(A[i]) + [c[i]] for i in range(m)]
    col = 0
    for row in range(m):
        # 选主元（本系统下三角，对角 (j,k) 对应 j^3 != 0）
        piv = None
        for r in range(row, m):
            if aug[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ValueError("singular anchored matrix at column %d" % col)
        aug[row], aug[piv] = aug[piv], aug[row]
        pv = aug[row][col]
        aug[row] = [v / pv for v in aug[row]]
        for r in range(m):
            if r != row and aug[r][col] != 0:
                factor = aug[r][col]
                aug[r] = [aug[r][t] - factor * aug[row][t] for t in range(m + 1)]
        col += 1
    return [aug[i][m] for i in range(m)]


def solve_and_certify(N=18, dmax=15):
    """端到端：纯 GKZ 的 Fraction y111 -> 精确求解 -> 整数证书。

    返回 (n_dict, report_dict)。n_dict 的键为 (j,k)，值为 Fraction。
    """
    y = E.yukawa111(N)
    keys, A, c = build_exact_system(y, dmax)
    nvec = solve_exact(A, c)
    n = {key: nvec[i] for i, key in enumerate(keys)}

    report = {
        "method": "exact coefficient-domain anchored solve (pure Fraction)",
        "N": N, "dmax": dmax,
        "num_unknowns": len(n),
        "y111_coeffs": len(y),
        "y111_noninteger_coeffs": sum(1 for v in y.values() if v.denominator != 1),
        "n_noninteger": sum(1 for v in n.values() if v.denominator != 1),
        "constructive_integrality": all(v.denominator == 1 for v in n.values()),
        "float_parameters": 0,
    }
    return n, report


def mobius_matches(n_exact, dmax):
    """交叉核对：精确线性解 == x18_exact 的 Möbius 反演（逐项 Fraction 相等）。"""
    y = E.yukawa111(dmax + 3)
    n_mob = E.instantons_from_y111(y, dmax)
    bad = [key for key in n_exact if n_exact[key] != n_mob.get(key)]
    return len(bad) == 0, bad


if __name__ == "__main__":
    import json
    import os
    import time

    t0 = time.time()
    n, rep = solve_and_certify(N=18, dmax=15)
    rep["elapsed_sec"] = round(time.time() - t0, 2)

    here = os.path.dirname(os.path.abspath(__file__))
    truth_path = os.path.join(here, "..", "en", "results2", "x18_new_instantons.json")
    if not os.path.exists(truth_path):
        truth_path = os.path.join(here, "results2", "x18_new_instantons.json")
    truth = json.load(open(truth_path))["new_instantons"]
    exact_hits = sum(1 for key, v in n.items()
                     if "%d,%d" % key in truth and v == F(truth["%d,%d" % key]))
    rep["truth_items"] = exact_hits
    rep["truth_exact_equality"] = exact_hits == len(truth)

    ok_mob, bad = mobius_matches(n, 15)
    rep["mobius_exact_equality"] = ok_mob
    rep["mobius_mismatch"] = len(bad)

    print("=" * 70)
    print("系数域求解器 · 纯 Fraction 构造性整数证明")
    print("=" * 70)
    for k, v in rep.items():
        print("  %-28s %s" % (k, v))
    print("\n  n_(13,2) =", n[(13, 2)])
    print("  n_(14,1) =", n[(14, 1)])
    print("\n  RESULT:", "PASS" if (rep["constructive_integrality"]
          and rep["truth_exact_equality"] and ok_mob) else "FAIL")
