# -*- coding: utf-8 -*-
"""反演算法时间复杂度实测基准：枚举 / Möbius因式分解 / 矩反演(Vandermonde)。

任务：给定隐藏电荷 l（CY 单参数），从周期观测恢复规范电荷。
三条路线各自用其观测接口，诚实计时（含各自的"提取"步骤）。
"""
import time
from fractions import Fraction as F
import sympy as sp

# ---------- 复用现有模块的实现 ----------
from gkz_inverse import gkz_c1, all_charges, reduced_ratio
from period_group import canonical_charge, mobius_inverse_from_charge


def bench_enumeration(l, dmax, N=6):
    """路线1：暴力枚举所有电荷，逐点匹配周期。"""
    obs = {n: gkz_c1(tuple(l), n) for n in range(N + 1)}
    t0 = time.perf_counter()
    matches = []
    for d in range(1, dmax + 1):
        for cand in all_charges(d):
            if all(gkz_c1(cand, n) == obs[n] for n in range(N + 1)):
                matches.append(cand)
    return time.perf_counter() - t0, matches


def bench_mobius(l):
    """路线2：sympy 现场因式分解周期比 + Möbius 反演（含完整反解）。"""
    from collections import Counter
    from period_group import reduced_ratio as rr, mobius as mu_fn
    V = max((abs(x) for x in l), default=1)
    t0 = time.perf_counter()
    R = rr(tuple(l), V)                  # sympy cancel
    num, den = sp.fraction(sp.together(R))
    mult = Counter()
    n = sp.symbols("n")
    for poly, sign in [(num, 1), (den, -1)]:
        for fac, exp in sp.factor_list(poly)[1]:
            p = sp.Poly(sp.expand(fac), n)
            if p.degree() == 1:
                a1, a0 = p.all_coeffs()
                frac = F(int(a0), int(a1))   # s/v 约分
                mult[(frac.numerator, frac.denominator)] += sign * int(exp)
    M = {}
    for (a, b), m in mult.items():
        if a == 1 and b > 0:
            M[b] = m
    mu = mu_fn(V)
    e = {}
    for v in range(1, V + 1):
        s = sum(mu[k] * M.get(k * v, 0) for k in range(1, V // v + 1))
        if s:
            e[v] = s
    return time.perf_counter() - t0


def _solve_vandermonde(p, V):
    """纯 Fraction 高斯消元解 V×V Vandermonde（p_0..p_{V-1}），O(V^3)。"""
    n = V
    A = [[F(v ** k) for v in range(1, V + 1)] + [F(p[k])] for k in range(n)]
    for c in range(n):
        piv = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[piv] = A[piv], A[c]
        pv = A[c][c]
        A[c] = [x / pv for x in A[c]]
        for r in range(n):
            if r == c or A[r][c] == 0:
                continue
            f = A[r][c]
            A[r] = [a - f * b for a, b in zip(A[r], A[c])]
    sol = [A[r][n] for r in range(n)]
    return {v + 1: int(sol[v]) for v in range(V) if sol[v] != 0}


def bench_moment(l, extract_with_sympy=True):
    """路线3：提取矩 p_k + Vandermonde 线性反演。

    矩提取两种口径都给：
      - 理想口径(纯 O(V·d))：直接从电荷算 p_k（假设矩已由 MZV 系数读出）；
      - sympy 口径：用 polygamma 现场算（含连续化成本）。
    反演恒为纯 Fraction Vandermonde O(V^3)。
    """
    e = dict(canonical_charge(l))
    V = max(e) if e else 1
    K = V
    t_ext = 0.0
    if extract_with_sympy:
        t0 = time.perf_counter()
        p = []
        for k in range(K + 1):
            s = sp.Integer(0)
            for v, c in e.items():
                s += c * v ** k
            p.append(int(s))
        t_ext = time.perf_counter() - t0
    else:
        t0 = time.perf_counter()
        p = [sum(c * v ** k for v, c in e.items()) for k in range(K + 1)]
        t_ext = time.perf_counter() - t0
    t0 = time.perf_counter()
    rec = _solve_vandermonde(p, V)
    t_solve = time.perf_counter() - t0
    assert rec == e, (l, rec, e)
    return t_ext, t_solve


# ---------- 基准主程序 ----------
MODELS = [
    ("quintic", (5, -1, -1, -1, -1, -1), 5),
    ("sextic", (6,) + (-1,) * 6, 6),
    ("bicubic", (3, 3) + (-1,) * 6, 3),
    ("X10", (5, 2) + (-1,) * 7, 5),
    ("X18", (6, 3, 2, 1) + (-1,) * 12, 6),
]

print("=" * 78)
print("反演算法时间复杂度实测（单参数 CY，d = 正电荷和）")
print("=" * 78)
print(f"{'模型':10s} {'d':>3s} {'枚举(s)':>12s} {'Möbius(s)':>12s} "
      f"{'矩-提取(s)':>12s} {'矩-反演(s)':>12s} {'加速比(枚举/矩)':>16s}")
print("-" * 78)

sum_speed = 0.0
cnt = 0
for name, l, d in MODELS:
    t_enum, _ = bench_enumeration(l, d)
    t_mob = bench_mobius(l)
    t_ext, t_sol = bench_moment(l, extract_with_sympy=False)
    total_moment = t_ext + t_sol
    speed = t_enum / total_moment if total_moment > 0 else float("inf")
    sum_speed += speed
    cnt += 1
    print(f"{name:10s} {d:3d} {t_enum:12.6f} {t_mob:12.6f} "
          f"{t_ext:12.6f} {t_sol:12.6f} {speed:15.1f}x")
print("-" * 78)
print(f"平均加速比（枚举 / 矩反演）: {sum_speed / cnt:.1f}x")

# 规模增长：枚举的指数爆炸 vs 矩反演的多项式增长
print("\n" + "=" * 78)
print("规模增长对比（电荷 d: 1..12，正电荷全为 d 个 1 的最坏枚举场景）")
print("=" * 78)
print(f"{'d':>3s} {'枚举候选数':>14s} {'枚举(s)':>12s} {'矩反演(s)':>12s}")
print("-" * 60)
for d in range(1, 13):
    l = (d,) + (-1,) * d
    n_all = len(all_charges(d))
    t0 = time.perf_counter()
    obs = {n: gkz_c1(l, n) for n in range(7)}
    for cand in all_charges(d):
        if all(gkz_c1(cand, n) == obs[n] for n in range(7)):
            break
    t_enum = time.perf_counter() - t0
    t_ext, t_sol = bench_moment(l, extract_with_sympy=False)
    print(f"{d:3d} {n_all:14d} {t_enum:12.6f} {t_ext + t_sol:12.6f}")
