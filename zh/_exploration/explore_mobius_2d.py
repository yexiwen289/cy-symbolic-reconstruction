#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""验证二维 Möbius 规范反演：从周期比 R_i, R_j 的零极点重数恢复规范电荷。

不硬编码电荷：R 由 sympy 从周期系数现场构造并分解。
"""
from __future__ import annotations
from fractions import Fraction as F
from math import gcd
import sympy as sp
from explore_multiparam import canon, canonical_multi

i, j = sp.symbols("i j")


def period_ratio_expr(cols, axis):
    """R = c_{n+e_axis}/c_n 的 sympy 有理式，由阶乘比直接展开。"""
    delta = (1, 0) if axis == 0 else (0, 1)
    num, den = sp.Integer(1), sp.Integer(1)
    for (a, b) in cols:
        d = a * delta[0] + b * delta[1]   # ⟨w, delta⟩
        # 比值 (⟨w,n+d⟩)!/(⟨w,n⟩)!：d>0 时乘 ∏_{s=1}^{d}(⟨w,n⟩+s)，d<0 时除
        for s in range(1, abs(d) + 1):
            lin = a * i + b * j + (s if d > 0 else -s)
            if d > 0:
                num *= lin
            else:
                den *= lin
    return sp.cancel(num / den)


def factor_multiplicities(expr):
    """提取 R 中一次因子 (A i + B j + S) 的本原方向重数。

    返回 dict {(a',b'): {s': mult}}，方向按首非零分量归一化到正。
    """
    num, den = sp.fraction(sp.together(expr))
    mult = {}   # (a',b',s') -> 净重数
    for poly, sign in [(num, 1), (den, -1)]:
        facs = sp.factor_list(sp.expand(poly))[1]
        for fac, exp in facs:
            p = sp.Poly(sp.expand(fac), i, j)
            if p.total_degree() != 1:
                continue
            A, B, S = int(p.coeff_monomial(i)), int(p.coeff_monomial(j)), int(p.coeff_monomial(1))
            g = gcd(gcd(abs(A), abs(B)), abs(S))
            if g == 0:
                continue
            A, B, S = A // g, B // g, S // g
            # 方向归一化：首非零分量为正（同时翻转 S）
            if A < 0 or (A == 0 and B < 0):
                A, B, S = -A, -B, -S
            mult[(A, B, S)] = mult.get((A, B, S), 0) + sign * int(exp)
    by_dir = {}
    for (a, b, s), m in mult.items():
        by_dir.setdefault((a, b), {})[s] = m
    return by_dir


def mobius(limit):
    mu = {}
    for k in range(1, limit + 1):
        m, cnt, sf, p = k, 0, True, 2
        while p * p <= m:
            if m % p == 0:
                cnt += 1
                m //= p
                if m % p == 0:
                    sf = False
                    break
            p += 1
        if m > 1:
            cnt += 1
        mu[k] = 0 if not sf else (-1) ** cnt
    return mu


def recover(cols, V=8):
    """从 R_i, R_j 分解恢复规范电荷。返回 (恢复值, 同方向一致性)。"""
    e_true = canonical_multi(cols)
    dirs_i = factor_multiplicities(period_ratio_expr(cols, 0))
    dirs_j = factor_multiplicities(period_ratio_expr(cols, 1))
    # 合并两个方向的分解；对同一方向，取 s'=1 支为 M，并核对所有 s' 重数相等
    all_dirs = {}
    for d in (dirs_i, dirs_j):
        for w, sms in d.items():
            all_dirs.setdefault(w, {}).update(sms)
    M = {}
    consistent = True
    for w, sms in all_dirs.items():
        base = sms.get(1, 0)
        if any(m != base for s, m in sms.items() if s >= 1):
            consistent = False
        if base:
            M[w] = base
    mu = mobius(V)
    e_rec = {}
    for w in set(M) | set(e_true):
        a, b = w
        s = 0
        for k in range(1, V + 1):
            kw = (a * k, b * k)
            # kw 必须仍在同一半平面代表（首非零正），k>0 保持
            s += mu[k] * M.get(kw, 0)
        if s:
            e_rec[w] = s
    return e_true, e_rec, consistent, M


def main():
    cases = [
        ("quintic_2p", [(5, 0), (-1, -1), (-1, -1), (-1, -1), (-1, -1), (-1, -1)]),
        ("bicubic", [(3, 3), (-1, 0), (-1, 0), (-1, 0), (0, -1), (0, -1), (0, -1)]),
        ("X18_2p", [(6, -1, -2, -3)[k] for k in range(0)]),  # placeholder
    ]
    # 用已有两参数模型的真实电荷（l1,l2 打包成列向量）
    models = [
        ("bicubic", [(3, -1, -1, -1), (3, -1, -1, -1)]),
        ("X12", [(4, -2, -1, -1), (3, -1, -1, -1)]),
        ("X18", [(6, -1, -2, -3), (3, -1, -1, -1)]),
        ("quintic_slice", [(5, -1, -1, -1, -1, -1), (3, -1, -1, -1)]),
    ]
    ok = 0
    for name, (l1, l2) in models:
        cols = list(zip(l1, l2))
        e_true, e_rec, consistent, M = recover(cols, V=8)
        match = e_true == e_rec
        if match and consistent:
            ok += 1
        print(f"[{name}] consistency={consistent} match={match}")
        print(f"  true  = {e_true}")
        print(f"  rec   = {e_rec}")
        print(f"  M     = {M}")
    print(f"\n判定: {ok}/{len(models)} {'PASS' if ok == len(models) else 'CHECK'}")


if __name__ == "__main__":
    main()
