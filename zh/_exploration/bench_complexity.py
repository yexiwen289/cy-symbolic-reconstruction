# -*- coding: utf-8 -*-
"""复杂度量级分析：用候选数（枚举，精确可数）与多项式次数（因式分解/线性代数）
给出三条反演路线的渐近复杂度，并对实际计时做 log-log 拟合验证。

枚举法候选数 = |all_charges(d)| = 分拆数 p(d)^2 量级 ~ exp(2π√(2d/3))。
Möbius 法 = sympy 因式分解次数 ~ d^2 的多项式 ≈ 次指数（sympy FLINT/Zassenhaus）。
矩反演 = 提取 V 个矩 O(V·d) + Vandermonde 消元 O(V^3)，V ≤ d，故 O(d^3) 多项式。
"""
import math, time
from fractions import Fraction as F
from gkz_inverse import all_charges, gkz_c1

# 分拆数 p(n)：DP，p(n)=Σ_{k>=1}(-1)^{k+1}[p(n-g1)+p(n-g2)]，g1=k(3k-1)/2, g2=k(3k+1)/2
def partition_number(n):
    parts = [1] + [0] * n
    for m in range(1, n + 1):
        s, k = 0, 1
        while True:
            g1 = k * (3 * k - 1) // 2
            g2 = k * (3 * k + 1) // 2
            if g1 > m and g2 > m:
                break
            sign = 1 if k % 2 else -1
            if g1 <= m:
                s += sign * parts[m - g1]
            if g2 <= m:
                s += sign * parts[m - g2]
            k += 1
        parts[m] = s
    return parts[n]


def solve_vandermonde(V):
    """纯 Fraction 高斯消元 O(V^3)，用任意右端测消元耗时。"""
    n = V
    A = [[F(v ** k) for v in range(1, V + 1)] + [F(k + 1)] for k in range(n)]
    for c in range(n):
        piv = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[piv] = A[piv], A[c]
        pv = A[c][c]
        A[c] = [x / pv for x in A[c]]
        for r in range(n):
            if r != c and A[r][c]:
                f = A[r][c]
                A[r] = [a - f * b for a, b in zip(A[r], A[c])]


def main():
    print("=" * 76)
    print("三条反演路线复杂度量级")
    print("=" * 76)
    print(f"{'d':>3s} {'p(d)':>8s} {'枚举候选=p(d)^2':>16s} {'矩反演 O(V^3)':>14s} {'枚举/矩 候选比':>16s}")
    print("-" * 76)
    for d in [4, 6, 8, 10, 12, 16, 20, 24]:
        p = partition_number(d)
        cand = p * p
        v3 = d ** 3
        print(f"{d:3d} {p:8d} {cand:16d} {v3:14d} {cand / v3:15.1f}x")
    print("-" * 76)
    print("枚举 ~ exp(2π√(2d/3))，矩反演 ~ d^3：d 越大，指数/多项式鸿沟越悬殊。\n")

    # log-log 拟合矩反演实测计时指数（用消元，纯计算）
    print("矩反演 Vandermonde 消元实测（V=1..40），log-log 拟合指数应 ≈ 3：")
    vs, ts = [], []
    for V in [4, 8, 12, 16, 20, 24, 28, 32, 36, 40]:
        t0 = time.perf_counter()
        for _ in range(20):
            solve_vandermonde(V)
        dt = (time.perf_counter() - t0) / 20
        vs.append(math.log(V)); ts.append(math.log(dt))
    n = len(vs)
    mx = sum(vs) / n; my = sum(ts) / n
    slope = sum((a - mx) * (b - my) for a, b in zip(vs, ts)) / sum((a - mx) ** 2 for a in vs)
    print(f"  拟合指数 α = {slope:.2f}  (理论 O(V^3) → α≈3)")
    print(f"  即 V 翻倍，耗时约 ×{2 ** slope:.1f}")


if __name__ == "__main__":
    main()
