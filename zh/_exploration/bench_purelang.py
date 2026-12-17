# -*- coding: utf-8 -*-
"""同语言公平对比：两条反演路线都用纯 Python 解释器循环，零 sympy、零 C 内核。

共同输入：周期比 R(n)=num/den 的整数系数多项式（低次到高次）。
共同任务：恢复规范电荷 e={v:e_v}。

路线 B（因式分解/前人思路的纯Python版）：
    枚举一次因子 (v n+s)，v∈[1,d], s∈[1,v], gcd(v,s)=1，
    综合除法检验整除并降次，统计既约 (s,v) 重数，取 s=1 支定义 M(v)，Möbius 反演。
    复杂度：O(d^2) 候选 × O(d) 除法 = O(d^3)。

路线 C（矩反演/我们的方法，纯Python）：
    log 泰勒递推提取矩 q_k，解 V×V 线性系统 A e = q。
    复杂度：O(V^2) 提矩 + O(V^3) 解 sys。

d = 周期比次数（正电荷之和）；V = 支撑上界（不同正电荷个数）。
真实 GKZ 模型 d 大而 V 小；单列模型 d=V。
"""
import sys, time
from math import gcd

sys.path.insert(0, '..')
from bench_fair import build_R, log_coeffs, solve_frac
from period_group import mobius


def to_int_poly(poly):
    """Fraction 系数 -> 整数系数（通分）。"""
    from math import lcm
    den = 1
    for x in poly:
        den = lcm(den, x.denominator)
    return [int(x * den) for x in poly]


# ---------- 路线 B：纯 Python 因式分解 ----------
def div_linear(coeffs, v, s):
    """整数系数多项式（低->高）除以 (v*n+s)，整除返回整系数商，否则 None。"""
    c = list(coeffs)
    deg = len(c) - 1
    q = [0] * deg
    if deg == 0 or c[deg] % v:
        return None
    q[deg - 1] = c[deg] // v
    for i in range(deg - 1, 0, -1):
        t = c[i] - s * q[i]
        if t % v:
            return None
        q[i - 1] = t // v
    if c[0] - s * q[0] != 0:
        return None
    return q


def factor_inverse_pure(num_i, den_i, Vmax):
    """纯 Python 因式分解反演。num_i/den_i 整数系数，Vmax=v 上界。"""
    from collections import Counter
    mult = Counter()
    for poly, sign in [(num_i, 1), (den_i, -1)]:
        cur = list(poly)
        progress = True
        while len(cur) > 1 and progress:
            progress = False
            vmax = min(len(cur) - 1, Vmax)
            for v in range(1, vmax + 1):
                for s in range(1, v + 1):
                    if gcd(v, s) != 1:
                        continue
                    while len(cur) > 1:
                        q = div_linear(cur, v, s)
                        if q is None:
                            break
                        mult[(s, v)] += sign
                        cur = q
                        progress = True
                if len(cur) <= 1:
                    break
    M = {v: mult[(1, v)] for v in range(1, Vmax + 1) if mult.get((1, v), 0)}
    mu = mobius(Vmax)
    e = {}
    for v in range(1, Vmax + 1):
        val = sum(mu[k] * M.get(k * v, 0) for k in range(1, Vmax // v + 1))
        if val:
            e[v] = val
    return e


# ---------- 路线 C：纯 Python 矩反演 ----------
def moment_inverse_pure(num_i, den_i, Vmax):
    """纯 Python 矩反演：log 提矩 + 解 Vmax×Vmax 系统。"""
    num = [__import__('fractions').Fraction(x) for x in num_i]
    den = [int(x) for x in den_i]
    den_f = [__import__('fractions').Fraction(x) for x in den]
    ln, ld_ = log_coeffs(num, Vmax), log_coeffs(den_f, Vmax)
    q = [ln[k - 1] - ld_[k - 1] for k in range(1, Vmax + 1)]
    A = [[__import__('fractions').Fraction(0)] * Vmax for _ in range(Vmax)]
    for ki, k in enumerate(range(1, Vmax + 1)):
        for vi, v in enumerate(range(1, Vmax + 1)):
            H = sum((__import__('fractions').Fraction(1, s ** k) for s in range(1, v + 1)),
                    __import__('fractions').Fraction(0))
            A[ki][vi] = __import__('fractions').Fraction((-1) ** (k + 1), k) * \
                        __import__('fractions').Fraction(v ** k) * H
    sol = solve_frac(A, q)
    if sol is None:
        return None
    return {v: sol[v - 1] for v in range(1, Vmax + 1) if sol[v - 1]}


def models():
    out = []
    for d in (5, 6, 12, 20, 40):
        out.append((f"单列 d={d}", {1: -d, d: 1}))
    for V in (4, 6):
        e = {v: 1 for v in range(2, V + 1)}
        e[1] = -sum(e.values())
        out.append((f"多列 支撑1..{V} (d={sum(v*c for v,c in e.items()) if False else V*(V+1)//2-1+V})", e))
    return out


def main():
    print("同语言（纯Python）公平对比：因式分解 vs 矩反演")
    print(f"{'模型':>16s} {'d':>4s} {'B因式(s)':>10s} {'C矩反(s)':>10s} {'B/C':>8s}  校验")
    print("-" * 64)
    for name, e in models():
        num_i = to_int_poly(build_R(e)[0])
        den_i = to_int_poly(build_R(e)[1])
        d = len(num_i) - 1
        Vmax = d  # 两者都不知道答案，用次数作上界（严格公平）
        t0 = time.perf_counter()
        eB = factor_inverse_pure(num_i, den_i, Vmax)
        tB = time.perf_counter() - t0
        t0 = time.perf_counter()
        eC = moment_inverse_pure(num_i, den_i, Vmax)
        tC = time.perf_counter() - t0
        okB = eB == e
        okC = all(F(x) == 0 for x in []) if False else (eC == e)
        ratio = tB / tC if tC > 0 else float('inf')
        print(f"{name:>16s} {d:4d} {tB:10.5f} {tC:10.5f} {ratio:7.1f}x  "
              f"B:{'OK' if okB else 'FAIL'} C:{'OK' if okC else 'FAIL'}", flush=True)


# 矩反演纯 Python（复用 bench_fair 的 Fraction 版，但支撑用上界 Vmax）
def moment_inverse_pure(num_i, den_i, V):
    num = [_F(x) for x in num_i]
    den = [_F(x) for x in den_i]
    K = V
    ln, ld = log_coeffs(num, K), log_coeffs(den, K)
    q = [ln[k - 1] - ld[k - 1] for k in range(1, K + 1)]
    A = [[_F(0)] * K for _ in range(K)]
    for ki, k in enumerate(range(1, K + 1)):
        for vi, v in enumerate(range(1, K + 1)):
            H = sum((_F(1, s ** k) for s in range(1, v + 1)), _F(0))
            A[ki][vi] = _F((-1) ** (k + 1), k) * _F(v ** k) * H
    sol = solve_frac(A, q)
    if sol is None:
        return None
    return {v: int(sol[vi]) for vi, v in enumerate(range(1, K + 1)) if sol[vi]}


from fractions import Fraction as _F

if __name__ == '__main__':
    # 命令行可指定 d 列表，默认小规模
    args = [int(x) for x in sys.argv[1:]] or [5, 6, 12]
    print("同语言（纯 Python）公平对比：因式分解 vs 矩反演")
    print(f"{'d':>4s} {'B因式(s)':>10s} {'C矩反(s)':>10s} {'B/C':>8s}  校验")
    print("-" * 50)
    for d in args:
        e = {1: -d, d: 1}
        num_i = to_int_poly(build_R(e)[0])
        den_i = to_int_poly(build_R(e)[1])
        t0 = time.perf_counter()
        eB = factor_inverse_pure(num_i, den_i, d)
        tB = time.perf_counter() - t0
        t0 = time.perf_counter()
        eC = moment_inverse_pure(num_i, den_i, d)
        tC = time.perf_counter() - t0
        print(f"{d:4d} {tB:10.5f} {tC:10.5f} {tB/tC:7.1f}x  "
              f"B:{'OK' if eB==e else 'FAIL'} C:{'OK' if eC==e else 'FAIL'}", flush=True)
