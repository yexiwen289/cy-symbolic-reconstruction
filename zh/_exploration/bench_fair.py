# -*- coding: utf-8 -*-
"""公平端到端基准：三条反演路线从同一份周期数据出发，各自完成提取+反演。

输入：周期比 R(n)=c_{n+1}/c_n 的展开多项式 num/den（有理系数）。
输出：规范电荷 e={v: e_v}。

路线 B（前人最强）：sympy 因式分解 num/den -> 读因子 -> 电荷。
路线 C（矩反演，纯有理）：log 泰勒递推提取矩 q_k -> 有理线性解 -> 电荷。
"""
import sys, time
from fractions import Fraction as F
import sympy as sp

n = sp.symbols('n')


def polymul(a, b):
    r = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if not x:
            continue
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def build_R(e):
    """e={v:ev} -> num,den 的多项式系数(低次到高次, Fraction)。"""
    num, den = [F(1)], [F(1)]
    for v, ev in sorted(e.items()):
        poly = [F(1)]
        for s in range(1, v + 1):
            poly = polymul(poly, [F(s), F(v)])  # (v*n + s)
        if ev > 0:
            for _ in range(ev):
                num = polymul(num, poly)
        else:
            for _ in range(-ev):
                den = polymul(den, poly)
    return num, den


def log_coeffs(poly, K):
    """poly=[p0,p1,..], p0!=0 -> [L_1..L_K], L_k=[n^k] log(poly)。

    用 (1+u)(log(1+u))' = u' 的递推，全程 Fraction。
    """
    p0 = poly[0]
    u = [poly[k] / p0 for k in range(len(poly))]
    C = [F(0)] * (K + 1)  # C_m = [n^m] (log poly)'
    for m in range(K):
        s = (m + 1) * u[m + 1] if m + 1 < len(u) else F(0)
        for i in range(1, m + 1):
            s -= u[i] * C[m - i]
        C[m] = s
    return [C[k - 1] / k for k in range(1, K + 1)]


def solve_frac(A, b):
    sz = len(b)
    M = [[A[i][j] for j in range(sz)] + [b[i]] for i in range(sz)]
    for c in range(sz):
        piv = next((r for r in range(c, sz) if M[r][c]), None)
        if piv is None:
            return None
        M[c], M[piv] = M[piv], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for r in range(sz):
            if r != c and M[r][c]:
                f = M[r][c]
                M[r] = [a - f * bb for a, bb in zip(M[r], M[c])]
    return [M[i][sz] for i in range(sz)]


def moment_inverse(num, den, support):
    """路线 C：log 泰勒提矩 q_k -> 解 A e = q，A_{kv}=((-1)^(k+1)/k) v^k H_v^(k)。"""
    K = len(support)
    ln, ld = log_coeffs(num, K), log_coeffs(den, K)
    q = [ln[k - 1] - ld[k - 1] for k in range(1, K + 1)]
    A = [[F(0)] * K for _ in range(K)]
    for ki, k in enumerate(range(1, K + 1)):
        for vi, v in enumerate(support):
            H = sum((F(1, s ** k) for s in range(1, v + 1)), F(0))
            A[ki][vi] = F((-1) ** (k + 1), k) * F(v ** k) * H
    sol = solve_frac(A, q)
    if sol is None:
        return None
    return {v: sol[vi] for vi, v in enumerate(support)}


def factor_inverse(num, den):
    """路线 B：sympy 因式分解 num/den -> 一次因子读出电荷。"""
    pn = sum((sp.Integer(int(x)) * n ** i for i, x in enumerate(num)), sp.Integer(0))
    pd = sum((sp.Integer(int(x)) * n ** i for i, x in enumerate(den)), sp.Integer(0))
    e = {}
    for poly, sgn in [(pn, 1), (pd, -1)]:
        _, facs = sp.factor_list(poly)
        for f, exp in facs:
            p = sp.Poly(f, n)
            if p.degree() == 1:
                a, = [c for c in p.all_coeffs()[:-1]]  # a*n+b
                v = int(a)
                if v > 0:
                    e[v] = e.get(v, 0) + sgn * int(exp)
    return {v: ev for v, ev in e.items() if ev}


def models():
    out = []
    for d in (5, 6, 12, 20, 40, 60):
        out.append((f"d={d} 单列", {1: -d, d: 1}))
    V = 6
    big = {v: 1 for v in range(2, V + 1)}
    big[1] = -sum(big.values())
    out.append((f"支撑1..{V} 多列", big))
    return out


def main():
    only = set(int(x) for x in sys.argv[1:]) if len(sys.argv) > 1 else None
    print("公平端到端基准：输入=R(n)多项式系数，输出=规范电荷")
    print(f"{'模型':>16s} {'deg':>4s} {'支撑':>10s} {'构造s':>8s} {'矩反演s':>9s} {'因式s':>9s} {'加速':>8s}  校验")
    print("-" * 84)
    for idx, (name, e) in enumerate(models()):
        if only is not None and idx not in only:
            continue
        t0 = time.perf_counter()
        num, den = build_R(e)
        t_build = time.perf_counter() - t0
        support = sorted(e.keys())
        t0 = time.perf_counter()
        eC = moment_inverse(num, den, support)
        tC = time.perf_counter() - t0
        t0 = time.perf_counter()
        eB = factor_inverse(num, den)
        tB = time.perf_counter() - t0
        okC = (eC == e)
        okB = (eB == e)
        spd = tB / tC if tC > 0 else float('inf')
        sup = str(support) if len(support) <= 5 else f"{support[0]}..{support[-1]}({len(support)})"
        print(f"{name:>16s} {len(num)-1:4d} {sup:>10s} {t_build:8.4f} {tC:9.4f} {tB:9.4f} {spd:7.1f}x  C:{'OK' if okC else 'FAIL'} B:{'OK' if okB else 'FAIL'}")


if __name__ == '__main__':
    main()
