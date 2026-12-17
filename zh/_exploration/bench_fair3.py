# -*- coding: utf-8 -*-
"""加入模CRT求解器：把有理线性解的大整数膨胀换成小整数运算。

路线 B  : 前人最强 pole_zero_mobius（sympy 因式分解+Möbius）
路线 C1 : 矩反演 + Fraction 高斯消元（大整数膨胀）
路线 C2 : 矩反演 + 模素数消元 + CRT（小整数，本工作优化）
"""
import sys, time
from math import prod
sys.path.insert(0, '..')
import period_group as pg
import bench_fair as bf


def frac_mod(fr, P):
    return (fr.numerator % P) * pow(fr.denominator % P, -1, P) % P


def solve_mod(A, q, V, bound):
    """模素数消元+CRT：跳过使矩阵奇异的素数，累积非奇异素数直到模数 > 4*bound+1。"""
    n = len(q)
    primes, residues, Mmod = [], [], 1
    P = V + 1
    target = 4 * bound + 1
    while Mmod <= target:
        if not all(P % d for d in range(2, int(P ** 0.5) + 1)):
            P += 1
            continue
        M = [[frac_mod(A[i][j], P) for j in range(n)] + [frac_mod(q[i], P)] for i in range(n)]
        singular = False
        try:
            for c in range(n):
                piv = next(r for r in range(c, n) if M[r][c] % P)
                M[c], M[piv] = M[piv], M[c]
                inv = pow(M[c][c], -1, P)
                M[c] = [x * inv % P for x in M[c]]
                for r in range(n):
                    if r != c and M[r][c] % P:
                        f = M[r][c]
                        M[r] = [(a - f * b) % P for a, b in zip(M[r], M[c])]
        except StopIteration:
            singular = True
        if not singular:
            primes.append(P)
            Mmod *= P
            residues.append([M[i][n] for i in range(n)])
        P += 1
    sol = []
    for j in range(n):
        x = 0
        for P, res in zip(primes, residues):
            Mi = Mmod // P
            x += res[j] * Mi * pow(Mi, -1, P)
        x %= Mmod
        if x > Mmod // 2:
            x -= Mmod
        sol.append(x)
    return sol, len(primes)


def mat_vec(num, den, K):
    support = list(range(1, K + 1))
    ln, ld = bf.log_coeffs(num, K), bf.log_coeffs(den, K)
    q = [ln[k - 1] - ld[k - 1] for k in range(1, K + 1)]
    A = [[bf.F(0)] * K for _ in range(K)]
    for ki, k in enumerate(range(1, K + 1)):
        for vi, v in enumerate(support):
            H = sum((bf.F(1, s ** k) for s in range(1, v + 1)), bf.F(0))
            A[ki][vi] = bf.F((-1) ** (k + 1), k) * bf.F(v ** k) * H
    return A, q


def route_C_mod(l, V):
    e_canon = dict(pg.canonical_charge(l))
    num, den = bf.build_R(e_canon)
    A, q = mat_vec(num, den, V)
    sol, np = solve_mod(A, q, V, bound=len(num))
    return {v + 1: sol[v] for v in range(V) if sol[v]}, np


def models():
    out = []
    for d in (5, 6, 12, 20, 40, 60):
        out.append((f"d={d}", tuple([d] + [-1] * d)))
    out.append(("X18切片", (6, -1, -2, -3, 3, -1, -1, -1)))
    return out


def main():
    print("公平端到端 + 模CRT优化：B=前人因式分解, C1=矩反演Fraction, C2=矩反演模CRT")
    print(f"{'模型':>9s} {'V':>3s} {'B因式s':>9s} {'C1 Fracs':>10s} {'C2 CRT s':>10s} {'C2/B':>9s} {'C2/C1':>9s}  校验")
    print("-" * 80)
    for name, l in models():
        V = max(x for x in l if x > 0)
        truth = pg.canonical_charge(l)
        t0 = time.perf_counter(); eB = pg.pole_zero_mobius(l, V)[0]; tB = time.perf_counter() - t0
        e_canon = dict(pg.canonical_charge(l)); num, den = bf.build_R(e_canon)
        A, q = mat_vec(num, den, V)
        t0 = time.perf_counter(); sol = bf.solve_frac(A, q); tC1 = time.perf_counter() - t0
        t0 = time.perf_counter(); sol2, np = solve_mod(A, q, V, bound=len(num)); tC2 = time.perf_counter() - t0
        eBt = eB
        eC2 = tuple(sorted((v + 1, sol2[v]) for v in range(V) if sol2[v]))
        ok = (eBt == truth) and (eC2 == truth)
        print(f"{name:>9s} {V:3d} {tB:9.4f} {tC1:10.4f} {tC2:10.4f} "
              f"{tB/tC2:8.1f}x {tC1/tC2:8.1f}x  {'OK' if ok else 'FAIL'}")
        sys.stdout.flush()


if __name__ == '__main__':
    main()
