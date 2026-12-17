# -*- coding: utf-8 -*-
"""矩反演极致优化：全模域（模素数+CRT），彻底消除 Fraction 大分数膨胀。

关键：之前慢是因为 log-Taylor 递推和调和和 H_v^(k)=Σ1/s^k 用 Fraction，
分母膨胀到 (V!)^V。改成全程 mod P 小整数运算，复杂度 O(V^3 * #primes)。

V = 支撑上界（真实支撑大小），d = 周期比次数。
因式分解是 O(d^3)；矩反演是 O(V^3 * m)。当 V << d 时矩反演理论上赢。

输入统一为整数系数多项式 num_i/den_i（周期比数据），两条路线公平。
"""
import sys, time
from math import gcd

sys.path.insert(0, '..')
from bench_fair import build_R, log_coeffs
from bench_purelang import to_int_poly, factor_inverse_pure
from period_group import mobius


def next_prime(n):
    p = n + 1
    while p < 100000:
        if all(p % d for d in range(2, int(p ** 0.5) + 1)):
            return p
        p += 1
    raise ValueError


def log_coeffs_mod(poly_i, K, P):
    """模 P 域的 log 泰勒系数 q_1..q_K。poly_i 整数系数低->高。"""
    p0 = poly_i[0] % P
    ip0 = pow(p0, -1, P)
    u = [(x % P) * ip0 % P for x in poly_i]  # u_0 = 1
    C = [0] * (K + 1)
    for m in range(K):
        s = (m + 1) * u[m + 1] % P if m + 1 < len(u) else 0
        for i in range(1, m + 1):
            s = (s - u[i] * C[m - i]) % P
        C[m] = s
    return [C[k - 1] * pow(k, -1, P) % P for k in range(1, K + 1)]


def solve_mod(A, q, K, P):
    """模 P 高斯消元解 A e = q。奇异返回 None。"""
    M = [[A[i][j] % P for j in range(K)] + [q[i] % P] for i in range(K)]
    try:
        for c in range(K):
            piv = next(r for r in range(c, K) if M[r][c] % P)
            M[c], M[piv] = M[piv], M[c]
            inv = pow(M[c][c], -1, P)
            M[c] = [x * inv % P for x in M[c]]
            for r in range(K):
                if r != c and M[r][c] % P:
                    f = M[r][c]
                    M[r] = [(a - f * b) % P for a, b in zip(M[r], M[c])]
    except StopIteration:
        return None
    return [M[i][K] for i in range(K)]


def moment_inverse_mod(num_i, den_i, V, bound):
    """全模域矩反演。V=支撑上界(矩阵维数)，bound=电荷绝对值上界。"""
    K = V
    # 选素数：P > K（保证 k 可逆）、P > V（保证 s 可逆），累积模数 > 2*bound
    primes, Mod, P = [], 1, max(K, V) + 1
    while Mod <= 2 * bound + 1:
        P = next_prime(P)
        primes.append(P)
        Mod *= P
        P += 1
    residues, good = [], []
    for P in primes:
        ln = log_coeffs_mod(num_i, K, P)
        ld = log_coeffs_mod(den_i, K, P)
        q = [(ln[k - 1] - ld[k - 1]) % P for k in range(1, K + 1)]
        # A_{kv} = (-1)^(k+1) * k^{-1} * v^k * H_v^(k), H=Σ_{s=1}^v s^{-k}
        A = [[0] * K for _ in range(K)]
        invs = [pow(s, -1, P) for s in range(1, K + 1)]
        H = [0] * (K + 1)
        for k in range(1, K + 1):
            ck = (-1) ** (k + 1) * pow(k, -1, P) % P
            # H_v^(k) = Σ_{s=1}^v s^{-k} 累加
            for v in range(1, K + 1):
                H[v] = (H[v - 1] + pow(invs[v - 1], k, P)) % P
            # A[k-1][v-1] = ck * v^k * H_v^(k)，v^k 不是 v 的累乘！
            for v in range(1, K + 1):
                vk = pow(v, k, P)
                A[k - 1][v - 1] = ck * vk % P * H[v] % P
        sol = solve_mod(A, q, K, P)
        if sol is None:
            continue
        residues.append(sol)
        good.append(P)
    if not good:
        return None
    Mod = 1
    for P in good:
        Mod *= P
    out = []
    for j in range(K):
        x = 0
        for P, res in zip(good, residues):
            Mi = Mod // P
            x = (x + res[j] * Mi * pow(Mi, -1, P)) % Mod
        if x > Mod // 2:
            x -= Mod
        out.append(x)
    return {v: out[v - 1] for v in range(1, K + 1) if out[v - 1]}


def moment_sparse(num_i, den_i, support, bound):
    """稀疏矩反演：只解真实支撑列（K=支撑大小）。这是矩反演的正确用法与性能上限。"""
    K = len(support)
    V = max(support)
    primes, Mod, P = [], 1, max(K, V) + 1
    while Mod <= 2 * bound + 1:
        P = next_prime(P)
        primes.append(P)
        Mod *= P
        P += 1
    residues = []
    for P in primes:
        ln = log_coeffs_mod(num_i, K, P)
        ld = log_coeffs_mod(den_i, K, P)
        q = [(ln[k - 1] - ld[k - 1]) % P for k in range(1, K + 1)]
        A = [[0] * K for _ in range(K)]
        for ki, k in enumerate(range(1, K + 1)):
            ck = (-1) ** (k + 1) * pow(k, -1, P) % P
            for vi, v in enumerate(support):
                H = sum(pow(pow(s, -1, P), k, P) for s in range(1, v + 1)) % P
                A[ki][vi] = ck * pow(v, k, P) % P * H % P
        sol = solve_mod(A, q, K, P)
        if sol is None:
            continue
        residues.append(sol)
    if not residues:
        return None
    out = []
    for j in range(K):
        x = 0
        for P, r in zip(primes, residues):
            Mi = Mod // P
            x = (x + r[j] * Mi * pow(Mi, -1, P)) % Mod
        if x > Mod // 2:
            x -= Mod
        out.append(x)
    return {v: out[j] for j, v in enumerate(support) if out[j]}


def main():
    args = [int(x) for x in sys.argv[1:]] or [5, 12, 20]
    print("同语言纯Python：因式分解(试除d²) vs 稀疏矩反演(解K³, K=支撑大小)")
    print(f"{'模型':>12s} {'d':>5s} {'K':>3s} {'因式(s)':>11s} {'矩反(s)':>11s} {'因式/矩反':>10s} 校验")
    print("-" * 70)
    for d in args:
        e = {1: -d, d: 1}
        support = sorted(e)  # {1, d} -> K=2
        num_i = to_int_poly(build_R(e)[0])
        den_i = to_int_poly(build_R(e)[1])
        K = len(support)
        t0 = time.perf_counter()
        eB = factor_inverse_pure(num_i, den_i, d)
        tB = time.perf_counter() - t0
        t0 = time.perf_counter()
        eC = moment_sparse(num_i, den_i, support, bound=2 * d + 1)
        tC = time.perf_counter() - t0
        okB = eB == e
        okC = eC == e
        ratio = tB / tC if tC and tC > 0 else float('inf')
        print(f"{'单列d='+str(d):>12s} {d:5d} {K:3d} {tB:11.6f} {tC:11.6f} {ratio:9.2f}x  "
              f"B:{'OK' if okB else 'FAIL'} C:{'OK' if okC else 'FAIL'}", flush=True)


if __name__ == '__main__':
    main()
