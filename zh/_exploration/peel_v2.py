# -*- coding: utf-8 -*-
"""主导剥离 v2：全定点 + Möbius 快速 S_b + 精确底数判定。

优化：S_b(k)=b^k*sum_{(a,b)=1}a^{-k}，用莫比乌斯
    sum_{(a,b)=1} a^{-k} = sum_{t|b} mu(t) t^{-k} H_{b/t}^{(k)}
预计算 H_m^{(k)}=sum_{j<=m} j^{-k}（定点）一次 O(d*K)，
每个 S_b 只需 O(tau(b)*K)，避免遍历 a=1..b。
"""
import sys, time
from math import gcd

sys.path.insert(0, '..')
from bench_purelang import to_int_poly, factor_inverse_pure
from discover_support_Od import build_R, mobius
from peel_fullpoint import g_coeffs_point, round_div


def build_H(d, K, P):
    """H[m][k] = round(H_m^{(k)} * 2^P) = sum_{j<=m} round(j^{-k}*2^P)，m=1..d。"""
    SC = 1 << P
    H = [[0] * (K + 1) for _ in range(d + 1)]
    # invpow[j][k] = round(2^P / j^k)
    for k in range(1, K + 1):
        acc = 0
        for j in range(1, d + 1):
            acc += SC // (j ** k)
            H[j][k] = acc
    return H


def Sb_fast(b, k, P, H, mu, divs):
    """S_b(k) 定点 = b^k * sum_{(a,b)=1} a^{-k} * 2^P，用莫比乌斯。"""
    SC = 1 << P
    tot = 0
    for t in divs[b]:
        if mu[t]:
            # sum_{m<=b/t} (t*m)^{-k} = t^{-k} * H_{b/t}^{(k)}
            tot += mu[t] * (H[b // t][k] // (t ** k))
    return (b ** k) * tot % (1 << (2 * P))  # 界制增长；实际 tot 已含 2^P 因子


def peel_v2(num_i, den_i, d, K, P, H, mu, divs):
    SC = 1 << P
    res = g_coeffs_point(num_i, den_i, K, P)
    Fvals = {}
    S_cache = {}
    for _ in range(d + 2):
        if all(abs(x) < SC for x in res):
            break
        if res[K - 2] == 0:
            return None
        b = round_div(res[K - 1], res[K - 2])
        if not (1 <= b <= d) or b in Fvals:
            break
        w = round_div(res[K - 1], (b ** K) * SC)
        Fvals[b] = w
        if b not in S_cache:
            # S_b(k) 定点：直接 sum_{(a,b)=1} round(b^k/a^k*2^P)，但用莫比乌斯加速
            S_cache[b] = []
            for k in range(1, K + 1):
                tot = 0  # sum_{(a,b)=1} round(a^{-k}*2^P)
                for t in divs[b]:
                    if mu[t]:
                        tot += mu[t] * (H[b // t][k] // (t ** k))
                S_cache[b].append((b ** k) * tot)
        Sb = S_cache[b]
        for k in range(1, K + 1):
            res[k - 1] -= w * Sb[k - 1]
    if not all(abs(x) < SC for x in res):
        return None
    return Fvals


def recover_v2(num_i, den_i, d, K0=None, P=256):
    if K0 is None:
        K0 = max(8, d.bit_length() + 2)
    mu = mobius(d)
    divs = [[] for _ in range(d + 1)]
    for t in range(1, d + 1):
        for m in range(t, d + 1, t):
            divs[m].append(t)
    H = build_H(d, K0, P)  # H 按 K0，K 增大需重建
    K = K0
    prevK = None
    while K <= 6 * d + 8:
        if prevK is not None and K != prevK:
            H = build_H(d, K, P)
        prevK = K
        Fvals = peel_v2(num_i, den_i, d, K, P, H, mu, divs)
        if Fvals is not None:
            e = {}
            for v in range(1, d + 1):
                val = sum(mu[t] * Fvals.get(v * t, 0) for t in range(1, d // v + 1))
                if val:
                    e[v] = val
            return e, K
        K += 2
    raise ValueError(f"恢复失败 d={d}")


def main():
    print("主导剥离 v2（Möbius 快速 S_b）：正确性与加速")
    print(f"{'d':>5s} {'K':>3s} {'传统(s)':>11s} {'v2(s)':>11s} {'加速':>8s}  校验")
    print("-" * 52)
    for d in (60, 120, 240, 480):
        e = {1: -d, d: 1}
        num_i = to_int_poly(build_R(e)[0])
        den_i = to_int_poly(build_R(e)[1])
        t0 = time.perf_counter()
        eB = factor_inverse_pure(num_i, den_i, d)
        tB = time.perf_counter() - t0
        t0 = time.perf_counter()
        eC, K = recover_v2(num_i, den_i, d)
        tC = time.perf_counter() - t0
        print(f"{d:5d} {K:3d} {tB:11.5f} {tC:11.5f} {tB/tC:7.2f}x  "
              f"B:{'OK' if eB==e else 'FAIL'} C:{'OK' if eC==e else 'FAIL'}", flush=True)


if __name__ == '__main__':
    main()
