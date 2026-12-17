# -*- coding: utf-8 -*-
"""主导剥离的优化实现：预计算幂表 + 轻量校验，全程有理数（round 需要序）。

优化点（对比 discover_support_Od.py）：
1. 预计算 invpow[a][k]=1/a^k，S_b(k)=b^k*sum_{(a,b)=1}invpow[a][k] 用查表，
   避免每轮重复 pow + 大分母构造。
2. 去掉端到端 build_R 重建校验（O(d^2) Fraction 乘法），改用轻量 g 一致性校验：
   用恢复的 e 经闭式 g_k=sum_v e_v v^k H_v^{(k)} 重算并比对。
"""
import sys, time
from fractions import Fraction as Fq
from math import gcd

sys.path.insert(0, '..')
from bench_purelang import to_int_poly, factor_inverse_pure
from discover_support_Od import build_R, log_coeffs, g_coeffs_from_int, rint, mobius


def build_tables(d, K):
    """invpow[a][k]=1/a^k (a=1..d, k=1..K)。"""
    invpow = [[Fq(0)] * (K + 1) for _ in range(d + 1)]
    for a in range(1, d + 1):
        cur = Fq(1)
        for k in range(1, K + 1):
            cur /= a
            invpow[a][k] = cur
    # coprime 掩码
    coprime = [[False] * (d + 1) for _ in range(d + 1)]
    for a in range(1, d + 1):
        for b in range(1, d + 1):
            coprime[a][b] = (gcd(a, b) == 1)
    return invpow, coprime


def peel_fast(num_i, den_i, d, K, invpow, coprime, pre_S=None):
    res = g_coeffs_from_int(num_i, den_i, K)
    Fvals = {}
    S_cache = pre_S if pre_S is not None else {}
    for _ in range(d + 2):
        if all(x == 0 for x in res):
            break
        if res[K - 2] == 0:
            return None, None
        ratio = res[K - 1] / res[K - 2]
        b = rint(ratio)
        if not (1 <= b <= d) or b in Fvals:
            return None, None
        w = rint(res[K - 1] / (Fq(b) ** K))
        Fvals[b] = w
        if b not in S_cache:
            S_cache[b] = [sum((Fq(b) ** k) * invpow[a][k]
                              for a in range(1, b + 1) if coprime[a][b])
                          for k in range(1, K + 1)]
        Sb = S_cache[b]
        for k in range(1, K + 1):
            res[k - 1] -= w * Sb[k - 1]
    if not all(x == 0 for x in res):
        return None, None
    return Fvals, S_cache


def g_from_e(e, d, K, invpow):
    """闭式重算 g_k = sum_v e_v v^k H_v^{(k)}，用 invpow 查表。"""
    H = [Fq(0)] * (d + 2)  # H[k][?] 需按 k 分别累加，这里按 k 循环
    out = []
    for k in range(1, K + 1):
        res = Fq(0)
        for v, ev in e.items():
            if ev:
                Hv = sum(invpow[s][k] for s in range(1, v + 1))
                res += ev * (v ** k) * Hv
        out.append(res)
    return out


def recover_fast(num_i, den_i, d, K0=None, verify=True):
    if K0 is None:
        K0 = max(6, d.bit_length() + 4)
    K = K0
    invpow, coprime = build_tables(d, K0)  # 表按 K0 建，K 增大需重建
    while K <= 4 * d + 8:
        if K > K0:
            invpow, coprime = build_tables(d, K)
        Fvals, _ = peel_fast(num_i, den_i, d, K, invpow, coprime)
        if Fvals is not None:
            e = {}
            mu = mobius(d)
            for v in range(1, d + 1):
                val = sum(mu[t] * Fvals.get(v * t, 0) for t in range(1, d // v + 1))
                if val:
                    e[v] = val
            if verify:
                g_extract = g_coeffs_from_int(num_i, den_i, K)
                g_check = g_from_e(e, d, K, invpow)
                if g_extract != g_check:
                    K += 4
                    continue
            return e, K
        K += 4
    raise ValueError(f"恢复失败 d={d}")


def main():
    for d in (20, 40, 60, 120, 240):
        e = {1: -d, d: 1}
        num_i = to_int_poly(build_R(e)[0])
        den_i = to_int_poly(build_R(e)[1])
        t0 = time.perf_counter()
        e_rec, K = recover_fast(num_i, den_i, d)
        dt = time.perf_counter() - t0
        print(f"d={d:4d} K={K:3d} {'OK' if e_rec==e else 'FAIL'} {dt:.5f}s", flush=True)


if __name__ == '__main__':
    main()
