# -*- coding: utf-8 -*-
"""全定点主导剥离：log 提取和剥离都用定点整数，零 Fraction、零 gcd。

提取：u_i = round(p_i/p0 * 2^P)（整除得定点值），
      log 递推 C[m] = (m+1)u[m+1] - sum u[i]C[m-i]，全定点整数。
      g_k = C[k-1]/k 定点。
剥离：底数 b=round_div(res[K-1],res[K-2])，权重 w=round_div(res[K-1],b^K*2^P)，
      S_b(k)=sum_{(a,b)=1} round(b^k/a^k*2^P)，全整数。
全程固定位数整数（P + K log d 位），无 Fraction gcd、无 C 内核。
"""
import sys, time
from math import gcd

sys.path.insert(0, '..')
from bench_purelang import to_int_poly, factor_inverse_pure
from discover_support_Od import build_R, mobius


def round_div(n, d):
    if d < 0:
        n, d = -n, -d
    q, r = divmod(n, d)
    if 2 * r > d:
        q += 1
    return q


def g_coeffs_point(num_i, den_i, K, P):
    """定点提取 g_k = round(g_k_real * 2^P)。"""
    SC = 1 << P
    out = []
    for poly in (num_i, den_i):
        p0 = poly[0]
        # u_i = round(p_i/p0 * 2^P)，i=0..K
        u = [(poly[i] * SC // p0) if i < len(poly) else 0 for i in range(K + 1)]
        C = [0] * (K + 1)
        for m in range(K):
            s = (m + 1) * u[m + 1]
            for i in range(1, m + 1):
                s -= (u[i] * C[m - i]) // SC
            C[m] = s
        # log 系数 L_k = C[k-1]/k，g_k = k*(-1)^(k+1)*(ln-ld) = (-1)^(k+1)*C[k-1]
        out.append([((-1) ** (k + 1)) * C[k - 1] for k in range(1, K + 1)])
    gnum, gden = out
    return [gnum[k - 1] - gden[k - 1] for k in range(1, K + 1)]


def peel_point(num_i, den_i, d, K, P, S_cache=None):
    SC = 1 << P
    res = g_coeffs_point(num_i, den_i, K, P)
    Fvals = {}
    if S_cache is None:
        S_cache = {}
    for _ in range(d + 2):
        if all(abs(x) < SC for x in res):
            break
        if res[K - 2] == 0:
            return None, S_cache
        b = round_div(res[K - 1], res[K - 2])
        if not (1 <= b <= d):
            return None, S_cache
        if b in Fvals:
            break
        w = round_div(res[K - 1], (b ** K) * SC)
        Fvals[b] = w
        if b not in S_cache:
            S_cache[b] = [sum((b ** k) * SC // (a ** k)
                              for a in range(1, b + 1) if gcd(a, b) == 1)
                          for k in range(1, K + 1)]
        Sb = S_cache[b]
        for k in range(1, K + 1):
            res[k - 1] -= w * Sb[k - 1]
    if not all(abs(x) < SC for x in res):
        return None, S_cache
    return Fvals, S_cache


def recover_point(num_i, den_i, d, K0=None, P=256):
    if K0 is None:
        K0 = max(6, d.bit_length() + 4)
    K = K0
    S_cache = {}
    prevK = None
    while K <= 6 * d + 8:
        if prevK is not None and K != prevK:
            S_cache = {}  # K 变了，缓存的 S_b 长度失效
        prevK = K
        Fvals, S_cache = peel_point(num_i, den_i, d, K, P, S_cache)
        if Fvals is not None:
            e = {}
            mu = mobius(d)
            for v in range(1, d + 1):
                val = sum(mu[t] * Fvals.get(v * t, 0)
                          for t in range(1, d // v + 1))
                if val:
                    e[v] = val
            return e, K
        K += 2
    raise ValueError(f"恢复失败 d={d}")


def main():
    print("全定点主导剥离：正确性与加速")
    print(f"{'d':>5s} {'K':>3s} {'传统(s)':>11s} {'全定点(s)':>11s} {'加速':>8s}  校验")
    print("-" * 55)
    for d in (20, 40, 60, 120, 240, 480, 960, 1920, 3840):
        e = {1: -d, d: 1}
        num_i = to_int_poly(build_R(e)[0])
        den_i = to_int_poly(build_R(e)[1])
        t0 = time.perf_counter()
        eB = factor_inverse_pure(num_i, den_i, d)
        tB = time.perf_counter() - t0
        t0 = time.perf_counter()
        eC, K = recover_point(num_i, den_i, d)
        tC = time.perf_counter() - t0
        print(f"{d:5d} {K:3d} {tB:11.5f} {tC:11.5f} {tB/tC:7.2f}x  "
              f"B:{'OK' if eB==e else 'FAIL'} C:{'OK' if eC==e else 'FAIL'}", flush=True)


if __name__ == '__main__':
    main()
