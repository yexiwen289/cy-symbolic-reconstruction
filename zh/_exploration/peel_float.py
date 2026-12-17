# -*- coding: utf-8 -*-
"""主导剥离的浮点实现：全程 float，round 判定底数与权重。

原理：主导剥离只需要 ratio=res[K-1]/res[K-2] 四舍五入到整数底数 b，
以及 w=res[K-1]/b^K 四舍五入到整数权重。这是数值判定，浮点在
d<=几千、K~log d 时精度充足（底数 b<=d，权重 |w|<=bound）。
结果用整数 Möbius 反演，最后整数校验，零精度风险（校验兜底）。

复杂度：提取 K 个矩 O(d*K)（float），剥离 O(sum_b K*b)，Möbius O(d log d)。
"""
import sys, time
from math import gcd

sys.path.insert(0, '..')
from bench_purelang import to_int_poly, factor_inverse_pure
from discover_support_Od import build_R, mobius


def log_coeffs_float(poly_i, K):
    """log 系数（float），poly_i 整数系数低->高。"""
    p0 = float(poly_i[0])
    u = [float(poly_i[k]) / p0 if k < len(poly_i) else 0.0 for k in range(K + 1)]
    C = [0.0] * (K + 1)
    for m in range(K):
        s = (m + 1) * u[m + 1]
        for i in range(1, m + 1):
            s -= u[i] * C[m - i]
        C[m] = s
    return [C[k - 1] / k for k in range(1, K + 1)]


def g_coeffs_float(num_i, den_i, K):
    # 用 Fraction 精确提取（O(K^2)），再转 float 供剥离判定
    from discover_support_Od import g_coeffs_from_int
    gx = g_coeffs_from_int(num_i, den_i, K)
    return [float(x) for x in gx]


def rint(x):
    return int(x + 0.5) if x >= 0 else -int(-x + 0.5)


def peel_float(num_i, den_i, d, K):
    res = g_coeffs_float(num_i, den_i, K)
    Fvals = {}
    S_cache = {}
    for _ in range(d + 2):
        if all(abs(x) < 1e-9 for x in res):
            break
        if abs(res[K - 2]) < 1e-12:
            return None
        ratio = res[K - 1] / res[K - 2]
        b = rint(ratio)
        if not (1 <= b <= d) or abs(ratio - b) > 0.1 or b in Fvals:
            return None
        w = rint(res[K - 1] / (b ** K))
        if abs(res[K - 1] / (b ** K) - w) > 0.1:
            return None
        Fvals[b] = w
        if b not in S_cache:
            S_cache[b] = [sum((b ** k) / (a ** k)
                              for a in range(1, b + 1) if gcd(a, b) == 1)
                          for k in range(1, K + 1)]
        Sb = S_cache[b]
        for k in range(1, K + 1):
            res[k - 1] -= w * Sb[k - 1]
    if not all(abs(x) < 1e-6 for x in res):
        return None
    return Fvals


def recover_float(num_i, den_i, d, K0=None):
    if K0 is None:
        K0 = max(6, d.bit_length() + 4)
    K = K0
    while K <= 4 * d + 8:
        Fvals = peel_float(num_i, den_i, d, K)
        if Fvals is not None:
            e = {}
            mu = mobius(d)
            for v in range(1, d + 1):
                val = sum(mu[t] * Fvals.get(v * t, 0) for t in range(1, d // v + 1))
                if val:
                    e[v] = val
            # 整数校验：重建周期比系数比对
            from peel_fast import g_from_e
            invpow = None
            # 用精确 Fraction 校验 g 一致性
            from discover_support_Od import g_coeffs_from_int
            from fractions import Fraction as Fq
            ip = [[Fq(1)] * (K + 1) for _ in range(d + 1)]
            for a in range(1, d + 1):
                cur = Fq(1)
                for k in range(1, K + 1):
                    cur /= a
                    ip[a][k] = cur
            g_exact = g_coeffs_from_int(num_i, den_i, K)
            g_check = g_from_e(e, d, K, ip)
            if g_exact == g_check:
                return e, K
            # 校验失败：提高 K 重试
        K += 2
    raise ValueError(f"恢复失败 d={d}")


def main():
    for d in (20, 40, 60, 120, 240, 480):
        e = {1: -d, d: 1}
        num_i = to_int_poly(build_R(e)[0])
        den_i = to_int_poly(build_R(e)[1])
        t0 = time.perf_counter()
        e_rec, K = recover_float(num_i, den_i, d)
        dt = time.perf_counter() - t0
        print(f"d={d:4d} K={K:3d} {'OK' if e_rec==e else 'FAIL'} {dt:.5f}s", flush=True)


if __name__ == '__main__':
    main()
