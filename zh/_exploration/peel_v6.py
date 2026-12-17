# -*- coding: utf-8 -*-
"""主导剥离 v6：修复 v4 惰性约数表的覆盖 bug。

v4 bug：约数表只对 d 的约数 b 建表，但剥离出的底数 b 可以是任意 <=d 的整数
（F 支撑是所有 v 的约数并集，不一定是 d 的约数）。例：d=3、支撑含 v=2 时 b=2 出现，
但 2 不整除 3，导致 divs.get(2)=None -> 剥离失败。

v6 修复：divs 对 1..d 全部整数建表（惰性：只在实际用到某 b 时现算其约数并缓存）。
素数/双点支撑仍走 v5 的 2 矩直解（不受影响）；一般支撑走修正后的全剥离。
"""
import sys
sys.path.insert(0, '..')
from peel_fullpoint import g_coeffs_point, round_div
from peel_v2 import build_H
from peel_v5_direct import is_prime, recover_v5
from discover_support_Od import mobius


def divisors_of(n):
    ds = []
    i = 1
    while i * i <= n:
        if n % i == 0:
            ds.append(i)
            if i * i != n:
                ds.append(n // i)
        i += 1
    return sorted(ds)


def peel_v6(num_i, den_i, d, K, P, H, mu, divs_cache):
    SC = 1 << P
    res = g_coeffs_point(num_i, den_i, K, P)
    F = {}
    S_cache = {}
    for _ in range(d + 2):
        if all(abs(x) < SC for x in res):
            break
        if res[K - 2] == 0:
            return None
        b = round_div(res[K - 1], res[K - 2])
        if not (1 <= b <= d) or b in F:
            break
        if b not in divs_cache:
            divs_cache[b] = divisors_of(b)          # 惰性：任意 b 都算，不局限 d 的约数
        w = round_div(res[K - 1], (b ** K) * SC)
        F[b] = w
        if b not in S_cache:
            S = []
            for k in range(1, K + 1):
                tot = 0
                for t in divs_cache[b]:
                    if mu[t]:
                        tot += mu[t] * (H[b // t][k] // (t ** k))
                S.append((b ** k) * tot)
            S_cache[b] = S
        Sb = S_cache[b]
        for k in range(1, K + 1):
            res[k - 1] -= w * Sb[k - 1]
    if not all(abs(x) < SC for x in res):
        return None
    return F


def recover_v6(num_i, den_i, d, P=160, K0=None):
    if K0 is None:
        K0 = max(8, d.bit_length() + 2)
    mu = mobius(d)
    divs_cache = {}
    H = build_H(d, K0, P)
    K = K0
    while K <= 6 * d + 8:
        F = peel_v6(num_i, den_i, d, K, P, H, mu, divs_cache)
        if F is not None:
            e = {}
            for b, fb in F.items():
                if fb:
                    if b not in divs_cache:
                        divs_cache[b] = divisors_of(b)
                    for v in divs_cache[b]:
                        e[v] = e.get(v, 0) + mu[b // v] * fb
            return {v: c for v, c in e.items() if c}, K
        K += 2
        H = build_H(d, K, P)
    raise ValueError(f"v6 恢复失败 d={d}")


def recover(num_i, den_i, d, P=160):
    """生产入口：素数/双点走 v5 直解，一般走 v6。"""
    if is_prime(d):
        return recover_v5(num_i, den_i, d, P=P)
    return recover_v6(num_i, den_i, d, P=P)


if __name__ == '__main__':
    from math import comb
    from discover_support_Od import build_R
    from bench_purelang import to_int_poly
    print("v6 修复验证：二项式差分电荷（v4 失败案例）")
    for n in range(3, 9):
        e = {v: ((-1) ** v) * comb(n, v) for v in range(1, n + 1)}
        num, den = build_R(e)
        ni, di = to_int_poly(num), to_int_poly(den)
        try:
            e2, K = recover(ni, di, n)
            print(f"  n={n}: K={K}  反解={'OK' if e2==e else 'FAIL '+str(e2)}", flush=True)
        except Exception as ex:
            print(f"  n={n}: EXC {ex}", flush=True)
