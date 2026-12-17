# -*- coding: utf-8 -*-
"""主导剥离 v4：稀疏反演 + 惰性约数表 + 自适应低定点位宽。

v4 三处优化（相对 v2）：
  1. 稀疏 Möbius 反演：O(d log d) -> O(sum tau(b))，支撑稀疏时近 O(1)。
  2. 惰性约数表：只为 d 的实际约数构造 divs，O(sqrt(d)) 试除替代 O(d log d) 全表。
     素数 d 只有 2 个约数，节省最明显。
  3. 低定点位宽：P 从 256 降到自适应下限（素数 160 即可），所有大整数运算位宽下降。
"""
import sys, time
sys.path.insert(0, '..')
from peel_fullpoint import g_coeffs_point, round_div
from peel_v2 import build_H
from discover_support_Od import mobius


def divisors(d):
    ds = []
    i = 1
    while i * i <= d:
        if d % i == 0:
            ds.append(i)
            if i * i != d:
                ds.append(d // i)
        i += 1
    return sorted(ds)


def peel_v4(num_i, den_i, d, K, P, H, mu, divs):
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
        db = divs.get(b)
        if db is None:
            break
        w = round_div(res[K - 1], (b ** K) * SC)
        F[b] = w
        if b not in S_cache:
            S = []
            for k in range(1, K + 1):
                tot = 0
                for t in db:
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


def recover_v4(num_i, den_i, d, P=160, K0=None):
    if K0 is None:
        K0 = max(8, d.bit_length() + 2)
    mu = mobius(d)
    D = divisors(d)
    divs = {b: [t for t in D if b % t == 0] for b in D}
    H = build_H(d, K0, P)
    K = K0
    while K <= 6 * d + 8:
        F = peel_v4(num_i, den_i, d, K, P, H, mu, divs)
        if F is not None:
            e = {}
            for b, fb in F.items():
                if fb:
                    for v in divs.get(b, []):
                        e[v] = e.get(v, 0) + mu[b // v] * fb
            return {v: c for v, c in e.items() if c}, K
        K += 2
        H = build_H(d, K, P)
    raise ValueError(f"v4 恢复失败 d={d}")


def build_single(d):
    num = [1]
    for s in range(1, d + 1):
        new = [0] * (len(num) + 1)
        for i, c in enumerate(num):
            new[i] += c * s
            new[i + 1] += c * d
        num = new
    den = [1]
    for _ in range(d):
        new = [0] * (len(den) + 1)
        for i, c in enumerate(den):
            new[i] += c
            new[i + 1] += c
        den = new
    return num, den


if __name__ == '__main__':
    from peel_v2 import recover_v2
    print("v4 综合优化：稀疏反演 + 惰性约数 + 低定点位宽")
    print(f"{'d':>6s} {'P':>4s} {'v2(s)':>10s} {'v4(s)':>10s} {'提速':>8s} {'K':>4s} 校验")
    print("-" * 56)
    for d, P in ((240, 192), (480, 192), (997, 160), (2003, 160), (4001, 160)):
        num, den = build_single(d)
        truth = {1: -d, d: 1}
        t0 = time.perf_counter(); e2, k2 = recover_v2(num, den, d); t2 = time.perf_counter() - t0
        t0 = time.perf_counter(); e4, k4 = recover_v4(num, den, d, P=P); t4 = time.perf_counter() - t0
        print(f"{d:6d} {P:4d} {t2:10.5f} {t4:10.5f} {t2/t4:7.2f}x {k4:4d}  "
              f"{'OK' if (e2==truth and e4==truth) else 'FAIL'}", flush=True)
