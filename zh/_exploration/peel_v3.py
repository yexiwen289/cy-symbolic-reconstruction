# -*- coding: utf-8 -*-
"""主导剥离 v3：稀疏 Möbius 反演 + 翻倍式 K 自适应。

v2 的瓶颈（profile 证实）不是剥离本身，而是最后恢复 e 时的密集
Möbius 反演：for v in 1..d: sum(mu[t]*F(v*t))，做了 O(d log d)
次 dict.get，即使 F 只有 τ(d) 个非零项。

v3 改为：对每个非零 F(b)，枚举 b 的约数 v|b，累加
    e[v] += mu[b//v] * F(b)
复杂度 O(sum tau(b) for b in supp(F))，稀疏支撑下近乎 O(1)。

K 策略：v2 用 +2 递增，K 不够时要重建多次 H 表（每次 O(d*K)）。
v3 用翻倍 8->16->32，重建次数从 O(K) 降到 O(log K)。
"""
import sys, time
sys.path.insert(0, '..')
from peel_v2 import build_H, peel_v2
from discover_support_Od import mobius


def _divs(d):
    divs = [[] for _ in range(d + 1)]
    for t in range(1, d + 1):
        for m in range(t, d + 1, t):
            divs[m].append(t)
    return divs


def _sparse_inverse(F, mu, divs):
    """e_v = sum_t mu(t) F(vt)  ==>  对每个非零 F(b), e_v += mu(b/v) F(b), v|b."""
    e = {}
    for b, fb in F.items():
        if not fb:
            continue
        for v in divs[b]:
            e[v] = e.get(v, 0) + mu[b // v] * fb
    return {v: c for v, c in e.items() if c}


def recover_v3a(num_i, den_i, d, K0=None, P=256):
    """仅换稀疏反演，K 策略同 v2（+2）。"""
    if K0 is None:
        K0 = max(8, d.bit_length() + 2)
    mu = mobius(d)
    divs = _divs(d)
    H = build_H(d, K0, P)
    K = K0
    prevK = None
    while K <= 6 * d + 8:
        if prevK is not None and K != prevK:
            H = build_H(d, K, P)
        prevK = K
        F = peel_v2(num_i, den_i, d, K, P, H, mu, divs)
        if F is not None:
            return _sparse_inverse(F, mu, divs), K
        K += 2
    raise ValueError(f"v3a 恢复失败 d={d}")


def recover_v3b(num_i, den_i, d, K0=None, P=256):
    """稀疏反演 + K 翻倍（8->16->32）。"""
    if K0 is None:
        K0 = 8
    mu = mobius(d)
    divs = _divs(d)
    K = K0
    H = build_H(d, K, P)
    while K <= d + 8:
        F = peel_v2(num_i, den_i, d, K, P, H, mu, divs)
        if F is not None:
            return _sparse_inverse(F, mu, divs), K
        K *= 2
        H = build_H(d, K, P)
    raise ValueError(f"v3b 恢复失败 d={d}")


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


def bench():
    from peel_v2 import recover_v2
    print("v3 优化对比：稀疏反演（K 策略保持 v2 的 +2）")
    print(f"{'d':>6s} {'v2(s)':>10s} {'v3a(s)':>10s} {'提速':>8s} {'K':>4s}  校验")
    print("-" * 52)
    for d in (240, 480, 997, 2003, 4001):
        num, den = build_single(d)
        truth = {1: -d, d: 1}
        t0 = time.perf_counter(); e2, k2 = recover_v2(num, den, d); t2 = time.perf_counter() - t0
        t0 = time.perf_counter(); ea, ka = recover_v3a(num, den, d); ta = time.perf_counter() - t0
        print(f"{d:6d} {t2:10.5f} {ta:10.5f} {t2/ta:7.2f}x {k2:4d}   "
              f"{'OK' if (e2==truth and ea==truth) else 'FAIL'}", flush=True)


if __name__ == '__main__':
    bench()
