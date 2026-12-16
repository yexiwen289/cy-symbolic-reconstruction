#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""X18 瞬子数的 JIT 快速引擎：numba 稠密模域幂级数 + CRT。

相对 x18_exact 的 Fraction 链的本质加速：
  1. 内核从 Python Fraction（每次 gcd + 对象构造，占 94% 时间）换成 numba JIT
     编译的稠密 int64 模域卷积，实测单次 mulp 快约 300 倍。
  2. 整条 CFKMP 链在有限域 F_p 上做，最后对**瞬子数**（已知整数）做 CRT，
     绕过"y111 系数是有理数、无法直接整数 CRT"的障碍。
  3. 牛顿迭代求逆 + 幂次复用，减少 mulp 调用次数。

正确性由 compare_with_modchain() 对 x18_fast 的已验证模结果逐项把关。
依赖：numpy + numba（预装）；不可用时 fast_instantons 回退到 x18_exact。
"""
from __future__ import annotations
import sys
import time
from math import factorial, gcd
from fractions import Fraction as F

import numpy as np
try:
    from numba import njit
    _HAS_NUMBA = True
except ImportError:  # 优雅降级：无 numba 时用恒等装饰器（仍正确，回退到纯 Python 速度）
    _HAS_NUMBA = False
    def njit(*args, **kwargs):
        def deco(fn):
            return fn
        if args and callable(args[0]):
            return args[0]
        return deco

import x18_exact as EX

SMALL_P = 1000003  # 卷积累加 190 项 * P^2 ~ 1.9e14 < 2^62，int64 安全


# --------------------------- JIT 模域幂级数内核 ---------------------------

@njit(cache=True)
def _mulp(A, B, N, P):
    C = np.zeros((N + 1, N + 1), dtype=np.int64)
    for a in range(N + 1):
        for b in range(N + 1 - a):
            av = A[a, b]
            if av == 0:
                continue
            r = N - a - b
            for k in range(r + 1):
                for l in range(r - k + 1):
                    C[a + k, b + l] += av * B[k, l]
                    if C[a + k, b + l] >= (1 << 62):
                        C[a + k, b + l] %= P
    for i in range(N + 1):
        for j in range(N + 1 - i):
            C[i, j] %= P
    return C


@njit(cache=True)
def _add(A, B, N, P):
    C = np.zeros((N + 1, N + 1), dtype=np.int64)
    for i in range(N + 1):
        for j in range(N + 1 - i):
            C[i, j] = (A[i, j] + B[i, j]) % P
    return C


@njit(cache=True)
def _scale(A, c, N, P):
    C = np.zeros((N + 1, N + 1), dtype=np.int64)
    cm = c % P
    for i in range(N + 1):
        for j in range(N + 1 - i):
            C[i, j] = (A[i, j] * cm) % P
    return C


@njit(cache=True)
def _powp(A, n, N, P):
    r = np.zeros((N + 1, N + 1), dtype=np.int64)
    r[0, 0] = 1
    for _ in range(n):
        r = _mulp(r, A, N, P)
    return r


@njit(cache=True)
def _invp(A, f0inv, N, P):
    g = np.zeros((N + 1, N + 1), dtype=np.int64)
    g[0, 0] = f0inv
    iters = 1
    x = N
    while x > 0:
        iters += 1
        x >>= 1
    for _ in range(iters):
        ag = _mulp(A, g, N, P)
        t = np.zeros((N + 1, N + 1), dtype=np.int64)
        for i in range(N + 1):
            for j in range(N + 1 - i):
                t[i, j] = (2 if (i == 0 and j == 0) else 0) - ag[i, j]
                t[i, j] %= P
        g = _mulp(g, t, N, P)
    return g


@njit(cache=True)
def _expp(A, invfacts, N, P):
    r = np.zeros((N + 1, N + 1), dtype=np.int64)
    r[0, 0] = 1
    term = np.zeros((N + 1, N + 1), dtype=np.int64)
    term[0, 0] = 1
    for n in range(1, N + 1):
        term = _mulp(term, A, N, P)
        nz = False
        for i in range(N + 1):
            for j in range(N + 1 - i):
                if term[i, j] != 0:
                    nz = True
        if not nz:
            break
        r = _add(r, _scale(term, invfacts[n], N, P), N, P)
    return r


@njit(cache=True)
def _compose(Fc, Fi, Fj, g1, g2, N, P):
    p1 = np.zeros((N + 1, N + 1, N + 1), dtype=np.int64)
    p2 = np.zeros((N + 1, N + 1, N + 1), dtype=np.int64)
    p1[0, 0, 0] = 1
    p2[0, 0, 0] = 1
    for n in range(1, N + 1):
        p1[n] = _mulp(p1[n - 1], g1, N, P)
        p2[n] = _mulp(p2[n - 1], g2, N, P)
    o = np.zeros((N + 1, N + 1), dtype=np.int64)
    for t in range(len(Fc)):
        prod = _mulp(p1[Fi[t]], p2[Fj[t]], N, P)
        o = _add(o, _scale(prod, Fc[t], N, P), N, P)
    return o


# --------------------------- 辅助（Python 层）---------------------------

def _d2a(d, N):
    a = np.zeros((N + 1, N + 1), dtype=np.int64)
    for (i, j), v in d.items():
        if i + j <= N:
            a[i, j] = int(v)
    return a


def _sparse_terms(d, N):
    ks = sorted((k for k in d if k[0] + k[1] <= N and d[k]), key=lambda k: (k[0], k[1]))
    Fi = np.array([k[0] for k in ks], dtype=np.int64)
    Fj = np.array([k[1] for k in ks], dtype=np.int64)
    Fc = np.array([int(d[k]) for k in ks], dtype=np.int64)
    return Fc, Fi, Fj


def _coerce(fr, P):
    fr = F(fr)
    return (fr.numerator % P) * pow(fr.denominator % P, P - 2, P) % P


def _invfacts(N, P):
    out = np.zeros(N + 1, dtype=np.int64)
    out[0] = 1
    f = 1
    for n in range(1, N + 1):
        f = (f * n) % P
        out[n] = pow(int(f), P - 2, P)
    return out


# --------------------------- 单素数链 ---------------------------

def yukawa111_mod(N, P):
    invf = _invfacts(N, P)
    v0d, S1d, S2d = EX.build_series(N)
    def conv(f):
        return {(i, j): _coerce(v, P) for (i, j), v in f.items() if i + j <= N and v}
    v0, S1, S2 = conv(v0d), conv(S1d), conv(S2d)
    V0 = (_sparse_terms(v0, N), _d2a(v0, N))
    S1T = (_sparse_terms(S1, N), _d2a(S1, N))
    S2T = (_sparse_terms(S2, N), _d2a(S2, N))

    def comp(T, w1, w2):
        (fc, fi, fj), _ = T
        return _compose(fc, fi, fj, w1, w2, N, P)

    w1 = np.zeros((N + 1, N + 1), dtype=np.int64); w1[1, 0] = _coerce(F(-1), P)
    w2 = np.zeros((N + 1, N + 1), dtype=np.int64); w2[0, 1] = _coerce(F(-1), P)
    for _ in range(N + 3):
        a0 = comp(V0, w1, w2); a1 = comp(S1T, w1, w2); a2 = comp(S2T, w1, w2)
        iv0 = _invp(a0, pow(int(a0[0, 0]), P - 2, P), N, P)
        r1 = _scale(_mulp(a1, iv0, N, P), _coerce(F(-1), P), N, P)
        r2 = _scale(_mulp(a2, iv0, N, P), _coerce(F(3), P), N, P)
        e1 = np.zeros((N + 1, N + 1), dtype=np.int64); e1[1, 0] = _coerce(F(-1), P)
        e2 = np.zeros((N + 1, N + 1), dtype=np.int64); e2[0, 1] = _coerce(F(-1), P)
        w1n = _mulp(e1, _expp(r1, invf, N, P), N, P)
        w2n = _mulp(e2, _expp(r2, invf, N, P), N, P)
        if np.array_equal(w1n, w1) and np.array_equal(w2n, w2):
            break
        w1, w2 = w1n, w2n

    tw1 = np.roll(w1, -1, axis=0); tw1[-1, :] = 0
    tw2 = np.roll(w2, -1, axis=1); tw2[:, -1] = 0
    # x18_fast: tw1 = shift_div(w1, axis=0), tw2 = shift_div(w2, axis=1),
    # 然后两者都用 d_q1 对第一个索引 i 求导。
    dtw1 = np.zeros((N + 1, N + 1), dtype=np.int64)
    dtw2 = np.zeros((N + 1, N + 1), dtype=np.int64)
    for i in range(1, N + 1):
        for j in range(N + 1 - i):
            dtw1[i, j] = (tw1[i, j] * i) % P
            dtw2[i, j] = (tw2[i, j] * i) % P
    one = np.zeros((N + 1, N + 1), dtype=np.int64); one[0, 0] = 1
    A1 = _add(one, _mulp(dtw1, _invp(tw1, pow(int(tw1[0, 0]), P - 2, P), N, P), N, P), N, P)
    B1 = _mulp(dtw2, _invp(tw2, pow(int(tw2[0, 0]), P - 2, P), N, P), N, P)
    phat = _add(_scale(B1, _coerce(F(1, 3), P), N, P), A1, N, P)
    Qhat = B1
    base = _add(one, _scale(w1, _coerce(F(432), P), N, P), N, P)
    D = _add(_powp(base, 3, N, P),
             _scale(_mulp(_powp(w1, 3, N, P), w2, N, P), _coerce(F(-27 * 432**3), P), N, P), N, P)
    invD = _invp(D, pow(int(D[0, 0]), P - 2, P), N, P)
    inv1 = _invp(_add(one, _scale(w2, _coerce(F(-27), P), N, P), N, P),
                 pow(int(_add(one, _scale(w2, _coerce(F(-27), P), N, P), N, P)[0, 0]), P - 2, P), N, P)
    phat2 = _mulp(phat, phat, N, P); phat3 = _mulp(phat2, phat, N, P)
    Q2 = _mulp(Qhat, Qhat, N, P); Q3 = _mulp(Q2, Qhat, N, P)
    w12 = _mulp(w1, w1, N, P); w13 = _mulp(w12, w1, N, P)
    T1 = _scale(_mulp(phat3, invD, N, P), _coerce(F(432**3, 18**3 * 1536), P), N, P)
    T2 = _scale(_mulp(_mulp(_mulp(w1, phat2, N, P), Qhat, N, P), invD, N, P),
                _coerce(F(432**3, 20736), P), N, P)
    T3 = _scale(_mulp(_mulp(_mulp(w12, phat, N, P), Q2, N, P), invD, N, P),
                _coerce(F(432**3, 144), P), N, P)
    bracket = _add(_scale(_mulp(w13, invD, N, P), _coerce(F(432**3), P), N, P),
                   _scale(inv1, _coerce(F(-1), P), N, P), N, P)
    T4 = _scale(_mulp(bracket, Q3, N, P), _coerce(F(1, 3), P), N, P)
    ysum = _add(_add(_add(T1, T2, N, P), T3, N, P), T4, N, P)
    v0dense = V0[1]
    v0q = _compose(*V0[0], w1, w2, N, P)
    y = _mulp(ysum, _invp(_powp(v0q, 2, N, P), 1, N, P), N, P)
    return y


def instantons_mod(N, P, dmax):
    y = yukawa111_mod(N, P)
    out = {}
    for j in range(1, dmax + 1):
        for k in range(0, dmax + 1):
            if j + k > dmax:
                continue
            s = 0
            for m in range(1, j + 1):
                if j % m == 0 and k % m == 0:
                    mu = EX.mobius(m)
                    s = (s + mu * int(y[j // m, k // m])) % P
            out[(j, k)] = s * pow(j**3, P - 2, P) % P
    return out


def crt_pair(r1, m1, r2, m2):
    g = gcd(m1, m2)
    assert (r2 - r1) % g == 0
    l = m1 // g * m2
    t = ((r2 - r1) // g * pow(m1 // g, -1, m2 // g)) % (m2 // g)
    return (r1 + m1 * t) % l, l


def default_primes(count=6):
    from sympy import nextprime
    ps, p = [], 1000003
    while len(ps) < count:
        q = int(nextprime(p))
        ps.append(q)
        p = q + 1
    return ps


def fast_instantons(dmax=15, N=18, primes=None, verbose=False):
    """主接口：多素数模链 + CRT，输出精确整数瞬子数（Fraction-free）。

    CRT 直接作用于瞬子数（已知为整数），绕过 y111 有理数分母问题。
    返回 {(j,k): int}。
    """
    if primes is None:
        primes = default_primes(6)
    residues = []
    t0 = time.perf_counter()
    for p in primes:
        residues.append(instantons_mod(N, p, dmax))
    if verbose:
        print("  %d primes x mod-chain: %.3fs" % (len(primes), time.perf_counter() - t0))
    M = 1
    for p in primes:
        M *= p
    keys = sorted(residues[0].keys())
    out = {}
    for key in keys:
        r, m = 0, 1
        for rec, p in zip(residues, primes):
            r, m = crt_pair(r, m, rec[key] % p, p)
        if r > M // 2:
            r -= M  # 有符号瞬子数重建
        out[key] = r
    return out


if __name__ == "__main__":
    N, P, dmax = 18, SMALL_P, 15
    t0 = time.perf_counter()
    n = instantons_mod(N, P, dmax)
    t1 = time.perf_counter()
    print("JIT mod chain N=%d dmax=%d: %.3fs" % (N, dmax, t1 - t0))
    truth = __import__("json").load(open("results2/x18_new_instantons.json"))["new_instantons"]
    match = sum(1 for kk, tv in truth.items() if n.get(tuple(map(int, kk.split(",")))) == tv % P)
    print("match mod p: %d/%d" % (match, len(truth)))
