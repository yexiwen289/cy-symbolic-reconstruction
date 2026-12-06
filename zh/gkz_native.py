#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""gkz_native.py — 从原始 GKZ 电荷向量从零构造 one-parameter CY 瞬子数（原型）
================================================================================

去数据依赖
----------
输入只有一个整数电荷向量 l=(l_0,...,l_m)，满足 Σ l_j = 0（CY 条件）。
所有量——PF 递推、主周期、对数周期、镜像映射、Yukawa 耦合、瞬子数、
经典项、判别点——全部从 l 派生。

通用性（已实证）：同一条 Yukawa 公式覆盖一参数的两类几何——
  * 加权超曲面 P^n(w)[d]：l=(d,-w_1,...,-w_k)，恰一个正分量；
  * 完全交叉 CICY P^n[ℓ_1,...,ℓ_r]：l=(ℓ_1,...,ℓ_r,-1,...,-1)，多正分量。
五族 CICY multidegree (5)/(2,4)/(3,3)/(2,2,3)/(2,2,2,2) 与四个
加权超曲面族全部给出整数瞬子数且吻合文献，无需交数或几何类作为额外输入。

本文件【不含】任何族名、次数表、权重表、瞬子数锚点、写死的周期组合式。
把 quintic/sextic/... 换成任意合法电荷向量，函数体一行不用改。

数学结构（GKZ / Frobenius 的标准理论，非针对某个族）
-------------------------------------------------------
设 l 的正分量为 d，负分量为 -w_1,...,-w_k（Σw_i = d）。
  * 主周期     varpi_0 = Σ_n c_n z^n,   c_n = Π_{l_j>0}(l_j n)! / Π_{l_j<0}(-l_j n)!
  * PF 递推    c_n/c_{n-1} = Π_{l_j>0}Π_{m=1}^{l_j}(l_j(n-1)+m)
                            / Π_{l_j<0}Π_{m=1}^{-l_j}((-l_j)(n-1)+m)
  * 对数周期   varpi_1 = varpi_0 log z + Σ_n c_n A_n z^n,
               A_n = Σ_j l_j H(|l_j| n)      （Frobenius ρ-导数的标准结果）
  * 镜像映射   q = z exp(varpi_1/varpi_0)，反演求 z(q)
  * Yukawa     K(z) = κ / [(1 - z_c^{-1} z) varpi_0^2 (1 + z Φ')^3],  Φ=varpi_1/varpi_0 - log z
  * 经典项     κ = Π_{l_j>0} l_j / Π_{l_j<0} (-l_j)
  * 判别点     z_c^{-1} = Π_{l_j>0} l_j^{l_j} / Π_{l_j<0} (-l_j)^{-l_j}
  * 瞬子数     K(q) = κ + Σ_j n_j j^3 q^j/(1-q^j) 的 Möbius 反演

诚实边界
--------
  1. 这是 one-parameter 模型；只有当电荷对应的超曲面 h^{1,1}=1（无需求解的
     奇点）时瞬子数才是整数。引擎不预判哪个族满足，交给整性判据自筛。
  2. 与 Möbius 反演数学等价，不是新物理公式；贡献是"输入即电荷、零族表"。
  3. 全程 Fraction，零浮点；构造性整数 = 分母恰为 1。
"""
from __future__ import annotations
from fractions import Fraction as F
from functools import lru_cache
from math import factorial


# ---------------------------------------------------------------------------
# 1. Fraction 幂级数工具（dict[n] -> Fraction，截断到 N）
# ---------------------------------------------------------------------------
def trim(s, N):
    return {n: v for n, v in s.items() if n <= N and v != 0}


def sadd(f, g, N):
    o = dict(f)
    for k, v in g.items():
        o[k] = o.get(k, F(0)) + v
        if o[k] == 0:
            del o[k]
    return trim(o, N)


def sscale(f, c):
    if c == 0:
        return {}
    return {k: v * c for k, v in f.items() if v}


def smul(f, g, N):
    o = {}
    for i, a in f.items():
        for j, b in g.items():
            if i + j <= N:
                o[i + j] = o.get(i + j, F(0)) + a * b
    return trim(o, N)


def sinv(f, N):
    f0 = f.get(0, F(0))
    assert f0 != 0, "sinv: zero constant"
    h = {k: -v / f0 for k, v in f.items() if k}
    r = {0: F(1) / f0}
    term = {0: F(1)}
    for _ in range(N + 1):
        term = smul(term, h, N)
        if not term:
            break
        r = sadd(r, term, N)
    return r


def sexp(f, N):
    r = {0: F(1)}
    term = {0: F(1)}
    for n in range(1, N + 1):
        term = smul(term, f, N)
        if not term:
            break
        r = sadd(r, {k: v / factorial(n) for k, v in term.items()}, N)
    return r


def sderiv(f):
    return {n: v * n for n, v in f.items() if n >= 1}


def scompose(f, g, N):
    pw = [{0: F(1)}]
    for _ in range(N):
        pw.append(smul(pw[-1], g, N))
    o = {}
    for n, c in f.items():
        if n <= N:
            o = sadd(o, sscale(pw[n], c), N)
    return o


def srevert(phi, N):
    """给定 q = z·phi(z), phi(0)=1，反演求 z(q)。"""
    z = {1: F(1)}
    for _ in range(N + 2):
        zn = smul({1: F(1)}, sinv(scompose(phi, z, N), N), N)
        if zn == z:
            break
        z = zn
    return z


@lru_cache(maxsize=None)
def H(n):
    n = int(n)
    return F(0) if n <= 0 else sum((F(1, i) for i in range(1, n + 1)), F(0))


@lru_cache(maxsize=None)
def mobius(n):
    n = int(n)
    if n <= 0:
        return 0
    cnt, m, p = 0, n, 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            cnt += 1
            if m % p == 0:
                return 0
        p += 1
    if m > 1:
        cnt += 1
    return (-1) ** cnt


# ---------------------------------------------------------------------------
# 2. 电荷向量校验与纯 GKZ 派生量
# ---------------------------------------------------------------------------
def validate(l):
    """校验一参数 CY 电荷：Σ=0，无零分量，至少一个正分量。

    支持两类一参数几何（共用同一条通用 Yukawa 公式）：
      - 加权超曲面 P^n(w)[d]：恰一个正分量 d，负分量为 -w_i；
      - 完全交叉 CICY P^n[ℓ_1,...,ℓ_r]：r 个正分量 ℓ_i，负分量 -1。
    κ=Π_pos/Π_neg、zc⁻¹=Π_pos l^l/Π_neg (-l)^(-l)、c_n=Π_pos(l_j n)!/Π_neg(-l_j n)!
    对两者都成立，故通用公式无需区分几何类型。
    """
    l = tuple(int(x) for x in l)
    if sum(l) != 0:
        raise ValueError("Σ l_j = %d != 0（违反 CY 条件）" % sum(l))
    pos = [x for x in l if x > 0]
    neg = [x for x in l if x < 0]
    if len(pos) < 1:
        raise ValueError("需要至少一个正分量，得到 %d 个" % len(pos))
    if len(neg) < 1:
        raise ValueError("需要至少一个负分量，得到 %d 个" % len(neg))
    if any(x == 0 for x in l):
        raise ValueError("电荷向量不能有零分量")
    return l


def degree(l):
    return [x for x in l if x > 0][0]


def kappa(l):
    """经典项 Π_pos l / Π_neg (-l)。"""
    num, den = 1, 1
    for j in l:
        if j > 0:
            num *= j
        else:
            den *= -j
    return F(num, den)


def zc_inv(l):
    """判别点倒数 Π_pos l^l / Π_neg (-l)^(-l)。"""
    num, den = 1, 1
    for j in l:
        if j > 0:
            num *= j ** j
        else:
            den *= (-j) ** (-j)
    return F(num, den)


def pf_step(l, n):
    """PF 递推因子 c_n / c_{n-1}，纯电荷构造。"""
    num, den = F(1), F(1)
    for j in l:
        if j > 0:
            for m in range(1, j + 1):
                num *= j * (n - 1) + m
        else:
            for m in range(1, -j + 1):
                den *= (-j) * (n - 1) + m
    return num / den


def c_n(l, n):
    """主周期系数 c_n = Π_pos (l_j n)! / Π_neg (-l_j n)!。"""
    num, den = 1, 1
    for j in l:
        if j > 0:
            num *= factorial(j * n)
        else:
            den *= factorial(-j * n)
    return F(num, den)


def A_n(l, n):
    """对数周期非 log 系数 Σ_j l_j H(|l_j| n)。"""
    return sum((F(j) * H(abs(j) * n) for j in l), F(0))


# ---------------------------------------------------------------------------
# 3. Frobenius 周期、镜像映射、Yukawa、瞬子数
# ---------------------------------------------------------------------------
def principal(l, N):
    return {n: c_n(l, n) for n in range(N + 1)}


def logperiod(l, N):
    return {n: c_n(l, n) * A_n(l, n) for n in range(1, N + 1)}


def mirror(l, N):
    """返回 (phi, z_of_q)，q = z·phi(z), phi(0)=1。"""
    v0 = principal(l, N)
    A = logperiod(l, N)
    Phi = smul(A, sinv(v0, N), N)
    phi = sexp(Phi, N)
    return phi, srevert(phi, N)


def yukawa_z(l, N):
    v0 = principal(l, N)
    A = logperiod(l, N)
    Phi = smul(A, sinv(v0, N), N)
    zp = sadd({0: F(1)}, sderiv(Phi), N)
    disc = sadd({0: F(1)}, {1: -zc_inv(l)}, N)
    v2 = smul(v0, v0, N)
    z2 = smul(zp, zp, N)
    z3 = smul(z2, zp, N)
    den = smul(smul(disc, v2, N), z3, N)
    return sscale(sinv(den, N), kappa(l))


def yukawa_q(l, N):
    Kz = yukawa_z(l, N)
    _, zq = mirror(l, N)
    return scompose(Kz, zq, N)


def instantons(l, dmax):
    l = validate(l)
    N = dmax + 3
    Kq = yukawa_q(l, N)
    out = {}
    for j in range(1, dmax + 1):
        s = F(0)
        for m in range(1, j + 1):
            if j % m == 0 and mobius(m):
                s += mobius(m) * Kq.get(j // m, F(0))
        out[j] = s / F(j ** 3)
    return out


def integrality_report(l, dmax):
    ns = instantons(l, dmax)
    bad = [j for j, v in ns.items() if v.denominator != 1]
    return {
        "charge": list(l), "degree": degree(l), "dmax": dmax,
        "kappa": str(kappa(l)), "zc_inv": str(zc_inv(l)),
        "all_integer": len(bad) == 0, "noninteger_orders": bad,
        "n1": str(ns.get(1)), "n2": str(ns.get(2)), "n3": str(ns.get(3)),
    }


def selfcheck_pf(l, nmax=8):
    """核对 pf_step 与 c_n/c_{n-1} 逐项相等（从电荷构造的 PF 自洽）。"""
    bad = []
    for n in range(1, nmax + 1):
        if pf_step(l, n) != c_n(l, n) / c_n(l, n - 1):
            bad.append(n)
    return {"charge": list(l), "checked": nmax, "mismatches": bad,
            "pass": len(bad) == 0}


if __name__ == "__main__":
    # 演示：输入只是整数数组，引擎不含族名。核对数据在 verify_gkz_native.py。
    demo = (5, -1, -1, -1, -1, -1)
    print("电荷向量 l =", demo, "（引擎只知道这串整数）")
    print("PF 自洽：", selfcheck_pf(demo))
    print("整性报告：", integrality_report(demo, 5))
