#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""gkz_two_param.py — 从两参数 GKZ 电荷矩阵从零构造 CY 瞬子数（零族表）
================================================================================

去数据依赖
----------
输入只有两个整数电荷向量 l1, l2（各满足 Σ l_j = 0，各恰一个正分量）。
Yukawa 微分算子模板取自 CFKMP 的 K3-fibration 类结构定理（与单参数引擎的
K(z) 模板同性质：是数学结构，不是数据表），但代入的全部参数——
  d1, d2, Δ1=zc_inv(l1), Δ2=zc_inv(l2), 周期系数 Ck/uk/A_k/Yk/Nk——
全部从电荷矩阵从零派生。本文件【不含】任何族名、次数表、权重表、
瞬子数锚点，也不写死 432/27/18/1536（这些由 zc_inv/d1/d2 算出）。

与单参数引擎的对应
------------------
单参数:  K(z) = κ / [(1 - zc⁻¹ z) varpi0² (1 + zΦ')³]
两参数:  K111 用 CFKMP 的 T1..T4 组合，其中
   phat = B1/d2 + A1,  D = (1+Δ1 w1)^3 - Δ2·Δ1³ w1³ w2,
   T1 = d2² phat³/D,  T2 = d2² Δ1 w1 phat² Q/D,
   T3 = d2 Δ1² w1² phat Q²/D,  T4 = (1/d2)(Δ1³ w1³/D - 1/(1-Δ2 w2)) Q³,
   K111 = (T1+T2+T3+T4)/varpi0(q)²
对 X18 电荷 l1=(6,-1,-2,-3), l2=(3,-1,-1,-1) 即 Δ1=432, Δ2=27, d1=6, d2=3，
逐项精确等于旧路径 x18_exact.yukawa111。

诚实边界
--------
1. Yukawa 组合模板是 K3-fibration 类结构；换电荷后引擎照算，整性判据
   （分母==1）自行判断该电荷是否真正落在整数几何里。引擎不预判。
2. 与 CFKMP 符号推导数学等价，不是新物理公式；贡献是"输入即电荷矩阵、
   零族表、常数从电荷派生"。
3. 全程 Fraction、零浮点；构造性整数 = 分母恰为 1。
"""
from __future__ import annotations
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, comb


# ---------------------------------------------------------------------------
# 1. 通用二元 Fraction 幂级数工具（纯运算，无族数据）
# ---------------------------------------------------------------------------
def trim(f, N):
    return {k: v for k, v in f.items() if k[0] + k[1] <= N and v != 0}


def addp(f, g, N=None):
    o = dict(f)
    for k, v in g.items():
        o[k] = o.get(k, F(0)) + v
        if o[k] == 0:
            del o[k]
    return o if N is None else trim(o, N)


def scalep(f, c):
    if c == 0:
        return {}
    return {k: v * c for k, v in f.items()}


def mulp(f, g, N):
    o = {}
    for (i, j), a in f.items():
        for (k, l), b in g.items():
            if i + k + j + l <= N:
                key = (i + k, j + l)
                o[key] = o.get(key, F(0)) + a * b
    return {k: v for k, v in o.items() if v != 0}


def powp(f, n, N):
    r = {(0, 0): F(1)}
    for _ in range(n):
        r = mulp(r, f, N)
        if not r:
            break
    return r


def invp(f, N):
    f0 = f.get((0, 0), F(0))
    assert f0 != 0, "invp: zero constant"
    h = {k: v / f0 for k, v in f.items() if k != (0, 0)}
    r = {(0, 0): F(1)}
    term = {(0, 0): F(1)}
    nh = {k: -v for k, v in h.items()}
    for _ in range(1, N + 1):
        term = mulp(term, nh, N)
        if not term:
            break
        r = addp(r, term)
    return {k: v / f0 for k, v in r.items()}


def expp(f, N):
    r = {(0, 0): F(1)}
    term = {(0, 0): F(1)}
    for n in range(1, N + 1):
        term = mulp(term, f, N)
        if not term:
            break
        r = addp(r, {k: v / factorial(n) for k, v in term.items()})
    return r


def compose(f, g1, g2, N):
    p1 = [{(0, 0): F(1)}]
    for _ in range(N):
        p1.append(mulp(p1[-1], g1, N))
    p2 = [{(0, 0): F(1)}]
    for _ in range(N):
        p2.append(mulp(p2[-1], g2, N))
    o = {}
    for (i, j), c in f.items():
        if i + j > N:
            continue
        prod = mulp(p1[i], p2[j], N)
        o = addp(o, scalep(prod, c))
    return trim(o, N)


def d_q1(f, N):
    return {(i, j): v * i for (i, j), v in f.items() if i > 0}


def shift_div(f, axis, N):
    o = {}
    for (i, j), v in f.items():
        if axis == 0:
            assert i >= 1
            key = (i - 1, j)
        else:
            assert j >= 1
            key = (i, j - 1)
        o[key] = o.get(key, F(0)) + v
    return trim(o, N)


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
# 2. 电荷矩阵：解析、校验、从电荷派生的纯量
# ---------------------------------------------------------------------------
def parse_matrix(spec):
    """接受 '6,-1,-2,-3;3,-1,-1,-1' -> (l1, l2) 两个整数元组。"""
    if isinstance(spec, (tuple, list)) and len(spec) == 2:
        return tuple(int(x) for x in spec[0]), tuple(int(x) for x in spec[1])
    parts = [p.strip() for p in spec.split(";") if p.strip()]
    if len(parts) != 2:
        raise ValueError("两参数需要两个电荷向量，用分号分隔；得到 %d 个" % len(parts))
    out = []
    for part in parts:
        toks = [t.strip() for t in part.replace(" ", "").split(",") if t.strip()]
        out.append(tuple(int(t) for t in toks))
    return tuple(out[0]), tuple(out[1])


def validate(l):
    l = tuple(int(x) for x in l)
    if sum(l) != 0:
        raise ValueError("Σ l_j = %d != 0（违反 CY 条件）" % sum(l))
    pos = [x for x in l if x > 0]
    if len(pos) != 1:
        raise ValueError("每个电荷要求恰一个正分量，得到 %d 个" % len(pos))
    if any(x == 0 for x in l):
        raise ValueError("电荷向量不能有零分量")
    return l


def c_n(l, n):
    """主周期系数 c_n = Π_pos (l_j n)! / Π_neg (-l_j n)!。"""
    num, den = 1, 1
    for j in l:
        if j > 0:
            num *= factorial(j * n)
        else:
            den *= factorial(-j * n)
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


# ---------------------------------------------------------------------------
# 3. 两参数模型：所有周期分量与 Yukawa 从电荷矩阵派生
# ---------------------------------------------------------------------------
class TwoParamModel:
    """由两参数电荷矩阵完全驱动；不含族名/次数表/瞬子数表。"""

    def __init__(self, l1, l2):
        self.l1 = validate(l1)
        self.l2 = validate(l2)
        self.d1 = sum(j for j in self.l1 if j > 0)
        self.d2 = sum(j for j in self.l2 if j > 0)
        self.D1 = zc_inv(self.l1)
        self.D2 = zc_inv(self.l2)
        self.key = "gkz2:%s;%s" % (
            ",".join(str(x) for x in self.l1), ",".join(str(x) for x in self.l2))
        self.label = "GKZ two-param d1=%d d2=%d (Δ1=%s Δ2=%s)" % (
            self.d1, self.d2, self.D1, self.D2)

    # -- CFKMP 型周期分量：全部由 l1/l2/d1/d2 派生 --
    def uk(self, k):
        """u_k(n) = (-1)^n C(k, d2·n) c_n(l2)，来自第二电荷。"""
        d2 = self.d2
        return {n: (-1) ** n * comb(k, d2 * n) * c_n(self.l2, n)
                for n in range(0, k // d2 + 1)}

    def A_k(self, k):
        """对数周期系数 Σ_j l1_j H(|l1_j| k)，来自第一电荷。"""
        return sum((F(j) * H(abs(j) * k) for j in self.l1), F(0))

    def Yk(self, k):
        """Y_k(n) = u_k(n)(H(k) - H(n))。"""
        u = self.uk(k)
        return {n: u[n] * (H(k) - H(n)) for n in u}

    def Nk(self, k, N):
        """N_k(n)：n<=k/d2 用调和数差，其余解析延拓项。"""
        d2 = self.d2
        out = {n: self.uk(k)[n] * (H(n) - H(k - d2 * n))
               for n in range(0, k // d2 + 1)}
        for n in range(k // d2 + 1, N + 1):
            out[n] = F(factorial(k) * (-1) ** (k + 1) * factorial(d2 * n - k - 1),
                       factorial(n) ** 3)
        return {n: v for n, v in out.items() if v != 0}

    def utildek(self, k, N):
        """对数周期组合 u_k A_k + Y_k + N_k。"""
        if k == 0:
            return self.Nk(0, N)
        d = {n: self.uk(k)[n] * self.A_k(k) for n in self.uk(k)}
        for src in (self.Yk(k), self.Nk(k, N)):
            for n, v in src.items():
                d[n] = d.get(n, F(0)) + v
        return {n: v for n, v in d.items() if v != 0}

    def build_series(self, N):
        """返回 (varpi0, S1, S2) 三个二元级数，键 (k,n)。"""
        v0, s1, s2 = {}, {}, {}
        for k in range(0, N + 1):
            ck = (-1) ** k * c_n(self.l1, k)
            for dst, src in ((v0, self.uk(k)),
                             (s1, self.utildek(k, N)),
                             (s2, self.Nk(k, N))):
                for n, c in src.items():
                    dst[(k, n)] = dst.get((k, n), F(0)) + ck * c
        return tuple({k: v for k, v in d.items() if v} for d in (v0, s1, s2))

    def invert_mirror(self, N):
        """不动点迭代反演 w(q)：w1=-q1 exp(-S1/varpi0), w2=-q2 exp(d2 S2/varpi0)。"""
        w1 = {(1, 0): F(-1)}
        w2 = {(0, 1): F(-1)}
        v0, s1, s2 = self.build_series(N)
        d2 = self.d2
        for _ in range(N + 3):
            V0 = compose(v0, w1, w2, N)
            a1 = compose(s1, w1, w2, N)
            a2 = compose(s2, w1, w2, N)
            iv0 = invp(V0, N)
            r1 = scalep(mulp(a1, iv0, N), -1)
            r2 = scalep(mulp(a2, iv0, N), d2)
            n1 = mulp({(1, 0): F(-1)}, expp(r1, N), N)
            n2 = mulp({(0, 1): F(-1)}, expp(r2, N), N)
            if n1 == w1 and n2 == w2:
                break
            w1, w2 = n1, n2
        return w1, w2

    def yukawa111(self, N):
        """CFKMP 型 Yukawa 张量 C111，常数 d1/d2/Δ1/Δ2 全从电荷派生。"""
        w1, w2 = self.invert_mirror(N)
        tw1 = shift_div(w1, 0, N)
        tw2 = shift_div(w2, 1, N)
        A1 = addp({(0, 0): F(1)}, mulp(d_q1(tw1, N), invp(tw1, N), N), N)
        B1 = mulp(d_q1(tw2, N), invp(tw2, N), N)
        d2, D1, D2 = self.d2, self.D1, self.D2
        Q = B1
        P = addp(scalep(B1, F(1, d2)), A1, N)
        one = {(0, 0): F(1)}
        base = addp(one, scalep(w1, D1), N)
        Dd = addp(powp(base, 3, N),
                  scalep(mulp(powp(w1, 3, N), w2, N), -D2 * D1 ** 3), N)
        invD = invp(Dd, N)
        inv1m = invp(addp(one, scalep(w2, -D2), N), N)
        P2 = mulp(P, P, N)
        P3 = mulp(P2, P, N)
        Q2 = mulp(Q, Q, N)
        Q3 = mulp(Q2, Q, N)
        w12 = mulp(w1, w1, N)
        w13 = mulp(w12, w1, N)
        T1 = scalep(mulp(P3, invD, N), F(d2 ** 2))
        T2 = scalep(mulp(mulp(mulp(w1, P2, N), Q, N), invD, N), F(d2 ** 2 * D1))
        T3 = scalep(mulp(mulp(mulp(w12, P, N), Q2, N), invD, N), F(d2 * D1 ** 2))
        bracket = addp(scalep(mulp(w13, invD, N), D1 ** 3), scalep(inv1m, -1), N)
        T4 = scalep(mulp(bracket, Q3, N), F(1, d2))
        ys = addp(addp(addp(T1, T2, N), T3, N), T4, N)
        v0, _, _ = self.build_series(N)
        v0q = compose(v0, w1, w2, N)
        return {k: v for k, v in mulp(ys, invp(powp(v0q, 2, N), N), N).items() if v}

    def instantons(self, dmax):
        """二元 Möbius 反演：n_{j,k} = j⁻³ Σ_{m|gcd} μ(m) y_{j/m,k/m}。"""
        y = self.yukawa111(dmax + 3)
        out = {}
        for j in range(1, dmax + 1):
            for k in range(0, dmax + 1):
                if j + k > dmax:
                    continue
                s = F(0)
                for m in range(1, j + 1):
                    if j % m == 0 and k % m == 0:
                        s += mobius(m) * y.get((j // m, k // m), F(0))
                out[(j, k)] = s / F(j ** 3)
        return out

    def integrality_report(self, dmax):
        n = self.instantons(dmax)
        bad = [k for k, v in n.items() if v.denominator != 1]
        return {
            "key": self.key, "label": self.label, "dmax": dmax,
            "d1": self.d1, "d2": self.d2,
            "delta1": str(self.D1), "delta2": str(self.D2),
            "all_integer": len(bad) == 0, "noninteger_count": len(bad),
            "n10": str(n.get((1, 0))), "n11": str(n.get((1, 1))),
        }

    def as_dict(self):
        return {
            "key": self.key, "label": self.label,
            "charge1": list(self.l1), "charge2": list(self.l2),
            "d1": self.d1, "d2": self.d2,
            "delta1": str(self.D1), "delta2": str(self.D2),
            "data_source": "gkz_two_param (zero family table)",
        }


def get_model(spec):
    """工厂：字符串/二元组 -> TwoParamModel。"""
    l1, l2 = parse_matrix(spec)
    return TwoParamModel(l1, l2)


if __name__ == "__main__":
    # 演示：输入只是两个整数数组，引擎不含族名。核对数据在 verify_gkz_two_param.py。
    demo = ((6, -1, -2, -3), (3, -1, -1, -1))
    m = TwoParamModel(*demo)
    print("两参数电荷矩阵：", demo)
    print("派生量：", m.as_dict())
    print("整性报告：", m.integrality_report(6))
