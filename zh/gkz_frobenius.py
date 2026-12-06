#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""gkz_frobenius.py — general 两参数 GKZ Frobenius 周期引擎（零族表、零锚点）
================================================================================

与 gkz_two_param.py 的区别
--------------------------
gkz_two_param 用 CFKMP 的 K3-fibration 专用骨架（每个电荷恰一个正分量、
Yukawa 组合 T1..T4 依赖"第一电荷 base、第二电荷 fiber"）。本模块不假设
任何纤维化结构：输入是 HKTY (4.2) 约定下的**任意**两参数 GKZ 电荷矩阵，
每个电荷行允许多个正分量（加权超曲面 / CICY 都覆盖）。

从电荷派生的量（无族名、无次数表、无瞬子数锚点）
------------------------------------------------
给定两个电荷行 l^(1), l^(2)（每个长度 p+1，Σ_j l^(k)_j = 0），按列索引
i = 0..p，每列是一个二元组 a_i = (l^(1)_i, l^(2)_i)。GKZ 主周期系数：

    c(n1,n2) = Γ(1 - <a_0, n>) / Π_{i>0} Γ(1 + <a_i, n>)

（HKTY 归一化 c(0,0)=1；负号约定即 a_0 是超曲面次数行）。取 n>=0 使各
Γ 自变量为正整数，得到纯有理系数。ρ 导数（log 系数）：

    A_k(n1,n2) = -l^(k)_0 · H(-<a_0,n>) - Σ_{i>0} l^(k)_i · H(<a_i,n>)

Frobenius 周期（截断阶 N）：

    w0  = Σ c(n) x^n
    S1  = Σ c(n) A_1(n) x^n      (# log x1 系数)
    S2  = Σ c(n) A_2(n) x^n      (# log x2 系数)

三者为二元 Fraction 幂级数，键 (n1,n2)。镜像映射 t_k = S_k / w0。

已验证锚点（在 verify_gkz_frobenius.py；仅作外部核对，不在本文件写死）
------------------------------------------------------------------------
X18 HKTY 电荷 l1=(-6,3,2,0,0,0,1), l2=(0,0,0,1,1,1,-3)：
    w0[(1,0)]  = 60
    S1[(3,1)]  = 185835696
    S2[(3,1)]  = -73513440
逐项等于 CFKMP 骨架 v0 / utilde / N 经同一变量后的系数——证明 general
Frobenius 周期与 K3-fibration 骨架同源，但本引擎不依赖骨架函数形式。

诚实边界
--------
Frobenius 周期是全 general 的；把它们推到整数瞬子数还需要交数张量 κ_ijk
（拓宽输入）与 GKZ 判别式（fan/三角剖分）。本模块只负责"周期层"，Yukawa
层在 gkz_general_yukawa.py，输入显式包含 κ 与判别式数据。全程 Fraction。
"""
from __future__ import annotations
from fractions import Fraction as F
from functools import lru_cache
from math import factorial


# --------------------------- 二元 Fraction 级数 ---------------------------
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


def invp(f, N):
    f0 = f.get((0, 0), F(0))
    assert f0 != 0, "invp: zero constant"
    h = {k: -v / f0 for k, v in f.items() if k != (0, 0)}
    r = {(0, 0): F(1)}
    term = {(0, 0): F(1)}
    for _ in range(1, N + 1):
        term = mulp(term, h, N)
        if not term:
            break
        r = addp(r, term)
    return {k: v / f0 for k, v in r.items()}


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


# --------------------------- 电荷解析与校验 ---------------------------
def parse_charges(spec):
    """'l1;l2' 字符串 -> (tuple, tuple)。例：
       '-6,3,2,0,0,0,1;0,0,0,1,1,1,-3'
    """
    if isinstance(spec, (tuple, list)) and len(spec) == 2 and \
            all(isinstance(x, (tuple, list)) for x in spec):
        return tuple(int(x) for x in spec[0]), tuple(int(x) for x in spec[1])
    parts = [p.strip() for p in spec.split(";") if p.strip()]
    if len(parts) != 2:
        raise ValueError("两参数需要两个电荷行，用分号分隔；得到 %d 个" % len(parts))
    rows = []
    for part in parts:
        toks = [t.strip() for t in part.replace(" ", "").split(",") if t.strip()]
        rows.append(tuple(int(t) for t in toks))
    if len(rows[0]) != len(rows[1]):
        raise ValueError("两个电荷行长度必须相等")
    return rows[0], rows[1]


def validate_charges(l1, l2):
    l1, l2 = tuple(l1), tuple(l2)
    if len(l1) != len(l2):
        raise ValueError("电荷行长度不等")
    if sum(l1) != 0 or sum(l2) != 0:
        raise ValueError("Σ l^(k) != 0（违反 CY / Calabi–Yau 条件）")
    if any(a == 0 and b == 0 for a, b in zip(l1, l2)):
        raise ValueError("存在零列 (0,0)，不是有效的 GKZ 电荷")
    return l1, l2


class FrobeniusModel:
    """general 两参数 Frobenius 周期模型：完全由 HKTY 电荷矩阵驱动。"""

    def __init__(self, l1, l2):
        self.l1, self.l2 = validate_charges(l1, l2)
        self.cols = tuple(zip(self.l1, self.l2))          # a_i, i=0..p
        self.p = len(self.cols) - 1
        self.key = "gkzfrob:%s;%s" % (
            ",".join(str(x) for x in self.l1), ",".join(str(x) for x in self.l2))
        npos1 = sum(1 for x in self.l1 if x > 0)
        npos2 = sum(1 for x in self.l2 if x > 0)
        self.label = "GKZ Frobenius (%d+%d pos, p=%d)" % (npos1, npos2, self.p)

    # -- 从电荷派生的纯量 --
    def _a0(self, n1, n2):
        a, b = self.cols[0]
        return a * n1 + b * n2            # <a_0, n>

    def coeff(self, n1, n2):
        """c(n1,n2) = Γ(1-<a0,n>) / Π_{i>0} Γ(1+<a_i,n>)，非负整数参数。"""
        a0neg = -self._a0(n1, n2)
        if a0neg < 0:
            return F(0)
        num = factorial(a0neg)
        den = 1
        for (a, b) in self.cols[1:]:
            v = a * n1 + b * n2
            if v < 0:
                return F(0)
            den *= factorial(v)
        return F(num, den)

    def A(self, k, n1, n2):
        """第 k 个 ρ 导数（log 系数）：-l^k_0 H(-<a0,n>) - Σ_{i>0} l^k_i H(<a_i,n>)。"""
        a0, b0 = self.cols[0]
        l0 = (a0, b0)[k]
        s = -F(l0) * H(-self._a0(n1, n2))
        for (a, b) in self.cols[1:]:
            lk = (a, b)[k]
            v = a * n1 + b * n2
            if v > 0 and lk != 0:
                s -= F(lk) * H(v)
        return s

    def periods(self, N):
        """返回 (w0, S1, S2)：三个二元 Fraction 级数，键 (n1,n2)。"""
        w0, s1, s2 = {}, {}, {}
        for n1 in range(N + 1):
            for n2 in range(N + 1 - n1):
                cc = self.coeff(n1, n2)
                if cc == 0:
                    continue
                a1 = self.A(0, n1, n2)
                a2 = self.A(1, n1, n2)
                w0[(n1, n2)] = cc
                if a1:
                    s1[(n1, n2)] = cc * a1
                if a2:
                    s2[(n1, n2)] = cc * a2
        return w0, s1, s2

    def mirror(self, N):
        """镜像映射 t_k = S_k / w0（二元级数）。"""
        w0, s1, s2 = self.periods(N)
        iw0 = invp(w0, N)
        return mulp(s1, iw0, N), mulp(s2, iw0, N)

    def as_dict(self, N=5):
        w0, s1, s2 = self.periods(N)
        return {
            "key": self.key, "label": self.label,
            "charge1": list(self.l1), "charge2": list(self.l2),
            "cols": [list(c) for c in self.cols],
            "w0_10": str(w0.get((1, 0), 0)),
            "S1_31": str(s1.get((3, 1), 0)),
            "S2_31": str(s2.get((3, 1), 0)),
            "data_source": "gkz_frobenius (zero family table)",
        }


def get_model(spec):
    l1, l2 = parse_charges(spec)
    return FrobeniusModel(l1, l2)


if __name__ == "__main__":
    x18 = "-6,3,2,0,0,0,1;0,0,0,1,1,1,-3"
    m = get_model(x18)
    print("general Frobenius 模型：", m.label)
    print(m.as_dict())
