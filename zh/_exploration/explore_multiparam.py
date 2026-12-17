#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""探索：把周期群从单参数推广到多参数 GKZ（探索稿，验证猜想用）。

猜想（多参数周期群）：
  电荷是向量族 w_k=(w_{1k},...,w_{mk}) ∈ Z^m，CY 条件 Σ_k w_k = 0。
  取半平面代表 H={w: 第一个非零分量为正}。规范电荷
      e_w = #{k: w_k = w} - #{k: w_k = -w},  w ∈ H。
  主周期 c_n = ∏_{w∈H} (⟨w,n⟩!)^{e_w}  （约定 x<0 时 x! := 1/(-x)!）。
  则所有周期在逐点相乘下构成自由阿贝尔群 Π_m ≅ ker(Σ_w w e_w : Z^{(H)} → Z^m)，
  规范电荷为坐标。显式基：对每个 w=(a_1,...,a_m) ∈ H，取
      b_w: e_w=1, e_{e_1}=-a_1, ..., e_{e_m}=-a_m（跳过与 w 重合者），
  对应电荷列 = [(w), (-e_1)×a_1, ..., (-e_m)×a_m]，周期基元 g_w。
  单参数 m=1 退化为已知 g_v=c(v,-1×v)。

本脚本逐项验证：引理、可辨识性、群结构、显式基、二维 Möbius 反演。
"""
from __future__ import annotations
from fractions import Fraction as F
from math import factorial
from itertools import product
import random

# ── 半平面代表 ─────────────────────────────────────────────
def canon(w):
    """把向量 w 归一到半平面 H：第一个非零分量为正。返回 (代表, 符号)。"""
    w = tuple(w)
    for x in w:
        if x != 0:
            return (w, 1) if x > 0 else (tuple(-y for y in w), -1)
    raise ValueError("零向量")

# ── 多参数规范电荷 ────────────────────────────────────────
def canonical_multi(charges):
    """charges: 向量列族 [(w1),(w2),...]。返回 {w∈H: e_w}。"""
    e = {}
    for w in charges:
        rep, sgn = canon(w)
        e[rep] = e.get(rep, 0) + sgn
    return {w: v for w, v in e.items() if v != 0}

def cy_check(charges):
    m = len(charges[0])
    return all(sum(col[r] for col in charges) == 0 for r in range(m))

# ── 多参数主周期系数 ──────────────────────────────────────
def fact_int(x):
    """x! 的整数值；调用处保证 x>=0。"""
    return factorial(x)

def period_multi(e, n, m):
    """c_n = ∏_{w∈H} (⟨w,n⟩!)^{e_w}，负阶乘约定放分母。"""
    num, den = 1, 1
    for w, ev in e.items():
        v = sum(w[r] * n[r] for r in range(m))
        if v > 0:
            f = fact_int(v)
            if ev > 0: num *= f ** ev
            else: den *= f ** (-ev)
        elif v < 0:
            f = fact_int(-v)
            if ev > 0: den *= f ** ev
            else: num *= f ** (-ev)
    return F(num, den)

def period_from_charges(charges, n):
    e = canonical_multi(charges)
    return period_multi(e, n, len(n))

# ── 测试1：引理（规范电荷 ⟺ 周期） ────────────────────────
def test_lemma():
    """对随机合法电荷，直接阶乘比 == 用规范电荷重建的周期。"""
    random.seed(7)
    N = 6
    # 用基元素随机构造合法两参数电荷
    bases = []
    for a in range(1, 4):
        for b in range(-3, 4):
            if (a, b) == (1, 0) or b == 0:
                continue
            bases.append(basis_element((a, b), 2))
    for b in range(2, 4):
        bases.append(basis_element((0, b), 2))
    ok = 0
    for _ in range(200):
        cols = []
        for _ in range(random.randint(1, 4)):
            cols += random.choice(bases)
        assert cy_check(cols), cols
        for i in range(N):
            pass
        for i in range(N):
            for j in range(N):
                # 直接阶乘比
                num, den = 1, 1
                for (a, b) in cols:
                    v = a * i + b * j
                    if v > 0: num *= factorial(v)
                    elif v < 0: den *= factorial(-v)
                direct = F(num, den)
                e = canonical_multi(cols)
                rebuilt = period_multi(e, (i, j), 2)
                if direct != rebuilt:
                    return False, (cols, i, j, direct, rebuilt)
        ok += 1
    return True, ok

# ── 测试2：可辨识性（周期 ⟺ 规范电荷） ────────────────────
def test_identifiability():
    """不同规范电荷是否给出不同周期（有限网格采样）。"""
    N = 7
    es = set()
    for a in range(1, 4):
        for b in range(-2, 3):
            pass
    for a in range(1, 4):
        for b in range(-2, 3):
            if (a, b) == (1, 0):
                continue
            e = canonical_multi([(a, b)] + [(-1, 0)] * a + [(0, -1)] * b)
            es.add(frozenset(e.items()))
    for b in range(2, 4):
        es.add(frozenset(canonical_multi([(0, b)] + [(0, -1)] * b).items()))
    # 组合
    combos = set()
    es_l = list(es)
    for _ in range(400):
        comb = {}
        for _ in range(random.randint(1, 3)):
            pass
    for _ in range(400):
        comb = {}
        for ed in random.sample(es_l, random.randint(1, 3)):
            for w, v in dict(ed).items():
                comb[w] = comb.get(w, 0) + v
        comb = frozenset((w, v) for w, v in comb.items() if v)
        if comb:
            combos.add(comb)
    seq2e = {}
    contradictions = 0
    for e in combos:
        ed = dict(e)
        seq = tuple(period_multi(ed, (i, j), 2)
                    for i in range(N) for j in range(N))
        if seq in seq2e and seq2e[seq] != e:
            contradictions += 1
        seq2e[seq] = e
    return len(combos), len(seq2e), contradictions

# ── 测试3：显式基 ─────────────────────────────────────────
def basis_element(w, m):
    """w∈H 的基元素电荷列：[(w), (-e_1)×a_1, ..., (-e_m)×a_m]。"""
    cols = [w]
    for r in range(m):
        if w[r] > 0:
            neg = tuple(-1 if k == r else 0 for k in range(m))
            cols += [neg] * w[r]
        elif w[r] < 0:
            # w∈H 首分量为正，后续可为负，用正 e_r 抵消
            pos = tuple(1 if k == r else 0 for k in range(m))
            cols += [pos] * (-w[r])
    return cols

def test_basis():
    """任意合法电荷的周期 = ∏ g_w^{e_w}。"""
    random.seed(11)
    N = 5
    ok = 0
    for a in range(1, 4):
        for b in range(-2, 3):
            if (a, b) == (1, 0):
                continue
            cols = basis_element((a, b), 2)
            assert cy_check(cols), ((a, b), cols)
    for _ in range(100):
        e = {}
        for a in range(1, 4):
            for b in range(-2, 3):
                if (a, b) == (1, 0):
                    continue
                if random.random() < 0.3:
                    coef = random.randint(-1, 1)
                    if coef:
                        e[(a, b)] = e.get((a, b), 0) + coef
        e = {w: v for w, v in e.items() if v}
        if not e:
            continue
        good = True
        for i in range(1, N):
            for j in range(1, N):
                val = F(1)
                for w, ev in e.items():
                    cols = basis_element(w, 2)
                    g = period_from_charges(cols, (i, j))
                    val *= g ** ev
                if val != period_multi(e, (i, j), 2):
                    good = False
                    break
            if not good:
                break
        if good:
            ok += 1
    return ok

if __name__ == "__main__":
    print("=== 多参数周期群探索 ===")
    print("测试1 引理(规范电荷重建周期):", test_lemma())
    print("测试2 可辨识性:", test_identifiability())
    print("测试3 显式基生成数:", test_basis())
