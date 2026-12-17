#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""修正版：规范电荷按「向量 w」索引（非本原方向）。Möbius 反演在倍数格上与单参数同构。

对每个非零向量 w（本原代表 * 倍数），定义沿该本原射线的求和函数：
  M(p) = Σ_{k>=1} e_{k·p}，p 本原
反演 e_{k·p} = Σ_{j>=1} μ(j) M_{jk·p}。
这与单参数 e_v=Σμ(k)M(kv) 完全相同，只是把标量 v 换成射线上的倍数 k。
"""
from __future__ import annotations
import random
from math import gcd
from explore_multiparam import canonical_multi, basis_element, cy_check
from explore_mobius_2d import mobius

def prim(w):
    a, b = w
    g = gcd(abs(a), abs(b))
    p = (a // g, b // g)
    if p[0] < 0 or (p[0] == 0 and p[1] < 0):
        p = (-p[0], -p[1])
    return p

def M_from_e(e, V):
    rays = {prim(w) for w in e}
    M = {}
    for p in rays:
        s = sum(e.get((p[0]*k, p[1]*k), 0) for k in range(1, V+1))
        if s:
            M[p] = s
    return M, rays

def invert(e, M, rays, V):
    mu = mobius(V)
    rec = {}
    for p in rays:
        for k in range(1, V+1):
            w = (p[0]*k, p[1]*k)
            s = sum(mu[t]*M.get((w[0]*t, w[1]*t), 0) for t in range(1, V+1))
            if s:
                rec[w] = s
    return rec

def main():
    V = 12
    special = [
        {(2, 1): 1, (6, 3): 2, (1, 1): -8},
        {(2, 1): -1, (4, 2): 3, (3, 1): -1},
        {(3, 2): 1, (9, 6): -2, (1, 1): -1, (2, 2): 1},
    ]
    for e in special:
        M, rays = M_from_e(e, V)
        rec = invert(e, M, rays, V)
        print(f"true={e}\n  M={M} rec={rec} match={rec==e}")

    random.seed(7)
    H = []
    for a in range(1, 5):
        for b in range(-3, 4):
            if (a, b) == (1, 0) or b == 0:
                continue
            H.append((a, b))
    for b in range(2, 5):
        H.append((0, b))
    ok = total = 0
    for _ in range(2000):
        e = {}
        for w in H:
            c = random.randint(-2, 2)
            if c: e[w] = c
        e = {w:v for w,v in e.items() if v}
        if not e: continue
        M, rays = M_from_e(e, V)
        rec = invert(e, M, rays, V)
        total += 1
        if rec == e: ok += 1
    print(f"\n随机(按向量索引)共线压力: {ok}/{total} {'PASS' if ok==total else 'CHECK'}")

if __name__ == "__main__":
    main()
