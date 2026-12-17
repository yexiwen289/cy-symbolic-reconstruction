#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""确认标准 Möbius 反演在向量格上成立（与能否从 R 读出 M 无关）。

M_w = Σ_{k>=1} e_{k·w}  对每个向量 w
e_w = Σ_{k>=1} μ(k)·M_{k·w}
"""
from __future__ import annotations
import random
from explore_mobius_2d import mobius
from explore_multiparam import canonical_multi, basis_element, cy_check

def M_full(e, V):
    """对每个出现过的向量 w 及其所有约数向量，定义 M_w=Σ_k e_{kw}。"""
    allw = set()
    for w in e:
        a, b = w
        # w 的所有"整数约向量" v 使 w = k v
        for k in range(1, V + 1):
            if a % k == 0 and b % k == 0:
                allw.add((a // k, b // k))
        allw.add(w)
    M = {}
    for w in allw:
        s = sum(e.get((w[0]*k, w[1]*k), 0) for k in range(1, V + 1))
        if s:
            M[w] = s
    return M, allw

def invert(M, allw, V):
    mu = mobius(V)
    rec = {}
    for w in allw:
        s = sum(mu[k] * M.get((w[0]*k, w[1]*k), 0) for k in range(1, V + 1))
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
        M, allw = M_full(e, V)
        rec = invert(M, allw, V)
        print(f"true={e} rec={rec} match={rec==e}")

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
        M, allw = M_full(e, V)
        rec = invert(M, allw, V)
        total += 1
        if rec == e: ok += 1
    print(f"\n标准Möbius反演(向量格): {ok}/{total} {'PASS' if ok==total else 'CHECK'}")

if __name__ == "__main__":
    main()
