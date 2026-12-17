#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""快速压力测试（不依赖 sympy）：直接按数学公式验证共线约分下的 Möbius 反演。

对每个本原方向 p，从电荷直接算「重数」M_p = Σ_{k>=1} e_{k·p}（这是 R 在该方向零极点重数的代数表达），
再用 e_w = Σ_k μ(k) M_{k·w} 反解，核对恢复规范电荷。重点覆盖共线（如 (6,3)=3(2,1)）约分情形。
"""
from __future__ import annotations
import random
from explore_multiparam import canonical_multi, basis_element, cy_check
from explore_mobius_2d import mobius

def M_from_e(e, V, m=2):
    """M_p = Σ_{k>=1} e_{k·p}，对每个本原方向 p。"""
    M = {}
    for p in e:
        a, b = p
        for k in range(1, V + 1):
            kp = (a * k, b * k)
            if kp in e:
                M[p] = M.get(p, 0) + e[kp]
    # 还需考虑 p 是 kp' 的倍数但 p 本身不在 e 的情况：遍历所有可能本原方向
    dirs = set()
    for a in range(-V, V + 1):
        for b in range(-V, V + 1):
            if a == 0 and b == 0:
                continue
            from math import gcd
            g = gcd(abs(a), abs(b))
            prim = (a // g, b // g)
            if prim[0] < 0 or (prim[0] == 0 and prim[1] < 0):
                prim = (-prim[0], -prim[1])
            dirs.add(prim)
    M = {}
    for p in dirs:
        s = 0
        for k in range(1, V + 1):
            kp = (p[0] * k, p[1] * k)
            s += e.get(kp, 0)
        if s:
            M[p] = s
    return M

def invert(M, V):
    mu = mobius(V)
    e = {}
    allp = set(M)
    for p in M:
        for k in range(1, V + 1):
            kp = (p[0] * k, p[1] * k)
            allp.add(kp)
    for w in allp:
        s = sum(mu[k] * M.get((w[0] * k, w[1] * k), 0) for k in range(1, V + 1))
        if s:
            e[w] = s
    return e

def main():
    # 显式共线/约分案例：(6,3)=3(2,1)，(4,2)=2(2,1)，(9,6)=3(3,2)
    special = [
        {(2, 1): 1, (6, 3): 2, (1, 1): -8},          # 共线 (6,3)=3(2,1)
        {(2, 1): -1, (4, 2): 3, (3, 1): -1},         # 共线 (4,2)=2(2,1)
        {(3, 2): 1, (9, 6): -2, (1, 1): -1, (2, 2): 1},  # 多层共线
    ]
    V = 12
    for e in special:
        M = M_from_e(e, V)
        rec = invert(M, V)
        print(f"true={e}\n  M={M}\n  rec={rec}  match={rec == e}")

    # 随机压力
    random.seed(7)
    H = []
    for a in range(1, 5):
        for b in range(-3, 4):
            if (a, b) == (1, 0) or b == 0:
                continue
            H.append((a, b))
    for b in range(2, 5):
        H.append((0, b))
    ok = 0
    total = 0
    for _ in range(2000):
        e = {}
        for w in H:
            c = random.randint(-2, 2)
            if c:
                e[w] = c
        e = {w: v for w, v in e.items() if v}
        if not e:
            continue
        M = M_from_e(e, V)
        rec = invert(M, V)
        total += 1
        if rec == e:
            ok += 1
    print(f"\n随机共线压力: {ok}/{total} 判定 {'PASS' if ok == total else 'CHECK'}")

if __name__ == "__main__":
    main()
