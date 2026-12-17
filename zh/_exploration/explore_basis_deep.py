#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""深挖显式基：对一批精确构造的规范电荷，验证 c = ∏ g_w^{e_w}。"""
from fractions import Fraction as F
from math import factorial
import random
from explore_multiparam import canon, canonical_multi, cy_check, period_multi, period_from_charges, basis_element

def main():
    N = 6
    m = 2
    # 基向量集合 H（有限窗口）
    H = []
    for a in range(1, 4):
        for b in range(-3, 4):
            if (a, b) == (1, 0) or b == 0:
                continue
            if canon((a, b))[1] == 1:
                H.append((a, b))
    for b in range(2, 4):
        H.append((0, b))

    # 验证每个基元素本身是合法 CY
    for w in H:
        cols = basis_element(w, m)
        assert cy_check(cols), (w, cols)
    print(f"基向量窗口 |H| = {len(H)}，全部为合法 CY 电荷")

    # 预计算每个基元素的规范电荷 e^w 与周期基元 g_w[i,j]
    g = {}
    ew = {}
    for w in H:
        cols = basis_element(w, m)
        ew[w] = canonical_multi(cols)
        g[w] = tuple(period_from_charges(cols, (i, j)) for i in range(N) for j in range(N))

    random.seed(2024)
    ok = 0
    total = 0
    for _ in range(500):
        coefs = {w: random.randint(-2, 2) for w in H}
        coefs = {w: v for w, v in coefs.items() if v}
        if not coefs:
            continue
        # 正确的规范电荷 = 各基元素规范电荷的线性组合
        e = {}
        for w, coef in coefs.items():
            for ww, vv in ew[w].items():
                e[ww] = e.get(ww, 0) + coef * vv
        e = {w: v for w, v in e.items() if v}
        total += 1
        good = True
        for idx in range(1, N):
            for jdx in range(1, N):
                val = F(1)
                for w, coef in coefs.items():
                    val *= g[w][idx * N + jdx] ** coef
                target = period_multi(e, (idx, jdx), m)
                if val != target:
                    good = False
                    break
            if not good:
                break
        if good:
            ok += 1
    print(f"显式基生成验证: {ok}/{total}")
    print(f"判定: {'PASS' if total > 0 and ok == total else 'CHECK'}")

if __name__ == "__main__":
    main()
