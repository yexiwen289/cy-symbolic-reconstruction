#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""随机压力测试：二维 Möbius 反演在共线/约分电荷上的稳健性。"""
from __future__ import annotations
import random
from explore_multiparam import canonical_multi, basis_element, cy_check
from explore_mobius_2d import recover

def main():
    random.seed(99)
    H = []
    for a in range(1, 5):
        for b in range(-3, 4):
            if (a, b) == (1, 0) or b == 0:
                continue
            H.append((a, b))
    for b in range(2, 5):
        H.append((0, b))
    ok, total = 0, 0
    fail = []
    for _ in range(120):
        coefs = {w: random.randint(-2, 2) for w in H}
        coefs = {w: v for w, v in coefs.items() if v}
        if not coefs:
            continue
        cols = []
        for w, c in coefs.items():
            cols += basis_element(w, 2) * abs(c)
            # c<0 时用反向电荷
            if c < 0:
                cols = [tuple(-x for x in col) for col in basis_element(w, 2)] * abs(c) + cols
        if not cy_check(cols):
            continue
        e_true = canonical_multi(cols)
        e_rec, consistent, M = None, None, None
        try:
            et, er, cs, M = recover(cols, V=10)
        except Exception as ex:
            fail.append((coefs, "EXC " + str(ex)))
            total += 1
            continue
        total += 1
        if et == er and cs:
            ok += 1
        else:
            fail.append((coefs, (et, er, cs)))
    print(f"随机压力测试: {ok}/{total}")
    print(f"失败样例数: {len(fail)}")
    for f in fail[:3]:
        print("  ", f)
    print(f"判定: {'PASS' if total > 0 and ok == total else 'CHECK'}")

if __name__ == "__main__":
    main()
