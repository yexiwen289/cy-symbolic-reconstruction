#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""verify_gkz_native.py — 外部锚点核对 + 从电荷的族扫描（零族表引擎的验证层）
================================================================================

本文件是【验证层】，不是引擎：
  - 锚点（外部已知瞬子数）只在这里出现，用于核对引擎输出，不进入 gkz_native。
  - 引擎 gkz_native.py 不含任何族名/次数/权重/瞬子数常量。

两项验证
--------
1. 锚点核对：把电荷向量喂给引擎，逐项比对外部已知低阶瞬子数（Fraction 相等）。
2. 族扫描 + 整性自筛：枚举所有 Σw=d 的良定义 one-parameter 电荷，让引擎
   从零算瞬子数，看哪些电荷【自己】给出整数。不预设哪个族应当通过。
"""
from __future__ import annotations
from fractions import Fraction as F
from math import gcd
from functools import reduce

import gkz_native as G

# ---- 外部锚点（核对用；来自文献，不属于引擎） ----
# 每个电荷 -> {阶: 已知瞬子数}。仅用于验证引擎输出是否吻合。
ANCHORS = {
    # 加权超曲面 P^4(w)[d]
    (5, -1, -1, -1, -1, -1): {1: 2875, 2: 609250, 3: 317206375},
    (6, -1, -1, -1, -1, -2): {1: 7884, 2: 6028452},
    (8, -1, -1, -1, -1, -4): {1: 29504, 2: 128834912},
    (10, -1, -1, -1, -2, -5): {1: 231200},
    # 完全交叉 CICY P^n[ℓ]（多正分量，NumberDB T689；quintic=(5) 已在上面）
    (2, 4, -1, -1, -1, -1, -1, -1): {1: 1280, 2: 92288},
    (3, 3, -1, -1, -1, -1, -1, -1): {1: 1053, 2: 52812},
    (2, 2, 3, -1, -1, -1, -1, -1, -1, -1): {1: 720, 2: 22428},
    (2, 2, 2, 2, -1, -1, -1, -1, -1, -1, -1, -1): {1: 512, 2: 9728},
}


def charge_from_weights(d, weights):
    """(d; w_0..w_k) -> 电荷向量 (d, -w_0, ..., -w_k)。"""
    return (d,) + tuple(-w for w in weights)


def verify_anchors(dmax=4):
    rows = []
    all_ok = True
    for l, anchors in ANCHORS.items():
        pf = G.selfcheck_pf(l, nmax=dmax)
        ns = G.instantons(l, dmax)
        checks = []
        for j, val in anchors.items():
            if j <= dmax:
                ok = ns[j] == F(val)
                checks.append((j, str(ns[j]), val, ok))
                all_ok &= ok
        rows.append({"charge": list(l), "pf_pass": pf["pass"],
                     "checks": checks})
    return {"all_match": all_ok, "rows": rows}


def well_formed(weights):
    """well-formed 加权射影空间：任意 k 个权重 gcd=1。"""
    k = len(weights) - 1
    from itertools import combinations
    return all(reduce(gcd, c) == 1 for c in combinations(weights, k))


def scan_families(d_min=5, d_max=12, dmax=6):
    """枚举 Σw=d 的 well-formed 电荷，让引擎自筛整数性。

    注意 dmax 必须 >= 5：伪整数电荷（h11>1 的奇点族）在 n_1..n_4 恰好整数，
    到 n_5 才破功。低阶截断会误判，故默认取 6 以给出干净的判据。
    """
    from itertools import combinations_with_replacement
    found = []
    for d in range(d_min, d_max + 1):
        # 5 个权重（one-parameter CY 超曲面 ⊂ P^4），非降序，每个整除 d 或任意
        for w in combinations_with_replacement(range(1, d + 1), 5):
            if sum(w) != d:
                continue
            if not well_formed(w):
                continue
            l = charge_from_weights(d, w)
            try:
                rep = G.integrality_report(l, dmax)
            except Exception:
                continue
            found.append({"d": d, "weights": list(w), "charge": list(l),
                          "all_integer": rep["all_integer"],
                          "kappa": rep["kappa"], "n1": rep["n1"],
                          "in_anchors": l in ANCHORS})
    passed = [f for f in found if f["all_integer"]]
    return {"scanned": len(found),
            "integer_charges": len(passed),
            "integer_list": passed,
            "noninteger_count": len(found) - len(passed)}


def main():
    import json
    print("=" * 72)
    print("GKZ 原生引擎验证 · 输入=电荷向量，引擎零族表")
    print("=" * 72)

    v = verify_anchors(dmax=4)
    print("\n[1] 外部锚点核对")
    for row in v["rows"]:
        print("  电荷", row["charge"], "PF自洽:", "PASS" if row["pf_pass"] else "FAIL")
        for j, got, exp, ok in row["checks"]:
            print("    n_%d = %-14s 期望 %-12s %s" %
                  (j, got, exp, "OK" if ok else "MISMATCH"))
    print("  锚点全匹配:", "PASS" if v["all_match"] else "FAIL")

    s = scan_families(d_min=5, d_max=12, dmax=6)
    print("\n[2] 族扫描 + 整性自筛（d=5..12, Σw=d, well-formed, 验到 n_6）")
    print("  扫描电荷数:", s["scanned"])
    print("  引擎判为整数的电荷数:", s["integer_charges"])
    for f in s["integer_list"]:
        print("    d=%-2d w=%-18s kappa=%-4s n1=%-10s 文献锚=%s" %
              (f["d"], f["weights"], f["kappa"], f["n1"], f["in_anchors"]))
    print("  非整数电荷数:", s["noninteger_count"])

    report = {"anchors": v, "scan": s,
              "result": "PASS" if v["all_match"] else "FAIL"}
    print("\nRESULT:", report["result"])
    return report


if __name__ == "__main__":
    main()
