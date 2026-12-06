#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""verify_gkz_two_param.py — 两参数零族表引擎的验证层
================================================================================

本文件是【验证层】，引擎 gkz_two_param.py 不含任何锚点/族名。

三项验证
--------
[1] X18 电荷 -> 引擎 y111 / 瞬子数 与旧路径 x18_exact 逐项 Fraction 精确相等；
    并与旧路径流水线产物 results2/_BASELINE_X18/*.json 对照。
[2] 换一个电荷 -> 列出完整产出（瞬子数表 + 整性自筛诊断），展示产出由电荷驱动。
[3] 向后兼容：单参数 gkz_native 仍可用（--gkz 老路径不受影响）。
"""
from __future__ import annotations
from fractions import Fraction as F
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import gkz_two_param as G
import x18_exact as X

X18_L1 = (6, -1, -2, -3)
X18_L2 = (3, -1, -1, -1)
OTHER_L1 = (8, -1, -3, -4)
OTHER_L2 = (3, -1, -1, -1)


def sec(msg):
    print("\n" + "=" * 68)
    print(msg)
    print("=" * 68)


def verify_x18(N=8, dmax=6):
    m = G.TwoParamModel(X18_L1, X18_L2)
    new_y = m.yukawa111(N)
    old_y = X.yukawa111(N)
    y_eq = new_y == old_y
    y_diff = {k: (new_y.get(k), old_y.get(k))
              for k in set(new_y) | set(old_y)
              if new_y.get(k, F(0)) != old_y.get(k, F(0))}

    new_n = m.instantons(dmax)
    old_n = X.instantons_from_y111(old_y, dmax)
    n_eq = new_n == old_n
    n_diff = {k: (new_n.get(k), old_n.get(k))
              for k in set(new_n) | set(old_n)
              if new_n.get(k, F(0)) != old_n.get(k, F(0))}

    # 与旧路径流水线产物对照（若存在）
    art = {}
    base = os.path.join(HERE, "results2", "_BASELINE_X18")
    ipath = os.path.join(base, "instantons.json")
    if os.path.exists(ipath):
        import json
        data = json.load(open(ipath))["instantons"]
        mism = []
        for key, val in data.items():
            j, k = (int(x) for x in key.split(","))
            if new_n.get((j, k)) != F(val):
                mism.append((key, str(new_n.get((j, k))), val))
        art = {"exists": True, "count": len(data), "mismatches": mism}
    else:
        art = {"exists": False}

    return {
        "charge": [list(X18_L1), list(X18_L2)],
        "derived": m.as_dict(),
        "yukawa": {"terms": len(new_y), "exact_equal": y_eq,
                   "diff_count": len(y_diff)},
        "instantons": {"terms": len(new_n), "exact_equal": n_eq,
                       "diff_count": len(n_diff),
                       "all_integer": all(v.denominator == 1 for v in new_n.values())},
        "baseline_artifact": art,
        "anchors": {"%d,%d" % k: str(new_n[k])
                    for k in [(1, 1), (2, 1), (3, 1), (1, 0), (2, 0)] if k in new_n},
    }


def verify_other(dmax=6):
    m = G.TwoParamModel(OTHER_L1, OTHER_L2)
    n = m.instantons(dmax)
    rows = []
    for (j, k) in sorted(n, key=lambda t: (t[0] + t[1], t[0])):
        v = n[(j, k)]
        rows.append({"n": "n_{%d,%d}" % (j, k), "value": str(v),
                     "integer": v.denominator == 1})
    rep = m.integrality_report(dmax)
    return {"charge": [list(OTHER_L1), list(OTHER_L2)],
            "derived": m.as_dict(), "report": rep, "instantons": rows}


def verify_backcompat():
    import gkz_native as GN
    l = (5, -1, -1, -1, -1, -1)
    rep = GN.integrality_report(l, 5)
    ns = GN.instantons(l, 5)
    return {"charge": list(l), "n1": str(ns.get(1)),
            "all_integer": rep["all_integer"],
            "selfcheck_pf": GN.selfcheck_pf(l)["pass"]}


def main():
    sec("[1] X18 电荷 -> 旧路径逐项精确对比")
    v1 = verify_x18()
    print("  派生量:", v1["derived"]["delta1"], v1["derived"]["delta2"])
    print("  Yukawa 逐项相等:", "PASS" if v1["yukawa"]["exact_equal"] else "FAIL",
          "(%d 项)" % v1["yukawa"]["terms"])
    print("  瞬子数逐项相等:", "PASS" if v1["instantons"]["exact_equal"] else "FAIL",
          "(%d 项)" % v1["instantons"]["terms"])
    print("  全整数:", v1["instantons"]["all_integer"])
    print("  旧路径基线产物:", v1["baseline_artifact"].get("count", "N/A"),
          "项, 不一致:", len(v1["baseline_artifact"].get("mismatches", [])))
    print("  锚点:", v1["anchors"])

    sec("[2] 换一个电荷 -> 完整产出（电荷驱动 + 整性自筛）")
    v2 = verify_other()
    print("  电荷:", v2["charge"])
    print("  派生:", "d1=%s d2=%s Δ1=%s Δ2=%s" % (
        v2["derived"]["d1"], v2["derived"]["d2"],
        v2["derived"]["delta1"], v2["derived"]["delta2"]))
    print("  整性自筛: all_integer=%s 非整数数=%d" % (
        v2["report"]["all_integer"], v2["report"]["noninteger_count"]))
    print("  瞬子数表:")
    for row in v2["instantons"]:
        mark = "" if row["integer"] else "  <- 非整数（自筛拒绝）"
        print("    %-10s = %-22s%s" % (row["n"], row["value"], mark))

    sec("[3] 向后兼容（单参数 --gkz 老路径）")
    v3 = verify_backcompat()
    print("  quintic n1 =", v3["n1"], "全整数:", v3["all_integer"],
          "PF 自洽:", v3["selfcheck_pf"])

    ok = (v1["yukawa"]["exact_equal"] and v1["instantons"]["exact_equal"]
          and not v1["baseline_artifact"].get("mismatches", [])
          and v3["all_integer"] and v3["selfcheck_pf"])
    sec("总判定: %s" % ("PASS" if ok else "FAIL"))
    return {"x18": v1, "other": v2, "backcompat": v3, "all_pass": ok}


if __name__ == "__main__":
    import json
    r = main()
    out = os.path.join(HERE, "results2", "GKZ_TWO_PARAM.json")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    json.dump(r, open(out, "w"), ensure_ascii=False, indent=2)
    print("\n结果写入:", out)
