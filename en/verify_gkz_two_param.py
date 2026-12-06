#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""verify_gkz_two_param.py — Verification layer of the two-parameter zero-family-table engine
================================================================================

This is the VERIFICATION layer; engine gkz_two_param.py contains no anchors/family names.

Three verifications
--------
[1] X18 charge -> engine y111 / instantons exactly equal termwise (Fraction) to legacy x18_exact;
        and cross-checked against legacy pipeline artifacts results2/_BASELINE_X18/*.json.
[2] Change the charge -> list full output (instanton table + integrality self-filter) to show output is charge-driven.
[3] Backward compatibility: one-parameter gkz_native still works (legacy --gkz path unaffected).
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

    # Cross-check against legacy pipeline artifacts (if present)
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
    sec("[1] X18 charge -> termwise exact comparison with legacy path")
    v1 = verify_x18()
    print("  derived:", v1["derived"]["delta1"], v1["derived"]["delta2"])
    print("  Yukawa termwise equal:", "PASS" if v1["yukawa"]["exact_equal"] else "FAIL",
          "(%d terms)" % v1["yukawa"]["terms"])
    print("  instantons termwise equal:", "PASS" if v1["instantons"]["exact_equal"] else "FAIL",
          "(%d terms)" % v1["instantons"]["terms"])
    print("  all integers:", v1["instantons"]["all_integer"])
    print("  legacy baseline artifacts:", v1["baseline_artifact"].get("count", "N/A"),
          "items, mismatches:", len(v1["baseline_artifact"].get("mismatches", [])))
    print("  anchors:", v1["anchors"])

    sec("[2] Change charge -> full output (charge-driven + integrality self-filter)")
    v2 = verify_other()
    print("  charge:", v2["charge"])
    print("  derived:", "d1=%s d2=%s Δ1=%s Δ2=%s" % (
        v2["derived"]["d1"], v2["derived"]["d2"],
        v2["derived"]["delta1"], v2["derived"]["delta2"]))
    print("  integrality self-filter: all_integer=%s noninteger_count=%d" % (
        v2["report"]["all_integer"], v2["report"]["noninteger_count"]))
    print("  instanton table:")
    for row in v2["instantons"]:
        mark = "" if row["integer"] else "  <- noninteger (self-filtered)"
        print("    %-10s = %-22s%s" % (row["n"], row["value"], mark))

    sec("[3] Backward compatibility (one-parameter legacy --gkz path)")
    v3 = verify_backcompat()
    print("  quintic n1 =", v3["n1"], "all integers:", v3["all_integer"],
          "PF self-consistency:", v3["selfcheck_pf"])

    ok = (v1["yukawa"]["exact_equal"] and v1["instantons"]["exact_equal"]
          and not v1["baseline_artifact"].get("mismatches", [])
          and v3["all_integer"] and v3["selfcheck_pf"])
    sec("overall verdict: %s" % ("PASS" if ok else "FAIL"))
    return {"x18": v1, "other": v2, "backcompat": v3, "all_pass": ok}


if __name__ == "__main__":
    import json
    r = main()
    out = os.path.join(HERE, "results2", "GKZ_TWO_PARAM.json")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    json.dump(r, open(out, "w"), ensure_ascii=False, indent=2)
    print("\nresult written to:", out)
