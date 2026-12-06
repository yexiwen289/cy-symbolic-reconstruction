#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""verify_gkz_native.py — External anchor checks + charge-based family scan (verification layer)
================================================================================

This file is the VERIFICATION layer, not the engine:
  - Anchors (externally known instanton numbers) appear only here to check output; never enter gkz_native.
  - The engine gkz_native.py contains no family-name/degree/weight/instanton constants.

Two verifications
--------
1. Anchor check: feed charges to the engine, compare low-order instantons termwise (Fraction equality).
2. Family scan + integrality self-filter: enumerate all well-formed one-parameter charges with Σw=d, let engine
      compute instantons from scratch and see which charges THEMSELVES give integers. No family presupposed to pass.
"""
from __future__ import annotations
from fractions import Fraction as F
from math import gcd
from functools import reduce

import gkz_native as G

# ---- External anchors (for checking only; from literature, not part of engine) ----
# Each charge -> {order: known instanton number}. Only used to verify engine output.
ANCHORS = {
    # Weighted hypersurfaces P^4(w)[d]
    (5, -1, -1, -1, -1, -1): {1: 2875, 2: 609250, 3: 317206375},
    (6, -1, -1, -1, -1, -2): {1: 7884, 2: 6028452},
    (8, -1, -1, -1, -1, -4): {1: 29504, 2: 128834912},
    (10, -1, -1, -1, -2, -5): {1: 231200},
    # Complete intersections CICY P^n[ℓ] (multiple positives, NumberDB T689; quintic=(5) above)
    (2, 4, -1, -1, -1, -1, -1, -1): {1: 1280, 2: 92288},
    (3, 3, -1, -1, -1, -1, -1, -1): {1: 1053, 2: 52812},
    (2, 2, 3, -1, -1, -1, -1, -1, -1, -1): {1: 720, 2: 22428},
    (2, 2, 2, 2, -1, -1, -1, -1, -1, -1, -1, -1): {1: 512, 2: 9728},
}


def charge_from_weights(d, weights):
    """(d; w_0..w_k) -> charge vector (d, -w_0, ..., -w_k)."""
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
    """Well-formed weighted projective space: gcd of any k weights equals 1."""
    k = len(weights) - 1
    from itertools import combinations
    return all(reduce(gcd, c) == 1 for c in combinations(weights, k))


def scan_families(d_min=5, d_max=12, dmax=6):
    """Enumerate well-formed charges with Σw=d and let the engine self-filter integrality.

       Note dmax must be >= 5: pseudo-integer charges (singular, h11>1) are integral
       through n_1..n_4 and fail only at n_5. Low truncation misjudges; default 6 is clean.
    """
    from itertools import combinations_with_replacement
    found = []
    for d in range(d_min, d_max + 1):
        # 5 weights (one-parameter CY hypersurface ⊂ P^4), nondecreasing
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
    print("GKZ native engine verification · input=charge vector, engine zero family table")
    print("=" * 72)

    v = verify_anchors(dmax=4)
    print("\n[1] External anchor checks")
    for row in v["rows"]:
        print("  charge", row["charge"], "PF self-consistency:", "PASS" if row["pf_pass"] else "FAIL")
        for j, got, exp, ok in row["checks"]:
            print("    n_%d = %-14s expected %-12s %s" %
                  (j, got, exp, "OK" if ok else "MISMATCH"))
    print("  all anchors matched:", "PASS" if v["all_match"] else "FAIL")

    s = scan_families(d_min=5, d_max=12, dmax=6)
    print("\n[2] Family scan + integrality self-filter (d=5..12, Σw=d, well-formed, to n_6)")
    print("  charges scanned:", s["scanned"])
    print("  charges judged integral:", s["integer_charges"])
    for f in s["integer_list"]:
        print("    d=%-2d w=%-18s kappa=%-4s n1=%-10s lit_anchor=%s" %
              (f["d"], f["weights"], f["kappa"], f["n1"], f["in_anchors"]))
    print("  non-integer charges:", s["noninteger_count"])

    report = {"anchors": v, "scan": s,
              "result": "PASS" if v["all_match"] else "FAIL"}
    print("\nRESULT:", report["result"])
    return report


if __name__ == "__main__":
    main()
