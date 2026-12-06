#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""verify_gkz_frobenius.py — external anchor check for the general Frobenius period engine

Anchors come from published two-parameter X18 principal and logarithmic periods of CFKMP/HKTY; this script
only reads the engine output and compares it against external constants. Anchors are not written into the engine module.

X18 HKTY charges l1=(-6,3,2,0,0,0,1), l2=(0,0,0,1,1,1,-3)
    w0[(1,0)]  = 60          (= 6!)
    w0[(3,1)]  = 24504480
    S1[(3,1)]  = 185835696
    S2[(3,1)]  = -73513440
"""
from __future__ import annotations
import gkz_frobenius as GF

X18 = "-6,3,2,0,0,0,1;0,0,0,1,1,1,-3"

ANCHORS = {
    ("w0", (1, 0)): 60,
    ("w0", (3, 1)): 24504480,
    ("S1", (3, 1)): 185835696,
    ("S2", (3, 1)): -73513440,
}


def run():
    m = GF.get_model(X18)
    w0, s1, s2 = m.periods(6)
    tables = {"w0": w0, "S1": s1, "S2": s2}
    checks = []
    for (name, key), expect in ANCHORS.items():
        got = tables[name].get(key, GF.F(0))
        checks.append({
            "period": name, "key": list(key),
            "expect": expect, "got": str(got),
            "pass": got == GF.F(expect),
        })
    allp = all(c["pass"] for c in checks)
    # check CFKMP period shared origin: consistency across truncation orders
    w0_lo, _, _ = m.periods(4)
    stable = all(w0_lo.get(k, GF.F(0)) == v for k, v in w0.items()
                 if k[0] + k[1] <= 4)
    return {
        "model": m.as_dict(6),
        "checks": checks,
        "all_pass": allp,
        "truncation_stable": stable,
    }


if __name__ == "__main__":
    import json
    r = run()
    print(json.dumps(r, ensure_ascii=False, indent=2))
    print("ALL PASS:", r["all_pass"])
