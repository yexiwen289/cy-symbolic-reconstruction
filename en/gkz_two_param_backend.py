#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""gkz_two_param_backend.py — wrap the general two-parameter instanton engine as a unified moduli backend
============================================================================================================

Integration
-----------
Implements exactly the same interface as moduli_backend.ModuliBackend (rank/p/kind/key/
label/classical/yukawa_coeffs/instantons/upper_bounds/envelope_check/rep_name/as_dict),
so none of unified_pipeline's 10 stages change: once _backend(cfg) returns this object,
S1..S9 all draw data from zero via two-parameter GKZ charges.

All data come from gkz_general_two_param (admissibility self-check) + gkz_two_param
(CFKMP skeleton):
  - only legal charges are accepted (K3-fiber, d2=3, integral Δ1, primitive); illegal
    charges raise at construction, the pipeline fails immediately and emits no junk;
  - zero family table, zero anchors, zero floats, entirely in Fraction.

Keys look like "gkz:6,-1,-2,-3;3,-1,-1,-1" (semicolon-separated charge rows);
moduli_backend.get_backend delegates here when a "gkz:" key contains a semicolon.
"""
from __future__ import annotations
import sys
import os
from fractions import Fraction as F
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import gkz_general_two_param as GT
import gkz_two_param as G


def _majorize(x):
    """ceil(|x|): Fraction -> non-negative integer bound (same convention as moduli_backend)."""
    x = F(x)
    return -(-abs(x.numerator) // x.denominator)


def parse_charge2(spec):
    """Accept an 'l1;l2' string -> two validated charge tuples; illegal charges raise ValueError."""
    if isinstance(spec, str):
        rows = [r.strip() for r in spec.split(";") if r.strip()]
        if len(rows) != 2:
            raise ValueError("two-parameter charge must be two 'l1;l2' rows separated by a semicolon, got %d rows" % len(rows))
        l1 = tuple(int(t.strip()) for t in rows[0].replace(" ", "").split(",") if t.strip())
        l2 = tuple(int(t.strip()) for t in rows[1].replace(" ", "").split(",") if t.strip())
    else:
        if len(spec) != 2:
            raise ValueError("two-parameter charge must be two charge rows")
        l1, l2 = tuple(int(x) for x in spec[0]), tuple(int(x) for x in spec[1])
    return l1, l2


class GeneralTwoParamBackend:
    """general two-parameter backend: charge-driven, admissibility self-check, interface identical to ModuliBackend."""

    def __init__(self, spec):
        self.l1, self.l2 = parse_charge2(spec)
        self.engine = GT.GeneralTwoParam(self.l1, self.l2)
        if not self.engine.adm["admissible"]:
            raise ValueError("two-parameter charge is inadmissible, refusing to drive pipeline: " +
                             "; ".join(self.engine.adm["reasons"]))
        self.key = "gkz:" + ",".join(str(x) for x in self.l1) + ";" + \
                   ",".join(str(x) for x in self.l2)
        self.rank = 2
        self.p = 3
        self.dim_h11 = 2
        self.kind = "two_param"
        self.d1 = self.engine.adm["d1"]
        self.d2 = self.engine.adm["d2"]
        self.label = "GKZ two-param charge l1=%s l2=%s (d1=%d,d2=%d)" % (
            list(self.l1), list(self.l2), self.d1, self.d2)

    def classical(self):
        """classical Yukawa κ111: derived from the (0,0) constant term of the Yukawa tensor."""
        return self.engine.model.yukawa111(1).get((0, 0), F(0))

    def yukawa_coeffs(self, N):
        """{(j,k): Fraction}, j+k<=N, constant term removed."""
        y = self.engine.model.yukawa111(N)
        return {k: v for k, v in y.items() if k != (0, 0)}

    def instantons(self, N, dmax):
        """{(j,k): Fraction}, j+k<=dmax; constructive integrality guaranteed by Fraction denominators."""
        return self.engine.instantons(dmax)

    def upper_bounds(self, N, dmax):
        """{'j,k': int}, rigorous Majorant inversion bound (zero floats, two-parameter gcd lattice)."""
        c = self.yukawa_coeffs(N)
        out = {}
        for a in range(1, dmax + 1):
            for b in range(0, dmax + 1):
                if a + b > dmax:
                    continue
                g = gcd(a, b) if b else a
                s = 0
                for m in range(1, g + 1):
                    if a % m == 0 and b % m == 0:
                        s += _majorize(c.get((a // m, b // m), F(0)))
                out["%d,%d" % (a, b)] = -(-s // (a ** self.p))
        return out

    def envelope_check(self, inst_str_keys, bounds):
        """|n_{j,k}| <= bound_{j,k}."""
        violations, checked = [], 0
        for key, val in inst_str_keys.items():
            if key not in bounds:
                continue
            checked += 1
            if abs(int(val)) > int(bounds[key]):
                violations.append({"key": key, "|n|": abs(int(val)),
                                   "bound": int(bounds[key])})
        return {
            "contract": "|n_{j,k}| <= bound_{j,k} (rigorous integer majorant)",
            "checked": checked,
            "all_satisfied": len(violations) == 0,
            "violations": len(violations),
            "violation_detail": violations[:5],
        }

    def rep_name(self):
        """map to the rank-2 CY3 representation of universal_constraint."""
        return "CY%d_h11_%d" % (self.p, self.rank)

    def as_dict(self):
        d = self.engine.adm.copy()
        d.update({
            "key": self.key, "label": self.label, "rank": self.rank,
            "complex_dimension": self.p, "dim_h11": self.dim_h11,
            "kind": self.kind, "representation": self.rep_name(),
            "charge1": list(self.l1), "charge2": list(self.l2),
            "data_source": "gkz_general_two_param (zero family table)",
        })
        return d


def get_backend(spec):
    return GeneralTwoParamBackend(spec)


if __name__ == "__main__":
    import json
    b = get_backend("6,-1,-2,-3;3,-1,-1,-1")
    print("=" * 68)
    print("two-parameter GKZ backend ·", b.label)
    print("=" * 68)
    print("  key:", b.key)
    print("  as_dict:", json.dumps(b.as_dict(), ensure_ascii=False)[:300])
    n = b.instantons(18, 6)
    print("  low-order instantons:", {k: str(v) for k, v in list(n.items())[:4]})
    print("  all integer:", all(v.denominator == 1 for v in n.values()))
    bounds = b.upper_bounds(18, 6)
    env = b.envelope_check({"%d,%d" % k: int(v) for k, v in n.items()}, bounds)
    print("  bound envelope:", "PASS" if env["all_satisfied"] else "FAIL", "(%d 项)" % env["checked"])
