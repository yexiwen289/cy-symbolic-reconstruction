#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""moduli_backend.py — Unified moduli backend (let --moduli drive the entire pipeline)
==========================================================================

Background
----------
Before the refactor, --moduli was recognized only by S8/S9 (universal-constraint
checks), while S1-S7 were hard-wired to X18:
  S1 called x18_exact.yukawa111 directly, S2 called sr_exact_solver,
  S4 hard-coded X18 literature instanton values, S6/S7 tied to X18
  MajorRing/y111.
This module abstracts those data sources into one backend, so that once a
moduli is specified, all 10 stages pull data from it.

Why only families with real GKZ data are registered
---------------------------------------------------
An abstract topological class (h11, complex dimension) cannot generate Yukawa
coefficients — one topology admits many families with different coefficients.
A moduli that can actually produce the full numerical output must have
GKZ/period data. The repository has 5 such moduli:
  quintic / sextic / octic / dectic (one-parameter CY hypersurfaces) + X18
  (two-parameter CICY).
Pure representations such as CY4_h11_1 / CY5_h11_1 have no real family and can
only serve as verification lenses; this backend explicitly rejects them from
driving the full pipeline (honest boundary, no fabricated data).

Unified convention
------------------
All coefficients/instantons use two-parameter keys (j,k):
  - one-parameter families map to (j,0) (k always 0), compatible with the
    "j,k" string format of yukawa.json / instantons.json;
  - X18 keeps its native (j,k).
Downstream stages (S5/S7/S8/S9) therefore need no data-format changes.

Zero float: Fraction throughout, constructive integers, no np.float.
"""
from __future__ import annotations

import sys
import os
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import cy_families as CF
import x18_exact as E

# Registry: key -> metadata. Only these 5 families have real GKZ data to drive the pipeline.
FAMILIES = {
    "quintic": {
        "rank": 1, "p": 3, "dim_h11": 1, "kind": "one_param",
        "label": "Quintic X_5 ⊂ P^4", "degree": 5, "weights": (1, 1, 1, 1, 1),
    },
    "sextic": {
        "rank": 1, "p": 3, "dim_h11": 1, "kind": "one_param",
        "label": "Sextic X_6 ⊂ P(1,1,1,1,2)", "degree": 6, "weights": (1, 1, 1, 1, 2),
    },
    "octic": {
        "rank": 1, "p": 3, "dim_h11": 1, "kind": "one_param",
        "label": "Octic X_8 ⊂ P(1,1,1,1,4)", "degree": 8, "weights": (1, 1, 1, 1, 4),
    },
    "dectic": {
        "rank": 1, "p": 3, "dim_h11": 1, "kind": "one_param",
        "label": "Dectic X_10 ⊂ P(1,1,1,2,5)", "degree": 10, "weights": (1, 1, 1, 2, 5),
    },
    "X18": {
        "rank": 2, "p": 3, "dim_h11": 2, "kind": "two_param",
        "label": "X18(1,1,1,6,9) CICY", "degree": None, "weights": None,
    },
}

# Representation-name aliases -> real family keys (let old --moduli CY3_h11_* drive the pipeline)
REP_ALIAS = {
    "CY3_h11_1": "quintic",
    "CY3_h11_2": "X18",
    # CY4_h11_1 / CY5_h11_1 have no real data; intentionally unmapped (get_backend rejects them)
}


def list_moduli():
    """List all moduli keys that can drive the full pipeline."""
    return list(FAMILIES.keys())


def resolve_key(key):
    """Resolve an alias to a real family key; return None if unresolvable."""
    if key in FAMILIES:
        return key
    if key in REP_ALIAS:
        return REP_ALIAS[key]
    return None


def majorize_coeff(x):
    """ceil(|x|): rational -> nonnegative integer upper bound."""
    x = F(x)
    return -(-abs(x.numerator) // x.denominator)


def _gcd(a, b):
    a, b = abs(a), abs(b)
    while b:
        a, b = b, a % b
    return a


class ModuliBackend:
    """Unified moduli backend: given a family, provide Yukawa coefficients,
    instanton numbers, upper bounds, and the classical term."""

    def __init__(self, key):
        real = resolve_key(key)
        if real is None:
            raise ValueError(
                "Moduli %r has no real GKZ data and cannot drive the full pipeline."
                "Available: %s (abstract representations such as CY4_h11_1 can only "
                "serve as verification lenses, with no data)"
                % (key, ", ".join(list_moduli())))
        self.key = real
        meta = FAMILIES[real]
        self.rank = meta["rank"]
        self.p = meta["p"]
        self.dim_h11 = meta["dim_h11"]
        self.kind = meta["kind"]
        self.label = meta["label"]
        self.degree = meta["degree"]
        self.weights = meta["weights"]

    # ---- Classical term (Yukawa constant) ----
    def classical(self):
        """Classical Yukawa term C111(0). one-param=kappa, X18=9."""
        if self.kind == "one_param":
            return F(CF.get_family(self.key).kappa)
        return F(9)  # X18 classical C111 term

    # ---- Yukawa q-coefficients c_{j,k} (constant term removed) ----
    def yukawa_coeffs(self, N):
        """Return {(j,k): Fraction} with (0,0) removed. one-param maps to (j,0)."""
        if self.kind == "one_param":
            fam = CF.get_family(self.key)
            Kq = CF.yukawa_q_series(fam, N)
            return {(j, 0): Kq.get(j, F(0)) for j in range(1, N + 1)}
        y = E.yukawa111(N)
        return {k: v for k, v in y.items() if k != (0, 0)}

    # ---- Instanton numbers n_{j,k} ----
    def instantons(self, N, dmax):
        """Return {(j,k): Fraction}, constructive integers. one-param maps to (j,0)."""
        if self.kind == "one_param":
            fam = CF.get_family(self.key)
            nd = CF.instantons_from_family(fam, dmax)
            return {(j, 0): nd.get(j, F(0)) for j in range(1, dmax + 1)}
        y = E.yukawa111(N)
        return E.instantons_from_y111(y, dmax)

    # ---- Rigorous integer upper bounds (majorant inversion isomorphism) ----
    def upper_bounds(self, N, dmax):
        """Return {"j,k": int}, rigorous integer upper bounds with |n_{j,k}| <= bound.

        Formula: |n_{a,b}| <= ceil( (1/a^p) sum_{m|gcd(a,b)} ceil|c_{a/m,b/m}| ).
        Derived from inversion n=(1/a^p) sum mu(m) c with |mu|<=1 and termwise
        majorization; zero float.
        """
        c = self.yukawa_coeffs(N)
        out = {}
        for a in range(1, dmax + 1):
            bmax = 0 if self.kind == "one_param" else dmax - a
            for b in range(0, bmax + 1):
                g = _gcd(a, b)
                if g == 0:
                    continue
                s = 0
                for m in range(1, g + 1):
                    if a % m == 0 and b % m == 0:
                        sub = (a // m, b // m)
                        s += majorize_coeff(c.get(sub, F(0)))
                bound = -(-s // (a ** self.p))  # ceil(s / a^p)
                out["%d,%d" % (a, b)] = bound
        return out

    # ---- Envelope check: |n| <= bound ----
    def envelope_check(self, inst_str_keys, bounds):
        """inst_str_keys: {"j,k": int}; bounds: {"j,k": int}."""
        violations = []
        checked = 0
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
        """Map to the representation name used by universal_constraint/universal_cross (S8/S9)."""
        return "CY%d_h11_%d" % (self.p, self.rank)

    def as_dict(self):
        return {
            "key": self.key, "label": self.label, "rank": self.rank,
            "complex_dimension": self.p, "dim_h11": self.dim_h11,
            "kind": self.kind, "representation": self.rep_name(),
        }


def get_backend(key):
    """Factory: moduli name / gkz:charge -> unified backend.

    'gkz:<c0,c1,...>'      -> gkz_backend (one-parameter zero-family-table engine);
    'gkz:<l1>;<l2>'        -> gkz_two_param_backend (general two-parameter engine,
                           l1/l2 separated by a semicolon; legal charges all-integral,
                           illegal charges rejected at construction time).
    Both build data from charges at zero; all 10 downstream stages are agnostic.
    """
    if isinstance(key, str) and key.startswith("gkz:"):
        spec = key[4:]
        if ";" in spec:
            import gkz_two_param_backend as GT2
            return GT2.get_backend(spec)
        import gkz_backend as GB
        return GB.get_backend(spec)
    return ModuliBackend(key)


def main(argv=None):
    import argparse
    import json
    import time

    p = argparse.ArgumentParser(description="Unified moduli backend: let --moduli drive the full pipeline")
    p.add_argument("--list", action="store_true", help="list all moduli that can drive the pipeline")
    p.add_argument("--moduli", type=str, default="quintic", help="moduli key")
    p.add_argument("--dmax", type=int, default=8, help="max order for instantons/bounds")
    p.add_argument("--N", type=int, default=None, help="Yukawa truncation order (default dmax+3)")
    p.add_argument("--json", type=str, default=None, help="write JSON summary")
    a = p.parse_args(argv)

    if a.list:
        print("=" * 68)
        print("Real moduli that can drive the full pipeline (with GKZ data)")
        print("=" * 68)
        for k in list_moduli():
            m = FAMILIES[k]
            print("  %-9s rank=%d p=%d  %s" %
                  (k, m["rank"], m["p"], m["label"]))
        print("  Aliases:", ", ".join("%s->%s" % (k, v) for k, v in REP_ALIAS.items()))
        print("  Note: CY4_h11_1/CY5_h11_1 have no real data; verification only, cannot drive the pipeline")
        return {"moduli": list_moduli()}

    t0 = time.time()
    b = get_backend(a.moduli)
    N = a.N if a.N is not None else a.dmax + 3
    c = b.yukawa_coeffs(N)
    n = b.instantons(N, a.dmax)
    bounds = b.upper_bounds(N, a.dmax)
    inst_str = {"%d,%d" % k: (v.numerator if v.denominator == 1 else str(v))
                for k, v in n.items()}
    env = b.envelope_check(inst_str, bounds)

    print("=" * 68)
    print("Unified moduli backend · %s" % b.label)
    print("=" * 68)
    print("  rank=%d  p=%d  classical C111(0)=%s" % (b.rank, b.p, b.classical()))
    print("  Yukawa coefficients: %d  instantons: %d  bounds: %d" %
          (len(c), len(n), len(bounds)))
    print("  Constructive integers: %d/%d  envelope |n|<=bound: %s (%d items)" %
          (sum(1 for v in n.values() if v.denominator == 1), len(n),
           "PASS" if env["all_satisfied"] else "FAIL", env["checked"]))
    keys = sorted(n)[:6]
    print("  Low-order instantons:")
    for k in keys:
        print("    n_%s = %s" % (k, n[k]))
    print("  RESULT: %s  (%.2fs)" %
          ("PASS" if env["all_satisfied"] else "FAIL", time.time() - t0))
    print("=" * 68)

    report = {
        "module": "moduli_backend", "backend": b.as_dict(),
        "N": N, "dmax": a.dmax,
        "num_yukawa": len(c), "num_instantons": len(n),
        "constructive_integrality": sum(1 for v in n.values() if v.denominator == 1),
        "envelope": env,
        "result": "PASS" if env["all_satisfied"] else "FAIL",
    }
    if a.json:
        with open(a.json, "w") as f:
            json.dump(report, f, indent=2, ensure_ascii=False)
        print("  Wrote", a.json)
    return report


if __name__ == "__main__":
    main()
