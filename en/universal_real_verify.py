#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Real-moduli verification of the universal constraint: feed the genuine
GKZ→Yukawa coefficients of four one-parameter families plus the two-parameter
X18 into UCIC, verify the universal constraint on real data, and report that
the weight-exponent upper bound reaches the CY complex dimension.

This is the real-data seam between universal_constraint.py and the existing
engines:
  - cy_families.yukawa_q_series(fam, N) supplies one-parameter real c (Fraction)
  - x18_exact.yukawa111(N) supplies two-parameter real c (Fraction)
No snapshot replay: c is recomputed from the GKZ closed form.
"""
from __future__ import annotations

import json
import os
import sys
from fractions import Fraction as F

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import cy_families as CF
import x18_exact as E
import universal_constraint as U


def real_coeffs_one_param(fam_key: str, dmax: int) -> dict:
    """Yukawa q-coefficients c_j = [q^j] K(q), j=1..dmax, of a one-parameter family."""
    fam = CF.get_family(fam_key)
    Kq = CF.yukawa_q_series(fam, dmax + 3)
    return {(j,): Kq.get(j, F(0)) for j in range(1, dmax + 1)}


def real_coeffs_x18(dmax: int) -> dict:
    """Two-parameter X18 y111 coefficients (drop the (0,0) constant term)."""
    y = E.yukawa111(dmax + 3)
    return {k: v for k, v in y.items() if k != (0, 0) and sum(k) <= dmax}


def verify_one_param(fam_key: str, p: int, dmax: int = 9) -> dict:
    c = real_coeffs_one_param(fam_key, dmax)
    rep = U.ModuliRepresentation(1, p, 0, fam_key)
    cert = U.certify_from_coefficients(c, rep, dmax)
    adm = U.admissible_exponents(c, rank=1, pmax=7, dmax=dmax)
    return {
        "family": fam_key,
        "representation": rep.as_dict(),
        "certificate": cert.as_dict(),
        "admissible_exponents": adm,
        "conclusion": "PASS" if cert.all_pass else "FAIL",
    }


def verify_x18(p: int, dmax: int = 9) -> dict:
    c = real_coeffs_x18(dmax)
    rep = U.ModuliRepresentation(2, p, 0, "X18")
    cert = U.certify_from_coefficients(c, rep, dmax)
    adm = U.admissible_exponents(c, rank=2, pmax=6, dmax=dmax)
    return {
        "family": "X18(1,1,1,6,9)",
        "representation": rep.as_dict(),
        "certificate": cert.as_dict(),
        "admissible_exponents": adm,
        "conclusion": "PASS" if cert.all_pass else "FAIL",
    }


def main(argv=None) -> dict:
    import argparse
    p = argparse.ArgumentParser(description="Universal constraint real-data verification")
    p.add_argument("--dmax", type=int, default=9)
    p.add_argument("--json", type=str, default="results2/UNIVERSAL_REAL_VERIFY.json")
    a = p.parse_args(argv)

    reports = []
    # Four CY3 one-parameter families, weight exponent p=3 (CY3 complex dimension)
    for key in ["quintic", "sextic", "octic", "dectic"]:
        reports.append(verify_one_param(key, p=3, dmax=a.dmax))
    # Two-parameter X18, weight exponent p=3
    reports.append(verify_x18(p=3, dmax=a.dmax))

    all_pass = all(r["conclusion"] == "PASS" for r in reports)
    # Weight-exponent upper bound: the true CY3 dimension p=3 must lie in the
    # admissible set (lower requirement); the upper bound is >= 3 and not
    # unique (F3 honest boundary). Forcing equality to 3 would over-assert:
    # dectic admits p=4 due to extra divisibility of low-order numbers.
    upper_bounds = [r["admissible_exponents"]["max_p"] for r in reports]
    contains_p3 = all(3 in r["admissible_exponents"]["admissible_p"] for r in reports)
    upper_ok = all(u is not None and u >= 3 for u in upper_bounds)
    report = {
        "engine": "UCIC real-data verification",
        "families": reports,
        "dmax": a.dmax,
        "all_pass": all_pass,
        "weight_exponent_upper_bounds": upper_bounds,
        "p_3_admissible_for_all": contains_p3,
        "upper_bound_ge_cy3_dimension": upper_ok,
        "honest_boundary": (
            "integrality admits p in {1,...,u} with u>=3 (dectic u=4 due to "
            "extra divisibility of low-order numbers): it gives only a LOWER "
            "requirement p<=upper and never pins p uniquely. p must be supplied "
            "as a topological input (= Yukawa tensor rank = CY complex dimension)."),
        "result": "PASS" if (all_pass and contains_p3 and upper_ok) else "FAIL",
    }

    here = os.path.dirname(os.path.abspath(__file__))
    out = a.json if os.path.isabs(a.json) else os.path.join(here, a.json)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as f:
        json.dump(report, f, indent=2, ensure_ascii=False)

    print("=" * 76)
    print("Universal constraint · real-moduli verification")
    print("=" * 76)
    for r in reports:
        cert = r["certificate"]
        adm = r["admissible_exponents"]
        print("  %-18s int=%-4s cong=%-4s close=%-4s Mobius=%-4s maxp=%s  %s" % (
            r["family"],
            "PASS" if cert["integrality_all"] else "FAIL",
            "PASS" if cert["congruence_all"] else "FAIL",
            "PASS" if cert["forward_closure"] else "FAIL",
            "PASS" if cert["mobius_matrix_identity"] else "FAIL",
            adm["max_p"], r["conclusion"]))
    print("  " + "-" * 72)
    print("  p=3 admissible (all CY3):", "PASS" if contains_p3 else "FAIL")
    print("  upper bound >= CY3 dim 3:", "PASS" if upper_ok else "FAIL", upper_bounds)
    print("  RESULT:", report["result"])
    print("  written", out)
    return report


if __name__ == "__main__":
    main()
