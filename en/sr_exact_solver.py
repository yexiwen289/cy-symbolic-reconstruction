#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Coefficient-domain anchored solver -- pure exact Fraction version (constructive integrality proof).

Difference from sr_coefficient_solver.py (the mpmath numerical version):
  Numerical version: target = mpmath y111 coefficient, 80 dps lu_solve, integrality is numerical near-integer 1.7e-36.
  This module: target = the Fraction y111 coefficient from x18_exact (denominator==1), A is an integer matrix,
          solved exactly by Fraction Gaussian elimination; every denominator of n must be 1 -- a constructive integrality proof,
          with zero floating point and zero dps parameters, completely eliminating the precision wall.

Mathematical structure (the construction of A is locked by Yukawa holomorphy + DVV, with no data-estimated parameters):
  y111 - 9 = sum_{j,k} j^3 n_{j,k} Q_{jk}/(1-Q_{jk}),  Q_{jk}=q1^j q2^k
  => c_{a,b} = [q1^a q2^b](y111-9) = sum_{m|gcd(a,b)} (a/m)^3 n_{a/m,b/m}
  Written as A n = c: A[(j,k),(j/m,k/m)] += (j/m)^3,  c[(j,k)] = [q1^j q2^k](y111-9).
  This is a lower-triangular integer system; its inverse is exactly the Möbius inversion matrix (sr_formal_verification.py
  proves A·M = I symbolically with sympy).

Honest boundaries:
  1. Mathematically equivalent to Möbius inversion, not a new physical formula; the contribution is to restate the inversion as
     exact linear identification in the anchored basis and to give a constructive integrality certificate.
  2. y111 comes from GKZ data; this is still an inversion machine, not a discovery machine.
  3. The exact integrality of the target comes from the Fraction engine of x18_exact (zero floating point).
"""
from fractions import Fraction as F

import x18_exact as E


def keys_for(dmax):
    """Index set of unknowns (j,k): j>=1, k>=0, j+k<=dmax."""
    return [(j, k) for j in range(1, dmax + 1)
            for k in range(0, dmax + 1) if j + k <= dmax]


def build_exact_system(y, dmax):
    """Construct the anchored system A n = c with exact integers.

    Returns (keys, A, c): A is list[list[Fraction]] (in fact all integers),
    c is list[Fraction] (taken from the Fraction y111 coefficients).
    """
    keys = keys_for(dmax)
    idx = {key: i for i, key in enumerate(keys)}
    m = len(keys)
    A = [[F(0)] * m for _ in range(m)]
    c = [F(0)] * m
    for j, k in keys:
        ri = idx[(j, k)]
        for d in range(1, j + 1):
            if j % d == 0 and k % d == 0:
                sub = (j // d, k // d)
                if sub in idx:
                    A[ri][idx[sub]] += F((j // d) ** 3)
        c[ri] = y.get((j, k), F(0))
    return keys, A, c


def solve_exact(A, c):
    """Exact Fraction Gauss-Jordan elimination solving A n = c (no pivot perturbation, no loss of precision).

    Returns the list n (Fraction). Raises ValueError if A is singular.
    """
    m = len(c)
    # Augmented matrix: A | c
    aug = [list(A[i]) + [c[i]] for i in range(m)]
    col = 0
    for row in range(m):
        # Pivot selection (this system is lower triangular; the diagonal entry (j,k) corresponds to j^3 != 0)
        piv = None
        for r in range(row, m):
            if aug[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ValueError("singular anchored matrix at column %d" % col)
        aug[row], aug[piv] = aug[piv], aug[row]
        pv = aug[row][col]
        aug[row] = [v / pv for v in aug[row]]
        for r in range(m):
            if r != row and aug[r][col] != 0:
                factor = aug[r][col]
                aug[r] = [aug[r][t] - factor * aug[row][t] for t in range(m + 1)]
        col += 1
    return [aug[i][m] for i in range(m)]


def solve_and_certify(N=18, dmax=15):
    """End-to-end: pure GKZ Fraction y111 -> exact solve -> integrality certificate.

    Returns (n_dict, report_dict). Keys of n_dict are (j,k), values are Fraction.
    """
    y = E.yukawa111(N)
    keys, A, c = build_exact_system(y, dmax)
    nvec = solve_exact(A, c)
    n = {key: nvec[i] for i, key in enumerate(keys)}

    report = {
        "method": "exact coefficient-domain anchored solve (pure Fraction)",
        "N": N, "dmax": dmax,
        "num_unknowns": len(n),
        "y111_coeffs": len(y),
        "y111_noninteger_coeffs": sum(1 for v in y.values() if v.denominator != 1),
        "n_noninteger": sum(1 for v in n.values() if v.denominator != 1),
        "constructive_integrality": all(v.denominator == 1 for v in n.values()),
        "float_parameters": 0,
    }
    return n, report


def mobius_matches(n_exact, dmax):
    """Cross-check: exact linear solution == Möbius inversion of x18_exact (termwise Fraction equality)."""
    y = E.yukawa111(dmax + 3)
    n_mob = E.instantons_from_y111(y, dmax)
    bad = [key for key in n_exact if n_exact[key] != n_mob.get(key)]
    return len(bad) == 0, bad


if __name__ == "__main__":
    import json
    import os
    import time

    t0 = time.time()
    n, rep = solve_and_certify(N=18, dmax=15)
    rep["elapsed_sec"] = round(time.time() - t0, 2)

    here = os.path.dirname(os.path.abspath(__file__))
    truth_path = os.path.join(here, "results2", "x18_new_instantons.json")
    if not os.path.exists(truth_path):
        truth_path = os.path.join(here, "results2", "x18_new_instantons.json")
    truth = json.load(open(truth_path))["new_instantons"]
    exact_hits = sum(1 for key, v in n.items()
                     if "%d,%d" % key in truth and v == F(truth["%d,%d" % key]))
    rep["truth_items"] = exact_hits
    rep["truth_exact_equality"] = exact_hits == len(truth)

    ok_mob, bad = mobius_matches(n, 15)
    rep["mobius_exact_equality"] = ok_mob
    rep["mobius_mismatch"] = len(bad)

    print("=" * 70)
    print("系数域求解器 · 纯 Fraction 构造性整数证明")
    print("=" * 70)
    for k, v in rep.items():
        print("  %-28s %s" % (k, v))
    print("\n  n_(13,2) =", n[(13, 2)])
    print("  n_(14,1) =", n[(14, 1)])
    print("\n  RESULT:", "PASS" if (rep["constructive_integrality"]
          and rep["truth_exact_equality"] and ok_mob) else "FAIL")
