#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Coefficient-domain anchored solver: let SR output instanton numbers end-to-end from pure GKZ data.

The essential difference from equation_basis.py:

  equation_basis.py (sampling-domain SR):
    target = sampled values of y111 / e^{-K} constructed from known instanton numbers nd
    -> lstsq fit -> fit nd back (self-consistent replay, verifying identifiability)
    Limitation: target depends on nd, so unknowns cannot be computed; the sampling domain has truncation error and collinearity.

  sr_coefficient_solver.py (coefficient-domain SR, this file):
    target = q-series coefficients c_{a,b} of yukawa111(N), pure GKZ data with no instanton numbers
    -> write the Lambert geometric-series structure locked by Yukawa holomorphy + DVV as a linear system A n = c
    -> solve for n_{j,k} at high precision (the true "output"; directly computes the literature-blank region)

Mathematical structure (construction of A is locked by physical equations, no data-estimated parameters):
  y111 - 9 = sum_{j,k} j^3 n_{j,k} Q_{jk}/(1-Q_{jk}),  Q_{jk}=q1^j q2^k
  => c_{a,b} = [q1^a q2^b](y111-9) = sum_{m|gcd(a,b)} (a/m)^3 n_{a/m,b/m}
  This is a lower-triangular linear system in n; solving it is equivalent to Möbius inversion, but presented in the form of
  "linear identification under an anchored basis", and amenable to standard linear-algebra tools and stability diagnostics.

Key engineering point:
  Must construct and solve with mpmath high precision (>= 80 dps). High-order n reaches 1e29,
  double has only 15-16 significant digits, converting to float loses low digits (measured at dmax=15:
  12 deviating terms, max 1e13). At 80 dps, 92/92 exactly match the true table.

Honest boundary:
  1. This is mathematically equivalent to Möbius inversion, not a new physical formula; the contribution is to restate "inversion" as
     "linear identification under an anchored composite basis", and to give a portable solving framework.
  2. y111 itself comes from GKZ data, so this is still an inversion machine rather than a discovery machine (geometry/method are known).
  3. Floating-point/low-precision solving fails at high order; the integrality evidence depends on the high-precision setting.
"""
import sys
import time
import json
import mpmath as mp

# Key: dps must be set before importing x18_formal.
# x18_formal sets the global dps to 50 at module load; if imported first and only then set to 80,
# its internal power-series toolchain still works at the precision set at load time, and high-order N>=18 loses low digits.
mp.mp.dps = 80
import x18_formal as X


def yukawa_coefficients(N, dps=80):
    """Generate the q-series coefficients of y111 from pure GKZ data (no instanton-number input)."""
    old = mp.mp.dps
    mp.mp.dps = dps
    try:
        return X.yukawa111(N)
    finally:
        mp.mp.dps = old


def build_anchored_system(y, dmax):
    """Write the Lambert geometric-series structure locked by Yukawa holomorphy as A n = c.

    Returns (keys, A, c): keys is a list of (j,k), A is an mp.matrix, c is an mp.matrix column vector.
    The entries of A are locked by the geometric relation a^3 / (a/m)^3, with no data-estimated parameters.
    """
    keys = [(j, k) for j in range(1, dmax + 1) for k in range(0, dmax + 1)
            if j + k <= dmax]
    idx = {key: i for i, key in enumerate(keys)}
    A = mp.matrix(len(keys))
    c = mp.matrix(len(keys), 1)
    for j in range(1, dmax + 1):
        for k in range(0, dmax + 1):
            if j + k > dmax:
                continue
            ri = idx[(j, k)]
            for m in range(1, j + 1):
                if j % m == 0 and k % m == 0:
                    sub = (j // m, k // m)
                    if sub in idx:
                        A[ri, idx[sub]] += mp.mpf((j // m) ** 3)
            c[ri] = mp.re(y.get((j, k), mp.mpf(0)))
    return keys, A, c


def solve_instantons(y, dmax):
    """Linear identification under an anchored composite basis: solve for instanton numbers n from the GKZ coefficients c."""
    keys, A, c = build_anchored_system(y, dmax)
    n = mp.lu_solve(A, c)
    out = {}
    for key, v in zip(keys, n):
        out[key] = mp.re(v)
    return out


def diagnose(dmax=15, N=18, dps=80, truth_json=None):
    mp.mp.dps = dps
    t0 = time.time()
    y = yukawa_coefficients(N, dps)
    t_y = time.time() - t0
    n = solve_instantons(y, dmax)

    max_dev = max(abs(v - mp.nint(v)) for v in n.values())
    report = {
        "method": "coefficient-domain anchored linear solve (Yukawa holomorphy + DVV)",
        "dmax": dmax, "N": N, "dps": dps,
        "y111_gen_sec": round(t_y, 2),
        "num_unknowns": len(n),
        "max_integer_deviation": mp.nstr(max_dev, 6),
        "all_integer": bool(max_dev < mp.mpf("1e-20")),
    }
    if truth_json:
        truth = json.load(open(truth_json))["new_instantons"]
        devs = []
        for key, v in n.items():
            kk = "%d,%d" % key
            if kk in truth:
                devs.append(abs(v - truth[kk]) / max(1, abs(truth[kk])))
        if devs:
            report["truth_items"] = len(devs)
            report["max_rel_err_vs_truth"] = mp.nstr(max(devs), 6)
    return report, n


if __name__ == "__main__":
    import os
    # Use the full 92-term table (en/results2 is the authoritative version; zh's table is the old 38-term one)
    here = os.path.dirname(os.path.abspath(__file__))
    truth = os.path.join(here, "results2", "x18_new_instantons.json")
    if not os.path.exists(truth):
        truth = os.path.join(here, "results2", "x18_new_instantons.json")
    rep, n = diagnose(dmax=15, N=18, dps=80, truth_json=truth)
    print("=" * 70)
    print("系数域锚定求解：SR 从纯 GKZ y111 端到端输出瞬子数")
    print("=" * 70)
    for k, v in rep.items():
        print("  %-26s %s" % (k, v))
    print("\n抽样高阶新数：")
    for key in [(11, 4), (13, 2), (14, 1), (7, 8)]:
        if key in n:
            print("  n%-8s = %s" % (str(key), mp.nstr(mp.re(n[key]), 30)))
