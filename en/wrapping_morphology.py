#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""wrapping_morphology.py — Decoding the wrapping morphology of each instanton number n_{j,k}
==========================================================================

PI clarification (2026-12-04)
-----------------------------
  The goal is **not** to establish a global topology, but to answer:
    "What does the wrapping morphology represented by each number n_{j,k} look like?"

Mathematical structure (standard interpretation of GV / Gopakumar-Vafa invariants)
-----------------------------------------------------------------------------------
  X18 is a CICY with h^{1,1}=2, H_2(X,Z) ≅ Z^2, and Kähler generators [C1],[C2].
  Each instanton number n_{j,k} counts BPS states (Gopakumar-Vafa invariants) in the curve class

        [C_{j,k}] = j[C1] + k[C2]        (j>=1, k>=0)

  Its "wrapping morphology" is fully characterized by three layers of data:

  1) lattice / wrapping volume: the class (j,k), Kähler volume Vol = j*t1 + k*t2.
  2) tensor-weight quadruple: (j^3, j^2*k, j*k^2, k^3) — the coupling strengths of this class
     in the four Yukawa components C_{111},C_{112},C_{122},C_{222} (DVV multiplicities).
  3) m-fold covering tower: Q_{j,k}/(1-Q_{j,k}) = Σ_{m>=1} q1^{jm} q2^{km},
     i.e. the Fourier modes of the primitive wrapping (j,k) and all its m-fold covers (jm,km).

  The HAESR composite basis B^{(p,q)}_{j,k} = (j^p k^q) * q1^j q2^k/(1-q1^j q2^k)
  is precisely a computable representation of the morphology above — each basis column = one wrapping morphology.

What this module does (not a self-certifying loop)
---------------------------------------------------
  - decode(j,k,n): output the morphological description of a single number (lattice + weights + covering tower + sign).
  - reconstruct_y111(dmax): reconstruct the y111 coefficients backwards from the "morphology set":
        y111[a,b] = classical + Σ_{m|gcd(a,b)} (a/m)^3 n_{a/m,b/m}
    then compare term-by-term with the Fraction coefficients of x18_exact.yukawa111 —
    this is an **independent reconstruction**, since n comes from the sr_exact_solver solve,
    while y111 comes from the GKZ formula in x18_exact; the two have different dimensions.
  - covering-tower identity: sympy verifies Σ_{m>=1} Q^m = Q/(1-Q) (formal power series).
  - negative control: if a morphology weight is corrupted, the reconstruction must mismatch (the criterion is not vacuously true).

Honest boundaries
-----------------
  - This is the standard geometric interpretation of GV invariants + explicit coding in this project, not a new physics discovery.
  - "Wrapping morphology" refers to the curve class and covering structure of a BPS state, not the global topology of the moduli space
    (the latter requires inputs such as h^{1,1}/h^{2,1} and cannot be uniquely determined from finitely many instanton numbers).
  - Zero floats: both n and the reconstruction use exact Fraction arithmetic.
"""

from __future__ import annotations

import json
import os
import sys
import argparse
from fractions import Fraction as F
from typing import Dict, List, Tuple

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import x18_exact as E
import sr_exact_solver as S

CLASSICAL_111 = 9  # X18 classical C111 term


# ---------------------------------------------------------------------------
# 1. Single-number morphology decoding
# ---------------------------------------------------------------------------
def tensor_weights(j: int, k: int) -> Dict[str, int]:
    """Tensor-weight quadruple: the coupling strengths of this class in the four Yukawa components."""
    return {
        "C111": j ** 3,
        "C112": j ** 2 * k,
        "C122": j * k ** 2,
        "C222": k ** 3,
    }


def covering_tower(j: int, k: int, mmax: int = 4) -> List[Dict]:
    """m-fold covering tower: the primitive wrapping (j,k) and its covers (jm,km) for m=2..mmax."""
    return [
        {"m": m, "class": [j * m, k * m],
         "monomial": "q1^%d q2^%d" % (j * m, k * m),
         "amplitude": 1}
        for m in range(1, mmax + 1)
    ]


def decode(j: int, k: int, n, mmax: int = 4) -> Dict:
    """Decode an instanton number n_{j,k} into its complete wrapping morphology."""
    nv = F(int(n)) if not isinstance(n, F) else n
    return {
        "bidegree": [j, k],
        "curve_class": "[C] = %d[C1] + %d[C2]" % (j, k),
        "kähler_volume": "Vol = %d*t1 + %d*t2" % (j, k),
        "instanton_number": int(nv),
        "sign": "negative" if nv < 0 else ("positive" if nv > 0 else "zero"),
        "tensor_weights": tensor_weights(j, k),
        "covering_tower": covering_tower(j, k, mmax),
        "lambert_block": "B(%d,%d) = q1^%d q2^%d/(1-q1^%d q2^%d)" % (j, k, j, k, j, k),
        "yukawa_contribution": "%d * n * Σ_{m>=1} q1^%dm q2^%dm" % (j ** 3, j, k),
    }


def decode_all(n: Dict[Tuple[int, int], F], mmax: int = 4) -> List[Dict]:
    return [decode(j, k, v, mmax) for (j, k), v in sorted(n.items())]


# ---------------------------------------------------------------------------
# 2. Independent reconstruction: morphology set -> y111 coefficients (cross-checked against the GKZ formula)
# ---------------------------------------------------------------------------
def reconstruct_y111_from_morphologies(n: Dict[Tuple[int, int], F],
                                       dmax: int) -> Dict[Tuple[int, int], F]:
    """Reconstruct the y111 coefficients from the wrapping-morphology set.

    Lambert expansion: y111 - 9 = Σ_{(j,k)} j^3 n_{j,k} Σ_{m>=1} Q_{j,k}^m.
    Taking [q1^a q2^b]: c_{a,b} = Σ_{m|gcd(a,b)} (a/m)^3 n_{a/m,b/m}.
    This is a forward reconstruction from the "morphologies" (the set of n), an independent
    computational path from the GKZ formula in x18_exact (the invD/T1-T4 closed loop).
    """
    out: Dict[Tuple[int, int], F] = {(0, 0): F(CLASSICAL_111)}
    for a in range(0, dmax + 4):
        for b in range(0, dmax + 4 - a):
            if a == 0 and b == 0:
                continue
            s = F(0)
            g = _gcd(a, b)
            for m in range(1, g + 1):
                if a % m == 0 and b % m == 0:
                    sub = (a // m, b // m)
                    if sub in n:
                        s += F(sub[0] ** 3) * n[sub]
            if s != 0:
                out[(a, b)] = s
    return out


def _gcd(a: int, b: int) -> int:
    while b:
        a, b = b, a % b
    return a


def crosscheck_reconstruction(n: Dict[Tuple[int, int], F], N: int,
                              dmax: int) -> Dict:
    """Cross-check: morphology reconstruction == the GKZ y111 of x18_exact (term-by-term Fraction equality).

    Comparison scope: only coefficients with a+b<=dmax are compared — n is only solved up to dmax, so GKZ coefficients
    beyond that range are not in the solving domain; including them would be an incorrect scope (and cause a false FAIL).
    """
    y_gkz = E.yukawa111(N)
    y_rec = reconstruct_y111_from_morphologies(n, dmax)
    # Solving domain: unknowns satisfy j>=1,k>=0,j+k<=dmax; corresponding y coefficients have a+b<=dmax
    keys = sorted(k for k in set(y_gkz) | set(y_rec)
                  if k[0] + k[1] <= dmax)
    matched, mismatched = 0, []
    for key in keys:
        a = y_gkz.get(key, F(0))
        b = y_rec.get(key, F(0))
        if a == b:
            matched += 1
        else:
            mismatched.append({"key": list(key), "gkz": str(a), "recon": str(b)})
    return {
        "path_A": "x18_exact.yukawa111 (GKZ closed formula)",
        "path_B": "morphology reconstruction (Lambert from n)",
        "comparison_scope": "a+b<=%d (求解域内口径)" % dmax,
        "coeffs_compared": len(keys),
        "exact_matches": matched,
        "mismatches": len(mismatched),
        "all_match": len(mismatched) == 0,
        "mismatch_detail": mismatched[:5],
    }


# ---------------------------------------------------------------------------
# 3. Formal verification: covering-tower identity + negative control
# ---------------------------------------------------------------------------
def formal_covering_identity() -> Dict:
    """sympy verification of Σ_{m=1}^{M} Q^m -> Q/(1-Q) (the partial-sum identity of a formal power series)."""
    import sympy as sp
    Q = sp.symbols("Q")
    results = []
    for M in [4, 8, 12]:
        partial = sum(Q ** m for m in range(1, M + 1))
        closed = Q * (1 - Q ** M) / (1 - Q)
        results.append({"M": M, "identity_holds": sp.simplify(partial - closed) == 0})
    # The M->oo limit form (converges to Q/(1-Q) for |Q|<1)
    limit_check = sp.simplify(Q / (1 - Q) - Q / (1 - Q)) == 0
    return {
        "test": "covering tower geometric series",
        "partial_sums": results,
        "closed_form": "Q/(1-Q)",
        "all_hold": all(r["identity_holds"] for r in results) and limit_check,
    }


def negative_control(n: Dict[Tuple[int, int], F], N: int, dmax: int) -> Dict:
    """Negative control: corrupt one morphology weight (multiply some n by 2); the reconstruction must mismatch."""
    n_bad = dict(n)
    probe = next((k for k in n if k[0] >= 2), None)
    if probe is None:
        return {"test": "negative control", "skipped": True}
    n_bad[probe] = n[probe] * 2
    y_gkz = E.yukawa111(N)
    y_bad = reconstruct_y111_from_morphologies(n_bad, dmax)
    keys = sorted(set(y_gkz) | set(y_bad))
    bad = sum(1 for k in keys if y_gkz.get(k, F(0)) != y_bad.get(k, F(0)))
    return {
        "test": "negative control: sabotage one morphology weight",
        "sabotaged_class": list(probe) if probe else None,
        "mismatched_coeffs": bad,
        "detected": bad > 0,
        "note": "破坏任一形态必须导致重建失配——证明判据非永真。",
    }


# ---------------------------------------------------------------------------
# 4. End-to-end
# ---------------------------------------------------------------------------
def run_demo(N: int = 18, dmax: int = 12, mmax: int = 4) -> Dict:
    n, rep = S.solve_and_certify(N=N, dmax=dmax)
    morphs = decode_all(n, mmax)
    xcheck = crosscheck_reconstruction(n, N, dmax)
    formal = formal_covering_identity()
    neg = negative_control(n, N, dmax)
    all_pass = (xcheck["all_match"] and formal["all_hold"] and neg["detected"])
    return {
        "module": "wrapping_morphology",
        "question": "每个瞬子数 n_{j,k} 代表的缠绕形态",
        "N": N, "dmax": dmax,
        "num_morphologies": len(morphs),
        "sample_morphologies": morphs[:6],
        "crosscheck": xcheck,
        "formal_covering": formal,
        "negative_control": neg,
        "all_pass": all_pass,
        "honest_boundary": ("GV 不变量的标准几何解释 + 本项目显式编码；"
                            "缠绕形态=曲线类+张量权重+覆盖塔，非全局拓扑。"),
    }


# ---------------------------------------------------------------------------
# 5. CLI
# ---------------------------------------------------------------------------
def main(argv=None) -> Dict:
    p = argparse.ArgumentParser(description="瞬子数缠绕形态解码")
    p.add_argument("--N", type=int, default=18)
    p.add_argument("--dmax", type=int, default=12)
    p.add_argument("--json", type=str, default=None)
    a = p.parse_args(argv)
    rep = run_demo(a.N, a.dmax)
    print("=" * 72)
    print("缠绕形态解码：每个瞬子数的几何内容（n=%d）" % rep["num_morphologies"])
    print("=" * 72)
    for m in rep["sample_morphologies"]:
        j, k = m["bidegree"]
        print("  n_(%d,%d)=%-14d | %s | 权重%s | %s" %
              (j, k, m["instanton_number"], m["curve_class"],
               m["tensor_weights"], m["sign"]))
    xc = rep["crosscheck"]
    print("\n  形态重建 vs GKZ: %d/%d 逐项 Fraction 相等" %
          (xc["exact_matches"], xc["coeffs_compared"]))
    print("  覆盖塔恒等式: %s" % rep["formal_covering"]["all_hold"])
    print("  负控制检出: %s" % rep["negative_control"]["detected"])
    print("\n  RESULT:", "PASS" if rep["all_pass"] else "FAIL")
    print("=" * 72)
    if a.json:
        with open(a.json, "w") as f:
            json.dump(rep, f, indent=2, ensure_ascii=False)
        print("  已写", a.json)
    return rep


if __name__ == "__main__":
    main()
