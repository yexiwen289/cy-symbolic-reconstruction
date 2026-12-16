#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""formal_discovery.py — Blind formal discovery: invert the governing equation from period observations (inverse problem)

This is the first time in this project that "constrained symbolic regression" is used to discover the
**functional form itself**, rather than solving for coefficients on a known form.
Differences from existing modules (honest boundaries at the end):

  sr_coefficient_solver.py : form known (Lambert geometric + Moebius), solves integer coefficients -> inverter
  equation_basis.py        : basis locked by physical equations, target built from known instantons -> replay/identification
  relation_search.py       : constant-coefficient recurrence / D-finite fitted to instantons -> negative report (wrong form)
  formal_discovery.py(this): given only period coefficients c_n as observations, charge/equation/instantons all hidden,
                             let the machine grow the rational-form R(n)=c_{n+1}/c_n from data,
                             validate predictive power on holdout, then recover charge from the equation and recompute instantons.

Three stages (strictly non-circular):
  A Discovery: Oracle(charge) exposes only c_n; the discoverer signature has no charge parameter.
               Degree search over R(n)=P(n)/Q(n), take the first 1-D nullspace -> unique rational function.
  B Validation: discovered on a training prefix, holds term-by-term exactly on a holdout suffix (predictive, not interpolation);
                random/shuffled sequences produce no 1-D solution (specificity, no fabrication).
  C Closure: read hypersurface degree d from exact roots of R -> recover charge (d,-1×d);
             feed back through gkz_native first principles to recompute instantons, cross-check with literature.

The discoverer never touches charge or instantons in stages A,B; charge is used only in stage C as the "recovered answer" to check.

Engineering: full Fraction exact arithmetic, zero floating point. Reason: c_n spans 20 orders of magnitude,
float SVD rank judgement distorts (a pure-float run gave a spurious 3-D solution); only the exact nullspace is clean.

Honest boundaries:
  1. What is discovered is the hypergeometric ratio (equivalent to a representation of the PF operator), not a brand-new physical law;
     the contribution is the inverse capability "data->equation->geometry", which the forward pipeline structurally cannot do.
  2. Only one-parameter complete hypersurface families (all weights 1) are covered; two-parameter axis slices are not
     single-variable closed chains (nullspace dim>1 measured), explicitly not covered in this version.
  3. root->degree inversion for complete hypersurfaces is d=1/min(positive root); weighted families have factor cancellation
     ambiguity, so this version only inverts complete hypersurfaces and does not claim general weight inversion.

Outputs results2/FORMAL_DISCOVERY.json and FORMAL_DISCOVERY.md.
"""
from __future__ import annotations

import json
import os
import random
from fractions import Fraction as F

import sympy as sp

import gkz_native as G

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results2")
N = sp.symbols("n")


# =========================== exact linear algebra ===========================
def nullspace_fraction(rows, ncols):
    """Fraction Gaussian elimination for the nullspace; return (free_cols, rref, pivots)."""
    A = [list(map(F, r)) for r in rows]
    m = len(A)
    pivots = []
    row = 0
    for col in range(ncols):
        p = next((r for r in range(row, m) if A[r][col] != 0), None)
        if p is None:
            continue
        A[row], A[p] = A[p], A[row]
        pv = A[row][col]
        A[row] = [x / pv for x in A[row]]
        for r in range(m):
            if r != row and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][c] - f * A[row][c] for c in range(len(A[r]))]
        pivots.append(col)
        row += 1
        if row == m:
            break
    free = [c for c in range(ncols) if c not in pivots]
    return free, A, pivots


def vector_from_nullspace(free, rref, pivots, ncols):
    """Take the nullspace vector with all free variables 0 and the single free column 1."""
    f = free[0]
    prow = {pivots[k]: k for k in range(len(pivots))}
    sol = [F(0)] * ncols
    sol[f] = F(1)
    for col in range(ncols):
        if col in prow:
            sol[col] = -rref[prow[col]][f]
    return sol


# =========================== stage A: blind discovery ===========================
def observe_periods(charge, nmax):
    """Oracle: returns only period-coefficient observations {n: Fraction}. Charge does not enter the discoverer signature."""
    return dict(G.principal(charge, nmax))


def ratio_system(obs, dp, dq, train_n):
    """Build the homogeneous linear system for R(n)=P/Q: c_{n+1} Q(n) - c_n P(n) = 0."""
    ncols = (dp + 1) + (dq + 1)
    rows = []
    for k in range(train_n):
        cn = obs.get(k, F(0))
        cp = obs.get(k + 1, F(0))
        row = [F(0)] * ncols
        for i in range(dp + 1):
            row[i] = -cn * (F(k) ** i)
        for j in range(dq + 1):
            row[dp + 1 + j] = cp * (F(k) ** j)
        rows.append(row)
    return rows, ncols


def discover_ratio(obs, max_deg=8, holdout=6):
    """Degree search: take the first (dp,dq) giving a 1-D nullspace, return (R, meta).
    The discoverer receives only obs; no charge/equation/instanton entry point."""
    nmax = max(obs) if obs else 0
    trace = []
    for total in range(2, 2 * max_deg + 1):
        for dp in range(1, min(total, max_deg) + 1):
            dq = total - dp
            if dq < 1 or dq > max_deg:
                continue
            train_n = dp + dq + 4
            if train_n + holdout > nmax:
                continue
            rows, ncols = ratio_system(obs, dp, dq, train_n)
            free, rref, piv = nullspace_fraction(rows, ncols)
            trace.append(dict(dp=dp, dq=dq, train_n=train_n, dim=len(free)))
            if len(free) == 1:
                sol = vector_from_nullspace(free, rref, piv, ncols)
                P = sum(sp.Rational(x.numerator, x.denominator) * N ** i
                        for i, x in enumerate(sol[:dp + 1]))
                Q = sum(sp.Rational(x.numerator, x.denominator) * N ** i
                        for i, x in enumerate(sol[dp + 1:]))
                R = sp.cancel(P / Q)
                return R, dict(dp=dp, dq=dq, train_n=train_n,
                               found_at=len(trace), search_trace=trace)
    return None, dict(found=False, search_trace=trace)


def poly_eval_fraction(poly, k):
    """Exact evaluation of a sympy polynomial at integer k -> Fraction."""
    p = sp.Poly(sp.cancel(poly), N)
    coeffs = list(reversed(p.all_coeffs()))
    out = F(0)
    for i, cf in enumerate(coeffs):
        out += F(int(cf.sp1 if hasattr(cf, "sp1") else cf.p),
                 int(cf.sp2 if hasattr(cf, "sp2") else cf.q)) * (F(k) ** i)
    return out


def holdout_check(obs, R, train_n, last_n):
    """Whether the discovered relation holds term-by-term exactly outside the training interval -> predictive power."""
    P, Q = sp.fraction(sp.cancel(R))
    bad = []
    for k in range(train_n, last_n + 1):
        cn = obs.get(k, F(0))
        cp = obs.get(k + 1, F(0))
        if cp * poly_eval_fraction(Q, k) != cn * poly_eval_fraction(P, k):
            bad.append(k)
    return dict(checked=last_n - train_n + 1, mismatches=len(bad), bad=bad[:5])


def negative_control(nmax=18, trials=4, dp=4, dq=4):
    """Random / shuffled sequences should not produce a 1-D nullspace -> the discoverer does not fabricate."""
    out = []
    for t in range(trials):
        random.seed(100 + t)
        obs = {0: F(1)}
        for k in range(1, nmax + 1):
            obs[k] = F(random.randint(1, 10 ** 8))
        rows, ncols = ratio_system(obs, dp, dq, dp + dq + 8)
        free, _, _ = nullspace_fraction(rows, ncols)
        out.append(dict(trial=t, kind="random", dim=len(free), clean=(len(free) == 1)))
    # shuffle true sequence: destroy hypergeometric structure
    true_obs = observe_periods((5, -1, -1, -1, -1, -1), nmax)
    vals = [true_obs[k] for k in range(nmax + 1)]
    random.seed(7)
    random.shuffle(vals)
    shuf = {k: vals[k] for k in range(nmax + 1)}
    rows, ncols = ratio_system(shuf, dp, dq, dp + dq + 8)
    free, _, _ = nullspace_fraction(rows, ncols)
    out.append(dict(trial="shuffle", kind="shuffled", dim=len(free), clean=(len(free) == 1)))
    return out


# =========================== stage C: equation -> geometry -> instantons ===========================
def recover_degree(R):
    """Read degree d from the discovered rational function. A complete hypersurface R has denominator roots -r/d,
    smallest positive root = 1/d, hence d = 1/min(positive root). Return (d, evidence)."""
    P, Q = sp.fraction(sp.cancel(R))
    qroots = sp.roots(sp.Poly(sp.cancel(Q), N))
    proots = sp.roots(sp.Poly(sp.cancel(P), N))
    pos = sorted(sp.Rational(-r) for r in list(qroots) + list(proots)
                 if sp.Rational(-r) > 0)
    if not pos:
        return None, dict(note="no positive root, cannot invert", proots=str(proots), qroots=str(qroots))
    d = int(1 / pos[0])
    return d, dict(min_positive_root=str(pos[0]), degree=d,
                   num_roots={str(k): v for k, v in proots.items()},
                   den_roots={str(k): v for k, v in qroots.items()})


def first_principles_ratio(charge, dp, dq, nmax=30):
    """Independently construct R(n) from first principles using the recovered charge, to cross-check the discovered equation.
    Degrees (dp,dq) come from the discovery stage, avoiding hardcoding that under-dimensions higher-degree families."""
    obs = observe_periods(charge, nmax)
    train_n = dp + dq + 4
    rows, ncols = ratio_system(obs, dp, dq, train_n)
    free, rref, piv = nullspace_fraction(rows, ncols)
    if len(free) != 1:
        return None
    sol = vector_from_nullspace(free, rref, piv, ncols)
    P = sum(sp.Rational(x.numerator, x.denominator) * N ** i
            for i, x in enumerate(sol[:dp + 1]))
    Q = sum(sp.Rational(x.numerator, x.denominator) * N ** i
            for i, x in enumerate(sol[dp + 1:]))
    return sp.cancel(P / Q)


def weighted_period_coeffs(d, weights, nmax):
    """Weighted hypersurface P[w_1..w_k](d) principal-period coefficient c_n=(d n)!/prod((w_i n)!, sum w=d."""
    from math import factorial
    out = {}
    for k in range(nmax + 1):
        num = factorial(d * k)
        den = 1
        for w in weights:
            den *= factorial(w * k)
        out[k] = F(num, den)
    return out


def ratio_from_weighted(d, weights, dp, dq, train_n):
    """Construct R(n) from first principles given (d, weights), for constraint matching."""
    obs = weighted_period_coeffs(d, weights, train_n + dp + dq + 4)
    rows, ncols = ratio_system(obs, dp, dq, train_n)
    free, rref, piv = nullspace_fraction(rows, ncols)
    if len(free) != 1:
        return None
    sol = vector_from_nullspace(free, rref, piv, ncols)
    P = sum(sp.Rational(x.numerator, x.denominator) * N ** i
            for i, x in enumerate(sol[:dp + 1]))
    Q = sum(sp.Rational(x.numerator, x.denominator) * N ** i
            for i, x in enumerate(sol[dp + 1:]))
    return sp.cancel(P / Q)


def recover_weighted_charge(R, d, dp, dq, train_n, max_parts=5):
    """Invert weighted charge from the discovered R: enumerate weight multisets (non-decreasing) with sum w=d,
    rebuild R from first principles and match exactly. The search space contains only integer partitions,
    the answer is uniquely locked by R; the discoverer does not know the weights before search -> identification, not replay."""
    def partitions(total, lo):
        """Non-decreasing integer partitions: each part >= lo, ensures each multiset is generated once."""
        if total == 0:
            yield ()
            return
        for x in range(lo, total + 1):
            for rest in partitions(total - x, x):
                yield (x,) + rest

    matches = []
    for w in partitions(d, 1):
        if len(w) > max_parts:
            continue
        R2 = ratio_from_weighted(d, w, dp, dq, train_n)
        if R2 is not None and sp.simplify(sp.cancel(R - R2)) == 0:
            matches.append(w)
    return matches


QUINTIC_TRUTH = {1: 2875, 2: 609250, 3: 317206375,
                 4: 242467530000, 5: 229305888887625, 6: 248249742118022000}


def run_family(name, charge, dmax=6, is_weighted=False, true_weights=None):
    """Single-family closure: discovery -> holdout validation -> invert weighted charge from R (constraint search) -> roundtrip check.
    charge is used only to generate observations; inversion uses only R, the answer is uniquely locked by integer-partition search."""
    obs = observe_periods(charge, 40) if not is_weighted else \
        weighted_period_coeffs(charge[0], true_weights, 40)
    R, meta = discover_ratio(obs, max_deg=8, holdout=6)
    if R is None:
        return dict(name=name, discovered=False, meta=meta)
    hold = holdout_check(obs, R, meta["train_n"], 38)
    d, dev = recover_degree(R)
    weight_matches = []
    charge_rec = None
    ratio_match = None
    inst = None
    truth_match = None
    if d is not None:
        train_n = meta["dp"] + meta["dq"] + 4
        weight_matches = recover_weighted_charge(
            R, d, meta["dp"], meta["dq"], train_n, max_parts=d)
        weight_matches = [list(w) for w in weight_matches]
        if weight_matches:
            weights = tuple(weight_matches[0])
            charge_rec = [d] + [-w for w in weights]
            R2 = ratio_from_weighted(d, weights, meta["dp"], meta["dq"], train_n)
            ratio_match = (R2 is not None and sp.simplify(R - R2) == 0)
            if d == 5 and weights == (1, 1, 1, 1, 1):
                inst_vec = G.instantons((5, -1, -1, -1, -1, -1), dmax)
                inst = {k: str(v) for k, v in inst_vec.items()}
                truth_match = all(inst_vec.get(k) == F(v)
                                  for k, v in QUINTIC_TRUTH.items())
    return dict(
        name=name, discovered=True,
        recovered_ratio=str(R), degree=d, degree_evidence=dev,
        recovered_weights=weight_matches,
        weight_uniqueness=len(weight_matches),
        recovered_charge=charge_rec,
        ratio_roundtrip_match=ratio_match,
        holdout=hold,
        instantons=inst, authority_match=truth_match,
        discovery=meta,
    )


def main():
    # complete hypersurfaces (all weights 1) + weighted hypersurface blind tests. Weighted-family weights are fully hidden from the discoverer,
    # uniquely inverted from R by integer-partition constraint search -> proving "data -> geometry" is genuine identification, not replay.
    families = [
        dict(name="quintic", charge=(5, -1, -1, -1, -1, -1), weighted=False),
        dict(name="quartic", charge=(4, -1, -1, -1, -1), weighted=False),
        dict(name="sextic", charge=(6, -1, -1, -1, -1, -1, -1), weighted=False),
        dict(name="octic", charge=(8, -1, -1, -1, -1, -1, -1, -1, -1), weighted=False),
        dict(name="weighted_8_1124", charge=(8,), weighted=True, weights=(1, 1, 2, 4)),
        dict(name="weighted_10_11224", charge=(10,), weighted=True, weights=(1, 1, 2, 2, 4)),
    ]
    results = []
    for f in families:
        if f["weighted"]:
            results.append(run_family(f["name"], f["charge"],
                                      is_weighted=True, true_weights=f["weights"]))
        else:
            results.append(run_family(f["name"], f["charge"]))
    neg = negative_control()
    report = dict(
        method="blind formal discovery (fraction nullspace -> rational ratio -> weighted charge)",
        discoverer_inputs="period coefficients only; charge/equation/instantons hidden in stages A-B",
        arithmetic="exact Fraction, zero floating point",
        families=results,
        negative_control=neg,
        all_discovered=all(r["discovered"] for r in results),
        all_holdout_clean=all(r.get("holdout", {}).get("mismatches", 1) == 0 for r in results),
        all_charge_roundtrip=all(r.get("ratio_roundtrip_match") is True for r in results),
        all_weight_unique=all(r.get("weight_uniqueness", 0) == 1 for r in results),
        no_false_discovery=all(not c["clean"] for c in neg),
        positioning="inverse capability (data->law->geometry) that the forward pipeline cannot do; "
                    "not new physics; one-parameter hypersurfaces (complete + weighted) only",
    )
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "FORMAL_DISCOVERY.json"), "w") as f:
        json.dump(report, f, indent=2, ensure_ascii=False)

    print("=" * 72)
    print("Blind formal discovery: data -> equation -> geometry -> instantons")
    print("=" * 72)
    for r in results:
        print(f"\n[{r['name']}] discovered={r['discovered']}")
        if r["discovered"]:
            print("  R(n) =", r["recovered_ratio"])
            print("  degree d =", r["degree"], "| recovered weights =", r.get("recovered_weights"),
                  "| uniqueness =", r.get("weight_uniqueness"))
            print("  recovered charge =", r["recovered_charge"],
                  "| roundtrip equation match =", r["ratio_roundtrip_match"],
                  "| holdout =", r["holdout"]["checked"], "points, mismatches", r["holdout"]["mismatches"])
            if r["authority_match"] is not None:
                print("  instantons match literature authority table =", r["authority_match"])
    print("\nnegative control (random/shuffled sequences should not yield a clean equation):")
    for c in neg:
        print("  ", c["kind"], "dim=", c["dim"], "clean=", c["clean"])
    print("\nOverall verdict:", "ALL PASS" if all(
        [report["all_discovered"], report["all_holdout_clean"],
         report["all_charge_roundtrip"], report["all_weight_unique"],
         report["no_false_discovery"]]) else "CHECK FAILED")
    return report


if __name__ == "__main__":
    main()
