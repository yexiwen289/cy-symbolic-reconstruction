"""
x18_pade.py — Pade extrapolation of X18 instanton-number sequences.
==================================================================
No floating-point high-order expansion: all Pade systems and extrapolated
coefficients are computed in exact Fraction arithmetic. Floats are used only
at the final step to report log10 magnitudes and the normalized leading
coefficient A in |n| = A * 10^79.96 at j+k=25.

Method
------
For a fixed k (or fixed j), take c[0]=0, c[t]=n_{t,k} for t=1..T.
Construct the Pade approximant [L/M] of the generating series sum c[t] x^t:
  Q(x)=1+q_1 x+...+q_M x^M,  deg P<=L,  L+M=Tmax.
The coefficients satisfy, for n>=L+1,
  a_n + q_1 a_{n-1} + ... + q_M a_{n-M} = 0.
Solve q_i exactly from n=L+1..L+M and recurse to the target index.

Usage:
  python x18_pade.py                 # full report + results2/x18_pade_report.json
"""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction as F

import x18_exact as EX

TARGET_DEGREE = 25
DATA_DMAX = 18
TARGET_LOG10 = 79.96          # rigorous cross-term majorant max at j+k=25, at (24,1)


# ---------------------------------------------------------------------------
# Exact linear algebra (small systems)
# ---------------------------------------------------------------------------

def solve_exact(A, b):
    n = len(A)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col]), None)
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col]:
                fac = M[r][col]
                M[r] = [x - fac * y for x, y in zip(M[r], M[col])]
    return [M[i][n] for i in range(n)]


# ---------------------------------------------------------------------------
# Pade construction and extrapolation
# ---------------------------------------------------------------------------

def pade_q(c, L, M):
    """Return q_1..q_M for the [L/M] Pade approximant of series c."""
    if len(c) < L + M + 1:
        raise ValueError("not enough coefficients")
    A = [[c[n - i] for i in range(1, M + 1)] for n in range(L + 1, L + M + 1)]
    b = [-c[n] for n in range(L + 1, L + M + 1)]
    return solve_exact(A, b)


def pade_extrapolate(c, L, M, target):
    """Exact Taylor coefficients of the [L/M] Pade approximant through target."""
    q = pade_q(c, L, M)
    if q is None:
        return None
    seq = list(c[:L + M + 1])
    for n in range(len(seq), target + 1):
        seq.append(-sum(q[i - 1] * seq[n - i] for i in range(1, M + 1)))
    return seq


def log10_abs(v):
    if v == 0:
        return None
    return math.log10(abs(v.numerator)) - math.log10(v.denominator)


# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------

def load_exact_data(dmax=18, N=21):
    y = EX.yukawa111(N)
    n = EX.instantons_from_y111(y, dmax)
    return {f"{j},{k}": v.numerator for (j, k), v in n.items() if v.denominator == 1}


def series_fixed_k(data, k, max_j):
    return [F(0)] + [F(data.get(f"{j},{k}", 0)) for j in range(1, max_j + 1)]


def series_fixed_j(data, j, max_k):
    return [F(0)] + [F(data.get(f"{j},{k}", 0)) for k in range(1, max_k + 1)]


# ---------------------------------------------------------------------------
# Convergence diagnostics
# ---------------------------------------------------------------------------

def backtest(c, M, end_index):
    """Use data through end_index-M-1? Fit [L/M] and predict next M points exactly."""
    out = []
    for T in range(M + 2, end_index + 1):
        L = T - M
        seq = pade_extrapolate(c, L, M, T + M)
        if seq is None:
            return None
        errs = []
        for t in range(T + 1, T + M + 1):
            if t < len(c):
                if c[t] == 0:
                    errs.append(0 if seq[t] == 0 else None)
                else:
                    errs.append(abs(seq[t] - c[t]) / abs(c[t]))
        out.append(nullable_max(errs))
    return out


def nullable_max(xs):
    xs = [x for x in xs if x is not None]
    return max(xs) if xs else None


def backtest_summary(c, M, end_index):
    """Fit [T-M/M] on c[0..T] for T from M+2..end_index, predict c[T+1]."""
    rows = []
    for T in range(M + 2, end_index + 1):
        L = T - M
        seq = pade_extrapolate(c, L, M, T + 1)
        if seq is None or seq[T + 1] is None:
            continue
        true = c[T + 1]
        rel = None if true == 0 else abs(seq[T + 1] - true) / abs(true)
        rows.append(dict(T=T, L=L, M=M, rel=float(rel) if rel is not None else None))
    return rows


# ---------------------------------------------------------------------------
# Main analysis
# ---------------------------------------------------------------------------

def analyse_series(name, c, target_index):
    """Return Pade extrapolation table for a single fixed-k/j series."""
    maxT = len(c) - 1
    out = []
    for M in range(1, min(7, maxT // 2) + 1):
        for T in range(M + 2, maxT + 1):
            L = T - M
            seq = pade_extrapolate(c, L, M, target_index)
            if seq is None:
                continue
            v = seq[target_index]
            if v == 0:
                continue
            lg = log10_abs(v)
            sign = 1 if v > 0 else -1
            bt = backtest_summary(c, M, maxT - 1)
            rels = [r['rel'] for r in bt if r['rel'] is not None]
            out.append(dict(series=name, L=L, M=M, T=T,
                            log10=round(lg, 4), sign=sign,
                            backtest_max_rel=max(rels) if rels else None,
                            backtest_last_rel=rels[-1] if rels else None))
    return out


def main():
    t0 = time.time()
    data = load_exact_data()
    print(f"exact data: {len(data)} entries, {time.time()-t0:.1f}s")

    reports = {}
    # k=1 series reaches j=14 at d=15; target (24,1) needs j=24.
    for k in (1, 2, 3, 4):
        c = series_fixed_k(data, k, DATA_DMAX - k)
        target_j = TARGET_DEGREE - k
        rows = analyse_series(f"k={k}", c, target_j)
        reports[f"k={k}"] = dict(target=f"({target_j},{k})", rows=rows)

    # j=1 series reaches k=14; target (1,24).
    for j in (1, 2, 3):
        c = series_fixed_j(data, j, DATA_DMAX - j)
        target_k = TARGET_DEGREE - j
        rows = analyse_series(f"j={j}", c, target_k)
        reports[f"j={j}"] = dict(target=f"({j},{target_k})", rows=rows)

    # Summarize stability of the primary target (24,1) and A normalization.
    key = 'k=1'
    rows = reports[key]['rows']
    by_M = {}
    for r in rows:
        by_M.setdefault(r['M'], []).append(r['log10'])
    stability = {}
    for M, vals in sorted(by_M.items()):
        stability[str(M)] = dict(count=len(vals), min=round(min(vals), 3),
                                 max=round(max(vals), 3), spread=round(max(vals) - min(vals), 3))

    summary = dict(
        target_degree=TARGET_DEGREE,
        reference_log10_upper=TARGET_LOG10,
        method="exact-Fraction Pade [L/M] of fixed-k/j generating series; recurrence extrapolation",
        data_source="x18_exact Fraction, all j+k<=18 (171 entries)",
        stability_by_M_k1=stability,
        reports=reports,
        elapsed=round(time.time() - t0, 2))
    with open('results2/x18_pade_report.json', 'w') as f:
        json.dump(summary, f, indent=2)

    print("\n=== k=1 -> (24,1) Pade extrapolation (log10 |n|) ===")
    for M, st in stability.items():
        print(f"  M={M}: {st['count']} fits, log10 in [{st['min']}, {st['max']}], spread={st['spread']}")
    print("\n=== examples ===")
    for r in sorted(rows, key=lambda x: (x['M'], x['T']))[:12]:
        A = 10 ** (r['log10'] - TARGET_LOG10)
        print(f"  [L={r['L']},M={r['M']},T={r['T']}] log10={r['log10']:8.3f} "
              f"A={A:.3e} backtest_rel={r['backtest_last_rel']}")
    print(f"\nsaved results2/x18_pade_report.json; {summary['elapsed']}s")


if __name__ == '__main__':
    main()
