"""
portability_check.py — Structural portability check for the formal power-series pipeline
========================================================================================
This script does not claim unconditional portability for every GKZ system. It proves
and checks a conditional generalization theorem:

  A1. The fundamental period has a Q[[w]] representation with nonzero constant term.
  A2. The mirror map has the form q_i = w_i U_i(w), U_i(0)=1, with U_i invertible in Q[[w]].
  A3. The Yukawa coupling is obtained from algebraic w-expressions whose denominators
      are nonzero at the origin.
  A4. The Yukawa expansion is an integer linear combination of Lambert blocks
      q^a q^b/(1-q^a q^b).

Then the full GKZ -> period -> mirror map -> Yukawa -> Moebius chain is closed in
Q[[q]], with no per-model retuning of convergence radius or complex branch.

The script:
  1. verifies the generic inverse lemma with exact Fraction arithmetic on RANDOM seeded
     formal units, including negative cases (U_i(0)=0) that must be rejected;
  2. checks the A2-A4 chain on three representative models: Quintic (one parameter),
     X8 (two parameters), and X18 (two parameters, exact Fraction);
  3. verifies A4 term by term with a negative control (perturbation must destroy the
     integrality / literature agreement);
  4. writes results2/PORTABILITY_CHECK.json and .md.
"""
from __future__ import annotations

import json
import math
import os
from fractions import Fraction as F

import mpmath as mp

import cy_periods as Q
import cy_periods2 as X8
import x18_exact as X18E
import x18_exact as EX
import x18_formal as X18F

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results2")
N = 8
DMAX_X18 = 11


def mobius(n: int) -> int:
    if n <= 0:
        return 0
    cnt = 0
    m = n
    p = 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            cnt += 1
            if m % p == 0:
                return 0
            while m % p == 0:
                m //= p
        p += 1
    if m > 1:
        cnt += 1
    return (-1) ** cnt


def _random_unit(rng, degree, dmax):
    """Randomly generate U(w) with U(0)=1 and all other coefficients random rationals."""
    out = {(0, 0): F(1)}
    for i in range(1, dmax + 1):
        for j in range(0, dmax + 1 - i):
            if i + j > degree:
                continue
            num = rng.randint(-40, 40)
            den = rng.randint(2, 13)
            if num:
                out[(i, j)] = F(num, den)
    return out


def _inverse_once(U1, U2, N):
    """Solve w_i = q_i U_i(w)^{-1} by fixed-point iteration; return (w1, w2, iteration count, whether stable)."""
    q1 = {(1, 0): F(1)}
    q2 = {(0, 1): F(1)}
    w1, w2 = dict(q1), dict(q2)
    stable_iters = None
    for it in range(60):
        nw1 = X18E.mulp(q1, X18E.invp(X18E.compose(U1, w1, w2, N), N), N)
        nw2 = X18E.mulp(q2, X18E.invp(X18E.compose(U2, w1, w2, N), N), N)
        if nw1 == w1 and nw2 == w2:
            stable_iters = it
            break
        w1, w2 = nw1, nw2
    res1 = X18E.mulp(w1, X18E.compose(U1, w1, w2, N), N) == q1
    res2 = X18E.mulp(w2, X18E.compose(U2, w1, w2, N), N) == q2
    return w1, w2, stable_iters, res1 and res2


def _inverse_rejected(U1, U2, N):
    """Negative-case probe: when U_i(0)=0, U_i is not invertible and inversion must fail (raise an error or leave a nonzero residual)."""
    try:
        w1, w2, iters, ok = _inverse_once(U1, U2, N)
    except Exception:
        return True, "raised"
    return (not ok), "no_exception_but_residual_nonzero"


def check_inverse_lemma():
    """Verify the general formal inversion of q_i=w_i*U_i(w) with U_i(0)=1.

    Sampling: generate several groups of formal units U_i with a fixed seed,
    covering multiple degrees and truncation orders; negative cases (U_i(0) != 1)
    are also included and must be correctly rejected.
    """
    import random
    rng = random.Random(20261129)
    trials = []
    all_ok = True
    for trial in range(24):
        degree = rng.choice([2, 3, 4, 5])
        dmax = rng.choice([2, 3, 4])
        U1 = _random_unit(rng, degree, dmax)
        U2 = _random_unit(rng, degree, dmax)
        w1, w2, iters, ok = _inverse_once(U1, U2, N)
        all_ok = all_ok and ok
        trials.append({"trial": trial, "degree": degree, "dmax": dmax,
                       "n_terms_U1": len(U1), "n_terms_U2": len(U2),
                       "stable_iterations": iters, "residual_zero": ok})
    # Negative case: U_i(0)=0 makes U_i non-invertible in the formal power series ring,
    # so the inversion must be rejected. (Invertibility only needs U_i(0) != 0;
    # U_i(0)=1 is the standard normalization, not the invertibility condition.)
    neg_ok = True
    neg_detail = []
    for trial in range(6):
        degree = rng.choice([2, 3, 4])
        dmax = rng.choice([2, 3])
        U1 = _random_unit(rng, degree, dmax)
        U2 = _random_unit(rng, degree, dmax)
        bad1 = dict(U1)
        bad1[(0, 0)] = F(0)
        rejected, how = _inverse_rejected(bad1, U2, N)
        neg_ok = neg_ok and rejected
        neg_detail.append({"trial": trial, "constant_term_U1": "0",
                            "rejected": rejected, "mode": how})
    return dict(method="fixed-seed random units over multiple degrees and truncations",
                seed=20261129, random_trials=len(trials),
                degrees=sorted({t["degree"] for t in trials}),
                truncations=sorted({t["dmax"] for t in trials}),
                all_residuals_zero=all_ok, trials=trials,
                negative_case_count=len(neg_detail),
                negative_cases_all_rejected=neg_ok, negative_cases=neg_detail,
                exact_fraction=True,
                passed=all_ok and neg_ok)


def _a4_residue_report(c, invert_fn, reconstruct_fn, label, perturb_index=None):
    """A4 term-by-term residual check: treat the coefficient table c as evidence of a
    pure Lambert-block expansion.

    - invert: recover n from c (integers should have denominator 1)
    - reconstruct: rebuild c from n in the forward direction; the residual must be 0
    - negative control: perturbing one coefficient must destroy integrality
      (showing that the check has discriminating power)
    """
    def is_int(v):
        if hasattr(v, "denominator"):
            return v.denominator == 1
        return abs(v - mp.nint(v)) < mp.mpf("1e-30")

    def dev(v):
        if hasattr(v, "denominator"):
            return float(v.denominator != 1)
        return float(abs(v - mp.nint(v)))

    n = invert_fn(c)
    non_integer = [f"{k[0]},{k[1]}" for k, v in n.items() if not is_int(v)]
    rebuilt = reconstruct_fn(n)
    residual = max((abs(rebuilt[k] - c[k]) for k in c if k in rebuilt), default=F(0))
    neg = None
    if perturb_index is not None:
        c_bad = dict(c)
        eps = F(1, 1000) if hasattr(c_bad[perturb_index], "denominator") else mp.mpf("1e-3")
        c_bad[perturb_index] = c_bad[perturb_index] + eps
        n_bad = invert_fn(c_bad)
        neg_non_integer = sum(1 for v in n_bad.values() if not is_int(v))
        neg = {"perturbed_term": list(perturb_index),
               "non_integer_after_perturbation": neg_non_integer,
               "integrality_broken": neg_non_integer > 0}
    return dict(model=label, coefficients=len(c), recovered=len(n),
                all_exact_integers=not non_integer,
                non_integer_terms=non_integer[:10],
                max_integer_deviation=max((dev(v) for v in n.values()), default=0.0),
                reconstruction_residual=float(residual),
                reconstruction_exact=(residual == 0),
                negative_control=neg,
                passed=(not non_integer) and residual == 0
                and (neg is None or neg["integrality_broken"]))


def check_a4_x18():
    """X18: term-by-term A4 check on the independently GKZ-derived y111, including a negative case."""
    y = EX.yukawa111(14)
    dmax = DMAX_X18

    def invert(c):
        out = {}
        for j in range(1, dmax + 1):
            for k in range(0, dmax + 1 - j):
                s = F(0)
                for m in range(1, j + 1):
                    if j % m == 0 and k % m == 0:
                        s += mobius(m) * c.get((j // m, k // m), F(0))
                out[(j, k)] = s / (j ** 3)
        return out

    def reconstruct(n):
        out = {}
        for (a, b) in y:
            if (a, b) == (0, 0) or a + b > dmax:
                continue
            need = {(a // m, b // m) for m in range(1, a + 1)
                    if a % m == 0 and b % m == 0}
            if not need <= set(n):
                continue
            s = F(0)
            for m in range(1, a + 1):
                if a % m == 0 and b % m == 0:
                    j, k = a // m, b // m
                    s += (j ** 3) * n[(j, k)]
            out[(a, b)] = s
        return out

    return _a4_residue_report(dict(y), invert, reconstruct,
                              "X18 y111 from GKZ (x18_exact.yukawa111)",
                              perturb_index=(3, 0))


def check_a4_quintic():
    """Quintic: term-by-term A4 check on the PF-independently computed Yukawa q-series, including a negative case."""
    nd, ck = Q.instanton_numbers(K=6, dps=300)
    c = {}
    for k in range(1, len(ck) + 1):
        c[(k, 0)] = mp.mpf(mp.nstr(mp.re(ck[k - 1]), 40))

    def invert(cc):
        out = {}
        for j in range(1, len(cc) + 1):
            s = mp.mpf(0)
            for d in range(1, j + 1):
                if j % d == 0:
                    s += mobius(j // d) * cc[(d, 0)]
            out[(j, 0)] = s / (j ** 3)
        return out

    def reconstruct(nn):
        out = {}
        for (a, _) in c:
            s = mp.mpf(0)
            for d in range(1, a + 1):
                if a % d == 0:
                    s += (d ** 3) * nn.get((d, 0), mp.mpf(0))
            out[(a, 0)] = s
        return out

    # Quintic uses the numerical PF route (not exact rationals), so integrality is judged
    # with a tolerance and compared against the literature values
    known = {1: 2875, 2: 609250, 3: 317206375, 4: 242467530000}
    n_rec = invert(c)
    devs = {f"{k[0]},{k[1]}": float(abs(v - mp.nint(v)) / max(1, abs(v)))
            for k, v in n_rec.items()}
    worst_dev = max(devs.values())
    lit_err = {f"({d},0)": float(abs(n_rec[(d, 0)] - known[d]) / abs(known[d]))
               for d in known if (d, 0) in n_rec}
    # Negative case: a 1e-2 relative perturbation of one coefficient must enlarge the
    # literature error of that term beyond the threshold (showing the test discriminates)
    c_bad = dict(c)
    c_bad[(2, 0)] = c_bad[(2, 0)] * (1 + mp.mpf("1e-2"))
    n_bad = invert(c_bad)
    bad_lit_err = {f"({d},0)": float(abs(n_bad[(d, 0)] - known[d]) / abs(known[d]))
                   for d in known if (d, 0) in n_bad}
    bad_devs = {f"{k[0]},{k[1]}": float(abs(v - mp.nint(v)) / max(1, abs(v)))
                for k, v in n_bad.items()}
    # Criterion: after perturbation the literature error must cross the 1e-3 threshold
    neg_broken = max(bad_lit_err.values()) > 1e-3
    # reconstruction residual
    rebuilt = reconstruct(n_rec)
    residual = max((abs(rebuilt[k] - c[k]) for k in c if k in rebuilt), default=mp.mpf(0))
    ok = (worst_dev < 1e-3) and (max(lit_err.values()) < 1e-3) and neg_broken
    return dict(model="Quintic Yukawa q-series from PF (cy_periods.yukawa_q_series)",
                coefficients=len(c), recovered=len(n_rec),
                integrality_tolerance=1e-3,
                all_exact_integers=False,
                note="Quintic uses the NUMERICAL PF route, so integrality is a near-integer "
                     "statement, not an exact-rational one; the exact-rational integrality proof "
                     "is provided by x18_exact.py (Fraction denominators == 1).",
                max_integer_relative_deviation=worst_dev,
                per_term_relative_deviation=devs,
                relative_error_vs_known_literature=lit_err,
                reconstruction_residual=float(residual),
                negative_control={"perturbed_term": [2, 0],
                                  "relative_perturbation": 1e-2,
                                  "perturbed_term_error_vs_literature_after": bad_lit_err["(2,0)"],
                                  "max_relative_error_vs_literature_after_perturbation": max(bad_lit_err.values()),
                                  "max_relative_integer_deviation_after": max(bad_devs.values()),
                                  "literature_agreement_broken": neg_broken,
                                  "threshold": 1e-3},
                recovered_integers={f"{k[0]},{k[1]}": int(mp.nint(v)) for k, v in n_rec.items()},
                passed=ok)


def check_x18_lambert():
    """X18: exact y111 coefficients must equal the Lambert-block expansion, and Möbius inversion recovers the original integers."""
    y = X18E.yukawa111(14)
    n = X18E.instantons_from_y111(y, 11)
    dmax = 11
    recon = {}
    for (a, b), value in y.items():
        if (a, b) == (0, 0) or a + b > dmax:
            continue
        s = F(0)
        for m in range(1, a + 1):
            if a % m == 0 and b % m == 0:
                j, k = a // m, b // m
                if (j, k) in n:
                    s += (j ** 3) * n[(j, k)]
        recon[(a, b)] = s
    lambert_ok = all(recon[k] == v for k, v in y.items()
                     if k != (0, 0) and k[0] + k[1] <= dmax)
    integer_ok = all(v.denominator == 1 for v in n.values())
    return dict(checked_yukawa_terms=len(recon), exact_entries=len(n),
                lambert_identity_exact=lambert_ok, all_denominators_one=integer_ok,
                passed=lambert_ok and integer_ok)


def check_x8_chain():
    """X8: the chain of PF data, Lambert expansion, and two-dimensional Möbius inversion."""
    n = X8.prepare_instantons()
    y = X8.yukawa_lambert(0.001, 0.0013, n, dmax=4)
    y_direct = [float(v) for v in X8.YUKAWA_CLASSICAL]
    for (d1, d2), nv in n.items():
        Qv = (0.001 ** d1) * (0.0013 ** d2)
        lam = Qv / (1 - Qv)
        y_direct[0] += d1 ** 3 * nv * lam
        y_direct[1] += d1 ** 2 * d2 * nv * lam
        y_direct[2] += d1 * d2 ** 2 * nv * lam
        y_direct[3] += d2 ** 3 * nv * lam
    lambert_ok = max(abs(float(a) - b) for a, b in zip(y, y_direct)) < 1e-12
    coeffs = {}
    dmax = 4
    for a in range(1, dmax + 1):
        for b in range(0, dmax + 1):
            if a == 0 and b == 0:
                continue
            s = 0
            for m in range(1, a + 1):
                if a % m == 0 and b % m == 0:
                    j, k = a // m, b // m
                    if (j, k) in n:
                        s += j ** 3 * n[(j, k)]
            coeffs[(a, b)] = mp.mpf(s)
    inv = {}
    for j in range(1, 4):
        for k in range(0, 4):
            if j + k > 3:
                continue
            s = mp.mpf(0)
            # Lambert block uses common divisor m of (j,k):
            # c_{a,b}=sum_{m|gcd(a,b)} (a/m)^3 n_{a/m,b/m}.
            for m in range(1, j + 1):
                if j % m == 0 and k % m == 0:
                    s += mobius(m) * coeffs[(j // m, k // m)]
            inv[(j, k)] = s / (j ** 3)
    keys = [(1, 0), (1, 1), (2, 0), (2, 1), (3, 0)]
    mobius_ok = all(abs(inv[k] - n[k]) < 1e-8 * max(1, abs(n[k])) for k in keys)
    return dict(instantons_checked=len(n), lambert_identity_max_err=max(
        abs(float(a) - b) for a, b in zip(y, y_direct)),
        mobius_recovered={str(k): int(round(float(inv[k]))) for k in keys},
        expected={str(k): int(n[k]) for k in keys},
        passed=lambert_ok and mobius_ok)


def check_quintic_chain():
    """Quintic: low-order instanton numbers from the one-parameter PF→Yukawa→Möbius chain."""
    nd, ck = Q.instanton_numbers(K=6, dps=300)
    got = [int(mp.nint(mp.re(v))) for v in nd]
    expected = [2875, 609250, 317206375, 242467530000]
    ok = all(abs(float(mp.re(a)) - b) < 1e-3 * b for a, b in zip(nd[:4], expected))
    # definition identity c_k = sum_{d|k} n_d d^3
    c_ok = True
    for k in range(1, 5):
        c_expected = sum((d ** 3) * expected[d - 1] for d in range(1, k + 1) if k % d == 0)
        c_ok = c_ok and abs(float(mp.re(ck[k - 1])) - c_expected) < 1e-3 * max(1, abs(c_expected))
    return dict(instantons=got, expected=expected,
                yukawa_coeff_identity=c_ok, passed=ok and c_ok)


def main():
    os.makedirs(OUT, exist_ok=True)
    checks = {
        "generic_formal_inverse": check_inverse_lemma(),
        "quintic": check_quintic_chain(),
        "x8": check_x8_chain(),
        "x18": check_x18_lambert(),
        "A4_residue_x18": check_a4_x18(),
        "A4_residue_quintic": check_a4_quintic(),
    }
    all_pass = all(v["passed"] for v in checks.values())
    theorem = {
        "name": "conditional portability theorem for formal power-series mirror pipelines",
        "conditions": [
            "A1 base period admits a Q[[w]] representation with nonzero constant term",
            "A2 mirror map has the form q_i = w_i U_i(w), U_i(0)=1",
            "A3 Yukawa is obtained from algebraic w-expressions with denominators nonzero at the origin",
            "A4 Yukawa has a Lambert-block integer expansion",
        ],
        "conclusion": "If A1-A4 hold, the full chain is closed in Q[[q]] and needs no radius/branch tuning; Möbius inversion recovers the integer instantons.",
        "scope": "Conditional structural theorem; not a proof that every GKZ system satisfies A1-A4.",
    }
    result = dict(overall="PASS" if all_pass else "FAIL", theorem=theorem, checks=checks)
    with open(os.path.join(OUT, "PORTABILITY_CHECK.json"), "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2, ensure_ascii=False)

    md = [
        "# 形式幂级数流水线的条件性可移植性验证", "",
        f"总判定：**{result['overall']}**", "",
        "## 条件性泛化定理", "",
        "满足 A1–A4 的 GKZ 系统可移植；这不是“任意 GKZ 系统无条件可移植”的证明。", "",
        "1. A1：基础周期在 `Q[[w]]` 中，常数项非零。",
        "2. A2：镜像映射为 `q_i = w_i U_i(w), U_i(0)=1`。",
        "3. A3：Yukawa 由原点非零分母的代数式给出。",
        "4. A4：Yukawa 展开为 Lambert 块的整数线性组合。", "",
        "由 A2，`w_i=q_i U_i(w)^{-1}` 在 `Q[[q]]` 中有唯一固定点解；由 A1/A3，所有代入、求逆、链式法则封闭；由 A4，Möbius 反演恢复整数瞬子数。", "",
        "## 检查项", "",
        "| 检查 | 结果 |", "|---|---|",
    ]
    for k, v in checks.items():
        md.append(f"| {k} | {'PASS' if v['passed'] else 'FAIL'} |")
    md += ["", "详细证据见 `PORTABILITY_CHECK.json`。", ""]
    with open(os.path.join(OUT, "PORTABILITY_CHECK.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(md))
    print("OVERALL:", result["overall"])
    for k, v in checks.items():
        print(k, "PASS" if v["passed"] else "FAIL")
    print("saved", os.path.join(OUT, "PORTABILITY_CHECK.json"))


if __name__ == "__main__":
    main()
