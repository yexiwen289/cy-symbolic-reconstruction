#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""bounded_sr.py — Back-feeding exact integer upper bounds into HAESR: feasibility audit and diagnostics module
==========================================================================

PI stage-1 core conjecture
--------------------------
  Q: Can the already-computed "exact integer upper bounds" |n_{j,k}| <= B_{j,k} be back-fed
     directly into the composite-basis constrained symbolic regression (HAESR) pipeline as inequality constraints?

Honest conclusion (measured by this module, not presupposed)
------------------------------------------------------------
  Mathematically this is fully feasible — bounded-variable least squares (BVLS), a standard convex optimization problem.
  But the **currently computable Majorant upper bounds are too loose**, as measured (same X18 family):
    - n_(1,0) true value 540, Majorant upper bound 26028 (48x)
    - cross-term ratios can reach 1e3 ~ 1e7
  Consequences:
    - clean data: constraints **not activated**, bounded and unbounded solutions identical bit-for-bit (gain 0)
    - outlier corruption (x1~x1000): constraints barely activated, gain ~1.00x
    - with "tight bounds" (1.05x true value, oracle thought experiment): gain ~392x at outlier x100
  ⇒ The barrier is not "mathematically impossible" but "the current upper bounds are too loose to activate the constraints".
  Per PI instruction 2B: record the reason, do not replace the main solver; this module is integrated into the
  pipeline as a **feasibility audit + robustness diagnostic** (a side-car diagnostic, not a main-chain replacement).

Key engineering finding: the cross-family trap
-----------------------------------------------
  The upper-bound engine is the X18 family (n_(1,0)=540),
  while the sampling-domain HAESR data from cy_periods2 is the X8 family (n_(1,0)=640).
  Applying X18 upper bounds to X8 regression coefficients would yield spurious conclusions.
  This module enforces FAMILY_FINGERPRINT validation and rejects cross-family use outright.

Methodological boundaries (no overclaiming)
--------------------------------------------
  1. This module works in the **sampling domain** (floating-point lstsq / BVLS), a distinct path
     from the coefficient-domain exact Fraction solver; it produces no new instanton numbers and only answers "can upper bounds serve as constraints".
  2. The "tight-bound oracle" is constructed from true values and serves only to reveal the bottleneck; it is not a usable prior —
     true values are unavailable in real scenarios, so we cannot claim the tight-bound problem is solved.
  3. Zero dps parameters (does not rely on raising precision), but uses floating-point sampling (HAESR is itself a sampling-domain method).
"""

from __future__ import annotations

import json
import os
import sys
import argparse
from typing import Dict, List, Tuple, Optional

import numpy as np
from scipy.optimize import lsq_linear

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import equation_basis as EB
import x18_exact as E
import parametric_bounds as PB

# ---------------------------------------------------------------------------
# 0. Family fingerprint: prevent cross-family misuse of upper bounds (a key trap found empirically in this project)
# ---------------------------------------------------------------------------
FAMILY_FINGERPRINT = {
    "X18": 540,   # x18_exact.instantons_from_y111(...)[(1,0)]
    "X8": 640,    # cy_periods2.prepare_instantons(...)[(1,0)]
}


def family_fingerprint(instantons: Dict[Tuple[int, int], int]) -> Optional[int]:
    """Extract the family fingerprint n_(1,0). Return None if it cannot be determined."""
    v = instantons.get((1, 0))
    return None if v is None else int(v)


def detect_family(instantons: Dict[Tuple[int, int], int]) -> Optional[str]:
    """Infer the family name from n_(1,0)."""
    fp = family_fingerprint(instantons)
    for name, sig in FAMILY_FINGERPRINT.items():
        if fp == sig:
            return name
    return None


def assert_family_alignment(instantons: Dict[Tuple[int, int], int],
                            bound_family: str,
                            strict: bool = True) -> Dict:
    """Enforce alignment between the upper-bound family and the instanton-number family; raise ValueError on cross-family use when strict=True.

    Returns a dict with detected, bound_family, aligned. This is the most important
    "spurious-conclusion prevention" guard in this module — without it, cross-family ratios would mislead the audit.
    """
    detected = detect_family(instantons)
    aligned = (detected == bound_family)
    rep = {
        "detected_instanton_family": detected,
        "bound_engine_family": bound_family,
        "fingerprint_n10": family_fingerprint(instantons),
        "aligned": aligned,
    }
    if strict and not aligned:
        raise ValueError(
            "族不对齐：瞬子数族=%s, 上界族=%s (n_(1,0)=%s)。"
            "跨族施加约束会产生虚假结论，拒绝执行。" %
            (detected, bound_family, rep["fingerprint_n10"]))
    return rep


# ---------------------------------------------------------------------------
# 1. Same-family data construction: X18 exact instanton numbers + X18 rigorous integer upper bounds
# ---------------------------------------------------------------------------
def build_x18_data(dmax: int = 3) -> Tuple[Dict[Tuple[int, int], int], Dict[str, int]]:
    """Construct instanton numbers and integer upper bounds for the same family (X18).

    Instanton numbers come from Fraction inversion in x18_exact; upper bounds come from the
    MajorRing nonnegative-integer majorant in parametric_bounds. Both are from the same family and can be compared directly.
    """
    y111 = E.yukawa111(max(dmax + 5, 12))
    raw_x = E.instantons_from_y111(y111, dmax)
    n = {k: int(v) for k, v in raw_x.items() if v.denominator == 1}
    bounds = PB.compute_bounds(18, 8)["_raw_bounds"]   # X18 upper bound
    return n, bounds


def build_regression(dmax: int, n: Dict[Tuple[int, int], int],
                     npts: int = 600, seed: int = 11
                     ) -> Tuple[np.ndarray, np.ndarray, List[Tuple[int, int]]]:
    """Construct the HAESR sampling-domain regression (B, y, keys).

    Reuse the DVV composite basis from equation_basis: basis columns a*Q/(1-Q),
    target = sum a*n*Q/(1-Q), so the regression coefficients are exactly n_{a,b}.
    """
    t1, t2, q1, q2 = EB.shared_sampling(dmax, npts, seed)
    B = EB.ch2_dvv_basis(q1, q2, dmax, weight=(1, 0))
    y = EB.ch2_dvv_target(q1, q2, n, dmax, weight=(1, 0), classical=8.0) - 8.0
    bl = EB.blocks_of(dmax)
    valid = [i for i, (a, b) in enumerate(bl) if a >= 1]
    keys = [bl[i] for i in valid]
    return B[:, valid], y, keys


def bounds_vector(keys: List[Tuple[int, int]], bounds: Dict[str, int]
                  ) -> np.ndarray:
    """Map (a,b) keys to an upper-bound vector; missing keys receive an extremely large value (equivalent to unbounded)."""
    return np.array([float(bounds.get("%d,%d" % (a, b), 10**30))
                     for a, b in keys], dtype=float)


# ---------------------------------------------------------------------------
# 2. Bounded-variable least squares (BVLS): incorporate upper bounds into the regression as inequality constraints
# ---------------------------------------------------------------------------
def bounded_lstsq(B: np.ndarray, y: np.ndarray, ub: np.ndarray,
                  symmetric: bool = True) -> np.ndarray:
    """min ||B n - y||^2 s.t. |n| <= ub (symmetric) or 0<=n<=ub.

    This is the mathematical implementation of back-feeding "exact integer upper bounds" into symbolic regression:
    upper bounds act as exogenous inequality constraints (not depending on true values, hence a legitimate prior),
    standard convex optimization with a global optimum and no local minima.
    """
    lb = -ub if symmetric else np.zeros_like(ub)
    res = lsq_linear(B, y, bounds=(lb, ub), tol=1e-12,
                     method="trf", max_iter=500)
    return res.x


def unconstrained_lstsq(B: np.ndarray, y: np.ndarray) -> np.ndarray:
    """The original HAESR regression (unconstrained least squares), used as the control baseline."""
    return np.linalg.lstsq(B, y, rcond=None)[0]


# ---------------------------------------------------------------------------
# 3. Diagnostics: are the constraints actually activated? How large is the gain?
# ---------------------------------------------------------------------------
def max_rel_error(coef: np.ndarray, truth: np.ndarray) -> float:
    """Term-by-term maximum relative error (the denominator uses max(1,|truth|) to avoid division by zero)."""
    return float(np.max(np.abs(coef - truth) / np.maximum(1.0, np.abs(truth))))


def count_violations(coef: np.ndarray, ub: np.ndarray, tol: float = 1e-6) -> int:
    """Number of terms violating |n|<=ub."""
    return int(np.sum(np.abs(coef) > ub + tol))


def activation_report(cf: np.ndarray, cb: np.ndarray, ub: np.ndarray,
                      truth: np.ndarray) -> Dict:
    """Compare the unbounded solution cf with the bounded solution cb, quantifying constraint activation and gain."""
    delta = np.max(np.abs(cf - cb))
    scale = max(1.0, float(np.max(np.abs(cf))))
    activated = bool(delta > 1e-6 * scale)
    e_free, e_bound = max_rel_error(cf, truth), max_rel_error(cb, truth)
    return {
        "max_abs_delta_free_vs_bound": float(delta),
        "constraint_activated": activated,
        "free_violations": count_violations(cf, ub),
        "bound_violations": count_violations(cb, ub),
        "free_max_rel_err": float(e_free),
        "bound_max_rel_err": float(e_bound),
        "gain_factor": float(e_free / max(e_bound, 1e-300)),
    }


# ---------------------------------------------------------------------------
# 4. Scenario suite: clean / outliers / tight bounds (oracle) / negative control
# ---------------------------------------------------------------------------
def _inject_outliers(y: np.ndarray, seed: int, frac: float, amp: float
                     ) -> Tuple[np.ndarray, int]:
    """Inject outliers: add an N(0, amp*scale) offset to a frac proportion of positions."""
    rng = np.random.default_rng(seed)
    k = max(1, int(len(y) * frac))
    idx = rng.choice(len(y), k, replace=False)
    ybad = y.copy()
    ybad[idx] += rng.normal(0, amp * np.max(np.abs(y)), k)
    return ybad, k


def scenario_suite(B: np.ndarray, y: np.ndarray, ub: np.ndarray,
                   truth: np.ndarray, dmax: int) -> Dict:
    """Run the full scenario suite to answer "under what conditions does upper-bound incorporation take effect".

    Scenarios:
      S1 clean data                      —— upper bounds should not activate (loose bounds)
      S2 outliers x1/x10/x100/x1000      —— do upper bounds intercept erroneous solutions?
      S3 tight-bound oracle (1.05x true value) —— how large is the gain if bounds are tight enough? (thought experiment)
      S4 negative bound (0.5x true value)      —— does a wrong bound produce a wrong solution? (criterion is not vacuously true)
    """
    out: Dict = {"dmax": dmax, "family": "X18", "scenarios": {}}

    # S1 clean
    cf = unconstrained_lstsq(B, y)
    cb = bounded_lstsq(B, y, ub)
    out["scenarios"]["S1_clean"] = activation_report(cf, cb, ub, truth)

    # S2 outliers
    s2 = {}
    for amp in [1.0, 10.0, 100.0, 1000.0]:
        ybad, k = _inject_outliers(y, seed=7, frac=0.10, amp=amp)
        cf2 = unconstrained_lstsq(B, ybad)
        cb2 = bounded_lstsq(B, ybad, ub)
        rep = activation_report(cf2, cb2, ub, truth)
        rep["outlier_points"] = k
        rep["outlier_amp"] = amp
        s2["amp_%g" % amp] = rep
    out["scenarios"]["S2_outliers"] = s2

    # S3 tight-bound oracle (reveals the bottleneck: if bounds are tight, incorporation is highly valuable)
    ub_tight = np.maximum(np.abs(truth) * 1.05, 1.0)
    ybad, k = _inject_outliers(y, seed=7, frac=0.10, amp=100.0)
    cf3 = unconstrained_lstsq(B, ybad)
    cb3 = bounded_lstsq(B, ybad, ub_tight)
    rep3 = activation_report(cf3, cb3, ub_tight, truth)
    rep3["oracle_note"] = ("紧界用真值构造，仅作思想实验：证明'界足够紧时融入有效'，"
                           "非可用先验——真实场景拿不到真值。")
    out["scenarios"]["S3_oracle_tight"] = rep3

    # S4 negative bound: a wrong tight bound (0.5x true value) should push the solution away from the truth
    ub_wrong = np.maximum(np.abs(truth) * 0.5, 1.0)
    cb4 = bounded_lstsq(B, y, ub_wrong)
    rep4 = {
        "bound_max_rel_err_under_wrong_bound": max_rel_error(cb4, truth),
        "free_max_rel_err_clean": max_rel_error(cf, truth),
        "note": "若错误界使误差显著上升，说明约束真在起作用（判据非永真）。",
    }
    rep4["degraded"] = bool(
        rep4["bound_max_rel_err_under_wrong_bound"] >
        10 * rep4["free_max_rel_err_clean"])
    out["scenarios"]["S4_negative_bound"] = rep4

    return out


# ---------------------------------------------------------------------------
# 5. Honest verdict: turn the measurements into actionable branch conclusions for PI
# ---------------------------------------------------------------------------
def feasibility_verdict(suite: Dict, n: Dict[Tuple[int, int], int],
                        bounds: Dict[str, int]) -> Dict:
    """Generate a verdict from the scenario-suite data, without presupposing a conclusion.

    Verdict logic:
      - majorant_activates_clean: whether constraints activate on clean data
      - majorant_gain_outlier: maximum gain under outliers (current loose bounds)
      - oracle_gain: gain under tight bounds (potential upper bound)
      - recommendation: 2A/2B
    """
    s1 = suite["scenarios"]["S1_clean"]
    s2 = suite["scenarios"]["S2_outliers"]
    s3 = suite["scenarios"]["S3_oracle_tight"]
    s4 = suite["scenarios"]["S4_negative_bound"]

    majorant_activates = s1["constraint_activated"]
    out_gains = [v["gain_factor"] for v in s2.values()]
    majorant_gain = max(out_gains) if out_gains else 1.0
    oracle_gain = s3["gain_factor"]

    # Bound tightness (using same-family ratios)
    ratios = []
    for (a, b), nv in n.items():
        bv = bounds.get("%d,%d" % (a, b))
        if bv and nv:
            ratios.append(bv / abs(nv))
    median_ratio = float(np.median(ratios)) if ratios else 0.0

    if majorant_activates and majorant_gain > 1.1:
        rec, branch = "把有界路径替换进主线", "2A"
    else:
        rec, branch = ("记录壁垒（上界过松不激活），不替换主求解器；"
                       "作为诊断模块接入流水线", "2B")

    return {
        "branch": branch,
        "recommendation": rec,
        "mathematically_feasible": True,
        "majorant_activates_on_clean_data": majorant_activates,
        "majorant_max_gain_on_outliers": float(majorant_gain),
        "oracle_tight_bound_gain": float(oracle_gain),
        "median_bound_to_truth_ratio": median_ratio,
        "negative_control_degraded": s4["degraded"],
        "bottleneck": ("当前 Majorant 上界过松（中位比值 %.0fx），"
                       "作为硬约束不激活；非数学不可能。" % median_ratio),
        "honest_limit": ("紧界 oracle 用真值构造，只证明潜力；"
                         "真实场景无法获得紧界，故不声称已解决。"),
    }


# ---------------------------------------------------------------------------
# 6. Contract output for the pipeline
# ---------------------------------------------------------------------------
def audit_contract(verdict: Dict, family_rep: Dict) -> Dict:
    """Produce a contract dict consumable by the pipeline (real data dependency, not a side-car snapshot)."""
    return {
        "family_alignment_pass": family_rep["aligned"],
        "feasibility_verdict": verdict["branch"],
        "math_feasible": verdict["mathematically_feasible"],
        "majorant_usable_as_constraint": (
            verdict["majorant_activates_on_clean_data"] and
            verdict["majorant_max_gain_on_outliers"] > 1.1),
        "negative_control_pass": verdict["negative_control_degraded"],
        "no_mainline_replacement": (verdict["branch"] == "2B"),
    }


def run_audit(dmax: int = 3) -> Dict:
    """End-to-end audit: family validation -> same-family data -> scenario suite -> verdict -> contract."""
    n, bounds = build_x18_data(dmax)
    fam = assert_family_alignment(n, "X18", strict=True)
    B, y, keys = build_regression(dmax, n)
    truth = np.array([n.get(k, 0) for k in keys], dtype=float)
    ub = bounds_vector(keys, bounds)
    suite = scenario_suite(B, y, ub, truth, dmax)
    verdict = feasibility_verdict(suite, n, bounds)
    return {
        "module": "bounded_sr",
        "purpose": "精确整数上界反向融入 HAESR 的可行性审计",
        "family_check": fam,
        "suite": suite,
        "verdict": verdict,
        "contract": audit_contract(verdict, fam),
    }


# ---------------------------------------------------------------------------
# 7. CLI
# ---------------------------------------------------------------------------
def main(argv=None) -> Dict:
    p = argparse.ArgumentParser(description="上界融入 HAESR 可行性审计")
    p.add_argument("--dmax", type=int, default=3)
    p.add_argument("--json", type=str, default=None)
    a = p.parse_args(argv)

    rep = run_audit(a.dmax)
    v = rep["verdict"]
    print("=" * 72)
    print("上界反向融入 HAESR · 可行性审计（同族 X18, dmax=%d）" % a.dmax)
    print("=" * 72)
    print("  族对齐: %s (n_(1,0)=%d)" %
          (rep["family_check"]["aligned"],
           rep["family_check"]["fingerprint_n10"]))
    print("  数学可行: %s" % v["mathematically_feasible"])
    print("  上界/真值 中位比值: %.0fx" % v["median_bound_to_truth_ratio"])
    print("  松界在干净数据激活: %s" % v["majorant_activates_on_clean_data"])
    print("  松界离群最大增益: %.2fx" % v["majorant_max_gain_on_outliers"])
    print("  紧界oracle增益: %.2fx" % v["oracle_tight_bound_gain"])
    print("  负面对界被检出: %s" % v["negative_control_degraded"])
    print("  --> 分支 %s: %s" % (v["branch"], v["recommendation"]))
    print("  瓶颈: %s" % v["bottleneck"])
    print("=" * 72)

    if a.json:
        with open(a.json, "w") as f:
            json.dump(rep, f, indent=2, ensure_ascii=False)
        print("  已写", a.json)
    return rep


if __name__ == "__main__":
    main()
