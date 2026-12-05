"""
verify_levels.py — HAD-SR / X18 instanton reconstruction 8-level verification suite (Level 0-7)
=====================================================================
Implements the 8-level verification framework proposed by the user as a machine-checkable, reproducible verification program.
Each level outputs PASS/FAIL + metrics + violation list; all results are written to
results2/verification/ as JSON (machine evidence) + Markdown (human-readable report) + PNG (figures).

Two pipelines under verification:
  (A) X18(1,1,1,6,9) formal power series instanton discovery  -> L0.1, L1, L2, L5
  (B) HAD-SR two-parameter symbolic regression (X8) methodology   -> L0.2, L0.3, L1, L3, L4, L6
  L7 cross-locks all dimensions of both pipelines.

Honesty boundary (written into the report): the ground truth/anchors of L2/L3/L4 come from the same CFKMP dataset and
literature tables; they constitute internal consistency + literature anchoring, not an independent physical experiment. The strongest intrinsic check is
L1 integrality (Fraction denominator == 1 is a constructive proof).

Usage: python3.11 verify_levels.py
"""
from __future__ import annotations
import os
import json
import math
import time
import traceback
from fractions import Fraction as F

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = "results2/verification"
os.makedirs(OUT, exist_ok=True)

# --------------------------------------------------------------------------
# Result recorder
# --------------------------------------------------------------------------
RESULTS: dict = {}
LEVEL_TITLES = {
    "L0": "基础代数与截断校验",
    "L1": "整数性校验 (HAD-SR 核心标识)",
    "L2": "真值锚定比对校验",
    "L3": "样本外泛化 / 外推校验",
    "L4": "B 模型对称性 / 单值群约束校验",
    "L5": "收敛性扫描校验",
    "L6": "负面对照专项校验 (自由基 SR 病态)",
    "L7": "交叉一致性校验 (全局锁死)",
}


def _jsonable(o):
    """Convert mpmath/Fraction/numpy/complex etc. into JSON-serializable objects."""
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, F):
        return {"num": o.numerator, "den": o.denominator}
    if hasattr(o, "numerator") and hasattr(o, "denominator"):  # mpmath mpf
        try:
            return float(o)
        except Exception:
            return str(o)
    if isinstance(o, complex):
        return {"re": o.real, "im": o.imag}
    return o


def init_level(L: str):
    RESULTS[L] = {"title": LEVEL_TITLES[L], "status": "PASS", "checks": [], "artifacts": []}


def emit(L: str, name: str, passed: bool, metrics: dict, detail=None):
    passed = bool(passed)
    if not passed:
        RESULTS[L]["status"] = "FAIL"
    RESULTS[L]["checks"].append({
        "name": name,
        "status": "PASS" if passed else "FAIL",
        "metrics": _jsonable(metrics),
        "detail": _jsonable(detail) if detail is not None else None,
    })


def artifact(L: str, path: str):
    RESULTS[L]["artifacts"].append(os.path.basename(path))


# --------------------------------------------------------------------------
# Module-level cache: avoid recomputing expensive engines across levels
# --------------------------------------------------------------------------
CACHE: dict = {}


def get_x18():
    """Return (n_exact, n_float, dmax). dmax=11 covers 38 new numbers."""
    if "x18" in CACHE:
        return CACHE["x18"]
    import x18_exact as E
    import x18_formal as X
    import mpmath as mp
    dmax = 11
    N = dmax + 3
    t = time.time()
    y_exact = E.yukawa111(N)
    n_exact = E.instantons_from_y111(y_exact, dmax)
    y_float = X.yukawa111(N)
    n_float = X.instantons_from_y111(y_float, dmax)
    CACHE["x18"] = (n_exact, n_float, dmax, E, X, mp, time.time() - t)
    return CACHE["x18"]


# ==========================================================================
# Level 0 — Basic algebra and truncation checks
# ==========================================================================
def level0():
    init_level("L0")
    import x18_exact as E

    # ---- L0.1a Manual verification of a small power series example (exact Fraction) ----
    f = {(0, 0): F(1), (1, 0): F(2), (0, 1): F(3)}   # 1+2q1+3q2
    g = {(0, 0): F(4), (1, 0): F(5), (0, 1): F(6)}   # 4+5q1+6q2
    add_exp = {(0, 0): F(5), (1, 0): F(7), (0, 1): F(9)}
    mul_exp = {(0, 0): F(4), (1, 0): F(13), (0, 1): F(18),
               (2, 0): F(10), (1, 1): F(27), (0, 2): F(18)}
    add_got = E.addp(f, g)
    mul_got = E.mulp(f, g, 4)
    add_ok = add_got == add_exp
    mul_ok = mul_got == mul_exp
    emit("L0", "L0.1a 幂级数加法/乘法手算验算", add_ok and mul_ok,
         {"add_exact": add_ok, "mul_exact": mul_ok},
         {"add_got": add_got, "mul_got": mul_got})

    # ---- L0.1b Manual verification of variable substitution with compose ----
    # f(w1,w2)=1+2w1+3w2 ; w1=q1+q1^2, w2=q2 -> 1+2q1+3q2+2q1^2
    ff = {(0, 0): F(1), (1, 0): F(2), (0, 1): F(3)}
    w1 = {(1, 0): F(1), (2, 0): F(1)}
    w2 = {(0, 1): F(1)}
    comp_got = E.compose(ff, w1, w2, 3)
    comp_exp = {(0, 0): F(1), (1, 0): F(2), (0, 1): F(3), (2, 0): F(2)}
    emit("L0", "L0.1b 变量替换 compose 手算验算", comp_got == comp_exp,
         {"compose_exact": comp_got == comp_exp}, {"compose_got": comp_got})

    # ---- L0.1c invp/expp/logp ring axioms (exact Fraction) ----
    h = {(0, 0): F(1), (1, 0): F(-2)}   # 1-2q1
    inv_got = E.invp(h, 6)
    inv_exp = {(i, 0): F(2 ** i) for i in range(7)}  # 1/(1-2q1)=sum 2^i q1^i
    inv_ok = inv_got == inv_exp
    # exp(log(1+q1)) = 1+q1 (up to order 6)
    one_q = {(0, 0): F(1), (1, 0): F(1)}
    logp_local = _logp_fraction(one_q, 8)
    el = E.expp(logp_local, 8)
    # Low orders (<=5) should be exactly 1+q1
    low = {k: v for k, v in el.items() if sum(k) <= 5}
    el_ok = (low.get((0, 0)) == F(1) and low.get((1, 0)) == F(1)
             and all(v == 0 for k, v in low.items() if k not in ((0, 0), (1, 0))))
    emit("L0", "L0.1c invp / exp∘log 环公理", inv_ok and el_ok,
         {"invp_exact": inv_ok, "exp_log_exact": el_ok},
         {"inv_got": inv_got, "exp_log_low": low})

    # ---- L0.1d Low-order coefficients invariant under increased truncation order ----
    s8 = E.build_series(8)
    s12 = E.build_series(12)
    drift = 0
    max_drift_abs = 0.0
    for comp8, comp12 in zip(s8, s12):
        for k, v in comp8.items():
            if sum(k) <= 7:
                w = comp12.get(k, F(0))
                if v != w:
                    drift += 1
                    max_drift_abs = max(max_drift_abs, abs(float(v - w)))
    emit("L0", "L0.1d 截断阶提升低阶系数不变 (N=8→12)", drift == 0,
         {"low_order_coeff_drift": drift, "max_abs_drift": max_drift_abs})

    # ---- L0.2a Fixed ratio Li3:Li2 = 1/(2π) of the HAE composite basis ----
    c3 = 1.0 / (2 * math.pi ** 3)
    c2 = 1.0 / math.pi ** 2
    ratio = c3 / c2
    target = 1.0 / (2 * math.pi)
    ratio_ok = abs(ratio - target) < 1e-12
    emit("L0", "L0.2a HAE 复合基 Li3:Li2 固定比例无漂移", ratio_ok,
         {"c_Li3": c3, "c_uLi2": c2, "ratio": ratio, "target_1_over_2pi": target,
          "abs_err": abs(ratio - target)})

    # ---- L0.2b Different (d1,d2) bases are distinguishable, with no duplicate definitions ----
    from symbolic_geometry2 import CrossFeatureLibrary
    lib = CrossFeatureLibrary(dmax=3, hae_blocks=True, include_decoys=True)
    # Construct the basis at fixed sampling points and check that labels are unique
    rng = np.random.default_rng(7)
    t1 = rng.uniform(0, 1, 60) + 1j * rng.uniform(1.3, 2.6, 60)
    t2 = rng.uniform(0, 1, 60) + 1j * rng.uniform(1.3, 2.6, 60)
    Xm, names, tags = lib.build(t1, t2)
    hae_names = [n for n in names if n.startswith("HAE[")]
    unique = len(hae_names) == len(set(hae_names))
    nblk_expected = sum(1 for a in range(4) for b in range(4)
                        if (a, b) != (0, 0) and a + b <= 3)
    nblk_ok = len(hae_names) == nblk_expected
    # Block-vector cosine similarity: different blocks should not be fully collinear (max off-diagonal < 0.999999)
    idx = [i for i, n in enumerate(names) if n.startswith("HAE[")]
    B = Xm[:, idx]
    Bn = B / (np.linalg.norm(B, axis=0, keepdims=True) + 1e-300)
    S = Bn.T @ Bn
    off = S - np.eye(len(idx))
    max_off = float(np.max(np.abs(off)))
    distinguishable = max_off < 0.999999
    emit("L0", "L0.2b 复合基可区分 / 无重复定义",
         unique and nblk_ok and distinguishable,
         {"num_HAE_blocks": len(hae_names), "expected": nblk_expected,
          "unique_labels": unique, "max_offdiag_cosine": max_off},
         {"HAE_labels": hae_names})

    # ---- L0.3 Linear solver residual baseline ----
    from cy_periods2 import prepare_instantons, eK_inv
    from symbolic_geometry2 import discover_eK
    nd = prepare_instantons(dmax=3)
    fit, _ = discover_eK(t1, t2, nd, dmax=3, max_terms=14, hae_blocks=True)
    resid_final = fit.residual_history[-1] if fit.residual_history else float("inf")
    solver_ok = (fit.r2 > 1 - 1e-10) and (resid_final < 1e-8)
    emit("L0", "L0.3 最小二乘/OMP 训练残差基线", solver_ok,
         {"r2_train": fit.r2, "final_rel_residual": resid_final,
          "max_abs_err": fit.max_abs_err, "threshold_rel": 1e-8,
          "n_terms_selected": len(fit.selected)})


def _logp_fraction(f, N):
    """Fraction version of log(f), with the constant term of f equal to 1."""
    h = {k: v for k, v in f.items() if k != (0, 0)}
    r = {}
    term = {(0, 0): F(1)}
    from x18_exact import mulp, addp, scalep
    for n in range(1, N + 1):
        term = mulp(term, h, N)
        if not term:
            break
        r = addp(r, scalep(term, F((-1) ** (n + 1), n)))
    return r


# ==========================================================================
# Level 1 — Integrality checks
# ==========================================================================
def level1():
    init_level("L1")
    n_exact, n_float, dmax, E, X, mp, _ = get_x18()

    # Thresholds (based on measurements: low-order relative deviation ~1e-33, high-order ~1e-21; chosen far looser than measured but far stricter than random numbers)
    EPS1 = 1e-9     # strict tight threshold for low orders
    EPS2 = 1e-6     # relaxed threshold for high orders
    HARD_CAP = 1e-3  # hard upper bound on absolute deviation

    rows = []
    outliers = []
    pass_cnt = 0
    for key in sorted(n_float, key=lambda k: (sum(k), k)):
        j, k = key
        vmp = n_float[key]              # native high-precision mpmath value, preserving true deviation evidence
        val = float(vmp)                # for display only
        iv = int(mp.nint(vmp))
        abs_dev = float(abs(vmp - mp.nint(vmp)))   # |n-round(n)| at mpmath precision, not float-downgraded
        rel_dev = abs_dev / max(1.0, abs(val))
        eps = EPS1 if (j + k) <= 7 else EPS2
        # Dual criterion: relative deviation < eps and absolute deviation < hard cap; the exact denominator must be 1
        exact = n_exact.get(key)
        exact_int = exact is not None and exact.denominator == 1
        ok = (rel_dev < eps and abs_dev < HARD_CAP and exact_int)
        if ok:
            pass_cnt += 1
        else:
            outliers.append({"beta": f"({j},{k})", "n_hat": val,
                             "nearest_int": iv, "abs_dev": abs_dev,
                             "rel_dev": rel_dev, "exact_denominator": None if exact is None else exact.denominator})
        rows.append({"beta": f"({j},{k})", "j": j, "k": k,
                     "n_hat": val, "nearest_int": iv,
                     "abs_dev": abs_dev, "rel_dev": rel_dev,
                     "exact_denominator": None if exact is None else exact.denominator,
                     "pass": ok})
    total = len(rows)
    all_ok = pass_cnt == total
    max_abs = max(r["abs_dev"] for r in rows)
    max_rel = max(r["rel_dev"] for r in rows)
    emit("L1", "L1 全范围整数性检验 (浮点偏差 + Fraction 分母)", all_ok,
         {"total": total, "passed": pass_cnt, "outliers": len(outliers),
          "eps_low_EPS1": EPS1, "eps_high_EPS2": EPS2, "hard_cap": HARD_CAP,
          "max_abs_dev": max_abs, "max_rel_dev": max_rel,
          "exact_all_denominator_1": all(r["exact_denominator"] == 1 for r in rows)},
         {"table": rows, "outlier_list": outliers})

    # ---- Negative baseline: integer-deviation distribution of free-basis SR coefficients ----
    # (1) Use the recorded real negative-control coefficients
    with open("results2/negative_control.json") as fh:
        nc = json.load(fh)
    free_dev_nc = [abs(c - round(c)) for _, c in nc["spurious_terms"]]
    # (2) Run the free-basis model live once to collect more coefficients
    from cy_periods2 import prepare_instantons, eK_inv
    from symbolic_geometry2 import CrossFeatureLibrary, OMP2
    nd = prepare_instantons(dmax=3)
    rng = np.random.default_rng(11)
    t1 = rng.uniform(0, 1, 600) + 1j * rng.uniform(1.3, 2.6, 600)
    t2 = rng.uniform(0, 1, 600) + 1j * rng.uniform(1.3, 2.6, 600)
    flib = CrossFeatureLibrary(dmax=3, hae_blocks=False, include_decoys=True)
    Xf, nf, tf = flib.build(t1, t2)
    yf = eK_inv(t1, t2, nd, dmax=3).ravel()
    ffit = OMP2(max_terms=14).fit(Xf, yf, nf, tf)
    free_coeffs = [float(c) for c in ffit.coeffs]
    free_dev_live = [abs(c - round(c)) for c in free_coeffs]
    free_dev = free_dev_nc + free_dev_live
    had_dev = [r["abs_dev"] for r in rows]
    # Negative-baseline criterion: the median free-basis deviation should >> HAD deviation cap (order-of-magnitude gap >= 1e3)
    med_free = float(np.median(free_dev))
    min_free = float(np.min(free_dev))
    gap = med_free / max(max_abs, 1e-18)
    negative_ok = gap >= 1e3
    emit("L1", "L1 负面基准：自由基系数不聚集整数", negative_ok,
         {"had_max_abs_dev": max_abs, "free_median_abs_dev": med_free,
          "free_min_abs_dev": min_free, "dev_gap_order": gap, "free_n": len(free_dev),
          "free_coeffs_sample": free_coeffs[:8],
          "free_R2": ffit.r2, "free_max_coeff": max(abs(c) for c in free_coeffs)})

    # Error histogram: HAD (log10) vs free-basis
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    ax[0].hist([math.log10(max(d, 1e-18)) for d in had_dev], bins=30,
               color="seagreen", edgecolor="none")
    ax[0].set_title(f"HAD-SR |dev| (max={max_abs:.1e})")
    ax[0].set_xlabel("log10 |n - round(n)|")
    ax[1].hist(free_dev, bins=20, color="indianred", edgecolor="none")
    ax[1].set_title(f"Free-basis SR |dev| (median={med_free:.3f})")
    ax[1].set_xlabel("|c - round(c)|")
    plt.tight_layout()
    p = os.path.join(OUT, "level1_integer_deviation_hist.png")
    plt.savefig(p, dpi=110)
    plt.close()
    artifact("L1", p)


# ==========================================================================
# Level 2 — Ground-truth anchoring comparison checks
# ==========================================================================
def level2():
    init_level("L2")
    n_exact, n_float, dmax, E, X, mp, _ = get_x18()

    # Low-order literature anchors (CFKMP Table 7.1)
    # CFKMP 1994 Table 7.1 (hep-th/9403187): complete cross instanton terms with j+k<=7, j,k>=1
    anchor = {(1, 1): -1080, (1, 2): 2700, (1, 3): -17280, (1, 4): 154440,
              (1, 5): -1640520, (1, 6): 19369800,
              (2, 1): 143370, (2, 2): -574560, (2, 3): 5051970,
              (2, 4): -57879900, (2, 5): 751684050,
              (3, 1): 204071184, (3, 2): 74810520, (3, 3): -913383000,
              (3, 4): 13593850920,
              (4, 1): 21772947555, (4, 2): -49933059660, (4, 3): 224108858700,
              (5, 1): 1076518252152, (5, 2): 7772494870800,
              (6, 1): 33381348217290}
    cmp_rows = []
    anchor_fail = []
    for key, tg in sorted(anchor.items()):
        val = float(n_float[key])
        rel = abs(val - tg) / max(1, abs(tg))
        exact_eq = n_exact.get(key) == F(tg)
        ok = rel < 1e-6 and exact_eq
        if not ok:
            anchor_fail.append({"beta": str(key), "got": val, "table": tg, "rel": rel})
        cmp_rows.append({"beta": f"({key[0]},{key[1]})", "source": "CFKMP-1994-Tab7.1",
                         "value": val, "truth": tg, "abs_err": abs(val - tg),
                         "rel_err": rel, "exact_eq": exact_eq, "pass": ok})
    emit("L2", "L2.1 低阶文献锚点逐项比对", len(anchor_fail) == 0,
         {"num_anchors": len(anchor), "num_fail": len(anchor_fail),
          "max_rel_err": max(r["rel_err"] for r in cmp_rows)},
         {"failures": anchor_fail})

    # Full range: HAD-SR/float engine vs forward Fraction (exact Möbius) ground truth
    full = []
    for key in sorted(n_float, key=lambda k: (sum(k), k)):
        val = float(n_float[key])
        tv = n_exact.get(key)
        tvf = None if tv is None else float(tv)
        abs_err = abs(val - tvf) if tvf is not None else None
        rel_err = abs_err / max(1, abs(tvf)) if tvf is not None else None
        if rel_err is None:
            cls = "MISSING"
        elif rel_err == 0:
            cls = "exact_match"
        elif rel_err < 1e-6:
            cls = "within_precision"
        else:
            cls = "significant_deviation"
        full.append({"beta": f"({key[0]},{key[1]})", "value": val, "truth": tvf,
                     "abs_err": abs_err, "rel_err": rel_err, "class": cls})
    sig = [r for r in full if r["class"] == "significant_deviation"]
    max_ae = max(r["abs_err"] for r in full if r["abs_err"] is not None)
    mean_ae = float(np.mean([r["abs_err"] for r in full if r["abs_err"] is not None]))
    max_re = max(r["rel_err"] for r in full if r["rel_err"] is not None)
    emit("L2", "L2.2 全范围 HAD vs 正向精确 Möbius 逐项比对", len(sig) == 0,
         {"total": len(full), "exact_match": sum(1 for r in full if r["class"] == "exact_match"),
          "within_precision": sum(1 for r in full if r["class"] == "within_precision"),
          "significant_deviation": len(sig),
          "max_abs_err": max_ae, "mean_abs_err": mean_ae, "max_rel_err": max_re},
         {"table": full, "significant": sig})


# ==========================================================================
# Level 3 — Out-of-sample generalization / extrapolation checks
# ==========================================================================
def level3():
    init_level("L3")
    from cy_periods2 import prepare_instantons, eK_inv
    from symbolic_geometry2 import CrossFeatureLibrary, discover_eK, OMP2

    nd = prepare_instantons(dmax=3)
    rng = np.random.default_rng(11)
    tr1 = rng.uniform(0, 1, 800) + 1j * rng.uniform(1.3, 2.6, 800)
    tr2 = rng.uniform(0, 1, 800) + 1j * rng.uniform(1.3, 2.6, 800)
    te1 = rng.uniform(0, 1, 400) + 1j * rng.uniform(4, 8, 400)
    te2 = rng.uniform(0, 1, 400) + 1j * rng.uniform(4, 8, 400)
    ytr = eK_inv(tr1, tr2, nd, dmax=3).ravel()
    yte = eK_inv(te1, te2, nd, dmax=3).ravel()

    def extrap(hae):
        lib = CrossFeatureLibrary(dmax=3, hae_blocks=hae, include_decoys=True)
        Xtr, ntr, ttr = lib.build(tr1, tr2)
        Xte, _, _ = lib.build(te1, te2)
        fit = OMP2(max_terms=14).fit(Xtr, ytr, ntr, ttr)
        sel = fit.selected
        ptr = Xtr[:, sel] @ fit.coeffs + fit.intercept
        pte = Xte[:, sel] @ fit.coeffs + fit.intercept
        r2tr = 1 - np.sum((ytr - ptr) ** 2) / np.sum((ytr - ytr.mean()) ** 2)
        r2te = 1 - np.sum((yte - pte) ** 2) / np.sum((yte - yte.mean()) ** 2)
        return dict(r2_train=float(r2tr), r2_test=float(r2te),
                    max_abs_test=float(np.max(np.abs(yte - pte))),
                    res_train=np.abs(ytr - ptr), res_test=np.abs(yte - pte))

    had = extrap(True)
    free = extrap(False)
    # Honest note: the free-basis library still spans the same function space, so out-of-sample R² is also ≈1 and does not "collapse".
    # The real, quantifiable pathology is: HAD retains machine precision out of sample, while the free-basis extrapolation absolute error degrades by hundreds of times.
    # Therefore the criterion uses the "extrapolation precision degradation factor" rather than forcing an "R² collapse" (which would contradict the real data).
    had_ok = had["r2_train"] > 1 - 1e-8 and had["r2_test"] > 1 - 1e-6 \
        and had["max_abs_test"] < 1e-8
    degrade = free["max_abs_test"] / max(had["max_abs_test"], 1e-15)
    degraded = degrade > 100
    emit("L3", "L3 样本外外推：HAD 保持机器精度", had_ok,
         {"had_r2_train": had["r2_train"], "had_r2_test": had["r2_test"],
          "had_max_abs_test": had["max_abs_test"],
          "free_r2_train": free["r2_train"], "free_r2_test": free["r2_test"],
          "free_max_abs_test": free["max_abs_test"],
          "extrap_error_degrade_factor": degrade},
         {"note": "训练 y∈[1.3,2.6]，测试 y∈[4,8]，测试点不在回归输入中。"
                  "自由基样本外 R²≈1(未崩坏)，但绝对误差退化；见 L6 的系数/诱饵证据。"})
    emit("L3", "L3 负面基准：自由基样本外精度显著退化", bool(degraded),
         {"free_r2_train": free["r2_train"], "free_r2_test": free["r2_test"],
          "free_r2_drop": free["r2_train"] - free["r2_test"],
          "had_max_abs_test": had["max_abs_test"],
          "free_max_abs_test": free["max_abs_test"],
          "degrade_factor": degrade,
          "honest_note": "R² 不崩坏是真实结果；病态体现在绝对误差退化 + 系数伪值(L6)，"
                         "不是 R² 作弊能单独捕捉的。"})

    fig, ax = plt.subplots(figsize=(9, 4.5))
    ax.semilogy(np.sort(had["res_train"]), color="seagreen", label="HAD train")
    ax.semilogy(np.sort(had["res_test"]), color="darkgreen", ls="--", label="HAD test(extrap)")
    ax.semilogy(np.sort(free["res_train"]), color="indianred", label="Free train")
    ax.semilogy(np.sort(free["res_test"]), color="darkred", ls="--", label="Free test(extrap)")
    ax.set_xlabel("sample index (sorted)"); ax.set_ylabel("|residual|")
    ax.set_title("In-sample vs out-of-sample residuals")
    ax.legend(); ax.grid(alpha=0.3)
    plt.tight_layout()
    p = os.path.join(OUT, "level3_extrapolation_residuals.png")
    plt.savefig(p, dpi=110); plt.close()
    artifact("L3", p)


# ==========================================================================
# Level 4 — Symmetry / monodromy group constraints
# ==========================================================================
def level4():
    init_level("L4")
    from metric_reconstruct2 import monodromy_check
    mono = monodromy_check()
    ok = bool(mono["satisfied"]) and len(mono["violations"]) == 0
    emit("L4", "L4 单值群 T_∞ 量子对称性 n_{j,k}=n_{j,j-k}", ok,
         {"satisfied": mono["satisfied"], "checked_pairs": len(mono["checked_pairs"]),
          "violations": len(mono["violations"]),
          "monodromy_group": mono["monodromy_group"]},
         {"violation_list": mono["violations"], "note": mono["note"]})

    # For X18: placeholder verification of known symmetries of low-order instanton numbers within j+k<=7
    # The specific monodromy symmetry form of X18 is not implemented in this code; honestly marked as NOT_IMPLEMENTED
    RESULTS["L4"]["checks"].append({
        "name": "L4b X18 单值对称性", "status": "NOT_IMPLEMENTED",
        "metrics": {"reason": "X18(1,1,1,6,9) 的单值群作用未在本代码实现；"
                              "仅 X8 有明确 T_∞: (j,k)->(j,j-k)。不伪造 PASS。"},
        "detail": None,
    })

# ==========================================================================
# Level 5 — Convergence scan
# ==========================================================================
def level5():
    init_level("L5")
    import x18_exact as E

    Ns = [8, 9, 10, 11, 12, 13, 14]
    scan = []
    low_ref = None
    low_drift = 0
    for N in Ns:
        dmax = N - 3
        t = time.time()
        y = E.yukawa111(N)
        n = E.instantons_from_y111(y, dmax)
        n_int = sum(1 for v in n.values() if v.denominator == 1)
        # Integer deviation measured by Fraction denominator (exact): the count of values != 1
        non_int = len(n) - n_int
        # Order-by-order invariance of low orders (common region j+k<=5)
        low = {k: v for k, v in n.items() if sum(k) <= 5}
        if low_ref is None:
            low_ref = low
        else:
            for k, v in low.items():
                if low_ref.get(k) != v:
                    low_drift += 1
        scan.append({"N": N, "dmax": dmax, "num_instantons": len(n),
                     "num_exact_int": n_int, "num_non_int": non_int,
                     "elapsed_sec": round(time.time() - t, 3)})
    # Monotonicity: the detected instanton count increases monotonically with N; non-integers are always 0; no low-order drift
    counts = [s["num_instantons"] for s in scan]
    monotone = all(counts[i] <= counts[i + 1] for i in range(len(counts) - 1))
    no_nonint = all(s["num_non_int"] == 0 for s in scan)
    ok = monotone and no_nonint and low_drift == 0
    emit("L5", "L5 截断阶↑ 收敛扫描 (精确 Fraction)", ok,
         {"N_scan": Ns, "low_order_drift": low_drift,
          "monotone_counts": monotone, "all_exact_integer": no_nonint,
          "counts": counts}, {"scan": scan})

    fig, ax1 = plt.subplots(figsize=(9, 4.5))
    ax1.plot(Ns, [s["num_instantons"] for s in scan], "o-", color="steelblue",
             label="detected instantons")
    ax1.set_xlabel("truncation order N"); ax1.set_ylabel("count", color="steelblue")
    ax2 = ax1.twinx()
    ax2.plot(Ns, [s["num_non_int"] for s in scan], "s--", color="indianred",
             label="non-integer entries")
    ax2.set_ylabel("non-integer entries", color="indianred")
    ax1.set_title("Convergence scan: stable detection, integer deviation = 0")
    ax1.grid(alpha=0.3)
    plt.tight_layout()
    p = os.path.join(OUT, "level5_convergence_scan.png")
    plt.savefig(p, dpi=110); plt.close()
    artifact("L5", p)


# ==========================================================================
# Level 6 — Negative-control special checks
# ==========================================================================
def level6():
    init_level("L6")
    from cy_periods2 import prepare_instantons, eK_inv, polylog_series
    from symbolic_geometry2 import CrossFeatureLibrary, OMP2

    nd = prepare_instantons(dmax=3)

    def run(seed, hae):
        rng = np.random.default_rng(seed)
        t1 = rng.uniform(0, 1, 600) + 1j * rng.uniform(1.3, 2.6, 600)
        t2 = rng.uniform(0, 1, 600) + 1j * rng.uniform(1.3, 2.6, 600)
        lib = CrossFeatureLibrary(dmax=3, hae_blocks=hae, include_decoys=True)
        X, names, tags = lib.build(t1, t2)
        y = eK_inv(t1, t2, nd, dmax=3).ravel()
        fit = OMP2(max_terms=14).fit(X, y, names, tags)
        # Integer deviation is computed only for instanton-block coefficients: HAD mode = HAE[...]; classical-block (tree:) coefficients are inherently non-integer (32/3) and must be excluded.
        inst_coeffs = [float(c) for c, n in zip(fit.coeffs, fit.names) if n.startswith("HAE[")]
        if not inst_coeffs:  # free mode has no HAE blocks: use all non-tree terms
            inst_coeffs = [float(c) for c, n in zip(fit.coeffs, fit.names)
                           if not n.startswith(("y1", "y2"))]
        return dict(r2=fit.r2, coeffs=[float(c) for c in fit.coeffs],
                    names=list(fit.names), inst_coeffs=inst_coeffs,
                    max_coeff=max(abs(float(c)) for c in fit.coeffs),
                    integ_dev=max(abs(c - round(c)) for c in inst_coeffs))

    had = run(11, True)
    free = run(11, False)
    # Change the sampling set: coefficient jumps
    had2 = run(12, True)
    free2 = run(12, False)

    def coeff_jump(a, b):
        # Align by name and compare same-named terms; different names count as jumps
        da = dict(zip(a["names"], a["coeffs"]))
        db = dict(zip(b["names"], b["coeffs"]))
        common = set(da) & set(db)
        stable = sum(1 for n in common if abs(da[n] - db[n]) < 1e-4 * max(1, abs(da[n])))
        return {"common": len(common), "stable": stable,
                "changed": len(common) - stable,
                "frac_changed": (len(common) - stable) / max(1, len(common))}

    had_jump = coeff_jump(had, had2)
    free_jump = coeff_jump(free, free2)

    # HAE ratio check (free mode): Li3:uLi2 should deviate from 1/(2π) or the block should be broken apart
    with open("results2/negative_control.json") as fh:
        nc = json.load(fh)
    decoys_selected = [n for n in free["names"] if "decoy" in n or "Li1" in n or "sqrt" in n]
    # Criteria:
    #  1) Free-basis R² is also ≈1 (showing that high R² is insufficient)
    #  2) Free-basis coefficients are far from integers (large integ_dev)
    #  3) Free basis selects decoy terms
    #  4) Free-basis coefficients jump violently when the sampling set changes; HAD is stable
    c1 = free["r2"] > 1 - 1e-8
    c2 = free["integ_dev"] > 100 * had["integ_dev"]
    c3 = len(decoys_selected) > 0
    c4 = free_jump["frac_changed"] > had_jump["frac_changed"] + 0.1
    all_ok = c1 and c2 and c3 and c4
    emit("L6", "L6 自由基 SR 病理四联证据", all_ok,
         {"free_R2": free["r2"], "had_R2": had["r2"],
          "free_max_coeff": free["max_coeff"], "had_max_coeff": had["max_coeff"],
          "free_integ_dev": free["integ_dev"], "had_integ_dev": had["integ_dev"],
          "free_decoys_selected": decoys_selected,
          "had_coeff_jump_frac": had_jump["frac_changed"],
          "free_coeff_jump_frac": free_jump["frac_changed"],
          "criteria": {"high_R2": c1, "non_integer": c2, "decoys": c3, "unstable": c4}},
         {"negative_control_json": nc["conclusion"]})

    # Side-by-side comparison table (written into detail)
    rows = [
        {"metric": "R² (train)", "had": had["r2"], "free": free["r2"]},
        {"metric": "max |coeff|", "had": had["max_coeff"], "free": free["max_coeff"]},
        {"metric": "max integer deviation", "had": had["integ_dev"], "free": free["integ_dev"]},
        {"metric": "decoy terms selected", "had": 0, "free": len(decoys_selected)},
        {"metric": "coeff jump frac (resample)", "had": had_jump["frac_changed"],
         "free": free_jump["frac_changed"]},
    ]
    RESULTS["L6"]["checks"].append({
        "name": "L6 并排对比表 HAD-SR vs 自由基",
        "status": "PASS" if all_ok else "FAIL",
        "metrics": {"table": rows}, "detail": None,
    })

    fig, ax = plt.subplots(figsize=(9, 4.5))
    labels = ["R²", "max|coeff|\n(log10)", "int dev\n(log10)", "jump frac"]
    hadv = [had["r2"], math.log10(max(had["max_coeff"], 1)),
            math.log10(max(had["integ_dev"], 1e-18)), had_jump["frac_changed"]]
    freev = [free["r2"], math.log10(max(free["max_coeff"], 1)),
             math.log10(max(free["integ_dev"], 1e-18)), free_jump["frac_changed"]]
    x = np.arange(len(labels)); w = 0.35
    ax.bar(x - w/2, hadv, w, label="HAD-SR", color="seagreen")
    ax.bar(x + w/2, freev, w, label="Free-basis SR", color="indianred")
    ax.set_xticks(x); ax.set_xticklabels(labels); ax.legend()
    ax.set_title("Negative control: HAD-SR vs free-basis SR")
    plt.tight_layout()
    p = os.path.join(OUT, "level6_negative_control_compare.png")
    plt.savefig(p, dpi=110); plt.close()
    artifact("L6", p)


# ==========================================================================
# Level 7 — Cross-consistency (global lock)
# ==========================================================================
def level7():
    init_level("L7")
    dims = {}
    for L in ["L0", "L1", "L2", "L3", "L4", "L5", "L6"]:
        dims[L] = RESULTS[L]["status"]
    # count NOT_IMPLEMENTED items explicitly: they are not failures, but they are coverage gaps
    not_impl = []
    for L, payload in RESULTS.items():
        for c in payload["checks"]:
            if c["status"] == "NOT_IMPLEMENTED":
                not_impl.append({"level": L, "check": c["name"],
                                 "reason": (c.get("metrics") or {}).get("reason")})
    hard = [L for L in ["L0", "L1", "L2", "L3", "L5", "L6"] if dims[L] == "FAIL"]
    soft = [L for L in ["L4"] if dims[L] == "FAIL"]
    global_ok = len(hard) == 0 and len(soft) == 0
    emit("L7", "L7 全局交叉一致性 (整数性 ∧ 锚定 ∧ 外推 ∧ 对称 ∧ 收敛 ∧ 对照)", global_ok,
         {"dimension_status": dims, "hard_failures": hard, "soft_failures": soft,
          "global_trustworthy": global_ok,
          "levels_passed": sum(1 for L in dims if dims[L] == "PASS"),
          "levels_total": len(dims),
          "not_implemented_count": len(not_impl),
          "not_implemented": not_impl,
          "coverage_statement": f"{sum(1 for L in dims if dims[L] == 'PASS')}/{len(dims)} levels PASS on "
                               f"implemented dimensions; {len(not_impl)} check(s) are NOT_IMPLEMENTED and are "
                               f"excluded from the numerator (they are coverage gaps, not passes)."},
         {"rule": "仅当已实现的全部维度同时 PASS 才判定可信; 任一高层失败 -> 结果存疑; "
                  "NOT_IMPLEMENTED 项不计入 PASS 分母, 但必须在覆盖声明中显式列出."})


# ==========================================================================
# Report generation
# ==========================================================================
def write_reports():
    ts = time.strftime("%Y-%m-%d %H:%M:%S")
    overall = all(RESULTS[L]["status"] == "PASS" for L in RESULTS)

    # JSON machine evidence
    with open(os.path.join(OUT, "verification_report.json"), "w") as fh:
        json.dump({"generated_at": ts, "overall_status": "PASS" if overall else "FAIL",
                   "levels": RESULTS}, fh, indent=2, ensure_ascii=False)

    # Markdown human-readable report
    lines = ["# HAD-SR / X18 瞬子重构 8 层校验报告", "",
             f"> 生成时间: {ts}  ",
             f"> 全局判定: **{'PASS — 全部维度同时通过，重构可信' if overall else 'FAIL — 存在未通过维度，结果存疑'}**", "",
             "## 判定总表", "",
             "| 层 | 主题 | 状态 | 检查项 |", "|---|---|---|---|"]
    for L in ["L0", "L1", "L2", "L3", "L4", "L5", "L6", "L7"]:
        r = RESULTS[L]
        npass = sum(1 for c in r["checks"] if c["status"] == "PASS")
        lines.append(f"| {L} | {r['title']} | **{r['status']}** | {npass}/{len(r['checks'])} |")
    lines += ["", "## 逐层明细", ""]

    # Full L1 integrality table
    l1 = RESULTS["L1"]
    for c in l1["checks"]:
        lines.append(f"### L1 · {c['name']} — {c['status']}")
        m = c["metrics"]
        if "total" in m:
            lines.append(f"- 总数 {m.get('total')}，通过 {m.get('passed')}，离群 {m.get('outliers')}")
        if "eps_low_EPS1" in m:
            lines.append(f"- 阈值: 低阶 ε1={m.get('eps_low_EPS1')}，高阶 ε2={m.get('eps_high_EPS2')}，硬上限 {m.get('hard_cap')}")
        if m.get("max_abs_dev") is not None and m.get("max_rel_dev") is not None:
            lines.append(f"- 最大绝对偏差 {m['max_abs_dev']:.3e}，最大相对偏差 {m['max_rel_dev']:.3e}")
        if "had_max_abs_dev" in m:
            lines.append(f"- HAD 最大偏差 {m['had_max_abs_dev']:.3e} vs 自由基中位数 {m['free_median_abs_dev']:.3f}")
        if c["detail"] and "table" in c["detail"]:
            lines += ["", "| β=(j,k) | n̂ | 最近整数 | |偏差| | 相对偏差 | exact分母 | PASS |",
                      "|---|---|---|---|---|---|---|"]
            for r in c["detail"]["table"]:
                den = r["exact_denominator"]
                lines.append(f"| ({r['j']},{r['k']}) | {r['n_hat']:.6g} | {r['nearest_int']} | "
                             f"{r['abs_dev']:.2e} | {r['rel_dev']:.2e} | {den} | {'✓' if r['pass'] else '✗'} |")
        lines.append("")

    # Details of the remaining levels
    for L in ["L0", "L2", "L3", "L4", "L5", "L6", "L7"]:
        r = RESULTS[L]
        lines.append(f"## {L} · {r['title']} — {r['status']}")
        for c in r["checks"]:
            lines.append(f"### {c['name']} — {c['status']}")
            if c["metrics"]:
                lines.append("```json")
                lines.append(json.dumps(c["metrics"], ensure_ascii=False, indent=2)[:2000])
                lines.append("```")
            if c["detail"]:
                lines.append("```json")
                lines.append(json.dumps(c["detail"], ensure_ascii=False, indent=2)[:2000])
                lines.append("```")
        if r["artifacts"]:
            lines.append(f"图: {', '.join(r['artifacts'])}")
        lines.append("")

    lines += ["## 诚实边界与局限", "",
              "1. **真值来源非独立实验**：L2 低阶锚点是 CFKMP 1994 Table 7.1 文献值；"
              "L2/L3/L4 的“正向真值”来自同一套 CFKMP/GKZ 数据。它们证明的是"
              "“本流水线 = 文献/正向计算”，不是“文献值物理正确”。",
              "2. **最强内在检验是整数性**：L1 中 Fraction 分母==1 是构造性证明"
              "（零浮点、无舍入），比 |n−round(n)|<tol 的浮点证据强得多。",
              "3. **引擎语义未完全形式化**：本套件证明代码自洽与数据一致，"
              "未在 Coq/Lean 中从定义多项式证明整个推导链。T1–T4 系数"
              "由 CFKMP 原文转写并经 sympy 交叉核对。",
              "4. **X18 单值对称性 (L4b) 未实现**：仅 X8 有明确 T_∞ 对称；"
              "不伪造 PASS，标记为 NOT_IMPLEMENTED。",
              "5. **“新数”是 new enumeration 而非新物理原理**：38 个新数"
              "（8≤j+k≤11）是文献空白区的新枚举，方法为已有 GKZ/Yukawa/Möbius 框架的形式化实现。",
              ""]
    with open(os.path.join(OUT, "VERIFICATION_REPORT.md"), "w") as fh:
        fh.write("\n".join(lines))
    print(f"\n{'='*64}")
    print(f"OVERALL: {'PASS' if overall else 'FAIL'}")
    print(f"报告: {OUT}/VERIFICATION_REPORT.md")
    print(f"证据: {OUT}/verification_report.json")


# ==========================================================================
# main
# ==========================================================================
def main():
    t0 = time.time()
    print("HAD-SR / X18 8 层校验套件 开始\n")
    levels = [
        ("L0", level0), ("L1", level1), ("L2", level2), ("L3", level3),
        ("L4", level4), ("L5", level5), ("L6", level6), ("L7", level7),
    ]
    for L, fn in levels:
        try:
            print(f"--- {L}: {LEVEL_TITLES[L]} ---")
            fn()
            print(f"    => {RESULTS[L]['status']}")
        except Exception as e:
            # An exception in one level does not abort the global run: mark as FAIL and record the traceback
            if L not in RESULTS:
                init_level(L)
            RESULTS[L]["status"] = "FAIL"
            RESULTS[L]["checks"].append({
                "name": f"{L} 运行异常", "status": "FAIL",
                "metrics": {"error": str(e), "traceback": traceback.format_exc()[-1500:]},
                "detail": None,
            })
            print(f"    => FAIL (exception: {e})")
    write_reports()
    print(f"总耗时 {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
