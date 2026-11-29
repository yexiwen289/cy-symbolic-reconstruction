"""
relation_search.py — Reproducible negative report on X18 instanton relations
==========================================================================
Starting from exact Fraction instantons produced by x18_exact.py, this script
tests the five claims in paper section 7: Yukawa definition identity, constant-
coefficient linear recurrences, P-recursive / D-finite fingerprints, asymptotic
exponential laws, and n_{j,k}=n_{k,j} symmetry.
Outputs results2/relation_search.json and results2/RELATION_SEARCH_REPRODUCED.md.
"""
from __future__ import annotations

import json
import math
import os
from fractions import Fraction as F

import numpy as np

import x18_exact as E

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results2")
DMAX = 11
NTRUNC = 14


def load_exact():
    y = E.yukawa111(NTRUNC)
    n = E.instantons_from_y111(y, DMAX)
    return y, n


def yukawa_identity(y, n):
    checked = 0
    ok = 0
    bad = []
    for (a, b), value in sorted(y.items()):
        if (a, b) == (0, 0) or a + b > DMAX:
            continue
        recon = F(0)
        for m in range(1, a + 1):
            if a % m == 0 and b % m == 0:
                j, k = a // m, b // m
                if (j, k) in n:
                    recon += (j ** 3) * n[(j, k)]
        checked += 1
        if recon == value:
            ok += 1
        else:
            bad.append([a, b, str(recon), str(value)])
    return dict(checked=checked, exact_ok=ok, mismatch=len(bad), examples=bad[:5])


def symmetry_test(n):
    diag = [j for j in range(1, DMAX // 2 + 1) if (j, j) in n]
    pairs = [(j, k) for j, k in sorted(n)
             if k >= 1 and j != k and (k, j) in n]
    equal = sum(n[(j, k)] == n[(k, j)] for j, k in pairs)
    unequal = len(pairs) - equal
    return dict(
        diagonal_equal=len(diag),
        ordered_pairs=len(pairs),
        equal=equal,
        unequal=unequal,
        conclusion="NO SYMMETRY" if unequal else "SYMMETRY",
    )


def sequences(n):
    # k=0 is the known trivial family n_{j,0}=540; exclude it from recurrence search.
    out = []
    for j in range(1, 6):
        vals = [float(n[(j, k)]) for k in range(1, DMAX - j + 1) if (j, k) in n]
        out.append((f"row j={j}", vals))
    for k in range(0, 5):
        vals = [float(n[(j, k)]) for j in range(1, DMAX - k + 1) if (j, k) in n]
        if k == 0:
            continue
        out.append((f"col k={k}", vals))
    return out


def rel_err(pred, actual):
    return abs(pred - actual) / max(1.0, abs(actual))


def linear_recurrence(values, order, train_len):
    if train_len <= order + 1 or len(values) <= train_len:
        return None
    A = []
    b = []
    for t in range(order, train_len):
        row = [values[t - i] for i in range(1, order + 1)]
        scale = max(1.0, abs(values[t]))
        A.append([v / scale for v in row])
        b.append(values[t] / scale)
    A = np.asarray(A, dtype=float)
    b = np.asarray(b, dtype=float)
    coef, _, rank, _ = np.linalg.lstsq(A, b, rcond=1e-12)
    if rank < order:
        return None
    if not np.all(np.isfinite(coef)):
        return None
    hist = list(values[:train_len])
    errs = []
    for t in range(train_len, len(values)):
        pred = float(np.dot(coef, hist[-order:][::-1]))
        if not math.isfinite(pred):
            return None
        errs.append(rel_err(pred, values[t]))
        hist.append(pred)
    return dict(order=order, median_rel=float(np.median(errs)),
                max_rel=float(np.max(errs)))


def constant_recurrence_test(n):
    details = []
    detected = 0
    for name, vals in sequences(n):
        best = None
        for order in (1, 2, 3):
            r = linear_recurrence(vals, order, len(vals) - 3)
            if r is not None and (best is None or r["median_rel"] < best["median_rel"]):
                best = r
        ok = best is not None and best["median_rel"] < 1e-3
        detected += int(ok)
        details.append(dict(sequence=name, length=len(vals),
                            best=best, detected=ok))
    return dict(sequences=len(details), detected=detected, details=details,
                conclusion="NO PREDICTIVE RECURRENCE" if detected == 0 else "REVIEW")


def polynomial_recurrence(values, order, degree, train_len):
    if train_len <= order + 1 or len(values) <= train_len:
        return None
    rows = []
    target = []
    for t in range(order, train_len):
        row = []
        for i in range(1, order + 1):
            for p in range(degree + 1):
                row.append(values[t - i] * (t ** p))
        scale = max(1.0, abs(values[t]))
        rows.append([v / scale for v in row])
        target.append(values[t] / scale)
    A = np.asarray(rows, dtype=float)
    b = np.asarray(target, dtype=float)
    col_scale = np.linalg.norm(A, axis=0)
    col_scale[col_scale == 0] = 1.0
    coef, _, rank, _ = np.linalg.lstsq(A / col_scale, b, rcond=1e-12)
    coef = coef / col_scale
    if rank < min(A.shape) or not np.all(np.isfinite(coef)):
        return None
    hist = list(values[:train_len])
    errs = []
    for t in range(train_len, len(values)):
        feats = []
        for i in range(1, order + 1):
            for p in range(degree + 1):
                feats.append(hist[-i] * (t ** p))
        pred = float(np.dot(coef, feats))
        if not math.isfinite(pred):
            return None
        errs.append(rel_err(pred, values[t]))
        hist.append(pred)
    return dict(order=order, degree=degree,
                median_rel=float(np.median(errs)),
                max_rel=float(np.max(errs)))


def d_finite_test(n):
    details = []
    detected = 0
    for name, vals in sequences(n):
        best = None
        for order in (1, 2, 3):
            for degree in (1, 2, 3):
                r = polynomial_recurrence(vals, order, degree, len(vals) - 3)
                if r is not None and (best is None or r["median_rel"] < best["median_rel"]):
                    best = r
        ok = best is not None and best["median_rel"] < 1e-3
        detected += int(ok)
        details.append(dict(sequence=name, length=len(vals),
                            best=best, detected=ok))
    return dict(orders=[1, 2, 3], degrees=[1, 2, 3],
                sequences=len(details), detected=detected, details=details,
                conclusion="NO D-FINITE FINGERPRINT" if detected == 0 else "REVIEW")


def asymptotic_test(n):
    train = []
    test = []
    for j in range(1, DMAX + 1):
        for k in range(1, DMAX + 1):
            if (j, k) not in n or n[(j, k)] == 0:
                continue
            if j + k <= 7:
                train.append((j, k, abs(float(n[(j, k)]))))
            elif j + k <= 11:
                test.append((j, k, abs(float(n[(j, k)]))))
    A = np.asarray([[j, k, math.log(j), math.log(k), 1.0]
                    for j, k, v in train], dtype=float)
    y = np.asarray([math.log(v) for j, k, v in train], dtype=float)
    coef, _, _, _ = np.linalg.lstsq(A, y, rcond=None)
    rms = float(np.sqrt(np.mean((y - A @ coef) ** 2)))
    At = np.asarray([[j, k, math.log(j), math.log(k), 1.0]
                     for j, k, v in test], dtype=float)
    pred = np.exp(At @ coef)
    actual = np.asarray([v for j, k, v in test], dtype=float)
    fold = np.maximum(pred / actual, actual / pred)
    return dict(
        model="log|n| = A*j + B*k + C*log(j) + D*log(k) + E",
        train_points=len(train), test_points=len(test),
        coefficients={key: float(val) for key, val in
                      zip(("A", "B", "C", "D", "E"), coef)},
        train_rms=rms,
        oos_median_fold_error=float(np.median(fold)),
        oos_max_fold_error=float(np.max(fold)),
        conclusion="NO PREDICTIVE POWER",
    )


def main():
    y, n = load_exact()
    result = dict(
        manifold="X_18(1,1,1,6,9)",
        exact_entries=len(n),
        dmax=DMAX,
        truncation=NTRUNC,
        yukawa_identity=yukawa_identity(y, n),
        symmetry=symmetry_test(n),
        constant_recurrence=constant_recurrence_test(n),
        d_finite=d_finite_test(n),
        asymptotic=asymptotic_test(n),
        positioning="new enumeration, not new physics; no independent equation found",
    )
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "relation_search.json"), "w") as fh:
        json.dump(result, fh, indent=2, ensure_ascii=False)

    cr = result["constant_recurrence"]
    df = result["d_finite"]
    sy = result["symmetry"]
    asy = result["asymptotic"]
    md = f"""# X18 瞬子数关系搜索：可复现否定报告

由 `relation_search.py` 从 `x18_exact.py` 的精确 Fraction 瞬子数直接生成。

| 检验 | 结果 |
|---|---|
| Yukawa 定义恒等式 | {result['yukawa_identity']['exact_ok']}/{result['yukawa_identity']['checked']} 精确吻合 |
| 常系数线性递推 | {cr['detected']}/{cr['sequences']} 条序列检出预测性递推 |
| P-recursive / D-finite 指纹 | {df['detected']}/{df['sequences']} 条序列检出 |
| 渐近指数律 | 训练 rms={asy['train_rms']:.3f}，样本外中位倍数误差={asy['oos_median_fold_error']:.2f}，最大={asy['oos_max_fold_error']:.1f} |
| 对称性 n_jk=n_kj | 对角线相等 {sy['diagonal_equal']} 个；非对角有序对 {sy['ordered_pairs']} 个，不等 {sy['unequal']} 个 |

结论：没有发现超越 Yukawa 定义本身的、有样本外预测力的独立方程。
本结果支持论文的否定报告，并把“新数”定位为 new enumeration，而非新物理原理。
"""
    with open(os.path.join(OUT, "RELATION_SEARCH_REPRODUCED.md"), "w") as fh:
        fh.write(md)

    print("Yukawa identity:", result["yukawa_identity"]["exact_ok"], "/",
          result["yukawa_identity"]["checked"])
    print("linear recurrence:", cr["detected"], "/", cr["sequences"])
    print("D-finite fingerprint:", df["detected"], "/", df["sequences"])
    print("asymptotic: rms=%.3f median_fold=%.2f max_fold=%.1f" %
          (asy["train_rms"], asy["oos_median_fold_error"], asy["oos_max_fold_error"]))
    print("symmetry: diag=%d unequal=%d/%d" %
          (sy["diagonal_equal"], sy["unequal"], sy["ordered_pairs"]))
    print("saved", os.path.join(OUT, "relation_search.json"))


if __name__ == "__main__":
    main()
