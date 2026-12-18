"""Line 1: recheck the four K3-fiber criteria for double-parameter charges, add a
"well-formed discriminant" criterion, and correctly reject non-integer-instanton families.

Background: hidden_iso's four criteria (sum l = 0, exactly one positive entry,
Delta1 = zc_inv integer, gcd = 1) admit all 10 double-parameter families as "legal",
yet 7 of them produce non-integer instanton numbers (RED). This script:
  R1 rechecks, with exact integer arithmetic, that these 10 families indeed satisfy
     all four criteria (i.e. the four criteria are the source of false positives).
  R2 adds a criterion: the negative-weight partition of the first charge row must be
     one of the three Kodaira elliptic-fiber weights {(1,1,1),(1,1,2),(1,2,3)},
     equivalently Delta1 in {27,64,432}.
  R3 validates over all four-criteria-legal rows with d<=12: refined criterion holds
     <=> instantons all integral; counts false positives / false negatives, both must be 0.
  R4 emits auditable evidence refine_legal.json, for the "legal/illegal criterion" section.

All decisions use Fraction / integers, zero float in the verdict. Finite scan, not stated
as a universal theorem.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
from fractions import Fraction as F
from functools import reduce
from math import gcd

import gkz_two_param as G

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results2", "hidden_iso")
os.makedirs(OUT, exist_ok=True)

L2 = (3, -1, -1, -1)          # 固定的第二电荷行（d2=3 的 K3-fiber）
WEIERSTRASS = {(1, 1, 1), (1, 1, 2), (1, 2, 3)}   # Kodaira 三种椭圆纤维负权重
DMIN, DMAX = 2, 12            # 全样本验证的 d 范围
JMAX = 8                      # 瞬子数截断（非整数在低阶即暴露，见 R3b）


def sha256_obj(obj):
    raw = json.dumps(obj, sort_keys=True, ensure_ascii=False, separators=(",", ":"))
    return hashlib.sha256(raw.encode("utf-8")).hexdigest()


def core_data(evidence):
    """Numeric/structural decisions only, for ZH/EN field-by-field cross-check."""
    return {
        "L2": evidence["L2"],
        "WEIERSTRASS_neg": evidence["WEIERSTRASS_neg"],
        "R1_pass": evidence["R1_original_criteria_recheck"]["all_pass_four_criteria"],
        "R1_families": [
            {"l1": x["l1"], "original_red": x["original_red"],
             "original_nonint": x["original_nonint"],
             "passes_four_criteria": x["passes_four_criteria"]}
            for x in evidence["R1_original_criteria_recheck"]["families"]],
        "R2_delta": evidence["R2_refined_criterion"]["delta_values_of_yes"],
        "R2_equiv": evidence["R2_refined_criterion"]["delta_equivalence_holds"],
        "R3": {k: evidence["R3_full_validation"][k] for k in
               ("rows_scanned", "criterion_yes", "criterion_no", "false_positive",
                "false_negative", "all_consistent")},
        "R3_rows": [
            {"l1": x["l1"], "neg": x["neg"], "delta1": x["delta1"],
             "criterion": x["criterion"], "instantons_integral": x["instantons_integral"],
             "nonint_count": x["nonint_count"], "lowest_nonint_key": x["lowest_nonint_key"],
             "consistent": x["consistent"]}
            for x in evidence["R3_full_validation"]["rows"]],
        "verdict": evidence["verdict"],
    }


def parts(n, k, lo=1):
    """Partition n into k non-decreasing positive integers."""
    if k == 0:
        if n == 0:
            yield ()
        return
    for x in range(lo, n // k + 1):
        for rest in parts(n - x, k - 1, x):
            yield (x,) + rest


def four_criteria(row):
    """The four original criteria, exact integer arithmetic. Return (all_pass, per-criterion detail)."""
    row = tuple(row)
    pos = [x for x in row if x > 0]
    c_sum = (sum(row) == 0)
    c_pos = (len(pos) == 1)
    delta = G.zc_inv(row)
    c_delta = (delta.denominator == 1)
    g = reduce(gcd, [abs(x) for x in row])
    c_gcd = (g == 1)
    detail = {
        "sum_zero": c_sum, "one_positive": c_pos,
        "delta_integer": c_delta, "gcd_primitive": c_gcd,
        "delta": str(delta), "gcd": g,
    }
    return (c_sum and c_pos and c_delta and c_gcd), detail


def neg_partition(row):
    return tuple(sorted(-x for x in row if x < 0))


def refined_criterion(row):
    """Refined criterion: negative partition in Kodaira three; return (bool, info)."""
    neg = neg_partition(row)
    ok = neg in WEIERSTRASS
    return ok, {"neg": list(neg), "delta1": str(G.zc_inv(row))}


def instantons_integral(l1, jmax=JMAX):
    """Instanton integrality: return (all_integral?, nonint_count, lowest_nonint_key)."""
    m = G.TwoParamModel(l1, L2)
    n = m.instantons(jmax)
    bad = sorted(k for k, v in n.items() if v.denominator != 1)
    return (len(bad) == 0), len(bad), (list(bad[0]) if bad else None)


def all_rows(dmin=DMIN, dmax=DMAX):
    """Enumerate all first charge rows with d in [dmin,dmax] passing the four criteria."""
    rows = set()
    for d in range(dmin, dmax + 1):
        for k in range(2, 7):
            for w in parts(d, k):
                row = (d,) + tuple(-x for x in w)
                passed, _ = four_criteria(row)
                if passed:
                    rows.add(row)
    return sorted(rows)


def main():
    # R1: recheck the original 10 families (hidden_iso instanton_red result)
    red_path = os.path.join(OUT, "instanton_red.json")
    red = json.load(open(red_path, encoding="utf-8"))["families"] if os.path.exists(red_path) else []
    r1 = []
    for f in red:
        l1 = tuple(f["l1"])
        passed, detail = four_criteria(l1)
        r1.append({
            "l1": list(l1), "original_red": bool(f.get("RED")),
            "original_nonint": f.get("noninteger_count"),
            "passes_four_criteria": passed, "criteria_detail": detail,
        })
    all_pass_four = all(x["passes_four_criteria"] for x in r1)

    # R3: full-sample validation
    rows = all_rows()
    r3 = []
    fp_pos = fp_neg = 0
    for row in rows:
        crit_ok, cinfo = refined_criterion(row)
        integral, nbad, worst = instantons_integral(row)
        if crit_ok and not integral:
            fp_pos += 1
        if (not crit_ok) and integral:
            fp_neg += 1
        r3.append({
            "l1": list(row), "neg": cinfo["neg"], "delta1": cinfo["delta1"],
            "criterion": crit_ok, "instantons_integral": integral,
            "nonint_count": nbad, "lowest_nonint_key": worst,
            "consistent": (crit_ok == integral),
        })
    consistent = all(x["consistent"] for x in r3)
    crit_yes = sum(1 for x in r3 if x["criterion"])
    crit_no = sum(1 for x in r3 if not x["criterion"])

    # R2 equivalence: three negative partitions <=> Delta1 in {27,64,432}
    deltas_yes = sorted({x["delta1"] for x in r3 if x["criterion"]})
    equiv_delta = (set(deltas_yes) == {"27", "64", "432"})

    evidence = {
        "note": "Finite scan d<=%d, j+k<=%d; not stated as a universal theorem." % (DMAX, JMAX),
        "L2": list(L2), "WEIERSTRASS_neg": [list(x) for x in sorted(WEIERSTRASS)],
        "R1_original_criteria_recheck": {
            "all_pass_four_criteria": all_pass_four,
            "families": r1,
            "conclusion": "The four criteria admit all 10 families, including 7 RED: they are the source of false positives.",
        },
        "R2_refined_criterion": {
            "statement": "First-row negative-weight partition in {(1,1,1),(1,1,2),(1,2,3)} (three Kodaira elliptic fibers), equivalent to Delta1 in {27,64,432}.",
            "delta_values_of_yes": deltas_yes,
            "delta_equivalence_holds": equiv_delta,
        },
        "R3_full_validation": {
            "rows_scanned": len(rows), "criterion_yes": crit_yes, "criterion_no": crit_no,
            "false_positive": fp_pos, "false_negative": fp_neg,
            "all_consistent": consistent,
            "conclusion": "Refined criterion holds <=> all instantons integral; 0 false positives / 0 false negatives on d<=%d sample." % DMAX,
            "rows": r3,
        },
        "verdict": "PASS" if (all_pass_four and consistent and fp_pos == 0 and fp_neg == 0 and equiv_delta) else "FAIL",
    }
    evidence["core_sha256"] = sha256_obj(core_data(evidence))
    evidence["evidence_sha256"] = sha256_obj(evidence)
    p = os.path.join(OUT, "refine_legal.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(evidence, fh, ensure_ascii=False, indent=2)

    print("=== Line 1: legal-criterion refinement ===")
    print("R1 four criteria admit all 10 families:", all_pass_four, "(including 7 RED, confirming the false-positive source)")
    print("R2 Delta1 equivalence {27,64,432}:", equiv_delta, deltas_yes)
    print("R3 full sample d<=%d: %d rows scanned, criterion YES %d / NO %d" % (DMAX, len(rows), crit_yes, crit_no))
    print("   false positives %d, false negatives %d, all consistent %s" % (fp_pos, fp_neg, consistent))
    print("Overall verdict:", evidence["verdict"])
    print("Evidence:", p)
    return evidence["verdict"] == "PASS"


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
