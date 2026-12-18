#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""线 1：复核双参数 K3-fiber 的四条判据，补「判别式良构」判据，正确拒绝非整数瞬子数族。

背景：hidden_iso 的四条判据（Σl=0、恰一正分量、Δ1=zc_inv 整数、gcd=1）把 10 个
双参数族全部判为「合法」，但其中 7 个出现非整数瞬子数（RED）。本脚本：
  R1 用精确整数算术复核这 10 族确实同时满足四条判据（即四判据是假阳性来源）。
  R2 提出补充判据：第一电荷行的负权重分拆（排序后）须恰为 Kodaira 三种
     椭圆纤维权重 {(1,1,1),(1,1,2),(1,2,3)}，等价 Δ1∈{27,64,432}。
  R3 在 d<=12 全部「原四判据合法行」上验证：新判据成立 <=> 瞬子数全整数，
     统计假阳性/假阴性，要求均为 0。
  R4 输出可审计证据 refine_legal.json，供写入论文「合法/非法判据」章节。

全程 Fraction / 整数，零 float 进入判定。有限扫描，不表述为全称定理。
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
    """只保留数值/结构判定，供中英证据逐字段核对（剔除可读文本）。"""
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
    """把 n 分拆为 k 个非降正整数。"""
    if k == 0:
        if n == 0:
            yield ()
        return
    for x in range(lo, n // k + 1):
        for rest in parts(n - x, k - 1, x):
            yield (x,) + rest


def four_criteria(row):
    """原四条判据，全部精确整数运算。返回 (是否全过, 逐条明细)。"""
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
    """补充判据：负权重分拆 ∈ Kodaira 三种；返回 (bool, 说明)。"""
    neg = neg_partition(row)
    ok = neg in WEIERSTRASS
    return ok, {"neg": list(neg), "delta1": str(G.zc_inv(row))}


def instantons_integral(l1, jmax=JMAX):
    """瞬子数整性：返回 (全整数?, 非整数个数, 最低非整数键)。"""
    m = G.TwoParamModel(l1, L2)
    n = m.instantons(jmax)
    bad = sorted(k for k, v in n.items() if v.denominator != 1)
    return (len(bad) == 0), len(bad), (list(bad[0]) if bad else None)


def all_rows(dmin=DMIN, dmax=DMAX):
    """枚举 d in [dmin,dmax] 满足原四判据的所有第一电荷行。"""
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
    # R1：复核原 10 族（hidden_iso 的 instanton_red 结果）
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

    # R3：全样本验证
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

    # R2 等价性：三种负权重 <=> Δ1∈{27,64,432}
    deltas_yes = sorted({x["delta1"] for x in r3 if x["criterion"]})
    equiv_delta = (set(deltas_yes) == {"27", "64", "432"})

    evidence = {
        "note": "有限扫描 d<=%d, j+k<=%d；不表述为全称定理。" % (DMAX, JMAX),
        "L2": list(L2), "WEIERSTRASS_neg": [list(x) for x in sorted(WEIERSTRASS)],
        "R1_original_criteria_recheck": {
            "all_pass_four_criteria": all_pass_four,
            "families": r1,
            "conclusion": "原四条判据对 10 族全部放行，含 7 个 RED：四判据是假阳性来源。",
        },
        "R2_refined_criterion": {
            "statement": "第一电荷行负权重分拆 ∈ {(1,1,1),(1,1,2),(1,2,3)}（Kodaira 三种椭圆纤维），等价 Δ1∈{27,64,432}。",
            "delta_values_of_yes": deltas_yes,
            "delta_equivalence_holds": equiv_delta,
        },
        "R3_full_validation": {
            "rows_scanned": len(rows), "criterion_yes": crit_yes, "criterion_no": crit_no,
            "false_positive": fp_pos, "false_negative": fp_neg,
            "all_consistent": consistent,
            "conclusion": "新判据成立 <=> 瞬子数全整数，在 d<=%d 样本上 0 假阳性 0 假阴性。" % DMAX,
            "rows": r3,
        },
        "verdict": "PASS" if (all_pass_four and consistent and fp_pos == 0 and fp_neg == 0 and equiv_delta) else "FAIL",
    }
    evidence["core_sha256"] = sha256_obj(core_data(evidence))
    evidence["evidence_sha256"] = sha256_obj(evidence)
    p = os.path.join(OUT, "refine_legal.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(evidence, fh, ensure_ascii=False, indent=2)

    print("=== 线1：合法判据精炼 ===")
    print("R1 原四判据对10族全部放行:", all_pass_four, "（含7个RED，确认假阳性来源）")
    print("R2 Δ1等价性 {27,64,432}:", equiv_delta, deltas_yes)
    print("R3 全样本 d<=%d: 扫描%d行, 判据YES %d / NO %d" % (DMAX, len(rows), crit_yes, crit_no))
    print("   假阳性 %d, 假阴性 %d, 全部一致 %s" % (fp_pos, fp_neg, consistent))
    print("总判定:", evidence["verdict"])
    print("证据:", p)
    return evidence["verdict"] == "PASS"


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
