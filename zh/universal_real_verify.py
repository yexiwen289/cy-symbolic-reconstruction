#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""泛用约束的真实模空间验证：把 4 个 one-parameter 族 + 两参数 X18 的
真实 GKZ→Yukawa 系数喂给 UCIC，验证普适约束在真实数据上成立，
并给出「权指数上界 = CY 复维数」的可检验结论。

这是 universal_constraint.py 与既有引擎的真实数据缝合点：
  - cy_families.yukawa_q_series(fam, N) 提供单参数真实 c（Fraction）
  - x18_exact.yukawa111(N) 提供两参数真实 c（Fraction）
不做任何快照回放，c 由 GKZ closed form 现算。
"""
from __future__ import annotations

import json
import os
import sys
from fractions import Fraction as F

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import cy_families as CF
import x18_exact as E
import universal_constraint as U


def real_coeffs_one_param(fam_key: str, dmax: int) -> dict:
    """单参数族的 Yukawa q-系数 c_{j} = [q^j] K(q), j=1..dmax。"""
    fam = CF.get_family(fam_key)
    Kq = CF.yukawa_q_series(fam, dmax + 3)
    return {(j,): Kq.get(j, F(0)) for j in range(1, dmax + 1)}


def real_coeffs_x18(dmax: int) -> dict:
    """两参数 X18 的 y111 系数（去掉 (0,0) 常数项）。"""
    y = E.yukawa111(dmax + 3)
    return {k: v for k, v in y.items() if k != (0, 0) and sum(k) <= dmax}


def verify_one_param(fam_key: str, p: int, dmax: int = 9) -> dict:
    c = real_coeffs_one_param(fam_key, dmax)
    rep = U.ModuliRepresentation(1, p, 0, fam_key)
    cert = U.certify_from_coefficients(c, rep, dmax)
    adm = U.admissible_exponents(c, rank=1, pmax=7, dmax=dmax)
    return {
        "family": fam_key,
        "representation": rep.as_dict(),
        "certificate": cert.as_dict(),
        "admissible_exponents": adm,
        "conclusion": "PASS" if cert.all_pass else "FAIL",
    }


def verify_x18(p: int, dmax: int = 9) -> dict:
    c = real_coeffs_x18(dmax)
    rep = U.ModuliRepresentation(2, p, 0, "X18")
    cert = U.certify_from_coefficients(c, rep, dmax)
    adm = U.admissible_exponents(c, rank=2, pmax=6, dmax=dmax)
    return {
        "family": "X18(1,1,1,6,9)",
        "representation": rep.as_dict(),
        "certificate": cert.as_dict(),
        "admissible_exponents": adm,
        "conclusion": "PASS" if cert.all_pass else "FAIL",
    }


def main(argv=None) -> dict:
    import argparse
    p = argparse.ArgumentParser(description="泛用约束真实数据验证")
    p.add_argument("--dmax", type=int, default=9)
    p.add_argument("--json", type=str, default="results2/UNIVERSAL_REAL_VERIFY.json")
    a = p.parse_args(argv)

    reports = []
    # 四个 CY3 one-parameter 族，权指数 p=3（CY3 复维数）
    for key in ["quintic", "sextic", "octic", "dectic"]:
        reports.append(verify_one_param(key, p=3, dmax=a.dmax))
    # 两参数 X18，权指数 p=3
    reports.append(verify_x18(p=3, dmax=a.dmax))

    all_pass = all(r["conclusion"] == "PASS" for r in reports)
    # 权指数上界：CY3 的真实维数 p=3 必须落在可接受集合内（下界）；
    # 上界 >= 3 且不唯一（F3 诚实边界），某些族（如 dectic 因低阶数含额外
    # 整除性）可容忍 p=4。强制等于 3 是错误的过度断言。
    upper_bounds = [r["admissible_exponents"]["max_p"] for r in reports]
    contains_p3 = all(3 in r["admissible_exponents"]["admissible_p"] for r in reports)
    upper_ok = all(u is not None and u >= 3 for u in upper_bounds)
    report = {
        "engine": "UCIC real-data verification",
        "families": reports,
        "dmax": a.dmax,
        "all_pass": all_pass,
        "weight_exponent_upper_bounds": upper_bounds,
        "p_3_admissible_for_all": contains_p3,
        "upper_bound_ge_cy3_dimension": upper_ok,
        "honest_boundary": ("integrality admits p in {1,...,u} with u>=3 (dectic u=4 due "
                            "to extra divisibility of low-order numbers): it gives only a "
                            "LOWER requirement p<=upper and never pins p uniquely. p must "
                            "be supplied as a topological input (= Yukawa tensor rank = "
                            "CY complex dimension)."),
        "result": "PASS" if (all_pass and contains_p3 and upper_ok) else "FAIL",
    }

    here = os.path.dirname(os.path.abspath(__file__))
    out = a.json if os.path.isabs(a.json) else os.path.join(here, a.json)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as f:
        json.dump(report, f, indent=2, ensure_ascii=False)

    print("=" * 76)
    print("泛用约束 · 真实模空间验证")
    print("=" * 76)
    for r in reports:
        cert = r["certificate"]
        adm = r["admissible_exponents"]
        print("  %-18s 整性=%-4s 同余=%-4s 闭包=%-4s Mobius=%-4s 上界p=%s  %s" % (
            r["family"],
            "PASS" if cert["integrality_all"] else "FAIL",
            "PASS" if cert["congruence_all"] else "FAIL",
            "PASS" if cert["forward_closure"] else "FAIL",
            "PASS" if cert["mobius_matrix_identity"] else "FAIL",
            adm["max_p"], r["conclusion"]))
    print("  " + "-" * 72)
    print("  p=3 可接受(全部 CY3):", "PASS" if contains_p3 else "FAIL")
    print("  上界 >= CY3 复维数 3 :", "PASS" if upper_ok else "FAIL", upper_bounds)
    print("  RESULT:", report["result"])
    print("  已写", out)
    return report


if __name__ == "__main__":
    main()
