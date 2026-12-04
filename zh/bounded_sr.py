#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""bounded_sr.py — 精确整数上界反向融入 HAESR：可行性审计与诊断模块
==========================================================================

PI 第一阶段核心猜想
--------------------
  问：能否把已算出的「精确整数上界」|n_{j,k}| <= B_{j,k} 直接反向融入
      复合基约束符号回归(HAESR)管线，作为不等式约束？

诚实结论（由本模块实测，不是预设）
----------------------------------
  数学上完全可行——这就是有界变量最小二乘(BVLS)，标准凸优化问题。
  但**当前可计算的 Majorant 上界过松**，实测（同族 X18）：
    - n_(1,0) 真值 540，Majorant 上界 26028（48 倍）
    - 交叉项比值可达 1e3 ~ 1e7 倍
  后果：
    - 干净数据：约束**不激活**，有界解与无界解逐位相同（增益 0）
    - 离群破坏(x1~x1000)：约束几乎不激活，增益 ~1.00x
    - 若换成「紧界」(1.05x真值, oracle 思想实验)：离群 x100 下增益 ~392x
  ⇒ 壁垒不是「数学不可能」，而是「当前上界太松，无法激活约束」。
  按 PI 指令 2B：记录原因，不替换主求解器；本模块作为**可行性审计 +
  鲁棒性诊断**接入流水线（是旁挂诊断，不是主链替换）。

关键工程发现：跨族陷阱
----------------------
  上界引擎是 X18 族（n_(1,0)=540），
  采样域 HAESR 的 cy_periods2 数据是 X8 族（n_(1,0)=640）。
  若把 X18 上界施加到 X8 回归系数，会得到虚假结论。
  本模块强制 FAMILY_FINGERPRINT 校验，跨族直接拒绝。

方法学边界（不夸大）
--------------------
  1. 本模块工作于**采样域**（浮点 lstsq / BVLS），与系数域 Fraction
     精确求解器是两条不同路径；它不产出新瞬子数，只回答「上界能否当约束」。
  2. 「紧界 oracle」用真值构造，仅用于揭示瓶颈，不是可用的先验——
     真实场景拿不到真值，故不能声称已解决紧界问题。
  3. 零 dps 参数（不靠提高精度），但用浮点采样（HAESR 本身是采样域方法）。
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
# 0. 族指纹：防止跨族误用上界（本项目实测的关键陷阱）
# ---------------------------------------------------------------------------
FAMILY_FINGERPRINT = {
    "X18": 540,   # x18_exact.instantons_from_y111(...)[(1,0)]
    "X8": 640,    # cy_periods2.prepare_instantons(...)[(1,0)]
}


def family_fingerprint(instantons: Dict[Tuple[int, int], int]) -> Optional[int]:
    """提取族指纹 n_(1,0)。返回 None 表示无法判定。"""
    v = instantons.get((1, 0))
    return None if v is None else int(v)


def detect_family(instantons: Dict[Tuple[int, int], int]) -> Optional[str]:
    """由 n_(1,0) 反推族名。"""
    fp = family_fingerprint(instantons)
    for name, sig in FAMILY_FINGERPRINT.items():
        if fp == sig:
            return name
    return None


def assert_family_alignment(instantons: Dict[Tuple[int, int], int],
                            bound_family: str,
                            strict: bool = True) -> Dict:
    """强制上界族与瞬子数族对齐。跨族在 strict=True 时抛 ValueError。

    返回 dict：detected, bound_family, aligned。这是本模块最重要的
    「防止虚假结论」守卫——没有它，跨族比值会把审计引向错误判断。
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
# 1. 同族数据构建：X18 精确瞬子数 + X18 严格整数上界
# ---------------------------------------------------------------------------
def build_x18_data(dmax: int = 3) -> Tuple[Dict[Tuple[int, int], int], Dict[str, int]]:
    """构建同族(X18)的瞬子数与整数上界。

    瞬子数来自 x18_exact 的 Fraction 反演；上界来自 parametric_bounds
    的 MajorRing 非负整数 majorant。两者同族，可直接比较。
    """
    y111 = E.yukawa111(max(dmax + 5, 12))
    raw_x = E.instantons_from_y111(y111, dmax)
    n = {k: int(v) for k, v in raw_x.items() if v.denominator == 1}
    bounds = PB.compute_bounds(18, 8)["_raw_bounds"]   # X18 上界
    return n, bounds


def build_regression(dmax: int, n: Dict[Tuple[int, int], int],
                     npts: int = 600, seed: int = 11
                     ) -> Tuple[np.ndarray, np.ndarray, List[Tuple[int, int]]]:
    """构造 HAESR 采样域回归 (B, y, keys)。

    复用 equation_basis 的 DVV 复合基：基列 a*Q/(1-Q)，
    target = sum a*n*Q/(1-Q)，故回归系数正是 n_{a,b}。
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
    """把 (a,b) 键映射到上界向量；缺失键给一个极大值（等价于无界）。"""
    return np.array([float(bounds.get("%d,%d" % (a, b), 10**30))
                     for a, b in keys], dtype=float)


# ---------------------------------------------------------------------------
# 2. 有界变量最小二乘(BVLS)：把上界作为不等式约束融入回归
# ---------------------------------------------------------------------------
def bounded_lstsq(B: np.ndarray, y: np.ndarray, ub: np.ndarray,
                  symmetric: bool = True) -> np.ndarray:
    """min ||B n - y||^2 s.t. |n| <= ub（symmetric）或 0<=n<=ub。

    这是把「精确整数上界」反向融入符号回归的数学实现：
    上界作为外生不等式约束（不依赖真值，合法先验），
    标准凸优化，全局最优，无局部极小。
    """
    lb = -ub if symmetric else np.zeros_like(ub)
    res = lsq_linear(B, y, bounds=(lb, ub), tol=1e-12,
                     method="trf", max_iter=500)
    return res.x


def unconstrained_lstsq(B: np.ndarray, y: np.ndarray) -> np.ndarray:
    """原 HAESR 回归（无约束最小二乘），作为对照基线。"""
    return np.linalg.lstsq(B, y, rcond=None)[0]


# ---------------------------------------------------------------------------
# 3. 诊断量：约束是否真正激活？增益几何？
# ---------------------------------------------------------------------------
def max_rel_error(coef: np.ndarray, truth: np.ndarray) -> float:
    """逐项最大相对误差（分母用 max(1,|truth|) 防零除）。"""
    return float(np.max(np.abs(coef - truth) / np.maximum(1.0, np.abs(truth))))


def count_violations(coef: np.ndarray, ub: np.ndarray, tol: float = 1e-6) -> int:
    """违反 |n|<=ub 的项数。"""
    return int(np.sum(np.abs(coef) > ub + tol))


def activation_report(cf: np.ndarray, cb: np.ndarray, ub: np.ndarray,
                      truth: np.ndarray) -> Dict:
    """比较无界解 cf 与有界解 cb，量化约束激活程度与增益。"""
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
# 4. 场景套件：干净 / 离群 / 紧界(oracle) / 负面对照
# ---------------------------------------------------------------------------
def _inject_outliers(y: np.ndarray, seed: int, frac: float, amp: float
                     ) -> Tuple[np.ndarray, int]:
    """注入离群点：frac 比例位置加 N(0, amp*scale) 偏移。"""
    rng = np.random.default_rng(seed)
    k = max(1, int(len(y) * frac))
    idx = rng.choice(len(y), k, replace=False)
    ybad = y.copy()
    ybad[idx] += rng.normal(0, amp * np.max(np.abs(y)), k)
    return ybad, k


def scenario_suite(B: np.ndarray, y: np.ndarray, ub: np.ndarray,
                   truth: np.ndarray, dmax: int) -> Dict:
    """运行完整场景套件，回答「上界融入在什么条件下生效」。

    场景：
      S1 干净数据        —— 上界应不激活（松界）
      S2 离群 x1/x10/x100/x1000 —— 上界是否拦截错误解？
      S3 紧界 oracle(1.05x真值) —— 若上界足够紧，增益有多大？（思想实验）
      S4 负面对界(0.5x真值)     —— 错误界是否导致错误解？（判据非永真）
    """
    out: Dict = {"dmax": dmax, "family": "X18", "scenarios": {}}

    # S1 干净
    cf = unconstrained_lstsq(B, y)
    cb = bounded_lstsq(B, y, ub)
    out["scenarios"]["S1_clean"] = activation_report(cf, cb, ub, truth)

    # S2 离群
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

    # S3 紧界 oracle（揭示瓶颈：如果上界紧，融入价值巨大）
    ub_tight = np.maximum(np.abs(truth) * 1.05, 1.0)
    ybad, k = _inject_outliers(y, seed=7, frac=0.10, amp=100.0)
    cf3 = unconstrained_lstsq(B, ybad)
    cb3 = bounded_lstsq(B, ybad, ub_tight)
    rep3 = activation_report(cf3, cb3, ub_tight, truth)
    rep3["oracle_note"] = ("紧界用真值构造，仅作思想实验：证明'界足够紧时融入有效'，"
                           "非可用先验——真实场景拿不到真值。")
    out["scenarios"]["S3_oracle_tight"] = rep3

    # S4 负面对界：错误的紧界(0.5x真值)应使解偏离真值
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
# 5. 诚实裁决：把实测转成 PI 可执行的分支结论
# ---------------------------------------------------------------------------
def feasibility_verdict(suite: Dict, n: Dict[Tuple[int, int], int],
                        bounds: Dict[str, int]) -> Dict:
    """由场景套件数据生成裁决，不预设结论。

    裁决逻辑：
      - majorant_activates_clean: 干净数据约束是否激活
      - majorant_gain_outlier: 离群下最大增益（当前松界）
      - oracle_gain: 紧界下的增益（潜力上界）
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

    # 上界松紧度（用同族比值）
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
# 6. 对流水线的契约输出
# ---------------------------------------------------------------------------
def audit_contract(verdict: Dict, family_rep: Dict) -> Dict:
    """产出可被流水线消费的契约字典（真实数据依赖，非旁挂快照）。"""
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
    """端到端审计：族校验 -> 同族数据 -> 场景套件 -> 裁决 -> 契约。"""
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
