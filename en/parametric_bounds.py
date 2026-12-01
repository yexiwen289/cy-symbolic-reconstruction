#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""参数化严格上界引擎：把 quantity-level 上界做成可控、可算新配置的模块。

与旧版 x18_fast.bounds_report / x18_parallel.bounds_report_parallel 的关系
---------------------------------------------------------------------------
  旧版把 N 写死在 CLI 默认值（25/30/42），且只被登记为流水线模块、未真正
  执行。本模块把上界做成**纯参数化函数**，并在流水线里作为 S6 阶段真正运行：
    - 输入：N（截断阶）、start（起始度）、可选 instantons（包络检验用）
    - 输出：严格上界报告 + 上界包络契约结果 |n| <= bound
  上界来自 MajorRing 非负整数 majorant（零浮点、严格），数学上确保
  |[q^a q^b] y111| <= B_{a,b}，从而 |n_{j,k}| <= ceil(sum_{m|gcd} B_{j/m,k/m}/j^3)。

核心耦合契约（新增）
--------------------
  S2 产出的每个真实瞬子数 n_{j,k} 必须满足 |n_{j,k}| <= bound_{j,k}。
  这是把"上界线"和"瞬子数主链"缝合的真实数学关系——上界不是旁挂快照，
  而是对主链产物的一个可检验约束。若违反 -> FAIL。

参数化控制 CLI
--------------
  python parametric_bounds.py 20            # 算 N=20 的严格上界
  python parametric_bounds.py 42 --start 8   # 算 N=42（峰值 137 位整数）
  python parametric_bounds.py 18 --check     # 算 N=18 并检验 |n|<=bound
  from parametric_bounds import compute_bounds, envelope_check
"""
import json
import os
import sys
import time
import math
import argparse

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def compute_bounds(N, start=8):
    """参数化严格上界：纯函数，N/start 完全可控，零浮点。

    返回 dict：N, scope, entries, max_log10_upper, peak, method, elapsed, rows。
    系数由 MajorRing 非负整数 majorant 生成，与任何瞬子数真值无关。
    """
    import x18_fast as F
    t0 = time.time()
    ymaj = F.yukawa111(N, F.MajorRing())
    nb = F.instanton_upper_bounds(N, ymaj)  # {f"{j},{k}": 严格上界整数}
    rows = {}
    for key, b in nb.items():
        j, k = map(int, key.split(","))
        d = j + k
        if d < start or b == 0:
            continue
        rows[key] = dict(j=j, k=k, degree=d,
                         log10_upper=round(math.log10(b), 3),
                         upper_digits=len(str(b)),
                         lower=540 if k == 0 else 1,
                         lower_kind=("exact 540" if k == 0 else "trivial >=1"))
    by_level = {}
    for r in rows.values():
        by_level.setdefault(r["degree"], []).append(r["log10_upper"])
    cross = {kk: vv for kk, vv in rows.items() if not kk.endswith(",0")}
    peak = max(cross, key=lambda kk: cross[kk]["log10_upper"]) if cross else None
    return {
        "N": N,
        "start": start,
        "scope": "8<=j+k<=%d" % N,
        "entries": len(rows),
        "method": ("nonnegative integer majorant; |y_{a,b}|<=B_{a,b}; "
                   "|n_{j,k}|<=ceil(sum_{m|gcd(j,k)} B_{j/m,k/m}/j^3)"),
        "max_log10_upper": max((r["log10_upper"] for r in rows.values()), default=0),
        "peak_cross_term": peak,
        "peak_upper_digits": rows[peak]["upper_digits"] if peak else 0,
        "level_max_log10_upper": {str(d): max(v) for d, v in sorted(by_level.items())},
        "elapsed": round(time.time() - t0, 2),
        "rows": rows,
        "_raw_bounds": nb,  # 精确整数上界，供 envelope_check 用；序列化前剔除
    }


def envelope_check(bounds, instantons):
    """上界包络契约：验证每个真实瞬子数 |n| <= bound。

    bounds: compute_bounds 返回（含 _raw_bounds）
    instantons: {f"{j},{k}": int/float}（S2 产物）
    返回 dict：checked, violations, all_satisfied, max_slack_log10, worst。
    """
    nb = bounds["_raw_bounds"]
    checked = 0
    violations = []
    slacks = []
    worst = None
    for key, v in instantons.items():
        if key not in nb:
            continue  # 该 bidegree 超出上界截断 N，跳过
        b = nb[key]
        av = abs(v)
        checked += 1
        if av > b:
            violations.append({"key": key, "|n|": av, "bound": b})
        slack = b - av
        slacks.append((slack, key))
        if worst is None or av / max(b, 1) > worst[0]:
            worst = (av / max(b, 1), key)
    return {
        "checked": checked,
        "violations": len(violations),
        "all_satisfied": len(violations) == 0,
        "violation_detail": violations[:10],
        "tightest_key": worst[1] if worst else None,
        "tightest_ratio_absn_over_bound": round(worst[0], 6) if worst else None,
        "contract": "|n_{j,k}| <= bound_{j,k} (rigorous integer majorant)",
    }


def public_report(bounds, env=None):
    """去掉内部 _raw_bounds，产出可序列化的公开报告。"""
    d = {k: v for k, v in bounds.items() if k != "_raw_bounds"}
    if env is not None:
        d["envelope_check"] = env
    return d


def main(argv=None):
    p = argparse.ArgumentParser(description="参数化严格上界引擎")
    p.add_argument("N", type=int, nargs="?", default=18, help="截断阶 N")
    p.add_argument("--start", type=int, default=8, help="起始度 j+k>=start")
    p.add_argument("--check", action="store_true",
                   help="用 pipeline_artifacts/instantons.json 做 |n|<=bound 包络检验")
    p.add_argument("--json", type=str, default=None, help="写 JSON 到指定路径")
    a = p.parse_args(argv)

    t0 = time.time()
    bounds = compute_bounds(a.N, a.start)
    env = None
    if a.check:
        art = os.path.join(HERE, "pipeline_artifacts", "instantons.json")
        if not os.path.exists(art):
            print("  [WARN] instantons.json 不存在，跳过包络检验（先跑 S2）")
        else:
            inst = json.load(open(art))["instantons"]
            env = envelope_check(bounds, inst)
    rep = public_report(bounds, env)
    rep["total_elapsed"] = round(time.time() - t0, 2)

    print("=" * 68)
    print("参数化严格上界: N=%d, 8<=j+k<=%d, %d 项" % (a.N, a.N, rep["entries"]))
    print("  max log10 upper = %.3f, 峰值交叉项 = %s (%d 位整数)" %
          (rep["max_log10_upper"], rep["peak_cross_term"], rep["peak_upper_digits"]))
    print("  耗时 %.2fs" % rep["total_elapsed"])
    if env:
        print("  包络检验: 检验 %d 项, 违反 %d 项, %s" %
              (env["checked"], env["violations"],
               "PASS" if env["all_satisfied"] else "FAIL"))
        if env["tightest_key"]:
            print("  最紧项 %s: |n|/bound = %.4f" %
                  (env["tightest_key"], env["tightest_ratio_absn_over_bound"]))
    print("=" * 68)

    if a.json:
        with open(a.json, "w") as f:
            json.dump(rep, f, indent=2, ensure_ascii=False)
        print("  已写", a.json)
    return rep


if __name__ == "__main__":
    main()
