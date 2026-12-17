#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""形式发现统一流水线：从纯周期系数观测，盲反演方程、电荷与瞬子数。

这是仓库唯一的复现入口。工作中心不是「算瞬子数」，而是「形式发现」——
把方程/电荷/瞬子数当作未知，只喂周期系数观测，让约束符号回归反演出形式本身。

三个阶段（每个阶段 = 一种反问题能力，数据从弱到强）：
  S1_discover_1param   单参数：R(n)=c_{n+1}/c_n 有理函数 -> 次数 -> 权重 -> 瞬子数
                       模块 formal_discovery.py + gkz_native.py
                       产物 FORMAL_DISCOVERY.json / .md
  S2_discover_2param   两参数：二元比值 R(i,j) -> 电荷矩阵 -> 瞬子数
                       模块 formal_discovery_2param.py + gkz_two_param.py
                       产物 FORMAL_DISCOVERY_2PARAM.json / .md
  S3_discover_sparse   部分观测：随机缺失周期数据仍唯一反演电荷矩阵
                       模块 formal_discovery_sparse.py
                       产物 FORMAL_DISCOVERY_SPARSE.json / .md
  S4_inverse           通用反演：任意合法电荷（含多正分量）从周期数据盲反演，
                       给出可辨识性定理与复杂度边界；返回规范等价类而非臆造唯一电荷
                       模块 gkz_inverse.py
                       产物 GKZ_INVERSE.json / .md
  S5_period_group      周期群（新对象+定理）：把全部单参数周期在逐点相乘下做成
                       自由阿贝尔群 Π≅⊕_(v≥2)ℤ，规范电荷为坐标；Möbius 规范反解工具
                       模块 period_group.py
                       产物 PERIOD_GROUP.json / .md

S1–S4 是四种并列的反问题能力；S5 不同——它是本项目第一个「自己定义的对象 +
自己证明的定理」，把前四阶段用到的周期提升为代数结构来研究。
DAG 校验 validate_dag()：仓库每个 .py 必须归入恰好一个阶段（无孤儿、无悬空依赖）。
六阶段彼此独立（都从「周期观测」这个共同前提出发），不强造消费链——诚实说明：
这不是一条物理因果链。
"""
import json
import os
import sys
import time
from collections import OrderedDict

HERE = os.path.dirname(os.path.abspath(__file__))
ART = os.path.join(HERE, "pipeline_artifacts")
os.makedirs(ART, exist_ok=True)

STAGES = OrderedDict([
    ("S1_discover_1param", {
        "label": "单参数形式发现",
        "modules": ["formal_discovery.py", "gkz_native.py"],
        "runner": "stage_discover_1param",
        "evidence": ["FORMAL_DISCOVERY.json", "FORMAL_DISCOVERY.md"],
        "verdict_keys": ["all_discovered", "all_holdout_clean",
                         "all_charge_roundtrip", "all_weight_unique", "no_false_discovery"],
    }),
    ("S2_discover_2param", {
        "label": "两参数形式发现",
        "modules": ["formal_discovery_2param.py", "gkz_two_param.py"],
        "runner": "stage_discover_2param",
        "evidence": ["FORMAL_DISCOVERY_2PARAM.json", "FORMAL_DISCOVERY_2PARAM.md"],
        "verdict_keys": ["all_discovered", "all_holdout_clean",
                         "all_charge_unique", "all_instanton_roundtrip", "no_false_discovery"],
    }),
    ("S3_discover_sparse", {
        "label": "部分观测鲁棒形式发现",
        "modules": ["formal_discovery_sparse.py"],
        "runner": "stage_discover_sparse",
        "evidence": ["FORMAL_DISCOVERY_SPARSE.json", "FORMAL_DISCOVERY_SPARSE.md"],
        "verdict_keys": ["all_strong_ok"],
    }),
    ("S4_inverse", {
        "label": "通用 GKZ 反演机",
        "modules": ["gkz_inverse.py"],
        "runner": "stage_inverse",
        "evidence": ["GKZ_INVERSE.json", "GKZ_INVERSE.md"],
        "verdict_keys": ["all_new_cases_ok", "all_two_param_ok", "all_complete",
                         "no_false_discovery", "theorem1_well_defined"],
    }),
    ("S5_period_group", {
        "label": "周期群（新对象+定理）",
        "modules": ["period_group.py"],
        "runner": "stage_period_group",
        "evidence": ["PERIOD_GROUP.json", "PERIOD_GROUP.md"],
        "verdict_keys": ["all_pass"],
    }),
    ("S6_period_group_multi", {
        "label": "多参数周期群（推广到 m 参数）",
        "modules": ["period_group_multi.py"],
        "runner": "stage_period_group_multi",
        "evidence": ["PERIOD_GROUP_MULTI.json", "PERIOD_GROUP_MULTI.md"],
        "verdict_keys": ["all_pass"],
    }),
    ("S7_mzv_grade", {
        "label": "MZV 分次与层级塌缩（解析理论）",
        "modules": ["mzv_grade.py"],
        "runner": "stage_mzv_grade",
        "evidence": ["MZV_GRADE.json", "MZV_GRADE.md"],
        "verdict_keys": ["all_pass"],
    }),
])


def artifact_path(name):
    return os.path.join(ART, name)


def validate_dag():
    """校验 DAG：每个 .py 归入恰好一个阶段，无孤儿、无重复登记。"""
    covered = set()
    problems = []
    for stage, spec in STAGES.items():
        for m in spec["modules"]:
            if m in covered:
                problems.append("模块 %s 被登记到多个阶段" % m)
            covered.add(m)
    all_py = {f for f in os.listdir(HERE) if f.endswith(".py")
              and f != "unified_pipeline.py"}
    missing = all_py - covered
    return {
        "stages": len(STAGES),
        "registered_modules": len(covered),
        "registered": sorted(covered),
        "unregistered_modules": sorted(missing),
        "problems": problems,
        "ok": not problems and not missing,
    }


def _run_module(mod_name):
    """导入并运行某形式发现模块的 main()，返回其报告 dict。"""
    sys.path.insert(0, HERE)
    mod = __import__(mod_name)
    return mod.main()


def _verdict(report, keys):
    return all(report.get(k) is True for k in keys)


def stage_discover_1param():
    rep = _run_module("formal_discovery")
    ok = _verdict(rep, STAGES["S1_discover_1param"]["verdict_keys"])
    with open(artifact_path("discovery_1param.json"), "w") as f:
        json.dump({"stage": "S1_discover_1param", "all_pass": ok,
                   "verdict": {k: rep.get(k) for k in STAGES["S1_discover_1param"]["verdict_keys"]}},
                  f, indent=2, ensure_ascii=False)
    return ok


def stage_discover_2param():
    rep = _run_module("formal_discovery_2param")
    ok = _verdict(rep, STAGES["S2_discover_2param"]["verdict_keys"])
    with open(artifact_path("discovery_2param.json"), "w") as f:
        json.dump({"stage": "S2_discover_2param", "all_pass": ok,
                   "verdict": {k: rep.get(k) for k in STAGES["S2_discover_2param"]["verdict_keys"]}},
                  f, indent=2, ensure_ascii=False)
    return ok


def stage_discover_sparse():
    rep = _run_module("formal_discovery_sparse")
    ok = _verdict(rep, STAGES["S3_discover_sparse"]["verdict_keys"])
    with open(artifact_path("discovery_sparse.json"), "w") as f:
        json.dump({"stage": "S3_discover_sparse", "all_pass": ok,
                   "verdict": {k: rep.get(k) for k in STAGES["S3_discover_sparse"]["verdict_keys"]}},
                  f, indent=2, ensure_ascii=False)
    return ok


def stage_inverse():
    rep = _run_module("gkz_inverse")
    ok = _verdict(rep, STAGES["S4_inverse"]["verdict_keys"])
    with open(artifact_path("inverse.json"), "w") as f:
        json.dump({"stage": "S4_inverse", "all_pass": ok,
                   "verdict": {k: rep.get(k) for k in STAGES["S4_inverse"]["verdict_keys"]}},
                  f, indent=2, ensure_ascii=False)
    return ok


def stage_period_group():
    rep = _run_module("period_group")
    ok = _verdict(rep, STAGES["S5_period_group"]["verdict_keys"])
    with open(artifact_path("period_group.json"), "w") as f:
        json.dump({"stage": "S5_period_group", "all_pass": ok,
                   "verdict": {k: rep.get(k) for k in STAGES["S5_period_group"]["verdict_keys"]}},
                  f, indent=2, ensure_ascii=False)
    return ok


def stage_period_group_multi():
    rep = _run_module("period_group_multi")
    ok = _verdict(rep, STAGES["S6_period_group_multi"]["verdict_keys"])
    with open(artifact_path("period_group_multi.json"), "w") as f:
        json.dump({"stage": "S6_period_group_multi", "all_pass": ok,
                   "verdict": {k: rep.get(k) for k in STAGES["S6_period_group_multi"]["verdict_keys"]}},
                  f, indent=2, ensure_ascii=False)
    return ok


def stage_mzv_grade():
    rep = _run_module("mzv_grade")
    ok = _verdict(rep, STAGES["S7_mzv_grade"]["verdict_keys"])
    with open(artifact_path("mzv_grade.json"), "w") as f:
        json.dump({"stage": "S7_mzv_grade", "all_pass": ok,
                   "verdict": {k: rep.get(k) for k in STAGES["S7_mzv_grade"]["verdict_keys"]}},
                  f, indent=2, ensure_ascii=False)
    return ok


RUNNERS = {
    "stage_discover_1param": stage_discover_1param,
    "stage_discover_2param": stage_discover_2param,
    "stage_discover_sparse": stage_discover_sparse,
    "stage_inverse": stage_inverse,
    "stage_period_group": stage_period_group,
    "stage_period_group_multi": stage_period_group_multi,
    "stage_mzv_grade": stage_mzv_grade,
}


def run_all():
    dag = validate_dag()
    print("=" * 72)
    print("统一流水线：%d 阶段（四种反问题能力 + 周期群与 MZV 两个结构理论）" % len(STAGES))
    print("=" * 72)
    print("  DAG 校验: %s (%d 阶段, %d 模块登记)" %
          ("PASS" if dag["ok"] else "FAIL", dag["stages"], dag["registered_modules"]))
    if not dag["ok"]:
        for p in dag["problems"]:
            print("    ! " + p)
        for m in dag["unregistered_modules"]:
            print("    ! 孤儿模块 " + m)
        return False
    t0 = time.time()
    results = OrderedDict()
    for stage, spec in STAGES.items():
        t = time.time()
        try:
            ok = RUNNERS[spec["runner"]]()
            print("  [%s] %-20s %s (%.1fs)" %
                  ("PASS" if ok else "FAIL", stage, spec["label"], time.time() - t))
            results[stage] = ok
            if not ok:
                break
        except Exception as exc:  # noqa: BLE001
            print("  [FAIL] %-20s %s: %s" % (stage, type(exc).__name__, exc))
            results[stage] = False
            break
    ok = all(results.values()) and len(results) == len(STAGES)
    print("=" * 72)
    print("  PIPELINE:", "PASS — 四种能力 + 周期群与 MZV 结构理论全部复现" if ok else "FAIL")
    print("  elapsed %.1fs, artifacts -> %s" % (time.time() - t0, ART))
    print("=" * 72)
    with open(artifact_path("PIPELINE_RUN.json"), "w") as f:
        json.dump({"dag": dag, "results": results, "all_pass": ok},
                  f, indent=2, ensure_ascii=False)
    return ok


if __name__ == "__main__":
    sys.exit(0 if run_all() else 1)
