#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Formal-discovery unified pipeline: blind-invert equations, charges and instantons
from pure period-coefficient observations.

This is the single reproduction entry point of the repository. The center of gravity
is not "compute instanton numbers" but "formal discovery" — treat the equation / charges
/ instantons as unknowns, feed in only period-coefficient observations, and let
constraint-based symbolic regression invert the form itself.

Three stages (each = one inverse-problem capability, from weaker to richer data):
  S1_discover_1param   single parameter: R(n)=c_{n+1}/c_n rational -> degree -> weights -> instantons
                       modules formal_discovery.py + gkz_native.py
                       artifacts FORMAL_DISCOVERY.json / .md
  S2_discover_2param   two parameters: bivariate ratio R(i,j) -> charge matrix -> instantons
                       modules formal_discovery_2param.py + gkz_two_param.py
                       artifacts FORMAL_DISCOVERY_2PARAM.json / .md
  S3_discover_sparse   partial observations: unique charge inversion under random missing period data
                       module formal_discovery_sparse.py
                       artifacts FORMAL_DISCOVERY_SPARSE.json / .md
  S4_inverse           universal inversion: blind-invert any legal charge (incl. multi-positive)
                       from period data, with identifiability theorem and complexity bound;
                       returns the canonical equivalence class instead of inventing a unique charge
                       module gkz_inverse.py
                       artifacts GKZ_INVERSE.json / .md
  S5_period_group      period group (new object + theorems): make all one-parameter periods
                       a free abelian group Π≅⊕_(v≥2)ℤ under pointwise multiplication,
                       canonical charge as coordinates; Möbius canonical-inversion tool
                       module period_group.py
                       artifacts PERIOD_GROUP.json / .md

S1–S4 are four parallel inverse-problem capabilities; S5 is different — it is the project's
first "object defined by us + theorems proved by us", lifting the periods used by the first
four stages into an algebraic structure to study.
The DAG check validate_dag() requires every .py in the repo to belong to exactly one stage
(no orphans, no duplicate registration). The six stages are independent (they all start
from the common premise of "period observations"); we do not fabricate a consumption chain —
honestly, this is not one physical causal chain.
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
        "label": "single-parameter formal discovery",
        "modules": ["formal_discovery.py", "gkz_native.py"],
        "runner": "stage_discover_1param",
        "evidence": ["FORMAL_DISCOVERY.json", "FORMAL_DISCOVERY.md"],
        "verdict_keys": ["all_discovered", "all_holdout_clean",
                         "all_charge_roundtrip", "all_weight_unique", "no_false_discovery"],
    }),
    ("S2_discover_2param", {
        "label": "two-parameter formal discovery",
        "modules": ["formal_discovery_2param.py", "gkz_two_param.py"],
        "runner": "stage_discover_2param",
        "evidence": ["FORMAL_DISCOVERY_2PARAM.json", "FORMAL_DISCOVERY_2PARAM.md"],
        "verdict_keys": ["all_discovered", "all_holdout_clean",
                         "all_charge_unique", "all_instanton_roundtrip", "no_false_discovery"],
    }),
    ("S3_discover_sparse", {
        "label": "robust formal discovery from partial observations",
        "modules": ["formal_discovery_sparse.py"],
        "runner": "stage_discover_sparse",
        "evidence": ["FORMAL_DISCOVERY_SPARSE.json", "FORMAL_DISCOVERY_SPARSE.md"],
        "verdict_keys": ["all_strong_ok"],
    }),
    ("S4_inverse", {
        "label": "universal GKZ inverse solver",
        "modules": ["gkz_inverse.py"],
        "runner": "stage_inverse",
        "evidence": ["GKZ_INVERSE.json", "GKZ_INVERSE.md"],
        "verdict_keys": ["all_new_cases_ok", "all_two_param_ok", "all_complete",
                         "no_false_discovery", "theorem1_well_defined"],
    }),
    ("S5_period_group", {
        "label": "period group (new object + theorems)",
        "modules": ["period_group.py"],
        "runner": "stage_period_group",
        "evidence": ["PERIOD_GROUP.json", "PERIOD_GROUP.md"],
        "verdict_keys": ["all_pass"],
    }),
    ("S6_period_group_multi", {
        "label": "Multi-param period group (m-parameter extension)",
        "modules": ["period_group_multi.py"],
        "runner": "stage_period_group_multi",
        "evidence": ["PERIOD_GROUP_MULTI.json", "PERIOD_GROUP_MULTI.md"],
        "verdict_keys": ["all_pass"],
    }),
    ("S7_mzv_grade", {
        "label": "MZV grading and level collapse (analytic theory)",
        "modules": ["mzv_grade.py"],
        "runner": "stage_mzv_grade",
        "evidence": ["MZV_GRADE.json", "MZV_GRADE.md"],
        "verdict_keys": ["all_pass"],
    }),
])


def artifact_path(name):
    return os.path.join(ART, name)


def validate_dag():
    """Validate the DAG: every .py belongs to exactly one stage, no orphans or duplicates."""
    covered = set()
    problems = []
    for stage, spec in STAGES.items():
        for m in spec["modules"]:
            if m in covered:
                problems.append("module %s registered in multiple stages" % m)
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
    """Import a formal-discovery module and run its main(), returning the report dict."""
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
    print("Unified pipeline: %d stages (four inverse-problem capabilities + period-group and MZV theories)" % len(STAGES))
    print("=" * 72)
    print("  DAG check: %s (%d stages, %d modules registered)" %
          ("PASS" if dag["ok"] else "FAIL", dag["stages"], dag["registered_modules"]))
    if not dag["ok"]:
        for p in dag["problems"]:
            print("    ! " + p)
        for m in dag["unregistered_modules"]:
            print("    ! orphan module " + m)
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
    print("  PIPELINE:", "PASS — four capabilities + period-group and MZV theories all reproduced" if ok else "FAIL")
    print("  elapsed %.1fs, artifacts -> %s" % (time.time() - t0, ART))
    print("=" * 72)
    with open(artifact_path("PIPELINE_RUN.json"), "w") as f:
        json.dump({"dag": dag, "results": results, "all_pass": ok},
                  f, indent=2, ensure_ascii=False)
    return ok


if __name__ == "__main__":
    sys.exit(0 if run_all() else 1)
