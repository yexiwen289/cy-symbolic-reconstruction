#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Extended coupling runner: force four new modules into a single reproducible extension pipeline.

Background
----------
  The project mainline unified_pipeline.py already has seven stages S0..S6 (premises/periods/solve/verify/application/
  presentation/bounds). This module continues the "forced code coupling" principle, chaining the four new capabilities
  into an **extension pipeline E0..E5**, where every edge is a genuine data dependency:

      E0 families    : cy_families generates instanton numbers for 4 families + constructive integrality certificates
            │ (instantons per family)
            ├──────────────> E2
      E1 proofs      : extension_formal_proofs symbolic proofs (P1..P4, independent of E0 data)
            │ (symbolic certificates)
            ├──────────────> E4
      E2 bounds      : rigorous_bounds computes convergence radius + interval upper-bound certificates for each E0 family,
            │            and uses the E0 instanton numbers for the envelope check |n|<=upper
            ├──────────────> E4
      E3 independent : independent_path performs peeling recursion + Ramanujan +
            │           p-adic cross-validation for each E0 family (must equal the E0 Möbius result term by term)
            ├──────────────> E4
      E4 contract    : aggregate all stages, check three-way consistency + all certificates pass
            │
            └──────────────> E5 report : write artifacts and a human-readable report

  Key coupling contracts (genuine data dependencies, not side-car snapshots)
  -----------------------------------------
    * The E2 interval upper bound must be enveloped by the instanton numbers produced by E0: |n_E0| <= upper_E2.
    * The E3 peeling result must equal the E0 Möbius result term by term (exact Fraction equality).
    * Any contract violation during E4 aggregation -> the whole pipeline FAILs.
    * The E1 symbolic proofs are independent of the numerical path, providing top-level endorsement of mathematical correctness.

Artifact directory: extension_artifacts/ (overridable with --artifacts-dir).
"""
from __future__ import annotations

import json
import os
import time
from collections import OrderedDict
from fractions import Fraction as F
from typing import Callable, Dict, List, Optional

import cy_families as CF
import extension_formal_proofs as FP
import independent_path as IP
import rigorous_bounds as RB
import negative_control_audit as NC


# ---------------------------------------------------------------------------
# 1. Stage definitions and DAG
# ---------------------------------------------------------------------------

STAGES: "OrderedDict[str, dict]" = OrderedDict([
    ("E0_families", {
        "desc": "cy_families: 4 族瞬子数 + 构造性整数证书",
        "deps": [],
        "produces": "instantons, integrity",
    }),
    ("E1_proofs", {
        "desc": "extension_formal_proofs: 符号证明 P1..P4",
        "deps": [],
        "produces": "symbolic_certificates",
    }),
    ("E2_bounds", {
        "desc": "rigorous_bounds: 收敛半径 + 区间上界 + 包络检验(用E0)",
        "deps": ["E0_families"],
        "produces": "radius, monotonicity, interval_envelope",
    }),
    ("E3_independent", {
        "desc": "independent_path: 剥皮+Ramanujan+p-adic 交叉验证(用E0)",
        "deps": ["E0_families"],
        "produces": "cross_validation, padic",
    }),
    ("E4_audit", {
        "desc": "negative_control_audit: 判据判别力 + 精度墙 + 文献对照 + 独立性",
        "deps": ["E0_families"],
        "produces": "negative_control_report",
    }),
    ("E5_contract", {
        "desc": "汇总一致性契约检查（含负控制）",
        "deps": ["E1_proofs", "E2_bounds", "E3_independent", "E4_audit"],
        "produces": "contract_report",
    }),
    ("E6_report", {
        "desc": "写 artifacts 与报告",
        "deps": ["E5_contract"],
        "produces": "artifacts",
    }),
])


def validate_dag() -> dict:
    """Validate the extension DAG: dependencies exist, no self-loops, no single-node cycles."""
    errors = []
    for name, spec in STAGES.items():
        for dep in spec["deps"]:
            if dep not in STAGES:
                errors.append("%s depends on unknown %s" % (name, dep))
            if dep == name:
                errors.append("%s self-loop" % name)
    # Topological reachability: starting from nodes with no dependencies, all nodes can be reached
    reached = set()
    frontier = [n for n, s in STAGES.items() if not s["deps"]]
    while frontier:
        cur = frontier.pop(0)
        if cur in reached:
            continue
        reached.add(cur)
        for n, s in STAGES.items():
            if cur in s["deps"] and n not in reached:
                frontier.append(n)
    if len(reached) != len(STAGES):
        errors.append("unreachable stages: %s" %
                      sorted(set(STAGES) - reached))
    return {
        "stages": len(STAGES),
        "edges": sum(len(s["deps"]) for s in STAGES.values()),
        "valid": len(errors) == 0,
        "errors": errors,
    }


# ---------------------------------------------------------------------------
# 2. Stage implementations
# ---------------------------------------------------------------------------

def stage_families(dmax: int) -> dict:
    """E0: instanton numbers for four families + constructive integrality certificates."""
    out = {}
    for key in sorted(CF.FAMILIES):
        fam = CF.FAMILIES[key]
        rep = CF.family_report(fam, dmax)
        out[key] = {
            "label": rep["label"],
            "kappa": rep["kappa"],
            "constructive_integrality": rep["constructive_integrality"],
            "anchors_all_match": rep["anchors_all_match"],
            "instantons": {j: int(v) for j, v in
                           CF.instantons_from_family(fam, dmax).items()
                           if v.denominator == 1},
        }
    return {"families": out,
            "all_integer": all(v["constructive_integrality"]
                               for v in out.values()),
            "all_anchors_match": all(v["anchors_all_match"]
                                     for v in out.values())}


def stage_proofs(dmax: int) -> dict:
    """E1: symbolic proofs (independent of the numerical path)."""
    return FP.full_formal_proofs(dmax=dmax, dmax_p2=min(8, dmax))


def stage_bounds(e0: dict, dmax: int, nmax: int = 40) -> dict:
    """E2: convergence radius + monotonicity + interval upper bounds, with envelope check using E0 instanton numbers."""
    out = {}
    all_env = True
    for key in sorted(CF.FAMILIES):
        fam = CF.FAMILIES[key]
        t1 = RB.radius_theorem(fam, nmax)
        t2 = RB.monotonicity_lemma(fam, N=12)
        t3 = RB.interval_pipeline_certificate(fam, dmax)
        # Genuine coupling: use the E0 instanton numbers to check the envelope |n| <= upper
        inst_e0 = e0["families"][key]["instantons"]
        env_ok = True
        env_checked = 0
        for j_str, n_val in inst_e0.items():
            j = int(j_str)
            cert = RB.interval_upper_bound(fam, j, j + 3)
            upper = F(cert["upper_bound"])
            env_checked += 1
            if abs(F(n_val)) > upper:
                env_ok = False
        all_env &= env_ok and t3["all_certified"]
        out[key] = {
            "radius_ok": t1["all_bounded_by_limit"] and t1["monotone_increasing"],
            "z_c": t1["z_c"],
            "monotonicity_ok": t2["all_pass"],
            "interval_envelope_ok": t3["all_certified"],
            "e0_envelope_ok": env_ok,
            "e0_envelope_checked": env_checked,
        }
    return {"bounds": out,
            "all_radius_ok": all(v["radius_ok"] for v in out.values()),
            "all_monotonicity_ok": all(v["monotonicity_ok"] for v in out.values()),
            "all_interval_ok": all(v["interval_envelope_ok"] for v in out.values()),
            "all_e0_envelope_ok": all_env}


def stage_independent(e0: dict, dmax: int) -> dict:
    """E3: peeling recursion + Ramanujan + p-adic, must equal E0 term by term."""
    out = {}
    for key in sorted(CF.FAMILIES):
        fam = CF.FAMILIES[key]
        xv = IP.cross_validate(fam, dmax)
        padic = IP.padic_integrality_evidence(fam, dmax)
        # Genuine coupling: exact Fraction equality with the E0 instanton numbers, term by term
        n_e0 = {int(j): F(v) for j, v in
                e0["families"][key]["instantons"].items()}
        n_peel, _ = IP.peel_instantons(fam, dmax)
        e0_match = all(n_peel.get(j, F(0)) == n_e0.get(j, None)
                       for j in range(1, dmax + 1))
        out[key] = {
            "paths_agree": xv["paths_agree"],
            "peel_integrality": xv["peel_integrality"],
            "divisibility_ok": xv["divisibility_all_ok"],
            "ramanujan_ok": xv["ramanujan_consistent"],
            "padic_ok": padic["all_p_integral"],
            "matches_e0": e0_match,
        }
    return {"independent": out,
            "all_paths_agree": all(v["paths_agree"] for v in out.values()),
            "all_match_e0": all(v["matches_e0"] for v in out.values())}


def stage_audit(e0: dict, dmax: int) -> dict:
    """E4: negative-control and robustness audit (criterion discriminative power + precision wall + OEIS + independence)."""
    report = NC.full_audit(dmax)
    return {
        "sabotage_detected": report["NC1_sabotage"]["pass"],
        "precision_wall_documented": report["NC2_precision_wall"]["pass"],
        "oeis_crosscheck": report["NC3_oeis"]["all_exact_equal"],
        "independence_audit": report["NC4_independence"]["pass"],
        "all_pass": report["all_pass"],
        "detail": report,
    }


def stage_contract(e1: dict, e2: dict, e3: dict, e4: dict, e0: dict) -> dict:
    """E5: aggregate contract for three-way consistency + all certificates + symbolic proofs + negative control."""
    contracts = {
        "symbolic_proofs_pass": e1["all_pass"],
        "radius_and_monotonicity_pass": (e2["all_radius_ok"] and
                                         e2["all_monotonicity_ok"]),
        "interval_envelope_pass": e2["all_interval_ok"],
        "e0_used_by_bounds_pass": e2["all_e0_envelope_ok"],
        "independent_paths_pass": e3["all_paths_agree"],
        "independent_matches_e0_pass": e3["all_match_e0"],
        "negative_control_pass": e4["all_pass"],
        "e0_integrity_pass": e0["all_integer"] and e0["all_anchors_match"],
    }
    return {
        "contracts": contracts,
        "all_pass": all(contracts.values()),
    }


# ---------------------------------------------------------------------------
# 3. Orchestrator
# ---------------------------------------------------------------------------

class ExtensionConfig:
    """Configuration of the extension pipeline."""

    def __init__(self, dmax: int = 8, nmax: int = 40,
                 artifacts_dir: Optional[str] = None):
        self.dmax = dmax
        self.nmax = nmax
        self.artifacts_dir = artifacts_dir


def run_all(cfg: Optional[ExtensionConfig] = None) -> dict:
    """Run the whole extension pipeline E0..E5."""
    if cfg is None:
        cfg = ExtensionConfig()
    t0 = time.time()
    print("扩展耦合流水线：%d 阶段强制耦合" % len(STAGES))

    dag = validate_dag()
    if not dag["valid"]:
        print("DAG 无效:", dag["errors"])
        return {"status": "FAIL", "dag": dag}

    results: Dict[str, dict] = {}
    for name in STAGES:
        if name == "E0_families":
            results[name] = stage_families(cfg.dmax)
        elif name == "E1_proofs":
            results[name] = stage_proofs(cfg.dmax)
        elif name == "E2_bounds":
            results[name] = stage_bounds(results["E0_families"], cfg.dmax,
                                         cfg.nmax)
        elif name == "E3_independent":
            results[name] = stage_independent(results["E0_families"], cfg.dmax)
        elif name == "E4_audit":
            results[name] = stage_audit(results["E0_families"], cfg.dmax)
        elif name == "E5_contract":
            results[name] = stage_contract(results["E1_proofs"],
                                           results["E2_bounds"],
                                           results["E3_independent"],
                                           results["E4_audit"],
                                           results["E0_families"])
        elif name == "E6_report":
            results[name] = {"written": False}  # write later

    contract = results["E5_contract"]["all_pass"]
    status = "PASS" if contract else "FAIL"
    print("  契约检查: %s" % ("PASS" if contract else "FAIL"))

    # E6: write artifacts
    adir = resolve_artifacts_dir(cfg.artifacts_dir)
    os.makedirs(adir, exist_ok=True)
    summary = {
        "status": status,
        "dag": dag,
        "dmax": cfg.dmax,
        "nmax": cfg.nmax,
        "contract": results["E5_contract"],
        "stages_run": list(STAGES.keys()),
        "elapsed_sec": round(time.time() - t0, 2),
        "float_parameters": 0,
    }
    with open(os.path.join(adir, "EXTENSION_PIPELINE_RUN.json"), "w") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    with open(os.path.join(adir, "instantons.json"), "w") as f:
        json.dump(results["E0_families"], f, indent=2, ensure_ascii=False)
    with open(os.path.join(adir, "bounds.json"), "w") as f:
        json.dump(results["E2_bounds"], f, indent=2, ensure_ascii=False)
    with open(os.path.join(adir, "independent.json"), "w") as f:
        json.dump(results["E3_independent"], f, indent=2, ensure_ascii=False)
    with open(os.path.join(adir, "proofs.json"), "w") as f:
        json.dump(results["E1_proofs"], f, indent=2, ensure_ascii=False)
    with open(os.path.join(adir, "audit.json"), "w") as f:
        json.dump(results["E4_audit"], f, indent=2, ensure_ascii=False)
    results["E6_report"] = {"written": True, "dir": adir}

    print("  产物目录: %s" % adir)
    print("  结果: %s  (%.2fs)" % (status, summary["elapsed_sec"]))
    summary["stage_results"] = results
    return summary


# ---------------------------------------------------------------------------
# 4. Module registration and self-check
# ---------------------------------------------------------------------------

EXTENSION_MODULES = [
    ("cy_families", CF, "多族 one-parameter CY 瞬子数引擎"),
    ("rigorous_bounds", RB, "解析收敛半径 + 单调性 + 区间证书"),
    ("independent_path", IP, "剥皮递推 + Ramanujan + p-adic 交叉验证"),
    ("extension_formal_proofs", FP, "sympy 符号形式化证明 P1..P4"),
    ("negative_control_audit", NC, "负控制 + 精度墙 + OEIS + 独立性审计"),
]


def verify_all_modules() -> dict:
    """Self-check: confirm that the five extension modules are importable, have a CLI main, and leak no floating-point parameters.

    This is a sanity check before pipeline startup, preventing missing modules or interface drift.
    """
    checks = []
    for name, mod, desc in EXTENSION_MODULES:
        checks.append({
            "module": name,
            "importable": True,
            "has_main": hasattr(mod, "main"),
            "has_float_dps_param": _has_dps_param(mod),
            "description": desc,
        })
    all_ok = all(c["has_main"] and not c["has_float_dps_param"]
                 for c in checks)
    return {
        "modules": checks,
        "count": len(checks),
        "all_ok": all_ok,
        "note": "五个扩展模块全部可导入、有 CLI、无 dps 精度参数",
    }


def _has_dps_param(mod) -> bool:
    """Check whether a module's main function exposes dps/precision floating-point parameters (it should not)."""
    import inspect
    if not hasattr(mod, "main"):
        return False
    try:
        sig = inspect.signature(mod.main)
        for pname in sig.parameters:
            if "dps" in pname.lower() or "precision" in pname.lower():
                return True
    except (ValueError, TypeError):
        pass
    return False


def list_stages() -> dict:
    """List extension pipeline stages and dependencies (for documentation/audit reference)."""
    return {
        "stages": [
            {"name": name, "desc": spec["desc"],
             "deps": spec["deps"], "produces": spec["produces"]}
            for name, spec in STAGES.items()
        ],
        "edge_count": sum(len(s["deps"]) for s in STAGES.values()),
    }


def resolve_artifacts_dir(explicit: Optional[str] = None) -> str:
    """Resolve the artifact directory: explicit argument > environment variable EXTENSION_ARTIFACTS_DIR > default."""
    if explicit:
        return explicit
    env = os.environ.get("EXTENSION_ARTIFACTS_DIR")
    if env:
        return env
    here = os.path.dirname(os.path.abspath(__file__))
    return os.path.join(here, "extension_artifacts")


def count_extensions() -> dict:
    """Count extension assets: number of modules, pipeline stages, and supported families."""
    return {
        "modules": len(EXTENSION_MODULES),
        "stages": len(STAGES),
        "families": len(CF.FAMILIES),
    }


# ---------------------------------------------------------------------------
# 5. CLI
# ---------------------------------------------------------------------------

def main(argv: Optional[List[str]] = None) -> dict:
    import argparse

    p = argparse.ArgumentParser(description="扩展耦合流水线 E0..E5")
    p.add_argument("--dmax", type=int, default=8, help="最高次数")
    p.add_argument("--nmax", type=int, default=40, help="比值判别阶数")
    p.add_argument("--artifacts-dir", type=str, default=None, help="产物目录")
    p.add_argument("--dag", action="store_true", help="只校验 DAG")
    p.add_argument("--list-stages", action="store_true", help="列出阶段与依赖")
    p.add_argument("--check-modules", action="store_true", help="自检五个扩展模块")
    a = p.parse_args(argv)

    if a.dag:
        dag = validate_dag()
        print(json.dumps(dag, indent=2, ensure_ascii=False))
        return dag
    if a.list_stages:
        stages = list_stages()
        print(json.dumps(stages, indent=2, ensure_ascii=False))
        return stages
    if a.check_modules:
        checks = verify_all_modules()
        print(json.dumps(checks, indent=2, ensure_ascii=False))
        return checks
    cfg = ExtensionConfig(dmax=a.dmax, nmax=a.nmax,
                          artifacts_dir=a.artifacts_dir)
    # pre-startup self-check
    sanity = verify_all_modules()
    if not sanity["all_ok"]:
        print("模块自检失败:", sanity)
        return {"status": "FAIL", "reason": "module sanity check failed"}
    return run_all(cfg)


if __name__ == "__main__":
    main()
