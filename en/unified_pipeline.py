#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Unified pipeline: force the originally scattered 6 routes into a single data-dependency chain.

Problem background
--------
The repository's 37 modules look scattered but are in fact all nodes of the same main chain. The root of the scattering is:
each module fetches data directly from `cy_periods2.prepare_instantons()` / `x18_formal.yukawa111()`
with no unified entry point and no declaration of "who I consume and who I produce".

This module enforces coupling via **data contracts + a stage DAG**:
  - a shared artifact directory `pipeline_artifacts/`; stages pass data only through artifact files;
  - each stage declares consumes (upstream artifacts that must exist) and produces (artifacts of this stage);
  - if a downstream stage's upstream artifact is missing -> FAIL; the coupling is checkable, not a superficial import;
  - validate_dag() checks that the whole DAG has no orphan nodes and no dangling dependencies.

Stage DAG (6 routes -> 6 stages, real dependencies)
-------------------------------------------
  S0 premises   semantic-layer premise tracing (semantic_l1_l2 / semantic_l3)
                consumes: []                        produces: premises.json
  S1 periods    periods and Yukawa (x18_formal / x18_exact)
                consumes: [premises.json]           produces: yukawa.json
  S2 solve      coefficient-domain solving (sr_exact / sr_coefficient / x18_discover)
                consumes: [yukawa.json]             produces: instantons.json
  S3 verify     formal verification (sr_formal_verification / verify_levels /
                portability_check / independence_audit / x18_symbolic_proof)
                consumes: [yukawa.json, instantons.json]  produces: verification.json
  S4 apply      KKLT flux application (flux_vacua2 / flux_light / flux_scan3)
                consumes: [instantons.json]         produces: application.json
                Key coupling point: the nd of Vfun(t1,t2, nd) **comes from the S2 artifact**,
                instead of each calling prepare_instantons() independently.
  S5 present    presentation of results (relation_search / render_magnitude_field / build_pdf)
                consumes: [instantons.json, verification.json]  produces: presentation.json
  S6 bounds     parametric rigorous upper bounds (parametric_bounds / x18_fast / x18_parallel / x18_pade)
                consumes: [instantons.json]              produces: bounds.json
                Key coupling point: verifies |n_{j,k}| <= bound_{j,k}; the upper bound is a
                rigorous mathematical constraint on the main-chain products; the upper-bound N is fully parametric,
                so new configurations can be computed rather than replaying a snapshot.

Parametric control (more than reproduction)
------------------------
  All stages' key parameters are controlled uniformly by PipelineConfig and can be passed via CLI/functions:
    --N 18           Yukawa/period truncation order (S1)
    --dmax 15        coefficient-domain solving order (S2)
    --bounds-N 18    rigorous upper-bound truncation order (S6)
    --bounds-start 8 upper-bound starting degree
  A different parameter set yields a new set of **results**; the pipeline is no longer a fixed snapshot replay.

Honest boundary
--------
  1. This is **workflow coupling**: a unified entry point + data contracts + DAG validation, chaining scattered scripts into
     a reproducible pipeline; it is not forcing physically unrelated things together as imports.
  2. Flux consuming instanton numbers has a real physical basis (KKLT superpotential nonperturbative corrections = instanton terms),
     and semantic tracing is the formalization of the main chain's premises; both are already main-chain nodes.
  3. S6 bounds use a rigorous nonnegative-integer majorant; the upper-bound envelope |n|<=bound is a checkable constraint;
     but the upper bound itself is loose by about 50 orders of magnitude, not a tight bound.
  4. S5's build_pdf is only registered (this delivery does not include PDF building), kept as an optional terminal node of the DAG.
"""
import json
import os
import sys
import time
import argparse
from collections import OrderedDict

HERE = os.path.dirname(os.path.abspath(__file__))
ART = os.path.join(HERE, "pipeline_artifacts")
os.makedirs(ART, exist_ok=True)


def _frac_to_int(v):
    """Fraction/int -> int (only used for artifact serialization)."""
    return int(v)


# ---------------------------------------------------------------------------
# Parametric control: all stages' key parameters are managed centrally and can be overridden via CLI / function calls
# ---------------------------------------------------------------------------
class PipelineConfig:
    """Pipeline parameter configuration. Defaults = verified baseline; changing parameters computes a new configuration, not a snapshot replay."""

    def __init__(self, N=18, dmax=15, bounds_N=None, bounds_start=8,
                 verify=True, fast=False, artifacts_dir=None, moduli="X18",
                 gkz=None):
        self.N = N                                  # S1 Yukawa/period truncation order
        self.dmax = dmax                            # S2 coefficient-domain solving order
        self.bounds_N = bounds_N if bounds_N is not None else N  # S6 upper-bound order
        self.bounds_start = bounds_start            # S6 upper-bound starting degree
        self.verify = verify                        # whether to run S3 formal verification
        self.fast = fast                            # fast mode (alias of --no-verify)
        self.artifacts_dir = artifacts_dir          # artifact directory (None = default pipeline_artifacts)
        self.moduli = moduli                        # S8 universal-constraint moduli representation
        self.gkz = gkz                              # GKZ charge vector; when set, overrides --moduli data source

    @classmethod
    def from_args(cls, argv=None):
        p = argparse.ArgumentParser(description="参数化统一流水线（上界已耦合）")
        p.add_argument("--N", type=int, default=18, help="Yukawa/周期截断阶（默认 18）")
        p.add_argument("--dmax", type=int, default=15, help="系数域求解阶（默认 15）")
        p.add_argument("--bounds-N", type=int, default=None,
                       help="严格上界截断阶（默认与 N 相同）")
        p.add_argument("--bounds-start", type=int, default=8, help="上界起始度（默认 8）")
        p.add_argument("--no-verify", action="store_true", help="跳过 S3 形式化验证")
        p.add_argument("--bounds-only", action="store_true",
                       help="只跑 S6 上界（需已存在 instantons.json）")
        p.add_argument("--artifacts-dir", type=str, default=None,
                       help="artifact directory (default pipeline_artifacts; isolates configurations)")
        p.add_argument("--moduli", type=str, default="X18",
                       help="specify moduli, driving all 10 stages: "
                            "quintic/sextic/octic/dectic/X18 (aliases CY3_h11_1->quintic, "
                            "CY3_h11_2->X18). Abstract representations CY4_h11_1/CY5_h11_1 "
                            "have no data and cannot drive the pipeline")
        p.add_argument("--gkz", type=str, default=None,
                       help="GKZ charge vector. One parameter: '5,-1,-1,-1,-1,-1'; "
                            "two parameters: '6,-1,-2,-3;3,-1,-1,-1' (semicolon-separated "
                            "charge rows, general two-parameter engine, legal charges "
                            "all-integral, illegal charges rejected). Overrides --moduli")
        a = p.parse_args(argv)
        return cls(N=a.N, dmax=a.dmax, bounds_N=a.bounds_N,
                   bounds_start=a.bounds_start,
                   verify=not a.no_verify and not a.bounds_only,
                   fast=a.no_verify, artifacts_dir=a.artifacts_dir,
                   moduli=a.moduli, gkz=a.gkz)

    def as_dict(self):
        return {"N": self.N, "dmax": self.dmax, "bounds_N": self.bounds_N,
                "bounds_start": self.bounds_start, "verify": self.verify,
                "fast": self.fast, "artifacts_dir": self.artifacts_dir,
                "moduli": self.moduli, "gkz": self.gkz}


# ---------------------------------------------------------------------------
# Data contracts: stage -> (consumes, produces, description)
# ---------------------------------------------------------------------------
STAGES = OrderedDict([
    ("S0_premises", {
        "label": "语义层前提溯源",
        "modules": ["semantic_l1_l2.py", "semantic_l3.py"],
        "consumes": [],
        "produces": ["premises.json"],
        "runner": "stage_premises",
    }),
    ("S1_periods", {
        "label": "周期与 Yukawa 生成",
        "modules": ["x18_formal.py", "x18_exact.py", "cy_periods.py", "cy_periods2.py",
                    "cy_periods_x18.py", "symbolic_geometry.py", "symbolic_geometry2.py",
                    "metric_reconstruct.py", "metric_reconstruct2.py",
                    "moduli_backend.py", "gkz_native.py", "gkz_backend.py",
                    "gkz_two_param.py", "gkz_frobenius.py", "gkz_general_two_param.py",
                    "gkz_two_param_backend.py"],
        "consumes": ["premises.json"],
        "produces": ["yukawa.json"],
        "runner": "stage_periods",
    }),
    ("S2_solve", {
        "label": "系数域求解（主引擎）",
        "modules": ["sr_exact_solver.py", "sr_coefficient_solver.py", "x18_discover.py",
                    "x18_interval.py"],
        "consumes": ["yukawa.json"],
        "produces": ["instantons.json"],
        "runner": "stage_solve",
    }),
    ("S3_verify", {
        "label": "形式化验证与审计",
        "modules": ["sr_formal_verification.py", "verify_levels.py", "portability_check.py",
                    "independence_audit.py", "x18_symbolic_proof.py", "verify_paper_claims.py",
                    "equation_basis.py", "cy_families.py", "rigorous_bounds.py",
                    "independent_path.py", "extension_formal_proofs.py",
                    "negative_control_audit.py", "extension_pipeline.py",
                    "moduli_verify.py", "verify_gkz_native.py", "verify_gkz_two_param.py", "verify_gkz_frobenius.py",
                    "method_input_scope.py", "method_input_widening.py",
                    "independent_reproduction.py", "x18_jit_engine.py",
                    "jit_speedup.py", "formal_discovery.py", "formal_discovery_2param.py", "formal_discovery_sparse.py"],
        "consumes": ["yukawa.json", "instantons.json"],
        "produces": ["verification.json"],
        "runner": "stage_verify",
    }),
    ("S4_apply", {
        "label": "KKLT flux 应用",
        "modules": ["flux_vacua.py", "flux_vacua2.py", "flux_final.py", "flux_light.py",
                    "flux_scan3.py", "flux_plot3.py", "flux_vacua_run.py",
                    "flux_final_run.py", "finalize_flux.py"],
        "consumes": ["instantons.json"],
        "produces": ["application.json"],
        "runner": "stage_apply",
    }),
    ("S5_present", {
        "label": "成果呈现与结构分析",
        "modules": ["relation_search.py", "render_magnitude_field.py", "build_pdf.py"],
        "consumes": ["instantons.json", "verification.json"],
        "produces": ["presentation.json"],
        "runner": "stage_present",
    }),
    ("S6_bounds", {
        "label": "参数化严格上界（可算新配置）",
        "modules": ["parametric_bounds.py", "x18_fast.py", "x18_parallel.py", "x18_pade.py"],
        "consumes": ["instantons.json"],
        "produces": ["bounds.json"],
        "runner": "stage_bounds",
    }),
    ("S7_morphology", {
        "label": "缠绕形态解码（每个 n 的几何内容）",
        "modules": ["wrapping_morphology.py", "export_morphology_data.py",
                    "build_morphology_html.py", "bounded_sr.py",
                    "build_wrapping_visual.py", "build_bps_curves.py",
                    "build_highest_order.py", "build_moduli_geometry.py",
                    "build_precision_wall.py"],
        "consumes": ["instantons.json", "bounds.json"],
        "produces": ["morphology.json"],
        "runner": "stage_morphology",
    }),
    ("S8_universal", {
        "label": "Universal covering-integrality constraint (any moduli representation)",
        "modules": ["universal_constraint.py", "universal_real_verify.py"],
        "consumes": ["yukawa.json"],
        "produces": ["universal.json"],
        "runner": "stage_universal",
    }),
    ("S9_universal_cross", {
        "label": "Universal cross-constraint (multiple tensor channels cross-check)",
        "modules": ["universal_cross.py"],
        "consumes": ["instantons.json"],
        "produces": ["universal_cross.json"],
        "runner": "stage_universal_cross",
    }),
])


def artifact_path(name):
    return os.path.join(ART, name)


def read_artifact(name):
    p = artifact_path(name)
    if not os.path.exists(p):
        raise FileNotFoundError("上游产物缺失: %s（阶段耦合要求先运行产出它的阶段）" % p)
    with open(p) as f:
        return json.load(f)


def write_artifact(name, data):
    with open(artifact_path(name), "w") as f:
        json.dump(data, f, indent=2, ensure_ascii=False)


def validate_dag():
    """Validate the DAG: every consumes is satisfied by some upstream produces; no duplicate artifacts."""
    produced = set()
    problems = []
    for stage, spec in STAGES.items():
        for c in spec["consumes"]:
            if c not in produced:
                problems.append("%s 消费 %s，但无上游阶段产出它" % (stage, c))
        for p in spec["produces"]:
            if p in produced:
                problems.append("%s 重复产出 %s" % (stage, p))
            produced.add(p)
    # Coverage: every .py in the repository must belong to exactly one stage
    covered = set()
    for spec in STAGES.values():
        for m in spec["modules"]:
            if m in covered:
                problems.append("模块 %s 被登记到多个阶段" % m)
            covered.add(m)
    all_py = {f for f in os.listdir(HERE) if f.endswith(".py")
              and f not in ("unified_pipeline.py",)}
    missing = all_py - covered - {"x18_formal.py", "x18_exact.py"}
    # x18_formal/exact are already in S1; the duplicate declaration above is only a safeguard
    return {
        "stages": len(STAGES),
        "produced_artifacts": sorted(produced),
        "registered_modules": len(covered),
        "unregistered_modules": sorted(missing),
        "problems": problems,
        "ok": not problems and not missing,
    }


# ---------------------------------------------------------------------------
# Stage implementations: pass data only through artifacts (enforced coupling)
# ---------------------------------------------------------------------------
def stage_premises(cfg):
    """S0: premise tracing. Check that semantic-stage artifacts exist and register the premise sources."""
    sem_md = os.path.join(HERE, "results2", "X18_RIGOR.md")
    data = {
        "stage": "S0_premises",
        "semantic_sources": ["semantic_l1_l2.py (GKZ 电荷/基础周期系数)",
                             "semantic_l3.py (Yukawa T1-T4 闭式)"],
        "formal_note": "从定义多项式独立推导，替代 CFKMP 转写前提",
        "artifact_present": os.path.exists(sem_md),
    }
    write_artifact("premises.json", data)
    return data


def _backend(cfg):
    """Get the unified backend from --gkz / --moduli (data source for all stages).

    When --gkz is set, the data source switches to the zero-family-table GKZ
    native engine (built from the charge vector); otherwise the --moduli
    pre-registered family table is used. Both paths share one interface, so
    all 10 stages are agnostic.
    """
    sys.path.insert(0, HERE)
    import moduli_backend as MB
    if cfg.gkz:
        return MB.get_backend("gkz:" + cfg.gkz)
    return MB.get_backend(cfg.moduli)


def stage_periods(cfg):
    """S1: consume premises, generate Yukawa coefficients from the --moduli backend GKZ data.

    Before the refactor this hard-wired x18_exact.yukawa111; now quintic/sextic/
    octic/dectic/X18 are all computed by the unified backend, with one-parameter
    families mapped to (j,0) (compatible with the "j,k" format).
    """
    pre = read_artifact("premises.json")
    b = _backend(cfg)
    N = cfg.N
    y = b.yukawa_coeffs(N)
    coeffs = {"%d,%d" % k: _frac_to_int(v) for k, v in y.items() if v.denominator == 1}
    data = {
        "stage": "S1_periods",
        "consumes_premises": pre["stage"],
        "moduli": b.as_dict(),
        "classical_yukawa": str(b.classical()),
        "N": N,
        "num_coeffs": len(coeffs),
        "all_integer": all(v.denominator == 1 for v in y.values()),
        "coefficients": coeffs,
    }
    write_artifact("yukawa.json", data)
    return {k: data[k] for k in ("stage", "consumes_premises", "N", "num_coeffs",
                                 "all_integer")}


def stage_solve(cfg):
    """S2: consume yukawa, solve exactly for instanton numbers (coefficient-domain Möbius inversion).

    Before the refactor this hard-wired sr_exact_solver (X18 only); now data comes
    from the --moduli backend and any registered family uses the same Fraction
    constructive solver.
    """
    yart = read_artifact("yukawa.json")
    b = _backend(cfg)
    n = b.instantons(yart["N"], cfg.dmax)
    inst = {"%d,%d" % k: _frac_to_int(v) for k, v in n.items() if v.denominator == 1}
    noninteger = sum(1 for v in n.values() if v.denominator != 1)
    data = {
        "stage": "S2_solve",
        "consumes_yukawa": yart["stage"],
        "moduli": b.as_dict(),
        "constructive_integrality": noninteger == 0,
        "num_noninteger": noninteger,
        "num_unknowns": len(inst),
        "instantons": inst,
    }
    write_artifact("instantons.json", data)
    return {k: data[k] for k in ("stage", "consumes_yukawa",
                                 "constructive_integrality", "num_unknowns")}


def stage_verify(cfg):
    """S3: consume yukawa + instantons, run the formal verification suite.

    X18 keeps the original seven-level suite (sr_formal_verification, with the
    authoritative-table three-way cross); other families use moduli_verify
    (same seven-level semantics, unified backend as data source).
    """
    read_artifact("yukawa.json")
    inst = read_artifact("instantons.json")
    sys.path.insert(0, HERE)
    b = _backend(cfg)
    if b.key == "X18":
        import sr_formal_verification as V
        ok = V.main()
        verifier = "sr_formal_verification (X18 authoritative table)"
    else:
        import moduli_verify as MV
        rep = MV.full_verify(b.key, N=cfg.N, dmax=cfg.dmax)
        ok = rep["all_pass"]
        write_artifact("MODULI_VERIFY.json", rep)
        verifier = "moduli_verify (generic, %s)" % b.key
    # S3 enhancement: full input-widening verification (same --gkz charge as the main chain),
    # so the parameterized main pipeline reproduces widening in one run
    widening = {"ran": False}
    if cfg.gkz:
        try:
            import method_input_widening as W
            wres = W.main(["--gkz", cfg.gkz, "--dmax", str(cfg.dmax), "--N", str(cfg.N)])
            widening = {
                "ran": True, "gkz": wres["gkz"], "rank": wres["rank"],
                "solvable_after_widening": wres["solvable_after_widening"],
                "total_types": wres["total_types"],
                "all_pass": wres["solvable_after_widening"] == wres["total_types"] - 1,
            }
        except Exception as exc:
            widening = {"ran": True, "all_pass": False, "error": str(exc)}
    # S3 enhancement: two-parameter blind formal discovery (2D data -> charge matrix -> instantons),
    # so the main chain reproduces the inverse capability in one run
    try:
        import formal_discovery_2param as F2
        fd = F2.main()
        formal2 = {
            "ran": True,
            "all_discovered": fd["all_discovered"],
            "all_holdout_clean": fd["all_holdout_clean"],
            "all_charge_unique": fd["all_charge_unique"],
            "all_instanton_roundtrip": fd["all_instanton_roundtrip"],
            "no_false_discovery": fd["no_false_discovery"],
        }
    except Exception as exc:
        formal2 = {"ran": True, "all_pass": False, "error": str(exc)}
    # S3 enhancement: robust formal discovery from partial observations (unique charge recovery from missing period data)
    try:
        import formal_discovery_sparse as FD
        fs = FD.main()
        formal_sparse = {"ran": True, "all_strong_ok": fs["all_strong_ok"]}
    except Exception as exc:
        formal_sparse = {"ran": True, "all_pass": False, "error": str(exc)}
    data = {
        "stage": "S3_verify",
        "consumes_yukawa": True,
        "consumes_instantons": inst["stage"],
        "moduli": b.as_dict(),
        "verifier": verifier,
        "formal_verification_all_pass": ok,
        "levels": 7,
        "input_widening": widening,
        "formal_discovery_2param": formal2,
        "formal_discovery_sparse": formal_sparse,
    }
    write_artifact("verification.json", data)
    return data


def stage_apply(cfg):
    """S4: consume instantons, feed the main-chain instanton numbers into the flux/Kähler potential (the real coupling point).

    Before the refactor this hard-wired X18 literature instanton values and used
    only the two-field eK_inv; now nd comes entirely from the S2 artifact, with
    one Kähler channel for one-parameter families and two fields for two-parameter.
    """
    inst_art = read_artifact("instantons.json")
    sys.path.insert(0, HERE)
    import numpy as np
    b = _backend(cfg)

    # Low-order instanton numbers are taken directly from the main-chain artifact (dmax<=3 subset) — no hard-coded literature values
    nd = {}
    for kk, vv in inst_art["instantons"].items():
        j, k = map(int, kk.split(","))
        if 1 <= j <= 3 and 0 <= k <= 3 and j + k <= 3 and k >= 0:
            nd[(j, k)] = float(vv)

    if b.rank == 2:
        from cy_periods2 import eK_inv
        t1, t2 = 1j * 1.2, 1j * 1.3
        E = eK_inv(t1, t2, nd, dmax=3)

        def K(a, bb):
            return -np.log(eK_inv(a, bb, nd, dmax=3) + 0.0)

        h = 1e-4
        dK1 = 0.5 * ((K(t1+h, t2) - K(t1-h, t2)) / (2*h)
                     - 1j * (K(t1+1j*h, t2) - K(t1-1j*h, t2)) / (2*h))
        W0, A1, a1 = 0.1, 1.0, 1.0
        e1 = np.exp(2j*np.pi*a1*t1)
        W = W0 + A1 * e1
        DW1 = 2j*np.pi*a1*A1*e1 + dK1*W
        ek_sample = float(np.real(E))
        channels = 2
    else:
        # One-parameter family: single Kähler channel K=-log(eK), instantons from the (j,0) component of the main chain
        fam_key = b.key
        t = 1j * 1.2
        kappa = int(b.classical())
        ek = (4.0 / 3.0) * kappa * (t.imag ** 3)
        for (j, kk), nv in nd.items():
            if kk == 0:
                Q = np.exp(2j * np.pi * j * t)
                ek += float(j ** 3) * nv * float(np.real(Q / (1 - Q)))
        ek_sample = float(np.real(ek))
        W0, A1, a1, DW1 = 0.1, 1.0, 1.0, 0.0
        channels = 1

    data = {
        "stage": "S4_apply",
        "consumes_instantons": inst_art["stage"],
        "moduli": b.as_dict(),
        "nd_from_pipeline": len(nd),
        "kähler_channels": channels,
        "eK_at_sample": ek_sample,
        "sample_superpotential_W0": W0,
        "coupling_proof": "flux/Kähler potential instanton input nd comes entirely from the S2 artifact instantons.json, "
                          "no hard-coded literature values; one/two-field switched by --moduli backend rank",
    }
    write_artifact("application.json", data)
    return data


def stage_present(cfg):
    """S5: consume instantons + verification, register the presentation layer."""
    inst = read_artifact("instantons.json")
    ver = read_artifact("verification.json")
    data = {
        "stage": "S5_present",
        "consumes_instantons": inst["stage"],
        "consumes_verification": ver["stage"],
        "num_numbers": len(inst["instantons"]),
        "presentation_modules": ["relation_search.py", "render_magnitude_field.py", "build_pdf.py"],
        "note": "build_pdf 仅登记为可选末端节点（本交付不含 PDF）",
    }
    write_artifact("presentation.json", data)
    return data


def stage_bounds(cfg):
    """S6: consume instantons, compute rigorous upper bounds for the --moduli backend and verify |n|<=bound.

    X18 keeps the original parametric_bounds (MajorRing); other families use
    the unified backend's majorant-inversion upper bounds. The envelope check
    stitches the upper bounds to the main-chain instanton numbers.
    """
    inst_art = read_artifact("instantons.json")
    sys.path.insert(0, HERE)
    b = _backend(cfg)
    if b.key == "X18":
        import parametric_bounds as PB
        bounds = PB.compute_bounds(cfg.bounds_N, cfg.bounds_start)
        env = PB.envelope_check(bounds, inst_art["instantons"])
        data = PB.public_report(bounds, env)
        upper_source = "parametric_bounds (X18 MajorRing)"
    else:
        bounds = b.upper_bounds(cfg.bounds_N, cfg.dmax)
        env = b.envelope_check(inst_art["instantons"], bounds)
        data = {"bounds": bounds, "envelope_check": env,
                "num_bounds": len(bounds)}
        upper_source = "moduli_backend majorant (%s)" % b.key
    data.update({
        "stage": "S6_bounds",
        "consumes_instantons": inst_art["stage"],
        "moduli": b.as_dict(),
        "upper_source": upper_source,
        "parameterized": True,
        "input_params": {"bounds_N": cfg.bounds_N, "bounds_start": cfg.bounds_start},
    })
    # Envelope contract violation -> stage FAIL (real coupling constraint)
    if not env["all_satisfied"]:
        raise RuntimeError("upper-bound envelope violated %d items: %s" %
                           (env["violations"], env.get("violation_detail", [])[:3]))
    write_artifact("bounds.json", data)
    return data


def stage_morphology(cfg):
    """S7: consume instantons + bounds, decode each instanton number into a wrapping morphology,
    and cross-check the morphology reconstruction (n -> y111 term-by-term Fraction equality) + negative control.

    This is the confluence of "upper bounds integrated into the verification end" and "what morphology each number represents":
      - wrapping morphologies come from the S2 instanton numbers (real data dependency);
      - the upper-bound envelope comes from S6 (bounds.json) as a provable interval upper bound for each morphology;
      - morphology reconstruction must return term-by-term to S1's y111, otherwise FAIL.
    """
    inst_art = read_artifact("instantons.json")
    bounds_art = read_artifact("bounds.json")
    sys.path.insert(0, HERE)
    import wrapping_morphology as W
    from fractions import Fraction as Fr

    n = {tuple(map(int, k.split(","))): Fr(int(v))
         for k, v in inst_art["instantons"].items()}
    b = _backend(cfg)
    if b.key == "X18":
        # X18 keeps the original cross-check (internal x18_exact.yukawa111 authority table)
        xcheck = W.crosscheck_reconstruction(n, cfg.N, cfg.dmax)
        neg = W.negative_control(n, cfg.N, cfg.dmax)
    else:
        # Other families (one-parameter + general two-parameter charges): independent
        # reconstruction check against the backend GKZ yukawa (same scope, no hard-wired y111)
        # Keys are uniformly (j,k): one-parameter backends return (j,0), two-parameter (j,k).
        y_gkz = b.yukawa_coeffs(cfg.N)
        y_rec = W.reconstruct_y111_from_morphologies(n, cfg.dmax)
        keys = sorted(k for k in set(y_gkz) | set(y_rec)
                      if k != (0, 0)
                      and (k[0] if len(k) == 1 else k[0] + k[1]) <= cfg.dmax)
        bad = [k for k in keys if y_gkz.get(k, Fr(0)) != y_rec.get(k, Fr(0))]
        xcheck = {"path_A": "moduli_backend GKZ yukawa (%s)" % b.key,
                  "path_B": "morphology reconstruction (Lambert from n)",
                  "coeffs_compared": len(keys), "exact_matches": len(keys) - len(bad),
                  "mismatches": len(bad), "all_match": len(bad) == 0}
        # Negative control: sabotage one n, reconstruction must mismatch
        probe = next((k for k in n if k[0] >= 2), None)
        n_bad = dict(n)
        if probe:
            n_bad[probe] = n[probe] * 2
        y_bad = W.reconstruct_y111_from_morphologies(n_bad, cfg.dmax)
        bad_detected = any(y_gkz.get(k, Fr(0)) != y_bad.get(k, Fr(0)) for k in keys)
        neg = {"test": "negative control", "detected": bad_detected,
               "sabotaged_class": list(probe) if probe else None}
    formal = W.formal_covering_identity()
    # Upper-bound envelope: each morphology n must lie in [-bound, bound] (consuming S6 data)
    env_ok = bounds_art.get("envelope_check", {}).get("all_satisfied", False)
    all_pass = xcheck["all_match"] and formal["all_hold"] and neg["detected"] and env_ok
    data = {
        "stage": "S7_morphology",
        "consumes_instantons": inst_art["stage"],
        "consumes_bounds": bounds_art["stage"],
        "moduli": b.as_dict(),
        "num_morphologies": len(n),
        "reconstruction_crosscheck": xcheck,
        "covering_identity": formal["all_hold"],
        "negative_control_detected": neg["detected"],
        "upper_bound_envelope_pass": env_ok,
        "all_pass": all_pass,
        "note": "每个 n_{j,k} -> [C]=j[C1]+k[C2] + 张量权重 + m重覆盖塔；"
                "上界给出每个形态的可证区间上界。",
    }
    write_artifact("morphology.json", data)
    if not all_pass:
        raise RuntimeError("morphology stage contract violated: recon=%s formal=%s neg=%s env=%s" %
                           (xcheck["all_match"], formal["all_hold"], neg["detected"], env_ok))
    return data


def stage_universal(cfg):
    """S8: universal covering-integrality constraint. Consumes yukawa.json (S1
    real GKZ coefficients), verifies the verification-side lattice constraint
    under the moduli representation selected by --moduli (new stage, works for
    any CY dimension)."""
    yart = read_artifact("yukawa.json")
    sys.path.insert(0, HERE)
    import universal_constraint as U
    from fractions import Fraction as F

    b = _backend(cfg)
    rep = U.get_representation(b.rep_name())
    c_all = {tuple(map(int, k.split(","))): F(int(v))
             for k, v in yart["coefficients"].items()}
    # Truncation boundary effect: y111 is truncated at j+k<=N, and boundary
    # lattice points lack higher-order Möbius terms. Verify only the interior
    # j+k<=N-3 (same convention as universal_real_verify's N=dmax+3).
    verify_dmax = max(1, cfg.N - 3)
    c_inner = {k: v for k, v in c_all.items() if sum(k) <= verify_dmax}
    # Project by representation rank: rank=1 takes the k=0 component
    # (one-parameter C111 along the first direction); rank=2 keeps all.
    if rep.rank == 1:
        c = {(k[0],): v for k, v in c_inner.items() if len(k) >= 2 and k[1] == 0}
    else:
        c = c_inner
    cert = U.certify_from_coefficients(c, rep, verify_dmax)
    neg = U.negative_control(c, rep)
    adm = U.admissible_exponents(c, rep.rank, pmax=max(8, rep.weight_exponent + 2),
                                 dmax=verify_dmax)
    all_pass = cert.all_pass and neg["detected"]
    data = {
        "stage": "S8_universal",
        "consumes_yukawa": yart["stage"],
        "moduli": b.as_dict(),
        "moduli_representation": rep.as_dict(),
        "verify_dmax": verify_dmax,
        "truncation_margin": "verify only j+k<=N-3 to avoid boundary Möbius truncation",
        "num_lattice_points": cert.num_keys,
        "constructive_integrality": cert.integrality_all,
        "congruence_criterion": cert.congruence_all,
        "forward_closure": cert.forward_closure,
        "mobius_matrix_identity": cert.mobius_matrix_identity,
        "negative_control_detected": neg["detected"],
        "admissible_exponents": adm["admissible_p"],
        "upper_bound_note": adm["note"],
        "all_pass": all_pass,
    }
    write_artifact("universal.json", data)
    if not all_pass:
        raise RuntimeError("universal-constraint stage contract violated: %s" % data)
    return data


def stage_universal_cross(cfg):
    """S9: universal cross-constraint. Consumes S2 instantons, cross-checks via --moduli representation."""
    iart = read_artifact("instantons.json")
    sys.path.insert(0, HERE)
    import universal_cross as X
    from fractions import Fraction as F

    b = _backend(cfg)
    rep = X.from_moduli(b.rep_name())
    verify_dmax = max(1, cfg.dmax - 3)
    keys = X.keys_for_cross(rep.rank, verify_dmax)
    n = {}
    for k in keys:
        if rep.rank == 1:
            key = "%d,0" % k[0]
        else:
            key = ",".join(str(v) for v in k)
        if key in iart["instantons"]:
            n[k] = F(int(iart["instantons"][key]))
    keys = [k for k in keys if k in n]

    cross = X.cross_verify(n, rep, keys)
    neg = X.negative_control(n, rep, keys)
    ident = X.identity_test(n, rep, keys)
    free = X.negative_free_control(n, rep, keys)
    all_pass = (cross["all_pass"] and
                neg["result"] in ("PASS", "N/A") and
                ident["result"] in ("PASS", "N/A"))
    data = {
        "stage": "S9_universal_cross",
        "consumes_instantons": iart["stage"],
        "moduli": b.as_dict(),
        "moduli_representation": rep.as_dict(),
        "verify_dmax": verify_dmax,
        "num_keys": len(keys),
        "num_channels": cross["num_channels"],
        "integrality_all": cross["integrality_all"],
        "cross_consistent": cross["cross_consistent"],
        "recovery_all": cross["recovery_all"],
        "corruption_localized": neg["detected"],
        "corruption_num_affected": neg["num_affected"],
        "other_channels_clean": neg["other_channels_clean"],
        "channel_identity_unique": ident["weight_uniquely_identified"],
        "negative_free_drift": free["num_drift"],
        "all_pass": all_pass,
    }
    write_artifact("universal_cross.json", data)
    if not all_pass:
        raise RuntimeError("universal-cross stage contract violated: %s" % data)
    return data


RUNNERS = {
    "stage_premises": stage_premises,
    "stage_periods": stage_periods,
    "stage_solve": stage_solve,
    "stage_verify": stage_verify,
    "stage_apply": stage_apply,
    "stage_present": stage_present,
    "stage_bounds": stage_bounds,
    "stage_morphology": stage_morphology,
    "stage_universal": stage_universal,
    "stage_universal_cross": stage_universal_cross,
}


def run_all(cfg=None, bounds_only=False):
    """Execute the whole pipeline end-to-end. cfg=None uses the default config; bounds_only runs only S6."""
    global ART
    cfg = cfg or PipelineConfig()
    if cfg.artifacts_dir:
        ART = cfg.artifacts_dir if os.path.isabs(cfg.artifacts_dir) else os.path.join(HERE, cfg.artifacts_dir)
        os.makedirs(ART, exist_ok=True)
    dag = validate_dag()
    print("=" * 72)
    print("参数化统一流水线：%d 阶段强制耦合，上界已纳入" % len(STAGES))
    print("=" * 72)
    print("  参数: N=%d, dmax=%d, bounds_N=%d, bounds_start=%d, verify=%s, moduli=%s, gkz=%s" %
          (cfg.N, cfg.dmax, cfg.bounds_N, cfg.bounds_start, cfg.verify, cfg.moduli,
           cfg.gkz if cfg.gkz else "(off)"))
    print("  DAG 校验: %s (%d 阶段, %d 模块登记)" %
          ("PASS" if dag["ok"] else "FAIL", dag["stages"], dag["registered_modules"]))
    if not dag["ok"]:
        for p in dag["problems"]:
            print("    ! " + p)
        return False
    t0 = time.time()
    results = OrderedDict()
    stages = STAGES.items()
    if bounds_only:
        stages = [(k, v) for k, v in stages if k == "S6_bounds"]
    for stage, spec in stages:
        if stage == "S3_verify" and not cfg.verify:
            # Still write a placeholder artifact so downstream dependencies are satisfied; counted as PASS (explicitly marked skipped)
            write_artifact("verification.json", {"stage": "S3_verify", "skipped": True})
            print("  [SKIP] %-16s %s (占位产物已写)" % (stage, spec["label"]))
            results[stage] = "skipped"
            continue
        t = time.time()
        try:
            RUNNERS[spec["runner"]](cfg)
            print("  [PASS] %-16s %-22s (%.1fs)" % (stage, spec["label"], time.time()-t))
            results[stage] = True
        except Exception as exc:  # noqa: BLE001
            print("  [FAIL] %-16s %s: %s" % (stage, type(exc).__name__, exc))
            results[stage] = False
            break
    ok = all(v is not False for v in results.values()) and len(results) == len(list(stages))
    print("=" * 72)
    print("  PIPELINE:", "PASS — 所有阶段经数据契约耦合，产物逐阶段流转" if ok else "FAIL")
    print("  elapsed %.1fs, artifacts -> %s" % (time.time()-t0, ART))
    print("=" * 72)
    with open(artifact_path("PIPELINE_RUN.json"), "w") as f:
        json.dump({"dag": dag, "results": results, "all_pass": ok,
                   "config": cfg.as_dict()}, f, indent=2, ensure_ascii=False)
    return ok


if __name__ == "__main__":
    cfg = PipelineConfig.from_args()
    bounds_only = "--bounds-only" in sys.argv
    sys.exit(0 if run_all(cfg, bounds_only=bounds_only) else 1)
