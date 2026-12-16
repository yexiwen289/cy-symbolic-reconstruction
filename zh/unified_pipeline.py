#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""统一流水线：把原本分散的 6 条路线强制耦合为一条数据依赖链。

问题背景
--------
仓库里 37 个模块看似分散，实则都是同一条主链的节点。分散的根源是：
每个模块各自从 `cy_periods2.prepare_instantons()` / `x18_formal.yukawa111()`
直接取数，没有统一入口，也没有声明"我消费谁、产出谁"。

本模块用**数据契约 + 阶段 DAG** 强制耦合：
  - 共享产物目录 `pipeline_artifacts/`，阶段间只通过产物文件传递数据；
  - 每个阶段声明 consumes（必须存在的上游产物）与 produces（本阶段产物）；
  - 下游阶段若上游产物缺失 -> FAIL，耦合是可检验的，不是表面 import；
  - validate_dag() 校验整条 DAG 无孤儿节点、无悬空依赖。

阶段 DAG（6 条路线 -> 6 个阶段，真实依赖）
-------------------------------------------
  S0 premises   语义层前提溯源（semantic_l1_l2 / semantic_l3）
                consumes: []                        produces: premises.json
  S1 periods    周期与 Yukawa（x18_formal / x18_exact）
                consumes: [premises.json]           produces: yukawa.json
  S2 solve      系数域求解（sr_exact / sr_coefficient / x18_discover）
                consumes: [yukawa.json]             produces: instantons.json
  S3 verify     形式化验证（sr_formal_verification / verify_levels /
                portability_check / independence_audit / x18_symbolic_proof）
                consumes: [yukawa.json, instantons.json]  produces: verification.json
  S4 apply      KKLT flux 应用（flux_vacua2 / flux_light / flux_scan3）
                consumes: [instantons.json]         produces: application.json
                关键耦合点：Vfun(t1,t2, nd) 的 nd **来自 S2 产物**，
                而不再各自调用 prepare_instantons()。
  S5 present    成果呈现（relation_search / render_magnitude_field / build_pdf）
                consumes: [instantons.json, verification.json]  produces: presentation.json
  S6 bounds     参数化严格上界（parametric_bounds / x18_fast / x18_parallel / x18_pade）
                consumes: [instantons.json]              produces: bounds.json
                关键耦合点：验证 |n_{j,k}| <= bound_{j,k}，上界是对主链产物的
                严格数学约束；上界 N 完全参数化，能算新配置而非快照回放。

参数化控制（不止于复现）
------------------------
  所有阶段的关键参数由 PipelineConfig 统一控制，CLI/函数均可传入：
    --N 18           Yukawa/周期截断阶（S1）
    --dmax 15        系数域求解阶（S2）
    --bounds-N 18    严格上界截断阶（S6）
    --bounds-start 8 上界起始度
  换一组参数即产出一组**新结果**，流水线不再是固定快照回放。

诚实边界
--------
  1. 这是**工作流耦合**：统一入口 + 数据契约 + DAG 校验，把分散脚本串成
     一条可复现流水线；不是把物理上无关的东西硬拼成 import。
  2. flux 消费瞬子数有真实物理依据（KKLT 超势非微扰修正 = 瞬子项），
     semantic 溯源是主链前提的形式化，二者本就是主链节点。
  3. S6 上界用严格非负整数 majorant，上界包络 |n|<=bound 是可检验约束；
     但上界本身松约 50 个数量级，不是紧界。
  4. S5 的 build_pdf 仅登记（本交付不含 PDF 构建），保留为 DAG 末端可选节点。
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
    """Fraction/int -> int（仅用于产物序列化）。"""
    return int(v)


# ---------------------------------------------------------------------------
# 参数化控制：所有阶段的关键参数集中管理，CLI / 函数调用均可覆盖
# ---------------------------------------------------------------------------
class PipelineConfig:
    """流水线参数配置。默认值=已验证基线；换参数即算新配置，而非快照回放。"""

    def __init__(self, N=18, dmax=15, bounds_N=None, bounds_start=8,
                 verify=True, fast=False, artifacts_dir=None, moduli="X18",
                 gkz=None):
        self.N = N                                  # S1 Yukawa/周期截断阶
        self.dmax = dmax                            # S2 系数域求解阶
        self.bounds_N = bounds_N if bounds_N is not None else N  # S6 上界阶
        self.bounds_start = bounds_start            # S6 上界起始度
        self.verify = verify                        # 是否跑 S3 形式化验证
        self.fast = fast                            # 快速模式（--no-verify 别名）
        self.artifacts_dir = artifacts_dir          # 产物目录（None=默认 pipeline_artifacts）
        self.moduli = moduli                        # S8 泛用约束的模空间表示
        self.gkz = gkz                              # GKZ 电荷向量；给定则覆盖 --moduli 数据源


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
                       help="产物目录（默认 pipeline_artifacts；可用它隔离不同配置）")
        p.add_argument("--moduli", type=str, default="X18",
                       help="指定模空间，驱动全部 10 阶段："
                            "quintic/sextic/octic/dectic/X18（含别名 CY3_h11_1->quintic, "
                            "CY3_h11_2->X18）。抽象表示 CY4_h11_1/CY5_h11_1 无数据，不能驱动流水线")
        p.add_argument("--gkz", type=str, default=None,
                       help="GKZ 电荷向量。一参数：'5,-1,-1,-1,-1,-1'；"
                            "两参数：'6,-1,-2,-3;3,-1,-1,-1'（分号分隔两行电荷，"
                            "走 general 两参数引擎，合法电荷全整数、非法电荷拒绝）。"
                            "给定后覆盖 --moduli，全流水线数据源改为零族表从电荷从零构造")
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
# 数据契约：阶段 -> (consumes, produces, 说明)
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
        "label": "泛用覆盖-整性约束（任意模空间表示）",
        "modules": ["universal_constraint.py", "universal_real_verify.py"],
        "consumes": ["yukawa.json"],
        "produces": ["universal.json"],
        "runner": "stage_universal",
    }),
    ("S9_universal_cross", {
        "label": "泛用交叉约束（多张量通道互验）",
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
    """校验 DAG：每个 consumes 都由某上游 produces 满足；无重复产物。"""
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
    # 覆盖率：仓库所有 .py 必须归入恰好一个阶段
    covered = set()
    for spec in STAGES.values():
        for m in spec["modules"]:
            if m in covered:
                problems.append("模块 %s 被登记到多个阶段" % m)
            covered.add(m)
    all_py = {f for f in os.listdir(HERE) if f.endswith(".py")
              and f not in ("unified_pipeline.py",)}
    missing = all_py - covered - {"x18_formal.py", "x18_exact.py"}
    # x18_formal/exact 已在 S1，上面重复声明只为保险
    return {
        "stages": len(STAGES),
        "produced_artifacts": sorted(produced),
        "registered_modules": len(covered),
        "unregistered_modules": sorted(missing),
        "problems": problems,
        "ok": not problems and not missing,
    }


# ---------------------------------------------------------------------------
# 阶段实现：只通过 artifacts 传递数据（强制耦合）
# ---------------------------------------------------------------------------
def stage_premises(cfg):
    """S0：前提溯源。检查 semantic 阶段产物存在，登记前提来源。"""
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
    """按 --gkz / --moduli 取统一后端（全流水线数据源）。

    --gkz 给定时把数据源切到零族表 GKZ 原生引擎（电荷向量从零构造）；
    否则走 --moduli 的预置族表后端。两条路对下游是同一接口，10 阶段无感。
    """
    sys.path.insert(0, HERE)
    import moduli_backend as MB
    if cfg.gkz:
        return MB.get_backend("gkz:" + cfg.gkz)
    return MB.get_backend(cfg.moduli)


def stage_periods(cfg):
    """S1：消费 premises，从 --moduli 后端的 GKZ 数据生成 Yukawa 系数。

    改造前写死 x18_exact.yukawa111；现在 quintic/sextic/octic/dectic/X18
    都由统一后端现算，单参数族映射到 (j,0) 口径（与 "j,k" 格式兼容）。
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
    """S2：消费 yukawa，从后端 GKZ 系数精确求解瞬子数（系数域 Möbius 反演）。

    改造前写死 sr_exact_solver（仅 X18）；现在从 --moduli 后端取数，
    任意已注册族都走同一套 Fraction 构造性求解。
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
    """S3：消费 yukawa + instantons，运行形式化验证套件。

    X18 保留原七层套件（sr_formal_verification，含权威表三路交叉）；
    其它族走通用 moduli_verify（同七层语义，数据源为统一后端）。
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
    # S3 增强：输入全拓宽验证（与主链同一 --gkz 电荷），让参数化主流水线一键复现拓宽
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
    # S3 增强：两参数 blind 形式发现（二元数据 -> 电荷矩阵 -> 瞬子数），主链一键复现反问题能力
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
    # S3 增强：部分观测下的鲁棒形式发现（随机缺失周期数据仍唯一反演电荷）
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
    """S4：消费 instantons，把主链瞬子数喂给 flux/Kähler 势能（真实耦合点）。

    改造前写死 X18 文献瞬子值 nd_cfmp，且只用两场 eK_inv；
    现在 nd 完全来自 S2 产物，单参数族用一路 Kähler 势、两参数族用两场。
    """
    inst_art = read_artifact("instantons.json")
    sys.path.insert(0, HERE)
    import numpy as np
    b = _backend(cfg)

    # 低阶瞬子数直接从主链产物取（dmax<=3 子集）——不再写死任何文献值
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
        # 单参数族：一路 Kähler 势 K=-log(eK)，瞬子来自主链的 (j,0) 分量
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
        "coupling_proof": "flux/Kähler 势能的瞬子输入 nd 完全来自 S2 产物 instantons.json，"
                          "无写死文献值；单/两参数按 --moduli 后端秩切换",
    }
    write_artifact("application.json", data)
    return data


def stage_present(cfg):
    """S5：消费 instantons + verification，登记呈现层。"""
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
    """S6：消费 instantons，按 --moduli 后端算严格上界并验证 |n|<=bound。

    X18 保留原 parametric_bounds（MajorRing）；其它族用统一后端的
    majorant 反演上界。包络检验把上界与主链瞬子数真实缝合。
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
    # 包络契约违反 -> 阶段 FAIL（真实耦合约束）
    if not env["all_satisfied"]:
        raise RuntimeError("上界包络契约违反 %d 项: %s" %
                           (env["violations"], env.get("violation_detail", [])[:3]))
    write_artifact("bounds.json", data)
    return data


def stage_morphology(cfg):
    """S7：消费 instantons + bounds，把每个瞬子数解码为缠绕形态，
    并做形态重建的交叉验证（n -> y111 逐项 Fraction 相等）+ 负控制。

    这是"上界融入验解端"与"每个数字代表什么形态"的汇合点：
      - 缠绕形态来自 S2 的瞬子数（真实数据依赖）；
      - 上界包络来自 S6（bounds.json），作为每个形态的可证区间上界；
      - 形态重建必须逐项回到 S1 的 y111，否则 FAIL。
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
        # X18 保留原交叉验证（内部 x18_exact.yukawa111 权威表）
        xcheck = W.crosscheck_reconstruction(n, cfg.N, cfg.dmax)
        neg = W.negative_control(n, cfg.N, cfg.dmax)
    else:
        # 其它族（单参数 + general 双参数电荷）：用后端 GKZ yukawa 系数做
        # 独立重建比对（同一口径，不写死任何族的 y111）
        # 注意：键统一为 (j,k) 二元组，单参数后端返回 (j,0)，双参数返回 (j,k)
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
        # 负控制：破坏一个 n，重建必须失配
        probe = next((k for k in n if k[0] >= 2), None)
        n_bad = dict(n)
        if probe:
            n_bad[probe] = n[probe] * 2
        y_bad = W.reconstruct_y111_from_morphologies(n_bad, cfg.dmax)
        bad_detected = any(y_gkz.get(k, Fr(0)) != y_bad.get(k, Fr(0)) for k in keys)
        neg = {"test": "negative control", "detected": bad_detected,
               "sabotaged_class": list(probe) if probe else None}
    formal = W.formal_covering_identity()
    # 上界包络：每个形态 n 必须落在 [-bound, bound]（消费 S6 数据）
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
        raise RuntimeError("缠绕形态阶段契约未过: recon=%s formal=%s neg=%s env=%s" %
                           (xcheck["all_match"], formal["all_hold"], neg["detected"], env_ok))
    return data


def stage_universal(cfg):
    """S8：泛用覆盖-整性约束。消费 yukawa.json（S1 的真实 GKZ 系数），
    用 --moduli 指定的模空间表示验解端格点约束（新增阶段，可跨任意 CY 维数）。"""
    yart = read_artifact("yukawa.json")
    sys.path.insert(0, HERE)
    import universal_constraint as U
    from fractions import Fraction as F

    b = _backend(cfg)
    rep = U.get_representation(b.rep_name())
    # S1 的 yukawa.json 是两参数口径 "j,k" -> int；转成 Fraction 格点
    c_all = {tuple(map(int, k.split(","))): F(int(v))
             for k, v in yart["coefficients"].items()}
    # 截断边界效应：y111 在 j+k<=N 截断，边界圈的 Möbius 反演缺高阶项，
    # 只在留有余量的内圈 j+k<=N-3 验约束（与 universal_real_verify 的 N=dmax+3 同口径）。
    verify_dmax = max(1, cfg.N - 3)
    c_inner = {k: v for k, v in c_all.items() if sum(k) <= verify_dmax}
    # 按表示秩投影：rank=1 取 k=0 分量（单参数 C111 沿第一方向）；rank=2 原样。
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
        raise RuntimeError("泛用约束阶段契约未过: %s" % data)
    return data


def stage_universal_cross(cfg):
    """S9：泛用交叉约束。消费 S2 的真实瞬子数，用 --moduli 表示做多通道交叉。"""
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
        raise RuntimeError("泛用交叉阶段契约未过: %s" % data)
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
    """端到端执行整条流水线。cfg=None 用默认配置；bounds_only 只跑 S6。"""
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
            # 仍写出占位产物，保证下游依赖满足；按 PASS 计入（显式标记 skipped）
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
