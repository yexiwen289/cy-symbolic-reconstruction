#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""moduli_backend.py — 统一模空间后端（让 --moduli 真正驱动整条流水线）
==========================================================================

问题背景
--------
改造前 --moduli 只被 S8/S9（泛用约束验解）认，S1-S7 全部写死 X18：
  S1 直接调 x18_exact.yukawa111，S2 调 sr_exact_solver，
  S4 写死 X18 文献瞬子值，S6/S7 绑 X18 的 MajorRing/y111。
本模块把这些数据源抽象成统一后端，让指定模空间后 10 个阶段都从它取数。

为什么只注册有真实 GKZ 数据的族
--------------------------------
抽象拓扑类 (h11, 复维数) 无法生成 Yukawa 系数——同一拓扑有多族，系数不同。
真正能跑出全套数值的模空间必须有 GKZ/周期数据。仓库现有 5 个：
  quintic / sextic / octic / dectic（单参数 CY 超曲面）+ X18（两参数 CICY）。
CY4_h11_1 / CY5_h11_1 等纯表示没有对应真实族，只能做验解镜头，
本后端显式拒绝它们驱动全流水线（诚实边界，不伪造数据）。

统一口径
--------
所有系数/瞬子数都用两参数键 (j,k) 表示：
  - 单参数族映射到 (j,0)（k 恒为 0），与 yukawa.json 的 "j,k" 字符串格式兼容；
  - X18 保持原生 (j,k)。
这样 S5/S7/S8/S9 等下游阶段无需改数据格式。

零浮点：全程 Fraction，构造性整数，无 np.float。
"""
from __future__ import annotations

import sys
import os
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import cy_families as CF
import x18_exact as E

# 注册表：key -> 元数据。只有这 5 个族有真实 GKZ 数据能驱动全流水线。
FAMILIES = {
    "quintic": {
        "rank": 1, "p": 3, "dim_h11": 1, "kind": "one_param",
        "label": "Quintic X_5 ⊂ P^4", "degree": 5, "weights": (1, 1, 1, 1, 1),
    },
    "sextic": {
        "rank": 1, "p": 3, "dim_h11": 1, "kind": "one_param",
        "label": "Sextic X_6 ⊂ P(1,1,1,1,2)", "degree": 6, "weights": (1, 1, 1, 1, 2),
    },
    "octic": {
        "rank": 1, "p": 3, "dim_h11": 1, "kind": "one_param",
        "label": "Octic X_8 ⊂ P(1,1,1,1,4)", "degree": 8, "weights": (1, 1, 1, 1, 4),
    },
    "dectic": {
        "rank": 1, "p": 3, "dim_h11": 1, "kind": "one_param",
        "label": "Dectic X_10 ⊂ P(1,1,1,2,5)", "degree": 10, "weights": (1, 1, 1, 2, 5),
    },
    "X18": {
        "rank": 2, "p": 3, "dim_h11": 2, "kind": "two_param",
        "label": "X18(1,1,1,6,9) CICY", "degree": None, "weights": None,
    },
}

# 表示名别名 -> 真实族键（让旧的 --moduli CY3_h11_* 也能驱动流水线）
REP_ALIAS = {
    "CY3_h11_1": "quintic",
    "CY3_h11_2": "X18",
    # CY4_h11_1 / CY5_h11_1 无真实数据，故意不映射（get_backend 会显式拒绝）
}


def list_moduli():
    """列出所有能驱动全流水线的模空间键。"""
    return list(FAMILIES.keys())


def resolve_key(key):
    """把别名解析成真实族键；无法解析返回 None。"""
    if key in FAMILIES:
        return key
    if key in REP_ALIAS:
        return REP_ALIAS[key]
    return None


def majorize_coeff(x):
    """ceil(|x|)：有理数 -> 非负整数上界。"""
    x = F(x)
    return -(-abs(x.numerator) // x.denominator)


def _gcd(a, b):
    a, b = abs(a), abs(b)
    while b:
        a, b = b, a % b
    return a


class ModuliBackend:
    """统一模空间后端：指定族后提供 Yukawa 系数、瞬子数、上界、经典项。"""

    def __init__(self, key):
        real = resolve_key(key)
        if real is None:
            raise ValueError(
                "模空间 %r 没有对应真实 GKZ 数据，不能驱动全流水线。"
                "可选: %s（抽象表示如 CY4_h11_1 只能用于验解镜头，无数据）"
                % (key, ", ".join(list_moduli())))
        self.key = real
        meta = FAMILIES[real]
        self.rank = meta["rank"]
        self.p = meta["p"]
        self.dim_h11 = meta["dim_h11"]
        self.kind = meta["kind"]
        self.label = meta["label"]
        self.degree = meta["degree"]
        self.weights = meta["weights"]

    # ---- 经典项（Yukawa 常数） ----
    def classical(self):
        """Yukawa 经典项 C111(0)。单参数=kappa，X18=9。"""
        if self.kind == "one_param":
            return F(CF.get_family(self.key).kappa)
        return F(9)  # X18 的 C111 经典项

    # ---- Yukawa q-系数 c_{j,k}（去常数项） ----
    def yukawa_coeffs(self, N):
        """返回 {(j,k): Fraction}，去 (0,0) 常数项。单参数映射到 (j,0)。"""
        if self.kind == "one_param":
            fam = CF.get_family(self.key)
            Kq = CF.yukawa_q_series(fam, N)
            return {(j, 0): Kq.get(j, F(0)) for j in range(1, N + 1)}
        y = E.yukawa111(N)
        return {k: v for k, v in y.items() if k != (0, 0)}

    # ---- 瞬子数 n_{j,k} ----
    def instantons(self, N, dmax):
        """返回 {(j,k): Fraction}，构造性整数。单参数映射到 (j,0)。"""
        if self.kind == "one_param":
            fam = CF.get_family(self.key)
            nd = CF.instantons_from_family(fam, dmax)
            return {(j, 0): nd.get(j, F(0)) for j in range(1, dmax + 1)}
        y = E.yukawa111(N)
        return E.instantons_from_y111(y, dmax)

    # ---- 严格整数上界（Majorant 反演同构） ----
    def upper_bounds(self, N, dmax):
        """返回 {"j,k": int}，|n_{j,k}| <= bound 的严格整数上界。

        公式：|n_{a,b}| <= ceil( (1/a^p) Σ_{m|gcd(a,b)} ceil|c_{a/m,b/m}| )。
        由反演 n=(1/a^p)Σμ(m)c 取 |μ|<=1、逐项 majorize 得到，零浮点。
        """
        c = self.yukawa_coeffs(N)
        out = {}
        for a in range(1, dmax + 1):
            bmax = 0 if self.kind == "one_param" else dmax - a
            for b in range(0, bmax + 1):
                g = _gcd(a, b)
                if g == 0:
                    continue
                s = 0
                for m in range(1, g + 1):
                    if a % m == 0 and b % m == 0:
                        sub = (a // m, b // m)
                        s += majorize_coeff(c.get(sub, F(0)))
                bound = -(-s // (a ** self.p))  # ceil(s / a^p)
                out["%d,%d" % (a, b)] = bound
        return out

    # ---- 包络检验：|n| <= bound ----
    def envelope_check(self, inst_str_keys, bounds):
        """inst_str_keys: {"j,k": int}；bounds: {"j,k": int}。"""
        violations = []
        checked = 0
        for key, val in inst_str_keys.items():
            if key not in bounds:
                continue
            checked += 1
            if abs(int(val)) > int(bounds[key]):
                violations.append({"key": key, "|n|": abs(int(val)),
                                   "bound": int(bounds[key])})
        return {
            "contract": "|n_{j,k}| <= bound_{j,k} (rigorous integer majorant)",
            "checked": checked,
            "all_satisfied": len(violations) == 0,
            "violations": len(violations),
            "violation_detail": violations[:5],
        }

    def rep_name(self):
        """映射到 universal_constraint/universal_cross 的表示名（S8/S9 用）。"""
        return "CY%d_h11_%d" % (self.p, self.rank)

    def as_dict(self):
        return {
            "key": self.key, "label": self.label, "rank": self.rank,
            "complex_dimension": self.p, "dim_h11": self.dim_h11,
            "kind": self.kind, "representation": self.rep_name(),
        }


def get_backend(key):
    """工厂：moduli 名 / gkz:电荷 -> 统一后端。

    'gkz:<c0,c1,...>'      委托给 gkz_backend（一参数零族表 GKZ 原生引擎）；
    'gkz:<l1>;<l2>'        委托给 gkz_two_param_backend（general 两参数引擎，
                           l1/l2 用分号分隔，合法电荷全整数、非法电荷构造时拒绝）。
    两条路都是电荷向量从零构造，10 阶段下游无感。
    """
    if isinstance(key, str) and key.startswith("gkz:"):
        spec = key[4:]
        if ";" in spec:
            import gkz_two_param_backend as GT2
            return GT2.get_backend(spec)
        import gkz_backend as GB
        return GB.get_backend(spec)
    return ModuliBackend(key)


def main(argv=None):
    import argparse
    import json
    import time

    p = argparse.ArgumentParser(description="统一模空间后端：让 --moduli 驱动全流水线")
    p.add_argument("--list", action="store_true", help="列出所有可驱动流水线的模空间")
    p.add_argument("--moduli", type=str, default="quintic", help="模空间键")
    p.add_argument("--dmax", type=int, default=8, help="瞬子数/上界最高阶")
    p.add_argument("--N", type=int, default=None, help="Yukawa 截断阶（默认 dmax+3）")
    p.add_argument("--json", type=str, default=None, help="写 JSON 摘要")
    a = p.parse_args(argv)

    if a.list:
        print("=" * 68)
        print("可驱动全流水线的真实模空间（有 GKZ 数据）")
        print("=" * 68)
        for k in list_moduli():
            m = FAMILIES[k]
            print("  %-9s rank=%d p=%d  %s" %
                  (k, m["rank"], m["p"], m["label"]))
        print("  别名:", ", ".join("%s->%s" % (k, v) for k, v in REP_ALIAS.items()))
        print("  注: CY4_h11_1/CY5_h11_1 无真实数据，只能验解，不能驱动流水线")
        return {"moduli": list_moduli()}

    t0 = time.time()
    b = get_backend(a.moduli)
    N = a.N if a.N is not None else a.dmax + 3
    c = b.yukawa_coeffs(N)
    n = b.instantons(N, a.dmax)
    bounds = b.upper_bounds(N, a.dmax)
    inst_str = {"%d,%d" % k: (v.numerator if v.denominator == 1 else str(v))
                for k, v in n.items()}
    env = b.envelope_check(inst_str, bounds)

    print("=" * 68)
    print("统一模空间后端 · %s" % b.label)
    print("=" * 68)
    print("  rank=%d  p=%d  经典项 C111(0)=%s" % (b.rank, b.p, b.classical()))
    print("  Yukawa 系数: %d 项  瞬子数: %d 项  上界: %d 项" %
          (len(c), len(n), len(bounds)))
    print("  构造性整数: %d/%d  包络 |n|<=bound: %s (%d 项)" %
          (sum(1 for v in n.values() if v.denominator == 1), len(n),
           "PASS" if env["all_satisfied"] else "FAIL", env["checked"]))
    keys = sorted(n)[:6]
    print("  低阶瞬子数:")
    for k in keys:
        print("    n_%s = %s" % (k, n[k]))
    print("  RESULT: %s  (%.2fs)" %
          ("PASS" if env["all_satisfied"] else "FAIL", time.time() - t0))
    print("=" * 68)

    report = {
        "module": "moduli_backend", "backend": b.as_dict(),
        "N": N, "dmax": a.dmax,
        "num_yukawa": len(c), "num_instantons": len(n),
        "constructive_integrality": sum(1 for v in n.values() if v.denominator == 1),
        "envelope": env,
        "result": "PASS" if env["all_satisfied"] else "FAIL",
    }
    if a.json:
        with open(a.json, "w") as f:
            json.dump(report, f, indent=2, ensure_ascii=False)
        print("  已写", a.json)
    return report


if __name__ == "__main__":
    main()
