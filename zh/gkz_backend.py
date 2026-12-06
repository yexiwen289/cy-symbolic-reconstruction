#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""gkz_backend.py — 把零族表 GKZ 原生引擎包装成统一模空间后端
================================================================================

接入方式
--------
实现与 moduli_backend.ModuliBackend 完全相同的接口（rank/p/kind/key/label/
classical/yukawa_coeffs/instantons/upper_bounds/envelope_check/rep_name/as_dict），
因此 unified_pipeline 的 10 个阶段内部一行都不用改：只要 _backend(cfg) 返回本对象，
S1..S9 全部从 GKZ 电荷从零取数。

数据全部来自 gkz_native（零族表、零锚点、零浮点）。本文件只做两件适配：
  - 单参数 (j,) 口径 -> 流水线统一的两参数 (j,0) 口径；
  - 电荷向量字符串 -> 整数元组。

key 形如 "gkz:5,-1,-1,-1,-1,-1"，moduli_backend.get_backend 识别该前缀并委托到这里。
"""
from __future__ import annotations
import sys
import os
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import gkz_native as G


def _majorize(x):
    """ceil(|x|)：Fraction -> 非负整数上界（与 moduli_backend 同口径）。"""
    x = F(x)
    return -(-abs(x.numerator) // x.denominator)


def parse_charge(spec):
    """接受 '5,-1,-1,...' 字符串或整数序列 -> 校验后的电荷元组。"""
    if isinstance(spec, str):
        toks = [t.strip() for t in spec.replace(" ", "").split(",") if t.strip()]
        l = tuple(int(t) for t in toks)
    else:
        l = tuple(int(x) for x in spec)
    return G.validate(l)


class GKZBackend:
    """从电荷向量驱动的统一后端；接口与 ModuliBackend 一致。"""

    def __init__(self, spec):
        self.charge = parse_charge(spec)
        self.key = "gkz:" + ",".join(str(x) for x in self.charge)
        self.rank = 1                      # one-parameter 电荷向量
        self.p = 3                         # CY3
        self.dim_h11 = 1
        self.kind = "one_param"
        self.degree = G.degree(self.charge)
        self.pos_degrees = tuple(x for x in self.charge if x > 0)
        self.weights = tuple(-x for x in self.charge if x < 0)
        self.geom_type = "CICY" if len(self.pos_degrees) > 1 else "hypersurface"
        self.label = "GKZ charge %s (%s, degrees %s)" % (
            list(self.charge), self.geom_type, list(self.pos_degrees))

    def classical(self):
        return G.kappa(self.charge)

    def yukawa_coeffs(self, N):
        """{(j,0): Fraction}，j=1..N，去常数项。"""
        Kq = G.yukawa_q(self.charge, N)
        return {(j, 0): Kq.get(j, F(0)) for j in range(1, N + 1)}

    def instantons(self, N, dmax):
        """{(j,0): Fraction}，j=1..dmax，构造性整数由 Fraction 分母保证。"""
        ns = G.instantons(self.charge, dmax)
        return {(j, 0): ns.get(j, F(0)) for j in range(1, dmax + 1)}

    def upper_bounds(self, N, dmax):
        """{ 'j,0': int }，Majorant 反演同构严格上界（零浮点）。

        |n_a| <= ceil( (1/a^3) Σ_{m|a} ceil|c_{a/m}| )。
        """
        c = self.yukawa_coeffs(N)
        out = {}
        for a in range(1, dmax + 1):
            s = 0
            for m in range(1, a + 1):
                if a % m == 0:
                    s += _majorize(c.get((a // m, 0), F(0)))
            out["%d,0" % a] = -(-s // (a ** 3))
        return out

    def envelope_check(self, inst_str_keys, bounds):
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
            "contract": "|n_j| <= bound_j (rigorous integer majorant)",
            "checked": checked,
            "all_satisfied": len(violations) == 0,
            "violations": len(violations),
            "violation_detail": violations[:5],
        }

    def rep_name(self):
        """映射到 universal_constraint 的 rank=1 CY3 表示。"""
        return "CY3_h11_1"

    def as_dict(self):
        return {
            "key": self.key, "label": self.label, "rank": self.rank,
            "complex_dimension": self.p, "dim_h11": self.dim_h11,
            "kind": self.kind, "representation": self.rep_name(),
            "charge": list(self.charge), "degree": self.degree,
            "weights": list(self.weights),
            "data_source": "gkz_native (zero family table)",
        }


def get_backend(spec):
    return GKZBackend(spec)


if __name__ == "__main__":
    import json
    b = get_backend("5,-1,-1,-1,-1,-1")
    print("=" * 68)
    print("GKZ 后端 ·", b.label)
    print("=" * 68)
    print("  key:", b.key)
    print("  as_dict:", json.dumps(b.as_dict(), ensure_ascii=False))
    n = b.instantons(10, 6)
    print("  低阶瞬子数:", {k: str(v) for k, v in list(n.items())[:4]})
    print("  全整数:", all(v.denominator == 1 for v in n.values()))
    bounds = b.upper_bounds(10, 6)
    env = b.envelope_check({"%d,0" % k[0]: int(v) for k, v in n.items()}, bounds)
    print("  上界包络:", "PASS" if env["all_satisfied"] else "FAIL", "(%d 项)" % env["checked"])
