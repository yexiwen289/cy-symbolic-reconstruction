#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""gkz_two_param_backend.py — 把 general 两参数瞬子数引擎包装成统一模空间后端
================================================================================

接入方式
--------
实现与 moduli_backend.ModuliBackend 完全相同的接口（rank/p/kind/key/label/
classical/yukawa_coeffs/instantons/upper_bounds/envelope_check/rep_name/as_dict），
因此 unified_pipeline 的 10 个阶段一行都不用改：_backend(cfg) 返回本对象后，
S1..S9 全部从两参数 GKZ 电荷从零取数。

数据全部来自 gkz_general_two_param（合法性自判）+ gkz_two_param（CFKMP 骨架）：
  - 仅接受合法电荷（K3-fiber、d2=3、Δ1 整数、原始）；非法电荷在构造时抛错，
    流水线立即失败，不输出 junk；
  - 零族表、零锚点、零浮点，全程 Fraction。

key 形如 "gkz:6,-1,-2,-3;3,-1,-1,-1"（分号分隔两行电荷）；
moduli_backend.get_backend 识别 "gkz:" 前缀且含分号时委托到这里。
"""
from __future__ import annotations
import sys
import os
from fractions import Fraction as F
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import gkz_general_two_param as GT
import gkz_two_param as G


def _majorize(x):
    """ceil(|x|)：Fraction -> 非负整数上界（与 moduli_backend 同口径）。"""
    x = F(x)
    return -(-abs(x.numerator) // x.denominator)


def parse_charge2(spec):
    """接受 'l1;l2' 字符串 -> 校验后的两个电荷元组；非法电荷抛 ValueError。"""
    if isinstance(spec, str):
        rows = [r.strip() for r in spec.split(";") if r.strip()]
        if len(rows) != 2:
            raise ValueError("两参数电荷须为 'l1;l2' 两段，用分号分隔，得到 %d 段" % len(rows))
        l1 = tuple(int(t.strip()) for t in rows[0].replace(" ", "").split(",") if t.strip())
        l2 = tuple(int(t.strip()) for t in rows[1].replace(" ", "").split(",") if t.strip())
    else:
        if len(spec) != 2:
            raise ValueError("两参数电荷须为两个电荷行")
        l1, l2 = tuple(int(x) for x in spec[0]), tuple(int(x) for x in spec[1])
    return l1, l2


class GeneralTwoParamBackend:
    """general 两参数后端：电荷驱动、合法性自判、接口与 ModuliBackend 一致。"""

    def __init__(self, spec):
        self.l1, self.l2 = parse_charge2(spec)
        self.engine = GT.GeneralTwoParam(self.l1, self.l2)
        if not self.engine.adm["admissible"]:
            raise ValueError("两参数电荷不合法，拒绝驱动流水线: " +
                             "; ".join(self.engine.adm["reasons"]))
        self.key = "gkz:" + ",".join(str(x) for x in self.l1) + ";" + \
                   ",".join(str(x) for x in self.l2)
        self.rank = 2
        self.p = 3
        self.dim_h11 = 2
        self.kind = "two_param"
        self.d1 = self.engine.adm["d1"]
        self.d2 = self.engine.adm["d2"]
        self.label = "GKZ two-param charge l1=%s l2=%s (d1=%d,d2=%d)" % (
            list(self.l1), list(self.l2), self.d1, self.d2)

    def classical(self):
        """经典 Yukawa κ111：从 Yukawa 张量常数项 (0,0) 电荷派生取得。"""
        return self.engine.model.yukawa111(1).get((0, 0), F(0))

    def yukawa_coeffs(self, N):
        """{(j,k): Fraction}，j+k<=N，去常数项。"""
        y = self.engine.model.yukawa111(N)
        return {k: v for k, v in y.items() if k != (0, 0)}

    def instantons(self, N, dmax):
        """{(j,k): Fraction}，j+k<=dmax；构造性整数由 Fraction 分母保证。"""
        return self.engine.instantons(dmax)

    def upper_bounds(self, N, dmax):
        """{ 'j,k': int }，Majorant 反演同构严格上界（零浮点，两参数 gcd 格）。"""
        c = self.yukawa_coeffs(N)
        out = {}
        for a in range(1, dmax + 1):
            for b in range(0, dmax + 1):
                if a + b > dmax:
                    continue
                g = gcd(a, b) if b else a
                s = 0
                for m in range(1, g + 1):
                    if a % m == 0 and b % m == 0:
                        s += _majorize(c.get((a // m, b // m), F(0)))
                out["%d,%d" % (a, b)] = -(-s // (a ** self.p))
        return out

    def envelope_check(self, inst_str_keys, bounds):
        """|n_{j,k}| <= bound_{j,k}。"""
        violations, checked = [], 0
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
        """映射到 universal_constraint 的 rank=2 CY3 表示。"""
        return "CY%d_h11_%d" % (self.p, self.rank)

    def as_dict(self):
        d = self.engine.adm.copy()
        d.update({
            "key": self.key, "label": self.label, "rank": self.rank,
            "complex_dimension": self.p, "dim_h11": self.dim_h11,
            "kind": self.kind, "representation": self.rep_name(),
            "charge1": list(self.l1), "charge2": list(self.l2),
            "data_source": "gkz_general_two_param (zero family table)",
        })
        return d


def get_backend(spec):
    return GeneralTwoParamBackend(spec)


if __name__ == "__main__":
    import json
    b = get_backend("6,-1,-2,-3;3,-1,-1,-1")
    print("=" * 68)
    print("两参数 GKZ 后端 ·", b.label)
    print("=" * 68)
    print("  key:", b.key)
    print("  as_dict:", json.dumps(b.as_dict(), ensure_ascii=False)[:300])
    n = b.instantons(18, 6)
    print("  低阶瞬子数:", {k: str(v) for k, v in list(n.items())[:4]})
    print("  全整数:", all(v.denominator == 1 for v in n.values()))
    bounds = b.upper_bounds(18, 6)
    env = b.envelope_check({"%d,%d" % k: int(v) for k, v in n.items()}, bounds)
    print("  上界包络:", "PASS" if env["all_satisfied"] else "FAIL", "(%d 项)" % env["checked"])
