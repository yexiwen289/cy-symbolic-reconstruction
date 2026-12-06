"""
universal_cross.py — 泛用交叉约束 (Universal Cross-Constraint, UCC)
====================================================================

把主引擎「多通道独立恢复同一批 GV 数 + 交叉比对」的五条交叉结构泛化到
任意复维数 n 与任意 h^{1,1}=r，且完全不依赖具体 GKZ / 特殊几何方程。

主引擎的三条交叉 (equation_basis.py)：
    CH1 HAE(e^{-K}) / CH2 DVV(C111) / CH3 DVV(C112)  —— 目标量不同，
    但共用同一批整数 n_{a,b}；最后在共同 (a,b) 上逐位比对；CH0 为自由对照。

泛用层的对应结构（本模块）：
    通道 = 多重指标 α=(α_1,...,α_r)，|α|=n；通道数 = C(r+n-1, n)。
    CY3 两参数 (r=2,n=3) 恰有 4 条：α=(3,0),(2,1),(1,2),(0,3)，
    分别对应 C111 / C112 / C122 / C222 —— 与主引擎的张量分量同源，
    但这里只用 gcd 覆盖 + Möbius 反演，不需要 DVV 或 prepotential。

gcd 覆盖口径（已由 x18_exact.yukawa111 数值确证，非二维整除口径）：
    c^{(α)}_vec = Σ_{m | gcd(vec)} W_α(vec/m) · n_{vec/m}
    W_α(vec) = Π_i vec_i^{α_i}，齐次次数 |α| = n

反演（由 Σ_{m|d} μ(m) = [d=1] 立得，Fraction 精确）：
    n_vec = (1 / W_α(vec)) · Σ_{m | gcd(vec)} μ(m) · c^{(α)}_{vec/m}

由此得到五条交叉能力：
    1. 每条通道独立反演必须回到同一批 n（交叉一致性）；
    2. 每条通道的反演必须构造性整数（整性）；
    3. 污染任一条通道的一格 → 只在该通道反演中产生异常，可精确定位；
    4. 对一条通道用错误权重反演 → 非整数/失配，可反推通道身份 α；
    5. 负面对照：移除 gcd 等比锁定（自由 Fourier 单项）→ 锁定价值可量化。

诚实边界：
    - r=1（one-parameter）时通道数 = 1，交叉退化为单通道；这是结构性事实，
      不能靠增加数据量弥补。交叉能力随 h^{1,1} 增长。
    - 含零分量的曲线类（如 (a,0)）只有 α_i=0 的通道有效，交叉度下降。
    - 通道数据来自同一批 n 的前向生成（与 x18_exact 的 crosscheck 同类），
      属「交叉自洽检验」，不是独立实验；真实 C112/C122/C222 需另做 GKZ 提取。
"""

from __future__ import annotations
import argparse
import json
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import gcd

import universal_constraint as U


def gcd_vec(vec):
    """高维 gcd：所有分量的最大公约数（gcd 覆盖的锁眼）。"""
    g = 0
    for v in vec:
        g = gcd(g, v)
    return g


@dataclass
class CrossRepresentation:
    """交叉表示参数：rank = h^{1,1}，degree = 复维数 = 张量阶数。"""
    rank: int
    degree: int
    name: str = ""

    def components(self):
        """所有 |α|=n 的非负整数多重指标，即全部 Yukawa 张量分量通道。"""
        return [c for c in product(range(self.degree + 1), repeat=self.rank)
                if sum(c) == self.degree]

    def as_dict(self):
        return {"rank": self.rank, "degree": self.degree, "name": self.name,
                "num_channels": len(self.components())}


def from_moduli(name):
    """从主流水线的 --moduli 名字构造交叉表示（复用 UCIC 的表示表）。"""
    rep = U.get_representation(name)
    return CrossRepresentation(rep.rank, rep.weight_exponent, name)


def tensor_weight(alpha, vec):
    """张量权 W_α(vec)=Π vec_i^{α_i}，齐次次数 = degree。"""
    w = 1
    for a, v in zip(alpha, vec):
        w *= v ** a
    return w


def keys_for_cross(rank, dmax, positive=True):
    """交叉键集：默认所有分量 >=1（保证四条通道同时有效）。"""
    lo = 1 if positive else 0
    return [k for k in product(range(lo, dmax + 1), repeat=rank)
            if sum(k) <= dmax and any(k)]


def forward_channel(n, alpha, keys):
    """gcd 覆盖前向：c^{(α)}_vec = Σ_{m|gcd} W_α(vec/m) n_{vec/m}。"""
    out = {}
    for vec in keys:
        s = F(0)
        g = gcd_vec(vec)
        for m in range(1, g + 1):
            if any(v % m for v in vec):
                continue
            sub = tuple(v // m for v in vec)
            w = tensor_weight(alpha, sub)
            if w:
                s += F(w) * n.get(sub, F(0))
        out[vec] = s
    return out


def inverse_channel(c, alpha, keys):
    """Möbius 反演：n_vec = (1/W_α(vec)) Σ_{m|gcd} μ(m) c^{(α)}_{vec/m}。"""
    out = {}
    for vec in keys:
        w = tensor_weight(alpha, vec)
        if w == 0:
            out[vec] = None
            continue
        s = F(0)
        g = gcd_vec(vec)
        for m in range(1, g + 1):
            if any(v % m for v in vec):
                continue
            sub = tuple(v // m for v in vec)
            s += F(U.mobius(m)) * c.get(sub, F(0))
        out[vec] = s / F(w)
    return out


def cross_verify(n, rep, keys):
    """五条交叉能力的前三条：整性、逐位交叉一致、复原真值。"""
    comps = rep.components()
    channels = {}
    inversions = {}
    for alpha in comps:
        c = forward_channel(n, alpha, keys)
        channels[alpha] = c
        inversions[alpha] = inverse_channel(c, alpha, keys)

    integrality_all = True
    for alpha in comps:
        for vec in keys:
            v = inversions[alpha][vec]
            if v is not None and v.denominator != 1:
                integrality_all = False

    cross_ok = True
    conflicts = []
    for vec in keys:
        vals = [inversions[alpha][vec] for alpha in comps
                if inversions[alpha][vec] is not None]
        if vals and any(v != vals[0] for v in vals):
            cross_ok = False
            conflicts.append((vec, [str(v) for v in vals]))

    reconstructed = {}
    for vec in keys:
        vals = [inversions[alpha][vec] for alpha in comps
                if inversions[alpha][vec] is not None]
        reconstructed[vec] = vals[0] if vals else None
    recovery_all = all(reconstructed[vec] == n[vec] for vec in keys)

    return {
        "representation": rep.as_dict(),
        "num_channels": len(comps),
        "num_keys": len(keys),
        "integrality_all": integrality_all,
        "cross_consistent": cross_ok,
        "recovery_all": recovery_all,
        "conflicts": conflicts[:8],
        "all_pass": integrality_all and cross_ok and recovery_all,
    }


def negative_control(n, rep, keys, victim_index=1):
    """污染一条通道的一格：检验可否精确定位，且其它通道不受牵连。"""
    comps = rep.components()
    if len(comps) < 2:
        return {"degenerate": True, "reason": "fewer than 2 channels",
                "victim_channel": comps[0] if comps else None,
                "victim_key": None, "detected": False,
                "num_affected": 0, "affected_keys": [],
                "other_channels_clean": False, "result": "N/A"}
    alpha = comps[victim_index]
    c = forward_channel(n, alpha, keys)
    victim = keys[len(keys) // 2]
    c[victim] = c[victim] + 1
    ni = inverse_channel(c, alpha, keys)
    hits = [vec for vec in keys if ni[vec] != n[vec]]
    others_ok = True
    for beta in comps:
        if beta == alpha:
            continue
        cb = forward_channel(n, beta, keys)
        nb = inverse_channel(cb, beta, keys)
        if nb[victim] != n[victim]:
            others_ok = False
    return {
        "victim_channel": alpha,
        "victim_key": victim,
        "detected": victim in hits,
        "num_affected": len(hits),
        "affected_keys": hits[:8],
        "other_channels_clean": others_ok,
        "result": "PASS" if (victim in hits and others_ok) else "FAIL",
    }


def identity_test(n, rep, keys, true_index=1):
    """对一条通道换错误权重反演：检验可否唯一反推它的通道身份 α。"""
    comps = rep.components()
    if len(comps) < 2:
        return {"degenerate": True, "reason": "fewer than 2 channels",
                "true_channel": comps[0] if comps else None,
                "rows": [], "weight_uniquely_identified": False,
                "result": "N/A"}
    alpha = comps[true_index]
    c = forward_channel(n, alpha, keys)
    rows = []
    for beta in comps:
        ni = inverse_channel(c, beta, keys)
        nonint = sum(1 for vec in keys
                     if ni[vec] is not None and ni[vec].denominator != 1)
        match = sum(1 for vec in keys if ni[vec] == n[vec])
        rows.append({"weight": beta, "noninteger": nonint,
                     "match": match, "correct": beta == alpha})
    unique = all((r["correct"] and r["match"] == len(keys)) or
                 (not r["correct"] and r["match"] < len(keys)) for r in rows)
    return {
        "true_channel": alpha,
        "rows": rows,
        "weight_uniquely_identified": unique,
        "result": "PASS" if unique else "FAIL",
    }


def negative_free_control(n, rep, keys):
    """CH0 类比：拆掉 gcd 等比锁定（自由 Fourier 单项），量化漂移。"""
    alpha = rep.components()[0]
    c = forward_channel(n, alpha, keys)
    drift = []
    for vec in keys:
        if gcd_vec(vec) > 1:
            g = gcd_vec(vec)
            m = g if g > 1 else 1
            sub = tuple(v // m for v in vec)
            locked = c[vec]
            free = F(tensor_weight(alpha, sub)) * n.get(sub, F(0))
            if locked != free:
                drift.append((vec, str(locked - free)))
    return {"num_drift": len(drift), "sample": drift[:5],
            "note": "拆掉 gcd 等比锁定后，覆盖深度产生额外 Fourier 项；"
                    "这是方程锁定价值的负面对照。"}


def main(argv=None):
    p = argparse.ArgumentParser(description="Universal cross-constraint engine")
    p.add_argument("--rep", type=str, default="CY3_h11_2",
                   help="moduli representation name (from universal_constraint)")
    p.add_argument("--dmax", type=int, default=7)
    p.add_argument("--real", action="store_true",
                   help="use real X18 instantons (requires rank 2)")
    p.add_argument("--json", type=str, default=None)
    a = p.parse_args(argv)

    rep = from_moduli(a.rep)
    keys = keys_for_cross(rep.rank, a.dmax)
    if a.real:
        import x18_exact as E
        n_all = E.instantons_from_y111(E.yukawa111(a.dmax + 3), a.dmax)
        n = {k: n_all[k] for k in keys if k in n_all}
    else:
        n = {k: F(sum(k) * 7 + 13) for k in keys}

    report = {
        "engine": "UCC universal cross-constraint",
        "mode": "real X18" if a.real else "synthetic",
        "representation": rep.as_dict(),
        "cross": cross_verify(n, rep, keys),
        "negative_control": negative_control(n, rep, keys),
        "identity_test": identity_test(n, rep, keys),
        "negative_free_control": negative_free_control(n, rep, keys),
    }
    ok = (report["cross"]["all_pass"] and
          report["negative_control"]["result"] in ("PASS", "N/A") and
          report["identity_test"]["result"] in ("PASS", "N/A"))
    report["result"] = "PASS" if ok else "FAIL"
    if report["negative_control"]["result"] == "N/A":
        report["result"] = "DEGENERATE"

    print("=" * 72)
    print("泛用交叉约束 UCC | %s | %d 通道 | %d 键" %
          (rep.as_dict(), len(rep.components()), len(keys)))
    print("  整性 / 交叉一致 / 复原真值: %s / %s / %s" %
          (report["cross"]["integrality_all"], report["cross"]["cross_consistent"],
           report["cross"]["recovery_all"]))
    print("  污染定位: %s (%d 受累键) | 其它通道干净: %s" %
          (report["negative_control"]["detected"],
           report["negative_control"]["num_affected"],
           report["negative_control"]["other_channels_clean"]))
    print("  通道身份唯一反演: %s" %
          report["identity_test"]["weight_uniquely_identified"])
    print("  RESULT:", report["result"])

    if a.json:
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump(report, fh, ensure_ascii=False, indent=1)
    return report


if __name__ == "__main__":
    main()
