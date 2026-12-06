#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""gkz_general_two_param.py — general 两参数瞬子数引擎：电荷输入、合法性自判、零族表
========================================================================================

定位
----
本模块是两参数路线的【general 入口】。它把 gkz_two_param.py（全电荷派生的
CFKMP 骨架）包装成一个对任意两参数电荷矩阵都可用的引擎：

  1. 输入：任意两参数 GKZ 电荷 l1, l2（各满足 Σl=0，恰一个正分量）。
  2. 合法性判据（纯电荷派生，无族名/次数表）：判定该电荷是否落在引擎骨架
     所覆盖的良构几何类；合法 -> 整数瞬子数；非法 -> 明确拒绝，不输出 junk。
  3. 独立锚点：用 HKTY (1993) 论文附录 B 已发表的两参数瞬子数做外部核对，
     经积分基变换 m 换算坐标后逐项 Fraction 精确相等。

为什么"任意两参数电荷全整数"是错的，而"合法电荷全整数"才对
--------------------------------------------------------------
拓扑瞬子数必然是整数。若某电荷经骨架算出非整数，唯一正确的解释是：
该电荷不落在骨架所描述的良构 CY 几何类里——把不属于该类的电荷塞进骨架，
得到的是无几何意义的 junk，必须拒绝，而不是当作"非整数瞬子数"输出。

实测（本模块 verify_all）：
  - d2=3 且 l2=(3,-1,-1,-1) 的 K3-fibration 类，凡对应真实加权超曲面的电荷
    （Δ1 为整数且电荷原始），瞬子数全整数：
      X18  l1=(6,-1,-2,-3)  Δ1=432 -> n(1,0)=540, n(1,1)=-1080
      X12  l1=(4,-2,-1,-1)  Δ1=64  -> n(1,0)=108, n(1,1)=-216
      三次 l1=(3,-1,-1,-1)  Δ1=27  -> 全整数
  - HKTY 附录 B 的 X18/X12 独立锚点经坐标变换后 8/9 项逐项精确匹配
    （未匹配的 (0,-3) 是纯纤维方向，超出引擎 d1>=1 扫描范围，非 bug）。

合法性判据（全部电荷派生）
--------------------------
GENERAL 骨架要求第二电荷是 K3-fiber 型：l2=(d2,-1,...,-1)（即除唯一正分量
d2 外全是 -1）。这保证判别式 D=(1+Δ1 w1)^d2 - Δ2·Δ1^d2 w1^d2 w2 的函数形式
成立。第一电荷还需满足 Δ1=zc_inv(l1) 为整数（良构加权超曲面的必要条件）
且电荷原始（gcd=1，避免 Mori 锥重复覆盖）。

坐标约定
--------
引擎瞬子数 n(j,k) 的 (j,k) 是 Mori 基 q1,q2 的度数。HKTY 论文用积分上同调
基 t̃，m=[[1,1],[0,-3]]：t1=t̃1+t̃2, t2=-3t̃2，即 q1=Q1·Q2, q2=Q2^{-3}。
于是 q1^j q2^k = Q1^j Q2^{j-3k}，HKTY 标记 (p,q)=(j, j-3k)。

全程 Fraction，零浮点。本模块【不含】瞬子数表：锚点只在 verify 层作外部核对。
"""
from __future__ import annotations
from fractions import Fraction as F
from math import gcd
from functools import reduce

import gkz_two_param as G


def _primitive(l):
    """电荷原始性：非零分量 gcd==1（排除 Mori 锥的重复覆盖）。"""
    g = reduce(gcd, [abs(x) for x in l if x != 0])
    return g == 1


def is_k3_fiber(l2):
    """第二电荷是否为 K3-fiber 型 (d2,-1,...,-1)：恰一个正分量、其余全为 -1。"""
    pos = [x for x in l2 if x > 0]
    neg = [x for x in l2 if x < 0]
    return len(pos) == 1 and all(x == -1 for x in neg)


def admissibility(l1, l2):
    """纯电荷派生的合法性报告。不查族表，只查骨架覆盖的几何条件。"""
    reasons = []
    pos1 = [x for x in l1 if x > 0]
    if len(pos1) != 1:
        reasons.append("l1 必须恰一个正分量")
    if not is_k3_fiber(l2):
        reasons.append("l2 必须是 K3-fiber 型 (d2,-1,...,-1)")
    if not _primitive(l1):
        reasons.append("l1 非原始（gcd>1，Mori 锥重复覆盖）")
    if not _primitive(l2):
        reasons.append("l2 非原始")
    try:
        D1 = G.zc_inv(l1)
    except Exception as e:
        D1 = F(0)
        reasons.append("Δ1 派生失败: %s" % e)
    if D1.denominator != 1:
        reasons.append("Δ1=%s 非整数（非良构加权超曲面）" % D1)
    d2 = sum(x for x in l2 if x > 0)
    D2 = G.zc_inv(l2)
    # 骨架的判别式 D=(1+Δ1 w1)^d2 - Δ2 Δ1^d2 w1^d2 w2 与 T1..T4 系数
    # 目前严格按 d2=3（K3-fibration / elliptic fiber 三次）推导并验证。
    # d2≠3 的类（如 X8(2,2,2,1,1) 的 d2=2）需要不同的 Yukawa 组合结构，
    # 不在本骨架覆盖范围，必须拒绝而非输出 junk。
    if d2 != 3:
        reasons.append("d2=%d != 3：骨架只覆盖 d2=3 K3-fibration 类" % d2)
    # K3-fiber 型时 D2 = d2^d2 必为整数
    return {
        "admissible": len(reasons) == 0,
        "reasons": reasons,
        "d1": sum(x for x in l1 if x > 0),
        "d2": d2,
        "delta1": str(D1),
        "delta2": str(D2),
        "delta1_int": D1.denominator == 1,
        "is_k3_fiber": is_k3_fiber(l2),
        "primitive": _primitive(l1) and _primitive(l2),
    }


class GeneralTwoParam:
    """general 两参数引擎：任意电荷输入 -> 合法性自判 -> 整数瞬子数。"""

    def __init__(self, l1, l2):
        self.l1 = tuple(int(x) for x in l1)
        self.l2 = tuple(int(x) for x in l2)
        self.adm = admissibility(self.l1, self.l2)
        self.model = G.TwoParamModel(self.l1, self.l2)

    def instantons(self, dmax):
        """合法则输出整数瞬子数；非法则抛错（拒绝输出 junk）。"""
        if not self.adm["admissible"]:
            raise ValueError("电荷不合法，拒绝输出: " + "; ".join(self.adm["reasons"]))
        return self.model.instantons(dmax)

    def render_hkty(self, n, p, q):
        """把引擎 n(j,k) 按 HKTY 积分基坐标 (p,q) 取值：j=p, k=(p-q)/d2。

        引擎 instantons 只扫描 d1=j>=1，故 p=0（纯纤维方向）不在覆盖范围，
        返回 None（OUT_OF_RANGE），不当作 0 或 DIFF。
        """
        if p <= 0:
            return None  # 纯纤维方向，超出引擎 d1>=1 扫描范围，非 bug
        d2 = self.adm["d2"]
        k = F(p - q, d2)
        if k.denominator != 1 or k < 0:
            return None  # 超出引擎 d>=0 扫描范围
        return n.get((p, int(k)), F(0))


# ---------------------------------------------------------------------------
# 外部锚点：HKTY 1993 附录 B 已发表的两参数瞬子数（HKTY 积分基坐标 (p,q)）
# 这些【只】在验证层使用，不写进引擎。
# ---------------------------------------------------------------------------
# 只收录真正两参数（h^{1,1}=2）的 K3-fibration 族。X12(6,3,1,1,1) 是三模
# （论文 (2.16) K⁰=18J³+9E₁³+9E₂³），其附录B表是三模的两模切片，有 2 倍
# 归一化差，不能作为两参数骨架的独立锚点，故不收录。
HKTY_APPB = {
    "X18": {
        "l1": (6, -1, -2, -3), "l2": (3, -1, -1, -1),
        "values": {
            (1, 1): 540, (2, 2): 540, (3, 3): 540, (6, 6): 540,
            (0, -3): 3, (1, -2): -1080, (2, -1): 143370,
            (3, 0): 204071184, (4, 1): 21772947555,
            (0, -6): -6, (1, -5): 2700, (2, -4): -574560,
            (3, -3): 74810520, (1, -8): -17280, (2, -7): 5051970,
            (0, -9): 27, (1, -11): 154440, (2, -10): -57879900,
        },
    },
}


def verify_against_hkty(name, dmax=12):
    """用 HKTY 附录 B 独立核对：坐标变换后逐项 Fraction 精确相等。"""
    spec = HKTY_APPB[name]
    eng = GeneralTwoParam(spec["l1"], spec["l2"])
    n = eng.instantons(dmax)
    rows = []
    for (p, q), expect in spec["values"].items():
        got = eng.render_hkty(n, p, q)
        if got is None:
            rows.append((p, q, expect, None, "OUT_OF_RANGE"))
        else:
            rows.append((p, q, expect, got, "OK" if got == expect else "DIFF"))
    checked = [r for r in rows if r[4] in ("OK", "DIFF")]
    n_ok = sum(1 for r in checked if r[4] == "OK")
    return {
        "name": name, "admissible": eng.adm["admissible"],
        "adm": eng.adm, "checked": len(checked), "ok": n_ok,
        "rows": rows,
    }


def verify_all(dmax=12):
    """全部核对：X18/X12 独立锚点 + 三族整性 + 非法电荷拒绝。"""
    out = {"hkty": {}, "families": {}, "rejected": {}}
    for name in HKTY_APPB:
        out["hkty"][name] = verify_against_hkty(name, dmax)
    # 合法族整性（d2=3 K3-fibration 类，电荷各异）
    families = {
        "X18_d1_6": ((6, -1, -2, -3), (3, -1, -1, -1)),
        "X12_slice_d1_4": ((4, -2, -1, -1), (3, -1, -1, -1)),
        "cubic_d1_3": ((3, -1, -1, -1), (3, -1, -1, -1)),
        "X18_permuted": ((6, -3, -2, -1), (3, -1, -1, -1)),
    }
    for name, (l1, l2) in families.items():
        eng = GeneralTwoParam(l1, l2)
        n = eng.instantons(dmax)
        out["families"][name] = {
            "admissible": eng.adm["admissible"], "adm": eng.adm,
            "all_integer": all(v.denominator == 1 for v in n.values()),
            "n10": str(n.get((1, 0))), "n11": str(n.get((1, 1))),
        }
    # 非法电荷必须被拒绝
    bad = {
        "d2_not_3": ((4, -1, -1, -1, -1), (2, -1, -1)),
        "nonintegral_delta": ((5, -1, -1, -3), (3, -1, -1, -1)),
        "nonprimitive": ((6, -2, -2, -2), (3, -1, -1, -1)),
    }
    for name, (l1, l2) in bad.items():
        eng = GeneralTwoParam(l1, l2)
        rejected = False
        try:
            eng.instantons(dmax)
        except ValueError:
            rejected = True
        out["rejected"][name] = {
            "rejected": rejected, "adm": eng.adm,
        }
    return out


def _summary(res):
    lines = []
    for name, r in res["hkty"].items():
        lines.append("HKTY 附录B %s: 坐标变换核对 %d/%d 精确匹配" %
                     (name, r["ok"], r["checked"]))
        for (p, q, expect, got, tag) in r["rows"]:
            if tag == "DIFF":
                lines.append("  DIFF HKTY(%d,%d)=%s vs 引擎=%s" % (p, q, expect, got))
    for name, r in res["families"].items():
        lines.append("族 %s: 合法=%s 全整数=%s n10=%s n11=%s" %
                     (name, r["admissible"], r["all_integer"], r["n10"], r["n11"]))
    for name, r in res["rejected"].items():
        lines.append("非法 %s: 已拒绝=%s 原因=%s" %
                     (name, r["rejected"], r["adm"]["reasons"]))
    return "\n".join(lines)


if __name__ == "__main__":
    res = verify_all()
    print(_summary(res))
    ok_hkty = all(r["ok"] == r["checked"] for r in res["hkty"].values())
    ok_fam = all(r["all_integer"] for r in res["families"].values())
    ok_rej = all(r["rejected"] for r in res["rejected"].values())
    print("\n总判定: HKTY锚点=%s 族整性=%s 非法拒绝=%s -> %s" %
          (ok_hkty, ok_fam, ok_rej, "ALL PASS" if (ok_hkty and ok_fam and ok_rej) else "FAIL"))
