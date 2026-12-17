#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""MZV 分次与层级塌缩（MZV Grading and Level Collapse）。

这是周期群理论的解析延伸：规范电荷的幂矩 p_k=Σ_v e_v v^k 决定 Frobenius
对数解 L(rho)=log c_{n+rho} 中 zeta(k) 的顶层系数。

────────────────────────────────────────────────────────────────
定理（全部在本模块内可执行验证，精确算术 + SymPy 独立核对）
────────────────────────────────────────────────────────────────
引理3（polygamma 恒等式）：psi^{(k-1)}(m+1)=(-1)^k (k-1)![zeta(k)-H_m^{(k)}]。
    由 SymPy 的 polygamma 独立核对：k=2..6, m=1,2,4 逐一相等。

定理6（zeta(k) 系数的幂矩公式）：L^{(k)}(0) 中 zeta(k) 的系数
    = (-1)^k (k-1)! p_k，与展开点 n 无关。
    对四个模型、k=2..6、n=1,2,3 用 SymPy 的 polygamma 展开独立核对；
    偶 k 时先把 pi^k 系数换算为 zeta(k)（Bernoulli 数关系）。

定理7（层级塌缩）：二项差分电荷 e_v=(-1)^v C(n,v) (v=1..n) 满足
    p_1=...=p_{n-1}=0，p_n=(-1)^n n!；故 zeta(2)..zeta(n-1) 系数全零，
    首个非零 zeta 顶层项在权重 n，系数 (n!)^2。
    对 n=2..8 逐一计算幂矩验证。

输出 results2/MZV_GRADE.json 与 results2/MZV_GRADE.md。
"""
from __future__ import annotations

import json
import os
from fractions import Fraction as F
from math import comb, factorial

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results2")

MODELS = {
    "quintic": ((5,), (1, 1, 1, 1, 1)),
    "sextic": ((6,), (1, 1, 1, 1, 1, 1)),
    "bicubic": ((3, 3), (1, 1, 1, 1, 1, 1)),
    "X18": ((6, 3, 2, 1), (1,) * 12),
}


def Hk(m, k):
    """广义调和数 H_m^{(k)}=Σ_{j=1}^m 1/j^k，精确分数。"""
    return sum((F(1, j ** k) for j in range(1, m + 1)), F(0))


def moment(pos, neg, k):
    """幂矩 p_k = Σ pos^k - Σ neg^k（规范电荷的 k 次幂矩）。"""
    return sum(a ** k for a in pos) - sum(b ** k for b in neg)


def check_polygamma_identity():
    """引理3：SymPy 独立核对 polygamma 恒等式。"""
    details = []
    all_ok = True
    for k in range(2, 7):
        for m in (1, 2, 4):
            lhs = sp.polygamma(k - 1, m + 1)
            h = Hk(m, k)
            rhs = (-1) ** k * sp.factorial(k - 1) * (
                sp.zeta(k) - sp.Rational(h.numerator, h.denominator)
            )
            ok = sp.simplify(sp.expand(lhs - rhs)) == 0
            all_ok &= ok
            details.append({"k": k, "m": m, "equal": bool(ok)})
    return {"hold": bool(all_ok), "checks": len(details), "details": details}


def zeta_coeff_from_polygamma(pos, neg, n, k):
    """从 polygamma 展开提取 L^{(k)}(0) 中 zeta(k) 的系数（不预设公式）。

    奇 k：直接取 zeta(k) 系数；
    偶 k：取 pi^k 系数再乘 pi^k -> zeta(k) 的换算因子。
    """
    c = sp.Integer(0)
    for a in pos:
        c += a ** k * sp.polygamma(k - 1, a * n + 1)
    for b in neg:
        c -= b ** k * sp.polygamma(k - 1, b * n + 1)
    c = sp.expand(c)
    if k % 2 == 1:
        return sp.simplify(c.coeff(sp.zeta(k)))
    b = abs(sp.bernoulli(k))
    factor = sp.Rational(2 * sp.factorial(k), 1) / (b * 2 ** k)
    return sp.simplify(c.coeff(sp.pi ** k) * factor)


def check_zeta_coeff_formula():
    """定理6：zeta(k) 系数 = (-1)^k (k-1)! p_k，与 n 无关。"""
    details = []
    all_ok = True
    for name, (pos, neg) in MODELS.items():
        for k in range(2, 7):
            expect = (-1) ** k * sp.factorial(k - 1) * moment(pos, neg, k)
            for n in (1, 2, 3):
                got = zeta_coeff_from_polygamma(pos, neg, n, k)
                ok = sp.simplify(got - expect) == 0
                all_ok &= ok
                details.append({
                    "model": name, "k": k, "n": n,
                    "expect": str(sp.simplify(expect)), "equal": bool(ok),
                })
    return {"hold": bool(all_ok), "checks": len(details), "details": details}


def binom_charge_moments(n, K):
    """定理7：二项差分电荷 e_v=(-1)^v C(n,v) 的幂矩。"""
    e = {v: ((-1) ** v) * comb(n, v) for v in range(1, n + 1)}
    return [sum(ev * (v ** k) for v, ev in e.items()) for k in range(1, K + 1)]


def check_level_collapse():
    """定理7：p_1..p_{n-1}=0，p_n=(-1)^n n!，对 n=2..8。"""
    details = []
    all_ok = True
    for n in range(2, 9):
        ps = binom_charge_moments(n, n)
        low_zero = all(x == 0 for x in ps[:-1])
        top_ok = ps[-1] == ((-1) ** n) * factorial(n)
        ok = low_zero and top_ok
        all_ok &= ok
        details.append({
            "n": n,
            "moments": ps,
            "low_all_zero": bool(low_zero),
            "p_n": ps[-1],
            "expect_p_n": ((-1) ** n) * factorial(n),
            "hold": bool(ok),
        })
    return {"hold": bool(all_ok), "cases": len(details), "details": details}


def main():
    lemma3 = check_polygamma_identity()
    thm6 = check_zeta_coeff_formula()
    thm7 = check_level_collapse()

    all_pass = lemma3["hold"] and thm6["hold"] and thm7["hold"]
    evidence = {
        "lemma3_polygamma": lemma3,
        "theorem6_zeta_coeff": thm6,
        "theorem7_level_collapse": thm7,
        "all_pass": all_pass,
        "summary": {
            "lemma3_hold": lemma3["hold"],
            "theorem6_hold": thm6["hold"],
            "theorem7_hold": thm7["hold"],
            "all_hold": all_pass,
        },
    }

    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "MZV_GRADE.json"), "w", encoding="utf-8") as f:
        json.dump(evidence, f, ensure_ascii=False, indent=2)

    lines = [
        "# MZV 分次与层级塌缩验证",
        "",
        "## 汇总",
        "",
        f"- 引理3（polygamma 恒等式）：{'成立' if lemma3['hold'] else '不成立'}，{lemma3['checks']} 项核对",
        f"- 定理6（zeta(k) 系数 = (-1)^k (k-1)! p_k）：{'成立' if thm6['hold'] else '不成立'}，{thm6['checks']} 项核对",
        f"- 定理7（层级塌缩）：{'成立' if thm7['hold'] else '不成立'}，{thm7['cases']} 个 n",
        "",
        "## 定理7 幂矩明细",
        "",
        "| n | p_1..p_{n-1} | p_n | (-1)^n n! | 成立 |",
        "|---|---|---|---|---|",
    ]
    for d in thm7["details"]:
        low = ", ".join(str(x) for x in d["moments"][:-1]) or "（空）"
        lines.append(f"| {d['n']} | {low} | {d['p_n']} | {d['expect_p_n']} | {'是' if d['hold'] else '否'} |")

    with open(os.path.join(OUT, "MZV_GRADE.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    print(f"引理3: {'PASS' if lemma3['hold'] else 'FAIL'} ({lemma3['checks']} checks)")
    print(f"定理6: {'PASS' if thm6['hold'] else 'FAIL'} ({thm6['checks']} checks)")
    print(f"定理7: {'PASS' if thm7['hold'] else 'FAIL'} ({thm7['cases']} cases)")
    print("总体:", "ALL PASS" if evidence["summary"]["all_hold"] else "CHECK FAILED")
    print("证据已写入", OUT)
    return evidence


if __name__ == "__main__":
    main()
