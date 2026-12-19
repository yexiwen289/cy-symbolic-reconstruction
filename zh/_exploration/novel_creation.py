# -*- coding: utf-8 -*-
"""独立数学创造尝试（不动任何算法文件，只读 import）。

严格标准：要找的是"新对象/新结构"，不是经典恒等式的重命名。
候选：
  N1 整周期电荷：g_k 全为整数的电荷类，求其刻画。
  N2 递推整数底数：修正 BM 符号，检验 g_k 是否为整数底数幂和。
  N3 电荷格二次型 Q(e)=p_2(e) 在基 b_v 下的根格 Q(e)=2 结构。
  N4 supp(F) 的约数闭包与 Möbius 层级。
全程 Fraction / 整数，零浮点。
"""
from __future__ import annotations
import sys, os
from fractions import Fraction as Fq
from collections import defaultdict

sys.path.insert(0, '..')
from bench_purelang import to_int_poly
from discover_support_Od import build_R, g_coeffs_from_int, S_b, F_to_e, mobius
import period_group as PG

HERE = os.path.dirname(os.path.abspath(__file__))


def canonical_charges(dmax=7):
    seen = {}
    for d in range(1, dmax + 1):
        for l in PG.all_cy_charges(d):
            e = dict(PG.canonical_charge(l))
            seen[tuple(sorted(e.items()))] = e
    return list(seen.values())


def gk(e, K):
    ni = to_int_poly(build_R(e)[0])
    di = to_int_poly(build_R(e)[1])
    return g_coeffs_from_int(ni, di, K)


def N1_integral_period(canon, K=10):
    """g_1..g_K 全整数 ⟺ supp(e) ⊆ {1,2} ?"""
    integral = []
    nonintegral = []
    for e in canon:
        if not e:
            integral.append((e, []))
            continue
        gs = gk(e, K)
        if all(g.denominator == 1 for g in gs):
            integral.append((e, [int(g) for g in gs[:4]]))
        else:
            nonintegral.append((e, [str(g) for g in gs[:3]]))
    # 检验刻画
    pred_true = all(set(e).issubset({1, 2}) for e, _ in integral)
    pred_no_fp = all(not set(e).issubset({1, 2}) for e, _ in nonintegral)
    return {"n_integral": len(integral), "n_nonintegral": len(nonintegral),
            "all_integral_subset_12": pred_true, "no_false_pred": pred_no_fp,
            "integral_samples": [(sorted(e.items()), g) for e, g in integral[:8]],
            "nonintegral_samples": [(sorted(e.items()), g) for e, g in nonintegral[:8]]}


def N2_bm_integer_bases(canon, K=12):
    """修正 BM：返回 C 使 seq[n]=sum C[i] seq[n-i]；特征多项式 x^L - C1 x^{L-1}-...
       检验根是否全为整数（即 g_k 是整数底数幂和）。"""
    import sympy as sp
    x = sp.symbols('x')

    def bm(seq):
        C = [Fq(1)]; B = [Fq(1)]
        L = 0; m = 1; b = Fq(1)
        for n in range(len(seq)):
            d = seq[n] + sum(C[i] * seq[n - i] for i in range(1, L + 1))
            if d == 0:
                m += 1
            elif 2 * L <= n:
                T = C[:]
                coef = d / b
                C += [Fq(0)] * (m + len(B) - len(C))
                for i in range(len(B)):
                    C[i + m] -= coef * B[i]
                L = n + 1 - L; B = T; b = d; m = 1
            else:
                coef = d / b
                C += [Fq(0)] * (m + len(B) - len(C))
                for i in range(len(B)):
                    C[i + m] -= coef * B[i]
                m += 1
        while len(C) > 1 and C[-1] == 0:
            C.pop()
        return L, C[:L + 1]

    rows = []
    for e in canon[:30]:
        if not e:
            continue
        gs = gk(e, K)
        L, C = bm(gs)
        # BM 的 C 满足 seq[n] = -sum_{i>=1} C[i] seq[n-i]，
        # 故特征多项式为 x^L + sum_{i>=1} C[i] x^{L-i}（此前符号写反，已修正）。
        poly = x ** L + sum(sp.Rational(c.numerator, c.denominator) * x ** (L - i)
                            for i, c in enumerate(C[1:], start=1))
        fl = sp.factor_list(sp.Poly(poly, x))[1]
        all_int = all(f.degree() == 1 and f.all_coeffs()[1].q == 1 for f, _ in fl)
        rows.append({"e": sorted(e.items()), "L": L, "all_int_roots": all_int,
                     "g": [str(g) for g in gs[:4]],
                     "poly": str(sp.factor(poly))})
    return rows


def N3_quadratic_form(canon):
    """Q(b_v)=p_2(b_v)=v^2-v；检查 Q(e)=2 的"根"及内积 B。"""
    def p2(e):
        return sum(c * v * v for v, c in e.items())
    roots = []
    for e in canon:
        if p2(e) == 2:
            roots.append(sorted(e.items()))
    # 基 b_v 的内积 B(b_v,b_w)=vw + v^2 delta
    bvals = {v: v * v - v for v in range(2, 8)}
    return {"p2_eq_2_count": len(roots), "roots": roots[:10],
            "Q_bv": bvals}


def N4_support_closure(canon, K=6):
    """supp(F) = supp(e) 的约数闭包；F(b) 的符号模式是否编码几何。"""
    rows = []
    for e in canon[:15]:
        if not e:
            continue
        d = max(e)
        mu = mobius(d)
        Fb = {}
        for b in range(1, d + 1):
            Fb[b] = sum(e.get(b * k, 0) for k in range(1, d // b + 1))
        suppF = sorted(b for b, v in Fb.items() if v)
        suppe = sorted(e)
        rows.append({"e": sorted(e.items()), "supp_e": suppe, "supp_F": suppF,
                     "F": {b: v for b, v in Fb.items() if v}})
    return rows


def main():
    canon = canonical_charges(7)
    print("规范电荷数:", len(canon))

    print("\n=== N1 整周期电荷 ===")
    n1 = N1_integral_period(canon)
    print("整数 g:", n1["n_integral"], " 非整数:", n1["n_nonintegral"])
    print("刻画 supp⊆{1,2} 全真:", n1["all_integral_subset_12"], " 无假阳性:", n1["no_false_pred"])
    print("整数样本:")
    for e, g in n1["integral_samples"][:8]:
        print("   e=", e, " g=", g)

    print("\n=== N2 递推整数底数 ===")
    n2 = N2_bm_integer_bases(canon)
    n_int = sum(1 for r in n2 if r["all_int_roots"])
    print("样本 %d, 整数底数者 %d" % (len(n2), n_int))
    for r in n2[:8]:
        print("   e=", r["e"], "L=", r["L"], "int=", r["all_int_roots"], "poly=", r["poly"], "g=", r["g"])

    print("\n=== N3 二次型根 ===")
    n3 = N3_quadratic_form(canon)
    print("Q(e)=2 的个数:", n3["p2_eq_2_count"])
    print("根:", n3["roots"][:10])
    print("Q(b_v):", n3["Q_bv"])

    print("\n=== N4 支撑闭包 ===")
    n4 = N4_support_closure(canon)
    for r in n4[:6]:
        print("   e=", r["e"], " supp_e=", r["supp_e"], " supp_F=", r["supp_F"], " F=", r["F"])


if __name__ == '__main__':
    main()
