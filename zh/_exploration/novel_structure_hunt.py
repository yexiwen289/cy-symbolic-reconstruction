# -*- coding: utf-8 -*-
"""首创结构搜索：带着"非同构代换"的严格标准，用快速算法的数据做真实探索。

候选方向（每个都要么通过、要么否证，绝不含糊）：
  C1 分母消去结构：g_k = sum_b F(b) S_b(k) 中 S_b(k) 是分数，
     但 g_k 来自整数多项式 log 系数。检验 g_k 的分母是否有统一闭式。
  C2 底数幂和递推：g_k 是底数 {b/a:(a,b)=1} 的幂和，应满足线性递推。
     检验其特征多项式是否整系数、根是否为整数（若是，则底数其实是整数——新结构）。
  C3 sigma 分解：定义整数不变量 h_k = sum_v e_v sigma_k(v)，
     检验 g_k - h_k 的结构（分数部分是否普适）。
  C4 F-支撑的 Möbius 闭包：supp(F) = supp(e) 的约数闭包，
     检验是否能从 g_1..g_K 唯一确定 supp(e)（支撑可辨识性）。

全程 Fraction 精确算术，零浮点。
"""
from __future__ import annotations
import sys, os
from fractions import Fraction as Fq
from math import gcd

sys.path.insert(0, '..')
from bench_purelang import to_int_poly
from discover_support_Od import build_R, g_coeffs_from_int, S_b, F_to_e, mobius, recover_support
import period_group as PG
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))


def canonical_charges(dmax=6):
    seen = {}
    for d in range(1, dmax + 1):
        for l in PG.all_cy_charges(d):
            e = dict(PG.canonical_charge(l))
            seen[tuple(sorted(e.items()))] = e
    return list(seen.values())


def gk_from_e(e, K):
    num_i = to_int_poly(build_R(e)[0])
    den_i = to_int_poly(build_R(e)[1])
    return g_coeffs_from_int(num_i, den_i, K)


def sigma_k(v, k):
    s = 0
    for d in range(1, v + 1):
        if v % d == 0:
            s += d ** k
    return s


def C1_denominator_structure(canon, K=8):
    """g_k 的分母模式。"""
    pat = defaultdict(int)
    all_den = set()
    samples = []
    for e in canon:
        gk = gk_from_e(e, K)
        for k, g in enumerate(gk, start=1):
            den = g.denominator
            pat[den] += 1
            all_den.add(den)
        if len(samples) < 6:
            samples.append((sorted(e.items()), [str(x) for x in gk[:4]]))
    return {"distinct_denominators": sorted(all_den)[:20],
            "denominator_hist": dict(sorted(pat.items(), key=lambda x: -x[1])[:10]),
            "samples": samples}


def C2_recurrence_structure(canon, K=8):
    """检验 g_k 是否满足低阶整系数线性递推：用 Berlekamp-Massey（有理域）。"""
    def bm(seq):
        # 返回最短线性递推的特征多项式系数 c (seq[n] = sum_{i=1..L} c_i seq[n-i])
        C = [Fq(1)]; B = [Fq(1)]
        L = 0; m = 1; b = Fq(1)
        for n in range(len(seq)):
            d = seq[n] + sum(C[i] * seq[n - i] for i in range(1, L + 1) if n - i >= 0)
            if d == 0:
                m += 1
            elif 2 * L <= n:
                T = C[:]
                coef = d / b
                C = C + [Fq(0)] * (m - max(0, len(C) - len(B)))
                # 对齐: C -= coef * x^m * B
                for i in range(len(B)):
                    C[i + m] -= coef * B[i]
                L = n + 1 - L; B = T; b = d; m = 1
            else:
                coef = d / b
                C = C + [Fq(0)] * (max(0, m + len(B) - len(C)))
                for i in range(len(B)):
                    C[i + m] -= coef * B[i]
                m += 1
        # 去掉尾随零
        while len(C) > 1 and C[-1] == 0:
            C.pop()
        return L, C

    results = []
    import sympy as sp
    x = sp.symbols('x')
    for e in canon[:40]:
        if not e:
            continue
        gk = gk_from_e(e, K)
        L, C = bm(gk)
        # 特征多项式 x^L - c1 x^{L-1} - ... ；用 factor_list 看是否全为一次整数因子
        poly = x ** L - sum(sp.Rational(c.numerator, c.denominator) * x ** (L - i) for i, c in enumerate(C[1:], start=1))
        fl = sp.factor_list(sp.Poly(poly, x))[1]
        all_linear_int = all(f.degree() == 1 and f.all_coeffs()[1].q == 1 for f, _ in fl)
        factors = [str(sp.factor(f.as_expr())) for f, _ in fl][:6]
        results.append((L, all_linear_int, factors))
    return results


def C3_sigma_decomposition(canon, K=8):
    """h_k = sum_v e_v sigma_k(v) 与 g_k 的关系。"""
    rows = []
    for e in canon[:12]:
        gk = gk_from_e(e, K)
        hk = [sum(c * sigma_k(v, k) for v, c in e.items()) for k in range(1, K + 1)]
        diff = [gk[k - 1] - hk[k - 1] for k in range(1, K + 1)]
        rows.append({"e": sorted(e.items()),
                     "g1..g3": [str(x) for x in gk[:3]],
                     "h1..h3": [str(x) for x in hk[:3]],
                     "diff1..diff3": [str(x) for x in diff[:3]]})
    return rows


def C4_support_identifiability(canon, K=8):
    """支撑可辨识性：从 g_1..g_K 剥离能否唯一恢复 supp(e)。"""
    ok = 0; total = 0; fails = []
    for e in canon:
        if not e:
            continue
        d = max(e)
        num_i = to_int_poly(build_R(e)[0])
        den_i = to_int_poly(build_R(e)[1])
        total += 1
        try:
            e_rec, Kuse = recover_support(num_i, den_i, d)
            if e_rec == e:
                ok += 1
            else:
                fails.append({"e": sorted(e.items()), "rec": sorted(e_rec.items())})
        except Exception as ex:
            fails.append({"e": sorted(e.items()), "err": str(ex)})
    return {"total": total, "ok": ok, "fail": len(fails), "fails": fails[:5]}


def main():
    canon = canonical_charges(6)
    print("规范电荷数:", len(canon))
    print("\n=== C1 分母消去结构 ===")
    c1 = C1_denominator_structure(canon)
    print("不同分母:", c1["distinct_denominators"])
    print("分母直方图:", c1["denominator_hist"])
    for s in c1["samples"]:
        print("  e=", s[0], " g1..g4=", s[1])

    print("\n=== C3 sigma 分解 ===")
    c3 = C3_sigma_decomposition(canon)
    for r in c3[:5]:
        print("  e=", r["e"])
        print("    g=", r["g1..g3"], " h=", r["h1..h3"], " diff=", r["diff1..diff3"])

    print("\n=== C4 支撑可辨识性 ===")
    c4 = C4_support_identifiability(canon)
    print(c4)

    print("\n=== C2 递推整根性(抽样) ===")
    c2 = C2_recurrence_structure(canon)
    n_int = sum(1 for L, ir, _ in c2 if ir)
    print("抽样 %d 个, 特征根全为整数者: %d" % (len(c2), n_int))
    for L, ir, roots in c2[:6]:
        print("  L=%d int_roots=%s roots=%s" % (L, ir, roots))


if __name__ == '__main__':
    main()
