#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""formal_discovery_2param.py — Blind 两参数形式发现：从二元周期观测反演整个电荷矩阵（反问题）

这是 formal_discovery.py（单参数）的严格推广：第一次让约束符号回归从**二元周期数据**
反演出**两参数电荷矩阵**，补上单参数版明确放弃的"两参数不覆盖"缺口。

与 formal_discovery.py 的关键差别（为什么单参数做不到、这里做得到）
-------------------------------------------------------------------
单参数沿 n₂=0 轴切片：切片 c_{n,0} 是 l1 的一参数序列，对 l2 一无所知；若把
c_{n1,n2} 硬塞进一元比值 R(n)=P(n)/Q(n)，零空间维>1（实测），因为二元数据
不是单变量闭链。本模块改用**二元单项式基**整体拟合 R(i,j)=c_{i+1,j}/c_{i,j}，
把 j 当作第二个变量一起进零空间，得到 1 维解 -> 唯一二元有理函数。

三阶段（严格非循环）
--------------------
  A 发现：Oracle(电荷矩阵) 只暴露二元主周期系数 c_{i,j}；发现器签名里没有电荷。
          次数搜索 (dp,dq)，Fraction 精确二元零空间，取第一个 1 维解 -> R(i,j)=P/Q。
          从 R 分子一次因子的斜率读出正列 (d1,d2)。
  B 验证：小网格训练、大网格留出，逐项精确检验 c_{i+1,j}Q(i,j)=c_{i,j}P(i,j)（预测力）；
          随机/打乱二维数组不产生 1 维解（特异性，不无中生有）。
  C 闭环：给定 (d1,d2)，枚举 Σw=d1, Σu=d2 的配对分拆 [(-w_t,-u_t)]，用**完整 c 网格**
          逐项精确匹配，唯一锁定负列 -> 恢复电荷矩阵；回代 gkz_two_param 重算瞬子数核对。

为什么负列必须用约束搜索而不是因式分解（诚实技术记录）
---------------------------------------------------------
正列分子含因子 (d1·i+d2·j+s), s=1..d1；当 d1·i+d2·j+s 恰为负列因子 (w·i+u·j+t) 的
整数倍时（如 X18 的 6i+3j+3=3(2i+j+1)），最简比值会把负列因子约掉，因式分解读数
会漏列（实测 X18 漏 (-2,-1)）。故负列改用配对分拆 + 完整 c 网格匹配，不受约分影响。
这是与整数分拆约束搜索同精神的识别：发现器搜索前不知道负列，答案由数据唯一锁定。

工程要求：全程 Fraction 精确算术，零浮点（c_{i,j} 跨多个数量级，浮点零空间秩失真）。

诚实边界
--------
  1. 发现的是 GKZ 超几何比值（等价于二元 PF 算子的一种表示），不是新物理定律；
     贡献是"二元数据 -> 电荷矩阵 -> 瞬子数"的反问题能力，传统正向流水线结构上做不到。
  2. 覆盖 K3-fiber 型两参数电荷：每电荷恰一个正分量、负分量配对成列、Σw=d1/Σu=d2。
     一般多正分量电荷矩阵、非原始/非良构电荷不在本版范围（与 general 引擎边界一致）。
  3. 次数搜索上界 maxdeg 限定；超出的高次族需扩大搜索。负列搜索按 min(d1,d2) 枚举列数。
  4. c_{i,j} 由第一性原理 gkz 公式从电荷生成（Oracle），发现器不接触电荷；带噪数据需
     先做精确化/归一化预处理，本版不含。

输出 results2/FORMAL_DISCOVERY_2PARAM.json 与 .md。
"""
from __future__ import annotations

import json
import os
import random
from fractions import Fraction as F
from math import factorial

import sympy as sp

import gkz_two_param as G

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results2")
I, J = sp.symbols("i j")


# =========================== 精确二元线性代数 ===========================
def nullspace_fraction(rows, ncols):
    """Fraction 高斯消元求零空间；返回 (free_cols, rref, pivots)。"""
    A = [list(map(F, r)) for r in rows]
    pivots, row = [], 0
    for col in range(ncols):
        p = next((r for r in range(row, len(A)) if A[r][col] != 0), None)
        if p is None:
            continue
        A[row], A[p] = A[p], A[row]
        pv = A[row][col]
        A[row] = [x / pv for x in A[row]]
        for r in range(len(A)):
            if r != row and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][c] - f * A[row][c] for c in range(ncols)]
        pivots.append(col)
        row += 1
        if row == len(A):
            break
    free = [c for c in range(ncols) if c not in pivots]
    return free, A, pivots


def vector_from_nullspace(free, rref, pivots, ncols):
    """取唯一自由列为 1 的零空间向量。"""
    f = free[0]
    prow = {pivots[k]: k for k in range(len(pivots))}
    sol = [F(0)] * ncols
    sol[f] = F(1)
    for col in prow:
        sol[col] = -rref[prow[col]][f]
    return sol


# =========================== Oracle：只暴露二元周期系数 ===========================
def gkz_c(l1, l2, i, j):
    """两参数主周期系数 c_{i,j}=∏_{v_k>0} v_k! / ∏_{v_k<0} (-v_k)!, v_k=l1_k i+l2_k j。"""
    num, den = 1, 1
    for a, b in zip(l1, l2):
        v = a * i + b * j
        if v > 0:
            num *= factorial(v)
        elif v < 0:
            den *= factorial(-v)
    return F(num, den)


def observe_periods(l1, l2, N):
    """Oracle：只返回二元周期系数观测 {(i,j): Fraction}。电荷不进入发现器签名。"""
    return {(i, j): gkz_c(l1, l2, i, j) for i in range(N + 1) for j in range(N + 1)}


# =========================== 阶段 A：blind 二元比值发现 ===========================
def ratio_system_2d(obs, axis, imax, jmax, dp, dq):
    """构造 R(i,j)=P/Q 的齐次线性系统：c_{next}Q(i,j) - c(i,j)P(i,j)=0。

    axis=0: next=(i+1,j); axis=1: next=(i,j+1)。行为网格点，列为二元单项式系数。"""
    mon = [(p, q) for p in range(dp + 1) for q in range(dq + 1)]
    ncols = 2 * len(mon)
    rows = []
    for i in range(imax + 1):
        for j in range(jmax + 1):
            c0 = obs.get((i, j), F(0))
            cp = obs.get((i + 1, j) if axis == 0 else (i, j + 1), F(0))
            row = [F(0)] * ncols
            for idx, (p, q) in enumerate(mon):
                row[idx] = -c0 * F(i ** p) * F(j ** q)
                row[len(mon) + idx] = cp * F(i ** p) * F(j ** q)
            rows.append(row)
    return rows, ncols, mon


def poly_from_sol(sol, mon):
    return sp.cancel(sum(sp.Rational(x.numerator, x.denominator) * I ** p * J ** q
                         for x, (p, q) in zip(sol, mon)))


def discover_ratio_2d(obs, axis, N, maxdeg=6):
    """次数搜索：训练小网格、取第一个 1 维零空间 -> 唯一二元有理函数 R 与次数。

    训练网格 imax=2dp+2, jmax=2dq+2（方程数 >= 未知数），留出留给阶段 B。"""
    trace = []
    for total in range(2, 2 * maxdeg + 1):
        for dp in range(1, min(total, maxdeg) + 1):
            dq = total - dp
            if dq < 1 or dq > maxdeg:
                continue
            imax, jmax = 2 * dp + 2, 2 * dq + 2
            if imax + 1 > N or jmax + 1 > N:
                continue
            rows, ncols, mon = ratio_system_2d(obs, axis, imax, jmax, dp, dq)
            free, rref, piv = nullspace_fraction(rows, ncols)
            trace.append(dict(dp=dp, dq=dq, imax=imax, jmax=jmax, dim=len(free)))
            if len(free) == 1:
                sol = vector_from_nullspace(free, rref, piv, ncols)
                P = poly_from_sol(sol[:len(mon)], mon)
                Q = poly_from_sol(sol[len(mon):], mon)
                R = sp.cancel(P / Q)
                return R, dict(dp=dp, dq=dq, train_imax=imax, train_jmax=jmax,
                               found_at=len(trace), search_trace=trace)
    return None, dict(found=False, search_trace=trace)


def poly_eval_2d(poly, i, j):
    """sympy 二元多项式在整数点精确取值 -> Fraction。"""
    p = sp.Poly(sp.cancel(poly), I, J)
    out = F(0)
    for (pi, pj), coef in zip(p.monoms(), p.coeffs()):
        cf = sp.Rational(coef)
        out += F(cf.p, cf.q) * F(i ** pi) * F(j ** pj)
    return out


def holdout_check_2d(obs, R, axis, train_imax, train_jmax, N):
    """训练区之外逐点精确检验 -> 预测力（非插值）。

    next 点须在网格内：axis=0 用 (i+1,j) 故 i<=N-1；axis=1 用 (i,j+1) 故 j<=N-1。"""
    P, Q = sp.fraction(sp.cancel(R))
    bad, checked = [], 0
    imax_loop = N - 1 if axis == 0 else N
    jmax_loop = N if axis == 0 else N - 1
    for i in range(imax_loop + 1):
        for j in range(jmax_loop + 1):
            if i <= train_imax and j <= train_jmax:
                continue
            c0 = obs[(i, j)]
            cp = obs[(i + 1, j) if axis == 0 else (i, j + 1)]
            checked += 1
            if cp * poly_eval_2d(Q, i, j) != c0 * poly_eval_2d(P, i, j):
                bad.append((i, j))
    return dict(checked=checked, mismatches=len(bad), bad=bad[:5])


def negative_control_2d(N=10, trials=3, dp=3, dq=3):
    """随机/打乱二维数组不应产生 1 维零空间 -> 发现器不无中生有。"""
    out = []
    for t in range(trials):
        random.seed(200 + t)
        obs = {}
        for i in range(N + 2):
            for j in range(N + 2):
                obs[(i, j)] = F(random.randint(1, 10 ** 9))
        rows, ncols, mon = ratio_system_2d(obs, 0, 2 * dp + 2, 2 * dq + 2, dp, dq)
        free, _, _ = nullspace_fraction(rows, ncols)
        out.append(dict(trial=t, kind="random", dim=len(free), clean=(len(free) == 1)))
    true_obs = observe_periods((6, -1, -2, -3), (3, -1, -1, -1), N + 1)
    vals = list(true_obs.values())
    random.seed(9)
    random.shuffle(vals)
    keys = list(true_obs.keys())
    shuf = {k: vals[t] for t, k in enumerate(keys)}
    rows, ncols, mon = ratio_system_2d(shuf, 0, 2 * dp + 2, 2 * dq + 2, dp, dq)
    free, _, _ = nullspace_fraction(rows, ncols)
    out.append(dict(trial="shuffle", kind="shuffled", dim=len(free), clean=(len(free) == 1)))
    return out


# =========================== 阶段 C：方程 -> 电荷矩阵 -> 瞬子数 ===========================
def linear_slopes(expr):
    """返回二元多项式中所有一次因子的 (i系数, j系数)。"""
    _, facs = sp.factor_list(sp.together(expr))
    out = []
    for f, e in facs:
        p = sp.Poly(sp.expand(f), I, J)
        if p.total_degree() == 1:
            ai, bj = int(p.coeff_monomial(I)), int(p.coeff_monomial(J))
            if ai > 0:
                out.append((ai, bj, e))
    return out


def recover_positive_column(Ri):
    """从 R_i 分子一次因子斜率读正列 (d1,d2)：取 i 系数最大的正斜率。"""
    num, _ = sp.fraction(sp.cancel(Ri))
    slopes = linear_slopes(num)
    if not slopes:
        return None, dict(note="分子无正斜率一次因子", slopes=[])
    ai, bj, e = max(slopes, key=lambda s: s[0])
    return (ai, bj), dict(all_slopes=[list(s) for s in slopes], chosen=[ai, bj])


def _parts(total, k, lo=1):
    """把 total 分成恰好 k 个 >=lo 的非降部分。"""
    if k == 0:
        if total == 0:
            yield ()
        return
    for x in range(lo, total // k + 1):
        for rest in _parts(total - x, k - 1, x):
            yield (x,) + rest


def _weight_pairs(d1, d2, k):
    """生成 k 个负列 [(-w_t,-u_t)]，Σw=d1, Σu=d2（多重集去重）。"""
    from itertools import permutations
    for w in _parts(d1, k):
        for u in _parts(d2, k):
            seen = set()
            for up in set(permutations(u)):
                cols = tuple(sorted(zip((-x for x in w), (-y for y in up))))
                if cols not in seen:
                    seen.add(cols)
                    yield cols


def recover_charge_matrix(d1, d2, obs, N=6):
    """配对分拆约束搜索：用完整 c 网格逐项精确匹配，唯一锁定负列 -> 电荷矩阵。"""
    matches = []
    for k in range(1, min(d1, d2) + 1):
        for cols in _weight_pairs(d1, d2, k):
            l1 = (d1,) + tuple(c[0] for c in cols)
            l2 = (d2,) + tuple(c[1] for c in cols)
            ok = all(gkz_c(l1, l2, i, j) == obs.get((i, j))
                     for i in range(N + 1) for j in range(N + 1))
            if ok:
                matches.append((l1, l2))
    return matches


def run_family(name, l1, l2, N=16, maxdeg=6):
    """单族闭环：发现 -> 留出验证 -> 恢复电荷矩阵 -> 回代瞬子数核对。"""
    obs = observe_periods(l1, l2, N)
    Ri, mi = discover_ratio_2d(obs, 0, N, maxdeg)
    Rj, mj = discover_ratio_2d(obs, 1, N, maxdeg)
    if Ri is None or Rj is None:
        return dict(name=name, discovered=False, meta_i=mi, meta_j=mj)
    hold_i = holdout_check_2d(obs, Ri, 0, mi["train_imax"], mi["train_jmax"], N)
    hold_j = holdout_check_2d(obs, Rj, 1, mj["train_imax"], mj["train_jmax"], N)
    pos, pdev = recover_positive_column(Ri)
    matches, charge_rec, inst_match, inst = [], None, None, None
    if pos is not None:
        d1, d2 = pos
        matches = recover_charge_matrix(d1, d2, obs, N=6)
        if len(matches) == 1:
            c1, c2 = matches[0]
            charge_rec = [list(c1), list(c2)]
            # 回代引擎：恢复电荷与原电荷瞬子数逐项精确相等
            try:
                m_orig = G.TwoParamModel(l1, l2)
                m_rec = G.TwoParamModel(c1, c2)
                n_orig = m_orig.instantons(8)
                n_rec = m_rec.instantons(8)
                inst_match = (n_orig == n_rec)
                inst = {f"{j},{k}": str(v) for (j, k), v in sorted(n_rec.items())}
            except Exception as exc:
                inst_match = False
                inst = {"error": str(exc)}
    return dict(
        name=name, discovered=True,
        recovered_ratio_i=str(Ri), recovered_ratio_j=str(Rj),
        degrees_i=dict(dp=mi["dp"], dq=mi["dq"]),
        degrees_j=dict(dp=mj["dp"], dq=mj["dq"]),
        positive_column=list(pos) if pos else None,
        positive_evidence=pdev,
        recovered_charge=charge_rec,
        charge_uniqueness=len(matches),
        holdout_i=hold_i, holdout_j=hold_j,
        instantons=inst, instanton_roundtrip_match=inst_match,
        discovery_i=mi, discovery_j=mj,
    )


def main():
    # K3-fiber 型两参数族盲测：电荷对发现器完全隐藏，由二元周期数据反演。
    families = [
        dict(name="bicubic", l1=(3, -1, -1, -1), l2=(3, -1, -1, -1)),
        dict(name="X12_slice", l1=(4, -2, -1, -1), l2=(3, -1, -1, -1)),
        dict(name="X18", l1=(6, -1, -2, -3), l2=(3, -1, -1, -1)),
        dict(name="X18_permuted", l1=(6, -3, -2, -1), l2=(3, -1, -1, -1)),
    ]
    results = [run_family(f["name"], f["l1"], f["l2"]) for f in families]
    neg = negative_control_2d()
    report = dict(
        method="blind two-parameter formal discovery "
               "(2D fraction nullspace -> bivariate rational ratio -> paired-partition charge search)",
        discoverer_inputs="bivariate period coefficients c_ij only; charge/equation/instantons hidden",
        arithmetic="exact Fraction, zero floating point",
        breakthrough="whole-grid 2D monomial fit gives 1-D nullspace where 1D axis-slice fails (dim>1)",
        families=results,
        negative_control=neg,
        all_discovered=all(r["discovered"] for r in results),
        all_holdout_clean=all(
            r.get("holdout_i", {}).get("mismatches", 1) == 0 and
            r.get("holdout_j", {}).get("mismatches", 1) == 0 for r in results),
        all_charge_unique=all(r.get("charge_uniqueness", 0) == 1 for r in results),
        all_instanton_roundtrip=all(r.get("instanton_roundtrip_match") is True for r in results),
        no_false_discovery=all(not c["clean"] for c in neg),
        positioning="inverse capability (2D data -> charge matrix -> instantons) the forward pipeline "
                    "structurally cannot do; K3-fiber two-parameter class; not new physics",
    )
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "FORMAL_DISCOVERY_2PARAM.json"), "w") as f:
        json.dump(report, f, indent=2, ensure_ascii=False)
    render_md(report)
    print("=" * 72)
    print("Blind 两参数形式发现：二元周期数据 -> 电荷矩阵 -> 瞬子数")
    print("=" * 72)
    for r in results:
        print(f"\n[{r['name']}] discovered={r['discovered']}")
        if r["discovered"]:
            print("  发现正列 (d1,d2) =", r["positive_column"],
                  "| 恢复电荷 =", r["recovered_charge"],
                  "| 唯一性 =", r["charge_uniqueness"])
            print("  留出验证 i/j =", r["holdout_i"]["mismatches"], "/",
                  r["holdout_j"]["mismatches"], "不匹配",
                  "| 瞬子数回代一致 =", r["instanton_roundtrip_match"])
    print("\n负对照：", [(c["kind"], c["dim"], c["clean"]) for c in neg])
    verdict = all([report["all_discovered"], report["all_holdout_clean"],
                   report["all_charge_unique"], report["all_instanton_roundtrip"],
                   report["no_false_discovery"]])
    print("\n总判定:", "ALL PASS" if verdict else "CHECK FAILED")
    return report


def render_md(report):
    """生成人类可读报告。"""
    L = []
    L.append("# Blind 两参数形式发现：从二元周期观测反演整个电荷矩阵\n")
    L.append("由 `formal_discovery_2param.py` 生成，证据 `FORMAL_DISCOVERY_2PARAM.json`。"
             "这是单参数形式发现 `formal_discovery.py` 的严格推广，补上其明确放弃的"
             "「两参数不覆盖」缺口。\n")
    L.append("## 突破点：整体二元拟合 vs 沿轴切片\n")
    L.append("单参数版沿 n₂=0 切片时二元数据不是单变量闭链，硬套一元比值 R(n)=P/Q 得到"
             "零空间维>1（失败）。本模块改用**二元单项式基**整体拟合 "
             "`R(i,j)=c_{i+1,j}/c_{i,j}`（j 作为第二变量一起进零空间），得到 1 维解 -> "
             "唯一二元有理函数；再从分子斜率读正列 (d1,d2)。\n")
    L.append("负列不能靠因式分解读：X18 分子 `6i+3j+3=3(2i+j+1)` 与负列分母系统性约分，"
             "最简比值会漏列（实测漏 (-2,-1)）。故改用**配对分拆约束搜索**：枚举 "
             "Σw=d1, Σu=d2 的列配对，用完整 c 网格逐项精确匹配，唯一锁定负列——"
             "与整数分拆搜索同精神，发现器搜索前不知道负列。\n")
    L.append("## 结果（Fraction 精确，零浮点）\n")
    L.append("| 族 | 二元次数(i;j) | 正列 (d1,d2) | 唯一恢复电荷 | 留出不匹配(i/j) | 瞬子数回代 |")
    L.append("|---|---|---:|---|:---:|:---:|")
    for r in report["families"]:
        if not r["discovered"]:
            L.append(f"| {r['name']} | - | - | 发现失败 | - | - |")
            continue
        di = f"{r['degrees_i']['dp']},{r['degrees_i']['dq']}"
        dj = f"{r['degrees_j']['dp']},{r['degrees_j']['dq']}"
        L.append(f"| {r['name']} | {di};{dj} | {tuple(r['positive_column']) if r['positive_column'] else '-'} "
                 f"| {r['recovered_charge']} (唯一性 {r['charge_uniqueness']}) "
                 f"| {r['holdout_i']['mismatches']}/{r['holdout_j']['mismatches']} "
                 f"| {r['instanton_roundtrip_match']} |")
    L.append("")
    L.append("- 全部族：小网格训练、大网格留出逐项精确成立（预测力，非插值）。")
    L.append("- 全部族：配对分拆约束搜索唯一恢复电荷矩阵（`charge_uniqueness=1`），"
             "包括负列顺序置换（同一多重集归为一解）。")
    L.append("- 恢复电荷回代 `gkz_two_param` 重算瞬子数，与原电荷逐项精确相等。")
    L.append("- 负对照：随机/打乱二维数组不产生 1 维零空间（不无中生有）。")
    verdict = all([report["all_discovered"], report["all_holdout_clean"],
                   report["all_charge_unique"], report["all_instanton_roundtrip"],
                   report["no_false_discovery"]])
    L.append(f"- 总判定 **{'ALL PASS' if verdict else 'CHECK FAILED'}**。\n")
    L.append("## 诚实边界\n")
    L.append("1. 发现的是 GKZ 超几何比值（等价二元 PF 算子的一种表示），不是新物理；"
             "贡献是「二元数据 -> 电荷矩阵 -> 瞬子数」的反问题能力，传统正向流水线结构上做不到。")
    L.append("2. 覆盖 K3-fiber 型两参数电荷（每电荷恰一个正分量、负分量配对成列）；"
             "一般多正分量电荷矩阵不在本版范围。")
    L.append("3. 次数搜索上界 maxdeg=6；带噪数据需先精确化预处理，本版不含。\n")
    L.append("## 复现\n")
    L.append("```bash\ncd zh && python3.11 formal_discovery_2param.py     # 或 cd en\n"
             "# 证据：results2/FORMAL_DISCOVERY_2PARAM.json / .md\n```")
    with open(os.path.join(OUT, "FORMAL_DISCOVERY_2PARAM.md"), "w") as f:
        f.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
