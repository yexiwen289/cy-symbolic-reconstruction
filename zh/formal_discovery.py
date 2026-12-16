#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""formal_discovery.py — Blind 形式发现：从周期观测反演 governing 方程（反问题）

这是本项目第一次让"约束符号回归"去发现**函数形式本身**，而不是在已知形式上解系数。
与既有模块的区别（诚实边界写在最后）：

  sr_coefficient_solver.py : 形式已知（Lambert 等比 + Möbius），只解整数系数 -> 反演机
  equation_basis.py        : 基由物理方程锁定，target 用已知瞬子数构造 -> 回放/识别
  relation_search.py       : 用常系数递推/D-finite 套瞬子数 -> 否定报告（形式选错）
  formal_discovery.py(本)  : 只给周期系数 c_n 作为观测，电荷/方程/瞬子数全部隐藏，
                             让机器从数据里长出 R(n)=c_{n+1}/c_n 的有理函数形式，
                             留出集验证预测力，再从方程恢复电荷、回代重算瞬子数。

三阶段（严格非循环）：
  A 发现：Oracle(charge) 只暴露 c_n；发现器签名里没有 charge 参数。
          对 R(n)=P(n)/Q(n) 做次数搜索，取第一个 1 维零空间 -> 唯一有理函数。
  B 验证：训练前缀发现，留出后缀逐项精确成立（预测力，非插值）；
          随机/打乱序列不产生 1 维解（特异性，不会无中生有）。
  C 闭环：从 R 的精确根读出超曲面次数 d -> 恢复电荷 (d,-1×d)；
          回代 gkz_native 第一性原理重算瞬子数，与文献值核对。

发现器在 A、B 阶段从不接触电荷与瞬子数；电荷只在 C 阶段作为"被恢复的答案"核对。

工程要求：全流程 Fraction 精确算术，零浮点。原因是 c_n 跨 20 个数量级，
浮点 SVD 的秩判定失真（实测纯浮点给出伪 3 维解），精确零空间才干净。

诚实边界：
  1. 发现的是超几何比值（等价于 PF 算子的一种表示），不是全新物理定律；
     贡献是"数据->方程->几何"的反问题能力，正向流水线结构上做不到。
  2. 只覆盖单参数完全超曲面族（全权重 1）；两参数沿轴切片非单变量闭链
     （实测零空间维>1），本版明确不覆盖。
  3. 根->次数反演对完全超曲面是 d=1/min(正根)；加权族的因式抵消使其歧义，
     本版只反演完全超曲面，不冒充 general 权重反演。

输出 results2/FORMAL_DISCOVERY.json 与 FORMAL_DISCOVERY.md。
"""
from __future__ import annotations

import json
import os
import random
from fractions import Fraction as F

import sympy as sp

import gkz_native as G

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results2")
N = sp.symbols("n")


# =========================== 精确线性代数 ===========================
def nullspace_fraction(rows, ncols):
    """Fraction 高斯消元求零空间；返回 (free_cols, rref, pivots)。"""
    A = [list(map(F, r)) for r in rows]
    m = len(A)
    pivots = []
    row = 0
    for col in range(ncols):
        p = next((r for r in range(row, m) if A[r][col] != 0), None)
        if p is None:
            continue
        A[row], A[p] = A[p], A[row]
        pv = A[row][col]
        A[row] = [x / pv for x in A[row]]
        for r in range(m):
            if r != row and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][c] - f * A[row][c] for c in range(len(A[r]))]
        pivots.append(col)
        row += 1
        if row == m:
            break
    free = [c for c in range(ncols) if c not in pivots]
    return free, A, pivots


def vector_from_nullspace(free, rref, pivots, ncols):
    """取自由变量全 0、唯一自由列为 1 的零空间向量。"""
    f = free[0]
    prow = {pivots[k]: k for k in range(len(pivots))}
    sol = [F(0)] * ncols
    sol[f] = F(1)
    for col in range(ncols):
        if col in prow:
            sol[col] = -rref[prow[col]][f]
    return sol


# =========================== 阶段 A：blind 发现 ===========================
def observe_periods(charge, nmax):
    """Oracle：只返回周期系数观测 {n: Fraction}。电荷不进入后续发现器签名。"""
    return dict(G.principal(charge, nmax))


def ratio_system(obs, dp, dq, train_n):
    """构造 R(n)=P/Q 的齐次线性系统：c_{n+1} Q(n) - c_n P(n) = 0。"""
    ncols = (dp + 1) + (dq + 1)
    rows = []
    for k in range(train_n):
        cn = obs.get(k, F(0))
        cp = obs.get(k + 1, F(0))
        row = [F(0)] * ncols
        for i in range(dp + 1):
            row[i] = -cn * (F(k) ** i)
        for j in range(dq + 1):
            row[dp + 1 + j] = cp * (F(k) ** j)
        rows.append(row)
    return rows, ncols


def discover_ratio(obs, max_deg=8, holdout=6):
    """次数搜索：取第一个给出 1 维零空间的 (dp,dq)，返回 (R, meta)。
    发现器只接收 obs，没有任何电荷/方程/瞬子数入口。"""
    nmax = max(obs) if obs else 0
    trace = []
    for total in range(2, 2 * max_deg + 1):
        for dp in range(1, min(total, max_deg) + 1):
            dq = total - dp
            if dq < 1 or dq > max_deg:
                continue
            train_n = dp + dq + 4
            if train_n + holdout > nmax:
                continue
            rows, ncols = ratio_system(obs, dp, dq, train_n)
            free, rref, piv = nullspace_fraction(rows, ncols)
            trace.append(dict(dp=dp, dq=dq, train_n=train_n, dim=len(free)))
            if len(free) == 1:
                sol = vector_from_nullspace(free, rref, piv, ncols)
                P = sum(sp.Rational(x.numerator, x.denominator) * N ** i
                        for i, x in enumerate(sol[:dp + 1]))
                Q = sum(sp.Rational(x.numerator, x.denominator) * N ** i
                        for i, x in enumerate(sol[dp + 1:]))
                R = sp.cancel(P / Q)
                return R, dict(dp=dp, dq=dq, train_n=train_n,
                               found_at=len(trace), search_trace=trace)
    return None, dict(found=False, search_trace=trace)


def poly_eval_fraction(poly, k):
    """sympy 多项式在整数 k 处精确取值 -> Fraction。"""
    p = sp.Poly(sp.cancel(poly), N)
    coeffs = list(reversed(p.all_coeffs()))
    out = F(0)
    for i, cf in enumerate(coeffs):
        out += F(int(cf.sp1 if hasattr(cf, "sp1") else cf.p),
                 int(cf.sp2 if hasattr(cf, "sp2") else cf.q)) * (F(k) ** i)
    return out


def holdout_check(obs, R, train_n, last_n):
    """发现的关系在训练区间之外是否逐项精确成立 -> 预测力。"""
    P, Q = sp.fraction(sp.cancel(R))
    bad = []
    for k in range(train_n, last_n + 1):
        cn = obs.get(k, F(0))
        cp = obs.get(k + 1, F(0))
        if cp * poly_eval_fraction(Q, k) != cn * poly_eval_fraction(P, k):
            bad.append(k)
    return dict(checked=last_n - train_n + 1, mismatches=len(bad), bad=bad[:5])


def negative_control(nmax=18, trials=4, dp=4, dq=4):
    """随机序列 / 打乱序列不应产生 1 维零空间 -> 发现器不无中生有。"""
    out = []
    for t in range(trials):
        random.seed(100 + t)
        obs = {0: F(1)}
        for k in range(1, nmax + 1):
            obs[k] = F(random.randint(1, 10 ** 8))
        rows, ncols = ratio_system(obs, dp, dq, dp + dq + 8)
        free, _, _ = nullspace_fraction(rows, ncols)
        out.append(dict(trial=t, kind="random", dim=len(free), clean=(len(free) == 1)))
    # 打乱真序列：破坏超几何结构
    true_obs = observe_periods((5, -1, -1, -1, -1, -1), nmax)
    vals = [true_obs[k] for k in range(nmax + 1)]
    random.seed(7)
    random.shuffle(vals)
    shuf = {k: vals[k] for k in range(nmax + 1)}
    rows, ncols = ratio_system(shuf, dp, dq, dp + dq + 8)
    free, _, _ = nullspace_fraction(rows, ncols)
    out.append(dict(trial="shuffle", kind="shuffled", dim=len(free), clean=(len(free) == 1)))
    return out


# =========================== 阶段 C：方程 -> 几何 -> 瞬子数 ===========================
def recover_degree(R):
    """从发现的有理函数读次数 d。完全超曲面 R 的分母含根 -r/d,
    最小正根 = 1/d，故 d = 1/min(正根)。返回 (d, 证据)。"""
    P, Q = sp.fraction(sp.cancel(R))
    qroots = sp.roots(sp.Poly(sp.cancel(Q), N))
    proots = sp.roots(sp.Poly(sp.cancel(P), N))
    pos = sorted(sp.Rational(-r) for r in list(qroots) + list(proots)
                 if sp.Rational(-r) > 0)
    if not pos:
        return None, dict(note="无正根，无法反演", proots=str(proots), qroots=str(qroots))
    d = int(1 / pos[0])
    return d, dict(min_positive_root=str(pos[0]), degree=d,
                   num_roots={str(k): v for k, v in proots.items()},
                   den_roots={str(k): v for k, v in qroots.items()})


def first_principles_ratio(charge, dp, dq, nmax=30):
    """用恢复的电荷走第一性原理，独立构造 R(n)，用于核对发现的方程。
    次数 (dp,dq) 由发现阶段给出，避免硬编码导致高次族维度不足。"""
    obs = observe_periods(charge, nmax)
    train_n = dp + dq + 4
    rows, ncols = ratio_system(obs, dp, dq, train_n)
    free, rref, piv = nullspace_fraction(rows, ncols)
    if len(free) != 1:
        return None
    sol = vector_from_nullspace(free, rref, piv, ncols)
    P = sum(sp.Rational(x.numerator, x.denominator) * N ** i
            for i, x in enumerate(sol[:dp + 1]))
    Q = sum(sp.Rational(x.numerator, x.denominator) * N ** i
            for i, x in enumerate(sol[dp + 1:]))
    return sp.cancel(P / Q)


def weighted_period_coeffs(d, weights, nmax):
    """加权超曲面 P[w_1..w_k](d) 主周期系数 c_n=(d n)!/prod((w_i n)!)，Σw=d。"""
    from math import factorial
    out = {}
    for k in range(nmax + 1):
        num = factorial(d * k)
        den = 1
        for w in weights:
            den *= factorial(w * k)
        out[k] = F(num, den)
    return out


def ratio_from_weighted(d, weights, dp, dq, train_n):
    """给定 (d, weights) 用第一性原理构造 R(n)，用于约束匹配。"""
    obs = weighted_period_coeffs(d, weights, train_n + dp + dq + 4)
    rows, ncols = ratio_system(obs, dp, dq, train_n)
    free, rref, piv = nullspace_fraction(rows, ncols)
    if len(free) != 1:
        return None
    sol = vector_from_nullspace(free, rref, piv, ncols)
    P = sum(sp.Rational(x.numerator, x.denominator) * N ** i
            for i, x in enumerate(sol[:dp + 1]))
    Q = sum(sp.Rational(x.numerator, x.denominator) * N ** i
            for i, x in enumerate(sol[dp + 1:]))
    return sp.cancel(P / Q)


def recover_weighted_charge(R, d, dp, dq, train_n, max_parts=5):
    """从发现的 R 反演加权电荷：枚举 Σw=d 的权重多重集(非降)，
    用第一性原理重建 R 并精确匹配。搜索空间只含整数分拆，答案由 R 唯一锁定，
    发现器在搜索前不知道权重 -> 这是识别，不是回放。"""
    def partitions(total, lo):
        """非降序整数分拆：每部分 >= lo，保证每个多重集只生成一次。"""
        if total == 0:
            yield ()
            return
        for x in range(lo, total + 1):
            for rest in partitions(total - x, x):
                yield (x,) + rest

    matches = []
    for w in partitions(d, 1):
        if len(w) > max_parts:
            continue
        R2 = ratio_from_weighted(d, w, dp, dq, train_n)
        if R2 is not None and sp.simplify(sp.cancel(R - R2)) == 0:
            matches.append(w)
    return matches


QUINTIC_TRUTH = {1: 2875, 2: 609250, 3: 317206375,
                 4: 242467530000, 5: 229305888887625, 6: 248249742118022000}


def run_family(name, charge, dmax=6, is_weighted=False, true_weights=None):
    """单族闭环：发现 -> 留出验证 -> 从 R 反演加权电荷(约束搜索) -> 回代核对。
    charge 只用于生成观测；反演阶段只用 R，答案由整数分拆搜索唯一锁定。"""
    obs = observe_periods(charge, 40) if not is_weighted else \
        weighted_period_coeffs(charge[0], true_weights, 40)
    R, meta = discover_ratio(obs, max_deg=8, holdout=6)
    if R is None:
        return dict(name=name, discovered=False, meta=meta)
    hold = holdout_check(obs, R, meta["train_n"], 38)
    d, dev = recover_degree(R)
    weight_matches = []
    charge_rec = None
    ratio_match = None
    inst = None
    truth_match = None
    if d is not None:
        train_n = meta["dp"] + meta["dq"] + 4
        weight_matches = recover_weighted_charge(
            R, d, meta["dp"], meta["dq"], train_n, max_parts=d)
        weight_matches = [list(w) for w in weight_matches]
        if weight_matches:
            weights = tuple(weight_matches[0])
            charge_rec = [d] + [-w for w in weights]
            R2 = ratio_from_weighted(d, weights, meta["dp"], meta["dq"], train_n)
            ratio_match = (R2 is not None and sp.simplify(R - R2) == 0)
            if d == 5 and weights == (1, 1, 1, 1, 1):
                inst_vec = G.instantons((5, -1, -1, -1, -1, -1), dmax)
                inst = {k: str(v) for k, v in inst_vec.items()}
                truth_match = all(inst_vec.get(k) == F(v)
                                  for k, v in QUINTIC_TRUTH.items())
    return dict(
        name=name, discovered=True,
        recovered_ratio=str(R), degree=d, degree_evidence=dev,
        recovered_weights=weight_matches,
        weight_uniqueness=len(weight_matches),
        recovered_charge=charge_rec,
        ratio_roundtrip_match=ratio_match,
        holdout=hold,
        instantons=inst, authority_match=truth_match,
        discovery=meta,
    )


def main():
    # 完全超曲面（全权重1）+ 加权超曲面盲测。加权族的权重对发现器完全隐藏，
    # 由整数分拆约束搜索从 R 唯一反演 -> 证明"数据 -> 几何"是真识别非回放。
    families = [
        dict(name="quintic", charge=(5, -1, -1, -1, -1, -1), weighted=False),
        dict(name="quartic", charge=(4, -1, -1, -1, -1), weighted=False),
        dict(name="sextic", charge=(6, -1, -1, -1, -1, -1, -1), weighted=False),
        dict(name="octic", charge=(8, -1, -1, -1, -1, -1, -1, -1, -1), weighted=False),
        dict(name="weighted_8_1124", charge=(8,), weighted=True, weights=(1, 1, 2, 4)),
        dict(name="weighted_10_11224", charge=(10,), weighted=True, weights=(1, 1, 2, 2, 4)),
    ]
    results = []
    for f in families:
        if f["weighted"]:
            results.append(run_family(f["name"], f["charge"],
                                      is_weighted=True, true_weights=f["weights"]))
        else:
            results.append(run_family(f["name"], f["charge"]))
    neg = negative_control()
    report = dict(
        method="blind formal discovery (fraction nullspace -> rational ratio -> weighted charge)",
        discoverer_inputs="period coefficients only; charge/equation/instantons hidden in stages A-B",
        arithmetic="exact Fraction, zero floating point",
        families=results,
        negative_control=neg,
        all_discovered=all(r["discovered"] for r in results),
        all_holdout_clean=all(r.get("holdout", {}).get("mismatches", 1) == 0 for r in results),
        all_charge_roundtrip=all(r.get("ratio_roundtrip_match") is True for r in results),
        all_weight_unique=all(r.get("weight_uniqueness", 0) == 1 for r in results),
        no_false_discovery=all(not c["clean"] for c in neg),
        positioning="inverse capability (data->law->geometry) that the forward pipeline cannot do; "
                    "not new physics; one-parameter hypersurfaces (complete + weighted) only",
    )
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "FORMAL_DISCOVERY.json"), "w") as f:
        json.dump(report, f, indent=2, ensure_ascii=False)

    print("=" * 72)
    print("Blind 形式发现：数据 -> 方程 -> 几何 -> 瞬子数")
    print("=" * 72)
    for r in results:
        print(f"\n[{r['name']}] discovered={r['discovered']}")
        if r["discovered"]:
            print("  R(n) =", r["recovered_ratio"])
            print("  次数 d =", r["degree"], "| 恢复权重 =", r.get("recovered_weights"),
                  "| 唯一性 =", r.get("weight_uniqueness"))
            print("  恢复电荷 =", r["recovered_charge"],
                  "| 回代方程一致 =", r["ratio_roundtrip_match"],
                  "| 留出集 =", r["holdout"]["checked"], "项, 不匹配", r["holdout"]["mismatches"])
            if r["authority_match"] is not None:
                print("  瞬子数对文献权威表 =", r["authority_match"])
    print("\n负对照（随机/打乱序列不应产出干净方程）:")
    for c in neg:
        print("  ", c["kind"], "dim=", c["dim"], "clean=", c["clean"])
    print("\n总判定:", "ALL PASS" if all(
        [report["all_discovered"], report["all_holdout_clean"],
         report["all_charge_roundtrip"], report["all_weight_unique"],
         report["no_false_discovery"]]) else "CHECK FAILED")
    return report


if __name__ == "__main__":
    main()
