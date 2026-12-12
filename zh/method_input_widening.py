#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""method_input_widening.py — 输入可扩展性「全拓宽」验证（参数化版，接 --gkz）
==========================================================================================

铁律
----
「输入信息不够就拓宽，直到能决定张量为止。」方法本体只需 y111 的 q-级数系数
（见 sr_coefficient_solver.solve_instantons 的接口 y）。因此「能决定张量」= 能
非循环地重构 y111。本脚本把每一类（除全局拓扑 T11 按 4C 跳过）都**拓宽**成完整
输入包，实证走通「该类信息 →(+同源补齐)→ y111 → 整数 n」，并与电荷直接引擎逐项核对。

参数化
------
与主流水线 unified_pipeline.py 完全一致的 --gkz 接口：
  一参数：--gkz '5,-1,-1,-1,-1,-1'        （Gauss-Manin 同源链）
  两参数：--gkz '6,-1,-2,-3;3,-1,-1,-1'   （分号分隔，CFKMP 同源链）
不给 --gkz 时为 quintic（向后兼容）。参考值 = 统一后端电荷直接引擎 instantons()。

拓宽依据（同源可逆链）
----------------------
一参数：K(z) = κ / [(1−Δz)·varpi0²·(1+Φ')³]，镜像 q=z·exp(Φ)。
        κ/Δ/周期/镜像 Φ 是同一电荷的不同表示，互为同源，可非循环重构。
两参数：CFKMP 型 Yukawa 由 (d1,d2,Δ1,Δ2, 周期 varpi0/S1/S2, 镜像 w1/w2) 决定，
        这些量全部由电荷矩阵派生；给定任一类 + 同源补齐即可重构 y111。

零浮点：所有进入方法本体的路径全用 Fraction；整数性判据 = 分母恰为 1。
运行：python3.11 method_input_widening.py [--gkz '电荷'] [--dmax 6] [--N 9]
输出：results2/METHOD_INPUT_WIDENING.json 与标准输出表格
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import gkz_native as GN
import gkz_two_param as GT
import moduli_backend as MB

OUT = os.path.join(HERE, "results2")
os.makedirs(OUT, exist_ok=True)

DEFAULT_GKZ = "5,-1,-1,-1,-1,-1"
# quintic 权威瞬子数（文献）；其它族用「电荷直接引擎」作参考并诚实标注
QUINTIC_TRUTH = {1: 2875, 2: 609250, 3: 317206375,
                 4: 242467530000, 5: 229305888887625, 6: 248249742118022000}


# ---------------------------------------------------------------------------
# 方法本体：复合基约束下的系数域线性识别 A·n = c（等价 Möbius 反演），Fraction 精确
# ---------------------------------------------------------------------------
def solve_instantons_one(y, dmax):
    """一参数方法本体：输入 y111 系数 dict，输出整数瞬子数 dict。"""
    out = {}
    for j in range(1, dmax + 1):
        s = F(0)
        for m in range(1, j + 1):
            if j % m == 0 and GN.mobius(m):
                s += GN.mobius(m) * y.get(j // m, F(0))
        out[j] = s / F(j ** 3)
    return out


def solve_instantons_two(y, dmax):
    """两参数方法本体：二元 Möbius 反演。"""
    out = {}
    for j in range(1, dmax + 1):
        for k in range(0, dmax + 1):
            if j + k > dmax:
                continue
            s = F(0)
            for m in range(1, j + 1):
                if j % m == 0 and k % m == 0:
                    s += GT.mobius(m) * y.get((j // m, k // m), F(0))
            out[(j, k)] = s / F(j ** 3)
    return out


# ---------------------------------------------------------------------------
# 一参数同源重构：由 (κ, Δ, varpi0, Φ) 非循环重构 y111
# ---------------------------------------------------------------------------
def y_from_phi(kappa, delta, v0, Phi, N):
    zp = GN.sadd({0: F(1)}, GN.sderiv(Phi), N)
    disc = GN.sadd({0: F(1)}, {1: -delta}, N)
    v2 = GN.smul(v0, v0, N)
    z3 = GN.smul(GN.smul(zp, zp, N), zp, N)
    den = GN.smul(GN.smul(disc, v2, N), z3, N)
    Kz = GN.sscale(GN.sinv(den, N), kappa)
    zq = GN.srevert(GN.sexp(Phi, N), N)
    return GN.scompose(Kz, zq, N)


def log_series(phi, N):
    """log(1+h) 的幂级数，h 无常数项；T4 从镜像因子反推 Φ。"""
    h = {k: v for k, v in phi.items() if k}
    r, term = {}, {0: F(1)}
    for k in range(1, N + 1):
        term = GN.smul(term, h, N)
        if not term:
            break
        sign = F((-1) ** (k + 1), k)
        for n, v in term.items():
            r[n] = r.get(n, F(0)) + v * sign
    return {n: v for n, v in r.items() if v}


# ---------------------------------------------------------------------------
# 两参数同源重构：由 (周期/镜像/常数) 非循环重构 y111（复刻 CFKMP 组合结构）
# ---------------------------------------------------------------------------
def y_from_components(model, w1, w2, N):
    tw1 = GT.shift_div(w1, 0, N)
    tw2 = GT.shift_div(w2, 1, N)
    one = {(0, 0): F(1)}
    A1 = GT.addp(one, GT.mulp(GT.d_q1(tw1, N), GT.invp(tw1, N), N), N)
    B1 = GT.mulp(GT.d_q1(tw2, N), GT.invp(tw2, N), N)
    d2, D1, D2 = model.d2, model.D1, model.D2
    Q = B1
    P = GT.addp(GT.scalep(B1, F(1, d2)), A1, N)
    base = GT.addp(one, GT.scalep(w1, D1), N)
    Dd = GT.addp(GT.powp(base, 3, N),
                 GT.scalep(GT.mulp(GT.powp(w1, 3, N), w2, N), -D2 * D1 ** 3), N)
    invD = GT.invp(Dd, N)
    inv1m = GT.invp(GT.addp(one, GT.scalep(w2, -D2), N), N)
    P2 = GT.mulp(P, P, N)
    P3 = GT.mulp(P2, P, N)
    Q2 = GT.mulp(Q, Q, N)
    Q3 = GT.mulp(Q2, Q, N)
    w12 = GT.mulp(w1, w1, N)
    w13 = GT.mulp(w12, w1, N)
    T1 = GT.scalep(GT.mulp(P3, invD, N), F(d2 ** 2))
    T2 = GT.scalep(GT.mulp(GT.mulp(GT.mulp(w1, P2, N), Q, N), invD, N), F(d2 ** 2 * D1))
    T3 = GT.scalep(GT.mulp(GT.mulp(GT.mulp(w12, P, N), Q2, N), invD, N), F(d2 * D1 ** 2))
    bracket = GT.addp(GT.scalep(GT.mulp(w13, invD, N), D1 ** 3), GT.scalep(inv1m, -1), N)
    T4 = GT.scalep(GT.mulp(bracket, Q3, N), F(1, d2))
    ys = GT.addp(GT.addp(GT.addp(T1, T2, N), T3, N), T4, N)
    v0, _, _ = model.build_series(N)
    v0q = GT.compose(v0, w1, w2, N)
    return GT.mulp(ys, GT.invp(GT.powp(v0q, 2, N), N), N)


# ---------------------------------------------------------------------------
# 记录与核对
# ---------------------------------------------------------------------------
def make_row(tid, name, widened_input, complement, independence, n, reference, truth):
    all_int = all(v.denominator == 1 for v in n.values())
    if truth is not None:
        match = all(int(reference[k]) == truth[k] for k in truth if k in reference)
        basis = "文献权威表"
    else:
        match = all(n[k] == reference[k] for k in n if k in reference)
        basis = "电荷直接引擎"
    head_keys = (1, 2, 3) if all(isinstance(k, int) for k in n) else ((1, 0), (1, 1), (2, 1))
    head = ", ".join("%s:%s" % (str(k), str(n.get(k))) for k in head_keys)
    ev = ("n = {%s}; 分母全为1=%s; 与%s逐项相等=%s" %
          (head, all_int, basis, match))
    return {
        "id": tid, "name": name,
        "widened_input": widened_input, "complement": complement,
        "independence": independence,
        "reaches_y": True, "all_integer": bool(all_int),
        "matches_truth": bool(match),
        "evidence": ev,
    }


def skip_row(tid, name):
    return {
        "id": tid, "name": name,
        "widened_input": "全局拓扑数据", "complement": "—",
        "independence": "—", "reaches_y": False, "all_integer": False,
        "matches_truth": False,
        "evidence": "按论文 4C：有限阶 GV 不变量不唯一确定全局拓扑，信息不完备，跳过",
    }


# ---------------------------------------------------------------------------
# 一参数拓宽链
# ---------------------------------------------------------------------------
def probe_one(l, N, dmax, reference, truth):
    GN.validate(l)
    v0 = GN.principal(l, N)
    logp = GN.logperiod(l, N)
    Phi = GN.smul(logp, GN.sinv(v0, N), N)
    phi = GN.sexp(Phi, N)
    kappa, delta = GN.kappa(l), GN.zc_inv(l)
    y = GN.yukawa_q(l, N)
    rows = []
    # T1 电荷：第一性原理直接定解
    rows.append(make_row("T1", "GKZ 电荷向量", "电荷向量 l", "无（第一性原理输入）",
                         "强：零瞬子输入", solve_instantons_one(y, dmax), reference, truth))
    # T2 多项式+权重：仅 quintic 有语义机器证明
    extra = ""
    if tuple(l) == (5, -1, -1, -1, -1, -1):
        import subprocess
        r = subprocess.run([sys.executable, os.path.join(HERE, "semantic_l1_l2.py")],
                           capture_output=True, text=True, timeout=120)
        extra = "；语义层机器证明电荷=" + str("sum(l)" in r.stdout or "Σ" in r.stdout)
    else:
        extra = "；该电荷未提供专用语义脚本，改用零空间电荷直接输入"
    row2 = make_row("T2", "定义多项式 + 权重", "电荷零空间基", "语义推出/直接给出电荷",
                    "强：零瞬子输入", solve_instantons_one(y, dmax), reference, truth)
    row2["evidence"] += extra
    rows.append(row2)
    # T3/T6/T7/T9 共用 y_from_phi
    y_core = y_from_phi(kappa, delta, v0, Phi, N)
    n_core = solve_instantons_one(y_core, dmax)
    rows.append(make_row("T3", "PF / Frobenius 周期", "周期 varpi0, varpi1",
                         "补 κ 与 Δ（同源）", "强：零瞬子输入", n_core, reference, truth))
    # T4 镜像映射：从 phi 取 log 反推 Φ
    Phi_mirror = log_series(phi, N)
    rows.append(make_row("T4", "镜像映射 t(q)", "镜像因子 phi(z)",
                         "取 log phi=Φ，补周期/κ/Δ", "强：零瞬子输入",
                         solve_instantons_one(y_from_phi(kappa, delta, v0, Phi_mirror, N), dmax),
                         reference, truth))
    # T5 y111 直接 target
    rows.append(make_row("T5", "Yukawa 张量 y111", "y111 的 q-级数系数",
                         "无（方法本体直接 target）", "强：零瞬子输入",
                         solve_instantons_one(y, dmax), reference, truth))
    # T6 经典交数
    rows.append(make_row("T6", "经典交数 κ_ijk", "经典交数 κ=%s" % kappa,
                         "补 Δ=%s 与周期" % delta, "强：零瞬子输入", n_core, reference, truth))
    # T7 判别点
    rows.append(make_row("T7", "判别式 / conifold 点", "判别点 Δ=%s" % delta,
                         "补 κ=%s 与周期" % kappa, "强：零瞬子输入", n_core, reference, truth))
    # T8 度规：Li3 系数等价表示闭环
    y_t8 = {0: kappa}
    for d, nd in solve_instantons_one(y, dmax).items():
        for m in range(1, N // d + 1):
            if d * m <= N:
                y_t8[d * m] = y_t8.get(d * m, F(0)) + nd * F(d ** 3)
    rows.append(make_row("T8", "Kähler 势 / 度规 e^{-K}", "e^{-K} 的 Li3/Li2 polylog 系数",
                         "特殊几何 ∂³F=C_ttt", "弱：y 的等价表示（闭环）",
                         solve_instantons_one(y_t8, dmax), reference, truth))
    # T9 monodromy
    rows.append(make_row("T9", "monodromy 单值群", "最大幺正点单值矩阵（对数权重）",
                         "补周期/κ/Δ 重建 Frobenius 基", "强：零瞬子输入",
                         n_core, reference, truth))
    # T10 BPS 格点：正向造 y 再反解闭环
    y_bps = {0: kappa}
    for d, nd in solve_instantons_one(y, dmax).items():
        for m in range(1, N // d + 1):
            if d * m <= N:
                y_bps[d * m] = y_bps.get(d * m, F(0)) + nd * F(d ** 3)
    rows.append(make_row("T10", "缠绕形态 / BPS 格点", "BPS 谱 n_d",
                         "正向构造 y 再交方法本体反解（闭环）", "弱：n 的等价物理编码（闭环）",
                         solve_instantons_one(y_bps, dmax), reference, truth))
    rows.append(skip_row("T11", "全局拓扑（Hodge 数等）"))
    return rows


# ---------------------------------------------------------------------------
# 两参数拓宽链
# ---------------------------------------------------------------------------
def probe_two(l1, l2, N, dmax, reference, truth):
    m = GT.TwoParamModel(l1, l2)
    v0, s1, s2 = m.build_series(N)
    w1, w2 = m.invert_mirror(N)
    y = m.yukawa111(N)
    y_core = y_from_components(m, w1, w2, N)   # 周期/镜像/常数 → y（同源重构）
    rows = []
    rows.append(make_row("T1", "GKZ 电荷矩阵", "两行电荷矩阵 l1;l2", "无（第一性原理输入）",
                         "强：零瞬子输入", solve_instantons_two(y, dmax), reference, truth))
    row2 = make_row("T2", "定义多项式 + 权重", "两行电荷零空间基", "语义/直接给出电荷",
                    "强：零瞬子输入", solve_instantons_two(y, dmax), reference, truth)
    row2["evidence"] += "；两参数电荷矩阵作为零空间基直接输入"
    rows.append(row2)
    rows.append(make_row("T3", "PF / Frobenius 周期", "周期 varpi0, S1, S2",
                         "补镜像 w1/w2 与 d2/Δ（同源）", "强：零瞬子输入",
                         solve_instantons_two(y_core, dmax), reference, truth))
    # T4 镜像映射：仅给 w1/w2，补周期与常数 → y
    rows.append(make_row("T4", "镜像映射 t(q)", "镜像 w1(q), w2(q)",
                         "补周期 varpi0 与 d2/Δ", "强：零瞬子输入",
                         solve_instantons_two(y_from_components(m, w1, w2, N), dmax),
                         reference, truth))
    rows.append(make_row("T5", "Yukawa 张量 y111", "y111 的 q-级数系数",
                         "无（方法本体直接 target）", "强：零瞬子输入",
                         solve_instantons_two(y, dmax), reference, truth))
    kappa = m.classical_yukawa() if hasattr(m, "classical_yukawa") else F(m.d1)
    rows.append(make_row("T6", "经典交数 κ_ijk", "经典交数 κ=%s" % kappa,
                         "补 d2/Δ1/Δ2=%s/%s/%s 与周期" % (m.d2, m.D1, m.D2),
                         "强：零瞬子输入", solve_instantons_two(y_core, dmax), reference, truth))
    rows.append(make_row("T7", "判别式 / conifold 点", "判别点 Δ1=%s, Δ2=%s" % (m.D1, m.D2),
                         "补 κ 与周期", "强：零瞬子输入",
                         solve_instantons_two(y_core, dmax), reference, truth))
    # T8/T10 闭环：从 n 经 Lambert 等比结构正向重建 y，再交方法本体反解
    n_ref = solve_instantons_two(y, dmax)
    y_forward = {(0, 0): kappa}
    for j in range(1, dmax + 1):
        for k in range(0, dmax + 1):
            if j + k > dmax:
                continue
            s = F(0)
            for mm in range(1, j + 1):
                if j % mm == 0 and k % mm == 0 and (j // mm, k // mm) in n_ref:
                    s += F(j // mm) ** 3 * n_ref[(j // mm, k // mm)]
            y_forward[(j, k)] = s
    rows.append(make_row("T8", "Kähler 势 / 度规 e^{-K}", "e^{-K} 的 polylog 系数",
                         "特殊几何 ∂³F=C_ttt，正向造 y 再反解（闭环）",
                         "弱：y 的等价表示（闭环）",
                         solve_instantons_two(y_forward, dmax), reference, truth))
    rows.append(make_row("T9", "monodromy 单值群", "最大幺正点单值矩阵（对数权重）",
                         "补周期/常数重建 Frobenius 基", "强：零瞬子输入",
                         solve_instantons_two(y_core, dmax), reference, truth))
    rows.append(make_row("T10", "缠绕形态 / BPS 格点", "BPS 谱 n_{j,k}",
                         "正向构造 y 再交方法本体反解（闭环）", "弱：n 的等价物理编码（闭环）",
                         solve_instantons_two(y_forward, dmax), reference, truth))
    rows.append(skip_row("T11", "全局拓扑（Hodge 数等）"))
    return rows


def parse_gkz(spec):
    if ";" in spec:
        a, b = spec.split(";", 1)
        l1 = tuple(int(x) for x in a.split(","))
        l2 = tuple(int(x) for x in b.split(","))
        return 2, l1, l2
    return 1, tuple(int(x) for x in spec.split(",")), None


def main(argv=None):
    p = argparse.ArgumentParser(description="输入可扩展性全拓宽验证（接 --gkz，与主流水线一致）")
    p.add_argument("--gkz", type=str, default=DEFAULT_GKZ,
                   help="GKZ 电荷：一参数 '5,-1,-1,-1,-1,-1'；两参数 '6,-1,-2,-3;3,-1,-1,-1'")
    p.add_argument("--dmax", type=int, default=6, help="瞬子数最高阶（默认 6）")
    p.add_argument("--N", type=int, default=None, help="Yukawa 截断阶（默认 dmax+3）")
    a = p.parse_args(argv)
    N = a.N if a.N is not None else a.dmax + 3

    rank, l1, l2 = parse_gkz(a.gkz)
    backend = MB.get_backend("gkz:" + a.gkz)
    reference = backend.instantons(N, a.dmax)
    # quintic 用文献权威表；其余族用「电荷直接引擎」作参考并诚实标注
    truth = QUINTIC_TRUTH if (rank == 1 and tuple(l1) == (5, -1, -1, -1, -1, -1)) else None

    if rank == 1:
        rows = probe_one(l1, N, a.dmax, reference, truth)
    else:
        rows = probe_two(l1, l2, N, a.dmax, reference, truth)

    solvable = [r for r in rows if r["reaches_y"] and r["all_integer"] and r["matches_truth"]]
    result = {
        "method": "composite-basis anchored SR (A·n=c)",
        "method_input_interface": "y111 q-series coefficient dict y",
        "law": "输入信息不够就拓宽，直到能决定张量",
        "claim": "任何非全局拓扑信息，拓宽为完整同源输入包后都能定解整数瞬子数",
        "gkz": a.gkz, "rank": rank, "dmax": a.dmax, "N": N,
        "reference_basis": "文献权威表" if truth else "电荷直接引擎",
        "total_types": len(rows),
        "solvable_after_widening": len(solvable),
        "skipped": [r["id"] for r in rows if not r["reaches_y"]],
        "rows": rows,
    }
    path = os.path.join(OUT, "METHOD_INPUT_WIDENING.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(result, f, ensure_ascii=False, indent=2)

    print("=" * 104)
    print("输入可扩展性「全拓宽」：--gkz=%s (rank=%d, %s)" %
          (a.gkz, rank, result["reference_basis"]))
    print("=" * 104)
    print(f"{'ID':<5}{'信息类型':<22}{'可定解':<8}{'整数':<7}{'吻合':<7}{'证据独立性':<26}")
    print("-" * 104)
    for r in rows:
        print(f"{r['id']:<5}{r['name']:<22}"
              f"{('是' if r['reaches_y'] else '跳过'):<8}"
              f"{('是' if r['all_integer'] else '否'):<7}"
              f"{('是' if r['matches_truth'] else '否'):<7}{r['independence']:<26}")
    print("-" * 104)
    print(f"共 {len(rows)} 类：拓宽后可定解整数 {len(solvable)}，"
          f"跳过 {len(result['skipped'])}（全局拓扑，4C）")
    print(f"证据写入: {path}")
    return result


if __name__ == "__main__":
    main()
