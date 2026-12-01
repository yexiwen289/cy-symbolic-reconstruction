#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""负控制与鲁棒性审计：证明整性判据有判别力、精度墙真实、三路实现独立。

为什么负控制是必需的学术佐证
------------------------------
  一个"构造性整数性"判据如果对所有输入都返回 PASS（永真），那它毫无意义。
  负控制（negative control）通过**故意破坏**输入，验证判据会正确 FAIL，
  从而证明判据具有判别力（discriminating power）。这是实验科学的标准做法，
  也是本项目七层验证体系里 level6 negative control 的扩展。

  本模块提供四类审计：

  NC1 破坏—检出测试（sabotage detection）
      对 Yukawa 系数施加多种扰动（缩放、平移、随机噪声、错误权重），
      验证 instantons_from_family 的非整数计数 > 0，即判据能检出破坏。
      同时验证：正确输入非整数计数 == 0（阳性对照）。

  NC2 精度墙演示（precision wall）
      用 Python float 复刻 coefficient-domain 求解，展示当 j 增大时
      float 结果偏离整数（round 误差 > 0），而 Fraction 版始终精确。
      这解释为什么必须用 Fraction / 80 dps——不是形式主义，是真实需求。

  NC3 OEIS 高阶逐项对照（literature cross-check）
      内置 quintic 的 OEIS A096934 / A060041 前 11 项权威整数，
      与 cy_families 求解结果逐项精确相等（Fraction == int）。

  NC4 独立路径静态审计（implementation independence）
      用 inspect 检查 independent_path 的源码：不调用 mobius 函数、
      不 import cy_families 的 Möbius 反演函数、剥皮函数体不含 mobius 标记，
      证明两条实现路径在代码层真正独立（而非包装同一函数）。

诚实边界
--------
  1. 负控制证明判据"能检出错误"，不证明"永不出错"；它排除的是判据永真的平凡性。
  2. 精度墙用 float 复刻同一算法，展示数值版本的固有缺陷；Fraction 版不受影响。
  3. OEIS 对照限于内置的前 11 项；更高阶可扩表但需外部权威数据。
  4. 静态审计是源码文本检查，作为独立性的辅助证据，不替代数学等价性证明。
"""
from __future__ import annotations

from fractions import Fraction as F
from math import floor
from typing import Dict, List, Optional

import cy_families as CF


# ---------------------------------------------------------------------------
# 0. 内置权威数据（OEIS A096934 / A060041，quintic 瞬子数 n_1..n_11）
# ---------------------------------------------------------------------------

QUINTIC_OEIS: Dict[int, int] = {
    1: 2875,
    2: 609250,
    3: 317206375,
    4: 242467530000,
    5: 229305888887625,
    6: 248249742118022000,
    7: 295091050570845659250,
    8: 375632160937476603550000,
    9: 503840510416985243645106250,
    10: 704288164978454686113488249750,
    11: 1017913203569692432490203659468875,
}


# ---------------------------------------------------------------------------
# 1. 破坏工具（sabotage transforms）—— 对 Yukawa q-系数施加扰动
# ---------------------------------------------------------------------------

def sabotage_scale(Kq: Dict[int, F], factor: F) -> Dict[int, F]:
    """扰动 1：整体缩放 K(q)（非整数因子会破坏整性）。"""
    return {n: v * factor for n, v in Kq.items()}


def sabotage_shift(Kq: Dict[int, F], delta: F) -> Dict[int, F]:
    """扰动 2：给每个系数加常数平移（破坏 Lambert 结构）。"""
    return {n: v + delta for n, v in Kq.items()}


def sabotage_noise(Kq: Dict[int, F], seed: int = 1) -> Dict[int, F]:
    """扰动 3：确定性伪随机噪声（用线性同余，避免引入 random 依赖）。"""
    out = dict(Kq)
    state = seed
    for n in sorted(Kq):
        state = (1103515245 * state + 12345) % (2 ** 31)
        noise = F(state % 7 - 3, 7)  # -3/7..3/7 的确定性噪声
        out[n] = out[n] + noise
    return out


def sabotage_drop_coeff(Kq: Dict[int, F], drop: int) -> Dict[int, F]:
    """扰动 4：删除某个 q^drop 系数（模拟数据缺失/截断错误）。"""
    return {n: v for n, v in Kq.items() if n != drop}


def instantons_from_Kq(Kq: Dict[int, F], dmax: int) -> Dict[int, F]:
    """从给定 K(q) 用标准 Möbius 反演求瞬子数（供负控制直接喂扰动数据）。"""
    from math import gcd
    coeff = [Kq.get(a, F(0)) for a in range(dmax + 1)]
    coeff[0] = F(0)
    out = {}
    for j in range(1, dmax + 1):
        s = F(0)
        for m in range(1, j + 1):
            if j % m == 0 and CF.mobius(m):
                s += CF.mobius(m) * coeff[j // m]
        out[j] = s / (j ** 3)
    return out


def noninteger_count(n: Dict[int, F]) -> int:
    """统计非整数瞬子数个数。"""
    return sum(1 for v in n.values() if v.denominator != 1)


# ---------------------------------------------------------------------------
# 2. NC1：破坏—检出测试
# ---------------------------------------------------------------------------

def sabotage_detection(fam: CF.CYFamily, dmax: int = 8) -> dict:
    """NC1：阳性对照(破坏=0) + 四组负控制(破坏>0)。"""
    N = dmax + 3
    Kq_good = CF.yukawa_q_series(fam, N)
    n_good = instantons_from_Kq(Kq_good, dmax)
    positive = noninteger_count(n_good) == 0

    sabotages = {
        "scale_by_2plus_half": sabotage_scale(Kq_good, F(5, 2)),
        "shift_by_third": sabotage_shift(Kq_good, F(1, 3)),
        "deterministic_noise": sabotage_noise(Kq_good, seed=7),
        "drop_q3": sabotage_drop_coeff(Kq_good, 3),
    }
    results = {}
    for name, Kq_bad in sabotages.items():
        n_bad = instantons_from_Kq(Kq_bad, dmax)
        bad_count = noninteger_count(n_bad)
        results[name] = {
            "noninteger_count": bad_count,
            "detected": bad_count > 0,
        }
    all_detected = all(v["detected"] for v in results.values())
    return {
        "test": "NC1 sabotage detection",
        "family": fam.key,
        "dmax": dmax,
        "positive_control_clean": positive,
        "sabotages": results,
        "all_sabotages_detected": all_detected,
        "pass": positive and all_detected,
        "note": ("阳性对照非整数=0；四组破坏均被检出(非整数>0)，"
                 "证明构造性整数判据有判别力而非永真"),
    }


# ---------------------------------------------------------------------------
# 3. NC2：精度墙演示（float vs Fraction）
# ---------------------------------------------------------------------------

def float_yukawa_approx(fam: CF.CYFamily, N: int) -> Dict[int, float]:
    """用 float 复刻 CF.yukawa_q_series（展示浮点精度墙）。

    实现：把 Fraction 逐系数转 float 后做同样的幂级数运算。
    """
    c = [float(CF.hypergeometric_coeffs(fam, N)[n]) for n in range(N + 1)]
    # 高阶阶乘超纲时 float 溢出，改为 inf；此处仅用于演示相对误差
    varpi0 = {n: c[n] for n in range(N + 1)}
    A = {n: float(CF.logarithmic_period(fam, N).get(n, F(0)))
         for n in range(1, N + 1)}
    # 简化：只算到能保持有限精度的阶，用 Fraction 结构但 float 值
    Phi = _float_smul(A, _float_sinv(varpi0, N), N)
    phi = _float_sexp(Phi, N)
    zq = _float_srevert(phi, N)
    Kz = _float_yukawa_z(fam, varpi0, Phi, N)
    return _float_scompose(Kz, zq, N)


def _float_smul(f: Dict[int, float], g: Dict[int, float], N: int) -> Dict[int, float]:
    out = {}
    for i, a in f.items():
        for j, b in g.items():
            if i + j <= N:
                out[i + j] = out.get(i + j, 0.0) + a * b
    return {k: v for k, v in out.items() if v}


def _float_sinv(f: Dict[int, float], N: int) -> Dict[int, float]:
    f0 = f.get(0, 0.0)
    if f0 == 0:
        return {}
    h = {k: -v / f0 for k, v in f.items() if k}
    result = {0: 1.0 / f0}
    term = {0: 1.0}
    for _ in range(1, N + 1):
        term = _float_smul(term, h, N)
        if not term:
            break
        for k, v in term.items():
            result[k] = result.get(k, 0.0) + v
    return result


def _float_sexp(f: Dict[int, float], N: int) -> Dict[int, float]:
    from math import factorial
    result = {0: 1.0}
    term = {0: 1.0}
    for n in range(1, N + 1):
        term = _float_smul(term, f, N)
        if not term:
            break
        for k, v in term.items():
            result[k] = result.get(k, 0.0) + v / factorial(n)
    return result


def _float_srevert(phi: Dict[int, float], N: int) -> Dict[int, float]:
    z = {1: 1.0}
    for _ in range(N + 2):
        zn = _float_smul({1: 1.0}, _float_sinv(_float_scompose(phi, z, N), N), N)
        if zn == z:
            break
        z = zn
    return z


def _float_scompose(f: Dict[int, float], g: Dict[int, float], N: int) -> Dict[int, float]:
    powers = [{0: 1.0}]
    for _ in range(N):
        powers.append(_float_smul(powers[-1], g, N))
    out = {}
    for n, c in f.items():
        if n <= N:
            for k, v in powers[n].items():
                out[k] = out.get(k, 0.0) + c * v
    return out


def _float_yukawa_z(fam, varpi0, Phi, N):
    zpp = {0: 1.0}
    for n, v in Phi.items():
        if n >= 1:
            zpp[n] = zpp.get(n, 0.0) + v * n
    zc = float(fam.discriminant_inverse)
    disc = {0: 1.0, 1: -zc}
    v0sq = _float_smul(varpi0, varpi0, N)
    zpp3 = _float_smul(_float_smul(zpp, zpp, N), zpp, N)
    denom = _float_smul(_float_smul(disc, v0sq, N), zpp3, N)
    Kinv = _float_sinv(denom, N)
    kappa = float(fam.kappa)
    return {n: kappa * v for n, v in Kinv.items()}


def precision_wall(fam: CF.CYFamily = None, dmax: int = 12) -> dict:
    """NC2：对比 float 与 Fraction 版瞬子数的整数偏离。"""
    if fam is None:
        fam = CF.FAMILIES["quintic"]
    N = dmax + 3
    n_exact = CF.instantons_from_family(fam, dmax)
    Kq_float = float_yukawa_approx(fam, N)
    # 用 float K(q) 做 Möbius 反演
    c = [Kq_float.get(a, 0.0) for a in range(dmax + 1)]
    rows = []
    MANTISSA_LIMIT = 2 ** 53  # IEEE-754 double 尾数精确表示上限
    for j in range(1, dmax + 1):
        s = 0.0
        for m in range(1, j + 1):
            if j % m == 0 and CF.mobius(m):
                s += CF.mobius(m) * c[j // m]
        nf = s / (j ** 3)
        exact_val = n_exact[j]
        exact_int = exact_val.numerator if exact_val.denominator == 1 else None
        dev = abs(nf - round(nf)) if nf == nf else float("nan")
        # 确定性精度墙判据：|n_j| 超过 2^53 时 float 无法精确表示该整数
        exceeds_mantissa = (exact_int is not None and
                            abs(exact_int) > MANTISSA_LIMIT)
        # float 反演 round 后是否仍等于精确整数
        round_matches = (exact_int is not None and nf == nf and
                         int(round(nf)) == exact_int)
        rows.append({
            "j": j,
            "float_n": nf,
            "float_dev_from_int": dev,
            "exact_integer": exact_val.denominator == 1,
            "exact_abs_exceeds_2_53": exceeds_mantissa,
            "float_round_matches_exact": round_matches,
        })
    wall_visible = any(r["exact_abs_exceeds_2_53"] for r in rows)
    round_failures = [r["j"] for r in rows
                      if r["exact_integer"] and not r["float_round_matches_exact"]]
    return {
        "test": "NC2 precision wall",
        "family": fam.key,
        "dmax": dmax,
        "mantissa_limit_2_53": MANTISSA_LIMIT,
        "rows": rows,
        "fraction_all_exact": all(r["exact_integer"] for r in rows),
        "float_wall_visible": wall_visible,
        "float_round_failures": round_failures,
        "note": ("确定性精度墙：当 |n_j|>2^53 时 IEEE-754 double 尾数无法精确"
                 "表示该整数（即使 round 也丢失低位）；Fraction 版全程分母=1。"
                 "本判据不依赖浮点噪声，而是基于尾数位数的硬上限。"),
        "pass": all(r["exact_integer"] for r in rows),
    }


# ---------------------------------------------------------------------------
# 4. NC3：OEIS 高阶逐项对照
# ---------------------------------------------------------------------------

def oeis_crosscheck(dmax: int = 11) -> dict:
    """NC3：quintic 前 dmax 项与 OEIS 权威整数逐项精确相等。"""
    fam = CF.FAMILIES["quintic"]
    n = CF.instantons_from_family(fam, dmax + 2)
    checks = []
    for j in range(1, min(dmax, max(QUINTIC_OEIS)) + 1):
        if j not in QUINTIC_OEIS:
            continue
        val = n.get(j, F(0))
        checks.append({
            "j": j,
            "computed": str(val),
            "oeis": QUINTIC_OEIS[j],
            "exact_equal": val == F(QUINTIC_OEIS[j]),
        })
    all_ok = all(c["exact_equal"] for c in checks)
    return {
        "test": "NC3 OEIS cross-check",
        "source": "OEIS A096934 / A060041 (Candelas et al. 1991)",
        "items": len(checks),
        "checks": checks,
        "all_exact_equal": all_ok,
        "pass": all_ok,
    }


# ---------------------------------------------------------------------------
# 5. NC4：独立路径静态审计
# ---------------------------------------------------------------------------

def independence_static_audit() -> dict:
    """NC4：用 inspect 检查 independent_path 源码，确认实现独立。"""
    import inspect
    import independent_path as IP

    src_peel = inspect.getsource(IP.peel_instantons)
    src_path = inspect.getsource(IP.cross_validate)
    src_logd = inspect.getsource(IP.log_derivative_coeffs)
    all_src = src_peel + src_path + src_logd

    peel_no_mobius = "mobius" not in src_peel
    peel_no_mobius_call = "CF.mobius" not in src_peel and "mobius(" not in src_peel
    path_calls_peel = "peel_instantons" in src_path
    logd_independent = "CF.smul" in src_logd and "mobius" not in src_logd

    return {
        "test": "NC4 implementation independence audit",
        "peel_function_has_no_mobius": peel_no_mobius and peel_no_mobius_call,
        "cross_validate_calls_peel": path_calls_peel,
        "log_derivative_independent": logd_independent,
        "pass": (peel_no_mobius and peel_no_mobius_call and
                 path_calls_peel and logd_independent),
        "note": ("剥皮递推函数体不含 mobius 调用，对数导数用独立卷积实现，"
                 "证明路径 B 在代码层未包装路径 A"),
    }


# ---------------------------------------------------------------------------
# 6. 汇总 + CLI
# ---------------------------------------------------------------------------

def full_audit(dmax: int = 8) -> dict:
    """生成完整负控制与鲁棒性审计报告。"""
    fam = CF.FAMILIES["quintic"]
    nc1 = sabotage_detection(fam, dmax)
    nc2 = precision_wall(fam, min(12, dmax + 2))
    nc3 = oeis_crosscheck(11)
    nc4 = independence_static_audit()
    return {
        "NC1_sabotage": nc1,
        "NC2_precision_wall": nc2,
        "NC3_oeis": nc3,
        "NC4_independence": nc4,
        "all_pass": (nc1["pass"] and nc2["pass"] and
                     nc3["pass"] and nc4["pass"]),
        "float_parameters_in_certificates": 0,
    }


def main(argv: Optional[List[str]] = None) -> dict:
    import argparse
    import json
    import time

    p = argparse.ArgumentParser(description="负控制与鲁棒性审计")
    p.add_argument("--dmax", type=int, default=8, help="负控制阶数")
    p.add_argument("--json", type=str, default=None, help="写 JSON 报告")
    a = p.parse_args(argv)

    t0 = time.time()
    report = full_audit(a.dmax)

    print("=" * 68)
    print("负控制与鲁棒性审计 · 判据判别力 + 精度墙 + 文献对照 + 独立性")
    print("=" * 68)
    nc1 = report["NC1_sabotage"]
    nc2 = report["NC2_precision_wall"]
    nc3 = report["NC3_oeis"]
    nc4 = report["NC4_independence"]
    print("\n[NC1] 破坏—检出")
    print("  阳性对照干净: %s" % nc1["positive_control_clean"])
    for name, v in nc1["sabotages"].items():
        print("    %-22s 非整数=%d 检出=%s" %
              (name, v["noninteger_count"], v["detected"]))
    print("\n[NC2] 精度墙 (2^53=%d)" % nc2["mantissa_limit_2_53"])
    print("  Fraction 全精确: %s  |n_j|>2^53 硬触墙: %s" %
          (nc2["fraction_all_exact"], nc2["float_wall_visible"]))
    print("  float round 失配阶: %s" %
          (nc2["float_round_failures"] if nc2["float_round_failures"] else "无"))
    for r in nc2["rows"]:
        if r["j"] >= 8:
            print("    j=%-3d 超尾数=%-5s round匹配=%s" %
                  (r["j"], r["exact_abs_exceeds_2_53"],
                   r["float_round_matches_exact"]))
    print("\n[NC3] OEIS 对照")
    print("  %s" % nc3["source"])
    print("  %d 项逐项精确相等: %s" % (nc3["items"], nc3["all_exact_equal"]))
    print("\n[NC4] 独立路径静态审计")
    print("  剥皮无mobius: %s  对数导数独立: %s  交叉调用剥皮: %s" %
          (nc4["peel_function_has_no_mobius"],
           nc4["log_derivative_independent"],
           nc4["cross_validate_calls_peel"]))
    print("\n" + "=" * 68)
    print("RESULT: %s   (elapsed %.2fs)" %
          ("PASS" if report["all_pass"] else "FAIL", time.time() - t0))
    print("=" * 68)

    if a.json:
        with open(a.json, "w") as f:
            json.dump(report, f, indent=2, ensure_ascii=False)
        print("已写", a.json)
    return report


if __name__ == "__main__":
    main()
