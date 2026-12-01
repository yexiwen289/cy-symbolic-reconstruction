#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""新路线（系数域锚定求解）的形式化验证套件 —— 机器可检验的证明。

对齐旧路线 x18_symbolic_proof.py 的学术佐证规格，针对系数域求解给出七层验证：

  L1  sympy 符号证明：锚定矩阵 A 的逆 = Möbius 反演矩阵 M（A·M = M·A = I）。
      这是"解锚定线性系统 ≡ Möbius 反演"的严格代数证明，非数值巧合。
  L2  sympy 符号证明：Lambert 等比结构恒等式
      y-9 = Σ_{a,b} a³ n_{a,b} Σ_{m>=1}(q1^a q2^b)^m
      提取 [q1^j q2^k] 系数恰为 Σ_{d|gcd(j,k)} (j/d)³ n_{j/d,k/d}（= A 的行）。
  L3  锚定矩阵可逆性：下三角、对角元 j³ ≠ 0（Fraction 精确判定）。
  L4  构造性整数证明：Fraction 求解 120 个未知量，分母全为 1（零浮点）。
  L5  三路交叉精确相等：Fraction 线性解 = x18_exact Möbius 反演 = 权威 92 数表。
  L6  有限域 CRT 核验：7 个素数下独立解 A n ≡ c (mod p)，与精确 n mod p 逐项一致。
  L7  target 独立性审计：运行时 monkeypatch 证明 y111 生成链不调用瞬子数反演函数，
      且源码不含 instanton/mobius 依赖 —— target 确为纯 GKZ 数据。

诚实边界：
  - L1/L2 是符号恒等式证明（sympy Rational 精确）；L4/L5 是 Fraction 构造性证明；
    L6 是有限域一致性核验；L7 是源码/运行时依赖审计。均非"发现新物理"的证据。
  - CRT 核验与 Möbius 等价性证明只说明求解机制正确，不说明 GKZ 转写无误。
"""
import json
import os
import sys
import time
import inspect
from fractions import Fraction as F

import sympy as sp

import x18_exact as E
import sr_exact_solver as S

HERE = os.path.dirname(os.path.abspath(__file__))
# 7 个互异真素数（必须确认为素数，否则费马小定理逆元 pow(a,p-2,p) 失效）。
PRIMES = list(sp.primerange(1000003, 1000200))[:7]
assert len(PRIMES) == 7 and all(sp.isprime(p) for p in PRIMES)


def check(name, fn):
    """运行一项验证，捕获异常，返回 (name, passed, detail)。"""
    try:
        passed, detail = fn()
        return name, bool(passed), detail
    except Exception as exc:  # noqa: BLE001
        return name, False, "%s: %s" % (type(exc).__name__, exc)


def L1_symbolic_inverse():
    """锚定矩阵 A 的逆 = Möbius 反演矩阵 M。"""
    dmax = 6
    keys = S.keys_for(dmax)
    idx = {k: i for i, k in enumerate(keys)}
    m = len(keys)
    A = sp.zeros(m, m)
    M = sp.zeros(m, m)
    for j, k in keys:
        for d in range(1, j + 1):
            if j % d == 0 and k % d == 0:
                sub = (j // d, k // d)
                if sub in idx:
                    A[idx[(j, k)], idx[sub]] += sp.Integer((j // d) ** 3)
                    M[idx[(j, k)], idx[sub]] += sp.Rational(E.mobius(d), j ** 3)
    AM = A * M
    MA = M * A
    I = sp.eye(m)
    ok = (AM == I) and (MA == I)
    return ok, "dmax=%d, %dx%d, A·M=I: %s, M·A=I: %s" % (
        dmax, m, m, AM == I, MA == I)


def L2_lambert_identity():
    """Lambert 等比结构：提取 q1^j q2^k 系数 = A 的行。"""
    dmax = 6
    symbols = {(j, k): sp.Symbol("n_%d_%d" % (j, k))
               for j in range(1, dmax + 1)
               for k in range(0, dmax + 1) if j + k <= dmax}
    # 构造 y-9 的符号截断级数：Σ_{a,b} a³ n_{a,b} Σ_{m>=1} (q1^a q2^b)^m
    y = {}
    for (a, b), sym in symbols.items():
        mm = 1
        while a * mm + b * mm <= dmax:
            key = (a * mm, b * mm)
            y[key] = y.get(key, 0) + a ** 3 * sym
            mm += 1
    # 对每行 (j,k)：符号提取的系数应等于 Σ_{d|gcd(j,k)} (j/d)³ n_{j/d,k/d}
    bad = []
    for (j, k), sym in symbols.items():
        lhs = sp.expand(y.get((j, k), 0))
        rhs = 0
        for d in range(1, j + 1):
            if j % d == 0 and k % d == 0:
                sub = (j // d, k // d)
                if sub in symbols:
                    rhs += (j // d) ** 3 * symbols[sub]
        if sp.simplify(lhs - rhs) != 0:
            bad.append((j, k))
    return len(bad) == 0, "符号恒等式检验 %d 行, 失配 %d: %s" % (len(symbols), len(bad), bad[:5])


def L3_invertibility():
    """锚定矩阵下三角、对角元 j³、无奇异。"""
    dmax = 15
    y = E.yukawa111(dmax + 3)
    keys, A, c = S.build_exact_system(y, dmax)
    idx = {k: i for i, k in enumerate(keys)}
    diag_ok = all(A[idx[(j, k)]][idx[(j, k)]] == F(j ** 3) for j, k in keys)
    lower_ok = all(A[idx[(j, k)]][idx[(p, q)]] == 0
                   for a, (j, k) in enumerate(keys)
                   for (p, q) in keys if (p, q) != (j, k) and p > j)
    nvec = S.solve_exact(A, c)  # 无异常即为非奇异
    return diag_ok and lower_ok and len(nvec) == len(keys), (
        "下三角=%s, 对角元 j³=%s, 未知量=%d, 非奇异=True" % (lower_ok, diag_ok, len(keys)))


def L4_constructive_integrality():
    """构造性整数：Fraction 求解分母全为 1。"""
    n, rep = S.solve_and_certify(N=18, dmax=15)
    ok = (rep["constructive_integrality"] and rep["y111_noninteger_coeffs"] == 0
          and rep["float_parameters"] == 0)
    return ok, ("y111 非整数系数=%d, n 非整数=%d/%d, 零浮点=%s" % (
        rep["y111_noninteger_coeffs"], rep["n_noninteger"],
        rep["num_unknowns"], rep["float_parameters"] == 0))


def L5_three_way_equality():
    """三路交叉：Fraction 线性解 = Möbius = 权威表。"""
    n, _ = S.solve_and_certify(N=18, dmax=15)
    ok_mob, bad = S.mobius_matches(n, 15)
    truth_path = os.path.join(HERE, "..", "en", "results2", x18_new_instantons())
    if not os.path.exists(truth_path):
        truth_path = os.path.join(HERE, "results2", "x18_new_instantons.json")
    truth = json.load(open(truth_path))["new_instantons"]
    hits = sum(1 for key, v in n.items()
               if "%d,%d" % key in truth and v == F(truth["%d,%d" % key]))
    ok = ok_mob and hits == len(truth)
    return ok, ("线性解=Möbius: %s (失配 %d), 线性解=权威表: %d/%d Fraction 精确相等" % (
        ok_mob, len(bad), hits, len(truth)))


def x18_new_instantons():
    return "x18_new_instantons.json"


def L6_finite_field_crt():
    """有限域 CRT：7 素数下独立解 A n ≡ c (mod p) = 精确 n mod p。"""
    dmax = 6
    y = E.yukawa111(dmax + 3)
    keys, A, c = S.build_exact_system(y, dmax)
    n_exact = {k: v for k, v in zip(keys, S.solve_exact(A, c))}
    m = len(keys)
    mismatches = 0
    checked = 0
    for p in PRIMES:
        # 有限域高斯消元（模 p）
        aug = [[int(A[i][j]) % p for j in range(m)] + [int(c[i]) % p] for i in range(m)]
        col = 0
        for row in range(m):
            piv = next((r for r in range(row, m) if aug[r][col] % p), None)
            if piv is None:
                return False, "mod p=%d 矩阵奇异" % p
            aug[row], aug[piv] = aug[piv], aug[row]
            inv = pow(aug[row][col], p - 2, p)
            aug[row] = [(v * inv) % p for v in aug[row]]
            for r in range(m):
                if r != row and aug[r][col]:
                    f = aug[r][col]
                    aug[r] = [(aug[r][t] - f * aug[row][t]) % p for t in range(m + 1)]
            col += 1
        n_mod = {keys[i]: aug[i][m] for i in range(m)}
        for key in keys:
            checked += 1
            if n_mod[key] != int(n_exact[key]) % p:
                mismatches += 1
    return mismatches == 0, ("素数 %d 个, mod-p 独立求解逐项比对 %d 次, 失配 %d" % (
        len(PRIMES), checked, mismatches))


def L7_target_independence():
    """target 独立性：y111 生成链不调用瞬子数反演。"""
    src = inspect.getsource(E.yukawa111)
    forbidden = ["instantons_from_y111", "mobius("]
    static_clean = all(tok not in src for tok in forbidden)

    # 运行时证明：把反演函数换成炸弹，y111 仍应正常生成
    original = E.instantons_from_y111
    def bomb(*args, **kwargs):
        raise RuntimeError("instanton inversion was called during y111 generation")
    E.instantons_from_y111 = bomb
    try:
        y = E.yukawa111(9)
        runtime_clean = y.get((1, 0)) == F(540) and y.get((1, 1)) == F(-1080)
    finally:
        E.instantons_from_y111 = original
    return static_clean and runtime_clean, (
        "源码无 instanton/mobius 依赖=%s, 运行时 monkeypatch 后 y111 仍正确=%s" % (
            static_clean, runtime_clean))


def main():
    t0 = time.time()
    results = [
        check("L1 sympy: A inverse = Mobius matrix", L1_symbolic_inverse),
        check("L2 sympy: Lambert geometric identity", L2_lambert_identity),
        check("L3 exact: anchored matrix invertible", L3_invertibility),
        check("L4 exact: constructive integrality", L4_constructive_integrality),
        check("L5 exact: three-way equality", L5_three_way_equality),
        check("L6 finite-field CRT consistency", L6_finite_field_crt),
        check("L7 target independence audit", L7_target_independence),
    ]
    all_ok = all(passed for _, passed, _ in results)
    report = {
        "title": "系数域锚定求解 · 形式化验证套件",
        "method": "symbolic (sympy Rational) + exact (Fraction) + finite-field (CRT) + dependency audit",
        "levels": [{"name": n, "pass": p, "detail": d} for n, p, d in results],
        "all_pass": all_ok,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    print("=" * 72)
    print("系数域锚定求解 · 形式化验证套件")
    print("=" * 72)
    for name, passed, detail in results:
        print("  [%s] %-42s %s" % ("PASS" if passed else "FAIL", name, detail))
    print("=" * 72)
    print("  ALL LEVELS:", "PASS" if all_ok else "FAIL", "  (%.1fs)" % report["elapsed_sec"])
    print("=" * 72)

    os.makedirs(os.path.join(HERE, "results2"), exist_ok=True)
    with open(os.path.join(HERE, "results2", "SR_FORMAL_VERIFICATION.json"), "w") as f:
        json.dump(report, f, indent=2, ensure_ascii=False)
    return all_ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
