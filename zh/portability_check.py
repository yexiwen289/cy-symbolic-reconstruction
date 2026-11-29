"""
portability_check.py — 形式幂级数流水线的结构可移植性验证
=====================================================================
不声称“任意 GKZ 系统无条件可移植”。本脚本证明/验证一个条件性泛化定理：

若一个模型满足以下结构条件：
  A1. 基础周期可写成 w 变量的形式幂级数，常数项非零；
  A2. 镜像映射为 q_i = w_i * U_i(w)，U_i(0)=1，U_i 为 Q[[w]] 中可逆元；
  A3. Yukawa 可由 w 的有理代数式经链式法则得到，且分母在原点非零；
  A4. 最终 Yukawa 展开为 Lambert 块 q^a q^b/(1-q^a q^b) 的整数线性组合；
则整条 GKZ→周期→镜像映射→Yukawa→Möbius 链路在 Q[[q]] 中封闭，
无需逐模型重调收敛半径或复分支。

脚本做三件事：
  1. 用 Fraction 验证通用反演引理：q=w*U(w), U(0)=1 => w=q*U(w)^{-1} 精确固定点；
  2. 在 Quintic、X8、X18 三个典型模型上验证 A2–A4 的代数链；
  3. 输出 results2/PORTABILITY_CHECK.json 与 .md。
"""
from __future__ import annotations

import json
import math
import os
from fractions import Fraction as F

import mpmath as mp

import cy_periods as Q
import cy_periods2 as X8
import x18_exact as X18E
import x18_formal as X18F

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results2")
N = 8


def mobius(n: int) -> int:
    if n <= 0:
        return 0
    cnt = 0
    m = n
    p = 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            cnt += 1
            if m % p == 0:
                return 0
            while m % p == 0:
                m //= p
        p += 1
    if m > 1:
        cnt += 1
    return (-1) ** cnt


def check_inverse_lemma():
    """验证 q_i=w_i*U_i(w)，U_i(0)=1 的通用形式反演。"""
    q1 = {(1, 0): F(1)}
    q2 = {(0, 1): F(1)}
    U1 = {(0, 0): F(1), (1, 0): F(2, 3), (0, 1): F(-1, 5),
          (2, 0): F(1, 7), (1, 1): F(-1, 11)}
    U2 = {(0, 0): F(1), (1, 0): F(-1, 7), (0, 1): F(3, 4),
          (0, 2): F(1, 13), (1, 1): F(1, 17)}
    w1, w2 = dict(q1), dict(q2)
    stable_iters = None
    for it in range(30):
        nw1 = X18E.mulp(q1, X18E.invp(X18E.compose(U1, w1, w2, N), N), N)
        nw2 = X18E.mulp(q2, X18E.invp(X18E.compose(U2, w1, w2, N), N), N)
        if nw1 == w1 and nw2 == w2:
            stable_iters = it
            break
        w1, w2 = nw1, nw2
    res1 = X18E.mulp(w1, X18E.compose(U1, w1, w2, N), N) == q1
    res2 = X18E.mulp(w2, X18E.compose(U2, w1, w2, N), N) == q2
    return dict(stable_iterations=stable_iters, q1_residual_zero=res1,
                q2_residual_zero=res2, exact_fraction=True,
                passed=stable_iters is not None and res1 and res2)


def check_x18_lambert():
    """X18: 精确 y111 系数必须等于 Lambert 块展开，Möbius 反演回原整数。"""
    y = X18E.yukawa111(14)
    n = X18E.instantons_from_y111(y, 11)
    dmax = 11
    recon = {}
    for (a, b), value in y.items():
        if (a, b) == (0, 0) or a + b > dmax:
            continue
        s = F(0)
        for m in range(1, a + 1):
            if a % m == 0 and b % m == 0:
                j, k = a // m, b // m
                if (j, k) in n:
                    s += (j ** 3) * n[(j, k)]
        recon[(a, b)] = s
    lambert_ok = all(recon[k] == v for k, v in y.items()
                     if k != (0, 0) and k[0] + k[1] <= dmax)
    integer_ok = all(v.denominator == 1 for v in n.values())
    return dict(checked_yukawa_terms=len(recon), exact_entries=len(n),
                lambert_identity_exact=lambert_ok, all_denominators_one=integer_ok,
                passed=lambert_ok and integer_ok)


def check_x8_chain():
    """X8: PF 数据、Lambert 展开与二维 Möbius 反演链。"""
    n = X8.prepare_instantons()
    y = X8.yukawa_lambert(0.001, 0.0013, n, dmax=4)
    y_direct = [float(v) for v in X8.YUKAWA_CLASSICAL]
    for (d1, d2), nv in n.items():
        Qv = (0.001 ** d1) * (0.0013 ** d2)
        lam = Qv / (1 - Qv)
        y_direct[0] += d1 ** 3 * nv * lam
        y_direct[1] += d1 ** 2 * d2 * nv * lam
        y_direct[2] += d1 * d2 ** 2 * nv * lam
        y_direct[3] += d2 ** 3 * nv * lam
    lambert_ok = max(abs(float(a) - b) for a, b in zip(y, y_direct)) < 1e-12
    coeffs = {}
    dmax = 4
    for a in range(1, dmax + 1):
        for b in range(0, dmax + 1):
            if a == 0 and b == 0:
                continue
            s = 0
            for m in range(1, a + 1):
                if a % m == 0 and b % m == 0:
                    j, k = a // m, b // m
                    if (j, k) in n:
                        s += j ** 3 * n[(j, k)]
            coeffs[(a, b)] = mp.mpf(s)
    inv = {}
    for j in range(1, 4):
        for k in range(0, 4):
            if j + k > 3:
                continue
            s = mp.mpf(0)
            # Lambert block uses common divisor m of (j,k):
            # c_{a,b}=sum_{m|gcd(a,b)} (a/m)^3 n_{a/m,b/m}.
            for m in range(1, j + 1):
                if j % m == 0 and k % m == 0:
                    s += mobius(m) * coeffs[(j // m, k // m)]
            inv[(j, k)] = s / (j ** 3)
    keys = [(1, 0), (1, 1), (2, 0), (2, 1), (3, 0)]
    mobius_ok = all(abs(inv[k] - n[k]) < 1e-8 * max(1, abs(n[k])) for k in keys)
    return dict(instantons_checked=len(n), lambert_identity_max_err=max(
        abs(float(a) - b) for a, b in zip(y, y_direct)),
        mobius_recovered={str(k): int(round(float(inv[k]))) for k in keys},
        expected={str(k): int(n[k]) for k in keys},
        passed=lambert_ok and mobius_ok)


def check_quintic_chain():
    """Quintic: 单参数 PF→Yukawa→Möbius 链的低阶瞬子数。"""
    nd, ck = Q.instanton_numbers(K=6, dps=300)
    got = [int(mp.nint(mp.re(v))) for v in nd]
    expected = [2875, 609250, 317206375, 242467530000]
    ok = all(abs(float(mp.re(a)) - b) < 1e-3 * b for a, b in zip(nd[:4], expected))
    # c_k = sum_{d|k} n_d d^3 的定义恒等式
    c_ok = True
    for k in range(1, 5):
        c_expected = sum((d ** 3) * expected[d - 1] for d in range(1, k + 1) if k % d == 0)
        c_ok = c_ok and abs(float(mp.re(ck[k - 1])) - c_expected) < 1e-3 * max(1, abs(c_expected))
    return dict(instantons=got, expected=expected,
                yukawa_coeff_identity=c_ok, passed=ok and c_ok)


def main():
    os.makedirs(OUT, exist_ok=True)
    checks = {
        "generic_formal_inverse": check_inverse_lemma(),
        "quintic": check_quintic_chain(),
        "x8": check_x8_chain(),
        "x18": check_x18_lambert(),
    }
    all_pass = all(v["passed"] for v in checks.values())
    theorem = {
        "name": "conditional portability theorem for formal power-series mirror pipelines",
        "conditions": [
            "A1 base period admits a Q[[w]] representation with nonzero constant term",
            "A2 mirror map has the form q_i = w_i U_i(w), U_i(0)=1",
            "A3 Yukawa is obtained from algebraic w-expressions with denominators nonzero at the origin",
            "A4 Yukawa has a Lambert-block integer expansion",
        ],
        "conclusion": "If A1-A4 hold, the full chain is closed in Q[[q]] and needs no radius/branch tuning; Möbius inversion recovers the integer instantons.",
        "scope": "Conditional structural theorem; not a proof that every GKZ system satisfies A1-A4.",
    }
    result = dict(overall="PASS" if all_pass else "FAIL", theorem=theorem, checks=checks)
    with open(os.path.join(OUT, "PORTABILITY_CHECK.json"), "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2, ensure_ascii=False)

    md = [
        "# 形式幂级数流水线的条件性可移植性验证", "",
        f"总判定：**{result['overall']}**", "",
        "## 条件性泛化定理", "",
        "满足 A1–A4 的 GKZ 系统可移植；这不是“任意 GKZ 系统无条件可移植”的证明。", "",
        "1. A1：基础周期在 `Q[[w]]` 中，常数项非零。",
        "2. A2：镜像映射为 `q_i = w_i U_i(w), U_i(0)=1`。",
        "3. A3：Yukawa 由原点非零分母的代数式给出。",
        "4. A4：Yukawa 展开为 Lambert 块的整数线性组合。", "",
        "由 A2，`w_i=q_i U_i(w)^{-1}` 在 `Q[[q]]` 中有唯一固定点解；由 A1/A3，所有代入、求逆、链式法则封闭；由 A4，Möbius 反演恢复整数瞬子数。", "",
        "## 检查项", "",
        "| 检查 | 结果 |", "|---|---|",
    ]
    for k, v in checks.items():
        md.append(f"| {k} | {'PASS' if v['passed'] else 'FAIL'} |")
    md += ["", "详细证据见 `PORTABILITY_CHECK.json`。", ""]
    with open(os.path.join(OUT, "PORTABILITY_CHECK.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(md))
    print("OVERALL:", result["overall"])
    for k, v in checks.items():
        print(k, "PASS" if v["passed"] else "FAIL")
    print("saved", os.path.join(OUT, "PORTABILITY_CHECK.json"))


if __name__ == "__main__":
    main()
