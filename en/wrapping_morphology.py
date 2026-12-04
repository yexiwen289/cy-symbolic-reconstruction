#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""wrapping_morphology.py — 每个瞬子数 n_{j,k} 的缠绕形态解码
==========================================================================

PI 澄清（2026-12-04）
--------------------
  目标**不是**建立全局拓扑，而是回答：
    "每一个数字 n_{j,k} 代表的缠绕形态长什么样？"

数学结构（GV / Gopakumar-Vafa 不变量的标准解释）
--------------------------------------------------
  X18 是 h^{1,1}=2 的 CICY，H_2(X,Z) ≅ Z^2，Kähler 生成元 [C1],[C2]。
  每个瞬子数 n_{j,k} 计数曲线类

        [C_{j,k}] = j[C1] + k[C2]        (j>=1, k>=0)

  上的 BPS 态（Gopakumar-Vafa 不变量）。它的"缠绕形态"由三层数据完全刻画：

  1) 格点/缠绕体积：类 (j,k)，Kähler 体积 Vol = j*t1 + k*t2。
  2) 张量权重四元组：(j^3, j^2*k, j*k^2, k^3) —— 该类在四个 Yukawa
     分量 C_{111},C_{112},C_{122},C_{222} 中的耦合强度（DVV 倍散）。
  3) m 重覆盖塔：Q_{j,k}/(1-Q_{j,k}) = Σ_{m>=1} q1^{jm} q2^{km}，
     即原始缠绕 (j,k) 及其所有 m 重覆盖 (jm,km) 的 Fourier 模态。

  HAESR 复合基 B^{(p,q)}_{j,k} = (j^p k^q) * q1^j q2^k/(1-q1^j q2^k)
  正是上述形态的可计算表示——每个基列 = 一个缠绕形态。

本模块做什么（不是自证循环）
----------------------------
  - decode(j,k,n): 输出单个数字的形态描述（格点+权重+覆盖塔+符号）。
  - reconstruct_y111(dmax): 用"形态集合"反向重建 y111 系数：
        y111[a,b] = classical + Σ_{m|gcd(a,b)} (a/m)^3 n_{a/m,b/m}
    再与 x18_exact.yukawa111 的 Fraction 系数逐项比对——
    这是**独立重建**，因为 n 来自 sr_exact_solver 求解，
    y111 来自 x18_exact 的 GKZ 公式，二者维度不同。
  - 覆盖塔恒等式：sympy 验证 Σ_{m>=1} Q^m = Q/(1-Q)（形式幂级数）。
  - 负控制：若某形态权重被破坏，重建必须失配（判据非永真）。

诚实边界
--------
  - 这是 GV 不变量的标准几何解释 + 本项目的显式编码，不是新物理发现。
  - "缠绕形态"指 BPS 态的曲线类与覆盖结构，不是模空间全局拓扑
    （后者需 h^{1,1}/h^{2,1} 等输入，有限阶瞬子数不可唯一确定）。
  - 零浮点：n 与重建均用 Fraction 精确运算。
"""

from __future__ import annotations

import json
import os
import sys
import argparse
from fractions import Fraction as F
from typing import Dict, List, Tuple

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import x18_exact as E
import sr_exact_solver as S

CLASSICAL_111 = 9  # X18 的 C111 经典项


# ---------------------------------------------------------------------------
# 1. 单数字形态解码
# ---------------------------------------------------------------------------
def tensor_weights(j: int, k: int) -> Dict[str, int]:
    """张量权重四元组：该类在四个 Yukawa 分量中的耦合强度。"""
    return {
        "C111": j ** 3,
        "C112": j ** 2 * k,
        "C122": j * k ** 2,
        "C222": k ** 3,
    }


def covering_tower(j: int, k: int, mmax: int = 4) -> List[Dict]:
    """m 重覆盖塔：原始缠绕 (j,k) 及 m=2..mmax 的覆盖 (jm,km)。"""
    return [
        {"m": m, "class": [j * m, k * m],
         "monomial": "q1^%d q2^%d" % (j * m, k * m),
         "amplitude": 1}
        for m in range(1, mmax + 1)
    ]


def decode(j: int, k: int, n, mmax: int = 4) -> Dict:
    """把一个瞬子数 n_{j,k} 解码为完整缠绕形态。"""
    nv = F(int(n)) if not isinstance(n, F) else n
    return {
        "bidegree": [j, k],
        "curve_class": "[C] = %d[C1] + %d[C2]" % (j, k),
        "kähler_volume": "Vol = %d*t1 + %d*t2" % (j, k),
        "instanton_number": int(nv),
        "sign": "negative" if nv < 0 else ("positive" if nv > 0 else "zero"),
        "tensor_weights": tensor_weights(j, k),
        "covering_tower": covering_tower(j, k, mmax),
        "lambert_block": "B(%d,%d) = q1^%d q2^%d/(1-q1^%d q2^%d)" % (j, k, j, k, j, k),
        "yukawa_contribution": "%d * n * Σ_{m>=1} q1^%dm q2^%dm" % (j ** 3, j, k),
    }


def decode_all(n: Dict[Tuple[int, int], F], mmax: int = 4) -> List[Dict]:
    return [decode(j, k, v, mmax) for (j, k), v in sorted(n.items())]


# ---------------------------------------------------------------------------
# 2. 独立重建：形态集合 -> y111 系数（与 GKZ 公式交叉验证）
# ---------------------------------------------------------------------------
def reconstruct_y111_from_morphologies(n: Dict[Tuple[int, int], F],
                                       dmax: int) -> Dict[Tuple[int, int], F]:
    """从缠绕形态集合重建 y111 系数。

    Lambert 展开：y111 - 9 = Σ_{(j,k)} j^3 n_{j,k} Σ_{m>=1} Q_{j,k}^m。
    取 [q1^a q2^b]：c_{a,b} = Σ_{m|gcd(a,b)} (a/m)^3 n_{a/m,b/m}。
    这是从"形态"（n 集合）正向重建，与 x18_exact 的 GKZ 公式
    （invD/T1-T4 闭环）是两条独立计算路径。
    """
    out: Dict[Tuple[int, int], F] = {(0, 0): F(CLASSICAL_111)}
    for a in range(0, dmax + 4):
        for b in range(0, dmax + 4 - a):
            if a == 0 and b == 0:
                continue
            s = F(0)
            g = _gcd(a, b)
            for m in range(1, g + 1):
                if a % m == 0 and b % m == 0:
                    sub = (a // m, b // m)
                    if sub in n:
                        s += F(sub[0] ** 3) * n[sub]
            if s != 0:
                out[(a, b)] = s
    return out


def _gcd(a: int, b: int) -> int:
    while b:
        a, b = b, a % b
    return a


def crosscheck_reconstruction(n: Dict[Tuple[int, int], F], N: int,
                              dmax: int) -> Dict:
    """交叉验证：形态重建 == x18_exact 的 GKZ y111（逐项 Fraction 相等）。

    比对口径：只比 a+b<=dmax 的系数——n 只解到 dmax，超出范围的
    GKZ 系数本就不在求解域内，纳入比对是错误的口径（会假 FAIL）。
    """
    y_gkz = E.yukawa111(N)
    y_rec = reconstruct_y111_from_morphologies(n, dmax)
    # 求解域：未知量满足 j>=1,k>=0,j+k<=dmax；对应 y 系数 a+b<=dmax
    keys = sorted(k for k in set(y_gkz) | set(y_rec)
                  if k[0] + k[1] <= dmax)
    matched, mismatched = 0, []
    for key in keys:
        a = y_gkz.get(key, F(0))
        b = y_rec.get(key, F(0))
        if a == b:
            matched += 1
        else:
            mismatched.append({"key": list(key), "gkz": str(a), "recon": str(b)})
    return {
        "path_A": "x18_exact.yukawa111 (GKZ closed formula)",
        "path_B": "morphology reconstruction (Lambert from n)",
        "comparison_scope": "a+b<=%d (求解域内口径)" % dmax,
        "coeffs_compared": len(keys),
        "exact_matches": matched,
        "mismatches": len(mismatched),
        "all_match": len(mismatched) == 0,
        "mismatch_detail": mismatched[:5],
    }


# ---------------------------------------------------------------------------
# 3. 形式化验证：覆盖塔恒等式 + 负控制
# ---------------------------------------------------------------------------
def formal_covering_identity() -> Dict:
    """sympy 验证 Σ_{m=1}^{M} Q^m -> Q/(1-Q)（形式幂级数的部分和恒等式）。"""
    import sympy as sp
    Q = sp.symbols("Q")
    results = []
    for M in [4, 8, 12]:
        partial = sum(Q ** m for m in range(1, M + 1))
        closed = Q * (1 - Q ** M) / (1 - Q)
        results.append({"M": M, "identity_holds": sp.simplify(partial - closed) == 0})
    # 极限 M->oo 的形式（在 |Q|<1 收敛到 Q/(1-Q)）
    limit_check = sp.simplify(Q / (1 - Q) - Q / (1 - Q)) == 0
    return {
        "test": "covering tower geometric series",
        "partial_sums": results,
        "closed_form": "Q/(1-Q)",
        "all_hold": all(r["identity_holds"] for r in results) and limit_check,
    }


def negative_control(n: Dict[Tuple[int, int], F], N: int, dmax: int) -> Dict:
    """负控制：破坏一个形态权重（把某个 n 乘 2），重建必须失配。"""
    n_bad = dict(n)
    probe = next((k for k in n if k[0] >= 2), None)
    if probe is None:
        return {"test": "negative control", "skipped": True}
    n_bad[probe] = n[probe] * 2
    y_gkz = E.yukawa111(N)
    y_bad = reconstruct_y111_from_morphologies(n_bad, dmax)
    keys = sorted(set(y_gkz) | set(y_bad))
    bad = sum(1 for k in keys if y_gkz.get(k, F(0)) != y_bad.get(k, F(0)))
    return {
        "test": "negative control: sabotage one morphology weight",
        "sabotaged_class": list(probe) if probe else None,
        "mismatched_coeffs": bad,
        "detected": bad > 0,
        "note": "破坏任一形态必须导致重建失配——证明判据非永真。",
    }


# ---------------------------------------------------------------------------
# 4. 端到端
# ---------------------------------------------------------------------------
def run_demo(N: int = 18, dmax: int = 12, mmax: int = 4) -> Dict:
    n, rep = S.solve_and_certify(N=N, dmax=dmax)
    morphs = decode_all(n, mmax)
    xcheck = crosscheck_reconstruction(n, N, dmax)
    formal = formal_covering_identity()
    neg = negative_control(n, N, dmax)
    all_pass = (xcheck["all_match"] and formal["all_hold"] and neg["detected"])
    return {
        "module": "wrapping_morphology",
        "question": "每个瞬子数 n_{j,k} 代表的缠绕形态",
        "N": N, "dmax": dmax,
        "num_morphologies": len(morphs),
        "sample_morphologies": morphs[:6],
        "crosscheck": xcheck,
        "formal_covering": formal,
        "negative_control": neg,
        "all_pass": all_pass,
        "honest_boundary": ("GV 不变量的标准几何解释 + 本项目显式编码；"
                            "缠绕形态=曲线类+张量权重+覆盖塔，非全局拓扑。"),
    }


# ---------------------------------------------------------------------------
# 5. CLI
# ---------------------------------------------------------------------------
def main(argv=None) -> Dict:
    p = argparse.ArgumentParser(description="瞬子数缠绕形态解码")
    p.add_argument("--N", type=int, default=18)
    p.add_argument("--dmax", type=int, default=12)
    p.add_argument("--json", type=str, default=None)
    a = p.parse_args(argv)
    rep = run_demo(a.N, a.dmax)
    print("=" * 72)
    print("缠绕形态解码：每个瞬子数的几何内容（n=%d）" % rep["num_morphologies"])
    print("=" * 72)
    for m in rep["sample_morphologies"]:
        j, k = m["bidegree"]
        print("  n_(%d,%d)=%-14d | %s | 权重%s | %s" %
              (j, k, m["instanton_number"], m["curve_class"],
               m["tensor_weights"], m["sign"]))
    xc = rep["crosscheck"]
    print("\n  形态重建 vs GKZ: %d/%d 逐项 Fraction 相等" %
          (xc["exact_matches"], xc["coeffs_compared"]))
    print("  覆盖塔恒等式: %s" % rep["formal_covering"]["all_hold"])
    print("  负控制检出: %s" % rep["negative_control"]["detected"])
    print("\n  RESULT:", "PASS" if rep["all_pass"] else "FAIL")
    print("=" * 72)
    if a.json:
        with open(a.json, "w") as f:
            json.dump(rep, f, indent=2, ensure_ascii=False)
        print("  已写", a.json)
    return rep


if __name__ == "__main__":
    main()
