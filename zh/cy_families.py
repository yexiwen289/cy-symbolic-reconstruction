#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""多族 one-parameter Calabi-Yau 超曲面瞬子数引擎（系数域锚定求解器的推广）。

本模块把 x18_exact / sr_exact_solver 的「系数域锚定 + Möbius 反演 + 构造性
整数证明」路线，从单一的两参数模型 X18 = X_18(1,1,1,6,9)，推广到一大类
one-parameter（h^{1,1}=1）加权射影空间超曲面 X_d ⊂ P(w_0,...,w_4)。

数学结构（标准 Candelas 类镜像对称，全程 Fraction 精确算术、零浮点）
---------------------------------------------------------------------
  给定 degree d 与权重 w=(w_0..w_4)，Σw_i = d（Calabi-Yau 条件）：
    * Frobenius 周期（主周期，超几何级数）
        varpi_0(z) = Σ_n  c_n z^n,  c_n = (d n)! / Π_i (w_i n)!
    * 对数周期的一阶项
        varpi_1(z) = varpi_0(z) log z + d · Σ_n c_n [H(d n) - Σ_i w_i/w_sum·H(w_i n)] z^n
      其中 H(m)=Σ_{i=1}^m 1/i 为调和数；本实现用等价的精确组合系数
        A_n = d·H(d n) - Σ_i w_i·H(w_i n)
      （Σw_i=d 时该式与上式相差整体常数，不影响归一化后的瞬子数）。
    * 镜像映射规范坐标  q = z · exp( varpi_1/varpi_0 ) 的 z-级数反演得 z(q)。
    * Yukawa 耦合（三阶导数，去掉 (2πi)^3 与 i/pi^3 因子后为纯有理数）
        K(z) = kappa / [ (1 - z_c^{-1} z) · varpi_0(z)^2 · (1 + z dPhi/dz)^3 ],
        Phi = (varpi_1 - varpi_0 log z)/varpi_0,  z_c^{-1} = d^d / Π_i w_i^{w_i},
        kappa = ∫_X H^3 = d / Π_i w_i   （超平面类的立方交数，规范化常数）。
    * 瞬子数由 Lambert 展开的 Möbius 反演给出：
        K(q) = kappa + Σ_{j>=1} n_j j^3 q^j/(1-q^j)
        =>  n_j = (1/j^3) Σ_{m|j} mu(m) · [q^{j/m}] K(q)。

支持族（均为文献标准模型，低阶瞬子数可作锚点核对）
---------------------------------------------------
  quintic  X_5(1,1,1,1,1)   kappa=5  n_1=2875
  sextic   X_6(1,1,1,1,2)   kappa=3  n_1=7884
  octic    X_8(1,1,1,1,4)   kappa=2  n_1=29504
  dectic   X_10(1,1,1,2,5)  kappa=1  n_1=231200

诚实边界（与项目主线一致）
--------------------------
  1. 本引擎与 Möbius 反演数学等价，不是新物理公式；贡献是证明「系数域锚定
     求解器」可推广到整个 one-parameter 族，且构造性整数性对所有族成立。
  2. target（Yukawa 系数）来自 PF/GKZ 数据，仍是反演机而非发现机。
  3. 构造性整数性来自 Fraction 精确算术：分母必须为 1，零浮点、零 dps。
  4. 高阶瞬子数（超过文献低阶锚点）是镜像对称的标准预言，本模块负责精确
     计算并给出整性证书，不声称其枚举几何意义已被证明。
"""
from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, gcd, prod
from typing import Dict, List, Optional, Tuple


# ---------------------------------------------------------------------------
# 1. 精确有理数幂级数工具（dict[n] -> Fraction，截断到 N）
# ---------------------------------------------------------------------------

def trim(s: Dict[int, F], N: int) -> Dict[int, F]:
    """截断幂级数到 q^N 并删除零系数。"""
    return {n: v for n, v in s.items() if n <= N and v != 0}


def sadd(f: Dict[int, F], g: Dict[int, F], N: int) -> Dict[int, F]:
    """幂级数相加（逐系数 Fraction 相加）。"""
    out = dict(f)
    for k, v in g.items():
        out[k] = out.get(k, F(0)) + v
        if out[k] == 0:
            del out[k]
    return trim(out, N)


def sscale(f: Dict[int, F], c: F) -> Dict[int, F]:
    """幂级数乘以常数（Fraction 精确）。"""
    if c == 0:
        return {}
    return {k: v * c for k, v in f.items() if v}


def smul(f: Dict[int, F], g: Dict[int, F], N: int) -> Dict[int, F]:
    """幂级数相乘（Cauchy 卷积，截断到 N）。"""
    out: Dict[int, F] = {}
    fi, gi = list(f.items()), list(g.items())
    for i, a in fi:
        for j, b in gi:
            if i + j <= N:
                out[i + j] = out.get(i + j, F(0)) + a * b
    return trim(out, N)


def sinv(f: Dict[int, F], N: int) -> Dict[int, F]:
    """幂级数求逆（常数项必须非零）；用 Neumann 级数迭代，纯 Fraction。"""
    f0 = f.get(0, F(0))
    if f0 == 0:
        raise ValueError("sinv: zero constant term")
    h = {k: -v / f0 for k, v in f.items() if k}
    result = {0: F(1) / f0}
    term: Dict[int, F] = {0: F(1)}
    for _ in range(1, N + 1):
        term = smul(term, h, N)
        if not term:
            break
        result = sadd(result, term, N)
    return trim(result, N)


def sexp(f: Dict[int, F], N: int) -> Dict[int, F]:
    """幂级数指数 exp(f)（f 常数项为 0）；逐项递推，纯 Fraction。"""
    result: Dict[int, F] = {0: F(1)}
    term: Dict[int, F] = {0: F(1)}
    for n in range(1, N + 1):
        term = smul(term, f, N)
        if not term:
            break
        result = sadd(result, {k: v / factorial(n) for k, v in term.items()}, N)
    return trim(result, N)


def sderiv(f: Dict[int, F], N: int) -> Dict[int, F]:
    """对数导数算子 z·d/dz：系数 n·a_n。"""
    return {n: v * n for n, v in f.items() if n >= 1}


def scompose(f: Dict[int, F], g: Dict[int, F], N: int) -> Dict[int, F]:
    """幂级数复合 f(g(z))，要求 g(0)=0；预计算 g 的各次幂。"""
    powers = [{0: F(1)}]
    for _ in range(N):
        powers.append(smul(powers[-1], g, N))
    out: Dict[int, F] = {}
    for n, c in f.items():
        if n <= N:
            out = sadd(out, sscale(powers[n], c), N)
    return trim(out, N)


def srevert(phi: Dict[int, F], N: int) -> Dict[int, F]:
    """级数反演：给定 q = z·phi(z), phi(0)=1，求 z(q) 到 q^N（迭代不动点）。"""
    z: Dict[int, F] = {1: F(1)}  # 初值 z=q
    for _ in range(N + 2):
        z_new = smul({1: F(1)}, sinv(scompose(phi, z, N), N), N)
        if z_new == z:
            break
        z = z_new
    return trim(z, N)


@lru_cache(maxsize=None)
def H(n: int) -> F:
    """调和数 H(n)=Σ_{i=1}^n 1/i（Fraction 精确，带缓存）。"""
    n = int(n)
    if n <= 0:
        return F(0)
    total = F(0)
    for i in range(1, n + 1):
        total += F(1, i)
    return total


def mobius(n: int) -> int:
    """Möbius 函数 mu(n)（试分解，返回 0/±1）。"""
    n = int(n)
    if n <= 0:
        return 0
    count = 0
    m = n
    p = 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            count += 1
            if m % p == 0:
                return 0
        p += 1
    if m > 1:
        count += 1
    return (-1) ** count


# ---------------------------------------------------------------------------
# 2. CY 族定义与注册表
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class CYFamily:
    """一个 one-parameter CY 超曲面 X_d ⊂ P(w) 的完整定义。"""
    key: str
    degree: int
    weights: Tuple[int, ...]
    label: str = ""
    # 低阶文献瞬子数锚点（n_j -> 值），用于核对求解器输出
    anchors: Dict[int, int] = field(default_factory=dict)

    @property
    def kappa(self) -> F:
        """规范化常数 ∫H^3 = d / Π w_i。"""
        return F(self.degree, prod(self.weights))

    @property
    def discriminant_inverse(self) -> F:
        """conifold 判别点倒数 z_c^{-1} = d^d / Π w_i^{w_i}。"""
        denom = 1
        for w in self.weights:
            denom *= w ** w
        return F(self.degree ** self.degree, denom)

    def validate(self) -> None:
        """校验 Calabi-Yau 条件 Σw_i = d 与权重合法性。"""
        if sum(self.weights) != self.degree:
            raise ValueError("%s: sum(weights)=%d != degree=%d" %
                             (self.key, sum(self.weights), self.degree))
        if any(w <= 0 for w in self.weights):
            raise ValueError("%s: nonpositive weight" % self.key)


FAMILIES: Dict[str, CYFamily] = {
    "quintic": CYFamily(
        key="quintic", degree=5, weights=(1, 1, 1, 1, 1),
        label="X_5 ⊂ P(1,1,1,1,1)",
        anchors={1: 2875, 2: 609250, 3: 317206375, 4: 242467530000}),
    "sextic": CYFamily(
        key="sextic", degree=6, weights=(1, 1, 1, 1, 2),
        label="X_6 ⊂ P(1,1,1,1,2)",
        anchors={1: 7884, 2: 6028452, 3: 11900417220}),
    "octic": CYFamily(
        key="octic", degree=8, weights=(1, 1, 1, 1, 4),
        label="X_8 ⊂ P(1,1,1,1,4)",
        anchors={1: 29504, 2: 128834912}),
    "dectic": CYFamily(
        key="dectic", degree=10, weights=(1, 1, 1, 2, 5),
        label="X_10 ⊂ P(1,1,1,2,5)",
        anchors={1: 231200, 2: 12215785600}),
}


def get_family(key: str) -> CYFamily:
    """按 key 取族定义；不存在则抛 KeyError。"""
    if key not in FAMILIES:
        raise KeyError("unknown CY family: %s (available: %s)" %
                       (key, ", ".join(sorted(FAMILIES))))
    return FAMILIES[key]


# ---------------------------------------------------------------------------
# 3. Frobenius 周期、镜像映射与 Yukawa 耦合
# ---------------------------------------------------------------------------

def hypergeometric_coeffs(fam: CYFamily, N: int) -> List[F]:
    """主周期系数 c_n = (d n)! / Π_i (w_i n)!，n=0..N（Fraction 精确）。"""
    d, w = fam.degree, fam.weights
    coeffs: List[F] = []
    for n in range(N + 1):
        v = F(factorial(d * n), 1)
        for wi in w:
            v /= factorial(wi * n)
        coeffs.append(v)
    return coeffs


def logarithmic_period(fam: CYFamily, N: int) -> Dict[int, F]:
    """对数周期的一阶（非 log）部分 A(z)=Σ_n A_n z^n。

    A_n = c_n · [ d·H(d n) − Σ_i w_i·H(w_i n) ]。
    """
    d, w = fam.degree, fam.weights
    c = hypergeometric_coeffs(fam, N)
    out: Dict[int, F] = {}
    for n in range(1, N + 1):
        coef = d * H(d * n) - sum(wi * H(wi * n) for wi in w)
        out[n] = c[n] * coef
    return out


def mirror_map(fam: CYFamily, N: int) -> Tuple[Dict[int, F], Dict[int, F]]:
    """构造规范坐标 q=z·exp(varpi1/varpi0) 并反演得 z(q)。

    返回 (phi, z_of_q)：phi(z)=exp(A(z)/varpi0(z))，使 q=z·phi(z)；
    z_of_q 为满足 q=z·phi(z) 的级数 z(q)。
    """
    c = hypergeometric_coeffs(fam, N)
    varpi0 = {n: c[n] for n in range(N + 1)}
    A = logarithmic_period(fam, N)
    Phi = smul(A, sinv(varpi0, N), N)   # Phi = A / varpi0
    phi = sexp(Phi, N)                  # q = z·exp(Phi)
    z_of_q = srevert(phi, N)
    return phi, z_of_q


def yukawa_z_series(fam: CYFamily, N: int) -> Dict[int, F]:
    """Yukawa 耦合的 z-级数 K(z)（纯有理系数）。"""
    c = hypergeometric_coeffs(fam, N)
    varpi0 = {n: c[n] for n in range(N + 1)}
    A = logarithmic_period(fam, N)
    Phi = smul(A, sinv(varpi0, N), N)
    z_phi_prime = sadd({0: F(1)}, sderiv(Phi, N), N)  # 1 + z·Phi'
    zc_inv = fam.discriminant_inverse
    disc = sadd({0: F(1)}, {1: -zc_inv}, N)          # 1 − z_c^{-1} z
    v0sq = smul(varpi0, varpi0, N)                   # varpi0^2
    zpp2 = smul(z_phi_prime, z_phi_prime, N)
    zpp3 = smul(zpp2, z_phi_prime, N)                # (1+z Phi')^3
    denom = smul(smul(disc, v0sq, N), zpp3, N)
    Kz = sscale(sinv(denom, N), fam.kappa)
    return trim(Kz, N)


def yukawa_q_series(fam: CYFamily, N: int) -> Dict[int, F]:
    """Yukawa 耦合的 q-级数 K(q)=K(z(q))（纯有理系数）。"""
    Kz = yukawa_z_series(fam, N)
    _, z_of_q = mirror_map(fam, N)
    return scompose(Kz, z_of_q, N)


def instantons_from_family(fam: CYFamily, dmax: int) -> Dict[int, F]:
    """系数域锚定求解：由 K(q) 的系数经 Möbius 反演得瞬子数 n_j（Fraction）。

    这是通用族版的「系数域锚定求解器」：target=Yukawa 系数，未知量=n_j，
    反演矩阵为 Möbius 矩阵（j^3 加权），求解与 x18_exact 同源。
    """
    N = dmax + 3
    Kq = yukawa_q_series(fam, N)
    coeff = [Kq.get(a, F(0)) for a in range(dmax + 1)]
    coeff[0] = F(0)  # 去掉常数项 kappa
    out: Dict[int, F] = {}
    for j in range(1, dmax + 1):
        s = F(0)
        for m in range(1, j + 1):
            if j % m == 0:
                mu = mobius(m)
                if mu:
                    s += mu * coeff[j // m]
        out[j] = s / (j ** 3)
    return out


# ---------------------------------------------------------------------------
# 4. 构造性整数证明与文献锚点核对
# ---------------------------------------------------------------------------

def family_report(fam: CYFamily, dmax: int) -> dict:
    """端到端报告：整数性证书 + 文献锚点核对 + 新数预览。"""
    fam.validate()
    n = instantons_from_family(fam, dmax)
    nonint = [j for j, v in n.items() if v.denominator != 1]
    anchor_check = {}
    for j, target in fam.anchors.items():
        if j in n:
            anchor_check[str(j)] = {
                "computed": str(n[j]),
                "expected": target,
                "match": n[j] == F(target),
            }
    new_numbers = {}
    for j in sorted(n):
        if n[j].denominator == 1:
            new_numbers[str(j)] = n[j].numerator
    return {
        "family": fam.key,
        "label": fam.label,
        "degree": fam.degree,
        "weights": list(fam.weights),
        "kappa": str(fam.kappa),
        "discriminant_inverse": str(fam.discriminant_inverse),
        "dmax": dmax,
        "count": len(n),
        "constructive_integrality": len(nonint) == 0,
        "noninteger_indices": nonint,
        "anchor_check": anchor_check,
        "anchors_all_match": all(v["match"] for v in anchor_check.values()),
        "float_parameters": 0,
        "method": "exact coefficient-domain anchored solve (Fraction, Möbius inverse)",
        "new_instantons": new_numbers,
    }


def stability_check(fam: CYFamily, j: int, nmax: int = 4) -> dict:
    """截断稳定性：用 N=j+3, j+4, ... 重复计算 n_j，验证结果一致。

    由于本引擎是精确有限截断（不是数值收敛），n_j 只依赖 c_0..c_{j+...}，
    在 N >= j+3 后应完全稳定。这是对「无精度墙」的可执行证明。
    """
    values = []
    for extra in range(nmax):
        N = j + 3 + extra
        Kq = yukawa_q_series(fam, N)
        coeff = [Kq.get(a, F(0)) for a in range(j + 1)]
        s = F(0)
        for m in range(1, j + 1):
            if j % m == 0 and mobius(m):
                s += mobius(m) * coeff[j // m]
        values.append(s / (j ** 3))
    return {
        "family": fam.key,
        "j": j,
        "values": [str(v) for v in values],
        "all_equal": all(v == values[0] for v in values),
        "truncation_stable": all(v == values[0] for v in values),
    }


# ---------------------------------------------------------------------------
# 5. CLI
# ---------------------------------------------------------------------------

def main(argv: Optional[List[str]] = None) -> dict:
    """命令行入口：算指定族 / 列族 / 全族自检。"""
    import argparse
    import json
    import os
    import time

    p = argparse.ArgumentParser(description="多族 one-parameter CY 瞬子数引擎")
    p.add_argument("family", nargs="?", default="all",
                   help="族 key（quintic/sextic/octic/dectic）或 all")
    p.add_argument("--dmax", type=int, default=8, help="最高次数 j")
    p.add_argument("--list", action="store_true", help="列出所有族")
    p.add_argument("--stability", action="store_true", help="做截断稳定性检查")
    p.add_argument("--json", type=str, default=None, help="写 JSON 报告")
    a = p.parse_args(argv)

    if a.list:
        print("=" * 66)
        print("支持的 one-parameter CY 族")
        print("=" * 66)
        for key, fam in sorted(FAMILIES.items()):
            print("  %-9s %-26s kappa=%s  n1=%s" %
                  (key, fam.label, fam.kappa,
                   fam.anchors.get(1, "n/a")))
        return {"listed": list(FAMILIES)}

    t0 = time.time()
    keys = list(FAMILIES) if a.family == "all" else [a.family]
    reports = []
    for key in keys:
        fam = get_family(key)
        rep = family_report(fam, a.dmax)
        reports.append(rep)
        if a.stability:
            rep["stability"] = stability_check(fam, min(4, a.dmax))

    print("=" * 66)
    print("多族系数域锚定求解 · Fraction 构造性整数证明")
    print("=" * 66)
    all_ok = True
    for rep in reports:
        print("\n[%s] %s" % (rep["family"], rep["label"]))
        print("  kappa=%s  z_c^{-1}=%s  项数=%d" %
              (rep["kappa"], rep["discriminant_inverse"], rep["count"]))
        print("  构造性整数: %s (非整数 %d 项)" %
              ("PASS" if rep["constructive_integrality"] else "FAIL",
               len(rep["noninteger_indices"])))
        print("  文献锚点: %s" %
              ("PASS" if rep["anchors_all_match"] else "FAIL"))
        for j, v in rep["anchor_check"].items():
            print("    n_%-3s = %-24s %s" %
                  (j, v["computed"], "OK" if v["match"] else "MISMATCH"))
        if "stability" in rep:
            st = rep["stability"]
            print("  截断稳定性: %s (n_%d)" %
                  ("PASS" if st["truncation_stable"] else "FAIL", st["j"]))
        all_ok &= rep["constructive_integrality"] and rep["anchors_all_match"]
    print("\n" + "=" * 66)
    print("RESULT: %s   (elapsed %.2fs)" % ("PASS" if all_ok else "FAIL",
                                             time.time() - t0))
    print("=" * 66)

    output = {"reports": reports, "all_pass": all_ok}
    if a.json:
        with open(a.json, "w") as f:
            json.dump(output, f, indent=2, ensure_ascii=False)
        print("已写", a.json)
    return output


if __name__ == "__main__":
    main()
