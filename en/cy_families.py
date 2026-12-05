#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Multi-family one-parameter Calabi-Yau hypersurface instanton-number engine (a generalization of the coefficient-domain anchored solver).

This module generalizes the route of x18_exact / sr_exact_solver — "coefficient-domain anchoring + Möbius inversion + constructive
integrality proof" — from the single two-parameter model X18 = X_18(1,1,1,6,9) to a broad class of
one-parameter (h^{1,1}=1) weighted-projective-space hypersurfaces X_d ⊂ P(w_0,...,w_4).

Mathematical structure (standard Candelas-type mirror symmetry, Fraction-exact arithmetic throughout, zero floating point)
---------------------------------------------------------------------
  Given degree d and weights w=(w_0..w_4) with Σw_i = d (the Calabi-Yau condition):
    * Frobenius period (principal period, hypergeometric series)
        varpi_0(z) = Σ_n  c_n z^n,  c_n = (d n)! / Π_i (w_i n)!
    * First-order term of the logarithmic period
        varpi_1(z) = varpi_0(z) log z + d · Σ_n c_n [H(d n) - Σ_i w_i/w_sum·H(w_i n)] z^n
      where H(m)=Σ_{i=1}^m 1/i is the harmonic number; this implementation uses the equivalent exact combinatorial coefficient
        A_n = d·H(d n) - Σ_i w_i·H(w_i n)
      (when Σw_i=d this differs from the above by an overall constant, which does not affect the normalized instanton numbers).
    * Mirror-map canonical coordinate q = z · exp( varpi_1/varpi_0 ); inverting its z-series gives z(q).
    * Yukawa coupling (third derivative; after removing the (2πi)^3 and i/pi^3 factors it is a pure rational number)
        K(z) = kappa / [ (1 - z_c^{-1} z) · varpi_0(z)^2 · (1 + z dPhi/dz)^3 ],
        Phi = (varpi_1 - varpi_0 log z)/varpi_0,  z_c^{-1} = d^d / Π_i w_i^{w_i},
        kappa = ∫_X H^3 = d / Π_i w_i   (the cubic intersection number of the hyperplane class, a normalization constant).
    * Instanton numbers are given by Möbius inversion of the Lambert expansion:
        K(q) = kappa + Σ_{j>=1} n_j j^3 q^j/(1-q^j)
        =>  n_j = (1/j^3) Σ_{m|j} mu(m) · [q^{j/m}] K(q).

Supported families (all standard literature models; low-order instanton numbers serve as anchor checks)
---------------------------------------------------
  quintic  X_5(1,1,1,1,1)   kappa=5  n_1=2875
  sextic   X_6(1,1,1,1,2)   kappa=3  n_1=7884
  octic    X_8(1,1,1,1,4)   kappa=2  n_1=29504
  dectic   X_10(1,1,1,2,5)  kappa=1  n_1=231200

Honest boundary (consistent with the project mainline)
--------------------------
  1. This engine is mathematically equivalent to Möbius inversion, not a new physical formula; the contribution is to show that the "coefficient-domain anchored
     solver" generalizes to the whole one-parameter family, and that constructive integrality holds for all families.
  2. The target (Yukawa coefficients) comes from PF/GKZ data; this is still an inversion machine rather than a discovery machine.
  3. Constructive integrality comes from Fraction-exact arithmetic: the denominator must be 1, zero floating point, zero dps.
  4. High-order instanton numbers (beyond the literature low-order anchors) are standard predictions of mirror symmetry; this module is responsible for exact
     computation and an integrality certificate, and does not claim that their enumerative-geometric meaning has been proved.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, gcd, prod
from typing import Dict, List, Optional, Tuple


# ---------------------------------------------------------------------------
# 1. Exact rational power-series tools (dict[n] -> Fraction, truncated to N)
# ---------------------------------------------------------------------------

def trim(s: Dict[int, F], N: int) -> Dict[int, F]:
    """Truncate the power series to q^N and remove zero coefficients."""
    return {n: v for n, v in s.items() if n <= N and v != 0}


def sadd(f: Dict[int, F], g: Dict[int, F], N: int) -> Dict[int, F]:
    """Add power series (coefficient-by-coefficient Fraction addition)."""
    out = dict(f)
    for k, v in g.items():
        out[k] = out.get(k, F(0)) + v
        if out[k] == 0:
            del out[k]
    return trim(out, N)


def sscale(f: Dict[int, F], c: F) -> Dict[int, F]:
    """Multiply a power series by a constant (Fraction-exact)."""
    if c == 0:
        return {}
    return {k: v * c for k, v in f.items() if v}


def smul(f: Dict[int, F], g: Dict[int, F], N: int) -> Dict[int, F]:
    """Multiply power series (Cauchy convolution, truncated to N)."""
    out: Dict[int, F] = {}
    fi, gi = list(f.items()), list(g.items())
    for i, a in fi:
        for j, b in gi:
            if i + j <= N:
                out[i + j] = out.get(i + j, F(0)) + a * b
    return trim(out, N)


def sinv(f: Dict[int, F], N: int) -> Dict[int, F]:
    """Invert a power series (the constant term must be nonzero); iterate with the Neumann series, pure Fraction."""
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
    """Exponential exp(f) of a power series (f has zero constant term); term-by-term recursion, pure Fraction."""
    result: Dict[int, F] = {0: F(1)}
    term: Dict[int, F] = {0: F(1)}
    for n in range(1, N + 1):
        term = smul(term, f, N)
        if not term:
            break
        result = sadd(result, {k: v / factorial(n) for k, v in term.items()}, N)
    return trim(result, N)


def sderiv(f: Dict[int, F], N: int) -> Dict[int, F]:
    """Logarithmic-derivative operator z·d/dz: coefficients n·a_n."""
    return {n: v * n for n, v in f.items() if n >= 1}


def scompose(f: Dict[int, F], g: Dict[int, F], N: int) -> Dict[int, F]:
    """Compose power series f(g(z)), requiring g(0)=0; precompute the powers of g."""
    powers = [{0: F(1)}]
    for _ in range(N):
        powers.append(smul(powers[-1], g, N))
    out: Dict[int, F] = {}
    for n, c in f.items():
        if n <= N:
            out = sadd(out, sscale(powers[n], c), N)
    return trim(out, N)


def srevert(phi: Dict[int, F], N: int) -> Dict[int, F]:
    """Series reversion: given q = z·phi(z), phi(0)=1, find z(q) up to q^N (iterative fixed point)."""
    z: Dict[int, F] = {1: F(1)}  # initial value z=q
    for _ in range(N + 2):
        z_new = smul({1: F(1)}, sinv(scompose(phi, z, N), N), N)
        if z_new == z:
            break
        z = z_new
    return trim(z, N)


@lru_cache(maxsize=None)
def H(n: int) -> F:
    """Harmonic number H(n)=Σ_{i=1}^n 1/i (Fraction-exact, cached)."""
    n = int(n)
    if n <= 0:
        return F(0)
    total = F(0)
    for i in range(1, n + 1):
        total += F(1, i)
    return total


def mobius(n: int) -> int:
    """Möbius function mu(n) (trial factorization, returns 0/±1)."""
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
# 2. CY family definitions and registry
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class CYFamily:
    """The complete definition of a one-parameter CY hypersurface X_d ⊂ P(w)."""
    key: str
    degree: int
    weights: Tuple[int, ...]
    label: str = ""
    # Low-order literature instanton-number anchors (n_j -> value), used to check the solver output
    anchors: Dict[int, int] = field(default_factory=dict)

    @property
    def kappa(self) -> F:
        """Normalization constant ∫H^3 = d / Π w_i."""
        return F(self.degree, prod(self.weights))

    @property
    def discriminant_inverse(self) -> F:
        """Inverse conifold discriminant point z_c^{-1} = d^d / Π w_i^{w_i}."""
        denom = 1
        for w in self.weights:
            denom *= w ** w
        return F(self.degree ** self.degree, denom)

    def validate(self) -> None:
        """Check the Calabi-Yau condition Σw_i = d and the validity of the weights."""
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
    """Get a family definition by key; raise KeyError if it does not exist."""
    if key not in FAMILIES:
        raise KeyError("unknown CY family: %s (available: %s)" %
                       (key, ", ".join(sorted(FAMILIES))))
    return FAMILIES[key]


# ---------------------------------------------------------------------------
# 3. Frobenius periods, mirror map, and Yukawa coupling
# ---------------------------------------------------------------------------

def hypergeometric_coeffs(fam: CYFamily, N: int) -> List[F]:
    """Principal-period coefficients c_n = (d n)! / Π_i (w_i n)!, n=0..N (Fraction-exact)."""
    d, w = fam.degree, fam.weights
    coeffs: List[F] = []
    for n in range(N + 1):
        v = F(factorial(d * n), 1)
        for wi in w:
            v /= factorial(wi * n)
        coeffs.append(v)
    return coeffs


def logarithmic_period(fam: CYFamily, N: int) -> Dict[int, F]:
    """First-order (non-log) part of the logarithmic period A(z)=Σ_n A_n z^n.

    A_n = c_n · [ d·H(d n) − Σ_i w_i·H(w_i n) ].
    """
    d, w = fam.degree, fam.weights
    c = hypergeometric_coeffs(fam, N)
    out: Dict[int, F] = {}
    for n in range(1, N + 1):
        coef = d * H(d * n) - sum(wi * H(wi * n) for wi in w)
        out[n] = c[n] * coef
    return out


def mirror_map(fam: CYFamily, N: int) -> Tuple[Dict[int, F], Dict[int, F]]:
    """Construct the canonical coordinate q=z·exp(varpi1/varpi0) and revert to obtain z(q).

    Returns (phi, z_of_q): phi(z)=exp(A(z)/varpi0(z)), so that q=z·phi(z);
    z_of_q is the series z(q) satisfying q=z·phi(z).
    """
    c = hypergeometric_coeffs(fam, N)
    varpi0 = {n: c[n] for n in range(N + 1)}
    A = logarithmic_period(fam, N)
    Phi = smul(A, sinv(varpi0, N), N)   # Phi = A / varpi0
    phi = sexp(Phi, N)                  # q = z·exp(Phi)
    z_of_q = srevert(phi, N)
    return phi, z_of_q


def yukawa_z_series(fam: CYFamily, N: int) -> Dict[int, F]:
    """z-series K(z) of the Yukawa coupling (pure rational coefficients)."""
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
