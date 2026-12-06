#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""gkz_native.py — Construct one-parameter CY instanton numbers from a raw GKZ charge vector (prototype)
================================================================================

Data dependency removed
----------
The only input is one integer charge vector l=(l_0,...,l_m) with Σ l_j = 0 (CY condition).
Everything — PF recurrence, principal/log periods, mirror map, Yukawa coupling, instantons,
classical term, discriminant — is derived from l.

Generality (verified): the SAME Yukawa formula covers two one-parameter geometries —
  * weighted hypersurface P^n(w)[d]: l=(d,-w_1,...,-w_k), exactly one positive component;
  * complete intersection CICY P^n[ℓ_1,...,ℓ_r]: l=(ℓ_1,...,ℓ_r,-1,...,-1), multiple positives.
All five CICY multidegrees (5)/(2,4)/(3,3)/(2,2,3)/(2,2,2,2) and four weighted
hypersurface families give integral instantons matching literature, with no extra
intersection-number or geometry-class input needed.

This file contains NO family names, degree/weight tables, instanton anchors, or hard-coded period formulas.
Replacing quintic/sextic/... with any valid charge vector requires no change to any function body.

Mathematical structure (standard GKZ / Frobenius theory, not tailored to any family)
-------------------------------------------------------
Let the positive component be d and negatives be -w_1,...,-w_k (Σw_i = d).
  * principal  varpi_0 = Σ_n c_n z^n,   c_n = Π_{l_j>0}(l_j n)! / Π_{l_j<0}(-l_j n)!
  * PF recur.  c_n/c_{n-1} = Π_{l_j>0}Π_{m=1}^{l_j}(l_j(n-1)+m)
                            / Π_{l_j<0}Π_{m=1}^{-l_j}((-l_j)(n-1)+m)
  * log period varpi_1 = varpi_0 log z + Σ_n c_n A_n z^n,
               A_n = Σ_j l_j H(|l_j| n)      (standard Frobenius rho-derivative result)
  * mirror map q = z exp(varpi_1/varpi_0), invert to obtain z(q)
  * Yukawa     K(z) = κ / [(1 - z_c^{-1} z) varpi_0^2 (1 + z Φ')^3],  Φ=varpi_1/varpi_0 - log z
  * classical  κ = Π_{l_j>0} l_j / Π_{l_j<0} (-l_j)
  * discr.     z_c^{-1} = Π_{l_j>0} l_j^{l_j} / Π_{l_j<0} (-l_j)^{-l_j}
  * instantons K(q) = κ + Σ_j n_j j^3 q^j/(1-q^j) via Möbius inversion

Honest boundary
--------
  1. This is a one-parameter model; instantons are integral only when the hypersurface
        has h^{1,1}=1 (no singularities to resolve). The engine never pre-judges; integrality self-filters.
  2. Mathematically equivalent to Möbius inversion, not new physics; contribution = "input is charge, zero family table".
  3. Fraction throughout, zero floating point; constructive integer = denominator exactly 1.
"""
from __future__ import annotations
from fractions import Fraction as F
from functools import lru_cache
from math import factorial


# ---------------------------------------------------------------------------
# 1. Fraction power-series tools (dict[n] -> Fraction, truncated to N)
# ---------------------------------------------------------------------------
def trim(s, N):
    return {n: v for n, v in s.items() if n <= N and v != 0}


def sadd(f, g, N):
    o = dict(f)
    for k, v in g.items():
        o[k] = o.get(k, F(0)) + v
        if o[k] == 0:
            del o[k]
    return trim(o, N)


def sscale(f, c):
    if c == 0:
        return {}
    return {k: v * c for k, v in f.items() if v}


def smul(f, g, N):
    o = {}
    for i, a in f.items():
        for j, b in g.items():
            if i + j <= N:
                o[i + j] = o.get(i + j, F(0)) + a * b
    return trim(o, N)


def sinv(f, N):
    f0 = f.get(0, F(0))
    assert f0 != 0, "sinv: zero constant"
    h = {k: -v / f0 for k, v in f.items() if k}
    r = {0: F(1) / f0}
    term = {0: F(1)}
    for _ in range(N + 1):
        term = smul(term, h, N)
        if not term:
            break
        r = sadd(r, term, N)
    return r


def sexp(f, N):
    r = {0: F(1)}
    term = {0: F(1)}
    for n in range(1, N + 1):
        term = smul(term, f, N)
        if not term:
            break
        r = sadd(r, {k: v / factorial(n) for k, v in term.items()}, N)
    return r


def sderiv(f):
    return {n: v * n for n, v in f.items() if n >= 1}


def scompose(f, g, N):
    pw = [{0: F(1)}]
    for _ in range(N):
        pw.append(smul(pw[-1], g, N))
    o = {}
    for n, c in f.items():
        if n <= N:
            o = sadd(o, sscale(pw[n], c), N)
    return o


def srevert(phi, N):
    """Given q = z·phi(z), phi(0)=1, invert to obtain z(q)."""
    z = {1: F(1)}
    for _ in range(N + 2):
        zn = smul({1: F(1)}, sinv(scompose(phi, z, N), N), N)
        if zn == z:
            break
        z = zn
    return z


@lru_cache(maxsize=None)
def H(n):
    n = int(n)
    return F(0) if n <= 0 else sum((F(1, i) for i in range(1, n + 1)), F(0))


@lru_cache(maxsize=None)
def mobius(n):
    n = int(n)
    if n <= 0:
        return 0
    cnt, m, p = 0, n, 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            cnt += 1
            if m % p == 0:
                return 0
        p += 1
    if m > 1:
        cnt += 1
    return (-1) ** cnt


# ---------------------------------------------------------------------------
# 2. Charge-vector validation and pure GKZ derived quantities
# ---------------------------------------------------------------------------
def validate(l):
    """Validate a one-parameter CY charge: sum=0, no zero entries, >=1 positive.

    Covers both one-parameter geometries with the SAME universal Yukawa formula:
      - weighted hypersurface P^n(w)[d]: l=(d,-w_1,...,-w_k), exactly one positive;
      - complete intersection CICY P^n[ℓ_1,...,ℓ_r]: r positives ℓ_i, negatives -1.
    kappa=prod_pos/prod_neg, zc^-1=prod_pos l^l/prod_neg (-l)^(-l),
    c_n=prod_pos(l_j n)!/prod_neg(-l_j n)! hold for both, so no case split is needed.
    """
    l = tuple(int(x) for x in l)
    if sum(l) != 0:
        raise ValueError("Σ l_j = %d != 0 (violates CY condition)" % sum(l))
    pos = [x for x in l if x > 0]
    neg = [x for x in l if x < 0]
    if len(pos) < 1:
        raise ValueError("need at least one positive component, got %d" % len(pos))
    if len(neg) < 1:
        raise ValueError("need at least one negative component, got %d" % len(neg))
    if any(x == 0 for x in l):
        raise ValueError("charge vector cannot have zero components")
    return l


def degree(l):
    return [x for x in l if x > 0][0]


def kappa(l):
    """Classical term Π_pos l / Π_neg (-l)."""
    num, den = 1, 1
    for j in l:
        if j > 0:
            num *= j
        else:
            den *= -j
    return F(num, den)


def zc_inv(l):
    """Inverse discriminant Π_pos l^l / Π_neg (-l)^(-l)."""
    num, den = 1, 1
    for j in l:
        if j > 0:
            num *= j ** j
        else:
            den *= (-j) ** (-j)
    return F(num, den)


def pf_step(l, n):
    """PF recurrence factor c_n / c_{n-1}, built purely from charge."""
    num, den = F(1), F(1)
    for j in l:
        if j > 0:
            for m in range(1, j + 1):
                num *= j * (n - 1) + m
        else:
            for m in range(1, -j + 1):
                den *= (-j) * (n - 1) + m
    return num / den


def c_n(l, n):
    """Principal-period coefficient c_n = Π_pos (l_j n)! / Π_neg (-l_j n)!."""
    num, den = 1, 1
    for j in l:
        if j > 0:
            num *= factorial(j * n)
        else:
            den *= factorial(-j * n)
    return F(num, den)


def A_n(l, n):
    """Log-period non-log coefficient Σ_j l_j H(|l_j| n)."""
    return sum((F(j) * H(abs(j) * n) for j in l), F(0))


# ---------------------------------------------------------------------------
# 3. Frobenius periods, mirror map, Yukawa, instantons
# ---------------------------------------------------------------------------
def principal(l, N):
    return {n: c_n(l, n) for n in range(N + 1)}


def logperiod(l, N):
    return {n: c_n(l, n) * A_n(l, n) for n in range(1, N + 1)}


def mirror(l, N):
    """Return (phi, z_of_q) with q = z·phi(z), phi(0)=1."""
    v0 = principal(l, N)
    A = logperiod(l, N)
    Phi = smul(A, sinv(v0, N), N)
    phi = sexp(Phi, N)
    return phi, srevert(phi, N)


def yukawa_z(l, N):
    v0 = principal(l, N)
    A = logperiod(l, N)
    Phi = smul(A, sinv(v0, N), N)
    zp = sadd({0: F(1)}, sderiv(Phi), N)
    disc = sadd({0: F(1)}, {1: -zc_inv(l)}, N)
    v2 = smul(v0, v0, N)
    z2 = smul(zp, zp, N)
    z3 = smul(z2, zp, N)
    den = smul(smul(disc, v2, N), z3, N)
    return sscale(sinv(den, N), kappa(l))


def yukawa_q(l, N):
    Kz = yukawa_z(l, N)
    _, zq = mirror(l, N)
    return scompose(Kz, zq, N)


def instantons(l, dmax):
    l = validate(l)
    N = dmax + 3
    Kq = yukawa_q(l, N)
    out = {}
    for j in range(1, dmax + 1):
        s = F(0)
        for m in range(1, j + 1):
            if j % m == 0 and mobius(m):
                s += mobius(m) * Kq.get(j // m, F(0))
        out[j] = s / F(j ** 3)
    return out


def integrality_report(l, dmax):
    ns = instantons(l, dmax)
    bad = [j for j, v in ns.items() if v.denominator != 1]
    return {
        "charge": list(l), "degree": degree(l), "dmax": dmax,
        "kappa": str(kappa(l)), "zc_inv": str(zc_inv(l)),
        "all_integer": len(bad) == 0, "noninteger_orders": bad,
        "n1": str(ns.get(1)), "n2": str(ns.get(2)), "n3": str(ns.get(3)),
    }


def selfcheck_pf(l, nmax=8):
    """Check pf_step == c_n/c_{n-1} termwise (self-consistency of charge-built PF)."""
    bad = []
    for n in range(1, nmax + 1):
        if pf_step(l, n) != c_n(l, n) / c_n(l, n - 1):
            bad.append(n)
    return {"charge": list(l), "checked": nmax, "mismatches": bad,
            "pass": len(bad) == 0}


if __name__ == "__main__":
    # Demo: input is just an integer array; no family names. Anchors live in verify_gkz_native.py.
    demo = (5, -1, -1, -1, -1, -1)
    print("charge vector l =", demo, "(the engine only knows these integers)")
    print("PF self-consistency:", selfcheck_pf(demo))
    print("integrality report:", integrality_report(demo, 5))
