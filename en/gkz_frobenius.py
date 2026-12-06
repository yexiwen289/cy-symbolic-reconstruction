#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""gkz_frobenius.py — general two-parameter GKZ Frobenius period engine (zero family table, zero anchors)
================================================================================

Difference from gkz_two_param.py
--------------------------
gkz_two_param uses the CFKMP K3-fibration-specific skeleton (each charge has exactly one positive component,
the Yukawa combination T1..T4 depends on "first charge = base, second charge = fiber"). This module assumes
no fibration structure: the input is an **arbitrary** two-parameter GKZ charge matrix in the HKTY (4.2)
convention; each charge row may have multiple positive components (covering weighted hypersurfaces and CICYs).

Quantities derived from charges (no family names, no degree tables, no instanton anchors)
------------------------------------------------
Given two charge rows l^(1), l^(2) (each of length p+1, Σ_j l^(k)_j = 0), index by column
i = 0..p, each column a pair a_i = (l^(1)_i, l^(2)_i). The GKZ principal period coefficient:

    c(n1,n2) = Γ(1 - <a_0, n>) / Π_{i>0} Γ(1 + <a_i, n>)

(HKTY normalization c(0,0)=1; minus-sign convention means a_0 is the hypersurface degree row). Take n>=0 so all
Γ arguments are positive integers, giving purely rational coefficients. The ρ derivatives (log coefficients):

    A_k(n1,n2) = -l^(k)_0 · H(-<a_0,n>) - Σ_{i>0} l^(k)_i · H(<a_i,n>)

Frobenius periods (truncation order N):

    w0  = Σ c(n) x^n
    S1  = Σ c(n) A_1(n) x^n      (# coefficient of log x1)
    S2  = Σ c(n) A_2(n) x^n      (# coefficient of log x2)

All three are bivariate Fraction power series keyed by (n1,n2). Mirror map t_k = S_k / w0.

Verified anchors (in verify_gkz_frobenius.py; external check only, not hard-coded here)
------------------------------------------------------------------------
X18 HKTY charges l1=(-6,3,2,0,0,0,1), l2=(0,0,0,1,1,1,-3):
    w0[(1,0)]  = 60
    S1[(3,1)]  = 185835696
    S2[(3,1)]  = -73513440
Equal term by term to the CFKMP skeleton v0 / utilde / N coefficients under the same variables — proving the
general Frobenius periods share an origin with the K3-fibration skeleton, while this engine does not depend on
the skeleton's functional form.

Honest boundary
--------
Frobenius periods are fully general; promoting them to integer instanton numbers additionally requires the
intersection tensor κ_ijk (widened input) and the GKZ discriminant (fan/triangulation). This module handles only
the "period layer"; the Yukawa layer lives in gkz_general_yukawa.py, whose input explicitly carries κ and the
discriminant data. Fraction throughout.
"""
from __future__ import annotations
from fractions import Fraction as F
from functools import lru_cache
from math import factorial


# --------------------------- bivariate Fraction series ---------------------------
def trim(f, N):
    return {k: v for k, v in f.items() if k[0] + k[1] <= N and v != 0}


def addp(f, g, N=None):
    o = dict(f)
    for k, v in g.items():
        o[k] = o.get(k, F(0)) + v
        if o[k] == 0:
            del o[k]
    return o if N is None else trim(o, N)


def scalep(f, c):
    if c == 0:
        return {}
    return {k: v * c for k, v in f.items()}


def mulp(f, g, N):
    o = {}
    for (i, j), a in f.items():
        for (k, l), b in g.items():
            if i + k + j + l <= N:
                key = (i + k, j + l)
                o[key] = o.get(key, F(0)) + a * b
    return {k: v for k, v in o.items() if v != 0}


def invp(f, N):
    f0 = f.get((0, 0), F(0))
    assert f0 != 0, "invp: zero constant"
    h = {k: -v / f0 for k, v in f.items() if k != (0, 0)}
    r = {(0, 0): F(1)}
    term = {(0, 0): F(1)}
    for _ in range(1, N + 1):
        term = mulp(term, h, N)
        if not term:
            break
        r = addp(r, term)
    return {k: v / f0 for k, v in r.items()}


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


# --------------------------- charge parsing and validation ---------------------------
def parse_charges(spec):
    """'l1;l2' string -> (tuple, tuple). Example:
       '-6,3,2,0,0,0,1;0,0,0,1,1,1,-3'
    """
    if isinstance(spec, (tuple, list)) and len(spec) == 2 and \
            all(isinstance(x, (tuple, list)) for x in spec):
        return tuple(int(x) for x in spec[0]), tuple(int(x) for x in spec[1])
    parts = [p.strip() for p in spec.split(";") if p.strip()]
    if len(parts) != 2:
        raise ValueError("two parameters need two charge rows separated by a semicolon; got %d" % len(parts))
    rows = []
    for part in parts:
        toks = [t.strip() for t in part.replace(" ", "").split(",") if t.strip()]
        rows.append(tuple(int(t) for t in toks))
    if len(rows[0]) != len(rows[1]):
        raise ValueError("the two charge rows must have equal length")
    return rows[0], rows[1]


def validate_charges(l1, l2):
    l1, l2 = tuple(l1), tuple(l2)
    if len(l1) != len(l2):
        raise ValueError("charge rows have unequal length")
    if sum(l1) != 0 or sum(l2) != 0:
        raise ValueError("Σ l^(k) != 0 (violates the CY / Calabi–Yau condition)")
    if any(a == 0 and b == 0 for a, b in zip(l1, l2)):
        raise ValueError("a zero column (0,0) exists; not a valid GKZ charge")
    return l1, l2


class FrobeniusModel:
    """general two-parameter Frobenius period model: driven entirely by the HKTY charge matrix."""

    def __init__(self, l1, l2):
        self.l1, self.l2 = validate_charges(l1, l2)
        self.cols = tuple(zip(self.l1, self.l2))          # a_i, i=0..p
        self.p = len(self.cols) - 1
        self.key = "gkzfrob:%s;%s" % (
            ",".join(str(x) for x in self.l1), ",".join(str(x) for x in self.l2))
        npos1 = sum(1 for x in self.l1 if x > 0)
        npos2 = sum(1 for x in self.l2 if x > 0)
        self.label = "GKZ Frobenius (%d+%d pos, p=%d)" % (npos1, npos2, self.p)

    # -- scalars derived from charges --
    def _a0(self, n1, n2):
        a, b = self.cols[0]
        return a * n1 + b * n2            # <a_0, n>

    def coeff(self, n1, n2):
        """c(n1,n2) = Γ(1-<a0,n>) / Π_{i>0} Γ(1+<a_i,n>), nonnegative integer arguments."""
        a0neg = -self._a0(n1, n2)
        if a0neg < 0:
            return F(0)
        num = factorial(a0neg)
        den = 1
        for (a, b) in self.cols[1:]:
            v = a * n1 + b * n2
            if v < 0:
                return F(0)
            den *= factorial(v)
        return F(num, den)

    def A(self, k, n1, n2):
        """the k-th ρ derivative (log coefficient): -l^k_0 H(-<a0,n>) - Σ_{i>0} l^k_i H(<a_i,n>)."""
        a0, b0 = self.cols[0]
        l0 = (a0, b0)[k]
        s = -F(l0) * H(-self._a0(n1, n2))
        for (a, b) in self.cols[1:]:
            lk = (a, b)[k]
            v = a * n1 + b * n2
            if v > 0 and lk != 0:
                s -= F(lk) * H(v)
        return s

    def periods(self, N):
        """return (w0, S1, S2): three bivariate Fraction series keyed by (n1,n2)."""
        w0, s1, s2 = {}, {}, {}
        for n1 in range(N + 1):
            for n2 in range(N + 1 - n1):
                cc = self.coeff(n1, n2)
                if cc == 0:
                    continue
                a1 = self.A(0, n1, n2)
                a2 = self.A(1, n1, n2)
                w0[(n1, n2)] = cc
                if a1:
                    s1[(n1, n2)] = cc * a1
                if a2:
                    s2[(n1, n2)] = cc * a2
        return w0, s1, s2

    def mirror(self, N):
        """mirror map t_k = S_k / w0 (bivariate series)."""
        w0, s1, s2 = self.periods(N)
        iw0 = invp(w0, N)
        return mulp(s1, iw0, N), mulp(s2, iw0, N)

    def as_dict(self, N=5):
        w0, s1, s2 = self.periods(N)
        return {
            "key": self.key, "label": self.label,
            "charge1": list(self.l1), "charge2": list(self.l2),
            "cols": [list(c) for c in self.cols],
            "w0_10": str(w0.get((1, 0), 0)),
            "S1_31": str(s1.get((3, 1), 0)),
            "S2_31": str(s2.get((3, 1), 0)),
            "data_source": "gkz_frobenius (zero family table)",
        }


def get_model(spec):
    l1, l2 = parse_charges(spec)
    return FrobeniusModel(l1, l2)


if __name__ == "__main__":
    x18 = "-6,3,2,0,0,0,1;0,0,0,1,1,1,-3"
    m = get_model(x18)
    print("general Frobenius model:", m.label)
    print(m.as_dict())
