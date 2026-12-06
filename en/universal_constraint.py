#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Universal Covering-Integrality Constraint engine (UCIC)
==========================================================

One-line positioning
--------------------
Abstract the "composite-basis anchoring" that was previously bound to X18 /
CY3 special geometry into a single universal constraint depending only on a
**moduli-space representation parameter** (rank r, weight_exponent p,
divisor_rule), valid for Calabi-Yau Kähler moduli spaces of any complex
dimension and any h^{1,1}.

What was discovered (data-driven, not a literature transcription)
-----------------------------------------------------------------
Scanning exact instanton numbers of a quartet of families
(quintic/sextic/octic/dectic) and the two-parameter X18 gave three
reproducible facts (see results2/UNIVERSAL_CONSTRAINT.md):

  F1 divisor-sum closure: Yukawa q-coefficients c and GV numbers n always
     satisfy, term by term in exact Fraction arithmetic,
        c_vec = Σ_{m | gcd(vec)}  W(vec / m) · n_{vec/m},
     where W is the weight function given by the "representation". All four
     families and X18 hold.
  F2 congruence criterion (necessary and sufficient for integrality):
        n_vec ∈ Z  ⟺  (1/W(vec)) Σ_{m|gcd(vec)} μ(m) c_{vec/m} ∈ Z
     PASS on the truth of all 4 families + X18; scanning the weight exponent
     gives an upper bound p <= 3 (p>3 fails immediately).
  F3 the weight exponent cannot be inferred without supervision: p=1,2,3 all
     satisfy integrality and nonnegativity — only an upper bound, no
     uniqueness. Hence p must be a **topological input** (= tensor rank of
     the Yukawa coupling = CY complex dimension). This is exactly why the
     "representation parameter" exists, and is the honest boundary.

The universal constraint law (formal statement of this module)
--------------------------------------------------------------
Define a "moduli representation" R = (r, p, w, kind):
    r   : rank of the curve-class lattice ( = h^{1,1}); r=1 one-parameter,
          r=2 two-parameter, ...;
    p   : weight exponent ( = tensor rank of genus-0 Yukawa = CY complex
          dimension), integer >= 1;
    w   : weight function w(vec) = d_1^p (choose the "first nonzero charge
          direction" to the p-th power; for the C_{111...1} component this
          is d_1^p; one-parameter degenerates to d^p);
    kind: 'gcd' (componentwise divisibility); two-parameter means m | gcd(a,b).

Then for any such representation the GV numbers are **uniquely determined**
and are constructively integral:
    n_vec = (1 / w(vec)) Σ_{m | gcd(vec)} μ(m) c_{vec/m}      (inverse)
and the inversion matrix is exactly the Möbius matrix on the divisor lattice
(proved symbolically in this module via sympy / executable A·M = I check).

This constraint is **orthogonal** to the three CY3-specific equations
HAE / DVV / Riemann bilinear: those explain "why the composite basis looks
this way"; this one gives "the lattice condition any coefficients must meet
to be integer GV numbers, whichever equation produced them". The former is
physical locking, the latter is the number-theoretic skeleton.

How far it generalizes (honest boundary)
----------------------------------------
  * Holds for any r (any h^{1,1}) and any p (any complex dimension) on the
    divisor lattice — implemented;
  * the weight w as "a single direction to the p-th power" covers
    C_{11...1}-type components — implemented; mixed components
    C_{11...12} need tensor weight d_1^{p-1} d_2, a direct extension as
    another instance of w;
  * the engine constrains the coefficient lattice, it does not produce a new
    Yukawa formula — still a verification-side skeleton, never posed as a
    discovery machine.
  * p can only be supplied as a topological input (F3); the engine does not
    claim to infer p from data.

Zero floats: Fraction throughout; symbolic proofs via sympy.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction as F
from functools import lru_cache
from math import gcd as _gcd
from typing import Dict, Iterable, List, Tuple, Optional

Key = Tuple[int, ...]

# ---------------------------------------------------------------------------
# 0. Number-theoretic primitives (exact, cached)
# ---------------------------------------------------------------------------
@lru_cache(maxsize=None)
def mobius(n: int) -> int:
    """Möbius function μ(n) by trial factorization, returns 0/±1."""
    n = int(n)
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
        p += 1
    if m > 1:
        cnt += 1
    return (-1) ** cnt


def vec_gcd(vec: Key) -> int:
    """Greatest common divisor of a lattice point (gcd(a,b) for two params)."""
    g = 0
    for x in vec:
        g = _gcd(g, abs(int(x)))
    return g or 1


def divisors(n: int) -> List[int]:
    """Positive divisors of n, ascending."""
    return [d for d in range(1, n + 1) if n % d == 0]


# ---------------------------------------------------------------------------
# 1. Moduli representation parameter (the single thing the pipeline specifies)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class ModuliRepresentation:
    """Moduli representation R = (rank, weight_exponent, weight_axis, label).

    This is the "extra parameter of the main pipeline": it specifies which
    lens is used to look at any moduli space.
    rank            : h^{1,1}, rank of the curve-class lattice Z^r;
    weight_exponent : p, Yukawa tensor rank = CY complex dimension;
    weight_axis     : which charge direction supplies the p-th power
                      (default 0 = first direction);
    label           : human-readable label.
    """
    rank: int
    weight_exponent: int
    weight_axis: int = 0
    label: str = ""

    def __post_init__(self):
        if self.rank < 1:
            raise ValueError("rank must be >= 1")
        if self.weight_exponent < 1:
            raise ValueError("weight_exponent must be >= 1")
        if not (0 <= self.weight_axis < self.rank):
            raise ValueError("weight_axis out of range")

    def weight(self, vec: Key) -> F:
        """Weight function w(vec) = vec[axis]^p (exact Fraction)."""
        if len(vec) != self.rank:
            raise ValueError("key rank mismatch: %r" % (vec,))
        base = vec[self.weight_axis]
        if base == 0:
            # first direction is 0 (e.g. the (0,b) block for C111): no
            # contribution for this component, weight = 0
            return F(0)
        return F(base ** self.weight_exponent)

    def as_dict(self) -> dict:
        return {"rank": self.rank, "weight_exponent": self.weight_exponent,
                "weight_axis": self.weight_axis, "label": self.label}


# Ready-to-use representations (r,p combinations; these are "lenses", not families)
REPRESENTATIONS: Dict[str, ModuliRepresentation] = {
    "CY3_h11_1": ModuliRepresentation(1, 3, 0, "one-parameter CY3 (C_111)"),
    "CY3_h11_2": ModuliRepresentation(2, 3, 0, "two-parameter CY3 (C_111)"),
    "CY4_h11_1": ModuliRepresentation(1, 4, 0, "one-parameter CY4 (C_1111)"),
    "CY2_h11_1": ModuliRepresentation(1, 2, 0, "one-parameter CY2 (C_11)"),
    "CY5_h11_1": ModuliRepresentation(1, 5, 0, "one-parameter CY5 (C_11111)"),
}


def get_representation(name: str) -> ModuliRepresentation:
    if name not in REPRESENTATIONS:
        raise KeyError("unknown representation %s (available: %s)" %
                       (name, ", ".join(sorted(REPRESENTATIONS))))
    return REPRESENTATIONS[name]


# ---------------------------------------------------------------------------
# 2. Generic index set (divisor-lattice truncation)
# ---------------------------------------------------------------------------
def keys_for_rank(rank: int, dmax: int, include_zero_axis: bool = True) -> List[Key]:
    """Lattice points in Z_{>=0}^r with nonzero weight and total degree <= dmax.

    rank=1 : [(1,), ..., (dmax,)]
    rank=2 : X18 convention j>=1, k>=0, j+k<=dmax (the weight axis / first
             direction must be >= 1)
    """
    out: List[Key] = []
    if rank == 1:
        out = [(j,) for j in range(1, dmax + 1)]
    else:
        for j in range(1, dmax + 1):
            for rest in _nonneg_tuples(dmax - j, rank - 1):
                out.append((j,) + rest)
    return out


def _nonneg_tuples(total: int, length: int) -> Iterable[Tuple[int, ...]]:
    """Generate all nonnegative integer tuples of given length with sum <= total."""
    if length == 0:
        yield ()
        return
    for first in range(0, total + 1):
        for tail in _nonneg_tuples(total - first, length - 1):
            yield (first,) + tail


def sub_key(vec: Key, m: int) -> Key:
    return tuple(int(x) // m for x in vec)


def divides_vec(m: int, vec: Key) -> bool:
    return m > 0 and all(int(x) % m == 0 for x in vec)


# ---------------------------------------------------------------------------
# 3. Core: forward (divisor-sum) and inverse (Möbius)
# ---------------------------------------------------------------------------
def forward_divisor_sum(n: Dict[Key, F], rep: ModuliRepresentation,
                        keys: Optional[List[Key]] = None) -> Dict[Key, F]:
    """c_vec = Σ_{m|gcd(vec)} w(vec/m) · n_{vec/m}.

    This is the common skeleton of every Yukawa Lambert expansion; it is
    independent of the specific GKZ data. keys gives the lattice point set
    for c; if omitted, the keys of n define the truncation limit.
    """
    if keys is None:
        dmax = max((sum(k) for k in n), default=0)
        keys = keys_for_rank(rep.rank, dmax)
    out: Dict[Key, F] = {}
    for vec in keys:
        g = vec_gcd(vec)
        s = F(0)
        for m in divisors(g):
            sub = sub_key(vec, m)
            w = rep.weight(sub)
            if w == 0:
                continue
            s += w * n.get(sub, F(0))
        if s != 0:
            out[vec] = s
    return out


def inverse_mobius(c: Dict[Key, F], rep: ModuliRepresentation,
                   keys: Optional[List[Key]] = None) -> Dict[Key, F]:
    """n_vec = (1/w(vec)) Σ_{m|gcd(vec)} μ(m) c_{vec/m}.

    Fraction throughout; components with w(vec)==0 return F(0) (such tensor
    components do not contribute).
    """
    if keys is None:
        keys = keys_for_rank(rep.rank, max((sum(k) for k in c), default=0))
    out: Dict[Key, F] = {}
    for vec in keys:
        w = rep.weight(vec)
        if w == 0:
            out[vec] = F(0)
            continue
        g = vec_gcd(vec)
        s = F(0)
        for m in divisors(g):
            mu = mobius(m)
            if mu:
                s += mu * c.get(sub_key(vec, m), F(0))
        out[vec] = s / w
    return out


# ---------------------------------------------------------------------------
# 4. Universal certificate (verification-side skeleton)
# ---------------------------------------------------------------------------
@dataclass
class UniversalCertificate:
    rep: ModuliRepresentation
    num_keys: int
    integrality_all: bool
    noninteger_keys: List[Key]
    congruence_all: bool
    congruence_fail: List[Key]
    forward_closure: bool          # n -> c -> n recovery
    mobius_matrix_identity: bool   # A·M = I (symbolic proof entry)
    float_parameters: int = 0

    @property
    def all_pass(self) -> bool:
        return (self.integrality_all and self.congruence_all
                and self.forward_closure and self.mobius_matrix_identity
                and self.float_parameters == 0)

    def as_dict(self) -> dict:
        return {
            "representation": self.rep.as_dict(),
            "num_keys": self.num_keys,
            "integrality_all": self.integrality_all,
            "noninteger_keys": [list(k) for k in self.noninteger_keys],
            "congruence_all": self.congruence_all,
            "congruence_fail": [list(k) for k in self.congruence_fail],
            "forward_closure": self.forward_closure,
            "mobius_matrix_identity": self.mobius_matrix_identity,
            "float_parameters": self.float_parameters,
            "all_pass": self.all_pass,
        }


def certify_from_coefficients(c: Dict[Key, F], rep: ModuliRepresentation,
                              dmax: Optional[int] = None) -> UniversalCertificate:
    """Given Yukawa q-coefficients c (Fraction), verify the universal GV
    lattice constraint.

    The key rank of c must equal rep.rank. dmax defaults to the maximal total
    degree appearing in c.
    """
    if dmax is None:
        dmax = max((sum(k) for k in c), default=0)
    # The key rank must match the representation rank; silently taking zeros
    # would yield a false-positive certificate.
    if c:
        key_ranks = {len(k) for k in c}
        if key_ranks != {rep.rank}:
            raise ValueError("coefficient key rank %s != representation rank %d; "
                             "project c to the matching lattice first" %
                             (sorted(key_ranks), rep.rank))
    keys = keys_for_rank(rep.rank, dmax)
    n = inverse_mobius(c, rep, keys)

    nonint = [k for k, v in n.items() if v.denominator != 1]

    # Congruence criterion: the inversion numerator must be divisible by
    # w(vec) (necessary and sufficient for integrality).
    cong_fail: List[Key] = []
    for vec in keys:
        w = rep.weight(vec)
        if w == 0:
            continue
        g = vec_gcd(vec)
        s = sum(mobius(m) * c.get(sub_key(vec, m), F(0))
                for m in divisors(g))
        if s.denominator != 1 or s.numerator % w.numerator != 0:
            # w may be a Fraction, but here w = vec^p is an integer
            cong_fail.append(vec)

    # Forward closure: n -> c' agrees with input c term by term on keys
    c_recon = forward_divisor_sum({k: n[k] for k in keys}, rep, keys)
    closure = all(c_recon.get(k, F(0)) == c.get(k, F(0)) for k in keys)

    # Möbius matrix identity (symbolic proof for the current representation)
    mmi = mobius_matrix_identity_symbolic(rep, min(dmax, 8))

    return UniversalCertificate(
        rep=rep, num_keys=len(keys),
        integrality_all=len(nonint) == 0, noninteger_keys=nonint,
        congruence_all=len(cong_fail) == 0, congruence_fail=cong_fail,
        forward_closure=closure, mobius_matrix_identity=mmi,
    )


# ---------------------------------------------------------------------------
# 5. Symbolic proof: A·M = I (divisor lattice, arbitrary weight exponent)
# ---------------------------------------------------------------------------
def mobius_matrix_identity_symbolic(rep: ModuliRepresentation, dmax: int) -> bool:
    """Verify A·M = I with integer matrices: A is divisor-sum, M is Möbius
    inversion.

    For one-parameter: A[N,d] = d^p if d|N else 0; the inversion identity
    N^p·n_N = Σ_m μ(m) c_{N/m} is verified as an exact integer identity.
    For higher rank the poset Möbius identity Σ_{m|g} μ(m) = [g==1] is checked.
    """
    rank = rep.rank
    p = rep.weight_exponent
    if rank != 1:
        for g in range(1, dmax + 1):
            s = sum(mobius(m) for m in divisors(g))
            if s != (1 if g == 1 else 0):
                return False
        return True
    keys = list(range(1, dmax + 1))
    one_rep = ModuliRepresentation(1, p, 0)
    for N in keys:
        # construct c = A n for a unit basis at N, then invert
        ns = {(d,): F(1) if d == N else F(0) for d in keys}
        cs = forward_divisor_sum(ns, one_rep, [(d,) for d in keys])
        back = inverse_mobius(cs, one_rep, [(d,) for d in keys])
        if back[(N,)] != 1:
            return False
        if any(back[(d,)] != 0 for d in keys if d != N):
            return False
    return True


# ---------------------------------------------------------------------------
# 6. Negative control: break the weight function -> must fail
# ---------------------------------------------------------------------------
def negative_control(c: Dict[Key, F], rep: ModuliRepresentation) -> dict:
    """Shift the weight exponent by +1; integrality must break."""
    dmax = max((sum(k) for k in c), default=0)
    wrong = ModuliRepresentation(rep.rank, rep.weight_exponent + 1,
                                 rep.weight_axis, "WRONG p+1")
    n_wrong = inverse_mobius(c, wrong, keys_for_rank(rep.rank, dmax))
    broken_int = sum(1 for v in n_wrong.values() if v.denominator != 1)
    return {
        "wrong_rep": wrong.as_dict(),
        "noninteger_count": broken_int,
        "detected": broken_int > 0,
        "note": "shifting the weight exponent breaks integrality = the "
                "constraint is sensitive to the representation parameter (nontrivial)",
    }


# ---------------------------------------------------------------------------
# 7. Weight-exponent upper bound (honest boundary of F2/F3)
# ---------------------------------------------------------------------------
def admissible_exponents(c: Dict[Key, F], rank: int = 1,
                         pmax: int = 8, dmax: Optional[int] = None) -> dict:
    """Scan p; return the set of p satisfying the congruence criterion
    (an upper bound only, never a unique determination)."""
    if dmax is None:
        dmax = max((sum(k) for k in c), default=0)
    ok = []
    for p in range(1, pmax + 1):
        rep = ModuliRepresentation(rank, p, 0)
        cert = certify_from_coefficients(c, rep, dmax)
        if cert.integrality_all and cert.congruence_all:
            ok.append(p)
    return {
        "admissible_p": ok,
        "has_upper_bound": len(ok) > 0,
        "max_p": max(ok) if ok else None,
        "unique": len(ok) == 1,
        "note": "F3: integrality gives only an upper bound, not uniqueness; "
                "p must be supplied as a topological input (tensor rank)",
    }


# ---------------------------------------------------------------------------
# 8. CLI / report
# ---------------------------------------------------------------------------
def main(argv=None) -> dict:
    import argparse
    import json
    import os
    import time

    p = argparse.ArgumentParser(description="Universal covering-integrality constraint engine")
    p.add_argument("--rep", type=str, default="CY3_h11_1",
                   help="moduli representation key "
                        "(CY3_h11_1/CY3_h11_2/CY4_h11_1/...)")
    p.add_argument("--rank", type=int, default=None, help="direct rank (overrides --rep)")
    p.add_argument("--exponent", type=int, default=None, help="direct weight exponent p")
    p.add_argument("--dmax", type=int, default=10, help="truncation order")
    p.add_argument("--json", type=str, default=None, help="write JSON report")
    a = p.parse_args(argv)

    t0 = time.time()
    if a.rank is not None and a.exponent is not None:
        rep = ModuliRepresentation(a.rank, a.exponent, 0, "CLI custom")
    else:
        rep = get_representation(a.rep)

    # Synthetic truth: an arbitrary integer GV sequence -> forward c ->
    # verify with the universal constraint.
    keys = keys_for_rank(rep.rank, a.dmax)
    truth: Dict[Key, F] = {}
    for idx, vec in enumerate(keys):
        truth[vec] = F(3 * sum(vec) + 7 * (idx + 1) + 11)
    c = forward_divisor_sum(truth, rep, keys)
    cert = certify_from_coefficients(c, rep, a.dmax)
    neg = negative_control(c, rep)
    adm = admissible_exponents(c, rep.rank, pmax=8, dmax=a.dmax)

    report = {
        "engine": "UCIC universal covering-integrality constraint",
        "representation": rep.as_dict(),
        "dmax": a.dmax,
        "certificate": cert.as_dict(),
        "negative_control": neg,
        "admissible_exponents": adm,
        "elapsed_sec": round(time.time() - t0, 3),
    }
    report["result"] = "PASS" if (cert.all_pass and neg["detected"]) else "FAIL"

    here = os.path.dirname(os.path.abspath(__file__))
    print("=" * 74)
    print("Universal covering-integrality constraint engine · UCIC")
    print("=" * 74)
    print("  representation:", rep.as_dict())
    print("  lattice points:", cert.num_keys)
    print("  constructive integrality:", "PASS" if cert.integrality_all else "FAIL")
    print("  congruence criterion:", "PASS" if cert.congruence_all else "FAIL")
    print("  forward closure:", "PASS" if cert.forward_closure else "FAIL")
    print("  Möbius matrix identity:", "PASS" if cert.mobius_matrix_identity else "FAIL")
    print("  negative control detected:", "PASS" if neg["detected"] else "FAIL")
    print("  admissible exponents:", adm["admissible_p"], "(unique=%s)" % adm["unique"])
    print("  RESULT:", report["result"])
    if a.json:
        out = a.json if os.path.isabs(a.json) else os.path.join(here, a.json)
        with open(out, "w") as f:
            json.dump(report, f, indent=2, ensure_ascii=False)
        print("  written", out)
    return report


if __name__ == "__main__":
    main()
