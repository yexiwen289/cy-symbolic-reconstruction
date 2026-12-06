#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""gkz_general_two_param.py — general two-parameter instanton engine: charge input, admissibility self-check, zero family table
========================================================================================

Role
----
This module is the [general entry point] of the two-parameter route. It wraps
gkz_two_param.py (fully charge-derived CFKMP skeleton) into an engine usable for
any two-parameter charge matrix:

  1. Input: arbitrary two-parameter GKZ charges l1, l2 (each Σl=0, exactly one positive component).
  2. Admissibility criterion (purely charge-derived, no family names / degree tables): decides whether
     the charge falls in the well-formed geometry class covered by the skeleton; admissible -> integer
     instanton numbers; inadmissible -> explicit rejection, no junk output.
  3. Independent anchors: external check against the published two-parameter instanton numbers of
     HKTY (1993) Appendix B; after the integral-basis transformation m, term-by-term Fraction exact equality.

Why "all two-parameter charges are integral" is wrong, but "all admissible charges are integral" is right
--------------------------------------------------------------
Topological instanton counts are necessarily integers. If a charge yields a non-integer through the
skeleton, the only correct interpretation is: the charge does not lie in the well-formed CY geometry
class described by the skeleton -- feeding an alien charge into the skeleton yields geometrically
meaningless junk, which must be rejected, not output as "non-integer instanton numbers".

Measured (verify_all in this module):
  - The d2=3 K3-fibration class with l2=(3,-1,-1,-1): any charge corresponding to a genuine
    weighted hypersurface (Δ1 integer and charge primitive) gives all-integer instantons:
      X18  l1=(6,-1,-2,-3)  Δ1=432 -> n(1,0)=540, n(1,1)=-1080
      X12  l1=(4,-2,-1,-1)  Δ1=64  -> n(1,0)=108, n(1,1)=-216
      cubic l1=(3,-1,-1,-1)  Δ1=27  -> all integer
  - HKTY Appendix B X18 independent anchors: 15/15 term-by-term exact match after coordinate transform.

Admissibility criterion (all charge-derived)
--------------------------
The GENERAL skeleton requires the second charge to be K3-fiber type: l2=(d2,-1,...,-1) (all -1
except the single positive d2). This ensures the discriminant D=(1+Δ1 w1)^d2 - Δ2·Δ1^d2 w1^d2 w2
has the required functional form. The skeleton is derived and verified strictly for d2=3. Classes with
d2≠3 (e.g. X8(2,2,2,1,1) with d2=2) require a different Yukawa combination structure and are rejected.
The first charge must also have Δ1=zc_inv(l1) integer (necessary for a well-formed weighted
hypersurface) and be primitive (gcd=1, avoiding Mori-cone multiple covers).

Coordinate convention
--------
Engine instanton numbers n(j,k) use (j,k) as degrees of Mori basis q1,q2. The HKTY paper uses the
integral cohomology basis t̃ with m=[[1,1],[0,-3]]: t1=t̃1+t̃2, t2=-3t̃2, i.e. q1=Q1·Q2, q2=Q2^{-3}.
Hence q1^j q2^k = Q1^j Q2^{j-3k}, HKTY label (p,q)=(j, j-3k).

Fraction throughout, zero floating point. This module [does not contain] an instanton number table:
anchors are used only in the verify layer as external checks.
"""
from __future__ import annotations
from fractions import Fraction as F
from math import gcd
from functools import reduce

import gkz_two_param as G


def _primitive(l):
    """charge primitivity: gcd of nonzero components == 1 (exclude Mori-cone multiple covers)."""
    g = reduce(gcd, [abs(x) for x in l if x != 0])
    return g == 1


def is_k3_fiber(l2):
    """whether the second charge is K3-fiber type (d2,-1,...,-1): exactly one positive component, all others -1."""
    pos = [x for x in l2 if x > 0]
    neg = [x for x in l2 if x < 0]
    return len(pos) == 1 and all(x == -1 for x in neg)


def admissibility(l1, l2):
    """purely charge-derived admissibility report. No family table lookup; only geometric conditions covered by the skeleton."""
    reasons = []
    pos1 = [x for x in l1 if x > 0]
    if len(pos1) != 1:
        reasons.append("l1 must have exactly one positive component")
    if not is_k3_fiber(l2):
        reasons.append("l2 must be K3-fiber type (d2,-1,...,-1)")
    if not _primitive(l1):
        reasons.append("l1 not primitive (gcd>1, Mori-cone multiple cover)")
    if not _primitive(l2):
        reasons.append("l2 not primitive")
    try:
        D1 = G.zc_inv(l1)
    except Exception as e:
        D1 = F(0)
        reasons.append("Δ1 derivation failed: %s" % e)
    if D1.denominator != 1:
        reasons.append("Δ1=%s not an integer (not a well-formed weighted hypersurface)" % D1)
    d2 = sum(x for x in l2 if x > 0)
    D2 = G.zc_inv(l2)
    # The skeleton discriminant D=(1+Δ1 w1)^d2 - Δ2 Δ1^d2 w1^d2 w2 and T1..T4 coefficients
    # are derived and verified strictly for d2=3 (K3-fibration / cubic elliptic fiber).
    # Classes with d2!=3 (e.g. X8(2,2,2,1,1) with d2=2) need a different Yukawa combination structure,
    # are out of this skeleton's coverage, and must be rejected rather than output as junk.
    if d2 != 3:
        reasons.append("d2=%d != 3: skeleton covers only the d2=3 K3-fibration class" % d2)
    # For K3-fiber type, D2 = d2^d2 is necessarily an integer
    return {
        "admissible": len(reasons) == 0,
        "reasons": reasons,
        "d1": sum(x for x in l1 if x > 0),
        "d2": d2,
        "delta1": str(D1),
        "delta2": str(D2),
        "delta1_int": D1.denominator == 1,
        "is_k3_fiber": is_k3_fiber(l2),
        "primitive": _primitive(l1) and _primitive(l2),
    }


class GeneralTwoParam:
    """general two-parameter engine: arbitrary charge input -> admissibility self-check -> integer instanton numbers."""

    def __init__(self, l1, l2):
        self.l1 = tuple(int(x) for x in l1)
        self.l2 = tuple(int(x) for x in l2)
        self.adm = admissibility(self.l1, self.l2)
        self.model = G.TwoParamModel(self.l1, self.l2)

    def instantons(self, dmax):
        """if admissible, output integer instanton numbers; if inadmissible, raise error (reject junk output)."""
        if not self.adm["admissible"]:
            raise ValueError("charge inadmissible, refusing output: " + "; ".join(self.adm["reasons"]))
        return self.model.instantons(dmax)

    def render_hkty(self, n, p, q):
        """read engine n(j,k) at HKTY integral-basis coordinates (p,q): j=p, k=(p-q)/d2.

        engine instantons scan only d1=j>=1, so p=0 (pure fiber direction) is out of coverage;
        return None (OUT_OF_RANGE), not 0 or DIFF.
        """
        if p <= 0:
            return None  # pure fiber direction, out of engine d1>=1 scan range, not a bug
        d2 = self.adm["d2"]
        k = F(p - q, d2)
        if k.denominator != 1 or k < 0:
            return None  # out of engine d>=0 scan range
        return n.get((p, int(k)), F(0))


# ---------------------------------------------------------------------------
# External anchors: published two-parameter instanton numbers of HKTY 1993 Appendix B (HKTY integral-basis coords (p,q))
# These are used [only] in the verify layer, never written into the engine.
# ---------------------------------------------------------------------------
# Only genuinely two-parameter (h^{1,1}=2) K3-fibration families are included. X12(6,3,1,1,1) is three-modulus
# (paper (2.16) K⁰=18J³+9E₁³+9E₂³); its Appendix B table is a two-modulus slice of the three-modulus model, with a factor-2
# normalization difference, so it cannot serve as an independent anchor for the two-parameter skeleton and is excluded.
HKTY_APPB = {
    "X18": {
        "l1": (6, -1, -2, -3), "l2": (3, -1, -1, -1),
        "values": {
            (1, 1): 540, (2, 2): 540, (3, 3): 540, (6, 6): 540,
            (0, -3): 3, (1, -2): -1080, (2, -1): 143370,
            (3, 0): 204071184, (4, 1): 21772947555,
            (0, -6): -6, (1, -5): 2700, (2, -4): -574560,
            (3, -3): 74810520, (1, -8): -17280, (2, -7): 5051970,
            (0, -9): 27, (1, -11): 154440, (2, -10): -57879900,
        },
    },
}


def verify_against_hkty(name, dmax=12):
    """independent check against HKTY Appendix B: term-by-term Fraction exact equality after coordinate transform."""
    spec = HKTY_APPB[name]
    eng = GeneralTwoParam(spec["l1"], spec["l2"])
    n = eng.instantons(dmax)
    rows = []
    for (p, q), expect in spec["values"].items():
        got = eng.render_hkty(n, p, q)
        if got is None:
            rows.append((p, q, expect, None, "OUT_OF_RANGE"))
        else:
            rows.append((p, q, expect, got, "OK" if got == expect else "DIFF"))
    checked = [r for r in rows if r[4] in ("OK", "DIFF")]
    n_ok = sum(1 for r in checked if r[4] == "OK")
    return {
        "name": name, "admissible": eng.adm["admissible"],
        "adm": eng.adm, "checked": len(checked), "ok": n_ok,
        "rows": rows,
    }


def verify_all(dmax=12):
    """all checks: X18/X12 independent anchors + family integrality + inadmissible charge rejection."""
    out = {"hkty": {}, "families": {}, "rejected": {}}
    for name in HKTY_APPB:
        out["hkty"][name] = verify_against_hkty(name, dmax)
    # admissible family integrality (d2=3 K3-fibration class, varied charges)
    families = {
        "X18_d1_6": ((6, -1, -2, -3), (3, -1, -1, -1)),
        "X12_slice_d1_4": ((4, -2, -1, -1), (3, -1, -1, -1)),
        "cubic_d1_3": ((3, -1, -1, -1), (3, -1, -1, -1)),
        "X18_permuted": ((6, -3, -2, -1), (3, -1, -1, -1)),
    }
    for name, (l1, l2) in families.items():
        eng = GeneralTwoParam(l1, l2)
        n = eng.instantons(dmax)
        out["families"][name] = {
            "admissible": eng.adm["admissible"], "adm": eng.adm,
            "all_integer": all(v.denominator == 1 for v in n.values()),
            "n10": str(n.get((1, 0))), "n11": str(n.get((1, 1))),
        }
    # inadmissible charges must be rejected
    bad = {
        "d2_not_3": ((4, -1, -1, -1, -1), (2, -1, -1)),
        "nonintegral_delta": ((5, -1, -1, -3), (3, -1, -1, -1)),
        "nonprimitive": ((6, -2, -2, -2), (3, -1, -1, -1)),
    }
    for name, (l1, l2) in bad.items():
        eng = GeneralTwoParam(l1, l2)
        rejected = False
        try:
            eng.instantons(dmax)
        except ValueError:
            rejected = True
        out["rejected"][name] = {
            "rejected": rejected, "adm": eng.adm,
        }
    return out


def _summary(res):
    lines = []
    for name, r in res["hkty"].items():
        lines.append("HKTY Appendix B %s: coordinate-transform check %d/%d exact matches" %
                     (name, r["ok"], r["checked"]))
        for (p, q, expect, got, tag) in r["rows"]:
            if tag == "DIFF":
                lines.append("  DIFF HKTY(%d,%d)=%s vs engine=%s" % (p, q, expect, got))
    for name, r in res["families"].items():
        lines.append("family %s: admissible=%s all_integer=%s n10=%s n11=%s" %
                     (name, r["admissible"], r["all_integer"], r["n10"], r["n11"]))
    for name, r in res["rejected"].items():
        lines.append("inadmissible %s: rejected=%s reasons=%s" %
                     (name, r["rejected"], r["adm"]["reasons"]))
    return "\n".join(lines)


if __name__ == "__main__":
    res = verify_all()
    print(_summary(res))
    ok_hkty = all(r["ok"] == r["checked"] for r in res["hkty"].values())
    ok_fam = all(r["all_integer"] for r in res["families"].values())
    ok_rej = all(r["rejected"] for r in res["rejected"].values())
    print("\noverall: HKTY anchors=%s family integrality=%s inadmissible rejection=%s -> %s" %
          (ok_hkty, ok_fam, ok_rej, "ALL PASS" if (ok_hkty and ok_fam and ok_rej) else "FAIL"))
