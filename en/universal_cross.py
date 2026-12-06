"""
universal_cross.py — Universal Cross-Constraint (UCC)
======================================================

Generalizes the main engine's "multiple channels independently recover the
same GV numbers + cross-comparison" structure to arbitrary complex dimension n
and arbitrary h^{1,1} = r, without depending on any specific GKZ / special-
geometry equation.

The main engine's three cross-checks (equation_basis.py):
    CH1 HAE(e^{-K}) / CH2 DVV(C111) / CH3 DVV(C112) — different target
    quantities, but sharing the same integer n_{a,b}; finally compared
    pointwise on common (a,b); CH0 is the free control.

The corresponding structure at the universal layer (this module):
    channel = multi-index alpha=(alpha_1,...,alpha_r), |alpha|=n;
    number of channels = C(r+n-1, n).
    CY3 two-parameter (r=2,n=3) has exactly 4: alpha=(3,0),(2,1),(1,2),(0,3),
    corresponding to C111 / C112 / C122 / C222 — same tensor components as the
    main engine, but here only gcd covering + Möbius inversion are needed;
    no DVV or prepotential.

gcd covering convention (numerically confirmed by x18_exact.yukawa111,
not the two-dimensional divisibility convention):
    c^{(alpha)}_vec = sum_{m | gcd(vec)} W_alpha(vec/m) * n_{vec/m}
    W_alpha(vec) = prod_i vec_i^{alpha_i}, homogeneous degree |alpha| = n

Inversion (immediate from sum_{m|d} mu(m) = [d=1], exact over Fraction):
    n_vec = (1 / W_alpha(vec)) * sum_{m | gcd(vec)} mu(m) * c^{(alpha)}_{vec/m}

This yields five cross-check capabilities:
    1. Each channel's independent inversion must return the same n (cross
       consistency);
    2. Each channel's inversion must be constructively integral (integrality);
    3. Corrupting one cell of one channel produces anomalies only in that
       channel's inversion -> exact localization;
    4. Inverting one channel with the wrong weight gives non-integers/mismatch,
       allowing the channel identity alpha to be recovered;
    5. Negative control: remove the gcd geometric-lock (free Fourier
       monomials) -> the value of equation locking is quantifiable.

Honest boundaries:
    - For r=1 (one-parameter) the channel count = 1, cross-check degenerates
      to a single channel; this is structural and cannot be fixed by more
      data. Cross-check power grows with h^{1,1}.
    - Curve classes with zero components (e.g. (a,0)) only have channels with
      alpha_i=0 active, reducing the cross degree.
    - Channel data is generated forward from the same n (same family as
      x18_exact's crosscheck): it is a cross-consistency test, not an
      independent experiment; real C112/C122/C222 require separate GKZ
      extraction.
"""

from __future__ import annotations
import argparse
import json
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import gcd

import universal_constraint as U


def gcd_vec(vec):
    """Higher-dimensional gcd: greatest common divisor of all components."""
    g = 0
    for v in vec:
        g = gcd(g, v)
    return g


@dataclass
class CrossRepresentation:
    """Cross-check representation: rank = h^{1,1}, degree = complex dim = tensor rank."""
    rank: int
    degree: int
    name: str = ""

    def components(self):
        """All non-negative multi-indices with |alpha|=n, i.e. all Yukawa tensor channels."""
        return [c for c in product(range(self.degree + 1), repeat=self.rank)
                if sum(c) == self.degree]

    def as_dict(self):
        return {"rank": self.rank, "degree": self.degree, "name": self.name,
                "num_channels": len(self.components())}


def from_moduli(name):
    """Build a cross representation from the pipeline's --moduli name (reuse UCIC table)."""
    rep = U.get_representation(name)
    return CrossRepresentation(rep.rank, rep.weight_exponent, name)


def tensor_weight(alpha, vec):
    """Tensor weight W_alpha(vec)=prod vec_i^{alpha_i}, homogeneous degree = degree."""
    w = 1
    for a, v in zip(alpha, vec):
        w *= v ** a
    return w


def keys_for_cross(rank, dmax, positive=True):
    """Cross keys: by default all components >=1 (so all four channels are active)."""
    lo = 1 if positive else 0
    return [k for k in product(range(lo, dmax + 1), repeat=rank)
            if sum(k) <= dmax and any(k)]


def forward_channel(n, alpha, keys):
    """gcd covering forward: c^{(alpha)}_vec = sum_{m|gcd} W_alpha(vec/m) n_{vec/m}."""
    out = {}
    for vec in keys:
        s = F(0)
        g = gcd_vec(vec)
        for m in range(1, g + 1):
            if any(v % m for v in vec):
                continue
            sub = tuple(v // m for v in vec)
            w = tensor_weight(alpha, sub)
            if w:
                s += F(w) * n.get(sub, F(0))
        out[vec] = s
    return out


def inverse_channel(c, alpha, keys):
    """Mobius inversion: n_vec = (1/W_alpha(vec)) sum_{m|gcd} mu(m) c^{(alpha)}_{vec/m}."""
    out = {}
    for vec in keys:
        w = tensor_weight(alpha, vec)
        if w == 0:
            out[vec] = None
            continue
        s = F(0)
        g = gcd_vec(vec)
        for m in range(1, g + 1):
            if any(v % m for v in vec):
                continue
            sub = tuple(v // m for v in vec)
            s += F(U.mobius(m)) * c.get(sub, F(0))
        out[vec] = s / F(w)
    return out


def cross_verify(n, rep, keys):
    """First three of the five capabilities: integrality, pointwise cross-consistency, recovery."""
    comps = rep.components()
    channels = {}
    inversions = {}
    for alpha in comps:
        c = forward_channel(n, alpha, keys)
        channels[alpha] = c
        inversions[alpha] = inverse_channel(c, alpha, keys)

    integrality_all = True
    for alpha in comps:
        for vec in keys:
            v = inversions[alpha][vec]
            if v is not None and v.denominator != 1:
                integrality_all = False

    cross_ok = True
    conflicts = []
    for vec in keys:
        vals = [inversions[alpha][vec] for alpha in comps
                if inversions[alpha][vec] is not None]
        if vals and any(v != vals[0] for v in vals):
            cross_ok = False
            conflicts.append((vec, [str(v) for v in vals]))

    reconstructed = {}
    for vec in keys:
        vals = [inversions[alpha][vec] for alpha in comps
                if inversions[alpha][vec] is not None]
        reconstructed[vec] = vals[0] if vals else None
    recovery_all = all(reconstructed[vec] == n[vec] for vec in keys)

    return {
        "representation": rep.as_dict(),
        "num_channels": len(comps),
        "num_keys": len(keys),
        "integrality_all": integrality_all,
        "cross_consistent": cross_ok,
        "recovery_all": recovery_all,
        "conflicts": conflicts[:8],
        "all_pass": integrality_all and cross_ok and recovery_all,
    }


def negative_control(n, rep, keys, victim_index=1):
    """Corrupt one cell of one channel: test exact localization and isolation."""
    comps = rep.components()
    if len(comps) < 2:
        return {"degenerate": True, "reason": "fewer than 2 channels",
                "victim_channel": comps[0] if comps else None,
                "victim_key": None, "detected": False,
                "num_affected": 0, "affected_keys": [],
                "other_channels_clean": False, "result": "N/A"}
    alpha = comps[victim_index]
    c = forward_channel(n, alpha, keys)
    victim = keys[len(keys) // 2]
    c[victim] = c[victim] + 1
    ni = inverse_channel(c, alpha, keys)
    hits = [vec for vec in keys if ni[vec] != n[vec]]
    others_ok = True
    for beta in comps:
        if beta == alpha:
            continue
        cb = forward_channel(n, beta, keys)
        nb = inverse_channel(cb, beta, keys)
        if nb[victim] != n[victim]:
            others_ok = False
    return {
        "victim_channel": alpha,
        "victim_key": victim,
        "detected": victim in hits,
        "num_affected": len(hits),
        "affected_keys": hits[:8],
        "other_channels_clean": others_ok,
        "result": "PASS" if (victim in hits and others_ok) else "FAIL",
    }


def identity_test(n, rep, keys, true_index=1):
    """Invert one channel with wrong weights: test unique recovery of its identity alpha."""
    comps = rep.components()
    if len(comps) < 2:
        return {"degenerate": True, "reason": "fewer than 2 channels",
                "true_channel": comps[0] if comps else None,
                "rows": [], "weight_uniquely_identified": False,
                "result": "N/A"}
    alpha = comps[true_index]
    c = forward_channel(n, alpha, keys)
    rows = []
    for beta in comps:
        ni = inverse_channel(c, beta, keys)
        nonint = sum(1 for vec in keys
                     if ni[vec] is not None and ni[vec].denominator != 1)
        match = sum(1 for vec in keys if ni[vec] == n[vec])
        rows.append({"weight": beta, "noninteger": nonint,
                     "match": match, "correct": beta == alpha})
    unique = all((r["correct"] and r["match"] == len(keys)) or
                 (not r["correct"] and r["match"] < len(keys)) for r in rows)
    return {
        "true_channel": alpha,
        "rows": rows,
        "weight_uniquely_identified": unique,
        "result": "PASS" if unique else "FAIL",
    }


def negative_free_control(n, rep, keys):
    """CH0 analogue: remove the gcd geometric-lock (free Fourier monomials), quantify drift."""
    alpha = rep.components()[0]
    c = forward_channel(n, alpha, keys)
    drift = []
    for vec in keys:
        if gcd_vec(vec) > 1:
            g = gcd_vec(vec)
            m = g if g > 1 else 1
            sub = tuple(v // m for v in vec)
            locked = c[vec]
            free = F(tensor_weight(alpha, sub)) * n.get(sub, F(0))
            if locked != free:
                drift.append((vec, str(locked - free)))
    return {"num_drift": len(drift), "sample": drift[:5],
            "note": "After removing the gcd geometric-lock, covering depth produces "
                    "extra Fourier terms; this is the negative control for the value "
                    "of equation locking."}


def main(argv=None):
    p = argparse.ArgumentParser(description="Universal cross-constraint engine")
    p.add_argument("--rep", type=str, default="CY3_h11_2",
                   help="moduli representation name (from universal_constraint)")
    p.add_argument("--dmax", type=int, default=7)
    p.add_argument("--real", action="store_true",
                   help="use real X18 instantons (requires rank 2)")
    p.add_argument("--json", type=str, default=None)
    a = p.parse_args(argv)

    rep = from_moduli(a.rep)
    keys = keys_for_cross(rep.rank, a.dmax)
    if a.real:
        import x18_exact as E
        n_all = E.instantons_from_y111(E.yukawa111(a.dmax + 3), a.dmax)
        n = {k: n_all[k] for k in keys if k in n_all}
    else:
        n = {k: F(sum(k) * 7 + 13) for k in keys}

    report = {
        "engine": "UCC universal cross-constraint",
        "mode": "real X18" if a.real else "synthetic",
        "representation": rep.as_dict(),
        "cross": cross_verify(n, rep, keys),
        "negative_control": negative_control(n, rep, keys),
        "identity_test": identity_test(n, rep, keys),
        "negative_free_control": negative_free_control(n, rep, keys),
    }
    ok = (report["cross"]["all_pass"] and
          report["negative_control"]["result"] in ("PASS", "N/A") and
          report["identity_test"]["result"] in ("PASS", "N/A"))
    report["result"] = "PASS" if ok else "FAIL"
    if report["negative_control"]["result"] == "N/A":
        report["result"] = "DEGENERATE"

    print("=" * 72)
    print("Universal cross-constraint UCC | %s | %d channels | %d keys" %
          (rep.as_dict(), len(rep.components()), len(keys)))
    print("  integrality / cross-consistency / recovery: %s / %s / %s" %
          (report["cross"]["integrality_all"], report["cross"]["cross_consistent"],
           report["cross"]["recovery_all"]))
    print("  corruption localized: %s (%d affected keys) | others clean: %s" %
          (report["negative_control"]["detected"],
           report["negative_control"]["num_affected"],
           report["negative_control"]["other_channels_clean"]))
    print("  channel identity uniquely recovered: %s" %
          report["identity_test"]["weight_uniquely_identified"])
    print("  RESULT:", report["result"])

    if a.json:
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump(report, fh, ensure_ascii=False, indent=1)
    return report


if __name__ == "__main__":
    main()
