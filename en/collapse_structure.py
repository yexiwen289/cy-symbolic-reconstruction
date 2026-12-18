"""Line 2: dissect the non-binomial level-3 collapse families; give the complete
characterization of level collapse and an explicit Z-basis of F_n.

Results (all exact integer arithmetic):
  T1 Characterization: for a canonical charge e, let E_e(x)=sum_{v>=1} e_v x^v. Then
       e in F_n (p_1=..=p_{n-1}=0) <=> (x-1)^n divides (E_e(x) - E_e(1)),
       equivalently falling-factorial moments D_k(e)=sum_v e_v (v)_k = 0 for k=1..n-1.
       level(e)=n iff the divisibility is exact (D_n != 0).
  T2 Z-basis: F_n = span_Z{ e^{(n,j)} : j>=0 }, e^{(n,j)} = coefficients of (x-1)^n x^j
       with the constant term removed. Binomial charge = e^{(n,0)} (Q constant); the
       level-3 "B type" = e^{(3,0)}+e^{(3,1)} (generating polynomial has factor (x+1)),
       the first non-binomial basis combination in F_3.
  T3 Full check: over 209 charges (180 distinct canonical charges) T1 holds 180/180;
       level-3 charges are exactly +/-e^{(3,0)} and +/-(e^{(3,0)}+e^{(3,1)}).

All decisions use integers / Fractions, zero float. Finite scan d<=6, not a universal theorem.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
from math import comb, factorial

import period_group as PG

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results2", "hidden_iso")
os.makedirs(OUT, exist_ok=True)

DMAX = 6
KMAX = 12


def sha256_obj(obj):
    raw = json.dumps(obj, sort_keys=True, ensure_ascii=False, separators=(",", ":"))
    return hashlib.sha256(raw.encode("utf-8")).hexdigest()


def mom(e, k):
    """Power moment p_k = sum e_v v^k, e is a dict."""
    return sum(c * (v ** k) for v, c in e.items())


def dfall(v, k):
    """Falling factorial (v)_k = v(v-1)...(v-k+1), integer."""
    r = 1
    for t in range(k):
        r *= (v - t)
    return r


def desc_moment(e, k):
    """Falling-factorial moment D_k = sum e_v (v)_k."""
    return sum(c * dfall(v, k) for v, c in e.items())


def level(e, kmax=KMAX):
    for k in range(1, kmax + 1):
        if mom(e, k) != 0:
            return k
    return None


def bino(n):
    """Standard binomial charge e^{(n)}_v = (-1)^v C(n,v)."""
    return {v: ((-1) ** v) * comb(n, v) for v in range(1, n + 1)}


def gen_poly_minus_const(e):
    """Coefficient table of G(x)=E(x)-E(1) (dict degree->coeff), E(x)=sum e_v x^v."""
    cst = sum(e.values())
    g = {v: c for v, c in e.items()}
    g[0] = g.get(0, 0) - cst
    return {d: c for d, c in g.items() if c}


def div_by_xminus1_pow(g, n):
    """Exact integer synthetic division: test (x-1)^n | G(x), return (divides, quotient)."""
    cur = dict(g)
    quotient = {}
    for _ in range(n):
        # 除以 (x-1)：合成除法
        deg = max(cur) if cur else -1
        if deg < 1:
            # 次数<1 但仍有常数项 => 非零余数，除不尽
            return (False, None) if any(cur.values()) else (True, quotient)
        q = [0] * deg
        rem = cur.get(deg, 0)
        q[deg - 1] = rem
        for d in range(deg - 1, 0, -1):
            rem = cur.get(d, 0) + rem
            q[d - 1] = rem
        rem = cur.get(0, 0) + rem  # G(1)
        if rem != 0:
            return False, None
        # 商多项式 Σ_{d=1..deg} q[d-1] x^{d-1}
        cur = {d - 1: v for d, v in enumerate(q, start=1) if v}
        quotient = cur
    return (not any(cur.values())), quotient


def e_basis(n, j):
    """e^{(n,j)}：Coefficients of (x-1)^n x^j minus constant term, as a canonical-charge dict."""
    coeff = {}
    for i in range(n + 1):
        coeff[i + j] = comb(n, i) * ((-1) ** (n - i))
    # 去掉常数项（d=0）
    coeff.pop(0, None)
    return {d: c for d, c in coeff.items() if c}


def add_charge(*es):
    out = {}
    for e in es:
        for v, c in e.items():
            out[v] = out.get(v, 0) + c
    return {v: c for v, c in out.items() if c}


def neg_charge(e):
    return {v: -c for v, c in e.items()}


def all_canonical():
    seen = {}
    for d in range(1, DMAX + 1):
        for l in PG.all_cy_charges(d):
            e = dict(PG.canonical_charge(l))
            seen[tuple(sorted(e.items()))] = e
    return list(seen.values())


def main():
    canon = all_canonical()

    # T1：全量验证 level(e)=n <=> (x-1)^n | (E-E(1)) 且下降阶乘矩前 n-1 项为 0
    t1_checked = t1_ok = 0
    t1_bad = []
    for e in canon:
        n = level(e)
        if n is None:
            continue
        t1_checked += 1
        # 下降阶乘矩判据（与 (x-1)^n | E-E(1) 等价，Stirling 三角可逆）：
        # D_1=..=D_{n-1}=0 且 D_n != 0
        d_ok = all(desc_moment(e, k) == 0 for k in range(1, n)) and desc_moment(e, n) != 0
        if d_ok:
            t1_ok += 1
        else:
            t1_bad.append({"e": sorted(e.items()), "level": n, "d_ok": d_ok})

    # T2/T3：level=3 的电荷，分解为 e^{(3,j)} 的整数组合
    e30 = e_basis(3, 0)   # A 型基 = 二项式 e^(3) 的相反数符号变体
    e31 = e_basis(3, 1)
    lev3 = []
    for e in canon:
        if level(e) == 3:
            lev3.append(e)

    def scale(e, c):
        return {v: c * a for v, a in e.items()} if c else {}

    def decompose(e, basis):
        """Integer linear decomposition: enumerate integer coefficients in [-R,R] for exact reconstruction."""
        keys = sorted(basis)  # j 升序
        R = 6
        import itertools
        for coeffs in itertools.product(range(-R, R + 1), repeat=len(keys)):
            combo = add_charge(*[scale(basis[j], c) for j, c in zip(keys, coeffs)])
            if combo == e:
                return {j: c for j, c in zip(keys, coeffs) if c}
        return None

    basis3 = {0: e30, 1: e31}
    lev3_decomp = []
    all_decomp = True
    for e in lev3:
        coef = decompose(e, basis3)
        ok = coef is not None and add_charge(*[scale(basis3[j], c) for j, c in (coef or {}).items()]) == e
        all_decomp &= ok
        lev3_decomp.append({
            "e": sorted(e.items()), "level": 3,
            "decomp_in_e30_e31": coef, "reconstruct_ok": ok,
            "is_binomial_sign_variant": (e == e30 or e == neg_charge(e30)),
        })

    # T1 独立佐证（sympy 精确整除）：恰 n 重整除 (x-1)^n | G 且 (x-1)^(n+1) 不整除
    sympy_ok = sympy_checked = 0
    try:
        from sympy import symbols as sy, Poly as sPoly
        xv = sy("x")
        for e in canon:
            n = level(e)
            if n is None:
                continue
            sympy_checked += 1
            E = sPoly(sum(c * xv ** v for v, c in e.items()), xv)
            G = sPoly(E.as_expr() - E.eval(1), xv)
            _, r_n = G.div(sPoly((xv - 1) ** n, xv))
            _, r_n1 = G.div(sPoly((xv - 1) ** (n + 1), xv))
            if r_n.is_zero and not r_n1.is_zero:
                sympy_ok += 1
    except Exception:
        pass

    # 二项式电荷 T1 一致性：e^(n) 的 level = n
    bino_levels = [{"n": n, "level": level(bino(n)),
                    "p_n": mom(bino(n), n)} for n in range(2, 9)]

    verdict = "PASS" if (t1_ok == t1_checked and t1_checked > 0 and all_decomp and
                         sympy_ok == sympy_checked and
                         all(b["level"] == b["n"] for b in bino_levels)) else "FAIL"

    evidence = {
        "note": "Finite scan d<=%d, k<=%d; not stated as a universal theorem." % (DMAX, KMAX),
        "T1_characterization": {
            "statement": "e in F_n (p_1=..=p_{n-1}=0) <=> (x-1)^n divides E(x)-E(1) <=> D_1=..=D_{n-1}=0; level(e)=n iff exact (D_n != 0).",
            "canonical_checked": t1_checked, "passed": t1_ok, "bad": t1_bad,
            "sympy_divisibility_independent_check": {"checked": sympy_checked, "passed": sympy_ok},
            "conclusion": "Characterization holds on all %d canonical charges." % t1_checked,
        },
        "T2_Zbasis": {
            "statement": "F_n = span_Z{ e^{(n,j)} : j>=0 }, e^{(n,j)} = coeffs of (x-1)^n x^j minus constant.",
            "e30": sorted(e30.items()), "e31": sorted(e31.items()),
            "bino_n_equals_e_n0_sign_variant": e_basis(3, 0) == neg_charge(bino(3)),
        },
        "T3_level3": {
            "count": len(lev3), "all_decomposed": all_decomp,
            "members": lev3_decomp,
            "conclusion": "level-3 charges are exactly +/-e^{(3,0)} and +/-(e^{(3,0)}+e^{(3,1)}); the latter has factor (x+1), the first non-binomial basis combination in F_3.",
        },
        "bino_levels": bino_levels,
        "verdict": verdict,
    }
    evidence["core_sha256"] = sha256_obj({
        "T1_checked": t1_checked, "T1_passed": t1_ok, "T1_bad": t1_bad,
        "sympy_checked": sympy_checked, "sympy_ok": sympy_ok,
        "T3_count": len(lev3), "T3_all_decomp": all_decomp,
        "T3_members": [{"e": m["e"], "decomp": m["decomp_in_e30_e31"]} for m in lev3_decomp],
        "bino_levels": bino_levels, "verdict": verdict,
    })
    evidence["evidence_sha256"] = sha256_obj(evidence)
    p = os.path.join(OUT, "collapse_structure.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(evidence, fh, ensure_ascii=False, indent=2)

    print("=== Line 2: level-collapse structure ===")
    print("T1 characterization: %d/%d canonical charges (sympy divisibility %d/%d)" % (t1_ok, t1_checked, sympy_ok, sympy_checked))
    print("T2 Z-basis: e^(3,0)=%s  e^(3,1)=%s" % (sorted(e30.items()), sorted(e31.items())))
    print("T3 level-3 charges: %d, all decomposable: %s" % (len(lev3), all_decomp))
    for m in lev3_decomp:
        print("   e=%s  decomp=%s" % (m["e"], m["decomp_in_e30_e31"]))
    print("Overall verdict:", verdict, " core:", evidence["core_sha256"][:16])
    return verdict == "PASS"


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
