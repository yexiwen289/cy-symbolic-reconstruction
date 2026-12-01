"""
x18_fast.py — Modular-arithmetic acceleration of the X18 formal power-series engine.
================================================================================
Path 1 + Path 2 of the reconstruction task:

  * sparse dict[(i,j)] -> coefficient, total degree i+j <= N is truncated after
    every addition/multiplication (no dense matrices, no dead high-order terms);
  * the whole Yukawa pipeline is evaluated in F_p for several ~1e9 primes, then
    the integer coefficients are recovered by CRT;
  * the final Moebius inversion and integrality certificate use Python Fraction,
    so the delivered instanton numbers are exact integers, never floats.

The algebraic identities and rationalized T1..T4 coefficients are the same as
in x18_exact.py (machine-checkable in x18_symbolic_proof.py).

Usage:
  python x18_fast.py 15            # dmax=15, N=18, exact Fraction certificate
  python x18_fast.py 15 --selfcheck 14   # also cross-check against x18_exact
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, gcd

import x18_exact as EX

# ---------------------------------------------------------------------------
# Rings: modular field and a nonnegative integer majorant
# ---------------------------------------------------------------------------

class ModRing:
    """Finite field F_p. Coefficients are Python ints in [0, p)."""
    uses_newton_inv = True

    def __init__(self, p: int):
        self.p = p

    def coerce(self, fr) -> int:
        fr = F(fr)
        return (fr.numerator % self.p) * pow(fr.denominator % self.p, -1, self.p) % self.p

    def invc(self, c: int) -> int:
        return pow(c % self.p, -1, self.p)

    def expdiv(self, n: int) -> int:
        # exp(f) = sum f^n / n!, and term is f^n after n iterations.
        from math import factorial
        return pow(factorial(n) % self.p, -1, self.p)

    def reduce(self, c):
        return c % self.p

    @staticmethod
    def is_zero(c) -> bool:
        return c == 0


class MajorRing:
    """Nonnegative integer upper bounds: |coefficient| <= bound, no cancellation.
    Every rational input is replaced by ceil(|q|), every 1/n! by 1.
    This gives a rigorous coefficientwise majorant for the whole pipeline.
    """
    uses_newton_inv = False   # Newton (2-fg) is NOT monotone; use geometric series

    def __init__(self):
        self.p = None

    def coerce(self, fr) -> int:
        fr = F(fr)
        return -(-abs(fr.numerator) // fr.denominator)

    def invc(self, c: int) -> int:
        assert c != 0
        return -(-1 // abs(c)) if abs(c) > 1 else 1

    def expdiv(self, n: int) -> int:
        return 1

    @staticmethod
    def reduce(c):
        return c

    @staticmethod
    def is_zero(c) -> bool:
        return c == 0


# ---------------------------------------------------------------------------
# Sparse truncated bivariate series, ring-agnostic
# ---------------------------------------------------------------------------

def trim(f, N):
    return {k: v for k, v in f.items() if k[0] + k[1] <= N and v != 0}


def addp(f, g, N, R):
    o = dict(f)
    for k, v in g.items():
        if k[0] + k[1] > N:
            continue
        o[k] = R.reduce(o.get(k, 0) + v)
        if R.is_zero(o[k]):
            del o[k]
    return o


def scalep(f, c, R):
    c = R.reduce(c)
    if R.is_zero(c):
        return {}
    return {k: R.reduce(v * c) for k, v in f.items() if v != 0}


def mulp(f, g, N, R):
    fi = [(i, j, a) for (i, j), a in f.items() if a]
    gi = [(k, l, b) for (k, l), b in g.items() if b]
    o = {}
    for i, j, a in fi:
        for k, l, b in gi:
            if i + k + j + l > N:
                continue
            key = (i + k, j + l)
            o[key] = R.reduce(o.get(key, 0) + a * b)
    return {k: v for k, v in o.items() if v != 0}


def powp(f, n, N, R):
    r = {(0, 0): 1}
    for _ in range(n):
        r = mulp(r, f, N, R)
        if not r:
            break
    return r


def geom_sum(f, N, R):
    """Σ_{n=0}^{N} f^n truncated to total degree N, by divide and conquer.

    With T(M) = Σ_{n=0}^{M-1} f^n (M terms):
        T(2h)   = T(h)·(1 + f^h)
        T(2h+1) = T(2h) + f^(2h)
    so T(N+1) needs only O(log^2 N) multiplications instead of O(N).
    Truncation is a ring homomorphism, hence this equals the sequential
    truncated sum coefficient by coefficient.
    """
    memo = {0: {}, 1: {(0, 0): R.reduce(1)}}

    def T(M):
        if M in memo:
            return memo[M]
        h = M // 2
        g = T(h)
        fh = powp(f, h, N, R)
        one_plus = addp({(0, 0): R.reduce(1)}, fh, N, R)
        even = mulp(g, one_plus, N, R)
        if M % 2 == 0:
            res = even
        else:
            res = addp(even, powp(f, M - 1, N, R), N, R)
        memo[M] = res
        return res

    return T(N + 1)


def invp(f, N, R):
    """Newton inversion g <- g(2-fg): O(log N) multiplications instead of N."""
    f0 = f.get((0, 0), 0)
    assert f0 != 0, "invp: zero constant term"
    if not getattr(R, 'uses_newton_inv', False):
        # Majorant ring: geometric series keeps every coefficient nonnegative.
        h = {k: v * R.invc(f0) for k, v in f.items() if k != (0, 0) and v}
        r, term = {(0, 0): 1}, {(0, 0): 1}
        for _ in range(1, N + 1):
            term = mulp(term, h, N, R)
            if not term:
                break
            r = addp(r, term, N, R)
        return scalep(r, R.invc(f0), R)
    g = {(0, 0): R.invc(f0)}
    for _ in range(max(2, N.bit_length() + 1)):
        fg = mulp(f, g, N, R)
        two_minus_fg = {(0, 0): R.reduce(2)}
        for k, v in fg.items():
            key = k
            two_minus_fg[key] = R.reduce(two_minus_fg.get(key, 0) - v)
        g = mulp(g, {k: v for k, v in two_minus_fg.items() if v}, N, R)
    return g


def expp(f, N, R):
    r = {(0, 0): 1}
    term = {(0, 0): 1}
    for n in range(1, N + 1):
        term = mulp(term, f, N, R)
        if not term:
            break
        r = addp(r, scalep(term, R.expdiv(n), R), N, R)
    return r


def compose(f, g1, g2, N, R):
    p1 = [{(0, 0): 1}]
    p2 = [{(0, 0): 1}]
    for _ in range(N):
        p1.append(mulp(p1[-1], g1, N, R))
        p2.append(mulp(p2[-1], g2, N, R))
    o = {}
    for (i, j), c in f.items():
        if i + j > N or c == 0:
            continue
        prod = mulp(p1[i], p2[j], N, R)
        o = addp(o, scalep(prod, c, R), N, R)
    return o


def d_q1(f, N, R):
    return {(i, j): v * i for (i, j), v in f.items() if i > 0 and i + j <= N}


def d_w(f, axis, N, R):
    """Derivative with respect to the first/second argument of a w-series."""
    return {(i, j): v * (i if axis == 0 else j)
            for (i, j), v in f.items() if (i if axis == 0 else j) > 0 and i + j <= N}


def shift_div(f, axis, N):
    o = {}
    for (i, j), v in f.items():
        if i + j > N or v == 0:
            continue
        if axis == 0:
            assert i >= 1
            key = (i - 1, j)
        else:
            assert j >= 1
            key = (i, j - 1)
        o[key] = o.get(key, 0) + v
    return {k: v for k, v in o.items() if v != 0}


# ---------------------------------------------------------------------------
# Rational input series (computed once, then coerced into each ring)
# ---------------------------------------------------------------------------

@lru_cache(maxsize=None)
def rational_input(N):
    return EX.build_series(N)


def conv_series(series, N, R):
    return {k: R.coerce(v) for k, v in series.items() if k[0] + k[1] <= N and v}


# ---------------------------------------------------------------------------
# Pipeline, identical algebra to x18_exact.yukawa111
# ---------------------------------------------------------------------------

def invert_mirror(N, R, v0, S1, S2, iters=None):
    w1 = {(1, 0): R.coerce(F(-1))}
    w2 = {(0, 1): R.coerce(F(-1))}
    for _ in range(iters if iters is not None else N + 3):
        a0 = compose(v0, w1, w2, N, R)
        a1 = compose(S1, w1, w2, N, R)
        a2 = compose(S2, w1, w2, N, R)
        iv0 = invp(a0, N, R)
        r1 = scalep(mulp(a1, iv0, N, R), R.coerce(F(-1)), R)
        r2 = scalep(mulp(a2, iv0, N, R), R.coerce(F(3)), R)
        w1n = mulp({(1, 0): R.coerce(F(-1))}, expp(r1, N, R), N, R)
        w2n = mulp({(0, 1): R.coerce(F(-1))}, expp(r2, N, R), N, R)
        if w1n == w1 and w2n == w2:
            break
        w1, w2 = w1n, w2n
    return w1, w2


def yukawa111(N, R):
    v0f, S1f, S2f = rational_input(N)
    v0 = conv_series(v0f, N, R)
    S1 = conv_series(S1f, N, R)
    S2 = conv_series(S2f, N, R)
    w1, w2 = invert_mirror(N, R, v0, S1, S2)

    tw1 = shift_div(w1, 0, N)
    tw2 = shift_div(w2, 1, N)
    dtw1 = d_q1(tw1, N, R)
    dtw2 = d_q1(tw2, N, R)
    A1 = addp({(0, 0): 1}, mulp(dtw1, invp(tw1, N, R), N, R), N, R)
    B1 = mulp(dtw2, invp(tw2, N, R), N, R)

    phat = addp(scalep(B1, R.coerce(F(1, 3)), R), A1, N, R)
    Qhat = B1

    one = {(0, 0): 1}
    base = addp(one, scalep(w1, R.coerce(F(432)), R), N, R)
    D = addp(powp(base, 3, N, R),
             scalep(mulp(powp(w1, 3, N, R), w2, N, R), R.coerce(F(-27 * 432 ** 3)), R), N, R)
    invD = invp(D, N, R)
    inv_1m27w2 = invp(addp(one, scalep(w2, R.coerce(F(-27)), R), N, R), N, R)

    phat2 = mulp(phat, phat, N, R)
    phat3 = mulp(phat2, phat, N, R)
    Qhat2 = mulp(Qhat, Qhat, N, R)
    Qhat3 = mulp(Qhat2, Qhat, N, R)
    w1_2 = mulp(w1, w1, N, R)
    w1_3 = mulp(w1_2, w1, N, R)

    T1 = scalep(mulp(phat3, invD, N, R), R.coerce(F(432 ** 3, 18 ** 3 * 1536)), R)
    T2 = scalep(mulp(mulp(mulp(w1, phat2, N, R), Qhat, N, R), invD, N, R),
                R.coerce(F(432 ** 3, 20736)), R)
    T3 = scalep(mulp(mulp(mulp(w1_2, phat, N, R), Qhat2, N, R), invD, N, R),
                R.coerce(F(432 ** 3, 144)), R)
    bracket = addp(scalep(mulp(w1_3, invD, N, R), R.coerce(F(432 ** 3)), R),
                   scalep(inv_1m27w2, R.coerce(F(-1)), R), N, R)
    T4 = scalep(mulp(bracket, Qhat3, N, R), R.coerce(F(1, 3)), R)

    ysum = addp(addp(addp(T1, T2, N, R), T3, N, R), T4, N, R)
    v0q = compose(v0, w1, w2, N, R)
    return mulp(ysum, invp(powp(v0q, 2, N, R), N, R), N, R)


# ---------------------------------------------------------------------------
# CRT reconstruction
# ---------------------------------------------------------------------------

def primes(count: int):
    from sympy import nextprime
    out = []
    cur = 10 ** 9 + 7
    while len(out) < count:
        p = int(nextprime(cur))
        if p > 10 ** 6 and all(p % q for q in out):
            out.append(p)
        cur = p + 1
    return out


def crt_pair(r1, m1, r2, m2):
    g = gcd(m1, m2)
    assert (r2 - r1) % g == 0, (r1, r2, g)
    l = m1 // g * m2
    t = ((r2 - r1) // g * pow(m1 // g, -1, m2 // g)) % (m2 // g)
    return (r1 + m1 * t) % l, l


def reconstruct_y(N, ps):
    """Return (y_int, modulus, bound) with coefficientwise integer CRT lift."""
    tables = [yukawa111(N, ModRing(p)) for p in ps]
    keys = sorted(set().union(*(set(t) for t in tables)))
    y = {}
    M = 1
    for p in ps:
        M *= p
    for k in keys:
        r, m = 0, 1
        for t, p in zip(tables, ps):
            r, m = crt_pair(r, m, t.get(k, 0) % p, p)
        if r > M // 2:
            r -= M
        if r != 0:
            y[k] = r
    bound = majorant_bound(N)
    return y, M, bound


@lru_cache(maxsize=None)
def majorant_bound(N):
    """Rigorous upper bound for |[q^a q^b] y111| via a nonnegative integer majorant."""
    y = yukawa111(N, MajorRing())
    return max((abs(v) for v in y.values()), default=1)


# ---------------------------------------------------------------------------
# Bound-only mode: rigorous upper bounds without CRT or exact values
# ---------------------------------------------------------------------------

def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def instanton_upper_bounds(N, ymaj):
    """Rigorous |n_{j,k}| <= ceil(sum_{m|gcd(j,k)} B_{j/m,k/m} / j^3)."""
    out = {}
    for j in range(1, N + 1):
        for k in range(0, N - j + 1):
            s = sum(ymaj.get((j // m, k // m), 0) for m in divisors(gcd(j, k)))
            b = (s + j ** 3 - 1) // (j ** 3)
            out[f"{j},{k}"] = b
    return out


def bounds_report(N=25, start=8):
    """Return rigorous magnitude bounds for all j+k <= N (no floating point)."""
    import math
    t0 = time.time()
    ymaj = yukawa111(N, MajorRing())
    nb = instanton_upper_bounds(N, ymaj)
    rows = {}
    for key, b in nb.items():
        j, k = map(int, key.split(','))
        d = j + k
        if d < start or b == 0:
            continue
        rows[key] = dict(j=j, k=k, degree=d,
                         log10_upper=round(math.log10(b), 3),
                         upper_digits=len(str(b)),
                         lower_kind=("exact 540" if k == 0 else "trivial >=1 (nonzero integer)"),
                         lower=540 if k == 0 else 1)
    by_level = {}
    for r in rows.values():
        by_level.setdefault(r['degree'], []).append(r['log10_upper'])
    summary = dict(
        N=N, bound_scope=f"8<=j+k<={N}", entries=len(rows),
        method="nonnegative integer majorant; |y|<=B; |n|<=ceil(sum_{m|gcd} B_{j/m,k/m}/j^3)",
        strict_lower_bound="only k=0 (540) or >=1 if nonzero is known; cross-term nonzero is not proved",
        max_log10_upper=max((r['log10_upper'] for r in rows.values()), default=0),
        level_max_log10_upper={str(d): max(v) for d, v in sorted(by_level.items())},
        elapsed=round(time.time() - t0, 2),
        rows=rows)
    return summary


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

ANCHORS = {(1, 1): -1080, (2, 1): 143370, (3, 1): 204071184,
           (4, 1): 21772947555, (5, 1): 1076518252152,
           (2, 2): -574560, (3, 2): 74810520, (3, 3): -913383000,
           (1, 6): 19369800}


def run(dmax, nprimes=7, selfcheck=None):
    N = dmax + 3
    t0 = time.time()
    ps = primes(nprimes)
    y, M, bound = reconstruct_y(N, ps)
    print(f"modular: {nprimes} primes, M~10^{len(str(M))-1}, "
          f"majorant bound~10^{len(str(bound))-1}, {time.time()-t0:.2f}s")
    certified = bool(M > 2 * bound)
    print(f"CRT uniqueness (M > 2*majorant bound): {'PASS' if certified else 'NOT CERTIFIED'}")

    # Exact final layer: integer/Fraction Moebius inversion and denominator == 1 proof.
    yf = {k: F(v) for k, v in y.items()}
    n = EX.instantons_from_y111(yf, dmax)
    anchor_ok = all(n.get(k) == F(v) for k, v in ANCHORS.items())
    nonint = [k for k, v in n.items() if v.denominator != 1]
    j0_ok = all(n.get((j, 0), F(0)) == 540 for j in range(1, dmax + 1))
    print(f"anchors={'PASS' if anchor_ok else 'FAIL'}  denominators==1: "
          f"{len(n)-len(nonint)}/{len(n)}  n_j0={'PASS' if j0_ok else 'FAIL'}")

    if selfcheck is not None:
        t1 = time.time()
        ye = EX.yukawa111(N)
        keys = set(ye) | set(y)
        mism = [k for k in keys if ye.get(k, F(0)) != F(y.get(k, 0))]
        print(f"cross-check vs x18_exact at N={N}: "
              f"{'ALL MATCH' if not mism else 'MISMATCH '+str(mism[:5])} ({time.time()-t1:.2f}s)")

    new = {}
    for key in sorted(n, key=lambda k: (k[0] + k[1], k[0])):
        if key[0] + key[1] >= 8:
            new[f"{key[0]},{key[1]}"] = n[key].numerator
    return dict(dmax=dmax, N=N, nprimes=nprimes, modulus_digits=len(str(M)),
                majorant_digits=len(str(bound)), crt_certified=certified,
                anchors=anchor_ok, denominators_one=(len(nonint) == 0),
                n_j0=j0_ok, new_instantons=new, elapsed=round(time.time() - t0, 2))


if __name__ == '__main__':
    if '--bounds' in sys.argv:
        N = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 25
        res = bounds_report(N)
        with open('results2/x18_bounds.json', 'w') as f:
            json.dump(res, f, indent=2)
        print(f"bound-only: 8<=j+k<={N}, {res['entries']} entries, "
              f"max log10 upper={res['max_log10_upper']}, {res['elapsed']}s")
        print("saved results2/x18_bounds.json")
    else:
        dmax = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 15
        sc = True if '--selfcheck' in sys.argv else None
        res = run(dmax, nprimes=7, selfcheck=sc)
        with open('results2/x18_fast_results.json', 'w') as f:
            json.dump(res, f, indent=2)
        print(f"saved results2/x18_fast_results.json; total {res['elapsed']}s")
