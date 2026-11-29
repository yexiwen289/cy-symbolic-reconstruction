"""
x18_exact.py — Exact rational recomputation of X18 instanton numbers (zero floating point, machine-checkable integrality proof)
=====================================================================
A completely independent implementation from x18_formal.py: uses Python Fraction throughout (exact rational numbers).
Does not depend on mpmath and contains no floating-point operations.

Key prerequisite (rigorously proved in x18_symbolic_proof.py):
  - The i/pi^3 factors of each Yukawa T term cancel exactly to -1 (see P1-P5 in that file)
  - Hence the q-expansion coefficients of y111(q) are pure rational numbers
  - Instanton numbers = rational coefficients via Moebius inversion / j^3; if integral, the denominator is exactly 1

Criterion (much stricter than the floating-point convergence test):
  For each n_{j,k}, the Fraction denominator must == 1 (exact integer), not |val-round(val)|<tol.
  This constitutes a machine-checkable proof: the pipeline output is indeed an integer.
"""
from __future__ import annotations
from fractions import Fraction as F
from functools import lru_cache
from math import factorial

# ---------------------------------------------------------------------------
# 0. Exact rational power series tools (dict[(i,j)] -> Fraction)
# ---------------------------------------------------------------------------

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
    fi = list(f.items()); gi = list(g.items())
    for (i, j), a in fi:
        for (k, l), b in gi:
            if i + k + j + l <= N:
                key = (i + k, j + l)
                o[key] = o.get(key, F(0)) + a * b
    return {k: v for k, v in o.items() if v != 0}


def powp(f, n, N):
    r = {(0, 0): F(1)}
    for _ in range(n):
        r = mulp(r, f, N)
        if not r:
            break
    return r


def invp(f, N):
    f0 = f.get((0, 0), F(0))
    assert f0 != 0, "invp: zero constant"
    h = {k: v / f0 for k, v in f.items() if k != (0, 0)}
    r = {(0, 0): F(1)}; term = {(0, 0): F(1)}; nh = {k: -v for k, v in h.items()}
    for _ in range(1, N + 1):
        term = mulp(term, nh, N)
        if not term:
            break
        r = addp(r, term)
    return {k: v / f0 for k, v in r.items()}


def expp(f, N):
    r = {(0, 0): F(1)}; term = {(0, 0): F(1)}
    for n in range(1, N + 1):
        term = mulp(term, f, N)
        if not term:
            break
        r = addp(r, {k: v / factorial(n) for k, v in term.items()})
    return r


def compose(f, g1, g2, N):
    p1 = [{(0, 0): F(1)}]
    for _ in range(N):
        p1.append(mulp(p1[-1], g1, N))
    p2 = [{(0, 0): F(1)}]
    for _ in range(N):
        p2.append(mulp(p2[-1], g2, N))
    o = {}
    for (i, j), c in f.items():
        if i + j > N:
            continue
        prod = mulp(p1[i], p2[j], N)
        o = addp(o, scalep(prod, c))
    return trim(o, N)


def d_q1(f, N):
    return {(i, j): v * i for (i, j), v in f.items() if i > 0}


def shift_div(f, axis, N):
    o = {}
    for (i, j), v in f.items():
        if axis == 0:
            assert i >= 1
            key = (i - 1, j)
        else:
            assert j >= 1
            key = (i, j - 1)
        o[key] = o.get(key, F(0)) + v
    return trim(o, N)


# ---------------------------------------------------------------------------
# 1. CFKMP combinatorial quantities (pure rationals)
# ---------------------------------------------------------------------------

@lru_cache(maxsize=None)
def H(n):
    n = int(n)
    return F(0) if n <= 0 else sum((F(1, i) for i in range(1, n + 1)), F(0))


@lru_cache(maxsize=None)
def Ck(k):
    k = int(k)
    return F((-1) ** k * factorial(6 * k), factorial(k) * factorial(2 * k) * factorial(3 * k))


@lru_cache(maxsize=None)
def A_k(k):
    k = int(k)
    return 6 * H(6 * k) - 3 * H(3 * k) - 2 * H(2 * k) - H(k)


@lru_cache(maxsize=None)
def uk(k):
    k = int(k)
    return {n: F((-1) ** n * factorial(k), factorial(n) ** 3 * factorial(k - 3 * n))
            for n in range(0, k // 3 + 1)}


@lru_cache(maxsize=None)
def Yk(k):
    k = int(k)
    return {n: F(factorial(k) * (-1) ** n * (H(k) - H(n)),
                 factorial(n) ** 3 * factorial(k - 3 * n))
            for n in range(0, k // 3 + 1)}


@lru_cache(maxsize=None)
def Nk(k, N):
    k = int(k)
    out = {}
    for n in range(0, k // 3 + 1):
        out[n] = F(factorial(k) * (-1) ** n * (H(n) - H(k - 3 * n)),
                   factorial(n) ** 3 * factorial(k - 3 * n))
    for n in range(k // 3 + 1, N + 1):
        out[n] = F(factorial(k) * (-1) ** (k + 1) * factorial(3 * n - k - 1),
                   factorial(n) ** 3)
    return {n: v for n, v in out.items() if v != 0}


@lru_cache(maxsize=None)
def utildek(k, N):
    k = int(k)
    if k == 0:
        return Nk(0, N)
    d = scalep(uk(k), A_k(k))
    d = addp(d, Yk(k))
    d = addp(d, Nk(k, N))
    return d


def nuk(k, N):
    return Nk(int(k), N)


@lru_cache(maxsize=None)
def build_series(N):
    varpi0, S1, S2 = {}, {}, {}
    for k in range(0, N + 1):
        ck = Ck(k)
        for n, c in uk(k).items():
            varpi0[(k, n)] = varpi0.get((k, n), F(0)) + ck * c
        for n, c in utildek(k, N).items():
            S1[(k, n)] = S1.get((k, n), F(0)) + ck * c
        for n, c in nuk(k, N).items():
            S2[(k, n)] = S2.get((k, n), F(0)) + ck * c
    return ({k: v for k, v in varpi0.items() if v},
            {k: v for k, v in S1.items() if v},
            {k: v for k, v in S2.items() if v})


def invert_mirror(N, iters=None):
    if iters is None:
        iters = N + 3
    w1 = {(1, 0): F(-1)}
    w2 = {(0, 1): F(-1)}
    varpi0, S1, S2 = build_series(N)
    for _ in range(iters):
        v0 = compose(varpi0, w1, w2, N)
        s1 = compose(S1, w1, w2, N)
        s2 = compose(S2, w1, w2, N)
        iv0 = invp(v0, N)
        r1 = scalep(mulp(s1, iv0, N), -1)
        r2 = scalep(mulp(s2, iv0, N), 3)
        w1n = mulp({(1, 0): F(-1)}, expp(r1, N), N)
        w2n = mulp({(0, 1): F(-1)}, expp(r2, N), N)
        if w1n == w1 and w2n == w2:
            break
        w1, w2 = w1n, w2n
    return w1, w2


# ---------------------------------------------------------------------------
    # 2. Yukawa y111 — algebraically cancel the i/pi factors in advance, all coefficients are rational
    #    Compare with x18_formal.py: Q1=-(2 pi i/3) B1, P1=(Q1-2 pi i A1)/6
    #    Let q1hat=B1, ahat=A1 (rational), then Q1=(-2/3)(pi i)q1hat, P1=(-1/6)(pi i)(q1hat/3+ahat)
    #    In T1..T4, (pi i)^3 * (-i/pi^3) = -1, so only the rational part needs to be kept and multiplied by the corresponding sign overall.
# ---------------------------------------------------------------------------

def yukawa111(N):
    w1, w2 = invert_mirror(N)
    tw1 = shift_div(w1, 0, N)   # w1/q1
    tw2 = shift_div(w2, 1, N)   # w2/q2
    dtw1 = d_q1(tw1, N)
    dtw2 = d_q1(tw2, N)
    A1 = addp({(0, 0): F(1)}, mulp(dtw1, invp(tw1, N), N), N)
    B1 = mulp(dtw2, invp(tw2, N), N)

    # Rationalized Q1hat, P1hat (with the (pi i) factor removed):
    #   Q1 = -(2/3)(pi i) B1  -> Qhat = B1
    #   P1 = -(1/6)(pi i)(B1/3 + A1) -> Ph at = (B1/3 + A1)
    Qhat = B1
    phat = addp(scalep(B1, F(1, 3)), A1, N)   # B1/3 + A1

    one = {(0, 0): F(1)}
    c432 = F(432)
    base = addp(one, scalep(w1, c432), N)
    D = addp(powp(base, 3, N), scalep(mulp(powp(w1, 3, N), w2, N), -27 * c432 ** 3), N)
    invD = invp(D, N)
    inv_1m27w2 = invp(addp(one, scalep(w2, -27), N), N)

    phat2 = mulp(phat, phat, N); phat3 = mulp(phat2, phat, N)
    Qhat2 = mulp(Qhat, Qhat, N); Qhat3 = mulp(Qhat2, Qhat, N)
    w1_2 = mulp(w1, w1, N); w1_3 = mulp(w1_2, w1, N)

    pref = 27 * c432 ** 3
    # Exact rational coefficients given by symbolic derivation (u=2*pi*i, pi^3=I*u^3/8, hence -I/pi^3=-8/u^3):
    #   T1: (-I/pi^3)*(-u/6)^3 * pref/(18^3*1536) = (1/27)*pref/(18^3*1536)
    #   T2: (-27I/(128 pi^3 18^2))*(-u/6)^2(-u/3) * 432^3 = (1/20736)*432^3
    #   T3: (-27I/(32 pi^3 18))*(-u/6)(-u/3)^2 * 432^3 = (1/144)*432^3
    #   T4: (-9I/(8 pi^3))*(-u/3)^3 = 1/3
    T1 = scalep(mulp(phat3, invD, N), F(pref, 27 * 18 ** 3 * 1536))
    T2 = scalep(mulp(mulp(mulp(w1, phat2, N), Qhat, N), invD, N), F(c432 ** 3, 20736))
    T3 = scalep(mulp(mulp(mulp(w1_2, phat, N), Qhat2, N), invD, N), F(c432 ** 3, 144))
    bracket = addp(scalep(mulp(w1_3, invD, N), c432 ** 3), scalep(inv_1m27w2, -1), N)
    T4 = scalep(mulp(bracket, Qhat3, N), F(1, 3))

    ysum = addp(addp(addp(T1, T2, N), T3, N), T4, N)
    varpi0, _, _ = build_series(N)
    v0q = compose(varpi0, w1, w2, N)
    y111 = mulp(ysum, invp(powp(v0q, 2, N), N), N)
    return {k: v for k, v in y111.items() if v != 0}


# ---------------------------------------------------------------------------
# 3. Moebius inversion (pure rationals)
# ---------------------------------------------------------------------------

def mobius(n):
    n = int(n)
    if n <= 0:
        return 0
    cnt = 0; m = n; p = 2
    while p * p <= m:
        if m % p == 0:
            m //= p; cnt += 1
            if m % p == 0:
                return 0
        p += 1
    if m > 1:
        cnt += 1
    return (-1) ** cnt


def instantons_from_y111(y, dmax):
    out = {}
    for j in range(1, dmax + 1):
        for k in range(0, dmax + 1):
            if j + k > dmax:
                continue
            s = F(0)
            for m in range(1, j + 1):
                if j % m == 0 and k % m == 0:
                    a, b = j // m, k // m
                    s += mobius(m) * y.get((a, b), F(0))
            out[(j, k)] = s / (j ** 3)
    return out


# ---------------------------------------------------------------------------
# 4. Exactness criterion: denominator == 1 is the only strict integer
# ---------------------------------------------------------------------------

if __name__ == '__main__':
    import time
    import json
    t0 = time.time()
    dmax = 11
    N = dmax + 3
    print("=== 精确有理数重跑 (零浮点) ===")
    y = yukawa111(N)
    n = instantons_from_y111(y, dmax)

    # Anchors
    anchor = {(1, 1): -1080, (2, 1): 143370, (3, 1): 204071184,
              (4, 1): 21772947555, (5, 1): 1076518252152,
              (2, 2): -574560, (3, 2): 74810520, (3, 3): -913383000,
              (1, 6): 19369800}
    anchor_ok = all(n.get(key) == F(tg) for key, tg in anchor.items())
    print(f"低阶锚点精确相等 (Fraction == int): {'PASS' if anchor_ok else 'FAIL'}")
    for key, tg in anchor.items():
        val = n.get(key, F(0))
        print(f"  n_{{{key[0]},{key[1]}}} = {val}  ({'OK' if val == F(tg) else 'MISMATCH'})")

    # Integrality: the denominator must be 1
    print("\n=== 严格整数性判定 (分母 == 1) ===")
    non_int = [(key, val) for key, val in n.items() if val.denominator != 1]
    print(f"非整数条目数: {len(non_int)} / {len(n)}")
    if non_int:
        for key, val in non_int[:10]:
            print(f"  n_{key} = {val}  denominator={val.denominator}")

    # New numbers (j+k>=8)
    print("\n=== 新瞬子数 j+k>=8 (精确整数) ===")
    new = {}
    for key in sorted(n, key=lambda k: (k[0] + k[1], k[0])):
        j, k = key
        if j + k < 8:
            continue
        val = n[key]
        assert val.denominator == 1, f"non-integer new number {key}: {val}"
        new[f"{j},{k}"] = val.numerator
        print(f"  n_{{{j},{k}}} = {val.numerator}")

    all_ok = anchor_ok and not non_int
    print(f"\n{'=' * 60}")
    print(f"EXACT COMPUTATION: {'PASS — all instantons are exact integers' if all_ok else 'FAIL'}")
    print(f"elapsed {time.time() - t0:.1f}s")
