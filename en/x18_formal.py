"""
x18_formal.py — Formal power series instanton-number engine for X_18(1,1,1,6,9)
=====================================================================
All computations are exact in the formal power series rings Q[[w1,w2]] / Q[[q1,q2]], with no convergence/branch issues.
Mathematical source: CFKMP II, hep-th/9403187, sections 4-7.

Key tricks:
  Let w1=1/X1, w2=1/X2 (the inverse of the LCSK coordinates in CFKMP (6.5)).
  - varpi0, S1, S2 are all formal power series in w1,w2 with rational + harmonic-number coefficients.
  - Mirror map q1=-w1*exp(S1/varpi0), q2=-w2*exp(-3*S2/varpi0).
  - Fixed-point iteration inverts to obtain w(q).
  - In Yukawa (7.2), (18psi)^18 = 1/(w1^3 w2), phi^3=1/(27w2),
    and 1/(phitilde^3-1) = 27*432^3*w1^3*w2 / D, D=(1+432w1)^3-27*432^3*w1^3*w2,
    all fractional powers cancel exactly -> the flat Yukawa is a regular power series in q.
  - Two-dimensional Moebius inversion gives the instanton numbers n_{jk}.
"""
from __future__ import annotations
import mpmath as mp
from functools import lru_cache

mp.mp.dps = 50
I = mp.mpc(0, 1)
PI = mp.pi

# ---------------------------------------------------------------------------
# 0. Bivariate truncated power series tools: dict[(i,j)] -> mp.mpf, keep only i+j <= N
# ---------------------------------------------------------------------------

def trim(f, N):
    return {k: v for k, v in f.items() if k[0] + k[1] <= N and v != 0}


def addp(f, g, N=None):
    o = dict(f)
    for k, v in g.items():
        o[k] = o.get(k, mp.mpf(0)) + v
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
                o[key] = o.get(key, mp.mpf(0)) + a * b
    return {k: v for k, v in o.items() if v != 0}


def powp(f, n, N):
    r = {(0, 0): mp.mpf(1)}
    for _ in range(n):
        r = mulp(r, f, N)
        if not r:
            break
    return r


def invp(f, N):
    """1/f, requires f[(0,0)] != 0."""
    f0 = f.get((0, 0), mp.mpf(0))
    assert f0 != 0, "invp: zero constant term"
    h = {k: v / f0 for k, v in f.items() if k != (0, 0)}
    r = {(0, 0): mp.mpf(1)}
    term = {(0, 0): mp.mpf(1)}
    nh = scalep(h, -1)
    for n in range(1, N + 1):
        term = mulp(term, nh, N)
        if not term:
            break
        r = addp(r, term)
    return scalep(r, 1 / f0)


def expp(f, N):
    """exp(f), requires f to have no constant term (or constant term 0)."""
    r = {(0, 0): mp.mpf(1)}
    term = {(0, 0): mp.mpf(1)}
    for n in range(1, N + 1):
        term = mulp(term, f, N)
        if not term:
            break
        r = addp(r, scalep(term, mp.mpf(1) / mp.factorial(n)))
    return r


def logp(f, N):
    """log(f), requires f[(0,0)] = 1."""
    h = {k: v for k, v in f.items() if k != (0, 0)}
    r = {}
    term = {(0, 0): mp.mpf(1)}
    for n in range(1, N + 1):
        term = mulp(term, h, N)
        if not term:
            break
        r = addp(r, scalep(term, mp.mpf((-1) ** (n + 1)) / n))
    return r


def compose(f, g1, g2, N):
    """f(w1,w2) -> f(g1(q),g2(q)); g1,g2 have no constant term."""
    p1 = [{(0, 0): mp.mpf(1)}]
    for _ in range(N):
        p1.append(mulp(p1[-1], g1, N))
    p2 = [{(0, 0): mp.mpf(1)}]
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
    """q1 * d/dq1 of a q-series."""
    return {(i, j): v * i for (i, j), v in f.items() if i > 0}


def shift_div(f, axis, N):
    """f / q_axis (requires the lowest degree of f along that axis >=1), returns a regular series."""
    o = {}
    for (i, j), v in f.items():
        if axis == 0:
            assert i >= 1, (i, j)
            key = (i - 1, j)
        else:
            assert j >= 1, (i, j)
            key = (i, j - 1)
        o[key] = o.get(key, mp.mpf(0)) + v
    return trim(o, N)


# ---------------------------------------------------------------------------
# 1. CFKMP combinatorial quantities
# ---------------------------------------------------------------------------

@lru_cache(maxsize=None)
def H(n):
    n = int(n)
    if n <= 0:
        return mp.mpf(0)
    return mp.mpf(sum(mp.mpf(1) / i for i in range(1, n + 1)))


@lru_cache(maxsize=None)
def Ck(k):
    k = int(k)
    return (-1) ** k * mp.factorial(6 * k) / (mp.factorial(k) * mp.factorial(2 * k) * mp.factorial(3 * k))


@lru_cache(maxsize=None)
def A_k(k):
    k = int(k)
    return 6 * H(6 * k) - 3 * H(3 * k) - 2 * H(2 * k) - H(k)


@lru_cache(maxsize=None)
def uk(k):
    """u_k = phi^{-k} U_k = sum_{n=0}^{floor(k/3)} (-1)^n k!/[(n!)^3 (k-3n)!] w2^n."""
    k = int(k)
    return {n: (-1) ** n * mp.factorial(k) / (mp.factorial(n) ** 3 * mp.factorial(k - 3 * n))
            for n in range(0, k // 3 + 1)}


@lru_cache(maxsize=None)
def Yk(k):
    """phi^{-k} Y_k = sum_{n=0}^{floor(k/3)} k!(-1)^n (H_k-H_n)/[(n!)^3 (k-3n)!] w2^n."""
    k = int(k)
    return {n: mp.factorial(k) * (-1) ** n * (H(k) - H(n))
            / (mp.factorial(n) ** 3 * mp.factorial(k - 3 * n))
            for n in range(0, k // 3 + 1)}


@lru_cache(maxsize=None)
def Nk(k, N):
    """phi^{-k} N_k = first sum (n<=floor(k/3)) + second sum (n>floor(k/3)), truncated to w2^N."""
    k = int(k)
    out = {}
    for n in range(0, k // 3 + 1):
        out[n] = mp.factorial(k) * (-1) ** n * (H(n) - H(k - 3 * n)) \
            / (mp.factorial(n) ** 3 * mp.factorial(k - 3 * n))
    for n in range(k // 3 + 1, N + 1):
        out[n] = mp.factorial(k) * (-1) ** (k + 1) * mp.factorial(3 * n - k - 1) \
            / mp.factorial(n) ** 3
    return {n: v for n, v in out.items() if v != 0}


@lru_cache(maxsize=None)
def utildek(k, N):
    """phi^{-k}(A_k U_k + Y_k + N_k). Note that for k=0, A_0=Y_0=0 but N_0 != 0."""
    k = int(k)
    if k == 0:
        return Nk(0, N)
    d = scalep(uk(k), A_k(k))
    d = addp(d, Yk(k))
    d = addp(d, Nk(k, N))
    return d


def nuk(k, N):
    return Nk(int(k), N)


# ---------------------------------------------------------------------------
# 2. Construct varpi0, S1, S2 as bivariate power series in (w1,w2)
# ---------------------------------------------------------------------------

@lru_cache(maxsize=None)
def build_series(N):
    """Return (varpi0, S1, S2): a bivariate dict where key=(k,n) denotes w1^k w2^n."""
    varpi0, S1, S2 = {}, {}, {}
    for k in range(0, N + 1):
        ck = Ck(k)
        for n, c in uk(k).items():
            varpi0[(k, n)] = varpi0.get((k, n), mp.mpf(0)) + ck * c
        for n, c in utildek(k, N).items():
            S1[(k, n)] = S1.get((k, n), mp.mpf(0)) + ck * c
        for n, c in nuk(k, N).items():
            S2[(k, n)] = S2.get((k, n), mp.mpf(0)) + ck * c
    return ({k: v for k, v in varpi0.items() if v != 0},
            {k: v for k, v in S1.items() if v != 0},
            {k: v for k, v in S2.items() if v != 0})


def q_of_w(w1, w2, N):
    """Mirror map q1,q2 = f(w1,w2), CFKMP (6.6)."""
    varpi0, S1, S2 = build_series(N)
    v0 = compose(varpi0, w1, w2, N)
    s1 = compose(S1, w1, w2, N)
    s2 = compose(S2, w1, w2, N)
    iv0 = invp(v0, N)
    r1 = mulp(s1, iv0, N)
    r2 = scalep(mulp(s2, iv0, N), -3)
    q1 = mulp({(1, 0): mp.mpf(-1)}, expp(r1, N), N)
    q2 = mulp({(0, 1): mp.mpf(-1)}, expp(r2, N), N)
    return q1, q2


def invert_mirror(N, iters=None):
    """Fixed-point iteration inverts w(q): w1=-q1*exp(-S1/varpi0), w2=-q2*exp(3*S2/varpi0)."""
    if iters is None:
        iters = N + 3
    w1 = {(1, 0): mp.mpf(-1)}
    w2 = {(0, 1): mp.mpf(-1)}
    varpi0, S1, S2 = build_series(N)
    for it in range(iters):
        v0 = compose(varpi0, w1, w2, N)
        s1 = compose(S1, w1, w2, N)
        s2 = compose(S2, w1, w2, N)
        iv0 = invp(v0, N)
        r1 = scalep(mulp(s1, iv0, N), -1)      # -S1/varpi0
        r2 = scalep(mulp(s2, iv0, N), 3)       # +3*S2/varpi0
        w1n = mulp({(1, 0): mp.mpf(-1)}, expp(r1, N), N)
        w2n = mulp({(0, 1): mp.mpf(-1)}, expp(r2, N), N)
        if w1n == w1 and w2n == w2:
            break
        w1, w2 = w1n, w2n
    return w1, w2


# ---------------------------------------------------------------------------
# 3. q-expansion of Yukawa y111 (CFKMP (7.2) closed form + chain rule)
# ---------------------------------------------------------------------------

def yukawa111(N):
    """Generate the power series of the flat coordinate y111(q1,q2) (CFKMP 7.2/7.3).
    Key identities (rigorously derived, fractional powers cancel exactly):
      (18psi)^18 = 1/(w1^3 w2),   phi^3 = 1/(27 w2),
      1/(phitilde^3-1) = 27*432^3*w1^3*w2 / D,  D=(1+432w1)^3-27*432^3*w1^3*w2
      Q1 = (1/phi) dphi/dt1 = -(2 pi i /3) * B1,  B1 = (q1/w2) dw2/dq1
      P1 = (1/psi) dpsi/dt1 = (1/6)(Q1 - 2 pi i * A1), A1 = (q1/w1) dw1/dq1
    """
    w1, w2 = invert_mirror(N)
    # Regular series with the q factor removed
    tw1 = shift_div(w1, 0, N)   # w1/q1, constant term -1
    tw2 = shift_div(w2, 1, N)   # w2/q2, constant term -1
    # A1 = 1 + (q1 d tw1)/tw1 ;  B1 = (q1 d tw2)/tw2
    dtw1 = d_q1(tw1, N)
    dtw2 = d_q1(tw2, N)
    A1 = addp({(0, 0): mp.mpf(1)}, mulp(dtw1, invp(tw1, N), N), N)
    B1 = mulp(dtw2, invp(tw2, N), N)
    two_pi_i = 2 * PI * I
    Q1 = scalep(B1, -two_pi_i / 3)
    P1 = scalep(addp(Q1, scalep(A1, -two_pi_i)), mp.mpf(1) / 6)

    # D(q) and its inverse
    one = {(0, 0): mp.mpf(1)}
    c432 = mp.mpf(432)
    # (1+432 w1)^3
    base = addp(one, scalep(w1, c432), N)
    D = addp(powp(base, 3, N), scalep(mulp(powp(w1, 3, N), w2, N), -27 * c432 ** 3), N)
    invD = invp(D, N)
    # 1/(1-27 w2)
    inv_1m27w2 = invp(addp(one, scalep(w2, -27), N), N)

    P1_2 = mulp(P1, P1, N); P1_3 = mulp(P1_2, P1, N)
    Q1_2 = mulp(Q1, Q1, N); Q1_3 = mulp(Q1_2, Q1, N)
    w1_2 = mulp(w1, w1, N); w1_3 = mulp(w1_2, w1, N)

    pref = 27 * c432 ** 3
    # T1 = -i*27*432^3/(18^3*1536*pi^3) * P1^3 / D
    T1 = scalep(mulp(P1_3, invD, N), -I * pref / (mp.mpf(18) ** 3 * 1536 * PI ** 3))
    # T2 = -27 i*432^3/(128*pi^3*18^2) * w1 P1^2 Q1 / D
    T2 = scalep(mulp(mulp(mulp(w1, P1_2, N), Q1, N), invD, N),
                -27 * I * c432 ** 3 / (128 * PI ** 3 * mp.mpf(18) ** 2))
    # T3 = -27 i*432^3/(32*pi^3*18) * w1^2 P1 Q1^2 / D
    T3 = scalep(mulp(mulp(mulp(w1_2, P1, N), Q1_2, N), invD, N),
                -27 * I * c432 ** 3 / (32 * PI ** 3 * mp.mpf(18)))
    # T4 = -9i/(8 pi^3) * (432^3 w1^3 invD - 1/(1-27 w2)) * Q1^3
    bracket = addp(scalep(mulp(w1_3, invD, N), c432 ** 3), scalep(inv_1m27w2, -1), N)
    T4 = scalep(mulp(bracket, Q1_3, N), -9 * I / (8 * PI ** 3))

    ysum = addp(addp(addp(T1, T2, N), T3, N), T4, N)
    # Divide by varpi0(q)^2
    varpi0, _, _ = build_series(N)
    v0q = compose(varpi0, w1, w2, N)
    y111 = mulp(ysum, invp(powp(v0q, 2, N), N), N)
    # Numerical cleanup: remove purely imaginary 1e-40 noise
    return {k: v for k, v in y111.items() if abs(v) > mp.mpf('1e-30')}


def verify_yukawa(N=9):
    y = yukawa111(N)
    print("=== 验证 y111(q) vs CFKMP (7.1) ===")
    # CFKMP: y111 = 9 + 540 q1 + 4860 q1^2 + 15120 q1^3 - 1080 q1 q2
    #                + 1146960 q1^2 q2 + 2700 q1 q2^2 + ...
    target = {(0, 0): 9, (1, 0): 540, (2, 0): 4860, (3, 0): 15120,
              (1, 1): -1080, (2, 1): 1146960, (1, 2): 2700}
    for key in sorted(target):
        got = y.get(key, mp.mpf(0))
        gv = mp.re(got)
        tg = target[key]
        ok = abs(gv - tg) < mp.mpf('1e-3') * max(1, abs(tg))
        print(f"  q1^{key[0]} q2^{key[1]}: got={mp.nstr(gv, 10):>14}  target={str(tg):>10}  "
              f"imag={mp.nstr(mp.im(got),3):>8}  {'OK' if ok else 'MISMATCH'}")
    return y


# ---------------------------------------------------------------------------
# 4. Two-dimensional Moebius inversion: y111 coefficients -> instanton numbers n_{jk}
# ---------------------------------------------------------------------------

def mobius(n):
    """Moebius mu(n)."""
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


def instantons_from_y111(y, dmax):
    """Invert n_{jk} from the q-expansion coefficients of y111 (j>=1, k>=0).
    y111 - 9 = sum_{j,k} j^3 n_{jk} q1^j q2^k/(1-q1^j q2^k)
             = sum_{j,k} sum_{m>=1} j^3 n_{jk} q1^{jm} q2^{km}
    let c_{a,b} = [q1^a q2^b](y111-9) = sum_{m|gcd(a,b)} (a/m)^3 n_{a/m,b/m}
    invert: (j^3 n_{jk}) = sum_{m|gcd(j,k)} mu(m) c_{j/m,k/m}
    """
    out = {}
    for j in range(1, dmax + 1):
        for k in range(0, dmax + 1):
            if j + k > dmax:
                continue
            # k=0: 0 % m == 0 always holds, gcd(j,0)=j, equivalent to m|j -- automatically covered by the general formula
            s = mp.mpf(0)
            for m in range(1, j + 1):
                if j % m == 0 and k % m == 0:
                    a, b = j // m, k // m
                    c = y.get((a, b), mp.mpf(0))
                    s += mobius(m) * mp.re(c)
            out[(j, k)] = s / (j ** 3)
    return out


def verify_instantons(dmax=7, N=None):
    if N is None:
        N = dmax + 3
    y = yukawa111(N)
    n = instantons_from_y111(y, dmax)
    # Table 7.1 cross-instanton anchors (j>=1, k>=1)
    anchor = {(1, 1): -1080, (1, 2): 2700, (1, 3): -17280, (1, 4): 154440,
              (1, 5): -1640520, (1, 6): 19369800,
              (2, 1): 143370, (2, 2): -574560, (2, 3): 5051970, (2, 4): -57879900,
              (3, 1): 204071184, (3, 2): 74810520, (3, 3): -913383000,
              (4, 1): 21772947555, (4, 2): -49933059660,
              (5, 1): 1076518252152}
    print("=== 验证瞬子数 n_{jk} vs CFKMP Table 7.1 ===")
    allok = True
    for key in sorted(anchor):
        got = n.get(key, mp.mpf(0))
        tg = anchor[key]
        # Relative-error criterion (relative for large numbers, absolute for small ones)
        err = abs(got - tg) / max(1, abs(tg))
        ok = err < mp.mpf('1e-6')
        allok = allok and ok
        print(f"  n_{{{key[0]},{key[1]}}}: got={mp.nstr(got, 12):>16}  table={str(tg):>16}  "
              f"relerr={mp.nstr(err,2):>8}  {'OK' if ok else 'MISMATCH'}")
    # Check n_{j0}=540
    print("=== 验证 n_{j,0} = 540 ===")
    for j in range(1, dmax + 1):
        got = n.get((j, 0), mp.mpf(0))
        print(f"  n_{{{j},0}} = {mp.nstr(got, 12)}")
    return n, allok


# ---------------------------------------------------------------------------
# 5. Verification: the inverted w(q) should reproduce CFKMP (6.7)
# ---------------------------------------------------------------------------

def verify_mirror(N=9):
    w1, w2 = invert_mirror(N)
    # X1 = 1/w1 = -1/q1 (1+312 q1 + 2 q2 + 10260 q1^2 - 540 q1 q2 - q2^2 - 901120 q1^3 ...)
    # Check: -q1/w1 = -1/(w1/q1) should = 1+312q1+2q2+10260q1^2-540q1q2-q2^2-901120q1^3+...
    w1q = shift_div(w1, 0, N)   # w1/q1, constant term -1
    w2q = shift_div(w2, 1, N)   # w2/q2, constant term -1
    t1 = scalep(invp(w1q, N), -1)   # -q1/w1
    t2 = scalep(invp(w2q, N), -1)   # -q2/w2
    target1 = {(0, 0): mp.mpf(1), (1, 0): mp.mpf(312), (0, 1): mp.mpf(2),
               (2, 0): mp.mpf(10260), (1, 1): mp.mpf(-540), (0, 2): mp.mpf(-1),
               (3, 0): mp.mpf(-901120), (2, 1): mp.mpf(120420), (0, 3): mp.mpf(20)}
    target2 = {(0, 0): mp.mpf(1), (1, 0): mp.mpf(180), (0, 1): mp.mpf(-6),
               (2, 0): mp.mpf(11610), (1, 1): mp.mpf(180), (0, 2): mp.mpf(27),
               (3, 0): mp.mpf(514680), (2, 1): mp.mpf(-150120), (1, 2): mp.mpf(-5040), (0, 3): mp.mpf(-164)}
    print("=== 验证 -q1/w1 vs CFKMP (6.7) ===")
    for key in sorted(target1):
        got = t1.get(key, mp.mpf(0))
        tg = target1[key]
        ok = abs(got - tg) < mp.mpf('1e-4')
        print(f"  q1^{key[0]} q2^{key[1]}: got={mp.nstr(got, 10):>16}  target={str(tg):>10}  "
              f"{'OK' if ok else 'MISMATCH'}")
    print("=== 验证 -q2/w2 vs CFKMP (6.7) ===")
    for key in sorted(target2):
        got = t2.get(key, mp.mpf(0))
        tg = target2[key]
        ok = abs(got - tg) < mp.mpf('1e-4')
        print(f"  q1^{key[0]} q2^{key[1]}: got={mp.nstr(got, 10):>16}  target={str(tg):>10}  "
              f"{'OK' if ok else 'MISMATCH'}")
    return w1, w2


if __name__ == '__main__':
    import time
    t0 = time.time()
    verify_yukawa(9)
    print()
    n, allok = verify_instantons(dmax=7, N=10)
    print(f"\nALL ANCHORS OK: {allok}")
    print(f"elapsed {time.time()-t0:.1f}s")
