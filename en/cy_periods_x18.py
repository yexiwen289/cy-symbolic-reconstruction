"""
cy_periods_x18.py — two-parameter PF periods, mirror map, Yukawa for X_18(1,1,1,6,9)
=====================================================================
Strictly from CFKMP II (Candelas-Font-Katz-Morrison, hep-th/9403187,
Nucl.Phys.B429:626-674, 1994).

Goal: generate Yukawa q-expansion coefficients from PF data and obtain instanton numbers n_{jk} via 2D Möbius inversion,
reproducing Table 7.1 (j+k<=7) and pushing into the literature-blank region j+k>=8.

Key reformulation (the core trick of this module):
    let X1 = (18 psi)^6/(3 phi), X2 = (3 phi)^3  (CFKMP (6.5))
    then u_k(X2) = U_k(phi)/phi^k is a polynomial in X2^{-1} (pure rational coefficients),
    likewise \tilde u_k and nu_k are polynomials in X2^{-1} (rational + harmonic-number coefficients).
    Hence varpi_0 and the mirror map are entirely formal power series in X1^{-1}, X2^{-1}, with no radicals and amenable to high-precision numerics.
"""
from __future__ import annotations
import functools
import mpmath as mp

# ---------------------------------------------------------------------------
# 1. composite quantities and harmonic numbers
# ---------------------------------------------------------------------------

@functools.lru_cache(maxsize=None)
def H(n):
    """Harmonic number H_n = sum_{i=1}^n 1/i, H_0=0, return mp.mpf."""
    n = int(n)
    if n <= 0:
        return mp.mpf(0)
    return mp.mpf(sum(mp.mpf(1) / i for i in range(1, n + 1)))


@functools.lru_cache(maxsize=None)
def Ck(k):
    """(-1)^k times the GKZ coefficient (6k)!/(k! (2k)! (3k)!)."""
    k = int(k)
    return (-1) ** k * mp.factorial(6 * k) / (mp.factorial(k) * mp.factorial(2 * k) * mp.factorial(3 * k))


# ---------------------------------------------------------------------------
# 2. u_k, \tilde u_k, nu_k as polynomials in X2^{-1} (dict: n -> coeff of X2^{-n})
#    source: CFKMP (4.3),(4.29),(6.5)
# ---------------------------------------------------------------------------

@functools.lru_cache(maxsize=None)
def u_k(k):
    """U_k(phi)/phi^k = sum_{n=0}^{floor(k/3)} (-1)^n k!/[(n!)^3 (k-3n)!] X2^{-n}."""
    k = int(k)
    out = {}
    for n in range(0, k // 3 + 1):
        out[n] = (-1) ** n * mp.factorial(k) / (mp.factorial(n) ** 3 * mp.factorial(k - 3 * n))
    return out


@functools.lru_cache(maxsize=None)
def A_k(k):
    """A_k = 6 Psi(6k+1)-3 Psi(3k+1)-2 Psi(2k+1)-Psi(k+1) = 6H_{6k}-3H_{3k}-2H_{2k}-H_k."""
    k = int(k)
    return 6 * H(6 * k) - 3 * H(3 * k) - 2 * H(2 * k) - H(k)


@functools.lru_cache(maxsize=None)
def Y_k(k):
    """phi^{-k} Y_k = k! sum_{n=0}^{floor(k/3)} (-1)^n [H_k - H_n]/[(n!)^3 (k-3n)!] X2^{-n}."""
    k = int(k)
    out = {}
    for n in range(0, k // 3 + 1):
        out[n] = (mp.factorial(k) * (-1) ** n * (H(k) - H(n))
                  / (mp.factorial(n) ** 3 * mp.factorial(k - 3 * n)))
    return out


@functools.lru_cache(maxsize=None)
def N_k(k):
    """phi^{-k} N_k, last line of CFKMP (4.29)."""
    k = int(k)
    out = {}
    # first sum: n=0..floor(k/3)
    for n in range(0, k // 3 + 1):
        val = (mp.factorial(k) * (-1) ** n * (H(n) - H(k - 3 * n))
               / (mp.factorial(n) ** 3 * mp.factorial(k - 3 * n)))
        out[n] = out.get(n, 0) + val
    # second sum: n=floor(k/3)+1..inf, (3n-k-1)!/(n!)^3, converges fast
    n = k // 3 + 1
    while True:
        val = (mp.factorial(k) * (-1) ** (k + 1) * mp.factorial(3 * n - k - 1)
               / mp.factorial(n) ** 3)
        if abs(val) < mp.mpf('1e-60') * max(1, abs(out.get(n, 0))):
            break
        out[n] = out.get(n, 0) + val
        n += 1
        if n > k + 40:
            break
    return out


def scale_add(d1, d2, a=1, b=1):
    """Return a*d1 + b*d2 (dict merge)."""
    out = {}
    for n, c in d1.items():
        out[n] = out.get(n, 0) + a * c
    for n, c in d2.items():
        out[n] = out.get(n, 0) + b * c
    return out


@functools.lru_cache(maxsize=None)
def utilde_k(k):
    """phi^{-k}(A_k U_k + Y_k + N_k)."""
    k = int(k)
    if k == 0:
        return {}
    d = {n: A_k(k) * c for n, c in u_k(k).items()}
    d = scale_add(d, Y_k(k))
    d = scale_add(d, N_k(k))
    return d


@functools.lru_cache(maxsize=None)
def nu_k(k):
    """phi^{-k} N_k."""
    return N_k(int(k))


# ---------------------------------------------------------------------------
# 3. evaluation: varpi_0(X1,X2) and mirror map q1,q2 (CFKMP (4.2),(6.6))
# ---------------------------------------------------------------------------

def poly_eval_X2(poly, X2, dps=80):
    """Evaluate using poly (n->coeff of X2^{-n}) at X2."""
    x2inv = 1 / X2
    total = mp.mpf(0)
    # Horner from high to low degree
    if not poly:
        return mp.mpf(0)
    nmax = max(poly)
    acc = mp.mpf(0)
    for n in range(nmax, -1, -1):
        acc = acc * x2inv + poly.get(n, mp.mpf(0))
    return acc


def varpi0(X1, X2, kmax=40):
    """Fundamental period varpi_0(X1,X2) = sum_k Ck * u_k(X2) / X1^k."""
    x1inv = 1 / X1
    total = mp.mpf(0)
    x1p = mp.mpf(1)
    for k in range(0, kmax + 1):
        ck = Ck(k)
        if abs(ck) < mp.mpf('1e-80'):
            continue
        total += ck * poly_eval_X2(u_k(k), X2) * x1p
        x1p *= x1inv
    return total


def q_of_X(X1, X2, kmax=40):
    """Mirror map q1,q2 = f(X1,X2), CFKMP (6.6)."""
    w0 = varpi0(X1, X2, kmax)
    x1inv = 1 / X1
    S1 = mp.mpf(0); S2 = mp.mpf(0)
    x1p = mp.mpf(1)
    for k in range(0, kmax + 1):
        ck = Ck(k)
        S1 += ck * poly_eval_X2(utilde_k(k), X2) * x1p
        S2 += ck * poly_eval_X2(nu_k(k), X2) * x1p
        x1p *= x1inv
    q1 = -x1inv * mp.exp(S1 / w0)
    q2 = -(1 / X2) * mp.exp(-3 * S2 / w0)
    return q1, q2


# ---------------------------------------------------------------------------
# 4. Yukawa (explicit formula before CFKMP (7.2)) + chain rule to flat coordinates
# ---------------------------------------------------------------------------

def yukawa_psi_phi(X1, X2, kmax=40):
    """Return (y_ppp, y_ppf, y_pff, y_fff) in psi,phi coordinates (CFKMP 7.2)."""
    phi = phi_of_X2(X2)                   # (3 phi)^3 = X2, physical branch
    phitilde = phi * (1 + X1 / 864)       # rho^6 = phi X1 / 432, tilde = phi + rho^6/2
    denom = phitilde ** 3 - 1
    p18 = (3 * phi * X1) ** (mp.mpf(1) / 6)  # 18 psi = (3 phi X1)^{1/6}; phi,X1<0 => positive real
    yppp = -1j * p18 ** 15 / (1536 * mp.pi ** 3 * denom)
    yppf = -1j * p18 ** 10 / (128 * mp.pi ** 3 * denom)
    ypff = -3j * p18 ** 5 / (32 * mp.pi ** 3 * denom)
    yfff = -9j / (8 * mp.pi ** 3) * (1 / denom - 1 / (phi ** 3 - 1))
    return yppp, yppf, ypff, yfff


def yukawa_flat(q1, q2, X1, X2, kmax=40, h=None):
    """Numerically chain-rule the Yukawa coupling to (t1,t2) flat coordinates; return (y111,y112,y122,y222)."""
    if h is None:
        h = mp.mpf('1e-20')
    w0 = varpi0(X1, X2, kmax)

    # d ln X_i / d t_a = 2 pi i q_a d ln X_i / d q_a; use numerical derivative of X(q)
    # instead: compute the Jacobian dq/dX first, then invert to get dX/dq
    def jac(qa, qb):
        e = mp.mpf('1e-15') * abs(qa)
        q1p, q2p = q_of_X(X1 + e, X2, kmax)
        q1m, q2m = q_of_X(X1 - e, X2, kmax)
        dq1_dX1 = (q1p - q1m) / (2 * e)
        dq2_dX1 = (q2p - q2m) / (2 * e)
        e2 = mp.mpf('1e-15') * abs(qb)
        q1p, q2p = q_of_X(X1, X2 + e2, kmax)
        q1m, q2m = q_of_X(X1, X2 - e2, kmax)
        dq1_dX2 = (q1p - q1m) / (2 * e2)
        dq2_dX2 = (q2p - q2m) / (2 * e2)
        return mp.matrix([[dq1_dX1, dq1_dX2], [dq2_dX1, dq2_dX2]])

    J = jac(q1, q2)
    Jinv = mp.inverse(J)   # dX_i/dq_a
    # dX_i/dt_a = 2 pi i q_a dX_i/dq_a
    dX_dt = mp.matrix(2, 2)
    for i in range(2):
        for a in range(2):
            qa = q1 if a == 0 else q2
            dX_dt[i, a] = 2 * mp.pi * 1j * qa * Jinv[i, a]

    # d psi/dt_a, d phi/dt_a  via log relations
    def dpsidt(a):
        return (dX_dt[0, a] / X1 + dX_dt[1, a] / (3 * X2)) / 6 / ((3 * phi(X2)) if False else 1)
    # directly: psi = (3 phi X1)^{1/6}/18, ln psi = (ln X1 + (1/3) ln X2)/6 + const
    def dpsidt2(a):
        return (mp.mpf(1) / 6) * (dX_dt[0, a] / X1 + (mp.mpf(1) / 3) * dX_dt[1, a] / X2)  # = dpsi/psi
    def dphidt(a):
        return (mp.mpf(1) / 3) * dX_dt[1, a] / X2  # = dphi/phi

    p18 = (3 * phi_of_X2(X2) * X1) ** (mp.mpf(1) / 6)
    psival = p18 / 18
    phival = phi_of_X2(X2)
    # dpsi/dt_a = psi * dlnpsi/dt_a
    A = [psival * dpsidt2(a) for a in range(2)]  # dpsi/dt1, dpsi/dt2
    B = [phival * dphidt(a) for a in range(2)]   # dphi/dt1, dphi/dt2

    yppp, yppf, ypff, yfff = yukawa_psi_phi(X1, X2, kmax)
    out = []
    for a in range(2):
        for b in range(a, 2):
            for c in range(b, 2):
                val = (yppp * A[a] * A[b] * A[c]
                       + yppf * (A[a] * A[b] * B[c] + A[a] * B[b] * A[c] + B[a] * A[b] * A[c])
                       + ypff * (A[a] * B[b] * B[c] + B[a] * A[b] * B[c] + B[a] * B[b] * A[c])
                       + yfff * B[a] * B[b] * B[c])
                out.append(val / w0 ** 2)
    # order: (a,b,c) = (0,0,0),(0,0,1),(0,1,1),(1,1,1)
    return out


def phi_of_X2(X2):
    """Take the CFKMP physical branch: for X2<0 (large volume q>0), phi is the negative real root.
    (3 phi)^3 = X2. For X2<0, take the real negative root among three: phi = -|X2/27|^{1/3},
    corresponding to rho^6 = -phi > 0 and arg(phi)=pi (continuous extension on the boundary of the (0,2pi/3) sector)."""
    if isinstance(X2, mp.mpc) or X2 < 0:
        # negative real root: (3phi)^3 = X2 < 0  =>  phi = -(|X2|/27)^{1/3}
        try:
            return -((-X2) / 27) ** (mp.mpf(1) / 3)
        except Exception:
            return (X2 / 27) ** (mp.mpf(1) / 3)
    return (X2 / 27) ** (mp.mpf(1) / 3)


# ---------------------------------------------------------------------------
# 5. self-check
# ---------------------------------------------------------------------------
if __name__ == '__main__':
    mp.mp.dps = 40
    print("=== 验证 u_k(X2) ===")
    for k in [1, 2, 3, 4]:
        print(f"u_{k} = {u_k(k)}")
    print("\n=== 验证镜像映射反演 (6.7): q1,q2 -> X1,X2 ===")
    # take small q, use leading X ~ -1/q from (6.7) as initial value, Newton inversion
    for q1t, q2t in [(mp.mpf('0.001'), mp.mpf('0.001')), (mp.mpf('0.002'), mp.mpf('0.0005'))]:
        X1, X2 = -1 / q1t, -1 / q2t
        for it in range(30):
            f1, f2 = q_of_X(X1, X2)
            e = mp.mpf('1e-12')
            a11 = (q_of_X(X1 + e, X2)[0] - q_of_X(X1 - e, X2)[0]) / (2 * e)
            a12 = (q_of_X(X1, X2 + e)[0] - q_of_X(X1, X2 - e)[0]) / (2 * e)
            a21 = (q_of_X(X1 + e, X2)[1] - q_of_X(X1 - e, X2)[1]) / (2 * e)
            a22 = (q_of_X(X1, X2 + e)[1] - q_of_X(X1, X2 - e)[1]) / (2 * e)
            J = mp.matrix([[a11, a12], [a21, a22]])
            d = mp.lu_solve(J, mp.matrix([f1 - q1t, f2 - q2t]))
            X1 -= d[0]; X2 -= d[1]
            if max(abs(d[0]), abs(d[1])) < mp.mpf('1e-25'):
                break
        q1c, q2c = q_of_X(X1, X2)
        print(f"q=({q1t},{q2t}) -> X1={mp.nstr(X1,12)}, X2={mp.nstr(X2,12)}, "
              f"err=({mp.nstr(abs(q1c-q1t),3)},{mp.nstr(abs(q2c-q2t),3)})")
