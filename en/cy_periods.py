#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
cy_periods.py
=============

Module for solving the Picard-Fuchs equation of the mirror quintic,
computing period integrals, the mirror map, the Yukawa coupling, and instanton-number inversion.

This module is the **single source of data** for the entire pipeline: all training data
start from the periods generated here, and no artificially constructed functions are introduced.

Conventions (uniform across the pipeline)
-----------------------------------------
* PF operator:  L = theta^4 - 5^5 z * prod_{k=1}^{4}(theta + k/5),  theta = z d/dz.
  Equivalent form: theta^4 - 5 z (5theta+1)(5theta+2)(5theta+3)(5theta+4).
  Maximal unipotent monodromy point (MUM/LCS): z = 0; conifold point: z = 5^{-5} = 1/3125.

* Frobenius family:  varpi(z, eps) = sum_{n>=0} Gamma(5n+5eps+1)/Gamma(n+eps+1)^5 z^{n+eps}
  satisfies L varpi = O(eps^4), hence
      varpi_k(z) = (1/k!) d_eps^k varpi |_{eps=0},  k = 0,1,2,3
  are exact solutions, with varpi_1 ~ varpi_0 log z, varpi_2 ~ (1/2) varpi_0 log^2 z, ...

* Flat coordinate (LCS):  t = varpi_1 / (2 pi i varpi_0),  q = exp(2 pi i t).
  The large-volume region Im t -> +infty corresponds to z -> 0^+.

* Yukawa coupling (given directly by the PF solution, normalized to 5 as z->0):
      C_ttt(z) = 5/((2 pi i)^3 varpi_0^2) * (dz/dt)^3 / [ z^3 (1 - 5^5 z) ]
  Its q-expansion is  C_ttt = 5 + sum_{d>=1} n_d d^3 q^d/(1-q^d).

* The instanton numbers n_d are **extracted numerically** from the q-series of the PF
  Yukawa above plus Möbius inversion, not hard-coded (e.g. n_1=2875, n_2=609250 are
  printed as computed results).

Author's note: this module depends only on mpmath/numpy, not on any symbolic fitting library.
"""

from __future__ import annotations

import functools
import numpy as np
import mpmath as mp

mp.mp.dps = 60

Z_CONIFOLD = mp.mpf(1) / 3125          # 5^{-5}
KAPPA = 5                              # triple intersection number of the quintic int H^3
C2J = 50                               # c_2 . J
CHI = -200                             # Euler characteristic


# ---------------------------------------------------------------------------
# 1. epsilon-truncated Taylor jets (standard tool for Frobenius degenerate indicial roots)
# ---------------------------------------------------------------------------
class Jet:
    """Fourth-order truncated Taylor polynomial  f(eps) = sum_{k=0}^{3} c[k] eps^k."""

    __slots__ = ("c",)

    def __init__(self, c):
        self.c = [mp.mpf(0)] * 4
        for i, v in enumerate(list(c)[:4]):
            self.c[i] = mp.mpf(v)

    @staticmethod
    def const(a):
        return Jet([a, 0, 0, 0])

    def __add__(self, other):
        other = other if isinstance(other, Jet) else Jet.const(other)
        return Jet([self.c[i] + other.c[i] for i in range(4)])

    __radd__ = __add__

    def __neg__(self):
        return Jet([-v for v in self.c])

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        other = other if isinstance(other, Jet) else Jet.const(other)
        out = [mp.mpf(0)] * 4
        for i in range(4):
            if self.c[i] == 0:
                continue
            for j in range(4 - i):
                out[i + j] += self.c[i] * other.c[j]
        return Jet(out)

    __rmul__ = __mul__

    def exp(self):
        """Exponential of a jet: E' = E L'."""
        a = self.c[0]
        ea = mp.e ** a
        E = [ea, mp.mpf(0), mp.mpf(0), mp.mpf(0)]
        for n in range(1, 4):
            s = mp.mpf(0)
            for k in range(1, n + 1):
                s += k * self.c[k] * E[n - k]
            E[n] = s / n
        return Jet(E)


def _loggamma_jet(a, slope):
    """Jet of logGamma(a + slope*eps), expanded via the polygamma functions."""
    out = [mp.loggamma(a)]
    for m in range(1, 4):
        # d^m/deps^m logGamma(a+s eps) = s^m psi^{(m-1)}(a)
        out.append(slope ** m * mp.psi(m - 1, a) / mp.factorial(m))
    return Jet(out)


@functools.lru_cache(maxsize=8)
def coefficient_jets_mp(nmax: int, dps: int = 60):
    """
    Precompute the Taylor coefficients c_n^{(j)} of
    c_n(eps) = Gamma(5n+5eps+1)/Gamma(n+eps+1)^5.
    Independent of z, so this only needs to be computed once.

    Important: c_n ~ 5^{5n}/n^2 grows extremely fast (at n=200 it already far exceeds the
    float64 limit), so **mpmath must be used** to store the values; do not convert them to
    numpy float prematurely.
    Returns a tuple of tuples of mpc, with shape (nmax+1, 4).
    """
    with mp.workdps(dps):
        C = []
        for n in range(nmax + 1):
            L = _loggamma_jet(5 * n + 1, 5) - _loggamma_jet(n + 1, 1) * 5
            E = L.exp()
            C.append(tuple(E.c))
        return tuple(C)


def _needed_terms(z, precision_dps=60, cap=2000):
    """Estimate the required number of truncation terms from the convergence ratio 5^5 |z|."""
    ratio = abs(mp.mpc(z)) / Z_CONIFOLD
    if ratio >= 1:
        raise ValueError(f"|z|={abs(z)} 超出 Frobenius 级数收敛半径 5^-5")
    target = mp.mpf(10) ** (-(precision_dps - 8))
    if ratio <= 0:
        return 4
    n = int(mp.ceil(mp.log(target) / mp.log(ratio))) + 6
    return min(max(n, 8), cap)


# ---------------------------------------------------------------------------
# 2. Period integrals
# ---------------------------------------------------------------------------
def periods_mp(z, nmax=None):
    """Compute (varpi_0, varpi_1, varpi_2, varpi_3)(z) at high precision; return a list of mpmath complex numbers."""
    z = mp.mpc(z)
    if nmax is None:
        nmax = _needed_terms(z, mp.mp.dps)
    C = coefficient_jets_mp(nmax + 1, mp.mp.dps)
    logz = mp.log(z)
    lp = [mp.mpc(1), logz, logz ** 2 / 2, logz ** 3 / 6]
    out = [mp.mpc(0)] * 4
    zp = mp.mpc(1)
    for n in range(nmax + 1):
        cn = C[n]
        for k in range(4):
            s = mp.mpc(0)
            for j in range(k + 1):
                s += cn[j] * lp[k - j]
            out[k] += s * zp
        zp *= z
    return out


def periods_with_theta_mp(z, nmax=None):
    """Return both varpi_k and theta-varpi_k (don't forget the +varpi_{k-1} term)."""
    z = mp.mpc(z)
    if nmax is None:
        nmax = _needed_terms(z, mp.mp.dps)
    C = coefficient_jets_mp(nmax + 1, mp.mp.dps)
    logz = mp.log(z)
    lp = [mp.mpc(1), logz, logz ** 2 / 2, logz ** 3 / 6]
    w = [mp.mpc(0)] * 4        # varpi
    tw = [mp.mpc(0)] * 4       # theta varpi
    zp = mp.mpc(1)
    for n in range(nmax + 1):
        cn = C[n]
        for k in range(4):
            s = mp.mpc(0)
            for j in range(k + 1):
                s += cn[j] * lp[k - j]
            w[k] += s * zp
            tw[k] += n * s * zp
        zp *= z
    for k in range(1, 4):
        tw[k] += w[k - 1]      # theta ( ... eps^k ): the term that lowers the power by one
    return w, tw


def periods_fast(z, nmax=None, dps=45):
    """
    Fast version for batch data generation: still uses mpmath internally (to avoid
    coefficient overflow) but keeps only 45 digits of precision, then converts to
    numpy complex128 at the end. With nmax=None the truncation is chosen adaptively
    from dps.
    """
    with mp.workdps(dps):
        z = mp.mpc(z)
        if nmax is None:
            nmax = _needed_terms(z, dps)
        w = periods_mp(z, nmax)
        return np.array([complex(v) for v in w])


# ---------------------------------------------------------------------------
# 3. Mirror map and Yukawa coupling
# ---------------------------------------------------------------------------
TWO_PI_I = 2j * mp.pi


def mirror_map_mp(z):
    """Return (t, q, varpi_0)."""
    w = periods_mp(z)
    t = w[1] / (TWO_PI_I * w[0])
    q = mp.e ** (TWO_PI_I * t)
    return t, q, w[0]


def mirror_map_fast(z, nmax=220):
    w = periods_fast(z, nmax)
    t = w[1] / (2j * np.pi * w[0])
    q = np.exp(2j * np.pi * t)
    return t, q, w[0]


def yukawa_mp(z):
    """C_ttt(z), built from the PF periods and their derivatives; tends to 5 as z->0."""
    w, tw = periods_with_theta_mp(z)
    dtdz = (tw[1] * w[0] - w[1] * tw[0]) / (TWO_PI_I * w[0] ** 2 * z)
    dzdz = 1 / dtdz
    pref = mp.mpf(5) / ((TWO_PI_I) ** 3 * w[0] ** 2)
    return pref * dzdz ** 3 / (z ** 3 * (1 - 3125 * z))


def yukawa_q_series(z_values, K=8):
    """
    Sample several points on the real axis z in (0, 5^-5), compute C_ttt(q), and
    least-squares fit
        C_ttt(q) - 5 = sum_{k=1}^{K} c_k q^k.
    Returns (q_points, C_points, c_k).
    """
    zs = [mp.mpf(z) for z in z_values]
    qs, Cs = [], []
    for z in zs:
        t, q, _ = mirror_map_mp(z)
        qs.append(q)
        Cs.append(yukawa_mp(z))
    # The Vandermonde condition number is huge: the caller must set a high enough precision (>=160 dps).
    rows, rhs = [], []
    for q, C in zip(qs, Cs):
        rows.append([q ** k for k in range(1, K + 1)])
        rhs.append(C - 5)
    A = mp.matrix(rows)
    b = mp.matrix(rhs)
    ck, _res = mp.qr_solve(A, b)
    return qs, Cs, list(ck)


def mobius(mu, nu):
    """Integer Möbius function mu(nu)."""
    if nu < 1:
        return 0
    n, cnt = nu, 0
    p = 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            cnt += 1
            if n % p == 0:
                return 0
            while n % p == 0:
                n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        cnt += 1
    return -1 if cnt % 2 else 1


def instanton_numbers(K=6, z_lo="1e-8", z_hi="3e-5", npts=30, dps=300):
    """
    Extract Gopakumar-Vafa instanton numbers n_d (d=1..K) from the PF Yukawa.

    Relation:  c_k = sum_{d|k} n_d d^3  =>  n_k = (1/k^3) sum_{d|k} mu(k/d) c_d.
    Since the powers of q span many orders of magnitude, 200-digit precision and
    QR decomposition are used throughout.
    """
    with mp.workdps(dps):
        zlo, zhi = mp.mpf(z_lo), mp.mpf(z_hi)
        zs = [zlo * (zhi / zlo) ** (mp.mpf(i) / (npts - 1)) for i in range(npts)]
        _, _, ck = yukawa_q_series(zs, K=K)
        nd = []
        for k in range(1, K + 1):
            s = mp.mpf(0)
            for d in range(1, k + 1):
                if k % d == 0:
                    s += mobius(0, k // d) * ck[d - 1]
            nd.append(s / k ** 3)
        return nd, ck


# ---------------------------------------------------------------------------
# 4. Kähler potential and metric constructed from PF data (the sole "ground truth" source)
# ---------------------------------------------------------------------------
def polylog_series(k, z, M=40):
    """Li_k(z) = sum_{m>=1} z^m / m^k, with fast convergence for |z| <~ 0.01."""
    z = np.asarray(z, dtype=np.complex128)
    m = np.arange(1, M + 1, dtype=np.float64)
    return np.sum(z[..., None] ** m.astype(int) / m ** k, axis=-1)


class QuinticMetric:
    """
    Construct the Kähler potential and metric from the prepotential derived from PF data.

    F(t) = (5/6) t^3 + (11/4) t^2 - (25/12) t + (1/(2 pi i)^3) sum_d n_d Li_3(q^d)
    (the quadratic and linear terms cancel exactly in e^{-K}; the constant zeta(3) chi
    term is negligible at large volume, see the report)

    Special geometry:  X^0=1, X^1=t,
        e^{-K} = -i ( \bar X^I F_I - X^I \bar F_I )
               = (20/3) y^3 + (1/(2 pi^3)) sum_d n_d Re Li_3(q^d)
                             + (y/pi^2) sum_d d n_d Re Li_2(q^d)
    where t = x + i y, q = exp(2 pi i t).

    Metric:  g_{t\bar t} = d_t d_{\bar t} K = (1/4)(d_x^2 + d_y^2) K,
    differentiated analytically using polylogarithm identities (not numerical differences).
    """

    def __init__(self, n_d, dmax=None):
        if dmax is not None:
            n_d = n_d[:dmax]
        self.n = np.array([float(getattr(v, "real", v)) for v in n_d], dtype=np.float64)
        self.d = np.arange(1, len(self.n) + 1, dtype=np.float64)
        self.alpha = 1.0 / (2.0 * np.pi ** 3)
        self.beta = 1.0 / np.pi ** 2

    def quantities(self, t, M=40):
        """Return E, lapE, dxE, dyE (e^{-K} and its derivatives); t may be a complex array."""
        t = np.asarray(t, dtype=np.complex128)
        x, y = t.real, t.imag
        z = np.exp(2j * np.pi * self.d[:, None] * t[None, :])   # (D, N)
        L3 = polylog_series(3, z, M)
        L2 = polylog_series(2, z, M)
        L1 = polylog_series(1, z, M)
        n = self.n[:, None]
        d = self.d[:, None]

        E = (20.0 / 3.0) * y ** 3 \
            + self.alpha * np.sum(n * L3.real, axis=0) \
            + self.beta * np.sum(d * n * y * L2.real, axis=0)

        # Li_k is a holomorphic function of q^d, so (d_x^2+d_y^2) Li_k = 0;
        # only the explicit factors of y contribute.
        lapE = 40.0 * y \
            - (4.0 / np.pi) * np.sum(d ** 2 * n * L1.real, axis=0)

        # 2 pi alpha = beta, so the two ReLi_2 terms cancel exactly
        dxE = -2.0 * np.pi * self.alpha * np.sum(d * n * L2.imag, axis=0) \
              - 2.0 * np.pi * self.beta * y * np.sum(d ** 2 * n * L1.imag, axis=0)
        dyE = 20.0 * y ** 2 \
              - (2.0 * y / np.pi) * np.sum(d ** 2 * n * L1.real, axis=0)

        return E, lapE, dxE, dyE

    def eK_inv(self, t, M=40):
        return self.quantities(t, M)[0]

    def metric(self, t, M=40):
        """g_{t tbar} = -(1/4)[ lapE/E - ((dxE)^2+(dyE)^2)/E^2 ]."""
        E, lapE, dxE, dyE = self.quantities(t, M)
        return -0.25 * (lapE / E - (dxE ** 2 + dyE ** 2) / E ** 2)

    def metric_tree(self, t):
        return 3.0 / (4.0 * np.asarray(t).imag ** 2)

    def scalar_curvature(self, t, h=1e-4, M=40):
        """
        Scalar curvature R = - g^{t tbar} d_t d_tbar log g.
        Differentiate with complex steps: d_t d_tbar = (1/4)(d_x^2+d_y^2), second-order central difference.
        """
        t = np.asarray(t, dtype=np.complex128)
        g0 = self.metric(t, M)
        out = np.empty_like(t)
        for i, ti in enumerate(t):
            f = lambda s: np.log(np.maximum(self.metric(np.array([s]), M)[0], 1e-300))
            d2 = (f(ti + h) + f(ti - h) + f(ti + 1j * h) + f(ti - 1j * h) - 4 * f(ti)) / h ** 2
            out[i] = -0.25 * d2 / g0[i]
        return out


# ---------------------------------------------------------------------------
# 5. Self-check
# ---------------------------------------------------------------------------
def _selftest():
    print("=" * 68)
    print("cy_periods.py 自检")
    print("=" * 68)
    z = mp.mpf("1e-6")
    w = periods_mp(z)
    print(f"z = {mp.nstr(z,6)}  varpi_0 = {mp.nstr(w[0], 20)}")
    print(f"  varpi_1/varpi_0 - log z = {mp.nstr(w[1]/w[0] - mp.log(z), 12)}")
    t, q, _ = mirror_map_mp(z)
    print(f"  t = {mp.nstr(t, 16)},  q = {mp.nstr(q, 12)}")
    C = yukawa_mp(z)
    print(f"  C_ttt(z->0) = {mp.nstr(C, 20)}   (期望 5)")

    nd, ck = instanton_numbers(K=6)
    print("\n从 PF Yukawa 反演的瞬子数 (用 K=6 拟合以吸收高阶尾项):")
    known = [2875, 609250, 317206375, 242467530000]
    for i, (v, ref) in enumerate(zip(nd[:4], known)):
        rel = abs(v.real - ref) / ref
        print(f"  n_{i+1} = {mp.nstr(v.real, 16)}   已知 = {ref}"
              f"   相对偏差 = {mp.nstr(rel, 4)}")
    print("  注: n_5,n_6 受级数截断与条件数限制不可靠，本管线只使用前 4 项。")

    gm = QuinticMetric(nd, dmax=4)
    for tt in [0.3 + 1.5j, 0.0 + 1.3j, 0.7 + 3.0j]:
        g = float(gm.metric(np.array([tt]))[0])
        g0 = float(gm.metric_tree(np.array([tt]))[0])
        print(f"  t={tt}:  g={g:.10e}  g_tree={g0:.10e}  (g/g_tree-1)={g/g0-1:+.3e}")


if __name__ == "__main__":
    _selftest()
