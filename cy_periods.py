#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
cy_periods.py
=============

镜像五次超曲面 (mirror quintic) 的 Picard-Fuchs 方程求解、周期积分、
镜像映射、Yukawa 耦合与瞬子数反演模块。

本模块是整个管线的**数据唯一来源**：所有训练数据都从这里生成的周期出发，
不引入任何人为构造的函数。

约定 (全管线统一)
-----------------
* PF 算子:  L = theta^4 - 5^5 z * prod_{k=1}^{4}(theta + k/5),  theta = z d/dz.
  等价写法: theta^4 - 5 z (5theta+1)(5theta+2)(5theta+3)(5theta+4).
  最大幺正单值点 (MUM/LCS): z = 0; 锥形奇点 (conifold): z = 5^{-5} = 1/3125.

* Frobenius 族:  varpi(z, eps) = sum_{n>=0} Gamma(5n+5eps+1)/Gamma(n+eps+1)^5 z^{n+eps}
  满足 L varpi = O(eps^4)，因此
      varpi_k(z) = (1/k!) d_eps^k varpi |_{eps=0},  k = 0,1,2,3
  是精确解，且 varpi_1 ~ varpi_0 log z, varpi_2 ~ (1/2) varpi_0 log^2 z, ...

* 平坦坐标 (LCS):  t = varpi_1 / (2 pi i varpi_0),  q = exp(2 pi i t).
  大体积区 Im t -> +infty 对应 z -> 0^+.

* Yukawa 耦合 (由 PF 解直接给出, 归一化使 z->0 时为 5):
      C_ttt(z) = 5/((2 pi i)^3 varpi_0^2) * (dz/dt)^3 / [ z^3 (1 - 5^5 z) ]
  其 q-展开为  C_ttt = 5 + sum_{d>=1} n_d d^3 q^d/(1-q^d).

* 瞬子数 n_d 由上述 PF Yukawa 的 q-级数 + Möbius 反演**数值提取**，
  不硬编码（例如 n_1=2875, n_2=609250 会作为计算结果输出）。

作者注: 本模块只依赖 mpmath/numpy，不依赖任何符号拟合库。
"""

from __future__ import annotations

import functools
import numpy as np
import mpmath as mp

mp.mp.dps = 60

Z_CONIFOLD = mp.mpf(1) / 3125          # 5^{-5}
KAPPA = 5                              # 五次超曲面三重交点数 int H^3
C2J = 50                               # c_2 . J
CHI = -200                             # Euler 示性数


# ---------------------------------------------------------------------------
# 1. epsilon-截断 Taylor  jets  (Frobenius 退化指标根的标准工具)
# ---------------------------------------------------------------------------
class Jet:
    """四阶截断 Taylor 多项式  f(eps) = sum_{k=0}^{3} c[k] eps^k."""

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
        """jet 的指数: E' = E L'."""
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
    """logGamma(a + slope*eps) 的 jet, 用多 Gamma 函数展开."""
    out = [mp.loggamma(a)]
    for m in range(1, 4):
        # d^m/deps^m logGamma(a+s eps) = s^m psi^{(m-1)}(a)
        out.append(slope ** m * mp.psi(m - 1, a) / mp.factorial(m))
    return Jet(out)


@functools.lru_cache(maxsize=8)
def coefficient_jets_mp(nmax: int, dps: int = 60):
    """
    预计算 c_n(eps) = Gamma(5n+5eps+1)/Gamma(n+eps+1)^5 的 Taylor 系数 c_n^{(j)}.
    与 z 无关，只需算一次。

    重要: c_n ~ 5^{5n}/n^2 增长极快 (n=200 时已远超 float64 上限)，
    因此**必须**用 mpmath 保存，不能提前转成 numpy float。
    返回 tuple of tuple(mpc)，shape (nmax+1, 4).
    """
    with mp.workdps(dps):
        C = []
        for n in range(nmax + 1):
            L = _loggamma_jet(5 * n + 1, 5) - _loggamma_jet(n + 1, 1) * 5
            E = L.exp()
            C.append(tuple(E.c))
        return tuple(C)


def _needed_terms(z, precision_dps=60, cap=2000):
    """按收敛比 5^5 |z| 估计所需截断项数."""
    ratio = abs(mp.mpc(z)) / Z_CONIFOLD
    if ratio >= 1:
        raise ValueError(f"|z|={abs(z)} 超出 Frobenius 级数收敛半径 5^-5")
    target = mp.mpf(10) ** (-(precision_dps - 8))
    if ratio <= 0:
        return 4
    n = int(mp.ceil(mp.log(target) / mp.log(ratio))) + 6
    return min(max(n, 8), cap)


# ---------------------------------------------------------------------------
# 2. 周期积分
# ---------------------------------------------------------------------------
def periods_mp(z, nmax=None):
    """高精度计算 (varpi_0, varpi_1, varpi_2, varpi_3)(z)，返回 mpmath 复数列表."""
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
    """同时返回 varpi_k 与 theta-varpi_k ( didn't forget the +varpi_{k-1} )."""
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
        tw[k] += w[k - 1]      # theta ( ... eps^k ) 的降次项
    return w, tw


def periods_fast(z, nmax=None, dps=45):
    """
    批量数据生成用快速版: 内部仍用 mpmath (避免系数溢出)，但只保留 45 位精度，
    最后转成 numpy complex128.  nmax=None 时按 dps 自适应截断。
    """
    with mp.workdps(dps):
        z = mp.mpc(z)
        if nmax is None:
            nmax = _needed_terms(z, dps)
        w = periods_mp(z, nmax)
        return np.array([complex(v) for v in w])


# ---------------------------------------------------------------------------
# 3. 镜像映射与 Yukawa 耦合
# ---------------------------------------------------------------------------
TWO_PI_I = 2j * mp.pi


def mirror_map_mp(z):
    """返回 (t, q, varpi_0)."""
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
    """C_ttt(z)，由 PF 周期及其导数构造，z->0 时 -> 5."""
    w, tw = periods_with_theta_mp(z)
    dtdz = (tw[1] * w[0] - w[1] * tw[0]) / (TWO_PI_I * w[0] ** 2 * z)
    dzdz = 1 / dtdz
    pref = mp.mpf(5) / ((TWO_PI_I) ** 3 * w[0] ** 2)
    return pref * dzdz ** 3 / (z ** 3 * (1 - 3125 * z))


def yukawa_q_series(z_values, K=8):
    """
    在实轴 z in (0, 5^-5) 上取若干点，计算 C_ttt(q)，最小二乘拟合
        C_ttt(q) - 5 = sum_{k=1}^{K} c_k q^k.
    返回 (q_points, C_points, c_k).
    """
    zs = [mp.mpf(z) for z in z_values]
    qs, Cs = [], []
    for z in zs:
        t, q, _ = mirror_map_mp(z)
        qs.append(q)
        Cs.append(yukawa_mp(z))
    # Vandermonde 条件数极大: 调用方需设置足够高的精度(>=160 dps).
    rows, rhs = [], []
    for q, C in zip(qs, Cs):
        rows.append([q ** k for k in range(1, K + 1)])
        rhs.append(C - 5)
    A = mp.matrix(rows)
    b = mp.matrix(rhs)
    ck, _res = mp.qr_solve(A, b)
    return qs, Cs, list(ck)


def mobius(mu, nu):
    """整数 Möbius 函数 mu(nu)."""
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
    从 PF Yukawa 提取 Gopakumar-Vafa 瞬子数 n_d (d=1..K).

    关系:  c_k = sum_{d|k} n_d d^3  =>  n_k = (1/k^3) sum_{d|k} mu(k/d) c_d.
    由于 q 的幂次跨越多个数量级，全程使用 200 位精度 + QR 分解。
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
# 4. 由 PF 数据构造的 Kähler 势与度规 (唯一"真值"来源)
# ---------------------------------------------------------------------------
def polylog_series(k, z, M=40):
    """Li_k(z) = sum_{m>=1} z^m / m^k，适用于 |z| <~ 0.01 的快速收敛."""
    z = np.asarray(z, dtype=np.complex128)
    m = np.arange(1, M + 1, dtype=np.float64)
    return np.sum(z[..., None] ** m.astype(int) / m ** k, axis=-1)


class QuinticMetric:
    """
    从 PF 推出的 prepotential 构造 Kähler 势与度规。

    F(t) = (5/6) t^3 + (11/4) t^2 - (25/12) t + (1/(2 pi i)^3) sum_d n_d Li_3(q^d)
    (二次/一次项在 e^{-K} 中精确抵消；常数 zeta(3) chi 项在大体积可忽略，见报告)

    特殊几何:  X^0=1, X^1=t,
        e^{-K} = -i ( \bar X^I F_I - X^I \bar F_I )
               = (20/3) y^3 + (1/(2 pi^3)) sum_d n_d Re Li_3(q^d)
                             + (y/pi^2) sum_d d n_d Re Li_2(q^d)
    其中 t = x + i y, q = exp(2 pi i t).

    度规:  g_{t\bar t} = d_t d_{\bar t} K = (1/4)(d_x^2 + d_y^2) K,
    用 polylog 的微分恒等式解析求导 (非数值差分)。
    """

    def __init__(self, n_d, dmax=None):
        if dmax is not None:
            n_d = n_d[:dmax]
        self.n = np.array([float(getattr(v, "real", v)) for v in n_d], dtype=np.float64)
        self.d = np.arange(1, len(self.n) + 1, dtype=np.float64)
        self.alpha = 1.0 / (2.0 * np.pi ** 3)
        self.beta = 1.0 / np.pi ** 2

    def quantities(self, t, M=40):
        """返回 E, lapE, dxE, dyE (e^{-K} 及其导数), t 可为复数数组."""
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

        # Li_k 是 q^d 的全纯函数, (d_x^2+d_y^2) Li_k = 0;
        # 只有显含的 y 因子贡献.
        lapE = 40.0 * y \
            - (4.0 / np.pi) * np.sum(d ** 2 * n * L1.real, axis=0)

        # 2 pi alpha = beta, 使 ReLi_2 的两项精确抵消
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
        标量曲率 R = - g^{t tbar} d_t d_tbar log g.
        用复步长求导: d_t d_tbar = (1/4)(d_x^2+d_y^2), 二阶中心差分.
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
# 5. 自检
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
