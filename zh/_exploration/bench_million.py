# -*- coding: utf-8 -*-
"""端到端公平基准：传统因式分解 vs 渐近解（同语言纯 Python，输入相同，无先验支撑）。

用法：python3.11 -u bench_million.py <d>   （d 为素数）
输入 num/den 为整数系数多项式，双方共用；传统侧用 d 作次数上界，不知支撑。
新算法侧仅用 is_prime(d)（次数可观测）+ 渐近调和和，不喂支撑。
不动任何已确认算法文件。
"""
import sys, time
from decimal import Decimal, getcontext
sys.path.insert(0, '..')
from peel_fullpoint import g_coeffs_point, round_div
from bench_purelang import factor_inverse_pure

getcontext().prec = 60
GAMMA = Decimal('0.5772156649015328606065120900824024')
Z2 = Decimal('1.6449340668482264364724151666460252')


def is_prime(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    i = 3
    while i * i <= n:
        if n % i == 0: return False
        i += 2
    return True


def single_poly(d):
    num = [1]
    for s in range(1, d + 1):
        new = [0] * (len(num) + 1)
        for i, c in enumerate(num):
            new[i] += s * c
            new[i + 1] += d * c
        num = new
    den = [1] * (d + 1)
    c = 1
    for k in range(1, d + 1):
        c = c * (d - k + 1) // k
        den[k] = c
    return num, den


def harmonic_asym(n, SC):
    nd = Decimal(n)
    H1 = nd.ln() + GAMMA + Decimal(1)/(2*nd) - Decimal(1)/(12*nd**2) + Decimal(1)/(120*nd**4) - Decimal(1)/(252*nd**6)
    H2 = Z2 - Decimal(1)/nd + Decimal(1)/(2*nd**2) - Decimal(1)/(6*nd**3) + Decimal(1)/(30*nd**5) - Decimal(1)/(42*nd**7)
    return int(H1 * Decimal(SC)), int(H2 * Decimal(SC))


def recover_asym(num_i, den_i, d, P=160):
    SC = 1 << P
    g = g_coeffs_point(num_i, den_i, 2, P)
    H1, H2 = harmonic_asym(d - 1, SC)
    Sd1, Sd2 = d * H1, d * d * H2
    Fd = round_div(g[1] - g[0], Sd2 - Sd1)
    F1 = round_div(g[0] - Fd * Sd1, SC)
    return {1: F1 - Fd, d: Fd}


def main():
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 4001
    assert is_prime(d), "d 需为素数"
    e = {1: -d, d: 1}
    t0 = time.perf_counter(); num, den = single_poly(d); t_build = time.perf_counter() - t0

    t0 = time.perf_counter(); eB = factor_inverse_pure(num, den, d); tB = time.perf_counter() - t0
    t0 = time.perf_counter(); eC = recover_asym(num, den, d); tC = time.perf_counter() - t0

    ok = (eB == e and eC == e)
    ratio = tB / tC
    print(f"RESULT d={d} build={t_build:.3f}s traditional={tB:.4f}s new={tC*1e6:.1f}us "
          f"speedup={ratio:.0f}x check={'OK' if ok else 'FAIL'} eB={eB} eC={eC}", flush=True)


if __name__ == '__main__':
    main()
