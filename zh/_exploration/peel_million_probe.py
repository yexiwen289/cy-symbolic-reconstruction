# -*- coding: utf-8 -*-
"""探路（重写）：整数闭式构造单列模型，验证渐近解正确性 + 微基准。

不动任何已确认算法文件。只读 import g_coeffs_point / round_div。
单列 e={1:-d, d:1}：R(n)=P_d(n)/(n+1)^d, P_d(n)=prod_{s=1}^d(dn+s)。
num=P_d 整数系数（低->高），den=(n+1)^d 二项式系数。与传统侧输入一致。
"""
import sys, time
from decimal import Decimal, getcontext
sys.path.insert(0, '..')
from peel_fullpoint import g_coeffs_point, round_div

getcontext().prec = 60


def is_prime(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    i = 3
    while i * i <= n:
        if n % i == 0: return False
        i += 2
    return True


def single_poly(d):
    """整数闭式：num=P_d(n)=prod(dn+s), den=(n+1)^d。O(d^2) 整数。"""
    num = [1]
    for s in range(1, d + 1):
        new = [0] * (len(num) + 1)
        for i, c in enumerate(num):
            new[i] += s * c          # 乘常数项 s
            new[i + 1] += d * c      # 乘 dn 项
        num = new
    den = [1] * (d + 1)
    c = 1
    for k in range(1, d + 1):
        c = c * (d - k + 1) // k
        den[k] = c
    return num, den


GAMMA = Decimal('0.5772156649015328606065120900824024')
Z2 = Decimal('1.6449340668482264364724151666460252')


def harmonic_asym(n, SC):
    """H_n^(1), H_n^(2) 欧拉-麦克劳林定点整数。O(1)。"""
    nd = Decimal(n)
    H1 = nd.ln() + GAMMA + Decimal(1)/(2*nd) - Decimal(1)/(12*nd**2) + Decimal(1)/(120*nd**4) - Decimal(1)/(252*nd**6)
    H2 = Z2 - Decimal(1)/nd + Decimal(1)/(2*nd**2) - Decimal(1)/(6*nd**3) + Decimal(1)/(30*nd**5) - Decimal(1)/(42*nd**7)
    return int(H1 * Decimal(SC)), int(H2 * Decimal(SC))


def recover_asym(num_i, den_i, d, P=160):
    SC = 1 << P
    t0 = time.perf_counter()
    g = g_coeffs_point(num_i, den_i, 2, P)
    tg = time.perf_counter() - t0
    t0 = time.perf_counter()
    H1, H2 = harmonic_asym(d - 1, SC)
    Sd1 = d * H1
    Sd2 = d * d * H2
    Fd = round_div(g[1] - g[0], Sd2 - Sd1)
    F1 = round_div(g[0] - Fd * Sd1, SC)
    ta = time.perf_counter() - t0
    return {1: F1 - Fd, d: Fd}, tg, ta


def main():
    print("=== 新算法微基准（g提取 + 渐近解） ===")
    for d in (2003, 4001, 10007, 20011):
        num, den = single_poly(d)
        e = {1: -d, d: 1}
        ea, tg, ta = recover_asym(num, den, d)
        print(f"d={d:6d}  g提取={tg*1e6:7.1f}μs  渐近={ta*1e6:7.1f}μs  "
              f"合计={(tg+ta)*1e6:7.1f}μs  {'OK' if ea==e else 'FAIL:'+str(ea)}", flush=True)

    print("\n=== 正确性全检（素数 d<=10007） ===")
    ok = tot = 0
    for d in range(3, 10008, 2):
        if not is_prime(d):
            continue
        num, den = single_poly(d)
        ea, _, _ = recover_asym(num, den, d)
        tot += 1
        if ea == {1: -d, d: 1}:
            ok += 1
        else:
            print("  FAIL d=", d, ea)
    print(f"  渐近解 {ok}/{tot} 正确", flush=True)


if __name__ == '__main__':
    main()
