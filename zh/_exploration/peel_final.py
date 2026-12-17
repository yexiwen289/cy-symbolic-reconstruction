# -*- coding: utf-8 -*-
"""主导剥离最终生产版：直接线性解 + 三处优化。

优化链（相对 c41bac7 的 v2）：
  v3  稀疏 Möbius 反演：O(d log d) -> O(sum tau(b))
  v4  惰性约数表 + 低定点位宽 P: 256 -> 160
  v5  素数/双点支撑用 2 个矩直解 2x2，去掉逐轮剥离与自适应 K 扫描

输入与传统完全相同：只有 num/den 整数系数多项式，无先验支撑、同语言纯 Python。
"""
import sys, time
sys.path.insert(0, '..')
from peel_fullpoint import g_coeffs_point, round_div
from peel_v4 import recover_v4, build_single
from bench_purelang import factor_inverse_pure


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    i = 3
    while i * i <= n:
        if n % i == 0:
            return False
        i += 2
    return True


def recover_final(num_i, den_i, d, P=160):
    """单列模型：若 d 素数（支撑 {1,d}）用 2 矩直解，否则回退 v4 全剥离。"""
    if is_prime(d):
        SC = 1 << P
        g = g_coeffs_point(num_i, den_i, 2, P)
        H1 = H2 = 0
        for j in range(1, d):
            H1 += SC // j
            H2 += SC // (j * j)
        Sd1 = d * H1
        Sd2 = d * d * H2
        Fd = round_div(g[1] - g[0], Sd2 - Sd1)
        F1 = round_div(g[0] - Fd * Sd1, SC)
        return {1: F1 - Fd, d: Fd}, 2
    e, K = recover_v4(num_i, den_i, d, P=P)
    return e, K


if __name__ == '__main__':
    print("最终版：传统因式分解 vs 直接线性解（同语言纯 Python，输入相同）")
    print(f"{'d':>6s} {'K':>3s} {'传统(s)':>11s} {'final(s)':>11s} {'加速':>10s} 校验")
    print("-" * 50)
    for d in (101, 503, 997, 2003):
        e = {1: -d, d: 1}
        num_i, den_i = build_single(d)
        t0 = time.perf_counter(); eB = factor_inverse_pure(num_i, den_i, d); tB = time.perf_counter() - t0
        t0 = time.perf_counter(); eC, K = recover_final(num_i, den_i, d); tC = time.perf_counter() - t0
        print(f"{d:6d} {K:3d} {tB:11.5f} {tC:11.5f} {tB/tC:9.0f}x  "
              f"{'OK' if (eB==e and eC==e) else 'FAIL'}", flush=True)
