# -*- coding: utf-8 -*-
"""公平基准：同语言纯 Python，双方都无先验支撑、输入完全相同（num/den 系数）。

传统 B：factor_inverse_pure —— 试除所有 (vn+s) 候选，O(d^3)。
本工作 C：主导剥离支撑发现 + Möbius —— 提取 O(log d) 个矩，O(d log d)。
两者都从 num_i/den_i 出发，都不知道支撑；计时含各自全部步骤；结果均校验。
"""
import sys, time
from discover_support_Od import build_R, recover_support
from bench_purelang import to_int_poly, factor_inverse_pure


def bench(d, reps=3):
    e = {1: -d, d: 1}
    num_i = to_int_poly(build_R(e)[0])
    den_i = to_int_poly(build_R(e)[1])
    Vmax = d  # 传统法：不知道支撑，只能用次数作上界
    # 计时传统
    tB = 1e9
    for _ in range(reps):
        t0 = time.perf_counter()
        eB = factor_inverse_pure(num_i, den_i, Vmax)
        tB = min(tB, time.perf_counter() - t0)
    # 计时本工作
    tC = 1e9
    for _ in range(reps):
        t0 = time.perf_counter()
        eC, K = recover_support(num_i, den_i, d)
        tC = min(tC, time.perf_counter() - t0)
    okB = eB == e
    okC = eC == e
    spd = tB / tC
    print(f"{d:6d} {K:4d} {tB:11.5f} {tC:11.5f} {spd:9.1f}x  "
          f"B:{'OK' if okB else 'FAIL'} C:{'OK' if okC else 'FAIL'}", flush=True)


if __name__ == '__main__':
    args = [int(x) for x in sys.argv[1:]] or [20, 40, 60, 120, 240, 480]
    print("同语言(纯Python)公平对比：双方输入相同(num/den)，都无先验支撑")
    print(f"{'d':>6s} {'K':>4s} {'传统因式s':>11s} {'主导剥离s':>11s} {'加速':>9s}  校验")
    print("-" * 62)
    for d in args:
        bench(d)
