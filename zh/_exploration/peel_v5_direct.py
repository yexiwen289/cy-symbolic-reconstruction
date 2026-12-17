# -*- coding: utf-8 -*-
"""主导剥离 v5：直接线性解（素数/双点支撑特化）。

洞察：v2-v4 用逐轮主导剥离 + 自适应 K（素数 d 要 K=12），但
F 支撑对素数只有 {1, d}。两个矩就能定两个未知：

  g_k = F(1)*S_1(k) + F(d)*S_d(k),  S_1(k)=1, S_d(k)=d^k*H_{d-1}^{(k)}

用 k=1,2 解 2x2 线性系统，直出 F(1),F(d)，再 Möbius 到 e。
H 只需算到 d（两个 k），K 从 12 降到 2，无剥离循环、无自适应扫描。
复杂度 O(d) 而非 O(d*K_adaptive)。
"""
import sys, time
sys.path.insert(0, '..')
from peel_fullpoint import g_coeffs_point, round_div
from peel_v4 import divisors, recover_v4, build_single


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


def recover_v5(num_i, den_i, d, P=160):
    """素数单列模型：2 个矩直解。返回 (e, K=2)。"""
    SC = 1 << P
    g = g_coeffs_point(num_i, den_i, 2, P)  # g_1, g_2 定点
    # H_{d-1}^{(1)}, H_{d-1}^{(2)}
    H1 = 0
    H2 = 0
    for j in range(1, d):
        H1 += SC // j
        H2 += SC // (j * j)
    # S_1(k) = 1 (定点 SC)；S_d(k) = d^k * H_{d-1}^{(k)}
    Sd1 = d * H1
    Sd2 = d * d * H2
    # g1 = F1 + Fd*Sd1 ; g2 = F1 + Fd*Sd2  =>  Fd = (g2-g1)/(Sd2-Sd1)
    Fd = round_div(g[1] - g[0], Sd2 - Sd1)          # 比值消掉定点因子，真实整数
    F1 = round_div(g[0] - Fd * Sd1, SC)             # 差值仍含 2^P，需显式除
    # Möbius: F(1)=e1+ed, F(d)=ed（d 素数 mu(d)=-1）=> e1=F1-Fd, ed=Fd
    return {1: F1 - Fd, d: Fd}, 2


if __name__ == '__main__':
    from peel_v2 import recover_v2
    print("v5 直接线性解（素数 2 矩）vs v4 / v2")
    print(f"{'d':>6s} {'v2(s)':>10s} {'v4(s)':>10s} {'v5(s)':>10s} {'v5提速':>9s} 校验")
    print("-" * 58)
    for d in (997, 2003, 4001):
        num, den = build_single(d)
        truth = {1: -d, d: 1}
        t0 = time.perf_counter(); e2, _ = recover_v2(num, den, d); t2 = time.perf_counter() - t0
        t0 = time.perf_counter(); e4, _ = recover_v4(num, den, d, P=160); t4 = time.perf_counter() - t0
        t0 = time.perf_counter(); e5, _ = recover_v5(num, den, d, P=160); t5 = time.perf_counter() - t0
        print(f"{d:6d} {t2:10.5f} {t4:10.5f} {t5:10.5f} {t2/t5:8.0f}x  "
              f"{'OK' if (e2==truth and e4==truth and e5==truth) else 'FAIL '+str(e5)}", flush=True)
