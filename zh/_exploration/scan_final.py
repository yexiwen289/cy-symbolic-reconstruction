# -*- coding: utf-8 -*-
"""批量扫描最终版：算法在其适用域（稀疏支撑）内的输出与结构发现。

三个部分：
  [1] 真实 CY 电荷族 + 随机稀疏 CY 电荷：批量反解验证，统计幂矩 p_k
      —— 展示算法"能扫什么、输出什么"。
  [2] MZV 层级塌缩定理：二项式差分电荷 p_1..p_{n-1}=0（纯数学，不依赖反解）
      —— 扫描发现的新结构。
  [3] 诚实边界：稠密 F 支撑（二项式电荷）反解退化，稀疏支撑完好。
"""
import sys, random
from math import comb
sys.path.insert(0, '.')
from peel_v6 import recover_v6
from discover_support_Od import build_R
from bench_purelang import to_int_poly


def pmom(e, k):
    return sum(ev * v ** k for v, ev in e.items())


def inverse(e):
    num, den = build_R(e)
    ni, di = to_int_poly(num), to_int_poly(den)
    e2, K = recover_v6(ni, di, max(e))
    return e2, K


# ---- [1] 真实 CY + 随机稀疏 CY ----
REAL_CY = {
    "quintic":  {5: 1, 1: -5},
    "sextic":   {6: 1, 1: -6},
    "bicubic":  {3: 2, 1: -6},
    "X18":      {6: 1, 3: 1, 2: 1, 1: -11},
    "X10":      {10: 1, 2: 1, 1: -12},
}

def random_sparse_cy(rng, d):
    vs = rng.sample(range(2, d + 1), k=rng.randint(1, 3))
    e = {v: rng.randint(-3, 3) or 1 for v in vs}
    e[1] = -sum(c * v for v, c in e.items())  # 保证 p1=0（CY 一阶条件）
    return {v: c for v, c in e.items() if c}


print("[1] 批量反解：真实 CY + 随机稀疏 CY（稀疏支撑 = 算法适用域）")
print(f"  {'模型':>10s} {'支撑':>14s} {'K':>3s} {'反解':>5s} {'p1':>5s} {'p2':>6s} {'p3':>7s}")
ok_all = True
for name, e in REAL_CY.items():
    e2, K = inverse(e)
    ok = e2 == e
    ok_all &= ok
    print(f"  {name:>10s} {str(sorted(e)):>14s} {K:3d} {'OK' if ok else 'FAIL':>5s} "
          f"{pmom(e,1):5d} {pmom(e,2):6d} {pmom(e,3):7d}")
rng = random.Random(42)
rng_ok = 0
rng_n = 0
for _ in range(30):
    e = random_sparse_cy(rng, 8)
    d = max(e)
    try:
        e2, K = inverse(e)
        rng_ok += (e2 == e)
        rng_n += 1
    except Exception:
        rng_n += 1
print(f"  随机稀疏 CY 电荷反解: {rng_ok}/{rng_n} 正确")
print(f"  => 稀疏支撑批量反解 {'全部通过' if ok_all and rng_ok==rng_n else '部分失败'}")

# ---- [2] 层级塌缩定理 ----
print("\n[2] MZV 层级塌缩定理（扫描发现，纯数学）")
print("  二项式差分电荷 e_v=(-1)^v·C(n,v):")
for n in range(2, 9):
    e = {v: ((-1) ** v) * comb(n, v) for v in range(1, n + 1)}
    ps = [pmom(e, k) for k in range(1, n + 2)]
    print(f"    n={n}: p_1..p_{n+1}={ps}  (前 n-1 阶零, p_n=(-1)^n·n!={(-1)**n}*{__import__('math').factorial(n)})")
print("  定理: Σ_{v=0}^n (-1)^v C(n,v) v^k = 0 (k<n) —— 有限差分消去低次多项式")
print("  => 该电荷的 Frobenius 解不含 ζ(2)..ζ(n-1)，首个非零 MZV 权重 = n")

# ---- [3] 诚实边界 ----
print("\n[3] 诚实边界：稠密 F 支撑反解退化")
print("  二项式电荷支撑 {1,...,n} 稠密，底数相近需巨大 K:")
for n in (5, 7):
    e = {v: ((-1) ** v) * comb(n, v) for v in range(1, n + 1)}
    num, den = build_R(e)
    ni, di = to_int_poly(num), to_int_poly(den)
    try:
        e2, K = recover_v6(ni, di, n)
        print(f"    n={n}: K={K} 反解={'OK' if e2==e else 'FAIL'}")
    except Exception as ex:
        print(f"    n={n}: 失败 ({ex}) —— 符合边界预期")
print("  真实 CY 支撑稀疏（|supp|≈2-4），不受影响；算法主场即真实 CY。")
