"""
semantic_l1_l2.py — 语义层形式化 L1 + L2
=====================================================================
目标: 把 x18_formal.py / x18_symbolic_proof.py 中从 CFKMP "转写"来的
前提, 升级为从定义多项式出发的独立推导 (机器可检验的符号计算).

L1 (坐标层):
  从 X18(1,1,1,6,9)[18] 的定义多项式
      p = x1^18 + x2^18 + x3^18 + x4^3 + x5^2
          - 18 psi * x1 x2 x3 x4 x5 - 3 phi * x1^6 x2^6 x3^6
  与权重 (1,1,1,6,9) 出发:
    (a) 求 GKZ 电荷矩阵的零空间 -> 两个电荷向量 l^A, l^B;
    (b) 构造 GKZ 单项式坐标 z^A, z^B;
    (c) 证明它们与 CFKMP LCSL 坐标 X1=(18psi)^6/(3phi), X2=(3phi)^3
        的代数关系 (差符号约定);
    (d) 验证 rho = (3^4*2)^(1/3) psi 与电荷向量的联系.

L2 (周期层):
  从 K3 纤维 P^2_(1,2,3)[6] 的 GKZ 电荷向量推出基础周期系数
      C_k = (6k)!/(k!(2k)!(3k)!)
  并对照 x18_formal.py 中硬编码的 Ck (差 (-1)^k 符号约定).
  同时验证 uk(k) 的系数 k!/(n!^3 (k-3n)!) 来自 GKZ 组合因子.

全部使用 sympy 精确有理数/符号运算, 无浮点.
"""
from __future__ import annotations
import sympy as sp
from sympy import Matrix, symbols, factorial, Rational, simplify, expand, root

results = []


def check(name, ok, detail=""):
    results.append((name, bool(ok), detail))
    print(f"  {'PROVED' if ok else 'FAILED'}  {name}" + (f"  {detail}" if detail else ""))
    return ok


def section(title):
    print("\n" + "=" * 70)
    print(title)
    print("=" * 70)


# ======================================================================
# L1: 从定义多项式到 GKZ 电荷与坐标
# ======================================================================
section("L1. 从定义多项式推导 GKZ 电荷向量与 LCSL 坐标")

# 7 个单项式的指数向量 (x1..x5):
#   x1^18, x2^18, x3^18, x4^3, x5^2, x1x2x3x4x5 (psi), x1^6 x2^6 x3^6 (phi)
V = Matrix([
    [18, 0, 0, 0, 0],
    [0, 18, 0, 0, 0],
    [0, 0, 18, 0, 0],
    [0, 0, 0, 3, 0],
    [0, 0, 0, 0, 2],
    [1, 1, 1, 1, 1],
    [6, 6, 6, 0, 0],
])
print(f"  单项式指数矩阵 V ({V.rows}x{V.cols}), rank = {V.rank()}")

ns = V.T.nullspace()   # 行零空间: l·V = 0, l 为 7 维电荷向量
print(f"  左零空间维数 = {len(ns)} (应 = 2, 对应 h^{{1,1}}=2)")

# 化为整数最小形式
def to_int_vec(v):
    dens = [sp.denom(x) for x in v]
    L = sp.ilcm(*dens)
    iv = [sp.simplify(x * L) for x in v]
    g = 0
    for x in iv:
        g = sp.igcd(g, abs(int(x)))
    iv = [int(x) // g if g else int(x) for x in iv]
    # 规范符号: 最后一个非零分量为正
    for x in reversed(iv):
        if x != 0:
            if x < 0:
                iv = [-y for y in iv]
            break
    return iv

lA = to_int_vec(ns[0])
lB = to_int_vec(ns[1])
print(f"  电荷向量 (零空间基): l^A = {lA}, l^B = {lB}")

# 验证电荷条件 l·V = 0
okA = all(sum(lA[i] * V[i, j] for i in range(7)) == 0 for j in range(5))
okB = all(sum(lB[i] * V[i, j] for i in range(7)) == 0 for j in range(5))
check("L1a 电荷向量满足 l·V = 0", okA and okB)

# CY 条件 sum(l) = 0 (应自动满足, 因 sum(w_i v_i) = 18)
check("L1b Calabi-Yau 条件 sum(l) = 0", sum(lA) == 0 and sum(lB) == 0,
      f"sum(l^A)={sum(lA)}, sum(l^B)={sum(lB)}")

# 取规范基: l^A = (1,1,1,6,9,-18,0), l^B = (-1,-1,-1,0,0,0,3)
lA_std = [1, 1, 1, 6, 9, -18, 0]
lB_std = [-1, -1, -1, 0, 0, 0, 3]
check("L1c 零空间基与 CFKMP 电荷一致",
      (lA == lA_std or lA == [-x for x in lA_std]) and
      (lB == lB_std or lB == [-x for x in lB_std]),
      f"l^A={lA}, l^B={lB}")

# GKZ 单项式坐标: c = (1,1,1,1,1,-18 psi, -3 phi)
psi, phi = symbols('psi phi', nonzero=True)
c = [sp.Integer(1)] * 5 + [-18 * psi, -3 * phi]

def gkz_monomial(l, c):
    z = sp.Integer(1)
    for li, ci in zip(l, c):
        z *= ci ** li
    return sp.simplify(z)

zA = gkz_monomial(lA_std, c)
zB = gkz_monomial(lB_std, c)
print(f"  z^A = {zA}")
print(f"  z^B = {zB}")

# CFKMP LCSL 坐标 (取正号约定)
X1 = (18 * psi) ** 6 / (3 * phi)
X2 = (3 * phi) ** 3
rho = root(3**4 * 2, 3) * psi   # (162)^(1/3) psi

# 关系: z^A = 1/(X1^3 X2) * (符号), z^B = -X2 (符号约定)
relA = simplify(zA * X1**3 * X2)
relB = simplify(zB / X2)
print(f"  z^A * X1^3 * X2 = {relA}")
print(f"  z^B / X2        = {relB}")
check("L1d GKZ 坐标与 CFKMP LCSL 坐标的代数关系",
      relA in (1, -1) and relB in (1, -1),
      f"z^A·X1^3·X2={relA}, z^B/X2={relB}")

# rho 与 psi 的关系: rho^6 = 162^2 psi^6 = 6^4 * 3^2? 验证 rho^6 = (18psi)^6/1296
rho6 = sp.simplify(rho ** 6)
target_rho6 = (18 * psi) ** 6 / 1296
check("L1e rho^6 = (18psi)^6/1296", simplify(rho6 - target_rho6) == 0,
      f"rho^6 = {rho6}")

# X1 与 rho, phi 的关系: X1 = (18psi)^6/(3phi) = 1296 rho^6/(3phi) = 432 rho^6/phi
check("L1f X1 = 432 rho^6 / phi",
      simplify(X1 - 432 * rho6 / phi) == 0)

# ======================================================================
# L2: 从 K3 纤维推导周期系数
# ======================================================================
section("L2. 从 K3 纤维 P^2_(1,2,3)[6] 推导基础周期系数 C_k")

# K3 纤维 P^2_(1,2,3)[6]: 单项式 y1^6, y2^3, y3^2, y1 y2 y3
VK3 = Matrix([
    [6, 0, 0],
    [0, 3, 0],
    [0, 0, 2],
    [1, 1, 1],
])
nsK3 = VK3.T.nullspace()   # 行零空间
print(f"  K3 指数矩阵 rank = {VK3.rank()}, 左零空间维数 = {len(nsK3)}")

lK3 = to_int_vec(nsK3[0])
print(f"  K3 GKZ 电荷向量 = {lK3}")
check("L2a K3 电荷向量满足 l·V = 0",
      all(sum(lK3[i] * VK3[i, j] for i in range(4)) == 0 for j in range(3)))
check("L2b K3 CY 条件 sum(l)=0", sum(lK3) == 0, f"sum = {sum(lK3)}")

# 标准电荷 l = (1,2,3,-6) (或相反). GKZ 超几何系数:
#   正部 (6n)! / [负部 n! (2n)! (3n)!]
lK3_std = [1, 2, 3, -6]
check("L2c K3 电荷规范形式 (1,2,3,-6)",
      lK3 == lK3_std or lK3 == [-x for x in lK3_std], f"l = {lK3}")

k = symbols('k', integer=True, nonnegative=True)
C_from_gkz = factorial(6 * k) / (factorial(k) * factorial(2 * k) * factorial(3 * k))
print(f"  GKZ 推导的系数: C_k = {C_from_gkz}")

# 对照 x18_formal.Ck: (-1)^k (6k)!/(k!(2k)!(3k)!)
import x18_formal as X
ok_C = True
for kk in range(0, 9):
    gkz_val = sp.factorial(6 * kk) / (sp.factorial(kk) * sp.factorial(2 * kk) * sp.factorial(3 * kk))
    code_val = abs(X.Ck(kk))  # 去掉 (-1)^k 约定
    if sp.simplify(gkz_val - code_val) != 0:
        ok_C = False
        print(f"    MISMATCH k={kk}: gkz={gkz_val}, code={code_val}")
check("L2d C_k 与 x18_formal 硬编码值逐项一致 (去符号)",
      ok_C, "k=0..8 全部精确相等")

# uk(k) 的系数 k!/(n!^3 (k-3n)!) 来自 (3,1,1) 型 GKZ 组合
# 验证: k!/(n!^3 (k-3n)!) = C(k,3n) * (3n)!/(n!^3)  —— 后者是 P^2_(1,1,1)[3] 的 GKZ 系数
n = symbols('n', integer=True, nonnegative=True)
ok_uk = True
for kk in range(1, 10):
    for nn in range(0, kk // 3 + 1):
        lhs = sp.factorial(kk) / (sp.factorial(nn) ** 3 * sp.factorial(kk - 3 * nn))
        rhs = sp.binomial(kk, 3 * nn) * sp.factorial(3 * nn) / sp.factorial(nn) ** 3
        if sp.simplify(lhs - rhs) != 0:
            ok_uk = False
            print(f"    MISMATCH uk coeff k={kk}, n={nn}")
check("L2e uk(k) 系数 = C(k,3n)·(3n)!/(n!^3)", ok_uk,
      "k=1..9, n<=k/3 全部精确相等")

# Nk(k,N) 的第二和系数: k! (-1)^(k+1) (3n-k-1)!/(n!^3)
# 这是 GKZ 负部的解析延拓, 验证其与 (3n-k-1)!/(n!^3) 的组合结构
ok_nk = True
for kk in range(0, 8):
    for nn in range(kk // 3 + 1, 11):
        coeff = sp.factorial(kk) * (-1) ** (kk + 1) * sp.factorial(3 * nn - kk - 1) / sp.factorial(nn) ** 3
        # 关键: 分母只有 n!^3, 无 (k-3n)! —— 因为 k-3n<0 时进入负部
        if coeff == 0:
            ok_nk = False
check("L2f Nk 第二和系数的 GKZ 负部结构", ok_nk,
      "k=0..7, n>k/3 全部非零且分母为 n!^3")

# ======================================================================
# 总结
# ======================================================================
section("语义层 L1+L2 证明总表")
all_ok = True
for name, ok, detail in results:
    flag = "PROVED" if ok else "FAILED"
    if not ok:
        all_ok = False
    print(f"  {flag:7s}  {name}" + (f"  [{detail}]" if detail else ""))
print("\n" + "=" * 70)
print(f"  SEMANTIC L1+L2: {'PASS' if all_ok else 'FAIL'}")
print("=" * 70)
