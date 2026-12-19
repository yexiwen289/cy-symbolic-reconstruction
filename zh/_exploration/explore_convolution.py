#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
大胆假设 H（探索脚本，先假设后验证）：

  H1 电荷在卷积 (e*f)_u = sum_{vw=u} e_v f_w 下构成交换结合代数，单位 delta_1。
  H2 每个幂矩 p_k(e)=sum_v e_v v^k 是该代数的同态：p_k(e*f)=p_k(e) p_k(f)。
     更一般，任何完全积性函数 phi 给出特征标 chi_phi(e)=sum_v e_v phi(v)。
  H3 整数乘法幺半群是自由交换幺半群(素数分解) => (E,*) ≅ Z[y_2,y_3,...]。
  H4 周期群 Pi = ker(p_1) 是卷积理想，且作为理想由素原子 b_p=delta_p - p*delta_1 生成
     (算术基本定理的群版本)。
  H5 层级滤过 F_m={e: p_1=...=p_{m-1}=0} 是理想降链；因 p_k 逐点相乘，
     F_m*F_n ⊆ F_{max(m,n)}，层级(首个非零幂矩阶)在卷积下取 max（不是相加）。
  H6 【更强的发现】二项式电荷的完整幂矩谱 p_k(e^(n)) = (-1)^n n! S(k,n)，
     即第二类 Stirling 数；原层级塌缩定理只是 k<n=>0、k=n=>(-1)^n n! 的特例。
  H7 MZV 后果：归一化 ζ(k) 顶层系数 a_k=(-1)^k(k-1)! c_k = p_k 乘性；
     ζ(k) 系数闭式 = (-1)^{k+n}(k-1)! n! S(k,n)。

全部用精确整数算术。输出 CONVOLUTION_EVIDENCE.json/.md。
"""
import json
import math
import os
import random
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "CONVOLUTION_EVIDENCE.json")
OUTMD = os.path.join(HERE, "CONVOLUTION_EVIDENCE.md")


# ---------- 电荷工具 ----------
def clean(e):
    return {v: a for v, a in e.items() if a != 0}


def conv(e, f):
    """卷积 (e*f)_u = sum_{vw=u} e_v f_w。"""
    out = {}
    for v, a in e.items():
        if a == 0:
            continue
        for w, b in f.items():
            if b == 0:
                continue
            u = v * w
            out[u] = out.get(u, 0) + a * b
    return clean(out)


def add(e, f):
    out = dict(e)
    for v, a in f.items():
        out[v] = out.get(v, 0) + a
    return clean(out)


def smul(c, e):
    return clean({v: c * a for v, a in e.items()})


def moment(e, k):
    return sum(a * (v ** k) for v, a in e.items())


def delta(v, c=1):
    return {v: c}


def level(e, kmax=80):
    """首个非零幂矩阶(从 k=1 起)。"""
    for k in range(1, kmax + 1):
        if moment(e, k) != 0:
            return k
    return None


def primes_upto(n):
    sieve = [True] * (n + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, n + 1, i):
                sieve[j] = False
    return [i for i, s in enumerate(sieve) if s]


def prime_factors(v):
    out = []
    d = 2
    while d * d <= v:
        while v % d == 0:
            out.append(d)
            v //= d
        d += 1
    if v > 1:
        out.append(v)
    return out


# ---------- 完全积性函数（特征标族） ----------
def phi_k_factory(k):
    return lambda v: v ** k


def phi_one(v):
    return 1


def phi_liouville(v):
    # Ω(v) 计重数
    return (-1) ** len(prime_factors(v))


def phi_quadratic_char(v):
    # 完全积性的 Dirichlet 型特征：v mod 4 的非负表示，完全积性延拓
    if v % 2 == 0:
        return 0
    return 1 if v % 4 == 1 else -1


def chi(phi, e):
    return sum(a * phi(v) for v, a in e.items())


# ---------- 素原子生成分解：把 e∈ker(p1) 写成 sum_p h_p * b_p ----------
def b_p(p):
    """素原子 b_p = delta_p - p*delta_1，满足 p1(b_p)=0。"""
    return clean({p: 1, 1: -p})


def decompose_by_primes(e, max_steps=100000):
    """贪心：反复取最大 v>1，选其任一素因子 p，
       用 e_v*(delta_v - p delta_{v/p}) = e_v*(delta_{v/p} * b_p) 消去最高项。
       p1 守恒；p1(e)=0 保证最终 delta_1 系数为 0。"""
    work = clean(e)
    h = {}
    steps = 0
    while True:
        vs = [v for v in work if v > 1]
        if not vs:
            break
        v = max(vs)
        p = prime_factors(v)[0]
        c = work[v]
        # 减去 c*(delta_v - p*delta_{v/p})，即把 c 记入 h[p] 的 delta_{v/p} 分量
        work[v] = work.get(v, 0) - c
        w = v // p
        work[w] = work.get(w, 0) + c * p
        work = clean(work)
        hp = h.setdefault(p, {})
        hp[w] = hp.get(w, 0) + c
        steps += 1
        if steps > max_steps:
            return None, steps
    h = {p: clean(hp) for p, hp in h.items()}
    # 重建校验：sum_p h_p * b_p
    rec = {}
    for p, hp in h.items():
        rec = add(rec, conv(hp, b_p(p)))
    return (h, rec, steps)


# ---------- 验证收集器 ----------
CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"name": name, "pass": bool(ok), "detail": str(detail)})


def rand_charge(primes_pool, nv=4, lo=-3, hi=3, seed=0):
    rnd = random.Random(seed)
    supp = rnd.sample(primes_pool, min(nv, len(primes_pool)))
    e = {}
    for v in supp:
        c = rnd.randint(lo, hi)
        if c:
            e[v] = c
    return clean(e)


def main():
    primes_pool = primes_upto(60)
    rnd = random.Random(20241217)

    # H1 交换/结合/单位
    comm = assoc = unit = True
    for i in range(200):
        e = rand_charge(primes_pool, nv=rnd.randint(1, 4), seed=1000 + i)
        f = rand_charge(primes_pool, nv=rnd.randint(1, 4), seed=2000 + i)
        g = rand_charge(primes_pool, nv=rnd.randint(1, 4), seed=3000 + i)
        comm &= conv(e, f) == conv(f, e)
        assoc &= conv(conv(e, f), g) == conv(e, conv(f, g))
        unit &= conv(e, delta(1)) == e
    check("H1 卷积交换/结合/单位", comm and assoc and unit,
          f"comm={comm} assoc={assoc} unit={unit} (200组)")

    # H2 幂矩同态 + 完全积性特征标
    hom = True
    chars = [("p_k(k=1..6)", [phi_k_factory(k) for k in range(1, 7)]),
             ("p_0(全1)", [phi_one]),
             ("Liouville", [phi_liouville]),
             ("二次特征mod4", [phi_quadratic_char])]
    char_ok = {name: True for name, _ in chars}
    for i in range(300):
        e = rand_charge(primes_pool, nv=rnd.randint(1, 5), lo=-4, hi=4, seed=4000 + i)
        f = rand_charge(primes_pool, nv=rnd.randint(1, 5), lo=-4, hi=4, seed=5000 + i)
        h = conv(e, f)
        for k in range(1, 7):
            hom &= moment(h, k) == moment(e, k) * moment(f, k)
        for name, flist in chars:
            for phi in flist:
                char_ok[name] &= chi(phi, h) == chi(phi, e) * chi(phi, f)
    check("H2 幂矩 p_k 为代数同态", hom, f"p_k(e*f)=p_k(e)p_k(f), k=1..6, 300组")
    check("H2' 完全积性特征标族", all(char_ok.values()), str(char_ok))

    # H3 素数单项式生成：delta_v = prod delta_p^{a_p}（用卷积验证唯一分解）
    mono = True
    for v in range(2, 60):
        acc = delta(1)
        for p in prime_factors(v):
            acc = conv(acc, delta(p))
        mono &= acc == delta(v)
    check("H3 (E,*)≅Z[y_2,y_3,...] 素数分解", mono, "delta_v=prod delta_p, v=2..59")

    # H4 周期群是理想 + 素原子生成（直接用素原子构造 e∈Pi，避免随机碰运气 p1=0）
    ideal = True
    gen_ok = True
    tested_gen = 0
    for i in range(120):
        e = {}
        for _ in range(rnd.randint(2, 5)):
            p = rnd.choice(primes_pool)
            e = add(e, smul(rnd.randint(-3, 3), b_p(p)))
        e = clean(e)
        g = rand_charge(primes_pool, nv=rnd.randint(1, 4), seed=7000 + i)
        assert moment(e, 1) == 0
        ideal &= moment(conv(e, g), 1) == 0  # e∈Pi, g任意 => e*g∈Pi
        h, rec, steps = decompose_by_primes(e)
        gen_ok &= (h is not None and rec == e)
        tested_gen += 1
    check("H4 Pi=ker(p1) 为卷积理想", ideal, f"e∈Pi, g任意 => e*g∈Pi, {tested_gen}例")
    check("H4' Pi 作为理想由素原子 b_p 生成", gen_ok,
          f"e=sum_p h_p*b_p 重建一致, {tested_gen}例")

    # H5 层级滤过理想链 + 层级取 max（因为 p_k 逐点相乘）
    chain = True
    maxlevel = True
    add_cases = 0
    for i in range(150):
        m = rnd.randint(2, 5)
        n = rnd.randint(2, 5)
        e = clean({v: ((-1) ** v) * comb(m, v) for v in range(1, m + 1)})
        f = clean({v: ((-1) ** v) * comb(n, v) for v in range(1, n + 1)})
        g = rand_charge(primes_pool, nv=rnd.randint(1, 3), seed=8000 + i)
        # e∈F_m, 任意 g => e*g∈F_m
        for k in range(1, m):
            chain &= moment(conv(e, g), k) == 0
        # F_m*F_n ⊆ F_{max(m,n)}
        h = conv(e, f)
        for k in range(1, max(m, n)):
            chain &= moment(h, k) == 0
        maxlevel &= (level(e) == m and level(f) == n and level(h) == max(m, n))
        add_cases += 1
    check("H5 F_m 理想降链且 F_m*F_n⊆F_max(m,n)", chain, f"{add_cases}组(m,n=2..5)")
    check("H5' 周期群上层级卷积取 max", maxlevel, f"level(e*f)=max, {add_cases}组")

    # H6 二项式电荷完整幂矩谱 = 第二类 Stirling 数（强于原层级塌缩定理）
    def stirling2(k, n):
        if n == 0:
            return 1 if k == 0 else 0
        if k < n:
            return 0
        S = [[0] * (n + 1) for _ in range(k + 1)]
        S[0][0] = 1
        for i in range(1, k + 1):
            for j in range(1, min(i, n) + 1):
                S[i][j] = j * S[i - 1][j] + S[i - 1][j - 1]
        return S[k][n]

    spec = True
    spec_conv = True
    vals = []
    for n in range(2, 9):
        e = clean({v: ((-1) ** v) * comb(n, v) for v in range(1, n + 1)})
        for k in range(1, 13):
            want = ((-1) ** n) * math.factorial(n) * stirling2(k, n)
            spec &= (moment(e, k) == want)
            if n <= 4 and 1 <= k <= 5:
                vals.append({"n": n, "k": k, "p_k": moment(e, k), "Stirling_formula": want})
    for m in range(2, 7):
        for n in range(2, 7):
            e = clean({v: ((-1) ** v) * comb(m, v) for v in range(1, m + 1)})
            f = clean({v: ((-1) ** v) * comb(n, v) for v in range(1, n + 1)})
            h = conv(e, f)
            for k in range(1, 9):
                spec_conv &= (moment(h, k) == moment(e, k) * moment(f, k))
    check("H6 二项式电荷完整幂矩谱=Stirling数", spec,
          "p_k(e^(n))=(-1)^n n! S(k,n), n=2..8, k=1..12")
    check("H6' 卷积后谱逐点相乘", spec_conv, "p_k(e*f)=p_k(e)p_k(f) 作用于塌缩电荷")

    # H7 归一化 ζ 顶层系数乘性 + ζ(k) 系数闭式
    zeta_mult = True
    zeta_closed = True
    for k in range(2, 7):
        a = (-1) ** k * math.factorial(k - 1)  # c_k = a * p_k
        for i in range(50):
            e = rand_charge(primes_pool, nv=rnd.randint(1, 4), seed=9000 + i)
            f = rand_charge(primes_pool, nv=rnd.randint(1, 4), seed=9500 + i)
            ck_e = a * moment(e, k)
            ck_f = a * moment(f, k)
            ck_h = a * moment(conv(e, f), k)
            zeta_mult &= (ck_h * a == ck_e * ck_f)
        for n in range(2, 8):
            e = clean({v: ((-1) ** v) * comb(n, v) for v in range(1, n + 1)})
            want = ((-1) ** (k + n)) * math.factorial(k - 1) * math.factorial(n) * stirling2(k, n)
            zeta_closed &= (a * moment(e, k) == want)
    check("H7 ζ(k)顶层系数归一化后乘性", zeta_mult, "p_k(e*f)=p_k(e)p_k(f) 的解析改写")
    check("H7' 塌缩电荷 ζ(k)系数闭式", zeta_closed,
          "c_k(e^(n))=(-1)^(k+n)(k-1)! n! S(k,n)")

    # H8 【最强】周期群 Π=ker(p1) 在(+)与(*)下构成交换环（一般无单位，因 δ_1∉Π）
    ring_add = ring_mul = ring_dist = True
    for i in range(150):
        e = {}
        for _ in range(rnd.randint(2, 4)):
            p = rnd.choice(primes_pool)
            e = add(e, smul(rnd.randint(-3, 3), b_p(p)))
        e = clean(e)
        f = {}
        for _ in range(rnd.randint(2, 4)):
            p = rnd.choice(primes_pool)
            f = add(f, smul(rnd.randint(-3, 3), b_p(p)))
        f = clean(f)
        h = {}
        for _ in range(rnd.randint(2, 4)):
            p = rnd.choice(primes_pool)
            h = add(h, smul(rnd.randint(-3, 3), b_p(p)))
        h = clean(h)
        ring_add &= moment(add(e, f), 1) == 0          # 加法封闭
        ring_mul &= moment(conv(e, f), 1) == 0         # 卷积封闭
        # 分配律 e*(f+h) = e*f + e*h
        ring_dist &= conv(e, add(f, h)) == add(conv(e, f), conv(e, h))
    check("H8 Π 在(+,*)下为交换环", ring_add and ring_mul and ring_dist,
          f"加法封闭={ring_add}, 卷积封闭={ring_mul}, 分配={ring_dist}; 150组")

    # H9 模分裂：电荷环 = Z·δ_1 ⊕ Π；e = p1(e)·δ_1 + (e - p1(e)·δ_1)
    split = True
    for i in range(200):
        e = rand_charge(primes_pool, nv=rnd.randint(1, 5), lo=-4, hi=4, seed=11000 + i)
        n = moment(e, 1)
        pi_part = clean(add(e, smul(-n, delta(1))))
        split &= (moment(pi_part, 1) == 0 and add(smul(n, delta(1)), pi_part) == e)
    check("H9 电荷环 = Z·δ_1 ⊕ Π (模分裂)", split,
          "e=p1(e)·δ_1 + π, π∈Π 唯一, 200组")

    all_pass = all(c["pass"] for c in CHECKS)

    payload = {
        "hypothesis": "电荷卷积代数 / 幂矩特征标 / 周期群为理想 / 层级滤过分次",
        "all_pass": all_pass,
        "checks": CHECKS,
        "examples_collapse_convolution": vals,
        "note": "探索脚本，尚未写入正式论文；全部精确整数算术。",
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=2)

    lines = [
        "# 探索证据：电荷卷积代数（更强的新结构）",
        "",
        f"**总判定：{'ALL PASS' if all_pass else 'FAIL'}**",
        "",
        "## 假设",
        "",
        "电荷在卷积下成代数(≅素数多项式环)；幂矩是代数同态；周期群是同态 p1 的核(理想)，",
        "由素原子生成且是交换环；层级滤过是理想降链、层级取 max；",
        "二项式塌缩电荷完整谱 = Stirling 数(强于原层级塌缩定理)。",
        "",
        "## 逐条验证",
        "",
        "| 检查 | 结果 | 说明 |",
        "|---|---|---|",
    ]
    for c in CHECKS:
        lines.append(f"| {c['name']} | {'PASS' if c['pass'] else 'FAIL'} | {c['detail']} |")
    lines += ["", "## 样例（二项式电荷幂矩谱 = Stirling 数）", ""]
    for v in vals:
        lines.append(f"- n={v['n']},k={v['k']}: p_k={v['p_k']} (公式 (-1)^n n! S(k,n)={v['Stirling_formula']})")
    lines += ["", f"证据文件：`{os.path.basename(OUT)}`", ""]
    with open(OUTMD, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines))

    print("=" * 60)
    for c in CHECKS:
        print(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['name']}: {c['detail']}")
    print("=" * 60)
    print("ALL PASS" if all_pass else "FAIL")
    return all_pass


if __name__ == "__main__":
    import sys
    sys.exit(0 if main() else 1)
