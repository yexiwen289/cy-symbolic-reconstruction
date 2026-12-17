# -*- coding: utf-8 -*-
"""矩反演极致优化基准：Fraction vs Bareiss vs 模CRT，对比 Möbius sympy 因式分解。
目标：看矩反演能否在反演环节真正超越前人方法（不只是渐近，还有实测常数）。"""
import time
from fractions import Fraction as F
import sympy as sp

# ----------  trois methodes de solveur Vandermonde ----------

def solve_fraction(p, V):
    """Fraction 高斯消元 O(V^3)，元素膨胀。"""
    n = V
    A = [[F(v**k) for v in range(1,V+1)]+[F(p[k])] for k in range(n)]
    for c in range(n):
        piv = next(r for r in range(c,n) if A[r][c]!=0)
        A[c],A[piv]=A[piv],A[c]
        pv=A[c][c]; A[c]=[x/pv for x in A[c]]
        for r in range(n):
            if r!=c and A[r][c]:
                f=A[r][c]; A[r]=[a-f*b for a,b in zip(A[r],A[c])]
    return [int(A[r][n]) for r in range(n)]

def solve_bareiss(p, V):
    """Bareiss 无分数整数消元，避免 gcd，整除保证。"""
    n=V
    A=[[(j+1)**i for j in range(n)]+[p[i]] for i in range(n)]
    prev=1
    for k in range(n-1):
        for i in range(k+1,n):
            for j in range(k+1,n+1):
                A[i][j]=(A[k][k]*A[i][j]-A[i][k]*A[k][j])//prev
        for i in range(k+1,n): A[i][k]=0
        prev=A[k][k]
    x=[0]*n; x[n-1]=A[n-1][n]//A[n-1][n-1]
    for i in range(n-2,-1,-1):
        s=A[i][n]-sum(A[i][j]*x[j] for j in range(i+1,n))
        x[i]=s//A[i][i]
    return x

def solve_mod(p, V, primes):
    """模素数消元 + CRT：每次都是小整数运算。"""
    residues=[]
    use=[P for P in primes if P>V]
    for P in use:
        n=V
        A=[[pow(j+1,i,P) for j in range(n)]+[p[i]%P] for i in range(n)]
        for c in range(n):
            piv=next(r for r in range(c,n) if A[r][c]%P)
            A[c],A[piv]=A[piv],A[c]
            inv=pow(A[c][c],-1,P)
            A[c]=[x*inv%P for x in A[c]]
            for r in range(n):
                if r!=c and A[r][c]:
                    f=A[r][c]; A[r]=[(a-f*b)%P for a,b in zip(A[r],A[c])]
        residues.append([A[r][n] for r in range(n)])
    # CRT
    from math import prod
    M=prod(use)
    out=[]
    for j in range(V):
        x=0
        for P,res in zip(use,residues):
            Mi=M//P; x+=res[j]*Mi*pow(Mi,-1,P)
        x%=M
        if x>M//2: x-=M
        out.append(x)
    return out

def gen_moments(e,K):
    return [sum(c*v**k for v,c in e.items()) for k in range(K+1)]

def primes_upto(n, count):
    """生成 > n 的 count 个素数。"""
    ps=[]; q=n+1
    while len(ps)<count:
        if all(q%d for d in range(2,int(q**0.5)+1)): ps.append(q)
        q+=1
    return ps

# ---------- benchmark ----------
print("反演环节基准（矩已知，仅测解线性系统），V=支撑上界")
print(f"{'V':>4s} {'Fraction(s)':>13s} {'Bareiss(s)':>13s} {'ModCRT(s)':>13s} {'加速(CRT/Frac)':>16s}")
print("-"*62)
for V in [6,12,24,50,100,250]:
    e={v:(1 if v==V else (-1 if v==1 else 0)) for v in [1,V]}
    e={k:v for k,v in e.items() if v}
    p=gen_moments(e,V-1)  # p_0..p_{V-1}
    reps=3 if V<=50 else 1
    t0=time.perf_counter()
    for _ in range(reps): r1=solve_fraction(p,V)
    t1=(time.perf_counter()-t0)/reps
    t0=time.perf_counter()
    for _ in range(reps): r2=solve_bareiss(p,V)
    t2=(time.perf_counter()-t0)/reps
    ps=primes_upto(V, 8)
    t0=time.perf_counter()
    for _ in range(reps): r3=solve_mod(p,V,ps)
    t3=(time.perf_counter()-t0)/reps
    assert r1==r2==r3, (V,r1[:3],r2[:3],r3[:3])
    print(f"{V:4d} {t1:13.6f} {t2:13.6f} {t3:13.6f} {t1/t3:15.1f}x")
