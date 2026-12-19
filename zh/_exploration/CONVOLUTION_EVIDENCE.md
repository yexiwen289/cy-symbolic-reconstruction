# 探索证据：电荷卷积代数（更强的新结构）

**总判定：ALL PASS**

## 假设

电荷在卷积下成代数(≅素数多项式环)；幂矩是代数同态；周期群是同态 p1 的核(理想)，
由素原子生成且是交换环；层级滤过是理想降链、层级取 max；
二项式塌缩电荷完整谱 = Stirling 数(强于原层级塌缩定理)。

## 逐条验证

| 检查 | 结果 | 说明 |
|---|---|---|
| H1 卷积交换/结合/单位 | PASS | comm=True assoc=True unit=True (200组) |
| H2 幂矩 p_k 为代数同态 | PASS | p_k(e*f)=p_k(e)p_k(f), k=1..6, 300组 |
| H2' 完全积性特征标族 | PASS | {'p_k(k=1..6)': True, 'p_0(全1)': True, 'Liouville': True, '二次特征mod4': True} |
| H3 (E,*)≅Z[y_2,y_3,...] 素数分解 | PASS | delta_v=prod delta_p, v=2..59 |
| H4 Pi=ker(p1) 为卷积理想 | PASS | e∈Pi, g任意 => e*g∈Pi, 120例 |
| H4' Pi 作为理想由素原子 b_p 生成 | PASS | e=sum_p h_p*b_p 重建一致, 120例 |
| H5 F_m 理想降链且 F_m*F_n⊆F_max(m,n) | PASS | 150组(m,n=2..5) |
| H5' 周期群上层级卷积取 max | PASS | level(e*f)=max, 150组 |
| H6 二项式电荷完整幂矩谱=Stirling数 | PASS | p_k(e^(n))=(-1)^n n! S(k,n), n=2..8, k=1..12 |
| H6' 卷积后谱逐点相乘 | PASS | p_k(e*f)=p_k(e)p_k(f) 作用于塌缩电荷 |
| H7 ζ(k)顶层系数归一化后乘性 | PASS | p_k(e*f)=p_k(e)p_k(f) 的解析改写 |
| H7' 塌缩电荷 ζ(k)系数闭式 | PASS | c_k(e^(n))=(-1)^(k+n)(k-1)! n! S(k,n) |
| H8 Π 在(+,*)下为交换环 | PASS | 加法封闭=True, 卷积封闭=True, 分配=True; 150组 |
| H9 电荷环 = Z·δ_1 ⊕ Π (模分裂) | PASS | e=p1(e)·δ_1 + π, π∈Π 唯一, 200组 |

## 样例（二项式电荷幂矩谱 = Stirling 数）

- n=2,k=1: p_k=0 (公式 (-1)^n n! S(k,n)=0)
- n=2,k=2: p_k=2 (公式 (-1)^n n! S(k,n)=2)
- n=2,k=3: p_k=6 (公式 (-1)^n n! S(k,n)=6)
- n=2,k=4: p_k=14 (公式 (-1)^n n! S(k,n)=14)
- n=2,k=5: p_k=30 (公式 (-1)^n n! S(k,n)=30)
- n=3,k=1: p_k=0 (公式 (-1)^n n! S(k,n)=0)
- n=3,k=2: p_k=0 (公式 (-1)^n n! S(k,n)=0)
- n=3,k=3: p_k=-6 (公式 (-1)^n n! S(k,n)=-6)
- n=3,k=4: p_k=-36 (公式 (-1)^n n! S(k,n)=-36)
- n=3,k=5: p_k=-150 (公式 (-1)^n n! S(k,n)=-150)
- n=4,k=1: p_k=0 (公式 (-1)^n n! S(k,n)=0)
- n=4,k=2: p_k=0 (公式 (-1)^n n! S(k,n)=0)
- n=4,k=3: p_k=0 (公式 (-1)^n n! S(k,n)=0)
- n=4,k=4: p_k=24 (公式 (-1)^n n! S(k,n)=24)
- n=4,k=5: p_k=240 (公式 (-1)^n n! S(k,n)=240)

证据文件：`CONVOLUTION_EVIDENCE.json`
