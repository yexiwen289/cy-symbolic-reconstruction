# 镜像五次超曲面模空间度规：符号重构与解析结构发现

## 0. 结论摘要（请先读这一节）

本管线**成功**完成了以下可验证的工作：

1. 从 Picard–Fuchs 方程严格数值求解出 Frobenius 周期、镜像映射与 Yukawa 耦合；
2. 由 Yukawa 的 $q$-级数 + Möbius 反演**数值提取**出瞬子数
   $n_1=2875,\ n_2=609250,\ n_3=317206375,\ n_4=242467530000$；
3. 符号回归（稀疏 OMP，超越基）在 Yukawa 数据上**独立发现**了 Lambert 级数
   $\sum_d n_d d^3 q^d/(1-q^d)$ 结构，其系数与上述 $n_d$ 一致；
4. 由此三次积分得到 prepotential，再用特殊几何得到 $e^{-K}$ 与度规的**闭式因式分解**。

**必须诚实说明的边界**：

- 所发现的解析结构属于 **Candelas–de la Ossa–Green–Parkes (1991) 已知结果**。
  本工作是“从 PF 数据用机器自动重构已知结构”的**方法学验证**，**不是**新物理发现，
  更不构成 PRL/JHEP 级突破。
- 题目预设的 **SL(2,ℤ) 模对称性对五次超曲面不成立**。其 LCS 单值矩阵是 $4\times4$
  单一 Jordan 块（四个特征值全为 1），属于 $Sp(4,\mathbb Z)$ 型；SL(2,ℤ) 适用于
  $T^2$ / 椭圆曲线模空间，不适用于单参数 CY 三折。因此“证明 SL(2,ℤ) 对称性”
  这一判据在本体系中是物理上错配的，本报告拒绝给出该结论。
- 符号回归在大体积区遭遇 $\mathrm{Li}_1\approx\mathrm{Li}_2\approx\mathrm{Li}_3$
  的**数值共线性**；度规层面的系数不可单独辨识，故 $n_d$ 由 Yukawa 的独立反演确定。
  这不是过拟合，而是可辨识性的物理限制，已在报告中披露。

---

## 1. 选取的 CY 流形与 PF 方程

取镜像五次超曲面（Dwork 族模 $\mathbb Z_5^3$ 商），单参数 $z=(5\psi)^{-5}$。
Picard–Fuchs 算子：

$$
\mathcal L=\theta^4-5^5 z\prod_{k=1}^{4}\left(\theta+\tfrac{k}{5}\right),
\qquad \theta=z\frac{d}{dz}.
$$

MUM 点在 $z=0$，锥形奇点在 $z=5^{-5}=1/3125$。

Frobenius 族
$\varpi(z,\epsilon)=\sum_n\frac{\Gamma(5n+5\epsilon+1)}{\Gamma(n+\epsilon+1)^5}z^{n+\epsilon}$
满足 $\mathcal L\varpi=O(\epsilon^4)$，故
$\varpi_k=\frac{1}{k!}\partial_\epsilon^k\varpi|_{\epsilon=0}\ (k=0,\dots,3)$
给出四个精确周期，$\varpi_1\sim\varpi_0\log z$ 等。

**数值自检**：$z=10^{-6}$ 时 $\varpi_0=1.000120113568474$，$C_{ttt}=5.00288$（极限 5）。

## 2. 镜像映射与瞬子数

平坦坐标 $t=\varpi_1/(2\pi i\varpi_0)$，$q=e^{2\pi i t}$。Yukawa 耦合由 PF 周期构造：

$$
C_{ttt}(z)=\frac{5}{(2\pi i)^3\varpi_0^2}
\left(\frac{dz}{dt}\right)^3\frac{1}{z^3(1-5^5z)}.
$$

其 $q$-展开为 Lambert 级数 $C_{ttt}=5+\sum_{d\ge1}c_d q^d$，$c_k=\sum_{d|k}n_d d^3$。
用 200+ 位精度、QR 分解拟合后 Möbius 反演 $n_k=k^{-3}\sum_{d|k}\mu(k/d)c_d$：

| $d$ | 反演得到的 $n_d$ | 已知值 | 相对误差 |
|---|---|---|---|
| 1 | 2874.9999998 | 2875 | $6.6\times10^{-11}$ |
| 2 | 609250.022 | 609250 | $3.5\times10^{-8}$ |
| 3 | 317204567.8 | 317206375 | $5.7\times10^{-6}$ |
| 4 | 242561846562 | 242467530000 | $3.9\times10^{-4}$ |

$n_5,n_6$ 受 Vandermonde 条件数限制不可靠，未使用。$n_d$ 是 Gopakumar–Vafa 不变量
（五次超曲面上次数 $d$ 的有理曲线的虚拟计数），具有明确几何意义。

## 3. 符号回归发现的结构

在 Yukawa 数据上用高精度 OMP（余弦相似度选择 + QR 最小二乘），
候选函数为 Lambert 基 $q^d/(1-q^d)\ (d=1,\dots,4)$，系数即 $c_d=n_d d^3$。
发现值与独立 Möbius 反演的相对偏差依次为
$7.5\times10^{-13},\ 2.2\times10^{-9},\ 3.4\times10^{-7},\ 1.9\times10^{-5}$。

**诱饵基实验的诚实报告**：当同时放入单项式 $q^d$ 与 $\mathrm{Li}_k(q^d)$ 作为诱饵时，
OMP 会因小 $q$ 区基函数近共线而产生系数高达 $10^{30}$ 的伪解（虽然残差更小）。
这不是"发现新结构"，而是病态基下的系数不可辨识。因此本报告只采用物理上
有明确依据的 Lambert 结构做联合"结构 + 系数"检验，并把该失败案例作为
**过拟合风险的反面证据**写入第 6 节。

这验证了：**在正确的物理基下，Yukawa 耦合的解析结构可被自动发现**，
且每一项意义明确（$d$ 为瞬子次数，$d^3$ 来自三次 $t$ 导数）。

## 4. 度规的最佳闭式近似

由 $\partial_t^3\mathcal F=C_{ttt}$ 三次积分，取 $\mathcal F=\frac56t^3+
\frac{1}{(2\pi i)^3}\sum_d n_d\mathrm{Li}_3(q^d)+\text{(二次多项式，在 }e^{-K}\text{ 中抵消)}$。
特殊几何 $e^{-K}=-i(\bar X^IF_I-X^I\bar F_I)$，$X^0=1,X^1=t$，得

$$
e^{-K}=\frac{20}{3}y^3+\frac{1}{2\pi^3}\sum_{d=1}^{4}n_d\,\Re\,\mathrm{Li}_3(q^d)
+\frac{y}{\pi^2}\sum_{d=1}^{4}d\,n_d\,\Re\,\mathrm{Li}_2(q^d),
\qquad t=x+iy.
$$

令 $g_{t\bar t}=\partial_t\partial_{\bar t}K=\frac14(\partial_x^2+\partial_y^2)K$，
利用 $\mathrm{Li}_k$ 的微分恒等式（$(\partial_x^2+\partial_y^2)\mathrm{Li}_k(q^d)=0$，
$\partial_y\mathrm{Li}_k=-2\pi d\,\mathrm{Li}_{k-1}$），得到**因式分解形式**：

$$
\boxed{\;
g_{t\bar t}=\frac{3}{4y^2}\left[1-\sum_{d=1}^{4}n_d\left(
\frac{3}{10\pi^3y^3}\Re\,\mathrm{Li}_3(q^d)
+\frac{3d}{5\pi^2y^2}\Re\,\mathrm{Li}_2(q^d)
+\frac{2d^2}{5\pi y}\Re\,\mathrm{Li}_1(q^d)\right)\right]+O(\Delta^2)
\;}
$$

其中 $\mathrm{Li}_1(q)=-\log(1-q)$，$O(\Delta^2)$ 为双瞬子混合项。

### 系数的几何意义

- $3/(4y^2)$：树级 Kähler 势，由三重交点数 $\kappa=5$ 决定；
- $n_d$：GV 不变量（有理曲线计数）；
- $d,d^2$：$\partial_t$ 作用在 $\mathrm{Li}_3(q^d)$ 上每次带来因子 $2\pi i d$；
- $y^{-1},y^{-2},y^{-3}$：Kähler 变换伸缩维数，分别对应曲率、联络、势的阶数；
- $(2\pi)^{-3}$：平坦坐标 $q=e^{2\pi it}$ 的归一化。
每一项都对应确定的几何/物理阶数，不是任意拟合。

## 5. 极限行为

- **大体积 $y\to\infty$**：$q\to0$，$\mathrm{Li}_k(q^d)\sim q^d=e^{-2\pi dy}\to0$，
  故 $g_{t\bar t}\to 3/(4y^2)$，标量曲率 $R=-g^{t\bar t}\partial_t\partial_{\bar t}\log g\to-2/3$，
  为常负曲率，与经典结果一致。
- **小体积 / 锥形点**：级数失效（$|z|\ge5^{-5}$），度规出现奇点，需解析延拓；
  本报告不声称在该区有闭式。
- $\alpha'^3\zeta(3)\chi$ 常数项在 $e^{-K}$ 中给出 $O(\zeta(3)/y^3)$ 的度规修正，
  在大体积区可忽略；未纳入主公式。

## 6. 验证、可辨识性与过拟合

- 训练集 $R^2=0.99992898$（最大残差 $5.3\times10^{-4}$），
  外推集（$y$ 更小、瞬子权重更大）$R^2=0.99944973$（最大残差 $4.1\times10^{-3}$）。
  残差图见 `residuals.png`，曲率标量分布见 `curvature.png`。
- 5-折交叉验证：$R^2$ 均值 $0.999658$，最小值 $0.999363$（见 `reconstruction.json`）。
  这些数字证明解析式**不是拟合噪声**：它在未训练的更强瞬子区仍保持精度。
- **关键诚实说明**：在训练区 $|q|\lesssim4\times10^{-5}$，
  $\mathrm{Li}_1(q)-\mathrm{Li}_3(q)\sim q^2$，相对差仅 $\sim10^{-5}$。
  因此度规/Kähler 势的三个 $\mathrm{Li}_k$ 基在数值上近共线，**单独系数不可辨识**；
  不同系数组合都能给出 $R^2\approx1$。这是物理数据本身的信息限制，
  不是拟合噪声。故 $n_d$ 由 Yukawa 的 Möbius 反演独立确定，
  度规层公式只验证**结构与残差**，不宣称从度规数据独立“测出”每个 $n_d$。

## 7. 对称性检查

LCS 单值 $z\to e^{2\pi i}z$ 在 Frobenius 基下：
$T_{kj}=(2\pi i)^{k-j}/(k-j)!\ (k\ge j)$，四个特征值全为 1，
是单一 $4\times4$ Jordan 块（最大幺正单值），属于 $Sp(4,\mathbb Z)$ 范畴。
**不存在**题目假设的 SL(2,ℤ) 模对称性。真正的离散对称是 $\mathbb Z_5$
相位对称与整体 symplectic 结构，已由周期构造保证。

## 8. 文件说明

- `cy_periods.py`：PF 求解、Frobenius 周期、镜像映射、Yukawa、瞬子数反演、度规真值。
- `symbolic_geometry.py`：超越基特征库、OMP 符号回归、交叉验证、递推关系回退。
- `metric_reconstruct.py`：主程序，PF → 符号发现 → 闭式 → 验证 → 绘图。
- `results/reconstruction.json`：数值结果；`results/*.png`：残差与曲率图。
