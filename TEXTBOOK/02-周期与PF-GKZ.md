# 第 2 章　周期与 PF/GKZ 方程

## 2.1 为什么从"数曲线"变成"解方程"

直接数曲线几乎不可能。镜像对称的关键洞见是：把 CY₃ $X$ 的曲线计数问题，
翻译成它的**镜像** $\check X$ 上的**周期积分**问题。周期满足一组线性微分方程
（Picard-Fuchs 方程），而微分方程的解可以逐阶展开成幂级数——这就把
"困难的几何计数"变成了"容易的级数递推"。

## 2.2 周期是什么

周期是积分

$$
\varpi(z) = \int_\gamma \Omega(z)
$$

其中 $\Omega$ 是 CY₃ 上的全纯 3-形式，$\gamma$ 是三维同调类。
不同的 $\gamma$ 给出不同的周期，它们构成一个向量。
在镜像附近有一个"极大幺正点"（MUM），在那里周期有对数行为。

## 2.3 PF 方程与 Frobenius 方法

周期满足 Picard-Fuchs 微分方程。在 MUM 点附近，用 Frobenius 方法构造基础解系。
本项目用 GKZ（Gelfand-Kapranov-Zelevinsky）的"超几何级数"描述：

$$
\varpi_0 = \sum_{n} \frac{\prod_i (d_i n)!}{\prod_j (e_j n)!}\, z^n
$$

对 $X_{18}$，这个级数的系数是整数（或简单有理数），可以用纯整数/Fraction
逐阶生成——这正是 `x18_exact.py` 里 `build_series()` 做的事。

## 2.4 镜像映射

周期比给出镜像坐标 $t = \varpi_1/\varpi_0$。把 $q = e^{2\pi i t}$ 反解回
$z(q)$（即 $z$ 关于 $q$ 的级数），这是 `invert_mirror()` 的工作。
这一步是"从周期坐标走到曲线计数坐标"的桥。

## 2.5 本项目做到了什么

- `x18_exact.py`：用 Fraction 生成精确到任意阶的周期与镜像映射；
- `x18_formal.py`：从定义多项式独立推导 PF 算子，不依赖文献转写；
- `semantic_l1_l2.py` / `semantic_l3.py`：把前提溯源到形式化定义。

**关键点**：整个链条零浮点，所有系数都是精确整数/有理数。

## 2.6 一句话总结

> PF/GKZ 把曲线计数翻译成周期微分方程；在 MUM 点用 Frobenius 方法展开，
> 经镜像映射得到 $q$ 坐标下的级数——本项目的这一环全程用 Fraction 精确计算。

## 自检

1. 镜像对称把困难问题翻译成什么？（答：周期微分方程）
2. MUM 点处周期有什么特殊行为？（答：对数行为）
3. 镜像映射 $\varpi_1/\varpi_0$ 的作用？（答：给出 $q$ 坐标，连接曲线计数）

## 代码落点

- `x18_exact.py`：`build_series` / `invert_mirror`
- `x18_formal.py`：PF 算子的独立推导
- `semantic_l1_l2.py` / `semantic_l3.py`：前提溯源
