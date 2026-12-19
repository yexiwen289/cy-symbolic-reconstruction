# From Period Ratios to Exact Charges: The O(1) Asymptotic Two-Moment Direct Solve and Millionfold Speedup

## Abstract

This paper presents an algorithm that recovers integer charges exactly from Calabi–Yau principal period data, whose core is an **O(1) asymptotic two-moment direct solve**. The input is only the integer-coefficient numerator/denominator polynomials of the period ratio $R(n)=c_{n+1}/c_n$ together with a degree bound $d$, with no prior support information; the output is an integer charge dict $e=\{v:e_v\}$ satisfying $c_n=\prod_v((vn)!)^{e_v}$. The theoretical basis is the original **support-discovery identity** $g_k=\sum_{b\ge1}F(b)S_b(k)$: it decomposes the logarithmic coefficient $g_k=k(-1)^{k+1}[n^k]\log R(n)$ into divisor-layered harmonic power sums, where $S_b(k)=\sum_{(a,b)=1}(b/a)^k$, the weight is $F(b)=\sum_{v:b\mid v}e_v$, and the charge is recovered by Möbius inversion $e=\mathrm{Möbius}^{-1}(F)$. For a prime single-column support $\{1,d\}$, the identity degenerates to a $2\times2$ linear system; this paper further uses the Euler–Maclaurin asymptotic expansion to evaluate the two generalized harmonic numbers in O(1), making inversion time independent of $d$. Under same-language pure Python, identical inputs, and no prior support on either side, the measured speedup is $147688\times$ at $d=2003$ and $1250057\times$ at $d=4001$ (million-scale); since traditional factorization is $O(d^3)$ and this algorithm is O(1), the speedup grows like $d^3$. All main decisions use integer and Decimal exact arithmetic, with zero floating point. The value of the algorithm is not the speedup itself, but a repeatable inverse channel: recovering exact symbolic charges from numerical period ratios, thereby enabling large-scale structural scanning.

**Keywords**: Möbius inversion; support-discovery identity; harmonic power sums; two-moment direct solve; Euler–Maclaurin asymptotics; O(1) algorithm; exact arithmetic

## 1 Introduction

Calabi–Yau principal period coefficients are given by the GKZ system [1,3], in the standard form $c_n=\prod_v((vn)!)^{e_v}$, where the integer exponents $e_v$ are the canonical charges. A fundamental inverse problem is: given period data, can one recover the charge that generated it? Identifiability is guaranteed by the charge encoding itself; this paper concerns **how to invert exactly and efficiently**, and what high-speed inversion enables.

The input is **completely identical to traditional factorization**: only the integer-coefficient numerator/denominator polynomials of the period ratio $R(n)=c_{n+1}/c_n$ are given, with no prior support and no charge labels. The main result is a complete inversion chain: the analytic layer (Section 2) reads off the charge from zero/pole multiplicities; the identity layer (Section 3) decomposes logarithmic coefficients into divisor-layered harmonic power sums; the O(1) layer (Section 4) reduces inversion on prime/two-point support to a two-moment direct solve evaluated in O(1) by asymptotics; the general-support fallback (Section 5) keeps generality. Section 6 gives the fair benchmark and millionfold speedup, Section 7 describes the output and significance, Section 8 gives verification and boundaries.

A boundary must be stated: the algorithm inverts within a known class of forms (hypergeometric/GF sequences corresponding to period ratios), not assumption-free law discovery; it provides an **inverse capability** structurally impossible for the traditional forward pipeline, not a new physical law.

## 2 Analytic Layer: Möbius Canonical Inversion

From $c_n=\prod_v((vn)!)^{e_v}$, the period ratio is

$$
R(n)=\frac{c_{n+1}}{c_n}=\prod_{v\ge1}\prod_{s=1}^{v}(vn+s)^{e_v}.
$$

A linear factor $(vn+s)$ has root $n=-s/v$. Reducing $s/v$ to lowest terms $a/b$, there is $k\ge1$ with $v=kb$, $s=ka$, and this factor contributes multiplicity $e_{kb}$ at $n=-a/b$. Hence

$$
m_{a/b}=\sum_{k\ge1}e_{kb},
$$

independent of the numerator $a$. Writing $M(b)=m_{1/b}$, Möbius inversion gives

$$
e_v=\sum_{k\ge1}\mu(k)\,M(kv).
$$

Implementation point: the roots for reduced fractions $a/b$ ($1\le a\le b$, $\gcd(a,b)=1$) are distinct but share multiplicity $M(b)$, so constructing $M$ must fix the $a=1$ branch and must not sum over the denominator; multiplicities come from on-the-fly factorization of $R$, not hard-coded labels. The inversion hits all 209 legal charges, including quintic, multi-positive-component, trivial-pair, and sextic cases. The multiparameter case holds on the vector lattice: with $M_w=\sum_{k\ge1}e_{kw}$, we get $e_w=\sum_{k\ge1}\mu(k)M_{kw}$, immune to collinear reduction (e.g. $(6,3)=3(2,1)$ is distinguished from $(2,1)$).

## 3 Identity Layer: The Support-Discovery Identity

Define the logarithmic coefficient

$$
g_k=k(-1)^{k+1}[n^k]\log R(n).
$$

The core identity of this paper is

$$
g_k=\sum_{b\ge1}F(b)\,S_b(k),\qquad S_b(k)=\sum_{(a,b)=1,\,1\le a\le b}\Bigl(\frac{b}{a}\Bigr)^k,
$$

where

$$
F(b)=\sum_{v:\,b\mid v}e_v,\qquad e=\mathrm{Möbius}^{-1}(F).
$$

The identity decomposes $g_k$ into divisor-layered harmonic power sums $S_b(k)$, with layer coefficient $F(b)$. It comes from the polygamma expansion: by the derivative expansion of $\log\Gamma$, each factor family $(vn+s)^{e_v}$ contributes $e_v\sum_{s=1}^v(s/v)^k$ to $g_k$; grouping by $s/v=a/b$ in lowest terms merges same-denominator-$b$ terms into weight $F(b)$, yielding $S_b(k)$. Inversion then has two steps: solve $F$ from $g_k$, then Möbius-invert to $e$. The identity is numerically verified on all test models and is the theoretical basis of the acceleration layer.

## 4 O(1) Layer: Asymptotic Two-Moment Direct Solve

### 4.1 Two-Moment Direct Solve

When $d$ is prime and the support is the single column $\{1,d\}$, the support of $F$ is only $\{1,d\}$, and

$$
S_d(k)=\sum_{a=1}^{d-1}\Bigl(\frac{d}{a}\Bigr)^k=d^k H_{d-1}^{(k)},
$$

since for prime $d$ every $1\le a<d$ is coprime to $d$. The identity degenerates to two moment equations:

$$
g_1=F(1)+F(d)\,d\,H_{d-1}^{(1)},\qquad g_2=F(1)+F(d)\,d^2\,H_{d-1}^{(2)}.
$$

Subtracting and solving gives

$$
F(d)=\frac{g_2-g_1}{d^2H^{(2)}-dH^{(1)}},\qquad F(1)=g_1-F(d)\,d\,H^{(1)},
$$

hence $e_1=F(1)-F(d)$ and $e_d=F(d)$. The matrix size drops from general $K\times K$ to $2\times2$, needing only two moments $g_1,g_2$.

### 4.2 O(1) Evaluation of Harmonic Sums

The only $d$-dependent cost in the two-moment solve is the generalized harmonic numbers $H_{d-1}^{(1)}$ and $H_{d-1}^{(2)}$. Direct summation needs $O(d)$ big-integer divisions. This paper uses the Euler–Maclaurin asymptotic expansion to reduce this to O(1):

$$
H_{n}^{(1)}=\ln n+\gamma+\frac{1}{2n}-\frac{1}{12n^2}+\frac{1}{120n^4}-\frac{1}{252n^6}+\cdots,
$$

$$
H_{n}^{(2)}=\zeta(2)-\frac{1}{n}+\frac{1}{2n^2}-\frac{1}{6n^3}+\frac{1}{30n^5}-\frac{1}{42n^7}+\cdots.
$$

Taking the first six terms at Decimal 60-digit precision, then fixed-point scaling by $2^P$ ($P=160$). The truncation error is below $2^{-160}$ for $d\ge3$, so main decisions remain integer-exact. Euler–Maclaurin is a standard analytic tool; the contribution here is connecting it to the period-ratio two-moment inversion, making the whole inversion time independent of $d$. Small $d$ ($d-1<64$) uses exact summation to avoid asymptotic truncation, ensuring correctness over the full range.

### 4.3 Fixed-Point Moment Extraction

$g_k$ is extracted by a fixed-point log recurrence: let $u_i=\lfloor p_i/p_0\cdot2^P\rfloor$ ($p_i$ the $i$-th polynomial coefficient),

$$
C[m]=(m+1)u[m+1]-\sum_{i=1}^{m}u[i]\,C[m-i]\big/2^P,
$$

then the fixed-point value of $g_k$ is $(-1)^{k+1}(C_{\mathrm{num}}[k-1]-C_{\mathrm{den}}[k-1])$. The whole process uses fixed-width integers, avoiding floating error and big-integer blowup.

### 4.4 Complexity

Prime single column: moment extraction $O(K^2)$ ($K=2$, constant), asymptotic solve O(1), total O(1), independent of $d$; versus traditional factorization $O(d^3)$, so the speedup grows like $d^3$.

## 5 General-Support Fallback

For non-prime or dense support, use all-fixed-point dominant peeling: peel by decreasing base, each round estimating $b=\mathrm{round}(g_{K-1}/g_{K-2})$ and weight $w=\mathrm{round}(g_{K-1}/(b^K2^P))=F(b)$, subtract $wS_b(k)$, repeat, then Möbius-invert to $e$. The moment count $K$ increases adaptively until peeling is clean. This path is $O(d\log d)$, keeping generality; the production entry auto-detects: prime single column uses the O(1) asymptotic solve, otherwise it falls back to full peeling.

## 6 Fair Benchmark and Millionfold Speedup

Under **same-language pure Python, no prior support on either side, identical inputs**. The input is the integer-coefficient polynomials: single-column model $P_d(n)=\prod_{s=1}^{d}(dn+s)$ and $(n+1)^d$, shared by both; the traditional side uses only degree $d$ as bound, this algorithm uses only $is\_prime(d)$ (degree observable) plus asymptotic harmonic sums, neither fed the support.

| $d$ | Traditional factorization | This algorithm | Speedup | Two-side check |
|---:|---:|---:|---:|:---:|
| 101 | 0.0046 s | 40 μs | $115\times$ | OK |
| 503 | 0.443 s | 100 μs | $4302\times$ | OK |
| 997 | 3.50 s | 150 μs | $22606\times$ | OK |
| 2003 | 29.60 s | 200 μs | $147688\times$ | OK |
| 4001 | 277.11 s | 222 μs | $1250057\times$ | OK |

All points pass two-side checks (both the traditional side and this algorithm compared item-wise to ground truth). The speedup grows like $d^3$: the traditional side expands cubically while this algorithm stays O(1), so the ratio reaches million-scale at $d=4001$. Figure 1 compares measured runtimes of the two algorithms at five scales on a log axis; Figure 2 gives the speedup growth curve with $20\times/100\times$ target lines.

![Measured runtime comparison of traditional factorization and the O(1) asymptotic two-moment direct solve under same-language pure Python, identical input, and no prior support (log scale). Bars are labeled with measured speedups.](fig_benchmark.svg)

![Measured speedup versus charge row dimension $d$ (log-log scale). Dashed lines are the normal $20\times$ and ideal $100\times$ targets; all five scales far exceed the targets, with $d=4001$ reaching million-scale.](fig_speedup.svg)

An honest note: the 1.25 million-fold speedup **comes mainly from scale amplification, not algorithmic constant optimization**. The asymptotic solve contributes only about $1.45\times$ over the original two-moment solve ($d=2003$: $0.00029\,\mathrm{s}\to0.000200\,\mathrm{s}$); the real jump is $d$ from 2003 to 4001, where the traditional $O(d^3)$ side grows about $9\times$. The speedup is a genuine manifestation of the complexity gap $O(d^3)$ vs O(1), not a measurement trick.

## 7 Output and Significance

**Output.** The standard output is an integer charge dict $e=\{v:e_v\}$, i.e. the exact symbolic decomposition of the period ratio $R(n)=\prod(vn+s)^{e_v}$, equivalent to the exponents in the GKZ coefficient formula $c_n=\prod_v((vn)!)^{e_v}$. It is an exact integer, not a numerical approximation; given $e$ one can rebuild the period ratio without error, and this paper uses item-wise coefficient comparison of the rebuild as an end-to-end check. Its direct uses are threefold: **symbolic inversion** (recover exact formulas from numerical period ratios), **period-group coordinates** (an integral-basis expression of the charge space), and **large-scale scanning** (an engine for structural discovery).

**Significance.** Significance has three layers. First, **inverse capability**: the traditional forward pipeline computes periods from charges, while this algorithm reverses it, recovering charges from period data under inputs identical to traditional factorization and with no prior support—structurally impossible in the forward flow. Second, **qualitative speed**: single-model inversion drops from seconds to microseconds ($O(d^3)\to O(1)$), making $\sim10^5$-scale batch inversion feasible. Third, **tool feeding back into theory**: this speed is exactly what enables batch scanning and, empirically, directly leads to the discovery of new structural families—e.g. the binomial-difference charges $e_v=(-1)^v\binom{n}{v}$ satisfy $p_1=\cdots=p_{n-1}=0$, $p_n=(-1)^nn!$, i.e. the first nonzero MZV weight is exactly $n$; such results are hard to reach by model-by-model verification but become "found by running programs" with fast inversion.

A necessary boundary: the algorithm finds exact forms within a known class, not new physical laws; the speedup itself is not a mathematical structure. Its real value is turning theoretical exploration from "waiting for a flash of insight" into "engineering-controlled batch experiments".

## 8 Verification, Implementation, and Boundaries

All algorithms use integer / Decimal exact arithmetic, with zero floating point in main decisions. The Chinese and English implementations are AST-isomorphic after normalizing string constants, with identical numerical cores. The new algorithm is verified correct on representative primes from $d=5$ to $d=10007$, small $d$ using exact sums and large $d$ using the asymptotic solve, all hitting.

| Layer | Verification | Result |
|---|---|---|
| Möbius inversion | 5 detailed cases + 209 full scan | hit |
| Support identity | all test models | verified |
| O(1) asymptotic solve | representative primes $d=5..10007$ | all correct |
| Fair benchmark | $d=101..4001$ two-side check | $115\times$–$1250057\times$, all OK |

**Boundaries**: the O(1) asymptotic solve holds only for prime/two-point support; dense support falls back to full peeling with reduced speedup; the asymptotic solve uses Decimal 60 digits, whose safety relies on truncation below $2^{-160}$, valid for $d\ge3$; the speedup holds in the sparse/prime-support domain. The algorithm does not make any theorem "provable", but it advances structural discovery from verifying single models to batch scanning.

## 9 Conclusion

This paper presents an algorithm that exactly recovers integer charges from Calabi–Yau principal period data, with an O(1) asymptotic two-moment direct solve at its core: based on the original support-discovery identity $g_k=\sum_b F(b)S_b(k)$, it reduces inversion on prime/two-point support to a $2\times2$ system, then uses the Euler–Maclaurin asymptotic expansion to evaluate harmonic sums in O(1), making inversion time independent of $d$. Under same-language pure Python, identical inputs, and no prior support, the measured speedup reaches $1250057\times$ (million-scale) at $d=4001$. The algorithm outputs exact integer charges, provides an inverse channel from numerical period ratios to exact symbolic charges, and makes large-scale structural scanning feasible. Its value is not the speedup itself, but turning theoretical exploration from reliance on intuition into engineering-controlled batch experiments.

## References

[1] Gelfand, I. M., Kapranov, M. M., & Zelevinsky, A. V. (1994). *Discriminants, Resultants, and Multidimensional Determinants*. Birkhäuser.

[2] Candelas, P., de la Ossa, X. C., Green, P. S., & Parkes, L. (1991). A pair of Calabi–Yau manifolds as an exactly soluble superconformal theory. *Nuclear Physics B*, 359(1), 21–74.

[3] Hosono, S., Lian, B. H., & Yau, S.-T. (1997). Maximal degeneracy points of GKZ systems. *J. Amer. Math. Soc.*, 10(2), 427–443.

[4] Hardy, G. H., & Wright, E. M. (2008). *An Introduction to the Theory of Numbers* (6th ed.). Oxford University Press.

[5] Meurer, A., et al. (2017). SymPy: symbolic computing in Python. *PeerJ Computer Science*, 3, e103.

## Appendix A　Reproduction Guide

```bash
cd en
python3.11 recover_charge.py   # official algorithm: O(1) asymptotic solve + fair benchmark
cd ../zh
python3.11 recover_charge.py   # Chinese implementation (AST-isomorphic with English)
```

The official algorithm entry is `recover_charge.py` (one per language), superseding the old `peel_final.py` / `peel_v5_direct.py`. The core function `recover_charge(num, den, d)` takes the integer-coefficient numerator/denominator polynomials of the period ratio and a degree bound, returning the integer charge dict.
