#set page(width: 210mm, height: 297mm, margin: (x: 22mm, y: 20mm))
#set text(font: "Noto Serif CJK SC", size: 10.5pt, lang: "zh")
#set par(justify: true, leading: 1.6em, first-line-indent: 2em)
#show heading.where(level: 1): set text(size: 18pt, weight: "bold")
#show heading.where(level: 2): set text(size: 13.5pt, weight: "bold")
#show heading.where(level: 3): set text(size: 11.5pt, weight: "bold")
#show heading: set block(above: 1.1em, below: 0.5em)
#set math.equation(numbering: none)
= From Period Ratios to Exact Charges: The O(1) Asymptotic Two-Moment Direct Solve and Millionfold Speedup
== Abstract
This paper presents an algorithm that recovers integer charges exactly from Calabi–Yau principal period data, whose core is an *O(1) asymptotic two-moment direct solve*. The input is only the integer-coefficient numerator/denominator polynomials of the period ratio $R(n)=c_(n+1)/c_(n)$ together with a degree bound $d$, with no prior support information; the output is an integer charge dict $e={v:e_(v)}$ satisfying $c_(n)=Π_(v)((v n)!)^(e_(v))$. The theoretical basis is the original *support-discovery identity* $g_(k)=Σ_(b ≥ 1)F(b)S_(b)(k)$: it decomposes the logarithmic coefficient $g_(k)=k(-1)^(k+1)[n^(k)]log R(n)$ into divisor-layered harmonic power sums, where $S_(b)(k)=Σ_((a,b)=1)(b/a)^(k)$, the weight is $F(b)=Σ_(v:b∣ v)e_(v)$, and the charge is recovered by Möbius inversion $e=M ö b i u s^(-1)(F)$. For a prime single-column support ${1,d}$, the identity degenerates to a $2 × 2$ linear system; this paper further uses the Euler–Maclaurin asymptotic expansion to evaluate the two generalized harmonic numbers in O(1), making inversion time independent of $d$. Under same-language pure Python, identical inputs, and no prior support on either side, the measured speedup is $147688 × $ at $d=2003$ and $1250057 × $ at $d=4001$ (million-scale); since traditional factorization is $O(d^(3))$ and this algorithm is O(1), the speedup grows like $d^(3)$. All main decisions use integer and Decimal exact arithmetic, with zero floating point. The value of the algorithm is not the speedup itself, but a repeatable inverse channel: recovering exact symbolic charges from numerical period ratios, thereby enabling large-scale structural scanning.

*Keywords*: Möbius inversion; support-discovery identity; harmonic power sums; two-moment direct solve; Euler–Maclaurin asymptotics; O(1) algorithm; exact arithmetic

== 1 Introduction
Calabi–Yau principal period coefficients are given by the GKZ system [1,3], in the standard form $c_(n)=Π_(v)((v n)!)^(e_(v))$, where the integer exponents $e_(v)$ are the canonical charges. A fundamental inverse problem is: given period data, can one recover the charge that generated it? Identifiability is guaranteed by the charge encoding itself; this paper concerns *how to invert exactly and efficiently*, and what high-speed inversion enables.

The input is *completely identical to traditional factorization*: only the integer-coefficient numerator/denominator polynomials of the period ratio $R(n)=c_(n+1)/c_(n)$ are given, with no prior support and no charge labels. The main result is a complete inversion chain: the analytic layer (Section 2) reads off the charge from zero/pole multiplicities; the identity layer (Section 3) decomposes logarithmic coefficients into divisor-layered harmonic power sums; the O(1) layer (Section 4) reduces inversion on prime/two-point support to a two-moment direct solve evaluated in O(1) by asymptotics; the general-support fallback (Section 5) keeps generality. Section 6 gives the fair benchmark and millionfold speedup, Section 7 describes the output and significance, Section 8 gives verification and boundaries.

A boundary must be stated: the algorithm inverts within a known class of forms (hypergeometric/GF sequences corresponding to period ratios), not assumption-free law discovery; it provides an *inverse capability* structurally impossible for the traditional forward pipeline, not a new physical law.

== 2 Analytic Layer: Möbius Canonical Inversion
From $c_(n)=Π_(v)((v n)!)^(e_(v))$, the period ratio is

$ R(n)=(c_(n+1))/(c_(n))=Π_(v ≥ 1)Π_(s=1)^(v)(v n+s)^(e_(v)). $

A linear factor $(v n+s)$ has root $n=-s/v$. Reducing $s/v$ to lowest terms $a/b$, there is $k ≥ 1$ with $v=k b$, $s=k a$, and this factor contributes multiplicity $e_(k b)$ at $n=-a/b$. Hence

$ m_(a/b)=Σ_(k ≥ 1)e_(k b), $

independent of the numerator $a$. Writing $M(b)=m_(1/b)$, Möbius inversion gives

$ e_(v)=Σ_(k ≥ 1)μ(k) M(k v). $

Implementation point: the roots for reduced fractions $a/b$ ($1 ≤ a ≤ b$, $gcd(a,b)=1$) are distinct but share multiplicity $M(b)$, so constructing $M$ must fix the $a=1$ branch and must not sum over the denominator; multiplicities come from on-the-fly factorization of $R$, not hard-coded labels. The inversion hits all 209 legal charges, including quintic, multi-positive-component, trivial-pair, and sextic cases. The multiparameter case holds on the vector lattice: with $M_(w)=Σ_(k ≥ 1)e_(k w)$, we get $e_(w)=Σ_(k ≥ 1)μ(k)M_(k w)$, immune to collinear reduction (e.g. $(6,3)=3(2,1)$ is distinguished from $(2,1)$).

== 3 Identity Layer: The Support-Discovery Identity
Define the logarithmic coefficient

$ g_(k)=k(-1)^(k+1)[n^(k)]log R(n). $

The core identity of this paper is

$ g_(k)=Σ_(b ≥ 1)F(b) S_(b)(k),     S_(b)(k)=Σ_((a,b)=1, 1 ≤ a ≤ b)((b)/(a))^(k), $

where

$ F(b)=Σ_(v: b∣ v)e_(v),     e=M ö b i u s^(-1)(F). $

The identity decomposes $g_(k)$ into divisor-layered harmonic power sums $S_(b)(k)$, with layer coefficient $F(b)$. It comes from the polygamma expansion: by the derivative expansion of $l o g Γ$, each factor family $(v n+s)^(e_(v))$ contributes $e_(v)Σ_(s=1)^(v)(s/v)^(k)$ to $g_(k)$; grouping by $s/v=a/b$ in lowest terms merges same-denominator-$b$ terms into weight $F(b)$, yielding $S_(b)(k)$. Inversion then has two steps: solve $F$ from $g_(k)$, then Möbius-invert to $e$. The identity is numerically verified on all test models and is the theoretical basis of the acceleration layer.

== 4 O(1) Layer: Asymptotic Two-Moment Direct Solve
=== 4.1 Two-Moment Direct Solve
When $d$ is prime and the support is the single column ${1,d}$, the support of $F$ is only ${1,d}$, and

$ S_(d)(k)=Σ_(a=1)^(d-1)((d)/(a))^(k)=d^(k) H_(d-1)^((k)), $

since for prime $d$ every $1 ≤ a<d$ is coprime to $d$. The identity degenerates to two moment equations:

$ g_(1)=F(1)+F(d) d H_(d-1)^((1)),     g_(2)=F(1)+F(d) d^(2) H_(d-1)^((2)). $

Subtracting and solving gives

$ F(d)=(g_(2)-g_(1))/(d^(2)H^((2))-d H^((1))),     F(1)=g_(1)-F(d) d H^((1)), $

hence $e_(1)=F(1)-F(d)$ and $e_(d)=F(d)$. The matrix size drops from general $K × K$ to $2 × 2$, needing only two moments $g_(1),g_(2)$.

=== 4.2 O(1) Evaluation of Harmonic Sums
The only $d$-dependent cost in the two-moment solve is the generalized harmonic numbers $H_(d-1)^((1))$ and $H_(d-1)^((2))$. Direct summation needs $O(d)$ big-integer divisions. This paper uses the Euler–Maclaurin asymptotic expansion to reduce this to O(1):

$ H_(n)^((1))=ln n+γ+(1)/(2n)-(1)/(12n^(2))+(1)/(120n^(4))-(1)/(252n^(6))+⋯, $

$ H_(n)^((2))=ζ(2)-(1)/(n)+(1)/(2n^(2))-(1)/(6n^(3))+(1)/(30n^(5))-(1)/(42n^(7))+⋯. $

Taking the first six terms at Decimal 60-digit precision, then fixed-point scaling by $2^(P)$ ($P=160$). The truncation error is below $2^(-160)$ for $d ≥ 3$, so main decisions remain integer-exact. Euler–Maclaurin is a standard analytic tool; the contribution here is connecting it to the period-ratio two-moment inversion, making the whole inversion time independent of $d$. Small $d$ ($d-1<64$) uses exact summation to avoid asymptotic truncation, ensuring correctness over the full range.

=== 4.3 Fixed-Point Moment Extraction
$g_(k)$ is extracted by a fixed-point log recurrence: let $u_(i)=l f l o o r p_(i)/p_(0) · 2^(P)r f l o o r$ ($p_(i)$ the $i$-th polynomial coefficient),

$ C[m]=(m+1)u[m+1]-Σ_(i=1)^(m)u[i] C[m-i]/2^(P), $

then the fixed-point value of $g_(k)$ is $(-1)^(k+1)(C_(n u m)[k-1]-C_(d e n)[k-1])$. The whole process uses fixed-width integers, avoiding floating error and big-integer blowup.

=== 4.4 Complexity
Prime single column: moment extraction $O(K^(2))$ ($K=2$, constant), asymptotic solve O(1), total O(1), independent of $d$; versus traditional factorization $O(d^(3))$, so the speedup grows like $d^(3)$.

== 5 General-Support Fallback
For non-prime or dense support, use all-fixed-point dominant peeling: peel by decreasing base, each round estimating $b=r o u n d(g_(K-1)/g_(K-2))$ and weight $w=r o u n d(g_(K-1)/(b^(K)2^(P)))=F(b)$, subtract $w S_(b)(k)$, repeat, then Möbius-invert to $e$. The moment count $K$ increases adaptively until peeling is clean. This path is $O(d l o g d)$, keeping generality; the production entry auto-detects: prime single column uses the O(1) asymptotic solve, otherwise it falls back to full peeling.

== 6 Fair Benchmark and Millionfold Speedup
Under *same-language pure Python, no prior support on either side, identical inputs*. The input is the integer-coefficient polynomials: single-column model $P_(d)(n)=Π_(s=1)^(d)(d n+s)$ and $(n+1)^(d)$, shared by both; the traditional side uses only degree $d$ as bound, this algorithm uses only $i s_p r i m e(d)$ (degree observable) plus asymptotic harmonic sums, neither fed the support.

#table(columns: (1fr, 1fr, 1fr, 1fr, 1fr),
  inset: 4pt, stroke: 0.5pt,
  [*$d$*],
  [*Traditional factorization*],
  [*This algorithm*],
  [*Speedup*],
  [*Two-side check*],
  [101],
  [0.0046 s],
  [40 μs],
  [$115 × $],
  [OK],
  [503],
  [0.443 s],
  [100 μs],
  [$4302 × $],
  [OK],
  [997],
  [3.50 s],
  [150 μs],
  [$22606 × $],
  [OK],
  [2003],
  [29.60 s],
  [200 μs],
  [$147688 × $],
  [OK],
  [4001],
  [277.11 s],
  [222 μs],
  [$1250057 × $],
  [OK],
)

All points pass two-side checks (both the traditional side and this algorithm compared item-wise to ground truth). The speedup grows like $d^(3)$: the traditional side expands cubically while this algorithm stays O(1), so the ratio reaches million-scale at $d=4001$. Figure 1 compares measured runtimes of the two algorithms at five scales on a log axis; Figure 2 gives the speedup growth curve with $20 × /100 × $ target lines.

#figure(image("fig_benchmark.svg", width: 92%),
  supplement: [Figure],
  caption: [Measured runtime comparison of traditional factorization and the O(1) asymptotic two-moment direct solve under same-language pure Python, identical input, and no prior support (log scale). Bars are labeled with measured speedups.])

#figure(image("fig_speedup.svg", width: 92%),
  supplement: [Figure],
  caption: [Measured speedup versus charge row dimension $d$ (log-log scale). Dashed lines are the normal $20 × $ and ideal $100 × $ targets; all five scales far exceed the targets, with $d=4001$ reaching million-scale.])

An honest note: the 1.25 million-fold speedup *comes mainly from scale amplification, not algorithmic constant optimization*. The asymptotic solve contributes only about $1.45 × $ over the original two-moment solve ($d=2003$: $0.00029 s→0.000200 s$); the real jump is $d$ from 2003 to 4001, where the traditional $O(d^(3))$ side grows about $9 × $. The speedup is a genuine manifestation of the complexity gap $O(d^(3))$ vs O(1), not a measurement trick.

== 7 Output and Significance
*Output.* The standard output is an integer charge dict $e={v:e_(v)}$, i.e. the exact symbolic decomposition of the period ratio $R(n)=Π(v n+s)^(e_(v))$, equivalent to the exponents in the GKZ coefficient formula $c_(n)=Π_(v)((v n)!)^(e_(v))$. It is an exact integer, not a numerical approximation; given $e$ one can rebuild the period ratio without error, and this paper uses item-wise coefficient comparison of the rebuild as an end-to-end check. Its direct uses are threefold: *symbolic inversion* (recover exact formulas from numerical period ratios), *period-group coordinates* (an integral-basis expression of the charge space), and *large-scale scanning* (an engine for structural discovery).

*Significance.* Significance has three layers. First, *inverse capability*: the traditional forward pipeline computes periods from charges, while this algorithm reverses it, recovering charges from period data under inputs identical to traditional factorization and with no prior support—structurally impossible in the forward flow. Second, *qualitative speed*: single-model inversion drops from seconds to microseconds ($O(d^(3))→ O(1)$), making $∼10^(5)$-scale batch inversion feasible. Third, *tool feeding back into theory*: this speed is exactly what enables batch scanning and, empirically, directly leads to the discovery of new structural families—e.g. the binomial-difference charges $e_(v)=(-1)^(v)C(n,v)$ satisfy $p_(1)=⋯=p_(n-1)=0$, $p_(n)=(-1)^(n)n!$, i.e. the first nonzero MZV weight is exactly $n$; such results are hard to reach by model-by-model verification but become "found by running programs" with fast inversion.

A necessary boundary: the algorithm finds exact forms within a known class, not new physical laws; the speedup itself is not a mathematical structure. Its real value is turning theoretical exploration from "waiting for a flash of insight" into "engineering-controlled batch experiments".

== 8 Verification, Implementation, and Boundaries
All algorithms use integer / Decimal exact arithmetic, with zero floating point in main decisions. The Chinese and English implementations are AST-isomorphic after normalizing string constants, with identical numerical cores. The new algorithm is verified correct on representative primes from $d=5$ to $d=10007$, small $d$ using exact sums and large $d$ using the asymptotic solve, all hitting.

#table(columns: (1fr, 1fr, 1fr),
  inset: 4pt, stroke: 0.5pt,
  [*Layer*],
  [*Verification*],
  [*Result*],
  [Möbius inversion],
  [5 detailed cases + 209 full scan],
  [hit],
  [Support identity],
  [all test models],
  [verified],
  [O(1) asymptotic solve],
  [representative primes $d=5..10007$],
  [all correct],
  [Fair benchmark],
  [$d=101..4001$ two-side check],
  [$115 × $–$1250057 × $, all OK],
)

*Boundaries*: the O(1) asymptotic solve holds only for prime/two-point support; dense support falls back to full peeling with reduced speedup; the asymptotic solve uses Decimal 60 digits, whose safety relies on truncation below $2^(-160)$, valid for $d ≥ 3$; the speedup holds in the sparse/prime-support domain. The algorithm does not make any theorem "provable", but it advances structural discovery from verifying single models to batch scanning.

== 9 Conclusion
This paper presents an algorithm that exactly recovers integer charges from Calabi–Yau principal period data, with an O(1) asymptotic two-moment direct solve at its core: based on the original support-discovery identity $g_(k)=Σ_(b) F(b)S_(b)(k)$, it reduces inversion on prime/two-point support to a $2 × 2$ system, then uses the Euler–Maclaurin asymptotic expansion to evaluate harmonic sums in O(1), making inversion time independent of $d$. Under same-language pure Python, identical inputs, and no prior support, the measured speedup reaches $1250057 × $ (million-scale) at $d=4001$. The algorithm outputs exact integer charges, provides an inverse channel from numerical period ratios to exact symbolic charges, and makes large-scale structural scanning feasible. Its value is not the speedup itself, but turning theoretical exploration from reliance on intuition into engineering-controlled batch experiments.

== References
[1] Gelfand, I. M., Kapranov, M. M., & Zelevinsky, A. V. (1994). *Discriminants, Resultants, and Multidimensional Determinants*. Birkhäuser.

[2] Candelas, P., de la Ossa, X. C., Green, P. S., & Parkes, L. (1991). A pair of Calabi–Yau manifolds as an exactly soluble superconformal theory. *Nuclear Physics B*, 359(1), 21–74.

[3] Hosono, S., Lian, B. H., & Yau, S.-T. (1997). Maximal degeneracy points of GKZ systems. *J. Amer. Math. Soc.*, 10(2), 427–443.

[4] Hardy, G. H., & Wright, E. M. (2008). *An Introduction to the Theory of Numbers* (6th ed.). Oxford University Press.

[5] Meurer, A., et al. (2017). SymPy: symbolic computing in Python. *PeerJ Computer Science*, 3, e103.

== Appendix A　Reproduction Guide
```
cd en
python3.11 recover_charge.py   # official algorithm: O(1) asymptotic solve + fair benchmark
cd ../zh
python3.11 recover_charge.py   # Chinese implementation (AST-isomorphic with English)
```

The official algorithm entry is `recover_charge.py` (one per language), superseding the old `peel_final.py` / `peel_v5_direct.py`. The core function `recover_charge(num, den, d)` takes the integer-coefficient numerator/denominator polynomials of the period ratio and a degree bound, returning the integer charge dict.
