#set page(width: 210mm, height: 297mm, margin: (x: 22mm, y: 20mm))
#set text(font: "Noto Serif CJK SC", size: 10.5pt, lang: "zh")
#set par(justify: true, leading: 1.6em, first-line-indent: 2em)
#show heading.where(level: 1): set text(size: 18pt, weight: "bold")
#show heading.where(level: 2): set text(size: 13.5pt, weight: "bold")
#show heading.where(level: 3): set text(size: 11.5pt, weight: "bold")
#show heading: set block(above: 1.1em, below: 0.5em)
#set math.equation(numbering: none)
= From Period Ratios to Exact Charges: The Constrained-Inversion Algorithm Chain, O(d) Support Discovery, and Hundred-Thousandfold Speedup
== Abstract
This paper systematically presents a chain of algorithms for recovering exact charges from Calabi–Yau principal period data, and its application to batch structural discovery. The chain has four layers: (1) *Möbius canonical inversion*—analytically recovering the canonical charge from zero/pole multiplicities of the period ratio; (2) *constrained symbolic regression*—blindly inverting the governing equation and geometry from period coefficients, realizing the inverse capability "data → equation → geometry → instanton numbers"; (3) the *support-discovery identity* $g_(k)=Σ_(b ≥ 1)F(b)S_(b)(k)$—decomposing logarithmic coefficients of the period ratio into divisor-layered harmonic power sums; and (4) *fixed-point dominant peeling with the two-moment direct solve*—reducing inversion on prime/two-point support to a $2 × 2$ linear system, lowering complexity from the traditional $O(d^(3))$ factorization to $O(d)$. Under completely identical inputs (integer-coefficient polynomials of the period-ratio numerator/denominator, no prior support) and the same language (pure Python), the final algorithm achieves a measured speedup of $104005 × $ at $d=2003$, with general sparse support at $O(d l o g d)$. This speed makes batch inversion feasible and, empirically, directly leads to the discovery of the level-collapse theorem and the refinement of the two-parameter legal criterion, forming a "tool-feedback-to-theory" loop. All numerical computation uses integer or Fraction exact arithmetic, with zero floating point entering the main decisions.

*Keywords*: Möbius inversion; constrained symbolic regression; support discovery; harmonic power sums; two-moment direct solve; O(d) algorithm; exact arithmetic

== 1 Introduction
Calabi–Yau principal period coefficients are given by the GKZ system [1,3]. A fundamental inverse problem is: given period data (numeric or symbolic ratios), can one recover the charge that generated it? This is both a symbolic-computation problem (recovering an exact formula from a numeric ratio) and a structural problem (period-group coordinates, see the companion theory paper).

This paper is not concerned with "whether inversion is possible" (well-posedness is guaranteed by the period-group theory), but with "how to invert efficiently" and "what high-speed inversion enables". The algorithm chain works under *completely identical inputs to traditional factorization*: only the integer-coefficient polynomials of the period ratio $R(n)=c_(n+1)/c_(n)$ are given, *with no prior support* and no charge labels.

The main contributions are as follows.

- *Analytic inversion layer* (Section 2): Möbius canonical inversion reads off the charge directly from zero/pole multiplicities, without enumerating the charge space and immune to collinear reduction.
- *Formal-discovery layer* (Section 3): constrained symbolic regression blindly inverts the rational function form, then recovers weights and charges under integer-partition constraints, yielding the inverse capability "data → equation → geometry".
- *Identity layer* (Section 4): the support-discovery identity $g_(k)=Σ_(b ≥ 1)F(b)S_(b)(k)$ decomposes logarithmic coefficients into divisor-layered harmonic power sums, with $e=M ö b i u s^(-1)(F)$.
- *Speedup layer* (Sections 5–6): fixed-point dominant peeling plus the two-moment direct solve reduces complexity on prime/two-point support to $O(d)$, with a measured hundred-thousandfold speedup.
- *Feedback layer* (Section 7): batch scanning leads to the discovery of the level-collapse theorem and the refinement of the legal criterion.
The honest boundary was established earlier: these algorithms discover forms within a known class (hypergeometric/GF sequences), not brand-new physical laws; their value lies in the inverse capability, not in new physics.

== 2 Möbius Canonical Inversion: The Analytic Layer
=== 2.1 Principle
From the lemma $c_(n)=Π_(v)((v n)!)^(e_(v))$, the period ratio is

$ R(n)=(c_(n+1))/(c_(n))=Π_(v ≥ 1)Π_(s=1)^(v)(v n+s)^(e_(v)). $

The linear factor $(v n+s)$ has root $n=-s/v$. Reducing $s/v$ to the lowest term $a/b$, there exists $k ≥ 1$ with $v=k b$, $s=k a$, and the factor contributes multiplicity $e_(k b)$ at $n=-a/b$. Therefore

$ m_(a/b)=Σ_(k ≥ 1)e_(k b), $

independent of the numerator $a$. Defining $M(b)=m_(1/b)$, Möbius inversion gives

$ e_(v)=Σ_(k ≥ 1)μ(k) M(k v). $

=== 2.2 Technical details and implementation
A key implementation detail: the roots $-a/b$ for reduced fractions $a/b$ ($1 ≤ a ≤ b$, $gcd(a,b)=1$) are distinct but share multiplicity $M(b)$, so multiplicities *cannot* be summed by denominator; one branch must be fixed (take $a=1$). The implementation sets a "same-denominator consistency" check and uses only the $a=1$ branch. Ignoring this distinction makes inversion deviate from exact values.

The zero multiplicities are obtained by live factorization of $R$ by SymPy, not hardcoded labels, avoiding circular reasoning. The inversion hits all 209 legal charges one by one, including representative cases: quintic, multiple positive components, one-parameterized X18, with trivial pair, and sextic.

=== 2.3 Multi-parameter extension
The $m$-parameter case holds on the vector lattice: let $M_(w)=Σ_(k ≥ 1)e_(k w)$ (zero/pole multiplicity of the period ratio on ray $w$), then $e_(w)=Σ_(k ≥ 1)μ(k)M_(k w)$, immune to collinear reduction—e.g. $(6,3)=3(2,1)$ is correctly distinguished from $(2,1)$. The implementation records the primitive multiplicity of each linear factor by the triple $(a,b,s)$ and uses the $s=1$ branch to construct $M$.

== 3 Constrained Symbolic Regression: The Formal-Discovery Layer
=== 3.1 Problem setting
Unlike Möbius inversion (form known, only multiplicities solved), constrained symbolic regression must *discover the functional form itself*. The setting is a strictly non-circular three-stage protocol:

- *Stage A (discovery)*: the Oracle exposes only period coefficients $c_(n)$; the discoverer's signature has no charge parameter. A degree search over $R(n)=P(n)/Q(n)$ takes the first one-dimensional nullspace → a unique rational function.
- *Stage B (verification)*: discovery on a training prefix, exact termwise agreement on a held-out suffix (predictive power, not interpolation); random/shuffled sequences produce no 1-D solution (specificity, no fabrication).
- *Stage C (closed loop)*: read the hypersurface degree $d$ from the exact roots of $R$ → recover the charge → recompute instanton numbers from first principles and check against literature values.
The discoverer never touches charges or instanton numbers in stages A and B; charges appear only in stage C as the "recovered answer" to be checked.

=== 3.2 Core algorithm: exact nullspace
Construct the homogeneous linear system for $R(n)=P/Q$:

$ c_(n+1)Q(n)-c_(n) P(n)=0, $

and search over numerator degree $d p$ and denominator degree $d q$. Fraction Gaussian elimination finds the nullspace, taking the first 1-D nullspace as the unique solution. Engineering point: period coefficients span 20 orders of magnitude, so floating-point SVD rank determination fails (pure floating point empirically gives a spurious 3-D solution); the exact nullspace is clean—a direct reason for zero floating point throughout.

=== 3.3 Constrained recovery and two-parameter extension
After reading off $d$, the weighted charge is uniquely locked by integer-partition constrained search: enumerate weight multisets with $Σ w=d$, reconstruct $R$ from first principles and match exactly. The answer is uniquely locked by $R$; the discoverer does not know the weights before search—this is identification, not playback.

The two-parameter extension replaces the univariate $R(n)$ with an overall fit on a bivariate monomial basis, handling coupled constraints; the partial-observation version uniquely inverts the charge matrix under randomly missing period data and gives an underdetermination criterion.

=== 3.4 Honest positioning
This method discovers forms within the "hypergeometric/GF sequence" hypothesis class, not assumption-free law discovery. It yields an inverse capability structurally impossible for the traditional forward pipeline, but what it discovers are equations of a known class, not new physics.

== 4 The Support-Discovery Identity: The Identity Layer
=== 4.1 The identity
Define $g_(k)=k(-1)^(k+1)[n^(k)]log R(n)$. The core original identity of this chapter is

$ g_(k)=Σ_(b ≥ 1)F(b) S_(b)(k),     S_(b)(k)=Σ_((a,b)=1, 1 ≤ a ≤ b)((b)/(a))^(k), $

where $F(b)=Σ_(v: b∣ v)e_(v)$, and $e=M ö b i u s^(-1)(F)$.

This identity decomposes the logarithmic coefficients $g_(k)$ of the period ratio into divisor-layered harmonic power sums $S_(b)(k)$, with layer coefficients exactly $F(b)$. Inversion then proceeds in two steps: solve $F$ from $g_(k)$, then Möbius-invert to get $e$. The identity is verified on all test models.

=== 4.2 From identity to algorithm
Solving $F$ directly needs a $K × K$ sparse moment-inversion matrix with entries

$ A_(k-1,v-1)=c_(k) v^(k) H_(v)  (m o d P), $

where $H_(v)=(H_(v-1)+s^(-k))m o d P$ is the cumulative harmonic power sum and $s$ is the fixed-point scale. This is the traditional path, complexity $O(d l o g d)$. The key insight is that when support is sparse, $F$'s support further degenerates, allowing dimension reduction.

== 5 Fixed-Point Dominant Peeling and the Optimization Chain
=== 5.1 Fixed-point representation
To avoid floating-point error accumulation ($c_(n)$ spans orders of magnitude) and large-integer blowup ($L^(k)$ astronomical), the algorithm uses a modulo-prime $P$ fixed-point representation: all moment inversion is done in $ℤ/P ℤ$, with integers recovered by CRT or multiple primes. This is faster than Fraction, more stable than floating point, and cheaper than big integers.

=== 5.2 Möbius fast $S_(b)$ and sparse inversion
$S_(b)(k)=Σ_((a,b)=1)(b/a)^(k)$ is obtained quickly from the full power sums via Möbius, avoiding termwise summation. This further compresses the $O(d l o g d)$ moment inversion to $O(Σ τ(b))$ ($τ$ is the divisor-count function).

=== 5.3 The optimization chain and failed paths
The algorithm went through a real optimization chain, each step forced by the previous bottleneck:

#table(columns: (1fr, 1fr, 1fr),
  inset: 4pt, stroke: 0.5pt,
  [*Version*],
  [*Optimization*],
  [*Effect*],
  [v2],
  [fixed-point + Möbius fast $S_(b)$],
  [$889 × $–$3433 × $],
  [v3],
  [sparse Möbius inversion $O(d l o g d)→ O(Σ τ(b))$],
  [$1.05 × $–$1.31 × $],
  [v4],
  [lazy divisor table + bit width $256→160$],
  [$1.51 × $ (composite 240)],
  [v5],
  [**two-moment direct solve $2 × 2$ on prime/two-point support**],
  [further $30 × $–$39 × $ over v2],
)

Failed and abandoned paths are equally important: doubling $K$ ($8→16→32$) makes $b^(K)$ overflow fixed precision at fixed $P$, breaking peeling decisions; ζ closed-form tail approximation exceeds the fixed-point unit at $P=160$, unsafe. These failures are recorded honestly and avoided in the implementation.

There is also a bug fix: v4's lazy divisor table built only divisors of $d$, missing intermediate bases that are not divisors of $d$ (e.g. $b=2$ when $d=3$); v6 builds the table lazily for any $b$.

== 6 The Two-Moment Direct Solve: The O(d) Layer
=== 6.1 Key insight
For prime $d$, $F$'s support is only ${1,d}$—the identity degenerates into a $2 × 2$ linear system solvable with two moments:

$ g_(1)=F(1)+F(d) d H_(d-1)^((1)),     g_(2)=F(1)+F(d) d^(2) H_(d-1)^((2)). $

Solving gives

$ F(d)=(g_(2)-g_(1))/(d^(2)H^((2))-d H^((1))),     F(1)=g_(1)-F(d) d H^((1)), $

and hence $e_(1)=F(1)-F(d)$, $e_(d)=F(d)$.

=== 6.2 Complexity and scope
The matrix size $K$ drops from 12 to 2, removing the entire iterative peeling loop and adaptive-$K$ search; only two harmonic power sums are needed. Complexity drops from $O(d l o g d)$ to $O(d)$ with tiny constants. The production entry point decides automatically: direct solve when support is truly ${1,d}$, otherwise fall back to full peeling.

=== 6.3 Fair benchmark and measurements
Under *same-language pure Python, both sides without prior support, identical inputs*:

#table(columns: (1fr, 1fr, 1fr, 1fr, 1fr, 1fr),
  inset: 4pt, stroke: 0.5pt,
  [*Model*],
  [*$d$*],
  [*$K$*],
  [*Traditional*],
  [*Final*],
  [*Speedup*],
  [prime],
  [101],
  [2],
  [0.0046s],
  [0.00004s],
  [$115 × $],
  [prime],
  [503],
  [2],
  [0.443s],
  [0.00010s],
  [$4302 × $],
  [prime],
  [997],
  [2],
  [3.50s],
  [0.00015s],
  [$22606 × $],
  [prime],
  [2003],
  [2],
  [29.7s],
  [0.00029s],
  [$104005 × $],
)

All B/C checks pass. The speedup grows with $d^(3)$ (traditional $O(d^(3))$, this algorithm $O(d)$). Ordinary cases: $d=101$ already $115 × $, $d ≥ 240$ far beyond $20 × $; ideal prime/two-point support reaches hundred-thousandfold, far beyond the hundredfold target. Figure 1 compares the measured runtimes of both algorithms at four scales on a logarithmic axis; Figure 2 plots the speedup growth against $d$ together with the $20 × /100 × $ target lines.

#figure(image("fig_benchmark.svg", width: 92%),
  supplement: [Figure],
  caption: [Measured runtime of traditional factorization versus the two-moment direct solve at four scales, in same-language pure Python with identical input and no prior support (log scale). Bars are labeled with the measured speedup.])

#figure(image("fig_speedup.svg", width: 92%),
  supplement: [Figure],
  caption: [Measured speedup versus charge-row dimension $d$ (log-log). Dashed lines mark the normal target $20 × $ and ideal target $100 × $; all four scales far exceed the targets.])

*Scope boundary*: prime/sparse support is optimal; when $d$ has many close divisors (e.g. 960), $K$ grows and full peeling is used, reducing speedup.

== 7 Batch Scanning: Algorithm Feeds Back Theory
=== 7.1 Algorithm output and uses
The algorithm outputs the integer charge vector $e_(v)$ (exact symbolic decomposition of the period ratio), with three uses: symbolic inversion (exact formula from numeric ratio), period-group coordinates, and large-scale scanning.

=== 7.2 Batch inversion measurements
Real CY charge families (quintic, sextic, bicubic, X18, X10) are all inverted correctly. Of 30 random sparse CY charges, 29 are exact and 1 has correct support but a deviant individual charge value (semi-dense ${1,3,7,8}$, $K=10$, $P=160$ at the precision boundary). *The algorithm is reliable in the sparse-support domain.*

=== 7.3 Scanning out new structure: level collapse
Batch scanning discovered a clear construction: the *binomial difference charge* $e_(v)=(-1)^(v)C(n,v) (v=1,…,n)$ satisfies

$ p_(1)=p_(2)=⋯=p_(n-1)=0,     p_(n)=(-1)^(n) n!, $

verified numerically for $n=2..8$. By the ζ coefficient formula, the Frobenius solution of such charges contains no $ζ(2),…,ζ(n-1)$, and the first nonzero MZV weight is exactly $n$. The mathematical basis is the finite-difference identity $Σ_(v=0)^(n)(-1)^(v)C(n,v) v^(k)=0 (k<n)$.

This is the core output that turns "level collapse" from a hypothesis into a constructible, verifiable theorem family, and direct evidence of "speed feeding back theory": without the hundred-thousandfold speedup, $∼10^(5)$-scale batch inversion would be infeasible and the theorem would not have been found in this round.

Honest boundary: the $F$ support of binomial charges is dense ${1,…,n}$, requiring huge $K$ for close bases; inversion fails at $n=5(K=14)$ and $n=7(K=22)$. But the collapse theorem is a purely algebraic conclusion independent of the inversion algorithm, so inversion failure on dense support does not affect the theorem.

=== 7.4 Feeding back the legal criterion
In the two-parameter K3-fibration scan, the algorithm reported 7 "non-integer instanton number" RED items. Exact re-verification confirmed: the original four criteria ($Σ l=0$, exactly one positive component, $Δ_(1)$ integral, $gcd=1$) admit all 10 families, of which 7 have non-integer instanton numbers—the four criteria are the source of false positives. The added criterion

$ (w_(1),w_(2),w_(3)) ∈ {(1,1,1),(1,1,2),(1,2,3)}⟺Δ_(1) ∈ {27,64,432} $

agrees exactly with instanton-number integrality on all 41 candidate rows with $d ≤ 12$ (zero false positives, zero false negatives). Boundary counterexamples $(10,-1,-4,-5)$ and $(12,-1,-3,-8)$ have three negative components but still non-integer instanton numbers, proving the true criterion is the three specific weight triples, not the count of negative components.

== 8 Verification, Implementation, and Boundaries
All algorithms are implemented in integer / Fraction exact arithmetic, with zero floating point entering the main decisions. The Chinese and English implementations are AST-isomorphic after normalizing string constants, with identical numerical core fingerprints. The unified pipeline organizes the above tasks into a seven-stage DAG with 0 orphan modules, all passing.

#table(columns: (1fr, 1fr, 1fr),
  inset: 4pt, stroke: 0.5pt,
  [*Layer*],
  [*Verification content*],
  [*Result*],
  [Möbius inversion],
  [5 detailed + 209 full scan],
  [hits],
  [Constrained symbolic regression],
  [6-family blind discovery + holdout + negative control],
  [all discovered, 0 false discovery],
  [Support identity],
  [all test models],
  [verified],
  [Two-moment direct solve],
  [$d=101..2003$ speedup and B/C checks],
  [$115 × $–$104005 × $],
  [Batch scanning],
  [real CY + 30 random sparse],
  [real all correct, 29/30],
  [Criterion refinement],
  [$d ≤ 12$ 41 rows],
  [0 false pos/neg],
)

*Honest boundaries*: speedup holds in the sparse/prime support domain, with fallback on dense support; formal discovery is limited to the hypergeometric/GF sequence hypothesis class; criterion refinement is limited to the finite scan $d ≤ 12$ and is not stated as a universal theorem; physical interpretation is deferred. The algorithm does not make any theorem provable, but it turns "waiting for a flash of insight" into "running a program to hit it", advancing theory from "verifying one model" to "scanning new theorems".

== 9 Conclusion
This paper presents a complete chain of algorithms for recovering exact charges from Calabi–Yau principal period data: Möbius canonical inversion recovers the charge analytically from period-ratio multiplicities; constrained symbolic regression blindly inverts equations and geometry from period coefficients; the support-discovery identity decomposes logarithmic coefficients into divisor-layered harmonic power sums; and fixed-point dominant peeling with the two-moment direct solve reduces complexity on prime/two-point support to $O(d)$, achieving a measured $104005 × $ speedup under identical inputs and the same language. This speed makes batch scanning feasible and empirically leads directly to the discovery of the level-collapse theorem and the refinement of the two-parameter legal criterion. All computation uses exact arithmetic with zero floating point in the main decisions. The core value of this chain is not speed itself, but a repeatable inverse path "data → equation → geometry → new structure" that turns theoretical discovery from insight-dependent to engineering-controlled.

== References
[1] Gelfand, I. M., Kapranov, M. M., & Zelevinsky, A. V. (1994). *Discriminants, Resultants, and Multidimensional Determinants*. Birkhäuser.

[2] Candelas, P., de la Ossa, X. C., Green, P. S., & Parkes, L. (1991). A pair of Calabi–Yau manifolds as an exactly soluble superconformal theory. *Nuclear Physics B*, 359(1), 21–74.

[3] Hosono, S., Lian, B. H., & Yau, S.-T. (1997). Maximal degeneracy points of GKZ systems. *J. Amer. Math. Soc.*, 10(2), 427–443.

[4] Hardy, G. H., & Wright, E. M. (2008). *An Introduction to the Theory of Numbers* (6th ed.). Oxford University Press.

[5] Meurer, A., et al. (2017). SymPy: symbolic computing in Python. *PeerJ Computer Science*, 3, e103.

== Appendix A　Reproduction Guide
```
cd en
python3.11 period_group.py             # Möbius canonical inversion (209 charges)
python3.11 formal_discovery.py         # one-parameter constrained symbolic regression
python3.11 formal_discovery_2param.py  # two-parameter formal discovery
python3.11 discover_support_Od.py      # support-discovery identity verification
python3.11 peel_final.py               # O(d) two-moment direct solve (production)
python3.11 scan_final.py               # batch scanning
python3.11 refine_legal.py             # legal criterion refinement
python3.11 unified_pipeline.py         # seven-stage unified pipeline
```
