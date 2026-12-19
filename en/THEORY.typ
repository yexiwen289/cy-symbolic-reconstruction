#set page(width: 210mm, height: 297mm, margin: (x: 22mm, y: 20mm))
#set text(font: "Noto Serif CJK SC", size: 10.5pt, lang: "zh")
#set par(justify: true, leading: 1.6em, first-line-indent: 2em)
#show heading.where(level: 1): set text(size: 18pt, weight: "bold")
#show heading.where(level: 2): set text(size: 13.5pt, weight: "bold")
#show heading.where(level: 3): set text(size: 11.5pt, weight: "bold")
#show heading: set block(above: 1.1em, below: 0.5em)
#set math.equation(numbering: none)
= The Charge Algebra and Power-Moment Spectrum: A Unified Structural Theory of Calabi–Yau Principal Periods
== Abstract
Calabi–Yau principal period coefficients have traditionally been used as the numerical output of the GKZ hypergeometric system. This paper formulates and argues a unified structural theory: the *canonical charge* $e$ on which these coefficients depend forms a convolution algebra with a power-moment spectrum, and all structural theorems—the period group, Möbius inversion, MZV weight grading of the Frobenius logarithm solution, level collapse and its complete characterization—are consequences of this algebra, coupled at a single core invariant $p_(k)$. The theory unfolds around one core object (the canonical charge lattice $ E$) and one core invariant (the power moment $p_(k)=Σ_(v) e_(v) v^(k)$): $ E$ is isomorphic under Dirichlet convolution to the polynomial ring $ℤ[y_(2),y_(3),…]$; the family ${p_(k)}$ is the homomorphism spectrum of this algebra, $p_(k)(e\*f)=p_(k)(e)p_(k)(f)$; the period group $Π=ker p_(1)$ is a convolution ideal and a commutative ring; the top coefficient of $ζ(k)$ is $(-1)^(k)(k-1)!p_(k)$; the level filtration $F_(m)=⋂_(k<m)ker p_(k)$ admits the exact characterization $(x-1)^(n)∣(E_(e)(x)-E_(e)(1))$ with an explicit $ℤ$-basis; and the complete power-moment spectrum of the binomial charge is $(-1)^(n) n! S(k,n)$ (Stirling numbers). We give the commutative diagram in which the four elements (additive isomorphism, convolution homomorphism, ζ coefficient, level grading) couple at $p_(k)$, and argue that this structure is independent of the concrete CY model, constituting a structural unification of GKZ period theory, number-theoretic inversion, and MZV grading. All results are implemented and verified in exact arithmetic.

*Keywords*: canonical charge; power-moment homomorphism; convolution algebra; period ring; MZV weight grading; level filtration; Stirling spectrum

== 1 Introduction
In mirror symmetry, the principal period coefficients of a Calabi–Yau (CY) model are given by the Frobenius method of the GKZ system [1,3]. For a one-parameter model, given a charge vector $l$ satisfying the CY condition $Σ_(i) l_(i)=0$, the principal period coefficients are

$ c_(n)(l)=(Π_(l_(i)>0)(l_(i) n)!)/(Π_(l_(i)<0)(-l_(i) n)!). $

Previous work treated $c_(n)$ as values to be used. A shift in this series of works is to treat the *canonical charge* $e$ underlying the coefficients as an object to be studied, and to discover that it carries rich algebraic structure. The goal of this paper is not to add new period formulas, but to organize all obtained structural results into a unified theory and to explain their coupling.

The central claim can be stated in one sentence: **the canonical charge lattice $ E$ is a convolution algebra with a power-moment spectrum, and all structural theorems are consequences of this algebra and its homomorphism spectrum.** The paper unfolds around two pivots:

- one core object: the canonical charge $e ∈ E$;
- one core invariant: the power moment $p_(k)(e)=Σ_(v) e_(v) v^(k)$.
$p_(k)$ simultaneously plays five roles—the CY constraint ($p_(1)$), convolution homomorphism, ζ coefficient, filtration definition, and level—and it is precisely this "one quantity pervading all structure" that allows the scattered theorems to be unified (Section 6).

The paper is organized as follows. Section 2 defines the core object and invariant. Sections 3–5 give the algebraic, analytic, and graded layers. Section 6 is the pivot: the coupling diagram and four coupling chains. Section 7 gives the axiomatic statement of the unified theory. Section 8 discusses inverse problems and criteria. Section 9 gives verification and boundaries, Section 10 concludes.

== 2 Core Object and Core Invariant
=== 2.1 Canonical charge and period group
*Definition 1 (canonical charge)* For a charge $l$, define $e_(v)=\#{i:l_(i)=+v}-\#{i:l_(i)=-v} (v ≥ 1)$, and write $N(l)=(e_(v))_(v ≥ 1)$. A charge $l$ satisfies the CY condition iff $Σ_(v) v e_(v)=0$. A trivial pair $(a,-a)$ contributes zero to every $e_(v)$.

*Lemma 1* For any one-parameter charge $l$, $c_(n)(l)=Π_(v ≥ 1)((v n)!)^(e_(v))$.

*Proof.* Group terms by $|l_(i)|=v$; positive and negative components each contribute/cancel one $(v n)!$ factor, with net exponent $e_(v)$. $□$

Hence the period sequence depends only on $N(l)$. Let $ E={e ∈ ⨁_(v ≥ 1)ℤ:Σ_(v) v e_(v)=0}$ and $Π={c(l):l l e g a l}$. Under pointwise multiplication:

*Theorem 1 (identifiability)* $c(l)=c(l')⟺ N(l)=N(l')$.

*Theorem 2 (period group)* $Π$ is a free abelian group, $N:Π→ E$ is a group isomorphism, and $N(c · c')=N(c)+N(c')$.

*Theorem 3 (explicit basis)* For $v ≥ 2$, $b_(v)$ has $(b_(v))_(v)=1,(b_(v))_(1)=-v$, with period basis element $g_(v)=c(v,-1^( × v))=(v n)!/(n!)^(v)$. Then ${b_(v)}_(v ≥ 2)$ is a basis of $ E$, $Π ≅ ⨁_(v ≥ 2)ℤ$, and every period has a unique factorization $c=Π_(v ≥ 2)g_(v)^(e_(v))$.

Theorem 3 is a period-version fundamental theorem of arithmetic: the atomic periods $g_(v)$ play the role of primes.

=== 2.2 Core invariant: power moments
*Definition 2 (power moment)* For $e ∈ E$, define $p_(k)(e)=Σ_(v ≥ 1)e_(v) v^(k) (k ≥ 1)$. The CY condition is $p_(1)(e)=0$.

This quantity is the pivot of the paper. It first measures the CY constraint, then becomes a homomorphism in the algebraic layer (Section 3), a ζ coefficient in the analytic layer (Section 4), and a filtration/level in the graded layer (Section 5).

== 3 Algebraic Layer: Convolution Algebra, Homomorphism Spectrum, Period Ring
This section lifts $ E$ from an additive group to an algebra.

=== 3.1 The convolution algebra
For finite-support charges define the Dirichlet convolution

$ (e\*f)_(u)=Σ_(v w=u)e_(v) f_(w). $

*Theorem A (convolution algebra)* $( E,\*)$ is a commutative associative algebra with unit $δ_(1)$; by the free commutativity of the multiplicative monoid of integers, $( E,\*) ≅ ℤ[y_(2),y_(3),…]$ (the polynomial ring in primes).

*Proof sketch.* The map $δ_(v)↦Π_(p^(a)∥ v)y_(p)^( a)$ turns convolution into polynomial multiplication and is an isomorphism by unique factorization. $□$

=== 3.2 Power moments as homomorphisms
This is the core discovery of the algebraic layer.

*Theorem B (power-moment homomorphism)* Every power moment $p_(k)$ is an algebra homomorphism:

$ p_(k)(e\*f)=p_(k)(e) p_(k)(f). $

More generally, any completely multiplicative function $φ$ ($φ(a b)=φ(a)φ(b)$) gives a character $χ_(φ)(e)=Σ_(v) e_(v)φ(v)$ with $χ_(φ)(e\*f)=χ_(φ)(e)χ_(φ)(f)$. Four families are verified: $v^(k)$, the all-ones function, the Liouville function, and the quadratic character mod 4.

*Proof sketch.* $p_(k)(e\*f)=Σ_(u)(Σ_(v w=u)e_(v)f_(w))u^(k)=Σ_(v,w)e_(v)f_(w)(v w)^(k)=(Σ_(v) e_(v)v^(k))(Σ_(w) f_(w)w^(k))$. $□$

=== 3.3 The period ring and filtration
*Theorem C (period ring)* $Π=ker p_(1)$ is a convolution ideal, generated as an ideal by the prime atoms $b_(p)=δ_(p)-p δ_(1)$; hence $(Π,+,\*)$ is a commutative ring (generally without unit, since $δ_(1) ∉ Π$), and the full algebra splits as

$  E=ℤ δ_(1)⊕Π. $

This lifts the "period group" to a "period ring": periods can now be multiplied, and the product is convolution on the charge side.

*Theorem D (filtration ideal chain)* $F_(m)=⋂_(k<m)ker p_(k)$ is a descending chain of ideals, and $F_(m)\*F_(n) ⊆ F_(max(m,n))$ (convolution level takes $max$, not sum).

The "$max$" in Theorem D is the corrected conclusion after falsifying the initial "sum" guess: since $p_(k)$ is a homomorphism, $p_(k)(e\*f)$ is pointwise multiplication, so the first nonzero order takes $max$.

== 4 Analytic Layer: ζ Coefficients and MZV Grading
=== 4.1 The ζ(k) coefficient formula
Extend the principal period by the $Γ$ function and define the Frobenius logarithm solution

$ L(ρ)=log c_(n+ρ)=Σ_(v ≥ 1)e_(v)l o g Γ(v(n+ρ)+1). $

*Lemma 2 (polygamma identity)* $ψ^((k-1))(m+1)=(-1)^(k)(k-1)![ζ(k)-H_(m)^((k))]$.

*Theorem 6 (ζ(k) coefficient)* For $k ≥ 2$, the coefficient of $ζ(k)$ in the expansion of $L^((k))(0)$ is

$ (-1)^(k)(k-1)! p_(k)(e), $

independent of the expansion point $n$.

*Proof sketch.* Differentiate termwise and substitute Lemma 2; the $ζ(k)$ term is $(-1)^(k)(k-1)!p_(k)(e)ζ(k)$, the rest lies in $ℚ(n)$ and contains no ζ value. $□$

=== 4.2 MZV weight grading
Since $c_(n+ρ)=exp L(ρ)$, the $ρ^(k)$ coefficient is given by the complete Bell polynomial. Assigning $ζ(s)$ weight $s$ and $H_(v n)^((s))$ weight $0$, every term has total weight $ ≤ k$, giving the grading

$  P=⨁_(k ≥ 0) P_(k). $

The top $ζ(k)$ coefficient of the $k$-th layer is given by Theorem 6. This matches MZV weights with power-moment orders.

== 5 Graded Layer: Level Collapse and Complete Characterization
=== 5.1 The level-collapse theorem
*Theorem 7 (level collapse)* Let $e_(v)^((n))=(-1)^(v)C(n,v) (v=1,…,n)$. Then $p_(k)(e^((n)))=0$ for $1 ≤ k ≤ n-1$ and $p_(n)(e^((n)))=(-1)^(n) n!$; hence the coefficient of $ζ(k)$ in $L^((k))(0)$ vanishes for $k=2,…,n-1$, and the first nonzero top ζ term occurs at weight $n$ with coefficient $(-1)^(n)(n-1)! · (-1)^(n) n!=(n-1)! n!$.

*Proof sketch.* The finite-difference operator $Δ^(n)$ annihilates polynomials of degree $<n$: $Σ_(v=0)^(n)(-1)^(v)C(n,v) v^(k)=0 (k<n)$; for $k=n$ it is $(-1)^(n) n!$. $□$

=== 5.2 The complete Stirling spectrum
The convolution structure gives a stronger complete spectrum:

$ p_(k)(e^((n)))=(-1)^(n) n! S(k,n), $

where $S(k,n)$ is the Stirling number of the second kind. Theorem 7 is its $k=n$ case ($S(n,n)=1$). Correspondingly the ζ coefficient closed form is

$ c_(k)(e^((n)))=(-1)^(k+n)(k-1)! n! S(k,n). $

=== 5.3 Complete characterization and explicit basis
*Theorem 8 (complete characterization of level collapse)* Let the generating function be $E_(e)(x)=Σ_(v) e_(v) x^(v)$ and the falling-factorial moment $D_(k)(e)=Σ_(v) e_(v) (v)_(k)$. For $n ≥ 1$ the following are equivalent:

+ $e ∈ F_(n)$, i.e. $p_(1)(e)=⋯=p_(n-1)(e)=0$;
+ $(x-1)^(n)∣(E_(e)(x)-E_(e)(1))$;
+ $D_(1)(e)=⋯=D_(n-1)(e)=0$.
Moreover $l e v e l(e)=n$ iff the divisibility is exactly $n$ ($D_(n) ≠ 0$).

*Proof sketch.* $D_(k)=Σ_(i=1)^(k) s(k,i)p_(i)$ ($s$ is the signed Stirling number of the first kind, $s(k,k)=1$), a lower-triangular transform with unit diagonal, so ${p_(i)}_(i<k)$ and ${D_(i)}_(i<k)$ vanish together; and $E_(e)^((k))(1)=D_(k)$. $□$

**Corollary (explicit $ℤ$-basis of $F_(n)$)** $F_(n)=s p a n_(ℤ){e^((n,j)):j ≥ 0}$, where $e^((n,j))$ is the coefficient vector of $(x-1)^(n) x^(j)$ with the constant term removed; the binomial charge is $e^((n,0))$.

This characterization upgrades Theorem 7 from "constructing one collapse" to "classifying all collapses": the original theorem asserts existence, while this characterization gives the exact classification and generators of all collapsing charges.

== 6 Unification: The Coupling Diagram and Four Coupling Chains
This section is the pivot of the paper, showing that the above theorems are not juxtaposed but coupled into one whole at $p_(k)$.

=== 6.1 The coupling commutative diagram
The following square commutes for all $e,f ∈ E$, $k ≥ 2$:

```
              N (canonical charge map)            p_k (power moment)
   {periods} ────────────────► 𝓔 ──────────────────► ℤ
     │pointwise ·               │convolution *           │ordinary ×
     ▼                          ▼                        ▼
   {periods} ────────────────► 𝓔 ──────────────────► ℤ
              N                       p_k
       Thm2: N(c·c')=N(c)+N(c')   ThmB: p_k(e*f)=p_k(e)p_k(f)
```

The analytic version (Theorem 6) replaces the lower-right $ℤ$ by the ζ coefficient:

$ (c_(k)(e\*f))/((-1)^(k)(k-1)!)=(c_(k)(e))/((-1)^(k)(k-1)!) · (c_(k)(f))/((-1)^(k)(k-1)!), $

i.e. the normalized ζ top coefficients are also convolution-multiplicative—the algebraic structure (left) and analytic structure (right) couple strictly through $p_(k)$.

=== 6.2 Four coupling chains
*Chain 1: internal algebra (group → ring → homomorphism spectrum).* Theorems 2,3 give the additive group and basis; Theorem A adds multiplication making $( E,\*) ≅ ℤ[y_(2),y_(3),…]$; Theorem C gives $Π=ker p_(1)$ as an ideal and the period ring. Coupling point: the additive basis $g_(v)$ and multiplicative generators $b_(p)$ are linked by the same CY constraint $p_(1)=0$—group and ring are two sides of one object.

*Chain 2: algebra → analysis (moment → ζ coefficient → weight grading).* The multiplicativity of Theorem B is translated by Theorem 6 into ζ-coefficient multiplicativity. Coupling point: turning "algebraic operation" into "controllability of analytic weights".

*Chain 3: analysis → construction/classification (collapse → complete spectrum → Z-basis).* The "construct one collapse" of Theorem 7 is upgraded by the Stirling spectrum (5.2) and characterization (Theorem 8) into "classify all collapses". Coupling point: the Stirling spectrum and generating-function divisibility are two languages of one fact (falling-factorial and power moments are interchanged by the first-kind Stirling triangular matrix).

*Chain 4: inversion → identifiability → criteria (engineering loop).* Möbius inversion (Section 8) recovers $e$ from periods; identifiability gives the uniqueness boundary; inversion and the convolution algebra share the Möbius/prime-decomposition kernel; fast algorithms make batch scanning feasible, which scans out level collapse (Theorem 7) and feeds back legal criteria. Coupling point: inversion and algebra share the number-theoretic kernel, and the speed engineering advances the theory from "verifying one model" to "scanning new theorems".

=== 6.3 The five roles of the pivot $p_(k)$
#table(columns: (1fr, 1fr, 1fr),
  inset: 4pt, stroke: 0.5pt,
  [*Role*],
  [*Expression*],
  [*Layer*],
  [CY constraint],
  [$p_(1)(e)=0$],
  [object],
  [Convolution homomorphism],
  [$p_(k)(e\*f)=p_(k)(e)p_(k)(f)$],
  [algebra],
  [ζ top coefficient],
  [$(-1)^(k)(k-1)!p_(k)$],
  [analysis],
  [Filtration definition],
  [$F_(m)=⋂_(k<m)ker p_(k)$],
  [grading],
  [Level],
  [$l e v e l(e)=min{k:p_(k) ≠ 0}$],
  [classification],
)

One quantity pervades all structure; this is the basis on which the theory is unified.

== 7 Axiomatic Statement of the Unified Theory
Gathering the above, we give the following concise statement.

#quote[*Definition (charge algebra)* $ E$ is the free abelian group of canonical charges, which under Dirichlet convolution $\*$ becomes a commutative associative algebra $ ≅ ℤ[y_(2),y_(3),…]$; its subset $Π=ker p_(1)$ is an ideal forming a commutative ring; the family ${p_(k)}_(k ≥ 1)$ is the homomorphism spectrum of this algebra.]
#quote[]
#quote[*Main theorem (dual coupling)* The period-group isomorphism $N$ (additive), the convolution homomorphism $p_(k)(e\*f)=p_(k)(e)p_(k)(f)$ (multiplicative), the ζ coefficient formula $c_(k)=(-1)^(k)(k-1)!p_(k)$ (analytic), and the level filtration $F_(m)=⋂_(k<m)ker p_(k)$ (graded) couple at $p_(k)$ into the commutative diagram of Section 6.1; all top MZV weights of the Frobenius solution are given by the $p_(k)$ spectrum.]
#quote[]
#quote[*Classification corollary* Level-collapse charges are exactly the elements of $F_(n)\ F_(n+1)$, generated by the coefficients $e^((n,j))$ of $(x-1)^(n) x^(j)$; the binomial charge $e^((n))=e^((n,0))$ is the "pure" representative, and the complete spectrum is given by Stirling numbers: $p_(k)(e^((n)))=(-1)^(n) n!S(k,n)$.]
This structure is independent of the concrete CY model (bicubic, X12, X18 are only verification samples), and thus constitutes a *theory* rather than isolated computations. It can be viewed as a structural unification and extension of GKZ period theory + number-theoretic inversion + MZV grading.

== 8 Inverse Problems and Criteria
=== 8.1 Möbius canonical inversion
The multiplicity of the period ratio $R(n)=c_(n+1)/c_(n)$ at a reduced root $-a/b$ is $M(b)=Σ_(k ≥ 1)e_(k b)$, independent of the numerator $a$; Möbius inversion gives

$ e_(v)=Σ_(k ≥ 1)μ(k) M(k v), $

recovering the charge exactly from the zero/pole multiplicities of the period ratio, without enumerating the charge space and immune to collinear reduction. The multi-parameter case holds on the vector lattice.

=== 8.2 Identifiability boundary
By trivial pairs $(a,-a)$, periods cannot distinguish $l$ from $l ∪ (a,-a)$; Theorem 1 shows this is the only source of non-identifiability—the "best possible" result for the inverse problem.

=== 8.3 Well-formed discriminant criterion for two-parameter K3-fibration
With the second row fixed at $l_(2)=(3,-1,-1,-1)$, the first charge row $(d;-w_(1),…,w_(k))$, besides the four criteria $Σ l=0$, exactly one positive component, $Δ_(1)$ integral, and $gcd=1$, must satisfy that the negative-weight partition is exactly one of the three Kodaira elliptic-fiber weights

$ (w_(1),w_(2),w_(3)) ∈ {(1,1,1),(1,1,2),(1,2,3)}⟺Δ_(1) ∈ {27,64,432}. $

This criterion agrees exactly with instanton-number integrality on all 41 candidate rows with $d ≤ 12$ (zero false positives, zero false negatives), exemplifying the feedback of engineering scanning into theory (Chain 4).

== 9 Verification and Boundaries
All results are implemented in exact arithmetic (Fraction / integer), with zero floating point entering the main decisions. Verification summary:

#table(columns: (1fr, 1fr, 1fr),
  inset: 4pt, stroke: 0.5pt,
  [*Result*],
  [*Content*],
  [*Status*],
  [Period-group three theorems],
  [209 legal charges, identifiability 0 contradictions, basis 209/209],
  [PASS],
  [Möbius inversion],
  [5 detailed examples + 209 full-scan hits],
  [PASS],
  [Convolution structure],
  [14 checks (homomorphism/ideal/ring/module splitting/Stirling spectrum)],
  [14/14 ALL PASS],
  [ζ coefficient formula],
  [polygamma independent check, $k=2..6$],
  [PASS],
  [Level characterization],
  [82/82 canonical charges, sympy divisibility 82/82],
  [PASS],
  [Criterion refinement],
  [$d ≤ 12$ full sample 41 rows consistency],
  [0 false pos/neg],
)

*Boundary statement*: finite scans are limited to $d ≤ 6$ and $d ≤ 12$, $k ≤ 12$; Theorems 1–8 and the convolution theorems have proofs, and the coupling diagram holds piecewise; the "unified theory" is a reorganization and naming of existing structure and changes no original conclusion. The convolution algebra $ ≅ $ polynomial ring is a standard algebraic fact; what is *new* is identifying it on the period object, power moments/ζ coefficients as homomorphisms, the period-ring structure, and upgrading level collapse to a complete spectrum and explicit basis. Physical interpretation (which CY geometry these structures correspond to, the physical meaning of MZV weights) is outside this paper's scope.

== 10 Conclusion
This paper unifies all structural theorems about Calabi–Yau principal periods into one theory: the canonical charge lattice $ E$ is a convolution algebra with a power-moment spectrum, the period group is a convolution ideal and commutative ring, the power moment $p_(k)$ is the homomorphism spectrum, and ζ coefficients, MZV grading, level filtration and the complete characterization are all consequences of this algebra. The four elements couple at $p_(k)$ into a commutative diagram, with one quantity pervading the five layers of object, algebra, analysis, grading, and classification. This structure is model-independent and constitutes a structural unification and extension of GKZ period theory, number-theoretic inversion, and MZV grading; it further provides a rigorous characterization of well-posedness, the identifiability boundary, and legal criteria for the inverse problem of period coefficients.

== References
[1] Gelfand, I. M., Kapranov, M. M., & Zelevinsky, A. V. (1994). *Discriminants, Resultants, and Multidimensional Determinants*. Birkhäuser.

[2] Candelas, P., de la Ossa, X. C., Green, P. S., & Parkes, L. (1991). A pair of Calabi–Yau manifolds as an exactly soluble superconformal theory. *Nuclear Physics B*, 359(1), 21–74.

[3] Hosono, S., Lian, B. H., & Yau, S.-T. (1997). Maximal degeneracy points of GKZ systems. *J. Amer. Math. Soc.*, 10(2), 427–443.

[4] Hardy, G. H., & Wright, E. M. (2008). *An Introduction to the Theory of Numbers* (6th ed.). Oxford University Press.

[5] Meurer, A., et al. (2017). SymPy: symbolic computing in Python. *PeerJ Computer Science*, 3, e103.

[6] Abramowitz, M., & Stegun, I. A. (1964). *Handbook of Mathematical Functions*. Dover Publications.

== Appendix A　Reproduction Guide
```
cd en
python3.11 explore_convolution.py     # 14 convolution-algebra evidence items
python3.11 collapse_structure.py      # complete level characterization
python3.11 mzv_grade.py               # ζ coefficients and level collapse
python3.11 refine_legal.py            # legal criterion refinement
python3.11 unified_pipeline.py        # seven-stage unified pipeline
```
