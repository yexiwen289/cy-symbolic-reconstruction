# The Period Group: Algebraic Structure and Möbius Canonical Inversion of Calabi–Yau Principal Periods

## Abstract

The principal-period coefficients of Calabi–Yau models are given by the Frobenius method for GKZ hypergeometric systems. This paper introduces no new period formula; instead it studies the algebraic structure satisfied by these coefficients as a whole, extending the result from one to arbitrarily many parameters. We organize all $m$-parameter period sequences under pointwise multiplication into an object, called the **period group** $\Pi_m$, and prove the following results. (1) Period sequences are in one-to-one correspondence with **canonical charges**. (2) $\Pi_m$ is a free abelian group, with the canonical charge providing integral coordinates. (3) $\Pi_m$ has an explicit basis $g_w$, hence $\Pi_m\cong\bigoplus_w\mathbb{Z}$. (4) From the zero/pole multiplicities of the period ratio, the canonical charge is recovered analytically by Möbius inversion, without enumerating the charge space and immune to collinear cancellation. (5) Period data cannot distinguish a trivial pair $(w,-w)$; this characterizes the identifiability boundary of the inverse problem. The one-parameter case reduces to $\Pi\cong\bigoplus_{v\ge 2}\mathbb{Z}$ with basis $g_v=c(v,-1^{\times v})$, verified over $209$ valid charges; the multi-parameter extension is verified on the bicubic, X12, X18 models and large random samples. All constructions use exact rational arithmetic with zero floating point.

**Keywords**: mirror symmetry; GKZ systems; period group; canonical charge; Möbius inversion; free abelian group

## 1 Introduction

In mirror symmetry, the principal periods of a Calabi–Yau model are typically given by Frobenius solutions of a GKZ hypergeometric system [1,3]. For one-parameter models the period coefficients have the explicit factorial-ratio form [2]: given a charge vector $l=(l_1,\dots,l_k)\in\mathbb{Z}^k$ satisfying the Calabi–Yau condition $\sum_i l_i=0$, the principal-period coefficients are

$$
c_n(l)=\frac{\prod_{l_i>0}(l_i n)!}{\prod_{l_i<0}(-l_i n)!},\qquad n\ge 0.
$$

In studying the inversion of period coefficients we observed a phenomenon: several mutually distinct charge vectors yield exactly the same period sequence. For instance $l=(5,-1,-1,-1,-1,-1)$ and $l'=(5,-1,-1,-1,-1,-1,2,-2)$ have period sequences that agree term by term. From the inverse-problem viewpoint this is usually described as "information loss" or as "determination only up to an equivalence class".

This paper turns the phenomenon into a question about algebraic structure: is the collection of all period sequences closed under pointwise multiplication, what group laws does it satisfy, and does it possess coordinates and a basis? The answer is affirmative, and the structure is quite rigid. The main contributions are as follows.

- Define the **canonical charge** $N(l)=(e_v)_{v\ge 1}$ and prove that a period sequence depends only on $N(l)$ and is uniquely determined by it (Section 3.2).
- Prove that all period sequences form a free abelian group $\Pi$, with the canonical charge giving a group isomorphism (Section 3.3).
- Give the explicit basis $g_v=c(v,-1^{\times v})\ (v\ge 2)$, yielding $\Pi\cong\bigoplus_{v\ge 2}\mathbb{Z}$ and the unique factorization $c=\prod_{v\ge 2}g_v^{e_v}$ (Section 3.4).
- Establish an analytic inversion tool: read the canonical charge directly from the zero/pole multiplicities of the period ratio $R(n)=c_{n+1}/c_n$ via Möbius inversion (Section 4).
- Characterize the identifiability boundary: periods cannot distinguish a trivial pair $(a,-a)$, and this is a necessary consequence of the group structure (Section 5).
- **Extend the whole structure to arbitrarily many parameters**: the canonical charge is indexed by linear-form vectors, $\Pi_m$ is isomorphic to the kernel of a lattice homomorphism with an explicit basis, and Möbius inversion holds on the vector lattice and is immune to collinear cancellation (Section 9).

We emphasize that the contribution is **structural**: the period coefficients themselves are still taken from the existing GKZ formula; what we study is the algebraic object formed by these coefficients and its inversion theory. All theorems are implemented in exact rational arithmetic and accompanied by executable verification.

## 2 Preliminaries

### 2.1 Charges and principal periods

Call $l=(l_1,\dots,l_k)\in\mathbb{Z}^k$ a **one-parameter charge** if $\sum_{i=1}^k l_i=0$. The integer $d=\sum_{l_i>0}l_i=\sum_{l_i<0}(-l_i)$ is the **degree** of the charge. The principal-period coefficients are given by the displayed formula above; we write the period sequence as $c(l)=(c_0(l),c_1(l),c_2(l),\dots)$.

**Definition 1 (canonical charge)** For a charge $l$, define

$$
e_v=\#\{i:l_i=+v\}-\#\{i:l_i=-v\},\qquad v\ge 1,
$$

and write $N(l)=(e_v)_{v\ge 1}$. A charge $l$ satisfies the Calabi–Yau condition if and only if $\sum_v v\,e_v=\sum_i l_i=0$. A pair $(a,-a)\ (a\ge 1)$ is called **trivial**; it contributes zero net amount to every $e_v$.

### 2.2 A key identity

The following identity underlies the whole paper: it links periods directly to canonical charges.

**Lemma 1** For any one-parameter charge $l$,

$$
c_n(l)=\prod_{v\ge 1}\bigl((v n)!\bigr)^{e_v}.
$$

*Proof.* By definition $c_n=\prod_{l_i>0}(l_i n)!\,/\,\prod_{l_i<0}(-l_i n)!$. Group all components with $|l_i|=v$: a positive component $l_i=+v$ contributes a factor $(vn)!$ once, a negative component $l_i=-v$ contributes a factor $(vn)!$ once in the denominator, so the net exponent is $\#\{l_i=+v\}-\#\{l_i=-v\}=e_v$. Multiplying over $v\ge 1$ gives the claim. $\square$

Lemma 1 shows that the period sequence $c(l)$ depends only on the canonical charge $N(l)$, and not on the ordering of the charge components or on trivial pairs.

## 3 The Period Group: Object and Structure

### 3.1 Definition of the object

Let $\mathcal{E}=\{e=(e_v)_{v\ge 1}\in\bigoplus_{v\ge 1}\mathbb{Z}\;:\;\sum_{v\ge 1}v\,e_v=0\}$, the set of finite-support integral vectors satisfying the Calabi–Yau condition. By Lemma 1 and Definition 1, every valid charge gives an $e\in\mathcal{E}$; conversely any $e\in\mathcal{E}$ is realized by the charge that, for each $v$, contains $e_v$ copies of $+v$ if $e_v>0$ and $|e_v|$ copies of $-v$ if $e_v<0$, so that $\sum_i l_i=\sum_v v e_v=0$. Hence the canonical charges of charges are exactly $\mathcal{E}$.

**Definition 2 (period group)** Let

$$
\Pi=\{c(l): l\ \text{is a valid one-parameter charge}\},
$$

with pointwise multiplication $(c\cdot c')_n=c_n\,c'_n$.

### 3.2 Identifiability

**Theorem 1 (identifiability)** Let $l,l'$ be valid one-parameter charges. Then

$$
c(l)=c(l')\quad\Longleftrightarrow\quad N(l)=N(l').
$$

*Proof.* Write $e=N(l)$, $e'=N(l')$. If $e=e'$, Lemma 1 gives $c_n(l)=c_n(l')$ term by term, proving the reverse implication. Conversely suppose $c(l)=c(l')$. Then the period ratios $R(n)=c_{n+1}(l)/c_n(l)$ and $R'(n)=c_{n+1}(l')/c_n(l')$ agree at infinitely many integers $n=0,1,2,\dots$, hence are equal as rational functions. By the factorization of Section 4.1, the multiplicity of $R$ at a reduced root $-a/b$ is $M(b)=\sum_{k\ge 1}e_{kb}$; by Theorem 4, Möbius inversion $e_v=\sum_{k\ge 1}\mu(k)M(kv)$ determines $e$ uniquely. Hence $e=e'$. $\square$

Theorem 1 says that "equal periods" and "equal canonical charges" are the same statement; the inverse problem can recover only the canonical charge from periods, which is the best possible outcome.

### 3.3 Group structure

**Theorem 2 (group structure)** $\Pi$ is a free abelian group under pointwise multiplication, and the canonical-charge map $N:\Pi\to\mathcal{E}$ is a group isomorphism. Its identity element is the constant sequence $1$, the inverse of $c$ is given by $e\mapsto -e$, and

$$
N(c\cdot c')=N(c)+N(c').
$$

*Proof.* Pointwise multiplication inherits commutativity and associativity from multiplication in $\mathbb{Q}$. By Lemma 1, $c(l)\cdot c(l')$ has exponent vector $e+e'$, so $N$ is a homomorphism. The identity corresponds to $e=0$, realized by any trivial pair $(a,-a)$, hence lies in $\Pi$. If $e\in\mathcal{E}$ then $-e$ satisfies $\sum_v v(-e_v)=0$, so $-e\in\mathcal{E}$ and is realized by some valid charge, hence the inverse lies in $\Pi$. By Theorem 1, $N$ is a bijection, so $\Pi\cong\mathcal{E}$. Moreover $\mathcal{E}$ is a subgroup of the free abelian group $\bigoplus_{v\ge 1}\mathbb{Z}$; since $\mathbb{Z}$ is a principal ideal domain, a submodule of a free module is free, so $\mathcal{E}$ is free and $\Pi$ is a free abelian group. $\square$

### 3.4 Explicit basis

**Theorem 3 (explicit basis)** For $v\ge 2$, let $b_v\in\mathcal{E}$ have components $(b_v)_v=1$, $(b_v)_1=-v$, and zero otherwise; the corresponding period basis element is

$$
g_v=c(v,\underbrace{-1,\dots,-1}_{v\ \text{copies}}),\qquad (g_v)_n=\frac{(vn)!}{(n!)^v}.
$$

Then $\{b_v\}_{v\ge 2}$ is a basis of $\mathcal{E}$, hence $\Pi\cong\bigoplus_{v\ge 2}\mathbb{Z}$, and every period has a unique factorization

$$
c=\prod_{v\ge 2} g_v^{e_v}.
$$

*Proof.* For any $e\in\mathcal{E}$ the constraint $\sum_v v e_v=0$ gives $e_1=-\sum_{v\ge 2}v e_v$, so $e$ is uniquely determined by the family $(e_v)_{v\ge 2}$; the map $(e_v)_{v\ge 2}\mapsto e$ is an isomorphism $\bigoplus_{v\ge 2}\mathbb{Z}\to\mathcal{E}$ sending the standard basis to $\{b_v\}$, hence $\{b_v\}$ is a basis. The basis element $b_v$ corresponds to the charge $(v,-1^{\times v})$, which satisfies the Calabi–Yau condition and whose period is, by Lemma 1, $(g_v)_n=(vn)!/(n!)^v$. Through the isomorphism $N$, any period $c$ corresponds to $e=\sum_{v\ge 2}e_v b_v$, i.e. $c=\prod_{v\ge 2}g_v^{e_v}$; uniqueness follows from uniqueness of basis representation. $\square$

Theorem 3 may be regarded as a period analogue of the fundamental theorem of arithmetic: the atomic periods $g_v$ play the role of primes, and every period is written uniquely as an integer power product of these atoms. In particular $v=1$ yields no new basis element — $g_1=c(1,-1)$ has period identically $1$, the identity of the group.

## 4 Möbius Canonical Inversion

### 4.1 Rational-function factorization of the period ratio

**Lemma 2 (period-ratio factorization)** For any one-parameter charge $l$, the period ratio $R(n)=c_{n+1}(l)/c_n(l)$ satisfies

$$
R(n)=\prod_{v\ge 1}\prod_{s=1}^{v}(v n+s)^{e_v}.
$$

*Proof.* By Lemma 1, $c_{n+1}=\prod_v((v(n+1))!)^{e_v}=\prod_v\bigl[(vn)!\cdot\prod_{s=1}^{v}(vn+s)\bigr]^{e_v}=c_n\cdot\prod_v\prod_{s=1}^{v}(vn+s)^{e_v}$. Dividing both sides by $c_n$ gives the claim. $\square$

### 4.2 The inversion theorem

**Theorem 4 (Möbius canonical inversion)** Suppose a zero or pole of $R$ lies at $n=-a/b$, where $a/b\in(0,1]$ is a reduced fraction ($\gcd(a,b)=1$). Let $m_{a/b}$ be the multiplicity of $R$ at that point (positive for a zero, negative for a pole). Then

$$
m_{a/b}=\sum_{k\ge 1}e_{k b},
$$

in particular independent of the numerator $a$. Setting $M(b):=m_{1/b}$, Möbius inversion gives

$$
e_v=\sum_{k\ge 1}\mu(k)\,M(kv),
$$

where $\mu$ is the Möbius function. The procedure is analytic: it requires neither enumerating the charge space nor presupposing the degree of the charge.

*Proof.* By Lemma 2, a linear factor $(vn+s)$ of $R$ has root $n=-s/v$. Reducing $s/v$ to the lowest form $a/b$, there is $k\ge 1$ with $v=kb$, $s=ka$ (the condition $1\le s\le v$ is equivalent to $a\le b$, always true). This factor can be written $k(bn+a)$ and contributes multiplicity $e_v=e_{kb}$ at $n=-a/b$. Summing over all factors with $s/v=a/b$ gives $m_{a/b}=\sum_{k\ge 1}e_{kb}$, depending only on $b$. Taking $a=1$ defines $M(b)=\sum_{k\ge 1}e_{kb}$. This is the classical summatory-function relation, and Möbius inversion (see [6]) gives $e_v=\sum_{k\ge 1}\mu(k)M(kv)$. $\square$

### 4.3 A technical remark

The roots $-a/b$ corresponding to reduced fractions $a/b$ ($1\le a\le b$, $\gcd(a,b)=1$) are distinct even though their multiplicities are all equal to $M(b)$. These multiplicities must therefore **not** be added by common denominator; when defining $M(b)$ one branch must be fixed, and we take $a=1$. The implementation accordingly includes a "same-denominator consistency" check (verifying that the multiplicity of every reduced root equals $M(b)$) and constructs $M$ only from the $a=1$ branch. Ignoring this distinction makes the inversion deviate from the exact value, and it is a crucial detail in implementing the tool.

Table 1 reports the inversion results for five representative charges, including the quintic, a multi-positive component case, a one-parameterization of X18, a case with a trivial pair, and the sextic.

**Table 1** Representative examples of Möbius canonical inversion

| Model | Charge $l$ | True $N(l)$ | Recovered | $M(b)$ |
|---|---|---|---|---|
| quintic | $(5,-1^{\times 5})$ | $\{(1,-5),(5,1)\}$ | match | $M(1)=-4,\ M(5)=1$ |
| multi-positive | $(3,3,-2,-2,-1,-1)$ | $\{(1,-2),(2,-2),(3,2)\}$ | match | $M(1)=-2,\ M(2)=-2,\ M(3)=2$ |
| X18 (one-parameter) | $(6,-1,-2,-3)$ | $\{(1,-1),(2,-1),(3,-1),(6,1)\}$ | match | $M(1)=-2,\ M(6)=1$ |
| with trivial pair | $(5,-1^{\times 5},2,-2)$ | $\{(1,-5),(5,1)\}$ | match | $M(1)=-4,\ M(5)=1$ |
| sextic | $(6,-1^{\times 6})$ | $\{(1,-6),(6,1)\}$ | match | $M(1)=-5,\ M(2)=M(3)=M(6)=1$ |

## 5 Identifiability Boundary

**Theorem 5 (identifiability boundary)** Let $l$ be a valid charge and $a\ge 1$. Then $l$ and $l\cup(a,-a)$ have the same canonical charge and the same period sequence. Conversely, if two charges have the same period, they differ by finitely many trivial pairs.

*Proof.* The trivial pair $(a,-a)$ contributes $+1-1=0$ to $e_a$ and leaves all other components unchanged, so $N$ is unchanged and, by Theorem 1, so is the period. Conversely, if the periods agree then by Theorem 1 the canonical charges agree; equal canonical charges mean that on every absolute value $v$ the difference between positive and negative counts is the same, so the difference of the two charges decomposes into a union of pairs $(v,-v)$. $\square$

Thus the solutions of the inverse problem "recover the charge from the period" are exactly the equivalence classes modulo trivial pairs. The structure of the period group shows that this non-identifiability is not a data defect but a necessary consequence of using the canonical charge as coordinates — trivial pairs are precisely the way the zero element is realized in the group action.

## 6 Computational Implementation and Verification

All constructions are implemented in Python's exact rational arithmetic (`Fraction`), with factorization and rational-function simplification computed on the fly by SymPy [7]. The key safeguards against error are as follows.

- **Zero floating point**: period coefficients, Möbius inversion and factorization use exact arithmetic throughout, with no numerical approximation.
- **On-the-fly computation**: the multiplicities $M(b)$ in Theorem 4 are obtained by factoring $R$ with SymPy at run time, not from hardcoded labels, avoiding circular reasoning.
- **Full comparison**: Theorem 1 is checked by grouping over $209$ valid charges; Theorem 3 verifies basis generation over all charges; Theorem 4 inverts all $209$ charges one by one.

Table 2 reports the verification over the space of valid charges with $\sum_{l_i>0}l_i\le 6$ ($209$ charges in total).

**Table 2** Theorem verification summary ($209$ valid one-parameter charges)

| Theorem | Check | Result |
|---|---|---|
| Theorem 1 identifiability | $209$ charges $\to 83$ distinct periods $\to 83$ distinct canonical charges | $0$ contradictions, holds |
| Theorem 2 group structure | closure / associativity / identity / inverse; multiplication compatible with addition | four axioms hold, $300/300$ compatible |
| Theorem 3 explicit basis | all charges generated by $\{g_v\}_{v\ge 2}$ | $209/209$, holds |
| Theorem 4 Möbius inversion | $5$ detailed cases + full charge scan | $5/5$ cases, $209/209$ scan hits |
| Theorem 5 identifiability boundary | trivial pairs do not change the period | $5/5$, holds |

The periods are rational sequences; the $209$ charges collapse to $83$ distinct periods, in one-to-one correspondence with the $83$ distinct canonical charges, consistent with Theorem 1. The Chinese and English implementation files are abstract-syntax-tree isomorphic, and the evidence data agree field by field; the unified pipeline organizes the theorems and the accompanying inversion tasks into a five-stage directed acyclic graph of $7$ modules with $0$ orphans, all passing.

## 7 Inverse-Problem Applications

The period group provides the structural foundation for the inverse problem of period coefficients: since periods and canonical charges are in one-to-one correspondence, recovering a charge from period data is in principle well posed, with solutions unique up to trivial pairs. As a complement, we implement four inversion tasks in the unified pipeline, all taking period coefficients as input.

- **One-parameter formal discovery**: invert weights, charges and instanton numbers from the rational coefficients of the period ratio $R(n)$.
- **Two-parameter formal discovery**: global fitting in a bivariate monomial basis, handling the coupled constraints of two-parameter models.
- **Robust inversion from partial observations**: recover the canonical charge when part of the period data is randomly missing, with an underdetermination criterion.
- **Universal inversion engine**: exact matching of periods by bounded integer-partition enumeration, immune to factorial cancellation, returning canonical equivalence classes.

The relation between these tasks and the period group is that between "using a tool" and "building a tool": the well-posedness and equivalence-class structure of the former are guaranteed by the theorems of the latter.

## 8 Scope and Limitations

The scope of this study is explicitly bounded as follows. The period group characterizes the structure of Calabi–Yau **principal periods**; the extension covers one-parameter slices of GKZ of arbitrary dimension but not non-principal periods (e.g. mixed logarithmic solution structures). Möbius inversion requires **exact** period ratios; noisy data would need additional robustification, outside the current scope. Multi-parameter on-the-fly factorization becomes slower as the number of variables grows, so in practice the algebraic summatory function is primary and on-the-fly factorization serves as corroboration. As stated in the introduction, the period coefficients themselves are taken from the existing GKZ formula; the novelty of this work lies in studying these coefficients as an algebraic object and in providing a complete set of theorems and an analytic inversion tool.

## 9 Multi-Parameter Extension

The one-parameter structure extends completely to $m$-parameter GKZ. Let the charge be a family of vectors $w_k=(w_{1k},\dots,w_{mk})\in\mathbb{Z}^m$ with row-wise condition $\sum_k w_k=0$. Take half-plane representatives $H=\{w:\text{first nonzero component positive}\}$ and define the vector-indexed canonical charge

$$
e_w=\#\{k:w_k=w\}-\#\{k:w_k=-w\},\qquad w\in H.
$$

The period coefficient generalizes to $c_n=\prod_{w\in H}(\langle w,n\rangle !)^{e_w}$ (factorial to the denominator when $\langle w,n\rangle<0$). All periods then form a free abelian group under pointwise multiplication,

$$
\Pi_m\;\cong\;\ker\Big(\textstyle\bigoplus_{w\in H}\mathbb{Z}\to\mathbb{Z}^m,\ e\mapsto\sum_w w\,e_w\Big),
$$

with the canonical charge as coordinates. An explicit basis is given by, for $w=(a_1,\dots,a_m)\in H$ excluding the $m$ unit vectors, the charge columns $[(w),\,(-e_1)^{\times a_1},\dots,(-e_m)^{\times a_m}]$ (negative components cancelled by positive unit vectors), with period basis element $g_w$; every period factors uniquely as $\prod_w g_w^{e_w}$. For $m=1$, $H=\{v\ge 1\}$ and $\Pi_1\cong\bigoplus_{v\ge 2}\mathbb{Z}$, exactly Theorem 3.

Möbius inversion holds on the vector lattice as well: with $M_w=\sum_{k\ge 1}e_{k w}$ (the zero/pole multiplicity of the period ratio along ray $w$),

$$
e_w=\sum_{k\ge 1}\mu(k)\,M_{k w},
$$

immune to collinear cancellation — e.g. $(6,3)=3(2,1)$ is correctly distinguished from $(2,1)$, the higher-dimensional analogue of the $6i+3=3(2i+1)$ cancellation pitfall in one parameter. The implementation records primitive multiplicities of linear factors by triples $(a,b,s)$ and takes the $s=1$ branch to build $M$, so it is unaffected by overall factor cancellation.

Verification: lemma 960/960, identifiability 0 contradictions, group structure 200/200, explicit basis 300/300, Möbius algebraic scan 1500/1500 with collinear cases 2/2, on-the-fly factorization 4/4 on bicubic/X12/X18/quintic slices. Bilingual implementations are AST-isomorphic with field-by-field identical evidence, integrated as stage 6 of the unified pipeline.

## 10 Conclusion

We elevate Calabi–Yau principal periods from a collection of used numbers to an algebraic object studied in its own right: we prove they form a free abelian group $\Pi_m$, give the canonical charge as integral coordinates, the explicit basis $g_w$, the unique integer power factorization, and a Möbius canonical-inversion tool derived from the zero/pole multiplicities of the period ratio; and we extend the structure completely from one parameter to GKZ slices of arbitrary dimension. All theorems are implemented in exact arithmetic and fully verified over finite charge spaces and representative models. This structure provides a rigorous characterization of well-posedness and identifiability boundaries for the inverse problem of period coefficients.

## References

[1] Gelfand, I. M., Kapranov, M. M., & Zelevinsky, A. V. (1994). *Discriminants, Resultants, and Multidimensional Determinants*. Birkhäuser.

[2] Candelas, P., de la Ossa, X. C., Green, P. S., & Parkes, L. (1991). A pair of Calabi–Yau manifolds as an exactly soluble superconformal theory. *Nuclear Physics B*, 359(1), 21–74.

[3] Hosono, S., Lian, B. H., & Yau, S.-T. (1997). Maximal degeneracy points of GKZ systems. *Journal of the American Mathematical Society*, 10(2), 427–443.

[4] Batyrev, V. V. (1994). Dual polyhedra and mirror symmetry for Calabi–Yau hypersurfaces in toric varieties. *Journal of Algebraic Geometry*, 3, 493–535.

[5] Candelas, P., de la Ossa, X. C., Font, A., Katz, S., & Morrison, D. R. (1994). Mirror symmetry for two-parameter models—I. *Nuclear Physics B*, 416(2), 481–538.

[6] Hardy, G. H., & Wright, E. M. (2008). *An Introduction to the Theory of Numbers* (6th ed.). Oxford University Press.

[7] Meurer, A., et al. (2017). SymPy: symbolic computing in Python. *PeerJ Computer Science*, 3, e103.

## Appendix A　Reproduction Guide

Independent reproduction of the period-group theorems:

```bash
cd en
python3.11 period_group.py
# generates results2/PERIOD_GROUP.json and results2/PERIOD_GROUP.md
```

Independent reproduction of the multi-parameter period group:

```bash
cd en
python3.11 period_group_multi.py
# generates results2/PERIOD_GROUP_MULTI.json and .md
```

Six-stage unified pipeline (four inversion tasks, one-parameter and multi-parameter period-group theorems):

```bash
cd en
python3.11 unified_pipeline.py
```

Verification checklist: all five theorems in `period_group.py` hold; the lemma and four theorems in `period_group_multi.py` hold (including on-the-fly factorization 4/4); the Chinese and English implementations are AST-isomorphic with field-by-field identical evidence; the unified pipeline passes with $6$ stages, $8$ modules and $0$ orphans.
