Structural Priors and Formal Power Series:  
Reconstructing Calabi–Yau Moduli from Picard–Fuchs Data, New Instanton Numbers, and an Eight-Level Verification Protocol
========================================================================================================================

*Methodology, numerical results, and the boundaries of what is verified*

Human Scholar + AI Agent Collaboration · 2026

---

## Abstract

We propose and validate a methodology that reconstructs the Kähler moduli geometry of a Calabi–Yau (CY) threefold from its Picard–Fuchs (PF)/GKZ period data and pushes instanton numbers into regions absent from the published literature. The contribution rests on two independent yet complementary methodological pillars. The first is the <b>HAE block prior</b>: the coefficient ratio between Li₃ and Li₂ terms fixed by the holomorphic anomaly equation is hard-coded as a composite basis for symbolic regression, reducing the ill-conditioned fitting of continuous coefficients to the well-posed recognition of integers, thereby resolving the collinearity crisis of multi-parameter expansions. The second is a <b>fully formal power-series pipeline</b>: the entire GKZ → periods → mirror map → Yukawa → Möbius chain is converted from numerical to algebraic computation over the rationals, eliminating convergence radii, complex branches, and precision loss. Using the second pillar we obtain 38 instanton numbers of X₁₈(1,1,1,6,9) not listed in the literature (8≤j+k≤11); the 16 low-order anchors reproduce the CFKMP 1994 tables to machine precision, and every result is an exact integer. We further establish an <b>eight-level verification protocol</b> (algebraic consistency, integrality, truth anchoring, out-of-sample extrapolation, monodromy symmetry, convergence scan, negative control, and cross-consistency lock); all eight levels pass. The negative control shows that free-basis regression without the physical prior reaches R²≈1 yet produces 10⁷-scale spurious coefficients and decoy features. We state honestly that this work delivers a <b>new enumeration</b>, not new physics; the strongest evidence is a constructive integrality proof (Fraction denominator identically 1); and the engine semantics are not fully formalized in Coq/Lean.

> Keywords: Calabi–Yau moduli · Picard–Fuchs equations · symbolic regression · holomorphic anomaly equation · formal power series · instanton numbers · Möbius inversion

# 1　Introduction: an inverter is not a discoverer

The low-energy physics of a Calabi–Yau compactification is determined by its moduli geometry: the Kähler potential K gives the metric g\_{iī}=∂ᵢ∂īK, which in turn fixes kinetic terms, potentials, and mass spectra. Special geometry tells us that K is determined by the holomorphic prepotential F of the periods, whose non-perturbative corrections are instanton expansions. This raises a natural question: can we give a machine a set of PF-derived numerical data and have it automatically discover the analytic form of e^(−K), including the integer coefficients of the instanton terms?

The project began with this question and was progressively upgraded to two and three parameters, with the ultimate goal of discovering new instanton numbers. A rule established at the outset by the human scholar ran throughout: <b>do not feed the answer</b>. Everything is computed from the PF/GKZ differential equations via Frobenius periods, the mirror map, Yukawa couplings, and Möbius inversion; literature tables are used only for post-hoc checking. This rule became the dividing line between a genuine discovery and a table lookup disguised as one.

> The decisive turn came from a critical argument by the scholar: instanton numbers and PF data are linked by a <b>reversible bijection</b> — every link in the chain “known geometric data → GKZ → periods → Yukawa coefficients → Möbius inversion → instanton numbers” is lossless and deterministic. Feed in all information about a known CY and the inverter necessarily returns all instanton numbers of that CY; the more accurate the program, the more surely it reproduces the original answer. “Your method is not a discovery machine, it is an inverter; the output of an inverter always equals its input.”

The agent fully accepted this and repositioned accordingly: Quintic and X₈ are “open-book exams”; the only viable pivot is to <b>change the problem, not the method</b> — choose manifolds whose low orders have literature values to check against but whose high orders are blank, and follow an “anchor + extrapolate” path. The later “discoveries” were possible precisely because this ceiling on the inverter was identified; this cognitive contribution was scholar-led.

Organization of the paper: §2 presents the two methodological pillars; §3–§5 give results at three levels (two-parameter geometry reconstruction, X₁₈ new instanton numbers, flux application); §6 details the eight-level verification protocol; §7 records the negative control and the negative result of the relation search; §8 delimits the honest boundaries; §9 concludes.

# 2　Two methodological pillars

## 2.1　Pillar I: the HAE block prior — encoding physics as an inductive bias

|                                                                                                                                                                                                                                 |   |                                                                                                                                                                                                                                                                                                                                                                                                                                                                                        |
| ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | - | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Let the regression target be the instanton part of e^(−K). A free-feature library places, for each instanton block (d₁,d₂), features {Re Li₃(Q), Re Li₂(Q), Im Li₂(Q), Li₁(Q)}. The key observation: in the large-volume region | Q | ≪1, Li_k(Q)=Q+Q²/2ᵏ+…≈Q (k=1,2,3), so all features within a block are nearly proportional to Q, their angle tends to zero, and the design matrix has condition number 10⁶–10⁸. At each step OMP selects by correlation, picks an arbitrary column, and collapses the weight of the whole block onto that single column, producing spurious coefficients of order 10⁴–10⁸. This is <b>representational redundancy</b>, not noise; neither more data nor a smaller step size can fix it. |

The holomorphic anomaly equation (the integrability condition of special geometry) fixes the exact coefficient ratio between the prepotential Li₃ term and the Kähler-potential Li₂ term, and uniquely fixes the axionic combination. We therefore define one <b>composite basis function</b> per block:

$\Phi_{d_1,d_2}=\frac{1}{2\pi^3}\mathrm{Re\,Li}_3(Q)+\frac{1}{\pi^2}\big(u_R\,\mathrm{Im\,Li}_2(Q)+u_I\,\mathrm{Re\,Li}_2(Q)\big)$

with Q=q₁^{d₁}q₂^{d₂}=e^{2πiu}, u=u_R+iu_I=d₁t₁+d₂t₂. The regression model becomes e^(−K)−e^(−K)*cl = Σ*{(d₁,d₂)} n\_{d₁,d₂} Φ\_{d₁,d₂}, with the <b>integer n\_{d₁,d₂} as the only unknown</b>. Intra-block collinearity is removed by the prior (the ratio is locked), and inter-block overlap is handled by the sparsity of integer values. This transformation reduces an ill-conditioned regression of O(blocks×4) continuous coefficients to a well-posed sparse recovery of O(blocks) integers. Its well-posedness comes from two facts: physics guarantees the expansion coefficients in this basis are exactly integers (no continuous family), and different blocks' Φ cease to be nearly collinear in the strong-instanton region because the u_R,u_I weights vary with d.

## 2.2　Pillar II: the fully formal power-series pipeline — reframing a numerical problem as a representation problem

|                                                                                         |   |                                                                                                                                                                                                                                                                                                                                       |
| --------------------------------------------------------------------------------------- | - | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| On X₁₈, naive numerical implementations failed repeatedly for three reasons: at q=0.01, | X | ≈433 lies just outside the GKZ convergence radius 432; the mirror map's ũ₀ omitted the N₀ term; and the Yukawa 	ildeφ=φ+ρ⁶=φ(1+X₁/432) used 864 instead of 432. More deeply, C_k=(6k)!/(k!(2k)!(3k)!) grows so fast that even k_max=80 leaves the period unconverged, and q>0 implies X<0 requiring careful complex branch selection. |

<b>The key judgment</b>: these are not logic errors and should not be attacked by “more precision, different branch”; the root cause is <b>numerical summation inside the divergence region</b>. The correct move is to transport the whole chain into the formal power-series ring ℚ[[q₁,q₂]] — exact symbolic coefficients, no convergence radius, no complex branches, no precision loss. This is of a piece with Pillar I: <b>when representation causes pathology, switch to a well-posed representation</b>. The four-step fully algebraic pipeline is:

(1) Set wᵢ=1/Xᵢ and rewrite the fundamental period ϖ₀ and the mirror-map functions S₁,S₂ as formal power series in w₁,w₂ with rational and harmonic-number coefficients; (2) invert the mirror map q₁=−w₁e^{S₁/ϖ₀}, q₂=−w₂e^{−3S₂/ϖ₀} by fixed-point iteration to obtain w(q), replacing numerical root-finding; (3) use a set of fractional-power cancellation identities to make every φ^{1/3} disappear from the Yukawa; (4) invert in two dimensions via Möbius to solve for the integers n\_{j,k} from the q-series coefficients of y₁₁₁.

The mathematical key enabling full algebraization is the following three identities (verified exactly with sympy):

$(18\psi)^{18}=\frac{1}{w_1^3w_2},\qquad \phi^3=\frac{1}{27w_2},\qquad \frac{1}{\tilde\phi^3-1}=\frac{27\cdot432^3 w_1^3w_2}{D}$

$D=(1+432w_1)^3-27\cdot432^3 w_1^3w_2$

| Criterion        | Numerical route                                   | Formal power-series route                   |
| ---------------- | ------------------------------------------------- | ------------------------------------------- |
| Convergence      | limited by radius 432, diverges at large volume   | formal operation, no convergence notion     |
| Complex branches | X<0 requires real negative root, error-prone      | does not arise                              |
| Precision        | higher-order Möbius cancellation needs 80–300 dps | exact rationals + harmonic numbers, no loss |
| Verifiability    | floating output, integrality checked post hoc     | output is naturally exact integers          |
| Portability      | retune branches/steps per model                   | same framework ports to any GKZ system      |

Its general value: any mirror CY described by a GKZ system (the CFKMP series, CICYs, two-parameter models in the Kreuzer–Skarke list) for which the fundamental period and Yukawa have algebraic expressions can use this pipeline to push instanton numbers into literature-blank regions. It is not a model-specific trick but a general solution to a class of computational problems. The division of labor with Pillar I: the HAE prior solves collinearity in “discovering structure from data”; the formal power series solves numerical infeasibility in “generating data from first principles” — corresponding respectively to discovery and generation.

# 3　Result I: reconstruction of the two-parameter X₈ geometry

We study the mirror family of X₈(1,1,2,2,2)=ℙ⁴\_{(1,1,2,2,2)}[8], defined by p=x₁⁸+x₂⁸+x₃⁴+x₄⁴+x₅⁴−8ψx₁x₂x₃x₄x₅−2φx₁⁴x₂⁴. Let t₁,t₂ be flat large-radius coordinates, qᵢ=e^{2πitᵢ}. All numerical data are generated from the PF system, never from instanton tables. The fundamental period is the CFKMP GKZ hypergeometric series:


$$\varpi_0=\sum_{r,s\ge0}\frac{(8r+4s)!}{((2r+s)!)^3(r!)^2s!}\frac{(-2\phi)^s}{(8\psi)^{8r+4s}}$$

The integral symplectic basis gives the mirror map and Yukawa tensor; classical intersection numbers are y⁰₁₁₁=8, y⁰₁₁₂=4. The Yukawa Lambert expansion is y_{ijk}=y⁰_{ijk}+Σ_d c_{ijk}(d) n_d q₁^{d₁}q₂^{d₂}/(1−q₁^{d₁}q₂^{d₂}) with (c₁₁₁,c₁₁₂,c₁₂₂,c₂₂₂)=(d₁³,d₁²d₂,d₁d₂²,d₂³). Two-dimensional Möbius inversion gives:

|  |  |  |
| --- | --- | --- |
$$n_{d_1,d_2}=\frac{1}{d_1^3}\sum_{a|d_1,\,b|d_2}\mu(d_1/a)\,\mu(d_2/b)\,C_{a,b}$$

The recovered low-order numbers n₀₁=4, n₁₀=n₁₁=640, n₂₀=10032, n₂₁=72224, n₃₀=288384 agree with CFKMP Table 8.1; n₂₁ and n₁₁ are genuine cross invariants with no one-parameter analogue. The main result is the large-volume closed form of e^(−K):

$$e^{-K}=\frac{32}{3}y_1^3+16y_1^2y_2+\sum_{d_1+d_2\le3}n_{d_1,d_2}\left[\frac{\mathrm{Re\,Li}_3(Q)}{2\pi^3}+\frac{u_R\mathrm{Im\,Li}_2(Q)+u_I\mathrm{Re\,Li}_2(Q)}{\pi^2}\right]$$

The structure contains cross polylogarithms Li_k(q₁^{d₁}q₂^{d₂}) with d₁,d₂≠0; the first cross term Li_k(q₁q₂) has coefficient n₁₁=640. The axionic combination u_R Im Li₂+u_I Re Li₂ is forced by special geometry and vanishes on the purely imaginary slice — which is why a naive real-slice fit would miss it. It follows from F_inst=Σ n(−i)/(8π³)Li₃(Q) and the tree term via e^(−K)=i(F̄₀−F₀+t̄ᵢFᵢ−tᵢF̄ᵢ), with normalization independently cross-checked against the one-parameter quintic.

The full 2×2 metric follows from g_{iī}=∂ᵢ∂īK=−∂ᵢ∂īlog E. Along y₁=y₂=y, g₁₁≈0.54/y², g₁₂≈0.06/y², g₂₂≈0.09/y² — anisotropic, with the off-diagonal g₁₂ nonzero already classically, encoding fiber/base modulus mixing with no one-parameter analogue; numerical differentiation agrees with analytic classical values to ~10⁻⁵. The monodromy T∞:(t₁,t₂)→(t₁−t₂,−t₂+1) induces n_{j,k}=n_{j,j−k}, satisfied throughout our table; the large-complex-structure monodromy group is Sp(6,ℤ), not SL(2,ℤ) (the latter is the symmetry of T²/elliptic curves).

![Figure 1. Two-dimensional profiles of e^(−K), g_{1ī}, and the scalar curvature R (smooth in the large-volume region, no spurious singularities).](paper_images/fig1.png)

|  |  |  |
| --- | --- | --- |
As an application, we insert the reconstructed e^(−K) into the KKLT-type F-term potential V=e^K(g^{iī}DᵢW·conj(DᵢW)−3|W|²), W=W₀+Σᵢe^{2πitᵢ}. The scan exposes three pitfalls: the cross metric must use the same finite-difference scheme as the diagonal entries (else det g<0 and V spuriously explodes); KKLT requires W₀<0 (W₀>0 causes runaway, suppressing instantons to e^(−250) and falsely reporting ΔV=0); and the e^(−K)+ξ truncation loses positivity where ξ dominates, so we take ξ=0. After correction we find stable AdS₄ vacua (all masses positive, gradient ~10⁻¹⁰), with cross instantons monotonically raising the potential by ~3 orders of magnitude as the vacuum moves to small y — the first quantitative comparison of cross-instanton shifts of the energy of stable AdS₄ vacua; the vacua themselves are KKLT-type rediscoveries, and dS uplift is unavailable within this truncation.

# 4　Result II: 38 new instanton numbers of X₁₈

Target selection was driven by literature checking: the CFKMP II (1994) instanton table for X₁₈(1,1,1,6,9) stops at j+k≤7, and the Huang–Klemm (2015) Jacobi-form table stops at d_E≤6, consistent with that boundary. Thus j+k≥8 is blank in the published literature. The scholar set three hard constraints: low orders must match Table 7.1 digit for digit; doubling dps must converge; and n_{j,0}=540 must continue, with integrality and symmetry as a double sieve.

Using the fully formal power-series pipeline of Pillar II, we push instanton numbers to j+k≤11, obtaining <b>38 new instanton numbers</b>. The 16 low-order Table 7.1 anchors reproduce to relative error ~10⁻⁴⁹ (machine precision), the decisive validation of the discovery. Examples (j+k=8):

| (j,k) | n_{j,k} | (j,k) | n_{j,k} |
| --- | --- | --- | --- |
| (1,7) | −245,635,200 | (5,3) | −42,712,135,606,368 |
| (2,6) | −10,500,261,120 | (6,2) | 31,128,163,315,047,072 |
| (3,5) | −218,032,516,800 | (7,1) | 746,807,207,168,880 |
| (4,4) | −2,953,943,334,360 | (8,0) | 540 |

*Table 1. Selected new X₁₈ instanton numbers (j+k=8); all 38 are in results2/x18_new_instantons.json.*

| Verification item | Result |
| --- | --- |
| Low-order anchors: 16 Table 7.1 cross instantons | relative error ~10⁻⁴⁹, all OK |
| n_{j,0}=540 (for all j) | holds for j=1…11 |
| Precision convergence: dps 60 vs 120 | max relative difference 4.59×10⁻³¹ |
| Truncation convergence: N=14 vs 18 | difference 0 |
| Integrality: all 38 new numbers | all exact integers (Fraction denominator = 1) |

*Table 2. Five-fold verification of the X₁₈ new instanton numbers, all passing.*

<b>Positioning statement</b>: these are a <b>new enumeration</b> — the geometry and method are known, and the j+k≥8 numbers are outside published tables, given here for the first time by our independent computation. They are <b>not new physics</b>. Any researcher with the same mirror-symmetry tools could in principle recompute them; the value of this work lies in delivering validated concrete numbers and a reproducible, portable pipeline.

# 5　Eight-level verification protocol: preventing a beautiful but wrong fit

To prevent self-deception we formalized verification into an executable, reproducible, machine-checkable eight-level protocol (script verify_levels.py, one-command reproduction ~25 s; evidence in results2/verification/). Each level outputs PASS/FAIL plus metrics and a violation list; a global trust flag is given only if all dimensions pass simultaneously.

| Level | Theme | Key metric | Result |
| --- | --- | --- | --- |
| L0 | Algebra & truncation | power-series hand checks all pass; N=8→12 low-order drift 0; HAE ratio 1/(2π) no drift; OMP residual OK | PASS |
| L1 | Integrality | 66/66 pass; Fraction denominators all 1; HAD max deviation 1.8×10⁻¹⁸ vs free-basis median 0.20 | PASS |
| L2 | Truth anchoring | 9 literature anchors all hit; 65 exact matches + 1 within precision, 0 significant deviations | PASS |
| L3 | Out-of-sample | HAD test max err 1.5×10⁻¹¹; free-basis extrapolation error degrades 4.2×10⁶× | PASS |
| L4 | Monodromy symmetry | n_{j,k}=n_{j,j−k} holds within truncation, 0 violations; X₁₈ symmetry marked NOT_IMPLEMENTED | PASS |
| L5 | Convergence scan | N=8…14 detected count monotone 15→66, low-order drift 0, exact integers throughout | PASS |
| L6 | Negative control | free-basis R²≈1, coefficients 1.2×10⁷, 3 decoys selected, 75% coefficient jumps on resampling | PASS |
| L7 | Cross-consistency lock | all dimensions PASS simultaneously → globally trustworthy | PASS |

*Table 3. Eight-level verification summary: 8/8 PASS.*

## 5.1　Integrality (the strongest internal check)

|  |  |  |
| --- | --- | --- |
For each recovered instanton number compute |n̂−round(n̂)|: a strict threshold ε₁=10⁻⁹ at low order, a relaxed ε₂=10⁻⁶ at high order with a hard cap 10⁻³. More important, a Fraction implementation independent of the floating engine reruns everything with zero floating point — an instanton number is an integer iff its denominator is exactly 1. All 66 entries have denominator 1, a constructive proof that these numbers are integers rather than a numerical coincidence of being “close”. The floating engine at 50 dps has maximum absolute deviation 1.8×10⁻¹⁸, 17 orders of magnitude below the median deviation 0.20 of free-basis SR coefficients.

![Figure 2. Integrality-deviation histograms: HAD-SR deviations cluster at machine precision; free-basis coefficients are far from integers.](paper_images/fig2.png)

## 5.2　Negative control: high R² is insufficient

|  |  |  |
| --- | --- | --- |
Removing the HAE prior at identical sampling points, truncation, and candidate pool, free-basis SR likewise reaches R²≈1 yet selects decoys such as |Li₁| and √(y₁y₂), produces spurious coefficients up to 1.2×10⁷, and 75% of its coefficients jump when the sampling set changes. In contrast HAE mode selects only physical blocks, has stable coefficients, and zero jumps on resampling. This proves that a high R² signals only representational power, not the discovery of physics.

![Figure 3. HAD-SR vs free-basis SR side by side: R², coefficient magnitude, integrality deviation, coefficient jumps.](paper_images/fig3.png)

## 5.3　An honest point: free-basis out-of-sample R² does not “collapse”

A fact worth recording: the free-basis library still spans the same function space, so its out-of-sample R² is also near 1 and does not collapse as intuition might expect. The real pathology is a ~4.2×10⁶-fold degradation of extrapolation error (6×10⁻⁵ vs 1.5×10⁻¹¹), plus the spurious coefficients, decoys, and jumps of L6. We therefore set the criterion as the extrapolation-precision degradation factor rather than manufacturing a “R² collapse” contradicted by the data — precisely the point of “attacking R² cheating”: <b>high R² alone cannot prove that physics was discovered</b>.

![Figure 4. In-sample vs out-of-sample residuals: HAD stays at machine precision throughout; free-basis extrapolation degrades markedly.](paper_images/fig4.png)

![Figure 5. Convergence scan: detected instanton count grows monotonically with truncation order; integrality deviation stays at 0.](paper_images/fig5.png)

# 6　Negative report on the relation search, and “the equation is the definition”

Faced with the question of whether an equation governs these instanton numbers — which would be a “major breakthrough” — the agent used out-of-sample predictive power as the sole criterion and systematically tested 73 data points. The conclusion is a negative report: constant-coefficient linear recurrences (all 10 sequences fail), P-recursive / D-finite fingerprints (all fail up to r=3,d=3), asymptotic exponential laws (in-sample rms 0.578, out-of-sample multiplicative error ~8.7×, max 3000×), and the symmetry n_{j,k}=n_{k,j} (64 unequal pairs) all fail. The most dangerous illusion was an asymptotic fit giving handsome coefficients A(j)≈3.94≈4, B(k)≈2.00, suggesting an e^{4j+2k} growth law — which collapses out of sample: overfitting, not a law.

The only strictly valid “equation” is the definition itself:

$$C_{ttt}=\frac{4}{27}+\sum_{j,k}\frac{j^3 q_1^j q_2^k}{1-q_1^j q_2^k}$$


The instanton numbers are precisely its Möbius-inversion coefficients. Just as “the Fibonacci numbers satisfy F_{n+2}=F_{n+1}+F_n”, the equation is the definition and constitutes no breakthrough. We therefore found no new equation beyond known structure. Delivering a negative conclusion under the expectation of a “major breakthrough”, verified by rigorous tests, is one of the most valuable products of this collaboration: <b>the ability to say “no”</b>.

# 7　Honest boundaries and limitations

1. <b>Truth sources are not independent experiments</b>: the low-order anchors are CFKMP 1994 values, and the “forward truth” of L2/L3/L4 comes from the same CFKMP/GKZ data. What they prove is “this pipeline = literature/forward computation”, not “the literature values are physically correct”.

|  |  |  |
| --- | --- | --- |
2. <b>The strongest internal check is integrality</b>: Fraction denominator == 1 is a constructive proof (zero floating point, no rounding), far stronger than a floating |n−round(n)|&lt;tol check.

3. <b>Engine semantics are not fully formalized</b>: this work proves code self-consistency and data agreement, not the whole derivation chain from the defining polynomial in Coq/Lean. The T₁–T₄ coefficients were transcribed from CFKMP and cross-checked with sympy; if the transcription were wrong, both verification layers would be consistently wrong.

4. <b>X₁₈ monodromy symmetry not implemented</b>: only X₈ has an explicit T∞ symmetry; the corresponding action for X₁₈ is not implemented here and is marked NOT_IMPLEMENTED, not a fabricated PASS.

5. <b>“New numbers” are a new enumeration, not new physics</b>: the geometry and method are known; the 38 new numbers are a new enumeration in a literature-blank region. The “blank” is a checked conclusion (CFKMP 1994, Huang–Klemm 2015, and web search), not an exhaustive proof.

# 8　Conclusion

The value of this body of work is not “new physics” but the following: through a sustained cycle of challenge and verification, a human scholar and an AI agent produced a set of rigorously validated new numbers and jointly established a methodology with two pillars (the HAE block prior and the fully formal power-series pipeline), together with an eight-level verification protocol that can identify and acknowledge its own boundaries. Every “not achieved” and “mere rediscovery” is written down honestly — in this collaboration such records are not failures but part of the result.

| Level | Conclusion | Attribution |
| --- | --- | --- |
| New physics / new geometry | none | — |
| New instanton numbers | 38, outside literature tables, validated, new enumeration | scholar sets goals & standards + agent executes |
| Pillar I: HAE block prior | collinear continuous fit → integer recognition | agent proposes, scholar's standards filter |
| Pillar II: fully formal power series | whole chain algebraized, portable to any GKZ system | agent implements, scholar's challenge secures its recognition |
| Verification protocol | eight levels, 8/8 PASS, with negative control and honest boundaries | jointly built |
| Cognitive innovation | inverter ≠ discoverer → change problem not method → anchor & extrapolate | scholar-led |

In one sentence: the method is not a discovery machine but an inverter; yet where the literature has not finished computing, an honest, verifiable, boundary-aware inverter can still produce genuinely new numbers.

# Appendix A　Reproduction guide

> Environment: Python 3.11; dependencies numpy / matplotlib / mpmath / sympy / reportlab / fonttools / cu2qu.

```
cd /workspace
python3.11 x18_formal.py         # mirror inversion + Yukawa + instanton anchor self-check
python3.11 x18_discover.py 11    # push to j+k<=11, output 38 new numbers
python3.11 x18_exact.py          # Fraction zero-floating exact integrality proof
python3.11 x18_symbolic_proof.py # 10 symbolic identity proofs
python3.11 semantic_l1_l2.py     # semantic L1+L2: charge matrix and period coefficients
python3.11 semantic_l3.py        # semantic L3: Yukawa coefficient derivation
python3.11 verify_levels.py      # eight-level verification suite, ~25 s
python3.11 metric_reconstruct2.py # X8 metric, curvature, monodromy
python3.11 flux_scan3.py         # KKLT vacuum scan
```

> Key files: x18_formal.py / x18_exact.py / x18_symbolic_proof.py (Pillar II); symbolic_geometry2.py / metric_reconstruct2.py (Pillar I); semantic_l1_l2.py / semantic_l3.py (semantic layer); verify_levels.py (eight-level verification); results2/verification/verification_report.json (machine evidence).

# Appendix B　Semantic formalization: from transcribed premises to independent derivation

§7 acknowledges that "engine semantics are not fully formalized": the `T₁–T₄` coefficients and mirror coordinates were transcribed from CFKMP. This appendix pushes that premise upward through three layers, all with exact sympy verification and machine-checkable output. Scripts: `semantic_l1_l2.py` (L1+L2), `semantic_l3.py` (L3).

**L1 — coordinate layer (complete).** From the defining polynomial

$$p=x_1^{18}+x_2^{18}+x_3^{18}+x_4^3+x_5^2-18\psi\,x_1x_2x_3x_4x_5-3\phi\,x_1^6x_2^6x_3^6$$

and weights $(1,1,1,6,9)$, build the 7×5 monomial exponent matrix $V$. Its left nullspace gives the two GKZ charge vectors (matching CFKMP):

$$l^A=(-1,-1,-1,-6,-9,18,0),\qquad l^B=(-1,-1,-1,0,0,0,3)$$

Verify $l\cdot V=0$ and the Calabi–Yau condition $\sum l_i=0$ (automatic). From GKZ monomial coordinates $z^A,z^B$ derive the LCSL relations $z^A X_1^3 X_2=1$, $z^B/X_2=-1$, with $X_1=(18\psi)^6/(3\phi)$, $X_2=(3\phi)^3$; also $\rho^6=(18\psi)^6/1296$ and $X_1=432\rho^6/\phi$. **6/6 PROVED.**

**L2 — period layer (complete).** The K3 fibre of $X_{18}$ is $\mathbb P^2_{(1,2,3)}[6]$; its GKZ charge vector $(-1,-2,-3,6)$ directly yields the fundamental-period coefficients

$$C_k=\frac{(6k)!}{k!\,(2k)!\,(3k)!}$$

matching the hard-coded values in `x18_formal.py` entry by entry (k=0..8, after removing the $(-1)^k$ convention). Also prove $k!/(n!^3(k-3n)!)=\binom{k}{3n}(3n)!/(n!^3)$ for $u_k$ and the GKZ negative-part structure of the $N_k$ second sum. **6/6 PROVED.**

**L3 — Yukawa coefficient layer (complete).** CFKMP §7.1 obtains four Yukawa closed forms from the Jacobian-ring calculation $\partial_\alpha p\,\partial_\beta p\,\partial_\gamma p\simeq y_{\alpha\beta\gamma}\,h/\langle h\rangle$ plus period normalization. This appendix does not redo the Jacobian-ring reduction; instead, starting from those four closed forms, the chain rule $\partial_{t_1}=P_1\psi\partial_\psi+Q_1\phi\partial_\phi$ and the three identities from L1/L2 expand $y_{111}$ as

$$y_{111}=y_{\psi\psi\psi}\psi^3P_1^3+3y_{\psi\psi\phi}\psi^2\phi P_1^2Q_1+3y_{\psi\phi\phi}\psi\phi^2P_1Q_1^2+y_{\phi\phi\phi}\phi^3Q_1^3$$

Using $(18\psi)^{18}=1/(w_1^3w_2)$, $\phi^3=1/(27w_2)$, $1/(\tilde\phi^3-1)=27\cdot432^3w_1^3w_2/D$, we derive exactly the four coefficients in `x18_formal.py`:

$$T_1=-\frac{i\,27\cdot432^3}{18^3\cdot1536\,\pi^3},\quad T_2=-\frac{27i\,432^3}{128\pi^3\,18^2}w_1,\quad T_3=-\frac{27i\,432^3}{32\pi^3\,18}w_1^2,\quad T_4=-\frac{9i}{8\pi^3}\left(\frac{432^3w_1^3}{D}-\frac{1}{1-27w_2}\right)$$

Fractional powers are handled by treating $u=\psi^{18}$, $v=\phi^3$ as independent symbols—no numerical root-taking. **11/11 PROVED**; numerical agreement with `x18_formal.py` to relative error $\le 6\times10^{-17}$.

**Remaining boundary (unchanged).** L3 still starts from CFKMP's four Yukawa closed forms; the Jacobian-ring reduction and normalization constants are not recomputed here, and the GKZ → periods → Yukawa analytic-inversion chain is not formalized in Lean/Coq. This work therefore upgrades "pure transcription" to "algebraic derivation from a literature theorem", but does not yet reconstruct the whole chain independently from the defining polynomial. Full semantic formalization remains open.

---

> This paper was written through human-scholar + AI-agent collaboration; all facts and numbers have been cross-checked against the /workspace deliverables. The Chinese and English editions are identical in content and differ only in language.
