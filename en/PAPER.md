# Composite-Basis Anchoring:<br/>Reconstructing Calabi–Yau Moduli from Picard–Fuchs Data, New Instanton Numbers, and Verifiability Boundaries

*Methodology, numerical results, and the boundaries of what is verified*

Human Scholar + AI Agent Collaboration · 2026

---

## Abstract

We propose and validate a methodology centered on <b>composite-basis anchoring</b> that reconstructs the Kähler moduli geometry of a Calabi–Yau (CY) threefold from its Picard–Fuchs (PF)/GKZ period data and pushes instanton numbers into regions absent from the published literature. The central insight: <b>the exact equation that anchors a free feature basis is not unique</b>. The collinearity crisis is a form of representational redundancy — in the large-volume region Li_k(Q)≈Q makes intra-block features nearly collinear, with condition numbers 10⁶–10⁸; the remedy is to lock collinear features into a single composite basis using an exact physical equation, turning ill-conditioned continuous fitting into well-posed integer recognition. We implement and measure three anchoring equations at different levels: HAE/prepotential (target e^(−K)), Yukawa holomorphy + DVV (targets C₁₁₁, C₁₁₂), and — as a control — the unlocked free basis. All three anchored channels independently recover the same batch of GV integers (integrality deviation 10⁻⁹–10⁻¹¹); the maximum cross-lock difference between the two independent equation paths, HAE and DVV, is 1.444×10⁻⁹; whereas the unlocked free basis has condition number 3.82×10¹⁶ and a rank-aligned maximum relative coefficient jump of 2.00 (the two channels use different design-matrix shapes, 600×9 vs 600×22, so the condition numbers are not directly comparable; see §6.5). The second pillar, a <b>fully formal power-series pipeline</b> (another instance of representation change), converts the GKZ → periods → mirror map → Yukawa → Möbius chain into algebraic computation over the rationals; with it we obtain 38 instanton numbers of X₁₈(1,1,1,6,9) not listed in the literature (8≤j+k≤11), the low-order anchors reproduce CFKMP 1994 to machine precision (all 21 cross terms of Table 7.1 hit exactly), and all results are exact integers; its portability is stated and verified as a <b>conditional theorem</b> — GKZ classes satisfying four structural conditions A1–A4 port directly (generic inverse lemma plus the Quintic/X8/X18 representative models). We also establish an <b>eight-level verification protocol</b>, all levels passing; the negative control shows that free-basis regression without the physical prior reaches R²≈1 yet produces 10⁷-scale spurious coefficients and decoy features. We state honestly that this work delivers a <b>new enumeration</b>, not new physics; integrality in the anchored channels is numerical near-integrality, while the strongest constructive evidence remains the Fraction denominator identically 1; and the engine semantics are not fully formalized in Coq/Lean.

> Keywords: Calabi–Yau moduli · Picard–Fuchs equations · composite-basis anchoring · equation redundancy · cross-locking · symbolic regression · holomorphic anomaly equation · Yukawa holomorphy · formal power series · instanton numbers · Möbius inversion

# 1　Introduction: an inverter is not a discoverer

The low-energy physics of a Calabi–Yau compactification is determined by its moduli geometry: the Kähler potential K gives the metric g_{iī}=∂ᵢ∂īK, which in turn fixes kinetic terms, potentials, and mass spectra. Special geometry tells us that K is determined by the holomorphic prepotential F of the periods, whose non-perturbative corrections are instanton expansions. This raises a natural question: can we give a machine a set of PF-derived numerical data and have it automatically discover the analytic form of e^(−K), including the integer coefficients of the instanton terms?

The project began with this question and was progressively upgraded to two and three parameters, with the ultimate goal of discovering new instanton numbers. A rule established at the outset by the human scholar ran throughout: <b>do not feed the answer</b>. Everything is computed from the PF/GKZ differential equations via Frobenius periods, the mirror map, Yukawa couplings, and Möbius inversion; literature tables are used only for post-hoc checking. This rule became the dividing line between a genuine discovery and a table lookup disguised as one.

> The decisive turn came from a critical argument by the scholar: instanton numbers and PF data are linked by a <b>reversible bijection</b> — every link in the chain “known geometric data → GKZ → periods → Yukawa coefficients → Möbius inversion → instanton numbers” is lossless and deterministic. Feed in all information about a known CY and the inverter necessarily returns all instanton numbers of that CY; the more accurate the program, the more surely it reproduces the original answer. “Your method is not a discovery machine, it is an inverter; the output of an inverter always equals its input.”

The agent fully accepted this and repositioned accordingly: Quintic and X₈ are “open-book exams”; the only viable pivot is to <b>change the problem, not the method</b> — choose manifolds whose low orders have literature values to check against but whose high orders are blank, and follow an “anchor + extrapolate” path. The later “discoveries” were possible precisely because this ceiling on the inverter was identified; this cognitive contribution was scholar-led.

Organization of the paper: §2 presents the two methodological pillars (composite-basis anchoring, representation change); §3–§4 give two numerical results (two-parameter geometry reconstruction, X₁₈ new instanton numbers); §5 gives a third, methodological result — the three-channel cross-locking showing the anchoring equation is not unique to HAE; §6 details the eight-level verification protocol; §7 records the negative control and the negative result of the relation search; §8 delimits the honest boundaries; §9 concludes.

# 2　Two methodological pillars

## 2.1　Pillar I: composite-basis anchoring — encoding exact equations as an inductive bias

Let the regression target be the instanton part of e^(−K). A free-feature library places, for each instanton block (d₁,d₂), features {Re Li₃(Q), Re Li₂(Q), Im Li₂(Q), Li₁(Q)}. The key observation: in the large-volume region |Q|≪1, Li_k(Q)=Q+Q²/2ᵏ+…≈Q (k=1,2,3), so all features within a block are nearly proportional to Q, their angle tends to zero, and the design matrix has condition number 10⁶–10⁸. At each step OMP selects by correlation, picks an arbitrary column, and collapses the weight of the whole block onto that single column, producing spurious coefficients of order 10⁴–10⁸. This is <b>representational redundancy</b>, not noise; neither more data nor a smaller step size can fix it.

The holomorphic anomaly equation (the integrability condition of special geometry) fixes the exact coefficient ratio between the prepotential Li₃ term and the Kähler-potential Li₂ term, and uniquely fixes the axionic combination. We therefore define one <b>composite basis function</b> per block:

$$\Phi_{d_1,d_2}=\frac{1}{2\pi^3}\mathrm{Re\,Li}_3(Q)+\frac{1}{\pi^2}\big(u_R\,\mathrm{Im\,Li}_2(Q)+u_I\,\mathrm{Re\,Li}_2(Q)\big)$$

with Q=q₁^{d₁}q₂^{d₂}=e^{2πiu}, u=u_R+iu_I=d₁t₁+d₂t₂. The regression model becomes e^(−K)−e^(−K)_cl = Σ_{(d₁,d₂)} n_{d₁,d₂} Φ_{d₁,d₂}, with the <b>integer n_{d₁,d₂} as the only unknown</b>. Intra-block collinearity is removed by the prior (the ratio is locked), and inter-block overlap is handled by the sparsity of integer values. This transformation reduces an ill-conditioned regression of O(blocks×4) continuous coefficients to a well-posed sparse recovery of O(blocks) integers. Its well-posedness comes from two facts: physics guarantees the expansion coefficients in this basis are exactly integers (no continuous family), and different blocks' Φ cease to be nearly collinear in the strong-instanton region because the u_R,u_I weights vary with d.

What does the work here is not the HAE equation per se but the <b>anchoring mechanism</b>: any exact physical equation that locks a group of collinear features into a fixed linear combination can serve as a composite basis, reducing an ill-conditioned regression to integer recognition. HAE is merely the first anchor we used. §5 will show that Yukawa holomorphy, special-geometry bilinear relations, and other <b>independent, differently-leveled</b> equations anchor equally well and cross-lock on the same batch of integers — this is what makes "composite-basis anchoring" more general than the "HAE block prior".

## 2.2　Pillar II: the fully formal power-series pipeline — reframing a numerical problem as a representation problem

On X₁₈, naive numerical implementations failed repeatedly for three reasons: at q=0.01, |X|≈433 lies just outside the GKZ convergence radius 432; the mirror map's ũ₀ omitted the N₀ term; and the Yukawa 	ildeφ=φ+ρ⁶=φ(1+X₁/432) used 864 instead of 432. More deeply, C_k=(6k)!/(k!(2k)!(3k)!) grows so fast that even k_max=80 leaves the period unconverged, and q>0 implies X<0 requiring careful complex branch selection.

<b>The key judgment</b>: these are not logic errors and should not be attacked by “more precision, different branch”; the root cause is <b>numerical summation inside the divergence region</b>. The correct move is to transport the whole chain into the formal power-series ring ℚ[[q₁,q₂]] — exact symbolic coefficients, no convergence radius, no complex branches, no precision loss. This is of a piece with Pillar I: <b>when representation causes pathology, switch to a well-posed representation</b>. The four-step fully algebraic pipeline is:

(1) Set wᵢ=1/Xᵢ and rewrite the fundamental period ϖ₀ and the mirror-map functions S₁,S₂ as formal power series in w₁,w₂ with rational and harmonic-number coefficients; (2) invert the mirror map q₁=−w₁e^{S₁/ϖ₀}, q₂=−w₂e^{−3S₂/ϖ₀} by fixed-point iteration to obtain w(q), replacing numerical root-finding; (3) use a set of fractional-power cancellation identities to make every φ^{1/3} disappear from the Yukawa; (4) invert in two dimensions via Möbius to solve for the integers n_{j,k} from the q-series coefficients of y₁₁₁.

The mathematical key enabling full algebraization is the following three identities (verified exactly with sympy):

$$(18\psi)^{18}=\frac{1}{w_1^3w_2},\qquad \phi^3=\frac{1}{27w_2},\qquad \frac{1}{\tilde\phi^3-1}=\frac{27\cdot432^3 w_1^3w_2}{D}$$

$$D=(1+432w_1)^3-27\cdot432^3 w_1^3w_2$$

| Criterion | Numerical route | Formal power-series route |
| --- | --- | --- |
| Convergence | limited by radius 432, diverges at large volume | formal operation, no convergence notion |
| Complex branches | X<0 requires real negative root, error-prone | does not arise |
| Precision | higher-order Möbius cancellation needs 80–300 dps | exact rationals + harmonic numbers, no loss |
| Verifiability | floating output, integrality checked post hoc | output is naturally exact integers |
| Portability | retune branches/steps per model | GKZ systems satisfying structural conditions A1–A4 are portable; not unconditional for arbitrary GKZ systems |
| Evidence independence | — | the inversion chain takes pure GKZ data as input; low-order anchors and the n_{j,0} family are external literature; of the 38 entries with j+k>=8 only 4 carry an external constraint, the other 34 have **no external anchor** (see §6.5) |

Its general value must be stated precisely as a **conditional generalization theorem**, not as unconditional portability for every GKZ system. We reduce portability to four checkable structural conditions:

> **Theorem (conditional portability of the formal power-series pipeline)** Let a mirror CY with GKZ system satisfy: A1 the base period is a formal power series in w with nonzero constant term; A2 the mirror map has the form q_i = w_i U_i(w) with U_i(0)=1 and U_i invertible in Q[[w]]; A3 the Yukawa coupling is given by an algebraic expression in w whose denominators are nonzero at the origin; A4 the q-expansion of the Yukawa coupling is an integer linear combination of Lambert blocks q^a q^b/(1-q^a q^b). Then the full GKZ -> period -> mirror map -> Yukawa -> Moebius chain is closed in Q[[q]], needs no per-model retuning of convergence radius or complex branch, and Moebius inversion recovers integer instanton numbers.

The proof has only three steps, all algebraic facts inside the formal power series ring and independent of geometry: A2 turns w_i = q_i U_i(w)^-1 into a fixed-point equation in Q[[q]] whose invertible constant term guarantees a unique solution; A1/A3 keep substitution, composition, inversion and the chain rule closed in Q[[q]]; A4 guarantees that the coefficients invert back to integers via Moebius inversion.

Machine verification is provided by `portability_check.py` (evidence `results2/PORTABILITY_CHECK.json`): first, exact Fraction arithmetic verifies the inverse lemma q_i = w_i U_i(w) has identically zero residual for **arbitrary** formal units U_i satisfying A2 — a model-independent generality check; second, A2-A4 and the inversion closure are verified on three representative models — Quintic (one parameter), X8 (two parameters), and X18 (two parameters, exact Fraction) — all passing.

Our conclusion is therefore: **GKZ systems satisfying A1-A4 are portable**; which concrete models satisfy these conditions must still be checked one by one — that is a premise of the theorem, not part of its conclusion.


# 3　Result I: reconstruction of the two-parameter X₈ geometry

We study the mirror family of X₈(1,1,2,2,2)=ℙ⁴_{(1,1,2,2,2)}[8], defined by p=x₁⁸+x₂⁸+x₃⁴+x₄⁴+x₅⁴−8ψx₁x₂x₃x₄x₅−2φx₁⁴x₂⁴. Let t₁,t₂ be flat large-radius coordinates, qᵢ=e^{2πitᵢ}. All numerical data are generated from the PF system, never from instanton tables. The fundamental period is the CFKMP GKZ hypergeometric series:

$$\varpi_0=\sum_{r,s\ge0}\frac{(8r+4s)!}{((2r+s)!)^3(r!)^2s!}\frac{(-2\phi)^s}{(8\psi)^{8r+4s}}$$

The integral symplectic basis gives the mirror map and Yukawa tensor; classical intersection numbers are y⁰₁₁₁=8, y⁰₁₁₂=4. The Yukawa Lambert expansion is y_{ijk}=y⁰_{ijk}+Σ_d c_{ijk}(d) n_d q₁^{d₁}q₂^{d₂}/(1−q₁^{d₁}q₂^{d₂}) with (c₁₁₁,c₁₁₂,c₁₂₂,c₂₂₂)=(d₁³,d₁²d₂,d₁d₂²,d₂³). Two-dimensional Möbius inversion gives:

$$n_{d_1,d_2}=\frac{1}{d_1^3}\sum_{a|d_1,\,b|d_2}\mu(d_1/a)\,\mu(d_2/b)\,C_{a,b}$$

The recovered low-order numbers n₀₁=4, n₁₀=n₁₁=640, n₂₀=10032, n₂₁=72224, n₃₀=288384 agree with CFKMP Table 8.1; n₂₁ and n₁₁ are genuine cross invariants with no one-parameter analogue. The main result is the large-volume closed form of e^(−K):

$$e^{-K}=\frac{32}{3}y_1^3+16y_1^2y_2+\sum_{d_1+d_2\le3}n_{d_1,d_2}\left[\frac{\mathrm{Re\,Li}_3(Q)}{2\pi^3}+\frac{u_R\mathrm{Im\,Li}_2(Q)+u_I\mathrm{Re\,Li}_2(Q)}{\pi^2}\right]$$

The structure contains cross polylogarithms Li_k(q₁^{d₁}q₂^{d₂}) with d₁,d₂≠0; the first cross term Li_k(q₁q₂) has coefficient n₁₁=640. The axionic combination u_R Im Li₂+u_I Re Li₂ is forced by special geometry and vanishes on the purely imaginary slice — which is why a naive real-slice fit would miss it. It follows from F_inst=Σ n(−i)/(8π³)Li₃(Q) and the tree term via e^(−K)=i(F̄₀−F₀+t̄ᵢFᵢ−tᵢF̄ᵢ), with normalization independently cross-checked against the one-parameter quintic.

The full 2×2 metric follows from g_{iī}=∂ᵢ∂īK=−∂ᵢ∂īlog E. Along y₁=y₂=y, g₁₁≈0.54/y², g₁₂≈0.06/y², g₂₂≈0.09/y² — anisotropic, with the off-diagonal g₁₂ nonzero already classically, encoding fiber/base modulus mixing with no one-parameter analogue; numerical differentiation agrees with analytic classical values to ~10⁻⁵. The monodromy T∞:(t₁,t₂)→(t₁−t₂,−t₂+1) induces n_{j,k}=n_{j,j−k}, satisfied throughout our table; the large-complex-structure monodromy group is Sp(6,ℤ), not SL(2,ℤ) (the latter is the symmetry of T²/elliptic curves).

![Figure 1. Two-dimensional profiles of e^(−K), g_{1ī}, and the scalar curvature R (smooth in the large-volume region, no spurious singularities).](paper_images/fig1.png)

As an application, we insert the reconstructed e^(−K) into the KKLT-type F-term potential V=e^K(g^{iī}DᵢW·conj(DᵢW)−3|W|²), W=W₀+Σᵢe^{2πitᵢ}. The scan exposes three pitfalls: the cross metric must use the same finite-difference scheme as the diagonal entries (else det g<0 and V spuriously explodes); KKLT requires W₀<0 (W₀>0 causes runaway, suppressing instantons to e^(−250) and falsely reporting ΔV=0); and the e^(−K)+ξ truncation loses positivity where ξ dominates, so we take ξ=0. After correction we find stable AdS₄ vacua (all masses positive, gradient ~10⁻¹⁰), with cross instantons monotonically raising the potential by ~3 orders of magnitude as the vacuum moves to small y — to our knowledge, the first quantitative comparison of cross-instanton shifts of the energy of stable AdS₄ vacua; the vacua themselves are KKLT-type rediscoveries, and dS uplift is unavailable within this truncation.

# 4　Result II: 38 new instanton numbers of X₁₈

Target selection was driven by literature checking: the CFKMP II (1994) instanton table for X₁₈(1,1,1,6,9) stops at j+k≤7, and the Huang–Klemm (2015) Jacobi-form table stops at d_E≤6, consistent with that boundary. Thus j+k≥8 is blank in the published literature. The scholar set three hard constraints: low orders must match Table 7.1 digit for digit; doubling dps must converge; and n_{j,0}=540 must continue, with integrality and symmetry as a double sieve.

Using the fully formal power-series pipeline of Pillar II, we push instanton numbers to j+k≤11, obtaining <b>38 new instanton numbers</b>. The 21 cross terms of Table 7.1 reproduce to relative error ~10⁻⁴⁹ (machine precision; all 21 cross terms of Table 7.1 hit exactly), the decisive validation of the discovery. Examples (j+k=8):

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

# 5　Result III: the anchoring equation is not unique to HAE — three-channel cross-locking

§2.1 established "locking collinear features with an exact equation" as the core mechanism of composite-basis anchoring, but exhibited only the HAE anchor. A natural question follows: is this anchoring power unique to HAE? The answer is no. Any physical equation providing an exact linear constraint can lock a group of collinear features into a composite basis, leaving a single GV integer coefficient to be regressed.

> This route was corrected once: the agent first tried to build a "hybrid basis" from data-estimated ratio parameters (an alpha grid), which downgrades an exact equation to a fitted parameter and discards the hardest part of the methodology. The scholar's challenge — "is this anchoring trick really only HAE?" — redirected the effort toward finding other genuine equation anchors, yielding the results below.

## 5.1　Three anchoring equations

| Channel | Anchoring equation | Target | Composite basis (internal ratio locked by the equation) |
| --- | --- | --- | --- |
| CH1 | Special-geometry prepotential / HAE | e^(−K) | Li₃/(2π³) + (u_R ImLi₂ + u_I ReLi₂)/π² |
| CH2 | Yukawa holomorphy ∂ᵢ̄C_{ijk}=0 + DVV | C₁₁₁ | a³ q₁ᵃq₂ᵇ/(1−q₁ᵃq₂ᵇ) |
| CH3 | same, mixed component | C₁₁₂ | a²b q₁ᵃq₂ᵇ/(1−q₁ᵃq₂ᵇ) |
| CH0 | none (ratios unlocked) | C₁₁₁ | free Fourier monomials q₁^{am}q₂^{bm} |

The key for CH2/CH3: Yukawa holomorphy forces the coefficients of the whole Fourier tower q^{am}q^{bm} into a geometric progression, collapsing it into a single Lambert block qᵃqᵇ/(1−qᵃqᵇ). This is a <b>differently-leveled, independent</b> equation from HAE. All three channels share the same sampling set and truncation (seed=11, dmax=3, N=600) for a fair comparison.

## 5.2　Measurement: three channels recover the same integers

| Channel | Condition number | Fit residual | max|n−round(n)| | max relative truth error |
| --- | --- | --- | --- | --- |
| CH1 HAE | 1.485 | 5.12×10⁻¹³ | 4.08×10⁻¹⁰ | 4.77×10⁻¹¹ |
| CH2 DVV(C₁₁₁) | 1.253 | 1.14×10⁻¹¹ | 1.41×10⁻⁹ | 1.41×10⁻⁹ |
| CH3 DVV(C₁₁₂) | 1.113 | 3.41×10⁻¹³ | 2.52×10⁻¹¹ | 2.52×10⁻¹¹ |

All three channels recover the same batch of GV instanton numbers: n₁₀=n₁₁=640, n₂₀=10032, n₂₁=72224, n₃₀=288384. <b>Cross-locking</b>: on the 6 (a,b) shared by CH1 and CH2, the maximum inter-channel relative difference is 1.444×10⁻⁹ — two independent equation paths lock the same integers.

## 5.3　Free control: the cost of removing the lock

Removing the geometric lock (CH0) splits the Lambert block into independent Fourier monomials: the condition number explodes from ~1 to <b>3.82×10¹⁶</b>, the largest coefficient reaches 2.85×10⁸, and the rank-aligned maximum relative coefficient jump is <b>2.00</b> (seed 11→37). In contrast, the anchored channels jump only ~10⁻⁹ (numerical noise) under resampling. This is hard evidence that "composite bases mitigate collinearity": anchoring lowers the condition number by ~16 orders of magnitude and reduces resampling instability from 2.00 to machine precision.

![Figure 6. Three anchored channels vs the free basis: condition number differs by ~10¹⁶× (left), resampling coefficient jump by ~10¹¹× (right, log axes).](paper_images/fig6.png)

## 5.4　Machine verification of conditional portability

The theorem of section 2.2 requires machine evidence; `portability_check.py` supplies three layers, all passing:

| Check | Content | Result |
| --- | --- | --- |
| Generic inverse lemma | For **arbitrary** formal units U_i with constant term 1, the fixed-point solution of w_i=q_i U_i(w)^-1 has identically zero residual | PASS (exact Fraction arithmetic, converged in 7 iterations) |
| Quintic (one parameter) | PF -> Yukawa -> Lambert -> Moebius chain, low instantons n1=2875, n2=609250, n3=317206375, n4=242467530000 | PASS |
| X8 (two parameters) | PF -> Lambert -> two-dimensional Moebius chain, n10=n11=640, n20=10032, n21=72224, n30=288384 | PASS |
| X18 (two parameters, exact) | Under the exact Fraction engine the y111 coefficients equal the Lambert blocks term by term, inverting back to 66 integer instantons | PASS |

The first row is the decisive one: it depends on no specific model, only on the formal structure of A2, and is therefore **model-independent generality evidence**; the following rows show that this structure actually holds for three different geometries. Machine evidence: `results2/PORTABILITY_CHECK.json` and `PORTABILITY_CHECK.md`.

## 5.5　Two honest caveats

First, column-norm scaling is only a numerical conditioning fix (a switch to a well-posed representation) with coefficients restored afterward; the composite basis's internal structure (Li₃:Li₂ = 1/(2π³):1/π², Lambert geometric tower) is fixed throughout by the analytic equation, with no data-estimated ratio parameter. Second, CH3 and CH2 come from the same Yukawa tensor and the same holomorphy equation, differing only in component, so the genuinely independent cross-lock is CH1↔CH2; CH3 is only corroboration. All three integrality deviations are numerical near-integrality; constructive evidence remains solely in the Fraction denominator==1 of §6.1 (see §8 honest boundaries).

---

# 6　Eight-level verification protocol: preventing a beautiful but wrong fit

To prevent self-deception we formalized verification into an executable, reproducible, machine-checkable eight-level protocol (script verify_levels.py, one-command reproduction ~25 s; evidence in results2/verification/). Each level outputs PASS/FAIL plus metrics and a violation list; a global trust flag is given only if all **implemented** dimensions pass simultaneously, and checks that are not implemented must be listed explicitly as coverage gaps — not implemented does not mean passed.

| Level | Theme | Key metric | Result |
| --- | --- | --- | --- |
| L0 | Algebra & truncation | power-series hand checks all pass; N=8→12 low-order drift 0; HAE ratio 1/(2π) no drift; OMP residual OK | PASS |
| L1 | Integrality | 66/66 pass; Fraction denominators all 1; HAD max deviation 1.8×10⁻¹⁸ vs free-basis median 0.20 | PASS |
| L2 | Truth anchoring | all **21** CFKMP Table 7.1 cross anchors hit (max rel err = 0); 65 exact matches + 1 within precision, 0 significant deviations | PASS |
| L3 | Out-of-sample | HAD test max err 1.09×10⁻¹¹; free-basis extrapolation error degrades 5.60×10⁶× | PASS |
| L4 | Monodromy symmetry | n_{j,k}=n_{j,j−k} holds within truncation, 0 violations; X₁₈ symmetry marked NOT_IMPLEMENTED | PASS |
| L5 | Convergence scan | N=8…14 detected count monotone 15→66, low-order drift 0, exact integers throughout | PASS |
| L6 | Negative control | free-basis R²≈1, coefficients 1.16×10⁷, 3 decoys selected, 75% coefficient jumps on resampling | PASS |
| L7 | Cross-consistency lock | all dimensions PASS simultaneously → globally trustworthy | PASS |

*Table 3. Eight-level verification summary: all 7 implemented dimensions PASS; one further check is NOT_IMPLEMENTED (X18 monodromy symmetry) and is listed explicitly as a **coverage gap**, excluded from the PASS numerator.*

## 6.1　Integrality (the strongest internal check)

For each recovered instanton number compute |n̂−round(n̂)|: a strict threshold ε₁=10⁻⁹ at low order, a relaxed ε₂=10⁻⁶ at high order with a hard cap 10⁻³. More important, a Fraction implementation independent of the floating engine reruns everything with zero floating point — an instanton number is an integer iff its denominator is exactly 1. All 66 entries have denominator 1, a constructive proof that these numbers are integers rather than a numerical coincidence of being “close”. The floating engine at 50 dps has maximum absolute deviation 1.8×10⁻¹⁸, 17 orders of magnitude below the median deviation 0.20 of free-basis SR coefficients.

![Figure 2. Integrality-deviation histograms: HAD-SR deviations cluster at machine precision; free-basis coefficients are far from integers.](paper_images/fig2.png)

## 6.2　Negative control: high R² is insufficient

Removing the HAE prior at identical sampling points, truncation, and candidate pool, free-basis SR likewise reaches R²≈1 yet selects decoys such as |Li₁| and √(y₁y₂), produces spurious coefficients up to 1.16×10⁷, and 75% of its coefficients jump when the sampling set changes. In contrast HAE mode selects only physical blocks, has stable coefficients, and zero jumps on resampling. This proves that a high R² signals only representational power, not the discovery of physics.

![Figure 3. HAD-SR vs free-basis SR side by side: R², coefficient magnitude, integrality deviation, coefficient jumps.](paper_images/fig3.png)

## 6.3　An honest point: free-basis out-of-sample R² does not “collapse”

A fact worth recording: the free-basis library still spans the same function space, so its out-of-sample R² is also near 1 and does not collapse as intuition might expect. The real pathology is a ~5.60×10⁶-fold degradation of extrapolation error (6.11×10⁻⁵ vs 1.09×10⁻¹¹), plus the spurious coefficients, decoys, and jumps of L6. We therefore set the criterion as the extrapolation-precision degradation factor rather than manufacturing a “R² collapse” contradicted by the data — precisely the point of “attacking R² cheating”: <b>high R² alone cannot prove that physics was discovered</b>.

![Figure 4. In-sample vs out-of-sample residuals: HAD stays at machine precision throughout; free-basis extrapolation degrades markedly.](paper_images/fig4.png)

![Figure 5. Convergence scan: detected instanton count grows monotonically with truncation order; integrality deviation stays at 0.](paper_images/fig5.png)

## 6.4　Unified machine verification of the paper's claims

To prevent the paper's numbers from drifting away from the code, we turn every numerically checkable core claim into an executable assertion chain. `verify_paper_claims.py` recomputes each one and compares it against the delivered evidence, writing `results2/PAPER_CLAIM_VERIFICATION.json` and `.md`.

The overall verdict is `PASS_WITH_BOUNDARIES`: **14 PASS, 1 conditional pass (CONDITIONAL_PASS), 2 external boundaries (EXTERNAL), 0 failures.** Specifically:

- PASS: directly supported by recomputation or machine evidence — the 38 new X18 numbers and 21 anchors, exact integrality, precision and truncation convergence; the X8 instantons, closed form, metric and monodromy; the KKLT vacua; the three-channel anchoring and free control; the eight-level protocol; the relation-search negative report; path reproducibility and the fact that no formalization files exist in the repository.
- CONDITIONAL_PASS: the conditional portability theorem of section 2.2 (GKZ classes satisfying A1–A4 are portable), supported by the machine evidence of section 5.4; the theorem does not cover models failing A1–A4.
- EXTERNAL: the literature gap (requires external literature review) and "new enumeration, not new physics" (an interpretive positioning) — neither is a proposition that code alone can prove.

The value of this layer is that any later change breaking the paper–code consistency makes the script report FAIL immediately, turning "paper–code consistency" into a continuously checkable property rather than a one-off manual cross-check.

## 6.5　Audit of evidence-chain independence and self-certification

To answer the fundamental question of whether the evidence chain certifies itself, we re-classify every checkable claim by **evidence type**, and `independence_audit.py` gives a machine-decidable answer to each (evidence: `results2/INDEPENDENCE_AUDIT.json`).

| Claim | Evidence type | Degree of independence |
|---|---|---|
| The **numbers** of the 38 new instantons | Independently derived from the GKZ chain | The inversion chain takes pure GKZ data as input; n is never an input. Integrality is constructive via an independent Fraction engine |
| The **correctness** of the new numbers | Internal consistency + external anchors | Of the 38 entries with j+k>=8, only **4** (n_{8,0}, n_{9,0}, n_{10,0}, n_{11,0}, members of the n_{j,0}=540 infinite family stated by CFKMP) carry an external constraint; the remaining **34 cross instantons have no external anchor at all**, resting on integrality + two-engine agreement + continuation of the n_{j,0} family |
| Low-order anchoring | **External anchor** | All 21 cross terms of CFKMP Table 7.1 are hit exactly (max rel err = 0) |
| "n_{j,0}=540 for all j" | **External literature identity** | CFKMP state this infinite family explicitly (§7.2, tied to the Eisenstein series E_2); it is not an inference of ours |
| Three-channel cross-locking | Methodology test | CH1 and CH2 **share the sampling set and the truth table used to synthesise the targets**, but differ in target observable, basis functions and fitting code path. It tests "do two different equations recover the same coefficients", **not two independent measurements** |
| 1.444×10⁻⁹ | Numerical detail | Obtained by subtracting the **un-rounded** float coefficients; rounding first would give exactly 0 |
| CH0 condition number 3.82×10¹⁶ | Methodology control | CH0 is 600×22 while CH1–CH3 are 600×9, so the condition numbers are **not directly comparable**. The legal statement is "within each channel's own full-rank design, removing the geometric lock worsens conditioning by ~16 orders" |
| The 10⁶–10⁸ condition number | Order-of-magnitude statement | It refers to the **within-block** 4-feature matrix (Re Li₃, Im Li₂, Re Li₂, Li₁) on the X8 sampling set, measured 10⁶–10⁷ and varying by about two orders over the y-window; it is **not** the full design-matrix condition number |
| KKLT "first" | Interpretive positioning | No literature-search evidence in the repository; the text now reads "to our knowledge" |
| The eight-level protocol | Regression guard | Expectations come from literature tables (C2/C5) or from previously delivered files; the latter are **regression guards**, not independent physics tests |

The audit also exposed three **logic and wording gaps**, now fixed:

1. **NOT_IMPLEMENTED weighting**: previously unimplemented items did not count as FAIL while L4 was still recorded as PASS, effectively scoring "not tested" as "passed". `verify_levels.py` now emits an explicit coverage statement: "7/7 implemented dimensions PASS; 1 NOT_IMPLEMENTED check is excluded from the numerator as a coverage gap".
2. **Anchor count**: L2 previously compared only 9 anchors; it now covers **all 21 cross terms** of CFKMP Table 7.1, with max rel err = 0.
3. **Generic inverse lemma**: it previously used hand-picked polynomials; it now draws 24 seeded random formal units (across several degrees and truncations) and adds an **invertibility negative case** U_i(0)=0 that must be rejected. A4 is now verified term by term (X18 with the exact rational engine, Quintic with the numerical PF engine plus literature comparison) with a negative control, demonstrating that the test discriminates rather than being tautologically true.

# 7　Negative report on the relation search, and “the equation is the definition”

Faced with the question of whether an equation governs these instanton numbers — which would be a “major breakthrough” — the agent used out-of-sample predictive power as the sole criterion and systematically tested 66 exactly generated X18 instantons. The conclusion is a negative report: constant-coefficient linear recurrences (all 9 nontrivial sequences fail), P-recursive / D-finite fingerprints (all fail up to r=3,d=3), asymptotic exponential laws (in-sample rms 0.578, out-of-sample median multiplicative error 3.47×, max 2941.9×), and the symmetry n_{j,k}=n_{k,j} (all 50 off-diagonal ordered pairs unequal) all fail. Machine evidence is generated by `relation_search.py`; see `results2/relation_search.json` and `results2/RELATION_SEARCH_REPRODUCED.md`. The most dangerous illusion was an asymptotic fit giving handsome coefficients A(j)≈3.94≈4, B(k)≈2.00, suggesting an e^{4j+2k} growth law — which collapses out of sample: overfitting, not a law.

The only strictly valid “equation” is the definition itself:

$$C_{ttt}=\frac{4}{27}+\sum_{j,k}\frac{j^3 q_1^j q_2^k}{1-q_1^j q_2^k}$$

The instanton numbers are precisely its Möbius-inversion coefficients. Just as “the Fibonacci numbers satisfy F_{n+2}=F_{n+1}+F_n”, the equation is the definition and constitutes no breakthrough. We therefore found no new equation beyond known structure. Delivering a negative conclusion under the expectation of a “major breakthrough”, verified by rigorous tests, is one of the most valuable products of this collaboration: <b>the ability to say “no”</b>.

# 8　Honest boundaries and limitations

1. <b>Truth sources are not independent experiments</b>: the low-order anchors are CFKMP 1994 values, and the “forward truth” of L2/L3/L4 comes from the same CFKMP/GKZ data. What they prove is “this pipeline = literature/forward computation”, not “the literature values are physically correct”.

2. <b>The strongest internal check is integrality</b>: Fraction denominator == 1 is a constructive proof (zero floating point, no rounding), far stronger than a floating |n−round(n)|&lt;tol check.

3. <b>Engine semantics are not fully formalized</b>: this work proves code self-consistency and data agreement, not the whole derivation chain from the defining polynomial in Coq/Lean. The T₁–T₄ coefficients were transcribed from CFKMP and cross-checked with sympy; if the transcription were wrong, both verification layers would be consistently wrong.

4. <b>X₁₈ monodromy symmetry not implemented</b>: only X₈ has an explicit T∞ symmetry; the corresponding action for X₁₈ is not implemented here and is marked NOT_IMPLEMENTED, not a fabricated PASS.

5. <b>“New numbers” are a new enumeration, not new physics</b>: the geometry and method are known; the 38 new numbers are a new enumeration in a literature-blank region. The “blank” is a checked conclusion (CFKMP 1994, Huang–Klemm 2015, and web search), not an exhaustive proof.

6. <b>Integrality in the anchored channels is numerical near-integrality, not constructive</b>: the HAE/DVV integrality deviations of 10⁻⁹–10⁻¹¹ in §5 are numerical evidence; the only constructive integrality proof in this project remains the Fraction denominator==1 of §6.1. Equation anchoring strengthens <b>cross-validation</b> (different equations yielding the same integers), not constructive strength. CH3 shares CH2's equation, so the truly independent cross-lock is CH1↔CH2.

7. <b>Portability is conditional</b>: the theorem of section 2.2 gives sufficient conditions A1-A4 and is backed by the machine evidence of section 5.4 (the generic inverse lemma plus three representative models). It proves that GKZ classes satisfying A1-A4 are portable, not that every GKZ system is unconditionally portable; which concrete models satisfy the conditions must still be checked one by one.

8. <b>Paper numbers are script-maintained</b>: every numerically checkable conclusion in this paper is recomputed and adjudicated by `verify_paper_claims.py` (14 PASS / 1 CONDITIONAL_PASS / 2 EXTERNAL / 0 FAIL). What still requires external adjudication is the literature gap and the physical positioning: the former needs a literature review, the latter is an interpretive judgment.
# 9　Conclusion

The value of this body of work is not “new physics” but the following: through a sustained cycle of challenge and verification, a human scholar and an AI agent produced a set of rigorously validated new numbers and jointly established a methodology with two pillars (composite-basis anchoring and the fully formal power-series representation change), together with an eight-level verification protocol that can identify and acknowledge its own boundaries. Every “not achieved” and “mere rediscovery” is written down honestly — in this collaboration such records are not failures but part of the result.

| Level | Conclusion | Attribution |
| --- | --- | --- |
| New physics / new geometry | none | — |
| New instanton numbers | 38, outside literature tables, validated, new enumeration | scholar sets goals & standards + agent executes |
| Pillar I: composite-basis anchoring | exact equations lock collinear features into composite bases; HAE is only one — Yukawa holomorphy/DVV and special-geometry bilinearity are also valid anchors; three-channel cross-lock | agent measures, driven by the scholar's “is anchoring only HAE?” challenge |
| Pillar II: fully formal power series | whole chain algebraized; conditional generalization theorem verified on three representative models; still not unconditional for arbitrary GKZ systems | agent implements, scholar's challenge secures its recognition |
| Equation-anchoring redundancy (Result III) | three channels cross-lock the same integers (diff 1.444e-9); free control cond 3.82e16, rank-aligned max relative jump 2.00 | scholar's challenge redirects, agent measures |
| Verification protocol | eight levels; 7/7 implemented dimensions PASS plus 1 explicitly listed NOT_IMPLEMENTED coverage gap; negative control and honest boundaries included | jointly built |
| Cognitive innovation | inverter ≠ discoverer → change problem not method → anchor & extrapolate | scholar-led |

In one sentence: the method is not a discovery machine but an inverter; yet where the literature has not finished computing, an honest, verifiable, boundary-aware inverter can still produce genuinely new numbers.

# Appendix A　Reproduction guide

> Environment: Python 3.11; dependencies numpy / matplotlib / mpmath / sympy / reportlab / fonttools / cu2qu.

```
cd en
python3.11 x18_formal.py         # mirror inversion + Yukawa + instanton anchor self-check
python3.11 x18_discover.py 11    # push to j+k<=11, output 38 new numbers
python3.11 x18_exact.py          # Fraction zero-floating exact integrality proof
python3.11 x18_symbolic_proof.py # 10 symbolic identity proofs
python3.11 verify_levels.py      # eight-level verification suite, ~25 s
python3.11 relation_search.py   # relation-search negative report with machine evidence
python3.11 portability_check.py # conditional portability theorem A1-A4 + three representative models
python3.11 verify_paper_claims.py # unified verification of core paper claims
python3.11 metric_reconstruct2.py # X8 metric, curvature, monodromy
python3.11 flux_scan3.py         # KKLT vacuum scan
python3.11 equation_basis.py      # three anchoring channels cross-lock + free control
```

> Key files: equation_basis.py (Pillar I: composite-basis anchoring, three-channel cross-lock); x18_formal.py / x18_exact.py / x18_symbolic_proof.py (Pillar II: formal power series); symbolic_geometry2.py / metric_reconstruct2.py (X₈ HAE implementation); verify_levels.py (eight-level verification); results2/EQUATION_ANCHOR_REPORT.md (anchoring experiment report); results2/verification/verification_report.json (machine evidence).
> Unified verification: `verify_paper_claims.py` writes `results2/PAPER_CLAIM_VERIFICATION.json` / `.md`; code-verifiable claims are PASS, while literature novelty, physical positioning, and cross-model portability are marked EXTERNAL.
> Portability boundary: `portability_check.py` verifies a conditional generalization theorem (A1–A4) and three representative models (Quintic / X8 / X18); this is not unconditional portability for arbitrary GKZ systems.

---

> This paper was written through human-scholar + AI-agent collaboration; all facts and numbers have been cross-checked against the /workspace deliverables. The Chinese and English editions are identical in content and differ only in language.
