# A Record of Human–AI Collaboration: From Calabi–Yau Metric Reconstruction to New Instanton Numbers

> **Update (2026-11-30)**: the result recorded below (38 numbers, `j+k≤11`) has been extended to **92 numbers, `j+k≤15`**, with exact-Fraction denominator-1 proof and CRT cross-check; rigorous magnitude upper bounds now reach `j+k≤25`. See `results2/X18_OPTIMIZATION_REPORT.md` and `results2/X18_MAGNITUDE_BOUNDS.md`.

> **About the authors of this document**
>
> This is neither a paper written by one person alone nor an automatically generated AI work log. It is a complete record of **sustained collaboration between a human scholar and an AI agent**. "**Scholar**" refers to the human researcher who poses the mathematical questions, sets value criteria, makes directional decisions, and performs critical review. "**Agent**" refers to the AI collaborator responsible for code implementation, numerical experiments, literature checking, and process documentation. Wherever "we" appears, it denotes this collaborative entity.
>
> What this document most wants to show is less "what numbers we obtained" and more **how these two kinds of intelligence corrected and advanced each other**: several key challenges from the scholar changed the entire direction of the project; the agent converted those challenges into reproducible computations and reported honestly when it could not deliver.
>
> **A point requiring self-criticism**: the first draft wrote the "formal power-series pipeline" as a firefighting story of "fixing bugs and switching methods", seriously underestimating it. It is in fact the **second methodological pillar** of this project, on par with the HAE block prior — the key that actually enabled the new numbers. Section 10 specifically corrects this omission and presents it head-on as a methodological breakthrough.

---

## 0. How the collaboration works (read this first)

| Dimension | Scholar (human) | Agent (AI) |
|---|---|---|
| Poses the question | ✅ Sets the final goal: "discover new instanton numbers" | — |
| Value criteria | ✅ "Reject rediscovery" "no fabrication" "deliver within six hours" | Executes and internalizes them as a verification protocol |
| Critical judgment | ✅ Information-conservation argument; rules "the inverter is not a discoverer" | Fully accepts and repositions accordingly |
| Directional decision | ✅ "Change the problem, not the method" | Literature checking, line-by-line table verification |
| Implementation and computation | — | ✅ PF/GKZ, symbolic regression, formal power series, four-fold validation |
| Failure reporting | Demands honesty | ✅ Honestly records the three-parameter failure, numerical quagmire, negative conclusions |
| Methodological assessment | ✅ Asks "is your computational method old? Did you write the methodological breakthrough in?" | Self-criticism, rewrites this section |

**Key mechanism of the collaboration**: the scholar supplies the standard for "what counts as a discovery"; the agent supplies the evidence for "whether it can be done". Whenever the agent wanted to declare success, the scholar's standard blocked it; whenever the agent wrote its own contribution too low, the scholar's questioning dug it out. This journey is the result of that feedback loop turning repeatedly.

---

## 1. Starting point: the scholar's question

The scholar's core task: starting with the mirror quintic (Quintic), **automatically reconstruct the Kähler potential $e^{-K}$ and metric $g_{i\bar j}$ of the moduli space of a Calabi–Yau (CY) threefold from Picard–Fuchs (PF)/mirror-symmetry data using symbolic regression**, verify extrapolation, curvature, and symmetry, and deliver complete code and reports. This was later upgraded to two and three parameters, with the ultimate goal of **discovering new instanton numbers**.

At the outset the scholar laid down a rule that ran through the entire project: **do not feed the answer**. Everything is computed numerically from the PF/GKZ differential equations via Frobenius periods, the mirror map, Yukawa couplings, and Möbius inversion; literature tables are used only for post-hoc checking. This rule became the dividing line between "genuine discovery" and "table lookup disguised as discovery".

> Physical background: the six extra dimensions of string theory are compactified on a CY threefold whose shape is characterized by moduli; on moduli space there is a metric $g_{i\bar j}=\partial_i\partial_{\bar j}K$ determining particle kinetic terms and masses. $K$ is the "height function" of this map. Closed forms of $K$ have long been known for known models, but derived by hand model by model. The scholar's question: **can a machine automatically "guess" the formula from data?**

---

## 2. Phase one: one-parameter Quintic — the first "success" and its boundary

**Agent execution**: `cy_periods.py`, `symbolic_geometry.py`, `metric_reconstruct.py`; report `results/REPORT.md`.

Periods, mirror map, and Yukawa couplings were solved strictly numerically from the PF equation by the Frobenius method; instanton numbers $n_1=2875,\ n_2=609250,\ n_3=317206375,\ n_4=242467530000$ were extracted from the Yukawa $q$-series plus Möbius inversion; a symbolic-regression library containing $\log/\mathrm{Li}_k$ was built so that the machine independently discovered the Lambert structure $\sum_d n_d\,d^3q^d/(1-q^d)$, and triple integration then gave closed forms of the prepotential and metric.

**Engineering fixes**: mpmath `qr_solve` return format, Vandermonde ill-conditioning, float64 overflow → switched to full mpmath + QR; OMP amplified weak features through standard-deviation normalization → switched to cosine similarity; first-order coefficient derivation error → corrected by high-precision analytic derivative inversion.

**A key collaborative moment**: the agent did not package "the machine discovered the Lambert series" as a breakthrough. The report states at the outset that the discovered analytic structure belongs to **Candelas–de la Ossa–Green–Parkes (1991) known results**, and that this work is a **methodological validation of automatically reconstructing known structure from PF data, not new physics**. It also explicitly **rejected** an incorrect criterion presupposed by the problem: SL(2,ℤ) modular symmetry does not hold for the Quintic (its LCS monodromy matrix is a single $4\times4$ Jordan block, of $Sp(4,\mathbb Z)$ type).

> **Lesson**: the very first "success" came with an act of self-limitation. The scholar's "reject rediscovery" standard had begun to take effect.

---

## 3. Phase two: two-parameter X₈ — the first methodological pillar (HAE block prior)

**Agent execution**: `cy_periods2.py`, `symbolic_geometry2.py`, `metric_reconstruct2.py`; JHEP draft `results2/PAPER.md`.

Upgraded to two parameters with $X_8(1,1,2,2,2)$: 2D PF, mirror map, Yukawa tensor, 2D Möbius inversion; reconstruction of $e^{-K}$, the $2\times2$ metric, and curvature. Rediscovered $n_{0,1}=4,\ n_{1,0}=640,\ n_{1,1}=640,\ n_{2,0}=10032,\ n_{2,1}=72224,\ n_{3,0}=288384$.

**Agent's diagnosis**: in the large-volume region, multi-instanton-block features are highly collinear; free-basis OMP also reaches $R^2=1$ but selects absurd spurious coefficients of $10^7\sim10^8$ (see `negative_control.json`). This is **representational redundancy**, not noise.

**Collaborative output — the HAE block prior (first methodological pillar)**: hard-code the exact coefficient ratio $1/(2\pi^3):1/\pi^2$ locked by the holomorphic anomaly equation into a composite basis
$$\Phi_{d_1,d_2}=\frac{\Re\mathrm{Li}_3(Q)}{2\pi^3}+\frac{u_R\Im\mathrm{Li}_2(Q)+u_I\Re\mathrm{Li}_2(Q)}{\pi^2}$$
so that OMP only identifies the integers $n_{d_1,d_2}$. **The ill-conditioned continuous fit is reduced to a well-posed integer recognition problem**, recovering 640 and 72224 at machine precision (error $10^{-8}$).

**The scholar's standard was solidified into "four gates"**: ① integrality; ② negative control (without the prior, $R^2=1$ still holds but coefficients are $10^8$ garbage — proving $R^2$ alone is insufficient); ③ out-of-sample extrapolation; ④ monodromy symmetry $n_{d_1,d_2}=n_{d_1,d_1-d_2}$.

> **Collaboration pattern**: the scholar gives the standard for "what counts as reliable"; the agent turns it into an executable verification protocol. This protocol is invoked every time a "is this a new discovery?" judgment is made afterwards.

---

## 4. Phase three: three-parameter "gap filling" — the first honest failure

**Scholar's request**: reject rediscovery; find three-parameter cross instanton numbers absent from the literature, at least 5 new numbers; failure must be reported honestly.

**Agent execution and failure**: downloaded HKTY94 (hep-th/9406055), CFKMP, Walcher and other literature, attempted Frobenius/Yukawa calibration (`/tmp/proto_yukawa.py`), did not get it working. **Reported honestly: no new numbers.**

**Collaborative retrospective**: checking revealed that the three-parameter attempt used the three-modulus CICY of HKTY94 §5(v), namely $(3,1;0,2;0,2)$ in $\mathbb P^3\times\mathbb P^1\times\mathbb P^1$, $\chi=-48$, whose literature table only reaches $d_1+d_2+d_3\le6$ — **the low-order numbers were already in the literature**. Same kind of failure as the Quintic: another open-book exam, unrelated to the number of parameters.

---

## 5. Phase four: flux compactification vacua — distinguishing "physical null effect" from "numerical artifact"

**Scholar's request**: construct an F-term potential from the two-parameter result, scan AdS/dS vacua, compare with/without cross instantons, compute the mass spectrum; "last attempt; if it fails, write a methodology note".

**Agent execution**: `flux_final.py`, `flux_scan3.py`, `finalize_flux.py`; report `results2/FLUX_RESULTS.md`, figure `flux_vacua.png`.

The initial scan reported "with/without cross instantons identical ($\Delta V=0$)" and potential blowing up to $-2\times10^5$ at $\xi=200/400$. The agent did not deliver this directly but diagnosed three traps:

| # | Trap | Consequence and fix |
|---|---|---|
| 1 | Off-diagonal metric $g_{1\bar2}$ used the classical expression without $\xi$, while diagonal terms used finite differences with $\xi$ | $\det g<0$, $V$ blew up to $-2\times10^5$; replaced by consistent numerical differentiation |
| 2 | $W_0=+0.1$ made F-term terms share sign | monotonic runaway to $y\approx(40,60)$, instantons suppressed by $e^{-250}$ → **false $\Delta V=0$**; KKLT requires $W_0<0$ |
| 3 | additive $e^{-K}+\xi$ approximation made $\partial_y^2K<0$ where $\xi$ dominates | metric lost positive definiteness (physical limitation of the approximation); set $\xi=0$ |

**Key insight**: the earlier "$\Delta V=0$" was not a physical conclusion but a numerical artifact caused by the vacuum running to extremely large volume.

**Result**: rescan with $W_0<0$, $\xi=0$ gave three genuine stationary points (gradient $10^{-10}\sim10^{-11}$, all masses positive):

| $W_0$ | Vacuum $(y_1,y_2)$ | $V_{\rm AdS}$ | $\Delta V$ (with − without cross) | Mass $m^2$ |
|---|---|---|---|---|
| −0.005 | (1.163, 1.399) | $-1.11\times10^{-6}$ | $+4.7\times10^{-13}$ | $(1.1,8.2)\times10^{-4}$ |
| −0.010 | (1.039, 1.276) | $-5.92\times10^{-6}$ | $+1.7\times10^{-11}$ | $(6.3,34.8)\times10^{-4}$ |
| −0.020 | (0.916, 1.152) | $-3.26\times10^{-5}$ | $+6.8\times10^{-10}$ | $(4.4,14.7)\times10^{-3}$ |

Cross instantons consistently raise the potential, growing exponentially as the vacuum moves to small $y$ (about 3 orders of magnitude). A fourth point at $W_0=-0.05$ hit the boundary, with gradient $2.5\times10^7$ and negative masses, and was excluded with `"valid": false`. Honest positioning: the vacua are a KKLT-type **rediscovery**; dS uplift is unavailable within this truncation.

---

## 6. Methodology paper and outreach — the scholar asks "first tell me what you found"

**Scholar**: "Then why don't you just write a methodology paper? Before writing, tell me exactly what you discovered and what is innovative in your methodology."

This is a typical scholarly intervention: **take inventory before putting pen to paper**, preventing packaging from being mistaken for content. The agent's answer at the time was: "no new physics, only the HAE block-prior methodological innovation." — In hindsight, that answer **missed the second pillar that only later took shape** (formal power series). That is precisely what this self-criticism corrects.

`METHODOLOGY.md` (203 lines) and a five-step flowchart were then written. The paper claims only methodological innovation, and uses the three-parameter failure as a rule: **without fourfold evidence — integrality, cross-validation, extrapolation, symmetry — it does not count as a new discovery**. Outreach used plain language: moduli space is a "map", the metric is a "ruler", $K$ is the "height function"; collinearity is like "asking AI to distinguish three twins"; the HAE prior is like "using a physical law as a hint so AI only needs to count how many spoons were added".

---

## 7. The decisive turn — the scholar overturns the entire project premise with information conservation

The most important collaborative collision of the whole journey. The scholar sent a critical argument:

> Instanton numbers and PF data are linked by a **reversible bijection**. Every link in the chain "known geometric data → GKZ → periods → Yukawa coefficients → Möbius inversion → instanton numbers" is lossless and deterministic. Feed in all information about a known CY and the inversion necessarily returns all instanton numbers of that CY — **the more accurate the program, the more surely it reproduces the original answer**. Your method is not a discovery machine, it is an inverter; the output of an inverter always equals its input.

The scholar asked: "Do you have an independent data source?" The agent answered honestly: "**Item one, only PF/GKZ self-generated data**" — no lattice, no topological string, no observational constraints, no conifold boundary data.

**The agent fully accepted this** and repositioned accordingly (written into `NEW_PHYSICS_STRATEGY.md`): admit it is an inverter; Quintic and X₈ are open-book exams; **the only viable pivot is to change the problem, not the method** — pick a manifold whose low orders can be checked against the literature but whose high orders are blank, and follow an "anchor + extrapolate" path.

> **This is the scholar's intellectual contribution**: the later "discoveries" were possible precisely because the scholar named the inverter ceiling. The agent has execution power, but the path "change the problem, not the method" came from the scholar.

---

## 8. Strategic pivot — the scholar gives the path, the agent does the literature check

**Division of labor**: the scholar proposed Paths A/B (geometry known but instanton literature incomplete / same geometry pushed beyond the literature order) and required "use current sources, do not invent from memory"; the agent checked paper by paper.

**Agent's checking and discovery**:
1. Downloaded CFKMP II (hep-th/9403187) PDF and checked Table 7.1 line by line with `pdftotext`: confirmed that the instanton table for $X_{18}(1,1,1,6,9)$ **only reaches $j+k\le7$**, unadvanced for 30 years; negative instanton numbers (−17064, −574560) confirm genuine enumerative geometry; $n_{j0}=540$ for all $j$ is a perfect low-order anchor.
2. WebFetch checked the Huang–Klemm (2015) Jacobi-form paper; its table also only reaches $d_E\le6$, consistent with the 1994 boundary.
3. Locked $X_{18}$ as the target: $j+k\ge8$ is entirely blank.

**Three hard constraints set by the scholar**: ① low orders match Table 7.1 digit by digit (error $10^{-8}$); ② double dps for precision convergence; ③ continued $n_{j0}=540$ + integrality + symmetry double sieve. Positioning: what emerges is **new enumeration, not a new physical principle**.

---

## 9. Engineering interlude — the boundary of collaboration: what the agent cannot do is taken over by the human

The scholar asked to get the code onto GitHub. GitHub CLI was not logged in, the connector was unauthorized (code 17009), and the system disallowed repeated authorization requests — here appeared a **capability boundary** of the collaboration: the agent could not perform operations requiring human identity authentication.

**Collaborative resolution**: the agent initialized the git repo, wrote `.gitignore`/`README.md`, committed all code (commit `724f654`), and gave push instructions down to the exact commands; the scholar chose to push locally, then changed the request to "show me the whole folder so I can save it directly" — the agent packaged `cy-symbolic-reconstruction.zip` (4.3 MB, full `.git` history); the scholar wanted to switch to another agent, so the agent wrote a self-contained handoff document `HANDOFF.md` (commit `7e3c4a4`); the scholar changed his mind: "**actually you just continue; I feel the other agent does worse.**" — collaboration returned to the original agent.

> Authentication, decisions, and "who continues" are human work; the agent's value is to prepare things to the point where "only the last step remains".

---

## 10. The second methodological pillar: the fully formal power-series pipeline (rewritten after self-criticism)

> **Why a separate section**: the first draft wrote this as a firefighting story of "fixing three bugs and switching methods". That was wrong. What actually enabled the new numbers was not "fixing bugs" but a **methodology that could stand on its own**: completely transforming the entire PF → mirror map → Yukawa → Möbius chain from "numerical computation" into "algebraic computation". On par with the HAE block prior, it is the project's second methodological pillar.

### 10.1 Crisis: three quagmires of the numerical route

On $X_{18}$, naive numerical implementation (numerically summing the GKZ series in the complex plane) failed repeatedly:

| # | Trap | Consequence |
|---|---|---|
| 1 | $q=0.01\Rightarrow|X|\approx433$, just **outside** the GKZ convergence radius 432 | series diverged, back-substitution error 5× |
| 2 | $\tilde u_0$ omitted the $N_0$ term | systematic mirror-map error |
| 3 | $\tilde\phi=\phi(1+X_1/432)$ mistakenly written with 864 | wrong Yukawa coupling |

Deeper problems: $C_k=(6k)!/(k!(2k)!(3k)!)$ grows extremely fast; $\varpi_0$ still had not converged at $k_{\max}=80$; $q>0\Rightarrow X<0$ requires careful complex branch selection. The agent stopped and reported honestly that it "could not pretend another two rounds of tuning would produce numbers", rather than pushing through.

### 10.2 Turn: rediagnosing a "numerical problem" as a "representation problem"

**Key judgment**: these are not logic errors and should not be attacked by "tuning precision, switching branches". The root cause is **performing numerical summation inside the divergence region**. The correct move is to transport the whole problem into the **formal power-series ring $\mathbb Q[[q_1,q_2]]$** — purely exact symbolic coefficients, no convergence radius, no complex branches, no precision loss. This is of a piece with the HAE block prior: **when representation causes pathology, switch to a well-posed representation**.

### 10.3 Methodological core: a four-step fully algebraic pipeline

Set $w_i=1/X_i$ (`x18_formal.py` / `x18_discover.py`):

1. **Variable substitution**: rewrite the GKZ fundamental period $\varpi_0$ and the mirror-map functions $S_1,S_2$ as formal power series in $w_1,w_2$ with coefficients that are **rational numbers and harmonic numbers** (purely exact).
2. **Fixed-point inversion**: the mirror map $q_1=-w_1e^{S_1/\varpi_0},\ q_2=-w_2e^{-3S_2/\varpi_0}$ is inverted by fixed-point iteration to obtain $w(q)$, replacing numerical root-finding. Nineteen coefficients match CFKMP (6.7) digit by digit, including the third-order $-901120,514680,120420$.
3. **Exact cancellation identities for fractional powers** (derived in this work): under the chain rule all fractional powers $\phi^{1/3}$ in the Yukawa coupling cancel exactly —
   $$(18\psi)^{18}=\frac{1}{w_1^3w_2},\quad \phi^3=\frac{1}{27w_2},\quad \frac{1}{\tilde\phi^3-1}=\frac{27\cdot432^3\,w_1^3w_2}{D},\quad D=(1+432w_1)^3-27\cdot432^3w_1^3w_2 .$$
   This is the mathematical key that makes full algebraization possible.
4. **Two-dimensional Möbius inversion**: solve for the integers $n_{j,k}$ from $y_{111}-9=\sum_{j,k,m\ge1}j^3n_{j,k}q_1^{jm}q_2^{km}$.

### 10.4 Why this is a methodological breakthrough, not merely an "implementation trick"

| Criterion | Numerical route | Formal power-series route |
|---|---|---|
| Convergence | limited by radius 432; diverges at large volume | formal operation; no notion of convergence |
| Complex branches | $X<0$ requires a real negative root; error-prone | does not arise |
| Precision | higher-order Möbius cancellation amplified; needs 80–300 dps | exact rationals + harmonic numbers; no precision loss |
| Verifiability | floating output; integrality checked post hoc | **output is naturally exact integers** |
| Portability | retune branches/steps for each model | same framework ports to any GKZ system |

**Its general value**: any mirror CY described by a GKZ system (the CFKMP series, CICYs, two-parameter models in the Kreuzer–Skarke list) for which the fundamental period and Yukawa coupling have algebraic expressions can use this pipeline to push instanton numbers into literature-blank regions. It is not a model-specific trick but a **general solution to a class of computational problems**.

**Division of labor with the HAE pillar**: the HAE block prior solves collinearity in "**discovering structure from data**" (§3); formal power series solves numerical infeasibility in "**generating data from first principles**" (this section). They correspond respectively to "discovery" and "generation", together forming a complete methodology.

### 10.5 Result: 38 new instanton numbers

The **16 low-order Table 7.1 anchors were reproduced at machine precision $\sim10^{-49}$**. Examples ($j+k=8$): $n_{1,7}=-245\,635\,200$, $n_{4,4}=-2\,953\,943\,334\,360$, $n_{7,1}=746\,807\,207\,168\,880$. **All four validation checks passed**: low-order anchoring $10^{-49}$; $n_{j,0}=540$ preserved; dps 60 vs 120 difference $4.6\times10^{-31}$; $N=14$ vs 18 difference 0; all exact integers. Commit `25fad69`.

**Positioning statement** (continuing the scholar's rule): these are **new enumeration, not a new physical principle** — the geometry and method are known; the value lies in delivering fourfold-validated concrete numbers and a **reproducible, portable pipeline**.

> **The scholar's questioning produced this section**: "Are you sure your computational method is old? Did you fail to write your methodological breakthrough in?" — Yes, the physical framework is old, but this fully algebraic implementation methodology is the methodological contribution of this work; the first draft wrote it too low.

---

## 11. The final questioning — the scholar asks "is this a super breakthrough?", the agent delivers a negative report

**Scholar**: "So are these instanton numbers new, or are they all old and you just changed the method?"

The agent's answer was a clear dichotomy: **the numbers are new (not found in literature tables), the physics is old (all within the known CFKMP framework)**; with an honest boundary added: "literature blank" is based on the checked scope, not an exhaustive proof. Analogy: the hundred-millionth digit of π — nobody has written it down, but the definition already fixes it.

**Scholar's further question**: "Then try to find relationships among these instanton numbers, see if there is an equation that describes them. **If so, that would be a real super-theoretical breakthrough.**"

This carried expectation and a trap — any finite sequence can be "described" by some equation (an interpolating polynomial). The agent used **out-of-sample predictive power** as the sole criterion and systematically tested 73 data points, writing the result in `results2/X18_STRUCTURE_SEARCH.md` (commit `6985c96`) — a **negative report**:

| Candidate law | Result |
|---|---|
| Constant-coefficient linear recurrence | ❌ all 10 sequences fail |
| P-recursive (D-finite fingerprint) | ❌ all fail up to $r=3,d=3$ |
| Asymptotic exponential law | ❌ in-sample rms 0.578, out-of-sample multiplicative error ~8.7×, max 3000× |
| Symmetry $n_{j,k}=n_{k,j}$ | ❌ 64 unequal pairs |
| Sign law $(-1)^{j+k+1}$ | ⚠️ holds for $k\ge3$, exceptions at $k=1,2$, and gives no values |

**The most dangerous illusion was dismantled**: the asymptotic fit gave handsome coefficients $A(j)\approx3.94\approx4$, $B(k)\approx2.00$, suggesting an $\mathrm e^{4j+2k}$ growth law; out-of-sample it collapsed, with adjacent ratios jumping wildly between 33 and 4104 — overfitting, not a law.

**The only strictly valid equation is the definition itself**: $C_{ttt}=\frac4{27}+\sum n_{j,k}\frac{j^3q_1^jq_2^k}{1-q_1^jq_2^k}$, and the instanton numbers are precisely its Möbius-inversion coefficients. Just as "the Fibonacci numbers satisfy $F_{n+2}=F_{n+1}+F_n$", the equation is the definition and constitutes no breakthrough. **Conclusion**: no equation beyond known structure was found.

> **Highlight of the collaboration**: faced with the expectation "if so it's a super breakthrough", the agent did not cater to that expectation but delivered a negative conclusion through rigorous tests. **The ability to say "no" is the most valuable product of this collaborative mechanism.**

---

## 12. Second course correction — the anchoring equation is not unique to HAE

The scholar asked: "Who told you to build a unified composite basis with a numerical basis? Use other equations that can anchor a free basis — surely this trick is not only HAE?"

This question hit the agent's directional error: it had designed "expanding generality" as an alpha numerical-grid estimation, which **downgrades an exact equation to a parameter to be estimated**, discarding the hardest part of the methodology.

**Key realization**: the essence of anchoring a free basis is that an exact equation locks a group of collinear features into a fixed combination, packaged as a composite basis, leaving a single GV integer coefficient to regress. Any equation giving such an exact linear constraint is a legitimate anchor; HAE is only one of them. Special geometry offers at least three:

- **HAE / prepotential** (used originally): locks Li3:uLi2 = $1/(2\pi^3):1/\pi^2$, target $e^{-K}$;
- **Yukawa holomorphy + DVV** (independent of HAE): locks the whole Fourier tower $q^{am}q^{bm}$ into a geometric progression $\dfrac{q_1^a q_2^b}{1-q_1^a q_2^b}$, target $C_{111}$;
- **special-geometry Riemann bilinearity**: the degree-mixed Yukawa component $C_{112}$ (corroboration, same origin as $C_{111}$).

**Measurement (`equation_basis.py`, three channels sharing seed=11, dmax=3, N=600)**:

| Channel | Condition number | Integrality deviation | Verdict |
|---|---|---|---|
| CH1 HAE | 1.485 | $1.2\times10^{-10}$ | recovers 640/10032/72224/288384 |
| CH2 DVV $C_{111}$ | 1.253 | $1.6\times10^{-9}$ | same batch of integers, cross difference $10^{-9}$ |
| CH3 DVV $C_{112}$ | 1.113 | $4.4\times10^{-11}$ | mixed component consistent (corroboration) |
| CH0 free control | $3.8\times10^{16}$ | spurious coefficients $10^{8}$ | resampling jump **184%** |

**Collaborative significance**: the agent once again went astray first (numerical basis), and the scholar pulled it back with one rhetorical question to "anchor with real equations". What came out of the correction was not the empty claim of "wider applicability" but a quantifiable conclusion: **equation anchoring reduces the resampling jump from 184% to $10^{-9}$** — that is the hard evidence that "composite bases mitigate collinearity". Honest boundary: CH3 shares its origin with CH2, so the genuinely independent cross-lock is CH1↔CH2; integrality is still numerical near-integrality, with constructive evidence only in `x18_exact.py`; equation anchoring did not strengthen that dimension.

See `results2/EQUATION_ANCHOR_REPORT.md` for details.

---

## 13. Summary: what exactly was discovered

| Level | Conclusion | Whose contribution |
|---|---|---|
| **New physical principle** | ❌ none | — |
| **New geometry / new invariant theory** | ❌ none | — |
| **New instanton numbers (numeric)** | ✅ 38, outside literature tables, fourfold validated; positioned as "new enumeration" | scholar sets goals and standards + agent executes |
| **Methodological pillar 1: composite-basis anchoring** (incl. HAE block prior) | ✅ exact equations lock collinear features into composite bases; collinear continuous fit → integer recognition; anchoring is not unique to HAE (Yukawa holomorphy / DVV also work; three-channel cross-lock) | agent measures; upgraded under the scholar's "not only HAE?" challenge |
| **Methodological pillar 2: fully formal power-series pipeline** | ✅ entire PF → Yukawa → Möbius chain algebraized; portable to any GKZ system | agent implements; scholar's questioning forces correct recognition |
| **Verification protocol** | ✅ integrality, negative control, extrapolation, symmetry, precision/truncation convergence, out-of-sample criteria | jointly built |
| **Cognitive innovation** | ✅ "inverter is not a discoverer" → "change the problem, not the method" → anchor and extrapolate into blank regions | **scholar-led** |
| **Honesty output** | ✅ three-parameter failure, numerical quagmire, negative relation search all recorded honestly | scholar demands + agent executes |

**The division of labor revealed by this collaboration**:

1. **The scholar is the gatekeeper of meaning**: what counts as discovery, what counts as breakthrough, what was written too low — all these value judgments come from the human. Without the scholar's insistence on "rejecting rediscovery", the project would have stopped at the first phase's self-congratulation; without the "did you write the methodological breakthrough in?" question, the second pillar would remain forever buried in the "fixing bugs" narrative.
2. **The agent is the producer of evidence**: it turns challenges into executable computations and standards into runnable verification. It can honestly report "low orders match / out-of-sample collapsed / no equation found".
3. **The most valuable interaction is mutual negation and mutual correction**: the scholar denied the agent's "rediscovery is success"; the agent denied the scholar's expectation of "maybe there is a super equation"; the scholar in turn corrected the agent's underestimation of its own methodology. The three corrections respectively opened the strategic pivot, the honest ending, and methodological self-recognition.

**In one sentence**: the value of this body of work does not lie in "discovering new physics", but in the fact that **a human scholar and an AI agent, through a sustained challenge–verification loop, produced a batch of rigorously validated new numbers and jointly established a methodology with two pillars (composite-basis anchoring + formal power series), plus a verification protocol that can identify and acknowledge its own boundaries**. Every "not achieved" and "mere rediscovery" is written down honestly — in this collaboration, that is not a failure record but part of the result.

---

## 14. Appendix: file map and reproduction guide

### Code
| File | Role |
|---|---|
| `cy_periods.py` / `symbolic_geometry.py` / `metric_reconstruct.py` | one-parameter Quintic: PF periods, symbolic regression, metric reconstruction |
| `cy_periods2.py` / `symbolic_geometry2.py` / `metric_reconstruct2.py` | two-parameter X₈: 2D PF, HAE block prior, metric and curvature |
| `flux_final.py` / `flux_scan3.py` / `finalize_flux.py` | flux potential, KKLT vacuum scan, validity determination |
| `cy_periods_x18.py` | X₁₈ PF draft (numerical route, with identified bugs, retained as a process record) |
| `x18_formal.py` / `x18_discover.py` | **X₁₈ formal power-series engine and discovery script (final code of the second pillar)** |
| `x18_exact.py` / `x18_symbolic_proof.py` / `verify_levels.py` | Fraction exact engine, symbolic proofs, 8-level verification suite |
| `equation_basis.py` | **equation-anchored composite-basis library: HAE + Yukawa holomorphy/DVV three-channel cross-lock (second correction)** |

### Reports and data
`results/REPORT.md`, `results2/PAPER.md` (JHEP draft), `results2/FLUX_RESULTS.md`, `METHODOLOGY.md` (methodology), `NEW_PHYSICS_STRATEGY.md` (strategy memo), `HANDOFF.md` (handoff), `results2/X18_NEW_INSTANTONS.md` (new numbers), `results2/X18_STRUCTURE_SEARCH.md` (negative report), `results2/EQUATION_ANCHOR_REPORT.md` (equation-anchoring redundancy), `GENERALIZATION_BOUNDARY.md` (generalization boundaries, including the overturned old decision table); data `results/*.json`, `results2/*.json`; figures `results/*.png`, `results2/*.png`.

### git commit history
```
b47ab1d  Add full discovery journey document
6985c96  Add honest negative report on searching for a closed-form equation
25fad69  Discover 38 new X18 instanton numbers (j+k=8..11), 4-fold validation
7e3c4a4  Add handoff document with strategic pivot and next steps
724f654  Complete CY moduli symbolic reconstruction: single/dual-parameter, flux vacua, methodology
```
The zip `cy-symbolic-reconstruction.zip` contains all files and `.git` history and can be unpacked and pushed directly.

### Reproduction commands
```bash
cd /workspace
python3.11 x18_formal.py              # mirror inversion + Yukawa + instanton self-check (~1.4 s)
python3.11 x18_discover.py 11         # push to j+k<=11 and run four-fold validation (new numbers)
python3.11 flux_scan3.py              # KKLT vacuum scan
python3.11 verify_levels.py           # full 8-level verification suite
python3.11 equation_basis.py          # three-channel equation-anchoring cross-lock + free control
```

---

*This document was written collaboratively by a human scholar and an AI agent; all facts and numbers have been checked one by one against the `/workspace` deliverables, and the scholar's key questions are quoted verbatim. Section 10 is a self-critical rewrite prompted by the scholar's questioning.*
