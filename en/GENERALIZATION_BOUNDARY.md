# Generalization Boundaries of the HAE-SR Methodology

> **🆕 Latest focus (2026-12)**: this file discusses sampling-domain anchoring boundaries. The narrative center has moved to **coefficient-domain anchored solving** (`sr_coefficient_solver.py`) — SR upgraded from "replay: target built from known n, fitted back" to "solver: output instantons end-to-end by solving A n = c from pure-GKZ y111 coefficients", 92/92 exact. Role division in paper §2: coefficient solver = engine, sampling SR = diagnostics, formal power series = generator. Mathematically equivalent to Möbius inversion; contribution is methodological repositioning, not new physics. Academic corroboration completed: pure-Fraction `sr_exact_solver.py` gives constructive integrality (120/120 denominator 1), seven-level `sr_formal_verification.py` all PASS. See `results2/SR_FORMAL_VERIFICATION.md`.

> **⚠️ Direction correction (historical, upgrade 2)**: the "three-tier decision table without HAE" below is an **overturned old route** — it assumed abandoning HAE and replacing it with numerically estimated ratios. The scholar corrected this: the equations that can anchor a free basis are **not limited to HAE**. The correct direction is to keep HAE and add **other anchoring equations** (Yukawa holomorphy / DVV, special-geometry bilinearity) as composite-basis redundancy, expanding generality; a fitted numerical ratio must not replace an exact equation.
> The new route has been implemented and measured: **`equation_basis.py` + `results2/EQUATION_ANCHOR_REPORT.md`**.
> Measured conclusion: three independent equation channels cross-lock the same batch of integers (relative difference $10^{-9}$); the free control has condition number $3.82\times10^{16}$ and a rank-aligned maximum relative coefficient jump of 2.00 under resampling. The old table below is retained only as a historical record.

---

# [OLD · OVERTURNED] Generalization boundaries of HAE-SR after dropping HAE: Step 1 decision table

> Status: **STEP 1 ONLY (decision, not demonstrated)**. Proceed to Steps 2–5 code only after confirmation.
> Principle: decide before demonstrating; do not presuppose "broad generalization". Anything not measured in this round is marked `pending Step 2–4 measurement`; fabricated PASS is forbidden.

---

## 0. Reference baseline (current measured anchors of HAE-SR)

| Dimension | HAE-SR measured value | Source |
|---|---|---|
| Training R² | ≈ 1 | L6 |
| Out-of-sample extrapolation degradation | 5.60×10⁶× (HAD 1.09e-11 vs free basis 6.11e-5) | L3 |
| Instanton coefficient integrality deviation | max 1.8×10⁻¹⁸ | L1 (native mpmath precision) |
| Constructive integrality evidence | `Fraction` denominator == 1, 66/66 | L1 / x18_exact.py |
| Magnitude of free-basis spurious coefficients | 8.8×10⁷ | results2/negative_control.json |
| Free-basis decoy features | selected | L6 |
| Coefficient jump under resampling | HAD 0; free basis jumps (criterion c4) | L6 |
| Design-matrix condition number | 10⁶–10⁸ given by the user's framework; **cond not directly measured in this L6 suite** | pending Step 4 |

**Key distinction**: "eliminating collinearity" in HAE-SR refers only to the **regression design-matrix level** — several nearly collinear columns (Li₃ / uLi₂ / Li₁) within a block are merged into **one column** `HAE[a,b]`, so OMP only needs to recover the scalar $n$. It is not complete decorrelation in the numerical sense.

---

## 1. Step 1 three-tier decision table

| Dimension | Tier 1: same special geometry, HAE ratio unknown | Tier 2: non-special geometry, with symmetry/conservation/index lattice | Tier 3: no prior at all, pure SR |
|---|---|---|---|
| **Input type** | $e^{-K}$ derived from the same PF/GKZ family as X8/X18; block structure known, ratios unknown | Non-CICY models; known symmetry orbits / conservation laws / period index lattice | Same $e^{-K}$ samples; no blocks, no symmetry, no lattice |
| **Replacement prior** | estimate a **single global** ratio parameter $\alpha$ from data ($\Phi=n\cdot[\mathrm{Li}_3+\alpha\cdot u\mathrm{Li}_2]$) | symmetry-orbit packing (symmetric partners share a coefficient), index-lattice contraction of candidates | none |
| **Collinearity status** | **mitigated but conditional**: still one column per block at OMP stage → mitigated; Li₃/Li₂ separated at the $\alpha$-estimation stage → near-collinear regression. If $\alpha$ is free per block → **degenerate regression** | **mitigated, not eliminated**: orbit binding reduces degrees of freedom and condition number, but intra-block Li₃~Li₂ collinearity remains (no exact ratio lock) | **regresses**: intra-block Li₃~Li₂~Li₁ nearly collinear; OMP selects decoys |
| **Strength of integrality evidence** | **numerical near-integrality** \|n−round(n)\|<tol, tol must be relaxed to account for $\alpha$ estimation error; **no** Fraction denominator = 1 | **empirical near-integrality (weaker)**: symmetry only constrains coefficient equality, not integrality; no constructive evidence | **none**: spurious coefficients 10⁴–10⁸, far from integers |
| **Verification protocol changes** | L1 downgraded (constructive → numerical) + **new** $\alpha$ cross-sampling stability check; L6 criteria must be reset (non-integer baseline changed); L2/L3/L5 retained | L1 further downgraded; L2 → `NOT_IMPLEMENTED` if no literature anchors; **L4 promoted to core** (symmetry is the prior); **new** orbit-decomposition correctness check | only L0/L6 can run, and **L6 is itself the pathological evidence**; L1/L2/L3/L5 lose their structural basis |
| **Verdict** | **conditionally generalizable** | **conditionally generalizable (high per-model cost)** | **not generalizable — this is the counterexample itself** |

---

## 2. Tier-by-tier reasoning

### Tier 1: conditionally generalizable, but only with a globally shared $\alpha$

Core algebraic fact: $\Phi_{\text{block}} = n\cdot[\mathrm{Li}_3 + \alpha\cdot u\mathrm{Li}_2]$. The observable determines only the combination of $n$ and $n\alpha$.

- **If $\alpha$ is free per block**: each block has only a few effective samples, so $n$ and $\alpha$ are **degenerate and inseparable** → not runnable.
- **If $\alpha$ is globally shared** (one $\alpha$ for all blocks): treat it as a low-dimensional hyperparameter for grid/joint estimation → **runnable**.
- **Do not secretly keep HAE**: $\alpha$ must be estimated from data (random/grid initial value); substituting $1/(2\pi)$ as known is forbidden. Using $1/(2\pi)$ as ground truth **at evaluation time** to score the estimate is allowed — that is grading, not substitution.
- **Why integrality is downgraded**: $n$ carries $\alpha$ estimation error, so only \|n−round(n)\|<tol can be given, with tol amplified by the $\alpha$ error; the constructive evidence of Fraction denominator = 1 is lost (hard constraint 4).
- **Collinearity verdict**: the OMP regression stage remains one column per block → "mitigated"; but the $\alpha$-estimation stage has Li₃/Li₂ as separate near-collinear columns → "regressed". Cannot be described uniformly as eliminated.

### Tier 2: conditionally generalizable, at the cost of per-model derivation

- Symmetry binds partner features into shared coefficients → fewer columns, lower condition number → **mitigated**.
- But if the bound features are not themselves near-collinear, binding merely adds a constraint and does not eliminate collinearity; intra-block Li₃~Li₂ collinearity **remains** (no exact HAE ratio).
- Composite bases **can be derived per model**, but orbit structures / index lattices differ → **manual per-model work**, not automatic porting.
- Symmetry constrains "coefficients are equal" ≠ "coefficients are integers" → weaker integrality, no constructive evidence.

### Tier 3: not generalizable, and this is the counterexample itself

- Removing all priors returns to the pathological scenario HAE-SR was designed to solve.
- Expected: condition number 10⁶–10⁸, OMP picks arbitrary columns/decoys, spurious coefficients 10⁴–10⁸, violent jumps under resampling.
- **Forbidden** to package this negative control as generalization success (forbidden zone 2).

---

## 3. Conditions a replacement prior must satisfy (to approach HAE-SR strength)

To approach constructive integrality strength, a replacement prior must simultaneously satisfy:

1. **Exact**: the ratio/constraint is a rational or exact algebraic relation, not a fitted approximation;
2. **Discrete**: reduces continuous coefficient identification to integer/lattice identification (HAE's "the only unknown is an integer");
3. **Verifiable**: can provide evidence independent of the regression (e.g. Fraction denominator = 1, conservation-law residual, symmetry residual).

Missing any one → integrality falls back to numerical near-integrality, and verification strength drops accordingly.

---

## 4. Declaration of items pending measurement (to be completed in Steps 2–4)

| Item | Current status | To be done by |
|---|---|---|
| Tier 1 data-estimated $\alpha$ value and deviation from $1/(2\pi)$ | not measured | Step 2 |
| Tier 1 no-HAE integer coefficients vs HAE version, digit-by-digit | not measured | Step 2 |
| Tier 2 condition number, recovery quality, whether per-model derivation is needed | not measured | Step 3 |
| Tier 3 condition number 10⁶–10⁸, spurious coefficients, jump rate, decoys | qualitative only (negative_control.json), cond not measured | Step 4 |

## 5. Compliance declaration

- "Mitigated" is used throughout for symmetry / data-estimated priors; "eliminated" is reserved for the **design-matrix-level single-column packing** of the original HAE, with qualification.
- No claim of generalization to free regression is made for Tiers 1/2; Tier 3 is explicitly the counterexample.
- $\alpha$ is explicitly marked as data-estimated and $1/(2\pi)$ must not be substituted; evaluation ground truth is scoring, not substitution.
- Integrality evidence is distinguished as "constructive (Fraction denominator = 1)" vs "numerical near-integrality (\|n−round(n)\|<tol)".
- All unmeasured items are marked "pending Step 2–4 measurement"; no fabricated PASS.
- Tiers 1–3 Steps 2–4 will share the same sampling set and truncation order (seed=11, dmax=3, N=600) for fairness.
