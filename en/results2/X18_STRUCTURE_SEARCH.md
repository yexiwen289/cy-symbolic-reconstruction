# Relation search for the instanton numbers of $X_{18}(1,1,1,6,9)$: an honest negative report

> **Update (2026-11-30)**: the negative conclusion is unchanged after extending the data to **92 new numbers** (`8≤j+k≤15`); no out-of-sample P-recursive recurrence was found. Magnitude-only rigorous upper bounds now reach `j+k≤25` (`X18_MAGNITUDE_BOUNDS.md`), but they are majorant bounds, not new equations.

## Question and conclusion

Question: is there an equation describing this batch of new instanton numbers $n_{j,k}$ ($8\le j+k\le11$)? If so, would it be a major theoretical breakthrough?

**Conclusion (stated up front): no new equation beyond known structures was found.**

Strictly speaking, "there exists an equation" holds trivially — these numbers **are** the Möbius inversion coefficients of the Lambert expansion of the Yukawa coupling. That is a definition, not a discovery. All the "independent patterns" I additionally searched for fail the out-of-sample prediction test. This is not a capability problem but an information-theoretic limitation: the numbers are completely determined by the known geometry, and the pattern is the generating rule itself.

---

## 1. The only strictly valid "equation" — but it is a definition

$$C_{ttt}(q_1,q_2)=\frac{4}{27}+\sum_{j,k\ge0} n_{j,k}\,\frac{j^3\,q_1^jq_2^k}{1-q_1^jq_2^k}$$

I verified: the Yukawa coefficients computed directly by the engine equal $j^3 n_{j,k}$ term by term (maximum relative error $2.3\times10^{-4}$ for cross terms, from higher-order truncation). The instanton numbers $n_{j,k}$ are precisely the integers obtained from this expansion via two-dimensional Möbius inversion.

> This is like "the Fibonacci sequence satisfies $F_{n+2}=F_{n+1}+F_n$" — the equation is the definition and does not constitute a breakthrough.

---

## 2. Candidate patterns searched and rejected

Criterion: **out-of-sample predictive power** (fit at low order → predict at high order). Any finite sequence can be fitted perfectly by an interpolating polynomial; that does not count as a pattern.

| Candidate pattern | In-sample | Out-of-sample | Verdict |
|---|---|---|---|
| Constant-coefficient linear recurrence $a_{n}=\sum c_i a_{n-i}$ | — | all 10 sequences failed | ❌ |
| P-recursive (polynomial-coefficient recurrence, D-finite fingerprint) | — | all failed for $r\le3,d\le3$ | ❌ |
| Asymptotic exponential law $\ln\lvert n\rvert\approx Aj+Bk+C\ln j+D\ln k+E$ | rms 0.578 | multiplicative error $\mathrm e^{2.16}\approx8.7$, maximum $\mathrm e^{7.99}\approx3000$ | ❌ no predictive power |
| Symmetry $n_{j,k}=n_{k,j}$ | 5 equal pairs | 64 unequal pairs | ❌ |
| Sign law $(-1)^{j+k+1}$ | strictly holds for $k\ge3$ | exceptions at $k=1,2$ | ⚠️ partially holds, and gives no values |

**The seductive illusion of the asymptotic fit**: $A(j)\approx3.94\approx4$ and $B(k)\approx2.00$ look very "clean", easily leading one to believe a growth law of the form $\mathrm e^{4j+2k}$ had been discovered. But it collapses as soon as it is tested out of sample — the adjacent ratio $\lvert n_{j+1,k}\rvert/\lvert n_{j,k}\rvert$ is completely unstable (e.g., the $k=3$ column jumps erratically between 33 and 4104), showing that these "clean coefficients" are an overfitting artifact, not a genuine pattern.

---

## 3. Why this is not a "major theoretical breakthrough"

1. **Information conservation**: these numbers are generated completely and deterministically by the PF/GKZ system + Yukawa structure of $X_{18}$. Any valid equation must be a corollary of this structure — and this structure is precisely the tool used to compute them, not a new discovery.
2. **Criterion for a genuine breakthrough**: find a relation that is **independent of the generating rule, simpler, and equipped with out-of-sample predictive power**. All the tests above failed.
3. **What partially holds is not new**: the sign alternation $(-1)^{j+k+1}$ reflects the conifold phase, a known property of enumerative geometry; $n_{j,0}=540$ for all $j$ comes from $SL(2,\mathbb Z)$, already explicitly stated in CFKMP 1994 §7.2 and related to the Eisenstein series $E_2$.

---

## 4. Honest positioning

- The value of this batch of numbers lies in **concrete values + a reproducible pipeline**, not in revealing a new equation.
- The user's earlier core judgment is further supported: this is an "inversion machine", output = input. Searching for patterns can only recover the generating rule itself.
- To genuinely look for new structure, the direction is not curve fitting on this batch of numbers, but **investigating whether the Yukawa coupling that generates them satisfies unknown modular-form/Jacobi-form identities** — but that requires new theoretical input (such as connections to K3 fibrations and Noether–Lefschetz numbers), not something "fitted" from finite data.

---

*Data: `x18_new_instantons.json` (38 new numbers) + CFKMP II Table 7.1 (low-order anchors). The test scripts were ad-hoc diagnostic scripts; the conclusions are fixed in this report.*
