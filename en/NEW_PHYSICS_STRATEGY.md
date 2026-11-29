# From "Inversion Machine" to "Discovery Machine": Strategic Memo on New Instanton Numbers

**Date**: 2026-11-28　**Trigger**: critical review of the methodology (information-conservation argument)

---

## 0. Accepted Conclusion

> Under the premise of "only self-generated PF/GKZ data," symbolic regression is an **inversion machine**, not a **discovery machine**: there is a deterministic bijection between the instanton numbers and the PF data (Möbius inversion is invertible), so output = input. The Quintic and $X_8$ are open-book exams; converging to the known formulas is a mathematical necessity, not a method failure.

I fully accept this conclusion and reposition the project accordingly.

## 1. Retrospective on the Three-Parameter "Failure" (Verified)

The three-parameter attempt used the **three-modulus CICY of HKTY94 (hep-th/9406055) §5(v)**:

$$
\left(\begin{matrix}\mathbb P^3\\ \mathbb P^1\\ \mathbb P^1\end{matrix}\Big\|\,
\begin{matrix}3&1\\0&2\\0&2\end{matrix}\right)^{9}_{-48},\qquad h^{1,1}=3,\ \chi=-48 .
$$

The literature table covers $d_1+d_2+d_3\le6$, with the symmetry $n_{d_1,d_2,d_3}=n_{d_1,d_3,d_2}$, and **no closed-form formula**.

Conclusion: the low-order instanton numbers of this model **are in the literature**. So this "failure" is the same category as the Quintic — another open-book exam, independent of the number of parameters. The genuine technical difficulty is combinatorial explosion + insufficient precision, but even if it ran through it would still only be a rediscovery.

## 2. The Only Viable Pivot: Switch to Problems "Not Fully Computed in the Literature"

### Candidate A (preferred): $X_{18}(1,1,1,6,9)$ — CFKMP II

- **Geometry**: two parameters; the PF system, mirror map, and monodromy group $Sp(6,\mathbb Z)$ are all given in hep-th/9403187, from 1994.
- **Literature boundary is solid**: Table 7.1 (genus-0) and 7.2 (genus-1) only go up to $j+k\le7$, and have **not been systematically advanced for 30 years**. A search found no higher-order tables.
- **Perfect low-order anchors**: $n_{j0}=540$ for all $j$; there is an $SL(2,\mathbb Z)$ symmetry; negative instanton numbers are present ($-17064,-574560,\dots$), making it genuine two-parameter enumerative geometry.
- **Discoverable objects**: all genus-0 cross-instanton numbers $n_{jk}$ with $j+k\ge8$ — a true gap in the literature.
- **Pipeline adaptation**: the existing two-parameter HAE framework of `cy_periods2.py` can be migrated directly; only the PF coefficients and the classical Yukawa term need replacing ($y^0=(9,3,1,0)$ under the $q_2=0$ restriction; the full tensor must be re-derived from CFKMP II).

### Candidate B: three-modulus CICY (HKTY94 §5v)

- Everything with $d_1+d_2+d_3\ge7$ is blank, with a $d_2\leftrightarrow d_3$ symmetry for filtering.
- Risk: three-parameter combinatorial explosion + precision — exactly where the last failure occurred. Recommend attacking only after A succeeds.

### Candidate C: bicubic $\mathbb P^2\times\mathbb P^2[3,3]$

- Two parameters, strong symmetry; Framel–Klemm et al. have some higher-order data; need to first check which regions are blank.

## 3. Three Hard Constraints Against "Pseudo-Discovery" (Execution Checklist)

1. **Digit-by-digit low-order matching**: $j+k\le7$ must match CFKMP II Table 7.1 digit by digit, with error of order $10^{-8}$. If it does not match, all higher-order results are void.
2. **Precision-convergence test**: double the dps (e.g., 200→400) and check whether the $j+k\ge8$ numbers remain stable. Higher-order Möbius inversion is extremely sensitive to phase cancellation — this is the engineering crux.
3. **Symmetry + integrality double filter**: continuation of $n_{j0}=540$, the $SL(2,\mathbb Z)$ constraint, and integrality must hold simultaneously to count as a candidate.

## 4. Positioning Statement

Matching the literature at low order = validation; extrapolating beyond the literature at high order = new computation (new enumeration), not a new physical principle. Stated this way, credibility is actually highest — "anchoring + extrapolation" is far more solid than "discovery from scratch." This is exactly where the four gates of methodology paper §6.2 come into play.

## 5. Next Steps

- If the user confirms, take Candidate A as the first target, port the pipeline, first reproduce $j+k\le7$ of Table 7.1, then push to $j+k=8,9,10$.
- Expected output: a table of genus-0 instanton numbers $n_{jk}$ for $8\le j+k\le N$ of $X_{18}(1,1,1,6,9)$, plus a precision-convergence report.
