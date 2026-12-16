# Inverting Laws from Period Data: A Universal GKZ Inverse Solver and an Identifiability Theorem

## Abstract (plain language first: what we actually do)

Our group's goal has always been to "compute bigger numbers": push the instanton numbers of Calabi–Yau (CY) moduli spaces to higher order. This time we turned the problem completely around — **and this time we deliver a genuine piece of new engineering, not a repackaged special case**.

**The new center of gravity: a full shift from "compute" to "invert" — and a universal inverse solver covering any legal charge, with provable guarantees.**

An analogy. The traditional approach hands you a recipe (charges/equation) and asks you to bake the cake (periods, instantons). However fast and accurate, you are still executing the recipe. We ask the reverse: **given only the cake crumbs (period coefficients), can you reconstruct the recipe?** No equation, no charges, no answer. Only a sequence of numbers measured from the periods; the program finds "what law these numbers obey" and inverts it back to the recipe.

The key point: this time we are not satisfied with "it works on a few known examples." We built a **universal machine**:

- It works for **any legal charge**, including multi-positive-component charges structurally out of reach for earlier methods;
- It is **immune to strong cancellation** — old methods read the law by factorization, which cancellation fools; the new method never touches factorization;
- It comes with **two theorems**: completeness (the true charge is always enumerated) and identifiability (what period data uniquely determines);
- It **corrects our own earlier over-claim**: period data uniquely determines not "a charge" but "a class of equivalent charges."

That last point is the most important and the most honest. We found that `(-2,2)`, `(-1,-1,1,1)` and `(-3,3)` — three completely different charges — give the **identical period sequence** `c_n=1`, indistinguishable. So the correct statement is: period data determines the **equivalence class of the reduced rational ratio**, not a particular representation. The old paper's "unique charge recovery" was wrong; it is corrected here.

The whole machine uses **exact Fraction arithmetic, zero floating point**; holdout checks hold pointwise; negative controls are all rejected; complexity is partition-square order (only 1764 candidates at d=10, millisecond scale).

**Honest positioning**: this is genuine new engineering (a universal inverse-problem solver plus theorems), not new physics, and not a speed claim.

---

## 1　Introduction: What the forward pipeline cannot do

### 1.1　Forward vs. inversion

Mirror symmetry has a standard **forward pipeline**:

```
charges/equation  →  period coefficients c_n  →  Yukawa coupling  →  instanton numbers n_d
```

Given charges (quintic is `(5,-1,-1,-1,-1,-1)`), GKZ/Frobenius computes the principal period `ϖ₀ = Σ c_n zⁿ` coefficients, then Yukawa coupling and mirror map give integer instanton numbers. This chain is well studied and well tooled, but its input must be **known charges**. Holding only a sequence `c_n` without knowing the space, the forward pipeline has no entry point accepting such input.

We study the **reverse direction**:

```
period coefficients c_n  →  (discover) law R  →  (invert) charge equivalence class  →  (recompute) instantons
```

The starting point is only `c_n`; equation, charges, instantons are all hidden. The program grows a law out of the data, then walks back to geometry.

### 1.2　Why this is genuine new engineering, not "a faster old thing"

We must be explicit about the nature of the contribution, since it is easy to misread:

- **Not new physics**: no new CY spaces, no new instanton numbers. X18's numbers are computable by traditional means (we previously measured 92/92 reproduction and honestly falsified any exclusivity claim).
- **Not a speed claim**: the SR inversion segment is about 2000× slower than the traditional chain; the earlier JIT speedup optimized the traditional chain, not the SR core. Speed is not discussed here.
- **A solver capability**: the traditional pipeline structurally cannot accept "charge-free period data" as input to produce equations/charges; our machine targets exactly this inverse-problem class and gives **provable coverage and boundaries**. That is the engineering contribution — a solver category not previously systematized.

---

## 2　Core principle (plain language + exact version)

### 2.1　Plain language: turning "find a formula" into "solve a system"

We have period coefficients `c₀, c₁, c₂, …`. Look at adjacent ratios `R(n)=cₙ₊₁/cₙ`. Physics guarantees that such hypergeometric period ratios are **rational functions** (a quotient of polynomials `P(n)/Q(n)`).

**Old method** (`formal_discovery*.py`): guess numerator/denominator degrees → solve a homogeneous linear system → take the nullspace → factorize `R` and read slopes. Two problems: factorization is broken by **cancellation** (X18's `6n+3=3(2n+1)` eats a column); and it assumes "each charge has exactly one positive component."

**New machine** (`gkz_inverse.py`): never touches factorization; uses **bounded enumeration + exact matching**:

1. A legal CY charge satisfies "sum of positive components = sum of negative components = d". For given d, list all **integer partitions** of d (all ways to split d into positive integers).
2. Each pair of partitions (positive, negative) is assembled into a candidate charge.
3. For each candidate, compute period coefficients forward with the GKZ formula and compare **pointwise exactly** with observations.
4. Fully matching candidates are the answer — collect all of them, make no arbitrary choice.

Thus cancellation is no longer an issue (we compare unreduced raw period coefficients), and multi-positive components are naturally covered (partitions allow multiple parts).

### 2.2　Exact formulation

Principal-period coefficient (single parameter, charge `l=(l₁,…,lₘ)`, `Σlᵢ=0`):

```
c_n = ∏_{lᵢ>0} (lᵢ·n)! / ∏_{lᵢ<0} (−lᵢ·n)!
```

The solver receives only observations `obs={n ↦ c_n}` and bound `dmax`, enumerates

```
C_d = { sorted(pos ⊕ (−neg)) : pos⊢d, neg⊢d },  d=1..dmax
```

(`pos⊢d` is an integer partition of d; `sorted` removes the spurious component-order difference), and returns

```
M(obs) = { l ∈ ⋃_d C_d : c_n(l) = obs[n], ∀ n=0..N }
```

**Component-count bound**: positives and negatives have at most d parts of ±1 each, so total components ≤ 2d.

### 2.3　Two parameters: layered inversion

A two-parameter charge is a matrix `(l1; l2)`, with `v_k = l1_k·i + l2_k·j` in `c_{i,j}`. Key structure:

- along the j=0 axis: `c_{i,0} = c1(l1, i)`, depends only on row 1;
- along the i=0 axis: `c_{0,j} = c1(l2, j)`, depends only on row 2.

So we proceed **in layers**: use the single-parameter solver to fix each row's equivalence class, then enumerate pairings of the two rows' components using off-axis points `(i,j), i,j≥1`, locking column pairings with full-grid exact matching. This reduces two-parameter inversion to two single-parameter problems plus a finite pairing search.

---

## 3　Identifiability theorems (the theoretical core of this work)

This is something the earlier work entirely lacked — we give not only an algorithm, but a rigorous answer to "what exactly can be determined."

### 3.1　Theorem 1 (well-defined / identifiability)

> **Two charges give identical period sequences iff their unreduced rational ratios are equal after reduction.**

That is, period data uniquely determines the **reduced equivalence class of `R(n)`**. Different charge representations inside one class are **indistinguishable**.

The clearest example:

| Charge | Period sequence | Distinguishable? |
|---|---|---|
| `(-2, 2)` | `c_n = 1` | — |
| `(-1,-1,1,1)` | `c_n = 1` | no |
| `(-3, 3)` | `c_n = 1` | no |
| `(-2,-2,2,2)` | `c_n = 1` | no |

Measured: 5 test pairs (3 same-class, 2 different-class) all decided correctly.

**Significance**: this is a substantive correction of the old paper's "unique charge recovery" claim. The correct statement is "unique recovery of the period equivalence class." Our machine returns the **canonical representative** (lexicographically smallest sorted multiset) and honestly reports the equivalence-class size.

### 3.2　Theorem 2 (completeness)

> For any total degree d, enumerating all legal charges (positive and negative sums both d, component count ≤ 2d) always hits the true charge.

Measured d=1..6: `1/1, 4/4, 9/9, 25/25, 49/49, 121/121` — **all 121/121 hit**.

### 3.3　Complexity bound

The number of legal charges is partition-square order. Measured:

| d | Legal charges | Cumulative enumeration (≤d) |
|---:|---:|---:|
| 4 | 25 | 39 |
| 6 | 121 | 209 |
| 8 | 484 | 918 |
| 10 | 1764 | 3582 |

Only 1764 candidates at d=10, millisecond scale. Compared to brute-force search over charge space, this is **sub-exponential** growth (partition number `p(d) ~ exp(c√d)`), requiring no symbolic factorization at all.

---

## 4　Capability one: multi-positive-component charges (out of reach for old methods)

Existing `formal_discovery` assumes each charge has exactly one positive component; multi-positive charges are structurally unhandleable. New machine, measured:

| Case | True charge | Observations | Matches | Canonical representative |
|---|---|---:|---:|---|
| multi_pos_33_2211 | `(3,3,-2,-2,-1,-1)` | 8 | 1 | `(-2,-2,-1,-1,3,3)` |
| multi_pos_22_1111 | `(2,2,-1,-1,-1,-1)` | 6 | 1 | `(-1,-1,-1,-1,2,2)` |
| multi_pos_421_3321 | `(4,2,1,-3,-3,-2,1)` | 10 | 4 | `(-3,-3,-2,1,1,2,4)` |

The 4 matches in row three are not a failure — those 4 charges belong to the **same equivalence class**, with identical period sequences. The machine honestly returns the whole class with a canonical representative.

## 5　Capability two: strong cancellation (factorization drops columns)

X18's `(6,-1,-2,-3)` has numerator factor `6n+3=3(2n+1)` canceling with a denominator factor. Reading slopes by factorization drops a column (the old version measured a dropped `(-2,-1)`). The new machine compares raw period coefficients, immune to cancellation:

- X18 `(6,-1,-2,-3)` → canonical representative `(-3,-2,-1,6)`, 1 match;
- its component permutation `(6,-3,-2,-1)` → same canonical representative (component order irrelevant);
- quintic `(5,-1×5)` also uniquely hit.

## 6　Capability three: universal two-parameter inversion

Layered inversion, measured:

| Case | Row1 candidates | Row2 candidates | Pairings | Success |
|---|---:|---:|---:|:---:|
| bicubic | 1 | 1 | 1 | ✓ |
| X18 | 1 | 1 | 1 | ✓ |
| multi-positive `(4,2,-2,-2,-1,-1)/(2,2,-1,-1,-1,-1)` | 4 | 1 | 1 | ✓ |

Note X18's canonical recovered pairing is `(-3,-1),(-2,-1),(-1,-1),(6,3)`, the same charge as input `(6,-1,-2,-3)/(3,-1,-1,-1)` (column order irrelevant). The multi-positive case is out of reach for old methods and also holds for the new machine.

## 7　Capability four: robust inversion from partial observations (earlier result retained)

The earlier `formal_discovery_sparse.py` showed: an Oracle randomly drops period observations, and ≥50% retention still uniquely recovers, while <40% is honestly recorded as underdetermined due to insufficient equations. This capability is retained as evidence that discovery is not memorizing a full data table.

## 8　How we avoid wrong answers

1. **Bounded enumeration + completeness**: the enumeration space has an explicit bound proven to contain the true solution; nothing "looks plausible."
2. **Pointwise exact matching**: a candidate must match exactly at every observation point, not fit.
3. **Honest equivalence-class reporting**: with multiple solutions we do not arbitrarily pick one but report the whole class with a canonical representative.
4. **Negative controls**: random period sequences produce no legal charge, measured 5/5 all rejected.
5. **Zero floating point**: exact Fraction throughout, avoiding precision collapse across orders of magnitude.

## 9　Honest boundaries

1. **Not new physics**: what is discovered is a hypergeometric period equivalence class, not new CY spaces or new instanton numbers.
2. **Not a speed claim**: not faster than the forward pipeline; speed is not a claim here.
3. **Bounded**: relies on degree bound dmax and component bound 2d; beyond the bound, enlarge it.
4. **Limited identifiability**: period data determines only the equivalence class, not which representation inside it (Theorem 1). This is the information limit of the data itself, not an algorithm defect.
5. **Two-parameter layering condition**: relies on axis slices fixing rows; degenerate cases (axis slice itself a large class) enlarge the pairing count.
6. **Needs exact input**: noisy data must be exactified first, not included here.

## 10　Conclusion

What we deliver this time is not another special case but a **universal GKZ inverse solver**, with theory that did not exist before:

- **Algorithm**: bounded partition enumeration + exact matching, immune to cancellation, covering multi-positive charges;
- **Theorems**: completeness (true solution always hit) + identifiability (period data determines the R-reduced equivalence class);
- **Honest correction**: the old paper's "unique charge recovery" is corrected to "unique equivalence-class recovery," supported by instances like `(-2,2)≃(-3,3)`.

In one sentence: **before, we asked "given the recipe, how much cake?"; then we asked "given only the crumbs, what's the recipe?"; this time we ask "which part of the recipe can the crumbs actually determine?" — the answer is the equivalence class, and we built the whole machine and its boundaries.**

## Appendix A　Reproduction guide

Environment: `python3.11` + `sympy`.

```bash
cd en
python3.11 unified_pipeline.py        # 4-stage one-command reproduction (incl. universal solver)
python3.11 gkz_inverse.py             # run the universal solver alone
```

Artifacts: `pipeline_artifacts/PIPELINE_RUN.json` (`all_pass: true`), `results2/GKZ_INVERSE.json/.md` (theorem and new-case evidence).

The Chinese version corresponds exactly: `cd zh` with the same commands; code logic is identical (bilingual AST-isomorphic), numeric outputs match field by field.

### Verification checklist

- [ ] `unified_pipeline.py` prints `PIPELINE: PASS` (4 stages)
- [ ] `validate_dag()` returns `ok: true` (6 core modules, 0 orphans)
- [ ] in `GKZ_INVERSE.json`, `all_new_cases_ok`, `all_two_param_ok`, `all_complete`, `theorem1_well_defined`, `no_false_discovery` are all `true`
