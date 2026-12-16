# Inverting Laws from Period Data: The Formal-Discovery Capability of Constraint-Based Symbolic Regression

## Abstract (plain language first: what we actually do)

Our earlier group work had one goal: compute bigger numbers — push the instanton numbers of Calabi–Yau (CY) moduli spaces to higher order. This time we turned the problem completely around.

**The new center of gravity is no longer "compute numbers" but "discover forms."**

An analogy. The traditional approach hands you a recipe (equation / charges) and asks you to bake the cake (instanton numbers). However fast and accurate you are, you are still just executing the recipe. We ask the opposite question: **given only the cake crumbs (period coefficients), can you reconstruct the recipe itself?** We do not tell you the equation, the charges, or the answer (instanton numbers). We give you only a sequence of numbers measured from the periods, and let our program figure out "what law these numbers obey" and then invert that law back to "whose recipe this is."

The traditional pipeline structurally cannot do this. It is **forward**: equation first, then periods, then instantons — a one-way assembly line. You give it a recipe, it gives you a cake; you cannot hand it a cake and ask "what's the recipe?" We work on the **inverse problem**: infer the cause from the result.

We show that constraint-based symbolic regression with exact arithmetic can blind-invert, from pure period coefficients:

1. the single-parameter **rational law** `R(n)=P(n)/Q(n)`, hence the degree, weights and charges;
2. the **entire two-parameter charge matrix** (including X18's `(6,-1,-2,-3)/(3,-1,-1,-1)`);
3. and even when period data is **randomly half-missing**, unique inversion — without memorizing a data table.

All of this holds pointwise exactly on **holdout sets** (not interpolation — genuine prediction), **negative controls** are all rejected (random/shuffled data produce no clean equation), and everything uses **exact Fraction arithmetic, zero floating point**.

We must be honest: this is **not new physics**. We found no new CY space, no new instanton numbers, and we are not faster than traditional methods. What we obtained is a **capability** — an "invert laws from data" capability that the forward pipeline cannot do in principle. This paper is about that capability, its principle, and its boundaries.

---

## 1　Introduction: What the forward pipeline cannot do

### 1.1　Forward vs. inversion

Mirror symmetry has a standard **forward pipeline**:

```
charges/equation  →  period coefficients c_n  →  Yukawa coupling  →  instanton numbers n_d
```

Given the charges of a CY hypersurface (quintic is `(5,-1,-1,-1,-1,-1)`), GKZ/Frobenius computes the coefficients of the principal period `ϖ₀ = Σ c_n zⁿ`, then Yukawa coupling and mirror map invert to integer instanton numbers. This chain is well studied and well tooled.

But its input must be **known charges**. If you hold only a sequence of period coefficients `c_n` and do not know which space it came from, the forward pipeline has no "entry point" accepting such input — it was not designed for it.

We study the **reverse direction**:

```
period coefficients c_n  →  (discover) law R  →  (invert) degree/weights  →  (invert) charges  →  (recompute) instantons
```

The starting point is only `c_n`. Equation, charges, instantons are all hidden. We let the program grow a law out of the data, then walk back along the law to geometry, and finally compute instantons as a check.

### 1.2　Why this matters

- **At the level of scientific method**: the forward pipeline is a *verification* tool — you guess a space, it computes consequences. Inversion is a *discovery* tool — you observe data, it guesses the underlying law. The latter is closer to "discovering physical laws from experimental data."
- **At the methodological level**: it shows the core value of constraint-based symbolic regression is not "faster than others" or "computing what others can't," but that it **handles input types the traditional forward pipeline structurally cannot accept** (e.g. incomplete period data).
- **Honest boundary**: this is a capability, not new physics; it covers a restricted class (one-parameter hypersurfaces, K3-fiber two-parameter charges); it needs exact arithmetic, and noisy data must be exactified first.

---

## 2　Core principle (plain language + exact version)

### 2.1　Plain language: growing a formula from a sequence of numbers

We have a sequence `c₀, c₁, c₂, ...` (period coefficients). Look at the **ratio** of adjacent terms `R(n) = c_{n+1}/c_n`. Physics tells us that for these hypergeometric periods, this ratio is always a **rational function** — a quotient of two polynomials `P(n)/Q(n)`.

How do we find this quotient? The key trick turns "find a formula" into "solve a linear system":

1. We guess the numerator `P` has degree `dp` and the denominator `Q` has degree `dq`. The unknowns are the polynomial coefficients, `dp+dq+2` of them.
2. From `c_{n+1} = c_n · P(n)/Q(n)`, multiply out: `c_{n+1}·Q(n) − c_n·P(n) = 0`.
3. Each observation point `n` gives one equation. Collect enough points and we get a homogeneous linear system.
4. Solve it, take its **nullspace**. If the **nullspace is exactly 1-dimensional**, the solution is unique (up to an overall factor), so we have uniquely locked down `P` and `Q` — the formula is found.

That is the whole trick. **"Discovering a formula" is mechanized as "computing a matrix nullspace,"** done entirely with exact fractions, no floating-point error.

> Why is a 1-dimensional nullspace so important? If the nullspace has higher dimension, infinitely many `(P,Q)` pairs satisfy the equations and we cannot tell which is real. Dimension 1 means a unique solution (the overall factor does not matter, since the quotient `P/Q` cancels it).

### 2.2　Exact formulation: finding the rational function

Given observations `obs = {n ↦ c_n}`, for degrees `(dp,dq)` construct the matrix: for each training point `k`, the row is

```
[ −c_k·k⁰, −c_k·k¹, …, −c_k·k^dp ,  c_{k+1}·k⁰, …, c_{k+1}·k^dq ]
```

The unknown vector is `(coefficients of P, coefficients of Q)`. Solve `A·x = 0`. Use Fraction Gaussian elimination to get the nullspace; search `dp+dq` from small to large and **take the first degree giving a 1-dimensional nullspace**, obtaining

```
R(n) = P(n)/Q(n) = Σᵢ aᵢ nⁱ / Σⱼ bⱼ nʲ
```

This step is code `ratio_system` + `discover_ratio` + `nullspace_fraction`.

### 2.3　From formula back to geometry: degree → weights → charges

Finding `R(n)` is only half. We still have to walk from `R` back to the charges, in two steps:

**Step 1: read the degree.** For "complete" hypersurfaces like quintic, the numerator degree of `R(n)` gives the dimension `d`. We found quintic's

```
R(n) = (3125n⁴+6250n³+4375n²+1250n+120)/(n⁴+4n³+6n²+4n+1)
```

Numerator and denominator are both degree 4, while it comes from a `d=5` hypersurface. The pattern: the numerator comes from `∏_{s=1}^{d}(d n + s)` after cancellation.

**Step 2: integer-partition constrained search.** Given total degree `d`, the charges `(d, -w₁, -w₂, …, -wₖ)` satisfy `Σ wᵢ = d`. We enumerate every way to split `d` into `k` positive integers (integer partitions); for each candidate charge we recompute period coefficients forward and compare exactly, point by point, with the observations. **Only one candidate matches over the whole grid** — the charge is uniquely inverted. This is `recover_weighted_charge`.

For weighted hypersurfaces (e.g. `P[1,1,2,4](8)`), the weights are also unknown; the same integer-partition search yields weights `[1,1,2,4]` and charges `[8,-1,-1,-2,-4]`, a unique solution.

### 2.4　Why the discoverer cannot "see the answer"

This is the crux of credibility. Our `discover_ratio(obs, ...)` signature contains **only `obs` (observations)** — no charge, equation, or instanton parameter. Charges are used only in `observe_periods(charge, nmax)`, where the Oracle "consumes" the charge and emits only period coefficients; after that the charge appears in no discoverer entry point.

So this is not "hide the answer in the input and pretend to discover it." The discoverer truly sees only data.

---

## 3　Capability one: single-parameter formal discovery

### 3.1　Setup

Six families of complete and weighted hypersurfaces: quartic, quintic, sextic, octic, `P[1,1,2,4](8)`, `P[1,1,2,2,4](10)`. The discoverer sees only period coefficients.

### 3.2　Results

| Family | Discovered `R(n)` (numerator degree) | Weights | Charges | Uniqueness | Holdout mismatch | Authority |
|---|---|---|:---:|:---:|:---:|:---:|
| quartic | degree 3 | `[1,1,1,1]` | `[4,-1,-1,-1,-1]` | 1 | 0/29 | — |
| quintic | degree 4 | `[1,1,1,1,1]` | `[5,-1×5]` | 1 | 0/27 | ✓ |
| sextic | degree 5 | `[1×6]` | `[6,-1×6]` | 1 | 0/25 | — |
| octic | degree 7 | `[1×8]` | `[8,-1×8]` | 1 | 0/21 | — |
| weighted 8 | degree 4 | `[1,1,2,4]` | `[8,-1,-1,-2,-4]` | 1 | 0/27 | — |
| weighted 10 | degree 8 | `[1,1,2,2,4]` | `[10,-1,-1,-2,-2,-4]` | 1 | 0/19 | — |

All six: discovery succeeds, weights unique, zero holdout mismatches, round-trip equation consistency. Quintic's instantons round-trip against the literature authority table.

### 3.3　Why the holdout set proves genuine prediction

We train on a small `n` interval (using only the first `dp+dq+4` points to find the formula), then verify pointwise on a larger interval `n ∈ [train, 29]` that `c_{n+1}Q(n) − c_n P(n) = 0`. Quintic verifies 27 points beyond the training interval, all exactly satisfied. A formula merely fitting noise would collapse outside training — it does not.

## 4　Capability two: two-parameter formal discovery (closing the earlier gap)

### 4.1　Where the difficulty was

The one-parameter discoverer was clean, but two parameters remained an honest gap: along an axis slice, the nullspace dimension exceeded 1, so the formula was not unique. We had explicitly labelled "two parameters not covered."

### 4.2　Breakthrough: bivariate whole-grid fitting

The two-parameter principal-period coefficient is `c_{i,j} = ∏_{v_k>0} v_k! / ∏_{v_k<0} (−v_k)!`, with `v_k = l1_k·i + l2_k·j`. The ratio along `i`, `R(i,j) = c_{i+1,j}/c_{i,j}`, is a **bivariate rational function**.

Key change: **stop axis-slicing; fit over the whole grid with a bivariate monomial basis**. The unknowns are coefficients of bivariate polynomials `P(i,j), Q(i,j)`; construct the homogeneous system `c_{i+1,j}·Q(i,j) − c_{i,j}·P(i,j) = 0` over the whole `i,j` grid and take the nullspace. The result is a **clean 1-dimensional nullspace** — the gap is closed.

### 4.3　Second obstacle: a dropped column from cancellation

Reading charges from factorizing `R(i,j)` hit a trap: X18's numerator has the factor `6i+3j+3 = 3(2i+j+1)`, which systematically cancels with a negative-column denominator. Reading by factorization **drops a column** (in our test, `(-2,-1)`).

Solution: switch to **paired-partition constrained search**. Read the positive column `(d1,d2)` from numerator slopes, enumerate every negative-column pairing with `Σw=d1, Σu=d2`, and use the **full `c_{i,j}` grid for exact pointwise matching** to lock the unique solution — bypassing cancellation.

### 4.4　Results

Four families: bicubic, X12 slice, X18, X18 permutation — all:

- bivariate ratio uniquely discovered;
- zero holdout mismatches along both i and j;
- entire charge matrix uniquely recovered (X18 recovers as `(6,-3,-2,-1)/(3,-1,-1,-1)`, the same charge as input `(6,-1,-2,-3)` — component order is irrelevant);
- recovered charges recomputed in `gkz_two_param` match instantons pointwise exactly;
- negative controls (random/shuffled bivariate arrays) all rejected.

---

## 5　Capability three: robust formal discovery from partial observations

### 5.1　Why this one matters

Some will ask: aren't you just memorizing the full data table? This section answers that directly.

We let an Oracle **randomly drop** period observations (fixed seed=42, reproducible); the discoverer sees only a sparse grid. If it memorized the table, missing data would break it.

### 5.2　Results

X18, `289` grid points kept at various rates:

| Keep | Observed | Found | Charge uniqueness | Holdout mismatch | Instanton round-trip |
|---:|---:|:---:|:---:|:---:|:---:|
| 1.0 | 289/289 | ✓ | 1 | 0 | ✓ |
| 0.8 | 226/289 | ✓ | 1 | 0 | ✓ |
| 0.6 | 177/289 | ✓ | 1 | 0 | ✓ |
| 0.5 | 146/289 | ✓ | 1 | 0 | ✓ |
| 0.4 | 121/289 | ✗ | — | — | — |
| 0.3 | 101/289 | ✗ | — | — | — |

At ≥50% kept, all uniquely recovered; below 40% the number of equations is insufficient to determine `2(dp+1)(dq+1)` unknowns, and we **honestly record an underdetermined failure (UNDERDETERMINED)** rather than fabricate an answer — this is the information-theoretic boundary of the linear system, not a program bug.

**Conclusion**: the discoverer is not memorizing a full data table. From about half the observations it reconstructs the law behind the whole table. The traditional forward pipeline **structurally cannot** take incomplete period data as input to produce an equation or charges.

---

## 6　How we avoid "fitting a beautiful but wrong answer"

The biggest risk in formal discovery is finding a function that looks beautiful but is wrong. Four defenses:

1. **1-dimensional nullspace**: the solution must be unique. A higher-dimensional nullspace means uncertainty — we declare failure rather than arbitrarily picking one.
2. **Holdout verification**: fit on a small grid, verify on a large one. Pointwise exactness outside the training region is required.
3. **Negative controls**: random sequences and shuffled true sequences must not produce a 1-dimensional nullspace. Measured `dim=0` in all — rejected.
4. **Round-trip closure**: invert the charges, recompute periods/instantons in the forward engine, compare exactly with the original observations.

Plus one discipline throughout: **exact Fraction arithmetic, zero floating point**. Floating point silently loses precision on period coefficients spanning many orders of magnitude, corrupting nullspace rank. This is not a "smaller numerical error" issue — it is a "is the conclusion right" issue.

---

## 7　Honest boundaries

We state these fully to avoid overclaiming:

1. **Not new physics**. What we discover are GKZ hypergeometric ratios (equivalent to a representation of the bivariate PF operator), not new CY spaces or new instanton numbers. The contribution is an inversion capability, not a new discovery.
2. **Not faster**. This work does not pursue speed and is not faster than the forward pipeline. Speed is not a claim here.
3. **Limited coverage**. Single parameter covers complete and weighted hypersurfaces; two parameters cover K3-fiber charges (each charge with exactly one positive component); general multi-positive-component charge matrices are out of scope.
4. **Needs exact input**. Noisy numerical data must be exactified in preprocessing, not included here. Random missingness works; adversarial missingness is out of scope.
5. **Bounded degree**. Search has an upper bound `maxdeg` (8 single-parameter, 6 two-parameter); families beyond need a larger bound.

---

## 8　Conclusion

We advanced symbolic regression from "solver" to "discoverer." Three things are new:

- **An inverse-problem capability**: blind-invert equations/charges/instantons from pure period coefficients, which the forward pipeline structurally cannot do;
- **The two-parameter gap closed**: bivariate whole-grid fitting plus paired-partition constrained search, attacking the case we had explicitly given up on;
- **Resilience to missing data**: unique inversion from about half the observations, proving discovery relies on structure rather than memorization.

In one sentence about the shift in our center of gravity: **before, we asked "given the recipe, how much cake?"; now we ask "given only the crumbs, what's the recipe?" — and we actually answered it.**

---

## Appendix A　Reproduction guide

Environment: `python3.11`, dependency `sympy` (standard-library `fractions` provides exact arithmetic).

### Reproduce all three capabilities in one command

```bash
cd en
python3.11 unified_pipeline.py
```

Output: `pipeline_artifacts/PIPELINE_RUN.json` (should have `all_pass: true`), each stage also writes `discovery_*.json`.

### Run each discoverer individually

```bash
cd en
python3.11 formal_discovery.py           # single parameter: data→equation→geometry→instantons
python3.11 formal_discovery_2param.py    # two parameters: 2D data→charge matrix→instantons
python3.11 formal_discovery_sparse.py    # partial observations: unique inversion under random missingness
```

Each module writes a same-named `.json` (machine-readable evidence) and `.md` (human-readable report) under `results2/`.

The Chinese version corresponds exactly: replace `cd en` with `cd zh`; code logic is identical (bilingual AST-isomorphic), and numeric outputs match field by field.

### Verification checklist

- [ ] each discoverer prints `ALL PASS`
- [ ] `unified_pipeline.py` prints `PIPELINE: PASS`
- [ ] `validate_dag()` returns `ok: true` (all 5 core modules registered, 0 orphans)
- [ ] all `all_*` / `no_false_discovery` / `all_strong_ok` in `results2/FORMAL_DISCOVERY*.json` are `true`
