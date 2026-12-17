# The Period Group: Making Mirror Periods into an Algebraic Object

## Abstract (plain language first: what we actually do)

This version differs from the previous one in one fundamental way. Previously we did **inversion**: hide the equation and charges, feed in only period coefficients, and let the program invert them. That still **used formulas built by others** — the GKZ factorial ratio, the Frobenius method; we merely turned the question around.

This time we did something not done before: **instead of merely using periods, we equip the whole collection of periods with a structure, turning it into a mathematical object that can be studied on its own**. We prove that when these periods are combined by *pointwise multiplication*, they form a **free abelian group** (which we call the **period group Π**); moreover this group has an explicit basis, and any period can be written uniquely as an integer power product of that basis.

In one sentence:

> Before, we treated periods as **data** to compute with; now, for the first time, we treat periods as an **object in algebra** to study — proving it is a group, and producing its coordinate (the canonical charge) and an inversion tool (Möbius canonical inversion).

This object, this set of theorems, and this tool are defined and proved by us, not copied from the literature. Honestly: the periods themselves still come from the existing GKZ formula, and we have found no new physics; the "new" is the **first systematic study of the object and its theorems**.

## 1　Why build an object instead of computing more numbers

### 1.1　A recurring phenomenon

While inverting charges we hit a strange phenomenon: several **completely different charges** give **exactly the same period sequence**. For example the charges `(-2, 2)`, `(-1,-1,1,1)`, `(-3, 3)` all have period `c_n = 1`; none can be told apart.

Previously we treated this as an "information defect" — inversion could only determine an equivalence class. But seen another way, it is precisely a **structural clue**: certain transformations (adding a pair `(a,-a)` to a charge) leave the period entirely unchanged. Transformations that "do not change" something are the seed of a **group** in algebra.

### 1.2　From "defect" to "object"

So we stopped asking "how do we compute the period" and started asking:

- Can all periods be gathered with an operation under which they are closed?
- If so, what laws does that operation satisfy?
- Does the structure have coordinates, and a basis?

These three questions had not been systematically asked before. The answer: yes, it is a free abelian group, with a basis and with coordinates.

## 2　Object and theorems (precise version)

### 2.1　Object definition

A one-parameter CY charge `l=(l₁,…,l_k)` satisfies `Σ lᵢ = 0`. The principal period coefficients are

```
c_n(l) = ∏_{lᵢ>0} (lᵢ n)!  /  ∏_{lᵢ<0} (-lᵢ n)!
```

Call `c(l) = (c₀, c₁, c₂, …)` the **period sequence**. Define the **period group**

```
Π = { c(l) : l valid }, operation = pointwise multiplication: (c·c')_n = c_n · c'_n
```

Then define the **canonical charge**: signed counts of the charge entries

```
e_v = #{i : lᵢ = +v} − #{i : lᵢ = −v}      (v ≥ 1)
```

The CY condition `Σlᵢ=0` is equivalent to `Σ_v v·e_v = 0`. Adding a pair `(a,−a)` changes no `e_v` — this is the "cancellation" mechanism of the group.

### 2.2　Five theorems (all executably verified in this repository)

| Theorem | Content | Measured |
|---|---|---|
| **1 Identifiability** | same period ⇔ same canonical charge | 209 charges → 83 periods → 83 canonical charges, 0 contradictions |
| **2 Group structure** | Π is a free abelian group; identity `c_n≡1`, inverse `1/c_n`; period multiplication ⇔ canonical-charge addition | four axioms hold, compatibility 300/300 |
| **3 Explicit basis** | `Π ≅ ⊕_{v≥2} ℤ`, basis `g_v = c(v, −1×v)`; period decomposes uniquely as `∏ g_v^{e_v}` | 209/209 generated |
| **4 Möbius inversion** | from pole/zero multiplicities `M(b)` of `R(n)=c_{n+1}/c_n`, recover charge via `e_v=Σμ(k)M(kv)` | 5 detailed cases + full scan 209/209 exactly recovered |
| **5 Identifiability boundary** | period determines canonical charge but not trivial pairs `(a,−a)` | 5/5 examples same period |

Theorems 1, 2, 3 say "what kind of object this is"; theorem 4 says "what this object is good for" (the tool below); theorem 5 says "where its boundary lies".

### 2.3　What theorem 3 means (plain language)

`g_v = c(v, −1×v)` is an "atomic period" — for `v=5`, `g₅` is the quintic period. Theorem 3 says: **every period is an integer power product of these atomic periods, and the expression is unique**. This is like "every integer factors uniquely into primes" — we have found the "primes" of periods, namely the basis `g_v (v≥2)`.

## 3　New tool: Möbius canonical inversion

With the group structure in hand, we build an analytic tool no one had before: read the charge **directly** off the pole/zero structure of the period ratio `R(n)=c_{n+1}/c_n` — no charge enumeration, no degree guessing.

Principle (theorem 4): a factor `(v n + s)` of `R` has root `n = −s/v`. Reduce `s/v` to the lowest form `a/b`; the net multiplicity contributed by that fraction depends only on the denominator `b`, and equals `Σ_{k≥1} e_{k·b}`. Taking `M(b)` to be that multiplicity, Möbius inversion

```
e_v = Σ_{k≥1} μ(k) · M(k·v)
```

recovers the charge `e_v` one by one. This is a purely analytic process, with no enumeration of the charge space.

A technical detail (a pitfall we hit): the multiplicity depends on the **whole reduced fraction `a/b`**, not only the denominator `b`; `1/5, 2/5, 3/5, 4/5` have equal multiplicities but must not be added together. The correct move is to take the `a=1` branch to define `M(b)`. This correction makes the inversion exact.

## 4　Relation to the four inverse capabilities (previous work, as application background)

The repository also has four parallel stages — the "application face" of this machine:

- **single-parameter formal discovery**: invert weights, charges, instantons from `R(n)`;
- **two-parameter formal discovery**: bivariate global fitting closes the "two-parameter not covered" gap;
- **robust inversion from partial observations**: unique charge recovery even after randomly dropping half the period data;
- **universal inversion engine**: bounded partition enumeration immune to cancellation, covering multi-positive charges.

They all **use** period coefficients; the period group instead studies the periods themselves as an object, answering "what structure do these periods form together". The former is **using a tool**; this chapter is **building a tool**.

## 5　How we prevent wrong answers

- **Zero floating point**: exact `Fraction` arithmetic throughout; Möbius inversion and factorization use no numerical approximation.
- **On-the-fly computation**: theorem 4's `M(b)` is obtained by on-the-fly sympy factorization of `R`, not hardcoded labels — avoiding circular reasoning.
- **Equivalence-class honesty**: theorem 5 explicitly states "trivial pairs are unidentifiable" instead of pretending a unique charge was recovered.
- **Full-scan checking**: theorem 1 does an all-pairs grouping over 209 charges; theorem 3 verifies generation over all charges; theorem 4 inverts all 209 charges one by one (209/209).

## 6　Honest boundaries

- The period group is the structure of **one-parameter CY principal periods**; the two-parameter group structure is not included in this version.
- Inversion requires **exact** period ratios; noisy data is out of scope.
- This is a **new object + new theorems**, **not new physics**, and makes no claim of being faster than forward methods. Periods still come from the existing GKZ formula.
- "First systematic study" means we treat it as an object and give the full theorem set; we do not rule out related but unsystematized observations in the literature.

## 7　Conclusion

We elevated "mirror periods" from **data** that is used to an **algebraic object** that is studied: proving they form a free abelian group `Π ≅ ⊕_{v≥2} ℤ`, and giving the canonical charge as coordinate, the basis `g_v`, and the Möbius canonical-inversion tool. This is the project's first delivery of "an object and theorems of our own", rather than another application of formulas from others.

## Appendix A　Reproduction guide

```bash
cd en
python3.11 unified_pipeline.py
```

Five stages run in sequence: four inverse capabilities + the period-group new object. Reproduce the period group alone:

```bash
cd en
python3.11 period_group.py
# artifacts results2/PERIOD_GROUP.json / .md
```

### Verification checklist

- `period_group.py`: all five theorems ALL PASS;
- bilingual `period_group.py` AST-isomorphic, evidence JSON field-by-field identical;
- main pipeline DAG 5 stages 7 modules 0 orphans, all PASS.
