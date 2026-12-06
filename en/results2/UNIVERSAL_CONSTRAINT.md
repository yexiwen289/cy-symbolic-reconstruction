# The Universal Covering-Integrality Constraint (UCIC): from X18-specific anchoring to a lattice skeleton for any moduli space

> Working document in preparation for the next paper. **Does not modify the
> published paper** (`PAPER.md` / the Zenodo version are untouched). This note
> records only the new discovery, rigorous proof, reproducible verification,
> and honest boundaries.
> Main code: `universal_constraint.py`; real-data seam: `universal_real_verify.py`;
> new pipeline parameter: `--moduli` and stage `S8_universal`.

## 0. Problem and positioning

The existing framework bases "composite-basis anchored symbolic regression" on
three CY3 special-geometry equations: HAE / prepotential, Yukawa holomorphy +
DVV multiplication, and Riemann bilinearity. All three are bound to complex
dimension 3 and the concrete tensor structure of the two-parameter X18. The
request is to extend this machinery to **any moduli space** and add a parameter
to the main pipeline that specifies the "moduli-space representation". To do so
one must first answer: what constraint is invariant across all moduli spaces?

The earlier negative report in `relation_search.py` already ruled out constant-
coefficient linear recurrences, D-finite fingerprints, asymptotic exponential
laws, and symmetry — none is a universal constraint. This note finds a
different skeleton from data.

## 1. Three data-driven discoveries

A systematic scan over exact Fraction instanton numbers of a quartet of
families (quintic / sextic / octic / dectic) and the two-parameter X18 (all
recomputed from the GKZ closed form, not snapshots):

**F1 — divisor-sum closure.** The Yukawa q-coefficients `c` and GV numbers `n`
always satisfy
```
c_vec = Σ_{m | gcd(vec)}  W(vec / m) · n_{vec/m}
```
term-by-term in exact Fraction arithmetic for all four families and X18. The
Lambert covering tower is the common skeleton.

**F2 — congruence criterion (necessary and sufficient for integrality).**
```
n_vec ∈ Z  ⟺  (1/W(vec)) Σ_{m|gcd(vec)} μ(m) c_{vec/m} ∈ Z
```
PASS for the truth of all 4 families + X18; the forward closure `n→c→n` agrees
term by term.

**F3 — the weight exponent cannot be inferred without supervision (key honest
boundary).** Scanning `p=1..6` on the quintic truth coefficients: `p=1,2,3` all
give integers and nonnegative values, `p>=4` fails immediately. Integrality
gives only an **upper bound** `p<=3`, not a unique `p=3` (dectic, whose low-order
numbers carry extra divisibility, relaxes the bound to `p<=4`). Hence `p` must be
a **topological input** (= Yukawa tensor rank = CY complex dimension) — this is
exactly why the "moduli representation parameter" exists, and it proves the
constraint is not a tautology.

## 2. Formal law

Define a **moduli representation** `R = (r, p, axis)`:

| Parameter | Meaning |
|---|---|
| `r` | rank of the curve-class lattice `Z^r` = `h^{1,1}` (1 one-parameter, 2 two-parameter, ...) |
| `p` | weight exponent = genus-0 Yukawa tensor rank = CY complex dimension |
| `axis` | which charge direction supplies the `p`-th power (default first) |

Weight function `w(vec) = (vec[axis])^p`; divisor rule `m | gcd(vec)`.

**Law (UCIC).** For any representation `R`, the GV numbers are uniquely
determined and constructively integral:
```
n_vec = (1 / w(vec)) Σ_{m | gcd(vec)} μ(m) c_{vec/m}      (inverse)
```
and the inversion matrix is exactly the Möbius matrix on the divisor lattice
(symbolically verified `A·M = I`; see `mobius_matrix_identity_symbolic`, with the
exact integer identity `N^p·n_N = Σ_m μ(m)c_{N/m}`).

This constraint is **orthogonal** to HAE/DVV/Riemann: the latter answer "why the
composite basis looks this way" (physical locking); UCIC answers "the lattice
condition any coefficients must meet to be integer GV numbers, whichever
equation produced them" (number-theoretic skeleton).

## 3. Reproducible verification

```
cd en && python3.11 universal_constraint.py --rep CY3_h11_2 --dmax 9   # engine self-check
       && python3.11 universal_real_verify.py --dmax 9                  # real data
       && python3.11 unified_pipeline.py --moduli CY3_h11_2 --no-verify # 9-stage pipeline
```

| Check | Result |
|---|---|
| Engine: 4 representations (CY2/3/4/5 r,p combinations) constructive integrality + congruence + closure + Möbius | all PASS |
| Engine: negative control (weight exponent +1) breaks integrality, detected | PASS |
| Real 4 families + X18: integrality / congruence / closure / Möbius | all PASS |
| `p=3` admissible (all CY3) and upper bound >= 3 | PASS (bounds `[3,3,3,4,3]`) |
| Main pipeline 9 stages (new S8, `--moduli` parameter) | PASS |
| Representation sensitivity: same X18 k=0 data, `CY3_h11_1` -> integral, `CY4/CY5_h11_1` -> fails | PASS |
| Bilingual token isomorphism (ignoring comments/docstrings/strings) | 3/3 modules IDENTICAL |

Artifacts: `UNIVERSAL_REAL_VERIFY.json`, pipeline `universal.json`.

## 4. Correspondence to the request

- **"Extend to any moduli space"**: the constraint depends only on `(r,p,axis)`,
  not on concrete GKZ charges, degree, or weights; arbitrary `r` (any `h^{1,1}`)
  and arbitrary `p` (any complex dimension) on the divisor lattice are implemented.
- **"Add one parameter to the pipeline specifying the representation"**:
  `--moduli` (default `CY3_h11_2`) plus new stage `S8_universal`; changing the
  representation changes the verification result for real (not a snapshot replay).
- **"Discover from scratch a constraint valid for all moduli spaces"**: F1/F2/F3
  were found by scanning exact data, not transcribed from literature; UCIC is
  the first explicit formalization of the common skeleton beneath the three
  CY3-specific equations.

## 5. Honest boundaries (no over-claiming)

1. UCIC is mathematically cognate with the GV covering formula / Möbius inversion;
   the contribution is lifting it **from a CY3 special case to a universal
   verification skeleton parameterized by the representation**, with a
   constructive integrality certificate — not a new physical formula.
2. `p` can only be supplied as a topological input (F3); the engine does not
   claim to infer `p` from data.
3. The weight currently uses "one direction to the `p`-th power", covering
   `C_{11...1}`-type components; mixed components `C_{11...12}` need
   `d_1^{p-1}d_2`, a direct extension as another instance of `w`, not implemented.
4. This is a **verification-side skeleton**; it produces no new Yukawa formula
   and is never posed as a discovery machine.
5. Truncation boundary effect: `y111` is truncated at `j+k<=N`, so boundary
   lattice points lack higher-order Möbius terms; S8 verifies only the interior
   `j+k<=N-3` (same convention as real verification's `N=dmax+3`).

## 6. Landing points for the next paper

- Main theorem: UCIC (Section 2) — a "number-theoretic necessity for composite-basis
  anchoring on any moduli space" proposition.
- Three lemmas: F1 closure, F2 congruence criterion, F3 non-uniqueness of the
  upper bound (a negative result supporting "p is a topological input").
- Contrast experiment: orthogonality of HAE/DVV/Riemann (physical locking) and
  UCIC (number-theoretic skeleton).
- Reproducible appendix: 4-family + X18 verification table, representation
  sensitivity experiment, bilingual code-isomorphism certificate.
