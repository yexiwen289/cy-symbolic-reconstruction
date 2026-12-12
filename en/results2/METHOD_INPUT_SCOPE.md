# Method-input extensibility: feeding each class of moduli information into the composite-basis SR method

## Methodological position

The paper's contribution is **the method itself** — "composite-basis constrained
symbolic regression": writing the Lambert equal-ratio structure locked by Yukawa
holomorphy + DVV as a coefficient-domain linear system **A·n = c**, solving for the
instanton numbers n.

The method body (`sr_coefficient_solver.solve_instantons`) has **exactly one** input
interface: the dict `y` of y₁₁₁ q-series coefficients. So "input extensibility" has
a strict meaning:

> **Any moduli-information source that can produce `y` plugs into this method.**

This experiment tests each class of information a CY Kähler moduli space can provide,
answering: can it be fed in, does it solve integer instanton numbers at small scale,
and what role does it play. Global topology is **skipped** per paper §13.3 branch 4C
(finite-order GV invariants do not uniquely fix topology).

## Result matrix (measured, small scale d≤5)

| ID | Moduli information type | Feedable | Solves integers | Role |
|---|---|:---:|:---:|---|
| T1 | GKZ charge vector | ✅ | ✅ | **determining** (lowest level, zero family table) |
| T2 | Defining polynomial + weights | ✅ | ✅ | **determining upstream** (derives T1) |
| T3 | PF / Frobenius periods | ✅ | ✅ | **determining representation** (same-origin as y, special geometry → y) |
| T4 | Mirror map t(q) | ✅ | ✅ | **determining representation** (chain rule → y) |
| T5 | Yukawa tensor y₁₁₁ | ✅ | ✅ | **determining target** (direct) |
| T6 | Classical intersections κ_ijk | ❌ | ❌ | verifying (classical only, insufficient for quantum) |
| T7 | Discriminant / conifold point | ✅ | ❌ | verifying (radius / rigorous bounds) |
| T8 | Kähler potential / metric e^{-K} | ✅ | ❌ | diagnostic (sampling-domain SR, target has instanton input) |
| T9 | monodromy group | ✅ | ❌ | verifying (symmetry check) |
| T10 | Wrapping / BPS lattice | ✅ | ❌ | verifying (forward rebuild of y, needs n as input) |
| T11 | Global topology (Hodge numbers) | ❌ | ❌ | **skipped** (4C: information-incomplete) |

**11 classes total: 9 feedable, 5 independently solving integers, 1 global-topology class skipped per 4C.**

## Key evidence

- **T1**: quintic charge `(5,−1×5)` → n₁=2875, n₂=609250, n₃=317206375, all denominators 1.
- **T2**: `semantic_l1_l2.py` derives two Σ=0 charges from the X18 defining polynomial (machine-proved), feeding T1.
- **T3**: Frobenius periods of HKTY column charges give w₀(1,0)=60, w₀(3,1)=24504480 (CFKMP 4/4 anchors).
  Note the period layer is **same-origin** with y₁₁₁ (both derived from the same charge); special geometry builds
  Yukawa from periods (`cy_periods.yukawa_mp`, numerical path), so the criterion is "anchors correct =
  valid determining representation" — we do not claim "periods alone determine n".
- **T4**: mirror-map series t₁,t₂ nonempty, chain rule gives y, same-origin as T3.
- **T5**: y₁₁₁ gives c₀₀=9, c₁₀=540; **target independence** — monkeypatching `instantons` away
  still rebuilds y termwise, confirming the input contains no instanton numbers.
- **T6**: κ₁₁₁=9 is classical only, lacks quantum correction c(q), cannot determine n alone.
- **T7**: convergence radius z_c⁻¹=3125 → Majorant |n|≤B, constrains but does not produce n.
- **T8**: e^{-K} Lambert discovery fits known Yukawa data, target contains instanton info → diagnostic.
- **T11**: finite-order GV invariants do not uniquely fix global topology → information-incomplete, skipped.

## Three conclusions

1. **The method input is genuinely extensible**: five information classes (charges, polynomial,
   periods, mirror map, Yukawa tensor) all traverse "information → y → integer n" and are
   same-origin — different representations of one invertible chain.
2. **Role layering is clear**: sources producing y enter the determining end; those giving only
   constraints / symmetry / forward rebuild enter the verifying end; those fitting with instanton
   input enter the diagnostic end. Their evidence independence differs and is not conflated.
3. **Boundaries are honest**: global topology (4C) is explicitly skipped as information-incomplete;
   classical intersections alone cannot determine; the period layer does not overclaim "determines
   n alone" — same-origin and numerical path are marked.

## Reproduction

```bash
cd en && python3.11 method_input_scope.py
# Evidence: results2/METHOD_INPUT_SCOPE.json
# Registered in unified_pipeline.py stage S3 (68 modules, 0 orphans, 10/10 PASS)
```
