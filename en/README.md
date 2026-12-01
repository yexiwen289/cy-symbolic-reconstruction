# Coefficient-Domain Anchored Solving: Turning Symbolic Regression into an Instanton-Number Solver

Paper: [Chinese](../zh/PAPER.md) · [English](PAPER.md) · [PDF ZH](../zh/PAPER_ZH.pdf) · [PDF EN](PAPER_EN.pdf)

**Language**: [中文版 README](../zh/README.md) · [English README](README.md) · [bilingual index](../LANGUAGE.md)

> **Positioning**: this is an **inversion machine, not a discovery machine** — but its symbolic-regression component has been upgraded from *replaying known numbers* to a *solver*: write the Yukawa-holomorphy-locked Lambert structure as a coefficient-domain linear system **A n = c**, with the target taken from pure-GKZ y₁₁₁ coefficients (**zero instanton input**), outputting instantons end-to-end. 92/92 exact match, multi-precision consistent. The contribution is verifiable **new enumeration** in literature-blank orders — not new physics.

> **Three breakthroughs (2026-12-01)**: six new substantive modules push this tree's effective code lines past 10k (**10,022**). (1) `cy_families.py`: generalizes the solver to four one-parameter CY families (quintic/sextic/octic/dectic), constructive integrality + literature anchors all PASS; (2) `rigorous_bounds.py`: upgrades bounds to analytic convergence radius + monotonicity lemma + interval-arithmetic certificates; (3) `independent_path.py`: peeling recurrence + Ramanujan identity recompute instantons, exactly equal to the Möbius path term-by-term. Supported by `extension_formal_proofs.py` (four sympy theorems), `negative_control_audit.py` (negative control/precision wall/OEIS/independence), and `extension_pipeline.py` (7-stage E0..E6 forced coupling, 8 contracts all PASS). See [extension summary](results2/EXTENSION_SUMMARY.md).

## Methodology in three roles

| Role | Content | Output / evidence |
|---|---|---|
| **Engine: coefficient-domain anchored solving** | Write the Yukawa-holomorphy+DVV Lambert geometric structure as the lower-triangular system `c_{a,b}=Σ_{m|gcd}(a/m)³ n_{a/m,b/m}`, i.e. `A n = c`; target is pure-GKZ y₁₁₁ coefficients, no instanton input | **SR genuinely outputs instantons**: 120 unknowns, 92/92 match, max rel err 3.2e-39, integer dev 1.7e-36; 60/80/120 dps agree; double fails 12 terms (representation issue) |
| **Diagnostics: sampling-domain SR** | HAE Li₃/Li₂ composite basis, DVV Lambert blocks; target built from known n and fitted back, testing identifiability | Three channels cond ~1.1–1.5, CH1↔CH2 diff 1.4e-9; free control cond 3.8e16, spurious 2.85e8, jump 2.00 → "high R² ≠ physics" |
| **Generator: formal power series** | GKZ → periods → mirror map → Yukawa → Möbius all in ℚ[[q₁,q₂]], no radius/branch/precision loss | Zero-float Fraction: y₁₁₁ 172/172, n 120/120 denom 1; 21 anchors exact; 7-prime CRT 0 mismatches; conditional portability theorem A1–A4 |

**Key distinction**: the old sampling-domain SR target was built from known n — a self-consistency replay that verifies identifiability but cannot compute unknowns. The coefficient-domain solver swaps in a target free of instanton numbers, upgrading SR from diagnostics to a production engine. Mathematically equivalent to Möbius inversion; the contribution is a methodological repositioning (replay → solver), not a new physical formula.

## Unified pipeline: scattered routes are now force-coupled

The 38 modules are no longer scatter. `unified_pipeline.py` chains them via a data contract + stage DAG:
S0 semantic premise provenance -> S1 periods/Yukawa -> S2 coefficient-domain solver -> S3 formal
verification -> S4 KKLT flux application -> S5 presentation -> **S6 parametric rigorous bounds**. Stages
exchange data only through artifacts in `pipeline_artifacts/`; a downstream stage FAILs without its
upstream artifact; the DAG check guarantees 38 modules, 0 orphans, 0 dangling dependencies.

- **One-command reproduce**: `python unified_pipeline.py` (~163 s end-to-end incl. 7-level formal
  verification); quick mode `--no-verify` ~69 s.
- **Parameter control (beyond replay)**: `--N / --dmax / --bounds-N / --bounds-start /
  --artifacts-dir` are all controllable; changing them computes a **new configuration**. Tested
  `--N 20 --dmax 13 --bounds-N 24`: yukawa 172->211, instantons 120->91, bounds 143->272 entries,
  peak magnitude 58->77.8 — every artifact differs from the default; two configs run in isolated
  directories without overwriting each other.
- **Bounds now coupled**: S6 consumes S2 instantons, computes rigorous bounds via a nonnegative-integer
  majorant, and verifies the envelope contract **|n|<=bound** (default 120 items / new config 91 items,
  both 0 violations); a violation FAILs the stage — a real mathematical constraint on main-chain
  output, not a side snapshot.
- **Key coupling evidence**: S4's KKLT potential `Vfun(t1,t2,nd)` takes its instanton input `nd` from
  the S2 artifact — a genuine physical dependency, not a superficial import.
- **Scatter found**: the DAG check exposed unregistered `cy_periods_x18.py`, now assigned to S1.
- Evidence: `results2/UNIFIED_PIPELINE.md`, `results2/PARAMETRIC_BOUNDS.md`/`.json`,
  `pipeline_artifacts/PIPELINE_RUN.json` (dag.ok=true, 7/7 PASS) + `pipeline_artifacts_N20/PIPELINE_RUN.json`.

## Main results

0. **Core: coefficient-domain anchored solver** (`sr_coefficient_solver.py`) — SR outputs instantons end-to-end from pure-GKZ y₁₁₁ coefficients, 92/92 exact (max rel err 3.2e-39), integer dev 1.7e-36, 60/80/120 dps consistent; double precision fails 12 terms because n reaches 1e29 (max error 1e13), proving the precision wall is a representation problem. Only the C₁₁₁ channel is implemented in the coefficient domain; HAE/C₁₁₂ are NOT_IMPLEMENTED; sampling-domain three-channel locking remains independent evidence. Evidence: `results2/SR_COEFFICIENT_SOLVER.md`/`.json`. A **pure-Fraction exact version** `sr_exact_solver.py` further gives a constructive integrality proof (120/120 denom 1, 92/92 exact, zero float, precision wall fully gone); a seven-level formal suite `sr_formal_verification.py` passes all levels (sympy proofs of A⁻¹=Möbius matrix and Lambert identity, 7-prime CRT, runtime target-independence audit), evidence `results2/SR_FORMAL_VERIFICATION.md`/`.json`.

## Main results

1. **X₈ reconstruction**: `n₀₁=4`, `n₁₀=n₁₁=640`, `n₂₀=10032`, `n₂₁=72224`, `n₃₀=288384`, agreeing with CFKMP Table 8.1. `e^(−K)` contains cross polylogarithms and the special-geometry axionic combination. A KKLT scan finds stable AdS₄ vacua; cross instantons raise the potential by ~3 orders of magnitude.

2. **92 new X₁₈ instanton numbers**: `j+k≤15` (N=18), literature stops at `j+k≤7`. 84 cross instantons + 8 known `n_{j,0}=540`. Exact-Fraction proof: `y111` 172/172 and `n` 120/120 denominators equal 1; 21 CFKMP anchors exact; 7-prime CRT cross-check has 0 mismatches (`10⁶⁴ > 2·10⁶¹·⁹³`). Exact engine 14.3 s; legacy mpmath dps=60/120 double run already ~28 s at dmax=12.

3. **Optimization and wall**: sparse truncation + Newton `invp`; F_p/CRT gives ~3× constant speedup; `x18_parallel.py` adds exact Horner composition (`compose` `O(N⁶)`→`O(N⁵)`) and selective parallel `mulp` on 15 workers, both bit-identical to the sequential majorant; P-recursive recurrence not found (0/9 out-of-sample); no local Yukawa coefficient extraction. The wall is information-dependency + polynomial-exponent, not floating point.

4. **Rigorous magnitude bounds**: nonnegative integer majorant now reaches **`j+k≤42`** via `x18_parallel.py` (875 entries, 182.93 s, 15 workers; N=35: 602 entries, 75.19 s). The earlier sequential run reached `j+k≤25` (297 entries, 61 s). Cross-term max `log₁₀` upper bounds: d=16 → 50.314, d=18 → 56.892, d=20 → 63.476, d=25 → 79.961, d=30 → 96.472, d=35 → 113.004, d=40 → 129.552, d=42 → 136.175 (argmax always `(d−1,1)`). At d=42 the level-max including the trivial `k=0` family is 137.182, but the meaningful cross-term max at `(41,1)` is 136.175 with a 137-digit rigorous integer upper bound. Strict lower bound for cross terms is only trivial `≥1`; `k=0` is exactly 540. The majorant is ~50 orders looser than the Padé estimate at d=25 — rigorous upper bounds, not tight estimates.

5. **Padé extrapolation**: exact-Fraction `[L/M]` Padé on data through `j+k≤18` (171 entries). Fixed-j sequences converge: `(1,24) log₁₀=28.6165` (mantissa 4.135, backtest 1.2e−7), `(2,23) 30.6924`, `(3,22) 32.5505`, `(4,21) 34.2393`, `(5,20) 35.7845`. Fixed-k only k=1 is stable (`(24,1)≈30.384`), k≥2 diverges. `A=|n|/10^79.96≈10⁻⁵⁰`, **not** in `[1,10)`: the majorant bound is ~50 orders too loose.

6. **Negative reports**: no P-recursive recurrence, no asymptotic law with out-of-sample power; the only valid “equation” is the Lambert/Möbius definition.

## Verification

`verify_levels.py` reproduces eight levels (~25 s); evidence in `results2/verification/`. L4 X18 monodromy is explicitly `NOT_IMPLEMENTED` and excluded from the pass numerator. Constructive integrality comes only from `Fraction` denominator == 1; anchored-channel near-integrality is numerical.

## Honest boundaries

- Low-order anchors come from CFKMP 1994; “literature blank” is retrieval-based, not exhaustive.
- Engine semantics are not fully formalized in Coq/Lean; two implementations prove equivalence, not source fidelity.
- X₁₈ monodromy symmetry is not implemented; no fabricated PASS.
- Padé extrapolation is numerical evidence, not proof; strict cross-term lower bounds remain trivial. The majorant (sequential or parallel) gives only rigorous upper bounds and stays ~50 orders looser than Padé at d=25.
- New enumeration, not new physics.

## Reproduction

```bash
cd en
python x18_discover.py 15         # 92 new numbers + Fraction denominator=1 proof
python x18_fast.py 15             # modular F_p + CRT independent path
python x18_fast.py 25 --bounds    # sequential majorant bounds (earlier j+k<=25 milestone)
python x18_parallel.py 42 --json   # parallel majorant bounds to j+k<=42
python x18_pade.py                # exact-Fraction Padé extrapolation
python x18_exact.py               # zero-floating-point integrality proof
python verify_levels.py           # eight-level verification
python unified_pipeline.py         # one-command end-to-end: 7-stage force-coupled pipeline (~163 s)
python unified_pipeline.py --N 20 --dmax 13 --bounds-N 24 --artifacts-dir pipeline_artifacts_N20 --no-verify  # new config
python sr_coefficient_solver.py   # numerical: coefficient-domain solver, 92 instantons from pure GKZ (~25 s)
python sr_exact_solver.py         # exact: pure-Fraction constructive integrality proof (~22 s)
python sr_formal_verification.py  # 7-level formal verification: sympy + CRT + independence audit (~90 s)
python equation_basis.py          # sampling-domain three-channel cross-lock + free control (diagnostics)
```

## File guide

| Path | Content |
|---|---|
| `PAPER.md` | Main paper (English); `../zh/PAPER.md` Chinese edition |
| `sr_coefficient_solver.py` | Numerical engine: coefficient-domain anchored solving, instantons from pure GKZ y111 |
| `unified_pipeline.py` | **Unified orchestration**: 7-stage data-contract DAG, parameterized (N/dmax/bounds-N), force-coupling all 38 modules |
| `parametric_bounds.py` | Parametric rigorous bounds (S6): MajorRing nonnegative-integer majorant + envelope contract |n|<=bound |
| `sr_exact_solver.py` | **Exact engine: pure-Fraction constructive integrality proof** (core, zero float) |
| `sr_formal_verification.py` | **7-level formal verification**: sympy symbolic identities + constructive integrality + CRT + independence audit |
| `equation_basis.py` | Diagnostics: sampling-domain three-channel cross-lock and free control |
| `x18_formal.py`, `x18_exact.py`, `x18_fast.py`, `x18_parallel.py`, `x18_discover.py`, `x18_pade.py` | Pillar II: formal series, exact proof, modular CRT, parallel majorant bounds, Padé |
| `verify_levels.py` | Eight-level verification suite |
| `results2/x18_new_instantons.json` | 92 new numbers + denominator-1 certificate |
| `results2/X18_OPTIMIZATION_REPORT.md` | Optimization paths and mathematical wall |
| `results2/X18_MAGNITUDE_BOUNDS.md`, `x18_bounds.json`, `x18_bounds_parallel_N35.json`, `x18_bounds_parallel_N42.json` | Rigorous upper bounds through j+k≤42 (parallel); earlier sequential j+k≤25 |
| `results2/X18_PADE_EXTRAPOLATION.md`, `x18_pade_*.json` | Padé estimates and convergence evidence |
| `results2/verification/` | Machine evidence for eight levels |
