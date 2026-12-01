# A Record of Human–AI Collaboration: From Calabi–Yau Metric Reconstruction to New Instanton Numbers

## Final state (2026-12-01, with third positioning upgrade)

The project began with a question: can PF-derived numerical data be used to automatically discover the analytic form of `e^(−K)` and its integer instanton coefficients? The decisive correction came from the scholar: an inverter is not a discoverer. With complete PF/GKZ data, the chain to instanton numbers is lossless and deterministic. The valid pivot was therefore to **change the problem**: choose a manifold whose low orders are anchored but whose higher orders are blank. That manifold is `X₁₈(1,1,1,6,9)`.

## Trajectory

1. **One-parameter and two-parameter reconstruction**: Quintic and X₈ were open-book checks. X₈ gave `n₀₁=4`, `n₁₀=n₁₁=640`, `n₂₀=10032`, `n₂₁=72224`, `n₃₀=288384`, matching CFKMP.
2. **Composite-basis anchoring**: collinearity inside instanton blocks (`cond 10⁶–10⁸`) was solved by locking exact physical equations, turning regression into integer recognition. HAE and Yukawa/DVV channels cross-lock on the same integers; the free control fails.
3. **Formal power series**: numerical divergence on X₁₈ was solved by moving the whole chain into `ℚ[[q₁,q₂]]`. This yielded 38 new numbers at `8≤j+k≤11` with exact-Fraction proof.
4. **Engine optimization (2026-11-30; parallel extension 2026-12-01)**: sparse truncation + Newton `invp`, modular F_p + 7-prime CRT, rigorous majorant bounds, and exact-Fraction Padé extrapolation. The exact frontier advanced to `j+k≤15` with 92 new numbers. An exact Horner-composed, selectively parallel majorant engine (`x18_parallel.py`) extended the rigorous bound frontier to `j+k≤42`; Padé estimates reach `j+k=25` but show that the majorant is ~50 orders too loose (upper bounds only, not tight).
5. **Honest negative results**: no P-recursive recurrence, no local Yukawa coefficient extraction, no new physics.
6. **Third positioning upgrade: a replay machine is not a solver (2026-12-01)**: the scholar asked "what does your SR actually output?". Agent inspection of `equation_basis.py` found the sampling-domain SR target is built from known instanton numbers n and fits n back — it validates identifiability, a self-consistency replay, computing no unknowns. Genuine output needs a target independent of instantons. The fix: move anchoring to the **coefficient domain**. Yukawa holomorphy locks the Lambert geometric structure into the lower-triangular system `c_{a,b}=Σ_{m|gcd}(a/m)³ n_{a/m,b/m}`, i.e. `A n = c`; the target is pure-GKZ y₁₁₁ coefficients (zero instanton input), and high-precision solving outputs instantons directly. Result: 120 unknowns, 92/92 exact match (max rel err 3.2e-39), integer dev 1.7e-36; 60/80/120 dps consistent; double fails 12 terms since n reaches 1e29 — the precision wall is a representation problem. This shifts the paper's narrative center: SR upgraded from diagnostics to a production engine. Mathematically equivalent to Möbius inversion; the contribution is methodological repositioning (replay → solver), not new physics. 7. **Academic corroboration completing upgrade 3 (2026-12-01)**: the numerical solver integrality was only an 80-dps near-integer (1.7e-36), still precision-dependent. The scholar required genuine formal verification of the new route. The fix: move the whole solve chain into exact rationals — the 172 coefficients of `x18_exact.yukawa111(18)` all have denominator 1, A is an integer matrix, and Fraction elimination gives a **constructive integrality proof**: 120/120 denominators identically 1, 92/92 `Fraction==int` exact equality, zero float and zero dps, precision wall fully gone. A seven-level suite `sr_formal_verification.py` passes all levels: sympy proofs that A inverse equals the Möbius matrix and the Lambert identity, constructive integrality, three-way equality, 7-prime CRT (147 comparisons), runtime target-independence monkeypatch audit. This supplies old-route (`x18_symbolic_proof.py`)-grade corroboration for the new route.

## From replay to parametric production: bounds coupling (2026-12-01)

The scholar noted the unified pipeline "only reproduces my results" and required coupling the bounds in,
adding exact parameter control, and going beyond replay. This exposed an engineering fact: the bound
engines were only registered in the module list, never actually executed, with N hard-coded in CLI
defaults. Actions: added `parametric_bounds.py` (parametric rigorous bounds) and a S6 pipeline stage;
introduced `PipelineConfig` controlling `--N/--dmax/--bounds-N/--bounds-start/--artifacts-dir`.
**Key coupling contract**: S6 consumes S2 instantons, computes rigorous bounds via a MajorRing
nonnegative-integer majorant, and verifies |n|<=bound (a violation FAILs) — bounds became a rigorous
mathematical constraint on main-chain output, not side evidence. Tested default N=18/dmax=15/bounds-N=18
vs new config N=20/dmax=13/bounds-N=24: yukawa 172->211, instantons 120->91, bounds 143->272 entries,
peak 58->77.8 (17,1->23,1); the two configs run in isolated directories with item-wise different
artifacts, envelope check 0 violations in both — proving the pipeline computes new results, not fixed
replay. The pipeline grew from 6 to 7 stages, 38 modules 0 orphans. This completes the cognitive chain:
not only "replay machine -> solver", but also "fixed config -> parametric engine". Evidence:
`results2/PARAMETRIC_BOUNDS.md`/`.json`.

## Cognitive contribution

The central insights were scholar-led, in three moves: (1) identify the inverter ceiling and change the problem, not the method; (2) ask "is HAE the only one?", upgrading the HAE block prior to general composite-basis anchoring; (3) ask "what does SR output?", upgrading the sampling-domain replay machine to a coefficient-domain end-to-end solver; (4) require "beyond replay" — couple bounds into the pipeline with parameter control, upgrading from fixed-config replay to a parametric engine computing new configurations. The agent's role was implementation, measurement, and explicit documentation of failures and boundaries.

Reproduction: see `README.md` and `PAPER.md`.
