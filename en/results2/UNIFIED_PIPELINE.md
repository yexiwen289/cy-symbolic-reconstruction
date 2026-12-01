# Unified pipeline: forcing scattered routes into one dependency chain

## Problem and solution

The repository had 37 Python modules that looked scattered across independent routes. Root cause:
each module fetched data directly from `cy_periods2.prepare_instantons()` / `x18_formal.yukawa111()`,
with no unified entry point and no declaration of "consumes whom, produces what" — **one physical
chain, but engineering scatter**.

`unified_pipeline.py` forces coupling via **data contract + stage DAG**: stages exchange data only
through a shared artifact directory `pipeline_artifacts/`; each stage declares consumes/produces;
a downstream stage FAILs if an upstream artifact is missing. Coupling is a **checkable file
dependency**, not superficial imports.

## Seven-stage DAG (7 routes -> one chain)

| Stage | Route | Consumes | Produces |
|---|---|---|---|
| S0 premises | Semantic premise provenance (semantic_l1_l2 / semantic_l3) | — | premises.json |
| S1 periods | Periods & Yukawa (x18_formal / x18_exact / cy_periods* / symbolic_geometry* / metric_reconstruct*) | premises | yukawa.json (172 coeffs) |
| S2 solve | Coefficient-domain engine (sr_exact / sr_coefficient / x18_discover / x18_fast / x18_parallel / x18_pade) | yukawa | instantons.json (120 numbers) |
| S3 verify | Formal verification (sr_formal_verification / verify_levels / portability_check / independence_audit / x18_symbolic_proof / verify_paper_claims / equation_basis) | yukawa + instantons | verification.json (7/7 PASS) |
| S4 apply | KKLT flux application (9 flux_* modules) | instantons | application.json |
| S5 present | Presentation (relation_search / render_magnitude_field / build_pdf) | instantons + verification | presentation.json |
| **S6 bounds** | **Parametric rigorous bounds (parametric_bounds / x18_fast / x18_parallel / x18_pade)** | instantons | bounds.json (with |n|<=bound envelope check) |

## Hard evidence of forced coupling

1. **DAG check**: 7 stages, all 38 modules registered, 0 orphans, 0 dangling dependencies
   (`dag.ok=true` in `PIPELINE_RUN.json`). The check exposed `cy_periods_x18.py` as unregistered —
   exactly the kind of scatter forced coupling finds; now assigned to S1.
2. **Artifact flow**: every artifact records the upstream stage it consumes, e.g.
   `instantons.json.consumes_yukawa=S1_periods`, `application.json.consumes_instantons=S2_solve`.
3. **Key physical coupling point**: S4's KKLT potential `Vfun(t1,t2,nd)` takes `nd` from the S2 artifact
   (`nd_from_pipeline=8`, `eK_at_sample=48.42`), instead of each module calling `prepare_instantons()`.
   This is a genuine physical dependency — the non-perturbative correction to the KKLT superpotential IS the instanton term.
4. **End-to-end PASS**: `python unified_pipeline.py` runs all 6 stages (including S3's 7-level formal
   verification) in 163 s.
5. **Parameter control + bounds coupling (this round)**: `PipelineConfig` makes N/dmax/bounds-N/start
   fully controllable; S6 bounds consume S2 instantons and verify the |n|<=bound envelope contract
   (default 120 items / new config 91 items, both 0 violations). Tested new config
   N=20/dmax=13/bounds-N=24 produces artifacts differing item-wise from the default (yukawa 172->211,
   instantons 120->91, bounds 143->272 entries, peak 58->77.8) — proving new results, not replay.
   See `PARAMETRIC_BOUNDS.md`.

## Coupling implementation (honest note)

Coupling is implemented through **adapters in the unified orchestration layer**: modules keep their
original function interfaces, and `stage_*` adapters in `unified_pipeline.py` call them and write/read
shared artifacts. No module's source was rewritten individually — this establishes a unified entry
point and data contract without breaking each module's independent runnability. Quick mode
`python unified_pipeline.py --no-verify` skips the slow S3 (~66 s).

## Boundaries

- This is **workflow coupling**: unified entry + data contract + DAG check, turning scatter into a
  reproducible pipeline; not forcing imports between physically unrelated things.
- Flux consuming instantons and semantic provenance both have genuine physical/logical grounding —
  they were always main-chain nodes.
- `build_pdf.py` is registered only as an optional terminal S5 node (no PDF build in this delivery).
