# Parametric rigorous bounds: coupled into the pipeline + exact parameter control

## Core change: from a side snapshot to a controlled stage

Previously the bound engines (`x18_fast` / `x18_parallel` / `x18_pade`) were only **registered**
in the pipeline's module list and never actually executed; N was hard-coded in CLI defaults
(25/30/42), so changing configuration meant editing source. This round did two things:

1. **Coupling**: added `parametric_bounds.py` and pipeline stage **S6_bounds**. Bounds are now a
   real DAG node, consuming S2's `instantons.json` and producing `bounds.json`.
2. **Parameter control**: introduced `PipelineConfig`; `--N / --dmax / --bounds-N /
   --bounds-start / --artifacts-dir` are all controllable. Changing parameters computes a
   **new configuration**, not a fixed-snapshot replay.

The pipeline grew from 6 to **7 stages** (S0 premises -> S1 periods -> S2 solve -> S3 verify ->
S4 apply -> S5 present -> S6 bounds); DAG check: 38 modules registered, 0 orphans,
0 dangling dependencies.

## Coupling contract: bounds are a rigorous constraint on the main-chain output

S6 does not merely report bound numbers — it verifies the **envelope contract**:

$$|n_{j,k}| \le \mathrm{bound}_{j,k}=\left\lceil\sum_{m\mid\gcd(j,k)}\frac{B_{j/m,k/m}}{j^3}\right\rceil$$

- Bounds B come from a MajorRing nonnegative-integer majorant (zero float, rigorous), independent
  of instanton truth values.
- Every real instanton from S2 must lie within its bound; a violation FAILs the stage.
- This is a genuine mathematical relation stitching the "bounds line" to the instanton main chain —
  bounds are no longer side evidence.

## Hard evidence: new parameters produce brand-new results

| Artifact field | Default N=18 / dmax=15 / bounds-N=18 | New config N=20 / dmax=13 / bounds-N=24 |
|---|---|---|
| yukawa coefficients | 172 | 211 |
| instantons (unknowns) | 120 | 91 |
| bounds entries | 143 | 272 |
| bounds max log10 upper | 58.163 | 77.844 |
| peak cross term | 17,1 | 23,1 |
| envelope check | 120 items / 0 violations PASS | 91 items / 0 violations PASS |
| pipeline | 7/7 PASS (incl. S3 7-level) | 7 stages PASS |

The two configs run in isolated directories `pipeline_artifacts/` and `pipeline_artifacts_N20/`
(via `--artifacts-dir`); artifacts differ item by item — proving the pipeline computes new results,
not fixed numbers. Standalone bound tests at N=16/18/20/24 give magnitudes 51.6 / 58.2 / 64.7 / 77.8,
monotone in N, always 0 envelope violations.

## Parameter-control usage

```
python unified_pipeline.py                          # default, end-to-end 7 stages (~163 s)
python unified_pipeline.py --N 20 --dmax 13 --bounds-N 24 \
    --artifacts-dir pipeline_artifacts_N20 --no-verify   # new config, isolated artifacts
python parametric_bounds.py 24 --check              # compute N=24 bounds + envelope check only
python unified_pipeline.py --bounds-only            # S6 only (needs existing instantons.json)
```

## Honest boundaries

- Bounds are rigorous but ~50 orders loose; cross-term nonzero-ness is unproven, lower bounds are
  trivially >=1 (k=0 family exactly 540).
- The envelope check is a necessary condition (truth cannot exceed bound), not a tightness proof;
  looseness does not affect the main-chain instanton numbers' correctness.
- Parameter control covers N/dmax/bounds-N/start; S3 formal verification targets the solving
  mechanism (A inverse = Möbius), independent of N, so new configs use `--no-verify` to save time
  (the mechanism is verified by the default config).
- Machine evidence: `results2/PARAMETRIC_BOUNDS.json`, `pipeline_artifacts/PIPELINE_RUN.json`,
  `pipeline_artifacts_N20/PIPELINE_RUN.json`, `bounds.json`.
