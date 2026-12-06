# GKZ Native Engine Integrated into the Main Pipeline

**Status: integrated, zh/en bilingual in sync, all 10 stages PASS**

## Integration (minimal intrusion)

No stage body was changed. Instead, a new backend implementing the **same interface** is injected via a new parameter:

```
--gkz "5,-1,-1,-1,-1,-1"     # charge vector; when set, overrides --moduli
```

Data path:

```
--gkz charge  →  _backend(cfg)  →  moduli_backend.get_backend("gkz:...")
                                  →  gkz_backend.GKZBackend  →  gkz_native (zero-family-table engine)
                                  →  S1..S9 all fetch data from the charge, built from scratch
```

Key point: `moduli_backend.get_backend()` recognizes the `gkz:` prefix and delegates, so the **S3 seven-layer formal verification suite also runs transparently on the GKZ data source** (its `make_backend` uses the same factory).

## Change list

| File | Change |
|---|---|
| `gkz_native.py` (new) | Zero-family-table engine: PF recurrence, periods, mirror, Yukawa, instantons all derived from charge |
| `verify_gkz_native.py` (new) | Verification layer: external anchors + family-scan integrality self-filter |
| `gkz_backend.py` (new) | Wraps the engine as a backend with the same interface as ModuliBackend |
| `moduli_backend.py` | `get_backend` recognizes `gkz:` prefix and delegates |
| `unified_pipeline.py` | `PipelineConfig` gains `gkz` field, `--gkz` arg, `_backend` routing; DAG registers 3 new modules |

Both zh/en changed symmetrically; the 5 changed modules are AST-identical after stripping strings (code-token isomorphic).

## Verification

`python3.11 unified_pipeline.py --gkz "5,-1,-1,-1,-1,-1" --N 12 --dmax 9`:

- 10/10 stages PASS, elapsed ≈ 0.8s
- All 8 downstream artifacts tagged `data_source: gkz_native (zero family table)`
- S3 seven layers 7/7 PASS (A·M=I, Lambert identity, invertibility, constructive integrality, three-way equality, finite-field CRT, target independence)
- Control: switching to `--gkz "8,-1,-1,-1,-1,-4"` changes n₁ from 2875 to 29504, proving artifacts are charge-driven, not fixed replay

The en-side run with the same command also gives 10/10 PASS.

## Significance

`--moduli` means "pick one from a pre-registered family table"; `--gkz` means "build one from scratch from a charge vector". The latter no longer depends on any hard-coded period formula or instanton constant of quintic/sextic/octic/dectic/X18 — the engine only knows integer vectors, and integrality self-filters via Fraction denominators.

## Boundaries

- One-parameter charges only (single positive component). Two-parameter CICYs (X18 type) need a charge matrix plus multivariate Yukawa, not included in this integration.
- Pseudo-integer charges (singular families with $h^{1,1}>1$) fail at n₅; integrality filtering must check to n₅ or beyond.
