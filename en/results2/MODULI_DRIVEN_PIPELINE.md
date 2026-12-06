# Moduli-Driven Full Pipeline: upgrading `--moduli` from a verification lens to a full-pipeline parameter

## 1. Problem

Before the refactor, `--moduli` was recognized only by S8/S9 (universal-constraint checks); the first 8 stages were hard-wired to X18:

| Stage | Hard-wired data source (X18) |
|---|---|
| S1_periods | direct `x18_exact.yukawa111(N)` |
| S2_solve | direct `sr_exact_solver.solve_and_certify` (X18 internally) |
| S3_verify | `sr_formal_verification` (120 unknowns, authoritative 92-table, X18 CRT) |
| S4_apply | hard-coded X18 literature instantons `nd_cfmp={(1,1):-1080,...}` |
| S6_bounds | `parametric_bounds` (X18 MajorRing) |
| S7_morphology | `crosscheck_reconstruction` calls `x18_exact.yukawa111` internally |

Therefore changing `--moduli` changed only the verification lens — the first 8 stages produced identical artifacts. It was not truly "specify a moduli and run the whole pipeline".

## 2. Why an abstract topological class cannot drive the pipeline

An abstract topological representation `(h¹˙¹, complex dimension)` **cannot generate Yukawa coefficients**: one topology admits infinitely many CY families with different GKZ charges, hypergeometric coefficients, and mirror maps. A moduli that can produce full numerical output must carry real GKZ/period data.

The only moduli in the repository with complete GKZ data that can actually compute results are 5:

| Key | Representation | rank | p | Classical C111(0) |
|---|---|---|---|---|
| `quintic` | X₅ ⊂ P⁴ | 1 | 3 | 5 |
| `sextic` | X₆ ⊂ P(1,1,1,1,2) | 1 | 3 | 3 |
| `octic` | X₈ ⊂ P(1,1,1,1,4) | 1 | 3 | 2 |
| `dectic` | X₁₀ ⊂ P(1,1,1,2,5) | 1 | 3 | 1 |
| `X18` | X18(1,1,1,6,9) CICY | 2 | 3 | 9 |

Pure representations such as `CY4_h11_1` / `CY5_h11_1` have **no corresponding real family**; they can only serve as verification lenses. The backend explicitly rejects them from driving the pipeline (honest boundary, no fabricated data).

Alias compatibility: `CY3_h11_1 → quintic`, `CY3_h11_2 → X18`.

## 3. Implementation: unified moduli backend

New module `moduli_backend.py`, unified interface:

```
get_backend(key) → ModuliBackend
  .yukawa_coeffs(N)    → {(j,k): Fraction}   Yukawa coefficients, constant removed
  .classical()         → Fraction            classical Yukawa term
  .instantons(N,dmax)  → {(j,k): Fraction}   constructive-integer instantons
  .upper_bounds(N,dmax)→ {"j,k": int}         rigorous integer upper bounds
  .envelope_check(...) → envelope contract |n|<=bound
  .rep_name()          → representation name (for S8/S9)
  .as_dict()
```

**Unified convention**: all coefficients/instantons use two-parameter keys `(j,k)`; one-parameter families map to `(j,0)` (k always 0), fully compatible with the existing `"j,k"` string format of `yukawa.json`/`instantons.json` — downstream stages need no data-format changes.

**Zero float**: `Fraction` throughout, constructive integers, no `np.float`.

New module `moduli_verify.py`: generalizes the seven-level formal verification to any family (symbolic A·M=I, Lambert identity, invertibility, constructive integrality, three-way cross, finite-field CRT, target independence). X18 keeps the original `sr_formal_verification` (with authoritative-table three-way cross); other families use the generic version.

## 4. Pipeline after the refactor

All 10 stages pull data from the `--moduli` backend:

- **S1**: `yukawa.json` computed fresh from backend GKZ data, records `moduli`/`classical_yukawa`
- **S2**: `instantons.json` solved by backend coefficient-domain Möbius inversion
- **S3**: X18 uses the original seven-level suite, others use `moduli_verify` seven levels
- **S4**: flux/Kähler potential instanton input comes entirely from the S2 artifact, **hard-coded literature values removed**; one-parameter families use one Kähler channel, two-parameter use two fields
- **S6**: X18 uses MajorRing bounds, others use backend majorant-inversion bounds
- **S7**: X18 uses the original reconstruction cross-check, others use backend GKZ coefficients for independent reconstruction + negative control
- **S8/S9**: representation name resolved from backend `rep_name()` (aliases work), records `moduli`

## 5. Verification: switching `--moduli` really changes all artifacts

Same pipeline, two runs (N=12, dmax=8), artifact comparison:

| Artifact field | X18 | quintic |
|---|---|---|
| rank | 2 | 1 |
| Yukawa coefficient count | 78 | 12 |
| instantons | 36 | 8 |
| classical term | 9 | 5 |
| low-order n_(1,0) | 540 | 2875 |
| n_(1,1) | −1080 | (none for k>0) |
| Kähler channels | 2 | 1 |
| eK sample | 48.4235 | 15.7115 |

`instantons.json` differs term-by-term — proving it is **not snapshot replay**, but the full pipeline truly running for the specified moduli.

`results2/MODULI_QUINTIC/` stores the complete 10-stage artifacts for quintic (including `MODULI_VERIFY.json`), one copy per language, ready to inspect.

## 6. Usage

```bash
# specify quintic, run full pipeline (with S3 verification)
python unified_pipeline.py --moduli quintic --artifacts-dir results2/MODULI_QUINTIC

# other families
python unified_pipeline.py --moduli sextic
python unified_pipeline.py --moduli octic
python unified_pipeline.py --moduli dectic

# X18 (default, preserves original behavior)
python unified_pipeline.py --moduli X18

# a family with no data is explicitly rejected
python moduli_backend.py --moduli CY4_h11_1   # ValueError: no real GKZ data
```

## 7. Honest boundaries

1. This work is **not** "automatically constructing arbitrary moduli from a topological representation" — that requires GKZ charge input, belongs to new-moduli discovery, and is outside this pipeline's scope.
2. To add a moduli beyond these 5, its GKZ/period data (hypersurface weights or CICY configuration) must first be supplied, then registered in `moduli_backend.FAMILIES`.
3. The one-parameter S4 is a single-channel Kähler-potential sampling, physically different from the two-parameter KKLT flux potential; it switches honestly by rank, without fabricating a two-field structure.
4. X18's high-order boundary keys have truncation effects (Möbius inversion missing high-order terms); the interior circle (N−3 margin) is fully integral, and pipeline verification uses the interior scope.
5. The 3 new/modified modules (`moduli_backend.py`, `moduli_verify.py`, `unified_pipeline.py`) are token-for-token isomorphic between Chinese and English, each running independently and reproducing all results.
