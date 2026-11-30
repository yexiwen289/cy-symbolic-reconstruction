# Project Handoff — Symbolic Reconstruction of Calabi–Yau Moduli

## State

The project is complete in the sense that all claimed results are reproducible and their boundaries are explicit. Current X18 frontier: **92 new instanton numbers** at `8≤j+k≤15` (84 cross instantons + 8 known family values), exact Fraction proof (172/172 Yukawa coefficients and 120/120 instanton numbers with denominator 1), 7-prime CRT cross-check with 0 mismatches.

## What exists

- `x18_exact.py` — zero-floating-point Fraction engine (constructive integrality proof).
- `x18_discover.py` — exact discovery driver; `--modular` and `--mpmath` cross-checks.
- `x18_fast.py` — sparse F_p engine, CRT, majorant bounds (`--bounds`).
- `x18_pade.py` — exact-Fraction Padé extrapolation.
- `results2/` — all machine evidence and four X18 reports.
- `PAPER.md` / `README.md` — rewritten bilingual docs.

## What is deliberately not claimed

- No new physics; only a new enumeration in literature-blank orders.
- No formal Coq/Lean proof of engine semantics.
- No X18 monodromy symmetry implementation (`NOT_IMPLEMENTED`).
- No P-recursive recurrence; no local Yukawa coefficient extraction.
- Padé estimates are numerical, not proofs; strict cross-term lower bounds remain trivial.

## Start here

Run `python x18_discover.py 15` for the exact result, then `python x18_fast.py 25 --bounds` and `python x18_pade.py` for the frontier beyond exact computation.
