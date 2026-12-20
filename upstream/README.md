# Earlier audits of the β = 0.56 calculation

The manuscript uses the corrected Schur and energy-triangle calculations. The original eight-star derivation and the two follow-up audits are included as selected excerpts for tracing those corrections. The original continuation uses the historical value γ = 0.020. The corrected local estimate gives the heat-bath bound γ ≥ 0.004. Applying the continuation with that input remains a separate review question.

| Record | Relevant content |
| --- | --- |
| [Initial derivation](evidence/ASTR20.md) | The local cell, non-Gaussian block comparison, Wilson angle bound and proposed continuation. Its original radicand and associated gap constants must be read with the following two corrections. |
| [Double-projection correction](evidence/RED17.md) | The omitted term in the initial radicand and the corrected decomposition. |
| [Full energy-triangle check](evidence/RED20.md) | The boundary-only coverage gap and the follow-up two-dimensional check. |
| [Earlier transfer sweep](evidence/ASTR19-transfer.md) | The source of the Chebyshev-filter argument. The example at the end of the excerpt comes from a different calculation. |

The complete earlier audit also covers other results. This repository includes its two standalone Arb checks for β = 0.56. They were reproduced with Python 3.9.6 and python-flint 0.6.0. Use a separate environment with those versions and run the following from the repository root.

```sh
python3 -IB upstream/sol_schur_audit.py
python3 -IB upstream/sol_wil_audit.py
```

[Reference output for these two checks](arb-beta056.log). The Schur script also prints a conditional transfer-gap calculation. The passage from the local bounds to a physical transfer-matrix gap requires the analytic steps discussed in the manuscript.

## Source identifiers

These SHA-256 values identify the complete source records from which the excerpts were taken. The repository's root manifest checks the included excerpts and scripts.

| Internal record | SHA-256 of the complete source |
| --- | --- |
| ASTR-19 | `df335dc77352b7647bbc9b2d468979fec0c29e785fea379db55d350c83de5dd2` |
| ASTR-20 | `7eb6c8cd94565810fc1e1978c35291432d562a59c0df529704d6a69bd9ce9a46` |
| RED-17-GEM | `7d5a65fd7def6e4600d4b4d2901ffd71deab4a9d20f84ff224831ba5ed34fb89` |
| RED-20-GEM | `2a94bee53563e1e71bfc26e5c13b43f683863b0d913162028b5c6bb57a6f38db` |
