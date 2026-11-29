# Reference output of `make sample`

Produced on an Apple M4 Pro (macOS 26, Apple clang 21, 5 threads) with the prostate sample in
[`data/sample`](../../data/sample). The runs stop on iteration limits (`--max-iterations`), not on
time, so a re-run gives the **same** objective values, points, columns and gaps on any computer
and with any number of threads; only the times differ. The sample is a subset of the CORT voxels,
so the values are not those of the paper.

| File | Content |
|---|---|
| `MainResults.log` | one summary row per run: PCG (breadth, shared columns, ρ = 0.5, 60,000 CG iterations), then CG-BCG and CG-FW for one weight vector (SC2) |
| `pcg_esn_points.log` | the extreme supported non-dominated points of the PCG run after each PCG iteration (last block = final front): weight vector, CG iterations, apertures, objective values f₁ (bladder + rectum), f₂ (PTV-68), their lower bounds, DVH criteria |
| `bcg_final.csv`, `fw_final.csv` | last row of the CG trace of CG-BCG and CG-FW: iterations, times, objective, lower bound, total and non-zero columns |

PCG summary row: columns 1–8 are the run settings (case, legacy arguments, algorithm,
series, strategy code, ε, φ⁰); then sharing, strategy, ρ, computation time (s, h), iterations,
**# ESN points**, **# apertures of the ESN plans**, **largest gap**, **largest gap (%)**.
Reference: **25 ESN points, 4,774 apertures, largest gap 31.49 (3.95 %)** (about 5 minutes).

Single weight vector (the summary rows of these runs carry no values; see the `*_final.csv` files):

| Method | Iterations | Objective | Lower bound | Columns (non-zero) | Time |
|---|---|---|---|---|---|
| CG-BCG | 20,000 | 422.56 | 409.59 | 499 (249) | about 1 min |
| CG-FW | 999 | 463.30 | 362.89 | 1,000 (1,000) | about 13 s |

CG-FW adds one column per iteration and stops at its 1,000-column limit; CG-BCG reaches a lower
objective with half as many columns.
