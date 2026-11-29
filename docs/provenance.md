# Provenance: paper ↔ code

## Paper results ↔ commands

Raw outputs go to `results/raw/<case>_<experiment>/` (`PCG_RESULTS_DIR`).

| Paper | Command | Configuration |
|---|---|---|
| Table 2 (prostate SC2) | `make single-prostate` (add `CPLEX=<dir>` for the CPLEX columns) | `prostate_weighted.txt` (SC2), `--algorithm bcg / fw / cplex`, 180 s |
| Appendix H Tables H.1–H.2 (prostate SC1, SC3) | `make single-prostate SC=SC1` (or `SC3`) | written by `scripts/tools/make_weight_config.py` |
| Table 3 (H&N SC2), Appendix H Tables H.3–H.4 | `make single-hn HN=<dir>` (`SC=SC1`, `SC=SC3`) | `hn_weighted.txt` |
| Table 4, Figures 7–9 (prostate PCG) | `make pcg-prostate` | `prostate_pcg.txt`, ε = 10, φ⁰ = 200, ρ ∈ {0.25, 0.5, 0.75}, 1 h |
| Table 5, Figures 10–12 (H&N PCG) | `make pcg-hn HN=<dir>` | `hn_pcg.txt`, ε = 10, φ⁰ = 200 |
| Table 1 (case parameters) | CORT paper, Table 1 | — |
| Appendix F (voxels), G (weights) | `results/paper/appendixF_voxels.csv`, `appendixG_scenario_weights.csv` | used in `data/configs` |

Table rows → outputs:
* Tables 2–3 / H: `<out>/time_levels.csv` (written by `scripts/tools/summarize_trace.py` from
  `Instance_*_trace.csv`): pricing time, RMP time, objective, total and non-zero columns, LB at
  3, 30, 60, 120, 180 s of pricing + RMP time.
* Tables 4–5: one row per run in `<out>/MainResults.log`: computation time, iterations,
  #ESN points, #apertures of the ESN plans, max gap, max gap (%); the non-dominated points and the
  LPF/UPF are in `Instance_*_ParetoSurface_total*.log` and `*_ParetoSurface_detail_BCG.log`.
* The **Fixed-Weight** rows (Tables 4–5, rows 2 and 7) were produced during the revision with a
  separate implementation that was not preserved. This archive re-implements the strategy as
  described in Section 6 (`--strategy fixed-weight`, see `docs/parameters.md`); it is run by the
  same scripts, but its numbers were not produced by the code used for the paper.

The reported paper numbers are in [`results/paper/`](../results/paper); re-runs give close,
not identical, values (wall-clock time limits, regenerated voxel sample; see
[`computing_environment.md`](computing_environment.md)).

## Paper concepts ↔ code

| Paper | Code |
|---|---|
| DAO model, voxel penalty ψ (Eq. 2), objectives f₁, f₂ | `src/master/BCG.cpp`: `setPlanObjective(_PS)`, `evaluateObjective`, `updateViolationsAndObjective`, `transfer_obj_o` |
| Restricted master problem as unit-simplex problem (Eq. 4) | `src/master/BCG.cpp` (`mpGamma_dense` = x, `addApertureColumn`) |
| Pricing subproblem (Eq. 6), Romeijn et al. (2005): per MLC row the run of consecutive beamlets with the most negative total price, O(n_b) per row, no interdigitation constraint | `PCGSolver::pricing_aperture` → `src/pricing/AperturePricing.cpp` (`generateAperture`, `generateAperture_perObjective`) |
| CG-FW (Section 4.1, Algorithm A.1) | `BCG::fwStep_beforePricing` (first iteration), `BCG::fwStep_afterPricing` |
| CG-BCG (Section 4.2, Algorithm B.1) | `BCG::bcgStep_beforePricing` (first iteration), `BCG::bcgStep_afterPricing`; line search `lineSearchBisection` |
| CG with CPLEX (Section 7.2 baseline) | `BCG::buildRMP_CPLEX`, `setPlanObjective_CPLEX`, `addApertureColumn_CPLEX`, `cplexStep` (`#ifdef PCG_WITH_CPLEX`) |
| Lower bound (Lemma 1) | `value_LB`, `value_LB_o` updated in `bcgStep_afterPricing`; plan gap `Plan::itsGap` |
| PCG main loop (Algorithm 1) | `PCGSolver::solve` (initial points + PCG loop), `continueColumnGeneration` (CG-BCG for a selected point with target φ) |
| Upper Pareto front, ESN points, facets | `src/pcg/Pareto_MOCG.cpp` (`insertNonDominated`, `insertExtremeSupported`, `check_extreme`), `Facet`, `computeFacetWeights` (facets and their normal vectors) |
| Lower Pareto front (Lemmas 2–3) | `src/pcg/LowerParetoFront.cpp`, `LB_struct`, `PCGSolver::computeFacetLowerBoundPoints`, `Pareto_MOCG::addFacetLowerBoundLines` |
| Point gap / facet gap (Step 4) | `Pareto_MOCG::findLargestPointGap`, `findLargestFacetGap` |
| Dominated edge case (Step 3) | negative-weight facet handling in `solve` (`plan_negative_weight_extreme`) |
| Shared / independent columns | `MyData::addPlan_sharedColumns` (`--columns shared`, internal codes 1x), `addPlan_independentColumns` (`independent`, 2x) |
| Depth / breadth strategy | initial φ = ε (depth, codes 10/20) or φ⁰ (breadth, 11/21); reduction by ρ in `solve` |
| Fixed-Weight strategy | codes 12/22: `solve` (`fixedWeight`) always continues the plan with the largest gap (CG-BCG) |
| Voxel sampling (Appendix F) | `BCG::sampleVoxels`, `selectKItems`, `src/data/GlibcRand.h` |
| CORT data reading | `MyData::readMyData_MOCG`, `src/data/MatFileReader.cpp` |

Functions whose names carried version numbers (e.g. `solveBCG_MOCG134`, `CG_continue_50`) were
renamed after what they do; [`renamed_functions.md`](renamed_functions.md) lists old → new names
for comparison with the development history (tag `paper-original-2023`). Class and member names
are otherwise those of the original code.

## What was changed relative to the code used for the paper

The development repository (branch `ijoc-cleanup`, starting from tag `paper-original-2023`,
May 2023) records every step. In summary:

1. **Removed** code of two other projects in the same repository (VMAT arc-based planning,
   the "Kerem" and TROTS datasets), unused algorithm variants, unreachable and unreferenced
   functions and class members (found by a call graph, by reference counts and by coverage
   runs of every paper configuration), the unused arc/heap classes of the VMAT model,
   commented-out code, the MATLAB dose export, unused parameters and members of the VMAT model
   (gantry and leaf speeds, arc times, sector duals, column fixing, which was never active), and
   the leaf-position graph of the VMAT model
   (`GraphTotal`, built at start-up but not used by the IMRT pricing). About 81,000 → 15,000
   lines of code.
2. **Folded** branches that are constant in the paper runs (case ∈ {prostate, H&N},
   algorithm ∈ {1, 2, 3}, PCG strategies 10/11/20/21, quadratic objective, test flags off). Algorithmic code was not
   rewritten.
3. **Dependencies:** MATLAB `libmat` → matio (same values and variable order); CPLEX optional;
   Eigen pinned to 3.4.0 (two explicit `bool → double` casts in sparse products).
4. **Inputs:** structure weights moved from code into the configuration files; named
   command-line options with defaults (`--algorithm bcg` etc.; the original positional form was
   removed); optional `--max-iterations` limit for runs reproducible on any computer; output
   folder via `PCG_RESULTS_DIR`;
   missing stored voxel sample → sample generated (portable glibc `rand()`).
5. **Outputs:** added a per-iteration CSV trace for the single-objective tables.
6. **Added** the Fixed-Weight strategy (12/22), see above.
7. Fixed latent issues without effect on the paper runs: dangling variable-name pointer in
   `outMat`; loop bound `capacity()` → `size()` when reading beamlet coordinates; a block that
   copied plan weights into unused parameters by fixed structure index (out of bounds for
   configurations with fewer structures); `flag_select_new` read before initialisation (now 1,
   the value it had at first use in all test runs); reading `itsFacets[-1]` when no facet is
   active (the largest point gap is then used); printing a non-existent new aperture.
   CPLEX objective (`setPlanObjective_CPLEX`): the three penalties were read as structure weights
   number nbT, nbT+1, nbT+2, a layout of the older configuration format (2019, when Tables 2–3
   were computed); in the current format this read past the end, so the plan's penalty
   accessors are used now (not compiled here: no CPLEX installation).
   CG-FW / CPLEX with several weight vectors now stop with a message (PCG needs the
   per-objective lower bounds of CG-BCG).
8. **Summary row** (`MainResults.log`): the number of ESN points and their apertures are now
   counted per plan. The original code indexed plans with Pareto-solution indices, which is
   correct only while no plan has been continued (depth runs) and otherwise counts stale
   solutions or reads outside the plan list; the ESN and aperture columns of Tables 4–5 for
   the breadth runs may have been affected.

**Verification.** After every step, CG-BCG within PCG (H&N, 9 beams, 3 initial plans, breadth
strategy) and single-objective CG-FW were run on CORT H&N data and the full sequence of objective
values (thousands of iterations) and the voxel sample were compared with the first cleaned
build: identical. The CPLEX path compiles only with a CPLEX installation and could not be
re-tested here; its code was left unchanged apart from the preprocessor guards.

## Known gaps and discrepancies

* Configuration files of the final runs were lost and were rebuilt (`data/configs/README.md`).
  The stored voxel samples were lost; a regenerated sample has about the same size but
  different voxels.
* Fixed-Weight strategy: re-implemented (see above).
* CG-FW step: the code uses a bisection line search on the FW segment (`flag_FW_LS_strategy = 1`);
  the paper text describes the step 2/(t+2).
