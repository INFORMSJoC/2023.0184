# Results

* [`paper/`](paper) — the numbers reported in the paper and online supplement, as CSV (these
  are the reference values; re-runs give close, not identical, numbers):
  * `table2_prostate_SC2.csv`, `table3_hn_SC2.csv` — CPLEX vs. CG-FW vs. CG-BCG (Section 7.2)
  * `appendixH_{prostate,hn}_SC{1,3}.csv` — the same for scenarios SC1 and SC3 (Appendix H)
  * `table4_prostate_pcg.csv`, `table5_hn_pcg.csv` — PCG strategies (Section 7.3)
  * `appendixF_voxels.csv` — voxels per structure and sampling rates (Appendix F)
  * `appendixG_scenario_weights.csv` — structure weights of SC1–SC3 (Appendix G)
* [`sample/`](sample) — reference output of `make sample` (prostate sample in `data/sample`).
* `raw/` — created by the scripts in [`../scripts`](../scripts) (not under version control).

Column meanings follow the paper tables. In the PCG tables, *ND* = non-dominated points,
*ESN* = extreme supported non-dominated points, *apertures* = total number of apertures of the
ESN plans, *max gap* = largest distance between the upper and lower Pareto fronts.

See [`../docs/provenance.md`](../docs/provenance.md) for how each table is produced and
[`../docs/computing_environment.md`](../docs/computing_environment.md) for why re-runs give
close, not identical, numbers (wall-clock time limits).
