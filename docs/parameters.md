# Parameters

All values are those of the paper runs. Command-line values are set by the scripts in
`scripts/`; the others are constants in `src/data/Parameters.cpp` (case block) unless another
file is given.

## Command line

```
build/pcg --data <dir> --case <prostate|hn> --config <file> [options]
```

| Option | Default | Paper value | Meaning |
|---|---|---|---|
| `--data` | (required) | | CORT case folder |
| `--case` | (required) | | `prostate` or `hn` (head-and-neck) |
| `--config` | (required) | `data/configs/*_pcg.txt` (PCG), `*_weighted.txt` (Section 7.2) | case configuration ([format](../data/configs/README.md)); several weight vectors → PCG / Fixed-Weight, one weight vector → that weighted problem only |
| `--algorithm` | `bcg` | `bcg` for PCG and Fixed-Weight; `bcg`, `fw`, `cplex` in Tables 2–3 | CG-BCG, CG-FW or CG with a CPLEX RMP. PCG and Fixed-Weight always use CG-BCG; `fw` and `cplex` are the comparison methods of Section 7.2 and require a configuration with one weight vector |
| `--strategy` | `breadth` | `depth`, `fixed-weight`, `breadth` | depth = approximate sandwich (φ = ε); breadth (φ⁰, reduced by ρ); fixed-weight = only the weight vectors of the configuration file (Section 6). Ignored with one weight vector |
| `--columns` | `shared` | `shared`, `independent` | new weight vectors start from all columns of the neighbouring plan, or from the initial aperture only |
| `--epsilon` (ε) | 10 | 10 | target approximation error |
| `--phi0` (φ⁰) | 200 | 200 | initial target distance of the breadth and Fixed-Weight strategies |
| `--rho` (ρ) | 0.5 | 0.25, 0.5, 0.75 | target-distance reduction rate (Algorithm 1, line 8) |
| `--time-limit` | 3600 | 3600 (PCG), 180 (Section 7.2) | wall-clock limit 𝒯_max in seconds |
| `--threads` | 5 | 5 | OpenMP threads (data reading, pricing); an integer from 1 to 1024 |
| `--series` | 8075 | 8075 | numeric label used in output file names; an integer from 0 to 65535 |
| `--max-iterations` | 0 (no limit) | not used (the paper runs stop on time) | limit on the column-generation iterations over the whole run (all weight vectors together). A run stopped by this limit gives the same result on any computer and with any number of threads; used by `make sample` |

With one weight vector the target distance is 0: column generation runs until one of the
stopping rules below holds or the time limit is reached.

## CG-BCG (paper Section 4.2, supplement Appendix B) — `src/master/BCG.cpp`

| Symbol | Value | Code |
|---|---|---|
| κ (Φ-halving sensitivity) | 3 | `FW_dualGap_acuracy_Q` (BCG constructor) |
| Φ initial | (∇f(x₀)x₀ − min ∇f(x₀))/2 | `FW_dualGapEst_phi = (deltaF_xt - deltaF_wt) / 2` |
| Φ update | Φ ← Φ/2 when the PSP progress < Φ/κ | `bcgStep_afterPricing` |
| line search | bisection on [0,1] (supplement Eq. B.1) | `lineSearchBisection` |
| line-search tolerance | 0.9^(t mod 10), at least 0.05 | `lineSearch_tolerance_base/power/min` |
| line-search initial step | 0.7 (prostate), 0.1 (H&N) | `lineSearch_alpha` |
| ε̂ (gradient-norm tolerance) | 1 | `bcg_tolerance1` |
| max. consecutive iterations without pricing | 50 | `max_nonColumnIterations` |
| CG-FW step | bisection line search on the FW segment, started from 1 − 2/(t+2) (`flag_FW_LS_strategy = 1`, used since 2018); the plain step α_t = 2/(t+2) of the paper text is used with `flag_FW_LS_strategy = 0` | `fwStep_afterPricing` |

## Column generation stopping (per weighted problem) — `PCGSolver::solve`, `continueColumnGeneration`

* gap to the lower bound (Lemma 1) ≤ target distance φ of the plan;
* relative gap ≤ 2 % (`itsEpsilon_Percent_PS`);
* pricing finds no column with negative reduced cost;
* 1,000 columns for one plan (`itsMaxCol_Initial`); 50,000 iterations (`itsMaxIter`);
* time limit (`--time-limit`) or iteration limit (`--max-iterations`, whole run; also stops the PCG loop).

## PCG (paper Section 6, Algorithm 1) — `src/pcg/`

| Item | Value |
|---|---|
| initial weight vectors | (0.001, 0.999), (0.999, 0.001), (0.5, 0.5) (configuration file) |
| target distance of a new point | min φ of the facet's vertices, multiplied by ρ |
| target distance of a dominated edge point | multiplied by 0.8 (`PCGSolver.cpp`, edge-case branch) |
| lower Pareto front | includes the axis-parallel bounding hyperplanes (`flag_lowerParetoFront = 1`) |
| termination | max UPF–LPF gap < ε, or relative gap < 2 %, or time limit |
| Fixed-Weight (`--strategy fixed-weight`) | initial targets φ⁰; then, every iteration, the plan with the largest gap continues column generation (CG-BCG) with its target multiplied by ρ (0.5 in the scripts); no new weight vectors |

## Model / data

| Item | Value | Note |
|---|---|---|
| Σₖ xₖ | 1 | unit simplex (`doseRate_MAX`) |
| intensity scale per column | 1800 (prostate), 20 (H&N) × number of fractions | `doseRate_MAX2`; column dose = scale · D(A) |
| dose per fraction | 2 Gy | number of fractions = ⌈max prescription / 2⌉ (34 / 35) |
| voxel sampling | Appendix F rates, glibc `rand()` with seed 1 | `BCG::sampleVoxels`, `src/data/GlibcRand.h` |
| aperture shapes | one aperture per beam per column, consecutive open beamlets in each MLC row | pricing: `src/pricing` (Romeijn et al. 2005) |
