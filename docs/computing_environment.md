# Computing environment of the paper runs and how to reproduce them

## Where the results were computed

| | Paper runs (2019–2023) | This repository |
|---|---|---|
| Hardware | Compute Canada (now Digital Research Alliance of Canada) cluster **Cedar**, Intel Xeon E5-2683 v4 "Broadwell" 2.1 GHz nodes, Linux | any Linux/macOS machine; ≥ 32 GB RAM for prostate, more for H&N (Cedar jobs requested 150 GB) |
| Job resources | 1 task, 5 CPU cores (OpenMP), 150 GB memory, 4 h wall time per run (Slurm) | any machine with enough memory for the CORT dose matrices |
| Compiler | GCC with `-O3 -std=c++0x -fopenmp` (cluster standard environment) | any C++17 compiler (GCC ≥ 7, Clang ≥ 10) |
| Linear algebra | Eigen 3 (header only) | Eigen 3.4.0 (downloaded by CMake, SHA-256 pinned) |
| `.mat` reading | MATLAB R2017a MAT-file API (`libmat`, `libmx`) from the cluster's restricted software stack (institutional MATLAB licence) | open-source **matio** (BSD-2) — no MATLAB needed |
| LP/QP solver | IBM ILOG CPLEX 12.6.2 (IBM Academic Initiative licence), only for the "CG with CPLEX" baseline | optional: CPLEX ≥ 12.6 (free academic licence via the IBM Academic Initiative); not needed for CG-FW, CG-BCG or PCG |
| Random numbers | glibc `srand(1)`/`rand()` | `GlibcRand.h`: same glibc sequence on every platform |

Each PCG experiment of Tables 4–5 ran for one hour of wall-clock time; the single-objective
comparisons (Tables 2–3, Appendix H) for 180 s.

## Requirements

* CMake ≥ 3.18, a C++17 compiler with OpenMP
* matio (`brew install libmatio` on macOS, `apt install libmatio-dev` on Debian/Ubuntu,
  `module load matio` or build from source on clusters)
* macOS: `brew install libomp` (OpenMP for Apple Clang)
* Eigen 3.4: found on the system or downloaded automatically. **Eigen 5 is not supported**
  (changed `SparseVector::prune` API).
* optional: CPLEX Optimization Studio for algorithm 3 (`make CPLEX=/path/to/CPLEX_Studio`)

## Expected reproducibility

* The voxel sample, the pricing and every iteration of CG-BCG/CG-FW are deterministic: two runs
  on the same machine produce the same sequence of objective values (checked for this release).
* All experiments stop on **wall-clock time limits**. A faster or slower machine performs more or
  fewer iterations in the same time, so numbers of iterations, columns, non-dominated points and
  final gaps differ from the paper; the qualitative conclusions (CG-BCG vs. CG-FW vs. CPLEX,
  breadth vs. depth, shared vs. independent columns) are what should be compared. To mimic the
  2.1 GHz Broadwell cores, run with 5 threads and, if needed, a proportionally adjusted time limit
  (`--time-limit`).
* With `--max-iterations N` a run stops after N column-generation iterations instead of on time,
  and gives the same result on any computer and with any number of threads (checked for this
  release with 5 and 2 threads). `make sample` uses it.
* The configuration files of the final runs were rebuilt and checked against the recovered run
  logs; the stored voxel-sample files were not preserved, so a regenerated sample (same rates,
  different voxels) can also shift the numbers (see `data/configs/README.md`).
* The CPLEX baseline depends on the CPLEX version.

## Memory and run time measured for this release

Apple M4 Pro, 48 GB, macOS 26, Apple clang 21, 5 threads:

| Run | Wall time | Peak memory |
|---|---|---|
| `make sample` (PCG 60,000 iterations, then CG-BCG 20,000 and CG-FW) | 6.5 min | 7.3 GB |
| full prostate case, PCG (300 s limit) | 5 min | 10.7 GB |
| full prostate case, one weight vector, CG-BCG / CG-FW (120 s) | 2 min each | 5.7 / 6.2 GB |

PCG stores the restricted-master-problem state of every plan (`PCGSolver::transfer_BCG_To_Plan`),
so its memory grows during a run; the paper's one-hour runs requested 150 GB per job on Cedar.
