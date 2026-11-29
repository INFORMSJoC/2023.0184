# Case configuration files

| File | Used for |
|---|---|
| `prostate_pcg.txt` | PCG, prostate — paper Table 4, Figures 7–9 |
| `hn_pcg.txt` | PCG, head-and-neck — paper Table 5, Figures 10–12 |
| `prostate_weighted.txt` | one weight vector (scenario SC2 of Appendix G), CG-BCG vs. CG-FW vs. CPLEX — Table 2 |
| `hn_weighted.txt` | one weight vector (SC2) — Table 3 |

The `*_weighted.txt` files give one weight per structure. They are written by
`scripts/tools/make_weight_config.py <case> [SC1|SC2|SC3] [file]` from the weights printed in
Appendix G (default SC2, the scenario of Tables 2–3); `make single-* SC=SC1` uses it for the
scenarios of Appendix H. To try other weights, edit the weights line of the file (one value
per objective group, in the order of the groups). `scripts/tools/check_config.py <file>` prints a readable summary of any file.

## Format

Whitespace-separated tokens, read by `MyData::read_GeneralInfo_MOCG` (`src/data/MyData.cpp`).
Comments are not allowed, except the two single-word lines in the plan section.

```
<nbBeams> <degrees between beams> <beamlet size cm> <nbObjectives> <nbVoxels in CORT grid>
<nbStructures>
# one block per structure, in this order (the name must match <name>_VOILIST.mat):
<name> <objective> <weight> <sampling rate> <lower dose> <upper dose> <nbDVH>
<DVH line> ...            # nbDVH lines: <type 0=upper/1=lower> <dose Gy> <volume %> <volume %>
%_nb_Treatment_Plans      # single word
<nbPlans>
%_planID_...              # single word
<planID> <nbObjectives> <w_1> ... <w_nbObjectives> <penaltyOverDose> <penaltyUnderDose> <penaltyOverDoseTumor>
...
```

* **objective** — objective group of the structure (1..nbObjectives), 0 = not in any objective.
  During optimization each structure takes the weight of its group from the plan's weight vector.
* **weight** — structure weight used when the data are read: voxels whose structures all have
  weight 0 are left out of the model, and a voxel in several healthy structures is assigned to
  the one with the largest weight.
* **sampling rate** — fraction of the structure's voxels kept in the model (Appendix F) when the
  voxel sample is generated. For head-and-neck it also normalises the structure's penalty
  (1 / (rate · #voxels)); for prostate the penalty is normalised by #voxels only. 0 = not sampled.
* **lower dose** > 0 marks a target (prescription dose); −1 marks a healthy structure.
  **upper dose** is the overdose threshold of a target.
* **DVH lines** are evaluation criteria reported for the plans; they do not enter the objective.
* **penalties** — λ̄ for healthy-tissue overdose, λ̲ for target underdose, λ̄ for target overdose
  (the voxel penalty ψ of the paper, Eq. (2)).
* **plans** — with **several plans** the program runs PCG and the plans are its initial weight
  vectors (extreme points (0.001, 0.999) and (0.999, 0.001) plus (0.5, 0.5));
  with **one plan** it runs single-objective column generation.

## Provenance of the values (please read)

The configuration files read by the final (2023) code, `GeneralInfo_MOCG_93_3O.txt` (prostate)
and `GeneralInfo_MOCG_29_general.txt` (H&N), were stored with the data on the cluster and were
not preserved. The code, however, prints the configuration it reads, and the Slurm outputs of
the paper's PCG runs (series 8075) were recovered. The `*_pcg.txt` files were first
rebuilt from the sources below and then **checked against those logs**: structures, objective
groups, structure weights, penalties and the three initial plans are identical; for H&N the
sampling rates are identical too.

Prostate sampling rates: the 2023 file had rates 1 (Bladder, Rectum, femoral heads, PTVs) and
0.1 (Body), but the runs read a stored voxel sample of 30,446 voxels, which these rates cannot
have produced (10 % of Body alone is 69,037 voxels); for prostate the rate is used only to
generate a sample. The file therefore uses the Appendix F rates (Bladder/Rectum 50 %, femoral
heads 20 %, Body 1.1 %, PTVs 100 %), which give a sample of about that size. The stored sample
files themselves were not preserved, so a regenerated sample differs voxel by voxel.

Sources of the rebuilt values:

1. the paper: objective groups (Section 7.3), sampling rates (Appendix F), scenario weights (Appendix G);
2. structure weights that the 2023 code set directly in `read_GeneralInfo_MOCG` (moved into the
   files; the code no longer overrides the file):
   * prostate: Bladder 0.5, Body 0.05, femoral heads 0.2, PTV-56 0.9, PTV-68 1, Rectum 0.5;
   * H&N: External 0.89, brain stem 0.97, cerebellum 0.95, chiasma 0.94, larynx 0.93, lips 0.92,
     parotids 0.91/0.90, PTV-56 0.98, PTV-63 0.99, PTV-70 1, spinal cord 0.96, spinal-cord PRV 1;
3. older configuration files of the original repository (not included; `GeneralInfo_MOCG_91_8.txt`,
   `GeneralInfo_MOCG_28_Parotids.txt`): structure lists, dose thresholds, DVH criteria and
   penalties (prostate 1/150/10, H&N 10/15/5);
4. for the weighted files additionally `GeneralInfo_MOCG_26.txt` ("Series 7401-7409", the H&N
   scenario runs, penalties 1/60/1) and `GeneralInfo_MOCG_91_7.txt` (prostate SC1,
   penalties 1/150/10). No logs of the single-objective runs were found, so these files are
   not checked against logs.

Note:
* The single-objective runs of the paper (2019) used a configuration format with one weight per
  structure. Here every weighted structure is its own objective group, which gives the same
  weighted objective.
