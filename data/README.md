# Data

The experiments use two clinical cases, **prostate** and **head-and-neck (H&N)**, from the
public **CORT** dataset (Common Optimization for Radiation Therapy):

> D. Craft, M. Bangert, T. Long, D. Papp, J. Unkelbach (2014). Shared data for intensity
> modulated radiation therapy (IMRT) optimization research: the CORT dataset.
> *GigaScience* 3:37. <https://doi.org/10.1186/2047-217X-3-37>
>
> Dataset: GigaDB, <https://doi.org/10.5524/100110> (<https://gigadb.org/dataset/100110>)

The prostate files used in the paper are included here; the H&N case is **not redistributed**
(≈ 64 GB for all beams) and must be downloaded from GigaDB. Please cite the CORT paper above
when using these data. This folder contains:

* [`prostate/`](prostate) — the **CORT prostate case** (103 MB): the files read by the
  experiments, unchanged (see section 0b);
* [`configs/`](configs) — the case configuration files of the paper's experiments;
* [`sample/`](sample) — a **small sample of the CORT prostate case** (12 MB) for a quick run
  without downloading anything (`make sample`, see below).

## 0a. Sample (included)

`sample/prostate/` is derived from the CORT prostate case by
[`scripts/tools/make_sample.py`](../scripts/tools/make_sample.py): the 9 beams used in the paper
(gantry 0°, 20°, ..., 160°, couch 0°), the 7 structures with a non-zero weight, and a random
subset of each structure's voxels (fixed seed): PTV-56 and PTV-68 30 %, bladder and rectum 20 %,
femoral heads 10 %, body 0.3 % (10,586 voxels in total). The files keep the CORT format and voxel
indices; the dose matrices contain only the rows of the kept voxels. Its configurations are
`sample/prostate_sample.txt` (PCG, as `configs/prostate_pcg.txt` with sampling rate 1) and
`sample/prostate_sample_weighted.txt` (one weight vector, scenario SC2).

Because the voxels are a subset, objective values and gaps on the sample are not those of the
paper; the sample is meant to show that the code runs and how the methods compare.

```bash
make sample      # ~7 minutes, ~7 GB memory; outputs in results/raw/sample
```

Reference output of this command (Apple M4 Pro, 5 threads): [`results/sample/`](../results/sample).

## 0b. Prostate case (included)

`prostate/` contains, unchanged, the files of the CORT archive `PROSTATE.zip` that the
experiments read: `CTVOXEL_INFO.txt`, the `_VOILIST.mat` file of every structure, and
`Gantry<g>_Couch0_BEAMINFO.mat` / `_D.mat` for g = 0, 20, ..., 160 (the archive also has other
beam angles, not used here). All prostate commands use it by default (`PROSTATE=data/prostate`
in the Makefile); pass `PROSTATE=<dir>` to use another copy.

## 1. Download

1. Open <https://gigadb.org/dataset/100110>, tab **Files**.
2. Head-and-neck: the dose matrices are split over `HN_DIJ_*.zip` (about 1 GB each) plus
   `HN_withoutDij.zip`; unpack them into one folder, e.g. `~/CORT/HeadAndNeck`. What matters is
   that each case folder directly contains the files listed below.
3. Prostate (optional; the files used are already in `prostate/`): `PROSTATE.zip` (1.9 GB);
   unpack it and pass `PROSTATE=<dir>`.

For the experiments only the couch-0° beams at gantry 0°, 20°, ..., 160° and the listed
structures are read, so the full H&N archive is not required if you can download individual files.

## 2. Expected layout of a case folder

```
<case folder>/
  CTVOXEL_INFO.txt                 dose-grid size (read: number of voxels in x, y, z)
  Gantry0_Couch0_D.mat             sparse dose-influence matrix D (voxels x beamlets, Gy/MU)
  Gantry0_Couch0_BEAMINFO.mat      numBeamlets, gantryAngle, couchAngle, x, y, numberNonZerosDij
  Gantry20_Couch0_D.mat
  Gantry20_Couch0_BEAMINFO.mat
  ...                              (gantry 0, 20, 40, ..., 160)
  <STRUCTURE>_VOILIST.mat          1-based voxel indices of each structure listed in the config
```

The structure names that must be present are those of the configuration file:

* prostate (`configs/prostate_pcg.txt`): `Bladder, BODY, Lt_femoral_head, Lymph_Nodes,
  Penile_bulb, prostate_bed, PTV_56, PTV_68, Rectum, Rt_femoral_head`
* H&N (`configs/hn_pcg.txt`): `BRAIN_STEM_PRV, External, BRAIN_STEM, CEREBELLUM, CHIASMA, CTV56,
  CTV63, GTV, LARYNX, LENS_LT, LENS_RT, LIPS, OPTIC_NRV_LT, OPTIC_NRV_RT, PAROTID_LT, PAROTID_RT,
  PTV56, PTV63, PTV70, SPINAL_CORD, SPINL_CRD_PRV, TEMP_LOBE_LT, TEMP_LOBE_RT, TM_JOINT_LT, TM_JOINT_RT`

Check a folder before running (it lists any missing file):

```bash
python3 scripts/tools/check_config.py data/configs/prostate_pcg.txt data/prostate
python3 scripts/tools/check_config.py data/configs/hn_pcg.txt       ~/CORT/HeadAndNeck
# or: make check HN=~/CORT/HeadAndNeck   (prostate: data/prostate by default)
```

The `.mat` files are MATLAB v5 files and are read with the open-source
[matio](https://github.com/tbeu/matio) library (no MATLAB installation needed).

## 3. What we used from CORT and what we changed

| | Prostate | H&N |
|---|---|---|
| Beams used | 9 coplanar beams, gantry 0°–160° every 20°, couch 0° | same |
| Beamlet size | 1 × 1 cm | 0.5 × 0.5 cm |
| Dose grid (voxels) | 184 × 184 × 90 = 3,047,040 | 160 × 160 × 67 = 1,715,200 |
| Prescription | 68 Gy (PTV-68), 56 Gy (PTV-56), 2 Gy/fraction | 70 / 63 / 56 Gy, 2 Gy/fraction |
| Objectives (PCG) | f1 = bladder + rectum, f2 = PTV-68 | f1 = brain stem, chiasma, larynx, lips, parotids, spinal cord; f2 = PTV-70 |

* **Voxel sampling.** To reduce model size, a random subset of the voxels of large healthy
  structures is used (paper Appendix F; [`results/paper/appendixF_voxels.csv`](../results/paper/appendixF_voxels.csv)).
  The sample is drawn per structure by reservoir sampling with the glibc `rand()` sequence
  seeded with 1 (`src/data/GlibcRand.h`), so it is identical on all platforms.
  The paper runs read a stored sample (`Instance_prostate_AggregatedVoxels_100100_6_30000.txt`,
  `Instance_HN_AggregatedVoxels_100100_015Ext2.txt`). These files were not kept; if they are
  placed in the case folder they are used, otherwise the sample is generated.
* **Structure weights, thresholds and objective groups** are given in the configuration files
  (see [`configs/README.md`](configs/README.md)).
* No CORT file is modified.
