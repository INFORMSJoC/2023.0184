#!/usr/bin/env python3
"""Build the small prostate sample in data/sample/prostate from the full CORT prostate case.

  python3 scripts/tools/make_sample.py <CORT prostate folder> [output folder]

The sample keeps the CORT file format, so the program reads it like the full case:
CTVOXEL_INFO.txt, one <structure>_VOILIST.mat per structure of data/sample/prostate_sample.txt,
and Gantry<g>_Couch0_BEAMINFO.mat / _D.mat for the 9 beams (g = 0, 20, ..., 160). Each
structure keeps a random subset of its voxels (fraction KEEP below, fixed seed); the dose
matrices keep the full voxel grid (same row indices) but only the rows of kept voxels, which
makes them small. Structures with weight 0 in the configuration are not included.

Requires numpy and scipy (pip install numpy scipy). Only needed to rebuild the sample.
"""
import os
import shutil
import sys

import numpy as np
import scipy.io as sio
import scipy.sparse as sp

# fraction of each structure's voxels kept in the sample
KEEP = {
    'Bladder': 0.20,
    'BODY': 0.003,
    'Lt_femoral_head': 0.10,
    'PTV_56': 0.30,
    'PTV_68': 0.30,
    'Rectum': 0.20,
    'Rt_femoral_head': 0.10,
}
GANTRY = range(0, 180, 20)
SEED = 1


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    src = sys.argv[1]
    here = os.path.dirname(os.path.abspath(__file__))
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(here, '..', '..', 'data', 'sample', 'prostate')
    os.makedirs(out, exist_ok=True)
    rng = np.random.default_rng(SEED)

    shutil.copy(os.path.join(src, 'CTVOXEL_INFO.txt'), out)

    kept = []
    for name, frac in KEEP.items():
        v = sio.loadmat(os.path.join(src, f'{name}_VOILIST.mat'))['v'].ravel()
        n = max(1, int(round(frac * v.size)))
        sel = np.sort(rng.choice(v, size=n, replace=False))
        # same variable name and orientation as CORT (column vector of 1-based voxel indices)
        sio.savemat(os.path.join(out, f'{name}_VOILIST.mat'), {'v': sel.reshape(-1, 1).astype(v.dtype)},
                    do_compression=True)
        kept.append(sel)
        print(f'{name:16s} {v.size:7d} -> {n:6d} voxels')
    rows = np.unique(np.concatenate(kept)).astype(np.int64) - 1   # 0-based grid rows

    for g in GANTRY:
        base = f'Gantry{g}_Couch0'
        shutil.copy(os.path.join(src, f'{base}_BEAMINFO.mat'), out)
        D = sio.loadmat(os.path.join(src, f'{base}_D.mat'))['D'].tocsr()
        mask = np.zeros(D.shape[0], dtype=bool)
        mask[rows] = True
        Ds = sp.csr_matrix(D.multiply(mask[:, None])).tocsc()
        Ds.eliminate_zeros()
        sio.savemat(os.path.join(out, f'{base}_D.mat'), {'D': Ds}, do_compression=True)
        print(f'{base}: {D.nnz} -> {Ds.nnz} non-zeros')
    print(f'{rows.size} voxels kept; output in {os.path.relpath(out)}')


if __name__ == '__main__':
    main()
