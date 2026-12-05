#!/usr/bin/env python3
"""Validate a case configuration file the same way MyData::read_GeneralInfo_MOCG
reads it (whitespace-separated tokens), and print a summary. Optionally check
that the CORT data folder contains every file the run will open.

usage: check_config.py <config.txt> [<cort_case_dir>]
"""
import os, sys

def main(path, data_dir=None):
    tok = open(path).read().split()
    it = iter(tok)
    nxt = lambda: next(it)
    ns, dd, beamlet, nobj, nvox = int(nxt()), float(nxt()), float(nxt()), int(nxt()), int(nxt())
    nt = int(nxt())
    print(f'{path}: {ns} beams every {dd:g} deg (gantry {", ".join(str(int(dd*i)) for i in range(ns))}), '
          f'beamlet {beamlet:g} cm, {nobj} objectives, {nvox} grid voxels, {nt} structures')
    names = []; groups = {}
    for _ in range(nt):
        name, obj, w, rate, lo, up, ndvh = nxt(), int(nxt()), float(nxt()), float(nxt()), float(nxt()), float(nxt()), int(nxt())
        for _ in range(ndvh):
            [nxt() for _ in range(4)]
        names.append(name)
        assert 0 <= obj <= nobj, f'{name}: objective {obj} > {nobj}'
        if obj: groups.setdefault(obj, []).append(name)
        kind = 'target' if lo > 0 else 'healthy'
        if w or rate:
            print(f'   {name:16s} {kind:7s} objective={obj} weight={w:g} sampled={rate*100:g}%' + (f' dose>={lo:g} Gy' if lo > 0 else ''))
    nxt()                      # comment token
    nplan = int(nxt()); nxt()  # number of plans, comment token
    for _ in range(nplan):
        pid, k = int(nxt()), int(nxt())
        w = [float(nxt()) for _ in range(k)]
        pen = [float(nxt()) for _ in range(3)]
        assert k == nobj, f'plan {pid}: {k} weights but {nobj} objectives'
        print(f'   plan {pid}: weights {w} (sum {sum(w):g}); penalties over/under/over-target = {pen}')
    for g in sorted(groups): print(f'   objective {g}: {", ".join(groups[g])}')
    print('   mode:', 'PCG (bi-objective Pareto front)' if nplan > 1 else 'single-objective CG')
    if data_dir:
        need = [f'{n}_VOILIST.mat' for n in names] + ['CTVOXEL_INFO.txt']
        for i in range(ns):
            need += [f'Gantry{int(dd*i)}_Couch0_D.mat', f'Gantry{int(dd*i)}_Couch0_BEAMINFO.mat']
        missing = [f for f in need if not os.path.exists(os.path.join(data_dir, f))]
        print('   data folder:', 'all files present' if not missing else f'MISSING {missing}')
        return 1 if missing else 0
    return 0

if __name__ == '__main__':
    if len(sys.argv) < 2: sys.exit(__doc__)
    sys.exit(main(*sys.argv[1:3]))
