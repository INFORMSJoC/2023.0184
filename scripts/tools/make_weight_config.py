#!/usr/bin/env python3
"""Write the configuration of the weighted (single weight vector) problem of
paper Section 7.2: one weight per structure, taken from a scenario of online
supplement Appendix G (SC2, the scenario of Tables 2-3, by default).

  scripts/tools/make_weight_config.py <prostate|hn> [SC1|SC2|SC3] [output file]

Without an output file it writes data/configs/<case>_weighted.txt. In the
configuration format every structure with a non-zero weight is its own
objective group, so the plan's weight vector is the Appendix G column. Voxel
sampling rates are those of Appendix F. Structure order, dose thresholds and
DVH reporting criteria are those of the PCG configurations. To try other
weights, edit the tuples below (or the weights line of the written file).
"""
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', '..', 'data', 'configs')

# name, sampling rate (App. F), lower thr, upper thr, DVH lines, weights (SC1, SC2, SC3) as printed in App. G
PROSTATE = [
    ('Bladder',         0.5,   -1, 0,    ['0 40 70 70', '0 65 50 50'],             (0.10, 0.37, 0.01)),
    ('BODY',            0.011, -1, 0,    [],                                       (0.01, 0.01, 0.01)),
    ('Lt_femoral_head', 0.2,   -1, 0,    ['0 50 1 1'],                             (0.05, 0.01, 0.01)),
    ('Lymph_Nodes',     0,     -1, 0,    [],                                       None),
    ('Penile_bulb',     0,     -1, 0,    [],                                       None),
    ('prostate_bed',    0,     -1, 0,    [],                                       None),
    ('PTV_56',          1,     56, 74.8, ['1 56 95 95'],                           (0.20, 0.10, 0.10)),
    ('PTV_68',          1,     68, 74.8, ['1 68 95 95', '0 74.8 1 1'],             (0.49, 0.49, 0.49)),
    ('Rectum',          0.5,   -1, 0,    ['0 30 80 80', '0 50 50 50', '0 65 25 25'], (0.10, 0.01, 0.37)),
    ('Rt_femoral_head', 0.2,   -1, 0,    ['0 50 1 1'],                             (0.05, 0.01, 0.01)),
]
HN = [
    ('BRAIN_STEM_PRV', 0,    -1, 0,    [],                          None),
    ('External',       0.01, -1, 0,    [],                          (0.01, 0.01, 0.01)),
    ('BRAIN_STEM',     1,    -1, 0,    ['0 60 1 1'],                (0.10, 0.08, 0.14)),
    ('CEREBELLUM',     1,    -1, 0,    ['0 60 1 1'],                (0.05, 0.03, 0.07)),
    ('CHIASMA',        1,    -1, 0,    ['0 60 1 1'],                (0.05, 0.04, 0.07)),
    ('CTV56',          0,    56, 999,  [],                          None),
    ('CTV63',          0,    63, 999,  [],                          None),
    ('GTV',            0,    70, 999,  [],                          None),
    ('LARYNX',         1,    -1, 0,    ['0 60 1 1'],                (0.07, 0.04, 0.10)),
    ('LENS_LT',        0,    -1, 0,    [],                          None),
    ('LENS_RT',        0,    -1, 0,    [],                          None),
    ('LIPS',           1,    -1, 0,    ['0 60 1 1'],                (0.07, 0.04, 0.10)),
    ('OPTIC_NRV_LT',   0,    -1, 0,    [],                          None),
    ('OPTIC_NRV_RT',   0,    -1, 0,    [],                          None),
    ('PAROTID_LT',     1,    -1, 0,    ['0 50 20 20'],              (0.07, 0.04, 0.03)),
    ('PAROTID_RT',     1,    -1, 0,    ['0 50 20 20'],              (0.07, 0.04, 0.09)),
    ('PTV56',          1,    56, 62,   ['1 56 95 95', '0 76.3 1 1'], (0.06, 0.10, 0.04)),
    ('PTV63',          1,    63, 70,   ['1 63 95 95', '0 76.3 1 1'], (0.12, 0.20, 0.08)),
    ('PTV70',          1,    70, 74.9, ['1 70 95 95', '0 76.3 1 1'], (0.23, 0.30, 0.20)),
    ('SPINAL_CORD',    1,    -1, 0,    [],                          (0.10, 0.08, 0.13)),
    ('SPINL_CRD_PRV',  0,    -1, 0,    ['0 48 1 1'],                None),
    ('TEMP_LOBE_LT',   0,    -1, 0,    [],                          None),
    ('TEMP_LOBE_RT',   0,    -1, 0,    [],                          None),
    ('TM_JOINT_LT',    0,    -1, 0,    [],                          None),
    ('TM_JOINT_RT',    0,    -1, 0,    [],                          None),
]
CASES = {
    # header: nbSectors, degrees between beams, beamlet size (cm), nbVoxels in the CORT grid
    'prostate': (PROSTATE, (9, 20, 1, 3047040), (1, 150, 10)),
    'hn':       (HN,       (9, 20, 0.5, 1715200), (1, 60, 1)),
}

def write(case, sc, path):
    structs, (ns, dd, bl, nv), pen = CASES[case]
    weighted = [s for s in structs if s[5] is not None]
    lines = [f'{ns} {dd} {bl} {len(weighted)} {nv}', str(len(structs))]
    obj = 0; plan_w = []
    for name, rate, lo, up, dvh, w in structs:
        if w is None:
            lines.append(f'{name:16s} 0 0 0 {lo} {up} {len(dvh)}')
        else:
            obj += 1; plan_w.append(w[sc])
            lines.append(f'{name:16s} {obj} {w[sc]} {rate} {lo} {up} {len(dvh)}')
        lines += dvh
    lines += ['%_nb_Treatment_Plans', '1',
              '%_planID_nbObjectives_weights_penaltyOverDose_penaltyUnderDose_penaltyOverDoseTumor',
              ' '.join(['1', str(len(plan_w))] + [str(x) for x in plan_w] + [str(p) for p in pen])]
    open(path, 'w').write('\n'.join(lines) + '\n')
    print('wrote', os.path.relpath(path), 'sum of weights =', round(sum(plan_w), 4))

if __name__ == '__main__':
    if len(sys.argv) < 2 or sys.argv[1] not in CASES:
        sys.exit(__doc__)
    case = sys.argv[1]
    scenario = sys.argv[2] if len(sys.argv) > 2 else 'SC2'
    if scenario not in ('SC1', 'SC2', 'SC3'):
        sys.exit('scenario must be SC1, SC2 or SC3')
    path = sys.argv[3] if len(sys.argv) > 3 else os.path.join(OUT, f'{case}_weighted.txt')
    write(case, int(scenario[2]) - 1, path)
