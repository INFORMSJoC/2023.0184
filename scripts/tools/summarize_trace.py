#!/usr/bin/env python3
"""Summarise single-objective CG traces at the time levels of Tables 2-3 and
Appendix H (3, 30, 60, 120, 180 s of pricing + RMP time).

usage: summarize_trace.py <trace.csv> [levels...]
Prints one row per level: pricing time, RMP time, objective, #total columns,
#non-zero columns and lower bound of the last iteration within the level.
"""
import csv, sys

def main(path, levels):
    rows = list(csv.DictReader(open(path)))
    rows = [r for r in rows if r['plan'] == '0']
    print('level_s,pricing_time_s,rmp_time_s,objective,total_columns,nonzero_columns,lower_bound')
    for lv in levels:
        sel = [r for r in rows if float(r['pricing_time_s']) + float(r['rmp_time_s']) <= lv]
        if not sel:
            print(f'{lv:g},,,,,,'); continue
        r = sel[-1]
        print(f"{lv:g},{float(r['pricing_time_s']):.2f},{float(r['rmp_time_s']):.2f},{float(r['objective']):.2f},"
              f"{r['total_columns']},{r['nonzero_columns']},{float(r['lower_bound']):.2f}")

if __name__ == '__main__':
    if len(sys.argv) < 2: sys.exit(__doc__)
    main(sys.argv[1], [float(x) for x in sys.argv[2:]] or [3, 30, 60, 120, 180])
