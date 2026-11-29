#!/usr/bin/env python3
"""Separate check of the stored one-switch polygons (supplement, Section S8).

Usage:  check_polygons.py WORKBOOK SORPTION_FOLDER OUTPUT_FOLDER [PROCESSES]

  WORKBOOK         workbook A_1_Rohdaten_Gesamt.xlsx of the data set of the tensile tests
  SORPTION_FOLDER  folder with the files Lab*_*.csv of the data set of the sorption records
  OUTPUT_FOLDER    folder that holds table_evaluation_3.csv and the folder polygons written by evaluation_3.py;
                   receives log_check_polygons.txt

For the verification of a polygon this check uses, from the other programs, only the reading of the records, the
removal of the hold with the shift of the later displacements (tensile_records.samples), the windows, the removal of
samples with equal time stamps (sorption_records.strictly_increasing) and the slope of the budget (tensile_records.py,
sorption_records.py); the shifted displacements and the slope are taken in double precision and converted to
fractions. Every other step of the check is carried out here in rational arithmetic, without the modules polygon.py,
order.py and tube.py and without the exact budgets of tensile_records.py. For each polygon:
  (a) the abscissae of the vertices increase strictly, the first is the first sample of the window and the last is its
      last sample, and the stored number of samples is that of the window;
  (b) the slopes of the polygon first do not decrease and then do not increase;
  (c) at EVERY sample of the window the value of the polygon lies between the lower and the upper bound;
  (d) the stored switch sample is a vertex of the polygon, the stored switch value is the value of the polygon there,
      and the slopes do not decrease up to this vertex and do not increase from it on.
No two files may carry the same arm and record, and every file name must be that of its arm and record. The files
must be those of the lines of the table of evaluation 3 that report an exactly verified polygon (the table is read with
common.py and words.py). The workbook and the sorption files are compared with the checksums listed in common.py.
Controls: eight polygons are altered deliberately (the middle vertex is lifted just above the upper bound of its sample)
and must fail; in four further copies the stored switch position or the stored switch value is altered, and these
must fail as well.
"""
import glob
import json
import os
import sys
from collections import Counter
from fractions import Fraction
from multiprocessing import Pool

import common
import sorption_records
import tensile_records
import words

ARMS = (('X:Z1', 'removed', 'secant'), ('X:Z1s', 'removed', 'steepest'), ('X:Z1v', 'as recorded', 'secant'))


def fraction(x):
    return Fraction(repr(float(x)))


def check(job):
    key, t, s, rho_exact, stored, altered = job
    T = [fraction(v) for v in t]
    S = [fraction(v) for v in s]
    LO = [a - b for a, b in zip(S, rho_exact)]
    UP = [a + b for a, b in zip(S, rho_exact)]
    E = [(Fraction(a), Fraction(b)) for a, b in stored['vertices']]
    if altered is True:     # control: lift the middle vertex just above the upper bound of its sample
        k = len(E) // 2
        i_k = T.index(E[k][0])
        E[k] = (E[k][0], UP[i_k] + Fraction(1, 10 ** 9))
    switch_index, switch_value = stored['switch_index'], Fraction(stored['switch_value'])
    if altered == 'position':       # control: the stored switch position is moved by one sample
        switch_index = switch_index + 1 if switch_index + 1 < len(T) else switch_index - 1
    if altered == 'value':          # control: the stored switch value is raised slightly
        switch_value += Fraction(1, 10 ** 9)
    a_ok = (len(E) >= 2 and all(E[i][0] < E[i + 1][0] for i in range(len(E) - 1)) and E[0][0] == T[0]
            and E[-1][0] == T[-1] and stored['n'] == len(T))
    slopes = [(E[i + 1][1] - E[i][1]) / (E[i + 1][0] - E[i][0]) for i in range(len(E) - 1)]
    j = 0
    while j + 1 < len(slopes) and slopes[j] <= slopes[j + 1]:
        j += 1
    b_ok = all(slopes[i] >= slopes[i + 1] for i in range(j, len(slopes) - 1))
    c_ok, k = True, 0
    for i in range(len(T)):
        while k < len(E) - 2 and T[i] > E[k + 1][0]:
            k += 1
        value = E[k][1] + (E[k + 1][1] - E[k][1]) * (T[i] - E[k][0]) / (E[k + 1][0] - E[k][0])
        if not (LO[i] <= value <= UP[i]):
            c_ok = False
            break
    d_ok = False
    if isinstance(switch_index, int) and 0 <= switch_index < len(T):
        at = [i for i, (abscissa, _) in enumerate(E) if abscissa == T[switch_index]]
        if len(at) == 1:
            v = at[0]
            d_ok = (E[v][1] == switch_value and all(slopes[i] <= slopes[i + 1] for i in range(v - 1))
                    and all(slopes[i] >= slopes[i + 1] for i in range(v, len(slopes) - 1)))
    return key, bool(a_ok and b_ok and c_ok and d_ok), (a_ok, b_ok, c_ok, d_ok)


def main(workbook_path, sorption_folder, folder, processes=14):
    log = common.Log(os.path.join(folder, 'log_check_polygons.txt'))
    common.check_inputs(log, workbook_path, common.sorption_files(sorption_folder))
    stored, paths, names_agree = {}, sorted(glob.glob(os.path.join(folder, 'polygons', '*.json'))), True
    for path in paths:
        with open(path) as fh:
            z = json.load(fh)
        names_agree &= os.path.basename(path) == f"{z['arm'].replace(':', '_')}__{z['record']}.json"
        stored[(z['arm'], z['record'])] = z
    reported = [(row['arm'], row['record'])
                for row in common.read_table(common.table_path(folder, 3), words.COLUMNS_3)
                if row['verdict'] == words.EXACT_POLYGON]
    workbook = tensile_records.Workbook(workbook_path)
    jobs = []
    for arm, hold, slope_kind in ARMS:
        for (a, name), z in sorted(stored.items()):
            if a != arm:
                continue
            record = workbook.record(name)
            F, W, _ = tensile_records.samples(record, hold)
            win = tensile_records.window(F, W)
            slope = tensile_records.secant_slope(win) if slope_kind == 'secant' else tensile_records.steepest_slope(win)
            decimals = record['decimals']
            half = Fraction(1, 2) * Fraction(1, 10 ** decimals) if decimals > 0 else Fraction(5, 10000)
            largest = fraction(win['F_max'])
            rho_exact = [Fraction(1, 100) * max(abs(fraction(f)), Fraction(1, 5) * largest) + half
                         + Fraction(1, 50) * fraction(slope) for f in win['F']]
            jobs.append(((arm, name), win['W'], win['F'], rho_exact, z, False))
    for path in common.sorption_files(sorption_folder):
        name = os.path.basename(path)
        if ('X:Z2', name) not in stored:
            continue
        record = sorption_records.read(path)
        win = sorption_records.window(record['time'], record['humidity'], record['temperature'])
        t, m, _ = sorption_records.strictly_increasing(record['time'][win['mask']], record['mass'][win['mask']])
        decimals = record['decimals']
        rho = Fraction(1384, 10000) + (Fraction(1, 2) * Fraction(1, 10 ** decimals) if decimals > 0 else Fraction(0))
        jobs.append((('X:Z2', name), t, m, [rho] * len(t), stored[('X:Z2', name)], False))
    controls = [(('control', job[0][1]), job[1], job[2], job[3], job[4], True) for job in jobs[:5] + jobs[-3:]]
    controls += [(('control of the switch', job[0][1]), job[1], job[2], job[3], job[4], kind)
                 for kind, selected in (('position', jobs[:1] + jobs[-1:]), ('value', jobs[1:2] + jobs[-2:-1]))
                 for job in selected]
    with Pool(processes) as pool:
        results = pool.map(check, jobs + controls, chunksize=1)
    counts = Counter((key[0], ok) for key, ok, _ in results)
    for arm in ('X:Z1', 'X:Z1s', 'X:Z1v', 'X:Z2'):
        log.say(f'ARM {arm}: polygon files {sum(1 for key in stored if key[0] == arm)}; confirmed by this check '
                f'{counts[(arm, True)]}; not confirmed {counts[(arm, False)]}')
    n_altered = sum(1 for control in controls if control[0][0] == 'control')
    n_switch = len(controls) - n_altered
    log.say(f'CONTROL (altered polygons): failed {counts[("control", False)]} of {n_altered}')
    log.say(f'CONTROL (altered switch position or switch value): failed {counts[("control of the switch", False)]} of '
            f'{n_switch}')
    log.check(all(ok for key, ok, _ in results if not key[0].startswith('control')), 'every stored polygon is confirmed')
    log.check(n_altered > 0 and counts[('control', False)] == n_altered, 'every altered polygon fails')
    log.check(n_switch > 0 and counts[('control of the switch', False)] == n_switch,
              'every copy with an altered switch position or switch value fails')
    log.check(len(stored) == len(paths) and names_agree,
              'no two polygon files carry the same arm and record; every file name is that of its arm and record')
    log.check(len(jobs) == len(stored) > 0, 'every polygon file was checked')
    log.check(len(reported) > 0 and len(set(reported)) == len(reported) and set(reported) == set(stored),
              f'the polygon files are those of the {len(reported)} lines of table_evaluation_3.csv that report an '
              f'exactly verified polygon')
    return log.close()


if __name__ == '__main__':
    sys.exit(main(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 14))
