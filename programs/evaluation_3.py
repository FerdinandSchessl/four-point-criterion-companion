#!/usr/bin/env python3
"""Evaluation 3: pair of triples under the force budget; exact verification of the non-exclusions of evaluation 1
(supplement, Sections S6 and S8).

Usage:  evaluation_3.py WORKBOOK SORPTION_FOLDER OUTPUT_FOLDER [PROCESSES]

  WORKBOOK         workbook A_1_Rohdaten_Gesamt.xlsx of the data set of the tensile tests
  SORPTION_FOLDER  folder with the files Lab*_*.csv of the data set of the sorption records
  OUTPUT_FOLDER    folder that holds table_evaluation_1.csv and table_evaluation_2.csv (the second is only
                   compared with its listed checksum); receives table_evaluation_3.csv, log_evaluation_3.txt
                   and the folder polygons with one file per verified polygon
  PROCESSES        number of parallel processes (default 14); the results do not depend on it

Arms (column 'arm' of the table):
  S6F    tensile records as recorded: score K_6 of the pair of triples under the force budget
  X:Z1, X:Z1s, X:Z1v   records of the three tensile arms of evaluation 1 with a computed factor there and a verdict
         other than "excluded" (thus also "numerically open"): a one-switch polygon is constructed and verified in
         exact arithmetic to lie within the budget at every sample
  X:Z2   the same for the sorption records with the verdict "not excluded" there

Polygon files (JSON): arm, record, n (number of samples of the window), switch_index (position of the switch sample
among the samples, from 0), switch_value and vertices (pairs abscissa, ordinate); switch_value and the coordinates of the
vertices are fractions written as "numerator/denominator", whole numbers without a denominator. The program
check_polygons.py verifies these files without the modules non_exclusion.py, polygon.py and tube.py and without the
exact budgets of tensile_records.py; like this program, it takes the samples, the windows and the slope of the budget
from tensile_records.py and sorption_records.py.
"""
import json
import os
import sys
from collections import Counter
from fractions import Fraction
from multiprocessing import Pool

import numpy as np

import common
import non_exclusion
import pair_of_triples
import sorption_records
import tensile_records
import words
from exact import as_fraction

ARMS_OF_EVALUATION_1 = (('Z1', 'removed', 'secant'), ('Z1s', 'removed', 'steepest'), ('Z1v', 'as recorded', 'secant'))
REASON = {'subset': words.SUBSET_INFEASIBLE, 'no new samples': words.NO_NEW_SAMPLES, 'round limit': words.ROUND_LIMIT}
ENGLISH = {words.NO_EXCLUSION: 'no exclusion', words.EXCLUDED: 'excluded',
           words.PAIR_NOT_DISTINCT: 'samples not distinct',
           words.NOT_EVALUABLE: 'not evaluable', words.EXACT_POLYGON: 'polygon verified exactly',
           words.NO_EXACT_POLYGON: 'no polygon verified', words.COMPUTATION_ERROR: 'computation error'}


def tensile_work(job):
    key, t, s, rho, rho_exact, kap = job
    try:
        result = non_exclusion.tensile_polygon(t, s, rho, rho_exact, kap)
        if result['exact']:
            return dict(key=key, n=len(t), **result)
        return dict(key=key, n=len(t), exact=False, reason=words.NO_POLYGON_THREE_FACTORS)
    except Exception as error:
        return dict(key=key, exact=None, reason=words.ERROR_PREFIX + f'{type(error).__name__}: {error}')


def sorption_work(job):
    key, t, s, rho_value, rho_exact = job
    try:
        T = [as_fraction(v) for v in t]
        S = [as_fraction(v) for v in s]
        result = non_exclusion.sorption_polygon(t, s, T, S, rho_value, rho_exact, 0.9)
        if result['exact']:
            return dict(key=key, n=len(t), **result)
        return dict(key=key, n=len(t), exact=False, reason=REASON[result['failure']], rounds=result['rounds'],
                    n_subset=result['n_subset'])
    except Exception as error:
        return dict(key=key, exact=None, reason=words.ERROR_PREFIX + f'{type(error).__name__}: {error}')


def write_polygon(folder, arm, record, n, polygon):
    path = os.path.join(folder, f"{arm.replace(':', '_')}__{record}.json")
    with open(path, 'w') as fh:
        json.dump(dict(arm=arm, record=record, n=n, switch_index=polygon['switch_index'],
                       switch_value=str(polygon['switch_value']),
                       vertices=[[str(a), str(b)] for a, b in polygon['vertices']]), fh)


def main(workbook_path, sorption_folder, folder, processes=14):
    log = common.Log(os.path.join(folder, 'log_evaluation_3.txt'))
    paths = common.sorption_files(sorption_folder)
    common.check_inputs(log, workbook_path, paths)
    common.check_table(log, folder, 1)
    common.check_table(log, folder, 2)
    table_1 = {(row['arm'], row['record']): row
               for row in common.read_table(common.table_path(folder, 1), words.COLUMNS_1)}
    workbook = tensile_records.Workbook(workbook_path)
    names = common.tensile_record_names()
    pair_of_triples.check_earlier_counts(log, workbook, names)
    rows, tensile_jobs, sorption_jobs = [], [], []
    for name in names:
        record = workbook.record(name)
        F, W, _ = tensile_records.samples(record, 'as recorded')
        win = tensile_records.window(F, W)
        if win['status'] != 'OK':
            rows.append(dict(arm='S6F', record=name, verdict=words.NOT_EVALUABLE))
            continue
        s = win['F']
        rho = tensile_records.budget(s, win['F_max'], record['decimals'])
        rho_exact = tensile_records.budget_exact(s, win['F_max'], record['decimals'])
        score, exact, positions = pair_of_triples.score_with_exact_test(win['W'], s, rho, rho_exact,
            win['w0'], win['L'])
        if score is None:
            verdict = words.PAIR_NOT_DISTINCT
        else:
            verdict = words.EXCLUDED if (score > 1 and exact) else words.NO_EXCLUSION
        rows.append(dict(arm='S6F', record=name, n=len(s), score=score, exact=exact, positions=tuple(positions),
                         verdict=verdict))
    for arm, hold, slope_kind in ARMS_OF_EVALUATION_1:
        for name in names:
            earlier = table_1[(arm, name)]
            if earlier['verdict'] == words.EXCLUDED or earlier['lower'] == '':
                continue
            record = workbook.record(name)
            F, W, _ = tensile_records.samples(record, hold)
            win = tensile_records.window(F, W)
            if slope_kind == 'secant':
                slope = tensile_records.secant_slope(win)
            else:
                slope = tensile_records.steepest_slope(win)
            rho = tensile_records.budget(win['F'], win['F_max'], record['decimals'], slope)
            rho_exact = tensile_records.budget_exact(win['F'], win['F_max'], record['decimals'], as_fraction(slope))
            kap = float(earlier['lower'])
            tensile_jobs.append((('X:' + arm, name), win['W'], win['F'], rho, rho_exact, min(kap, 1.0)))
    for path in paths:
        name = os.path.basename(path)
        earlier = table_1.get(('Z2', name))
        if earlier is None or earlier['verdict'] != words.NOT_EXCLUDED:
            continue
        record = sorption_records.read(path)
        win = sorption_records.window(record['time'], record['humidity'], record['temperature'])
        t, m, _ = sorption_records.strictly_increasing(record['time'][win['mask']], record['mass'][win['mask']])
        decimals = record['decimals']
        half = Fraction(1, 2) * Fraction(1, 10 ** decimals) if decimals > 0 else Fraction(0)
        rho_exact = Fraction(1384, 10000) + half
        sorption_jobs.append((('X:Z2', name), t, m, float(rho_exact), rho_exact))
    log.say(f'JOBS: pair of triples {len(rows)}, polygons for tensile records {len(tensile_jobs)}, polygons for sorption '
            f'records {len(sorption_jobs)}')
    with Pool(processes) as pool:
        results = pool.map(tensile_work, tensile_jobs, chunksize=1) + pool.map(sorption_work, sorption_jobs,
            chunksize=1)
    polygon_folder = os.path.join(folder, 'polygons')
    os.makedirs(polygon_folder, exist_ok=True)
    for result in results:
        arm, name = result.pop('key')
        polygon = result.pop('polygon', None)
        if result.get('exact'):
            verdict = words.EXACT_POLYGON
            write_polygon(polygon_folder, arm, name, result['n'], polygon)
        else:
            verdict = words.COMPUTATION_ERROR if result.get('exact') is None else words.NO_EXACT_POLYGON
        rows.append(dict(arm=arm, record=name, verdict=verdict, **result))
    rows.sort(key=lambda row: (row['arm'], row['record']))
    common.write_table(common.table_path(folder, 3), words.COLUMNS_3, rows)

    def arm_rows(a):
        return [row for row in rows if row['arm'] == a]
    pair = arm_rows('S6F')
    scores = np.array([row['score'] for row in pair if row.get('score') is not None])
    log.say('ARM S6F (pair of triples, force budget, hold kept): records', len(pair), ';',
            dict(sorted(Counter(ENGLISH[row['verdict']] for row in pair).items())))
    log.say(f'   score K_6: minimum {scores.min():.4f}, median {np.median(scores):.4f}, maximum {scores.max():.4f}; positive: '
            f'{(scores > 0).sum()}; above 1: {(scores > 1).sum()}; above 0.5: {(scores > 0.5).sum()}')
    for a in ('X:Z1', 'X:Z1s', 'X:Z1v', 'X:Z2'):
        selected = arm_rows(a)
        log.say(f'ARM {a} (exact polygons for the records selected from evaluation 1): records {len(selected)};',
                dict(sorted(Counter(ENGLISH[row['verdict']] for row in selected).items())),
                '; without verified polygon:', sorted(row['record'] for row in selected
                                                      if row['verdict'] != words.EXACT_POLYGON)[:12],
                '; largest number of rounds', max([row.get('rounds') or 0 for row in selected] or [0]),
                '; largest subset', max([row.get('n_subset') or 0 for row in selected] or [0]))
    log.check(not any(row['verdict'] == words.COMPUTATION_ERROR for row in rows), 'no computation error')
    common.check_table(log, folder, 3)
    return log.close()


if __name__ == '__main__':
    sys.exit(main(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 14))
