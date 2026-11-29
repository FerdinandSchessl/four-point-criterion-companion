#!/usr/bin/env python3
"""Evaluation 2: order of the retained samples under the force budget; numerical verification of evaluation 1
(supplement, Sections S5 and S8).

Usage:  evaluation_2.py WORKBOOK OUTPUT_FOLDER [PROCESSES]

  WORKBOOK         workbook A_1_Rohdaten_Gesamt.xlsx of the data set of the tensile tests
  OUTPUT_FOLDER    folder that holds table_evaluation_1.csv; receives table_evaluation_2.csv and log_evaluation_2.txt
  PROCESSES        number of parallel processes (default 14); the results do not depend on it

Arms (column 'arm' of the table):
  R1     tensile records as recorded: factor from the order of the retained samples of the window, force budget
  R1h    the same with the hold removed
  R1+    control: the windows of R1 with a downward jump of ten times the largest budget added to the second half
  N:Z1, N:Z1s, N:Z1v   the three tensile arms of evaluation 1: the critical factor is computed again, a one-switch
         sequence is sought for the budget at the computed factor times (1 + 1e-6) plus 1e-9, and the
         quadruple of every excluded record is tested in exact arithmetic

An exclusion from the order requires that the three inequalities of the returned quadruple hold in exact arithmetic.
"""
import ast
import os
import sys
from collections import Counter
from multiprocessing import Pool

import numpy as np

import common
import four_point
import order
import pair_of_triples
import tensile_records
import tube
import words
from exact import as_fraction

JUMP = 10.0
ARMS_OF_EVALUATION_1 = (('Z1', 'removed', 'secant'), ('Z1s', 'removed', 'steepest'), ('Z1v', 'as recorded', 'secant'))
ENGLISH = {words.EXCLUDED: 'excluded', words.NO_EXACT_CERTIFICATE: 'without exact certificate',
           words.NO_EXCLUSION_FROM_ORDER: 'no exclusion from the order', words.VERIFICATION: 'verification',
           words.NOT_EVALUABLE: 'not evaluable', words.COMPUTATION_ERROR: 'computation error'}


def work(job):
    kind, key = job[0], job[1]
    try:
        if kind == 'order':
            _, _, s, rho, rho_exact = job
            kap, q = order.order_factor(s, rho)
            exact = bool(q is not None and kap > 1 and order.order_certificate_exact(s, rho_exact, q))
            if exact:
                verdict = words.EXCLUDED
            else:
                verdict = words.NO_EXACT_CERTIFICATE if kap > 1 else words.NO_EXCLUSION_FROM_ORDER
            return dict(key=key, n=len(s), factor=kap, quadruple=q, exact=exact, verdict=verdict)
        _, _, t, s, rho, rho_exact, quadruple_1 = job
        kap, q, steps = four_point.critical_factor(t, s, rho)
        level = kap * (1 + 1e-6) + 1e-9
        y = tube.one_switch_sequence(t, s - level * rho, s + level * rho)
        upper = float(np.max(np.abs(y - s) / rho)) if y is not None else float('inf')
        one_switch = bool(y is not None and tube.is_one_switch(t, y))
        exact = None
        if quadruple_1 is not None:
            exact = bool(order.quadruple_certificate_exact(t, s, rho_exact, quadruple_1))
        return dict(key=key, n=len(t), factor=kap, upper=upper, sequence_one_switch=one_switch, steps=steps,
                    exact=exact,
                    verdict=words.VERIFICATION)
    except Exception as error:
        return dict(key=key, verdict=words.COMPUTATION_ERROR, reason=f'{type(error).__name__}: {error}')


def main(workbook_path, folder, processes=14):
    log = common.Log(os.path.join(folder, 'log_evaluation_2.txt'))
    log.check(common.sha256(workbook_path) == common.WORKBOOK_SHA256, 'checksum of the workbook as listed')
    common.check_table(log, folder, 1)
    table_1 = {(row['arm'], row['record']): row
               for row in common.read_table(common.table_path(folder, 1), words.COLUMNS_1)}
    workbook = tensile_records.Workbook(workbook_path)
    names = common.tensile_record_names()
    pair_of_triples.check_earlier_counts(log, workbook, names)
    rows, jobs = {}, []
    for arm, hold in (('R1', 'as recorded'), ('R1h', 'removed')):
        for name in names:
            record = workbook.record(name)
            F, W, _ = tensile_records.samples(record, hold)
            win = tensile_records.window(F, W)
            if win['status'] != 'OK':
                rows[(arm, name)] = dict(arm=arm, record=name, verdict=words.NOT_EVALUABLE, reason=win['reason'])
                continue
            s = win['F']
            rho = tensile_records.budget(s, win['F_max'], record['decimals'])
            rho_exact = tensile_records.budget_exact(s, win['F_max'], record['decimals'])
            rows[(arm, name)] = dict(arm=arm, record=name, F_max=win['F_max'], budget_min=float(rho.min()),
                                     budget_max=float(rho.max()))
            jobs.append(('order', (arm, name), s, rho, rho_exact))
            if arm == 'R1':
                c = len(s) // 2
                s2 = s.copy()
                s2[c:] -= JUMP * float(rho.max())
                i, j, k, l = 0, c - 1, c, len(s) - 1
                planned = min((s2[j] - s2[i]) / (rho[i] + rho[j]), (s2[j] - s2[k]) / (rho[j] + rho[k]),
                              (s2[l] - s2[k]) / (rho[k] + rho[l]))
                rows[('R1+', name)] = dict(arm='R1+', record=name, planned_factor=float(planned))
                jobs.append(('order', ('R1+', name), s2, rho, rho_exact))
    for arm, hold, slope_kind in ARMS_OF_EVALUATION_1:
        for name in names:
            record = workbook.record(name)
            F, W, _ = tensile_records.samples(record, hold)
            win = tensile_records.window(F, W)
            if win['status'] != 'OK':
                continue
            if slope_kind == 'secant':
                slope = tensile_records.secant_slope(win)
            else:
                slope = tensile_records.steepest_slope(win)
            rho = tensile_records.budget(win['F'], win['F_max'], record['decimals'], slope)
            rho_exact = tensile_records.budget_exact(win['F'], win['F_max'], record['decimals'], as_fraction(slope))
            earlier = table_1[(arm, name)]
            quadruple_1 = ast.literal_eval(earlier['quadruple']) if earlier['verdict'] == words.EXCLUDED else None
            rows[('N:' + arm, name)] = dict(arm='N:' + arm, record=name, factor_evaluation_1=float(earlier['lower']),
                                            verdict_evaluation_1=earlier['verdict'])
            jobs.append(('verification', ('N:' + arm, name), win['W'], win['F'], rho, rho_exact, quadruple_1))
    log.say(f'JOBS: {len(jobs)}')
    with Pool(processes) as pool:
        for result in pool.map(work, jobs, chunksize=1):
            rows[result['key']].update({k: v for k, v in result.items() if k != 'key'})
    table = sorted(rows.values(), key=lambda row: (row['arm'], row['record']))
    common.write_table(common.table_path(folder, 2), words.COLUMNS_2, table)

    def arm_rows(a):
        return [row for row in table if row['arm'] == a]

    def excluded(a):
        return {row['record'] for row in arm_rows(a) if row['verdict'] == words.EXCLUDED}
    applicable = [row for row in arm_rows('R1+') if row.get('planned_factor', 0) > 1]
    for a, title in (('R1', 'order of the retained samples, hold kept'),
                     ('R1h', 'order of the retained samples, hold removed'),
                     ('R1+', 'control, added jump')):
        selected = arm_rows(a)
        factors = np.array([row['factor'] for row in selected if 'factor' in row])
        log.say(f'ARM {a} ({title}): records {len(selected)};',
                dict(sorted(Counter(ENGLISH[row['verdict']] for row in selected).items())))
        if len(factors):
            log.say(f'   factor: minimum {factors.min():.4f}, median {np.median(factors):.4f}, maximum {factors.max():.4f}; '
                    f'above 1: {(factors > 1).sum()}; above 0.5: {(factors > 0.5).sum()}; between 0.9 and 1.1: '
                    f'{((factors > 0.9) & (factors < 1.1)).sum()}')
        if a == 'R1+':
            log.say(f'   applicable: {len(applicable)} of {len(selected)}')
    r1, r1h = excluded('R1'), excluded('R1h')
    z1 = {record for (a, record), row in table_1.items() if a == 'Z1' and row['verdict'] == words.EXCLUDED}
    log.say(f'COMPARISON: excluded from the order {len(r1)}; of these excluded in evaluation 1 (arm Z1) {len(r1 & z1)}; '
            f'order only {len(r1 - z1)}; evaluation 1 only {len(z1 - r1)}; R1 equal to R1h: {r1 == r1h} '
            f'(common {len(r1 & r1h)})')
    reproduced, confirmed = True, True
    for a in ('N:Z1', 'N:Z1s', 'N:Z1v'):
        selected = [row for row in arm_rows(a) if 'factor' in row]
        deviation = np.array([abs(row['factor'] - row['factor_evaluation_1']) / max(row['factor_evaluation_1'], 1e-12)
                              for row in selected])
        gap = np.array([row['upper'] - row['factor'] for row in selected])
        relative_gap = gap / np.maximum(np.array([row['factor'] for row in selected]), 1e-12)
        excluded_1 = [row for row in selected if row['verdict_evaluation_1'] == words.EXCLUDED]
        distance = np.array([abs(row['factor'] - 1) for row in selected])
        log.say(f'VERIFICATION {a}: records {len(selected)}; largest relative deviation from the factor of evaluation 1 '
                f'{deviation.max():.1e}; upper side: largest relative gap {relative_gap.max():.1e}; sequence '
                f'passing the numerical one-switch test in '
                f'{sum(1 for row in selected if row["sequence_one_switch"])}; exclusion certificates confirmed exactly '
                f'{sum(1 for row in excluded_1 if row["exact"])} of {len(excluded_1)}; smallest distance of a factor '
                f'from 1: {distance.min():.4f}; largest number of steps of the ascent '
                f'{max(row["steps"] for row in selected)}')
        reproduced &= bool(deviation.max() < 1e-9)
        confirmed &= all(row['exact'] for row in excluded_1)
    log.check(not any(row.get('verdict') == words.COMPUTATION_ERROR for row in table)
              and all(row.get('exact') for row in arm_rows('R1') + arm_rows('R1h') if row['verdict'] == words.EXCLUDED),
              'no computation error; every exclusion from the order has an exact certificate')
    log.check(len(applicable) > 0 and all(row['verdict'] == words.EXCLUDED
                                          and row['factor'] >= row['planned_factor'] * (1 - 1e-12) for row in applicable),
              'control: every applicable added jump is excluded, with a factor of at least (1 - 1e-12) times that '
              'of its quadruple')
    log.check(reproduced, 'factors of evaluation 1 reproduced')
    log.check(confirmed, 'all exclusion certificates of the arms Z1, Z1s and Z1v of evaluation 1 confirmed in exact '
                         'arithmetic')
    common.check_table(log, folder, 2)
    return log.close()


if __name__ == '__main__':
    sys.exit(main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 14))
