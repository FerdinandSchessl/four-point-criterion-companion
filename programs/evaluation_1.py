#!/usr/bin/env python3
"""Evaluation 1: four-point criterion with the recorded displacements as abscissae (supplement, Section S4).

Usage:  evaluation_1.py WORKBOOK SORPTION_FOLDER OUTPUT_FOLDER [PROCESSES]

  WORKBOOK         workbook A_1_Rohdaten_Gesamt.xlsx of the data set of the tensile tests
  SORPTION_FOLDER  folder with the files Lab*_*.csv of the data set of the sorption records
  OUTPUT_FOLDER    receives table_evaluation_1.csv (one line per record and arm) and log_evaluation_1.txt
  PROCESSES        number of parallel processes (default 14); the results do not depend on it

Arms (column 'arm' of the table):
  Z1     tensile records, hold removed, budget with the secant slope of the window (main variant)
  Z1s    tensile records, hold removed, budget with the steepest chord slope
  Z1v    tensile records as recorded (hold kept), budget with the secant slope
  Z2     sorption records
  Z1+    control: the windows of Z1 with a downward jump of ten times the largest budget added to the second half
  Z2+    control: the same for the windows of Z2

For each window the critical factor is computed in double precision. The verdict is "excluded" if the factor exceeds 1
and the returned quadruple has a factor above 1 in direct computation. For a tensile window it is "not excluded" if the
factor is at most 1 and a sequence is found whose largest ratio |y_i - s_i| / rho_i is at most 1 + 1e-9 and which
passes the numerical test of the one-switch form (tube.is_one_switch); for a sorption window, if the lower and the
upper value of four_point.critical_factor_long are both at most 1 (the one-switch form is not tested there). The
tensile windows are evaluated with all samples at once; the sorption windows, which contain up to several hundred
thousand samples, through subsets with exchange (four_point.critical_factor_long).
"""
import os
import sys
from collections import Counter
from multiprocessing import Pool

import numpy as np

import common
import four_point
import pair_of_triples
import sorption_records
import tensile_records
import tube
import words

JUMP = 10.0     # control: jump of JUMP times the largest budget of the window
TENSILE_ARMS = (('Z1', 'removed', 'secant'), ('Z1s', 'removed', 'steepest'), ('Z1v', 'as recorded', 'secant'))
TITLES = (('Z1', 'tensile records, hold removed, secant slope'),
          ('Z1s', 'tensile records, hold removed, steepest chord slope'),
          ('Z1v', 'tensile records, hold kept, secant slope'),
          ('Z2', 'sorption records'),
          ('Z1+', 'control, tensile records with added jump'),
          ('Z2+', 'control, sorption records with added jump'))
ENGLISH = {words.EXCLUDED: 'excluded', words.NOT_EXCLUDED: 'not excluded', words.NUMERICALLY_OPEN: 'numerically open',
           words.NOT_EVALUABLE: 'not evaluable', words.CERTIFICATE_MISSING: 'certificate missing',
           words.COMPUTATION_ERROR: 'computation error', words.EARLIER_EXCLUDED: 'excluded',
           words.EARLIER_NO_ORDER: 'no concave-convex order',
           words.EARLIER_WITHIN_BOUND: 'within the bound, or examination not possible'}


def evaluate(job):
    """One job (key, mode, t, s, rho). mode 'all': all samples at once; mode 'long': subsets with exchange."""
    key, mode, t, s, rho = job
    out = {'key': key, 'n': int(len(t))}
    try:
        if mode == 'all':
            kap, q, steps = four_point.critical_factor(t, s, rho)
            out.update(lower=kap, upper=kap, quadruple=q, n_subset=int(len(t)), rounds=steps, converged=True)
            if kap <= 1.0:
                y = tube.one_switch_sequence(t, s - rho, s + rho)
                out['upper'] = float(np.max(np.abs(y - s) / rho)) if y is not None else float('inf')
                out['sequence_verified'] = bool(y is not None and out['upper'] <= 1.0 + 1e-9
                                                and tube.is_one_switch(t, y))
        else:
            r = four_point.critical_factor_long(t, s, rho)
            out.update(lower=r['lower'], upper=r['upper'], quadruple=r['quadruple'], n_subset=r['n_subset'],
                       rounds=r['rounds'], converged=r['converged'])
            out['sequence_verified'] = bool(r['upper'] <= 1.0) if r['lower'] <= 1.0 else None
        if out.get('quadruple') is not None:
            out['factor_quadruple'] = float(four_point.quadruple_factor(t, s, rho, out['quadruple']))
        if out['lower'] > 1.0:
            confirmed = out.get('factor_quadruple', 0.0) > 1.0
            out['verdict'] = words.EXCLUDED if confirmed else words.CERTIFICATE_MISSING
        elif out['upper'] <= 1.0 + 1e-9 and out.get('sequence_verified'):
            out['verdict'] = words.NOT_EXCLUDED
        else:
            out['verdict'] = words.NUMERICALLY_OPEN
    except Exception as error:
        out['verdict'] = words.COMPUTATION_ERROR
        out['reason'] = f'{type(error).__name__}: {error}'
    return out


def with_jump(key, mode, t, s, rho):
    """Control: downward jump of JUMP times the largest budget from the middle of the window on.
    Returns (job, quadruple around the jump, factor of that quadruple)."""
    c = len(t) // 2
    s2 = s.copy()
    s2[c:] -= JUMP * float(np.max(rho))
    q0 = (c - 2, c - 1, c, c + 1)
    return (key, mode, t, s2, rho), q0, float(four_point.quadruple_factor(t, s2, rho, q0))


def tensile_jobs(workbook, names, rows, jobs):
    for arm, hold, slope_kind in TENSILE_ARMS:
        for name in names:
            record = workbook.record(name)
            F, W, hold_word = tensile_records.samples(record, hold)
            win = tensile_records.window(F, W)
            outcome = pair_of_triples.earlier_examination_tensile(win, record['decimals'])['outcome']
            if win['status'] != 'OK':
                rows[(arm, name)] = dict(arm=arm, record=name, verdict=words.NOT_EVALUABLE, reason=win['reason'])
                continue
            if slope_kind == 'secant':
                slope = tensile_records.secant_slope(win)
            else:
                slope = tensile_records.steepest_slope(win)
            rho = tensile_records.budget(win['F'], win['F_max'], record['decimals'], slope)
            rows[(arm, name)] = dict(
                arm=arm, record=name, n=len(win['W']), F_max=win['F_max'], L=win['L'], slope=slope,
                budget_min=float(rho.min()), budget_max=float(rho.max()),
                pair_score=pair_of_triples.score(win['W'], win['F'], rho, win['w0'], win['L']),
                earlier_outcome=outcome, hold=hold_word)
            jobs.append(((arm, name), 'all', win['W'], win['F'], rho))
            if arm == 'Z1':
                job, q0, k0 = with_jump(('Z1+', name), 'all', win['W'], win['F'], rho)
                rows[('Z1+', name)] = dict(arm='Z1+', record=name, n=len(win['W']), planned_factor=k0)
                jobs.append(job)


def sorption_jobs(paths, rows, jobs, log):
    earlier = Counter()
    for path in paths:
        name = os.path.basename(path)
        record = sorption_records.read(path)
        t, rh, tp, m = record['time'], record['humidity'], record['temperature'], record['mass']
        outcome = pair_of_triples.earlier_examination_sorption(record)
        earlier[outcome['outcome']] += 1
        if len(t) != len(record['time_of_mass']) or len(t) < sorption_records.MIN_SAMPLES:
            rows[('Z2', name)] = dict(arm='Z2', record=name, verdict=words.NOT_EVALUABLE,
                                      reason=words.COLUMNS_INCOMPLETE)
            continue
        win = sorption_records.window(t, rh, tp)
        if win['status'] != 'OK':
            rows[('Z2', name)] = dict(arm='Z2', record=name, verdict=words.NOT_EVALUABLE, reason=win['reason'],
                                      earlier_outcome=outcome['outcome'])
            continue
        tf, mf, removed = sorption_records.strictly_increasing(t[win['mask']], m[win['mask']])
        rho = sorption_records.budget(len(tf), record['decimals'])
        rows[('Z2', name)] = dict(arm='Z2', record=name, n=len(tf), removed=removed, budget_min=float(rho[0]),
                                  budget_max=float(rho[0]), target_humidity=win['target'],
                                  earlier_outcome=outcome['outcome'])
        jobs.append((('Z2', name), 'long', tf, mf, rho))
        job, q0, k0 = with_jump(('Z2+', name), 'long', tf, mf, rho)
        rows[('Z2+', name)] = dict(arm='Z2+', record=name, n=len(tf), planned_factor=k0)
        jobs.append(job)
    log.say('EARLIER EXAMINATION with the pair of triples, sorption records:',
            dict(sorted((ENGLISH[k], v) for k, v in earlier.items())))


def within_tolerance(lower, upper, rel=1e-6, absolute=1e-4):
    """Long records: the upper value is not below the lower one and exceeds it by at most max(rel * lower, absolute),
    the tolerance of four_point.critical_factor_long with its default values (that routine itself compares only
    upper - lower with the tolerance). False if a value is nan."""
    return bool(0.0 <= upper - lower <= max(rel * lower, absolute))


def check_flag_and_tolerance(log):
    """Artificial long record (1501 samples, constant value 1e12, budget 1): the exchange ends in its first round with
    its flag set, because no sample lies above the factor of the construction (about 1), while the lower value is 0
    and the upper value is 1. The flag alone therefore does not show that the tolerance is met; the check of the long
    records in main() measures the difference of the two values."""
    r = four_point.critical_factor_long(np.arange(1501.0), np.full(1501, 1e12), np.ones(1501))
    log.check(r['converged'] and r['rounds'] == 1 and abs(r['upper'] - r['lower'] - 1.0) < 1e-9
              and not within_tolerance(r['lower'], r['upper']),
              'long records, artificial record with the constant value 1e12 and the budget 1: the exchange ends with '
              'its flag set although the upper value exceeds the lower one by 1; the check of the tolerance rejects it')


def main(workbook_path, sorption_folder, out_folder, processes=14):
    os.makedirs(out_folder, exist_ok=True)
    log = common.Log(os.path.join(out_folder, 'log_evaluation_1.txt'))
    paths = common.sorption_files(sorption_folder)
    common.check_inputs(log, workbook_path, paths)
    rows, jobs = {}, []
    names = common.tensile_record_names()
    workbook = tensile_records.Workbook(workbook_path)
    pair_of_triples.check_earlier_counts(log, workbook, names)
    pair_of_triples.check_earlier_selection(log)
    pair_of_triples.check_same_samples(log, workbook, names)
    check_flag_and_tolerance(log)
    tensile_jobs(workbook, names, rows, jobs)
    sorption_jobs(paths, rows, jobs, log)
    log.say(f'JOBS: {len(jobs)}')
    with Pool(processes) as pool:
        results = pool.map(evaluate, jobs, chunksize=1)
    for result in results:
        rows[result['key']].update({k: v for k, v in result.items() if k != 'key'})
    table = sorted(rows.values(), key=lambda row: (row['arm'], row['record']))
    common.write_table(common.table_path(out_folder, 1), words.COLUMNS_1, table)

    def arm(a):
        return [row for row in table if row['arm'] == a]
    for a, title in TITLES:
        selected = arm(a)
        counts = Counter(ENGLISH[row['verdict']] for row in selected)
        log.say(f'ARM {a} ({title}): records {len(selected)};', dict(sorted(counts.items())))
        computed = [row for row in selected if 'lower' in row]
        if computed:
            lower = np.array([row['lower'] for row in computed])
            upper = np.array([row['upper'] for row in computed])
            n = [row['n'] for row in computed]
            log.say(f'   factor: minimum {lower.min():.4f}, median {np.median(lower):.4f}, maximum {lower.max():.4f}; '
                    f'above 1: {(lower > 1).sum()}; above 0.5: {(lower > 0.5).sum()}')
            if a in ('Z2', 'Z2+'):
                log.say(f'   samples per record: minimum {min(n)}, median {common.median_count(n)}, maximum {max(n)}; largest '
                        f'difference of upper and lower value: {float(np.max(upper - lower)):.2e}; not converged: '
                        f'{sum(1 for row in selected if row.get("converged") is False)}')
            else:
                log.say(f'   samples per record: minimum {min(n)}, median {common.median_count(n)}, maximum {max(n)}; '
                        f'sequence within the budget passing the numerical one-switch test: '
                        f'{sum(1 for row in selected if row.get("sequence_verified"))}')
        if a in ('Z1+', 'Z2+'):
            log.say(f'   applicable (factor of the quadruple around the jump above 1): '
                    f'{sum(1 for row in selected if row.get("planned_factor", 0) > 1)} of {len(selected)}')
    computed = [row for row in table if 'lower' in row]
    log.check(not any(row.get('verdict') in (words.COMPUTATION_ERROR, words.CERTIFICATE_MISSING) for row in table),
              'no computation error, no factor above 1 without a confirmed quadruple')
    log.check(all((row['verdict'] == words.EXCLUDED and row.get('factor_quadruple', 0) > 1)
                  or (row['verdict'] == words.NOT_EXCLUDED and row.get('sequence_verified')
                      and row['upper'] <= 1 + 1e-9)
                  or row['verdict'] == words.NUMERICALLY_OPEN for row in computed),
              'every verdict "excluded" rests on its quadruple, every verdict "not excluded" of a tensile window on '
              'its sequence passing the numerical one-switch test and of a sorption window on the upper value of the '
              'exchange')
    applicable = [row for row in arm('Z1+') + arm('Z2+') if row.get('planned_factor', 0) > 1]
    log.check(len(applicable) > 0 and all(row['verdict'] == words.EXCLUDED
                                          and row['lower'] >= row['planned_factor'] * (1 - 1e-9) for row in applicable),
              'controls: every applicable added jump is excluded, with a factor of at least (1 - 1e-9) times that '
              'of its quadruple')
    with_score = [row for row in arm('Z1') + arm('Z1s') + arm('Z1v')
                  if row.get('pair_score') is not None and 'lower' in row]
    log.check(all(row['lower'] >= row['pair_score'] - 1e-9 for row in with_score),
              'the critical factor is not below the score of the pair of triples on the six samples taken within the '
              'window, under the same budget, by more than 1e-9')
    long_rows = [row for row in arm('Z2') + arm('Z2+') if 'lower' in row]
    log.check(len(long_rows) > 0 and all(row.get('converged') is True and row['rounds'] < 60
                                         and within_tolerance(row['lower'], row['upper']) for row in long_rows),
              f'long records: in each of the {len(long_rows)} computed records of the arms Z2 and Z2+ the exchange '
              'ended with the upper value not below the lower one and at most max(1e-6 * lower value, 1e-4) above it, '
              'in fewer than 60 rounds')
    common.check_table(log, out_folder, 1)
    return log.close()


if __name__ == '__main__':
    sys.exit(main(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 14))
