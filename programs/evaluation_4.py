#!/usr/bin/env python3
"""Evaluation 4: order of all samples of the window, order with separated samples, order under the budget of
evaluation 1, pair of triples with the hold removed; sorption records: durations, concave class, half of the envelope
(supplement, Sections S5, S6, S7 and S8).

Usage:  evaluation_4.py WORKBOOK SORPTION_FOLDER OUTPUT_FOLDER [PROCESSES]

  WORKBOOK         workbook A_1_Rohdaten_Gesamt.xlsx of the data set of the tensile tests
  SORPTION_FOLDER  folder with the files Lab*_*.csv of the data set of the sorption records
  OUTPUT_FOLDER    folder that holds the tables of evaluations 1 to 3 and the folder polygons; receives
                   table_evaluation_4.csv and log_evaluation_4.txt
  PROCESSES        number of parallel processes (default 14); the results do not depend on it

Arms (column 'arm' of the table; a trailing h means: hold removed, except in Z2h, where it means half the envelope):
  R1, R1h      order of the retained samples of the window under the force budget (repetition of evaluation 2)
  U1, U1h      order of all samples between the first and the last retained sample of the window
  T1, T1h      order with separated samples: quadruples whose recorded displacements differ by more than 0.04 mm from
               sample to sample (with the hold removed, the recorded, unshifted displacements are used)
  E1, E1v      order of the retained samples under the budget of evaluation 1 (force budget plus 0.02 mm times the
               secant slope), with the hold removed (E1) and kept (E1v)
  S6F, S6Fh    pair of triples under the force budget (S6F: repetition of evaluation 3)
  U1h+, T1h+   controls: the samples of U1h and T1h with a downward jump of ten times the largest budget added to the
               second half
  D            differences of recorded displacement within the certificates of evaluation 2 (arm R1)
  F:Z1v        records of arm Z1v for which evaluation 1 or 2 had not confirmed a one-switch sequence in double
               precision: the smallest of six tested relative enlargements of the budget beyond the computed factor
               (1e-6 to 1e-1; in double precision with 1e-9 added) for which a sequence is found in double precision,
               and the smallest for which a polygon is verified in exact arithmetic
  Z2h          sorption records: duration of the window, concave class, and the variant with half the envelope
"""
import ast
import json
import os
import sys
from collections import Counter
from fractions import Fraction
from multiprocessing import Pool

import numpy as np

import common
import concave
import four_point
import non_exclusion
import order
import pair_of_triples
import polygon
import separated
import sorption_records
import tensile_records
import tube
import words
from exact import as_fraction

DISTANCE = 0.04                         # mm: twice the stated uncertainty of the displacement
DISTANCE_EXACT = Fraction(1, 25)
JUMP = 10.0
LADDER = (1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1)       # relative enlargements of the follow-up (arm F:Z1v)
ENVELOPE = Fraction(1384, 10000)        # mg
HALF_ENVELOPE = Fraction(692, 10000)    # mg
CONSTRUCTION_FACTORS = (0.9, 0.97, 0.995)           # for polygons under half the envelope
ENGLISH = {words.EXCLUDED: 'excluded', words.NO_EXACT_CERTIFICATE: 'without exact certificate',
           words.NO_EXCLUSION: 'no exclusion', words.NOT_EXCLUDED: 'not excluded', words.OPEN: 'open',
           words.PAIR_NOT_DISTINCT: 'samples not distinct', words.NOT_EVALUABLE: 'not evaluable',
           words.FOLLOW_UP: 'follow-up', words.DESCRIPTION: 'description', words.COMPUTATION_ERROR: 'computation error',
           words.NUMERICALLY_OPEN: 'numerically open', words.BY_CONCAVE_MAJORANT: 'concave majorant (exact)',
           words.BY_QUADRUPLE: 'quadruple of evaluation 1 (exact)', '': 'none'}
TITLES = (('R1', 'order, retained samples, hold kept (repetition of evaluation 2)'),
          ('R1h', 'order, retained samples, hold removed (repetition)'),
          ('U1', 'order, ALL samples of the window, hold kept'),
          ('U1h', 'order, ALL samples of the window, hold removed'),
          ('T1', 'order with separated samples (difference of displacement above 0.04 mm), hold kept'),
          ('T1h', 'order with separated samples, hold removed'),
          ('E1', 'order under the budget with displacement term, hold removed (samples of arm Z1)'),
          ('E1v', 'order under the budget with displacement term, hold kept (samples of arm Z1v)'),
          ('S6F', 'pair of triples, force budget, hold kept (repetition of evaluation 3)'),
          ('S6Fh', 'pair of triples, force budget, hold removed'),
          ('U1h+', 'control, all samples, added jump'),
          ('T1h+', 'control, separated samples, added jump'))


def budgets(values, F_max, decimals, slope):
    """Force budget of the values in double precision and as fractions; if a slope is given, 0.02 mm times the slope is
    added to the force budget (the terms are added in this order)."""
    rho = tensile_records.budget(values, F_max, decimals) + (0.02 * slope if slope is not None else 0.0)
    rho_exact = tensile_records.budget_exact(values, F_max, decimals, as_fraction(slope) if slope is not None else None)
    return rho, rho_exact


def order_factor_of(s, rho, q):
    """Factor of the quadruple q from the order alone."""
    i, j, k, l = q
    return float(min((s[j] - s[i]) / (rho[i] + rho[j]), (s[j] - s[k]) / (rho[j] + rho[k]),
                     (s[l] - s[k]) / (rho[k] + rho[l])))


def load_sorption(path):
    """Samples of the window of a sorption record, or None if the record cannot be evaluated."""
    record = sorption_records.read(path)
    t = record['time']
    if len(t) != len(record['time_of_mass']) or len(t) < sorption_records.MIN_SAMPLES:
        return None
    win = sorption_records.window(t, record['humidity'], record['temperature'])
    if win['status'] != 'OK':
        return None
    tf, mf, _ = sorption_records.strictly_increasing(t[win['mask']], record['mass'][win['mask']])
    return tf, mf, record['decimals']


def order_verdict(kap, exact):
    if exact:
        return words.EXCLUDED
    return words.NO_EXACT_CERTIFICATE if kap > 1 else words.NO_EXCLUSION


def work(job):
    kind, key = job[0], job[1]
    try:
        if kind == 'order':                 # factor from the order of a list of samples
            _, _, s, s_budget, F_max, decimals, slope = job
            rho, rho_exact = budgets(s_budget, F_max, decimals, slope)
            kap, q = order.order_factor(s, rho)
            exact = bool(q is not None and kap > 1 and order.order_certificate_exact(s, rho_exact, q))
            return dict(key=key, n=len(s), factor=kap, quadruple=q, exact=exact, verdict=order_verdict(kap, exact))
        if kind == 'separated':             # factor from the order with separated samples
            _, _, s, s_budget, w, F_max, decimals = job
            rho, rho_exact = budgets(s_budget, F_max, decimals, None)
            kap, q = separated.separated_factor(s, w, rho, DISTANCE)
            exact = bool(q is not None and kap > 1
                         and separated.separated_certificate_exact(s, w, rho_exact, q, DISTANCE_EXACT))
            return dict(key=key, n=len(s), factor=kap, quadruple=q, exact=exact, verdict=order_verdict(kap, exact))
        if kind == 'follow-up':             # numerical follow-up for an arm of evaluation 1
            _, _, t, s, F_max, decimals, slope = job
            rho, rho_exact = budgets(s, F_max, decimals, slope)
            kap, q, steps = four_point.critical_factor(t, s, rho)
            eps_float, eps_exact = None, None
            for eps in LADDER:
                level = kap * (1 + eps) + 1e-9
                y = tube.one_switch_sequence(t, s - level * rho, s + level * rho)
                if y is not None and tube.is_one_switch(t,
                                                        y) and float(np.max(np.abs(y - s) / rho)) <= level * (1 + 1e-9):
                    eps_float = eps
                    break
            T = [as_fraction(v) for v in t]
            S = [as_fraction(v) for v in s]
            for eps in LADDER:
                f = as_fraction(kap * (1 + eps))
                fc = float(kap * (1 + eps / 2))
                fcb = as_fraction(fc)
                candidate = non_exclusion.switch_candidate(t, s - fc * rho, s + fc * rho)
                if candidate is None:
                    continue
                z = polygon.verify_polygon(T, [a - f * b for a, b in zip(S, rho_exact)],
                                           [a + f * b for a, b in zip(S, rho_exact)], list(range(len(t))),
                                           candidate[0], as_fraction(candidate[1]),
                                           [a - fcb * b for a, b in zip(S, rho_exact)],
                                           [a + fcb * b for a, b in zip(S, rho_exact)])
                if z['ok']:
                    eps_exact = eps
                    break
            dw = np.diff(t)
            return dict(key=key, n=len(t), factor=kap, steps=steps, eps_float=eps_float, eps_exact=eps_exact,
                        dw_min=float(dw.min()), dw_below_1e6=int((dw < 1e-6).sum()), verdict=words.FOLLOW_UP)
        if kind == 'sorption':              # duration, concave class, half of the envelope
            _, _, path, kap_1, quadruple_1 = job
            loaded = load_sorption(path)
            if loaded is None:
                return dict(key=key, verdict=words.NOT_EVALUABLE)
            t, m, decimals = loaded
            half_place = Fraction(1, 2) * Fraction(1, 10 ** decimals) if decimals > 0 else Fraction(0)
            rb, rbh = ENVELOPE + half_place, HALF_ENVELOPE + half_place
            T = [as_fraction(v) for v in t]
            S = [as_fraction(v) for v in m]
            out = dict(key=key, n=len(t), duration_h=float((t[-1] - t[0]) / 60.0),
                       median_step_min=float(np.median(np.diff(t))), budget=float(rb), budget_half=float(rbh))
            for name, r in (('concave', rb), ('concave_half', rbh)):
                LO = [a - r for a in S]
                UP = [a + r for a in S]
                e = concave.concave_exact(T, LO, UP)
                out[name] = e['passes']
                out[name + '_confirmed'] = True if e['passes'] else bool(concave.triple_forced_convex(T, LO, UP,
                    e['triple']))
            kap_h = float(kap_1) * float(rb) / float(rbh)
            out['factor_half'] = kap_h
            if out['concave_half']:
                out['verdict'] = words.NOT_EXCLUDED
                out['evidence'] = words.BY_CONCAVE_MAJORANT
            else:
                confirmed = bool(kap_h > 1 and quadruple_1 is not None
                                 and order.quadruple_certificate_exact(t, m, concave.Constant(rbh), quadruple_1))
                if confirmed:
                    out['verdict'] = words.EXCLUDED
                    out['evidence'] = words.BY_QUADRUPLE
                else:
                    out['verdict'] = words.OPEN
                    out['evidence'] = ''
                    for fc in CONSTRUCTION_FACTORS:
                        z = non_exclusion.sorption_polygon(t, m, T, S, float(rbh), rbh, fc)
                        if z.get('exact'):
                            out['verdict'] = words.NOT_EXCLUDED
                            out['evidence'] = words.BY_POLYGON.format(fc)
                            out['switch_index'] = z['polygon']['switch_index']
                            break
            return out
        raise ValueError(kind)
    except Exception as error:
        return dict(key=key, verdict=words.COMPUTATION_ERROR, reason=f'{type(error).__name__}: {error}')


def window_direct(F, W):
    """Window of a tensile record by a second, direct computation: the retained samples from the running maximum of
    the displacement, from the first retained sample with at least 2 percent of the maximum force to the retained
    sample of maximum force. Returns the displacements and the forces of the window."""
    running = np.maximum.accumulate(W)
    retained = np.concatenate([[True], W[1:] > running[:-1]])
    Wm, Fm = W[retained], F[retained]
    last = int(np.argmax(Fm))
    first = int(np.argmax(Fm >= 0.02 * Fm[last]))
    return Wm[first:last + 1], Fm[first:last + 1]


def switch_counts(switches):
    """switches: pairs (position of the switch sample of a stored polygon, from 0, or None if there is no file; number
    of samples of the window). Returns the numbers of polygons with the switch at the first sample, at an interior
    sample and at the last sample, and the number of records without a file."""
    first = sum(1 for m, n in switches if m == 0)
    interior = sum(1 for m, n in switches if m is not None and 0 < m < n - 1)
    last = sum(1 for m, n in switches if m is not None and m > 0 and m == n - 1)
    return first, interior, last, sum(1 for m, n in switches if m is None)


def tensile_jobs(workbook, names, table_1, table_2, rows, jobs, log):
    checked, equal, windows, pointing, direct = 0, 0, 0, 0, 0
    for name in names:
        record = workbook.record(name)
        decimals = record['decimals']
        for hold, h in (('as recorded', ''), ('removed', 'h')):
            F, W, _ = tensile_records.samples(record, hold)
            win = tensile_records.window(F, W)
            if win['status'] != 'OK':
                rows[('R1' + h, name)] = dict(arm='R1' + h, record=name, verdict=words.NOT_EVALUABLE,
                                              reason=win['reason'])
                continue
            index = win['index']
            windows += 1
            pointing += bool(np.array_equal(F[index], win['F']) and np.array_equal(W[index], win['W']))
            W_direct, F_direct = window_direct(F, W)
            direct += bool(np.array_equal(W_direct, win['W']) and np.array_equal(F_direct, win['F']))
            first, last = int(index[0]), int(index[-1])
            F_max, L = win['F_max'], win['L']
            all_samples, s = F[first:last + 1], win['F']
            if hold == 'as recorded':
                W_recorded = win['W']
            else:
                F_unshifted, W_unshifted, _ = tensile_records.samples(record, 'removed, not shifted')
                checked += 1
                equal += bool(len(F_unshifted) == len(F) and np.array_equal(F_unshifted, F))
                W_recorded = W_unshifted[index] if len(W_unshifted) == len(W) else win['W']
            slope = tensile_records.secant_slope(win)
            rho, rho_exact = budgets(s, F_max, decimals, None)
            rho_all = budgets(all_samples, F_max, decimals, None)[0]
            n_all, n_retained = int(last - first + 1), int(len(s))
            rows[('R1' + h, name)] = dict(arm='R1' + h, record=name, n_all=n_all, n_retained=n_retained, F_max=F_max)
            rows[('U1' + h, name)] = dict(arm='U1' + h, record=name, n_all=n_all, n_retained=n_retained)
            rows[('T1' + h, name)] = dict(arm='T1' + h, record=name)
            arm_e = 'E1' if hold == 'removed' else 'E1v'
            rows[(arm_e, name)] = dict(arm=arm_e, record=name, slope=float(slope))
            jobs.append(('order', ('R1' + h, name), s, s, F_max, decimals, None))
            jobs.append(('order', ('U1' + h, name), all_samples, all_samples, F_max, decimals, None))
            jobs.append(('separated', ('T1' + h, name), s, s, W_recorded, F_max, decimals))
            jobs.append(('order', (arm_e, name), s, s, F_max, decimals, slope))
            score, exact, positions = pair_of_triples.score_with_exact_test(win['W'], s, rho, rho_exact, win['w0'], L)
            if score is None:
                verdict = words.PAIR_NOT_DISTINCT
            else:
                verdict = words.EXCLUDED if (score > 1 and exact) else words.NO_EXCLUSION
            arm_s = 'S6F' if hold == 'as recorded' else 'S6Fh'
            rows[(arm_s, name)] = dict(arm=arm_s, record=name, n=len(s), factor=score, exact=exact,
                                       quadruple=tuple(positions), verdict=verdict)
            if hold == 'removed':               # controls
                c = len(all_samples) // 2
                s2 = all_samples.copy()
                s2[c:] -= JUMP * float(rho_all.max())
                q0 = (0, c - 1, c, len(all_samples) - 1)
                rows[('U1h+', name)] = dict(arm='U1h+', record=name, planned_factor=order_factor_of(s2, rho_all, q0))
                jobs.append(('order', ('U1h+', name), s2, all_samples, F_max, decimals, None))
                c = len(s) // 2
                s3 = s.copy()
                s3[c:] -= JUMP * float(rho.max())
                before = np.nonzero((W_recorded[c] - W_recorded[:c]) > DISTANCE)[0]
                planned = None
                if len(before) and W_recorded[before[-1]] - W_recorded[0] > DISTANCE \
                        and W_recorded[-1] - W_recorded[c] > DISTANCE:
                    planned = order_factor_of(s3, rho, (0, int(before[-1]), c, len(s) - 1))
                rows[('T1h+', name)] = dict(arm='T1h+', record=name, planned_factor=planned)
                jobs.append(('separated', ('T1h+', name), s3, s, W_recorded, F_max, decimals))
            if hold == 'as recorded':
                earlier = table_2.get(('R1', name))
                if earlier is not None and earlier['verdict'] == words.EXCLUDED:
                    i, j, k, l = ast.literal_eval(earlier['quadruple'])
                    Wf = win['W']
                    rows[('D', name)] = dict(arm='D', record=name, quadruple=(i, j, k, l), dw_ij=float(Wf[j] - Wf[i]),
                                             dw_jk=float(Wf[k] - Wf[j]), dw_kl=float(Wf[l] - Wf[k]),
                                             verdict=words.DESCRIPTION)
                a1, a2 = table_1.get(('Z1v', name)), table_2.get(('N:Z1v', name))
                unconfirmed = (a1 is not None and a1['verdict'] == words.NUMERICALLY_OPEN) or (
                    a2 is not None and (a2['sequence_one_switch'] != 'True' or a2['upper'] in ('inf', '')))
                if unconfirmed:
                    rows[('F:Z1v', name)] = dict(arm='F:Z1v', record=name,
                                                 verdict_evaluation_1=(a1 or {}).get('verdict', ''),
                                                 sequence_evaluation_2=(a2 or {}).get('sequence_one_switch', ''))
                    jobs.append(('follow-up', ('F:Z1v', name), win['W'], win['F'], F_max, decimals, slope))
    log.check(windows > 0 and direct == windows and pointing == windows and checked > 0 and equal == checked,
              f'the {windows} windows formed equal those of a second, direct computation; the indices of the windows '
              f'point to the values of the windows; the forces of the variants with the hold removed, with and without '
              f'shifted displacements, are equal')


def main(workbook_path, sorption_folder, folder, processes=14):
    log = common.Log(os.path.join(folder, 'log_evaluation_4.txt'))
    paths = common.sorption_files(sorption_folder)
    common.check_inputs(log, workbook_path, paths)
    tables = {}
    for number, columns in ((1, words.COLUMNS_1), (2, words.COLUMNS_2), (3, words.COLUMNS_3)):
        common.check_table(log, folder, number)
        tables[number] = {(row['arm'], row['record']): row
                          for row in common.read_table(common.table_path(folder, number), columns)}
    table_1, table_2, table_3 = tables[1], tables[2], tables[3]
    rows, jobs = {}, []
    workbook, names = tensile_records.Workbook(workbook_path), common.tensile_record_names()
    pair_of_triples.check_earlier_counts(log, workbook, names)
    tensile_jobs(workbook, names, table_1, table_2, rows, jobs, log)
    for path in paths:
        name = os.path.basename(path)
        earlier = table_1.get(('Z2', name))
        if earlier is None or earlier['verdict'] != words.NOT_EXCLUDED:
            continue
        polygon_file = os.path.join(folder, 'polygons', f'X_Z2__{name}.json')
        switch_3 = json.load(open(polygon_file))['switch_index'] if os.path.exists(polygon_file) else None
        rows[('Z2h', name)] = dict(arm='Z2h', record=name, factor_evaluation_1=float(earlier['lower']),
                                   n_evaluation_1=int(earlier['n']), switch_index_evaluation_3=switch_3)
        jobs.append(('sorption', ('Z2h', name), path, float(earlier['lower']),
                     ast.literal_eval(earlier['quadruple']) if earlier['quadruple'] else None))
    log.say(f'JOBS: {len(jobs)}')
    with Pool(processes) as pool:
        for result in pool.map(work, jobs, chunksize=1):
            rows[result['key']].update({k: v for k, v in result.items() if k != 'key'})
    table = sorted(rows.values(), key=lambda row: (row['arm'], row['record']))
    common.write_table(common.table_path(folder, 4), words.COLUMNS_4, table)

    def arm_rows(a):
        return [row for row in table if row['arm'] == a]

    def with_factor(a):
        return {row['record']: row for row in arm_rows(a) if 'factor' in row and row['factor'] is not None}

    def excluded(a):
        return {row['record'] for row in arm_rows(a) if row['verdict'] == words.EXCLUDED}

    def counts(selected, key='verdict'):
        return dict(sorted(Counter(ENGLISH.get(row.get(key, ''), row.get(key, '')) for row in selected).items()))
    for row in table:
        if row.get('verdict') == words.COMPUTATION_ERROR:
            log.say('COMPUTATION ERROR', row['arm'], row['record'], row.get('reason'))
    # ---- report: tensile records
    for a, title in TITLES:
        selected = arm_rows(a)
        factors = np.array([row['factor'] for row in selected if row.get('factor') is not None])
        log.say(f'ARM {a} ({title}): records {len(selected)};', counts(selected))
        log.say(f'   factor: minimum {factors.min():.4f}, median {np.median(factors):.4f}, maximum {factors.max():.4f}; '
                f'above 1: {(factors > 1).sum()}; above 2: {(factors > 2).sum()}; between 0.9 and 1.1: '
                f'{((factors > 0.9) & (factors < 1.1)).sum()}')
        if a in ('U1h+', 'T1h+'):
            applicable = [row for row in selected if row.get('planned_factor') is not None
                          and row['planned_factor'] > 1]
            log.say(f'   applicable (factor of the quadruple around the jump above 1): {len(applicable)} of {len(selected)}')
        if a in ('S6F', 'S6Fh'):
            log.say(f'   positive: {(factors > 0).sum()}; above 0.5: {(factors > 0.5).sum()}')
    for h in ('', 'h'):
        r, u, t = excluded('R1' + h), excluded('U1' + h), excluded('T1' + h)
        log.say(f'COMPARISON, hold {"removed" if h else "kept"}: retained samples {len(r)}; all samples {len(u)} (of these '
                f'among the retained {len(u & r)}, additional {len(u - r)}, missing {len(r - u)}); separated samples '
                f'{len(t)} (of these among the retained {len(t & r)}, outside {len(t - r)})')
        selected = [row for row in arm_rows('U1' + h) if 'n_all' in row]
        n_all = [row['n_all'] for row in selected]
        share = np.array([row['n_retained'] / row['n_all'] for row in selected])
        discarded = np.array([row['n_all'] - row['n_retained'] for row in selected])
        log.say(f'   samples in the window: minimum {min(n_all)}, median {common.median_count(n_all)}, maximum {max(n_all)}; '
                f'discarded by the selection: minimum {discarded.min()}, median {common.median_count(discarded)}, maximum '
                f'{discarded.max()}; retained share: minimum {share.min():.4f}, median {np.median(share):.4f}, maximum '
                f'{share.max():.4f}; records without a discarded sample: {(discarded == 0).sum()}')
    log.say(f'COMPARISON hold removed against hold kept: all samples, common {len(excluded("U1h") & excluded("U1"))}, only '
            f'with the hold kept {sorted(excluded("U1") - excluded("U1h"))[:12]} (number '
            f'{len(excluded("U1") - excluded("U1h"))}), only with the hold removed {len(excluded("U1h") - excluded("U1"))}; '
            f'separated samples, common {len(excluded("T1h") & excluded("T1"))}, only with the hold kept '
            f'{sorted(excluded("T1") - excluded("T1h"))[:12]}, only with the hold removed '
            f'{sorted(excluded("T1h") - excluded("T1"))[:12]}')
    z1 = {record for (a, record), row in table_1.items() if a == 'Z1' and row['verdict'] == words.EXCLUDED}
    z1v = {record for (a, record), row in table_1.items() if a == 'Z1v' and row['verdict'] == words.EXCLUDED}
    log.say(f'BUDGET WITH DISPLACEMENT TERM: excluded in evaluation 1: {len(z1)} (arm Z1) and {len(z1v)} (arm Z1v); of '
            f'these from the order under the same budget: {len(excluded("E1") & z1)} and {len(excluded("E1v") & z1v)}; '
            f'exclusions from the order outside: {len(excluded("E1") - z1)} and {len(excluded("E1v") - z1v)}')
    described = arm_rows('D')
    if described:
        ij = np.array([row['dw_ij'] for row in described])
        jk = np.array([row['dw_jk'] for row in described])
        kl = np.array([row['dw_kl'] for row in described])
        log.say(f'DIFFERENCES OF DISPLACEMENT in the {len(described)} certificates of evaluation 2 (arm R1), mm: i to j '
                f'minimum {ij.min():.4f}, median {np.median(ij):.4f}; j to k minimum {jk.min():.5f}, median '
                f'{np.median(jk):.5f}, maximum {jk.max():.4f}; k to l minimum {kl.min():.4f}, median {np.median(kl):.4f}; '
                f'j to k above 0.04 mm: {(jk > DISTANCE).sum()}; all three above 0.04 mm: '
                f'{((ij > DISTANCE) & (jk > DISTANCE) & (kl > DISTANCE)).sum()}')
    for row in arm_rows('F:Z1v'):
        log.say(f'FOLLOW-UP arm Z1v, record {row["record"]}: verdict in evaluation 1 '
                f'{ENGLISH.get(row.get("verdict_evaluation_1"),
                               row.get("verdict_evaluation_1"))}; sequence in evaluation 2 '
                f'{row.get("sequence_evaluation_2")}; factor {row.get("factor"):.6f}; smallest enlargement with a sequence '
                f'in double precision {row.get("eps_float")}; with an exactly verified polygon {row.get("eps_exact")}; '
                f'smallest step of displacement {row.get("dw_min"):.3e} mm; steps below 1e-6 mm: '
                f'{row.get("dw_below_1e6")}; samples {row.get("n")}')
    # ---- report: sorption records
    sorption = [row for row in arm_rows('Z2h') if 'duration_h' in row]
    if sorption:
        duration = np.array([row['duration_h'] for row in sorption])
        step = np.array([row['median_step_min'] for row in sorption])
        log.say(f'SORPTION: records {len(sorption)}; duration of the window in hours: minimum {duration.min():.1f}, median '
                f'{np.median(duration):.1f}, maximum {duration.max():.1f}; above 48 hours: {(duration > 48).sum()}; median '
                f'sampling step per record in minutes: minimum {step.min():.3f}, median {np.median(step):.3f}, maximum '
                f'{step.max():.3f}')
        log.say(f'   a concave function passes under the budget: {sum(1 for row in sorption if row["concave"])} of '
                f'{len(sorption)}; under half the envelope: {sum(1 for row in sorption if row["concave_half"])}')
        first, interior, last, missing = switch_counts([(row.get('switch_index_evaluation_3'), row['n_evaluation_1'])
                                                        for row in sorption])
        log.say(f'   switch sample of the polygons of evaluation 3: the first sample (polygon concave throughout) '
                f'{first}; an interior sample {interior}; the last sample {last}; no file {missing}')
        log.say('   HALF OF THE ENVELOPE (0.0692 mg plus half the last decimal place):', counts(sorption),
                '; evidence:', counts(sorption, 'evidence'))
        half = np.array([row['factor_half'] for row in sorption])
        log.say(f'   converted factor: minimum {half.min():.4f}, median {np.median(half):.4f}, maximum {half.max():.4f}; '
                f'above 1: {(half > 1).sum()}; between 0.9 and 1.1: {((half > 0.9) & (half < 1.1)).sum()}')
        for row in sorted(sorption, key=lambda row: -row['factor_half'])[:3]:
            log.say(f'   largest: {row["record"]} converted factor {row["factor_half"]:.6f}, verdict '
                    f'{ENGLISH[row["verdict"]]}, evidence {ENGLISH.get(row.get("evidence"),
                        row.get("evidence"))}, duration '
                    f'{row["duration_h"]:.1f} h')
    # ---- checks
    log.check(not any(row.get('verdict') == words.COMPUTATION_ERROR for row in table), 'no computation error')
    all_at_least, separated_at_most = True, True
    for h in ('', 'h'):
        r, u, t = with_factor('R1' + h), with_factor('U1' + h), with_factor('T1' + h)
        all_at_least &= all(u[name]['factor'] >= r[name]['factor'] * (1 - 1e-12) for name in r)
        separated_at_most &= all(t[name]['factor'] <= r[name]['factor'] * (1 + 1e-12) + 1e-15 for name in r)
    log.check(all_at_least, 'the factor on all samples is at least (1 - 1e-12) times the factor on the retained '
                            'samples')
    log.check(separated_at_most, 'the factor with separated samples is at most (1 + 1e-12) times the factor from '
                                 'the order, plus 1e-15')
    applicable = [row for a in ('U1h+', 'T1h+') for row in arm_rows(a)
                  if row.get('planned_factor') is not None and row['planned_factor'] > 1]
    log.check(len(applicable) > 0 and all(row['verdict'] == words.EXCLUDED
                                          and row['factor'] >= row['planned_factor'] * (1 - 1e-12) for row in applicable),
              'controls: every applicable added jump is excluded, with a factor of at least (1 - 1e-12) times that '
              'of its quadruple')
    same_verdicts, same_windows, deviation = True, True, 0.0
    for a in ('R1', 'R1h'):
        for name, row in with_factor(a).items():
            earlier = table_2[(a, name)]
            same_windows &= row['n'] == int(earlier['n'])
            factor_2 = float(earlier['factor'])
            deviation = max(deviation, abs(row['factor'] - factor_2) / max(factor_2, 1e-12))
            same_verdicts &= (row['verdict'] == words.EXCLUDED) == (earlier['verdict'] == words.EXCLUDED)
    deviation_pair = max(abs(row['factor'] - float(table_3[('S6F', name)]['score']))
                         for name, row in with_factor('S6F').items())
    log.say(f'REPRODUCTION: largest relative deviation from evaluation 2 {deviation:.1e}; largest deviation of the score '
            f'of the pair of triples from evaluation 3 {deviation_pair:.1e}')
    log.check(same_windows, 'the windows have the numbers of retained samples of evaluation 2')
    log.check(bool(same_verdicts and deviation < 1e-9 and deviation_pair < 1e-9),
              'factors and exclusions of evaluation 2 and scores of evaluation 3 reproduced')
    at_most = True
    for a, a1 in (('E1', 'Z1'), ('E1v', 'Z1v')):
        at_most &= all(row['factor'] <= float(table_1[(a1, name)]['lower']) * (1 + 1e-9) + 1e-12
                       for name, row in with_factor(a).items())
    log.check(at_most, 'the factor from the order under the budget with displacement term is at most (1 + 1e-9) '
                       'times the four-point factor of evaluation 1, plus 1e-12')
    evaluated = [row for row in arm_rows('Z2h') if 'n' in row]
    log.check(len(evaluated) > 0 and all(row['n'] == row['n_evaluation_1'] for row in evaluated)
              and all(row['concave_confirmed'] and row['concave_half_confirmed'] for row in evaluated),
              'sorption windows as in evaluation 1 (number of samples); every negative result for the concave class '
              'has an exactly verified triple')
    common.check_table(log, folder, 4)
    return log.close()


if __name__ == '__main__':
    sys.exit(main(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 14))
