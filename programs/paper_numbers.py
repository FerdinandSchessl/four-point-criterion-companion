#!/usr/bin/env python3
"""Numbers of Section 4 of the paper and of the supplement, regenerated from the result tables.

Usage:  paper_numbers.py WORKBOOK OUTPUT_FOLDER

  WORKBOOK         workbook A_1_Rohdaten_Gesamt.xlsx of the data set of the tensile tests
  OUTPUT_FOLDER    folder that holds the four tables table_evaluation_1.csv to table_evaluation_4.csv; receives
                   numbers.tex (one macro per number, as read by the sources of the paper and of the supplement) and
                   numbers_origin.txt (one line per number: name, value, origin)

Counts, factors and numbers of samples are read from the tables, and so are the differences of recorded displacement
within the certificates of arm R1 of evaluation 2 (arm D of table 4). The other descriptions of the certificates
(forces and recorded displacements at the samples of a quadruple) are taken from the records at the positions listed
in the tables.
The numbers on the selection of the tensile records are counted from the sheets of the workbook and from the two lists
tensile_record_list.txt and tensile_records_not_evaluated.txt. Values are rounded once, from the unrounded number.
The program is written for the four result tables of these evaluations and is not meant for other tables (for
example, it stops with an error if arm Z1 has no computed factor).
"""
import ast
import os
import sys
from decimal import ROUND_HALF_UP, Decimal

import numpy as np

import common
import tensile_records
import words

MACROS, ORIGINS = [], []
LEFT_OUT = (('nLeftGrading', 'rejected in the visual strength grading'),
            ('nLeftMaster', 'no entry in the master sheet'),
            ('nLeftFit', 'set aside by a preceding curve-fit analysis'))


def put(name, value, origin):
    MACROS.append(f'\\newcommand{{\\{name}}}{{{value}}}')
    ORIGINS.append(f'{name} = {value}   <- {origin}')


def number(text):
    return float(text) if text not in ('', None) else None


def evaluation_1(table, workbook):
    def arm(a):
        return [row for row in table if row['arm'] == a]
    main, steep, kept, sorption = arm('Z1'), arm('Z1s'), arm('Z1v'), arm('Z2')

    def count(rows, verdict):
        return sum(1 for row in rows if row['verdict'] == verdict)

    def excluded(rows):
        return {row['record'] for row in rows if row['verdict'] == words.EXCLUDED}
    put('nTensile', len(main), 'table 1, lines of arm Z1')
    put('nTensileHold', sum(1 for row in main if row['hold'] == words.HOLD_FOUND), 'table 1, arm Z1, hold found')
    put('nMainExcl', count(main, words.EXCLUDED), 'table 1, arm Z1, excluded')
    put('nMainNot', count(main, words.NOT_EXCLUDED), 'table 1, arm Z1, not excluded')
    factors = np.array([number(row['lower']) for row in main if number(row['lower']) is not None])
    put('kMainMax', f'{factors.max():.2f}', 'table 1, arm Z1, largest factor')
    put('nMainHalf', int((factors > 0.5).sum()), 'table 1, arm Z1, factor above 0.5')
    scores = np.array([number(row['pair_score']) for row in main
                       if number(row['lower']) is not None and number(row['pair_score']) is not None])
    put('kMainPairMax', f'{scores.max():.2f}', 'table 1, arm Z1, largest score of the pair of triples')
    put('nSteepExcl', count(steep, words.EXCLUDED), 'table 1, arm Z1s, excluded')
    put('nSteepNot', count(steep, words.NOT_EXCLUDED), 'table 1, arm Z1s, not excluded')
    put('nKeptExcl', count(kept, words.EXCLUDED), 'table 1, arm Z1v, excluded')
    samples = np.array([int(row['n']) for row in kept if number(row['lower']) is not None])
    put('pKeptMin', int(samples.min()), 'table 1, arm Z1v, smallest number of samples')
    put('pKeptMed', common.median_count(samples), 'table 1, arm Z1v, median number of samples')
    put('pKeptMax', int(samples.max()), 'table 1, arm Z1v, largest number of samples')
    put('nKeptInMain', len(excluded(kept) & excluded(main)), 'table 1, excluded in arm Z1v and in arm Z1')
    put('nExclEarlierNoOrder', sum(1 for row in main if row['verdict'] == words.EXCLUDED
                                   and row['earlier_outcome'] == words.EARLIER_NO_ORDER),
        'table 1, arm Z1, excluded and no concave-convex order in the earlier examination')
    put('nExclEarlierWithin', sum(1 for row in main if row['verdict'] == words.EXCLUDED
                                  and row['earlier_outcome'] == words.EARLIER_WITHIN_BOUND),
        'table 1, arm Z1, excluded and order within the bound in the earlier examination')
    falls = []
    for row in main:
        if row['verdict'] != words.EXCLUDED:
            continue
        record = workbook.record(row['record'])
        F, W, _ = tensile_records.samples(record, 'removed')
        win = tensile_records.window(F, W)
        i, j, k, l = ast.literal_eval(row['quadruple'])
        falls.append(win['F'][j] - win['F'][k])
    falls = np.array(falls)
    put('fallMin', f'{falls.min():.2f}', 'arm Z1, excluded records: smallest fall of the force from j to k (kN)')
    put('fallMed', f'{np.median(falls):.2f}', 'the same, median')
    put('fallMax', f'{falls.max():.2f}', 'the same, largest')
    put('nSorption', len(sorption), 'table 1, lines of arm Z2')
    put('nSorptionNot', count(sorption, words.NOT_EXCLUDED), 'table 1, arm Z2, not excluded')
    put('nSorptionNa', count(sorption, words.NOT_EVALUABLE), 'table 1, arm Z2, not evaluable')
    factors = np.array([number(row['lower']) for row in sorption if number(row['lower']) is not None])
    put('kSorptionMax', f'{factors.max():.2f}', 'table 1, arm Z2, largest factor')
    put('kSorptionMinThree', f'{factors.min():.3f}', 'table 1, arm Z2, smallest factor')
    put('kSorptionMedThree', f'{float(np.median(factors)):.3f}', 'table 1, arm Z2, median factor')
    samples = np.array([int(row['n']) for row in sorption if number(row['lower']) is not None])
    put('pSorptionMin', int(samples.min()), 'table 1, arm Z2, smallest number of samples')
    put('pSorptionMed', common.median_count(samples), 'table 1, arm Z2, median number of samples')
    put('pSorptionMax', int(samples.max()), 'table 1, arm Z2, largest number of samples')
    put('nSorptionRemoved', sum(int(row['removed']) for row in sorption if row['removed'] not in ('', None)),
        'table 1, arm Z2, samples removed because of equal time stamps')


def evaluation_2(table, workbook):
    def arm(a):
        return [row for row in table if row['arm'] == a]
    order, order_hold = arm('R1'), arm('R1h')
    put('nOrder', len(order), 'table 2, lines of arm R1')
    put('nOrderExcl', sum(1 for row in order if row['verdict'] == words.EXCLUDED), 'table 2, arm R1, excluded')
    put('nOrderNot', sum(1 for row in order if row['verdict'] == words.NO_EXCLUSION_FROM_ORDER),
        'table 2, arm R1, no exclusion from the order')
    factors = np.array([float(row['factor']) for row in order if row['factor'] != ''])
    put('kOrderMax', f'{factors.max():.2f}', 'table 2, arm R1, largest factor')
    put('nOrderTwo', int((factors > 2).sum()), 'table 2, arm R1, factor above 2')
    put('nOrderNear', int(((factors > 0.9) & (factors < 1.1)).sum()), 'table 2, arm R1, factor between 0.9 and 1.1')
    put('nOrderHoldExcl', sum(1 for row in order_hold if row['verdict'] == words.EXCLUDED),
        'table 2, arm R1h, excluded')
    for a, short in (('N:Z1', 'Main'), ('N:Z1s', 'Steep'), ('N:Z1v', 'Kept')):
        rows = [row for row in arm(a) if row['factor'] != '']
        excluded_1 = [row for row in rows if row['verdict_evaluation_1'] == words.EXCLUDED]
        put(f'nVer{short}Exact', sum(1 for row in excluded_1 if row['exact'] == 'True'),
            f'table 2, arm {a}, exclusion certificates of evaluation 1 confirmed exactly')
        if a == 'N:Z1s':
            kap = np.array([float(row['factor']) for row in rows])
            put('aVerSteepOne', f'{np.min(np.abs(kap - 1)):.3f}',
                'table 2, arm N:Z1s, smallest distance of a factor from 1')
        if a == 'N:Z1v':
            put('nVerKept', len(rows), 'table 2, lines of arm N:Z1v')
            put('nVerKeptSequence', sum(1 for row in rows if row['sequence_one_switch'] == 'True'),
                'table 2, arm N:Z1v, one-switch sequence found in double precision')
            put('sVerKeptMax', max(int(row['steps']) for row in rows), 'table 2, arm N:Z1v, largest number of steps')
    hold_excluded = {row['record'] for row in order_hold if row['verdict'] == words.EXCLUDED}
    fall, relative, position, steps, only_with_hold = [], [], [], [], []
    for row in order:
        if row['verdict'] != words.EXCLUDED:
            continue
        record = workbook.record(row['record'])
        win = tensile_records.window(record['force'], record['displacement'])
        F, W = win['F'], win['W']
        i, j, k, l = ast.literal_eval(row['quadruple'])
        fall.append(F[j] - F[k])
        relative.append((F[j] - F[k]) / win['F_max'])
        position.append((W[j] - win['w0']) / win['L'])
        steps.append(k - j)
        if row['record'] not in hold_excluded:
            status, first, _, _ = tensile_records.hold_status(record)
            only_with_hold.append((F[j], F[k], float(record['force'][first]) if status == words.HOLD_FOUND else None))
    fall, relative, position, steps = np.array(fall), np.array(relative), np.array(position), np.array(steps)
    origin = 'arm R1, excluded records, certificate (i, j, k, l): '
    put('oFallMin', f'{fall.min():.2f}', origin + 'smallest fall of the force from j to k (kN)')
    put('oFallMed', f'{np.median(fall):.2f}', origin + 'median fall')
    put('oFallMax', f'{fall.max():.2f}', origin + 'largest fall')
    put('oFallRelMin', f'{100 * relative.min():.1f}', origin + 'smallest fall in percent of the maximum force')
    put('oFallRelMax', f'{100 * relative.max():.1f}', origin + 'largest fall in percent of the maximum force')
    put('oPosMin', f'{position.min():.2f}', origin + 'smallest relative position of j in the window')
    put('oPosMed', f'{np.median(position):.2f}', origin + 'median relative position of j')
    put('oPosMax', f'{position.max():.2f}', origin + 'largest relative position of j')
    put('oStepsMin', int(steps.min()), origin + 'smallest number of retained samples from j to k')
    put('oStepsMed', common.median_count(steps), origin + 'median number of retained samples from j to k')
    put('oStepsMax', int(steps.max()), origin + 'largest number of retained samples from j to k')
    if len(only_with_hold) == 1:
        Fj, Fk, Fh = only_with_hold[0]
        put('holdFj', f'{Fj:.2f}', 'the record excluded in arm R1 and not in arm R1h: force at j (kN)')
        put('holdFk', f'{Fk:.2f}', 'the same record: force at k (kN)')
        put('holdFh', f'{Fh:.2f}', 'the same record: force at the first sample of the hold (kN)')


def evaluation_3(table):
    def arm(a):
        return [row for row in table if row['arm'] == a]
    pair = arm('S6F')
    scores = np.array([float(row['score']) for row in pair if row['score'] != ''])
    put('nPair', len(pair), 'table 3, lines of arm S6F')
    put('nPairExcl', sum(1 for row in pair if row['verdict'] == words.EXCLUDED), 'table 3, arm S6F, excluded')
    put('nPairNot', sum(1 for row in pair if row['verdict'] == words.NO_EXCLUSION), 'table 3, arm S6F, no exclusion')
    put('kPairMax', f'{scores.max():.2f}', 'table 3, arm S6F, largest score')
    put('nPairPos', int((scores > 0).sum()), 'table 3, arm S6F, positive score')
    for a, short in (('X:Z1', 'Main'), ('X:Z1s', 'Steep'), ('X:Z1v', 'Kept')):
        rows = arm(a)
        if a == 'X:Z1v':
            put('nPolyKept', len(rows), 'table 3, lines of arm X:Z1v')
        put(f'nPoly{short}Exact', sum(1 for row in rows if row['verdict'] == words.EXACT_POLYGON),
            f'table 3, arm {a}, polygon verified exactly')
    put('tPolySorptionMax', max(int(row['n_subset']) for row in arm('X:Z2')), 'table 3, arm X:Z2, largest subset')


def evaluation_4(table):
    def arm(a):
        return [row for row in table if row['arm'] == a]

    def excluded(a):
        return {row['record'] for row in arm(a) if row['verdict'] == words.EXCLUDED}

    def factors(a):
        return np.array([float(row['factor']) for row in arm(a) if row['factor'] != ''])
    put('nAllExcl', len(excluded('U1')), 'table 4, arm U1, excluded')
    put('nAllHoldExcl', len(excluded('U1h')), 'table 4, arm U1h, excluded')
    put('nAllAdd', len(excluded('U1') - excluded('R1')), 'table 4, excluded in arm U1 and not in arm R1')
    put('nAllMissing', len(excluded('R1') - excluded('U1')), 'table 4, excluded in arm R1 and not in arm U1')
    put('nAllHoldAdd', len(excluded('U1h') - excluded('R1h')), 'table 4, excluded in arm U1h and not in arm R1h')
    put('nAllHoldMissing', len(excluded('R1h') - excluded('U1h')), 'table 4, excluded in arm R1h and not in arm U1h')
    for a, short in (('U1', ''), ('U1h', 'Hold')):
        n_all = np.array([int(row['n_all']) for row in arm(a)])
        discarded = n_all - np.array([int(row['n_retained']) for row in arm(a)])
        if a == 'U1':
            put('pAllMin', int(n_all.min()), 'table 4, arm U1, smallest number of samples of a window')
            put('pAllMed', common.median_count(n_all), 'table 4, arm U1, median number of samples of a window')
            put('pAllMax', int(n_all.max()), 'table 4, arm U1, largest number of samples of a window')
        put(f'pDisc{short}Min', int(discarded.min()), f'table 4, arm {a}, smallest number of samples not retained')
        put(f'pDisc{short}Med', common.median_count(discarded), f'table 4, arm {a}, median number of samples not retained')
        put(f'pDisc{short}Max', int(discarded.max()), f'table 4, arm {a}, largest number of samples not retained')
    separated = factors('T1')
    put('nSep', len(arm('T1')), 'table 4, lines of arm T1')
    put('nSepExcl', len(excluded('T1')), 'table 4, arm T1, excluded')
    put('nSepNot', sum(1 for row in arm('T1') if row['verdict'] == words.NO_EXCLUSION), 'table 4, arm T1, no exclusion')
    put('kSepMax', f'{separated.max():.2f}', 'table 4, arm T1, largest factor')
    put('nSepTwo', int((separated > 2).sum()), 'table 4, arm T1, factor above 2')
    put('nSepNear', int(((separated > 0.9) & (separated < 1.1)).sum()), 'table 4, arm T1, factor between 0.9 and 1.1')
    put('nSepSameHold', len(excluded('T1') & excluded('T1h')), 'table 4, excluded in arm T1 and in arm T1h')
    described = arm('D')
    ij = np.array([float(row['dw_ij']) for row in described])
    jk = np.array([float(row['dw_jk']) for row in described])
    kl = np.array([float(row['dw_kl']) for row in described])
    put('nCert', len(described), 'table 4, lines of arm D (certificates of arm R1)')
    put('dIJMin', f'{ij.min():.2f}', 'table 4, arm D, smallest difference of displacement from i to j (mm)')
    put('dJKMin', f'{jk.min():.4f}', 'table 4, arm D, smallest difference of displacement from j to k (mm)')
    put('dJKMed', f'{np.median(jk):.4f}', 'table 4, arm D, median difference from j to k (mm)')
    put('dJKMax', f'{jk.max():.3f}', 'table 4, arm D, largest difference from j to k (mm)')
    put('dKLMin', f'{kl.min():.2f}', 'table 4, arm D, smallest difference of displacement from k to l (mm)')
    put('nJKAbove', int((jk > 0.04).sum()), 'table 4, arm D, difference from j to k above 0.04 mm')
    put('nBudgetOrder', len(excluded('E1')), 'table 4, arm E1, excluded')
    put('nBudgetOrderKept', len(excluded('E1v')), 'table 4, arm E1v, excluded')
    pair = factors('S6Fh')
    put('nPairHold', len(arm('S6Fh')), 'table 4, lines of arm S6Fh')
    put('kPairHoldMax', f'{pair.max():.2f}', 'table 4, arm S6Fh, largest score')
    put('nPairHoldPos', int((pair > 0).sum()), 'table 4, arm S6Fh, positive score')
    sorption = [row for row in arm('Z2h') if row['duration_h'] != '']
    duration = np.array([float(row['duration_h']) for row in sorption])
    step = np.array([float(row['median_step_min']) for row in sorption])
    put('hSorptionMin', f'{duration.min():.0f}', 'table 4, arm Z2h, shortest window (hours)')
    put('hSorptionMed', f'{np.median(duration):.0f}', 'table 4, arm Z2h, median duration of the window (hours)')
    put('hSorptionMax', f'{duration.max():.0f}', 'table 4, arm Z2h, longest window (hours)')
    put('nSorptionLong', int((duration > 48).sum()), 'table 4, arm Z2h, windows longer than 48 hours')
    put('tStepMin', f'{step.min():.2f}', 'table 4, arm Z2h, smallest median sampling step (minutes)')
    put('tStepMax', f'{step.max():.2f}', 'table 4, arm Z2h, largest median sampling step (minutes)')
    put('nSorptionConcave', sum(1 for row in sorption if row['concave'] == 'True'),
        'table 4, arm Z2h, a concave function passes under the budget')
    put('nSorptionHalfExcl', sum(1 for row in sorption if row['verdict'] == words.EXCLUDED),
        'table 4, arm Z2h, excluded with half the envelope')
    put('nSorptionHalfNot', sum(1 for row in sorption if row['verdict'] == words.NOT_EXCLUDED),
        'table 4, arm Z2h, not excluded with half the envelope')
    half = np.sort(np.array([float(row['factor_half']) for row in sorption]))[::-1]
    put('kSorptionHalfMax', f'{half[0]:.3f}', 'table 4, arm Z2h, largest factor converted to half the envelope')
    put('kSorptionHalfSecond', f'{half[1]:.2f}', 'table 4, arm Z2h, second largest converted factor')
    put('nSorptionSwitchFirst', sum(1 for row in sorption if row['switch_index_evaluation_3'] == '0'),
        'table 4, arm Z2h, polygon of evaluation 3 with the switch at the first sample')
    put('nSorptionSwitchInner', sum(1 for row in sorption if row['switch_index_evaluation_3'] not in ('0', '')
                                    and 0 < int(row['switch_index_evaluation_3']) < int(row['n']) - 1),
        'table 4, arm Z2h, polygon of evaluation 3 with the switch at an interior sample')
    follow_up = arm('F:Z1v')
    put('nNum', len(follow_up), 'table 4, lines of arm F:Z1v')
    put('nNumFloatFive', sum(1 for row in follow_up if float(row['eps_float']) == 1e-5),
        'table 4, arm F:Z1v, smallest enlargement in double precision 1e-5')
    put('nNumFloatFour', sum(1 for row in follow_up if float(row['eps_float']) == 1e-4),
        'table 4, arm F:Z1v, smallest enlargement in double precision 1e-4')


def figure(table_2, workbook):
    """Numbers in the caption of the figure with the tensile record of the largest factor from the order."""
    order = [row for row in table_2 if row['arm'] == 'R1']
    best = max(order, key=lambda row: float(row['factor']))
    record = workbook.record(best['record'])
    win = tensile_records.window(record['force'], record['displacement'])
    F = win['F']
    rho = tensile_records.budget(F, win['F_max'], record['decimals'])
    i, j, k, l = ast.literal_eval(best['quadruple'])

    def recorded(x):        # the recorded decimal number, rounded half up to two places
        return str(Decimal(repr(float(x))).quantize(Decimal('0.01'), rounding=ROUND_HALF_UP))
    origin = f'record {best["record"]} (largest factor of arm R1), certificate (i, j, k, l): '
    for name, x in (('figFi', i), ('figFj', j), ('figFk', k), ('figFl', l)):
        put(name, recorded(F[x]), origin + f'force at {name[-1]} (kN)')
    put('figDa', f'{F[j] - F[i]:.2f}', origin + 'rise from i to j (kN)')
    put('figDb', f'{F[j] - F[k]:.2f}', origin + 'fall from j to k (kN)')
    put('figDc', f'{F[l] - F[k]:.2f}', origin + 'rise from k to l (kN)')
    put('figBa', f'{rho[i] + rho[j]:.2f}', origin + 'sum of the budgets of i and j (kN)')
    put('figBb', f'{rho[j] + rho[k]:.2f}', origin + 'sum of the budgets of j and k (kN)')
    put('figBc', f'{rho[k] + rho[l]:.2f}', origin + 'sum of the budgets of k and l (kN)')


def selection(log, workbook):
    """Numbers on the selection of the tensile records (supplement, Section S1)."""
    sheets = workbook.record_names()
    evaluated = common.tensile_record_names()
    left_out = common.tensile_records_not_evaluated()
    names = [name for name, _ in left_out]
    log.check(len(set(evaluated)) == len(evaluated) and len(set(names)) == len(names)
              and not set(evaluated) & set(names) and set(evaluated) | set(names) == set(sheets),
              'every record sheet of the workbook is either evaluated or listed as not evaluated')
    log.check(all(reason in [text for _, text in LEFT_OUT] for _, reason in left_out),
              'every record that is not evaluated is listed with one of the three reasons')
    put('nSheets', len(sheets), 'workbook, sheets whose name is a number')
    for macro, text in LEFT_OUT:
        put(macro, sum(1 for _, reason in left_out if reason == text),
            f'tensile_records_not_evaluated.txt, reason: {text}')


def main(workbook_path, folder):
    log = common.Log(os.path.join(folder, 'log_paper_numbers.txt'))
    log.check(common.sha256(workbook_path) == common.WORKBOOK_SHA256, 'checksum of the workbook as listed')
    tables = {}
    for number_, columns in ((1, words.COLUMNS_1), (2, words.COLUMNS_2), (3, words.COLUMNS_3), (4, words.COLUMNS_4)):
        common.check_table(log, folder, number_)
        tables[number_] = common.read_table(common.table_path(folder, number_), columns)
    workbook = tensile_records.Workbook(workbook_path)
    evaluation_1(tables[1], workbook)
    evaluation_2(tables[2], workbook)
    evaluation_3(tables[3])
    evaluation_4(tables[4])
    figure(tables[2], workbook)
    selection(log, workbook)
    with open(os.path.join(folder, 'numbers.tex'), 'w', encoding='utf-8') as fh:
        fh.write('% written by paper_numbers.py from the four result tables, the records and the lists of the tensile '
                 'records\n' + '\n'.join(MACROS) + '\n')
    with open(os.path.join(folder, 'numbers_origin.txt'), 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(ORIGINS) + '\n')
    names = [line.split(' = ')[0] for line in ORIGINS]
    log.check(len(names) == len(set(names)), f'{len(names)} numbers written, every name once')
    return log.close()


if __name__ == '__main__':
    sys.exit(main(sys.argv[1], sys.argv[2]))
