"""Pair of triples: the rule of Section S2 of the supplement, its score, and the earlier examination.

Rule. With x0 the abscissa of the first sample of the window and L the span of the window, six target positions
x0 + c L are set, with c = 0.2 - 1/12, 0.2, 0.2 + 1/12 for the first triple T and c = 0.8 - 1/12, 0.8, 0.8 + 1/12 for
the second triple T'. For each target the sample with the nearest abscissa is taken, targets and distances being
computed in double precision (the first one if two computed distances are equal).
If the six samples are not distinct, the rule gives no verdict. The evaluations take the six samples among the samples
of the window. The earlier examination took them among all retained samples of a tensile record, also those before
the window, and among all samples of a sorption record; the two functions for the earlier examination do the same.
For the tensile records the two selections are compared in every window (check_same_samples).

score(...)                         K_6 = min(-D_T(s)/r_T, D_T'(s)/r_T') with a budget for every sample
score_with_exact_test(...)         the same, with a test of both inequalities in exact arithmetic if K_6 > 1
earlier_examination_tensile(...)   outcome of the earlier examination of a tensile record
earlier_examination_sorption(...)  outcome of the earlier examination of a sorption record
check_earlier_counts(...)          check line: the counts of the earlier examination of the tensile records
check_earlier_selection(...)       check line: the earlier examination selects among all retained samples
same_samples(...)                  whether both selections give the same six samples in a window of a tensile record
check_same_samples(...)            check line: both selections give the same six samples in every window

The earlier examination compared D_T and D_T' with one bound per triple, twice the budget of the largest value of the
triple, and distinguished three outcomes: both inequalities hold beyond the bound; the six samples show no
concave-convex order; they show one within the bound, or the examination is not possible (the conditions are in the
two functions below). Its outcomes fill a column of the table of evaluation 1.
Nothing is written by this module.
"""
from collections import Counter

import numpy as np

import four_point
import sorption_records
import tensile_records
import words
from exact import as_fraction


def nearest_samples(x, x0, L):
    """Positions of the six samples selected by the rule."""
    d = L / 12
    targets = [x0 + 0.2 * L - d, x0 + 0.2 * L, x0 + 0.2 * L + d, x0 + 0.8 * L - d, x0 + 0.8 * L, x0 + 0.8 * L + d]
    return [int(np.argmin(np.abs(x - target))) for target in targets]


def score_with_exact_test(x, s, rho, rho_exact, x0, L):
    """Returns (K_6, exact, positions) for the samples (x, s) of a window with budgets rho. K_6 is None if the six
    samples are not distinct. exact is None unless K_6 > 1 and exact budgets are given; then it tells whether both
    inequalities hold in rational arithmetic."""
    idx = nearest_samples(x, x0, L)
    if len(set(idx)) != 6:
        return None, None, idx
    d1, l1 = four_point.D_triple(x, s, idx[0], idx[1], idx[2])
    d2, l2 = four_point.D_triple(x, s, idx[3], idx[4], idx[5])
    r1 = l1 * rho[idx[0]] + rho[idx[1]] + (1 - l1) * rho[idx[2]]
    r2 = l2 * rho[idx[3]] + rho[idx[4]] + (1 - l2) * rho[idx[5]]
    factor = float(min(-d1 / r1, d2 / r2))
    exact = None
    if factor > 1 and rho_exact is not None:
        X = {i: as_fraction(x[i]) for i in idx}
        S = {i: as_fraction(s[i]) for i in idx}

        def D(a, b, c):
            lam = (X[c] - X[b]) / (X[c] - X[a])
            return lam * S[a] + (1 - lam) * S[c] - S[b], lam * rho_exact[a] + rho_exact[b] + (1 - lam) * rho_exact[c]
        e1, q1 = D(idx[0], idx[1], idx[2])
        e2, q2 = D(idx[3], idx[4], idx[5])
        exact = bool(-e1 > q1 and e2 > q2)
    return factor, exact, idx


def score(x, s, rho, x0, L):
    """K_6 for the samples (x, s) of a window with budgets rho; None if the six samples are not distinct."""
    return score_with_exact_test(x, s, rho, None, x0, L)[0]


def _D_earlier(x, y):
    a = (x[2] - x[1]) / (x[2] - x[0])
    return a * y[0] - y[1] + (1 - a) * y[2]


def _outcome(d1, d2, r1, r2):
    if (-d1 - r1 > 0) and (d2 - r2 > 0):
        return words.EARLIER_EXCLUDED
    if not (d1 < 0 < d2):
        return words.EARLIER_NO_ORDER
    return words.EARLIER_WITHIN_BOUND


def earlier_examination_tensile(win, decimals):
    """Earlier examination of a tensile record. win: window of the record (tensile_records.window); decimals: number
    of decimal places of the force column. The six samples are taken among all retained samples of the record, also
    those before the window, as in the earlier examination. Bound of a triple: twice the sum of 0.01 max(|F|, 0.2 F_max)
    for the largest force of the triple, 0.02 mm times the secant slope of the window, and half the unit of the last
    decimal place. Returns dict(outcome, ...)."""
    if win['status'] != 'OK':
        return dict(outcome=words.EARLIER_WITHIN_BOUND)
    W, F, F_max, L = win['W_all'], win['F_all'], win['F_max'], win['L']
    idx = nearest_samples(W, win['w0'], L)
    if len(set(idx)) != 6:
        return dict(outcome=words.EARLIER_WITHIN_BOUND)
    x = W[idx]
    y = F[idx] - F[idx[0]]
    d1 = _D_earlier(x[:3], y[:3])
    d2 = _D_earlier(x[3:], y[3:])
    half = tensile_records.half_last_place(decimals)
    displacement_term = 0.02 * (F_max - win['F_start']) / L

    def bound(group):
        largest = max(abs(F[idx[k]]) for k in group)
        force_term = 0.01 * max(largest, 0.2 * F_max)
        return 2.0 * (force_term + displacement_term + half)
    r1, r2 = bound([0, 1, 2]), bound([3, 4, 5])
    return dict(outcome=_outcome(d1, d2, r1, r2), d1=d1, d2=d2, r1=r1, r2=r2)


def earlier_examination_sorption(record):
    """Earlier examination of a sorption record (sorption_records.read). The six samples are selected among all
    samples of the record by their time stamps; the humidity and temperature bands are required for at least 95 percent
    of the samples between the first and the last of the six. Bound of a triple: twice the budget of a sample.
    Returns dict(outcome, ...); t0 and L (first sample and duration of the window) are included if all steps succeed."""
    t, rh, tp = record['time'], record['humidity'], record['temperature']
    win = sorption_records.humidity_window(t, rh)
    if win['status'] != 'OK':
        return dict(outcome=words.EARLIER_WITHIN_BOUND)
    t0 = t[win['first']]
    L = t[win['last']] - t0
    idx = nearest_samples(t, t0, L)
    if len(set(idx)) != 6:
        return dict(outcome=words.EARLIER_WITHIN_BOUND)
    segment = (t >= t[idx[0]]) & (t <= t[idx[5]])
    rh_ok = float(np.mean(np.abs(rh[segment] - win['target']) <= 2.0))
    tp_ok = float(np.mean(np.abs(tp[segment] - 25.0) <= 1.5))
    if rh_ok < 0.95 or tp_ok < 0.95:
        return dict(outcome=words.EARLIER_WITHIN_BOUND)
    t2, m = record['time_of_mass'], record['mass']
    if len(t2) != len(t) or not np.allclose(t2, t, rtol=0, atol=1e-9):
        return dict(outcome=words.EARLIER_WITHIN_BOUND)
    x = t2[idx]
    y = m[idx] - m[idx[0]]
    d1 = _D_earlier(x[:3], y[:3])
    d2 = _D_earlier(x[3:], y[3:])
    r = 2.0 * (sorption_records.ENVELOPE + sorption_records.half_last_place(record['decimals']))
    return dict(outcome=_outcome(d1, d2, r, r), d1=d1, d2=d2, r=r, t0=float(t0), L=float(L))


# Counts of the earlier examination of the tensile records, as stated in the specifications of the evaluations
EARLIER_COUNTS = {'as recorded': {words.EARLIER_NO_ORDER: 191, words.EARLIER_WITHIN_BOUND: 39},
                  'removed': {words.EARLIER_NO_ORDER: 200, words.EARLIER_WITHIN_BOUND: 30}}


def check_earlier_counts(log, workbook, names):
    """Check line of the log: the earlier examination of the tensile records gives the counts stated in the
    specifications (no concave-convex order / within the bound / excluded: 191 / 39 / 0 with the hold kept and
    200 / 30 / 0 with the hold removed)."""
    counts = {}
    for hold in EARLIER_COUNTS:
        outcomes = Counter()
        for name in names:
            record = workbook.record(name)
            F, W, _ = tensile_records.samples(record, hold)
            outcomes[earlier_examination_tensile(tensile_records.window(F, W), record['decimals'])['outcome']] += 1
        counts[hold] = dict(outcomes)
    log.check(counts == EARLIER_COUNTS,
              'counts of the earlier examination with the pair of triples reproduced: 191 / 39 / 0 '
                                        'with the hold kept, 200 / 30 / 0 with the hold removed')


def check_earlier_selection(log):
    """Check line of the log: the earlier examination of a tensile record takes the six samples among all retained
    samples of the record. In the artificial record below the first target, 14.0, is in double precision equally near
    to the retained sample just before the window (-1e-16) and to the first sample of the window (0.0): both computed
    distances are 14.0. The selection among all retained samples takes the
    former and gives the outcome 'excluded'; a selection among the samples of the window alone would take the latter
    and give 'no concave-convex order'. On this record the two selections differ, and same_samples must say so."""
    W = np.concatenate([[-1e-16, 0.0], np.arange(29.0, 120.25, 0.5)])
    F = np.full(len(W), 20.0)
    F[0] = 0.0
    F[W == 29.0] = 18.0
    F[W == 96.0] = 10.0
    F[-1] = 30.0
    win = tensile_records.window(F, W)
    outcome = earlier_examination_tensile(win, 4)['outcome']
    window_only = earlier_examination_tensile(dict(win, W_all=win['W'], F_all=win['F']), 4)['outcome']
    log.check(win['status'] == 'OK' and len(win['W']) == 184 and len(win['W_all']) == 185
              and outcome == words.EARLIER_EXCLUDED and window_only == words.EARLIER_NO_ORDER
              and not same_samples(win),
              'earlier examination: the six samples are taken among all retained samples of the record (artificial '
              'record with a tie at the first target: excluded; among the samples of the window alone: no order; the '
              'two selections differ there)')


def same_samples(win):
    """Whether the six samples taken among the samples of the window (as in the scores of the evaluations) are the six
    samples taken among all retained samples of the record (as in the earlier examination): the same positions in the
    record, hence the same displacements and forces. win: window of a tensile record with status 'OK'."""
    inside = np.nonzero((win['W_all'] >= win['w0']) & (win['W_all'] <= win['w_end']))[0]
    in_window = [int(inside[i]) for i in nearest_samples(win['W'], win['w0'], win['L'])]
    return in_window == nearest_samples(win['W_all'], win['w0'], win['L'])


def check_same_samples(log, workbook, names):
    """Check line of the log: in every window of the tensile records, with the hold kept and with the hold removed,
    the six samples taken among the samples of the window are the six samples of the earlier examination. The line
    also states in how many of the windows retained samples precede the window."""
    windows, agree, preceded = 0, 0, 0
    for hold in EARLIER_COUNTS:
        for name in names:
            record = workbook.record(name)
            F, W, _ = tensile_records.samples(record, hold)
            win = tensile_records.window(F, W)
            if win['status'] != 'OK':
                continue
            windows += 1
            agree += bool(same_samples(win))
            preceded += bool(win['W_all'][0] < win['w0'])
    log.check(windows > 0 and agree == windows,
              f'the six samples taken within the window are the six samples of the earlier examination in {agree} of '
              f'the {windows} windows of the tensile records (hold kept and hold removed; retained samples precede '
              f'the window in {preceded} of them)')
