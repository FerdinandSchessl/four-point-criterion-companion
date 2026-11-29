"""Tensile records: reading the workbook of the archived data set, the hold near 8 kN, window and force budget.

The rules are those of Section S1 of the supplement. Nothing is written by this module.

Reading. The workbook is an xlsx archive; each record is one sheet with time in column A, force in column B and the
displacement of the machine in column C. A cell is read if its stored value follows the cell tag directly, float()
accepts it and the cell does not point to a shared string (the headers). So boolean cells (1, 0) and text cells such
as '7.25' can be read as well, while cells with a formula, whose stored value follows the formula, are skipped.
A sample is a row that has a number in both columns B and C. The number of decimal places of the force column is the
largest number of places after the decimal point among its cells written without an exponent.

Hold. The search section runs from the first sample with a force of at least HOLD_START to the sample before the first
later sample with a force above HOLD_STOP. Within it, the hold is the run of at least two consecutive samples of longest
duration whose displacements differ by at most HOLD_TOLERANCE (the earlier run in case of a tie); the comparisons of
the displacement span and of the durations allow a margin of 1e-12.

Window. Samples are taken in the order of recording; a sample is retained if its displacement exceeds all earlier
displacements. The window extends from the first retained sample with at least 2 percent of the maximum force of the
retained samples to the retained sample of maximum force.
"""
import re
import zipfile
from collections import deque
from fractions import Fraction

import numpy as np

import words
from exact import as_fraction

HOLD_START = 7.9        # kN
HOLD_STOP = 8.5         # kN
HOLD_TOLERANCE = 0.0002  # mm
MIN_SAMPLES = 100

_CELL = re.compile(r'<c ([^>]*)>(?:<v>([^<]*)</v>)?', re.S)
_REFERENCE = re.compile(r'r="([A-Z]+)(\d+)"')
_TYPE = re.compile(r't="(\w+)"')


class Workbook:
    """Cells of the sheets of an xlsx workbook, read directly from the archive by the rule of the module text."""

    def __init__(self, path):
        self._zip = zipfile.ZipFile(path)
        book = self._zip.read('xl/workbook.xml').decode('utf-8', 'replace')
        relations = self._zip.read('xl/_rels/workbook.xml.rels').decode('utf-8', 'replace')
        self._sheets = re.findall(r'<sheet name="([^"]+)"[^>]*r:id="(rId\d+)"', book)
        self._target = dict(re.findall(r'Id="(rId\d+)" Type="[^"]*worksheet" Target="([^"]+)"', relations))
        self._id = dict(self._sheets)
        self._cache = {}

    def record_names(self):
        """Names of the record sheets in the order of the workbook: the sheets whose name is a number."""
        return [name for name, _ in self._sheets if name.isdigit()]

    def columns(self, name):
        """Returns (columns, decimals): columns[letter][row] = number; decimals of the force column B."""
        if name not in self._cache:
            target = 'xl/' + self._target[self._id[name]].replace('../', '').lstrip('/')
            xml = self._zip.read(target).decode('utf-8', 'replace')
            columns, decimals = {}, 0
            for cell in _CELL.finditer(xml):
                attributes, value = cell.group(1), cell.group(2)
                if value is None:
                    continue
                kind = _TYPE.search(attributes)
                if kind and kind.group(1) == 's':
                    continue
                reference = _REFERENCE.search(attributes)
                if not reference:
                    continue
                letter, row = reference.group(1), int(reference.group(2))
                try:
                    number = float(value)
                except ValueError:
                    continue
                columns.setdefault(letter, {})[row] = number
                if letter == 'B' and '.' in value and 'E' not in value.upper():
                    decimals = max(decimals, len(value.split('.')[1]))
            self._cache[name] = (columns, decimals)
        return self._cache[name]

    def record(self, name):
        """Returns dict(time, force, displacement, decimals). time is None if a sample has no number in column A."""
        columns, decimals = self.columns(name)
        force_cells, displacement_cells = columns.get('B', {}), columns.get('C', {})
        rows = sorted(set(force_cells) & set(displacement_cells))
        force = np.array([force_cells[r] for r in rows])
        displacement = np.array([displacement_cells[r] for r in rows])
        time_cells = columns.get('A', {})
        time = None if any(r not in time_cells for r in rows) else np.array([time_cells[r] for r in rows], dtype=float)
        return dict(time=time, force=force, displacement=displacement, decimals=decimals)


def find_hold(time, force, displacement, start=HOLD_START, stop=HOLD_STOP, tolerance=HOLD_TOLERANCE):
    """Returns (first, last) indices of the hold, or None. See the module text for the rule."""
    n = len(force)
    if n == 0:
        return None
    reached = np.nonzero(force >= start)[0]
    if len(reached) == 0:
        return None
    i0 = int(reached[0])
    beyond = np.nonzero(force[i0 + 1:] > stop)[0]
    i_end = i0 + 1 + int(beyond[0]) if len(beyond) else n          # exclusive
    best = None
    largest, smallest = deque(), deque()                             # indices of running maximum and minimum
    a = i0
    for b in range(i0, i_end):
        while largest and displacement[largest[-1]] <= displacement[b]:
            largest.pop()
        largest.append(b)
        while smallest and displacement[smallest[-1]] >= displacement[b]:
            smallest.pop()
        smallest.append(b)
        while displacement[largest[0]] - displacement[smallest[0]] > tolerance + 1e-12:
            a += 1
            while largest[0] < a:
                largest.popleft()
            while smallest[0] < a:
                smallest.popleft()
        if b > a:
            duration = time[b] - time[a]
            if best is None or duration > best[2] + 1e-12:
                best = (a, b, duration)
    if best is None:
        return None
    return best[0], best[1]


def hold_status(record):
    """Returns (status, first, resume, n): first = first sample of the hold, resume = first sample after its end at
    which the force again reaches the force at its beginning (n if there is none)."""
    force, displacement, time = record['force'], record['displacement'], record['time']
    n = len(force)
    if time is None:
        return words.HOLD_NO_TIME, None, None, n
    hold = find_hold(time, force, displacement)
    if hold is None:
        return words.HOLD_NONE, None, None, n
    first, last = hold
    again = np.nonzero(force[last + 1:] >= float(force[first]))[0]
    resume = last + 1 + int(again[0]) if len(again) else n
    return words.HOLD_FOUND, first, resume, n


def samples(record, hold='as recorded'):
    """Force and displacement of a record in one of three variants:
    'as recorded'            all samples;
    'removed'                the samples after the first sample of the hold and before the resume sample are removed,
                             and the displacements of the later samples are reduced by the displacement accumulated
                             over the removed part;
    'removed, not shifted'   the same samples are removed, the recorded displacements are kept.
    Returns (force, displacement, status); status is the word of the hold ('' for the samples as recorded)."""
    force, displacement = record['force'], record['displacement']
    if hold == 'as recorded':
        return force, displacement, ''
    status, first, resume, n = hold_status(record)
    if status != words.HOLD_FOUND:
        return force, displacement, status
    keep = np.ones(n, dtype=bool)
    keep[first + 1:resume] = False
    if hold == 'removed':
        shifted = displacement.astype(float).copy()
        if resume < n:
            shifted[resume:] = shifted[resume:] - (displacement[resume] - displacement[first])
        return force[keep], shifted[keep], status
    if hold == 'removed, not shifted':
        return force[keep], displacement[keep], status
    raise ValueError(hold)


def window(force, displacement):
    """Window of a record. Returns dict(status, reason, index, W, F, F_max, F_start, L, w0, w_end, W_all, F_all):
    index = indices of the retained samples of the window in the given arrays, W and F = their displacements and
    forces, W_all and F_all = displacements and forces of all retained samples of the record."""
    force = np.asarray(force, float)
    displacement = np.asarray(displacement, float)
    if len(force) < MIN_SAMPLES:
        return dict(status=words.NOT_EVALUABLE, reason=words.UNDER_100_SAMPLES)
    retained = np.zeros(len(displacement), dtype=bool)
    largest = -np.inf
    for i, value in enumerate(displacement):
        if value > largest:
            retained[i] = True
            largest = value
    index = np.nonzero(retained)[0]
    Wm, Fm = displacement[index], force[index]
    i_max = int(np.argmax(Fm))
    F_max = float(Fm[i_max])
    w_end = float(Wm[i_max])
    threshold = 0.02 * F_max
    start = int(np.argmax(Fm >= threshold))
    if Fm[start] < threshold:
        return dict(status=words.NOT_EVALUABLE, reason=words.THRESHOLD_NOT_REACHED)
    w0 = float(Wm[start])
    L = w_end - w0
    inside = (Wm >= w0) & (Wm <= w_end)
    if L <= 0 or inside.sum() < MIN_SAMPLES:
        return dict(status=words.NOT_EVALUABLE, reason=words.WINDOW_TOO_SHORT)
    return dict(status='OK', reason='', index=index[inside], W=Wm[inside], F=Fm[inside], F_max=F_max,
                F_start=float(Fm[start]), L=L, w0=w0, w_end=w_end, W_all=Wm, F_all=Fm)


def half_last_place(decimals):
    """Half the unit of the last stored decimal place of the force column; 0.0005 if the column has no decimal place."""
    return 0.5 * 10 ** (-decimals) if decimals > 0 else 0.0005


def secant_slope(win):
    """Slope of the secant of the window, from its first sample to the sample of maximum force."""
    return (win['F_max'] - win['F_start']) / win['L']


def steepest_slope(win):
    """Largest absolute slope of the chords that join each sample of the window to the nearest earlier sample at least
    one twelfth of the window length before it; at least the slope of the secant."""
    F, W, L = win['F'], win['W'], win['L']
    slope = 0.0
    j = 0
    for i in range(len(W)):
        while W[i] - W[j] >= L / 12:
            j += 1
        if j > 0:                           # W[i] - W[j-1] >= L/12 is the closest admissible partner
            slope = max(slope, abs(F[i] - F[j - 1]) / (W[i] - W[j - 1]))
    return max(slope, secant_slope(win))


def budget(values, F_max, decimals, slope=None):
    """Budget of each value: 0.01 max(|F|, 0.2 F_max), plus 0.02 mm times slope if a slope is given (budget with a
    displacement term), plus half the unit of the last stored decimal place; the terms are added in this order."""
    if slope is None:
        return 0.01 * np.maximum(np.abs(values), 0.2 * F_max) + half_last_place(decimals)
    return 0.01 * np.maximum(np.abs(values), 0.2 * F_max) + 0.02 * slope + half_last_place(decimals)



def budget_exact(values, F_max, decimals, slope=None):
    """The same budget as a list of fractions; slope, if given, is a fraction."""
    half = Fraction(1, 2) * Fraction(1, 10 ** decimals) if decimals > 0 else Fraction(5, 10000)
    largest = as_fraction(F_max)
    displacement_term = Fraction(1, 50) * slope if slope is not None else Fraction(0)
    return [Fraction(1, 100) * max(abs(as_fraction(f)), Fraction(1, 5) * largest) + half + displacement_term
            for f in values]
