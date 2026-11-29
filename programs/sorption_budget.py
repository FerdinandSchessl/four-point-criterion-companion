#!/usr/bin/env python3
"""Sorption budget: largest range of the mass signal over a sliding window of at most 48 hours in the records of the
stability study (supplement, Section S7).

Usage:  sorption_budget.py STABILITY_FOLDER OUTPUT_FOLDER

  STABILITY_FOLDER  folder with the files Lab*run*.csv of the data set of the stability study
  OUTPUT_FOLDER     receives sorption_budget_runs.csv (one line per run) and log_sorption_budget.txt

A run is a text file with the columns time (minutes), mass (mg), relative humidity and temperature; a line is read if
all four hold numbers. A run with fewer than ten such lines is listed as 'too few samples' and is not evaluated. For
each run the target humidity is the median humidity of the second half of the run (by time).
For every sample the window is taken that ends at this sample and reaches back at most 48 hours. A window counts if it
spans at least 24 hours and at least 95 percent of its samples lie within 2 percentage points of the target humidity
and within 25 +- 1.5 degrees Celsius. The range of a run is the largest difference between the maximum and the minimum
of the mass over its counted windows; runs without a counted window have no range. The budget is the largest range
over all runs. For each evaluated run the table also gives half the unit of the last recorded decimal place of the
mass (0 for a mass without decimal places), rounded to six decimal places: a mass recorded with six or more decimal
places shows 0.000000. The decimal places are counted as the characters after the decimal point, which assumes masses
written in fixed-point notation, as in the archived files.
"""
import csv
import glob
import os
import sys
from collections import deque

import numpy as np

import common

SPAN = 48.0 * 60.0      # minutes
COLUMNS = ('run', 'samples', 'target_humidity', 'range_mg', 'half_last_place_mg', 'counted_windows', 'note')


def decimal_places(text):
    return len(text.split('.')[1]) if '.' in text else 0


def read_run(path):
    t, m, rh, tp, decimals = [], [], [], [], 0
    with open(path, newline='', encoding='utf-8-sig', errors='replace') as fh:
        rows = csv.reader(fh)
        next(rows)
        for row in rows:
            if len(row) < 4:
                continue
            try:
                tv, mv, rv, pv = float(row[0]), float(row[1]), float(row[2]), float(row[3])
            except ValueError:
                continue
            t.append(tv)
            m.append(mv)
            rh.append(rv)
            tp.append(pv)
            decimals = max(decimals, decimal_places(row[1].strip()))
    return np.asarray(t), np.asarray(m), np.asarray(rh), np.asarray(tp), decimals


def run_range(t, m, rh, tp):
    """Returns (target humidity, largest range over the counted windows, number of counted windows)."""
    o = np.argsort(t, kind='stable')
    t, m, rh, tp = t[o], m[o], rh[o], tp[o]
    half = t[0] + (t[-1] - t[0]) / 2
    target = float(np.median(rh[t >= half]))
    within = (np.abs(rh - target) <= 2.0) & (np.abs(tp - 25.0) <= 1.5)
    prefix = np.concatenate([[0], np.cumsum(within)])
    largest, counted = 0.0, 0
    maxima, minima = deque(), deque()       # positions of the running maximum and minimum of the mass in the window
    j = 0
    for i in range(len(t)):
        while maxima and m[maxima[-1]] <= m[i]:
            maxima.pop()
        maxima.append(i)
        while minima and m[minima[-1]] >= m[i]:
            minima.pop()
        minima.append(i)
        while t[i] - t[j] > SPAN:
            if maxima[0] == j:
                maxima.popleft()
            if minima[0] == j:
                minima.popleft()
            j += 1
        if t[i] - t[j] >= 0.5 * SPAN:
            share = (prefix[i + 1] - prefix[j]) / (i - j + 1)
            if share >= 0.95:
                counted += 1
                largest = max(largest, m[maxima[0]] - m[minima[0]])
    return target, largest, counted


def main(stability_folder, folder):
    os.makedirs(folder, exist_ok=True)
    log = common.Log(os.path.join(folder, 'log_sorption_budget.txt'))
    paths = sorted(glob.glob(os.path.join(stability_folder, 'Lab*run*.csv')))
    log.check(common.sorption_digest(paths) == common.STABILITY_SHA256,
              f'checksum of the {len(paths)} files of the stability study as listed')
    lines = []
    for path in paths:
        name = os.path.basename(path)
        t, m, rh, tp, decimals = read_run(path)
        if len(t) < 10:
            lines.append((name, len(t), np.nan, np.nan, np.nan, 0, 'too few samples'))
            continue
        target, largest, counted = run_range(t, m, rh, tp)
        half_place = 0.5 * 10 ** (-decimals) if decimals > 0 else 0.0
        if counted == 0:
            lines.append((name, len(t), target, np.nan, half_place, 0, 'no counted window'))
        else:
            lines.append((name, len(t), target, largest, half_place, counted, ''))
    log.say(f"{'run':22s} {'samples':>7s} {'target':>7s} {'range_mg':>12s} {'half_mg':>9s}  windows")
    ranges = []
    with open(os.path.join(folder, 'sorption_budget_runs.csv'), 'w', newline='') as fh:
        writer = csv.writer(fh)
        writer.writerow(COLUMNS)
        for name, n, target, largest, half_place, counted, note in lines:
            has_range = largest == largest
            text = f'{largest:12.6f}' if has_range else f"{'none':>12s}"
            log.say(f'{name:22s} {n:7d} {target:7.2f} {text} {half_place:9.6f}  {note if note else counted}')
            writer.writerow([name, n, '' if target != target else f'{target:.2f}',
                             f'{largest:.6f}' if has_range else '',
                             '' if half_place != half_place else f'{half_place:.6f}', counted, note])
            if has_range:
                ranges.append(largest)
    ranges = np.array(ranges)
    median = float(np.median(ranges))
    log.say(f'\nRUNS WITH A RANGE: {len(ranges)} of {len(lines)}')
    log.say(f'BUDGET (largest range): {ranges.max():.6f} mg')
    log.say(f'median: {median:.6f} mg; 90th percentile: {np.percentile(ranges, 90):.6f} mg')
    for name, n, target, largest, half_place, counted, note in lines:
        if largest == largest and largest > 10 * median:
            log.say(f'NOTE: {name} range {largest:.6f} mg > 10 times the median (it stays in the maximum)')
    log.check(f'{ranges.max():.6f}' == '0.138400', 'the budget is 0.1384 mg, the value used in the evaluations')
    return log.close()


if __name__ == '__main__':
    sys.exit(main(sys.argv[1], sys.argv[2]))
