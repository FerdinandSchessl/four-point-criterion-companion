"""Sorption records: reading the files of the archived data set, window and budget.

The rules are those of Section S7 of the supplement. Nothing is written by this module.

Reading. A record is a text file with comma-separated columns: time in minutes (column 1), mass in mg (column 2),
relative humidity in percent (column 3) and temperature in degrees Celsius (column 4); the first line is a header.
A line is read for a set of columns if Python's float() accepts the text in each of them ('nan' and 'inf' included);
such columns are said to hold numbers. The number of decimal places of the mass is the largest number of characters
after the decimal point in the mass column; for masses written in fixed-point notation, as in the archived files,
these are the decimal places.

Window. The target is the median humidity of the second half of the record (by time). The window extends from the
first sample at which the humidity has reached the target minus 1 percentage point to the last sample within 2
percentage points of the target. A record is evaluated if at least 95 percent of the samples of the window have a
humidity within 2 percentage points of the target and, separately, at least 95 percent have a temperature within
25 +- 1.5 degrees Celsius.
"""
import csv

import numpy as np

import words

ENVELOPE = 0.138400     # mg: the budget obtained from the stability study (sorption_budget.py)
MIN_SAMPLES = 30


def read_columns(path, which):
    """Returns (list of arrays, decimals) for the columns with the positions `which` (from 0)."""
    out = [[] for _ in which]
    decimals = 0
    with open(path, newline='', encoding='utf-8-sig', errors='replace') as fh:
        rows = csv.reader(fh)
        next(rows)
        for row in rows:
            try:
                values = [float(row[k]) for k in which]
            except (ValueError, IndexError):
                continue
            for o, v in zip(out, values):
                o.append(v)
            if 1 in which:
                text = row[1].strip()
                if '.' in text:
                    decimals = max(decimals, len(text.split('.')[1]))
    return [np.asarray(o) for o in out], decimals


def read(path):
    """Returns dict(time, humidity, temperature, time_of_mass, mass, decimals). time, humidity and temperature come
    from the lines in which these three columns hold numbers, time_of_mass and mass from the lines in which time and
    mass hold numbers; both groups are sorted by time (equal time stamps stay in the order of the file)."""
    (t, rh, tp), _ = read_columns(path, [0, 2, 3])
    (t2, m), decimals = read_columns(path, [0, 1])
    o, o2 = np.argsort(t, kind='stable'), np.argsort(t2, kind='stable')
    return dict(time=t[o], humidity=rh[o], temperature=tp[o], time_of_mass=t2[o2], mass=m[o2], decimals=decimals)


def humidity_window(t, rh):
    """First and last sample of the window from time and humidity alone.
    Returns dict(status, reason, target, first, last, mask)."""
    if len(t) < MIN_SAMPLES:
        return dict(status=words.NOT_EVALUABLE, reason=words.UNDER_30_SAMPLES)
    half = t[0] + (t[-1] - t[0]) / 2
    target = float(np.median(rh[t >= half]))
    reached = rh >= target - 1.0
    if not reached.any():
        return dict(status=words.NOT_EVALUABLE, reason=words.TARGET_NOT_REACHED)
    first = int(np.argmax(reached))
    band = np.abs(rh - target) <= 2.0
    if not band.any():
        return dict(status=words.NOT_EVALUABLE, reason=words.BAND_NOT_REACHED)
    last = len(rh) - 1 - int(np.argmax(band[::-1]))
    if t[last] - t[first] <= 0:
        return dict(status=words.NOT_EVALUABLE, reason=words.WINDOW_LENGTH_ZERO)
    mask = (t >= t[first]) & (t <= t[last])
    if mask.sum() < MIN_SAMPLES:
        return dict(status=words.NOT_EVALUABLE, reason=words.UNDER_30_IN_WINDOW)
    return dict(status='OK', reason='', target=target, first=first, last=last, mask=mask)


def window(t, rh, tp):
    """Window of a record from time, humidity and temperature (the mass is not used).
    Returns dict(status, reason, mask, target, t0, t_end)."""
    win = humidity_window(t, rh)
    if win['status'] != 'OK':
        return win
    mask, target = win['mask'], win['target']
    rh_ok = float(np.mean(np.abs(rh[mask] - target) <= 2.0))
    tp_ok = float(np.mean(np.abs(tp[mask] - 25.0) <= 1.5))
    if rh_ok < 0.95 or tp_ok < 0.95:
        return dict(status=words.NOT_EVALUABLE, reason=words.VALIDITY_BAND.format(rh_ok, tp_ok))
    return dict(status='OK', reason='', mask=mask, target=target, t0=float(t[win['first']]),
                t_end=float(t[win['last']]))


def strictly_increasing(t, *series):
    """Of samples with equal time stamps the first is kept. Returns (t, series..., number of removed samples)."""
    running = np.maximum.accumulate(t)
    keep = np.concatenate([[True], t[1:] > running[:-1]])
    return (t[keep],) + tuple(r[keep] for r in series) + (int((~keep).sum()),)


def half_last_place(decimals):
    """Half the unit of the last recorded decimal place of the mass (0 if no decimal place is recorded)."""
    return 0.5 * 10 ** (-decimals) if decimals > 0 else 0.0


def budget(n, decimals, envelope=ENVELOPE):
    """Budget of each of n samples: the envelope plus half the unit of the last recorded decimal place."""
    return np.full(n, envelope + half_last_place(decimals))
