"""Exact verification of non-exclusions: one-switch polygons within the budget.

For a window that is not excluded, a one-switch polygon is constructed and then verified in exact rational arithmetic to
lie within the budget at every sample (polygon.verify_polygon). The construction takes the switch sample and the value
there from the double-precision criterion for a tube no wider than the budget (tube.passes, tube.side_lines) and the
other vertices from exact hulls; only the exact verification against the full budget counts.
Nothing is written by this module.
"""
import numpy as np

import polygon
import tube
from exact import as_fraction


def switch_candidate(t, lo, up):
    """Switch position m and value there for the tube [lo, up] in double precision; None if the criterion finds no
    function of the class."""
    found, m, _ = tube.passes(t, lo, up)
    if not found:
        return None
    e, f = tube.side_lines(t, lo, up)
    return m, 0.5 * (max(lo[m], e[m]) + min(up[m], f[m]))


def vertices(T, Q, mq, x, LOc, UPc):
    """Vertices of the polygon that polygon.verify_polygon constructs, as pairs of fractions."""
    m = Q[mq]
    left = [(T[q], UPc[q]) for q in Q[:mq]] + [(T[m], x)]
    right = [(T[m], x)] + [(T[q], LOc[q]) for q in Q[mq + 1:]]
    return [left[i] for i in polygon.hull(left, lower=True)] + [right[i] for i in polygon.hull(right, lower=False)][1:]


def tensile_polygon(t, s, rho, rho_exact, kap):
    """Tensile window with samples (t, s), budgets rho (double precision) and rho_exact (fractions), and computed
    critical factor kap <= 1. All samples are nodes. The construction uses the tube of the factor (1 + kap)/2, then of
    0.5 + kap/2 + 0.25 (1 - kap), then of 1; the first polygon that is verified against the full budget is returned.
    Returns dict(exact, construction_factor, vertices, rounds, n_subset, polygon) or dict(exact=False)."""
    T = [as_fraction(v) for v in t]
    S = [as_fraction(v) for v in s]
    LO = [a - b for a, b in zip(S, rho_exact)]
    UP = [a + b for a, b in zip(S, rho_exact)]
    Q = list(range(len(t)))
    for fc in ((1.0 + kap) / 2, 0.5 + kap / 2 + 0.25 * (1 - kap), 1.0):
        fb = as_fraction(fc)
        candidate = switch_candidate(t, s - fc * rho, s + fc * rho)
        if candidate is None:
            continue
        mq, x = candidate[0], as_fraction(candidate[1])
        LOc = [a - fb * b for a, b in zip(S, rho_exact)]
        UPc = [a + fb * b for a, b in zip(S, rho_exact)]
        z = polygon.verify_polygon(T, LO, UP, Q, mq, x, LOc, UPc)
        if z['ok']:
            return dict(exact=True, construction_factor=float(fc), vertices=z['vertices'], rounds=1, n_subset=len(t),
                        polygon=dict(switch_index=int(Q[mq]), switch_value=x, vertices=vertices(T, Q, mq, x, LOc, UPc)))
    return dict(exact=False)


def sorption_polygon(t, s, T, S, rho_value, rho_exact, factor):
    """Sorption window with samples (t, s), their fractions (T, S) and a constant budget (rho_value in double precision,
    rho_exact as a fraction). The nodes are first taken from a subset of at most 1500 evenly spread samples; the
    construction uses the tube of `factor` times the budget. If the polygon leaves the full budget somewhere, up to 300
    samples with the largest excess of the double-precision sequence over `factor` are added to the subset, for at
    most 40 rounds.
    Returns dict(exact, rounds, n_subset, ...); with exact=True also construction_factor, vertices and polygon, with
    exact=False a failure ('subset', 'no new samples' or 'round limit')."""
    n = len(t)
    rho = np.full(n, rho_value)
    LO = [a - rho_exact for a in S]
    UP = [a + rho_exact for a in S]
    fc = as_fraction(factor)
    LOc = [a - fc * rho_exact for a in S]
    UPc = [a + fc * rho_exact for a in S]
    Q = sorted(set(np.round(np.linspace(0, n - 1, min(n, 1500))).astype(int).tolist()))
    for round_number in range(1, 41):
        tq, sq, rq = t[Q], s[Q], rho[Q]
        candidate = switch_candidate(tq, sq - factor * rq, sq + factor * rq)
        if candidate is None:
            return dict(exact=False, failure='subset', rounds=round_number, n_subset=len(Q))
        mq, x = candidate[0], as_fraction(candidate[1])
        z = polygon.verify_polygon(T, LO, UP, Q, mq, x, LOc, UPc)
        if z['ok']:
            return dict(exact=True, construction_factor=factor, vertices=z['vertices'], rounds=round_number,
                        n_subset=len(Q),
                        polygon=dict(switch_index=int(Q[mq]), switch_value=x, vertices=vertices(T, Q, mq, x, LOc, UPc)))
        y = tube.one_switch_sequence(tq, sq - factor * rq, sq + factor * rq)
        ratio = np.abs(np.interp(t, tq, y) - s) / rho
        new = [int(i) for i in np.argsort(ratio)[::-1][:300] if ratio[i] > factor]
        if not set(new) - set(Q):
            return dict(exact=False, failure='no new samples', rounds=round_number, n_subset=len(Q))
        Q = sorted(set(Q) | set(new))
    return dict(exact=False, failure='round limit', rounds=40, n_subset=len(Q))
