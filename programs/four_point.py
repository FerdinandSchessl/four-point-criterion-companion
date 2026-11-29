#!/usr/bin/env python3
"""Four-point criterion: critical factor of a record with error bounds.

Class: one-switch functions (convex up to some point, concave from there on). Data: values s_i at sample points
t_1 < ... < t_n with bounds rho_i > 0. A quadruple i < j < k < l is a forced valley at the factor kappa if
    -D_(i,j,k)(s) > kappa * r_(i,j,k)   and   D_(j,k,l)(s) > kappa * r_(j,k,l),
with D_(a,b,c)(s) = lam*s_a + (1-lam)*s_c - s_b, lam = (t_c-t_b)/(t_c-t_a), r_(a,b,c) = lam*rho_a + rho_b + (1-lam)*rho_c.
kappa* is the largest factor below which a forced valley exists (0 if there is none). With the bounds as given
(kappa = 1) the class is excluded if and only if kappa* > 1 (Theorem 1 of the paper).
The computation is in double precision; this module writes nothing."""
import numpy as np
import tube


def forced_valley(t, lo, up, block=384):
    """Pairwise test in blocks (memory block*n): a forced valley (i, j, k, l) of the tube [lo, up], or None."""
    n = len(t)
    if n < 4:
        return None
    P = np.full(n, -np.inf); R = np.full(n, -np.inf)
    aP = np.zeros(n, dtype=np.int64); aR = np.zeros(n, dtype=np.int64)
    for a in range(0, n, block):
        b = min(n, a + block)
        dt = t[None, :] - t[a:b, None]
        pos = dt > 0
        m = np.where(pos, (lo[None, :] - up[a:b, None]) / np.where(pos, dt, 1.0), -np.inf)
        R[a:b] = m.max(axis=1); aR[a:b] = m.argmax(axis=1)
        cm = m.max(axis=0); ca = m.argmax(axis=0) + a
        better = cm > P
        P[better] = cm[better]; aP[better] = ca[better]
    best, found = 0.0, None
    for a in range(0, n, block):
        b = min(n, a + block)
        dt = t[None, :] - t[a:b, None]
        pos = dt > 0
        M = np.where(pos, (up[None, :] - lo[a:b, None]) / np.where(pos, dt, 1.0), np.inf)
        depth = np.minimum(P[a:b, None], R[None, :]) - M
        f = int(np.argmax(depth)); j, k = divmod(f, n)
        if depth[j, k] > best:
            best = float(depth[j, k]); found = (int(aP[a + j]), a + j, int(k), int(aR[k]))
    return found


def D_triple(t, s, a, b, c):
    lam = (t[c] - t[b]) / (t[c] - t[a])
    return lam * s[a] + (1 - lam) * s[c] - s[b], lam


def quadruple_factor(t, s, rho, q):
    """Factor of a quadruple: min(-D_(i,j,k)/r_(i,j,k), D_(j,k,l)/r_(j,k,l))."""
    i, j, k, l = q
    d1, l1 = D_triple(t, s, i, j, k); d2, l2 = D_triple(t, s, j, k, l)
    r1 = l1 * rho[i] + rho[j] + (1 - l1) * rho[k]
    r2 = l2 * rho[j] + rho[k] + (1 - l2) * rho[l]
    return min(-d1 / r1, d2 / r2)


def critical_factor(t, s, rho, max_steps=200):
    """Ascent towards kappa*: search a forced valley at the current factor kap and move to the factor kq of that
    quadruple, until no forced valley is left. A step is taken only if kq > kap * (1 + 1e-13) + 1e-300; otherwise the
    ascent ends with the current factor (this includes kq equal to kap and factors below 1e-300). It also ends after
    max_steps steps; the number of steps counts the searches, including a last one without a step. Returns (factor
    reached, its quadruple or None, number of steps). The factor reached is the double-precision factor of the
    returned quadruple, or 0.0 without one. It need not be kappa*, because the ascent can end by the step rule or by
    the limit and the arithmetic is in double precision."""
    t, s, rho = np.asarray(t, float), np.asarray(s, float), np.asarray(rho, float)
    kap, found, steps = 0.0, None, 0
    while steps < max_steps:
        steps += 1
        q = forced_valley(t, s - kap * rho, s + kap * rho)
        if q is None:
            break
        kq = quadruple_factor(t, s, rho, q)
        if not kq > kap * (1 + 1e-13) + 1e-300:
            break
        kap, found = float(kq), q
    return kap, found, steps


def sequence_at_factor(t, s, rho, kap):
    """The sequence that tube.one_switch_sequence proposes for the tube s +- kap*rho (or None)."""
    return tube.one_switch_sequence(t, s - kap * rho, s + kap * rho)


def critical_factor_long(t, s, rho, n_start=1500, added=300, max_rounds=60, rel=1e-6, margin=1e-7, absolute=1e-4):
    """Long records: a lower and an upper value for kappa* of the WHOLE record.
    Lower: the factor kap that critical_factor returns for a subset (every forced valley of the subset is a forced
    valley of the whole record).
    Upper: the largest value |h(t_i)-s_i|/rho_i over ALL samples for the piecewise linear function h through the
    sequence that tube.one_switch_sequence proposes on the subset. That sequence need not be exactly one-switch or
    exactly within the tube of the subset, so upper is a floating-point value and not a certified bound. The sequence
    is sought at the factor kap * (1 + margin) + 1e-12 * M, where
    M = (max|s_i| + 1) / min rho_i over all samples; if none is found there, at kap * (1 + 1e-5) + 1e-9 * M.
    Each round ends in one of these ways, tried in this order:
      upper - lower <= max(rel*lower, absolute): the computation ends, converged = True;
      the subset is the whole record: the computation ends, converged = False;
      no sample has a ratio above the factor at which the sequence was sought: the computation ends, converged = True
        (if that factor and all ratios are finite, upper - lower is then at most that factor minus kap, which need not
        be within the tolerance; otherwise, e.g. when M exceeds the range of double precision, upper can be nan);
      otherwise the samples with the largest ratios above that factor, at most 'added', join the subset (exchange).
    The computation also ends with converged = False if no sequence is found on the subset at either factor (upper is
    then infinite and 'reason' says so) and after max_rounds rounds.
    Returns dict(lower, upper, quadruple (indices in the whole record), n_subset, rounds, converged, reason); with
    max_rounds below 1 no round is run and None is returned."""
    t, s, rho = np.asarray(t, float), np.asarray(s, float), np.asarray(rho, float)
    n = len(t)
    idx = np.unique(np.round(np.linspace(0, n - 1, min(n, n_start))).astype(np.int64))
    out = None
    for round_number in range(1, max_rounds + 1):
        kap, q, _ = critical_factor(t[idx], s[idx], rho[idx])
        level = kap * (1 + margin) + 1e-12 * float(np.max(np.abs(s)) + 1.0) / float(np.min(rho))
        y = sequence_at_factor(t[idx], s[idx], rho[idx], level)
        if y is None:                       # rounding at the limit: raise the level slightly
            level = kap * (1 + 1e-5) + 1e-9 * float(np.max(np.abs(s)) + 1.0) / float(np.min(rho))
            y = sequence_at_factor(t[idx], s[idx], rho[idx], level)
        if y is None:
            out = dict(lower=kap, upper=float('inf'), quadruple=None if q is None else tuple(int(idx[x]) for x in q),
                       n_subset=int(len(idx)), rounds=round_number, converged=False,
                       reason='no one-switch sequence on the subset')
            break
        h = np.interp(t, t[idx], y)
        ratio = np.abs(h - s) / rho
        upper = float(np.max(ratio))
        out = dict(lower=kap, upper=upper, quadruple=None if q is None else tuple(int(idx[x]) for x in q),
                   n_subset=int(len(idx)), rounds=round_number, converged=bool(upper - kap <= max(rel * kap,
                       absolute)), reason='')
        if out['converged'] or len(idx) == n:
            break
        above = np.nonzero(ratio > level)[0]
        if len(above) == 0:
            out['converged'] = True
            break
        new = above[np.argsort(ratio[above])[::-1][:added]]
        idx = np.unique(np.concatenate([idx, new]))
    return out
