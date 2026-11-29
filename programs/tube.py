#!/usr/bin/env python3
"""Tube test for one-switch functions on a grid of sample points.

The class consists of the continuous functions that are convex up to some point and concave from there on. Given sample
points t_1 < ... < t_n and a tube [lo_i, up_i], a function of the class passes through the tube if and only if there is
an index m with
  (1) no forced concave triple among the points 1..m-1,
  (2) no forced convex triple among the points m+1..n,
  (3) e(m) <= f(m), where
      e(m) = max(lo_m, max over a < b < m of the line through (t_a, up_a) and (t_b, lo_b), taken at t_m),
      f(m) = min(up_m, min over m < b' < c' of the line through (t_b', up_b') and (t_c', lo_c'), taken at t_m)
(the criterion that follows Lemma 2 of the paper).

Functions:
  side_lines(t, lo, up)           -> the arrays e_line, f_line (cost n^2)
  passes(t, lo, up)               -> (bool, m or None, smallest difference e - f over the admissible m;
                                     -inf for one or two points)
  one_switch_sequence(t, lo, up)  -> a sequence proposed as one-switch and within the tube (or None)
  is_one_switch(t, y)             -> whether the slopes of y increase up to some index and decrease from there on
  budget_factor(t, s, rho)        -> lower bisection estimate of the factor up to which the tube s +- k*rho admits
                                     no function (inf if the tube at the upper end k_max of the search admits none; see
                                     the function)
  mirror(lo, up)                  -> the tube for the mirrored class (concave first, then convex)
  certificate(t, lo, up)          -> a reduced set of sample points with an admissible pair of forced triples (pair
                                     None if the search with the tolerance tol finds none)
The comparisons of the tube test use a tolerance tol (default: 1e-12 times the larger of 1 and the range of the
values); is_one_switch compares each slope with the next one and allows the required order of the two to be violated
by 1e-9 times the larger of 1 and the largest absolute slope.
The computation is in double precision; this module writes nothing."""
import itertools
import numpy as np


def _tolerance(lo, up):
    return 1e-12 * max(1.0, float(np.max(up) - np.min(lo)))


def side_lines(t, lo, up):
    t, lo, up = np.asarray(t, float), np.asarray(lo, float), np.asarray(up, float)
    n = len(t)
    sL = np.full(n, -np.inf)            # steepest left line through (t_b, lo_b) from an upper point a < b
    for b in range(1, n):
        sL[b] = np.max((lo[b] - up[:b]) / (t[b] - t[:b]))
    e_line = np.full(n, -np.inf)
    for m in range(2, n):
        e_line[m] = np.max(lo[1:m] + sL[1:m] * (t[m] - t[1:m]))
    sR = np.full(n, -np.inf)            # largest slope of a right line through (t_b', up_b') to a lower point c' > b'
    for b in range(n - 1):
        sR[b] = np.max((lo[b + 1:] - up[b]) / (t[b + 1:] - t[b]))
    f_line = np.full(n, np.inf)
    for m in range(n - 2):
        f_line[m] = np.min(up[m + 1:n - 1] - sR[m + 1:n - 1] * (t[m + 1:n - 1] - t[m]))
    return e_line, f_line


def passes(t, lo, up, tol=None):
    t, lo, up = np.asarray(t, float), np.asarray(lo, float), np.asarray(up, float)
    n = len(t)
    if tol is None:
        tol = _tolerance(lo, up)
    if n <= 2:
        return True, 0, -np.inf
    e_line, f_line = side_lines(t, lo, up)
    fc = np.nonzero(e_line > up + tol)[0]           # end points of forced concave triples
    fv = np.nonzero(f_line < lo - tol)[0]           # first points of forced convex triples
    c_star = int(fc[0]) if len(fc) else n            # smallest end point (n = none)
    a_star = int(fv[-1]) if len(fv) else -1          # largest first point (-1 = none)
    e = np.maximum(lo, e_line)
    f = np.minimum(up, f_line)
    m_lo, m_hi = max(a_star, 0), min(c_star, n - 1)
    if m_lo > m_hi:
        return False, None, np.inf
    gap = e[m_lo:m_hi + 1] - f[m_lo:m_hi + 1]
    j = int(np.argmin(gap))
    if gap[j] <= tol:
        return True, m_lo + j, float(gap[j])
    return False, None, float(gap[j])


def _lower_convex_hull(t, w):
    """Largest convex minorant of the points (t_i, w_i), evaluated at the t_i."""
    idx = []
    for i in range(len(t)):
        while len(idx) >= 2:
            i1, i2 = idx[-2], idx[-1]
            if (w[i2] - w[i1]) * (t[i] - t[i1]) >= (w[i] - w[i1]) * (t[i2] - t[i1]):
                idx.pop()
            else:
                break
        idx.append(i)
    return np.interp(t, t[idx], w[idx])


def one_switch_sequence(t, lo, up, tol=None):
    """Sequence proposed as one-switch and within the tube: with one or two sample points the midpoints (lo + up) / 2;
    otherwise on the left the largest convex minorant of the upper values with fixed end value, on the right its mirror
    image. It is computed in double precision once the tube test passes with its tolerance tol, so it need not be
    exactly one-switch or exactly within the tube. Returns an array, or None if the tube test fails."""
    t, lo, up = np.asarray(t, float), np.asarray(lo, float), np.asarray(up, float)
    ok, m, _ = passes(t, lo, up, tol)
    if not ok:
        return None
    n = len(t)
    if n <= 2:
        return (lo + up) / 2
    e_line, f_line = side_lines(t, lo, up)
    x = 0.5 * (max(lo[m], e_line[m]) + min(up[m], f_line[m]))
    y = np.empty(n)
    wl = up[:m + 1].copy(); wl[m] = x
    y[:m + 1] = _lower_convex_hull(t[:m + 1], wl)
    wr = -lo[m:].copy(); wr[0] = -x
    y[m:] = -_lower_convex_hull(-t[m:][::-1], wr[::-1])[::-1]
    return y


def is_one_switch(t, y, tol=1e-9):
    q = np.diff(y) / np.diff(t)
    if len(q) <= 1:
        return True
    j = int(np.argmax(q))
    scale = max(1.0, float(np.max(np.abs(q))))
    return bool(np.all(np.diff(q[:j + 1]) >= -tol * scale) and np.all(np.diff(q[j:]) <= tol * scale)) or any(
        np.all(np.diff(q[:k + 1]) >= -tol * scale) and np.all(np.diff(q[k:]) <= tol * scale) for k in range(len(q)))


def budget_factor(t, s, rho, k_max=None, steps=48):
    """Estimate of the factor up to which the tube s +- k*rho admits no function of the class. After bisection, the
    function returns the lower endpoint of the final interval obtained with the tolerance used by passes(). 0.0 if s
    itself (k = 0) is admissible; inf if the tube at the factor
    k_max (default: the range of s divided by the smallest positive rho_i, or 1 if no rho_i is positive) admits none.
    Larger factors are not tried, so with some rho_i = 0 or a k_max below the default a function may still exist at a
    larger factor."""
    t, s, rho = np.asarray(t, float), np.asarray(s, float), np.asarray(rho, float)
    if passes(t, s, s)[0]:
        return 0.0
    hi = k_max if k_max is not None else (float(np.max(s) - np.min(s)) / float(np.min(rho[rho > 0])) if np.any(rho > 0) else 1.0)
    lo_k = 0.0
    if not passes(t, s - hi * rho, s + hi * rho)[0]:
        return float("inf")
    for _ in range(steps):
        mid = 0.5 * (lo_k + hi)
        if passes(t, s - mid * rho, s + mid * rho)[0]:
            hi = mid
        else:
            lo_k = mid
    return lo_k


def mirror(lo, up):
    return -np.asarray(up, float), -np.asarray(lo, float)


def forced_triple(t, lo, up, T, kind, tol):
    a, b, c = T
    lam = (t[c] - t[b]) / (t[c] - t[a])
    if kind == "concave":
        return lo[b] - (lam * up[a] + (1 - lam) * up[c]) > tol
    return (lam * lo[a] + (1 - lam) * lo[c]) - up[b] > tol


def find_pair(t, lo, up, tol=None):
    """Admissible pair (T forced concave, T' forced convex) by complete search; for few points only."""
    t, lo, up = np.asarray(t, float), np.asarray(lo, float), np.asarray(up, float)
    if tol is None:
        tol = _tolerance(lo, up)
    n = len(t)
    trip = list(itertools.combinations(range(n), 3))
    FC = [T for T in trip if forced_triple(t, lo, up, T, "concave", tol)]
    FV = [T for T in trip if forced_triple(t, lo, up, T, "convex", tol)]
    for T in FC:
        for T2 in FV:
            pts = sorted(set(T) | set(T2))
            if pts.index(T[2]) - pts.index(T2[0]) - 1 <= 1:
                return T, T2
    return None


def certificate(t, lo, up, tol=None):
    """For a tube that admits no function of the class: a set of sample points with an admissible pair of forced
    triples if the search with the tolerance tol finds one, otherwise with pair None. Method: deletion filter in
    blocks (a point stays deleted if the rest still admits no function), then search."""
    t, lo, up = np.asarray(t, float), np.asarray(lo, float), np.asarray(up, float)
    if passes(t, lo, up, tol)[0]:
        return None
    idx = list(range(len(t)))
    block = max(1, len(idx) // 2)
    while block >= 1:
        i = 0
        while i < len(idx) and len(idx) > 3:
            trial = idx[:i] + idx[i + block:]
            if len(trial) >= 3 and not passes(t[trial], lo[trial], up[trial], tol)[0]:
                idx = trial
            else:
                i += block
        block //= 2
    pair = find_pair(t[idx], lo[idx], up[idx], tol)
    if pair is None:
        return {"points": idx, "pair": None}
    T, T2 = pair
    return {"points": idx, "pair": (tuple(idx[i] for i in T), tuple(idx[i] for i in T2))}
