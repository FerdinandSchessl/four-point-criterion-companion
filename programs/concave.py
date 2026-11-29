#!/usr/bin/env python3
"""Concave class: exact test in rational arithmetic.

A concave function passes through a tube if and only if the smallest concave majorant of the points (T_i, LO_i) does not
exceed UP_i at any position: the majorant lies below every concave function through the tube and is concave itself.
If it exceeds an upper bound, a triple a < i < b is reported whose chord from (T_a, LO_a) to (T_b, LO_b) lies above
UP_i (a forced convex triple). This module writes nothing."""


def _upper_hull(P):
    """Indices of the upper hull of the points P (fractions), sorted by x: the vertices of the smallest concave
    majorant."""
    H = []
    for idx, (x, y) in enumerate(P):
        while len(H) >= 2:
            (x1, y1), (x2, y2) = P[H[-2]], P[H[-1]]
            if (y2 - y1) * (x - x1) <= (y - y1) * (x2 - x1):     # the middle point does not lie above the chord: remove it
                H.pop()
            else:
                break
        H.append(idx)
    return H


def concave_exact(T, LO, UP):
    """T strictly increasing, LO <= UP (all fractions). Returns dict(passes, violated, vertices, triple):
    passes = True if the smallest concave majorant of the lower bounds is <= UP everywhere; otherwise triple = (a, i, b)
    with the chord from (T_a, LO_a) to (T_b, LO_b) strictly above UP_i at the position T_i (the first such position)."""
    n = len(T)
    P = list(zip(T, LO))
    H = _upper_hull(P)
    violated, triple, k = 0, None, 0
    for i in range(n):
        while k < len(H) - 2 and T[i] > T[H[k + 1]]:
            k += 1
        a, b = H[k], H[k + 1] if len(H) > 1 else H[k]
        if a == b:
            v = LO[a]
        else:
            v = LO[a] + (LO[b] - LO[a]) * (T[i] - T[a]) / (T[b] - T[a])
        if v > UP[i]:
            violated += 1
            if triple is None:
                triple = (int(a), int(i), int(b))
    return dict(passes=bool(violated == 0), violated=int(violated), vertices=len(H), triple=triple)


def triple_forced_convex(T, LO, UP, triple):
    """Exact test of a reported triple a < i < b: lam*LO_a + (1-lam)*LO_b > UP_i with
    lam = (T_b-T_i)/(T_b-T_a)."""
    a, i, b = triple
    if not (a < i < b):
        return False
    lam = (T[b] - T[i]) / (T[b] - T[a])
    return bool(lam * LO[a] + (1 - lam) * LO[b] > UP[i])


class Constant:
    """Bound that gives the same fraction at every position (instead of a long list of equal values)."""
    def __init__(self, value):
        self.value = value

    def __getitem__(self, _):
        return self.value
