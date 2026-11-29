#!/usr/bin/env python3
"""Exact verification that a one-switch function lies within a tube, in rational arithmetic.

Given positions T_0 < ... < T_{n-1}, bounds LO_i <= UP_i (all fractions), a subset Q of the indices (ascending, with 0
and n-1), a switch position (position mq in Q) and a value x there. Construction (with the construction bounds LOc, UPc
on Q): on the left of the switch the lower convex hull of the points (T_q, UPc_q) together with (T_m, x), on the right
the upper concave hull of the points (T_m, x), (T_q, LOc_q). The polygon through the vertices of the two hulls is exactly
convex up to T_m and concave from there on, hence a one-switch function. Verification: at ALL positions i its value
lies exactly in [LO_i, UP_i]. This module writes nothing."""


def hull(P, lower=True):
    """Indices of the lower (lower=True) or upper hull of the points P (fractions), sorted by x."""
    H = []
    for idx, (x, y) in enumerate(P):
        while len(H) >= 2:
            (x1, y1), (x2, y2) = P[H[-2]], P[H[-1]]
            left = (y2 - y1) * (x - x1); right = (y - y1) * (x2 - x1)
            if (left >= right) if lower else (left <= right):
                H.pop()
            else:
                break
        H.append(idx)
    return H


def verify_polygon(T, LO, UP, Q, mq, x, LOc=None, UPc=None):
    """For at least two positions returns dict(ok, violated, vertices, shape): ok if the constructed polygon lies
    exactly in [LO, UP] at all positions; vertices is the number of its vertices."""
    LOc = LO if LOc is None else LOc; UPc = UP if UPc is None else UPc
    m = Q[mq]
    Pl = [(T[q], UPc[q]) for q in Q[:mq]] + [(T[m], x)]
    Pr = [(T[m], x)] + [(T[q], LOc[q]) for q in Q[mq + 1:]]
    El = [Pl[i] for i in hull(Pl, lower=True)]
    Er = [Pr[i] for i in hull(Pr, lower=False)]
    vertices = El + Er[1:]
    # exact test of the shape: slopes on the left not decreasing, on the right not increasing
    def slope(a, b):
        return (b[1] - a[1]) / (b[0] - a[0])
    sl = [slope(El[i], El[i + 1]) for i in range(len(El) - 1)]
    sr = [slope(Er[i], Er[i + 1]) for i in range(len(Er) - 1)]
    shape = all(sl[i] <= sl[i + 1] for i in range(len(sl) - 1)) and all(sr[i] >= sr[i + 1] for i in range(len(sr) - 1))
    violated, k = 0, 0
    for i in range(len(T)):
        while k < len(vertices) - 2 and T[i] > vertices[k + 1][0]:
            k += 1
        (x0, y0), (x1, y1) = vertices[k], vertices[k + 1]
        v = y0 + (y1 - y0) * (T[i] - x0) / (x1 - x0)
        if not (LO[i] <= v <= UP[i]):
            violated += 1
    return dict(ok=bool(shape and violated == 0 and vertices[0][0] == T[0] and vertices[-1][0] == T[-1]),
                violated=violated, vertices=len(vertices), shape=shape)
