#!/usr/bin/env python3
"""Order of the samples, restricted to separated samples.

separated_factor              largest factor (0 if none is positive) of a quadruple i < j < k < l whose recorded
                              displacements differ by more than a minimum distance from sample to sample (w_j-w_i,
                              w_k-w_j, w_l-w_k > distance)
separated_certificate_exact   exact test of such a certificate at the factor 1 (three inequalities for the values and
                              three for the displacements, all strict)
This module writes nothing."""
from exact import as_fraction
import numpy as np


def separated_factor(s, w, rho, distance, block=512):
    """Largest factor min((s_j-s_i)/(rho_i+rho_j), (s_j-s_k)/(rho_j+rho_k), (s_l-s_k)/(rho_k+rho_l)) over the
    quadruples i < j < k < l with w_j-w_i > distance, w_k-w_j > distance, w_l-w_k > distance, or 0 if none of them
    has a positive factor. Returns (factor, quadruple or None)."""
    s, w, rho = np.asarray(s, float), np.asarray(w, float), np.asarray(rho, float)
    n = len(s)
    if n < 4:
        return 0.0, None
    A = np.full(n, -np.inf); aA = np.zeros(n, dtype=np.int64)      # A[j] = best rise from an admissible i to j
    C = np.full(n, -np.inf); aC = np.zeros(n, dtype=np.int64)      # C[k] = best rise from k to an admissible l
    idx = np.arange(n)
    for a in range(0, n, block):
        b = min(n, a + block)
        admissible = (idx[None, :] > idx[a:b, None]) & ((w[None, :] - w[a:b, None]) > distance)
        q = np.where(admissible, (s[None, :] - s[a:b, None]) / (rho[None, :] + rho[a:b, None]), -np.inf)
        C[a:b] = q.max(axis=1); aC[a:b] = q.argmax(axis=1)
        cm = q.max(axis=0); ca = q.argmax(axis=0) + a
        better = cm > A
        A[better] = cm[better]; aA[better] = ca[better]
    best, found = 0.0, None
    for a in range(0, n, block):
        b = min(n, a + block)
        admissible = (idx[None, :] > idx[a:b, None]) & ((w[None, :] - w[a:b, None]) > distance)
        fall = (s[a:b, None] - s[None, :]) / (rho[a:b, None] + rho[None, :])
        value = np.where(admissible, np.minimum(np.minimum(A[a:b, None], fall), C[None, :]), -np.inf)
        f = int(np.argmax(value)); j, k = divmod(f, n)
        if value[j, k] > best:
            best = float(value[j, k]); found = (int(aA[a + j]), a + j, int(k), int(aC[k]))
    return best, found


def separated_certificate_exact(s, w, rho_exact, q, distance_exact):
    """Exact test at the factor 1: order of the indices, three differences of displacement strictly above the
    minimum distance, rise, fall and rise each strictly above the sum of the two bounds."""
    i, j, k, l = q
    S = [as_fraction(s[x]) for x in (i, j, k, l)]; W_exact = [as_fraction(w[x]) for x in (i, j, k, l)]
    R = [rho_exact[x] for x in (i, j, k, l)]
    return bool(i < j < k < l
                and W_exact[1] - W_exact[0] > distance_exact and W_exact[2] - W_exact[1] > distance_exact
                and W_exact[3] - W_exact[2] > distance_exact
                and S[1] - S[0] > R[0] + R[1] and S[1] - S[2] > R[1] + R[2] and S[3] - S[2] > R[2] + R[3])
