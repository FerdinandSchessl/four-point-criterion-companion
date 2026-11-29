#!/usr/bin/env python3
"""Certificates from the order of the samples alone.

Values s_1..s_n in known order (the positions of the samples on the abscissa are NOT used), bounds rho_i > 0.
A quadruple i < j < k < l has the factor
    min( (s_j - s_i)/(rho_i + rho_j),  (s_j - s_k)/(rho_j + rho_k),  (s_l - s_k)/(rho_k + rho_l) ):
a rise, a fall and a rise, each by at least the factor times the sum of the two bounds. If the factor exceeds 1, then
for every position t_i < t_j < t_k < t_l the middle chord falls and both outer chords rise: a forced valley.
kappa_ord is the largest factor over all quadruples (0 if none is positive); see Section 3.4 of the paper.
The exact tests take every value as the shortest decimal number with the same double-precision value (exact.py).
This module writes nothing."""
from exact import as_fraction
import numpy as np


def order_factor(s, rho, block=512):
    """Returns (kappa_ord, (i, j, k, l) or None). Cost n^2, memory block*n."""
    s, rho = np.asarray(s, float), np.asarray(rho, float)
    n = len(s)
    if n < 4:
        return 0.0, None
    A = np.full(n, -np.inf); aA = np.zeros(n, dtype=np.int64)      # A[j] = max_{i<j} (s_j - s_i)/(rho_i + rho_j)
    C = np.full(n, -np.inf); aC = np.zeros(n, dtype=np.int64)      # C[k] = max_{l>k} (s_l - s_k)/(rho_k + rho_l)
    idx = np.arange(n)
    for a in range(0, n, block):
        b = min(n, a + block)
        q = (s[None, :] - s[a:b, None]) / (rho[None, :] + rho[a:b, None])     # q[x, y] = (s_y - s_x)/(rho_x + rho_y), rows x
        later = idx[None, :] > idx[a:b, None]
        q = np.where(later, q, -np.inf)
        C[a:b] = q.max(axis=1); aC[a:b] = q.argmax(axis=1)
        cm = q.max(axis=0); ca = q.argmax(axis=0) + a
        better = cm > A
        A[better] = cm[better]; aA[better] = ca[better]
    best, found = 0.0, None
    for a in range(0, n, block):
        b = min(n, a + block)
        fall = (s[a:b, None] - s[None, :]) / (rho[a:b, None] + rho[None, :])    # fall from j (row) to k (column)
        later = idx[None, :] > idx[a:b, None]
        w = np.where(later, np.minimum(np.minimum(A[a:b, None], fall), C[None, :]), -np.inf)
        f = int(np.argmax(w)); j, k = divmod(f, n)
        if w[j, k] > best:
            best = float(w[j, k]); found = (int(aA[a + j]), a + j, int(k), int(aC[k]))
    return best, found


def order_certificate_exact(s, rho_exact, q):
    """Exact test of a certificate from the order at the factor 1: three strict inequalities in rational
    arithmetic."""
    i, j, k, l = q
    S = [as_fraction(s[x]) for x in (i, j, k, l)]
    R = [rho_exact[x] for x in (i, j, k, l)]
    return bool(i < j < k < l and S[1] - S[0] > R[0] + R[1] and S[1] - S[2] > R[1] + R[2] and S[3] - S[2] > R[2] + R[3])


def quadruple_certificate_exact(t, s, rho_exact, q):
    """Exact test of a four-point certificate at the factor 1: -D_(i,j,k) > r_(i,j,k) and
    D_(j,k,l) > r_(j,k,l)."""
    i, j, k, l = q
    T = {x: as_fraction(t[x]) for x in q}; S = {x: as_fraction(s[x]) for x in q}; R = {x: rho_exact[x] for x in q}
    def D(a, b, c):
        lam = (T[c] - T[b]) / (T[c] - T[a])
        return lam * S[a] + (1 - lam) * S[c] - S[b], lam * R[a] + R[b] + (1 - lam) * R[c]
    d1, r1 = D(i, j, k); d2, r2 = D(j, k, l)
    return bool(T[i] < T[j] < T[k] < T[l] and -d1 > r1 and d2 > r2)
