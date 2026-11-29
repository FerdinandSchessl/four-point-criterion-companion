#!/usr/bin/env python3
"""Comparison of the four-point statements with direct computation (supplement, Section S9).

Statement (Theorem 1 of the paper): through a tube [lo_i, up_i] on the grid t_1 < ... < t_n passes a one-switch
function (convex first, then concave) exactly when there is NO forced valley: four indices i < j < k < l with
      M(j,k) < min( m(i,j), m(k,l) ),   M(j,k) = (up_k - lo_j)/(t_k - t_j),  m(i,j) = (lo_j - up_i)/(t_j - t_i).
For data s without a tube (Corollary 1 (i)):
      distance = 1/2 max over i < j < k < l of min( -D_(i,j,k)(s), D_(j,k,l)(s) )_+ .
Compared are (1) the distance formula with a linear program, completely on {0,1,2,3}^n (n = 4..7, two grids) and on
random data; (2) the version for tubes, on random tubes of varying width, with the tube test of tube.py (which is itself
compared with linear programs in compare_tube_test.py); (3) that every ordered pair (a <= a', b <= b', c <= c') of a
forced concave and a forced convex triple contains a forced valley among its points.
Controls: positive (values 0, 1, 1, 2: valley with value 1/4), negative (S-shaped curve: no valley); demonstrated
failure: the family without the order condition (pairs of triples with a > a') gives a false 'certificate' at a tube
through which a function passes.
None of these computations is part of a proof.

Usage:  compare_four_point.py     (one line per comparison, then RESULT: PASS or FAIL)"""
import itertools, random, sys
import numpy as np
from scipy.optimize import linprog
import tube

ok = True


def report(passed, text, detail=""):
    global ok
    ok &= bool(passed)
    print(("PASS  " if passed else "FAIL  ") + text + ("  " + detail if detail else ""))


def D_star(t, s, T):
    u, m, w = T
    a = (t[w] - t[m]) / (t[w] - t[u])
    return a * s[u] - s[m] + (1 - a) * s[w]


def valley_value(t, s):
    n = len(t)
    best = 0.0
    for i, j, k, l in itertools.combinations(range(n), 4):
        v = min(-D_star(t, s, (i, j, k)), D_star(t, s, (j, k, l))) / 2
        if v > best:
            best = v
    return best


def valley_present(t, lo, up, tol=1e-12):
    n = len(t)
    for i, j, k, l in itertools.combinations(range(n), 4):
        M = (up[k] - lo[j]) / (t[k] - t[j])
        if M < (lo[j] - up[i]) / (t[j] - t[i]) - tol and M < (lo[l] - up[k]) / (t[l] - t[k]) - tol:
            return (i, j, k, l)
    return None


def distance_lp(t, s):
    n = len(t)
    best = np.inf
    for m in range(n):
        c = np.zeros(n + 1); c[-1] = 1.0
        A, b = [], []
        for i in range(n):
            r = np.zeros(n + 1); r[i] = 1; r[-1] = -1; A.append(r); b.append(s[i])
            r = np.zeros(n + 1); r[i] = -1; r[-1] = -1; A.append(r); b.append(-s[i])
        for i in range(1, n - 1):
            if i == m:
                continue
            r = np.zeros(n + 1)
            dl, dr = t[i] - t[i - 1], t[i + 1] - t[i]
            r[i - 1] += 1 / dl; r[i] += -1 / dl - 1 / dr; r[i + 1] += 1 / dr
            A.append(-r if i < m else r); b.append(0.0)
        best = min(best, linprog(c, A_ub=np.array(A), b_ub=np.array(b), bounds=[(None, None)] * n + [(0, None)],
                                 method="highs").fun)
    return best


# ---------------- controls
t2, s2 = np.arange(4, dtype=float), np.array([0.0, 1.0, 1.0, 2.0])
report(abs(valley_value(t2, s2) - 0.25) < 1e-12 and abs(distance_lp(t2, s2) - 0.25) < 1e-9,
       "positive control: the values 0, 1, 1, 2 have a valley with value 1/4 = distance")
x = np.linspace(-3, 3, 11)
report(valley_value(x, 1 / (1 + np.exp(-2 * x))) == 0.0,
       "negative control: the values of an S-shaped curve have no valley")
# demonstrated failure: a pair without order at a tube through which a function passes
tq = np.arange(1, 7, dtype=float)
yq = np.cumsum([0, -100, 3, 2, 1.5, 1.4]).astype(float)
report(tube.passes(tq, yq, yq)[0] and tube.forced_triple(tq, yq, yq, (1, 2, 3), "concave", 0.0)
       and tube.forced_triple(tq, yq, yq, (0, 4, 5), "convex", 0.0),
      "demonstrated failure: a one-switch sequence with a forced concave triple (2,3,4) and a forced convex (1,5,6)")

# ---------------- (1) distance formula
grids = {"equidistant": lambda n: np.arange(n, dtype=float), "non-equidistant": lambda n: np.cumsum([1, 2, 1, 3, 1, 2,
    1][:n]).astype(float)}
total, deviations = 0, []
for name, g in grids.items():
    for n in range(4, 8):
        t = g(n)
        for s in itertools.product(range(4), repeat=n):
            s = np.array(s, dtype=float)
            d, v = distance_lp(t, s), valley_value(t, s)
            total += 1
            if abs(d - v) > 1e-7:
                deviations.append((name, list(s), d, v))
report(not deviations, f"(1) all {total} integer instances: distance (linear program) = largest valley value",
       str(deviations[:3]))
rng = random.Random(909)
deviations, largest = 0, 0.0
for it in range(1500):
    n = rng.randint(5, 13)
    t = np.cumsum([rng.uniform(0.2, 3.0) for _ in range(n)])
    s = [np.array([rng.gauss(0, 1) for _ in range(n)]), np.cumsum([rng.gauss(0, 1) for _ in range(n)]),
         1 / (1 + np.exp(-2.5 * (t - t.mean()) / (t.std() + 1e-9))) + np.array([rng.gauss(0,
             0.08) for _ in range(n)])][it % 3]
    d, v = distance_lp(t, s), valley_value(t, s)
    largest = max(largest, abs(d - v))
    if abs(d - v) > 1e-7 * max(1.0, d):
        deviations += 1
report(deviations == 0, "(1) 1500 random instances (5 to 13 points): distance = largest valley value",
       f"largest deviation {largest:.2e}")

# ---------------- (2) version for tubes
deviations, n_passing, n_failing = 0, 0, 0
for it in range(6000):
    n = rng.randint(4, 11)
    t = np.cumsum([rng.uniform(0.3, 2.5) for _ in range(n)])
    centre = [np.array([rng.gauss(0, 1) for _ in range(n)]), np.cumsum([rng.gauss(0, 1) for _ in range(n)]),
             np.array([float(rng.randint(-4, 4)) for _ in range(n)])][it % 3]
    width = np.array([rng.choice([0.0, 0.02, 0.1, 0.3, 1.0, 3.0]) * rng.uniform(0.3, 1.5) for _ in range(n)])
    lo, up = centre - width, centre + width
    f, _, decisive = tube.passes(t, lo, up)
    if abs(decisive) < 1e-7:
        continue
    valley = valley_present(t, lo, up)
    n_passing += f; n_failing += (not f)
    if f == (valley is not None):
        deviations += 1
report(deviations == 0,
       f"(2) random tubes: no function passes exactly when a valley is present ({n_passing} with a function, {n_failing} without)",
       f"deviations {deviations}")

# ---------------- (3) ordered pairs contain a forced valley
deviations, counted = 0, 0
for it in range(3000):
    n = rng.randint(5, 8)
    t = np.cumsum([rng.uniform(0.3, 2.5) for _ in range(n)])
    centre = np.cumsum([rng.gauss(0, 1.5) for _ in range(n)])
    width = np.array([rng.choice([0.0, 0.05, 0.3, 1.0]) * rng.uniform(0.3, 1.5) for _ in range(n)])
    lo, up = centre - width, centre + width
    trip = list(itertools.combinations(range(n), 3))
    FC = [T for T in trip if tube.forced_triple(t, lo, up, T, "concave", 1e-9)]
    FV = [T for T in trip if tube.forced_triple(t, lo, up, T, "convex", 1e-9)]
    for T in FC:
        for T2 in FV:
            if T[0] <= T2[0] and T[1] <= T2[1] and T[2] <= T2[2]:
                counted += 1
                pts = sorted(set(T) | set(T2))
                if valley_present(t[pts], lo[pts], up[pts], tol=0.0) is None:
                    deviations += 1
report(deviations == 0 and counted > 1000,
       f"(3) {counted} ordered pairs of forced triples: each contains a forced valley among its points",
       f"deviations {deviations}")
print("RESULT:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
