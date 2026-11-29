#!/usr/bin/env python3
"""Comparison of the tube test (tube.py) with direct computation (supplement, Section S9).

 (1) passes() against an independent decision by linear programs on random tubes; tubes in which the decisive
     difference is smaller than 1e-7 in absolute value are left out of (1) to (3);
 (2) one_switch_sequence(): the returned sequence lies within the tube up to 1e-9 and is one-switch within the
     tolerance of tube.is_one_switch;
 (3) certificate(): at most six points, an admissible pair is found, both triples are forced (recomputed here);
 (4) budget_factor() with the bound 1 against the distance computed by linear programs;
 (5) positive control: a curve with two steps is excluded; negative control: an S-shaped curve with perturbations
     within the bound is never excluded; demonstrated failure: the test for the wrong (mirrored) class excludes the
     negative control.
None of these computations is part of a proof.

Usage:  compare_tube_test.py     (one line per comparison, then RESULT: PASS or FAIL)"""
import random, sys
import numpy as np
from scipy.optimize import linprog
import tube

ok = True


def report(passed, text, detail=""):
    global ok
    ok &= bool(passed)
    print(("PASS  " if passed else "FAIL  ") + text + ("  " + detail if detail else ""))


def passes_lp(t, lo, up):
    n = len(t)
    for m in range(n):
        A, b = [], []
        for i in range(1, n - 1):
            if i == m:
                continue
            r = np.zeros(n)
            dl, dr = t[i] - t[i - 1], t[i + 1] - t[i]
            r[i - 1] += 1 / dl; r[i] += -1 / dl - 1 / dr; r[i + 1] += 1 / dr
            A.append(-r if i < m else r); b.append(0.0)
        if not A:
            return True
        if linprog(np.zeros(n), A_ub=np.array(A), b_ub=np.array(b), bounds=list(zip(lo, up)),
                   method="highs").status == 0:
            return True
    return False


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


rng = random.Random(77)
deviations_1 = deviations_2 = deviations_3 = 0
n_passing = n_failing = 0
largest_number = 0
for it in range(1500):
    n = rng.randint(3, 13)
    t = np.cumsum([rng.uniform(0.3, 2.5) for _ in range(n)])
    kind = it % 3
    if kind == 0:
        centre = np.array([rng.gauss(0, 1) for _ in range(n)])
    elif kind == 1:
        x = (t - t.mean()) / (t.std() + 1e-9)
        centre = 1 / (1 + np.exp(-3 * x)) + np.array([rng.gauss(0, 0.15) for _ in range(n)])
    else:
        centre = np.array([float(rng.randint(-4, 4)) for _ in range(n)])
    width = np.array([rng.choice([0.0, 0.05, 0.2, 0.5, 1.0]) * rng.uniform(0.2, 1.5) for _ in range(n)])
    lo, up = centre - width, centre + width
    f_lp = passes_lp(t, lo, up)
    f, m, gap = tube.passes(t, lo, up)
    if abs(gap) < 1e-7:
        continue                                   # limiting case of the double-precision computation, not counted
    if f != f_lp:
        deviations_1 += 1
    if f:
        n_passing += 1
        y = tube.one_switch_sequence(t, lo, up)
        if y is None or np.any(y < lo - 1e-9) or np.any(y > up + 1e-9) or not tube.is_one_switch(t, y):
            deviations_2 += 1
    else:
        n_failing += 1
        z = tube.certificate(t, lo, up)
        passed = z is not None and z["pair"] is not None and len(z["points"]) <= 6
        if passed:
            T, T2 = z["pair"]
            passed = tube.forced_triple(t, lo, up, T, "concave", 0.0) and tube.forced_triple(t, lo, up, T2,
                "convex", 0.0)
            largest_number = max(largest_number, len(z["points"]))
        if not passed:
            deviations_3 += 1
report(deviations_1 == 0,
       f"(1) tube test = linear program on random tubes ({n_passing} with a function, {n_failing} without)",
       f"deviations {deviations_1}")
report(deviations_2 == 0, "(2) one-switch sequence: within the tube and one-switch, up to the tolerances stated in "
       "the program, in all retained cases with a function",
       f"deviations {deviations_2}")
report(deviations_3 == 0,
       f"(3) certificate: without a function at most six points with an admissible pair (largest number {largest_number})",
       f"deviations {deviations_3}")
deviations_4, largest = 0, 0.0
for it in range(200):
    n = rng.randint(4, 12)
    t = np.cumsum([rng.uniform(0.3, 2.5) for _ in range(n)])
    s = np.cumsum([rng.gauss(0, 1) for _ in range(n)])
    d = distance_lp(t, s)
    k = tube.budget_factor(t, s, np.ones(n))
    largest = max(largest, abs(d - k))
    if abs(d - k) > 1e-6 * max(1.0, d):
        deviations_4 += 1
report(deviations_4 == 0, "(4) budget factor with bound 1 = distance by linear program (200 cases)",
       f"largest deviation {largest:.2e}")
# (5) controls on artificial curves
tt = np.linspace(0, 20, 400)
two_steps = 0.5 / (1 + np.exp(-(tt - 5) * 1.5)) + 0.5 / (1 + np.exp(-(tt - 15) * 1.5))
rho = np.full(len(tt), 0.01)
f, _, _ = tube.passes(tt, two_steps - rho, two_steps + rho)
k2 = tube.budget_factor(tt, two_steps, rho)
report(not f and k2 > 1, "(5) positive control: a curve with two steps and bound 0.01 is excluded",
       f"budget factor {k2:.2f}")
one_step = 1 / (1 + np.exp(-(tt - 10) * 0.8))
wrongly_excluded = 0
mirrored_excluded = 0
for it in range(200):
    perturbation = np.array([rng.uniform(-1, 1) for _ in tt]) * 0.01
    y = one_step + perturbation
    if not tube.passes(tt, y - rho, y + rho)[0]:
        wrongly_excluded += 1
    lo2, up2 = tube.mirror(y - rho, y + rho)
    if not tube.passes(tt, lo2, up2)[0]:
        mirrored_excluded += 1
report(wrongly_excluded == 0,
       "(5) negative control: an S-shaped curve with perturbations within the bound is never excluded in 200 cases")
report(mirrored_excluded == 200,
       "(5) demonstrated failure: the test for the mirrored class excludes the same 200 curves", f"{mirrored_excluded}")
print("RESULT:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
