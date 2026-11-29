#!/usr/bin/env python3
"""Comparison of the lemma on ordered pairs with direct computation (supplement, Section S9).

Statement (Lemma 3 of the paper): if (a,b,c) is forced concave, (a',b',c') is forced convex and a <= a',
b <= b', c <= c', then one of the THREE quadruples (a,b,c,c') [if c < c'], (a,a',b',c') [if a < a'], (a,b,b',c')
[if b < b'] is a forced valley.
Controls: demonstrated failure for each omitted quadruple (each of the three is needed); negative control: for pairs
that are not ordered the statement does not always hold.
None of these computations is part of a proof.

Usage:  compare_three_quadruples.py     (three lines of counts, then RESULT: PASS or FAIL)"""
import itertools, random, sys
import numpy as np
import tube

def is_valley(t, lo, up, q):
    i, j, k, l = q
    M = (up[k] - lo[j]) / (t[k] - t[j])
    return M < (lo[j] - up[i]) / (t[j] - t[i]) and M < (lo[l] - up[k]) / (t[l] - t[k])

rng = random.Random(1611)
counted = deviations = 0
missing = [0, 0, 0]
unordered = unordered_without = 0
for it in range(6000):
    n = rng.randint(4, 8)
    t = np.cumsum([rng.uniform(0.3, 2.5) for _ in range(n)])
    centre = [np.cumsum([rng.gauss(0, 1.5) for _ in range(n)]), np.array([float(rng.randint(-3,
        3)) for _ in range(n)])][it % 2]
    width = np.array([rng.choice([0.0, 0.05, 0.3, 1.0]) * rng.uniform(0.3, 1.5) for _ in range(n)])
    lo, up = centre - width, centre + width
    trip = list(itertools.combinations(range(n), 3))
    FC = [T for T in trip if tube.forced_triple(t, lo, up, T, "concave", 1e-9)]
    FV = [T for T in trip if tube.forced_triple(t, lo, up, T, "convex", 1e-9)]
    for (a, b, c) in FC:
        for (a2, b2, c2) in FV:
            candidates = [(a, b, c, c2) if c < c2 else None, (a, a2, b2, c2) if a < a2 else None, (a, b, b2,
                c2) if b < b2 else None]
            holds = [q is not None and is_valley(t, lo, up, q) for q in candidates]
            if a <= a2 and b <= b2 and c <= c2:
                counted += 1
                if not any(holds):
                    deviations += 1
                for w in range(3):
                    if not any(holds[x] for x in range(3) if x != w):
                        missing[w] += 1
            else:
                unordered += 1
                pts = sorted({a, b, c, a2, b2, c2})
                if not any(is_valley(t, lo, up, q) for q in itertools.combinations(pts, 4)):
                    unordered_without += 1
ok = deviations == 0 and counted > 100000 and all(x > 0 for x in missing) and unordered_without > 0
print(f"ordered pairs: {counted}; without a forced valley among the three quadruples: {deviations}")
print(f"demonstrated failure: pairs without a valley if the first / second / third quadruple is omitted: {missing[0]} / {missing[1]} / {missing[2]}")
print(f"negative control: pairs that are not ordered {unordered}, of these without any valley among their points: {unordered_without}")
print("RESULT:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
