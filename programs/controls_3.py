#!/usr/bin/env python3
"""Control computations for evaluation 3 (artificial records only): exact verification of one-switch polygons.

P  a tube that admits a function (one-switch curve plus a perturbation of up to 0.8*rho): the polygon is verified
   exactly, with all samples as nodes and with a subset.
N  a tube that admits none: for the values 0, 1, 0, 1 with bound 0.2 no polygon is verified for any of the four switch
   positions and 61 values x; for a long record with a built-in valley none is verified for every 25th switch position
   and three values x (a verified polygon would contradict Theorem 1 of the paper).
S  demonstrated failure: a single bound narrowed by 1e-12 at a touched sample makes the exact verification fail,
   whereas a comparison with a tolerance of 1e-9 would let it pass.

Usage:  controls_3.py     (one line per control, then RESULT: PASS or FAIL)"""
import sys
from fractions import Fraction
import numpy as np
import tube
import four_point
import exact
import polygon
ok = True
def report(passed, text, detail=""):
    global ok
    ok &= bool(passed)
    print(("PASS  " if passed else "FAIL  ") + text + ("  " + detail if detail else ""), flush=True)
rng = np.random.default_rng(77)
def candidate(t, lo, up):
    passed, m, _ = tube.passes(t, lo, up)
    if not passed:
        return None
    e, f = tube.side_lines(t, lo, up)
    return m, 0.5 * (max(lo[m], e[m]) + min(up[m], f[m]))
n = 1500
x = np.round(np.linspace(0, 3, n), 4)
h = 1 / (1 + np.exp(-4 * (x - 1.2))); rho = np.round(rng.uniform(0.004, 0.01, n), 6)
s = np.round(h + rng.uniform(-0.8, 0.8, n) * rho, 6)
T = [exact.as_fraction(v) for v in x]; S = [exact.as_fraction(v) for v in s]; R = [exact.as_fraction(v) for v in rho]
LO = [a - b for a, b in zip(S, R)]; UP = [a + b for a, b in zip(S, R)]
m, xx = candidate(x, s - rho, s + rho)
z = polygon.verify_polygon(T, LO, UP, list(range(n)), m, exact.as_fraction(xx))
report(z['ok'], "P  tube that admits a function, all samples: polygon verified exactly", f"vertices {z['vertices']}")
Q = sorted(set(np.round(np.linspace(0, n - 1, 200)).astype(int).tolist()))
rounds = 0
while True:
    rounds += 1
    tq, sq, rq = x[Q], s[Q], rho[Q]
    mq, xq = candidate(tq, sq - 0.9 * rq, sq + 0.9 * rq)
    LOc = [S[i] - Fraction(9, 10) * R[i] for i in range(n)]; UPc = [S[i] + Fraction(9, 10) * R[i] for i in range(n)]
    z2 = polygon.verify_polygon(T, LO, UP, Q, mq, exact.as_fraction(xq), LOc, UPc)
    if z2['ok'] or rounds > 30:
        break
    y = tube.one_switch_sequence(tq, sq - 0.9 * rq, sq + 0.9 * rq)
    hh = np.interp(x, tq, y); ratio = np.abs(hh - s) / rho
    Q = sorted(set(Q) | set(np.argsort(ratio)[::-1][:100].tolist()))
report(z2['ok'],
       "P  tube that admits a function, subset with exchange (built at 0.9*rho, verified at rho): polygon verified",
       f"subset {len(Q)}, rounds {rounds}")
# N
t4 = [Fraction(i) for i in range(4)]; s4 = [Fraction(0), Fraction(1), Fraction(0), Fraction(1)]; r4 = Fraction(1, 5)
hits = 0
for mq in range(4):
    for xi in range(-20, 41):
        hits += polygon.verify_polygon(t4, [a - r4 for a in s4], [a + r4 for a in s4], [0, 1, 2, 3], mq,
                                       Fraction(xi, 20))['ok']
report(hits == 0, "N  values 0, 1, 0, 1 with bound 1/5: no polygon for any switch position and any of the 61 values")
s_valley = s.copy(); s_valley[900:] = np.round(s_valley[900:] - 0.2, 6)
kap = four_point.critical_factor(x, s_valley, rho)[0]
St = [exact.as_fraction(v) for v in s_valley]
LOt = [a - b for a, b in zip(St, R)]; UPt = [a + b for a, b in zip(St, R)]
hits = 0
for mq in range(0, n, 25):
    for xv in (LOt[mq], UPt[mq], (LOt[mq] + UPt[mq]) / 2):
        hits += polygon.verify_polygon(T, LOt, UPt, list(range(n)), mq, xv)['ok']
report(kap > 1 and hits == 0,
       "N  long record with a built-in valley (kappa* > 1): no polygon for 60 switch positions with three values each",
       f"kappa* = {kap:.2f}")
# S: narrow the bound by 1e-12 at a sample that the polygon touches
z0 = polygon.verify_polygon(T, LO, UP, list(range(n)), m, exact.as_fraction(xx))
# touched sample: a sample on the left of the switch at which the polygon meets the upper bound (vertex of the hull) -> index 0
UPs = list(UP); UPs[0] = UP[0] - Fraction(1, 10 ** 12)
zs = polygon.verify_polygon(T, LO, UPs, list(range(n)), m, exact.as_fraction(xx), LO, UP)
report(z0['ok'] and not zs['ok'] and zs['violated'] >= 1,
       "S  upper bound at the first sample narrowed by 1e-12: exact verification fails (a tolerance of 1e-9 would pass)",
       f"violated samples {zs['violated']}")
print("RESULT:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
