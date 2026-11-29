#!/usr/bin/env python3
"""Control computations for evaluation 4 (artificial records only, no measured values).

V1  the factor with separated samples against the enumeration of all quadruples (small random records).
V2  the window of tensile_records.py against a second, direct computation (artificial records with noisy
    displacement); the indices point to the same values.
P1  effect of the selection: a fall of the force while the recorded displacement stalls. On ALL samples the record is
    excluded (exact certificate), on the samples retained by displacement it is not.
P2  certificates with separated samples: a large fall with a slow recovery gives a factor above 1 with an exact
    certificate whose displacements differ by more than the minimum distance.
N1  curves of the class with a perturbation of up to 0.9*rho: the factor with separated samples is never above the
    factor from the order and never above 0.9.
N2  a short fall that recovers within the minimum distance: factor from the order above 1, factor with separated
    samples not.
K1  concave class: a concave curve with a perturbation of up to 0.9*rho passes; a logistic curve with a small bound does
    not, and the reported triple is forced convex exactly; in the limiting case of a chord equal to the upper bound a
    concave function passes.
S   demonstrated failures: (a) a version of the factor with separated samples WITHOUT the distance condition decides N2
    differently; (b) the exact test rejects a difference of displacement that is exactly equal to the minimum distance
    and would appear larger in double precision; (c) a wrongly built test of the concave class (majorant of the UPPER
    bounds) decides differently at the concave curve; (d) a start of the window shifted by one is noticed by the
    equality test of V2.
The test records are formulas fixed by hand; none comes from the code under test.

Usage:  controls_4.py     (one line per control, then RESULT: PASS or FAIL)"""
import itertools, sys
from fractions import Fraction
import numpy as np
import concave
import order
import separated
import tensile_records

ok = True


def report(passed, text, detail=""):
    global ok
    ok &= bool(passed)
    print(("PASS  " if passed else "FAIL  ") + text + ("  " + detail if detail else ""), flush=True)


rng = np.random.default_rng(1711)

# ---------------- V1
def factor_by_enumeration(s, w, rho, d):
    b = 0.0
    for i, j, k, l in itertools.combinations(range(len(s)), 4):
        if w[j] - w[i] > d and w[k] - w[j] > d and w[l] - w[k] > d:
            b = max(b, min((s[j] - s[i]) / (rho[i] + rho[j]), (s[j] - s[k]) / (rho[j] + rho[k]),
                           (s[l] - s[k]) / (rho[k] + rho[l])))
    return b


deviations, largest, n_positive = 0, 0.0, 0
for it in range(400):
    n = int(rng.integers(4, 14)); s = np.cumsum(rng.normal(0, 1, n)); rho = rng.uniform(0.05, 1.0, n)
    w = np.cumsum(rng.uniform(0.01, 1.0, n)); d = float(rng.uniform(0.0, 0.8))
    k1, q = separated.separated_factor(s, w, rho, d); k2 = factor_by_enumeration(s, w, rho, d)
    largest = max(largest, abs(k1 - k2)); deviations += abs(k1 - k2) > 1e-12 * max(1, k2); n_positive += k2 > 0
report(deviations == 0 and n_positive > 50,
       "V1 factor with separated samples = enumeration of all quadruples (400 small random records)",
       f"largest deviation {largest:.1e}; records with a positive factor {n_positive}")

# ---------------- V2
def window_reference(F, W):
    """Window by a second, direct computation: retained samples from the running maximum of the displacement."""
    running = np.maximum.accumulate(W)
    retained = np.concatenate([[True], W[1:] > running[:-1]])
    Wm, Fm = W[retained], F[retained]
    last = int(np.argmax(Fm))
    first = int(np.argmax(Fm >= 0.02 * Fm[last]))
    return dict(status='OK', W=Wm[first:last + 1], F=Fm[first:last + 1], F_max=float(Fm[last]),
                L=float(Wm[last]) - float(Wm[first]))


equal, pointing = 0, 0
for it in range(40):
    n = int(rng.integers(400, 3000)); x = np.linspace(0, 1, n)
    F = 25 * (0.01 + 0.99 * x ** 1.2) + rng.normal(0, 0.01, n)
    W = 4 * x + rng.normal(0, 0.002, n)
    a = window_reference(F, W); b = tensile_records.window(F, W)
    if a['status'] == b['status'] == 'OK':
        equal += np.array_equal(a['W'], b['W']) and np.array_equal(a['F'],
            b['F']) and a['F_max'] == b['F_max'] and a['L'] == b['L']
        pointing += np.array_equal(F[b['index']], b['F']) and np.array_equal(W[b['index']], b['W'])
report(equal == 40 and pointing == 40,
       "V2 window = second, direct computation on 40 artificial records; the indices point to the same values",
       f"equal {equal}, indices {pointing}")

# ---------------- P1 (effect of the selection)
n = 2000; x = np.linspace(0, 1, n)
F = 20 * (0.01 + 0.99 * x)
W = 4 * x.copy()
a0, b0 = 1200, 1260                      # the displacement stalls between a0 and b0 (stays just below the value reached before)
W[a0 + 1:b0] = W[a0] - 1e-4
F[a0 + 1:b0] -= 3.0                      # fall of 3 kN only at the samples that the selection by displacement discards
win = tensile_records.window(F, W)
rho_r = 0.01 * np.maximum(np.abs(win['F']), 0.2 * win['F_max']) + 0.00005
ia, ie = int(win['index'][0]), int(win['index'][-1]); Fa = F[ia:ie + 1]
rho_a = 0.01 * np.maximum(np.abs(Fa), 0.2 * win['F_max']) + 0.00005
k_r = order.order_factor(win['F'], rho_r)[0]; k_a, q_a = order.order_factor(Fa, rho_a)
rb = tensile_records.budget_exact(Fa, win['F_max'], 4)
report(k_a > 1 and order.order_certificate_exact(Fa, rb, q_a) and k_r <= 1e-9
       and len(Fa) - len(win['F']) == b0 - a0 - 1,
      "P1 fall only at discarded samples: all samples exclude (exactly), the retained samples do not",
      f"factor all {k_a:.3f}, retained {k_r:.3f}; discarded {len(Fa) - len(win['F'])}")

# ---------------- P2 (certificate with separated samples)
n = 1500; x = np.linspace(0, 1, n); w = 4 * x
s = 20 * (0.02 + 0.98 * x); s[900:] -= 4.0                       # fall of 4 kN, then rise with the former slope
rho = 0.01 * np.maximum(np.abs(s), 0.2 * s.max()) + 0.00005
kg, qg = separated.separated_factor(s, w, rho, 0.04)
rb = [Fraction(repr(float(r))) for r in rho]
report(kg > 1 and separated.separated_certificate_exact(s, w, rb, qg, Fraction(1, 25)),
       "P2 large fall: factor with separated samples above 1, certificate exact (forces and differences of displacement)",
      f"factor {kg:.3f}, quadruple {qg}, differences {w[qg[1]] - w[qg[0]]:.3f}/{w[qg[2]] - w[qg[1]]:.3f}/{w[qg[3]] - w[qg[2]]:.3f} mm")

# ---------------- N1
largest_separated, largest_order, violations = 0.0, 0.0, 0
for it in range(45):
    n = int(rng.integers(200, 1100)); x = np.linspace(0, 1, n); w = 4 * x
    h = [1 / (1 + np.exp(-10 * (x - 0.4))), 20 * x ** 1.3, np.where(x < 0.5, 8 * (x - 0.25) ** 2,
        0.5 + 4 * (x - 0.5) - 16 * (x - 0.5) ** 2)][it % 3]
    rho = rng.uniform(0.002, 0.03, n); s = h + rng.uniform(-0.9, 0.9, n) * rho
    kg = separated.separated_factor(s, w, rho, 0.04)[0]; kr = order.order_factor(s, rho)[0]
    largest_separated = max(largest_separated, kg)
    largest_order = max(largest_order, kr); violations += kg > kr * (1 + 1e-12) + 1e-15
report(violations == 0 and largest_separated <= 0.9 + 1e-12,
       "N1 45 curves of the class, perturbation up to 0.9*rho: separated factor never above order factor or 0.9",
      f"largest factor with separated samples {largest_separated:.4f}, largest factor from the order {largest_order:.4f}")

# ---------------- N2 and S(a)
# (With separated samples the distance condition costs the rise of the base line over the minimum distance, here
#  4.9 kN/mm times 0.04 mm = 0.196 kN. A fall of 0.3 kN with a sum of bounds of about 0.2 kN therefore leaves at
#  most 0.3 - 0.196 = 0.104 kN with separated samples, hence a factor below 1.)
n = 4001; x = np.linspace(0, 1, n); w = 4 * x                    # sampling step of the displacement 0.001 mm
s = 20 * (0.02 + 0.98 * x); s[2000:2020] -= 0.3                  # fall of 0.3 kN over 20 steps (0.02 mm), then back
rho = 0.01 * np.maximum(np.abs(s), 0.2 * s.max()) + 0.00005
kr = order.order_factor(s, rho)[0]; kg = separated.separated_factor(s, w, rho, 0.04)[0]
report(kr > 1 and kg <= 1,
       "N2 small fall (0.3 kN over 0.02 mm): factor from the order above 1, factor with separated samples not",
       f"{kr:.3f} against {kg:.3f}")
k_without = separated.separated_factor(s, w, rho, -1.0)[0]                    # distance condition switched off
report(abs(k_without - kr) < 1e-12 and k_without > 1 >= kg,
       "S(a) without the distance condition the separated factor equals the order factor and decides N2 differently",
      f"{k_without:.3f} against {kg:.3f}")

# ---------------- S(b): difference equal to the minimum distance
s4 = np.array([0.0, 5.0, 1.0, 6.0]); w4 = np.array([0.0, 0.1, 0.14, 0.3]); r4 = [Fraction(1, 10)] * 4
in_double = (w4[2] - w4[1]) > 0.04                                   # 0.14 - 0.1 = 0.04000000000000001 in double precision
report(in_double and not separated.separated_certificate_exact(s4, w4, r4, (0, 1, 2, 3), Fraction(1, 25)),
      "S(b) difference 0.14 - 0.10 against the minimum distance 0.04: double precision says 'larger', exact rejects")

# ---------------- K1 and S(c)
def fractions_of(v):
    return [Fraction(repr(float(z))) for z in v]


n = 800; x = np.linspace(0, 1, n)
h = 5 * (1 - np.exp(-4 * x))                                      # concave
rho = np.full(n, 0.05); s = np.round(h + rng.uniform(-0.9, 0.9, n) * rho, 5)
T = fractions_of(x); S = fractions_of(s); rb = Fraction(1, 20)
e1 = concave.concave_exact(T, [a - rb for a in S], [a + rb for a in S])
report(e1['passes'], "K1(a) concave curve with perturbation up to 0.9*rho: a concave function passes",
       f"vertices of the majorant {e1['vertices']}")
h2 = 5 / (1 + np.exp(-12 * (x - 0.5)))                            # logistic: convex first
s2 = np.round(h2, 5); S2 = fractions_of(s2); rb2 = Fraction(1, 100)
LO2 = [a - rb2 for a in S2]; UP2 = [a + rb2 for a in S2]
e2 = concave.concave_exact(T, LO2, UP2)
report((not e2['passes']) and e2['triple'] is not None and concave.triple_forced_convex(T, LO2, UP2, e2['triple']),
      "K1(b) logistic curve with a small bound: no concave function passes, the reported triple is forced convex exactly",
      f"triple {e2['triple']}, violated positions {e2['violated']}")
T3 = [Fraction(0), Fraction(1), Fraction(2)]
LO3 = [Fraction(0), Fraction(-1), Fraction(0)]; UP3 = [Fraction(1), Fraction(0), Fraction(1)]
e3 = concave.concave_exact(T3, LO3, UP3)                                 # chord of the lower bounds (value 0) equal to the upper bound in the middle
report(e3['passes'],
       "K1(c) limiting case: chord exactly equal to the upper bound -> a concave function passes (no strict violation)")


def concave_wrong(T, LO, UP):                                     # deliberately wrong: majorant of the UPPER bounds
    H = concave._upper_hull(list(zip(T, UP)))
    return len(H) == len(T)                                       # 'passes' only if all upper points are vertices


report(concave_wrong(T, [a - rb for a in S], [a + rb for a in S]) != e1['passes'],
      "S(c) a wrongly built test of the concave class (majorant of the upper bounds) decides differently")

# ---------------- S(d): a shifted start of the window is noticed
n = 1200
x = np.linspace(0, 1, n)
F = 25 * (0.01 + 0.99 * x ** 1.2) + rng.normal(0, 0.01, n); W = 4 * x + rng.normal(0, 0.002, n)
b = tensile_records.window(F, W); shifted = b['index'] + 1; shifted[-1] = b['index'][-1]
report(not (np.array_equal(F[shifted], b['F']) and np.array_equal(W[shifted], b['W'])),
      "S(d) indices shifted by one: the equality test (values at the indices = values of the window) responds")

print("RESULT:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
