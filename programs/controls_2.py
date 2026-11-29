#!/usr/bin/env python3
"""Control computations for evaluation 2 (artificial records only).

V  the factor from the order against the enumeration of all quadruples (small records).
P  positive control: a rising curve with a built-in fall of six bounds gives a factor above 1, and the certificate is
   confirmed exactly.
N  negative control: curves of the class (rising; falling-rising-falling) with a perturbation of up to 0.9*rho never give
   a factor above 0.9.
S  demonstrated failures: (a) the mirrored record gives a different factor; (b) the exact test rejects a certificate
   that is missed narrowly and would appear to hold in double precision; (c) the factor from the order never exceeds the
   four-point factor on any grid (kappa_ord <= kappa*), and the converse does not hold.

Usage:  controls_2.py     (one line per control, then RESULT: PASS or FAIL)"""
import itertools, sys
from fractions import Fraction
import numpy as np
import four_point
import order

ok = True
def report(passed, text, detail=""):
    global ok
    ok &= bool(passed)
    print(("PASS  " if passed else "FAIL  ") + text + ("  " + detail if detail else ""), flush=True)
rng = np.random.default_rng(1611)
def factor_by_enumeration(s, rho):
    b = 0.0
    for i, j, k, l in itertools.combinations(range(len(s)), 4):
        b = max(b, min((s[j] - s[i]) / (rho[i] + rho[j]), (s[j] - s[k]) / (rho[j] + rho[k]),
                       (s[l] - s[k]) / (rho[k] + rho[l])))
    return b
deviations = 0; largest = 0.0
for it in range(400):
    n = int(rng.integers(4, 13)); s = np.cumsum(rng.normal(0, 1, n)); rho = rng.uniform(0.05, 1.0, n)
    k1, q = order.order_factor(s, rho); k2 = factor_by_enumeration(s, rho)
    largest = max(largest, abs(k1 - k2)); deviations += abs(k1 - k2) > 1e-12 * max(1, k2)
report(deviations == 0, "V  factor from the order = enumeration of all quadruples (400 small random records)",
       f"largest deviation {largest:.1e}")
# P
x = np.linspace(0, 1, 900); h = 20 * x ** 1.2; rho = 0.01 * np.maximum(h, 0.2 * h.max()) + 0.00005
s = h + rng.uniform(-0.5, 0.5, len(x)) * rho; s[450:] -= 6 * rho[450]
kap, q = order.order_factor(s, rho)
rb = [Fraction(repr(float(r))) for r in rho]
report(kap > 1 and order.order_certificate_exact(s, rb, q),
       "P  rising curve with a fall of six bounds: factor above 1, certificate confirmed exactly",
       f"factor {kap:.3f}, quadruple {q}")
# N  (third test curve: convex branch 8(x-1/4)^2 up to x = 1/2, then, continuous and with the same slope, the
#     concave branch 1/2 + 4(x-1/2) - 16(x-1/2)^2)
largest = 0.0
_x = np.linspace(0, 1, 2001); _h = np.where(_x < 0.5, 8 * (_x - 0.25) ** 2, 0.5 + 4 * (_x - 0.5) - 16 * (_x - 0.5) ** 2)
_q = np.diff(_h) / np.diff(_x); _j = int(np.argmax(_q))
report(np.all(np.diff(_q[:_j + 1]) >= -1e-9) and np.all(np.diff(_q[_j:]) <= 1e-9) and abs(_h[1000] - 0.5) < 1e-12
       and _h[0] > _h[500] < _h[1250] > _h[2000],
      'N  third test curve: continuous, slopes first increasing then decreasing, course falling-rising-falling')
for it in range(60):
    n = int(rng.integers(200, 1200)); x = np.linspace(0, 1, n)
    h = [1 / (1 + np.exp(-10 * (x - 0.4))), 20 * x ** 1.3, np.where(x < 0.5, 8 * (x - 0.25) ** 2,
        0.5 + 4 * (x - 0.5) - 16 * (x - 0.5) ** 2)][it % 3]
    rho = rng.uniform(0.002, 0.03, n); s = h + rng.uniform(-0.9, 0.9, n) * rho
    largest = max(largest, order.order_factor(s, rho)[0])
report(largest <= 0.9 + 1e-12,
       "N  60 curves of the class (also falling-rising-falling) with perturbation up to 0.9*rho: factor never above 0.9",
       f"largest factor {largest:.4f}")
# S(a)
x = np.linspace(0, 1, 900); h = 20 * x ** 1.2; rho = 0.01 * np.maximum(h, 0.2 * h.max()) + 0.00005
s = h.copy(); s[450:] -= 6 * rho[450]
ka, kb = order.order_factor(s, rho)[0], order.order_factor(-s, rho)[0]
report(ka > 1 and abs(ka - kb) > 0.05 * ka, "S(a) the mirrored record gives a different factor",
       f"{ka:.3f} against {kb:.3f}")
# S(b): certificate missed narrowly (fall exactly equal to the sum of the bounds)
s4 = np.array([0.0, 1.0, 0.7, 2.0]); r4 = [Fraction(1, 10), Fraction(2, 10), Fraction(1, 10), Fraction(1, 10)]
in_double = (s4[1] - s4[2]) > float(r4[1] + r4[2])           # 1.0 - 0.7 = 0.30000000000000004 > 0.3 in double precision
report(in_double and not order.order_certificate_exact(s4, r4, (0, 1, 2, 3)),
       "S(b) fall 1.0 - 0.7 against the sum of bounds 0.3: double precision says 'larger', exact arithmetic rejects")
# S(c): factor from the order at most the four-point factor (same bounds, any grid); the converse is false
violations = 0; strictly_larger = 0
for it in range(300):
    n = int(rng.integers(5, 40))
    t = np.cumsum(rng.uniform(0.2, 2.0, n)); s = np.cumsum(rng.normal(0, 1, n)); rho = rng.uniform(0.05, 0.5, n)
    kr = order.order_factor(s, rho)[0]; kv = four_point.critical_factor(t, s, rho)[0]
    violations += kr > kv * (1 + 1e-9) + 1e-12; strictly_larger += kv > kr * 1.01 + 1e-9
report(violations == 0 and strictly_larger > 0,
       "S(c) kappa_ord <= kappa* on 300 random records; in some kappa* is strictly larger",
       f"strictly larger in {strictly_larger}")
print("RESULT:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
