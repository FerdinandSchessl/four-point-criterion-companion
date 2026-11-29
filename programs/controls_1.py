#!/usr/bin/env python3
"""Control computations for evaluation 1 (artificial records only, no measured data).

P  positive control: a one-switch curve with a built-in step of known height is excluded, and the returned quadruple
   has the computed factor.
N  negative control: one-switch curves with a perturbation of at most 0.9*rho per sample never give kappa* above 0.9.
S  demonstrated failures: (a) the mirrored class gives a different value at the positive control; (b) the exchange
   method without exchange does not converge (so that its convergence flag can respond); (c) a comparison value wrong
   by the factor 2 is rejected.
V  comparison of the computations: the ascent against the enumeration of all quadruples (small records) and against
   the bisection with the tube test of tube.py; the exchange method against the ascent on records of medium length.
Z  timing: the exchange method on an artificial record with 300 000 samples.

Usage:  controls_1.py     (one line per control, then RESULT: PASS or FAIL)"""
import itertools, random, sys, time
import numpy as np
import tube
import four_point

ok = True
def report(passed, text, detail=""):
    global ok
    ok &= bool(passed)
    print(("PASS  " if passed else "FAIL  ") + text + ("  " + detail if detail else ""), flush=True)

def factor_by_enumeration(t, s, rho):
    best = 0.0
    for q in itertools.combinations(range(len(t)), 4):
        best = max(best, four_point.quadruple_factor(t, s, rho, q))
    return best

rng = np.random.default_rng(20261116)
pr = random.Random(20261116)

# ---- V1: small records against enumeration and bisection
gr1 = gr2 = 0.0; deviations = 0
for it in range(300):
    n = pr.randint(4, 11)
    t = np.cumsum(rng.uniform(0.2, 3.0, n)); s = np.cumsum(rng.normal(0, 1, n)); rho = rng.uniform(0.05, 1.0, n)
    k1 = four_point.critical_factor(t, s, rho)[0]
    k2 = factor_by_enumeration(t, s, rho); k3 = tube.budget_factor(t, s, rho)
    gr1 = max(gr1, abs(k1 - k2) / max(1, k2)); gr2 = max(gr2, abs(k1 - k3) / max(1, k3))
    deviations += abs(k1 - k2) > 1e-9 * max(1, k2) or abs(k1 - k3) > 1e-6 * max(1, k3)
report(deviations == 0, "V1 ascent = enumeration of all quadruples = bisection (300 small random records)",
       f"largest relative deviation {gr1:.1e} / {gr2:.1e}")
report(abs(2 * four_point.critical_factor(np.arange(4.0), np.array([0.0, 1, 1, 2]), np.ones(4))[0] - 0.5) < 1e-12 and
      not abs(2 * four_point.critical_factor(np.arange(4.0), np.array([0.0, 1, 1, 2]), np.ones(4))[0] - 1.0) < 0.4,
      "S(c) values 0, 1, 1, 2 with rho = 1: kappa* = 1/4 (twice the value is rejected)")

# ---- artificial records: one-switch curve (logistic) with and without a built-in valley
def curve(n, step_height=0.0, position=0.62, width=0.05):
    x = np.linspace(0, 1, n)
    h = 1 / (1 + np.exp(-12 * (x - 0.35)))
    if step_height > 0:      # upward step: the slope falls, rises, falls (a valley of the slope before the step)
        h = h + step_height / (1 + np.exp(-(x - position) / (width / 8)))
    return x, h

# ---- P: positive control
x, h = curve(1200, step_height=0.2)
rho = np.full(len(x), 0.01)
e = rng.uniform(-0.3, 0.3, len(x)) * rho
kap, q, n_steps = four_point.critical_factor(x, h + e, rho)
report(kap > 1 and q is not None and abs(four_point.quadruple_factor(x, h + e, rho, q) - kap) < 1e-12 * kap,
      "P  built-in step of height 0.2 with bound 0.01: excluded", f"kappa* = {kap:.3f}, quadruple {q}, {n_steps} steps")
kap_without = four_point.critical_factor(x, curve(1200)[1] + e, rho)[0]
report(kap_without <= 0.3 + 1e-9, "P  the same curve without the step, perturbation at most 0.3*rho: kappa* <= 0.3",
       f"kappa* = {kap_without:.3f}")

# ---- N: negative control (guarantee: the true curve lies in the tube with factor 0.9)
bad = 0; gr = 0.0
for it in range(40):
    n = int(rng.integers(300, 1500))
    xx, hh = curve(n)
    rr = rng.uniform(0.002, 0.02, n)
    ee = rng.uniform(-0.9, 0.9, n) * rr
    kk = four_point.critical_factor(xx, hh + ee, rr)[0]
    gr = max(gr, kk); bad += kk > 0.9 + 1e-9
report(bad == 0, "N  40 one-switch curves with perturbation up to 0.9*rho: never above 0.9",
       f"largest kappa* = {gr:.4f}")

# ---- S(a): mirrored class
kap_mirrored = four_point.critical_factor(x, -(h + e), rho)[0]
report(kap > 1 and kap_mirrored > 1 and abs(kap_mirrored - kap) > 0.05 * kap,
       "S(a) the mirrored class gives a different value at the positive control",
       f"{kap_mirrored:.3f} against {kap:.3f}")

# ---- V2 and S(b): exchange method against the direct computation
deviations = 0; details = []
for it, (n, height) in enumerate([(5000, 0.0), (5000, 0.05), (6000, 0.2), (4000, 0.004)]):
    xx, hh = curve(n, step_height=height)
    rr = np.full(n, 0.01) * rng.uniform(0.7, 1.3, n)
    ss = hh + rng.uniform(-0.8, 0.8, n) * rr
    direct = four_point.critical_factor(xx, ss, rr)[0]
    res = four_point.critical_factor_long(xx, ss, rr, n_start=300, added=100)
    details.append(f"n={n}: direct {direct:.6f}, lower {res['lower']:.6f}, upper {res['upper']:.6f}, subset {res['n_subset']}, rounds {res['rounds']}")
    deviations += not (res['lower'] <= direct * (1 + 1e-9) + 1e-12 and direct <= res['upper'] * (1 + 1e-9) + 1e-12
                       and res['converged'] and 0 <= res['upper'] - res['lower'] <= max(1e-6 * res['lower'], 1e-4))
report(deviations == 0,
       "V2 the exchange method encloses the direct value and ends with its flag set and the upper value not below "
       "the lower one and within the tolerance of the method (four records of medium length)",
       " | ".join(details))
xx, hh = curve(5000, step_height=0.05); rr = np.full(5000, 0.01); ss = hh + rng.uniform(-0.8, 0.8, 5000) * rr
res_one = four_point.critical_factor_long(xx, ss, rr, n_start=100, added=10, max_rounds=1)
report(not res_one['converged'] and res_one['upper'] > res_one['lower'] * 1.01,
       "S(b) without exchange (one round, 100 samples) the method reports no convergence",
       f"lower {res_one['lower']:.4f}, upper {res_one['upper']:.4f}")

# ---- Z: timing on 300 000 samples
n = 300000
xx, hh = curve(n, step_height=0.0)
rr = np.full(n, 0.01); ss = hh + rng.normal(0, 0.25, n).clip(-0.9, 0.9) * rr
t0 = time.time(); res = four_point.critical_factor_long(xx, ss, rr); dt = time.time() - t0
report(res['converged'] and res['upper'] <= 0.9 + 1e-9
       and 0 <= res['upper'] - res['lower'] <= max(1e-6 * res['lower'], 1e-4),
       "Z  300 000 samples, perturbation up to 0.9*rho: flag set, upper value <= 0.9, not below the lower value and "
       "within the tolerance of the method",
      f"lower {res['lower']:.5f}, upper {res['upper']:.5f}, subset {res['n_subset']}, rounds {res['rounds']}, {dt:.1f} s")
print("RESULT:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
