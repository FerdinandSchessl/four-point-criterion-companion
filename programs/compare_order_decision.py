#!/usr/bin/env python3
"""Comparison of the decision on certificates from the order alone with direct computation
(supplement, Section S9).

Whether a tube contains a certificate from the order alone (i < j < k < l with u_i < l_j, u_k < l_j, u_k < l_l) is
decided in a linear number of steps by three running extrema (Section 3.4 of the paper). The decision is
compared with the enumeration of all quadruples and with the factor kappa_ord of order.py; a deliberately altered
version is detected.
None of these computations is part of a proof.

Usage:  compare_order_decision.py     (one line per comparison, then RESULT: PASS or FAIL)"""
import itertools, sys
import numpy as np
import order

ok = True


def report(passed, text, detail=""):
    global ok
    ok &= bool(passed)
    print(("PASS  " if passed else "FAIL  ") + text + ("  " + detail if detail else ""), flush=True)


def decision(lo, up):
    """True exactly when there are i < j < k < l with up_i < lo_j, up_k < lo_j, up_k < lo_l. One pass."""
    least_up = np.inf        # least upper bound of the earlier samples
    greatest_lo = -np.inf       # greatest lower bound of the earlier risen samples
    least_fallen = np.inf       # least upper bound of the earlier fallen samples
    for x in range(len(lo)):
        if least_fallen < lo[x]:
            return True
        risen = least_up < lo[x]
        fallen = up[x] < greatest_lo
        if fallen:
            least_fallen = min(least_fallen, up[x])
        if risen:
            greatest_lo = max(greatest_lo, lo[x])
        least_up = min(least_up, up[x])
    return False


def decision_altered(lo, up):
    """Deliberately altered: 'fallen' is tested against ALL earlier lower bounds, not only against those of
    risen samples."""
    least_up, greatest_lo, least_fallen = np.inf, -np.inf, np.inf
    for x in range(len(lo)):
        if least_fallen < lo[x]:
            return True
        if up[x] < greatest_lo:
            least_fallen = min(least_fallen, up[x])
        greatest_lo = max(greatest_lo, lo[x])
        least_up = min(least_up, up[x])
    return False


def enumeration(lo, up):
    return any(up[i] < lo[j] and up[k] < lo[j] and up[k] < lo[l] for i, j, k,
               l in itertools.combinations(range(len(lo)), 4))


rng = np.random.default_rng(1712)
deviations, n_yes, deviations_altered = 0, 0, 0
for it in range(4000):
    n = int(rng.integers(1, 13)); s = np.cumsum(rng.normal(0, 1, n)); rho = rng.uniform(0.02, 0.9, n)
    b = enumeration(s - rho, s + rho); a = decision(s - rho, s + rho)
    deviations += a != b; n_yes += b; deviations_altered += decision_altered(s - rho, s + rho) != b
report(deviations == 0 and 500 < n_yes < 3500,
       "decision by three running extrema = enumeration (4000 small random tubes)",
       f"deviations {deviations}; with a certificate {n_yes}")
report(deviations_altered > 0, "demonstrated failure: the deliberately altered version deviates from the enumeration",
       f"in {deviations_altered} cases")
# relation to the factor: a certificate in the tube s +- kappa*rho exactly for kappa < kappa_ord
deviations = 0
for it in range(400):
    n = int(rng.integers(4, 60)); s = np.cumsum(rng.normal(0, 1, n)); rho = rng.uniform(0.05, 0.6, n)
    ko = order.order_factor(s, rho)[0]
    for f in (0.5, 0.999, 1.001, 1.5):
        k = ko * f
        deviations += decision(s - k * rho, s + k * rho) != (k < ko)
report(deviations == 0,
       "certificate in the tube s +- kappa*rho exactly for kappa < kappa_ord (400 records, four factors each)",
       f"deviations {deviations}")
# two small examples
report(decision(np.array([0.0, 1, 0, 1]) - 0.25, np.array([0.0, 1, 0, 1]) + 0.25) and not decision(np.array([1.0, 0, 1,
    4]) - 0.1, np.array([1.0, 0, 1, 4]) + 0.1),
      "examples: 0, 1, 0, 1 with bound 1/4 has a certificate; the convex sequence 1, 0, 1, 4 has none")
print("RESULT:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
