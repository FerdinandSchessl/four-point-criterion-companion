"""Exact arithmetic on the recorded numbers.

Every number read from a record, and every number derived in double precision such as a slope or a shifted
displacement, enters exact rational arithmetic as the shortest decimal number with the same double-precision value
(Section 3.4 of the paper).
"""
from fractions import Fraction


def as_fraction(x):
    """The shortest decimal number with the double-precision value of x, as a fraction."""
    return Fraction(repr(float(x)))
