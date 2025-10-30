"""Desktop-only reference for bounded two-variable integer models."""
from fractions import Fraction


def cross(left, right):
    a, b, _, u = left
    c, d, _, v = right
    det = a*d - b*c
    if det:
        return Fraction(u*d-b*v, det), Fraction(a*v-u*c, det)
