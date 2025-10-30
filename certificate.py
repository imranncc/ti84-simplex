"""Optional desktop proof for bounded examples with rational data."""
from fractions import Fraction
from math import isfinite

import simplex


def weights(rows):
    terms = []
    for i, row in enumerate(rows):
        if row[-2] not in (-1, 0, 1):
            raise ValueError("relation")
        if row[-2] <= 0:
            terms.append((i, 1))
        if row[-2] >= 0:
            terms.append((i, -1))
    return terms
