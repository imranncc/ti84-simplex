"""Desktop-only reference for bounded two-variable integer models."""
from fractions import Fraction


def cross(left, right):
    a, b, _, u = left
    c, d, _, v = right
    det = a*d - b*c
    if det:
        return Fraction(u*d-b*v, det), Fraction(a*v-u*c, det)


def maximum(c, rows):
    edges = rows + [[1,0,1,0], [0,1,1,0]]
    scores = []
    for i, edge in enumerate(edges):
        for other in edges[:i]:
            point = cross(edge, other)
            if point is None:
                continue
            x, y = point
            for a, b, sign, limit in edges:
                delta = a*x+b*y-limit
                if (sign == 0 and delta) or sign*delta < 0:
                    break
            else:
                scores.append(c[0]*x+c[1]*y)
    return max(scores) if scores else None
