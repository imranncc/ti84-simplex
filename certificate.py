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


def dual(c, rows):
    terms = weights(rows)
    cost = [-sign*rows[i][-1] for i, sign in terms]
    limits = [[sign*rows[i][j] for i, sign in terms] + [1, value]
              for j, value in enumerate(c)]
    return cost, limits


def combine(rows, values):
    terms = weights(rows)
    if len(terms) != len(values):
        raise ValueError("weight count")
    result = [0]*len(rows)
    for (i, sign), value in zip(terms, values):
        result[i] += sign*value
    return result


def recover(values):
    if not all(isfinite(v) for v in values):
        raise ValueError("nonfinite candidate")
    return [Fraction(v).limit_denominator(1000000) for v in values]


def exact(value):
    return Fraction(str(value))


def feasible(n, rows, x):
    if len(x) != n or any(exact(v) < 0 for v in x):
        return False
    for row in rows:
        if len(row) != n+2 or row[-2] not in (-1,0,1):
            return False
        delta = sum(exact(row[j])*exact(x[j]) for j in range(n)) - exact(row[-1])
        if (row[-2] == 0 and delta) or row[-2]*delta < 0:
            return False
    return True


def dominates(c, rows, y):
    if len(y) != len(rows):
        return False
    if any(len(row) != len(c)+2 or row[-2] not in (-1,0,1)
           or exact(v)*row[-2] > 0 for v, row in zip(y, rows)):
        return False
    for j, cost in enumerate(c):
        if sum(exact(v)*exact(r[j]) for v, r in zip(y, rows)) < exact(cost):
            return False
    return True


def verify(c, rows, x, y):
    if not feasible(len(c), rows, x) or not dominates(c, rows, y):
        return None
    score = sum(exact(v)*exact(cost) for v, cost in zip(x,c))
    bound = sum(exact(v)*exact(row[-1]) for v, row in zip(y,rows))
    return score if score == bound else None


def prove(c, rows):
    status, point, _ = simplex.solve(c, rows)
    if status != "OPT":
        return None
    y = []
    if rows:
        status, values, _ = simplex.solve(*dual(c, rows))
        if status != "OPT":
            return None
        y = combine(rows, recover(values))
    x = recover(point)
    value = verify(c, rows, x, y)
    if value is not None:
        return x, y, value


if __name__ == "__main__":
    try:
        result = prove(*simplex.read_model(input))
        if result is None:
            print("No certificate")
        else:
            x, y, value = result
            print("point", *x)
            print("weights", *y)
            print("proved", value)
    except (ValueError, EOFError, ArithmeticError):
        print("Invalid input or unresolved arithmetic")


def direction(n, rows, delta):
    """Check feasibility of a direction with zero right-hand sides."""
    if any(len(row) != n+2 for row in rows):
        return False
    homogeneous = [list(row[:-1])+[0] for row in rows]
    return feasible(n, homogeneous, delta)


def ray(c, rows, point, delta):
    if not feasible(len(c), rows, point) or not direction(len(c), rows, delta):
        return None
    gain = sum(exact(a)*exact(b) for a,b in zip(c,delta))
    return gain if gain > 0 else None


def contradiction(n, rows, y):
    if n < 1 or not dominates([0]*n, rows, y):
        return False
    return sum(exact(v)*exact(r[-1]) for v,r in zip(y,rows)) < 0
