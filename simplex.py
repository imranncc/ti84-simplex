# Maximize c*x for nonnegative x. Relation codes: -1 <=, 0 =, 1 >=.
EPS = 1e-9
CHECK = 1e-7


def dimensions(line):
    fields = line.split()
    if len(fields) != 2:
        raise ValueError("size")
    n, m = int(fields[0]), int(fields[1])
    if n < 1 or m < 0:
        raise ValueError("size")
    return n, m
