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


def finite(x):
    return x - x == 0


def numbers(line, size):
    parts = line.split()
    if len(parts) != size:
        raise ValueError("width")
    row = [float(token) for token in parts]
    for x in row:
        if not finite(x):
            raise ValueError("number")
    return row


def read_model(read):
    n, m = dimensions(read())
    c = numbers(read(), n)
    rows = []
    for i in range(m):
        row = numbers(read(), n + 2)
        if row[n] not in (-1, 0, 1):
            raise ValueError("sign")
        rows.append(row)
    return c, rows


def normalize(row):
    if row[-1] < 0:
        return [-x for x in row]
    return row[:]


def scaled(row):
    out = normalize(row)
    scale = 0.0
    for j in range(len(row) - 2):
        scale = max(scale, abs(out[j]))
    if scale:
        for j in range(len(row) - 2):
            out[j] /= scale
        out[-1] /= scale
        if not finite(out[-1]):
            raise ArithmeticError()
    return out


def dot(u, v):
    total = 0.0
    for i in range(len(u)):
        total += u[i] * v[i]
    if not finite(total):
        raise ArithmeticError()
    return total


def apply(matrix, v):
    return [dot(row, v) for row in matrix]
