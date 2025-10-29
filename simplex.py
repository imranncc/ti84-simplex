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


def inverse(matrix):
    m = len(matrix)
    a = []
    for i in range(m):
        row = matrix[i][:] + [0.0] * m
        row[m+i] = 1.0
        a.append(row)
    for j in range(m):
        p = j
        for i in range(j + 1, m):
            if abs(a[i][j]) > abs(a[p][j]):
                p = i
        a[p], a[j] = a[j], a[p]
        pivot = a[j][j]
        if abs(pivot) < EPS:
            raise ArithmeticError()
        for k in range(2*m):
            a[j][k] /= pivot
        for i in range(m):
            if i != j:
                v = a[i][j]
                for k in range(2*m):
                    a[i][k] -= v * a[j][k]
    for i in range(m):
        a[i] = a[i][m:]
    return a


# IDs 0..n-1 are decisions. n+i is the signed auxiliary for row i.
# n+m+i is a temporary positive unit column for Phase I.
def column(rows, n, j):
    m = len(rows)
    if j < n:
        return [row[j] for row in rows]
    values = [0.0] * m
    if j < n + m:
        values[j-n] = -rows[j-n][n]
    else:
        values[j-n-m] = 1.0
    return values


def initial(rows, n):
    ids = []
    for i in range(len(rows)):
        j = n + i
        if rows[i][n] != -1:
            j += len(rows)
        ids.append(j)
    return ids


def basis_inverse(rows, n, ids):
    # Invert the transpose, then transpose back without another matrix.
    a = inverse([column(rows, n, j) for j in ids])
    for i in range(len(a)):
        for k in range(i):
            a[i][k], a[k][i] = a[k][i], a[i][k]
    return a


def cost(j, c, m, phase):
    if phase == 1:
        if j >= len(c) + m:
            return -1.0
        return 0.0
    if j < len(c):
        return c[j]
    return 0.0


def prices(inv, ids, c, phase):
    m = len(ids)
    y = [0.0] * m
    for i in range(m):
        value = cost(ids[i], c, m, phase)
        for k in range(m):
            y[k] += value * inv[i][k]
    return y


def candidates(rows, n, ids):
    for j in range(n + len(rows)):
        if j not in ids and (j < n or rows[j-n][n] != 0):
            yield j


def entering(rows, c, ids, y, phase):
    for j in candidates(rows, len(c), ids):
        gain = cost(j, c, len(rows), phase) - dot(y, column(rows, len(c), j))
        if 0 < gain <= EPS:
            raise ArithmeticError()
        if gain > EPS:
            return j
    return -1


def leaving(ids, values, direction):
    best = -1
    ratio = 0.0
    small = False
    for i in range(len(ids)):
        d = direction[i]
        if 0 < d <= EPS:
            small = True
        if d > EPS:
            t = values[i] / d
            if not finite(t):
                raise ArithmeticError()
            if best < 0 or t < ratio or (t == ratio and ids[i] < ids[best]):
                best = i
                ratio = t
    if best < 0 and small:
        raise ArithmeticError()
    return best


def basic_values(inv, b):
    x = apply(inv, b)
    for i in range(len(x)):
        if x[i] < -EPS:
            raise ArithmeticError()
        if x[i] < 0:
            x[i] = 0.0
    return x


def exchange(ids, i, j, budget):
    if budget[0] <= 0:
        return False
    ids[i] = j
    budget[0] -= 1
    return True


def optimize(rows, c, ids, budget, phase):
    n = len(c)
    b = [row[-1] for row in rows]
    while True:
        inv = basis_inverse(rows, n, ids)
        values = basic_values(inv, b)
        y = prices(inv, ids, c, phase)
        j = entering(rows, c, ids, y, phase)
        if j < 0:
            return "OPT", values
        direction = apply(inv, column(rows, n, j))
        i = leaving(ids, values, direction)
        if i < 0:
            if phase == 1:
                raise ArithmeticError()
            return "UNBD", []
        if not exchange(ids, i, j, budget):
            return "LIMIT", []
        del inv


def phase_one(rows, c, ids, budget):
    start = len(c) + len(rows)
    if not any(j >= start for j in ids):
        return "OPT"
    status, values = optimize(rows, c, ids, budget, 1)
    if status != "OPT":
        return status
    total = 0.0
    for i in range(len(ids)):
        if ids[i] >= start:
            total += values[i]
    if 0 < total <= EPS:
        raise ArithmeticError()
    if total > EPS:
        return "INF"
    return "OPT"


def cleanup(rows, n, ids, budget):
    # If the transformed row has no eligible coefficient, its zero
    # artificial remains fixed. It cannot re-enter or change the objective.
    for i in range(len(ids)):
        if ids[i] < n + len(rows):
            continue
        inv = basis_inverse(rows, n, ids)
        for j in candidates(rows, n, ids):
            value = dot(inv[i], column(rows, n, j))
            if abs(value) > EPS:
                if not exchange(ids, i, j, budget):
                    return False
                break
            if value != 0.0:
                raise ArithmeticError()
        del inv
    return True


def unpack(ids, values, n):
    x = [0.0] * n
    for i in range(len(ids)):
        j = ids[i]
        if j < n:
            x[j] = values[i]
        elif j >= n + len(ids) and values[i] > EPS:
            raise ArithmeticError()
    return x


def valid(x, rows):
    for v in x:
        if not finite(v) or v < 0:
            return False
    for row in rows:
        a = dot(x, row)
        delta = a - row[-1]
        tol = CHECK * max(1.0, abs(a), abs(row[-1]))
        if (row[-2] <= 0 and delta > tol) or (row[-2] >= 0 and delta < -tol):
            return False
    return True


def solve(c, rows, limit=300):
    n = len(c)
    if not n or not isinstance(limit, int) or limit < 0:
        raise ValueError("size")
    for row in rows:
        if len(row) != n + 2 or row[n] not in (-1, 0, 1):
            raise ValueError("row")
        for v in row:
            if not finite(v):
                raise ValueError("number")
    scale = 0.0
    for v in c:
        if not finite(v):
            raise ValueError("number")
        scale = max(scale, abs(v))
    try:
        work = [scaled(row) for row in rows]
        ids = initial(work, n)
        budget = [limit]
        status = phase_one(work, c, ids, budget)
        if status != "OPT":
            return status, [], None
        if not cleanup(work, n, ids, budget):
            return "LIMIT", [], None
        objective = c
        if scale:
            objective = [v / scale for v in c]
            for j in range(n):
                if c[j] and abs(objective[j]) <= EPS:
                    raise ArithmeticError()
        status, values = optimize(work, objective, ids, budget, 2)
        if status != "OPT":
            return status, [], None
        x = unpack(ids, values, n)
        if valid(x, rows):
            return "OPT", x, dot(c, x)
    except ArithmeticError:
        pass
    return "NUMERIC", [], None


def render(result, write):
    status, x, z = result
    if status != "OPT":
        write(status)
        return
    for i in range(len(x)):
        write("x{}={:.10g}".format(i + 1, x[i]))
    write("z*={:.10g}".format(z))


def run(read=input, write=print):
    try:
        c, rows = read_model(read)
        render(solve(c, rows), write)
    except (ValueError, EOFError, StopIteration, OverflowError):
        write("INVALID")
    except MemoryError:
        write("MEMORY")


if __name__ == "__main__":
    run()
