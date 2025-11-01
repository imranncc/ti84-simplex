"""Desktop precision checks. Witnesses are supplied independently."""
import certificate as proof
import simplex


def cases():
    yield "ray", [1,-.9999999999], [[1,-1,-1,0]], "UNBD", ([0,0],[1,1])
    yield "bound", [1], [[1,-1,-1e-12]], "INF", [1]
    yield "pair", [1], [[1,0,1],[1,0,1.0000000001]], "INF", [1,-1]


def audit():
    for name, c, rows, expected, witness in cases():
        status = simplex.solve(c, rows)[0]
        if expected == "UNBD":
            proved = proof.ray(c, rows, *witness) is not None
        else:
            proved = proof.contradiction(len(c), rows, witness)
        if status != "NUMERIC" or not proved:
            raise RuntimeError(name)
        yield name, status, expected


if __name__ == "__main__":
    for row in audit():
        print(*row)
