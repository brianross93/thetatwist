"""Exact finite checks for Rank 18 for Hochschild evaluation on cyclic theta complexes.

Run with python3 checks/partial_normalizations.py, Python 3.10 or later, no dependencies.
Local routines adapted from the Theta Twist project, copyright (c) 2026
Brian Ross (MIT, see LICENSE). The trace identity and geometric lifting
argument require the manuscript and are not machine-verified.
"""

from math import comb
from fractions import Fraction
from itertools import combinations


PAIRS = tuple(combinations(range(4), 2))


def multiply(left, right):
    assert len(left[0]) == len(right)
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*right)]
            for row in left]


def rank(matrix):
    """Gaussian elimination over the rationals."""
    rows = [list(map(Fraction, row)) for row in matrix]
    k = 0
    for j in range(len(rows[0])):
        pivot = next((i for i in range(k, len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[k], rows[pivot] = rows[pivot], rows[k]
        scale = rows[k][j]
        rows[k] = [x / scale for x in rows[k]]
        for i in range(k + 1, len(rows)):
            factor = rows[i][j]
            rows[i] = [x - factor * y for x, y in zip(rows[i], rows[k])]
        k += 1
    return k


def unseparated(a, b, c, e):
    """Return M, N in the ideal resolution of section 4, with M N = 0."""
    u, v = (-b, a), (-e, c)
    m = [[u[i] * (j == k) for k in range(2)] +
         [(i == k) * v[j] for k in range(2)]
         for i in range(2) for j in range(2)]
    return m, [[v[0]], [v[1]], [-u[0]], [-u[1]]]


def separated(a, b, c, e):
    """Return M, N in the minimal free model of the separated node."""
    return [[a, b, -c, -e]], [[-b, 0], [a, 0], [0, -e], [0, c]]


def local_matrix(model):
    # Linear differentials have derivatives given by their values on unit vectors.
    derivatives = [model(*(int(i == j) for j in range(4))) for i in range(4)]
    for m, n in derivatives:
        assert not any(map(any, multiply(m, n)))
    columns = []
    for i, j in PAIRS:
        mi, ni = derivatives[i]
        mj, nj = derivatives[j]
        ij = multiply(mi, nj)
        ji = multiply(mj, ni)
        assert ij == [[-x for x in row] for row in ji]
        columns.append([x for row in ij for x in row])
    return [list(row) for row in zip(*columns)]


def check_local():
    u = local_matrix(unseparated)
    s = local_matrix(separated)
    assert u == [[0, 0, 0, 0, 1, 0], [0, 0, 0, -1, 0, 0],
                 [0, 0, -1, 0, 0, 0], [0, 1, 0, 0, 0, 0]]
    assert s == [[-1, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 1]]
    assert rank(u) == 4 and rank(s) == 2
    # Stacking tests the same coordinate frame only. Actual frames vary by node.
    assert rank(u + s) == len(PAIRS)


def cycle(n):
    return [(i, (i + 1) % n) for i in range(n)]


def petersen():
    return cycle(5) + [(i, i + 5) for i in range(5)] + [
        (i + 5, 5 + (i + 2) % 5) for i in range(5)
    ]


def det(matrix):
    (a, b, c), (d, e, f), (g, h, i) = matrix
    return a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g)


def block(v):
    a, b, c, d, e = v
    return [[a, 2*b, -c], [b, 2*c, -d], [-c, -2*d, e]]


def graph_data(input_edges):
    edges = [frozenset(e) for e in input_edges]
    assert all(len(e) == 2 for e in edges) and len(set(edges)) == len(edges)
    # Inclusion-exclusion coefficients of the union in u = 1 - exp(-x).
    # Any contributing set of >= 5 edges would contain a 4-edge subset
    # already meeting on at most four vertices.
    coefficients = [0]*5
    for size in range(1, 5):
        for group in combinations(edges, size):
            j = len(frozenset.union(*group))
            if j > 4:
                continue
            assert j > size, "cycle on at most four vertices"
            coefficients[j] += (-1)**(size+1)
    g = sum(len(a | b) == 4 and sum(e <= (a | b) for e in edges) == 2
            for a, b in combinations(edges, 2))
    hs = [sum(bool(a & b) for b in edges) - 1 for a in edges]
    E = len(edges)
    mean = Fraction(sum(hs), E)
    var = sum((h - mean)**2 for h in hs) / E
    star = 16*g + E*(mean**2/2 - 4*var)
    return E, g, coefficients, star


def character(coefficients, k):
    # j! times the coefficient of x^j in exp(kx)(1 - ch(O_Z)).
    return [k**j - sum(c * (-1)**i * comb(b, i) * (k-i)**j
                        for b, c in enumerate(coefficients) for i in range(b+1))
            for j in range(5)]


def check_graph(name, edges, expected):
    E, g, coefficients, star = graph_data(edges)
    N = 24*g
    assert (N, star, 16*g - star) == expected
    at_drop = None
    for k in (0, 3):
        base = character(coefficients, k)
        for m in range(N + 1):
            v = base.copy()
            v[4] -= m
            M = block(v)
            assert det(M) == 4*E*(m-star)
            assert M[0][0]*M[1][1] - M[0][1]*M[1][0] == -4*E
            assert rank(M) == (2 if m == star else 3)
            if m == star and k == 3:
                at_drop = v
                if name.startswith("C"):
                    d = 2*E - 9
                    assert star == (d+9)*(2*d-1)
                    assert v == [1, 3, -d, -3*d, d*d]
                    assert multiply(M, [[-d], [0], [1]]) == [[0], [0], [0]]
    print(f"{name:10} {E:3} {g:3} {N:5} {str(star):>6} {str(16*g-star):>9}")
    return at_drop, 2*(N+1)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are enabled")
    check_local()
    print("Both local action matrices verified.")
    stars = [(0, 1), (0, 2), (0, 3), (4, 5), (4, 6), (4, 7)]
    examples = [
        ("C6", cycle(6), (72, 60, -12)),
        ("C9", cycle(9), (432, 306, -18)),
        ("C12", cycle(12), (1008, 696, -24)),
        ("2K1,3", stars, (216, 156, -12)),
        ("Petersen", petersen(), (360, 360, -120))
    ]
    print("Graph        E   g     N     m*    16g-m*")
    records = [check_graph(*example) for example in examples]
    assert records[0][0] == records[3][0] == [1, 3, -3, -9, 9]
    print("C6 and 2K1,3 agree at k=3, d=3.")
    print(sum(count for _, count in records), "exact Hodge block checks passed.")


if __name__ == "__main__":
    main()
