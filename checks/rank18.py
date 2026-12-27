"""Exact finite checks for notes/Rank-18-Obstruction.md.

Run with python3 checks/rank18.py. The geometric deductions use the
projector identity and polarized lifts in the note.
"""

import json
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
    """Return M, N in the ideal resolution of section 3, with M N = 0."""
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


def certificate(d):
    if d < 3 or d % 2 == 0:
        raise ValueError("d must be odd and at least 3")
    n = (d + 9) // 2
    groups = [(i, j) for i, j in combinations(range(n), 2)
              if min(j - i, n - (j - i)) >= 3]
    g = len(groups)
    assert g == n * (n - 5) // 2
    supports = {frozenset((i, (i + 1) % n, j, (j + 1) % n)) for i, j in groups}
    assert len(supports) == g
    total = 24 * g
    r = (d + 9) * (2 * d - 1)
    remaining = total - r
    assert total == (d + 9) * (3 * d - 3)
    assert remaining == (d + 9) * (d - 2) > 0

    block = [[1, 6, d], [3, -2 * d, 3 * d], [d, 6 * d, d * d]]
    assert rank(block) == 2
    assert multiply(block, [[-d], [0], [1]]) == [[0], [0], [0]]
    bivectors = len(PAIRS)
    domain = 2 * bivectors + 4**2
    hodge_rank = bivectors * rank(block)

    # Section 4 gives a scalar operator for each group. Its trace fixes the scalar.
    scalar, remainder = divmod(24 * 2, bivectors)
    assert remainder == 0 and scalar == 8
    residual = remaining - scalar * g
    assert residual == -(d + 9) != 0

    # Section 5 excludes all bivectors. Section 6 lifts the polarized kernel.
    lower = hodge_rank + bivectors
    polarized = 4**2 - bivectors
    upper = domain - polarized
    assert lower == upper
    return {
        "d": d, "n": n, "edge_pairs": g, "nodes": total,
        "separated": r, "unseparated": remaining,
        "Hodge_block": block, "Hodge_rank": hodge_rank,
        "Hodge_kernel_dimension": domain - hodge_rank,
        "projector_sum_coefficient": scalar * g,
        "combined_local_kernel_coefficient": residual,
        "rank_derived_from_projector_lemma_and_polarized_lift": lower,
        "geometric_kernel_dimension": domain - lower,
        "defect": lower - hodge_rank,
    }


def main():
    u = local_matrix(unseparated)
    s = local_matrix(separated)
    assert u == [[0, 0, 0, 0, 1, 0], [0, 0, 0, -1, 0, 0],
                 [0, 0, -1, 0, 0, 0], [0, 1, 0, 0, 0, 0]]
    assert s == [[-1, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 1]]
    assert rank(u) == 4 and rank(s) == 2
    # Stacking tests the same coordinate frame only. Actual frames vary by node.
    assert rank(u + s) == len(PAIRS)
    print(json.dumps({
        "basis": [f"{i + 1}{j + 1}" for i, j in PAIRS],
        "unseparated_local_matrix": u,
        "separated_local_matrix": s,
        "cases": [certificate(3), certificate(15)],
        "scope": "Geometric ranks and defects use the arguments in sections 4–6.",
    }, indent=2))


if __name__ == "__main__":
    main()
