"""Local evaluation on derived fibers. Run with python -m thetatwist.crossings."""

from itertools import combinations
from fractions import Fraction

from .core import _matrix_rank

PAIRS = tuple(combinations(range(4), 2))
FRAME = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))


def _multiply(a, b):
    return tuple(
        tuple(sum(x * y for x, y in zip(row, column, strict=True))
              for column in zip(*b, strict=True))
        for row in a
    )


def _flatten(matrix):
    return tuple(v for row in matrix for v in row)


def differentials(coords, separated):
    """Evaluate the two linear differentials (outer, inner) at a tangent vector."""
    x, y, z, w = coords
    if separated:
        # Cancel the diagonal unit in the two branch Koszul complexes.
        return ((x, y, -z, -w),), ((-y, 0), (x, 0), (0, -w), (0, z))
    # Tensor the two ideal resolutions. Columns are u tensor I and I tensor v.
    return (
        ((-y, 0, -w, 0), (0, -y, z, 0), (x, 0, 0, -w), (0, x, 0, z)),
        ((-w,), (z,), (y,), (-x,)),
    )


def local_rows(conormals=FRAME, *, separated=False):
    """Rows on bivectors in the fixed ambient basis, ordered 12,13,14,23,24,34."""
    if len(conormals) != 4 or any(len(r) != 4 for r in conormals):
        raise ValueError("need four conormals in dimension four")
    if rank(conormals) != 4:
        raise ValueError("the crossing must be transverse")
    jets = [differentials(v, separated) for v in zip(*conormals, strict=True)]
    columns = []
    for i, j in PAIRS:
        # d_outer*d_inner = 0 identically. Thus reversed products have
        # opposite signs and this product equals half the alternating sum.
        forward = _flatten(_multiply(jets[i][0], jets[j][1]))
        reverse = _flatten(_multiply(jets[j][0], jets[i][1]))
        if forward != tuple(-v for v in reverse):
            raise ArithmeticError("the first jets do not anticommute")
        columns.append(forward)
    return tuple(zip(*columns, strict=True))


def rank(rows):
    return _matrix_rank(tuple(tuple(map(Fraction, row)) for row in rows))


def shifted_frame():
    """A conormal specialization in the incidence proof, not a theta sample."""
    a, b, c, e = FRAME
    return b, tuple(x+y for x, y in zip(a, c)), e, tuple(x+2*y for x, y in zip(a, c))


if __name__ == "__main__":
    first = local_rows()
    print("Unseparated crossing:", rank(first))
    print("Separated crossing:", rank(local_rows(separated=True)))
    for separated in (False, True):
        second = local_rows(shifted_frame(), separated=separated)
        print(f"Joint rank at the specialization ({separated=}):", rank(first + second))
