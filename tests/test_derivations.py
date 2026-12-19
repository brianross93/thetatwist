import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

from thetatwist.core import (
    derive_twist, koszul_character, presentation_character, printed_parameters,
    secant_character, twist, write_results,
)
from thetatwist.crossings import (
    FRAME, PAIRS, _multiply, differentials, local_rows, rank, shifted_frame,
)


class DerivationTests(unittest.TestCase):
    def test_finite_difference_expansion(self):
        for d in range(3, 202, 2):
            n, r = printed_parameters(d)
            self.assertEqual(derive_twist(n, r), 3)
            self.assertEqual(derive_twist(n, 0), 3)
            for t in (-3, 0, 1, 3, 7):
                c = koszul_character(n, r, t)
                self.assertEqual(c, presentation_character(n, r, t))
                self.assertEqual(6*c[3] - 2*c[1]*c[2], 4*n*(3-t))
                self.assertEqual(c == secant_character(d, t), t == 3)
            # The cubic test alone cannot certify the fourth coefficient.
            self.assertNotEqual(koszul_character(n, r+1, 3), secant_character(d, 3))

    def test_twist_equivariance(self):
        def block(c):
            p, q, r, s, t = c
            return ((p, 2*q, -2*r), (q, 4*r, -6*s), (-2*r, -12*s, 24*t))

        # Linear in the coefficients, degree at most four in a.
        for j in range(5):
            f = tuple(Fraction(k == j) for k in range(5))
            for a in range(-2, 3):
                left = ((1, 0, 0), (a, 1, 0), (-a*a, -2*a, 1))
                right = ((1, 2*a, -a*a), (0, 1, -a), (0, 0, 1))
                self.assertEqual(block(twist(f, a)), _multiply(_multiply(left, block(f)), right))

    def test_reproduce_committed_files(self):
        expected = Path(__file__).resolve().parents[1] / "results"
        with tempfile.TemporaryDirectory() as target:
            for path in write_results(target).values():
                self.assertEqual(path.read_bytes(), (expected / path.name).read_bytes())


class CrossingTests(unittest.TestCase):
    def test_linear_complexes(self):
        # Basis vectors and pair sums determine each quadratic entry.
        samples = list(FRAME) + [tuple(x+y for x, y in zip(FRAME[i], FRAME[j]))
                                 for i, j in PAIRS]
        for separated in (False, True):
            for v in samples:
                product = _multiply(*differentials(v, separated))
                self.assertTrue(all(x == 0 for row in product for x in row))

    def test_fiber_vectors(self):
        pi = ((1,), (2,), (3,), (4,), (5,), (6,))
        self.assertEqual(_multiply(local_rows(), pi), ((5,), (-4,), (-3,), (2,)))
        self.assertEqual(_multiply(local_rows(separated=True), pi), ((-1,), (6,)))
        self.assertEqual(rank(local_rows()), 4)
        self.assertEqual(rank(local_rows(separated=True)), 2)

    def test_incidence_minors(self):
        # Each determinant needs its own witness on the auxiliary incidence.
        a, b, c, e = FRAME
        first = local_rows()
        for frame, separated in (((b, a, e, c), True), ((b, c, e, a), False)):
            second = local_rows(frame, separated=separated)
            self.assertEqual(rank(first + second), 6)
            # At this repeated-translate specialization only one test works.
            self.assertEqual(rank(first + local_rows(frame, separated=not separated)), 4)

    def test_two_points(self):
        first = local_rows()
        for separated in (True, False):
            second = local_rows(shifted_frame(), separated=separated)
            self.assertEqual(rank(first + second), 6)
        # Repeated rows cannot establish independence across points.
        self.assertEqual(rank(first + first), 4)
        with self.assertRaises(ValueError):
            local_rows((FRAME[0],) * 4)
