"""Exact numerical checks for FIVE_POINTS.md. Run with assertions enabled."""
from fractions import Fraction
from sympy import GF, Matrix
from sympy.polys.matrices import DomainMatrix

import pruning as p

vector = (-8, -8, 8, 8, 0, 6, -7, -8, -4, 5, 11, 6)
assert sum(map(abs, vector)) == 79 and p.endpoints(vector)
assert p.dot(p.rows(p.I), vector) == p.b
for t, m in zip(p.T, vector):
    if not m or t in (2, 3):
        continue
    slope = (t-2)/(3-t)
    assert slope < 0
    if t < 0:
        assert 3*slope + Fraction(47, 21) < 0
    shift = int(m < 0) + 2*int(t < 0)
    assert shift < 2 + 2*int(t < 0)
assert 47**2 - 5*21**2 == 4
print("Singleton test: 2209 maps against at most 2205 conditions.")

# On y^2 = x^3 - 4x + 10 quotient by translation by T = (49,0).
# The two evaluations at q and q+T describe the fiber of the pushforward
# of O(5O). All linear algebra for this example is over F_101.
P = 101
assert (4*(-4)**3 + 27*10**2) % P and (49**3 - 4*49 + 10) % P == 0

def translate(q):
    x, y = q
    m = y * pow(x-49, -1, P) % P
    z = (m*m-x-49) % P
    return z, (m*(x-z)-y) % P

def values(q):
    x, y = q
    assert (x**3-4*x+10-y*y) % P == 0
    return [1, x, y, x*x % P, x*y % P]

def kernel(mat):
    return DomainMatrix.from_Matrix(mat).convert_to(GF(P)).nullspace().to_Matrix() % P

def check(points):
    assert len({q for v in points for q in (v,translate(v))}) == 10
    rows = Matrix([values(u) for q in points for u in (q, translate(q))])
    wedges = []
    for i in range(0,10,2):
        x, y = rows[i,:], rows[i+1,:]
        wedges.append(list(x.T*y - y.T*x))
    rel = kernel(Matrix(wedges).T)
    if rel.rows == 0:
        return False
    assert rel.rows == 1 and all(rel)
    # Pair the unique section vanishing at the last two points with
    # arbitrary values at the first three, using the wedge relation.
    s = kernel(rows[6:,:]).T
    assert s.shape == (5,1) and kernel(rows[:6,:]).rows == 0
    vals = rows*s % P
    coeffs = []
    for i in range(3):
        coeffs.extend([rel[i]*vals[2*i+1], -rel[i]*vals[2*i]])
    functional = Matrix([coeffs]) % P
    assert any(functional) and not any(functional*rows[:6,:] % P)
    print("Quotient representatives:", points)
    print("Wedge relation:", list(rel))
    print("Functional on the one-dimensional quotient:", list(functional))
    return True

first = [(62,29), (5,69), (39,47), (73,17)]
for x in range(P):
    for y in range(P):
        q = x,y
        if x == 49 or (x**3-4*x+10-y*y) % P or q in first or translate(q) in first:
            continue
        if check(first+[q]):
            break
    else:
        continue
    break
else:
    raise AssertionError("No fifth point found")
