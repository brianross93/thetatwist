from fractions import Fraction as Q
import pruning as p
sols = sorted(p.search(12))
assert len(set(sols)) == len(sols)
assert sols == sorted(p.search(12, alternate=True))
passed = []
for m in sols:
    groups = p.components(m)
    assert p.endpoints(m) == all(p.compatible(m, g) for g in groups)
    if p.endpoints(m):
        passed.append(m)
def covered(m):
    return m[7] < 0 and 0 <= m[9] <= 4
expected = {8:(108,0,0), 9:(208,3,0), 10:(356,6,0), 11:(638,10,3), 12:(1151,19,12)}
print("bound | exact | graph | outside lemma")
for n in range(8, 13):
    count = lambda xs: sum(max(map(abs, m)) <= n for m in xs)
    record = count(sols), count(passed), count(m for m in passed if not covered(m))
    assert record == expected[n]
    print(n, *record)
six = sorted((sum(map(abs,m)), -m[7], m[9]) for m in passed
             if max(map(abs,m)) <= 10)
assert six == [(43,7,2),(47,8,3),(55,4,1),(61,5,2),(67,6,3),(73,7,4)]
for m in passed:
    if max(map(abs, m)) <= 11 and not covered(m):
        print(sum(map(abs,m)),m)

def rd(t):
    z = -3/t
    r,d = t.denominator,t.numerator
    u,v = z.denominator,z.numerator
    return (3*r-d,d-2*r),(-u-v,3*u+2*v)
assert p.dot(p.rows(p.I), (0,0,0,0,0,14,-7,0,-4,-3,3,6)) == p.b
assert p.dot(p.rows(p.I), (-1,-1,1,1,0,-1,0,-1,0,1,1,0)) == (0,)*5
assert rd(Q(2)) == ((1,0),(1,0))
assert rd(Q(3)) == ((0,1),(0,1))
for t in p.T:
    if t in (2,3):
        continue
    (r,d),(u,v) = rd(t)
    assert r > 0 and (u < 0) == (t < 0)
    l = (t-2)/(3-t)
    assert Q(d,r) == l < 0 and Q(v,u) == 3*l
    if t < 0:
        assert 3*l < -2
    for j in range(3):
        for k in range(3):
            neg = 2 + int(3*l+j < 0) + int(3*l+k < 0)
            assert neg > 1 + 2*int(t<0)
assert Q(9**2+3,12**2) == Q(7,12)
assert rd(Q(-3)) == ((6,-5),(-2,5))
assert 5**2 * abs(3*2-5) * abs(2*2-5) == 25
print("Verified the counts, slopes, twist bounds and row dimension.")
