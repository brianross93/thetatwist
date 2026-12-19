"""Theta Twist | Exhaustive d=3 coefficient test for one finite family
18 December 2026. Research draft. Run with Python 3.10+, sympy and networkx.
The code checks arithmetic and a necessary condition, not geometric existence.

Scope
-----
On a product of four elliptic curves with point classes x_i and x=sum x_i,
take a bundle for each t in T with four slopes (t,t,z,z), z=-3/t. For a
reduced slope a/b use the direct image of a degree-a line by a degree-b
isogeny of elliptic curves, then take the external product. After passing to
a common cover each factor splits into lines of the same numerical class.
The character of one block is r exp(t(x1+x2)+z(x3+x4)), r=(den(t)den(z))^2.
Use |m| copies, all in shift zero for m>0, all in shift one for m<0.
There are no extra pairs with opposite shifts at the same t. Allow any order
and any tower of extension triangles on these factors. See the accompanying README.md for the twelve slopes and the
proposed geometric obstruction.

A feasible tower must have character 1+3x-3x^2/2-3x^3/2+9x^4/24 and
evaluation rank 12. Since tz=-3, the character constraint is exactly five
integer equations with right side (1,3,-3,3,-3). Each of the other eleven
square-free coefficients follows from these. We solve five columns and
match residuals of two groups of three and four variables modulo the pivot
determinant. This eliminates impossible choices before constructing full
vectors. A second choice of pivots cross-checks the result. No sampling is
needed. Congruences force m_(2/3)=2 modulo 3 and m_(3/5)=1 modulo 5 for
any bound with this dictionary. The weights on the five rows are (2,0,1,0,1)
and (0,0,4,0,4), respectively.

Why the graph is a valid rejection test
----------------------------------------
Draw i -> j if Ext^1(block_i,block_j) can be nonzero, with the shifts.
For distinct t none of the four differences vanish. Kunneth and the
elliptic line cohomology formula give the index by counting negative
differences in target minus source. An unshifted block points to shifted
blocks of opposite sign of t. A shifted block points to unshifted blocks
of the same sign of t with strictly larger t. Group identical t together
even when this overestimates connectivity.

For any triangle S -> F -> Q -> S[1] with Ext^1(S,Q)=0, each ambient
degree-two class killing F kills both S and Q. Naturality gives this by
injectivity of Ext^2(S,S) -> Ext^2(S,F) and Ext^2(Q,Q) -> Ext^2(F,Q).
A sink component of the graph can be placed at the bottom of the tower.
Every required adjacent interchange is possible because the intervening
extension splits (use the octahedral axiom). Ext^1 from this part to the
rest vanishes by the long exact sequences. Repeating the argument isolates
all strongly connected components, without assuming that the tower splits.

If F has the target character and rank 12, the entire 16-dimensional
kernel K of contraction on that character must kill F. This uses the
Hochschild evaluation and trace identity on abelian varieties, as in
https://arxiv.org/pdf/2509.23403v2#page=20 and https://arxiv.org/pdf/2011.10207 .
K must then kill each component character. For these diagonal slopes this
means that its signed five moments (r,a,c,e,f) satisfy a=e and c=f=-3r.
Indeed symmetric polarized directions demand equal linear coefficients
and equal coefficients on pairs. The mixed pairs are already -3r.
Conversely these equations also force the cubic and quartic coefficients
and give a linear combination of the two target exponentials.

There is a shorter check here. With slopes of both signs, the least t
on EACH side of zero must have negative multiplicity, the greatest t on
EACH side must have positive multiplicity. Otherwise a source or sink
singleton is forced. A single real slope has r*t^2 != -3r. In fact that
block forces evaluation rank at least 18. On each coordinate pair, the
two tests from K evaluate to multiples of l_i-l_j and l_i*l_j+3, where
l=(t,t,z,z). These cannot both vanish over the reals, and the six coordinate
pairs are independent. If the endpoint signs hold, the graph is strongly
connected. Every unshifted vertex reaches all shifted vertices of opposite
sign of t, and each shifted vertex reaches its own side's largest t.
If one side is absent there are only singleton components.

At bound 5 the six exact combinations all require m_(3/5)=1. The only
smaller positive t, 1/2, has m equal to zero or one, so the 3/5 block
has no incoming edge from any other t. This kills all six possibilities.

Passing the graph test only certifies that this particular rejection
argument has run out of information. The search counts multiplicity
vectors, not objects, extension classes, filtrations, or solutions.
"""
import itertools as it
from collections import defaultdict,Counter
from fractions import Fraction as Q
import sympy as sp
import networkx as nx

T = list(map(Q,"-3 -3/2 -2 -1 -1/2 1 1/2 2 2/3 3 3/2 3/5".split()))
M0=(-2,3,-2,5,-1,2,1,-1,-1,3,1,1)
b=(1,3,-3,3,-3)
def col(t):
    z=-3/t
    r=(t.denominator*z.denominator)**2
    a=[r*v for v in (1,t,t*t,z,z*z)]
    assert all(q.denominator==1 for q in a)
    return tuple(map(int,a))
C=list(map(col,T))
def dot(A,x):return tuple(sum(a*b for a,b in zip(row,x)) for row in A)
def rows(indices):return list(zip(*(C[i] for i in indices)))
I=list(range(len(T)))
def search(bound,alternate=False):
    # choose five independent columns as pivots
    piv=[0,4,6,8,11]
    left,right=[1,2,3],[5,7,9,10]
    if alternate:
        piv,left,right=[1,2,7,8,11],[0,5,10],[3,4,6,9]
    assert sorted(piv+left+right)==I
    B=sp.Matrix(rows(piv))
    D=abs(int(B.det()))
    adj=[list(map(int,row)) for row in (D*B.inv()).tolist()]
    def partial(ix):
        A=rows(ix)
        for x in it.product(range(-bound,bound+1),repeat=len(ix)):
            yield x,dot(adj,dot(A,x))
    target=dot(adj,b)
    buckets=defaultdict(list)
    for x,v in partial(left):
        buckets[tuple(t%D for t in v)].append((x,v))
    for y,u in partial(right):
        diff=tuple(a-c for a,c in zip(target,u))
        for x,v in buckets.get(tuple(t%D for t in diff),()):
            zz=tuple((a-c)//D for a,c in zip(diff,v))
            if max(map(abs,zz))>bound:continue
            a=dict(zip(piv+left+right,zz+x+y))
            ans=tuple(a[i] for i in I)
            assert dot(rows(I),ans)==b
            yield ans

def ext(i,j,m,k):
    # unshifted Ext exponent k+shift_j-shift_i. Distinct slopes only
    assert i!=j
    s,t=T[i],T[j]
    d=2*int(s>t)+2*int(-3/s>-3/t)
    if d!=k+int(m[j]<0)-int(m[i]<0):return 0
    val=C[i][0]*C[j][0]*(s-t)**2*(-3/s+3/t)**2
    assert val.denominator==1
    return int(val)

def components(m):
    g=nx.DiGraph()
    g.add_nodes_from(i for i in I if m[i])
    g.add_edges_from((i,j) for i,j in it.permutations(list(g),2) if ext(i,j,m,1))
    return list(nx.strongly_connected_components(g))

def compatible(m,S):
    r,a,c,e,f=dot(rows(S),[m[i] for i in S])
    return a==e and c==f==-3*r

def endpoints(m):
    for side in (1,-1):
        a=sorted((t,z) for t,z in zip(T,m) if side*t>0 and z)
        if not a or a[0][1]>=0 or a[-1][1]<=0:return False
    return True

def verify():
    for mod,weights,j in [(3,(2,0,1,0,1),8),(5,(0,0,4,0,4),11)]:
        assert all(dot([weights],C[i])[0]%mod==(i==j) for i in I)
        print("t",T[j],"multiplicity mod",mod,"=",dot([weights],b)[0]%mod)
    sols=sorted(search(10))
    assert len(set(sols))==len(sols) and M0 in sols
    assert sorted(search(10,alternate=True))==sols
    ok=[]
    for m in sols:
        for k in range(5):
            for ix in it.combinations(range(4),k):
                v=sum(n*c[0]*sp.prod((t,t,-3/t,-3/t)[i] for i in ix)
                      for n,c,t in zip(m,C,T))
                assert v==[1,3,-3,-9,9][k]
        scc=components(m)
        valid=all(compatible(m,S) for S in scc)
        assert valid==endpoints(m)==(len(scc)==1)
        if valid: ok.append(m)
    print("bound | raw | exact character | graph survivors")
    for limit in range(5,11):
        count=lambda group:sum(max(map(abs,m))<=limit for m in group)
        print(limit,(2*limit+1)**12,count(sols),count(ok))
    assert all(m[11]==1 and m[6] in (0,1) for m in sols if max(map(abs,m))<=5)
    print("slope order:",' '.join(map(str,T)))
    print("survivors ordered by total number of factors:")
    for m in sorted(ok,key=lambda m:sum(map(abs,m))):
        print(sum(map(abs,m)),m)
    print("row domains in survivors:")
    for t,values in zip(T,zip(*ok)):
        print(t,sorted(set(values)))
if __name__=="__main__":verify()
