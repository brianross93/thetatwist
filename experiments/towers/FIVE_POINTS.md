# Five point factors in the 79-factor tower

Research draft | 18 December 2026 | AI-assisted, pending external review

Use the notation and transformed objects of the [tower calculation](README.md). The vector under study is

$$
 (-8,-8,8,8,0,6,-7,-8,-4,5,11,6).
$$

There are eight shifted flat lines $A_i=L_i[1]$ and five point factors $B_j$. Write $Y=X_1\times X_2$ for the horizontal surface, $Z=X_3\times X_4$ for the vertical one. In this note a horizontal character means the restriction of a flat line to $Y$.

**Results proposed here.** The 25-dimensional twisted row really can occur. We construct all its values as the attachments vary. In this construction the next map in the trace calculation is zero. We also exclude two classes of towers from rank twelve. One exclusion works in arbitrary order if any horizontal character among the eight occurs just once. The other works for arbitrary repetitions if the five points can be put in a consecutive block. The case of repeated characters with interleaved point factors is open.

## 1. Two exclusions with the same numerical margin

Pull back the transformed tower by the identity on $Y$ and degree-21 isogenies on both vertical curves. On the covering vertical surface choose an external product $M$ of lines of degree 47 each. Its space of sections has dimension $47^2=2209$, while the five point factors pull back to total length $5\cdot21^2=2205$.

If evaluation rank downstairs is twelve, the horizontal class $\alpha$ of Section 3 of the tower calculation kills $F$. It must still kill the pullback. Indeed its scalar and horizontal translation actions pull back by functoriality of the Atiyah class under an etale map, with horizontal fields unchanged. We do not assume the full rank is preserved under pullback. Suppress pullback symbols below.

For each occupied negative $t$, $3\lambda\le-9/4$ because $t=-1/2$ is absent. In particular

$$
 21\cdot3\lambda+47\le -1/4.
$$

Thus the twisted remaining rows $R_j[d_j]\otimes M$ for negative $t$ have all four slopes negative. For positive $t$ other than 2 and 3 the two horizontal slopes are negative and $d_j\le1$. The vanishing used in the tower calculation holds both with and without $M$. Pullback preserves elliptic semistability here, for instance by passing to a common isogeny splitting the bundles into lines of equal degree.

### 1.1 A horizontal character occurring once

Suppose $L_i|_Y=P$ occurs once. Take the test object $T=(P\boxtimes M^{-1})[1]$. Then

$$
 \operatorname{Hom}(T,A_i)\ \xrightarrow{\ \alpha\ }\ \operatorname{Ext}^2(T,A_i)
$$

is an isomorphism between spaces of dimension 2209. Indeed the vertical sections are tensored with the map from $H^0(Y,\mathcal O)$ to $H^2(Y,\mathcal O)$ given by the nonzero scalar multiple of $y_1y_2$ on a flat line. The horizontal translation parts vanish on the line. All other $A$ grades are orthogonal to $T$ by the nontrivial horizontal flat factor. Every remaining bundle row has $\operatorname{Ext}^1(T,R_j[d_j])=0$ by the preceding slope check. Each point grade costs at most 441 dimensions of $\operatorname{Ext}^1$.

Let $F_{<i}$ and $F_{>i}$ denote the tower below $i$ and the quotient above $i$. Set $G=F/F_{<i}$ in the sense of a cone. From the triangle $A_i\to G\to F_{>i}$, at most $\dim\operatorname{Ext}^1(T,F_{>i})$ dimensions in $\operatorname{Ext}^2(T,A_i)$ die in $\operatorname{Ext}^2(T,G)$. From $F_{<i}\to F\to G$, requiring a map $T\to A_i\to G$ to lift to $F$ costs at most $\dim\operatorname{Ext}^1(T,F_{<i})$ conditions. The two bounds sum to at most 2205 by the long exact sequences. Hence at least four independent images under $\alpha$ survive in $G$ from maps lifting to $F$. This contradicts naturality if $\alpha_F=0$.

It follows that the only remaining multiplicity partitions for the horizontal characters are $(8),(6,2),(5,3),(4,4),(4,2,2),(3,3,2),(2,2,2,2)$. Equal characters introduce additional degree-one terms in this argument. The dimension count alone does not eliminate those partitions.

### 1.2 When all points can be grouped

Suppose the five point factors are consecutive, possibly after valid interchanges of adjacent split extensions. Their combined pullback is a finite length sheaf $B$ of length 2205. It need not be reduced or split. We claim a nonzero section of $M$ pulled back from the vertical surface annihilates $B$.

In fact the scheme cut out by the annihilator of the vertical pushforward of $B$ has length at most 2205. At each support point its ring is the unital algebra of the two commuting local parameter matrices on a vector space of dimension equal to the local length. By [Gerstenhaber's dimension bound](https://arxiv.org/abs/1603.08413), this algebra has dimension at most that length. One quick proof fixes the first matrix in Jordan form. Its centralizer contains a cyclic matrix, obtained by assigning a different eigenvalue to each Jordan block while retaining the nilpotent parts. Add a generic scalar multiple of this cyclic matrix to the second matrix. The result is cyclic by openness, and both matrices now lie in its polynomial algebra. The dimension bound specializes back by vanishing of minors of collections of monomials.

Consequently some nonzero section of $M$ vanishes on this annihilator scheme. Let $D$ be its pulled-back divisor. Use the entire block $B$ in one step of Sections 4 and 5 of the tower calculation. The map $E\to B$ factors through $E|_D$, and the resulting row $\operatorname{Cone}(E|_D\to B)$ is killed by that section. There is only one marker. The disjoint sets of indices in the cochain argument require at most one twist by $D$, which the slope check allows. The complement contains a horizontal fiber. The same nonzero trace contradiction follows.

## 2. Reaching the twisted row over the complex numbers

Return to the original transformed product without the cover. Choose identical vertical curves $Z=C\times C$, a stable rank-two degree-five bundle $V$ on $C$, and five distinct points $p_i$ with $\det V\simeq\mathcal O_C(\sum_i p_i)$. Such points can be chosen by a general section of the determinant. Put $J=p_1+p_2+p_3$, $K=p_4+p_5$ and $D=J\times C+C\times K$, also denoting its pullback by $D$. Use the diagonal set $W=\{(p_i,p_i)\}\subset Z$. Let $U=V\boxtimes V$.

Take the flat line $L=\mathcal O_X$ and the $t=-3$ row $R=H\boxtimes U^\vee$, where $H$ is an external product of stable bundles of rank six and degree $-5$ on the horizontal curves. These choices are allowed by the elliptic equivalences in the tower calculation. In particular the inverse on a vertical factor takes the signed pair $(-2,5)$ to $(1,1)$ and on a horizontal factor takes $(6,-5)$ to $(1,-3)$. The two vertical shifts combine to give the required shift of the transformed row. We have

$$
 H^3(X,R(D))=
 H^2(Y,H)\otimes H^1(Z,U^\vee(D)),\qquad
 \dim H^2(Y,H)=25,\quad \dim H^1(Z,U^\vee(D))=1.
$$

### 2.1 A relation supported at the five points

Use a nonvanishing holomorphic differential on $C$ to regard sections of $\det V$ as meromorphic differentials with at worst simple poles on $J+K$. At $p_i$ let $\rho_i$ be the resulting nonzero residue functional on the determinant fiber. The functional

$$
 \ell((u_i\otimes v_i)_i)=\sum_i \rho_i(u_i\wedge v_i)
$$

on the fibers $U|_W$ kills the image of $H^0(Z,U)$ by the residue theorem applied to the wedge of any two global sections. Since $H^1(Z,U)=0$, this defines a functional on $H^1(Z,I_W U)$.

Its restriction along the natural map

$$
 H^1(Z,U(-D))\longrightarrow H^1(Z,I_W U)
$$

is nonzero. To see this, identify the source with $H^1(C,V(-J))\otimes H^0(C,V(-K))$. Both factors have dimension one by stability and their degrees $-1,1$. Represent the first by values $u_i$ on $J$ modulo evaluations of sections of $V$. Choose a nonzero section $w$ of $V(-K)$. It has no zeros as a section of that bundle, since a zero would give a line subbundle of degree at least one in a stable bundle of slope $1/2$.

By naturality of the boundary maps the image is represented by $u_i\otimes w(p_i)$ for $i\le3$ and zero for $i>3$, viewing $w$ in $V$. Explicitly, tensor the sequence for $J$ in the first factor by $V(-K)$ in the second and map to the evaluation sequence for $W$. The resulting functional $\sum_{i\le3}\rho_i(u_i\wedge w(p_i))$ vanishes on global evaluations and is nonzero on arbitrary values. This proves the assertion.

### 2.2 Realizing the relation by actual attachments

Fix $u\in H^2(Y,H)$. Choose horizontal points $q_i$ and set $P_i=(q_i,p_i,p_i)$, $B=\bigoplus_i k_{P_i}$. Write $\ell_i$ for the individual tensor functionals defining $\ell$. Choose a map $e:B\to R[4]$ whose five components under Serre duality act on the evaluations of sections of $H^\vee\boxtimes U$ as $u\otimes\ell_i$. Here $u$ is a functional on $H^0(Y,H^\vee)$ using the trivial canonical bundle. Such choices exist because evaluation of $H^0(Y,H^\vee)$ at each $q_i$ is injective. Indeed each horizontal dual factor has slope $5/6<1$, so twisting down by a point leaves no sections. Extend the functional on that subspace to the whole fiber.

Form the triangle

$$
 R[3]\longrightarrow T'\longrightarrow B\xrightarrow{e}R[4].
$$

The composite $\mathcal O_X\to B\to R[4]$ vanishes by the residue relation. Thus evaluation lifts to $f:\mathcal O_X\to T'$. The lift is unique since $H^3(X,R)=0$. Precomposing with $\mathcal O_X(-D)\to\mathcal O_X$ kills the point component. The resulting map factors uniquely through $R[3]$, giving an element of $H^3(X,R(D))$.

For precision, the triangle of the ideal of the five $P_i$ identifies the lift with a map $I_{\{P_i\}}\to R[3]$ whose boundary is $e$, up to the uniform cone sign. This follows by mapping $I_{\{P_i\}}\to\mathcal O_X\to B$ to the displayed triangle with the identity on $B$. Under Serre duality this ideal map is the functional induced by $e$ on the cokernel of evaluation of $R^\vee$. Precomposing by $\mathcal O_X(-D)$ dualizes to restricting that functional along

$$
 H^1(X,R^\vee(-D))\to H^1(X,R^\vee I_{Y\times W})
 \to H^1(X,R^\vee I_{\{P_i\}}).
$$

By Kunneth and Section 2.1 its value is $u$ times a fixed nonzero functional on a one-dimensional space. Varying the attachments through $u$ therefore realizes the entire 25-dimensional row. This conclusion varies the tower. It does not assert that a fixed tower has 25 independent homotopies.

### 2.3 Why the example still fails

The shifted map $f[1]:L[1]\to T'[1]$ has the type required of a component of $h$. But $\operatorname{Hom}(T',L[2])=0$. Indeed $\operatorname{Hom}(R[3],L[2])=0$ by degree and $\operatorname{Ext}^2(B,L)=0$ by codimension four. The map back that would make the composite contribute to the trace is therefore zero in this example. The other grades of the 79-vector can be added as split summands. This produces towers with the required character, but cannot solve the lifting problem.

The remaining question is whether a tower with repeated horizontal characters and interleaved points can couple a nonzero row to a nonzero return map and satisfy the full Hochschild condition.

## Reproduction

Run `python experiments/towers/check79.py` from the repository root after installing the [search dependencies](README.md#reproduce-the-finite-checks). The script verifies the slope inequalities and counts. It also gives an independent finite-field example of the linear algebra in Section 2.1 using the two evaluations on each fiber of a degree-two quotient of an elliptic curve over the field with 101 elements. It checks a wedge relation and a nonzero induced functional on the quotient. The complex argument above is independent of that example.
