# A proposed obstruction for the six remaining towers at d = 3

Theta Twist | Research draft | 18 December 2026

**Claim for review.** In the twelve-slope family below, no tower with the target character and multiplicities of absolute value at most ten has Hochschild evaluation rank twelve. The exact finite search reduces the problem to six vectors. The geometric argument below would exclude all six, regardless of the order of the factors and their extension classes. This AI-assisted argument awaits external review. The scripts verify only the arithmetic and graph tests.

This concerns one family on products of elliptic curves. It does not decide whether the character has other realizations of rank twelve or settle [Markman's Question 11.4](https://arxiv.org/pdf/2509.23403v2#page=20). In particular, allowing pairs in opposite shifts at the same slope changes the search.

## 1. The test family

Write $X=\prod_{i=1}^4 X_i$ for a product of complex elliptic curves, $x_i$ for the point class from factor $i$, and $x=\sum x_i$. The target for $s=\sqrt{-3}$ and $c=(1-s)/2$ is

$$
 C= c e^{sx}+\bar c e^{-sx}
 =1+3x-3x^2/2-3x^3/2+9x^4/24.
$$

Use the following ordered set of slopes.

$$
 T=(-3,-3/2,-2,-1,-1/2,1,1/2,2,2/3,3,3/2,3/5).
$$

For a reduced slope $p/q$, $q>0$, take a stable elliptic bundle of rank $q$ and degree $p$. Each block is an external product of four such bundles with slopes $(t,t,z,z)$, $z=-3/t$. A vector $m$ specifies $|m_t|$ copies in shift $\sigma_t=0$ for positive multiplicity and $1$ for negative multiplicity. The actual bundles may vary between copies. A tower is a sequence of triangles $F_{i-1}\to F_i\to D_i\to F_{i-1}[1]$, from $F_0=0$ to $F_N=F$, with those shifted factors $D_i$ in any order.

The desired rank is that of $\mathrm{ev}_F:HH^2(X)\to\mathrm{Ext}^2(F,F)$. The trace identity identifies the composite with semiregularity with contraction on the character. See [Markman, Lemma 11.3 and the preceding discussion](https://arxiv.org/pdf/2509.23403v2#page=20), [Huang](https://arxiv.org/pdf/2011.10207) and [Calaque, Rossi and Van den Bergh, Theorem 1.4](https://arxiv.org/pdf/0904.4890#page=7). The Todd class is one. We use the degree-zero form component of semiregularity, the ordinary derived trace to $H^2(\mathcal O)$, as well as the full identity.

## 2. What the enumeration establishes

The character equations sum the columns $r(1,t,t^2,z,z^2)$ with weights $m_t$ to $(1,3,-3,3,-3)$, where $r=(\mathrm{den}(t)\mathrm{den}(z))^2$. The other coefficients follow from $tz=-3$. The [enumeration and graph argument](pruning.py) give 356 exact vectors at bound ten. Six pass the graph test.

For clarity, draw an arrow from one shifted slope to another when degree-one Ext can be nonzero. Between distinct slopes, cohomology occurs in the number of negative coordinate differences (target minus source), adjusted for the shifts. A sink component can be moved to the bottom of a tower by interchanging adjacent split extensions. For the resulting triangle $S\to F\to Q$, we have $\mathrm{Ext}^1(S,Q)=0$. Naturality and the two Hom sequences imply that a degree-two ambient class killing $F$ kills both $S$ and $Q$. Repeat on the components.

On either side of zero, the least occupied slope must be shifted and the greatest unshifted. Otherwise there is a singleton source or sink. With just one side present the graph is acyclic after grouping equal slopes. A singleton component cannot be killed by the whole target contraction kernel. For example the product of the two annihilators of the target exponentials in coordinates 1 and 2 tests $t^2+3$ on it, multiplied by a nonzero signed rank. Section 3 explains the analogous calculation in transformed coordinates. Thus the endpoint test is necessary for rank twelve.

| Number of factors | $a=-m_2$ | $b=m_3$ |
| ---: | ---: | ---: |
| 43 | 7 | 2 |
| 47 | 8 | 3 |
| 55 | 4 | 1 |
| 61 | 5 | 2 |
| 67 | 6 | 3 |
| 73 | 7 | 4 |

**Proposed lemma.** For this set $T$, whenever $\mathrm{ch}(F)=C$, $m_2<0$ and $0\le m_3\le4$, the evaluation rank is at least thirteen. There is no bound on the other multiplicities in this lemma.

## 3. Change coordinates to expose the two special blocks

Use an elliptic Fourier-Mukai equivalence on each factor. In the first two coordinates twist by degree $-3$, apply the inverse normalized Poincare transform, then twist by degree $1$. In the last two use degrees $1$ and $-2$ before and after the inverse transform. On rank and degree columns the matrices are

$$
 \begin{pmatrix}3&-1\\-2&1\end{pmatrix},\qquad
 \begin{pmatrix}-1&-1\\3&2\end{pmatrix}.
$$

The inverse transform has matrix $(r,d)\mapsto(-d,r)$. A negative slope gives a bundle, a positive slope a bundle shifted by one, and a degree-zero line an unshifted point sheaf. These conventions follow from the elliptic transform and its inverse shift, see [Proposition 2.10 and the discussion following it](https://arxiv.org/pdf/math/0603249#page=8). The elliptic bundle transforms are semistable. Derived equivalence preserves the rank of the evaluation map by conjugation on Hochschild classes and on self-Ext. Keep the notation $F,X$ after transformation.

* Each $t=2$ factor becomes $A_i=L_i[1]$ for a flat line $L_i$.
* Each $t=3$ factor becomes $B_j=k_{p_j}$, a point sheaf.
* Each remaining factor becomes $R_j[d_j]$, an external product of semistable bundles in shift $d_j$. Its slopes are $(\lambda,\lambda,3\lambda,3\lambda)$ with $\lambda=(t-2)/(3-t)<0$. For $0<t<2$, $d_j=\sigma_t$. For $t<0$, $d_j=\sigma_t+2$ and $3\lambda<-2$.

The transformed character is $c' e^{\mu H}+\overline{c'}e^{\bar\mu H}$, where

$$
 H=x_1+x_2+3x_3+3x_4,\quad
 \mu=\frac{s-2}{3-s}=\frac{s-9}{12},\quad
 c'=c(3-s)^2(-1-s)^2\ne0.
$$

Indeed the two matrices send each $(1,s)$ to a scalar times $(1,\mu)$ or $(1,3\mu)$ respectively. Let $Y=H^1(\mathcal O_X)$. The action on $e^{\mu H}$ in degree one factors through $(y,v)\mapsto y+\mu\iota_v H$ from $Y\oplus H^0(T_X)$ to $Y$. The two conjugate maps together are invertible onto $Y\oplus Y$. In degree two the two exterior squares therefore contribute six dimensions each. Their images after multiplication by the exponentials are independent. Compare the lowest two form degrees and use injectivity of wedge by $H$ on $H^{0,2}$, which follows from hard Lefschetz. Thus contraction has rank twelve. If evaluation has rank twelve, its kernel equals the contraction kernel by the trace identity.

Take translation fields $v_1,v_2$ on the first two factors and $y_i=\iota_{v_i}H$ nonzero. In exterior Hochschild coordinates set

$$
 \alpha=(v_1-\mu y_1)(v_2-\bar\mu y_2).
$$

One factor kills each exponential, so $\alpha$ belongs to that kernel. For any $S=E[1]$ with $E$ an iterated extension of $a$ flat lines twisted by divisors pulled back from the last two factors, the trace identity gives

$$
 \operatorname{Tr}_S(\mathrm{ev}_S(\alpha))
 = -a|\mu|^2 y_1y_2=-\frac{7a}{12}y_1y_2.
$$

In fact all terms involving either translation vanish on $\mathrm{ch}(S)$ and its rank is $-a$. This trace stays nonzero on any open set containing a full fiber $X_1\times X_2$ over a point of $X_3\times X_4$, by pullback to that fiber.

## 4. Separating the shifted lines

Number the transformed factors $1,\ldots,N$ from bottom to top. For each point row $j$ choose a divisor $H_j$ through $p_j$ by fixing either its third or its fourth coordinate. Use each coordinate at most twice. This is possible since $b\le4$. Repeated divisors count with multiplicity. Let $U$ be the complement of their union. It contains full fibers as above.

For any sum $D$ of a subset of these indexed divisors, and any flat line $L$,

$$
 \mathrm{Ext}^1(L[1],R_j[d_j](D))
 =H^{d_j}(X,L^\vee\otimes R_j(D))=0.
 \tag{1}
$$

For $0<t<2$, the two negative first slopes rule out cohomology in degrees zero and one. For $t<0$ all four slopes remain negative even after twisting, so degrees two and three vanish as well. This uses elliptic semistability and Kunneth. The same vanishing holds if the source has negative twists and the target has positive twists from disjoint subsets of indices, by moving the source twists to the target.

Process the tower from the top down. At each step the processed quotient $G$ is the cone of the lower partial tower mapping to $F$. Adding the next bottom factor $D_j$ gives a triangle $D_j\to G'\to G\to D_j[1]$. Maintain a triangle

$$
 S=E[1]\longrightarrow G\longrightarrow Q\xrightarrow{\delta} S[1],
$$

starting from zero. Each new triangle comes with a map to the preceding one, denoted $p:S'\to S$, $G'\to G$, $q:Q'\to Q$. In particular $p[1]\delta'=\delta q$. Use homotopy pullbacks and cones throughout.

1. For $D_j=R_j[d_j]$, the composite $S\to G\to D_j[1]$ vanishes by (1) applied to the line filtration. Lift $S$ to $G'$ and use $p=1$. Then $D_j\to Q'\to Q$ is a triangle.
2. For $D_j=A_j$, take $S'=G'\times_G^h S$. This adds the line $L_j$ at the bottom of the bundle filtration of $E$. Here $p$ is the quotient and $q$ is the identity.
3. For $D_j=k_{p_j}$, the composite $S\to G\to k_{p_j}[1]$ corresponds to a bundle map $E\to k_{p_j}$. Precompose with $p:S'=E(-H_j)[1]\to S$, which kills it. Choose a lift to $G'$ using this factorization through $E|_{H_j}$. Then $Q'$ has a new bottom row
$$
 P_j=\operatorname{Cone}(E|_{H_j}\longrightarrow k_{p_j})
 \quad\text{in a triangle}\quad P_j\longrightarrow Q'\xrightarrow{q}Q\longrightarrow P_j[1].
$$
Indeed the fiber of $p$ is $E|_{H_j}$, that of $G'\to G$ is $k_{p_j}$, and the cofiber of the induced map of fibers is the fiber of $q$. The induced map is an ordinary map of sheaves supported scheme-theoretically on $H_j$. Its cone comes from a complex on $H_j$. Multiplication $P_j\to P_j(H_j)$ by the defining section is therefore zero in the derived category. Both $p$ and $q$ are isomorphisms over $U$.

At the end $G=F$. The grades of $S$ are the $L_i[1]$ twisted negatively by all point markers **below** $i$. The rows of $Q$ occur only at the other indices and are $R_j[d_j]$ or $P_j$. No splitting of repeated blocks was used.

## 5. The trace argument for arbitrary order and repeated factors

Suppose $\mathrm{ev}_F(\alpha)=0$. By naturality its restriction along $S\to F$ gives zero in $\mathrm{Ext}^2(S,F)$. Exactness then gives a map $h:S\to Q[1]$ with

$$
 \mathrm{ev}_S(\alpha)=\delta[1]h.
$$

**Claim.** Over $U$, $h$ has a closed degree-one representative taking each source grade $i$ only to target rows $j<i$.

Here are the cochain details. Work analytically on the compact complex product, using Dolbeault complexes of maps of bounded complexes of vector bundles, with iterated cones. This computes the algebraic Ext groups by comparison on the projective variety. Smooth splittings of the bundle filtration of $S$ make its differential triangular. Build $Q$ by the above successive cones, with locally free resolutions of its rows. Each projection to a previously constructed $Q$ is then a strict projection of graded summands. The differentials only mix a row into lower rows. Smooth splittings for $S$ may be chosen recursively, tensoring the earlier splitting at a point step and splitting the bundle projection at a line step. Thus the projections on $S$ are also compatible with these choices. We will only restrict the resulting identities to the analytic open set $U$ and then to a compact fiber. No comparison theorem on a nonproper open set is needed.

Represent $h$ by a closed matrix. Process the target rows $j$ in **decreasing** order, keeping a twist $D$ on all of $Q$ equal to the sum of point markers already processed. Initially $D=0$. At row $j$ restrict that row to the subbundle in shift one consisting of source grades $i<j$, denoted $S_{<j}$. This restriction is closed in the Hom complex to the individual twisted row. Indeed the only extra differential terms into this row come from higher rows, whose restrictions to $S_{<j}$ are already zero as cochains.

* For a bundle row the class of this restriction is zero by (1) and the filtration. Each source grade $i<j$ has negative twists from markers below $i$, while $D$ contains only markers above $j$. These are disjoint sets of indices.
* For a point row multiply the entire matrix by the defining section of $H_j$, increasing $D$ by $H_j$. The class of the restricted row is now zero by the annihilation of $P_j$ in Section 4.

In both cases choose a degree-zero primitive for the restricted row, extend by zero as a graded cochain using the splittings, and subtract its total differential. This makes the row zero on $S_{<j}$ without changing any higher row. Induct. On $U$ all the sections used are invertible, so division by their product gives a representative of the original class there. There is no common index between source and target grades. This proves the claim.

**Tracing back through the triangles.** Restrict to $U$ and undo the construction one step at a time, starting with the bottom index. Write $h':S'\to Q'[1]$ for the current map. We show that the trace of $\delta'[1]h'$ at the current stage agrees with the trace at the preceding stage.

* At a bundle step use $h_{\rm old}=q[1]h'$ since $p=1$.
* At a point step use $h_{\rm old}=q[1]h'p^{-1}$. The inverse exists on $U$ and preserves the line filtration.
* At a line step the bottom line has no lower target row remaining. Thus $h'$ vanishes on that line as a cochain and factors as $h_{\rm old}p$. The resulting cochain on the quotient is closed since $p$ is a surjective projection of graded bundles. Here $q=1$.

In each case the strict row inequality persists and $q[1]h'=h_{\rm old}p$. Using $p[1]\delta'=\delta q$ gives the trace equality directly for the first two steps by conjugation. For the line step use cyclicity with the degree-zero map $p$,

$$
 \operatorname{Tr}_{S'}(\delta'[1]h_{\rm old}p)
 =\operatorname{Tr}_{S}(p[2]\delta'[1]h_{\rm old})
 =\operatorname{Tr}_{S}(\delta[1]h_{\rm old}).
$$

This uses only the compatibility of the triangles in the derived category. In particular no triangular representative for $\delta$ is assumed. The traces can equivalently be taken after derived restriction to a fixed full fiber in $U$. At the empty stage the trace is zero, contradicting the nonzero trace in Section 3. Thus a class in the contraction kernel acts nontrivially on $F$, proving the proposed rank bound.

## 6. Where the test runs out

The arithmetic below was checked by solving for two different choices of five variables and comparing the full lists. The last column counts vectors outside the proposed lemma among the graph survivors.

| Maximum absolute multiplicity | Exact character | Pass graph | Outside lemma |
| ---: | ---: | ---: | ---: |
| 8 | 108 | 0 | 0 |
| 9 | 208 | 3 | 0 |
| 10 | 356 | 6 | 0 |
| 11 | 638 | 10 | 3 |
| 12 | 1151 | 19 | 12 |

The first question beyond the lemma is whether the fifth point can create an actual nonzero connecting map in the trace calculation. A third twist on one of the last two coordinates can leave a degree-three cohomology group for a shifted negative slope. The proof no longer forces that group to vanish. Nonvanishing of the group alone does not construct the connecting map or establish a lift.

### One explicit test at the next bound

The 79-factor vector $(-8,-8,8,8,0,6,-7,-8,-4,5,11,6)$ differs from the 73-factor vector at bound ten by $(-1,-1,1,1,0,-1,0,-1,0,1,1,0)$. Both have exactly zero character residual. The latter vector at bound ten has $b=4$, and this single integer step raises it to five. The other two uncovered vectors at bound eleven have $b=8$, one with no slope-two factor.

In fact there is a whole ray indexed by integers $k\ge4$,

$$
 m(k)=(-k,-k,k,k,0,14-k,-7,-k,-4,k-3,k+3,6).
$$

The constant vector has exactly the target moments and the direction has all five moments zero by direct multiplication. The endpoint signs hold throughout. Thus $k=4,5,6,7$ give the 55, 61, 67, 73 cases, and $k=8$ gives the 79 case. Every point on this ray has the same character score. The quantity $b=k-3$ is monotone here. The existence of a lift has no established monotonicity.

Consider the 79-factor vector, and an order placing all five point indices above a $t=-3$ row, with an $A$ below it. For the natural distribution of twists $(3,2)$, the underlying $R$ at $t=-3$ has rank-degree pairs $(6,-5),(6,-5),(2,-5),(2,-5)$ before twisting, in shift three. The last degrees become $+1,-1$. Hence for any flat $L$ the row group in (1) has dimension

$$
 h^3(L^\vee\otimes R(D))=5\cdot5\cdot1\cdot1=25.
$$

At $(2,2)$ it is zero. The [five-point follow-up](FIVE_POINTS.md) realizes every value of this twisted row as the attachments vary. The return map in that construction vanishes. It also gives two further exclusions and identifies which cases remain open. The calculation concerns the twisted row group, not the dimension of the obstruction space for $F$. It does not certify a rank-twelve object. In particular, minimizing the character residual gives no information to distinguish these two vectors.

## Reproduce the finite checks

Use Python 3.11 or later in a virtual environment. Run from the repository root.

```bash
python -m pip install sympy networkx
python experiments/towers/pruning.py
python experiments/towers/verify.py
python experiments/towers/check79.py
```

[pruning.py](pruning.py) lists the six vectors and checks the full character through bound ten. [verify.py](verify.py) repeats the enumeration with two pivot choices through bound twelve and checks the counts, slope transformations, numerical inequalities and displayed dimension. Run with assertions enabled. Neither script proves the geometric argument in Sections 4 and 5.
