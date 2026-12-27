# A vertical obstruction for rank-two bundles on abelian fourfolds at d = 3

**B. L. Ross · Theta Twist · Working draft for review · 27 December 2026**

**Abstract.** Let $X=E\times B$ be the product of an elliptic curve and a simple principally polarized abelian threefold. For a family of rank-two bundles on $X$ with a regular section whose zeros lie over curves in $B$, we propose that the traceless Atiyah obstruction is injective on the three mixed polarized directions. The proposed bound on Hochschild evaluation is **at least 15**, whereas contraction on the Chern character has rank 12. We allow nonreduced zero schemes and both smooth and singular theta divisors.

**Motivation.** [Eyal Markman, *Secant sheaves and Weil classes on abelian varieties*, Question 11.4 and §12](https://arxiv.org/pdf/2509.23403#page=20) motivates asking when semiregularity is injective on the image of Hochschild evaluation. The [original Theta Twist calculation](https://github.com/brianross93/thetatwist/blob/b4ec6c13088b89961834cc675b44b81372199b02/PROOF.md) concerns the twist of a cyclic divisor construction. Here we study a different candidate, a bundle whose two formal Chern roots differ by $2\sqrt{-3}\,\lambda$. This gives a concrete test of the same injectivity requirement. The argument assumes a bundle with the specified data and makes no assertion of existence.

**Status.** This AI-assisted proof draft is open for independent review. The key point to check is the construction of a single curve scheme from transverse algebras, especially the exceptional multiplicity-eight case in §§1.2–2. The numerical checks at the end are reproducible. They do not verify the geometric deductions.

All varieties are over $\mathbb C$. We use rational cohomology for Chern characters and the integral lattice modulo torsion for intersection determinants. For the Atiyah obstruction formalism see [Huybrechts and Thomas](https://arxiv.org/abs/0805.3527).

## Statement

Let $E$ be an elliptic curve and $(B,\Theta)$ a simple principally polarized abelian threefold with $h=[\Theta]$. Write $u$ for the point class on $E$, $X=E\times B$ and $\lambda=u/2+h$. Suppose $V$ is a rank-two bundle with

$$
D=\det V=P^{-1}\boxtimes L,\quad \deg P=3,\quad c_1(L)=2h,\quad c_2(V)=4h^2,
$$

and a regular section $\sigma$ whose zero scheme is $W$. We allow arbitrary nonreduced structure. Every reduced component has the form $E\times C_i$ for an integral curve $C_i\subset B$. Indeed the vanishing of $h^2[W]$ excludes a surface image in $B$, and $W$ is pure of dimension two.

**Proposed theorem.** Let $U$ consist of the mixed classes in

$$
\big(H^1(E,\mathcal O_E)\otimes H^0(B,T_B)\big)
\oplus\big(H^1(B,\mathcal O_B)\otimes H^0(E,T_E)\big)
$$

whose contraction with $\lambda$ is zero. This space has dimension three by the nondegeneracy of the two factor polarizations. The map $\kappa\mapsto\kappa\mathbin{\lrcorner}\operatorname{At}_0(V)$ is **injective on $U$** with values in $H^2(X,\operatorname{End}_0 V)$. Here $\operatorname{At}_0$ subtracts half the trace times the identity. Thus $V$ and every line twist fail the condition that all polarized directions kill the traceless Atiyah class. This applies to the vertical alternative obtained from $G$ with $c_1(G)=-u$, $c_2(G)=3uh+3h^2$ by dividing by a saturated line of class $u-h$. Indeed $V=G\otimes M^{-1}$ for this line $M$ has precisely the data above. The argument only uses the displayed hypotheses on $V$.

The proof first finds a fixed curve scheme $R\subset B$ such that $E\times R$ has half the multiplicity of $W$ at each component. A vanishing mixed obstruction then requires a section of $L$ vanishing to second order on $R$. Only a double theta divisor could supply it. On a smooth theta surface, the resulting intersection form has impossible determinant. The singular case gives incompatible Euler characteristics. No assumption on the Néron–Severi rank of $B$ is needed.

### Corollary on Hochschild evaluation

The proposed theorem implies that the evaluation $a_V:HH^2(X)\to\operatorname{Ext}^2_X(V,V)$ has **rank at least 15**. To see this, put $s=\sqrt{-3}$. The formal Chern roots of $V$ give

$$
 \operatorname{ch}(V)=e^{c_1(D)/2}\big(e^{s\lambda}+e^{-s\lambda}\big),
 \qquad c_1(D)^2-4c_2(V)=-12\lambda^2 .
$$

Here is the rank calculation. Use the Hochschild–Kostant–Rosenberg identification and put $Y=H^1(X,\mathcal O_X)$, $Z=H^0(X,T_X)$ and $z_\pm=c_1(D)/2\pm s\lambda$. For a single exponential $e^z$, the degree-one action factors through

$$
 q_z:Y\oplus Z\longrightarrow Y,\qquad (y,v)\longmapsto y+\iota_v z.
$$

The degree-two action is the exterior square of this quotient followed by multiplication by $e^z$. The joint map $(q_{z_+},q_{z_-})$ is an isomorphism to $Y\oplus Y$ because $z_+-z_-=2s\lambda$ is nondegenerate. Consequently the two degree-two quotient maps together surject onto $\bigwedge^2Y\oplus\bigwedge^2Y$. If $e^{z_+}a+e^{z_-}b=0$ for two such forms, comparison of degrees two and four gives $b=-a$ and $\lambda\wedge a=0$. Hard Lefschetz makes the latter wedge map injective. Thus contraction on $\operatorname{ch}(V)$ has rank $6+6=12$.

The Todd class is one. By the trace identity preceding [Markman, Lemma 11.3](https://arxiv.org/pdf/2509.23403#page=20), the composite of evaluation and semiregularity is contraction on the character. See also [Huang, *A note on a question of Markman*](https://arxiv.org/abs/2011.10207). For a mixed polarized $\kappa$ put $\gamma=\frac12\kappa\mathbin{\lrcorner} c_1(D)$. In the convention in which the line-bundle action is contraction on its first Chern class, $\kappa-\gamma$ annihilates the character and evaluates to $\kappa\mathbin{\lrcorner}\operatorname{At}_0(V)$. By the proposed theorem these three independent images lie in the kernel of semiregularity. Rank-nullity on the evaluation image gives the bound $12+3=15$. Line twists preserve the rank by equivalence. This argument does not identify the full evaluation kernel.

For the application to $G$, the equation $c_2(G\otimes M^{-1})=c_2(G)-c_1(G)c_1(M)+c_1(M)^2$ gives $4h^2$. A saturated line gives a section without divisorial zeros. Its nonempty zero scheme has codimension two and is a regular section, since the ambient variety is smooth. A line of determinant class $-3u+2h$ is the stated exterior product after including flat factors.

## 1. Transverse algebras along the support curves

Write $m_i$ for the multiplicity of $W$ along $E\times C_i$. We have $\sum_i m_i(h\cdot C_i)=24$. Each $C_i$ generates $B$ by simplicity. The [degree bound and equality case of Ran and Collino, as reviewed by Debarre, Proposition 4.1 and Corollary 4.2](https://arxiv.org/pdf/alg-geom/9210005#page=7) give $h\cdot C_i\ge3$. Equality forces a smooth genus-three Abel–Jacobi curve. In particular every $m_i\le8$.

Fix one generic point $\eta$ of $C_i$. Complete $\mathcal O_{B,\eta}$ as $K[[x,y]]$ with $K=\mathbb C(C_i)$. We may extend the coefficient field to its algebraic closure for the dimension arguments below. The restriction to this transverse neighborhood is supported over the closed point of the formal disc and is finite over $E_K$. Its algebra $A$ is locally free of rank $m=m_i$. To see this, a power of $(x,y)$ kills it, and the two equations of the regular section remain a regular sequence after flat base change. The resulting Cohen–Macaulay curve has no isolated associated points, hence is flat over the smooth curve $E_K$. More explicitly, before extending the coefficient field one may work over the completed transverse local ring. The ideal of the closed point acts nilpotently on the restricted scheme. The quotient by a sufficiently high power of that ideal agrees with the corresponding quotient before completion. This identifies the finite neighborhood used here with an algebraic one. Flatness and length $m$ then allow the exponent to be taken equal to $m$, since every monomial of total degree $m$ acts by zero in each fiber and the base is reduced. Its algebra is generated as an $\mathcal O_E$-module by the finitely many relevant monomials in $x,y$. We suppress the field extension in notation.

Adjunction for the two equations, followed by finite duality over $E$, gives

$$
 A^*\simeq A\otimes P^{-1}
$$

as $A$-modules, where $*$ denotes ordinary module dual. The transverse coordinates trivialize the relative canonical line of the disc, and $L$ is trivial over the completed local base. Equivalently $A$ has a perfect symmetric pairing to $P$ given by multiplication followed by an $\mathcal O_E$-linear functional. Thus $\deg A=3m/2$ and $m$ is even.

Let $s=h^0(E,A^*)$. The maps $A\to\mathcal O_E$ give a surjection $A\to\mathcal O_E^s$. Indeed after a fixed monomial surjection $\mathcal O_E^N\to A$ these maps are independent constant rows. They give the maximal constant algebra quotient. More explicitly, if $T=K[[x,y]]/(x,y)^N$ for a sufficiently large $N$, a linear functional on $T$ gives such a row precisely when it kills every fiber of the kernel of $T\otimes\mathcal O_E\to A$. The span of these fiber ideals is an ideal, so its quotient $A_0$ has dimension $s$ and $A\to A_0\otimes\mathcal O_E$ is an algebra map. This description works after field extension and descends by the original linear equations and cohomology base change. One can always use $N=m$ since every transverse local algebra has length $m$ and the base curve is reduced.

Write $J_E$ for the kernel. Its orthogonal complement under the perfect pairing is both $\operatorname{Ann}(J_E)$ and $A_0^*\otimes P$. The former assertion follows by testing against every multiple of an element of $J_E$ and using perfection. The map from $A_0^*\otimes P$ to the constant quotient is zero since $P$ has positive degree. Therefore $s\le m/2$. We prove equality.

### 1.1. A curvilinear generic fiber

Suppose the algebra at the generic point of $E$ has embedding dimension one. After a constant coordinate change, $x$ generates its maximal ideal and $y=\sum_{j=1}^{m-1}\alpha_j x^j$ over the function field of $E$. We claim that $\alpha_j$ is constant for every $j<m/2$. The claim is empty for $m=2$.

Proceed in order of $j$, subtracting the earlier constant powers from $y$ to obtain $z$. The elements

$$
 x^{m-1},\quad z x^{m-1-j},\quad z^2 x^{m-1-2j}
$$

are global sections of the socle line $\operatorname{Ann}((x,y))\simeq P$, obtained by dualizing the quotient $A\to\mathcal O_E$. They belong to it at the generic point and hence everywhere by torsion freeness. They are the first section times $1,\alpha_j,\alpha_j^2$ respectively. Thus twice the pole divisor of $\alpha_j$ has degree at most three. A nonconstant elliptic function has degree at least two, proving the claim.

The constant quotient defined by $x^{m/2}=0$ and $y=\sum_{j<m/2}\alpha_j x^j$ therefore factors through $A$ generically, hence everywhere, since the relation map to a constant vector bundle vanishes if it vanishes generically. This gives $s\ge m/2$.

### 1.2. A generic fiber of embedding dimension two

All equations then belong to $(x,y)^2$ at the generic point of $E$, so the constant quotient by $(x,y)^2$ factors everywhere. Thus $s\ge3$, enough unless $m=8$ and $s=3$. Suppose this last possibility occurs. Write $\mathfrak m=(x,y)A$. Here $J_E=\mathfrak m^2$. Put

$$
 Q=\mathfrak m^2/\operatorname{Ann}(\mathfrak m^2).
$$

This rank-two bundle has a perfect symmetric form with values in $P$. It is generated by global sections, since the monomials of order at least two generate $\mathfrak m^2$. It has no map to $\mathcal O_E$ other than zero. Indeed the quotient $A\to\mathcal O_E^3$ splits as bundles using $1,x,y$, and a nonzero map from its kernel would contradict maximality. Consequently $Q$ is stable. A destabilizing saturated line would give a generated quotient line of degree at most one, necessarily trivial. Its determinant differs from $P$ by a nontrivial line of order two. The square relation follows from the form. If $\det Q=P$, the alternating determinant form and the symmetric form would give two independent isomorphisms to $Q^*\otimes P$, impossible since a stable bundle is simple.

Let $r$ be the largest exponent for which $\mathfrak m^r$ is generically nonzero. If $r\ge5$, $\mathfrak m^{r-2}$ maps nontrivially to $Q$ by multiplication with $\mathfrak m^2$ and has square zero. Saturating gives an isotropic line in $Q$, whose quotient is its dual tensored by $P$ by perfection. This would force $\det Q=P$. Hence $\mathfrak m^5=0$ generically.

Since $m=8$, there is just one support curve $C$, smooth of genus three with $h\cdot C=3$. Write $T=E\times C$ and now let $\mathfrak m$ denote its ideal in $\mathcal O_W$. The relation $\mathfrak m^5=0$ holds on all of $W$ by purity. Work locally in analytic coordinates adapted to the smooth surface $T$. Projection along two normal coordinates gives a finite map to the base coordinates on $T$, since all normal monomials of degree five vanish. The two base parameters form a system of parameters on the Cohen–Macaulay scheme $W$, hence a regular sequence. The resulting finite module is free over the regular local base by the depth formula. Its rank is eight by the generic multiplicity. Cutting by those parameters preserves the complete intersection property. Each transverse fiber is a length-eight complete intersection in two variables killed by the fifth power of its maximal ideal. Its embedding dimension must be two, since a curvilinear algebra of such nilpotence has length at most five. At least one equation has order two by the plane intersection bound $3\cdot3>8$. Its initial quadratic bounds the dimensions in degrees two and higher by two. Degree four has dimension at most one since it lies in the Gorenstein socle. The total length forces the Hilbert function

$$
 (1,2,2,2,1).
$$

This calculation also proves that the successive quotients of the ideal powers are locally free on $T$. In split coordinates all powers are images of matrices of normal monomials in the finite free algebra. Their ranks are constant on transverse fibers, hence they are subbundles. These local projections need not agree on overlaps. For each $j$ the quotient $\mathfrak m^j/\mathfrak m^{j+1}$ is intrinsically a module over $\mathcal O_T$, because $\mathfrak m$ annihilates it. The free modules just obtained therefore describe the same successive quotients, with their intrinsic multiplication maps, on overlaps. Local freeness can be checked after analytic completion.

Thus globally $Q=\mathfrak m^2/\mathfrak m^3$ has rank two and a perfect symmetric pairing by multiplication into

$$
 \mathfrak m^4=\operatorname{Ann}(\mathfrak m)=P\boxtimes M,\qquad
 M=\omega_C\otimes L^{-1}|_C,\qquad \deg M=-2.
$$

Indeed in each fiber $\operatorname{Ann}(\mathfrak m^2)=\mathfrak m^3$ by the dimensions and the zero fifth power. The socle line is $\mathcal{H}om_W(\mathcal O_T,\mathcal O_W)$, identified by duality with $\omega_T\otimes\omega_W^{-1}|_T$. In particular this agrees with the previous $Q$ over the generic point of $C$.

Let $p:T\to C$, $F=\operatorname{Sym}^2 N^*_{C/B}$. We have a surjection $p^*F\to Q$ with line kernel $K_0$. The restriction of $\det Q$ to each elliptic fiber differs from $P$ by the same nontrivial two-torsion line, since the square is fixed and $C$ is connected. Every such restriction of $Q$ is generated and has no trivial quotient. A trivial quotient would give a degree-three kernel line, isotropic because its square has degree six, forcing the excluded determinant. Thus $R^1p_*Q=0$ by elliptic duality and base change.

The determinant formula $K_0=p^*\det F\otimes(\det Q)^{-1}$ and the see-saw principle make $K_0$ an exterior product. Its elliptic degree is $-3$. Its degree on each copy of $C$ is $-12-(-2)=-10$, since $\det N_{C/B}=\omega_C$, $\deg F=-12$, and the symmetric pairing gives degree $-2$ for $\det Q$ there. Pushing forward gives a surjection

$$
 R^1p_*K_0\longrightarrow F\otimes H^1(E,\mathcal O_E).
$$

Both sides have rank three, hence it is an isomorphism. Their degrees are $-30$ and $-12$ respectively, a contradiction. This proves $s=m/2$ in all cases.

## 2. The fixed subscheme and its Euler characteristic

At each $\eta$ the constant algebra quotient defines a length $m_i/2$ quotient of $\mathcal O_{B,\eta}$. Completion introduces no ambiguity for this finite quotient, since it factors through a finite power of the maximal ideal. The quotient can be defined intrinsically as the largest quotient of that Artinian neighborhood whose product with $E$ is contained in $W$. Thus it is independent of the choice of transverse coordinates and of the coefficient field. Take the scheme-theoretic closures of these generic subschemes and their union, denoted by $R\subset B$. Explicitly the ideal is the intersection of the contractions of the generic primary ideals. On an affine open meeting $C_i$, the contraction from $\mathcal O_{B,\eta_i}$ is primary for the prime defining $C_i$. Localization keeps it on opens meeting $C_i$ and gives the unit ideal on opens missing that curve. These ideals therefore glue. The quotient by their finite intersection embeds in the direct sum of the primary quotients. Its associated primes can only be the generic primes of the curves. This proves coherence and excludes embedded points. The curve $R$ is Cohen–Macaulay and

$$
 [R]=2h^2,\qquad h\cdot R=12.
$$

Put $T=E\times R$, $I=I_T$. In the generic computation $\operatorname{Ann}(J_E)=J_E$, since the inclusion is between subbundles of $A$ of the same rank. Consequently

$$
 I^2\subset I_W\subset I,\qquad
 J=I/I_W=\operatorname{Ann}_{\mathcal O_W}(J).
$$

Indeed both inclusions hold at the generic points and extend by purity of $\mathcal O_W$ and $\mathcal O_T$ respectively. The equality follows since the quotient of the annihilator by $J$ embeds into $\mathcal O_T$ and is generically zero.

By finite duality for the closed immersion of Cohen–Macaulay schemes of equal dimension,

$$
 J=\mathcal{H}om_W(\mathcal O_T,\mathcal O_W)
   =\omega_T\otimes\omega_W^{-1}|_T
   =P\boxtimes(\omega_R\otimes L^{-1}|_R).
$$

Here $\omega_W=D|_W$ by adjunction. At this stage $\omega_R$ is a dualizing sheaf and need not be invertible.

The Koszul resolution of the section and the trivial Todd class of $X$ give

$$
 \chi(\mathcal O_W)
  =\int_X\frac{2c_1(V)^2c_2(V)-c_2(V)^2}{12}
  =-48 .
$$

On the other hand $0\to J\to\mathcal O_W\to\mathcal O_T\to0$ and $\chi(\mathcal O_E)=0$ give

$$
 \chi(\mathcal O_W)=3\chi(\omega_R\otimes L^{-1}|_R)
   =-3\chi(L|_R)=-3\big(\chi(\mathcal O_R)+24\big).
$$

The second equality uses Serre duality on the Cohen–Macaulay curve and the last uses $\deg_R L=2h\cdot R=24$. Thus

$$
 \boxed{\chi(\mathcal O_R)=-8.}
$$

## 3. Why second-order vanishing on the curve is necessary

Let $\kappa\in H^1(T_X)$ be a mixed deformation with $\kappa\mathbin{\lrcorner}\lambda=0$. Write $t_H=\kappa\mathbin{\lrcorner}\operatorname{At}(H)$ for any perfect complex $H$ and $\gamma=\frac12\kappa\mathbin{\lrcorner} c_1(D)$. As $\kappa$ varies, $\gamma$ ranges over the full three-dimensional space

$$
 H^1(E,\mathcal O_E)\otimes H^1(B,\mathcal O_B).
$$

Indeed the two off-diagonal blocks map isomorphically onto this space by contraction with $u$ and $h$ respectively. If their images are $a_0,b_0$, the condition is $a_0/2+b_0=0$, and $\gamma=(-3a_0+2b_0)/2=-2a_0$.

Assume a single nonzero mixed $\kappa$ has $t_V=\gamma\,\mathrm{id}_V$. In particular $\gamma\ne0$. We show that

$$
 H^0(B,I_R^2 L)\ne0. \tag{1}
$$

Work on an affine trivializing cover. Write $\kappa=\sum_j\eta_j\otimes v_j$ with invariant vector fields $v_j$ and scalar Čech 1-cocycles $\eta_j$. For local directional connections $\nabla_j$ set $A_j=\delta\nabla_j$ and $b_j=\nabla_j\sigma$. Then $A_j$ represents the corresponding Atiyah contraction up to a common sign, and $\delta b_j=A_j\sigma$. Choose the consistent sign of the representative for $\gamma$. Vanishing of the traceless class gives an endomorphism 1-cochain $C$ with

$$
 \delta C=\sum_j\eta_j\smile A_j-\gamma\,\mathrm{id}_V.
$$

Thus $w=C\sigma+\sum_j\eta_j\smile b_j$ satisfies $\delta w=-\gamma\sigma$. The section sequence is

$$
 0\longrightarrow\mathcal O_X\xrightarrow{\sigma} V
   \xrightarrow{\sigma\wedge-} I_W D\longrightarrow0 .
$$

The cocycle $\beta=\sigma\wedge w$ maps to $-\gamma$ by its connecting homomorphism. In fact it lies in $I^2D$. The first term $\sigma\wedge C\sigma$ lies there since both components of $\sigma$ belong to $I$. Each $\sigma\wedge\nabla_j\sigma$ modulo $I^2D$ is independent of the local connection since differences are quadratic in $\sigma$. It defines a global section of

$$
 (I/I^2)\otimes D=P^{-1}\boxtimes ((I_R/I_R^2)\otimes L).
$$

This section vanishes since $H^0(E,P^{-1})=0$. Therefore $\beta$ is a cocycle in $I^2D\subset I_WD$. Its connecting image is nonzero, so Künneth yields

$$
 0\ne H^1(X,I^2D)=H^1(E,P^{-1})\otimes H^0(B,I_R^2 L).
$$

This proves (1). The square is the ordinary ideal square.

## 4. The only possible divisor

Let $f\in H^0(B,I_R^2 L)$ be nonzero and $D_f$ its divisor. Suppose $D_f$ is reduced. On a simple abelian variety each nonzero effective divisor is ample, since the connected stabilizer is trivial. This applies to each component. Choose a smooth point of $D_f$ outside $R$ and a nonzero invariant vector field tangent to $D_f$ there. The derivative $g$ of a local equation in that direction defines a section of $L|_{D_f}$, since changes of local trivialization introduce a multiple of $f$. The derivative is a nonzerodivisor on $D_f$. Indeed a field tangent everywhere on the smooth open part of a component would give a positive-dimensional stabilizer of that component. A reduced Cartier divisor has no embedded components. The zero divisor of the derivative has $h$-degree $h(2h)^2=24$ and has a curve through the chosen point outside the support of $R$.

At each generic point of $R$, the local representative $g$ belongs to $I_R$ by differentiation. The intersection multiplicity of $f$ and $g$ is at least twice the local length of $R$. For an explicit verification, work in the completed two-dimensional regular local ring and extend the coefficient field to its algebraic closure. On each normalized plane branch of $g$, the order of $f\in I_R^2$ is at least twice the minimum order of $I_R$. A single general linear combination $z$ of generators of $I_R$ attains all these minima. Summing branch orders with their multiplicities gives

$$
 \ell(\mathcal O/(g,f))\ \ge\ 2\ell(\mathcal O/(g,z))\ \ge\ 2\ell(\mathcal O/I_R).
$$

The branch-order formula follows by additivity over the factors of $g$ and finite normalization on each reduced branch. For a single branch, the finite-length cokernel of its normalization contributes equal kernel and cokernel lengths under multiplication by a parameter. The bound accounts for at least $2h\cdot R=24$, contradicting the extra curve.

Hence $D_f$ is nonreduced. Each prime component $Z$ has $h^2 Z\ge6$. To see this, diagonalize the invariant positive form of $Z$ against $h$. The product of its three eigenvalues is $Z^3/6=\chi(\mathcal O_B(Z))\ge1$ and $h^2 Z$ is twice their sum. Since $h^2 D_f=12$, a repeated component uses the entire degree. Thus $D_f=2S$ with $[S]=h$. It is a translate of the theta divisor.

At each generic point of $R$, the surface $S$ is smooth. Indeed a simple principally polarized threefold is the Jacobian of a smooth genus-three curve, whose theta divisor is smooth or has one ordinary double point. See [Beauville and Ritzenthaler, §3](https://math.univ-cotedazur.fr/u/beauvill/pubs/g3.pdf) and [Codogni–Grushevsky–Sernesi, §4](https://msp.org/ant/2017/11-4/ant-v11-n4-p07-s.pdf#page=15). Differentiate a local equation of the double divisor in a direction transverse to $S$. The derivative lies in $I_R$ and is a unit times a local equation of $S$. This proves $R\subset S$ at every generic point of $R$, hence everywhere by purity of $\mathcal O_R$.

## 5. The intersection lattice and the singular case

Let $\pi:\widetilde S\to S$ be the Abel map from the symmetric square of the genus-three curve, with the target translated as needed. The map is birational. Its fibers are complete linear systems, so it is an isomorphism in the nonhyperelliptic case. Otherwise it contracts just the hyperelliptic pencil $Z\simeq\mathbb P^1$. That curve has square $-2$, since its pullback under the degree-two quotient of the product of the curve with itself is the graph of the involution, of square $2-2g=-4$.

Put $H=\pi^*(h|_S)$. In either case $K_{\widetilde S}$ is numerically $H$. In the singular case the difference is supported on $Z$, and adjunction gives $K_{\widetilde S}Z=0=HZ$. Furthermore

$$
 b_2(\widetilde S)=16,\qquad \chi(\mathcal O_{\widetilde S})=1,\qquad
 \chi(\mathcal O_S)=1.
$$

For the first two identities, take invariants under exchange of factors on the product of the genus-three curve with itself. In degree two there is one class from the two top classes of the factors, together with $\bigwedge^2 H^1$ of dimension 15. The dimensions of $H^j(\mathcal O)$ are $1,3,3$. The last equality follows from the divisor sequence on $B$.

Let $R'$ be the strict transform of the Weil cycle of $R$. Write $j:\widetilde S\to B$ for the composite. Since $[R]=2h^2$, the class $R'-2H$ is orthogonal to $j^*H^2(B,\mathbb Q)$ by the projection formula. The form on that image is $(a,b)\mapsto\int_B abh$. It has rank 15 and determinant 2 on the exterior basis of a symplectic integral basis of $H^1(B)$. The wedge products of the three respective symplectic pairs have Gram matrix with zero diagonal and ones off the diagonal. The other twelve basis vectors group into three orthogonal four-dimensional blocks of determinant one. Thus the orthogonal complement is a rational line.

**Smooth theta.** The unmixed curve $R$ is Cartier on $S$, so

$$
 -8=\chi(\mathcal O_R)=-\tfrac12(R^2+HR),\qquad HR=12,\qquad R^2=4 .
$$

The vector $R-2H$ has square $4-48+24=-20$. Adding it to the fifteen vectors above gives sixteen integral classes of nonzero determinant $2(-20)=-40$. This is impossible. The free integral middle cohomology of a compact smooth surface is unimodular by Poincaré duality, so the absolute determinant of any sixteen independent integral classes must be a square.

**Singular theta.** Now $Z$ spans the orthogonal line. Write $R'=2H+qZ$ in rational cohomology. The numbers $-2q=R'Z$ and $24-2q^2=(R')^2$ are integers. Thus $q$ is integral. Also $q\le0$ since $R'$ contains no exceptional component. Put $D'=R'-qZ$ as a divisor. It is effective with numerical class $2H$.

We claim $\pi_*\mathcal O_{\widetilde S}(-D')=I_{R/S}$. The ideal of $R$ in the normal surface is determined at codimension one by unmixedness. A function in that ideal has strict divisor containing $R'$. Its total divisor has zero intersection with $Z$, hence its exceptional order is at least $R'Z/2=-q$. This proves one inclusion. The reverse follows by normality, which extends regular functions across the singular point, and the same codimension-one test.

Surface Riemann–Roch gives $\chi(\mathcal O_{\widetilde S}(-D'))=1+(24+12)/2=19$. The only possible higher direct image is $R^1\pi_*$ supported at the singular point. Thus

$$
 \chi(I_{R/S})\ge19,\qquad \chi(\mathcal O_R)\le1-19=-18 ,
$$

contradicting $-8$. Both cases exclude (1), proving injectivity on the mixed subspace. $\square$

## 6. All vertical zeros from destabilizing lines in this product problem

Keep the assumptions on $E,B$ and the displayed data for $G$. Suppose a saturated line $M\subset G$ destabilizes the generic elliptic fiber and the zero scheme of the resulting section of $G\otimes M^{-1}$ is entirely vertical, meaning no component maps onto a surface in $B$. Simplicity of $B$ gives $\operatorname{Hom}(E,B^\vee)=0$, so write $c_1(M)=a u+b$ with $a\ge0$ and $b\in\operatorname{NS}(B)$. Put $g=2a+1$. Then

$$
 c_1(G\otimes M^{-1})=-g u-2b,\qquad
 c_2(G\otimes M^{-1})=u(3h+gb)+(3h^2+b^2).
$$

Pushing the vertical cycle to $B$ gives $3h+gb=0$. Primitivity of the principal polarization forces $g=1$ or $3$. In either case $3h^2+b^2\ne0$, so there is a support component.

For $g=1$, the transverse argument of §1 gives a globally generated nonzero bundle $A$ over the elliptic curve and a perfect multiplication pairing into a line of degree one. Pair any two global generators. All resulting sections vanish at the unique base point of that line, contradicting perfection on that fiber. For $g=3$ one has $b=-h$, precisely the case just proved. Thus a generically unstable $G$ satisfying all the required polarized lifts would need a component mapping onto a surface in $B$.

## 7. Scope

Under the product hypotheses the argument excludes the vertical route with degree gap three, subject to review of the proof. Other instability types, stable generic fibers and arbitrary coupled complexes require different arguments. The result concerns a lifting condition for a specific kind of object. It does not imply nonalgebraicity of any Hodge class.

## Appendix. Numerical checks

The following Python 3 code uses SymPy. It checks the numerical equalities of §§1–3 and constructs the cup product matrices of §5 in an integral symplectic basis. Expected determinants are $2$ and $-40$.

```python
from fractions import Fraction as Q
from itertools import combinations
import sympy as sp

# These are numerical consistency checks only.
assert (3+3*(-1), 3+(-1)**2) == (0,4)
assert 4*6 == 24 and 2*6 == 12
assert [m for m in range(1,9) if (3*m)%2==0] == [2,4,6,8]
assert sum((1,2,2,2,1)) == 8
deg_K,deg_L = 2*3-2,2*3
deg_M = deg_K-deg_L
assert deg_M == -2
deg_F = -3*deg_K
deg_kernel = deg_F-deg_M
assert (deg_F,3*deg_kernel)==(-12,-30)
print("exceptional algebra, degree mismatch", deg_F,3*deg_kernel)
chi_w=(2*(-3)*2*4*6)//6
assert chi_w==-48
chi_r=-chi_w//3-24
assert chi_r==-8 and -2*chi_r-12==4
assert -(24+12)//2==-18 < chi_r
print("Euler characteristics W, R, upper bound if theta singular",chi_w,chi_r,-18)
# Cup product with the principal polarization on the exterior algebra.
basis = list(combinations(range(6),2))
theta = [(0,1),(2,3),(4,5)]
def wedge(t):
    if len(set(t))<6: return 0
    return (-1)**sum(a>b for a,b in combinations(t,2))
gram = sp.Matrix([[sum(wedge(u+v+w) for w in theta) for v in basis] for u in basis])
assert gram.det()==2
h = sp.Matrix([int(u in theta) for u in basis])
c = 2*gram*h
assert (h.T*gram*h)[0]==6 and (h.T*c)[0]==12
gram16 = gram.row_join(c).col_join(c.T.row_join(sp.Matrix([[4]])))
assert gram16.det()==-40
assert not sp.sqrt(abs(gram16.det())).is_rational
print("Gram determinants",gram.det(),gram16.det())
# Each mixed tangent has coefficients (1,-1/2) for (u,h).
assert Q(1,2)-Q(1,2)==0 and -3+2*Q(-1,2)==-4
```
