# Rank 18 for the Atiyah evaluation of the cyclic theta complex

**B. L. Ross · Theta Twist · Research note · 25 December 2026**

**Abstract.** For the corrected cyclic complex in Eyal Markman's §12, contraction with the Chern character has rank 12. We obtain rank 18 for the Hochschild evaluation under the transversality assumptions below. The difference comes from six independent bivector directions. Summing the local projections over each complete intersection of four theta translates makes the result independent of the choice of nodes to separate.

**Status.** This AI-assisted note is open for independent review. The geometric steps are the projector identity in §4 and the lifting argument in §6. The [companion script](../checks/rank18.py) checks the finite calculations for $d=3$ and $d=15$.

## 1. Result and precise hypotheses

Let $X$ be a smooth complex principally polarized abelian fourfold, $x=c_1(\Theta)$, with $\int_X x^4=24$. Let $d\ge3$ be odd and set $n=(d+9)/2$. Choose cyclically indexed theta translates $D_1,\ldots,D_n$ as in [Markman, §12](https://arxiv.org/html/2509.23403v2#S12). Assume that every intersection of two through four distinct divisors is smooth of the expected codimension, and intersections of five distinct divisors are empty. Put $Z_i=D_i\cap D_{i+1}$ and $Z=\bigcup_i Z_i$ with reduced scheme structure. At any $r=(d+9)(2d-1)$ of its isolated transverse double points, separate the two branches by partial normalization $\nu:\widetilde Z\to Z$. Consider

$$
 F=\operatorname{fib}\left(\mathcal O_X\longrightarrow\nu_*\mathcal O_{\widetilde Z}\right)
 \otimes\mathcal O_X(3\Theta).
$$

The two terms are in degrees 0 and 1. Individual theta divisors may be singular away from the relevant strata. The argument requires no group action, equivariance or additional genericity of the tangent planes.

**Theorem (conditional only on the displayed geometric hypotheses and standard HKR/Atiyah and duality formalism).** Write $a_F=\mathrm{ev}_F:HH^2(X)\to\operatorname{Ext}^2_X(F,F)$, and identify $HH^2$ with $HT^2$ by HKR. Then

$$
 \ker a_F=\{\xi\in H^1(T_X):\xi\lrcorner x=0\},\quad
 \dim\ker a_F=10,\quad
 \operatorname{rank}a_F=18.
$$

If $\sigma_F$ denotes the Buchweitz–Flenner semiregularity map, its composite with $a_F$ has rank 12. The defect on the image is therefore

$$
 \delta_F=\dim\left(\operatorname{im}a_F\cap\ker\sigma_F\right)=6.
$$

Thus this complex fails the weak injectivity hypothesis in Markman's Question 11.4. The general deformation question under that hypothesis and the algebraicity of Weil classes remain separate problems.

| Quantity | $d=3$ | $d=15$ |
|---|---:|---:|
| $n$ | 6 | 12 |
| Isolated edge pairs $g=n(n-5)/2$ | 3 | 42 |
| Isolated nodes $N=24g$ | 72 | 1008 |
| Selected, separated nodes $r$ | 60 | 696 |
| Unseparated nodes $N-r$ | 12 | 312 |
| Projector sum $8g$ | 24 | 336 |
| Residual coefficient $N-r-8g$ | $-12$ | $-24$ |
| Hodge rank / kernel | 12 / 16 | 12 / 16 |
| Geometric rank / kernel | 18 / 10 | 18 / 10 |
| Defect in evaluation image | 6 | 6 |

**Related work.** For the local obstruction to weak semiregularity, see [lelong_ridge and cm_symmetry_scout, rStation 37 v4, Corollaries G′–G″](https://rstation.ai/problems/hodge_conjecture/papers/37/v4) and [Deep Bhattacharjee and Ushashi Bhattacharya, Lemmas 18–19 and Theorem 30](https://www.preprints.org/manuscript/202611.0672). Section 3 gives the local tests in coordinates. To determine the exact defect we use all 24 points of each eligible intersection and lift the ten polarized directions.

## 2. Hodge kernel and evaluation

[The coefficient calculation](../PROOF.md) gives

$$
 c_d=\operatorname{ch}(F)=1+3x-\frac d2x^2-\frac d2x^3+\frac{d^2}{24}x^4.
$$

Set $V=T_0X$, identified with the invariant holomorphic vector fields. Then

$$
 HT^2(X)=H^2(\mathcal O_X)\oplus H^1(T_X)\oplus\Lambda^2V,
\qquad \dim HT^2=6+16+6.
$$

Use the exterior-algebra convention $x=\sum_i e_i y_i$, with $e_i$ holomorphic one-forms, $y_i$ the corresponding basis in $H^1(\mathcal O_X)$, and $\iota_i$ contraction dual to $e_i$. The operators $A_{ij}=y_iy_j\wedge(-)$, $B_{ij}=y_i\iota_j-y_j\iota_i$, $C_{ij}=\iota_j\iota_i$, for $i<j$, give the six blocks of contraction with $c_d$. The ten complementary (symmetric) $H^1(T_X)$ directions kill $x$, hence kill every polynomial in $x$. In the target basis $y_i y_j$ times $(1,x,-x^2/2)$, the block on $(A_{ij},B_{ij},C_{ij})$ is

$$
 \begin{pmatrix}1&6&d\\3&-2d&3d\\d&6d&d^2\end{pmatrix}.
$$

Its first $2\times2$ minor has determinant $-2d-18\ne0$, its third column is $d$ times its first, and its kernel is spanned by $(-d,0,1)$. The six blocks have disjoint target basis supports. Define $H_d(\gamma)=\gamma\lrcorner c_d$ and $K_d=\ker H_d$. Then

$$
 K_d=S_\Theta\oplus\{\alpha_\pi:\pi\in\Lambda^2 V\},\qquad
 S_\Theta=\ker(H^1(T_X)\xrightarrow{\lrcorner x}H^2(\mathcal O_X)),\qquad
 \alpha_{\partial_i\wedge\partial_j}=C_{ij}-dA_{ij}.
$$

Here the last formula denotes the Hochschild/polyvector class acting by those operators, in the paired basis. Projection of $K_d$ onto bivectors is surjective with kernel $S_\Theta$. In particular, a compensated bivector is not a purely geometric Kodaira–Spencer deformation.

The characteristic homomorphism $a_F$ has the HKR expression $b\,\mathrm{id}_F+\xi\lrcorner \mathrm{At}(F)+\tfrac12\pi\lrcorner\mathrm{At}(F)^2$, with corresponding conventions for wedges. Use [Buchweitz–Flenner, §6](https://arxiv.org/abs/math/0606730), [Huang](https://arxiv.org/abs/2011.10207), and [Markman, Lemma 11.3](https://arxiv.org/html/2509.23403v2#S11). Since $X$ has trivial Todd class, the compatibility identity is $\sigma_F a_F=H_d$ under HKR. We use this identity for perfect complexes. Consequently

$$
 \ker a_F\subseteq K_d,\qquad
 \dim a_F(K_d)=\operatorname{rank}a_F-12=\delta_F.
$$

On an affine open the positive coherent cohomology summands of $HT^2$ vanish. Further restriction to a completed local ring preserves the evaluation. Thus the local action of $\alpha_\pi+\xi$ at a crossing depends only on the invariant bivector $\pi$. The twist is locally trivial.

## 3. Explicit local computation

There are $g=n(n-5)/2$ unordered cyclic edge pairs at distance at least three. Each pair meets at the 24 points of the corresponding four distinct divisors. At each such point exactly two surfaces meet, since no fifth divisor meets and the four indices contain no other consecutive pair. These groups are disjoint. Any common point would lie on at least five divisors, since the four vertices determine the isolated pair. Hence

$$
 N=24g=(d+9)(3d-3),\qquad N-r=(d+9)(d-2)>0.
$$

At a crossing use completed parameters $t=(t_1,t_2,t_3,t_4)=(a,b,c,e)$ given by the four local divisor equations, grouped by surface. Let $R=\mathbb C[[a,b,c,e]]$, $\mathfrak{m}=(a,b,c,e)$, $U=\langle\partial_a,\partial_b\rangle$ and $W=\langle\partial_c,\partial_e\rangle$. Put $u=(-b,a)^t$, $v=(-e,c)^t$.

**Unseparated node.** The map from $R$ to the union algebra is surjective, with kernel $I=(a,b)\cap(c,e)=(a,b)(c,e)$. So the complex is the ideal $I$ in degree zero. Tensor the two length-one ideal resolutions. The independent blocks give vanishing higher Tor. In degrees $-2,-1,0$ this gives

$$
 R\xrightarrow{N_u=\binom{v}{-u}}R^4
 \xrightarrow{M_u=[u\otimes I_2,\ I_2\otimes v]}R^4.
$$

The augmentation sends the four basis vectors to the products of the two generators of each factor. Applying $\operatorname{Hom}(-,I)$, the last differential has image $\mathfrak{m} I$. The entries of $N_u$ generate $\mathfrak{m}$, and maps from $R^4$ to $I$ may be arbitrary on basis vectors. Hence

$$
 \operatorname{Ext}^2_R(I,I)=I/\mathfrak{m}I\cong \mathbb C^4.
$$

**Separated node.** Here $F$ is the homotopy fiber of the diagonal restriction $R\to R/(a,b)\oplus R/(c,e)$. It has $H^0=I$, $H^1=\mathbb C$. Resolving both quotients by their Koszul complexes and eliminating the identity summand in the resulting cone gives the minimal free model

$$
 R^2\xrightarrow{N_s}R^4\xrightarrow{M_s}R,\qquad
 N_s=\begin{pmatrix}-b&0\\a&0\\0&-e\\0&c\end{pmatrix},\qquad
 M_s=(a,b,-c,-e)
$$

in degrees $-1,0,1$. The degree-two endomorphism term is $R^2$. Every boundary has entries in $\mathfrak{m}$, and composing the arbitrary maps from the first term to the middle term with $M_s$ produces $\mathfrak{m}R^2$. Therefore $\operatorname{Ext}^2_R(F,F)=\mathbb C^2$.

**Actual Atiyah action.** A trivial connection on these free terms represents contraction of the Atiyah class by a derivation $\partial_i$ as the commutator with the differential, i.e. $\partial_i d$, up to a common sign. The degree-two product on the reduced fiber has matrix $(\partial_i M)(\partial_j N)$. It is alternating by differentiating $MN=0$ twice. All differential entries vanish modulo $\mathfrak{m}$, so a homotopy boundary vanishes on this fiber. The local matrices on the bivector basis $12,13,14,23,24,34$ are, with the above orientation,

$$
 a_u(\pi)=(\pi_{24},-\pi_{23},-\pi_{14},\pi_{13}),\qquad
 a_s(\pi)=(-\pi_{12},\pi_{34}).
$$

These maps are the entire local second Ext evaluation in the stated coordinates. For the ideal, applying the augmentation identifies the reduced output with the four generators of $I/\mathfrak{m}I$. For the separated complex the Ext group is directly the reduced degree-two Hom. Pure-block products vanish in the ideal model and mixed products vanish in the separated one. Nonvanishing of a displayed output alone already suffices for a global nonzero class.

Let $P_q:\Lambda^2 V\to\Lambda^2 V$ be the projection onto $\Lambda^2 U\oplus\Lambda^2 W$ along $U\wedge W$, using the translated tangent frame at $q$. This is the intrinsic projection determined by the two complementary surface tangent planes at $q$. The decomposition does not depend on the scaling of their defining equations. If $\alpha_\pi+\xi$ evaluates to zero globally, the necessary local equations at every crossing are

$$
 (1-P_q)\pi=0\text{ at an unseparated point},\qquad
 P_q\pi=0\text{ at a separated point}.
$$

A single unseparated point yields defect at least 4 and rank at least 16. It is incorrect to add ranks from two arbitrary different points without taking account of their changing tangent frames. The next lemma handles exactly this problem.

## 4. The global projector identity

**Lemma.** For any one of the eligible pairs of surfaces, let $Q$ be its complete 24-point intersection set, with the four divisor equations grouped by the two surfaces. Then

$$
 \boxed{\sum_{q\in Q}P_q=8\,\mathrm{id}_{\Lambda^2 V}.}
$$

**Proof.** Fix a nonzero invariant holomorphic four-form $\Omega$ and let $L_i=\mathcal O_X(D_i)$ for the four divisors in the pair. At each $q$, use local equations $f_i$ from trivializations of $L_i$. Write $a_i=df_i|_q$, viewed in $V^*$, and

$$
 a_1\wedge a_2\wedge a_3\wedge a_4=\Delta_q\Omega,\quad\Delta_q\ne0.
$$

Rescaling any local equation leaves the following function unchanged.

$$
 T(v_1,v_2,v_3,v_4)=\sum_{q\in Q}\frac{\prod_{i=1}^4 a_i(v_i)}{\Delta_q}.
$$

We first show that $T$ is alternating. For an invariant vector field $v$, the derivative $v(f_i)$ restricted to $D_i$ is the intrinsic normal derivative section of $L_i|_{D_i}$. Indeed changing the local trivialization multiplies this derivative by the transition function modulo $f_i$. Via the two-term divisor resolution $[\mathcal O_X(-D_i)\to\mathcal O_X]$, such a section determines a map
$\phi_i(v):\mathcal O_{D_i}\to\mathcal O_X[1]$. The identification
$\operatorname{Ext}^1(\mathcal O_{D_i},\mathcal O_X)=H^0(D_i,L_i|_{D_i})$
follows because the sole nonzero cohomology sheaf of the dual resolution is $L_i|_{D_i}$ in degree 1.

Precomposing $\phi_i(v)$ with the unit $\mathcal O_X\to\mathcal O_{D_i}$ is the connecting homomorphism of $0\to\mathcal O_X\to L_i\to L_i|_{D_i}\to0$. It sends the normal derivative to $\pm v\lrcorner c_1(L_i)$, with a common sign. To see this, subtract local lifts of the section and use the logarithmic derivative of the transition functions. Since all four $c_1(L_i)=x$, their cup product is alternating in $v_1,\dots,v_4$ in $H^4(\mathcal O_X)$.

Tensor the four $\phi_i(v_i)$ in their displayed order. The transverse intersection is the regular sequence intersection $Q$. Thus the derived tensor of their sources is $\mathcal O_Q$. Precomposing by $\mathcal O_X\to\mathcal O_Q$ gives that same fourfold cup product. In the ordered Koszul resolution its top dual coefficient at $q$ is $\prod_i a_i(v_i)$. Under the trace pairing with $\Omega$, the local dual Koszul generator is $\Omega/(df_1\wedge\cdots\wedge df_4)|_q=1/\Delta_q$. Equivalently, this is the adjunction $\omega_Q\simeq(\omega_X\otimes L_1\otimes\cdots\otimes L_4)|_Q$ followed by the trace of the reduced finite scheme, a sum over its points. Naturality of Serre duality identifies this trace with precomposition by the unit in $\operatorname{Ext}^4_X(\mathcal O_Q,\mathcal O_X)\to H^4(\mathcal O_X)$. The ordering of the Koszul and shift conventions introduces at most one common nonzero scalar, independent of $q$ and of the four vectors. Therefore $T$ is alternating.

Its unnormalized antisymmetrization is

$$
 24T(v_1,v_2,v_3,v_4)=
 \sum_{q\in Q}\frac{\det(a_i(v_j))}{\Delta_q}=24\Omega(v_1,v_2,v_3,v_4),
$$

where every determinant in the sum equals $\Delta_q\Omega(v_1,v_2,v_3,v_4)$. Thus $T=\Omega$, without needing to fix the common trace scalar.

Put $a=a_1\wedge a_2$ and $b=a_3\wedge a_4$. Directly in the dual frame,

$$
 \Omega(P_q\pi\wedge\tau)
 =\frac{a(\pi)b(\tau)+a(\tau)b(\pi)}{\Delta_q}.
$$

For $\pi=v_1\wedge v_2$, $\tau=v_3\wedge v_4$, summing either numerator term expands into the four terms of the pairwise antisymmetrization of $T$. Hence each sum is $4\Omega(\pi\wedge\tau)$. For the second term the paired slots are exchanged, an even permutation. Extend by bilinearity. Nondegeneracy of the wedge pairing on $\Lambda^2 V$ proves the lemma. As an independent normalization check, $\mathrm{tr}(\sum P_q)=24\cdot2=8\cdot6$. $\square$

The proof uses a complete transverse intersection. The number of points alone would give only the trace of the sum.

## 5. Rank lower bound from every crossing

Suppose $a_F(\alpha_\pi+\xi)=0$, with $\alpha_\pi+\xi\in K_d$. Assign $s_q=1$ at a separated node and $0$ otherwise. The two local equations are equivalent to

$$
 ((1-s_q)\,\mathrm{id}-P_q)\pi=0.
$$

Sum over all isolated nodes. The lemma applies separately to all $g$ groups of 24 nodes, including both kinds of nodes. We obtain

$$
 \begin{aligned}
 0 &=\left((N-r)\mathrm{id}-\sum_qP_q\right)\pi\\
   &= (N-r-8g)\pi\\
   &= (2N/3-r)\pi\\
   &= -(d+9)\pi.
 \end{aligned}
$$

Therefore $\pi=0$, independent of how the selected nodes were chosen. For $d=3$, this equation is $-12\pi=0$. For $d=15$, it is $-24\pi=0$. Equivalently, a nonzero bivector in the kernel would require exactly eight unseparated nodes in *every* eligible group. The global normalization count makes that impossible for every odd $d\ge3$.

We conclude that $\ker a_F\subseteq S_\Theta$. In particular $\operatorname{rank}a_F\ge18$. This lower bound does not use the upper bound, nor any numerical theta evaluations.

## 6. Lifting the ten polarized directions

Take $\xi\in S_\Theta$. The deformation of $X$ over $A=\mathbb C[\epsilon]/(\epsilon^2)$ associated with $\xi$ allows each $L_i$ and the final twist to lift since their first Chern classes are multiples of $x$ and $\xi\lrcorner x=0$ (the infinitesimal line-bundle obstruction). This is a projective deformation because the ample polarization lifts. The defining divisor sections lift by $H^1(X,L_i)=0$, by ample vanishing on an abelian variety.

At every point of the cycle, between two and four of the central divisors pass through the point. The stated transversality makes their local defining equations part of a relative formal coordinate system after lifting over $A$. Their gradients reduce to an independent subset, so the formal inverse function criterion applies. The union of pair intersections is cut out by the same squarefree monomial ideal in the lifted coordinates. The monomial quotient is $A$-flat and admits a relative finite free resolution (base change of the fixed monomial ideal resolution in formal coordinates). Faithfully flat completion gives the corresponding properties locally. The same description holds along the curves and nonisolated intersections. Away from the central cycle the nilpotent thickening introduces no new underlying points.

Each isolated node is a section of the lifted transverse zero-dimensional intersection locally over $A$. Take an open neighborhood of each chosen node excluding the other intersection points of its two surfaces and all other surfaces. On this neighborhood replace the lifted union algebra by the direct sum of the two lifted branch algebras. Off the node section the branches are disjoint and this replacement identifies canonically with the lifted union algebra. Thus the replacements glue with the lifted union algebra on the complement of the chosen sections. This constructs a relative finite algebra $\mathcal B_A$, specializing to $\nu_*\mathcal O_{\widetilde Z}$, flat over $A$. Both local branch algebras have the relative Koszul resolutions. The unit $\mathcal O_{X_A}\to\mathcal B_A$ glues. Taking its homotopy fiber and tensoring with the lifted line bundle gives a perfect relative lift of $F$.

By the Atiyah–Kodaira–Spencer obstruction formula ([Huybrechts–Thomas](https://arxiv.org/abs/0805.3527), Cor. 3.4), this proves $a_F(\xi)=0$. Thus $S_\Theta\subseteq\ker a_F$. The polarization is nondegenerate and $\dim H^1(T_X)=16$. The contraction map to the six-dimensional $H^2(\mathcal O_X)$ is onto (the symplectic identification gives the antisymmetric part of the matrix). Hence $\dim S_\Theta=10$.

Together with §5 this proves the theorem. In particular, *all six* compensated bivector directions give linearly independent nonzero geometric evaluations in the kernel of semiregularity. The first-order lifting argument makes no claim about arbitrary higher-order noncommutative deformations.

## 7. Reproducing the finite checks

From the repository root, run the [standard library script](../checks/rank18.py) with Python 3.

```bash
python3 checks/rank18.py
```

It differentiates the two local complexes, checks the signs of their evaluation matrices, enumerates isolated edge pairs and computes the Hodge blocks over the rationals. For $d=3$ and $d=15$ the residual coefficients are $-12$ and $-24$. The reported geometric dimensions use the proofs of §§4–6. The script does not establish those geometric steps.
