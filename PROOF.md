# Exact derivation

## 1. Printed cyclic presentation

The symbol $X$ denotes a principally polarized abelian fourfold. We set
$x=[\Theta]$ and use the normalization $\int_Xx^4=24$.

For a transverse intersection of $k$ theta translates,

$$
\mathrm{ch}(O_k)=(1-e^{-x})^k.
$$

Apply inclusion-exclusion to $n\ge6$ cyclically indexed surfaces
$Z_i=D_i\cap D_{i+1}$ under the transversality hypotheses of §12.
There are $n$ adjacent pairs and $n(n-3)/2$ nonadjacent pairs. Only
the $n$ triples of consecutive edges use at most four divisors.
Their contributions cancel the $n$ distance-two pairs. Four distinct
edges require at least five divisors. This gives

$$
\mathrm{ch}(O_Z)
=n\mathrm{ch}(O_2)-n\mathrm{ch}(O_3)
-\frac{n(n-5)}2\mathrm{ch}(O_4).
$$

A partial normalization of $r$ isolated ordinary nodes adds $r[pt]=rx^4/24$
to $\mathrm{ch}(\nu_*O_{\widetilde Z})$.

## 2. The final twist variable

We keep the final theta twist as the variable $t$. We define

$$
K_{n,r,t}=
[O_X\longrightarrow\nu_*O_{\widetilde Z}]
\otimes O_X(t\Theta).
$$

We expand this expression exactly through degree four. This gives

$$
\begin{aligned}
\mathrm{ch}(K_{n,r,t})={}&1+tx
+\left(\frac{t^2}{2}-n\right)x^2\\
&+\left(\frac{t^3}{6}-nt+2n\right)x^3\\
&+\left(
\frac{t^4}{24}-\frac{nt^2}{2}+2nt
+\frac{n^2}{2}-\frac{55n}{12}-\frac r{24}
\right)x^4.
\end{aligned}
$$

## 3. Character of a point in the secant plane

We define

$$
\alpha=1-\frac d2x^2+\frac{d^2}{24}x^4,
\qquad
\beta=x-\frac d6x^3.
$$

The declared secant plane contains one rank-one class with first Chern
coefficient $t$. This class is

$$
\alpha+t\beta
=1+tx-\frac d2x^2-\frac{dt}{6}x^3
+\frac{d^2}{24}x^4.
$$

## 4. Uniqueness within integral theta twists

There is a short test that eliminates $d$ before solving for the counts.
Write $m_i=i![x^i]\mathrm{ch}(K_{n,r,t})$. On the rank-one secant,
$m_2=-d$ and $m_3=-dt$, so $m_3=m_1m_2$. Section 2 gives

$$
m_3-m_1m_2=(t^3-6nt+12n)-t(t^2-2n)=4n(3-t).
$$

Since $n>0$, this forces $t=3$ independently of the choice of nodes.
The same factorial-coordinate test appears in [Corollary G′](https://rstation.ai/problems/hodge_conjecture/papers/37/v4).
For the printed twist the defect is $8n$. The fourth coefficient must
still be checked. With $t=3$ its defect is $m_4-m_2^2=2n(4n-19)-r$.

The software obtains the twist directly from the intersection classes in
Section 1. For any rank-one character, multiplication by $e^{tx}$ changes
the cubic defect by $2t(m_2-m_1^2)$, with the moments on the right taken
before twisting. The slope here is $-4n$. The root and all five coefficients
are checked against the expanded formula.

For comparison, we can eliminate $n$ first. Matching degree two gives

$$
n=\frac{d+t^2}{2}.
$$

We substitute this value into the degree-three equation. We move all terms to
one side. The result is

$$
(t-3)(t^2+d)=0.
$$

Because $d>0$, the factor $t^2+d$ has no real root. Therefore, $t=3$ is the unique real solution.

It is also the unique integral twist by a power of the given theta line bundle.

We substitute $t=3$ into the degree-two result. This gives

$$
n=\frac{d+9}{2}.
$$

The degree-four equation determines $r$ uniquely:

$$
\begin{aligned}
r
&=3^4-12n\cdot3^2+48n\cdot3+12n^2-110n-d^2\\
&=81-74n+12n^2-d^2\\
&=(d+9)(2d-1).
\end{aligned}
$$

This result is the partial-normalization length printed in Section 12.

Together, the component count and node count agree with the proposed $O_X(3\Theta)$ correction.

Under this presentation and degree convention, they do not agree with the displayed $O_X(\Theta)$.

## 5. The printed and corrected characters

We insert the printed values of $n$ and $r$, and we keep $t=1$. This gives

$$
P_d=1+x-\frac{d+8}{2}x^2
+\frac{3d+28}{6}x^3
+\frac{d^2-80}{24}x^4.
$$

We tensor this class by $O_X(2\Theta)$. The result is

$$
e^{2x}P_d
=1+3x-\frac d2x^2-\frac d2x^3+\frac{d^2}{24}x^4
=\alpha+3\beta.
$$

## 6. Exact-target distinction

If the target is the older $\alpha+\beta$ character, the necessary additive correction is

$$
(\alpha+\beta)-P_d
=4x^2-\frac{2d+14}{3}x^3+\frac{10}{3}x^4.
$$

An exact derived autoequivalence of $D^b(X)$ does not produce this correction.

On an abelian fourfold, $\mathrm{td}(X)=1$. Therefore,

$$
\chi(E,E)=\int_X\mathrm{ch}(E)^\vee\mathrm{ch}(E).
$$

The self-Euler pairing of $\alpha+3\beta$ is $8d(d+9)$. The self-Euler pairing
of $\alpha+\beta$ is $8d(d+1)$.

## 7. Hodge-contraction consequence

Choose bases $e_i,y_i$ of types $(1,0),(0,1)$ with $x=\sum_i e_i\wedge y_i$.
Let $\iota_j$ be left contraction dual to $e_j$. Use operators
$A_{ij}=y_i\wedge y_j\wedge(-)$, $B_{ij}=y_i\wedge\iota_j$,
$C_{ij}=\iota_j\iota_i$. For $f(x)=\sum_{k=0}^4 c_kx^k$ their values are
$y_i\wedge y_j$ times $f,f',-f''$, respectively. In particular
$B_{ii}$ and $B_{ij}+B_{ji}$ vanish on $f$, accounting for ten directions
in the 16-dimensional mixed summand of $HT^2$.

For each $i<j$, take the remaining source triple
$(A_{ij}, B_{ij}-B_{ji}, C_{ij})$ and target basis
$y_i\wedge y_j$ times $(1,x,-x^2/2)$. Higher powers vanish by degree.
The block is

$$
D(f)=
\begin{pmatrix}
c_0&2c_1&-2c_2\\
c_1&4c_2&-6c_3\\
-2c_2&-12c_3&24c_4
\end{pmatrix}.
$$

The six target triples are independent. In a basis monomial, the indices
of the antiholomorphic factors left after removing the holomorphic indices
recover the pair $i,j$. The full target is
$H^{0,2}\oplus H^{1,3}\oplus H^{2,4}$, of dimensions $6+16+6$.
Thus the map has six such blocks and a ten-dimensional zero block.

For both characters the leading two-by-two minor is
$4c_2-2c_1^2=-2(d+9)$. Substitution gives the following nonzero
kernel vectors, in the stated source coordinates.

$$
v_{\rm printed}=(-d-4,-2,1),\qquad v_{\rm corrected}=(-d,0,1).
$$

Each block therefore has rank two. Total rank is $6\cdot2=12$ and
nullity is $10+6=16$.

### Why a twist preserves rank

The product rule gives $D(e^{ax}f)=L_aD(f)T_a$, where

$$
L_a=\begin{pmatrix}1&0&0\\a&1&0\\-a^2&-2a&1\end{pmatrix},
\qquad
T_a=\begin{pmatrix}1&2a&-a^2\\0&1&-a\\0&0&1\end{pmatrix}.
$$

Both matrices have determinant one. In particular
$T_2v_{\rm corrected}=v_{\rm printed}$.
The corrected mixed kernel is spanned by $C_{ij}-dA_{ij}$.
The contraction computation alone cannot decide whether these classes
evaluate to zero in $\mathrm{Ext}^2$. See [the separate local calculation](OBSTRUCTION.md).
