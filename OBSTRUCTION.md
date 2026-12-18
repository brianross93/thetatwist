# What the crossings detect

Consider the complex $F$ in [the proof](PROOF.md), with the corrected
twist, over the complex numbers. Take $d\ge3$ odd and impose the
intersection hypotheses of Markman's §12. All ranks below refer to the
**fourfold**. Write $H=\sigma_F\circ\mathrm{ev}_F$ under HKR.

| Hypothesis | Conclusion | Evidence |
| --- | --- | --- |
| §12 intersections | The weaker injectivity condition fails | Prior work and the one-point test below |
| Same | $16\le\mathrm{rank}(\mathrm{ev}_F)\le18$ | Four local directions and ten lifted deformations |
| Smooth theta divisor and general translates | Proposed exact rank $18$, defect $6$ | Two-point argument below, pending independent review |

The one-point obstruction is known. See [rStation 37 v4, Corollaries G′ and G″](https://rstation.ai/problems/hodge_conjecture/papers/37/v4)
and [Bhattacharjee–Bhattacharya, Lemmas 18–19, Theorem 30 and Remark 19](https://www.preprints.org/manuscript/202611.0672).
The latter theorem states the odd squarefree case. We use the two local
tests for all the odd integers in §12. The proposed two-point argument
concerns the **dimension** of the failure. We make no priority claim.

## 1. Which kernel matters?

By the diagram in [Markman, Lemma 11.3](https://arxiv.org/pdf/2509.23403v2#page=20)
and [Huang, Theorems A–B](https://arxiv.org/abs/2011.10207),
$H$ is contraction with the Chern character. The Todd correction is
trivial on an abelian variety. Hence

$$
\delta=\dim(\mathrm{im}(\mathrm{ev}_F)\cap\ker\sigma_F)
=\mathrm{rank}(\mathrm{ev}_F|_{\ker H})
=\mathrm{rank}(\mathrm{ev}_F)-12.
$$

Question 11.4 asks whether a deformation theorem holds under a weaker
hypothesis. Here we test that hypothesis, $\delta=0$, on one family.

[Section 7](PROOF.md#7-hodge-contraction-consequence) gives ten symmetric
directions and six classes $C_{ij}-dA_{ij}$ in $\ker H$. The latter
project isomorphically to the constant bivectors $\bigwedge^2 V$,
$V=T_0X$. A local test can use **any** value of a bivector at a point
because translations identify all tangent spaces. The compensating
$H^2(\mathcal O_X)$ class vanishes on affine opens. A line bundle twist is
locally trivial. Thus a nonzero local bivector product on the derived
fiber already detects a nonzero global evaluation of a Hodge-kernel class.

## 2. One crossing

Of the $\frac{n(n-5)}2$ unordered pairs of cyclic edges at cyclic distance
at least three, each gives 24 isolated crossings. Distance two gives a
third surface through the intersection, so is excluded. After separating
$r$ crossings there remain

$$
12n(n-5)-r=(d+9)(d-2)>0.
$$

For $d=3$ the numbers are 72 total, 60 separated and 12 left.

Take completed local coordinates $(x,y,z,w)$ in which the two branches
have ideals $(x,y)$ and $(z,w)$. Write $u=(-y,x)^T$, $v=(-w,z)^T$.
At an unseparated point the complex resolves the product ideal, since
the intersection of the two coordinate ideals is their product. Tensoring
their two free resolutions gives the differentials

$$
R \xrightarrow{\binom{v}{-u}} R^4
\xrightarrow{[u\otimes I_2,\ I_2\otimes v]}R^4,
$$

where the first arrow stacks the two columns $v,-u$. At a separated
point resolve both branch quotients and cancel the diagonal unit in the
cone. This gives

$$
R^2\xrightarrow{\mathrm{diag}(u,v)} R^4
\xrightarrow{(x,y,-z,-w)}R.
$$

For either complex denote the left matrix by $N$ and the right by $M$.
The trivial connections in these free bases represent the contracted
Atiyah class by differentiating the differentials, up to a common sign.
The two signs cancel in a product. On the residue field all differentials
are zero. The degree-two product on this fiber is
$(\partial_i M)(\partial_j N)$, already alternating by differentiating
$MN=0$ twice. A null-homotopic map would induce zero here.
With $\pi_{ij}$ the coordinates of a bivector, the two outputs are

$$
\begin{aligned}
U(\pi)&=(\pi_{24},-\pi_{23},-\pi_{14},\pi_{13}),\\
S(\pi)&=(-\pi_{12},\pi_{34}).
\end{aligned}
$$

In particular one unseparated point gives four independent images.
This proves $\delta\ge4$. No dimension count of the full Ext group is
needed. A vanishing fiber product by itself would not prove global
vanishing.

## 3. Why the other ten directions lift

For a symmetric direction $\xi\in H^1(T_X)$ we have
$\xi\mathbin{\lrcorner}x=0$. On the associated first-order deformation,
each line bundle $\mathcal O_X(D_i)$ and the final twist lift because their
first Chern classes are multiples of $x$. The sections lift by
$H^1(\mathcal O_X(D_i))=0$ (Kodaira vanishing). At each point the at most
four divisor equations through it extend to relative formal coordinates
by transversality. In these coordinates the union is defined by the same
squarefree monomial ideal over the dual numbers, so it is flat.

Each selected transverse fourfold intersection lifts to a section.
Near this section replace the union algebra by the direct sum of the two
branch algebras. The natural map is an isomorphism away from the section,
so these local replacements glue. The lifted sheaf is flat and locally
has a finite free resolution by base change of the monomial resolution
or the two branch resolutions. Taking the lifted map from the structure
sheaf and the line twist gives a perfect lift of $F$.
The Atiyah obstruction therefore vanishes by
[Huybrechts–Thomas, Corollary 3.4](https://arxiv.org/pdf/0805.3527#page=14).
See also the proof of Corollary 9 in the [preprint](https://www.preprints.org/manuscript/202611.0672).
This accounts for ten dimensions of $\ker\mathrm{ev}_F$, proving the upper
bound $28-10=18$.

## 4. Proposed two-point argument for general translates

Assume additionally that $\Theta$ is smooth and choose translates in a
dense Zariski open subset as described below. The aim is to detect all
six compensated bivectors for **every** permitted choice of separated
points. Ranks at different points cannot simply be added because their
coordinate frames differ.

Pick an unseparated $p$ on $Z_i\cap Z_j$. In the frame of conormals
$(a,b,c,e)$ of $D_i,D_{i+1},D_j,D_{j+1}$ at $p$, let $v_1,\ldots,v_4$
be the dual tangent basis. The first test leaves only

$$
L=\langle v_1\wedge v_2,\ v_3\wedge v_4\rangle.
$$

Shift both edges by one. Their distance remains at least three, so
$D_{i+2},D_{j+2}$ are distinct fresh translates, even for $n=6$.
Take $q$ on the shifted intersection. Via translation use a common $V$
at both points. In the new frame $(b_q,h,e_q,k)$ the conormals $b_q,e_q$
belong to the shared divisors and $h,k$ to the fresh ones. A separated
$q$ tests $b_q\wedge h,e_q\wedge k$. An unseparated $q$ tests, among
others, $b_q\wedge k,e_q\wedge h$ up to sign. We want both pairs to be
independent on $L$.

**Incidence calculation.** Fix the four translates through $p$ and
put $Y=D_{i+1}\cap D_{j+1}$. This smooth surface is connected by the
Koszul resolution and Kodaira vanishing (use Serre duality for negative
twists), hence irreducible. The incidence of $q\in Y$ and two fresh
translates through $q$ is $Y\times\Theta\times\Theta$, irreducible of
dimension eight. Indeed, choosing a point of $\Theta$ determines the
translation taking it to $q$. The Gauss map of smooth $\Theta$ to
$\mathbb P(V^*)$ pulls back $\mathcal O(1)$ to the ample normal bundle
$\mathcal O_\Theta(\Theta)$ by the conormal sequence. It is thus finite
and surjective. Both fresh conormal lines can be chosen freely.

To show nonvanishing of the minors on this incidence space only,
specialize to $q=p$, $h=a+c$, $k=a+2c$. The two pairs restrict to
diagonal matrices up to signs on the displayed basis of $L$, with
absolute determinants 2 and 1. The new conormals also give a frame.
This specialization is **not** an admissible six-divisor arrangement.
It tests polynomial nonvanishing before removing the coincidences.

Failure of either independence test or the frame condition is therefore
a closed locus of dimension at most seven. Its image in the eight-dimensional
space $X^2$ of fresh translates is proper. General fresh translates meet
$Y$ in 24 transverse points and all of them pass both tests. Allowing the
original four translates to vary adds 16 parameters and only finitely
many choices of $p$. The other translates add $4(n-6)$ parameters.
The bad incidence thus has dimension at most $4n-1$. Excluding the
closures of its images for the finitely many edge pairs gives the
claimed open set inside the §12 configurations.

On that open set the joint test is injective on the six-dimensional
bivector summand. Together with Section 3 this gives the proposed values
$\delta=6$ and $\mathrm{rank}(\mathrm{ev}_F)=18$. The argument does not
give this exact rank for special translates or singular theta divisors.

## Reproduction and scope

Run `PYTHONPATH=src python3 -m thetatwist.crossings`. The script differentiates
the two linear complexes by evaluation on basis vectors. It checks the two
local ranks and both joint ranks at the specialization. The tests also
check that repeating the same local map gives rank four. The incidence
argument and deformation theory are mathematical arguments, outside the
software checks.

The [earlier experimental branch](https://github.com/brianross93/thetatwist/blob/f1cc62ba27cd09874d5734b72fa0f7e389531561/experiments/section12_instantiation/MARKMAN_MAIN_LANE_STATUS.md)
also studies a modified complex with Hartshorne–Serre data. Applying
this obstruction to that model would require identifying its local
derived fibers and jet actions with the ones above. Matching a Chern
character alone does not identify those maps.
