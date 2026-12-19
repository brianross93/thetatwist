# Theta Twist

This repository gives an exact check of a cyclic theta-divisor construction.
It examines Section 12 of Eyal Markman's *Secant sheaves and Weil classes on
abelian varieties* ([arXiv:2509.23403v2](https://arxiv.org/abs/2509.23403v2)).
The calculation uses exact rational arithmetic.

## Proposed correction

We put $\mathcal O_X$ in degree zero. For every odd $d\ge 3$,
the printed character misses the secant condition in degree two by
$-4\Theta^2$. The normalization count affects only degree four.

The final twist changes as follows.

$$
\boxed{\mathcal O_X(\Theta)\longrightarrow\mathcal O_X(3\Theta)}.
$$

After this change, the object lies in the stated secant plane.
The tensor product with $\mathcal O_X(2\Theta)$ gives the same correction.
After this correction, the Chern character is

$$
1+3\Theta-\frac d2\Theta^2-\frac d2\Theta^3
 +\frac{d^2}{24}\Theta^4
=\alpha+3\beta.
$$

This character lies exactly in the claimed plane:

$$
\mathrm{span}\left(
e^{\sqrt{-d}\Theta},e^{-\sqrt{-d}\Theta}
\right).
$$

Within the stated cyclic presentation, this is the unique integral
theta-twist correction. The variable $n$ is the number of components. The
variable $r$ is the partial-normalization length. The variable $t$ is the final
integral theta twist.

The quickest check uses $m_k=k![x^k]\mathrm{ch}(K)$ with $x=[\Theta]$.
Every rank-one character in the plane has $m_3=m_1m_2$. Here

$$
m_3-m_1m_2=4n(3-t).
$$

Thus the twist is forced as soon as $n>0$. See
[the derivation and related work](PROOF.md#4-uniqueness-within-integral-theta-twists).
Eliminating $n$ instead gives

$$
n=\frac{d+t^2}{2},\qquad (t-3)(t^2+d)=0.
$$

For $d>0$, the equation has only one real solution: $t=3$. Therefore, $t=3$
is also the only integral solution. The top-degree equation then gives

$$
n=\frac{d+9}{2},\qquad r=(d+9)(2d-1).
$$

Section 12 already uses these two numerical values. Thus, both printed values
agree with the proposed $3\Theta$ correction.

For $d=3$, the exact computation is

$$
(1,1,-11/2,37/6,-71/24)e^{2\Theta}
=(1,3,-3/2,-3/2,3/8)=\alpha+3\beta.
$$

## Additional checks

The program computes the four twist and dual candidates exactly.
It records the arguments for shifts, translation, degree-zero tensor
products, the Todd convention, pullback and parameter changes as text.
The independent finite-difference calculation starts with the intersection
classes and solves for the twist before checking the full character.

The degree-two equation gives two nondual line-twist candidates. Only the
candidate with the additional $+2\Theta$ twist also satisfies the degree-three
and degree-four equations. Dualization gives the related
$\alpha-3\beta$ solution.

The twist preserves the normalized characteristic class.

$$
\kappa(E)=\mathrm{ch}(E)
\exp\left(-c_1(E)/\mathrm{rank}(E)\right).
$$

The Hodge-side contraction has the same rank before and after the correction.
In both cases, the rank is $12$, and the kernel dimension is $16$. Only the
mixed witness changes. For $d=3$, the witness is

$$
C_{ij}-3A_{ij}.
$$

## What happens at a crossing

An unnormalized transverse double point detects four independent directions
in the Hodge kernel. Thus the corrected object fails the weaker injectivity
condition in Question 11.4. For the prior proofs, the two local complexes,
and a proposed argument detecting all six mixed directions for general
translates satisfying the intersection hypotheses, see [OBSTRUCTION.md](OBSTRUCTION.md).
The Python certificate covers the character and contraction only.

## The separate $\alpha+\beta$ construction

The repaired Section 12 theta-cycle has character $\alpha+3\beta$. It does not
have the $\alpha+\beta$ character of the older genus-four Jacobian construction.
That construction appears in Example 8.2.3 of
[arXiv:2502.03415v2](https://arxiv.org/abs/2502.03415).

No exact derived autoequivalence of $D^b(X)$ can identify these two classes.
Derived autoequivalences preserve the Euler pairing. Their self-Euler pairings
are

$$
\chi(\alpha+3\beta,\alpha+3\beta)=8d(d+9),\qquad
\chi(\alpha+\beta,\alpha+\beta)=8d(d+1).
$$

At $d=3$, these values are $288$ and $96$. The older $W_2$ construction
realizes $\alpha+\beta$ exactly. It remains a separate construction.

## Reproduce the results

These checks require only the Python standard library. Run the commands below from the repository root.

```bash
PYTHONPATH=src python3 -m thetatwist --d 3
PYTHONPATH=src python3 -m unittest discover -s tests -v
```

Use this command to rebuild the committed JSON result and its SHA-256
manifest.

```bash
PYTHONPATH=src python3 -m thetatwist --d 3 --write-results results
```

[PROOF.md](PROOF.md) contains the full coefficient derivation.
[results/d3_certificate.json](results/d3_certificate.json) contains the
generated machine result.

Run the local fiber calculations separately with
`PYTHONPATH=src python3 -m thetatwist.crossings`. In PowerShell, first set
`$env:PYTHONPATH = "src"` and use `python` in place of `python3`, omitting
the environment prefix.

The [Lean 4 project](lean/ThetaTwist.lean) treats the polynomial part over
the reals, starting from the inclusion-exclusion formula. With elan installed,
run `cd lean`, `lake exe cache get`, then `lake build`. The geometric inputs,
contraction and local obstruction are outside this formalization.

## Product towers at $d=3$

The [research note and scripts](experiments/towers/README.md) study a separate
family on products of four elliptic curves. At absolute multiplicity at most
ten, six vectors survive the character and extension tests. The note proposes
a trace argument excluding those six and examines where it stops at five
point factors. The optional search uses SymPy and NetworkX.

## External attribution

The-Anh Vu-Le's [Lean project report, §10](https://github.com/vltanh/lean4-markman25-hodge-abelian-fourfolds/blob/b36a3b9feb8f9808a85e6254ebdccaf98cb82535/REPORT.md#L719-L725)
credits B. L. Ross and this repository for the correction. It records an
independent calculation in the H8 archive and a recomputation by the project.
See [REFERENCES.md](REFERENCES.md) for related work.

## Citation and license

[CITATION.cff](CITATION.cff) contains the citation metadata. The repository
uses the [MIT License](LICENSE).

## Scope

The correction concerns the stated cyclic presentation. The local calculation
tests the weakened hypothesis on that object. It does not decide the general
deformation implication of Question 11.4 or prove a case of the Hodge conjecture.

Cyclic divisor indexing does not define an effective cyclic group action
without separate geometric data.

Brian L. Ross prepared the original coefficient correction independently.
This is a personal project. The proposed correction makes no claim about
the author's intent. The v0.2 additions include AI-assisted derivations
and code. The proposed generic rank argument awaits external review.
