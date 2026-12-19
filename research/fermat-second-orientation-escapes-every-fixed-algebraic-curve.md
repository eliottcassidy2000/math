# A second Fermat orientation must escape every fixed algebraic curve

This is a uniform obstruction to a construction, not a proof that every Fermat rung past four is composite.

Put $X_n=2^{2^{n-1}}$ for $n\geq 2$. On the surface $a^2+b^2=X^2+1$, a canonical point above $X_n$ comes from $(X_n,1)$ by signs and interchange. **Theorem.** Every fixed algebraic curve on the surface over $\mathbb Q$ contains only finitely many *noncanonical* integral points with $X=X_n$. Consequently, a fixed algebraic formula (even finitely many branches or charts) cannot supply second orientations at infinitely many Fermat rungs. If such orientations occur at infinitely many rungs, any choice of one at each is Zariski dense on the surface.

Start from the [observation/gluing atlas, C02](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). The proof combines the [Gaussian norm of a Farey edge](./fermat-first-25-farey-gauss-eisenstein-norm-divisor-ghost-triangles.md) with the [fixed rational-ray height fence](./fermat-rational-ray-height-fence.md) and the [named Collatz multiplier corridor](./fermat-offset-fixed-collatz-word-power-sieve.md). The cut here is dimensional: unlike the latter finite congruence corridor, an algebraic curve forces all the marked data to share a single function field.

## 1. Gluing both ends of the dyadic register

Suppose such a curve carries infinitely many noncanonical points. Discard components with constant $X$ and their finitely many points; pass to a geometrically irreducible component with infinitely many rational points. Such a component descends to $\mathbb Q$: otherwise the rational points lie in its intersection with a distinct conjugate, a finite set. Normalize and take the smooth projective completion $C$. Adjoin the coordinate $1/X$. The lifted points are $S$-integral for a fixed finite $S$ containing 2: one can omit finitely many singular points, and the normalization is finite over the affine chart, so integral generators remain $S$-integral after clearing fixed coefficient denominators. The deleted points include every zero and every pole of $X$, as well as poles of either leg.

By [Siegel–Mahler](https://link.springer.com/article/10.1007/s00209-022-03030-7), $C$ must have genus zero with at most two geometric deleted points. A nonconstant $X$ has at least one zero and one pole. Therefore there is exactly one of each, both rational (each is Galois invariant). Choose a rational parameter $T$ with zero and pole there. Then
$$
 X=cT^m,\quad m>0,\qquad a,b\in\mathbb Q[T,T^{-1}].
$$
Rescale $T$ by its value at any retained point with $n_0\ge2$, so that $c=2^e$, with $e=2^{n_0-1}$ an even power of two. Thus all finite charts reduce to a single multiplicative clock, but with its *actual* scale fixed by a point.

## 2. The two Gaussian factors cannot be split across that clock

Set $Z=a+ib$. At $T=0$, the orders of $Z$ and its coefficient conjugate are equal. Since their product is $1+2^{2e}T^{2m}$, those orders are zero. So $Z,\bar Z\in\mathbb Q$i$[T]$ and
$$
 Z\bar Z=(2^eT^m+i)(2^eT^m-i).
$$
Both displayed factors are irreducible over $\mathbb Q$i$$, by the [Vahlen–Capelli binomial criterion](https://pub.math.leidenuniv.nl/~stevenhagenp/GaloisTheory.pdf#page=43). For an odd prime $q\mid m$, the valuation of $\pm i/2^e$ at $1+i$ is $-2e$, not divisible by $q$. For $2\mid m$, $2^e$ is a rational square and neither $i$ nor $-i$ is a square in $\mathbb Q$i$$. The possible exceptional fourth-power condition is already excluded because (-4=$1+i$^4). The two factors are conjugate, distinct, and nonassociate. Equal degrees on the two sides of conjugation now imply $Z=\eta(X\pm i)$, where (\eta\in\mathbb Q$i$) and $\eta\bar\eta=1$.

Write $\eta=(u+iv)/D$, $\gcd(u,v,D)=1$, $D>0$. For integral legs at a rung, the two linear congruences imply $D\mid u(X^2+1)$ and $D\mid v(X^2+1)$, hence $D\mid X^2+1$. Distinct Fermat numbers are coprime (use $F_j-2=\prod_{k<j}F_k$). Thus infinitely many integral points force $D=1$, when (\eta\) is a Gaussian unit and the curve supplies only canonical orientations. Contradiction.

The surface itself is irreducible, for example $Z\bar Z=X^2+1$ after base change with $Z,\bar Z$ independent coordinates. Thus any proper closed subset is a finite union of curves and points, giving the density assertion.

## How to use the obstruction

* A bounded family of offsets, a fixed ratio, or a fixed polynomial relation in ($X,a,b$) that cuts the surface properly cannot give the uniform construction. This also rules out fixed-degree algebraic *functions with fixed coefficients* of any fixed finite set of previous rungs: adjoining a fixed number of earlier rungs is only a finite algebraic cover of the $X$-line; the image of a fixed algebraic branch is still a curve.
* A single Berggren template with finite, fixed prefix and suffix and only one free repeated block is insufficient. In Euclid coordinates the repeated block is a fixed $2\times2$ integer matrix of determinant ±1. Split powers into even and odd: Cayley–Hamilton shows each parity lies on a fixed conic orbit, a line, or a finite set. In the line case use Jordan form; for two distinct eigenvalues the product of the eigen-coordinates is constant because the squared block has determinant 1. These statements descend to a polynomial relation over $\mathbb Q$ (use the invariant binary quadratic determinant “det(v,B²v)” for a nonscalar block). Fixed prefix/suffix preserve algebraicity. Pull back that proper relation in the legs to the surface and apply the theorem. This is the one-free-block obstruction, not an exclusion of variable words.
* The interpretation is about integral lifts, not the existence of rational points: the surface admits plenty of rational rotations. The fixed shared denominator can survive at **at most one** rung unless it is 1. Unlimited levels would have to change the lift, not just the chart. Two independent unbounded Berggren runs are not excluded by the theorem: their algebraic closure can be two-dimensional. No density or existence claim about actual second orientations follows.

The result sits between two same-session companion bounds: [Hadamard's exact rational denominator growth](https://github.com/eliottcassidy2000/math/blob/c85d9240cd76ff3b0481297e0892abed1bf2825b/research/hadamard-fermat-marked-dyadic-height-exact.md) is at one rung and growing precision, whereas [Gauss's signed-digit fence](https://github.com/eliottcassidy2000/math/blob/c46f2285d375f34be49048f872294f5a5b31e7c5/research/gauss-fermat-second-orientation-signed-digit-fence.md) allows digit positions to vary and charges the number of terms. The theorem here allows arbitrary coefficients and algebraic functions, but fixes the curve across rungs.
