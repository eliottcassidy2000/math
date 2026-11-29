# Arithmetic upgrade: the two genus-five curves have different rational ranks

**CITED:** the two rational Mordell–Weil groups and the non-torsion
divisor, from Gross–Rohrlich. **PROVED deductions:** exact torus
fiber degrees, plane boundary links, and the binary Jacobian group
comparisons below. The companion [main note](README.md) proves the
common binary zeta function.

## The rank difference is on the actual two curves

In the notation of the main note set $T=1-u$. The unit-gap curve
is $w^{11}=T(1-T)^2$, of Fermat type $(1,2,8)$; the torus-knot
companion is $w^{11}=T(1-T)$, of type $(1,1,9)$.
[Gross–Rohrlich, §4, table following Proposition 4.1](https://doi.org/10.1007/BF01403161)
gives respectively $\mathbb Z\times C_{11}$ and $C_{11}$ as the
abstract rational groups of their Jacobians. These are unconditional
algebraic ranks, not obtained by assuming BSD. Both Jacobians are
absolutely simple in characteristic zero: the only possible
nontrivial CM-type stabilizer in their Lemma 1.6 has order three,
and cannot occur mod 11. See also [Koblitz–Rohrlich](https://doi.org/10.4153/CJM-1978-099-6).
Thus over characteristic zero they do not decompose into elliptic
pieces, whereas over $\mathbb F_{32}$ both are isogenous to an
elliptic fifth power. Equal dimension, rational torsion, and all
binary point counts do not determine rational rank.

An explicit infinite-order *divisor class* is the image of the
quadratic Fermat pair in Gross–Rohrlich, Theorem 2.1. With
$\xi+\xi^{-1}=1$ and $\xi$ primitive of order six, its two points
in the original torus are $(-1,\xi)$ and $(-1,\xi^{-1})$.
Indeed $y^7+y^5=1$ there. The map from the Fermat cover is
$(a,b)\mapsto (T,w)=(a^{11},ab^2)$; it carries $(\xi,\xi^{-1})$
to $(\xi^{-1},\xi^{-1})$. Subtract twice the branch point over
$T=\infty$ from the conjugate pair. The resulting class is
non-torsion, with no claim that it is a primitive generator.

## No rational torus point, and a sharp degree for rational output fibers

For either $k=1,2$, write $T=a/b\in\mathbb Q\setminus\{0,1\}$
in lowest terms. Then $w^{11}=a(b-a)^k/b^{k+1}$; the three
factors $a,b-a,b$ are pairwise coprime. If the right side is
an eleventh power in $\mathbb Q$, valuations imply that
all three factors are signed eleventh powers. This would
give a nontrivial rational point of the Fermat curve of
degree 11, excluded by [Gross–Rohrlich, §5](https://doi.org/10.1007/BF01403161).
So each smooth curve has just three rational points, its
ramified boundary, despite one Jacobian having positive rank.

More precisely every rational nonbranch target has a geometric
fiber consisting of 11 points of degree 11, in one arithmetic
orbit. The same argument guarantees some prime where the
valuation of the Kummer radicand is nonzero mod 11. Any local
field containing a root has ramification degree divisible by 11,
since the valuation of the root has denominator 11. This gives
the degree lower bound and the polynomial gives the upper bound.
The splitting field has group $C_{11}\rtimes C_{10}$: adjoining
$\zeta_{11}$ has degree ten coprime to eleven, and the quotient
acts by all multipliers on the root-of-unity kernel.

For the literal Catalan output $(9,8)$ one lift is
$(x,y)=(2\beta^{-10},\beta^6)$ where $\beta^{11}=3/2$;
indeed the two monomials evaluate to 9 and 8. The coordinates
recover $\beta=y^2/(3/2)$. The other lifts multiply the two
coordinates by $(z^2,z)$ with $z^{11}=1$.

## Plane knots versus the normalization

The original plane closure is
$x^2y^7-x^3y^5z-z^9=0$. On the affine torus let $t=x^2y^7$.
Then $x^{11}=t^{-5}(t-1)^7$ and $y^{11}=t^3(t-1)^{-2}$.
Above $t=0,1,\infty$ the normalized orders of $(x,y)$ are
$(-5,3),(7,-2),(-2,-1)$ respectively. At $[1:0:0]$, the
coordinates $(y/x,1/x)$ give a $(5,8)$ cusp and a smooth
branch with orders $(1,2)$. They meet with multiplicity five:
the smooth graph has second coordinate of order two in the
first, and pulling back along the cusp gives minimum of
orders 5 and 16. At $[0:1:0]$ the coordinates $(x/y,1/y)$
give orders $(9,2)$, a $(2,9)$ cusp. Coprimality in each case
gives a single Puiseux pair. These are knots of the **original
plane model**, not the $(2,11)$ companion cusp from the main
note. Their delta contributions, counting the branch
intersection, are $14+4+5=23$. There are no affine singularities,
because the curve misses the axes and the exponent map is étale
in characteristic zero on the torus. Plane arithmetic genus 28
therefore drops to geometric genus 5.

## The finite groups, not just their orders

For either binary Jacobian, the common Frobenius polynomial
$X^{10}+32$ gives $F^{10}=[-32]$ by Cayley–Hamilton and
faithfulness on a rational Tate module. Hence
$J(\mathbb F_{1024})=J[33]\cong C_{33}^{10}$.
Over $\mathbb F_{32}$ the point group lies inside this group
and its order is $33^5$. Because 33 is squarefree, it must
be $C_{33}^{5}$. More generally, on $J[11]$ the Frobenius
characteristic polynomial is $X^{10}-1$, with ten distinct
roots in $\mathbb F_{11}$. The fixed space of $F^m$ consequently
has dimension $\gcd(10,m)$ at every binary extension degree $m$.
This counts actual divisor-class directions, not just the
inverse-pair labels on the knot's mod-two homology.

The first good **prime field** distinguishing the two curves
is $\mathbb F_{23}$. For primes below 23 other than the bad
prime 11, the eleventh-power map is bijective and both counts
are $p+1$. At 23 count one point at infinity and sum the
eleventh-root multiplicities for $u^k(1-u)$ over the 23 values
of $u$. This gives 3 for the knot companion and 36 for the
unit-gap curve. In the companion no nonbranch base values
pass; in the unit-gap model $u=15,16,17$ pass, each with eleven
points. These happen to be the repository's first three-square
Hamiltonian window; the residue test here is for $u^2(1-u)=±1$
modulo 23, not a deduction from square-sum adjacency. This is a
first distinguishing finite observation,
not a rank test.
