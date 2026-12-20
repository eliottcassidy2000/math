# Sextic pencils: a triple direction cannot coexist with two doubles

Fix a degree-six supported point P=(x,y) on a rational short Weierstrass cubic and keep all pencil observations on that same point. For s≥2 distinct rational pencil directions, the sharp pooled harmonic prime-field mass is
```
1/6 + 1/(2s).
```
For one pencil the bound is 1/2. This refines the [pair charging bound](https://github.com/eliottcassidy2000/math/blob/443797eee059974d92bc7380e4b90a08e1d77594/research/erdos-bsd-pencil-degree-four-sharp-two-exceptions.md) using [Neményi's unique triple direction](https://github.com/eliottcassidy2000/math/blob/67dead462e304ce657bdba837b35514ce2471286/research/nemenyi-bsd-cubic-pencil-one-exceptional-triple-direction.md) and a sign obstruction.

## Proof

Put K=Q(x,y). A pencil either generates K, has relative degree two (a double), or has relative degree three (a triple), by the cubic fiber bound. The prime-field harmonic mean for these cases is respectively 1/6, 2/6, 3/6. Each double gives a different involution of Aut(K/Q): an involution fixing a pencil is determined over its index-two fixed field and its nonzero displacement on (x,y) can be perpendicular to at most one rational direction. There is at most one triple.

If K is non-Galois, the automorphism group has order properly dividing six and so has at most one involution. A cyclic Galois sextic also has at most one. The remaining case is a Galois S₃ sextic. There can be three doubles, but if there is a triple the pencil value lies in the unique quadratic subfield. Define the alternating trace
```
A(z) = Σ_(σ∈S₃) sgn(σ) σ(z).
```
It vanishes on every element fixed by a transposition: pair the terms indexed by σ and στ. It does **not** vanish on the triple value z, since there it is 3(z−z′) with z′ the other quadratic conjugate. Now two distinct double pencil values, being fixed by transpositions, would give A(x)=A(y)=0 by solving the two independent rational linear equations. That contradicts the nonzero alternating trace of the triple. Hence with a triple there is at most one double.

The largest total excess over s primitive pencils is therefore three units of 1/6: either three doubles, or one triple and one double. This proves the numerical bound. More generally the same sign-projector test works in any Galois field with a quadratic character whenever the two involutions fixing candidate pencils are both negative under that character. A single pair of nonparallel killed pencil values then annihilates the sign component of both coordinates.

## Sharp example and distinction from marginal aliases

On E:y²=x³+3 take P=(∛2,√5). The coordinates have degrees three and two and their compositum has degree six (the degree is divisible by both three and two, and at most six). The horizontal y is a triple and the vertical x is a double. Any menu containing both attains the bound. The single horizontal pencil attains 1/2. The sign calculation is a different use of a named character from [the named Frobenius-sector calculation](https://github.com/eliottcassidy2000/math/blob/7efcf390dce1c05fd2a20c87e8178b2878dba898/research/gauss-bsd-rationality-named-sector-double-coset.md): here it forbids a proposed menu on one point rather than replacing its joint sector by a product of marginals. It does not supply the Chapter 15 sector comparison that would apply the bound.
