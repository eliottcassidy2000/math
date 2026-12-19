# Uniform global multiplicity per named higher-full coefficient pair

Euler's [superlinear return gap](https://github.com/eliottcassidy2000/math/blob/b54c4222e318b7c4b290e1557416bbd55dca6686/research/erdos-higher-full-superlinear-return-gap.md) bounds the spacing of repeated named coefficient pairs. There is also a finite **coefficient-uniform** cap on how many times any pair can ever return. For every fixed r≥3 and offset h≥1,
```
# { (u,v) ∈ Z_(>0)^2 : B v^r − A u^r = h } ≪_(r,h) 1
```
uniformly over positive A,B. Consequently, with bounded discarded cofactors, outliers whose two named remainder heights are at most Y₀,Y₁ number O_(r,k,h)(Y₀Y₁) **over all positive starts**, not O(Y₀Y₁ log log X) through X. This does not bound outliers whose coefficients grow with their start.

## Irreducible and reducible forms require different tests

Divide out c=gcd(A,B) (if c∤h there are no solutions). The primitive binary form F(U,V)=(B/c)V^r−(A/c)U^r is squarefree as a product of linear forms over the algebraic closure, because A,B are nonzero. If F is rationally irreducible, divide each solution's coordinates by g=gcd(u,v); then g^r divides h/c. For each of these finitely many g, the [Bombieri–Schmidt uniform primitive-solution bound](https://eudml.org/doc/143445) applies at degree r and right-hand side h/(cg^r). There are boundedly many solutions depending only on r and h, even when the coefficients grow.

For reducible F, split it as G H with integer, nonconstant, coprime homogeneous forms (Gauss's lemma). Each integer value G(u,v)=d is a nonzero signed divisor of h/c, and H(u,v)=h/(cd). For a fixed d the curves G−d=0 and H−h/(cd)=0 have no common component: the highest homogeneous part of a common nonconstant factor would divide both G and H. Bézout gives at most deg G·deg H complex points and hence at most that many integer points. Sum over the finitely many signed divisors. In particular no irreducibility assumption and no ambient height cutoff is needed for the stated uniform count.

## Apply to the fixed arithmetic bank

At two marked sites, the site coefficients are the bounded discarded cofactor times the weighted remainder core. The [weighted core count](https://github.com/eliottcassidy2000/math/blob/f662cc30ffb42a6cf759c7fa1c5e4f76b8f47370/research/erdos-higher-full-retained-fraction-uniform-count.md) gives O(Y_i) possibilities per site, and each ordered pair gives one equation of the above type. This removes the dyadic-band multiplicity cost. It also shows that on any unbounded sequence of fixed-fraction outliers, for each prescribed pair of sites the maximum of their two remainder heights tends to infinity. It supplies no rate in the start and does not force a single fixed site to be large on every start.

The two tests complement each other: the [integer cross-determinant](https://github.com/eliottcassidy2000/math/blob/b54c4222e318b7c4b290e1557416bbd55dca6686/research/erdos-higher-full-superlinear-return-gap.md) gives spacing, while the Thue/Bézout split caps count independent of height. The [largest-coordinate rounding lemma](https://github.com/eliottcassidy2000/math/blob/24d37cd8b5014c8d94c65480b56bcad9467aab02/research/erdos-higher-full-short-window-largest-coordinate-switch.md) instead counts changing coefficients in a short window. The [signed Pell mark obstruction](https://github.com/eliottcassidy2000/math/blob/98bedd1f7109bd43a50ce5c143a8afed2e48eecc/research/erdos935-pell-mark-signed-cycle-obstruction.md) is a reminder that r=2 can support an infinite orbit for one coefficient pair, so the threshold r≥3 matters. None of these fixed-bank results settles the pointwise block problem.
