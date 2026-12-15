# A cubic multiplier threshold, and forms that need all d Euler orders

The [quadratic fixed-axis repair](https://github.com/eliottcassidy2000/absolute-shtuka/blob/aa8a5d69d81c69d59044eecbd0651a7cf46ed3bd/sources/project11-roth-fixed-axis-quadratic-exact-multiplier-support.md) needs common multiplier degree three in its first-two-jet bank. Here is an exact degree-six cubic, and a different family showing that the general bound of d Euler orders cannot be shortened, even if multiplier degrees are unrestricted.

## Exact order before exact support

Let f∈Q[t] be squarefree, of degree d with f(0)≠0, and put L=tf′/f, D=t∂/∂t. Use marks J=H+Σ A_j(t)^p D^jH at a fixed good prime, where H is the [named first carry](https://github.com/eliottcassidy2000/absolute-shtuka/blob/97d3a7736da138f24e136d40dffc21aafc5c37b7/sources/project11-roth-prime-independent-fixed-axis-carry-repair.md). At a unit nonroot, DJ=−f^p Σ A_j^p D^jL. Let m₀ be the largest order of vanishing of DL at any **nonzero nonroot** over the algebraic closure, taking m₀=0 if there are none. The least highest jet index that works at every prime-field unit slope for all sufficiently large good primes is **m₀+1**.

Indeed successive Euler differentiation drops the order at such a point by one; the leading coefficient is multiplied by a nonzero integer times the slope. If the bank is too short, all its entries vanish on the whole irreducible factor of that point. That factor has roots in the prime field for infinitely many primes by Schur's polynomial-prime-divisor argument, excluding finitely many primes from the fixed resultants. Conversely take C_j=f^(m+1)D^jL for 1≤j≤m, m=m₀+1. They have no common zero outside t f=0, and C_m is nonzero at every root of f, since its Euler pole order is exactly m+1 there. Their gcd is therefore a scalar times a power of t. Bézout after dividing by that power gives a fixed polynomial recipe, and additional factors of f are unnecessary: for p>m+1 the differentiated correction terms vanish at every simple root, while DH=(t f′)^p is nonzero there. All coefficient and good-prime exclusions are finite.

For a concrete sharp family take
```
f_d(t) = ((t−1)^(d+1) − (−1)^(d+1))/t.
```
Its roots are obtained from a translated group of (d+1)st roots of unity, omitting t=0; they are simple. At the unit nonroot t=1,
```
L+1 = (d+1)(t−1)^d/f_d.
```
Thus DL vanishes to order d−1. No recipe restricted to the first d−1 jets can succeed at this very same rational address, at any sufficiently large good prime. The d-jet upper bound follows since L−L(a) has numerator tf′−L(a)f of degree ≤d. The example is an order obstruction, not a charge on any particular multiplier.

## For f=t³+2t²+t+1, the first two jets need common degree six

Write DL=tN/f². Set U=fN and V=(N+tN′)f−2tN f′, so that D²L=tV/f³. The ascending coefficient lists are
```
U = [1, 9, 21, 32, 36, 21, 8, 2]
V = [1, 15, 27, -10, -36, -27, -4, -2].
```
The square coefficient matrix for A U+B V with deg A,deg B≤6 has determinant 74 mod 1009 (columns t^i U, then t^i V, in increasing i). Hence 1 is in its rational image; clearing denominators gives a nonzero constant output and a degree-six recipe.

To exclude common degree at most five, map the twelve columns to the first thirteen coefficients, through t^12. They have rank twelve mod 1009. The left null vector is
```
[828, 38, 681, 361, 258, 48, 876, 539, 996, 930, 114, 98, 1].
```
If the recipe worked for almost all primes, its nonzero numerator A U+B V could have zeros only at t=0 or roots of f. By irreducibility of this cubic over Q, it must therefore be proportional to t^a f^b with a+3b≤12. A different irreducible factor would produce infinitely many bad prime-field slopes, again by Schur. The following are the dot products with the possible columns t^a f^b, in increasing a for each b. None vanishes mod 1009.
```
b=0: 828, 38, 681, 361, 258, 48, 876, 539, 996, 930, 114, 98, 1
b=1: 571, 690, 597, 582, 579, 980, 301, 482, 234, 232
b=2: 10, 3, 290, 395, 625, 461, 474
b=3: 988, 699, 378, 398
b=4: 823
```
Thus adjoining any allowed target to those twelve columns gives nonzero determinant mod 1009 and hence over Q. This last rank argument is why rational coefficients with denominators divisible by 1009 cannot evade the lower bound. The same nonzero determinants define an open coefficient condition giving the result for irreducible rational cubics in that set. This is sharp for the two-jet bank; it does not compare polynomial supports when a third jet is allowed.

For this cubic, the 14-column determinant is exactly 10,535,418,148,352 = 2^9·23^6·139 (fraction-free elimination). Cramer's rule produces a constant of that size, so there is no additional excluded prime above 139 in this construction; in any selector already requiring p>139, this specific blocker needs no extra budget. More generally for the two-jet bank when both U,V have degree n=3d−2 and are coprime, the 2n-column determinant R has the explicit estimate
```
log |R| ≤ 2n [3 log ||f||₁ + log(2d²(4d−1))].
```
Bound ||N||₁ by 2d²||f||₁², then each of U,V by 2d²(4d−1)||f||₁³ and apply Hadamard to each shifted column. This quantifies the extra exclusion; it does not verify all inequalities of a particular selector invocation.

A fixed list of rational representatives is compatible with the [rational jet / Fermat-constant split](https://github.com/eliottcassidy2000/abstract-structures/blob/89c8af4bba3888ad260d219e065756df1c96c128/abstract-concepts/first-witt-carry-rational-jet-fermat-constant.md). These repairs control a slope derivative, not the value of the arithmetic constant. The [actual terminal window](https://github.com/eliottcassidy2000/math/blob/deb074f83b79a0b0c8addc7af737a3dab3bd13b6/research/absolute_shtuka_roth_original_terminal_full_multiplier_window_20261215.md) must still be checked for any proposed combined outer mark and its excluded primes. We do not change the selected prime or claim a new source-bound witness.
