# Every finite moment depth can miss one marked integral Smith clock

Extend the [cubic hidden-phase example](https://github.com/eliottcassidy2000/math/blob/5830ae470d693f3e81c0bae6e00235601d5ca18b/research/marked-smith-clock-third-order-cubic-phase.md) and the [two-leg adelic/Project 11 comparison](https://github.com/eliottcassidy2000/math/blob/da08c50046605b80ef6f42dc7c3fab6fbd4fbd8e/research/marked-quotient-smith-power-clock-and-adelic-second-moment.md).

**Theorem.** For every d≥2 and every prime p≡1 mod 3, there is one number field K of degree r=3·2^(d−1), a single primitive integral mark α, and two orders R₊,R₋ in K containing α, with equal discriminants and identical localizations away from p, with the following property. At every positive power k, the two sorted p-adic Smith-offset lists of multiplication by α^k relative to their common Newton drift have identical power sums through degree d−1. At k≡1 or 2 mod 3 their d-th power sums differ, while at k≡0 mod 3 the entire lists are equal. Thus the first disagreement in the scale-τ/k loss expansion is degree d on either nontrivial phase. This is an actual single field and shared generator, not just unrelated representable multisets.

## Produce the same first moments on every power residue

Choose s=2d. For each integer j between 0 and d, consider a three-dimensional split p-adic algebra with mark x satisfying x³=q³p^(3s), with q a p-adic unit. Its integral basis
```
1,  x/p^(s−2j),  x²/p^(2s−3j)
```
spans a unital order. In fact if e₁,e₂ are the last two elements, then e₁²=p^j e₂, e₁e₂=q³p^(5j), and e₂²=q³p^(4j)e₁. The basis lies in the maximal split order and contains x. Multiplication by x is a cyclic monomial matrix with edge valuations
```
(s−2j, s−j, s+3j).
```
Therefore relative to slope s, its offset multiset is j·(−2,−1,3) for k≡1 mod 3, its negative for k≡2, and the zero triple at k≡0. The unit q does not change these offset lists. Use binom(d,j) copies of the j-block in the plus order for j even, and binom(d,j) copies in the minus order for j odd. Each side has the same number 2^(d−1) of blocks, so assign their lists independently to the same fixed collection of split three-dimensional components, with a distinct positive rational integer q prime to p attached to every component.

The d-th finite difference kills j^h for h<d and sends j^d to (−1)^d d! in this sign convention. Thus the raw offset-moment difference on phase 1 is zero for h<d and at degree d equals
```
(−1)^d d! [ (−2)^d + (−1)^d + 3^d ].
```
The bracket is nonzero for d≥2. On phase 2 the difference gets the additional factor (−1)^d. This also yields the exact coefficient in the normalized loss: with t=τ log p/k, the plus-minus difference on phase 1 is
```
− [ (−2)^d + (−1)^d + 3^d ] · t^d / r + O(t^(d+1)),
```
and its leading coefficient on phase 2 is multiplied by (−1)^d. The argument uses ordinary Taylor expansion of the finite exponential sums, since all lower coefficients agree. In general rank r<d cannot hide a first disagreement at d: the first r power sums determine the entire multiset by Newton identities. The construction is not optimized for degree.

## Put both local orders into one number field without changing any powers

The split p-adic model has r distinct roots x_i: each block contributes p^s q times the three cube roots of unity in Q_p, which exist because p≡1 mod 3. Distinct positive rational q prevent collisions across blocks. Let f₀ be their product polynomial ∏(X³−q³p^(3s)), indexed once by the common blocks. Both local orders Λ₊,Λ₋ sit inside Z_p^r and contain p^H Z_p^r for some finite H; choose H≥1.

Choose a monic integer polynomial f congruent to f₀ at arbitrarily high p-power precision and Eisenstein at a different prime ℓ, using CRT on the lower coefficients. By Hensel at each simple root of f₀, the precision can be made high enough that f has r distinct roots α_i in Q_p with α_i/x_i∈1+p^H Z_p. Let K=Q[X]/(f), a field by the Eisenstein condition, with primitive integral mark α. Identify its split completion at p by the α_i. The ratio α/x now belongs to 1+p^H Z_p^r, a subgroup of units in **both** local orders: the inverse geometric series remains in the same complete finite lattice. Thus α belongs to the two orders and for every k its multiplication map differs from the old x^k by an integral-unimodular multiplication map on each order. Every original Smith exponent is preserved at every k, not just its low-order moments.

Globalize by taking the preimages of Λ₊,Λ₋ in O_K. These are orders: they contain p^H O_K, their completions at p are the prescribed subrings by reduction mod p^H, and at every other prime they give the maximal order. They both contain α. Their p-adic indices are equal: relative to a block's fixed power basis the two exponent savings add up to 3s−5j, and the signed binomial sums of 1 and j are zero for d≥2. The base split power-lattice indices of the blocks do not depend on the choice of j, so they cancel globally. Hence the global indices in O_K agree, and the two order discriminants agree as well.

This construction says that a fixed finite moment order, even retained around the *whole* finite power clock and coupled with the shared field, mark, determinant, and order discriminant, cannot classify the integral comparison.

**Three archive transfers.** The [integer book collisions](https://github.com/eliottcassidy2000/math/commit/b326b29cec21a6a97ca85d311cd5b0c58dc959ac) already turn equal power sums into different outputs, motivating the signed finite difference across blocks. The [cyclotomic Krasner threshold](https://github.com/eliottcassidy2000/math/commit/2a83fe6ae20629626c17abfad4fa020b7424d3da) says that depth of closeness has content; here it is chosen deep enough to be in the common conductor of both orders. The [physical twist precision test](https://github.com/eliottcassidy2000/math/commit/f032649c0fced2753be28142d972f9da7fc1ef6c) separates an abstract digit statistic from the actual query family; here the unit ratio proves literal preservation of all physical powers. No spectrum of the specific Lean quotient or construction of an absolute shtuka is claimed.
