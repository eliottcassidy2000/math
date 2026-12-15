# Rank six suffices for a first Smith-clock difference at order six, and is optimal

The [arbitrary-order construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f66893b3c93a866a1f1178cef5160d9f56c83b72/sources/marked-smith-clock-arbitrary-first-visible-order.md) combines cyclic triples using finite differences. Here are sharp rank six at order six, rank six also at order five, and a halving of the general rank bound with a rational generator, rather than just a common rational mark.

## Same clock mechanism, no redundant blocks

Use the integral cyclic order construction in the linked note with nondecreasing offsets of sum zero and common mean m. At k=1 mod 3 the offsets are their original list, at k=2 mod 3 their negatives, and at multiples of 3 all are zero. Work at a fixed bad prime p. In the i-th rational factor choose as mark (1+ip)z, where z³=p^(3m). Each multiplier is a p-adic unit, so the local p-clock is unchanged. Since the factors have distinct constant terms in their marked cubic polynomials, these polynomials are pairwise coprime over Q. The common mark therefore generates the product rational algebra. At other primes the lattices agree exactly after localization, as do their clocks.

For L≥2 use just one triple type per scale, a(−2,1,1), with a=0,…,L, choosing m≥2L. Use binomial multiplicities binom(L,a) in the first order for L−a even and in the second for L−a odd. Each order uses 2^(L−1) triples, hence rank 3·2^(L−1). The moment difference at k=1 mod 3 and d≥1 is
```
[(-2)^d+2] · Σ_a (-1)^(L−a) binom(L,a) a^d.
```
This vanishes through L−1 and is nonzero at L (the finite difference is L!, and the first factor is nonzero for all L≥2). At k=2 mod 3 it gains the sign (−1)^d. No zero or reflected filler triples are needed.

## Explicit rank-six tests

For L=5, take two triples on each side:
```
(-5,-1,6), (-5,2,3)       versus       (-6,1,5), (-3,-2,5).
```
The second side is the negation of the first. On the first side the total cubic moment is zero, but its fifth raw sum is 1800 (the other side has −1800). One way to see the noncancellation is that a centered triple satisfies p₅=(5/6)p₂p₃: these two triples have opposite p₃ and unequal p₂. This yields the exact first difference at five.

For L=6, use
```
(-7,0,7), (-7,0,7)        versus       (-8,3,5), (-5,-3,8).
```
Each side is symmetric, and every individual triple has second raw sum 98. The fourth raw sum of each is 4802 by the centered-triple identity p₄=p₂²/2. The symmetric pairs therefore agree through order five. But p₆=p₂³/4+p₃²/3, and the triples on the right have |p₃|=360 instead of zero. The sixth raw difference (left minus right) is −86400 at both nonzero power phases. The normalized difference is −14400, yielding coefficient −20 at t⁶ in the logarithmic comparison. Choose m=8 to realize this pair integrally.

The sixth-cutoff example uses the same split norm as the [three-sign wheel reset](https://github.com/eliottcassidy2000/math/blob/c984f31b8511fdf20ac8445d35302a2b5dd0890c/research/gilbreath-wheel-exact-three-or-four-sign-reset.md): 49=7²+0·7+0²=3²+3·5+5². The norm fixes the second moment of a centered triple, but the cubic product can vary. Pairing each triple with its negative cancels that product linearly while leaving its square visible at order six.

Finally, for rank n, the first n power sums of any Smith multiset determine its elementary symmetric coefficients and hence the entire multiset. Centered moments and the common mean give the same power sums. Therefore no comparison of rank below six can first separate at order six at any power. The constructed reduced monogenic marked orders attain the rank lower bound. This is a model obstruction, not a spectrum computation for the Project 11 weighted quotient.
