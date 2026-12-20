# Every five-site reciprocal area above two

Take three distinct even sites A and two distinct odd sites I. The magnitude of the augmented reciprocal determinant with first column ones is at least two **only** in the following cases, up to translation preserving the active parity and reflection:

1. Sorted gaps (1,1,L,1) with any positive odd L. Their values are
       F(L)=2(L+3)(L+1)^2/[L(L+2)^2].
2. Sorted gaps (1,1,1,3), with value 32/15.

No layout attains two exactly. The exceptional layout is eighth: F(13)>32/15>F(15), and differentiation shows F decreases to 2. This extends the [first three classifications](https://github.com/eliottcassidy2000/abstract-structures/blob/9d4311eaacaccddaa82078c3ae79b3c145d3132a/abstract-concepts/staircase-quintic-exact-third-place-and-cutoff.md) through the whole first accumulating family.

## Proof

Cut at any sorted gap L≥10 and remove cross-cut reciprocals. At most six determinant terms are lost, each at most 1/L in magnitude, since each term is a product of two reciprocal entries and a one. The split determinant vanishes except for a consecutive-in-order triple plus a pair, or a four-site balanced block plus an isolated active site, by the [split-minor rule](https://github.com/eliottcassidy2000/abstract-structures/blob/1c13eaeea0d23558ab35edf4314560a7763b5bf4/abstract-concepts/staircase-separated-reciprocal-minor-factorization.md).

In the four-site case the determinant is an ordinary two-by-two reciprocal determinant of magnitude at most 4/3: among four odd distances at least one is at least 3, since two distinct sites cannot have the same two neighbors at distance one. In the triple-plus-pair case the bound is also 4/3 unless the triple is a consecutive A-I-A and the pair is adjacent. A nonconsecutive triple has at least one reciprocal at most 1/3 in magnitude, and a nonadjacent pair has a reciprocal at most 1/3. Therefore any layout attaining two across a gap L≥10 has the adjacent triple plus adjacent pair, because 4/3+6/10<2.

Reflect if needed so the triple is left. The pair is I-A when L is odd, giving the displayed F(L) by the Cauchy product (or direct expansion). When L is even the pair is A-I and the magnitude is 4/F(L)<2. The numerator and denominator of F(L)/2 differ by L²+3L+3, so the odd family is strictly above two. Finally, all gaps at most 9 give 4,465 parity-compatible layouts after fixing the first site to 0 or 1, checked in the [exact replay](https://github.com/eliottcassidy2000/math/blob/ac1aab086f79fbec0f9d43eb936b2454ddf9ed6e/research/hadamard-staircase-quintic-threshold-two-check.js). There are five distinct short-gap members of the family and the one exception, with no equality. This is a single-coefficient classification, not an optimization of five adaptive queries.
