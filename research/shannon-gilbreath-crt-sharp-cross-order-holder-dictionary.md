# The fixed-mass reads have a sharp cross-order metric dictionary

On the same fixed-mass cube-spaced prime fiber as the [sharp gauges](https://github.com/eliottcassidy2000/math/blob/27d943e464fe449ab4b0b67402a076b1a6fe9b7e/research/shannon-gilbreath-crt-critical-gauge-positive-finite.md), compare two analytic additive reads of respective first nonlinear orders k and l, with 2≤k<l and nonzero leading coefficients. For two distinct tails write D_j for the absolute difference in their order-j read. Then

    const · D_k^((l+1/3)/(k+1/3)) ≤ D_l
          ≤ const · D_k^((l+1)/(k+1)).

Both exponents are sharp for each sufficiently small fixed mass. In particular the correspondence between the two readout sets is an order-preserving or order-reversing homeomorphism, according to the signs of their first nonlinear terms. Its best Hölder exponent differs from that of its inverse. This is before imposing an optimizer score.

## First different prime controls both metrics

Remove the common prefix. Let s be the common remaining mass and x,y the first different weights. They both equal s+O(s^(4/3)). The remainder after either is O(s^(4/3)); replacing that remainder by one fractional slot has read error O(s^(αβ_j)), where α=4/3 and β_j=j−1+α. Indeed at remainder v all but its first mark have mass O(v^α), so expanding the centered order-j read gives the error O(v^(j−1+α)). The mean-value theorem applied to φ_j(x)+φ_j(s−x), uniformly in the little interval of possible x, makes its difference comparable to s^(j−1)|x−y|, with the sign of the leading coefficient times x−y. Distinct prime reciprocals have |x−y|≳s². Since αβ_j>j+1, the collapsed-slot errors are smaller than the main difference in every competing pair, proving

    D_j ≍ s^(j−1)|x−y|.

It follows that D_l≍s^(l−k)D_k, while s^(k+1)≲D_k≲s^(k+1/3). Substitution gives the two inequalities and, with the sign statement, the claimed correspondence.

## Why neither exponent can be improved

Use the [full short-prime annulus tree](https://github.com/eliottcassidy2000/abstract-structures/blob/b7036bed9f5c4cd1269f002612db6fbf154989f7/abstract-concepts/gilbreath-crt-full-mass-fiber-sharp-dimension.md), or a fixed smaller band inside the spacing cap. At arbitrarily deep common prefixes choose first primes from two separated subbands of that annulus. Their difference in reciprocal weight is comparable to s^(4/3), giving D_l comparable to D_k^((l+1/3)/(k+1/3)) and ruling out a smaller exponent in the lower inequality. For the other direction, the same prime count gives ≍s^(-2/3)/log(1/s) eligible primes in denominator span O(s^(-2/3)), so some consecutive eligible denominator pair have distance O(log(1/s)). Their reciprocal difference is between constants times s² and s² log(1/s). After choosing arbitrary continuations in the tree this rules out any larger exponent in the upper inequality. No bounded-gap conjecture is needed.
