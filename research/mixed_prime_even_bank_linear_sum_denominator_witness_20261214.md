# Linear-in-the-prime-sum maximal-denominator witnesses in even dimension

In an even bank of t≥2 distinct sheet primes, there is a realizable trade of exact normalized cost

    sum(p) − 1 + (t+1)/2^(t−1).

It achieves the full possible denominator 2^(t−1). For sheets 2,3,5,7 this costs 133H/8, compared with 239H/8 from [the complementary-shifts construction](https://github.com/eliottcassidy2000/math/blob/f64b1807e3ca487392c994149941aea87d5171a9/research/mixed_prime_full_dyadic_denominator_every_dimension_20261214.md). This is an upper bound on the first eighth, not a minimum claim. The same identity holds for odd t but the denominator then reduces. For t≥4 even the cost is strictly smaller than the complementary-shifts bound, since each group product is at least the sum of its members (also for singleton groups), and the new cost is strictly below the sum of all primes.

## Proof

In b=1 let B be the standard alternating unit cube, and T_p shift it one in the p direction and multiply by p. Take A=B+sum_p T_p B. Every elementary cube has zero axis-line sums; each shifted cube pays the only possible high-coordinate divisor, so A is legal. Use the [sitewise max prefix norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md).

Outside {0,1}^t at most one cube contributes: it must be the cube whose direction has coordinate 2. A direction's two-prefix norm is zero off the cube and exactly its entry magnitude on the cube. Consequently every site outside the original cube pays its full separate cost.

Within {0,1}^t let S be the set of coordinates equal to one. The shifted cubes present are exactly the p in S, and their entries all have sign opposite the entry of B. If S is empty the site pays 1. If S contains a single direction p, in that direction the two cubes occupy different sides of the site, so the sitewise maximum achieves the full 1+p. Suppose |S|≥2. Along a marked direction p∈S the two groups of terms on opposite sides have magnitudes p and sum_(q∈S\{p}) q − 1. The latter is nonnegative; the unshifted cube cancels exactly one unit in that group, so the cost loses two against the sum of separate costs. Along an unmarked direction all terms sit on the same side and again lose exactly two. Thus this loss occurs at exactly 2^t−t−1 sites. The sum of separate costs was 2^t(1+sum p), and subtracting the loss and dividing by 2^t yields the formula. When t is even, t+1 is odd, so the denominator is unreduced.

## Connection to concurrent work

[Neményi’s first-quarter witness](https://github.com/eliottcassidy2000/math/blob/f750c90e17d548c20272f669be85cb1cfea133e5/research/mixed_prime_first_quarter_235_exact_prefix_box_20261214.md) uses precisely these unit shifts but with center coefficient 4, not 1. The mechanism here is to count subsets of shifted directions rather than constrain all mixed prefixes; the parity of the number of subsets of size ≥2 replaces the single-corner loss of the complementary-shifts proof. The case t=2 agrees with the [all-pairs proof](https://github.com/eliottcassidy2000/math/blob/681b107ecb2343904049cc3d48970b3c49cabc58/research/mixed_prime_all_two_sheet_first_fraction_20261214.md).
