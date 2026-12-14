# Full dyadic denominator at a sum-of-primes cost

The [complementary-shift construction](https://github.com/eliottcassidy2000/math/blob/f64b1807e3ca487392c994149941aea87d5171a9/research/mixed_prime_full_dyadic_denominator_every_dimension_20261214.md) attains the full normalized denominator 2^(s−1) by purchasing two group products. The [exact {2,3,5} first-quarter trade](https://github.com/eliottcassidy2000/math/blob/f750c90e17d548c20272f669be85cb1cfea133e5/research/mixed_prime_first_quarter_235_exact_prefix_box_20261214.md) suggests a different construction: shift all axes separately. It attains the same denominator in *every* bank of s≥2 distinct primes, with cost on the scale of their sum, not a product. For {2,3,5,7} it buys an eighth at **133/8** instead of 239/8, and for the first seven primes it buys a sixty-fourth at **54+49/64** instead of 1429+63/64. These are upper bounds on first occurrence, not optimality claims (except the previously proved {2,3,5} case).

Let S be the bank, m=|S|, D=2^(m−1), B the alternating binary cube, and T_p the one-step shift on the p-axis with multiplier p. For any positive integer a take the legal trade

    A = aB + sum_{p in S} T_p B.

Its normalized minimum degree is exactly

    a + sum S − (1/D) sum_{nonempty I⊆S} min(a, sum I − max I).

**Proof.** Use the [sitewise maximum of absolute prefix charges](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md). A site with a 2-coordinate sees only that axis's shifted cube, even in the prefix charges, because adjacent cube factors have nonzero incoming/outgoing prefixes only at their two occupied levels. Thus there is no loss relative to pricing cubes independently outside the binary cube. Inside the binary cube, mark by I the axes set to one. In a common sign convention the unshifted cube contributes a, and the shifted contributions have opposite sign and weights p for p in I. An axis p in I separates its own shifted contribution from the other contributions, giving charge p+|a−sum I+p|. An axis outside I gives |a−sum I|. For nonempty I the maximum comes from p=max I, because p+|a−sum I+p| is nondecreasing in p and is at least |a−sum I|. Relative to the sum of separate bills a+sum I, this loses exactly 2 min(a,sum I−max I). Divide total loss by 2^m. The empty site I contributes no loss.

**Even m.** Set a=1. Each subset of size at least two contributes one. There are 2^m−m−1 such subsets, an odd count. The exact degree is sum S−1+(m+1)/D.

**Odd m.** Write p₁<p₂ for the two smallest sheet primes and set a=p₂+1, which is even. For subsets of size at least three, the sum after removing the largest is at least p₁+p₂>a, so the summand is even. For pairs with minimum p₁ there are m−1 copies, an even number. For pairs with minimum p₂ there are m−2 copies of p₂, an odd number of odd contributions. Other pairs contribute the even a. The correction numerator is therefore odd. Explicitly the degree is

    sum S − a + [a(m+1)+(a−p₁)(m−1)+(a−p₂)(m−2)]/D.

In particular if the bank contains {2,3} this is sum S−4+7m/D. At m=3 and S={2,3,5} it recovers 45/4. Direct sitewise-norm replay agreed with the formula and full denominator on 84 banks tested at ranks two through eight.

The structural difference from complementary shifts is the mark retained at each binary site: it is the subset of singleton shifts that meet there, and the largest member determines which cancellation the local read can avoid. This is still a collision-model theorem, not an unrestricted Erdős #600 bound.
