# A three-single-shift family and its exact quarter-cost profile

The first quarter for {2,3,5} is [45H/4 by finite exhaustion](https://github.com/eliottcassidy2000/math/blob/567095f43d9f9709134c3234c3aa957c9f4750a8/research/ramanujan_mixed_prime_first_quarter_235_20261214.md), independently obtained by several replays. Here is an all-bank construction explaining that extremizer, distinct from the [two complementary shifts](https://github.com/eliottcassidy2000/math/blob/f64b1807e3ca487392c994149941aea87d5171a9/research/mixed_prime_full_dyadic_denominator_every_dimension_20261214.md).

For any p<q<r and nonnegative integer u, use A=−uB−T_pB−T_qB−T_rB, with B the alternating unit checkerboard and T_d its level shift weighted by d. Set S=p+q+r, and write t_+=max(t,0). Its exact normalized cost is
```
S + (u−p)_+/2 + (u−q)_+/4 + (u−p−q)_+/4.
```
In particular the first quarter in this family occurs at u=q+1, where the cost is S+(q−p)/2+3/4. At {2,3,5} the family reaches the actual minimum. For {3,5,7} it improves the best two-complementary-shift construction from 91/4 to 67/4. This is an upper bound on the true threshold, not a classification at arbitrary primes. Any other sheet axes can be added as alternating binary factors at no normalized cost change.

**Local proof.** Line sums vanish and each entry meets its level divisibility. Use the [sitewise maximum of the absolute incoming and outgoing prefixes](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md). The four sites outside the base cube for each singly shifted cube all cost its weight, so the outside total is 4S. In the base cube, the origin costs u and a singleton coordinate d costs d+u: along every other coordinate the incoming prefix is zero, and along d the prefixes have magnitudes u and d. At a double coordinate a<b the two active directions have costs a+|b−u| and b+|a−u|, so the maximum is a+b−u+2(u−a)_+. The inactive direction costs no more by the triangle inequality. The center's candidate for direction d is d+|S−d−u|, giving maximum S−u+2(u−p−q)_+. Adding the eight inside sites and dividing the combined sum by eight proves the formula. Before u=q+1 the extra cost is at most half-integral; at u=q+1 the third term vanishes and the second is 1/4.

This is a threshold in a fixed constructive family, not an unrestricted Erdős #600 bound.
