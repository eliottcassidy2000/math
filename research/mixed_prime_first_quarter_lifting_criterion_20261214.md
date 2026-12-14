# A lifting criterion for first-quarter certificates

**Proved.** Let p<q<r be the three smallest primes of a bank. Suppose a three-sheet calculation gives first non-half-integral cost K=r+C for {p,q,r}, where 0<C<2r. To lift that first threshold and its signed minimizers to the whole bank, it suffices that each extra sheet u satisfy both:

1. u>C;
2. the first non-half-integral cost for {p,q,u} is strictly greater than K.

The second test is automatic for u>K. No finite census in the full dimension is required. In particular a uniform three-sheet law u+C lifts whenever the fourth sheet exceeds C.

Model and input: [exact sitewise norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md), [complementary-box cell bound](https://github.com/eliottcassidy2000/math/blob/b595cd4db5513aca3336e0e88815189c97a090fe/research/mixed_prime_first_fraction_two_smallest_sheets_20261214.md), and [first application to 2 and 3](https://github.com/eliottcassidy2000/math/blob/473aff6c65e39cc2190c1715b4302f1ab7cdd871/research/mixed_prime_first_quarter_bank_containing_two_three_20261214.md).

## Why only one prime-free block can contribute a first quarter

Fix a discrepancy of cost at most K. An axis with no nonzero entries at exponents ≥2 factors as the alternating binary array and leaves the normalized cost unchanged.

For b≥2 no extra prime u can have a high slice: it costs at least bu≥2u>r+C, since u>r and u>C. After removing those axes, at most p,q,r remain. A block with even b then has half-integer cost, because with at most three axes the unscaled denominator divides four. For odd b≥3 even the r-axis cannot be high: br≥3r>K. With at most two high axes its cost is again half-integral. Thus only b=1 can contribute the first non-half-integer.

If the largest high prime in b=1 is at most r, we are in the {p,q,r} model with all other axes binary. Otherwise let u>r be the largest high prime and strip every binary direction. The budget has K<2u and rules out exponent ≥3 in the u-axis by the slice bound. It also forbids a cell high both in u and in any other prime: the complementary-box bound would charge at least 2u. Hence its last slice is ±uB, where B is the binary checkerboard on the other directions. Indeed the line sums determine a binary slice from one entry, and a second multiple of u violates the same cell bound.

Writing the slices A,−A∓uB,±uB, the u-prefix cost alone is u+||A||₁/2^(s−1), where s is the number of retained axes. The budget for that normalized absolute mass is K−u<r. Apply the complementary-box bound inside A: no prime at least r can be high in it. After stripping the forced alternating factors from all three slices, only p,q,u remain. Test 2 therefore excludes a non-half-integer from this case. At equality the whole budget is taken by the {p,q,r} witness in b=1, leaving no other block to vary.

## Applications

The [uniform three-sheet certificates](https://github.com/eliottcassidy2000/math/blob/20037868e8a236722694a1e6f41378f55621e124/research/mixed_prime_first_quarter_p5r_20261214.md) give C=37/4 for smallest pair 2,5 and C=39/4 for 3,5. In both cases r≥7, C<2r, and any fourth prime is at least 11>C. Thus **the first quarter in arbitrary banks with smallest pair 2,5 is r+37/4, with one footprint up to sign**. In particular 2,5,7,11 still has first quarter 65/4. For 3,5 the criterion reproduces [the independent all-bank calculation](https://github.com/eliottcassidy2000/math/blob/a502d82f91e85f179c637d87aeebff0d36e12d10/research/mixed_prime_first_quarter_banks_minimum_three_five_20261214.md); for 2,3 it reproduces the 25/4 offset.

This transfers the exact normalized cycle-discrepancy classification, not unrestricted Erdős #600. The requirement on larger three-sheet certificates is real: the proof controls which three directions survive but does not compare their full norms without input from the smaller certificate.
