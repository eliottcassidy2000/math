# The first quarter when the two smallest sheets are 3 and 5

For a bank whose two smallest primes are 3,5 and whose third is r, the first normalized cost outside the half-integers is **r+39/4**, with a unique footprint up to global sign. In particular for {3,5,7} the first quarter is 67/4. Extra primes do not change the answer. This upgrades the [explicit singleton-shift witness](https://github.com/eliottcassidy2000/math/blob/edf39796a2e52517c7bd756735b6ee619fc5c78e/research/ramanujan_mixed_prime_three_single_shifts_exact_profile_20261214.md) to an exact threshold in the next smallest-primes class after [banks containing 2 and 3](https://github.com/eliottcassidy2000/math/blob/473aff6c65e39cc2190c1715b4302f1ab7cdd871/research/mixed_prime_first_quarter_bank_containing_two_three_20261214.md).

## Only the 3 and 5 companion directions survive

Put K=r+39/4. A block with a non-half-integer cost needs at least three high directions. Its largest high prime t is >=r and can reach only level 2, since t²>K. No high corner with t is possible by the [product bound](https://github.com/eliottcassidy2000/math/blob/c637f07bd071c4e9fcfb2674bdf049e6fc29f40c/research/mixed_prime_first_fraction_all_banks_corner_bound_20261214.md), since 3t>K. Write B for the first t-slice and D for the last. The directional cost bound is b(||B||_1+||D||_1)/2^(k-1) for k axes, and a companion high direction u costs at least b(t+u). In particular b>=2 is impossible because 2(r+3)>K.

If t=r, the only possible smaller directions are 3 and 5 by definition. If t>r, the same additive bound makes any other high prime <=K-t. When r=7, t>=11 so K-t<7. When r>=11, t>=r+2 gives K-t<8, and there are no primes between 5 and r in the bank. Thus the only possible other high axes are 3 and 5 in either case. Strip everything else.

The absence of corners involving t forces D to be a binary checkerboard in 3,5. Its first possible nonzero magnitude is t. A larger multiple costs at least 2t in the t-direction, while the bound from a high 5-direction in B adds at least 5. Since 2t+5>K, after orientation D is exactly the unit checkerboard of amplitude t. Hence ||B||_1 <=4(K-t)<=39.

## A bounded integer check, uniform in the third prime

The first slice B has both high axes. A site high on both forces absolute mass at least 4·3·5=60, even just in B, so all high corners vanish. A 5-exponent >=3 already forces absolute mass >=100. A high 3-exponent of level 3 would require a weight of magnitude at least 9. Such a row has to lie in the first two columns with opposite weights because the high 5-column cannot meet it. Each of the first two column norms would therefore be at least 18; the high 5-column itself has norm >=10. This totals >=46, so level 3 on the 3-axis is impossible too. Higher levels are already ruled out by raw mass. Thus B is a 3-by-3 array of the form
```
 x       -x-B0      B0
 -x-A0    x+A0+B0  -B0
 A0       -A0       0
```
where x is an integer, A0 is a nonzero multiple of 3 and B0 is a nonzero multiple of 5. Raw mass <=39 implies |x|<=19, |A0|<=9 and |B0|=5, so the list is finite. All numbers here are normalized array entries; B0 is a scalar, not the slice B.

For each candidate calculate the full 3-axis prefix norm on slices B,-B-D,D. Equivalently, let y=(A0,B0,t). At a binary site whose ones form subset S of the three axes, put v=x+sum_(i in S)y_i. The local max is the largest of |v| and |v-y_i|+|y_i| for i in S. At sites having exactly one level-2 coordinate the total max contribution is 4 sum_i |y_i|. These formulas use the alternating binary signs and phase correctly. Eight times the normalized cost is the sum of those terms.

The [integer replay](./mixed_prime_first_quarter_banks_minimum_three_five_20261214.js) checks 2,992 candidates as t runs through 7,...,50. At cost <=t+39/4 the only non-half-integer is t+39/4, once for the chosen orientation, at x=-6, A0=3, B0=5. This finite interval suffices: for t>=50, every expression in the binary-site maximum that depends on t has the same slope one within that site. Indeed t occurs only for S containing the third axis, and |x|+|A0|+|B0|<=33. Thus all maxima there are t plus a fixed number; the other sites are independent of t or contribute exactly 4t. Subtracting 8t from the total makes the test constant for all t>=50.

The chosen witness requires t+39/4, so if t>r it misses the budget. At t=r the witness already spends the full budget, so no other block can accompany it. This proves the threshold, the lack of an earlier higher dyadic denominator, and uniqueness up to sign across the stated bank class.
