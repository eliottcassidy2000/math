# First eighth for every bank beginning with 2,3,5

Let the first three sheet primes be 2,3,5 and let r be the fourth. The first normalized cost **outside the quarter-integers is r+77/8**, unique up to sign. Extra primes do not change it. This lifts the [universal 133/8 witness](https://github.com/eliottcassidy2000/math/blob/ad9e239ced7da548a23ff11646fcf3daaef1ec7e/research/mixed_prime_first_eighth_all_banks_133_over_8_20261214.md) from r=7 to every fourth prime. The same minimizer is the singleton star with unit center.

## Two nested forced slices

Use the [corner and directional mass bounds](https://github.com/eliottcassidy2000/math/blob/c637f07bd071c4e9fcfb2674bdf049e6fc29f40c/research/mixed_prime_first_fraction_all_banks_corner_bound_20261214.md), and set K=r+77/8. Outside quarter-integrality a block needs at least four high axes. Its largest high prime t is >=r and only has high level 2, as t²>K. Since the prime-free index b cannot be 2, and 3t>K, the block has b=1. No corner can be high on t and any prime >=3, since 3t>K. High companions other than 2 must cost their u contribution in the first t-slice, giving t+u<=K. If t=r, only the three named smaller primes occur. If t>r=7, then t>=11 and u<=K-t<=45/8<7. If t>r>=11 then u<K-t+1<11 as well, and the bank has no other smaller primes. Therefore only 2,3,5,t need be retained.

Write the t-slices A,-A-D,D. The t-direction costs (||A||_1+||D||_1)/8. In D the 3 and 5 directions are binary, so its absolute mass is a positive multiple of 8t. If it is at least 16t, the 5-direction in A requires raw absolute mass at least 40 (it must occur in A because D has no 5-high part), giving cost at least 2t+5>K. Thus ||D||_1=8t, forcing the binary checkerboard of amplitude t on 2,3,5 (no site can then be divisible by 2t). Orient it positively. It follows that ||A||_1<=77.

Within A, the 5 direction cannot be high simultaneously with 2 or 3 at a site (product >=10>77/8), and its highest possible level is 2. The 5-high slice is binary along 2,3 and has mass a multiple of 20; if that mass were >=40, its complement in A would also have mass >=40. Thus the high 5-slice is a binary checkerboard of amplitude c=±5. The other two slices have the form F and -F-C where C is that checkerboard. If E is the absolute mass of F outside the 2-by-2 binary square, the inequality ||A||_1>=40+2E shows E<=18. Possible exponents in F are 0..4 along 2 and 0..3 along 3, by the same raw bound on high slices in A. The only possible high corner in F is (2,2), divisible by 6.

## A finite uniform check

Parameterize F by its one corner w=F(2,2), by the high-row initial entries a_i=F(i,0) for i=2,3,4, and high-column first entries b_j=F(0,j) for j=2,3. Complete the high rows and columns by their zero sums, and its four binary cells by the remaining line sums and x=F(0,0). The E bound gives |w|<=6 and |a_i|,|b_j|<=18; cancellation gives |x|<=38. The [integer replay](./mixed_prime_first_eighth_banks_minimum_two_three_five_20261214.js) checks this finite chart against divisibility and all three high directions in A. It leaves 176 candidates per orientation of the outer slice (including both signs of c), independently of t. At t=7 and t=11 the only cost outside quarter-integers through t+77/8 occurs at exactly t+77/8, at c=5 and
```
F = [ [-1,-2, 3,0],
      [-1, 4,-3,0],
      [ 2,-2, 0,0],
      [ 0, 0, 0,0],
      [ 0, 0, 0,0] ].
```
For every t>=11 the normalized residual cost after subtracting t is the same as at t=11: by the [exact insertion discount](https://github.com/eliottcassidy2000/math/blob/4247556ef8c996588d34171d56b9265ea1fd3cc7/research/mixed_prime_insertion_exact_discount_law_below_twice_prime_20261214.md), it depends only on A and the oriented binary slice whenever U(A)=||A||_1/8<t, which is guaranteed by U(A)<=77/8. Thus no further prime values need replay.

The winning F is the three-singleton star with unit center in the orientation fixed above; adjoining the t-high slice gives the stated four-singleton star. The bound forces t=r, and the winning block spends the whole budget, so no other nonzero block fits with it. This proves the threshold for arbitrary extra sheets in this class, not a global optimizer theorem for other minima or higher dyadic ranks.
