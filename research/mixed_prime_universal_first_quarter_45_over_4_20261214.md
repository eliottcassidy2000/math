# The first quarter threshold is universal: 45/4, exactly when 2,3,5 are present

At normalized degree at most 45/4, every mixed-prime bank has only integer and half-integer costs, **except** that a bank containing 2,3,5 has exactly two oriented discrepancies at 45/4 with odd quarter numerator. They are the unique footprint from the [exact 2,3,5 census](https://github.com/eliottcassidy2000/math/blob/902e26113ba4b4e398eebe1623f5a3ee5e586b9c/research/mixed_prime_first_quarter_cost_2_3_5_20261214.md), extended by the binary factors. Thus adding arbitrary extra primes cannot manufacture an earlier quarter, and leaving out any one of 2,3,5 removes this first quarter altogether. In the three-sheet bank H=120 and the threshold is 1350 base sites.

## Reduce all banks to two triple signatures

Use the [product corner and sum-of-high-directions bounds](https://github.com/eliottcassidy2000/math/blob/c637f07bd071c4e9fcfb2674bdf049e6fc29f40c/research/mixed_prime_first_fraction_all_banks_corner_bound_20261214.md). To escape half-integrality a single block must have at least three high axes, since binary axes factor out. Write r for its largest high prime. The highest level in r is 2 since r²>45/4, and the prime-free block is b=1: for b>=3 the r-slice alone costs at least 15, and for b=2 the prime 2 is absent so that the third prime r is at least 7, costing at least 14.

If r>=11, an r-high corner with any other prime is impossible (product >=22), so the directional sum forces at least r+2>45/4. For r=7 the corners involving r are also impossible (product >=14). Every other high prime u must satisfy 7+u<=45/4; thus the other high primes are exactly 2 and 3. For r=5 the only possible smaller pair is also 2,3. This also rules out four or more high axes under this budget and covers higher dyadic denominators, not merely quarters.

## Force the last slice and exhaust the first

After stripping binary factors use coordinates on 2,3 and r. Write B=A_0, last slice D=A_2, middle slice -B-D. The r-direction bound is (||B||_1+||D||_1)/4<=45/4. The last slice D is binary in the 3-direction (a 3r corner costs at least 15). It factors into a 2-axis vector with weights divisible by r times an alternating pair. Thus its absolute mass is a positive multiple of 4r. If r=5 and ||D||_1>=40, the first slice has mass at most 5. But the 3-axis must be high in B (the last slice is binary there and the middle is determined); a nonzero high 3-column has at least two opposite multiples of 3 and needs compensating mass in the other columns, so ||B||_1>=12. This rules out the larger last slices. For r=7, 2·4r=56 already exceeds the budget. Therefore D is the signed r checkerboard on the binary 2-by-2 square, unique up to global sign; nonzero at a high 2-level would require divisibility by 2r and violate the minimum mass.

Now ||B||_1<=25 for r=5 and <=17 for r=7. Any high 2-row at exponent >=4 would force raw absolute mass at least 32 in B, and any high 3-column at exponent >=3 would force at least 36. Thus B fits in four rows by three columns. The [exact replay](./mixed_prime_universal_first_quarter_45_over_4_20261214.js) lists all zero-sum row triples with the necessary divisibilities, determines the last row by column cancellation, and retains both high axes. With the chosen orientation of D, there are 104 candidates for r=5 and eight for r=7. For r=7 none has normalized degree <=45/4. For r=5 the only non-half-integer at or below the bound is 45/4, attained once by
```
B = [ [-4, 1,  3],
      [ 2, 1, -3],
      [ 2,-2,  0],
      [ 0, 0,  0] ].
```
Set D(0,0)=D(1,1)=5 and D(0,1)=D(1,0)=-5; the other entries vanish. The middle slice is -B-D. The replay computes the integer sum of competing prefix norms (90), before division by eight. No other nonzero block fits alongside this one. This leaves one footprint up to sign for every bank containing 2,3,5 and excludes all other banks at that threshold.
