# A twin sheet moves the exact eighth-grid saturation cutoff down by one

Let a finite sheet bank have smallest four primes 2,3,5,r, with any number of larger sheets. Considering **only the eighth-grid** in normalized minimum padded degrees, its exact saturation cutoff is
```
r + 23/2   if r+2 is a sheet;
r + 25/2   otherwise.
```
The last gap is r+91/8 in the first case and r+99/8 in the second. Even if the bank admits finer denominators, the statement concerns saturation of eighth-grid targets only. For example, adding 13 to {2,3,5,11} moves the cutoff from 23½ to 22½; the new last gap is 179/8.

## Eighths in the critical window

Write K=r+99/8. The [four-sheet companion replay](https://github.com/eliottcassidy2000/math/blob/a32205d6f6aaf0c0be3bbf26b4e2be25be95bfc9/research/mixed_prime_235r_exact_eighth_saturation_20261214.md) gives the offsets from the large high axis, in eighths:
```
77, 83, 87, 89, 93, 95, 97.
```
They have multiplicities 1,4,4,1,4,2,3 up to sign. The same list was checked at the small fourth prime 7 in the [exact last-gap proof](https://github.com/eliottcassidy2000/math/blob/17670f9a12f68bae0fa63ee0c9737ed99113c311/research/mixed_prime_2357_exact_eighth_saturation_39_over_2_20261214.md). We verify that adding larger sheets can only shift this list by their prime differences, with exactly one such large high axis.

A reduced denominator eight requires a block with at least four high axes. Such a block must be at address one by the high-axis bound: the next possible address is at least 7 and its largest required high axis is at least r. Nor can there be any accompanying nonzero external block in the window: adjoining one costs at least 7, but the known [minimum eighth](https://github.com/eliottcassidy2000/math/blob/50ef93046b1b260f471f4deeac67c05ce1ecfc2d/research/mixed_prime_first_eighth_banks_minimum_two_three_five_20261214.md) leaves only 22/8 over the whole window. This use of the minimum is legitimate even if other blocks have finer denominators: neither a block of index at least 7 nor a supplementary block can have four high axes under budget, so such blocks cannot change a reduced denominator eight into a coarser denominator or create one from coarser degrees.

For r≥13 this is entirely within the [universal lifting-kernel window](https://github.com/eliottcassidy2000/math/blob/651590d6c0f78efd3d39d200711e3058a2aa393a/research/mixed_prime_top_denominator_spectrum_universal_lifting_kernel_20261214.md), K<2r. Each large high sheet v contributes its own shifted copy of the old kernel, with no interaction between two large high sheets, and no finer denominator in the window.

At r=11 the same argument uses the slightly sharper sum bound 11+13>K instead of 2r>K. If v is the largest high sheet, its exponent stops at two as v²>K. Write slices X,−X−D,D. A cell jointly high in two large directions u,v is excluded by the product bound uv>K. If both directions are high in separate cells, then X retains the high u-slice, so the v-axis bill is at least u+v≥24>K. Thus only one large direction is high. Its high slice D cannot be jointly high with 5, so the requirement of four high axes forces L(X)≥5. The remaining mass is below 2v, forcing D=vB up to sign (a jointly high old axis costs at least 2v, and binary amplitude two also costs 2v). The replay at v=11 or its stabilized version at v≥13 now applies directly.

At r=7, if v≥13 then L(X)≤K−v<7, and no other large axis can be high: a joint high cell costs a product of primes, and a separate high axis survives in X. If v=11 and 7 is also high, D must already be binary, since K<2·11, so X must be high in 7 and at least two of 2,3,5. One of the latter is s≥3. High 7 and high s cannot meet in X, because their product exceeds its budget. The high 7-slice and its cancellation along 7 cost at least 7 in low-s fibers. A high s-slice costs at least s/2 in disjoint fibers. This gives L(X)≥8½, contradicting K−11=67/8. If v=7 itself use the four-sheet proof directly. Consequently each admissible eighth again comes from a single large high direction, and there is no contribution at v≥11 in this window, since K−11<77/8.

## Read the last two gaps

At all r, the only later axis that can contribute is v=r+2: any larger prime difference is ≥4, and 99−32<77. With the twin, its translated first level adds one footprint at offset 93 and its translated second level adds four at offset 99. The twin cannot fill offset 91 since 91−16=75<77. The base list already fills offsets 93,95,97. Even eighth-numerators in this tail are covered by the [three-sheet quarter-grid saturation from 13](https://github.com/eliottcassidy2000/math/blob/666b20034473adb14e9423f125daa7a593ae7aac/research/mixed_prime_235_exact_quarter_grid_saturation_13_20261214.md), after alternating extension. Beyond offset 99 the [four-sheet saturation certificate](https://github.com/eliottcassidy2000/math/blob/a32205d6f6aaf0c0be3bbf26b4e2be25be95bfc9/research/mixed_prime_235r_exact_eighth_saturation_20261214.md) extends the same way. Thus the shifted companion list affects the cutoff by a full unit, precisely when the twin is present.

This combines the [reserved-address runway](https://github.com/eliottcassidy2000/abstract-structures/blob/885bf86a7c442983edb0b469c86c8036f43b28fe/concepts/fixed-fiber-ledger/consecutive-cost-runway-and-reserved-address.md) with the [earlier fifth-level twin signature](https://github.com/eliottcassidy2000/math/blob/cc21f060d2ac0e938870e25bd6870e17ad24886a/research/mixed_prime_eighth_six_levels_and_twin_sheet_signature_20261214.md): the same second sheet that changes a multiplicity at offset 93 actually closes a gap at 99. It makes no claim about unrestricted graph repairs or Erdős #600.
