# Sharp two-read price distortion law on cacti

[Hadamard's triangle](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4d95d98998b6d41925775ae78ec55e90b875724f/research/hadamard-project11-cactus-arbitrary-price-coupling.md) shows that unrelated edge prices can make the common/separate ratio unbounded even on a cactus. The precise two-level replacement for proportional prices is the cross-ratio

    K = max_e (f_e/c_e) / min_e (f_e/c_e),

where c_e and f_e are positive coarse and fine prices. On a cactus the sharp factor is **(1+√K)/2**. The same proof uses the maximum of the within-cycle K values, ignoring bridges altogether. This applies to ordered labels in any finite group surjection with nontrivial coarse group. It concerns the comparison model only.

For a single cycle whose ordered gain is already trivial coarsely, only the fine price enters; put the discrepancy on a cheapest fine edge. Otherwise write a=min c_e and b=min f_e, attained at e and g respectively. Denote c_g/a by x and f_e/b by y. Then x,y≥1 and xy≤K, directly from the cross-ratio. The separate cost is a+b and the common cost is bounded by min(a+yb,xa+b), by leaving the defect on e or g. Its relative excess is therefore at most

    min{ (y−1)b, (x−1)a }/(a+b)
      ≤ (x−1)(y−1)/(x+y−2)
      ≤ (√(xy)−1)/2
      ≤ (√K−1)/2.

The middle inequality follows after multiplying out: writing z=√(xy), it is equivalent to (z+1)(x+y−2z)≥0. Handle x=y=1 directly. Cactus blocks glue at cut vertices by a common left translation of potentials in the P(u)^−1 P(v) convention, so the bound adds over cycles even for noncommutative labels.

For equality choose a triangle with coarse-nontrivial gain and prices (1,√K), (√K,1), (√K,√K). Its separate cost is 2 and common cost is 1+√K, attained by dropping the ordered constraint on either of the first two edges. If the group quotient has trivial coarse group, there is no premium.
