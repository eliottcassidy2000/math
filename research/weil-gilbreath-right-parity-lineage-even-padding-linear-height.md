# Arbitrary even padding does not stop linear growth on the right Gilbreath lineage

This strengthens the [integer zero-strip result](https://github.com/eliottcassidy2000/math/blob/af695f42e4dd7ff9411514151f6f2fcdfd73c95f/research/weil-gilbreath-zero-padded-flag-forced-triangular-growth.md). Take any nonnegative integer lift of the **right** parity lineage of the terminal parity row 00100. All rows have an even prefix followed by a three-cell suffix, whose first entry is odd. Require no earlier odd downward drops, as in the [flag-free reverse crop](https://github.com/eliottcassidy2000/abstract-structures/blob/103c8693d3933f9f096f39e9ad12670709820d18/abstract-concepts/gilbreath-reverse-crop-interior-height-ten-half-depth-seventeen.md). The even entries in the prefix are completely free, and the terminal integer heights need not be exactly 00100.

**Theorem.** If the right lineage is lifted through d reverse steps, the seed height is at least d−1. In particular there is no uniformly bounded-height flag-free lift of this lineage even when the padding contains arbitrarily many positive even entries. This is a theorem within the specified right parity lineage; it does not settle the left lineage or paths whose parity deviates from these lineages.

At depth i let x_i be the first suffix value, y_i the second, and let a_(i+1) be the last even padding value in its predecessor. Because x_i is odd, avoiding an odd downward drop forces

    x_(i+1) = a_(i+1) + x_i.

Thus the positive odd x_i are nondecreasing. The next coordinate satisfies

    y_(i+1) = x_(i+1) + y_i
    or
    y_(i+1) = x_(i+1) − y_i, only if y_i is even and y_i ≤ x_(i+1).

A plus step gains at least one in the second coordinate. On a minus step, y_(i+1) is odd, so the very next step, if present, is a forced plus. The two-step gain is

    y_(i+2) − y_i
       = x_(i+2) + x_(i+1) − 2 y_i
       ≥ 2.

Indeed x_(i+2)≥x_(i+1), and y_i≤x_(i+1)−1 by opposite parity. A zero can be assigned to the plus branch. Parse into plus singletons and minus-plus pairs; only a final isolated minus can be left uncredited. The maximum y in these rows is therefore at least y_0+d−1. Every reverse row's maximum is at least the previous row's maximum since each output is a difference of nonnegative values. The seed height obeys the same lower bound.

The earlier quadratic result forced literal zero padding. The present result trades that condition for a two-step integer debt argument. It does not say that the actual primes follow this lineage, that the left lineage behaves identically, or that the original anchored conjecture is proved. A natural next test is whether letting the parity support move or using the complementary left lineage permits an indefinitely bounded lift.
