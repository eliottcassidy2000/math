# Prime-power Pell repair with one wrong compressed bit

At the folded clock q=6,324,023 fix the branch and the previous coarse marks of the genuine paired-square seed. The [prime-power repair note](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-pell-one-bit-fold-sharp-prime-power-repair-colors.md) proves that, after a trusted first square address mod q^m, one fixed predicate of a second shifted square address needs K_m colors, where
```
  K_(2a)   = q^a,
  K_(2a+1) = 2 q^a.
```
The lower bound is a fiber containing K_m targets, and the upper bound is a coloring of the full second-address graph. In this note the first address is still trusted; errors and erasures affect only the binary packet encoding the second address.

**The optimal packet length is exactly the shortest length of a binary code with K_m codewords and distance 2t+s+1**, for t wrong bits and s flagged erasures. This is an exact reduction at every precision, not just a cardinality bound. In particular one wrong bit costs **28 bits at q²** and **29 bits at q³** (against 23 and 24 without faults). At any precision the ordinary sphere-packing length lower bound for one wrong bit is either sharp or short by just one bit.

## Why an ordinary code is enough

The K_m targets in a largest first fiber have distinct second addresses, and any two of their packets must differ in at least 2t+s+1 positions. Otherwise erase up to s distinguishing positions and split the remaining disagreements across the two error budgets. This proves the coding lower bound. Conversely use the known proper K_m-coloring of the *whole* second-address graph and encode the color by such a code. A color word is chosen using only the second device's address, not the trusted first value. Decode the color, then keep the unique target with that color in the given first fiber.

## Exact numbers and the one-bit gap

For one wrong bit let L be the least n with K_m(n+1)≤2^n. The radius-one balls prove n≥L. At length n, choose the columns of a binary parity-check matrix to be distinct nonzero vectors of length r=ceil(log₂(n+1)), including the r standard basis vectors. Its kernel has size 2^(n−r) and distance at least three. At m=2 the sphere bound excludes 27, and the length-28 code with r=5 has 8,388,608 words, enough for 6,324,023. At m=3 the bound excludes 28; the length-29 code has 16,777,216 words, enough for 12,648,046.

At n=L+1 the parity-check construction always has at least 2^L/(L+1) words, because 2^ceil(log₂(L+2))≤2(L+1). Thus L≤n_opt≤L+1 for all m, with no unproved assumptions about codes or Pell height. For example the next two precision ranges are 51–52 bits at q^4 and 52–53 at q^5; these ranges are not exact lengths. At m=1 a two-word repetition code gives the sharp length three for one wrong bit, consistent with the [residue-field packet result](https://github.com/eliottcassidy2000/math/blob/b8882ea668edc906fc01a288f241b6aaf1b4eb64/research/collatz-pell-optimal-faulty-binary-packets-on-reflection-paths-and-cycles.md).

This prices payload bits from a fixed shifted reader, not the number of prime-power address reports or the cost of acquiring an orientation mark.
