# The first uniform parity row reduces the gap-16 binary search to one odd strip

For a block of consecutive odd primes with all ordinary gaps at most 16 and at least 316 gaps, let
\[
u_i=(p_i-1)/2\bmod2,\qquad \Delta=1+S
\]
on the finite prime-site word. Let \(d\) be the largest index with \((\Delta^d u)_0\ne0\), its finite Newton degree. The [uniform-phase exclusions at lag 128](https://github.com/eliottcassidy2000/math/commit/b05d7190b6f3825ecd49320c095961daafb7f724) imply \(d\ge129\). Thus the first uniform-parity row of the half-gap triangle is row \(d-1\), and **it is odd**, not even. Since the [height-five cutoff](https://github.com/eliottcassidy2000/math/commit/3375b69d8e1e0783cfc11cd60a1c6cdc6063e6e4) bounds every row from 100 by 4, this first uniform row is \(\{1,3\}\)-valued. The very next row is \(\{0,2\}\)-valued and stays there at all later depths.

Consequently, if an even apex is nonzero it is exactly 2, and the last row above 2 is the first uniform row \(j=d-1\). **An even last-high strip \(\{0,2,4\}\) need not be searched**: it cannot follow the first uniform row, and cannot precede it because it is already uniform. The still-unresolved apex 3 is odd and is not covered by this argument.

## Why the first constant is one

The Newton expansion is unique on a finite word, since Pascal evaluations form a unitriangular matrix. All differences of order \(d+1\) vanish and the \(d\)-th difference is the constant 1 on its entire valid interval. A lower difference cannot already be constant, because taking another difference would annihilate it. Half-gap row \(r\) reduces to \(\Delta^{r+1}u\) modulo 2, so row \(d-1\) is the first one of uniform parity. The exclusion of both lag signs is needed: if \(d\le128\), then \(\Delta^{128}u\) would be one of the two constants; its values are just the lag-128 parity differences.

If the eventual apex is 2, then row \(d-1\) must contain both 1 and 3, since either constant word would give a zero child row. Set \(b_i=1\) on its 3s and zero on its 1s. At target depth \(T\ge d\), its 2 occurs if and only if the Pascal submask read at order \(T-d+1\) of \(b\) is 1. This is an exact unsigned reduction to a marked odd strip. In particular the degree identifies the anchor row without guessing it.

## Exact search still needed

This does not prove an unconditional binary cutoff. It reduces the height-two search to genuine 3s in the unique first odd strip, with a specified terminal Pascal read. The lag-128 exclusion by itself also does not exclude an apex of 3 at depth 315: it excludes the height-four branch. Finite Newton degree greater than 128 is therefore a localization result, not a proof that the remaining marked odd strips cannot occur.

