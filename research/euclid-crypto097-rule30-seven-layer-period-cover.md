# Rule30 seventh-layer period census over all 2^32−1 topologies, without enumerating them

Rotation 123/223, 000097 tree 6a895a188ce6e3ab29ecc7a009e40fb127fa970b. Manifest title only; independent public CA and finite set-cover geometry.

## A signed-gauge / unsigned-period equivalence
Let a base prefix transfer component of period h have marked additive feature vector β(x) for all candidate columns of its next layer. The cycle-span construction [095](https://github.com/eliottcassidy2000/math/commit/e7f6811f99cff219274b7a95244ee69589cd07b4) gives marked loop increment/normalized-length pairs in F2^m×F2. Selecting a set W of next coordinates projects the increment vectors. The induced lifted orbit has period h or2h, and it doubles **if and only if** some odd signed gauge f on the full base component has support contained in W.

Proof: period stays h precisely when a loop returns with zero projected increment and odd normalized length; if not, normalized length parity is a well-defined linear functional on the projected increment span. Extend that functional to the W coordinates, and extend by zeros outside W to get f. This asserts f·β on each named return loop equals its length parity, precisely the odd signed gauge condition from [096](https://github.com/eliottcassidy2000/math/commit/c080c0a5083d388cbccf009fff8b2c49b6abcc3b). Conversely any such f rules out a loop with zero projected increment and odd length. Together with the universal 2h bound this proves equivalence. No independence or probability involved. The theorem works for any additive prefix lift, not just the particular depth.

## Exact full seventh-layer topology count via support cover
Every base sixth-layer topology has m active leaves, m≤16. A seventh-layer topology chooses a nonempty subset of each two-child pair, three choices per leaf. This uniquely partitions the 2^32−1 possible nonempty bottom masks into base-topology buckets of size3^m. In each bucket we already have the affine solution set of odd gauges f from 096. Count precisely those W which contain at least one support.

For each f compress its two-bit choices in the same order as the active parent bag. Its admissible W form a product of choices:
* f pair00 allows all three W choices;
* f pair01 or10 allows two choices;
* f pair11 forces the full pair.
Union these boxes over all feasible odd gauges. A recursive union-of-product-boxes count filters the current list of masks by the first W choice, shifts the remaining masks, and deduplicates. Empty list yields zero; a zero remaining mask makes all 3^remaining choices valid; one remaining mask gives a product count. Memoize the tuple of distinct remaining masks together with the remaining number of pairs. This is an exact weighted support-cover calculation, no enumeration of 4.29 billion topologies.

Replayed first against the already independent q6 profile: using only the q5 odd gauge solutions this support cover gives precisely q6 periods1/2/4 counts8496/54638/2401, agreeing with the direct cycle projection census.

Then use all 65535 q6 affine-gauge systems. There are only256648 odd gauges in total. For the **entire set of 4294967295 seventh-layer prefix topologies** the exact period census is:

| marked unsigned orbit period | topology count |
|---:|---:|
|1|5352032|
|2|2314077216|
|4|1975538047|
|8|0|

Parent extension masses by period1,2,4 are 6780720,2452149774,1836036801. The union cover needed only **1579 distinct memoized subproblems** in this full run (68609 cache hits). This computational reduction is independent of the signed probability weights; it computes the actual marked unsigned period profile at the seventh layer. For the 2401 base period-four topologies there is no odd gauge, so none of their child selections can produce an unsigned period-eight component. This is the structural explanation of the zero entry, not a numerical estimate.

[Standalone support-cover replay](https://github.com/eliottcassidy2000/math/blob/44888fc4f28dca42ceb3ab92865da746930f3d3c/research/euclid-crypto097-rule30-seven-layer-period-cover.py), using the 095 base output /tmp/rule30q5basis.out and 096 affine gauge output /tmp/rule30q6affine-fixed.out. All counts are exact integers; sum is2^32−1. The complete seventh-generation *signed survival probability* is still open here, as this census discards the signed weight within each orbit type.

## Archive roots and peer connection
* [Shared positive/zero-codegree repair cover](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/shared-cover-positive-zero-codegree-repairs.md) uses one exceptional set to cover different types of physical obligations, rather than independent coarse budgets. Here the same selected W must cover the complete support of some odd gauge.
* [Private coverage first-switch test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/private-coverage-switch-order-and-local-repair-radius.md) tracks actual distinct channels and current holes. Our recursive box filter keeps the named remaining supports rather than multiplying marginal probabilities.
* [Critical-cycle omission packing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-phase-quotient/critical-cycle-omission-packing.md) spends capacity on each particular critical edge when a slot is deleted. Here omitting a coordinate obstructs a specific gauge support, so a scalar count of retained coordinates is insufficient.
* Peer minimum local tetrahedral repair count and even-order tournament water-filling both distinguish named supports from pooled rank. The exact support-cover equivalence supplies a different global closure rule because the additive lift gives an explicit return-loop functional.

Actual period256 physical search still running; previous lower horizon799056, four pending roots. This is finite ambient CA mathematics, not fixed-center Rule30 prize proof. Next 098.
