# Sorting can lose exponentially many zero entrances without changing the top band

[The top-band theorem](https://github.com/eliottcassidy2000/math/commit/92cf495a2599e8e69522e9c91bf9a4938d90e092) concerns the connected component through total charge. Counting all zero preimages gives a different objective.

Let f_e(x)=|x−e| on nonnegative integers. For k≥1 take the driver multiset consisting of (2s,2s,3s) for s=8^j, j=0,…,k−1. Put larger scales first in both words. In the first use (2s,3s,2s) inside every scale; in the second sort the entire multiset decreasingly, using (3s,2s,2s). The first has exactly 3·6^(k−1) zero preimages; the decreasing word has exactly 2·4^(k−1). Both have only their total charge 8^k−1 in their connected top zero band. This does not imply the first ordering is generally optimal, or make any prime-supply claim.

Proof: inverse branches at a driver e are e+y and, if y≤e, e−y (deduplicate at y=0). For 0<y<s, the (2s,3s,2s) block has preimages s±y,3s±y,7s±y; the (3s,2s,2s) block has just 3s±y,7s±y. For y=0 the mirrored pairs coalesce, giving three versus two. After reversing all smaller scales each surviving y is positive and at most their charge, 7Σ_{i<j}8^i=s−1. Hence at every larger block the six-versus-four rule applies uniformly. Different y values have disjoint preimages because the forward block is a function. The last physical driver is 2, so the top-band backward scan fails immediately in both orders.

The counterexample starts at (2,3,2) versus (3,2,2), with zero preimages {1,3,7} versus {3,7}. The 8-adic spacing keeps branch ranges separated; it is not a condition on prime packets.
