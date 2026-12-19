# Split Frobenius gluing has no finite Helly number

For every k≥3, there is a finite flat split order, with exactly k nondiscrete rational primes, such that **every proper subset of the lifts can be chosen to commute on the full order**, but the k lifts cannot be chosen together. All congruence partitions have just two blocks. This extends the [five-coordinate pairwise example](split-frobenius-pairwise-compatible-no-triple-five-coordinates.md) to unbounded compatibility order. It is a finite selector theorem, not a statement about absolute shtuka categories.

## The full binary dictionary

Index the coordinates of the split order by a set X⊂{0,1}^k. The partition at the i-th marked prime is the bit at position i; all other primes have the discrete partition. Require full pair projection: every pair of bit positions sees all four pairs of values among the same marked points X.

A Frobenius selector for i fixes the i-th bit and picks a representative for each of its two values. It must preserve the j-th partition for all j≠i. For each such j, some j-bit block meets both i-bit blocks (indeed both do), so the two selected representatives must have the same j-th bit. Hence the allowed selectors at i are exactly axis-i edges wholly in X, projecting each point to the edge endpoint with its old i-th bit. Conversely such an edge projection preserves every partition on the original order.

For i≠j the composition of the two selectors is a constant map, since the first edge has the other bit fixed. The two compositions agree iff the two axis edges meet, in which case the constant is their common endpoint. More generally a subset of selectors admits a commuting choice iff some vertex of X is incident to an axis edge for every direction in that subset. Necessity also follows from the image of the product of commuting idempotents, which is nonempty and fixed by each. Sufficiency uses those incident edges.

## An arbitrarily large minimal obstruction

Use X={x : the Hamming weight of x is 1 or 2}. Its size is k+binom(k,2). Full pair projection holds: 11 exists by taking the two named positions, 01 and 10 are unit vectors, and 00 is a unit vector in a different position. At a weight-one point e_j every direction except j is available; at a weight-two point precisely its two support directions are available. Thus no point supports all k directions, but any k−1 omitted-index test works, using the same e_j for every retained lift. All these lifts still preserve the **omitted** congruence partitions, so this is a genuine failure of joint choice on one fixed order, not a change of base.

The local records needed to glue are not just the truth values of finitely many pairwise, triplewise, or size-b tests. In this class the full obstruction is the absence of a single vertex incident to every named direction. The number of coordinates above is an explicit quadratic upper bound, not claimed minimal for k>3.
