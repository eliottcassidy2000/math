# The depth-38 sparse-hot wheel is exactly a vertex-cover problem

Use at most two normalized digits ≥4 and cap the normalized digits at H=8 or 9. The first binary depth is 38 by the [sharp frontier certificate](https://github.com/eliottcassidy2000/math/commit/5e701b0065ba15aa941be643e3864193dca92290). For *any* set S of tested primes, its depth-38 guarantee holds exactly as follows.

- **Mandatory vertices at both heights:** 3, 5, 7, and 23.
- **Height eight:** in addition, choose any two of 11, 13, 17. Equivalently the optional part covers the triangle on those three vertices.
- **Height nine:** cover the same triangle **and the pendant edge 11–19**. The three minimal optional sets are {11,13}, {11,17}, and {13,17,19}. The cutoff has not changed, but the last of the three cheapest wheels gained a prime.

This extends [Euler’s removal of 17 and 19 together](https://github.com/eliottcassidy2000/abstract-structures/commit/588c350ec8fb23a2f61542841e0f653653b19f21): those two primes can be dropped when choosing the specific triangle cover {11,13}. Neither is inherently needed at height eight; at height nine, 19 is needed if one leaves out 11.

## Exact clauses: one word for each edge or forced vertex

Each row is a 39-digit word with apex 2 and at most two digits ≥4. It exhausts exactly its named set of primes. Check the successive physical offsets, including zero, modulo all primes through 37. No prime above 37 has enough slots (there are only 40).

| Exactly exhausted primes | Word |
|:---|:---|
|3|`000301103213114400030330303313022203033`|
|5|`202122013132131202212223131013104021802`|
|7|`012021012322212021201322212021024322812`|
|23|`010132122322212021087012310123222123101`|
|11, 13|`321021232101321312322120210750123212232`|
|11, 17|`212322132120123210132107801321012321021`|
|13, 17|`313210123213123210132122232101202108402`|
|11, 19|`321232120123210132197013212223221232101`|

Only the last word uses a digit nine. A wheel must hit every row, giving all the stated necessary constraints, even if arbitrarily large primes can be added.

## Sufficiency by four finite checks

The [standalone replay](../04-computation/gilbreath_hot_eight_nine_wheel_vertex_covers_20261214.js) uses the canonical bad-parent tree and seeds through length five (before then, use literal append growth). Since the binary heights are closed under absolute differences, every bad word has a bad parent. A wheel's admissibility and the hot quota pass to both subwords. Appends always come from the chosen parent; admit prepends only when the candidate's left parent is good, read off the new antidiagonal's penultimate entry. This proves completeness without a breadth visited set. The two extensions of the initial set are genuine alternate routes, not replacements inferred from a residue count alone.

| Height | Minimal wheel tested | Apices nonbinary at depths 37,38 |
|---:|:---|:---|
|9|3, 5, 7, 11, 13, 23|4,0|
|9|3, 5, 7, 11, 17, 23|6,0|
|8|3, 5, 7, 13, 17, 23|8,0|
|9|3, 5, 7, 13, 17, 19, 23|8,0|

A height-nine check implies its height-eight restriction. Combined with the exhaustion clauses this proves sufficiency for every test set, not just initial wheels. The obstruction graph expresses which omitted tests can coexist; it is not claiming that prime tuples matching the words occur. The same presentation works in other capped difference models: compute the inclusion-minimal exhausted-prime sets, then take their transversals. Geometry here is formed by actual literal witnesses, not by relabeling a fixed number of abstract vertices.
