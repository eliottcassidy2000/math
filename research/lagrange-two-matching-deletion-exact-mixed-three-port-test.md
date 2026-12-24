# Exact 2+1 attachment criterion after deleting two perfect matchings

This resolves the three-port mixed case left open in [the six-port classification](https://github.com/eliottcassidy2000/each-problem/commit/ec437196ce1447a097d6cc588915893c9fc51ee8). Let G be K_(n,n) with a union of two perfect matchings removed, possibly overlapping, n≥9. Mark left vertices a_1,a_2 and a right vertex b. Write M(v) for a vertex's missing-neighbor set. A right vertex is exclusive to a_i if it misses a_i but not the other marked left vertex; it is common-missing if it misses both. These names refer to only the two marked left vertices.

**Criterion.**
- If b misses neither a_i, no exact port metric exists.
- If b misses both, an exact port metric always exists.
- If b is exclusive to a_1 (interchange indices for the other case), b must be the **only** right vertex exclusive to a_1. If b has a second missing neighbor c, necessarily an unmarked left vertex, every right vertex exclusive to a_2 must also miss c. These conditions are sufficient.

This tests only the missing neighborhoods at the three named ports and the one possible extra site c. It is not a full classification of 2+2 profiles.

## Necessary conditions via disjoint unit sets

Use a finite measure-space cut representation, orienting all sets relative to a right vertex b_0 adjacent to a_1,a_2 and to c if c exists. Such a choice excludes at most six right sites. The marked left vertices have disjoint unit sets U,V: their distance from b_0 is one and from each other two. An unmarked left vertex adjacent to b_0 has a unit set disjoint from both U,V, by its exact distance two from a_1 and a_2. Right vertices have norm at most two via graph distance to b_0.

If b misses neither mark, then when b is different from b_0 its exact distance from b_0 is two (also when analyzing this case choose b_0 different from b). Its distance one from each of U,V forces its set to be U∪V. Choose an unmarked left vertex adjacent to both b and b_0, possible since they omit at most four sites between them. Its unit set is outside U∪V, so it would be distance three from b on an actual edge. This is impossible.

For b exclusive to a_1, its set is V∪W for a unit set W disjoint from U,V, forced by its distances three and one to the two marks. A second right vertex s exclusive to a_1 would have set V∪W' with W' disjoint from W, since its exact distance from b is two. There is an unmarked left vertex adjacent to b,b_0,s: at most six sites are omitted by those three and at most two are marked. Its unit set must be contained in both W and W', a contradiction. Conversely any right vertex exclusive to a_2 must have set U∪W, since its exact distance two from b forces the full overlap of its external unit with W. If c is additionally missing from b, c has a unit set outside U,V,W. It cannot have an edge to a set U∪W. This is exactly the second necessary condition.

## Explicit coordinate sufficiency

Use unit atoms U,V,W,Z with distinct names below (extra atoms are allowed). All assignments give every graph edge Hamming length one, and all requested port distances follow from the named missing pairs.

**If b misses both marks:** give left marks U,V and all other left vertices W. At b use W∪Z. A different common-missing right vertex uses W∪Z' with a fresh atom Z'. Right vertices exclusive to a_1 use V∪W, those exclusive to a_2 use U∪W, and those missing neither use the empty set. The named b has distance two to each other right vertex and distance three exactly to its two missing left vertices.

**If b is exclusive to a_1:** set b=V∪W and the left marks U,V. Give unmarked left vertices W, except the optional second missing neighbor c, which receives Z. Right vertices missing neither use the empty set. Those exclusive to a_2 use U∪W. Common-missing right vertices use W∪Z; these vertices must be adjacent to all unmarked left vertices because their two missing sites are the marks. In particular adjacency to c, when present, is legal at distance one. There are no other right vertices exclusive to a_1 by the criterion. If c exists it has no edge to those exclusive to a_2, also by the criterion. All the required distances are as claimed.

One consequence for the single deleted cycle of length 2n: if the two marked left vertices have consecutive indices, their common missing right neighbor is a valid third port. If the marked left vertices are not consecutive, they have no common missing neighbor and each has two exclusive missing neighbors. In that case **no** opposite single port works. For other deleted components, the exclusive case permits exactly the localized exceptions in the criterion.

This is a hand reduction of the [port-pattern LP](https://github.com/eliottcassidy2000/math/commit/06e2ecc0ad4debccf7cebd76a0aa93684d3cdc12) for 2+1. It uses the actual missing-neighbor relation, not only degree or component size. Archive lenses: [two-ended stress supplement](https://github.com/eliottcassidy2000/math/commit/40e11b1d140c3683ac8cd1a5b0c2c67ccaf9fc48), [relative acyclicity through deletion](https://github.com/eliottcassidy2000/math/commit/de30198be2b3ac17ceece4bfbeb184b717db6753), and [the opposite-quadrangle secant ledger](https://github.com/eliottcassidy2000/math/blob/e839205abb8c66209b7273725ffae78f151e08e7/research/project11-rank-three-quadrangle-second-third-RS-boundaries.md). As in the earlier argument, eligible maximum-cut blocks extend the weighted cut bound under the other block and triangle-freeness hypotheses; the general conjecture is open.
