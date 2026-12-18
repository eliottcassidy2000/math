# A relocated singleton port has an exact outgoing transport cost

The [majority-cycle decoder](https://github.com/eliottcassidy2000/math/blob/e745ecffaa07f6d7f06991c018dfaa046cb8e923/research/tournament-31-mixed-majority-cycle-decoder.md) turns a clock, given its progression packing and incoming ports, into a matching on odd cycles. Fix the progression packing and all incoming ports except one, moving that port from pair vertex u to pair vertex v. Assume the original local decoder succeeds. Then:

* If u and v lie on different decoder cycles, the move is impossible.
* On one cycle, let L be the length of the unique **even-length** arc from u to v. The move succeeds if and only if that arc has no commonly deleted interior vertex and its edges alternate, starting with an edge absent from the original matching and ending with an edge in it.
* In the successful case the outgoing match toggles exactly the edges of that arc. There are exactly L/2 old mixed triangles removed and L/2 inserted.

Here a pair vertex is deleted when covered by a fixed progression or an incoming port. The claimed feasibility assumes u is deleted only by the relocating port and v is not already deleted by something else. These are local matching statements; other clocks can impose additional restrictions on the changed mixed triangles.

## Proof

A successful decoder has a perfect matching on the vertices not deleted. The symmetric difference of the old and new matchings consists of alternating paths and even cycles. There are just two vertices of odd degree in the difference, u and v; every other vertex is matched on both sides or deleted on both. An odd decoder cycle contains no even cycle, so there must be exactly one path, from u to v, in the same component. Both matchings have the same cardinality, because relocation preserves the number of covered vertices. The difference path is consequently even, and there is just one even arc in an odd cycle. At u the original matching has no edge, while at v it has one, which gives the claimed alternating pattern. A commonly deleted interior vertex cannot carry the path. Conversely toggling an even arc meeting these conditions changes the matched set exactly at u,v and gives a valid matching; the cycle decoder then forces it to be the only one.

## Short versus long physical transport

In the 31-pentagon decoder, relocation is trapped in the original pentagon and costs either one or two replacements if it succeeds. On either 155-cycle, a successful relocation can cost up to 77 replacements in the abstract local matching problem. Every cost 1 through 77 occurs for some deletion pattern: take the even arc of length 2k from u to v, leave only the 2k vertices of the arc other than u available, match them consecutively, and delete all vertices outside the arc. Now move the deleted endpoint from u to v. This realizes the full cost range for the decoder alone, not for deletion sets that are constrained to arise from actual progression packings and incoming triangles.

This separates two kinds of locality. A one-port relocation only changes two availability bits, but the exact physical outgoing repair is the unique even arc, and can extend across almost a whole cycle. The voltage-zero pentagon case has a real obstruction to moving the port between blocks, not merely a larger cost.
