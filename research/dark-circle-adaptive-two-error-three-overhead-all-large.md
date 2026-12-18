# At most three reads above the two-error cut bound, even and odd

For r≥14 unresolved side bits after a clean anchor and at most two wrong extra answers, with no rereads, the adaptive budget D(r) satisfies
```
ceil(3r/2) ≤ D(r) ≤ ceil(3r/2)+3.
```
This sharpens the [two-cycle constant-overhead construction](./dark-circle-adaptive-two-error-constant-overhead.md), including the odd sizes. The additive three is necessary on some transcripts if the first batch is the even cubic bank used here; the theorem does not assert additive optimality over all adaptive strategies.

## First batch at the exact degree budget

For even r=2k≥14 use the two cycles in orders ±1 and ±s on Z/k, with s a unit not ±1, and their matching. This triangle-free cubic graph has 3r/2 edges. Its only 3-cuts isolate a singleton; its only 4-cuts isolate an adjacent pair, as proved in the prior note.

For odd r≥15 start on r−1 labels with that cubic graph. Subdivide one edge uv by the new vertex w, and also connect w to an old vertex z that is neither u nor v nor adjacent to either. The enlarged graph has precisely ceil(3r/2) edges, all vertices of degree three except z of degree four, and remains triangle-free. A cut restricts to an old cut of no greater size: the subdivided edge still contributes at least the former crossing, and the new extra edge cannot reduce it. If the enlarged cut is of size ≤4, its shorter old shore therefore has at most two old vertices (or none in the trivial old cut). After adding w it has at most three vertices. Three vertices are impossible on this shore: triangle-free induced subgraphs on three vertices have at most two edges, so their cut has at least 3·3−2·2=5. Thus 3-cuts again isolate degree-three vertices; 4-cuts isolate either a singleton of degree four or a pair of adjacent degree-three vertices. This also proves that the initial graph is 3-edge-connected.

## Three-comparison finish

List the candidate words at distance at most two from the first batch. A distance-zero candidate is unique.

If a distance-one candidate exists, its error edge is uv and every other candidate is obtained by flipping u alone or v alone, because only singleton 3-cuts are possible. Relative to that first candidate the possible flags are 00 (one error may remain), 10 or 01 (no errors remain). Read the u flag by comparing u to any unaffected label with a fresh pair:
* Answer 1 leaves only 00 with its last error now spent or 10 with none left. Another u read distinguishes them.
* Answer 0 discards 10. Read the v flag. Answer 0 settles 00; answer 1 leaves 00 with its last error spent or 01, so one more v read distinguishes them.

The unaffected labels can be reused as references provided each physical pair is fresh; each flagged label has enough unused comparisons outside the two endpoints.

If all candidates have distance two, no errors remain. Fix a candidate with its two discrepancy edges E. Every other candidate differs on a 4-cut containing both E edges. If E edges are disjoint, the cut cannot be a degree-four singleton. Its adjacent-pair shore selects precisely one vertex from each of E's two endpoint pairs. Query the two indicators on the first endpoint pair, each against an unaffected label. If both are zero, the fixed word is correct; otherwise exactly one is set, and a single indicator on the second pair distinguishes its two possible choices. If E edges meet at x, either a singleton 4-cut flips x (if x is degree four), or a pair 4-cut uses x and its unique other neighbor (if x is cubic). A putative shore consisting of the two opposite endpoints would be adjacent only in a triangle, which was excluded. Thus here at most one alternative survives and one distinguishing comparison suffices.

The candidate flips in these cases involve at most four named sites. Fresh indicator reads to unaffected labels are available because all initial degrees are at most four and r≥14. The proof needs only a clean star and arbitrary locations of the two wrong extra replies.

## Why this cubic first batch can need all three

For any edge uv in the even cubic bank, a transcript with that one altered answer has exactly the distance-one base possibility and the two distance-two singleton alternatives. A fresh comparison can test the u flag, test the v flag, or give no information: uv itself cannot be reread. On a zero reply to the first informative test, two possibilities remain, one still able to lie, so no single subsequent test always suffices. This forces at least three finishing reads for that fixed first batch, even though a different adaptive first phase might do better.
