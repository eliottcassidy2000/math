# Peeling the marked five-packet graph in the Moore-57 equality case

**Conditional on a 90-site mod-five equality word.** Use the two monochromatic 45-site supports, their named cycles, the two banks of 90 five-packets (with their five support sites marked), and the 2,025 two-packets with their names (u,v) in the 45×45 grid. In addition to those marks, retain which grid cells are adjacent to each five-packet. This is finer data than the [32-plus joint grid compression](https://github.com/eliottcassidy2000/math/blob/d30883fce6a95cd924e81210dd31d4e77a91cbee/research/moore57-support90-cross-packet-and-grid-compression.md), which sees the cross operator only after multiplication by both support incidence matrices.

**Result.** The finer read reconstructs every edge within either same-sign five-packet bank by deterministic peeling. The cross-sign decoder is also exact: combining the global degree-defect ledger with a two-step same-sign charging argument rules out every possible stall. Thus **all edges on the 180 five-packets** are reconstructed. These are conditional readout results, not proofs that the equality word exists or fails to exist.

## Turn grid endpoints into packet unions

Fix a five-packet t and choose a sign of support. A support site of that sign is either adjacent to t or has one common neighbor with t. Its length-one route (when present), and its length-two routes via support sites, can be read from the support marks and cycles. Its length-two routes through grid cells are read from the retained grid incidences: a neighboring cell contributes its support label on the chosen axis. A common neighbor cannot be a zero-packet. The residual support sites therefore form exactly the disjoint union of the marks of the five-packet neighbors of t on that sign. They are disjoint because two such neighbors sharing a support site would give two common neighbors for t and that site. This argument includes the cross-sign case, where there is no length-one route or route through the support. Apply subtraction as a set operation on named sites, not on counts.

Distinct five-packet marks on the same sign intersect in at most one site (otherwise those packets make a four-cycle through two shared support sites). This makes disjoint unions of at most four such marks particularly easy to decode: every five-packet contained in the union must be one of the selected packets, since an unselected one meets at most four points of the union. No optimizer or matrix inverse is needed. After removing already known packet neighbors, apply this decoder to the residual union. The threshold is sharp for linear five-set systems without additional restrictions: on a 5×5 grid the five row blocks and the five column blocks give the same union. This example is not an actual Moore completion.

## Same-sign peeling cannot stall

The [integer packet budget](https://github.com/eliottcassidy2000/math/blob/6bc0932b0be7cae180af063df15453d935005da8/research/moore57-mod-five-equality-five-packet-edge-budget.md) gives at most 50 edges of one sign, so at most 20 packet vertices have same-sign degree at least five. Initially decode all rows with residual union of size at most 20, keeping their incident edges as known. At each step subtract these known blocks from unprocessed rows. If peeling stalls, every remaining packet needs at least five neighbors among the remaining packets. A graph of minimum degree five with no triangles or four-cycles has at least 26 vertices: from a root there are five distinct first neighbors and at least twenty distinct new second neighbors. The remaining same-sign graph has at most 20 vertices, so a stall is impossible. In fact the same argument works whenever e<65, independent of the sharper 49-edge bound.

An equivalent uniqueness check: for two candidates with the same read, any row that changes must lose and gain at least five neighbors. A lost five-set must have all its sites covered by added five-sets because the unchanged sets were disjoint from it. Each added block can cover at most one. But the deleted subgraph would then have minimum degree five on its nonisolated vertices and at least 65 edges.

## Cross-sign ambiguity has a girth bill

For two compatible cross-sign graphs, use only edges deleted from the first. Each nonisolated vertex has degree at least five by the same lost-block argument (and likewise in the graph of inserted edges). There are no four-cycles in the deleted bipartite subgraph. A root on either sign has five opposite neighbors, each with at least four additional neighbors in the root sign, all distinct. First this gives at least 21 sites on each sign.

There is a stronger restriction because five-packet marks live on only 45 support sites per sign. Write n for the smaller changed side and m for the larger. A pair of changed packets on the smaller side can share at most one deleted neighbor. If the two marks meet at a support site, the pair cannot share even one deleted neighbor: that site would be another common neighbor. Distinct meeting pairs are counted exactly once by the support points, since two blocks meet in at most one point. For support-point multiplicities d_i on the smaller side, the other side must therefore satisfy
```
10m <= sum_over_other_side binom(deleted_degree,2)
    <= binom(n,2) - sum_(i=1)^45 binom(d_i,2).
```
The d_i sum to 5n. Convexity over integers minimizes the subtracted term at 45-r values b and r values b+1, where b=floor(n/9), r=5n−45b. Subtracting 10n too, the available budget is negative for every n=21,...,35: the values are −75, −74, −72, −69, −65, −60, −54, −52, −49, −45, −40, −34, −27, −19, −10. It first reaches zero at 36. Hence both signs have at least 36 changed packets, giving at least 180 deletions, and the same independently for insertions. If one side has exactly 36, so does the other; each support point then lies in exactly four changed marks on its sign, every deleted or inserted degree is five, and every disjoint pair of changed marks has precisely one common deleted neighbor and one common inserted neighbor.

Each changed packet had opposite degree at least five to start with, so it has same-sign degree at least two by the exact signed eigenword identity: opposite degree equals same-sign degree plus three. Thus 2e is at least 72 within each sign if there is a cross ambiguity. One can also peel the cross graph; if e≤35, at most 35 packets on each sign can survive its first pass, and the sharper bipartite argument rules out a stall: use the residual actual edges as the candidate deleted subgraph, with minimum degree five and the same pair veto. Above that threshold one can still report the unpeeled core without declaring different realizations possible.

## The global defect pins an ambiguous cross budget to 42–44

For this refinement combine both sign banks and use the existing [41-packet bound](https://github.com/eliottcassidy2000/abstract-structures/blob/ca0a31cc15a3e33885d05b1a70cf090527b16419/abstract-concepts/moore57-support90-cross-packet-hidden-trade-41-and-gilbreath-carry.md). It also applies to a cross-peeling stall, since it counts the residual actual edges with minimum degree five, not the added edges. Let k,l be the numbers of changed packets (or packets in a stalled cross-core), so each is at least 41. Write a for the degree into one's own sign on the five-packet banks and use the definitions of a on other sites from the [integer budget](https://github.com/eliottcassidy2000/math/blob/6bc0932b0be7cae180af063df15453d935005da8/research/moore57-mod-five-equality-five-packet-edge-budget.md). On a sign with k changed packets, the changed packets consume at least 2k of its 2e same-sign degree sum. At most 2e−2k unchanged packets can have positive same-sign degree. Consequently at least 90+k−2e five-packets on that sign have a=0. Each contributes two to the nonnegative defect sum (a−1)(a−2) on T and H. The Z term (a−2)(a−3) is also nonnegative. Thus
```
1320 − 26e >= 2(180+k+l−4e) >= 524−8e.
```
This forces e≤44. In particular 45 through 49 cannot have an ambiguous cross graph under the same read.

At the lower end e≥k,l≥41. For a changed bank of size k, at least 2k−e same-sign edges are internal to that set: sum its degrees, charging each same-sign edge once and internal edges a second time. Each such pair is another banned pair in the pair ledger, disjoint from the common-support banned pairs (triangle-freeness). At k=41, the 41 marks contain 205 point incidences, so the convex common-support charge is at least 45·6+25·4=370. Thus the capacity for deleted-neighbor pairs on that bank is
```
binom(41,2) − 370 − (82−e) = 368+e <= 412.
```
If e=41 the capacity is 409, too small to serve the other bank's 410 pairs. This proves e≥42. At k=41, 412 rules out a larger other bank, and leaves only two spare pairs above 410. One deleted degree of six would cost five spare pairs. It is impossible on either side. The same reasoning applies to the inserted graph, since the named unions give equal deleted and inserted degrees at each vertex. Thus the 41×41 trade, if realizable for e in {42,43,44}, must replace precisely 205 edges with 205.

## Closing the last four sizes by same-sign two-step paths

The previous section is a bound, not the final result: charge two-step same-sign paths as in [the independently developed 44-packet bound](https://github.com/eliottcassidy2000/math/blob/8523bdbf97f1bd6517e1c60c36e009e4d196213c/research/moore57-support90-cross-packet-hidden-trade-44.md). The new point is that after the global degree defect enforces e≤44, this further charge closes **every** possible case.

Let k be the smaller changed shore, or the smaller shore of a putative stalled decoder. We already know 41≤k≤e≤44. On this shore let b be the number of same-sign edges induced by these k packets, so b≥2k−e. The number of unordered endpoint pairs of same-sign two-step paths with all three sites in these k packets is at least 2b−k, by binom(d,2)≥d−1. These pairs are distinct (no four-cycle), disjoint from the b adjacent pairs (no triangle), and disjoint from the pairs already sharing a support site (no four-cycle). None can share a residual cross neighbor. Hence the same-sign pair charge is at least b+2b−k≥5k−3e, which is at least 5k−132. The maximum number of available endpoint pairs on the smaller shore is therefore
```
k      choose(k,2)    support charge  same-sign charge  available   required ≥10k
41             820               370                73        377             410
42             861               390                78        393             420
43             903               410                83        410             430
44             946               430                88        428             440
```
Every row fails. The argument uses only that the residual actual graph has minimum degree five, so it is constructive: alternately decode packets with at most four unresolved neighbors on either sign, removing known neighbor marks from the appropriate union, and this never stalls. No candidate overall Moore graph or minimum word is discarded merely by having an edge budget in this range. What is excluded is ambiguity of the marked packet edge assignment.

## Why this read is different

The [cycle Gram calculation](https://github.com/eliottcassidy2000/math/blob/b5e18a762bf5725b0e0972831d57a312e0722dec/research/moore57-support90-packet-gram-local-cycle-fingerprints.md) fixes sign-local linear invariants but not the edge assignment. The full grid compression keeps both sign indices but pools over packet identities. The extra marked information used here is exactly the cell-to-packet adjacency on the common grid. The idea parallels the [staggered Gilbreath endpoint read](https://github.com/eliottcassidy2000/math/blob/2fffb5e38b914ce89851c71a252ac038cffaa68f/research/gilbreath-staggered-overlap-mixed-precision-endpoint-criterion.md) only in keeping named endpoints: the decoder here needs set unions of pairwise one-intersecting blocks. Nested Pascal cones do not satisfy that assumption and the proof gives no prime-gap or divisibility estimate. The girth count is the elementary Moore neighborhood argument (compare [Hoffman and Singleton](https://doi.org/10.1147/rd.45.0497)), applied here to the subgraph of an unresolved trade, not to a presumed new Moore graph.
