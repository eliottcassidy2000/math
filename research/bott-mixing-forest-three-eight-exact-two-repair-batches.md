# Exactly six two-batch reads at the 3+8 mixing cutoff

The [forest syndrome model](https://github.com/eliottcassidy2000/math/blob/6966e6ac694a59cf252e6d80699adacf8276ecdf/research/bott-mixing-forest-exact-cross-syndrome-tree-search.md) names two omitted trees after a bad cut. There is one wrong endpoint in each, and the lie has been spent. A tree-edge read asks on which side of that edge its endpoint lies. An old cross-edge reread tests one exact candidate pair. All other probes are constant on this branch. At the first odd cutoff, use a 3-vertex tree and a balanced-edge 8-vertex tree, for example the path on eight sites.

**Two repair batches require exactly six reads, even allowing old-edge rereads.** The first batch can read an edge bisecting the 8-tree. After that, read both remaining edges of the 3-tree and all three edges of the indicated 4-tree. For comparison the [last-batch bound](https://github.com/eliottcassidy2000/math/blob/6966e6ac694a59cf252e6d80699adacf8276ecdf/research/bott-mixing-forest-exact-cross-syndrome-tree-search.md#the-last-parallel-batch-has-a-different-exact-price) is nine reads if no feedback is available during repair, while five suffice with full feedback when the 8-tree is recursively bisectable. These counts are for the detected-error branch, not for the number of batches of the entire complete-graph strategy.

## Why five cannot work in two batches

If the first batch uses q reads of which p are old cross-edge tests, the other q−p tree tests partition the product of endpoint sets into rectangles. With x cuts in the 3-tree and y in the 8-tree, one rectangle has size at least ceil(3/(x+1)) ceil(8/(y+1)). Each point test can remove at most one pair from that rectangle along the all-negative point-test response. For q=1,…,5, minimize this lower bound over allocations x+y=q−p and 1≤p≤q, subtracting p. This gives respectively 23,11,7,3,2 remaining possibilities. Every entry is greater than the capacity 2^(5−q) of the final batch; these rectangles still have at least one point, so the chosen negative response exists.

If no point tests occur in batch one, the surviving rectangle is a pair of connected components of the cut trees. Its final exact budget is a+b−2 for sizes a,b by the [parallel-batch lemma](https://github.com/eliottcassidy2000/math/blob/6966e6ac694a59cf252e6d80699adacf8276ecdf/research/bott-mixing-forest-exact-cross-syndrome-tree-search.md#the-last-parallel-batch-has-a-different-exact-price), which allows point tests. A largest component of each tree can occur together. The total is therefore at least
```
min_x [ x + ceil(3/(x+1)) − 1 ]
+ min_y [ y + ceil(8/(y+1)) − 1 ] = 2 + 4.
```
This includes the zero-first-batch choice. The lower bound does not require the 8-tree to be bisectable.

## Any number of rounds for paths, when only omitted edges are used

For an endpoint on a path with a possible vertices, let
```
C_R(a) = min { (s_1−1)+...+(s_R−1): positive integers s_i, product s_i ≥ a }.
```
This is the exact worst cost with R batches of path-cut queries. A batch of s−1 cuts divides the current path interval into s nearly equal pieces, and any such batch has a surviving piece of size at least ceil(a/s). Iterating on largest pieces proves the converse. Empty batches are encoded by s=1; at a fixed total cost the product is maximized by arities differing by at most one, by replacing x<y−1 with x+1,y−1. For two path endpoints the exact threshold-only cost is C_R(a)+C_R(b): allocate each batch independently for the upper bound; for the lower bound choose a largest surviving interval in each simultaneously and induct on remaining rounds. Old-edge point tests are not covered by this general formula, but the 3+8 calculation above shows they cannot improve its two-round value.

This shares the [bounded-feedback Gilbreath audit](https://github.com/eliottcassidy2000/math/blob/40380e5b80e132559a1e12d51bcc9c09bb1d8a7b/research/gilbreath-two-audit-bounded-feedback-batch-tradeoff.md)'s product-of-branching-factors proof. Here k path thresholds create k+1 intervals. The Gilbreath audit can make up to 2k changes on a cyclic suspect list; that is a different read geometry. Neither model identifies a physical tournament lift or proves a prime-sign mismatch.
