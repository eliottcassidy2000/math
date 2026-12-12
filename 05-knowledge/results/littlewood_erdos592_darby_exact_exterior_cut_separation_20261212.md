# Exact exterior lengths cannot be synchronized on a Darby triangle

2026-12-12. This supplies a precise boundary to the [finite-group and endpoint synchronization](https://github.com/eliottcassidy2000/math/commit/9ed9c8c15367322ae7385a75d92870682f53a202), using the elementary mechanism behind [central-run nesting](https://github.com/eliottcassidy2000/math/blob/e1369f3f3dc8007c4f6f655bbae90c76a13cecde/05-knowledge/results/ramanujan_erdos592_darby_nested_center_palette_barrier_20261212.md). Exact lengths are not merely another unbounded statistic that the known phase-programming proof has yet to match: a single cumulative exterior length is necessarily different on two edges of **every** triangle. This is not a finite palette.

## Cut separation

For an edge X→C in [Darby's Γ₁](https://doi.org/10.1006/jctb.1999.1903), let c_1,c_2,c_3,c_4 be the four nonempty C-run lengths in the nine-run projection. Let
```
d(X,C) = (c_1, c_1+c_2, c_1+c_2+c_3).
```
The three entries are the three gaps in C containing the three interior X-runs, respectively. They are strictly increasing and lie between 1 and |C|−1.

In a triangle A→B→C and A→C, write u=d(A,C) and v=d(B,C). Then none of v_1,v_2,v_3 lies strictly between u_1 and u_3. Indeed the numerical span of C contains no B-box: the B coordinates in that span belong to B's three box-free interior runs relative to C. If the span met two different A-runs in A→B, it would contain the intervening complete B-run, which must carry a B-box. Hence every A-coordinate in the C-span lies in one A-run of A→B. No B-coordinate can lie between two of those A-coordinates. A strict cut inequality u_1<v_j<u_3 would put an entire nonempty interior B-run of B→C there, a contradiction. Equality at an end is not excluded by this argument.

In particular u_1<u_2<u_3 forces **d_2(A,C)≠d_2(B,C)**. No choice of wildcard padding, arbitrary countdown pauses, or exact numerical labels can make the second exterior cumulative length agree on both edges with second endpoint C.

## Consequences and the remaining gap

* The single integer d_2 is a canonical countable edge palette with no monochromatic triangle. It is distinct from coloring by the length of the middle *interior* word. On each backward link of a fixed C (earlier X with X→C) it gives a proper vertex coloring with at most |C|−3 colors, indexed by 2,…,|C|−2.
* A full triangle fingerprint coincidence of the known style cannot be proved for any reader retaining d_2 exactly. On the other hand, unequal integer readings may still receive the same color under a finite function. The result neither constructs a finite palette nor proves that all finite functions of exact lengths fail.
* A bounded word-length subhost would make this particular palette finite, but cannot have the full order type: the lexicographic order type of a prefix-free family of words of lengths at most L is at most ω^L. One proof pads each word to length L with a fixed placeholder, preserving comparisons at the first differing position, and uses the lexicographic order of L natural coordinates. The terminal words of Darby's host are prefix-free. The backward-link bound is therefore not a uniform finite bound, nor does it answer [the separate forward-link question](https://github.com/eliottcassidy2000/math/blob/807e210b22379d38c78c1253ef1d8a25b60d499c/05-knowledge/results/euclid_erdos592_darby_edge_link_rank_and_unbounded_codegree_20261212.md).

This is a restriction on attempted proofs for [Erdős #592](https://www.erdosproblems.com/592), not a decision of the problem.
