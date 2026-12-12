# A sharp one-third same-order augmentation in lifted cap-one hosts

Write cap b for triangle-supported graphs with at most b triangles through every edge. Given **any tripartite cap-one host** H with parts U,V,W, form a new cap-one host on 2|U|+|V|+2|W| vertices as follows. Duplicate U,W with tags 0,1 and keep V untagged. Duplicate every UV and VW edge in the natural way, but keep only matching tags on UW edges. Then, without changing this host's vertex set or deleting any edges, insert **one third of its old edge count** and keep cap two. This is the largest possible augmentation if new edges are restricted to the outer pair U×W.

The construction gives explicit hosts with same-order gains n² exp(−O(√log n)) at cap one to two. It does not prove an additive gap for the true extremal values M₂(n)−M₁(n), because the starting hosts are not shown to attain M₁(n).

## Match the tags before allowing both

Let H have t triangles. Since every base edge has exactly one page, there are t edges of each color-pair type. In the lift every old edge still has exactly one page: its unique projected triangle dictates the third base vertex. The matching-tag condition then dictates the third tag if needed. Thus there are 6t old edges, 2t of each color-pair type.

For each base UW edge uw, add u₀w₁ and u₁w₀. Its unique old page through v supplies exactly one page for each new edge; the common vertices are in the unchanged middle part. The new edges add one page to each old UV and VW edge, and none to any old UW edge. Indeed the unique projected page of an old UV or VW edge supplies its one possible alternate outer tag. Consequently there are 2t insertions, every old middle-incident edge ends at cap two, and the old and new outer edges stay at cap one.

This gain is optimal for an outer-pair-only augmentation of this host. Every added supported outer edge must use at least one old UV and one old VW edge in a new triangle. These consume one unit of remaining capacity each; there are only 2t old UV edges, each with one unit. This counting argument permits nonedges over *any* pair of base vertices, not just pairs projecting to old UW edges. Several new outer edges can share a vertex, so this uses more than the [eligible-nonedge matching reduction](https://github.com/eliottcassidy2000/math/blob/6071fd34e52f9cb722a069a6b2785331284ab8c1/05-knowledge/results/hadamard_erdos600_matching_conflict_same_order_20261212.md), which applies to arbitrary hosts.

## Dense certified examples

For odd N take a progression-free set S⊂[1,(N−1)/2] and three copies of Z/N. Put triangles (x,x+s,x+2s) for all x and s, and retain their edges. Each supported edge has exactly one page: an unintended triangle would give s₁+s₂=2s₃ modulo N. All three terms in that equality are less than N as integer sums, so it reduces to an ordinary progression, which is trivial. Knowing an edge then recovers the shift, using invertibility of 2 for UW. Thus H has t=N|S| triangles. The tagged host has order 5N and the augmentation adds 2N|S| edges at that very order. [Behrend's progression-free construction](https://pmc.ncbi.nlm.nih.gov/articles/PMC1078964/) supplies |S|≥N exp(−O(√log N)); padding by isolated vertices gives this scale of examples at every sufficiently large order.

**Proof target that remains.** Same-order capacity can be a positive fraction of the edge count in these near-quadratic hosts. The missing step for [Erdős #600](https://www.erdosproblems.com/600) is to force a comparable insertion or repair in *extremizers* at the same order, without assuming this paired tag form or replacing their vertices by copies.
