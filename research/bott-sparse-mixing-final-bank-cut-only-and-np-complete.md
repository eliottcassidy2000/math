# Sparse bad-syndrome banks: cut-only decoding and NP-complete parallel optimization

In the [forested one-lie model](https://github.com/eliottcassidy2000/math/blob/6966e6ac694a59cf252e6d80699adacf8276ecdf/research/bott-mixing-forest-exact-cross-syndrome-tree-search.md#the-last-parallel-batch-has-a-different-exact-price), read all edges outside a named spanning forest. A nonzero component syndrome names two trees A,B and certifies that the unique lie has already been spent. In a sparse host the eligible endpoint pairs form an arbitrary nonempty set C⊆V(A)×V(B), namely the actual cross edges. Correcting any one such edge gives a unique legal completion by peeling the known tree boundaries, and all completions are distinct. The available follow-up questions are the tree-edge cuts in either coordinate, or a reread asking equality to one particular pair. Compare [the archived staircase Smith network](https://github.com/eliottcassidy2000/math/blob/b651bd5ea0f7183952696c4fa8e56cc338948714/01-canon/theorems/THM-805-tutte-polynomial-of-the-staircase-smith-network-and-the-harmonic-measure-bridge.md): the geometry of the marked comparison family can retain complexity that rank and counts erase.

## Parallel batch: point reads can always be removed

For fixed tree cuts, the surviving signature buckets are the occupied rectangles induced by forest components in each coordinate. If |C|=s and there are z occupied rectangles, the exact additional point reread cost is s−z: each bucket needs all but one of its candidates individually named. If a bucket still holds two pairs, select a new tree cut separating them (one coordinate differs; they are in the same uncut tree component in that coordinate). This increases z by at least one while adding one read. Iterating gives a pure cut bank no more expensive than the original batch.

Thus the exact problem is to mark a minimum set of edges in the disjoint union of the trees so that for every distinct (a,b),(a',b')∈C, at least one marked edge lies on the path a→a' in A or the path b→b' in B. This hits a union of two paths, one possibly empty, not a rowwise count. For C a full product it recovers the exact a+b−2 theorem.

## NP-completeness already for two stars

Reduce from maximum independent set on a nonempty simple graph G=(V,E) with no isolated vertices (isolated vertices can be removed and billed separately). Put the leaves V∪{z} on the left star and E on the right star. The candidate pairs are

    (u,e), (v,e), (z,e) for every e={u,v}.

They are realized by choosing precisely these actual cross edges; the star centers themselves are not candidate endpoints. Each star probe either names one leaf or leaves it in that star's common unqueried class. Let U⊆V∪{z} be the unqueried left leaves and W⊆E the unqueried right leaves. No column may have two candidates with their left endpoint in U, so U∩V is independent, and if z∈U then U={z} (unless all actual vertices were isolated, which was excluded). No row may have two candidates with right endpoint in W; the reference row z forces |W|≤1. Conversely, for any independent U⊆V and any singleton W, there is no collision: columns contain at most one unqueried left candidate and W is only one column. The exact optimum is therefore

    |V| + |E| − α(G).

Membership in NP is immediate by inspecting signatures. This is hardness of optimizing a final batch in a fixed syndrome branch, not hardness of decoding a given bank or any claim about the complete-host adaptive strategy. All 814 no-isolate labeled graph cases on 2 through 5 vertices were verified by subset enumeration.

## Adaptive batch: point reads still do not help

Take a decision tree node reading equality to one pair c, and let D be its no branch on C∖{c}; the yes branch can stop. Feed the truthful answers for c into D, extending any otherwise unreachable branch arbitrarily to a leaf. At most one candidate c' in C∖{c} can follow that transcript. If there is such a c', replace the equality query with a tree cut separating c and c'; if there is none use any cut (or omit the question). After that cut run D on both branches. Relabel the leaf reached by c on its branch, since no other feasible pair can share it there. Depth does not increase. Eliminating equality questions starting at the bottom gives an optimal pure-cut tree. Exhaustive minimax, with and without point rereads, agrees on all 2,608 nonempty masks of the tested 2×2 through 3×3 path/star presentations.

Consequently on two ordered paths the exact adaptive continuation is a rectangle dynamic program even for arbitrary sparse cross edges. State is a rectangle of index intervals; only candidates inside it survive. Empty or singleton states cost zero. Otherwise minimize one plus the maximum of the two child costs over vertical and horizontal cut lines splitting the candidate set. With prefix counts this takes O(a²b²(a+b)) time and O(a²b²) space. The result separates the choice of a parallel comparison panel, which can encode arbitrary independent-set constraints, from optimal feedback in the path-based register. It is a finite comparison theorem, not an arithmetic gluing or absolute-shtuka construction.
