# The odd coordinate fault bound is sharp at every multiple of 2k+1

Use distinct probes I+E_ij on a fixed binary d-coordinate basis. For a fault budget 2t+s=2k−1, the separation needed between the scalar transcript and every nonscalar transcript is 2k. The previously established lower bound is kd+ceil(kd/(2k+1)); it is attained whenever d=(2k+1)g, for every k≥2 and g≥1.

Construct an undirected bipartite graph with g blocks of K_(k+1,k). In each block mark a matching of k edges between the two shores. Delete those edges, and for each matched pair connect its endpoint on the larger shore in block i to its partner on the smaller shore in block i+1, cyclically. With g=1 the original graph results. Probe both directions of every edge. The two degrees are k and k+1, and the probe count is 2k(k+1)g.

For any off-diagonal entry the probe coverage is indeg(a)+outdeg(b)−1[b→a]. On an edge the two degrees add to 2k+1; off an edge they add to at least 2k. It remains to check the diagonal cuts. The undirected graph has edge connectivity at least k:

* A block split by the cut contributes at least k−1 internal edges. For k=2 its internal graph is a path. For k≥3 take the smaller side within that block, of size h≤k. The minimum internal degree is k−1 and a bipartite h-set spans at most floor(h²/4) edges. Its boundary is at least (k−1)h−floor(h²/2)≥k−1: use h=1 directly, and the concave quadratic on 2≤h≤k.
* If at least two blocks split, their internal contributions total at least 2(k−1)≥k.
* If at most one block splits and two unsplit blocks are on different sides, there is an adjacent opposite pair among the unsplit blocks (the cyclic order minus at most one block is connected). All k shifted matching edges on that seam cross.
* Otherwise there is one split block and all other blocks have the same color. Each deleted matching edge that would have crossed within the split block now contributes at least one crossing via a neighboring block, because its endpoint on the opposite color has an external edge. The original complete bipartite graph had edge connectivity k: on a smaller side of size h≤k the bound kh−floor(h²/2)≥k holds for k≥2 (h=1 directly, then concavity). Thus the split block and its external edges pay at least k. For g=1 use that same original bound.

Bidirection doubles every cut to at least 2k, as required. This creates an infinite connected family of optimal banks; a disjoint union of the sharp small banks would preserve coordinate coverage but fail on diagonals constant separately on each block. The k=1 family is covered by the earlier subdivided cycle-and-spoke construction. Dimensions not divisible by 2k+1 are not settled here.
