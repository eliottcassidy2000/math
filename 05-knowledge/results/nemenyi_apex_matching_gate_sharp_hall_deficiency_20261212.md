# The apex diameter matching gate can miss exactly a third of a shore

For a near-regular tournament on 2m vertices, draw the bipartite graph of arcs from the m high vertices (outdegree m) to the m low vertices (outdegree m−1). This is the [perfect-matching gate for fixed-partition diameter partners](https://github.com/eliottcassidy2000/abstract-structures/blob/af9b4945f81883f6d9eb769d7d08f248931a8cf2/staircase-moments/apex-flip-stratified-diameters-and-perfect-matching-gate.md). The maximum possible Hall deficiency of the gate is exactly

    max(0, floor((m−2)/3)).

Equivalently, every such board has a high-to-low matching covering all but at most that many high vertices, and some board at every order has no larger matching. This is about a specified source's diameter gate, not the temporary-move surcharge.

## Bound from a backward rectangle

A positive Hall deficiency δ is witnessed by a set A of a highs whose neighbor set misses a set B of b lows, with a+b=m+δ. All A–B edges point B→A. Sum the high outdegrees on A, counting its internal edges and bounding its external wins by the size of the complement of A∪B. This gives a+2b≤2m−1. Sum the low outdegrees on B, counting its internal edges and its forced wins over A, to get 2a+b≤2m−1. Hence 3(m+δ)≤4m−2 as required.

## Completion at the sharp balanced rectangle

For m≥5 take s=floor((4m−2)/3), a=floor(s/2), b=ceil(s/2), and prescribe B→A. Write C for the c=m−a other highs and D for the d=m−b other lows. Start every still-free edge at half an outdegree on each side. The desired adjustments per vertex, multiplied by two, are b+1 on A, −a−1 on B, +1 on C and −1 on D. Let q be this signed demand on the residual undirected graph G (the complete graph with A–B edges removed).

The exact orientation criterion is |q(S)|≤|∂_G S| for every subset S. To see sufficiency, allocate each edge to exactly one of its two endpoints as tail, via an integral flow from edge nodes to vertex nodes with the desired outdegree quotas. The quotas are integer, sum to |E(G)|, and the flow cut tests are exactly the inequalities stated. Necessity follows directly by summing outdegrees.

For the cut check it suffices to consider unions of the four blocks: in each block’s included size, with the others fixed, each of |∂_G S|±q(S) is a concave quadratic, so its minimum is at an endpoint. The seven tests up to complements are the four singleton blocks and A∪B, A∪C, A∪D. The A and B singleton tests are precisely the two budget inequalities, which hold since max(a+2b,2a+b)=ceil(3s/2)≤2m−1. C and D are automatic. A∪B has capacity s(2m−s) against |a−b|. A∪C has capacity m²−ab against m+ab; use 2ab≤s²/2≤m(m−1). A∪D has capacity m²−a²+ab−b² against |ab+s−m|=ab+s−m. Use a²+b²≤(s²+1)/2≤m(m−1)+1/2, hence a²+b²≤m(m−1) by integrality. This proves all cuts. The resulting backward rectangle forces deficiency at least s−m. At smaller m the upper bound is zero and near-regular boards exist, for example by one-vertex deletion from an odd carousel.

In particular the first failure is ten vertices, as in the seminar example, but the possible deficit is unbounded. The maximum over source boards is sharp; this does not assert the deficiency of any given board, or its full eccentricity.
