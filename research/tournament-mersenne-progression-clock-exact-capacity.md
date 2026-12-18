# Exact progression capacity and a binary-tree boundary on odd Mersenne clocks

The [31-label five-clock optimum](./tournament-31-progression-clock-independence-50.md) is the m=5 case of a uniform construction. Let m≥3 be odd, N=2^m−1 (not necessarily prime), and use the undirected distance orbit of a unit d under doubling modulo N. This orbit has length m. The exact maximum number of pair-disjoint arithmetic-progression triangles with steps in this orbit is

    m(N−1)/3.

One packing attaining it is doubling-equivariant and leaves a single m-cycle. The construction uses alternate levels of an actual complete binary tree, not just a correspondence between the labels 31 and 5.

## Upper bound without a modular computation

There are N edges of each distance. If k_i denotes the number of progressions of step 2^i d, then 2k_i+k_(i−1)≤N. Write H₀=(N−1)/3 and x_i=k_i−H₀ (H₀ is integral for odd m). Now 2x_i+x_(i−1)≤1. Every positive x_i therefore has a negative predecessor with x_(i−1)≤−x_i. These assigned predecessors are distinct and are not themselves positive. Pairing them off gives Σx_i≤0, proving the bound. In particular the loss relative to the raw edge count is systematic for all odd Mersenne lengths.

## An explicit doubling-equivariant witness

We may scale by d and take d=1. Put H=(N−1)/2=2^(m−1)−1 and view the indices 1 through H as the nodes of the binary tree with children 2x and 2x+1. Its leaves have depth m−2, which is odd. Let b_x be 1 exactly on the odd-depth nodes, and put b_0=0. At every step 2^i, use normalized midpoints in the same set

    S = { 2(H−x) : 1≤x≤H, b_x=1 }.

The size is 2+8+⋯+2^(m−2)=(N−1)/3. For each distance in the clock the covered starts in normalized coordinates are S, S−1, and (S−1)/2 (mod N). These are disjoint and cover all except −2. To see this put a_r=b_(H−r), so 2r is in S iff a_r=1. A start y=2r below H is in S precisely because H−r is a leaf, and y=2r−1 below H is in S−1 by the same test. For ordinary y=2r≥H the two candidate memberships are a_r and a_(2r−H); for ordinary y=2r−1≥H they are a_r and a_(2r−1−H). In b-coordinates these are a node and respectively its even- or odd-index child, which have opposite bits. The final even start y=2H is covered by S−1 from the member 0; the final odd start y=2H−1 has bit b_0+b_1=0 and is the hole. This proves disjointness and coverage. At m=5 the formula gives S={0,2,4,6,8,10,12,14,24,26}.

Only the edges {−2·2^i d,−2^i d} are uncovered in this clock. The m vertices are distinct: for 0<j<m, 2^j−1 and 2^j+1 are both less than N, so neither 2^j=1 nor 2^j=−1 modulo N is possible. Thus the leave is an actual m-cycle. When N is prime, the distinct undirected distance clocks give pair-disjoint copies of this packing; their leave cycles can be chosen vertex-disjoint by taking the d_0 representatives from distinct cosets of ⟨2,−1⟩. No primeness of general Mersenne rungs is assumed. This is a partial progression packing, not a completion inside any particular legal reserve.
