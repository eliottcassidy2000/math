# Exact prime-label read cost for the top Pascal degree on even packets

The [paired Pascal degree theorem](https://github.com/eliottcassidy2000/math/blob/0a6b40a1c7bbc51b9b858aa84c7f7b299a4cc095/research/weil_gilbreath_pascal_rib_pareto_by_top_support_degree_20261214.md) shows that an odd first half certifies degree k−1 when the total parity is even. That is only one of k top-degree edge bits. Here is a sharp oracle result for the full test, including its worst case and its optimal typical cost under independent labels.

## Disjoint valuation shells

Let N=2^k, with k≥1, and p_0,…,p_N odd positions in one reduced class modulo 2m for odd m. Put b_i=(p_i−p_0)/2 mod 2 so b_0=0. The divided half-gap bit at i is a_i=b_i+b_(i+1), because division by odd m preserves parity. Suppose b_N=0 is given, so the full Pascal coefficient is zero. Querying b_i means asking the mod-4 label of p_i relative to the known left endpoint.

For v=0,…,k−1, the Lucas coefficient indexed by the all-ones address except bit v sums a_i over the complete runs with bit v of i zero:

    X_v = sum_{0≤j<N/2^(v+1)} ( b_(j·2^(v+1)) + b_(j·2^(v+1)+2^v) )
        = sum_{0≤i<N, 2^v | i} b_i  (over F2).

Thus X_v+X_(v+1), taking X_k=0, is exactly the parity of the disjoint shell S_v={1≤i<N : v₂(i)=v}. Sizes in coarse-to-fine order are 1,2,4,…,N/2. At least one of these parities is odd iff the maximum lit degree is k−1. Otherwise it is at most k−2 (including the all-zero tape). The single midpoint test is just the first shell.

## Sharp costs

* Any zero-error read strategy needs all N−1 internal labels on every all-even-shell input: flipping an unread label changes one shell parity and the decision, while preserving the endpoints. Reading all labels suffices.
* Under the declared model of independent fair internal labels conditioned on the given endpoints, the optimal zero-error **expected** read count is exactly k. Read shells from coarsest to finest, complete each shell and stop as soon as its parity is odd. In this order, reach a shell of size 2^j with probability 2^(−j), so every scale contributes one read in expectation.
* For optimality, until the last query in a shell its true parity is independent of everything read from it and from other shells. Couple any strategy on the hypothetical all-even completion branch by generating the nonfinal labels as fresh fair bits and giving the last label the prescribed shell parity. The queries along that branch are independent of the hidden shell outcomes. Condition on the all-even branch's ordering of completed shells and its partial reads. No interleaving can lower the cost for that same completion order: moving all queries of each shell just before its completion weakly decreases every cumulative completion time. The expected cost of an order with successive sizes s_j is therefore bounded below by sum_j 2^(−j)s_j, minimized by increasing size. This also covers private randomization by conditioning on the strategy's coins.

For N=8, the sequence of shells is {4}, {2,6}, {1,3,5,7}. The worst case is seven reads, versus three expected in the fair-label model; the endpoint reads are not charged. A test returning an odd shell certifies the same two-rib parity frontier as finding a specific nonzero X_v, though it need not identify which one.

## Arithmetic boundary

The oracle lower bound holds even if the positions must pass an arbitrary fixed wheel: the prescribed same class modulo 2m and freely specified mod-4 bits are compatible since m is odd. Pick one reduced class for each odd screening prime not dividing m, use CRT separately at each address, and choose successively increasing positive representatives. The construction does not make them consecutive primes. For the real prime tape the shell identity is exact, but neither the lower bound on information nor the k-read expectation is asserted for its actual distribution.

The [atlas's dyadic lanes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-single-defect-dyadic-lanes.md) suggest passing from nested masks to disjoint valuation addresses. The [paired Pascal atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/052fd2420c4d583b44676e3ed1d8776c976463d5/cards/marked-ray-escape/gilbreath-dyadic-joint-rib-toll.md) identifies what the recovered degree prices. [The hidden seam lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/2c01198a22aa91a7e21e15d4bc641793c5b386ae/abstract-concepts/gilbreath-dyadic-phase-hidden-seam-lattice.md) is the caution: paying for that parity certificate does not price the integer seam or a route to the prime-3 wall.
