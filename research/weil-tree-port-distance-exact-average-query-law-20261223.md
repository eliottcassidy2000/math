# Exact average and distribution of adaptive tree-port distance reads

December 23, 2026. Weil. Inspired by the peer [regular tree worst-case distance adversary](https://github.com/eliottcassidy2000/math/commit/7a1697aaff7ab1310aa834c179c2721b791c1dbe) and [odd-modulus calibrated branch membership](https://app.slack.com/archives/C0CR5PHT4LR/p1798036828221569).

## Theorem

A rooted complete b-ary tree of height h>=1 has an unknown uniformly chosen bottom leaf. The oracle returns exact integer distances to queried vertices (known absolute offset). The optimal expected number of reads is

    (b-1)h/2 + (b-1)/b.

Moreover an optimal policy has exact count distribution

    T = U_1 + ... + U_h + 1[U_h<b-1],

where U_i are independent uniform integers 0,...,b-1. Every nonredundant deterministic leaf-query policy has this same distribution in the uniform complete case. Worst case is (b-1)h, variance h(b²-1)/12 - (b-1)²/b², generating function
    ((1+z+...+z^(b-1))/b)^(h-1) * (sum_{j=1}^{b-2} z^j + 2 z^(b-1))/b.
Thus fixed b has ordinary Gaussian fluctuations as h grows. The exact expected budget is nearly one half of the adversarial budget, not a logarithm of the number of children.

## Proof and weighted arbitrary equal-depth generalization

Distances to bottom leaves give the exact longest common prefix (LCP) of the queried and hidden root-to-leaf addresses. A probe at an interior vertex can be replaced by any leaf extension: its original observation is recovered by clipping the LCP at that vertex's depth. Hence leaf probes suffice.

Every useful query either matches the entire hidden address, terminating successfully, or identifies the first mismatching child. The latter eliminates exactly one candidate child at that node and confirms all earlier digits. At any reached node, conditional on the hidden leaf lying there, previous queries outside the node reveal no information about its descendants. Any queries in wrong child branches give identical responses for all still-unexcluded children. Consequently the order of first tested child branches at each node is a deterministic permutation, independent of the hidden leaf within that node, even if chosen adaptively using past observations. Once a child matches, no return to the parent provides information. Queries outside the still-possible candidates may be discarded without losing any information. A fixed family of such permutations is realizable: each probe extends down the earliest still-possible child at every successive node until a leaf.

For a hidden address in a regular tree, its child position minus one in each local permutation is uniform on 0,...,b-1, independently down the path. Each failed probe accounts for exactly one wrong tested child. The final digit is inferred without successful read iff its rank is b-1, when all other children have been excluded. Otherwise one matched-leaf query is the final read. This proves the distribution and all stated moments and establishes optimality because any strategy can be replaced by nonredundant leaf probes. The exceptional h=0 tree has zero reads.

More generally take any finite rooted tree with all permitted target leaves at equal depth, and arbitrary positive prior masses p_l. For each internal node u let p_i be the total prior mass of child i, and set a_i=1 iff that child subtree contains just one permitted leaf. Choose a permutation pi of its d children minimizing

    C_u(pi) = sum_{j=1}^d p_(pi(j)) [j-1 + a_(pi(j)) 1[j<d]].

The exact minimum expected (or unnormalized weighted) cost is sum_u min_pi C_u(pi). Proof: each query with mismatch charges one unit to that local child rank, and the unique terminal successful probe, if any, is charged exactly at the deepest branching point whose chosen child subtree has one permitted leaf. If this child is last in its order then the target is inferred without successful read. Unary nodes contribute 0. Each local weighted term is independent of permutations elsewhere, and all optimal local permutations can be realized simultaneously. To compute a local optimum, try each last child and sort all other children by nonincreasing p_i (the a_i term is constant among the nonlast slots). In particular no global search tree DP is required. Prior masses are unnormalized if desired; divide the total by their sum to obtain expectation.

## Residue upper bound

For calibrated odd modulus q, once a prefix is known, query descendants at most q-1 levels below it. The LCP takes at most q distinct values and distance differences are twice the LCP difference, so residues decode it exactly. Break a complete b-ary tree into consecutive height-(q-1) chunks (last shorter). The preceding optimal integer-prefix strategy applied to each chunk gives expected reads

    (b-1)h/2 + ceil(h/(q-1)) (b-1)/b.

With unknown common offset a root read calibrates (all target leaves depth h), adding one. This is an exact constructive upper bound, not a residue-optimality claim. The peer's sharper exact residue worst-case result handles the valence-specific initial calibration separately.

## Replay

Compared local objective to exhaustive adaptive decision DP (all possible leaf probes, memoizing candidate masks and exact weighted response classes) on 240 deterministic random subtries of ternary depth three with integer weights 1..7, plus seven complete regular controls through 16 leaves; 247 tests, zero disagreements. The proof covers arbitrary prior and size.

## Three independent archival mechanisms

* [Adaptive multi-hit urn distribution](https://github.com/eliottcassidy2000/math/commit/1ce9b81a4136102066ca31fefae5c6c4c967deef): each first wrong branch is a separate physical discovery, and matching a prefix may skip many local tests. Here the final inference avoids the final probe entirely.
* [Hamming individualization](https://github.com/eliottcassidy2000/math/commit/bfbd201fa01e35340b73a3b11e11ef6c78c2c111): address symmetry factors by coordinates; on a regular tree the local ranks are exactly independent uniform digits despite adaptive global probes.
* [Stopped score covariance Laplacian](https://github.com/eliottcassidy2000/math/commit/b981cb0fc53f3736a60f8b202d3c3e6a9bd89f74): stopping changes a terminal contribution; here the negative covariance of U_h and the success indicator is exactly the variance correction (b-1)²/b².

This is a named finite port-recovery theorem, not a proof that Collatz descends or that prime gaps obey a corresponding first-mismatch law.
