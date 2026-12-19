# Binary-encoded wiring margins are already hard at treewidth two

The [arbitrary-wiring hardness](https://github.com/eliottcassidy2000/math/blob/5cbcaf2950f17a524b1e9abe2c7fe60eab65669b/research/moonshine-wired-polarization-zero-loss-np-complete.md) used fixed small margins on unrestricted supports. Here is the complementary structural result: **for any fixed prime p, zero-loss wired polarization is NP-complete even on bipartite supports of treewidth at most two with a feasible flow guaranteed**, when margins are binary encoded. Deleting two named rows leaves components of constant size. This is consistent with [the block-cut separation](https://github.com/eliottcassidy2000/abstract-structures/blob/5ef261785c4d1b94020c18d15cc3cd5dce0e999a/research/moonshine-wired-polarization-block-cut-exact-seam.md): the hard choices now share two marks, not one.

## One correlated item

Reduce from Subset Sum with positive weights w_i, target 0<=T<=sum w_i. Use two global name rows A and B with margins T and sum w_i−T. Zero margins can be dropped (the trivial endpoints may be handled separately). For item i choose a p-power P_i>w_i, with bit length at most log_2 w_i+O(log p). Use two local name rows U_i,V_i, each of margin P_i, and four leg columns:
```
switch       demand P_i       allowed U_i,V_i
complement   demand P_i-w_i   allowed U_i,V_i
left         demand w_i       allowed U_i,A
right        demand w_i       allowed V_i,B
```
A zero-loss column must add its allowed cell flows without a base-p carry. The switch demand has exactly one nonzero digit, equal to one, so it lands wholly in either U_i or V_i.

If it fills U_i, the left column is forced wholly to A, the complement wholly to V_i, and the right column wholly to V_i (its remaining capacity is exactly w_i). Therefore the weight w_i is sent to A and none to B. If the switch fills V_i, all roles reverse. All of these forced columns are then unsplit, hence zero loss. This gives equivalence with a subset summing to T, including both directions of the reduction.

The underlying transport is feasible even in a no-instance: choose integers s_i in [0,w_i] with sum T, send s_i left volume to A and w_i−s_i right volume to B, and send the residual left and right to the respective local rows. The remaining capacities of U_i,V_i are nonnegative and total 2P_i−w_i. The switch and complement together have that volume and may be split between the two local rows for ordinary feasibility. The decision problem is in NP by supplying all integer flows and checking margins and carry-free addition.

The reduction also gives NP-hardness for joint unit recovery over all primes at the same width: a yes-instance has an entirely unsplit allocation (literal multiplier 1), and in a no-instance every multiplier is divisible by the fixed p. This extends [Euler's all-prime observation](https://github.com/eliottcassidy2000/abstract-structures/blob/5cbacc20f1c7649fa1ae79827adceb4fc08c07a7/research/euler-wired-polarization-all-primes-hardness.md) to small treewidth with binary encoded magnitudes. Membership in NP above is only for the fixed-prime decision.

## The width and the role of magnitude

An elimination order witnesses treewidth at most two. Eliminate each leg vertex first, which has two neighbors and leaves a fill edge between those rows. After this the remaining graph is the collection of paths A—U_i—V_i—B. Eliminate U_i and V_i for each i; each such elimination has at most two surviving neighbors. The repeated edge U_i—V_i from two different local legs changes no fill count. After removal of A and B in the original bipartite graph, different items are completely disconnected and individually have just six vertices.

There is still a pseudo-polynomial algorithm on any bounded-treewidth support: in a bag of a tree decomposition retain, for every marked row/leg in the bag, the partial volume already placed, bounded by its margin. At every introduced edge choose its integer flow and accumulate the corresponding negative valuation of its factorial; at a forget step enforce the full margin; at a join add the disjoint partial volumes and costs. The sum of the leg factorial valuations is fixed. Thus for fixed width, the usual bag computation is polynomial when margins are unary (or polynomially bounded). This explains why an algorithm based only on cycle-block width and *logarithmic* magnitude cannot simply replace the fixed cycle-rank condition, while all constant-margin hardness need not survive small treewidth.

The finite analogy to the tensor/VOA discussion is precise: a single shared leg can charge a forced split, whereas two shared rows can retain a global exact-sum choice over otherwise tiny pieces. Nothing is asserted about the computational complexity of constructing a vertex operator algebra.
