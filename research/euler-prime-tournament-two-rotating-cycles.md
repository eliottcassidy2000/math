# The first prime quotient with a given odd prime clock needs two rotating cycles

Fix an odd prime p and a permutation g consisting of two directed cyclic label clocks of length p. The exact number of labeled prime tournaments fixed by g is

    2^(2p−1) − 2^p − 2p·2^((p−1)/2).

With just one p-cycle and any positive number of fixed vertices, the count is zero: the moving p-set is a proper module. Thus two synchronized clocks offer the first way to keep a nontrivial prime symmetry after passing to a prime quotient, apart from a single clock on the whole vertex set.

Proof. Denote the shores A_i and B_i for i∈Z/p, and let g add 1 to each index. The internal arrows are independent skew subsets S_A,S_B of the nonzero residues (choose exactly one of a and −a). The seam is an arbitrary subset X⊂Z/p with A_i→B_j exactly when j−i∈X. This is 2^(2p−1) choices. A constant seam makes A and B modules; there are 2^p such choices.

For a nonconstant seam, A and B are not modules. A proper nontrivial strong module, if invariant under g, would be A or B. Otherwise it has p distinct translates, disjoint because strong modules are nested or disjoint and all translates have the same size. Therefore its size is exactly two. It cannot lie on one shore, which has only p vertices. Its translates are the matching {A_i,B_(i+h)} for a fixed h. By Gallai's theorem a nonprime tournament must have a proper nontrivial strong module unless it is transitive; the latter has no nontrivial automorphism. Conversely a matching of modules is sufficient to make the tournament nonprime.

In the matching, orientations between distinct pairs must agree on both shores and across the seam. Consequently S_A=S_B=S, and X=h+S or h+(S∪{0}), according to the choice of the arrow within a pair. These are nonconstant. For fixed S, distinct h give distinct seam masks for either choice, because a nonempty proper subset of Z/p has no nonzero translation period. The two choices have different seam cardinalities. Thus there are precisely 2p·2^((p−1)/2) nonconstant nonprime cases.

In the aggregate prime cycle index the p_p² coefficient is obtained by dividing the displayed fixed count by z_(p,p)=2p². At p=3 it gives 12/18=2/3, the nonidentity term of the unique six-vertex rotatable prime. At p=5 it gives 440/50=44/5, by a two-shore argument instead of a ten-vertex census. The two ways to lose primality have different geometric signatures: a constant seam collapses each full shore; an aligned seam collapses a matched column across the two shores. The latter uses exactly the relative cyclic phase missing when only the shorewise data are retained.
