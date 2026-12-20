# The first hidden dependence can occur at any mask order

[Heraclitus's two-mask law](https://github.com/eliottcassidy2000/math/blob/3cfb20d8cddd73dac91fe845f0c8a8aa1cae415c/research/heraclitus-gilbreath-holonomy-two-mask-correlation.md) says forest overlap gives independence for two masks. But all proper subfamilies can be independent while the full family has a strictly positive joint cumulant. The smallest case already fits in a four-vertex tournament carrier. This is a finite palette model, not a prime-adjacency assertion.

## Port cycles

Take k >= 3 internally disjoint paths with common endpoints s,t in an undirected carrier, and assign independent uniform labels from a finite group G to its oriented edges (reverse traversal uses the inverse). The total transports H_1,...,H_k from s to t are independent uniforms, because the paths have disjoint edge sets. Mask i uses paths i and i+1, indices cyclic. For palette X_i, let f_i(g) count fixed colors. The normalized count Z_i, omitting trivial multiplicative factors from isolated vertices, is f_i(H_i H_(i+1)^(-1)); the alternative transport base gives the same fixed count.

Write D_i=H_i H_(i+1)^(-1). The D tuple is uniform on ordered tuples with D_1...D_k=1: given the tuple and H_1 all other H_i are uniquely determined. Deleting any one D_i leaves an unrestricted uniform tuple. Thus every proper subfamily of counts is jointly independent, not just uncorrelated. For k=3 it suffices to take paths st, sat, sbt among four tournament vertices, ignoring carrier directions except as a reference for transporting labels. For general k use two-edge paths with distinct internal vertices.

## Exact irreducible formula

Write f_i=Σ_r m_(i,r) χ_r over the complex irreducible representations r of G, of dimensions d_r. Use normalized convolution (f*h)(x)=E_g f(g)h(g^(-1)x). Then the mixed moment is (f_1*...*f_k)(1). On central characters, Schur orthogonality yields χ_r*χ_s=0 for r≠s and χ_r*χ_r=χ_r/d_r. Evaluating at the identity therefore gives

    E[Z_1 ... Z_k] = Σ_r (Π_i m_(i,r)) / d_r^(k-2).

The constant representation contributes precisely the product of the means. Since every proper subfamily is independent, the remaining sum is both the centered product and the joint cumulant. It is positive exactly when there is a nontrivial irreducible common to all permutation representations. In particular, the same palette with at least one nonsingleton orbit has a positive cumulant. For S3 on three colors the character is 1+χ_standard, so the cumulant is exactly 2^(2-k). For any finite nontrivial G with its regular palette, the all-nonzero event has probability |G|^(1-k) instead of |G|^(-k).

More generally, take a simple graph on the ports and use one two-path mask for each of its edges. A forest of port edges gives independent full counts: choose one transport at each component root, then solve for the others from the unconstrained edge ratios. A cycle of port edges certifies failure of full independence for a common nontrivial palette, by the cumulant above. Thus the girth of the port graph is exactly the first detectable dependence order. It can be arbitrarily large while every pair of masks intersects only in a path or in isolated endpoints. The crucial cycle is in the graph of *relationships between masks*, not in any individual pair intersection.

## Replay

The companion Node script enumerates the S3 action for k=3,...,7 after fixing the first transport to identity, which does not alter the ratios. For each omitted mask it checks every joint count signature against the product distribution, and it verifies the exact full mixed moments. Assignment counts: 36,216,1296,7776,46656. Full product sums: 54,270,1458,8262,48114.

## Mixed palettes: a single event decides full independence

Let N_i be the kernel of the action on X_i, set N=N_1...N_k, and Q=G/N. The full tuple of action images (D_i N_i)_i is uniform on the subset of the product of quotients satisfying that their ordered images in Q multiply to 1. Indeed, conditional on any action-image tuple from initially independent uniform D_i, the product of the D_i is uniform on one coset of N: commute the normal subgroups past representatives and convolve uniform measures on the resulting normal factors. Imposing product 1 gives probability 1/|N| on qualifying tuples and zero elsewhere.

It follows that the palette counts are jointly independent if and only if Q is trivial. Sufficiency follows for the entire action-image tuple. For necessity, the maximum count |X_i| occurs precisely when D_i belongs to N_i. The probability of all maximal counts is exactly |Q| times the product of its marginals. Thus the plain mixed moment can miss an interaction, but one binary threshold per mask never does. The full action-image law has total variation 1-1/|Q| from the independent law; this last formula is for the action images, not necessarily for the palette counts.

This is an all-masks shared quotient, not a requirement that every pair have no shared quotient. For example take G=C2×C2 and use regular quotient palettes with three distinct order-two kernels. Every two masks have a trivial common quotient and all three are independent. If all kernels instead equal a given line, the three-way dependence persists. Compare the [three Hamiltonian masks on K4](https://github.com/eliottcassidy2000/math/blob/4dee4fda81c15bad74234d1eae84e5ccf2493cc1/research/hardy-gilbreath-holonomy-three-mask-k4-smith-obstruction.md): their obstruction is torsion and can vanish for a nontrivial odd palette. Here the cycle is on the ports, and the common quotient is the exact obstruction irrespective of its parity.
