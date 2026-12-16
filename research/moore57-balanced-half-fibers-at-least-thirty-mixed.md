# A balanced Moore(57,2) marking must mix at least thirty matchings

Conditional on a degree-57 Moore graph, choose an arbitrary 28|28 coloring of each of the 57 leaf branches at one root. Say a matching is clean if it carries a whole half to a whole half, allowing a wholesale color swap. Then **at least 30 branch matchings are mixed**. No equalities with 29 are possible for these two-block partitions. This strengthens the [29-seam result](https://github.com/eliottcassidy2000/math/blob/bf9f7c51663c0c8faa7ff72e69d99ac1a5927e7c/research/moore57-approximate-block-systems-29-broken-matchings.md) specifically in rank one; it does not exclude the Moore graph.

Use the [rooted polynomial and notation](https://github.com/eliottcassidy2000/math/blob/0fb12b89c640b6943efae9e96bb7d28b24025dab/research/moore57-fractional-projector-marked-mixing-budget.md). Write B for leaf adjacency on the sum-zero spaces; it satisfies B²+B=56I. Let x_i be the unit sign vector of the two halves at branch i, and W=⊕ R x_i. Let A=B compressed to W in the marked unit basis, and L=proj_(W⊥) B|_W. Then
```
G=L*L=56I−A−A².
```
In particular G commutes with A. The entries of A are rational, A_ii=0, and A_ij=±1 exactly on clean matchings. On any mixed matching e_ij is the minimum number of exchanges in one direction after choosing which half is transported to which. Here 1≤e_ij≤14, |A_ij|=1−e_ij/14 and the squared leakage on that oriented block is e_ij(28−e_ij)/196.

The [29-seam theorem](https://github.com/eliottcassidy2000/math/blob/bf9f7c51663c0c8faa7ff72e69d99ac1a5927e7c/research/moore57-approximate-block-systems-29-broken-matchings.md) leaves exactly two possible shapes at 29: cycles on 29 vertices with 28 isolated branches, or 27 disjoint edges and a two-edge path spanning all 57 branches. We exclude both.

## The cycle profile would require every cycle to have length four

Fix an affected branch j and its two mixed neighbors k,l. Use the clean-branch identity from the 29-seam theorem: for some nonzero v_k∈R x_k and v_l∈R x_l, the 28 clean branches i satisfy O_li O_ik v_k=−v_l. To see the vectors explicitly, project the (j,i) block of B²+B to W_j⊥ from W_i. The only terms which survive pass through k,l, since i has no mixed matching. Take its adjoint applied to a vector in W_j⊥ meeting at least one of the two nonzero leakage blocks. The resulting two vectors cannot have just one nonzero term; the relation on clean i shows they have the same norm.

The full direct-plus-two-step transport from k to l is zero on sum-zero vectors. Therefore the 28 remaining route images of v_k sum to 28 v_l. They are all vectors of norm ||v_l||, so equality forces every remaining image to be v_l itself (take inner products with v_l). Thus every route carries the **sign line** at k to the sign line at l. The direct route implies kl is clean. A two-step route containing exactly one mixed matching cannot carry the sign line onto the sign line, since the other matching already does so and is invertible. Hence k,l have the same mixed neighbors away from each other. Both already have j and each has degree two, so their other neighbor is the same. The component through j is a four-cycle. Since j was arbitrary, 29 affected vertices would have to be a multiple of four.

## The path profile would force trace −28 on its 56-dimensional block

Use a,b for the path endpoints and z for its center. The support of each column of L consists of the mixed neighbors of its branch. Thus the only possible off-diagonal entries of G are G_ab=G_ba: different sources can share a mixed neighbor only at z. Let x=G_aa=1−A_az² and y=G_bb=1−A_bz². We have G_zz=x+y=g>0, and for i outside the path, G_ii is just the squared leakage of i's unique mixed matching. Compare the iz entries of AG=GA for i outside the path. Because A_iz=±1, they force all G_ii=g there.

For an outside vertex i both edges to a,b are clean. Again AG=GA says the row vector (A_ia,A_ib)∈{±1}² is a g-eigenvector of the 2×2 symmetric block G on a,b. That block has trace x+y=g, so its other eigenvalue is zero and its diagonal is (g/2,g/2). Consequently the 27 isolated mixed edges have a common exchange count e, the two path edges a common count e', and
```
e(28−e) = 2 e'(28−e').
```
Writing u=14−e, v=14−e' gives 2v²−u²=196 with 0≤u,v≤13. The possible v=10,11,12,13 yield u²=4,46,92,142, so only (e,e')=(12,4) is possible. In particular g=48/49 and G has eigenvalue g on a rational 56-dimensional space, and zero on one rational line.

On the g-space the rational operator A satisfies t²+t=56−48/49. Its discriminant is 10833/49, not a rational square: 104²<10833<105². The two roots are conjugate, so the characteristic polynomial over Q contains each with multiplicity 28, giving trace −28 there. On the one-dimensional kernel of G the eigenvalue of A is either 7 or −8. Neither can make total trace zero, contradicting A_ii=0. This excludes the path profile.

## What this changes and what it leaves open

The obstruction uses the actual signed transports, not a global automorphism or a constant quotient. It leaves every profile of size 30 or more, and it does not extend by itself to more than two blocks per branch (the first proof uses that the whole marked contrast is a line, and the second uses clean transport entries ±1). The projector budget remains a simultaneous additional constraint at those sizes.

Three prior operations used:
- [Rooted primitive holonomy](https://github.com/eliottcassidy2000/math/blob/6dbf0110c82b647e3c8d8308e85b864a3d442495/05-knowledge/results/moore57_primitive_holonomy_20261207/README.md) gives the exact sum of named paths, now used on an equality face rather than only to exclude a coherent partition.
- [K4 marked pair contrasts](https://github.com/eliottcassidy2000/math/blob/18498bd5d5c916583c1859bdf5507c3065fc1ac3/research/k4-toothpick-chan-pak-and-signed-partner-read.md) distinguishes two named-pair responses unavailable from the unsigned shore report. Here the shared center leaves precisely one off-diagonal cross term in the leakage Gram matrix.
- [Deleted-row marked resolvent](https://github.com/eliottcassidy2000/math/blob/84ecec1596886e9581da1d5454320298ef635c70/research/moore57-two-deleted-rows-marked-resolvent-cycle-type.md) uses invariant marked spaces to keep a spectral factor hidden by the global counts. Here the rational 56-space forces an irreducible quadratic factor and the incompatible trace.
