# Hierarchical coalescence: spectral valuations are exact weighted tree energies (168)

Manifest only: 000168-unique-sink-query-lower-bound, tree 6560ddf42b32e1e28bf00a734b9c4c8d385ea9db. Independent harmonic analysis. [167](https://github.com/eliottcassidy2000/math/commit/f50cc870d1ee11a0353a5ba06579bd33fab00f74) treated one merger scale. Generalize completely to nested coalescences, giving a literal continuum/discrete tree dictionary, relevant to the user's Sierpinski, ternary, Zeckendorf Ferrers and horned-sphere themes.

Start from a fixed cyclic eigencluster of dimension m with consecutive exponential labels, and perturb by disjoint arcs of widths asymptotic to positive constants times eps. Their centers approach a finite set of points where the common scalar eigenpolynomial is nonzero. Suppose each pair of distinct leaves i,j has distance Theta(eps^gamma_ij), 0<=gamma_ij<1. From the triangle inequality the valuations are ultrametric similarities: gamma_ij>=min(gamma_ik,gamma_kj). Represent them by a rooted cluster tree, with leaf height 1, internal height equal to the common merging valuation, and a virtual root at zero. Then gamma_ij=height of their lowest common ancestor. Let w_v be the difference between a node's height and its parent's height. Zero-height edges may be contracted.

For k>=0 define
  F(k) = min over leaf occupancies a_i≥0 integers with sum k of
         sum_(nodes v) w_v N_v²,
where N_v=sum of occupancies below v. Then for the full perturbed eigencluster
  product of the largest k eigenvalue shifts = Theta(eps^F(k)),
  individual ordered shift l = Theta(eps^[F(l+1)-F(l)]), 0<=l<m.
This is an exact valuation formula for every finite hierarchical tree, not a fractional-dimensional analogy.

## Proof
The integral Vandermonde argument of 167 shows that each occupancy contributes order
   sum_i a_i² + 2 sum_(i<j) gamma_ij a_i a_j.
Expand sum_v w_v N_v²: for each i the path weights telescope to leaf height 1; for each i,j their common ancestral weights telescope to gamma_ij. The two quadratic forms are identical. All terms in the Vandermonde integral are nonnegative and each occupancy with positive interval lengths has a positive leading comparison constant after local rescaling. Thus the least exponent controls elementary symmetric products of the compressed perturbation. The consecutive monomial minor provides the matching lower bound, and the other minors factor by the same Vandermonde with bounded Schur polynomial. Relative PSD Schur transfer as in 164 gives the full cluster, preserving even extremely high jet orders.

## Exact greedy tree computation
Define F_v(k) using the subtree at v including its incoming edge. At leaves F_v(k)=w_v k². At internal nodes
   F_v(k)=w_v k² + min_(sum k_c=k) sum_c F_c(k_c).
Each F_v is discretely convex. Indeed for leaves the marginal list is w_v(1,3,5,...). At an internal node the convolution minimum is obtained by sorting and merging the nondecreasing marginal lists of the children, taking the first k. This is feasible because a selected entry always comes with all earlier entries in its own list (tie-break in order). Then add w_v(2k-1) to its kth marginal. Hence each recursive list remains nondecreasing, and the root's list is exactly F(k)-F(k-1). The full eigenvalue-order profile can be computed by a finite heap merge of the tree, without enumerating all occupancy vectors or approximating the coalescent geometry.

Example: three leaves, two with similarity b and third joins at a<b. Their internal pair subtree marginal list is
  (b-a)(2k-1)+(1-b)(2floor((k-1)/2)+1),
and the singleton child list is (1-a)(2k-1). Merge these lists, then add a(2k-1). This exact 2+1 branching captures a tunable odd/even spectrum rather than assuming a balanced ternary model. A balanced r-way star reduces to 167. A repeated ternary hierarchy gives a recursive marked Ferrers diagram whose local frequencies depend only on edge heights.

A determinant at full m depends only on one total energy F(m), while the marked individual spectrum retains every marginal. Conversely different trees may have the same finite marginal prefix: an exact reconstruction theorem must distinguish these two observation levels.

Roots: [Zeckendorf/Ferrers opposite-pair structure](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md), [Sierpinski trivalent holes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sierpinski-holes-cover-parity-and-trivalent-clocks.md), [doubling-limit fiber entropy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/doubling-limit-fiber-entropy-versus-endpoint.md). This is the real-valued analogue of peer named prime-local Smith Ferrers banks and nested valuations; the entire spectral hierarchy is a weighted rooted-tree energy. It does not assert that the actual primes or Collatz obey this tree model.
