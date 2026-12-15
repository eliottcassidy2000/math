# The odd-circuit cut law survives every concentric exclusion

[Mira’s interval theorem](https://github.com/Mira-Cult/math/blob/main/notes/combinatorics/rainbow-schur-triples/README.md) claims an exact ordered rainbow Schur maximum for [n], with limiting fraction 9/22, by a computer-assisted proof. The separate [binary-table Petersen calculation](https://github.com/eliottcassidy2000/math/blob/0a47ff2f7bc689238f2b2d40cbbf32b2a8c8a381/research/rainbow-schur-fixed-color-petersen-cut.md) fixes an odd circuit as one color class. The [all-odd-circuit cut law](https://github.com/eliottcassidy2000/math/blob/a3719fc672ce45f8d292906bb8c22f05ae5d7b54/research/rainbow-schur-all-odd-circuit-exact-cut.md) misses exactly one edge per circuit length in that model. Here the same fraction holds after **any additional concentric distance exclusion**. It is an exact blocked-vertex barrier, not an improvement to the interval theorem.

## Folded graph and orbit counts

Take k=2h+1 generators with only their total-sum dependence in a binary vector space. Identify a vertex with a subset of generators modulo complement, of unique size ≤h. Each edge toggles one generator. Keep only levels ℓ,…,h, for 1≤ℓ≤h. At ℓ=2 the deletion of levels zero and one agrees with the marked-component Schur problem (zero was isolated after removing the fixed color). At larger ℓ we prohibit additional vertices from the two remaining colors; only edges with both ends retained count. The [fixed-port/Petersen archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fixed-pole-fringe-and-petersen-odd-holonomy.md) motivates keeping the exact odd return even when the available fringe changes.

**Theorem.** For every h and ℓ as above, the maximum cut contains (1−1/k)E of the E retained edges. At ℓ=h the graph is the odd Kneser graph on h-subsets of a (2h+1)-set. In particular for k=7, the level-two core cuts 150/175, and restricting to its top level cuts 60/70.

Permuting generators is transitive on each edge type. Between levels i and i+1 there are E_i=k binom(2h,i), for ℓ≤i<h. The top type has E_h=k binom(2h,h)/2. Put W=E/k. A linear character negative on all but one generator cuts exactly E−W, since every generator has W retained edges and k−1 is even.

## Certificate by odd cycles of specified level profile

A length-k walk in the unfolded subset cube toggling each generator once goes from a set to its complement, and projects to a simple k-cycle. Starting at size h, any walk of k size steps from h to h+1 can be realized with these distinct toggles: there are h downward steps for the initially present generators and h+1 upward steps for the others.

Use a top-only cycle (oscillate between h and h+1). For each i=ℓ,…,h−1, use another cycle shape: descend from h to i+1, oscillate i+1 times down to i and back, ascend to h, and then take one step to h+1. Its edge-type counts are 2(i+1) at i, 2 at every larger non-top level, 0 at smaller ones, and 1 at the top. All these walks stay in the retained levels. Given a shape, choose a random relabeling of the generators to make every edge of a type equally likely.

Set z_i=E_i/(2W). Choose shape-i probability t_i=(z_i−P_(i−1))/(i+1), where P_(i−1)=Σ_(j=ℓ)^(i−1) t_j. Then P_i=Σ_(j=ℓ)^i z_j/(i+1). The t_i are nonnegative because the z_i are increasing. Also P_(h−1)≤1: it is equivalent to E_h≥W, and E_h≥2^(2h−1), while W is no larger than the full graph's edges per generator, 2^(2h−1). Spend the remaining probability on the top-only cycle. At h=ℓ only the top-only shape is needed.

The expected usage at each non-top edge type is exactly E_i/W by construction, and at the top it is E_h/W since each cycle has k edges. So every retained edge is used with probability 1/W. Every cut misses an edge on each of these odd cycles; averaging gives at least W missed edges. This proves sharpness and exhibits the fractional odd-cycle decomposition for the entire truncated graph.

Checked the orbit weights, nonnegative-mixture conditions, and the literal size paths at 166,650 non-top shapes with h≤100. No external proof checker or review of the interval paper is asserted; the two domains and their counting conventions differ.
