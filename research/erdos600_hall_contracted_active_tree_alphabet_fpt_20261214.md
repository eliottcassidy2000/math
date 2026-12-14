# One contracted tree alphabet reduces the Hall decoder search

In the finite two-parent sparse Hall leakage model with positive rational coefficients, let k marked exit rows restore a magnitude gauge when removed, and let t marked parents leave a bipartite graph when removed. The exact minimum of ||E x||₁/||x||₁ is computable in
```
3^k (k+1)^k (2k+3)^t · poly(n,m,k,input bits)
```
time. In particular this replaces the exponential-in-k base raised to t in the [universal marked-gain alphabet algorithm](https://github.com/eliottcassidy2000/math/blob/21f5b70e621932791d1865e0ca63e926af92b396/research/erdos600_hall_unequal_exit_fpt_marked_gain_defects_20261214.md) by a base linear in k, at the price of a separate k-only enumeration. Taking the lesser of the two runtimes keeps the better option for small t. The weights may be arbitrary positive rationals without a prime-inventory bound. This is a finite decoder result, not a solution of fixed-order Erdős #600.

## Contract the good rows of one active tree, not the full good graph

Gauge away the good rows as in the previous algorithm, so good edge ratios are one, the bad row i has positive ratio r_i in a fixed orientation, and the denominator is the retained positive weighted source mass. By the [active-tree certificate](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/research/erdos600_hall_sparse_exit_unequal_weights_tree_and_minor_certificates_20261214.md), some optimum is described by a single connected active tree on its nonzero support. Restrict to that tree and contract its good edges. This gives a tree whose edges are a subset J of the k marked rows. It matters that the contraction is taken in the *active tree*: paths of good rows elsewhere in the input need not be active and cannot identify those magnitudes.

Choose a root in this quotient tree and normalize its magnitude to one. Name every nonroot vertex by its entering bad row. Thus on the abstract vertex set {0}∪J the quotient is described by a rooted parent function and one orientation bit per row i∈J. Enumerate every subset J, all such rooted trees, and both orientations of each row. Propagate the magnitudes
```
m_0=1,      m_i=m_parent(i) · r_i^(±1).
```
The resulting alphabet is {0}∪{±m_i:i∈{0}∪J}, of size at most 2|J|+3. The empty subset gives {−1,0,1}. For a j-row subset there are at most (j+1)^j parent functions before discarding maps with a cycle or no path to the root, and 2^j orientation records. Therefore at most 3^k(k+1)^k alphabets are considered. Different endpoint realizations of an abstract tree are not needed. If an abstract tree cannot occur in the input, it only contributes another alphabet of admissible trial vectors and cannot produce a value below the true optimum. Conversely, the actual active tree certifies that at least one enumerated alphabet contains an exact optimum.

## Keep the same polynomial subproblem

For each alphabet enumerate the values on the t supplied parents. Switch the bipartition of the free vertices. Fixing a marked endpoint makes every incident edge unary or constant, and every free two-parent cost is an absolute difference of positively scaled ordered labels. Its table is Monge and admits the [threshold min-cut construction](https://github.com/eliottcassidy2000/math/blob/659889c6edc6286bf7d688215209d0616d374408/research/erdos600_hall_sparse_unequal_exit_min_cut_gain_alphabet_20261214.md). The trial ratio subtracts the weighted source mass as a unary cost. Test negativity across the enumerated families and perform exact rational bisection until the separation bound is exceeded. Each label uses at most k distinct marked rows on its path, so its representation length and the bit length of any candidate ratio are polynomial in the input. No step involves factoring a gain.

## The bound on one alphabet is sharp

On a path with k rows of distinct prime gain ratios, mark all k and use no one-parent exits. The unique zero-leakage ray has alternating signs and magnitudes 1 followed by the successive cumulative prime products. It has k+1 distinct nonzero magnitudes up to global scale, and every proper nonempty support pays at a cut edge. Thus the k+1 magnitude bound cannot generally be decreased by choosing a better optimal active tree. This does not claim that the k-only enumeration itself is necessary.
