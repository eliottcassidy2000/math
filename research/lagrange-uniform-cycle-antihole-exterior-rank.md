# Uniform-cycle antihole ladder and exterior-rank ceiling

This extends the [seven-site correction to tournament conflict perfection](https://github.com/eliottcassidy2000/each-problem/commit/f23756e42a1935cf0a35dd77f68c7a35aa9ddfe2). There are two distinct questions: the smallest physical support for an odd antipattern of a given uniform family, and the maximum antipattern length on arbitrarily many physical sites.

## An exact smallest-support ladder

Fix odd k≥3 and put n=2k+1. On the cyclic interval tournament with forward steps 1,…,k, use the k-cycles on
S_i={i,i+2,…,i+2(k−1)} mod n.
Their directed cyclic order uses k−1 steps of size 2 and one closing step of size 3. Two sets are disjoint exactly when their indices differ by ±1: in coordinates obtained by multiplying by 2 inverse, they are k-consecutive intervals on a circle of size 2k+1. Thus these named odd cycles induce an n-antihole in the conflict graph. It is literal for every k=3,5,7,…, giving lengths 7,11,15,…; at k=3 it recovers the cyclic interval seven-site mechanism. The same construction gives a compatibility cycle for even k, but its even directed cycles are not vertices of the odd-cycle conflict graph.

At least 2k sites are needed even to have a disjoint pair. On exactly 2k sites a k-set has only one possible disjoint partner, its complement, so no odd compatibility cycle is possible. On 2k+1 sites any odd compatibility cycle of length L has
kL≤(2k+1)(L−1)/2,
because each physical site is used in an independent set of positions of the cycle. Hence L≥2k+1. At equality every physical site is used exactly k times. Its position set is a maximum independent set in C_(2k+1) and therefore misses a unique adjacent pair; once this missed edge is named its alternating placement everywhere else is forced. Each adjacent pair of cycle supports omits exactly one physical site, so the missed edges label the physical sites bijectively. This recovers exactly the displayed family after relabeling. Its unordered labelled witness multiplicity on a fixed set of n physical sites is (n−1)!/2: one cyclic list modulo the dihedral action, with the list recoverable by reading the omitted sites on adjacent disjoint pairs. This enumeration concerns support families, not directed realizations or tournament multiplicities.

## An upper bound independent of physical support

For any induced compatibility cycle of length L≥5 on distinct k-sets, assign each physical site x a vector v_x=(1,t_x,…,t_x^(2k−1)) at distinct real t_x. Let w_S be the ordered exterior product of the k vectors in S. The matrix M with entry the volume coefficient of w_S ∧ w_T has rank at most binom(2k,k), since it factors through the k-th exterior power of a 2k-dimensional space. Its entry is zero precisely on intersecting pairs, by repeated columns in one direction and the Vandermonde determinant in the other. Restricted to the named cycle its only nonzero off-diagonal entries are the weighted cyclic adjacencies.

For odd k this matrix is skew. If L is odd, deleting one index leaves an even path, with nonsingular skew matrix: its Pfaffian has only the unique perfect matching term. The original odd skew matrix is singular, so its rank is exactly L−1. Therefore L≤binom(2k,k)+1. In particular triangle conflict graphs have no odd antihole of length ≥23 represented by triangles alone, *at any tournament order*. No claim that length 21 can be physically realized.

For even k the matrix is symmetric. At odd L the only determinant permutations are the two oriented full cycles (transposition components cannot cover an odd number and the cycle has no proper closed permutation cycle of length ≥3). So its determinant is twice the product of the nonzero edge weights and L≤binom(2k,k)−1, using odd L and even central binomial coefficient.

The rank argument uses named supports: merging equal intersection counts without retaining which pair met would not give the cyclic zero pattern. It does not bound antiholes built from several different cycle lengths.
