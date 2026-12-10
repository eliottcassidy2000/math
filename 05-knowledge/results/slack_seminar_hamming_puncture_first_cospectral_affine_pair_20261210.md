# First isospectral sparse error pair: nine sites, exactly one collision

The [affine-dependency weight ledger](slack_seminar_hamming_puncture_high_root_affine_dependency_census_20261210.md) determines and is determined by the entire boundary resolvent at a fixed sparse error size. It determines the affine error configuration through eight errors. At nine there is exactly one collision between inequivalent configurations, up to affine embedding. The missing information can be read as a relation among three minimum relations, or simply the intersection size of two of them.

## The two configurations and their common channel

Write the integers \(0,\ldots,31\) as binary vectors in \(\mathbb F_2^5\). The pair is
\[
 A=(14,23,1,30,2,4,8,16,0),\qquad
 B=(27,29,1,30,2,4,8,16,0).
\]
Both affine-dependency codes have weight enumerator \(1+3z^4+4z^6\). The three planar four-subsets are, in bit-mask notation, \(78,113,393\) for \(A\), and \(30,45,51\) for \(B\). In \(A\) the three are independent as dependency vectors, each pair meets in one site, and their union uses all nine sites. In \(B\) they sum to zero, each pair meets in two sites, and their union uses six sites. This proves affine inequivalence without any numerical root calculation.

For a uniform slope \(b\in\mathbb F_2^5\), the squared character sum on either error set has weights \(15,13,3,1\), out of \(32\), at \(1,9,25,81\), respectively. This follows by direct summation or by the dual weight transform of \(1+3z^4+4z^6\). The channel resolvent at any ambient cube dimension \(m=2^d>36\) is therefore exactly
\[
 \frac1{32}\left(\frac{15}{\lambda-4}+\frac{13}{\lambda-36}
 +\frac3{\lambda-100}+\frac1{\lambda-324}\right)
 -\frac1{m(\lambda-324)}+\frac1{m(\lambda-(m-18)^2)}.
\]
In particular all boundary roots, not only the isolated high root, coincide.

## Why no earlier collision exists, and why this is the only one at nine

A set of \(t\) distinct points gives an even binary dependency code \(D\) of length \(t\), minimum nonzero weight at least four. Conversely every such code gives an affine configuration: choose a parity-check matrix with the all-ones word as first row, use its remaining column coordinates as points, and use minimum distance to ensure columns are distinct. Two configurations are affinely equivalent in their spans iff the codes are equivalent by a coordinate permutation. The code dimension \(k\) is determined by the ledger; the affine dimension is \(t-k-1\).

- For \(k\le2\), the group of basis changes realizes every permutation of nonzero codewords, so their multiset of weights fixes their weight assignment. The column multiplicities of a generator matrix are then recovered by the binary Fourier transform. There is no collision.
- For \(k\ge4\) and \(t\le8\), the affine dimension bound and the number of available sites allow only the full eight-site three-space. At \(t=9\), the only possibility is \(k=4\) and affine dimension four. In a common four-space, complements of the nine-sets have seven sites. For every nonzero slope the two character sums are negatives across a complement. The zero slope is fixed by cardinality, so matching squared distributions for the nine-sets implies matching squared distributions, hence matching ledgers, for the seven-sets. Their affine equivalence extends to the common four-space.
- It remains to treat \(k=3\). Label the seven nonzero words by \(v\in\mathbb F_2^3\setminus\{0\}\), and let \(w_v\) be their weights. If a generator matrix has \(z\) zero columns, then \(\sum_{v\ne0} w_v=4(t-z)\). Since \(w_v\ge4\), \(t-z\ge7\). At \(t-z=7\), all weights are four; at \(t-z=8\), the only weight-increase patterns over four are two increments of two or one increment of four. Each assignment is unique up to \(\mathrm{GL}(3,2)\).

At \(t-z=9\), the remaining increase patterns are \(2+2+2+2,\ 4+2+2,\ 4+4\). To test admissibility, the multiplicity of a nonzero column \(u\) is
\[
 m_u=1-\frac14\sum_{v\ne0}(w_v-4)(-1)^{u\cdot v}.
\]
With two increments of four, a nonzero common orthogonal \(u\) makes this negative, so that pattern is impossible. With \(4+2+2\), the same argument forces the three marked words to be independent. Those assignments form one orbit, and the formula gives nonnegative integers. For \(2+2+2+2\), no nonzero \(u\) is orthogonal to all four, so every assignment is admissible. Its complement is a triple of weight-four words. There are exactly two orbits, a Fano line and an independent triple. These give the displayed pair (generator column multiplicities, starting at zero, are respectively \((0,0,1,2,1,2,1,2)\) and \((0,1,1,1,1,1,1,3)\)). This exhausts all sizes through nine.

## Relation to the order-21 theta test

The [order-21 theta ablation](slack_seminar_21_two_regular_actions_theta_ablation_20261210.md) shows when an additive relation among three frequencies is needed by the factorial-corrected tournament predictor. Here there is an exact obstruction, not a near crossing: even knowing the entire scalar resolvent cannot recover whether the three minimum relations close. The first lost bit in the sparse cube is a Fano incidence. A marked statistic can read either the XOR of the three relation vectors, or the support size of the sum of a pair; both are invisible to the unmarked weight ledger.
