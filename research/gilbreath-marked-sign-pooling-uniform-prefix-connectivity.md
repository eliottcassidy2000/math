# At odd precision, uniformly marked folds require full prefix connectivity

The [constant/alternating sign sectors](https://github.com/eliottcassidy2000/math/blob/a398bb7dd81f5bfa4bc18e3b4fc29ce03a9a882b/research/weil-gilbreath-signed-sector-odd-prime-fixed-width-pooling.md) can admit equal-width reads. The answer changes when the read menu must work uniformly across **all** comparison-sign patterns, even if the decoder is told the entire pattern.

Consider a nonnegative integer seed tape of length n+1, n≥1. Fix any menu of named contiguous seed sums. A report from positions i through j−1 joins prefix addresses i and j, for 0≤i<j≤n+1. Let m have an odd prime divisor. Then the following are equivalent:

1. From those reports modulo m and all the strict comparison signs, recover the final fold modulo m on every tape with strict comparisons.
2. The report graph on the n+2 prefix addresses is connected.

The same statement holds with up to e arbitrary wrong reports and s erasures, with 'connected' replaced by 'every nontrivial cut has more than 2e+s report edges'. This is a uniform-menu bound; individual sign sectors can require less.

## Every strict sign pattern allows every seed residue

Given any triangular sign pattern, construct a strictly positive integer realization backwards from a positive apex. If a child row is y, then choosing signed successive seed increments ±y_j realizes exactly the desired fold signs; translating the parent high enough makes it strictly positive. Iterate. To realize an arbitrary given top residue vector, multiply the constructed tape by a sufficiently large multiple of m and add representatives of the desired top residues. For each fixed sign pattern, the comparisons are a finite set of strict homogeneous linear inequalities on the seed (compute all rows by the signed linear maps). Scaling preserves all their signs against the fixed bounded perturbation. Thus residue-register lower bounds can be realized by actual nonnegative, strictly compared tapes, not merely by formal registers.

## What uniformity forces

Fix an odd prime p dividing m and work first over F_p. With comparison signs fixed, each fold is a signed adjacent difference. At the first fold, the coefficient of edge i in the remaining linear map to the apex is a multilinear polynomial in the upper comparison signs. It is the sum over all triangular routes from that edge to the apex, with a sign monomial for every route. Route monomials are distinct: visiting a different node in any layer changes the sign variable from that layer. Each coefficient is ±1, so this polynomial is nonzero. In odd characteristic the multilinear sign monomials are linearly independent as functions of signs taking values ±1 (the binary character table is invertible), so some choice of signs makes the coefficient nonzero.

With those upper signs, flip only the comparison sign at the first-fold edge i. The two possible apex functionals now differ by a nonzero multiple of the adjacent seed difference x_(i+1)−x_i. Uniform recovery therefore forces the report span to contain *every* adjacent seed difference. In prefix coordinates the charge vector of that difference is (1,−2,1) on the three consecutive addresses i,i+1,i+2, up to overall sign. Over F_p no nonempty proper subset of those three charges sums to zero. Since the edge-vector span of a graph has total charge zero on every component, every triple has to lie in a single component. The triples overlap, so the whole graph is connected.

A direct witness works simultaneously for all m with this odd divisor: for a disconnected graph choose a triple crossing components. Some marked apex linear functional has nonzero total charge mod p on one component, since the difference of two such functionals does. Shift prefixes on that component by m/p modulo m (subtract any common offset to normalize prefix 0). The reported differences all agree but the marked apex differs. Use the strict realization above to realize both residues *with the same* chosen comparison signs.

Connectedness suffices because the reports recover the prefixes up to a constant, hence all seed residues. For the fault claim repeat the component-shift construction along a minimum cut; those two taped inputs can disagree only on cut reports, and if the cut has size at most 2e+s they are confusable after errors and erasures. In the other direction, path majorities over cut-many edge-disjoint paths recover every prefix difference from prefix 0 despite the permitted faults.

### Consequence for fixed width

If only one width w>1 is allowed, the prefix addresses split by residue mod w and the menu is not universally sufficient. This includes width 2, even though it can work on some marked sectors. For any single width w>2 and depth n≥w−1 one can already use two candidate patterns to find a bad sector over F_p: take all upper signs positive and flip only the first comparison on the first row. Their functionals differ by a unit times the first adjacent difference, whose three consecutive charges cannot balance in the width-w prefix graph.

This changes neither the sector-specific cutoff nor the status of the prime wall. No assertion is made that primes realize arbitrary comparison sign patterns.
