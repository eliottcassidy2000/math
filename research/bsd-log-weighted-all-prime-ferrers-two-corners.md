# All-prime logarithmic gluing collapses to two Ferrers corners

This gives a structured many-chart case beyond [Shannon's one-tree / two-flow / arbitrary three-chart transition](https://github.com/eliottcassidy2000/math/blob/c98b6dd338a59878760f19682743cd0d457abd3d/research/shannon-bsd-residue-tree-greedy-two-chart-flow-three-chart-matching.md). Keep [Lagrange's marked forced prefix](https://github.com/eliottcassidy2000/math/blob/226049ebb4ec6f1e13734dd7b642cd0937c3df7c/research/lagrange-bsd-jet-smith-p-adic-residue-tree.md), and combine *all* local costs with coefficients log p. This special choice and the consecutive host are both essential to the argument. There is no claim about arbitrary prime subsets or weights.

**Theorem.** Choose k integer labels in [0,n-1], including 0,...,F-1, where 0<=F<k<=n. Set d=n-k. Minimize
```
sum_{p<=n-1} log(p) sum_{x<y selected} v_p(y-x) - lambda sum_{x selected} x.
```
Only two candidates need testing: the bottom set 0,...,k-1, and the forced prefix 0,...,F-1 followed by the highest k-F labels. For F>0 and d>0 these are the only possible minimizers. The second wins exactly when lambda exceeds
```
[sum_{0<=i<F<=j<k} log(1+d/(j-i))] / [d(k-F)].
```
At equality both minimize. For F=0 the threshold is 0: all consecutive k-blocks minimize at equality, and the lowest or highest block wins when lambda is strictly negative or positive. For d=0 the only set is the whole host.

**Proof.** Unique factorization turns the first term into log of the positive Vandermonde. Write the selected labels as i+z_i in increasing order, where 0<=z_0<=...<=z_(k-1)<=d, with z_i=0 for i<F. In increment coordinates this is a simplex: spend at most d on nonnegative jumps at the available cuts. The objective is concave since each log(j-i+z_j-z_i) is concave in z and the cost in z is linear. Hence some minimizer is a vertex: spend the whole d at a single cut c>=F or spend nothing (c=k). If F>0, log of the adjacent-label factors is strictly concave in the available increments, so every minimizer is a vertex. If F=0 strictness holds in all interior gaps; pure translations tie only at lambda=0 (this also covers k=1).

Relative to the bottom set the cost at cut c is A(c)-lambda*d*(k-c), where
```
A(c)=sum_{i<c<=j} log(1+d/(j-i)).
```
With f(r)=log(1+d/r), its forward difference is sum_{r=1}^{k-c-1} f(r) minus sum_{r=1}^c f(r). This decreases strictly with c for d>0. Thus cost across the single-jump vertices is itself strictly concave in c: the minimum is at F or k, never at an intermediate cut. Comparing them proves the threshold.

The threshold decreases strictly with d at fixed k,F, since log(1+d/r)/d decreases term by term. It is the switch for a product of the local factors with one actual integral label set, not merely a simultaneous list of local optima. For exact integer or rational lambda-free comparison, evaluate the cross product ratio as a rational number; the formula with general real lambda is a real height comparison.

**Atlas cross-links.** The [Ferrers marked-corner calculation](https://github.com/eliottcassidy2000/math/blob/c4cf478f433df87e955b9760d1c2a0961243835f/research/euler-ferrers-two-chains-marked-corner.md) motivates keeping the cut instead of summing over diagram shapes. [A02, One height](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) distinguishes a joint integral object from unrelated local normalizations. The [divisor-board marked-column argument](https://github.com/eliottcassidy2000/math/commit/6f13d1fb9b890e3cdd1a7ca277d3f675f0461591) likewise keeps the named cross terms; here they sum to A(c), with strictly decreasing marginal differences. The all-prime weighting is a special height model, not an identification of the BSD manuscript's mixed family or a statement about rank transfer.

Replay: 456,330 exhaustive admissible subsets in hosts of length 3 through 14, 2<=k<n, every 0<=F<k, and lambda in {-1,0,.01,.15,.5,1,2}, compared against the two corners. The equality cases were checked up to absolute floating-point tolerance 10^-8; the proof uses analytic concavity, not numeric comparisons.
