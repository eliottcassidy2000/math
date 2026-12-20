# The final ledger topology misses a star on an n^(−1/2) scale

The [joint Borel ending](https://github.com/eliottcassidy2000/math/blob/67e58f4fd7bcc6180cf3e96d3684299acb96d8d6/research/euler-permutation-ledger-last-cut-joint-clock.md) shows that at any fixed number k of components, the remaining tree is asymptotically a star centered at the largest component. For fixed k≥3 its unconditional failure probability is sharper:
```
Pr(not a star centered at the largest block) ~ C_k / sqrt(n),
C_k=(k−1)/sqrt(2π) ∫_0^(1/2)
      [1−(1−x)^(k−2)] [x(1−x)]^(−3/2) dx .
```
Ties may use any deterministic choice of a largest block. In particular C_3=4/sqrt(2π). This is for a uniform ordered labeled tree, not a uniform tree of the permutation Cayley graph.

## Proof

Write b_s=e^(−s)s^(s−1)/s! and T_{n,k}=Pr(sum of k Borel variables=n). The [cut law](https://github.com/eliottcassidy2000/math/blob/30ba34dd80df5a6c7a24f31bffc665d54abbcd70/research/gauss-permutation-extreme-ledger-borel-cut-clock.md) gives T_{n,k}~k b_n. Conditional on block sizes, failure probability is f(M/n)=1−(M/n)^(k−2), with M the largest size. Fix 0<ε<1/k. The contribution from configurations with three sizes ≥εn is O_{k,ε}(1/n) after dividing by T_{n,k}: fix the remaining sizes and sum over at most n² triples, each with product O_{ε}(n^(−9/2)).

For exactly two macroscopic sizes, first fix the k−2 other sizes and their sum r. Their total probability weight tends to one as the cutoff on these sizes goes to infinity. For each pair of chosen macroscopic labels, one has size nx and the other n−r−nx. Stirling gives a Riemann sum, times n^(−2)/(2π), with integrand `f(max(x,1−x)) [x(1−x)]^(−3/2)` on ε≤x≤1−ε. This approximation is uniform for the remaining sizes in any fixed finite range. The contribution from larger remaining sizes is uniformly bounded after multiplication by sqrt(n), for fixed ε, by their Borel tail times an ε-dependent constant: the two macroscopic masses are O(n^(−3)) over at most n possible splits. Thus remove the fixed-range cutoff by dominated truncation. The k choose 2 choices of labels, symmetry about 1/2, and T_{n,k}~k n^(−3/2)/sqrt(2π) give the stated constant with ε as the lower limit.

Finally, with only one macroscopic block its deficit is S, the sum of the other sizes. There f≤(k−2)S/n and the ratio b_(n−S)/b_n is uniformly bounded because n−S≥n/k. Bounding E[S with each small size <εn] by k times a truncated first Borel moment gives O_k(sqrt(εn)) by b_s=O(s^(−3/2)). The conditional contribution is therefore O_k(sqrt(ε)/sqrt(n)). Send ε to zero; the integral near zero is finite by f(1−x)=O(x). For k=3 the integral becomes ∫_0^(1/2) x^(−1/2)(1−x)^(−3/2) dx=2.

Thus typical small blocks are tight, but the first topology error is controlled by uncommon two-macroscopic-block configurations. This is a quantitative limit in the marked ledger model; no transfer to prime adjacency is asserted.