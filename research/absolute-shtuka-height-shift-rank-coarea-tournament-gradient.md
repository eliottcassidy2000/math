# A tournament computes the height gradient in the common-layer sector

The [pinned source integrated join-rank formula](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M17294.lean#L22-L32) and [exact Gaussian-pair height](./absolute-shtuka-source-gaussian-pair-exact-height-profile.md) suggest a concrete multi-column test. The following theorem gives differentiability and a quantitative stability bound when the filtered rank happens to have a common ordinary layer law. It needs Gaussian **differences** only for its explicit constant, not a jointly Gaussian vector. It does not infer the common law from the pair axiom.

Fix one rational column matrix v whose columns span rank r, and a common probability space carrying real integrable scores X_i. Assume the measured rank at each threshold b and shift β is the expected rank of the columns with X_i+β_i≥b. This is a precise model of the source's `w445076` rank integrand. Then its shift functional is
```
J(β) = E max_B Σ_(i∈B)(X_i+β_i),
```
with B ranging over bases of the actual column matroid. For a deterministic score vector, sort the columns in decreasing score and keep each rank-increasing column. The number already retained at threshold b is the rank of the columns above the threshold; integrating the rank minus r·1_(b<0) is exactly the sum of the retained scores. Matroid greedy maximizes this sum. Absolute integrability for Fubini follows by bounding the integral of the absolute rank difference by r times the largest absolute score. Thus no columns or primes are independently reselected in the layer.

At any marked shift with pairwise ties of probability zero, J is differentiable and `∂_i J=P(i is retained by greedy)`. Distinct scores force a unique greedy basis almost surely, and the finite maximum of affine functions has exactly that indicator gradient. Bounded indicators permit passage through expectation (or directly bound the finite-difference remainder by the probability of an ordering change). A sampled transitive tournament of the marked comparisons supplies precisely the required order. The gradient is recovered by averaging the deterministic basis indicator, not by running greedy on the matrix of pairwise *average* signs.

If all X_i−X_j have densities bounded by M_ij, then for two shifts β and β+δ, the two sampled orders can differ only if a marked difference falls in an interval of length |δ_i−δ_j|. Consequently
```
||∇J(β+δ)−∇J(β)||∞ ≤ min(1, Σ_(i<j) M_ij |δ_i−δ_j|).
```
For a Gaussian difference of nonzero standard deviation d_ij, take M_ij=1/(√(2π)d_ij). This suffices for the [smooth marked-shift height-optimizer theorem](./absolute-shtuka-source-height-continuity-at-differentiable-shifts.md) when the absolute board is fixed.

There is a diagnostic distinction: the union bound and its constants use only pair laws, but the values of the gradient are joint probabilities of a greedy basis. Even a perfectly accurate table of pair win probabilities is not the tournament sample law. The equality of the measured rank integrand with expected ordinary rank is the operative comparison hypothesis, and remains to be established in the arithmetic model.
