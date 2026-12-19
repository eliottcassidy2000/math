# Identical Gaussian pair laws leave a sharp triangle of three-column quotas

In the [common-layer tournament dictionary](./absolute-shtuka-height-shift-rank-coarea-tournament-gradient.md), pair difference densities bound sensitivity but do not identify the expected greedy basis. Already one row and three identical nonzero columns give a sharp counterexample even when **every full two-coordinate marginal is the same pair of independent standard Gaussians**. This is a theorem about what pair data alone encodes, not a construction in the full Lean source.

Take rank one and zero shifts. For continuous scores G_1,G_2,G_3, the quota s_i is the probability that G_i is largest. Assume the G_i are pairwise independent standard Gaussians. Applying their common cdf, the U_i=Φ(G_i) are pairwise independent uniforms and preserve the marked comparisons. Conditioning on U_i=u, the two coordinate marginals of its opponents are still uniform. Hence
```
max(0,2u−1) ≤ P(both opponents < u | U_i=u) ≤ u
```
by the sharp intersection bounds for two events. Integrating gives 1/4 ≤ s_i ≤ 1/2, and Σs_i=1.

Every point of the resulting triangle is attained. Take A,B independent uniform on [0,1), and C=(A+B) mod 1. All three pairs are independent uniform: conditioned on either summand, C is a rotation of the other uniform. Off a null set, C exceeds both A,B precisely when A+B<1; otherwise C is below both. Thus the winner vector is (1/4,1/4,1/2) by symmetry of A,B. Its three permutations give the triangle's vertices. Mixing these named joint laws does not alter a single two-coordinate marginal, but produces their convex combination of winner vectors. Applying Φ⁻¹ converts all of this to the specified exact Gaussian pair laws.

For the all-ones single row, the transport is the quota vector, and the exact entropy budget ranges from (3/2)log 2 to log 3. Strict concavity gives the lower value at a vertex and the upper at the center. Thus even complete Gaussian pair data leave a nonvanishing ambiguity in the budget (and a larger ambiguity in the named quotas). The gradient has two free coordinates, not just a hidden binary sign; two labeled winner probabilities recover it, while every pair-law probe together leaves the whole triangle. Joint Gaussianity would force independent scores and the central quota, so silently promoting Gaussian pair laws to a jointly Gaussian law specifically loses these other feasible corners.
