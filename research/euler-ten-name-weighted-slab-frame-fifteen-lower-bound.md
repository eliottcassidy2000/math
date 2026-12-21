# The ten-name quadratic-canceling frame needs at least fifteen pairs even with weights

The [Paley conference construction](paley-conference-balanced-start-tight-frame-fourth-mode.md) gives 18 uniform pairs and a lower bound of 14 with positive unequal weights. In the ten-name case the weighted lower bound is **15**. This does not settle whether 15, 16, 17, or 18 is optimal.

Suppose a tight frame uses at most fourteen balanced opposition pairs z_i with weights w_i. Its covariance is (10/9)P on the zero-sum space. Distinct spin pairs have absolute inner product 2 or 6. Put an edge i~j on the support iff their absolute inner product is 6. Evaluate the covariance on z_i: the diagonal contribution is 100 w_i, each ordinary off-diagonal contribution is 4w_j, and an edge contributes 36w_j instead. Thus
```
3 w_i + sum_(j~i) w_j = 2/9.
```
In particular w_i≤2/27. Thirteen pairs cannot carry unit mass, so there must be fourteen, and each has w_i≥1−13(2/27)=1/27. Summing the row equations gives Σ deg(i)w_i=1/9. Every edge uses at least 2/27 of that sum, so there is at most one edge. Zero edges would force total mass 28/27. With exactly one edge, its two endpoints each have weight 1/18=3/54, while all other weights are 2/27=4/54.

Now fix any pair of the original ten coordinate names. Tightness requires total separating weight 5/9=30/54. In units of 1/54, reduction mod 4 forces **both** exceptional weight-three states to separate those two names: if a of them do so then 3a≡2 mod 4 and 0≤a≤2, hence a=2. This holds for every coordinate pair. But a balanced cut cannot separate all coordinate pairs; it has five names on each side. Contradiction.

Thus the norm bound and a coordinate parity check are genuinely different: the first leaves one possible fourteen-pair weighted pattern, the second rules it out. Together with the conference example this leaves the weighted optimum between 15 and 18, while the uniform optimum stays 18.
