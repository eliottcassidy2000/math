# Same leaf budget, opposite reconstruction

Follow-up to [named-leaf census and lowest common ancestors](euler-marked-tree-broadcast-census-and-lca-crosswalk.md) and [thinning and shuffled cuts](tree-broadcast-named-leaves-thinning-and-census-cut.md). The resource is not just how many readouts survive; it is where their paths first separate. This can be made exact for linear estimation, and it creates opposite outcomes even for unrestricted estimators.

## Exact finite energy and both extremizers

Use a complete rooted d-ary tree at height n, a stationary binary channel with second eigenvalue 0<λ<1, and centered variance-one spins X. The symmetric-channel electrical construction is classical: [Evans–Kenyon–Peres–Schulman, §3](https://www.cs.ubc.ca/~will/papers/noisytrees.pdf). The calculation below also works for a stationary asymmetric binary channel.

Select k=d^m named leaves (0≤m≤n). For a linear estimator write its weights as λ^(−n) times w_i, with sum w_i=1. Set θ_e to the sum of w_i over selected leaves below edge e. At depth j the edge innovation is X_child−λ X_parent. Innovations on distinct edges are orthogonal, by conditioning on the parent and conditional independence at forks. Their unconditional variance is 1−λ². Thus the estimator equals the root spin plus orthogonal noise of variance

    E(w) = (1−λ²) Σ_{j=1}^n λ^(−2j) Σ_{|e|=j} θ_e².

Write R for the minimum over weights; the best squared linear correlation is 1/(1+R). Nonuniform or signed weights cannot beat the following bounds.

* Best placement: take exactly one leaf below each of the d^m vertices at depth m. At depth j there are at most min(d^j,k) active edges for any placement. Cauchy–Schwarz gives sum θ_e² ≥ 1/min(d^j,k) because the total flow is one. The stated placement with uniform weights attains equality at every level, so

    R_best = (1−λ²) Σ_{j=1}^m (dλ²)^(−j) + (λ^(−2n)−λ^(−2m))/k.

* Worst placement: take every leaf below one vertex at depth n−m. Uniform weights are optimal for that placement by averaging over its leaf-transitive symmetries (the energy is convex). For any other placement, try uniform weights. At depth j each edge then has weight ≤ min(1,d^(n−j)/k), and the sum is one. So the sum of squares is at most min(1,d^(n−j)/k); the clustered placement attains that bound at every level. This proves global worstness for the linear read:

    R_worst = (1−λ²) Σ_{j=1}^n λ^(−2j) min(1,d^(n−j)/k).

The argument uses counts on *named root cuts*, not a histogram of individual leaves. The two estimates are exact at every depth and every power-of-d budget.

## Same budget, even nonlinear readout separates

Assume dλ²>1. Take m = ceil(n log_d(λ^(−2))), so both placements use between λ^(−2n) and d λ^(−2n) leaves. In the spread placement R_best stays bounded. This also bounds root information away from zero for an unrestricted observer: if M=E[X_root | observed leaves], then E[M²] is at least the best squared linear correlation, and E|M| is bounded below since X_root and hence M are bounded. For fixed stationary probabilities strictly between 0 and 1, E|M| is a constant multiple of the total variation distance between the two root-conditional observation laws.

In the clustered placement those two laws factor through the single depth-(n−m) ancestor. Its two root-conditional laws are at total variation distance λ^(n−m) (the rows of the binary channel power differ by λ^(n−m)). Data processing bounds the clustered readout by that same number, which tends to zero exponentially. This does not assert the spread placement optimizes nonlinear estimation.

## Crosswalk and next test

* The Galton/broadcast threshold is not a bound uniform over deterministic thinning: a whole branch can spend the same leaf budget behind one narrow seam.
* The exact retained statistic for the linear question is the optimized cut-load profile, rather than the raw size. This is the real-valued counterpart of keeping named ports before contracting tournament packets: in the tree, at every cut the square of a sum charges pairs that have not yet forked.
* The Zeckendorf/Ferrers analogy is a recursive address count; the exact quantity here is the number of selected leaves below each prefix. Equal total mass does not impose equal prefix occupancy.
* Rule 90 and the Gilbreath triangle do not satisfy the orthogonal-tree innovation hypothesis on their overlapped unfoldings. The useful next test there is to contract against named shared inputs, then measure the covariance cross terms rather than charging replicated inputs as independent leaves. This note proves no prime-adjacency bound.

