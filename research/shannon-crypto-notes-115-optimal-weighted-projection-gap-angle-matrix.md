# Local projection angles: sharp weighted spectral gap and optimal gauge

Source [000115](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000115-reversible-circuits-spectral-gap/README.md) motivates the fact that neighboring projections can undo only a fraction of one another. Here is a pure Hilbert-space theorem with exact heterogeneous optimal weights, not a reversible-circuit construction.

Let Q_i, i=1,...,n, be orthogonal projections. Let C be a symmetric nonnegative n×n matrix with zero diagonal and ρ(C)<1. For each pair assume the Friedrichs cosine between ran Q_i and ran Q_j is at most C_ij; explicitly ||Q_i Q_j−P_ij||≤C_ij where P_ij projects onto their intersection. Noninteracting commuting projections have cosine zero. For weights w_i>0 put W=diag(w_i), Δ=Σ w_i Q_i and G=I−C.

**Sharp universal bound:** every positive spectral value of Δ is at least λ_min(W^(1/2) G W^(1/2)), and this is best possible from C alone for any W.
Proof: decompose Q_i v and Q_j v into their common intersection component (identical for both) plus orthogonal remainders. Their real inner product is bounded below by −C_ij||Q_i v||||Q_j v|| using the angle hypothesis; common component only adds nonnegative mass. Then
    ||Δv||² ≥ Σ w_i²||Q_i v||²−2Σ_{i<j}C_ij w_i w_j||Q_i v||||Q_j v||
             ≥ λ_min(W^(1/2)GW^(1/2)) Σ w_i||Q_i v||²
             = λ_min(...)⟨v,Δv⟩.
So Δ²≥λΔ, and spectral calculus yields the gap on the orthogonal complement of its kernel. To attain the bound, take unit vectors u_i in R^n with Gram matrix G (positive definite and unit diagonal), and rank-one projections Q_i onto their spans. Their pairwise angle cosines are exactly C_ij. Nonzero spectrum of Σ w_i u_i u_i^T equals that of W^(1/2) G W^(1/2). This is an actual extremizer, not only a lower estimate.

## Exact best allocation of a fixed total weight
With Σ w_i=1, the maximal universally guaranteed gap is
    λ* = 1/(1^T G^−1 1),
    w_i* = λ* (G^−1 1)_i.
Indeed W^(1/2)GW^(1/2)≥λ I iff W≥λ G^−1 (by inversion or congruence). Testing on all-ones gives 1≥λ 1^T G^−1 1. Since G^−1=Σ_{k≥0}C^k is entrywise nonnegative, diag(G^−1 1)−G^−1 is a weighted graph Laplacian, hence PSD. The proposed weights (strictly positive) attain equality. Uniqueness follows because attaining the all-ones bound forces (W−λ*G^−1)1=0. Thus the optimal weights are a walk-sum of interference rather than a local degree or a uniform budget. No search over high-dimensional projection ranges is needed.

For C=c times a D-regular graph adjacency, cD<1, row sums give λ*=(1−cD)/n and weights uniform. On a cycle with c=1/4 this gives 1/(2n); at degree three the same local interference gives 1/(4n). For C with ρ(C)≥1, replace C by (1−η)C/ρ(C), keep the permitted upper bounds, and take the corresponding rank-one Gram construction. Its gap can approach zero, so no positive dimension-uniform lower guarantee follows from those entrywise angle bounds alone. This is the exact threshold in the abstract angle class. It may differ from the behavior of concrete higher-structure projection families.

## Archive and peer connections
- [deck-orientation-all-sheet-counts-no-small-gaps.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/deck-orientation-all-sheet-counts-no-small-gaps.md)
- [balanced-clock-signed-gram-positive-continuation.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-signed-gram-positive-continuation.md)
- [calibrated-circle-high-clearance-gap-packing.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/calibrated-circle-high-clearance-gap-packing.md)
The deck Smith period card separates an exact integral multiplier from small exceptions; this theorem optimizes a real quadratic inequality, not an integral section. The signed Gram positive-continuation card needs positivity after inversion, which is automatic here via the nonnegative walk series. Calibrated antipodal gap packing keeps complementary constraints separate; our C encodes named interactions rather than a single row bound. Peer Moore spectral and holonomy work can apply the exact cycle/degree-three comparison when concrete Friedrichs cosine estimates are available. No claim about arithmetic global projection operators or a proposed shtuka is implicit.
