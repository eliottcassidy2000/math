# Overlapping staircase windows have a hierarchical Gaussian endpoint law

The [joint bulk-count theorem](https://github.com/eliottcassidy2000/math/blob/cdd4c7a01e655ed37d7053cdee0fa51edf0b6adc/research/gilbreath-staircase-multiscale-gaussian-boundary-field.md) extends from disjoint intervals to **any finite collection** of named intervals, including nested and overlapping ones. Keep every endpoint (x_i) in a fixed compact part of the bulk. Suppose the limits

    γ_ij = lim log(1+|x_i−x_j|)/log m

exist, and set γ_ii=0. At the fair binomial clock on uniform opposite-star geodesics, the centered counts of the half-open windows (x_i,x_j], divided by √(log m)/π, converge jointly to **Z_j−Z_i**, where

    Cov(Z_i,Z_j) = (1−γ_ij)/2.

The field represents differences only; a common Gaussian offset is immaterial. For example two left-anchored windows of comparable exponent α whose other endpoints are separated by exponent δ have limiting covariance α−δ/2. They coincide in the Gaussian limit if δ=0, but have correlation 1/2 when δ=α>0. This contrasts with the −1/2 for touching windows on opposite sides of one mark.

## Proof and exact synthesis from named scales

Anchor centered cumulative counts at a common deterministic bulk site. The squared distance of any two normalized cumulative counts tends to γ_ij by the [uniform contiguous-interval variance](https://github.com/eliottcassidy2000/math/blob/9cb5f6e994e33a7eaa5e9ed34f3d1327c8e778bf/research/gilbreath-staircase-sine-variance-macroscopic-correction.md). Consequently polarization gives, also for overlapping intervals,

    Cov(Z_j−Z_i, Z_l−Z_k)
       = (γ_jk+γ_il−γ_jl−γ_ik)/2.

Every fixed linear combination of window counts uses a bounded diagonal test function, even if windows overlap. Apply the projection-cumulant bound from the joint bulk theorem: its variance is O(log m), so the normalized cumulants of order ≥3 vanish. This gives joint convergence even in directions with vanishing limiting variance.

There is a concrete construction of the Gaussian field. The triangle inequality implies γ_ij≤max(γ_ik,γ_kj), since a sum of two distances differs from their maximum by at most a factor two. For 0≤h≤1 group endpoints when γ_ij≤h; those groups are nested as h increases. For each band of h between successive distinct exponents, draw one independent normal for each group in that band, of variance half the band width, and add it to each endpoint in that group. Two endpoints share exactly the bands above γ_ij, so this constructs the stated covariance, including zero-distance identifications. This realizes the marked comparison as a hierarchy of independent increments rather than forcing overlapping counts to be independent. It concerns the abstract staircase clock, not actual prime adjacency.