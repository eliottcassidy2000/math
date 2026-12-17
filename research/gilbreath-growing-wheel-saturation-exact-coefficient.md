# The quadratic saturation coefficient is exactly one

The [order-sharp quadratic bound](https://github.com/eliottcassidy2000/math/blob/3c25b40fdc2bf71f754a1a9236f9d53896682766/research/gilbreath-growing-wheel-quadratic-saturation-frontier.md) can be sharpened using the [weighted-support convergence](https://github.com/eliottcassidy2000/math/blob/5dcd1001049e2542c0a444fb57c4069862d4ff88/research/gauss-gilbreath-weighted-growing-wheel-markov.md). Let F(λ) be the limiting maximum of retained density minus λ times mismatch density, per eligible site, for alternating half-gaps. Then as λ decreases to zero,

    F(λ) = 1 − λ/2 + λ²/4 + O(λ³).

Equivalently, at mismatch budget δ=1/2−ε the limiting optimal omission density is **ε²+o(ε²)**. Limits are long run at a fixed wheel, then growing wheel, then ε→0. The same statements hold for fair iid colors.

## Reduction to a two-state switching problem, with bounded penalty error

Use N original gaps and mark their match-minus-defect signs Z_i against one fixed alternating phase. For iid fair colors, the Z_i are iid fair signs, since the first color and the consecutive XORs are independent. For a deletion choice with d omitted vertices, let sigma_i be the sign of the new target phase against the original, extended across all original gaps by counting earlier deletions. It flips at most d times. If S is the match-minus-defect score after deletion, then

    | S − Σ_i sigma_i Z_i | ≤ 3d + O(1).

At most 2d original gaps disappear and at most d new gaps bridge omitted vertices. Conversely any sign string can be realized on the untouched original gaps by deleting the vertex between original gap i and gap i+1 whenever its sign changes. This uses exactly one omission per flip (even for adjacent flips), preserves the first and last vertices, and has the same score bound. The initial sign is free in the weighted-support model; prescribing it would introduce only a bounded seam error.

The weighted score of the subsequence is (1−λ/2)(N−d)+(λ/2)S, up to an endpoint constant. Therefore after division by N and taking the iid limit,

    (λ/2) g(2/λ+2) ≤ F(λ) − (1−λ/2) ≤ (λ/2) g(2/λ−4),

where g(K) is the limiting optimum per sign of Σ sigma_i Z_i minus K times its number of switches. The bounds use the worst corrections ±3d and the exact equivalence between switches and deletions in the lower construction. They apply for small positive λ.

## Exact switching reward at even prices

For K=2m an even positive integer, let A and B be the two optimal cumulative scores ending in sign plus and minus. With the next sign Z, the recursions are

    A' = Z + max(A,B−K),  B' = −Z + max(B,A−K).
    (A'−B')/2 = Z + clip((A−B)/2,−m,m).

The clipped chain is simple reflected walk on the integers −m,…,m, with hold probability one half at each boundary. Its stationary law is uniform. The mean (A+B)/2 grows by one exactly when the preceding unclipped state overflows a boundary, by zero otherwise. In stationarity the combined overflow rate is 1/(2m+1); maximum and mean differ by bounded O(m), so g(K)=1/(K+1). For other large K use monotonicity between consecutive even integers, obtaining g(K)=1/K+O(K^(−2)). Substitution proves the support expansion. The published bounded-seam support convergence transfers it to the wheels without claiming iid behavior on long prime intervals.

## From weighted reward to the omission coefficient

Convex support duality applies to the limiting closed region; convexification is realized by concatenation at bounded seam cost, or use the convex frontier in the weighted-support theorem. Any supporting pair at price λ has mismatch density δ_λ=1/2−λ/2+O(λ^(3/2)), by taking secants at λ±λ^(3/2) in the expansion for F. Its retention is F(λ)+λδ_λ=1−λ²/4+O(λ^(5/2)). The support upper bound at λ=2ε gives retention at most 1−ε²+O(ε³) at budget 1/2−ε. For the reverse, choose λ=2ε+ε^(5/4), so δ_λ is strictly within budget for small ε while retention is 1−ε²+o(ε²). This proves the stated coefficient.

No assertion is made about consecutive-prime witnesses or the all-order absolute-difference wall.