# A height gap for actual square readings on a mixed Fermat rail

The [all-orders square sieve](https://github.com/eliottcassidy2000/math/blob/18ff66a316a36fcf26ebcbe31c7ebbf18ff4f3ff/research/heraclitus_mixed_rail_all_orderings_square_density_20261215.md) prices density at each retained site. Here an exact integer read rules out a whole middle region of heights, uniformly in the rung. This is for the actual **shifted** offsets 6λd+η, not for the unshifted 16u,9u comparison. No assumption about primality or the existence of any path is made.

**Theorem.** Fix an even integer k≥2 and 2k+1 distinct positive rational-square scales λ_i=s_i². Let η=±1, M≥2 and x>0. If all readings F_M(η+λ_i x)=1+2M(η+λ_i x)−(η+λ_i x)² are nonnegative integer squares, then, for constants C,c>0 depending only on the scale list, the following interval is excluded:

    C M^(1/(2k−1)) ≤ x ≤ c M^((2k−1)/(2k+1)).

Take x=6d in the common-center mixed rail. All orders in the rectangle with two 9/4 moves and two 3/4 moves cover six rational-square scales, at positions j=0,2:

    1, 9/4, 81/16, 9/16, 81/64, 729/256.

Any five suffice for k=2. In particular the whole shifted middle band from a constant times M^(1/3) up to a small constant times M^(3/5) has no all-orders witness. The statement does not rule out a prescribed order using fewer than five same-squareclass sites. For every fixed even k, a larger rectangle with at least 2k+1 even-j sites gives its corresponding exclusion. These constants are not uniform in k or in the scale list.

## Proof: cancel Laurent degrees, not just ordinary moments

Let B_i be the nonnegative integral square roots. Define d_i=∏_(j≠i)(λ_i−λ_j), P=∏λ_i, and

    w_i=(λ_i^(k−1)+λ_i^k)/d_i,
    Δ=Σ_i (w_i/s_i) B_i.

The rational coefficients have a fixed common denominator L, so either Δ=0 or |Δ|≥1/L. The Lagrange leading-coefficient functional Σ λ_i^m/d_i vanishes at m=0,…,2k−1 and equals 1 at m=2k. Its value at m=−1 is 1/P: evaluate the partial fractions of 1/∏(t−λ_i) at t=0, using the odd number of sites. It follows that Σw_i λ_i^j=0 for |j|<k, and the two surviving moments at j=k,−k are 1,1/P respectively.

Put a=η M/(M−η), b=1/[2(M−η)] and z_i=a/(λ_i x)−bλ_i x. Exactly

    B_i/s_i = √(2(M−η)x) · √(1+z_i).

For x large enough and x/M sufficiently small, all z_i lie in [−1/2,1/2]. The Taylor polynomial through degree k, with remainder bounded by a constant times max|z_i|^(k+1), applies uniformly. Every power z_i^l for l<k is a Laurent polynomial in λ_i killed by the weights. In z_i^k, only the two extreme exponents survive. Since k is even, they contribute the strictly positive quantity

    Σ w_i z_i^k = (a/x)^k/P + (bx)^k.

It is bounded below by a fixed positive constant times (x^−1+x/M)^k. The remainder, after applying the fixed weights, is O((x^−1+x/M)^(k+1)), so choosing a smaller fixed neighborhood makes it less than half the leading term after multiplication by the nonzero binomial coefficient. Thus Δ≠0, for either sign η, and

    0<|Δ| ≪ √M/x^(k−1/2) + x^(k+1/2)/M^(k−1/2).

Choose C large enough and c small enough to put this upper bound strictly below 1/L throughout the asserted interval. These choices also ensure the Taylor neighborhood when the interval is nonempty: if x≥C M^(1/(2k−1)) then x≥C, and if x≤c M^((2k−1)/(2k+1)) then x/M≤c. Contradiction.

## Why five and why even k here

Four sites can cancel the constant and both first Laurent modes, but the unique resulting functional has second Laurent moments of opposite signs. Indeed weights proportional to λ_i/∏_(j≠i)(λ_i−λ_j) give +1 at exponent +2 and −1/∏λ_i at −2. They can cancel at a middle scale. The added fifth site lets one keep both second-order modes with the same sign. This is the price of treating both η and the two edges of the height window together, not a claim of universal optimality for other nonlinear tests.

Connections: [the earlier unshifted two-point integer residual](https://github.com/eliottcassidy2000/math/commit/2ae2d2299969c46826c6ffc4498c4ed80b06cf23) supplies the denominator-versus-height idea; the [Pollock pinned spectrum](https://github.com/eliottcassidy2000/math/commit/4a06880b6285adf357b06e380e18d558243b9466) suggests canceling only named powers; the [clipped Farey endpoint](https://github.com/eliottcassidy2000/math/commit/7f5a3655d9f370b5a6146b366f1531d1747459e7) and the [quaternion uniformizer displacement chart](https://github.com/eliottcassidy2000/math/commit/d2159c5198830a76e0bdb1809ab25804a011abc2) suggest preserving both boundary modes and separating the rational-square coordinate from its sign. These are method transfers, not implications between the problems.
