# Clustered symmetric notches have a sharp discrete-Gram cost

Use the [positive BSD triangle-translate window](https://github.com/eliottcassidy2000/math/blob/79ca2a9c2df68ced7221ab8b960ecad848dfe8e3/research/riemann-bsd-moving-band-positive-guard-fejer-budget.md). Following [Gauss's projection formula](https://github.com/eliottcassidy2000/math/blob/73c0a7a37b12587c6da871649c45ad6df09f04c7/research/gauss-bsd-positive-band-exact-frequency-notches.md), impose the multiplier notches ±ε t_i, where k≥1 and the t_i are fixed distinct positive numbers. Let n≥2k+1 be the factor length, so the multiplier has degree at most n−1. At fixed n and t_i, the exact leading law is

    min a_0 = binom(4k,2k) / [ binom(n+2k,4k+1) ∏_i t_i^4 ]
              · ε^(−4k) (1+O(ε²)).

The fourth power for one symmetric pair is the first rung. Each additional pair contributes another fourth power, not a new additive cost. In the smallest feasible menu n=2k+1 the leading constant is binom(4k,2k)/∏ t_i^4. For example two pairs at ±ε and ±2ε with n=5 cost (35/8) ε^(−8) to leading order. This is about imposed test frequencies, not a statement about where the zeros of an elliptic L-function lie.

## Projection and the collision order

By Fejér–Riesz and Gauss's normalization, min a_0 is the reciprocal squared norm of the constant vector projected off the notch vectors. Center the n coordinates at x_j=j−(n−1)/2 (0≤j<n). The sine vectors are odd and orthogonal to the symmetric constant and cosine vectors, so only the span of C_i=cos(ε t_i x) matters.

Set y_i=t_i². Interpolate the vector-valued function C(y)=cos(ε√y x) in y at y_1,…,y_k and evaluate the result I(0) at zero. The lower Taylor terms (degrees 0,…,k−1 in y) reproduce exactly. For the term y^k, the monic interpolation error at zero is (−1)^k ∏_i y_i. Consequently

    1−I(0) = ε^(2k) (∏ y_i) x^(2k)/(2k)! + O(ε^(2k+2)).

The cosine span itself converges to span(1,x²,…,x^(2k−2)), with projector error O(ε²). To see this, take the successive divided differences on the first j+1 nodes and rescale by (−1)^j(2j)!/ε^(2j). The resulting basis vector is x^(2j)+O(ε²); the limiting vectors are independent because n≥2k+1. Project the displayed interpolation error off the span. The limiting residual after dividing by ε^(2k)(∏ y_i)/(2k)! is the monic orthogonal polynomial of degree 2k on the n-point grid. Symmetry makes the missing odd polynomials orthogonal to this even residual. The error in this normalized vector is O(ε²).

## Evaluate the squared norm exactly

On the uncentered grid j=0,…,n−1 put G(j)=j falling_m · (j−n) falling_m, where m=2k. The monic orthogonal polynomial is Q=(m!/(2m)!) Δ^m G, with Δ the forward difference. The factor makes it monic. The first and last m boundary values of G are zero (0,…,m−1 and n,…,n+m−1). Discrete summation by parts therefore gives

    Σ_{j=0}^{n−1} Δ^m G(j) h(j) = (−1)^m Σ_{j=m}^{n−1} G(j) ∇^m h(j).

This vanishes if deg h<m. For h=Q, ∇^m Q=m!, and (−1)^m G(j)=(m!)² binom(j,m) binom(n−j+m−1,m). Vandermonde convolution gives ΣQ(j)²=(m!)⁴/(2m)! · binom(n+m,2m+1). Substituting that norm into the squared projection and inverting yields the formula.

## Archive parallels

The [Newton local-gluing hierarchy](https://github.com/eliottcassidy2000/abstract-structures/blob/7b9b208829ac68cb5c3487cead38a498710701be/abstract-concepts/k-local-newton-gluing-loss-hierarchy.md) motivates passing to divided differences rather than treating nearly equal reads as independent directions. The [Witt residual bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4c3cc3383ec33a20bd8473a1cbbf5fc3da4ef3e7/research/heraclitus-project11-witt-residual-bank-shift-hilbert-series.md) retains named orders when scalar reduction loses precision. The [confluent jet calculation](https://github.com/eliottcassidy2000/math/blob/51d9d9b314aec7ab739b1f5abe49bec426c06c0b/research/euclid-bsd-support-collision-and-missing-triple.md#confluent-extension-the-same-identity-for-integral-jets) similarly separates a collision's local singular factor from the remaining geometric quantity. Here the remaining quantity is an ordinary discrete Gram norm, not the manuscript's height comparison.
