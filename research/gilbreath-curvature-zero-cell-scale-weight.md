# Growing the power weight moves the signed-tail zero across the cell

[Shannon's fifth-order zero](https://github.com/eliottcassidy2000/math/blob/3131497bef0d6ed233e37d4687da53ff879b3a1c/research/shannon-gilbreath-tangent-zero-fifth-order.md) is for fixed p. If p grows proportionally to the cell index, the zero no longer lies in the vanishing offset from the tangent. It converges to an explicit interior location. This identifies a regime in which the observable must be resolved over a whole cell, rather than at the fixed-p boundary scale.

Use the [phase-resolved signed curvature](https://github.com/eliottcassidy2000/math/blob/fb09712c39ee079f38681b55d9080526adf9cc69/research/gilbreath-corner-ledgers-phase-resolved-tail.md) μ=dG', tangent spacing s, and A=−sΔ''(s)>0. Let k→∞ and p_k/k→a∈(0,∞). Define the tail on (s(k+u),∞), excluding an atom at the cut. For 0≤u≤1 away from 1/2,
```
[k (sk)^(p_k)/A] ∫_(s(k+u),∞) U^(−p_k) μ(dU)
  → Σ_(j≥0, j+1/2>u) exp(−a(j+1/2)) − exp(−a u)/a .
```
Convergence is uniform on closed subintervals away from the half-cell switch. The unique smooth zero in the first half-cell therefore satisfies
```
u_k → u(a) = (1/a) log( 2 sinh(a/2) / a ).
```
It is strictly between zero and 1/2, and strictly increases with a. Its small-a behavior is a/24+O(a³), and as a→∞ it approaches the switch from the left, with 1/2−u(a)=(log a−log(1−exp(−a)))/a. These are limits of the a-profile, not a claim of uniform error as a itself varies with k.

## Proof of the cell-scale limit

Use t=U/s−k. The [sawtooth ledger](https://github.com/eliottcassidy2000/math/blob/64bde12eb6ae86d62fafd908203422f3516287a4/research/gilbreath-deficit-corner-sawtooth-law.md) gives, on every fixed compact interval of t, smooth signed density after multiplication by k/A equal to −1+O(1/k), and jump masses equal to 1+O(1/k) at positions j+1/2+O(1/k). The normalized power weight is (1+t/k)^(−p_k)→exp(−a t). This gives compact-interval convergence and uniformity away from the marked jumps.

For a uniform bound on the tail, jump masses and integrated smooth variation per unit interval in t, before normalization by k/A, are each O(1/(k+t)). For t≤k, use log(1+t/k)≥t/(2k), giving uniform exponential domination when p_k/k stays bounded below. For t≥k, comparison with the integral and its decreasing unit sums gives O((k/p_k)2^(−p_k)) after normalization. This proves the full tail limit.

On the first open half-cell the limiting jump sum is 1/[2 sinh(a/2)] and the smooth term decreases strictly in magnitude as u rises. Since 2 sinh(a/2)>a and 1−exp(−a)<a, its root is inside that half; the left value at zero is negative and the left value at the switch is positive. On the second half the jump sum has lost exp(−a/2), and the limiting expression is negative even at u=1, hence throughout. For finite large k the zero on the first branch is unique since G''<0 there. To see monotonicity of the limit, write q(a)=log(2 sinh(a/2)/a). It has q(0)=q'(0)=0 and q''(a)=1/a²−1/[4 sinh²(a/2)]>0. Thus q(a)/a increases.

## Cut precision

In the fixed-p case the marked slope scale of the boundary test is k^−2. For a fixed a>0 the normalized profile is nondegenerate at an order-one cell offset. A displacement δ in u changes the unnormalized weighted tail by order (sk)^(−p_k) δ/k near the root. In particular, an order-one separation in cut location requires error o(1/k) in the right residual slope after dividing out the known power weight, rather than o(1/k²). A right secant with step h=o(s) is enough to keep its smooth slope bias o(1/k) away from the switch. The cell value and weighted residual tail in the exact integration-by-parts identity must still be kept at the same marked cut. This changes the scale of a possible falsifier, not its status: there is no constructed prime-data G with proved error control here.

[The positive cell kernel](https://github.com/eliottcassidy2000/math/blob/3b8cdabf989cd062e9639dc2a43e7705d7759f6e/research/euler-gilbreath-tangent-peano-kernel.md) describes an integral when the weight is nearly constant across a cell; here the exponential test resolves the atom directly. [The marked boundary budget](https://github.com/eliottcassidy2000/math/blob/f2a103a1d4e55fb87a9c7ea2d06364d30ee0969a/research/gilbreath-tangent-tail-sixth-order-and-switch-budget.md) controls the moving switch, while [the independent residue cutoff](https://github.com/eliottcassidy2000/math/blob/db66399376ab8d358427ca48f59a907e194703c1/research/gilbreath-dyadic-endpoint-tv-folded-binomial-cutoff.md) illustrates an analogous change of observation scale in a distinct model. This is an identity of the Gaussian coefficient atlas only.
