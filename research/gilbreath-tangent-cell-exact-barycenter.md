# The smooth decline has its exact barycenter at the corner

[Euler's tangent-ledger expansion](https://github.com/eliottcassidy2000/math/blob/617eacf58c2b55b50696d423afa034a6d7cc74f7/research/euler-gilbreath-tangent-ledger-second-order.md) identifies equal renormalized values at exact tangent totals. There is an exact local statement behind that equality: on **each homogeneous tangent cell** the jump at the switch is the mass and barycenter of all the smooth negative curvature on that cell. This also fixes the sign and the leading second-order coefficient of every inverse-power-weighted signed tail starting at a tangent total.

Use s=z*, M=Δ'(s), A=−sΔ''(s)>0 and set E(U)=G(U)−MU≤0. For any active-count cell I_k=[sk,s(k+1)] where both neighboring homogeneous phases apply, E and E' vanish at both endpoints. Let d_k=D_(k+1) be its unique switch point, J_k its upward slope jump, and ν_k=−G''(U)dU the positive smooth decline on its two open subintervals. Then in distributions
```
E'' = J_k δ_(d_k) − ν_k.
```
Consequently for any twice continuously differentiable f,
```
J_k f(d_k) − ∫_(I_k) f(U) ν_k(dU) = ∫_(I_k) f''(U) E(U) dU.
```
All boundary terms vanish, so f=1 and f=U prove exact mass equality and exact barycenter. In particular each normalized smooth ledger is a mean-preserving spread of its one corner atom. For strictly convex f, the smooth decline strictly outweighs the atomic jump against that test. The sign follows either by Jensen or directly from E<0 except at the tangent endpoints. With f=(U−d_k)^2 the exact variance of the normalized smooth decline is −2∫ E/J_k, tending to s²/12 as k→∞ by the [sawtooth law](https://github.com/eliottcassidy2000/math/blob/64bde12eb6ae86d62fafd908203422f3516287a4/research/gilbreath-deficit-corner-sawtooth-law.md). For the variance limit, on the kth cell E(U)=−A s² r²/(2U)+O(U^(−2)), the mean of r² tends to 1/12, and J_k∼A s/U there.

## Signed weighted tail at a tangent total

Take D=sk, p>0. Applying the cell identity with f(U)=U^(−p) and summing all later cells gives
```
P_p(D)−N_p(D)=p(p+1)∫_D^∞ U^(−p−2) E(U) dU <0 .
```
The identity is exact, not just asymptotic. By the phase expansion, E(U)=−A s² r(U)^2/(2U)+O(U^(−2)). The squared nearest-count phase has mean 1/12. Replacing the exact phase by that periodic one costs only O(D^(−p−3)) in this integral: the rounding strips have per-cell length O(U^(−1)); the mean-zero part outside the strips has bounded primitive and can be integrated by parts. It follows that
```
P_p(D)−N_p(D)
 = − A s² p(p+1)/(24(p+2)) · D^(−p−2) + O_p(D^(−p−3)).
```
This explicitly supplies the first signed term where [the general 1/D phase correction](https://github.com/eliottcassidy2000/math/blob/fb09712c39ee079f38681b55d9080526adf9cc69/research/gilbreath-corner-ledgers-phase-resolved-tail.md) vanishes. Together with Euler's atomic coefficient it gives both smooth and absolute weighted coefficients at the tangent totals.

The [weighted branch comparison](https://github.com/eliottcassidy2000/math/blob/cf8e224c77d8822652688577e43978f81278b008/research/broadcast-three-read-nontree-sharp-parity-switch.md) likewise distinguishes comparing two measures after matching their shared baseline. [Phase-cost gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) separates moment cancellation from nonlinear readouts. [The signed prime-ending flow ledger](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) also keeps a signed balance without identifying its positive and negative supports. This is an identity of the Gaussian deficit atlas, not a prime estimate.
