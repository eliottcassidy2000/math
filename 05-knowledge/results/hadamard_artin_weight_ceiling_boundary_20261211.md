# The upper-ceiling boundary layer

The [prime-address formula](https://github.com/eliottcassidy2000/math/commit/804357f31998d21e89db126af625b767b2e37fd7) has a wider uniform statement than its first application: −log Pr(B_α≥S_α(z))~2z whenever z→∞, z=o(log log X), and α ranges over any fixed compact interval in (0,∞). It is not necessary to impose |α−1|log z=O(1). In the prime-address proof, choose A so that 2 A^(−α)≤ε for every α in the compact interval, with ε<min(α)/4. Choose Rankin ν<min(α)/4. The far products then cost O(z^(ε+ν) log z) with ε+ν<1 (take both small); and t[S_α(Az)−S_α(z)]=O(z) uniformly by the PNT. All remaining comparisons in that proof use only z=o(log log X).

For α>1 let A_α=S_α(∞). For any positive deficit δ=A_α−u define the real address

    z = ((α−1)δ)^(−1/(α−1)).

Whenever α stays in such a compact interval, α>1, and z satisfies the moving regime, the same law holds at the exact threshold u:

    −log Pr(B_α(p)≥u) ~ 2z.

The address is precise even as α→1 from above. The point is not just a relative estimate for the remaining weight: for θ_odd(x)=x+O(x exp(−c√log x)), partial summation on [z,∞) gives

    A_α−S_α(z) = z^(1−α)/(α−1) + o(z^(1−α))

uniformly as α→1 from above (or in the compact range). The remainder after integration by parts is bounded by z^(1−α) times a constant multiple of the tail integral of exp(−c√v) for v≥log z. The change from z to (1±η)z is comparable to z^(1−α) for fixed η>0. Thus the error is smaller than the change incurred by a fixed multiplicative shift, and a two-sided sandwich proves the exact-address assertion. At δ≤0 the event is impossible because any one prime has finitely many failed gates.

In particular set α=1+1/u+d/u² with fixed real d. Write c=−log C=−1.679155… . The ceiling is u+(c−d)+o(1). For d>c the event is eventually impossible, whereas for d<c it is possible in the moving regime and the exact address above has

    log z = u log u − u log(c−d) + o(u).

Thus the boundary layer is not merely the exponential law with an altered constant: it can require a prime forcing scale of order exp(u log u+O(u)). The point d=c is controlled by the exact deficit, not by the first constant-order expansion.
