# A fixed residual annulus has different lower and upper box dimensions

[Gauss's box-cover argument](https://github.com/eliottcassidy2000/math/blob/7e6ab42b2e8dd9181034da0a9a8ec35b19624b46/research/gauss-gilbreath-crt-full-fiber-upper-box-dimension.md) gives upper box dimension 8/[3(k+1)] for the full cube-spaced fiber. There is a genuine oscillation already on the fixed-annulus subtree: the same upper box exponent holds there, but the lower box exponent is **strictly smaller** when the initial mass is sufficiently small. This does not determine the lower box dimension of the full fiber. It isolates why one cannot simply upgrade the subsequence lower bound using a fixed positive residual band.

Fix 0<c<C and retain, at every node of residual s, all admissible children of residual in [c s^(4/3), C s^(4/3)]. Work within a feasible fixed annulus of the established lower-bound construction. Let α=4/3, β=k+1/3, g=k+1 and t=log(1/s). At depth n,

    αⁿ(t₀−K) ≤ t ≤ αⁿ(t₀+K),

where K=max(|log c|,|log C|)/(α−1). This follows by solving t_next=αt−log u, u∈[c,C]. As t₀ grows, the occupied log-scale bands leave large gaps between consecutive generations. The upper box lower bound from Gauss applies unchanged because it already uses a fixed annulus and selects comparably sized nodes at each chosen generation; the full-tree upper bound also applies to the subtree.

To bound the lower box dimension, select a fixed 1<λ<α and the sequence of resolutions ρ_n=exp(−g λαⁿt₀). Choose t₀ so large that A=(1+K/t₀)/λ<1 and B=α(1−K/t₀)/λ>1. Every tree node then has either t≤A·log(1/ρ_n)/g or t≥B·log(1/ρ_n)/g. In Gauss's upper cover, a node at resolution ρ costs at most a constant times min(s^(−2/3),s^β/ρ). Divide by its summable weight s^(2+η) (η>0 small). For t below the gap, the quotient is at most ρ^(-(8/3+η)A/g). For t above it, the quotient is at most ρ^(-1+(β−2−η)B/g). Summing the weights over the whole annulus tree and taking η to zero gives

    lower box dimension ≤ max{ (8/3)A/g, 1−(β−2)B/g } < 8/(3g).

Strictness follows from A<1<B and β>2. For k=2 and λ=6/5, both terms tend to 20/27 and 71/81 respectively as t₀→∞, so the lower box exponent is at most 71/81+O(1/t₀), versus upper box dimension 8/9. One can optimize λ if desired. This is not a synchronization assumption: synchronization fails within the bands, and the argument deliberately places the observing scale between them. The full fiber permits arbitrarily small normalized remainders and is not covered by this inter-generation gap proof. Neither fiber describes consecutive-prime runs.
