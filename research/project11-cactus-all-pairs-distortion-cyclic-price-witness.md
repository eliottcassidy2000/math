# Cyclic price schedules break the two-read cactus constant under global distortion

In the [weighted cactus selector model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4d95d98998b6d41925775ae78ec55e90b875724f/research/hadamard-project11-cactus-arbitrary-price-coupling.md), require a single bound K≥1 on **every** pair of active levels on each cycle:

    max_(e,f) w_(i,e) w_(j,f) / [w_(j,e) w_(i,f)] ≤ K.

This differs from [per-step bounded drift](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ed5f80d0b5a89f8d650942136135840a35d3571e/research/hadamard-project11-sharp-cactus-bounded-price-drift.md), where the accumulated distortion can grow with depth. Here it stays bounded between arbitrarily distant levels. Let m be the smaller of the active-level count and the number of edges on the cycle.

A single m-edge cycle (or a triangle with a duplicate edge price schedule when m=2) admits the exact ratio

    (1/m) ∑_(r=0)^(m−1) K^(r/m) = (K−1)/(m(K^(1/m)−1)).

For K>1 this is strictly increasing in m, since (exp(t)−1)/t increases in t>0. Thus the [sharp two-read constant (1+sqrt K)/2](https://github.com/eliottcassidy2000/math/blob/6d63a9c931a3322c801f6c3ab5a255ee74e08433/research/gauss-project11-cactus-bounded-price-distortion.md) does not hold at greater depth even under the global cross-ratio constraint. The ratios approach (K−1)/log K. Conversely every such cycle has ratio at most `1+(K−1)(1−1/m)/2`; the class-weighted upper bound below can be sharper. The two bounds do not claim to determine the all-depth optimum.

## Lower bound: a clock of cheap cuts

Take a cycle whose gain is nonzero in the first read, so all m reads are active. Index the levels and edges by 0,…,m−1, and put

    w_(i,e) = K^[((e−i) mod m)/m].

Every row has minimum 1 and every column the same total, giving the claimed ratio by the [cactus cost formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4d95d98998b6d41925775ae78ec55e90b875724f/research/hadamard-project11-cactus-arbitrary-price-coupling.md). The row log-price differences divided by log K have just two values, differing by one: translation around the finite clock can cross the cut once or not at all. Thus every pair of levels meets the same global cross-ratio K. Extra rows, if required, can be duplicated with their total weights split; extra edges can use duplicate price columns. At K=1 interpret the ratio by continuity.

## Upper bound: sample a cheapest edge, keeping its class

For active level i choose a cheapest edge e_i, put a_i=w_(i,e_i), A=∑a_i and α_i=a_i/A. Pick a common repair edge at random, taking e_i with probability α_i. Write t_(j,i)=w_(j,e_i)/a_j. The expected ratio is ∑_(i,j) α_i α_j t_(j,i). Both t_(i,j),t_(j,i)≥1 and their product is ≤K from the two row minima. Therefore t_(i,j)+t_(j,i)≤K+1 by (t_(i,j)−1)(t_(j,i)−1)≥0. If the two named cheapest edges coincide, both ratios are exactly 1. Pair the ordered terms; with μ_e=∑_(i:e_i=e)α_i this gives

    common/separate ≤ 1 + (K−1)(1−∑_e μ_e²)/2.

At most m classes occur, so ∑μ_e²≥1/m. On a cactus apply this cycle by cycle: bridges have no cost and the overall factor is a weighted average of cycle factors. This is a [common-cut versus cost comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) in the selector model, not an assertion of integral descent.
