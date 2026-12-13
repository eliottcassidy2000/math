# Adaptivity for the A203069 collars has a sharp-order vanishing gain

Let F(k) and V(k) be the maximum probabilities of certifying both named collars with k fixed and k adaptive prime probes, respectively, in the independent [tuple-conditioned CRT model](https://github.com/eliottcassidy2000/math/commit/7d37e28afe555d8930c6b52dc89a056b224d9d94). A probe costs one regardless of prime size. The [exact adaptive solver](https://github.com/eliottcassidy2000/math/commit/7fd5fd64c2732f0b75ff21ce527349c9d56c4812) gives visible gains at small budgets. At large budgets the gain is positive but much smaller:
[
 V(k)-F(k)=\Theta\bigl(1/[k(\log k)^2]\bigr).
]
Both have the same leading failure probability of order 1/log k. None of these probabilities is a frequency statement for actual prime tuples.

## A three-probe budget sandwich

The only left-only probes are 17,23; the only right-only probe is 13. All two-type probes are 11,19 and the primes from 29 onward. Weil's online matching and thinning reduction retains at most the k strongest probes of each type. Here their union comprises only k+3 primes, so probing the entire union nonadaptively dominates any adaptive k-query policy:
[
                              F(k)\le V(k)\le F(k+3).
]
This resource bound uses the labeled certificates. It does not need an optimal order for the all-miss branch.

For large k every optimal fixed menu contains the three one-type primes and then the first k−3 two-type primes. To see this, within each type use dominators as in the fixed menu theorem. If one one-type prime is missing, remove the weakest used two-type prime and call the remaining menu R. It contains an initial two-type segment of length at least k−4. Let A,B,J be the probabilities that R misses the left site, the right site, or both. The common two-type portion has A,B comparable to 1/log k by Mertens; J is of order 1/log² k. The finitely many optional single-type factors change neither order, uniformly. Replacing the omitted two-type choice of per-label probability r=O(1/(k log k)) by a missing left-only of probability c>0 changes success by c(A−J)−r(A+B−2J), which is strictly positive for large k. The right-only case uses B−J instead. This rules out all three omissions.

For that eventual optimal fixed menu, write its exact miss probabilities A_k,B_k,J_k. Put α=lim A_k log k and β=lim B_k log k; both exist and are positive by the [convergent local products](https://github.com/eliottcassidy2000/math/commit/611209bf6c632befe0d53fc07d65486d84290b3e), or directly by factoring Mertens' product out of ∏(1−1/n_q). Here the kth two-type prime q_k satisfies q_k~k log k. In the sandwich above, extending the fixed menu from k to k+3 multiplies each marginal miss factor by the next three one-label misses, and multiplies the joint miss probability by their two-label misses. Since J_k=O(1/log² k), the joint correction is smaller by one logarithm, and
[
 F(k+3)-F(k)\sim \frac{3(\alpha+\beta)}{k(\log k)^2}.
]

## A one-step adaptive gain of this order

Take the eventual optimal fixed menu, and query 11 before anything else. When it yields no hit, keep the menu. When it certifies the left, skip the two now useless left-only probes and add the next two two-type primes; when it certifies the right, skip the now useless right-only prime and add the next two-type prime. The one-hit branch uses the name of the certificate, not just the fact of a hit. At 11 each labeled hit has probability 1/3, while each marginal miss probability is 2/3. Consequently the exact increase over F(k) is
[
 \frac{B_k}{2}\left[1-\left(1-\frac1{n_{q_{k-2}}}\right)\left(1-\frac1{n_{q_{k-1}}}\right)\right]
 +\frac{A_k}{2n_{q_{k-2}}},
]
where q_j denotes the jth two-type prime. The omitted single-type probes have zero chance of completing the missing collar, so no decrease is omitted from this computation. Because n_q=q−11 for these large primes, the displayed improvement is asymptotic to (β+α/2)/(k(log k)^2). In particular
[
 \beta+\alpha/2\le \liminf k(\log k)^2(V(k)-F(k))
 \le \limsup k(\log k)^2(V(k)-F(k))\le 3(\alpha+\beta).
]
The precise leading constant for the fully adaptive gain is not determined here. The result does show that its asymptotic order cannot be inferred by comparing the two- or three-read percentages. It also does not price the bit cost of a prime probe.

## Addendum: the eventual fixed menu starts exactly at seven

A concurrent [independent asymptotic proof](https://github.com/eliottcassidy2000/math/commit/25066d14361558f24e1236125e4c6d53cb458d45) sharpens the liminf constant above to α+2β by waiting to query the single-type primes after the common two-type prefix. In the other direction, the fixed-menu threshold need not be asymptotic:

**At every budget k≥7, the unique optimum fixed menu uses all of 13,17,23 and the strongest k−3 two-type probes.** Seven is the first budget with this property; the exact earlier optima appear in the fixed-menu theorem.

Proof: by dominance it suffices to compare the six prefix menus. A challenger drops j>0 single-type choices and replaces them by the next j two-type probes. Both menus share their first k−3 two-type primes. Let P and R be the single- and double-miss products from this common prefix, so 0<R/P≤1 decreases with k. Let u,v be the left and right one-sided miss factors for the challenger, and U,V their counterparts for the full one-sided menu. Let t and w be the marginal and joint miss products of the j extra two-type probes. The full menu's advantage over this challenger, divided by P, is
[
 (u+v)t-(U+V) -(R/P)(uv\,w-UV).
]
At k=7 the full menu has success 62527/181440. The exact advantages over challengers with (number of left-only primes, number of right-only primes) equal to (0,0),(0,1),(1,0),(1,1),(2,0) respectively are 9481789/75479040, 2868293/70761600, 2367587/23587200, 14099/2358720, and 463349/4717440. Also uv·w≥UV=11/21 in each case: the corresponding values at k=7 are 21/26, 112/195, 48/65, 48/91, 66/91. These numbers follow by the same three products as in the fixed-menu theorem.

As k increases by one, the sliding segment of j additional probes drops its strongest member and takes one weaker member, so t and w both increase, with Δw≤2Δt (expand the one replaced factor; the other joint-miss factors are no larger than the corresponding single-miss factors). Thus
[
 (u+v)\,\Delta t\ge uv\,\Delta w
]
since u,v≤1. The decrease of R/P and nonnegativity of uv·w−UV ensure the whole displayed advantage divided by P is nondecreasing. It was strictly positive at seven, so no challenger can tie or overtake at any later budget.
