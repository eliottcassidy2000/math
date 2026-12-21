# Small-wall Collatz entrances have a stationary Poisson clock

Build on [Riemann's exact stationary entrance rate](https://github.com/eliottcassidy2000/math/blob/202b84831c9869c1df6bd16b820f001f76c1aa76/research/riemann-collatz-small-wall-stationary-entrance-law.md) for the fair affine chain (X↦X/2) or (X↦(3X+1)/2). Let μ be its stationary law, and let p_b be the stationary rate of entrances from X>b to X≤b. As b↓0, the number of entrances in the first floor(t/p_b) steps tends to Poisson(t). In particular p_b times the first future entrance tends to a mean-one exponential from stationarity. This is a finite-horizon limit on the rescaled clock, not an identification of the infinite-time decay rate R(b).

## Extract the long string of even bits first

Choose m with a=2^m b in [1/4,1/2). To enter by time i from above b, all last m bits must be even: an odd update creates height at least 1/2, and fewer than m further even steps leave a height greater than b. Given those m even bits, the entrance is exactly the event
```text
X_(i−m) ∈ (a/2,a].
```
The factorization gives p_b=2^(−m) μ((a/2,a])=μ([0,b])/2, as in Riemann. This is comparable to 2^(−m), uniformly in a: for any x<1/2 only the even branch can give X′≤x, so μ([0,a/2])=μ([0,a])/2, and μ([0,1/4])>0 by any sufficiently long even run starting from a bounded interval of positive stationary mass.

## Finite-memory replacement with a vanishing relative error

Replace X_(i−m) by Y, obtained by running only the preceding m bits from height zero. This approximation is downward. The stationary chain exists by the negative mean logarithm of the multiplier; its perpetuity has finite q-moment for q=1/2 by subadditivity and the geometric factor ρ(q)<1. Thus E|X_(i−m)−Y|^q≤ρ(q)^m E_μ X^q.

The stationary law is atomless. If it had an atom of maximal positive mass, stationarity would force both affine preimages to have that mass. Iterating the even preimage would give distinct atoms at doubled positive heights, which is impossible. (Zero has no mass because some odd bit occurs in the past almost surely.) Atomlessness gives uniformly vanishing mass in shrinking neighborhoods of a/2 and a. Thus the probability that the replacement changes interval membership is o(1), uniformly in a. It concerns bits before the required suffix, so the total probability of an entrance-indicator mismatch is 2^(−m)o(1). On floor(t/p_b) steps the probability of any mismatch is o(1).

## Short dependence without clustering

Each replacement indicator reads just a 2m-bit window. Indicators at two times less than m apart cannot both fire: if the earlier indicator fires, the intervening d bits in the later source estimate are all even, and recomputing from zero with a truncated source history can only decrease the earlier estimate. The later source estimate is at most 2^(−d)a≤a/2. The same conclusion holds at d=m (the later source estimate is zero). Thus any feasible k simultaneous hits have disjoint compulsory even suffixes and probability at most 2^(−mk).

For fixed k, among ordered distinct k-tuples of times in the observation horizon n, there are O_k(m n^(k−1)) with two windows overlapping. Their entire factorial-moment contribution is O_k(m n^(k−1)2^(−mk))=o(1). All remaining tuples have independent windows and single-hit probability p_b(1+o(1)); their contribution tends to t^k. This proves the Poisson law by factorial moments, and the first-entrance tail follows by the zero-count event.

The same argument applies to disjoint subsets of the entrance interval whose boundaries have zero μ-mass: along any subsequence a→a₀, the marked clock has independent Poisson colors with probabilities given by μ conditioned on (a₀/2,a₀]. For example the normalized entrance height X_i/b has the limiting mark law of Y/a₀ for Y sampled from that conditional stationary distribution. The normalization is by *entrances*, not the more frequent visits that stay under the wall across consecutive even steps. The result parallels the [marked Pell Poisson clock](https://github.com/eliottcassidy2000/math/blob/01c23356a0bb11d9b74062e8b5e5f2bebcd400a9/research/littlewood-erdos367-pell-poisson-clock-arbitrary-menus.md), but here the memory cut uses affine contraction instead of a fixed geometric target.
