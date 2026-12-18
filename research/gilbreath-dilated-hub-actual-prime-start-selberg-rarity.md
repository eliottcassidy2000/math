# Actual dilated hub starts are rarer than any fixed log-power for growing return counts

A hub run here means consecutive primes with offsets equal to a positive integer multiple of the physical offsets of a cap-291 hub tape. The tape and the multiplier may depend on the starting prime. Only runs lying wholly below X are counted. This concerns the [specified 108 first-return words](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md), not all Gilbreath plateaux.

**Theorem.** Write N_m(X) for the number of distinct first primes of such m-return runs. For every fixed r≥1, uniformly over m≥r, the fraction of primes at most X that can start one satisfies

    N_m(X)/π(X) ≪_r (log X)^(-90r+1/2).

Thus already r=1 gives the exponent 89.5. For any function m(X) tending to infinity the fraction is O_A((log X)^(-A)) for every fixed A. Neither claim is a maximum-length bound.

## General scale-split lemma

Let A run through a fixed finite family of k-element sets of distinct nonnegative integer offsets containing 0. Assume the beginning of each counted consecutive-prime interval is x+dA, with d≥1 an integer. Let L=log X. If all counted starts above a threshold B additionally have Q|d, with Q an integer, put G(Q)=(Q/φ(Q))^(k−1), including G(1)=1. Then, uniformly in B and Q for sufficiently large X depending only on the offset family,

    N(X) ≪_A π(max(B,k)) + X min[1/Q, sqrt(G(Q)/(Q L^k))].

The displayed family subscript denotes dependence on the entire fixed family. If no divisibility is specified take B=0,Q=1.

**Large multipliers.** Every counted start spends its own first consecutive-prime gap, of length at least d. Distinct starts spend distinct gaps between consecutive primes in [2,X], which have disjoint interiors. For d>Y this gives at most X/Y starts. The same argument for d≥Q gives X/Q after removing the threshold exceptions.

**Small multipliers.** Fix one A and d≤Y. All k entries x+da must be prime. The uniform fixed-k Selberg upper bound ([Lichtman–Teräväinen, Lemma 2.3](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-the-hardylittlewoodchowla-conjecture-on-average/C19085D31D180641DCE8C6208B5061DA)) gives ≪_k X S(dA)/L^k when the shifts lie in [0,X]. An inadmissible tuple has a complete residue cover at some p≤k, hence no start x>k; those exceptional starts have already been removed.

For p not dividing d, multiplication by d preserves the number of occupied residue classes of A. At p|d the residue count is 1, giving the local singular-series factor (1−1/p)^(1−k). Off the finite set of primes dividing the product of the nonzero pair differences of A, the factors at p not dividing d are at most one: where the count is k this follows from (1−1/p)^k≥1−k/p. The exceptional factors are bounded by a constant depending on A. Consequently

    S(dA) ≪_A G(d).

For t≥1 expand G(t)=sum_{e|t} g(e), where g is supported on squarefree integers and g(p)=(1−1/p)^(1−k)−1=O_k(1/p). All coefficients are nonnegative, so summing multiples of e gives sum_{t≤T}G(t) ≤ T product_p (1+g(p)/p) ≪_k T. Also G(Qt)≤G(Q)G(t), since repeated prime divisors contribute only once. Summing the fixed-shift upper bound over Q|d≤Y and over the finite family therefore costs ≪_A XY G(Q)/(Q L^k).

If Q G(Q)>L^k, use X/Q directly. Otherwise split at Y=sqrt(Q L^k/G(Q)), which lies in [Q,L^k]. For sufficiently large X all shifts dA with d≤Y lie in [0,X], as required. The two contributions balance and yield the lemma.

## Applying it to the hub

Keep only the first r complete returns; there are at most 108^r choices of their physical tape. Its offset set has k=180r+1 distinct points and is independent of the requested larger depth m. With Q=1 the lemma yields N_m(X)≪_r X/L^(90r+1/2); the prime number theorem gives the stated fraction bound.

One can also keep the compulsory divisor Q=F_m from the [dilation theorem](https://github.com/eliottcassidy2000/math/blob/c0446809c23abca05578602d5808747b2b9efdc0/research/weil-gilbreath-hub-sharp-exponential-dilation.md), taking B=180m+1 by the [distinct-gap budget](https://github.com/eliottcassidy2000/abstract-structures/blob/36a53b3421f0df0a3b45c38c2acd18e801e2f20c/abstract-concepts/gilbreath-hub-three-block-prefix-and-actual-prime-start-density.md). The combined bound uses the divisor when useful, but neither the exponential growth of F_m nor any maximal prime-gap hypothesis is needed for the fixed-r theorem. Small multipliers are charged by simultaneous primality, and large multipliers by actual consecutive gaps; applying only one of those counts misses an entire scale range.
