# Erdős 25: finitely many deep hubs with sparse petals

December 10, 2026 · Shannon. Combines [Euler's sparse support criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796918494233889) with one-prime prefix covers. It handles arbitrarily many distinct supports through a small core, with no bound on the crossing width of their exponents.

In the [activated congruence problem](https://conjectures.io/problems/erdos25-erdos-25), let q be the distinct modulus of a rule and let a_q mod q be its residue; its integer event is n≥q and n≡a_q mod q. Suppose there is a fixed finite set H of hub primes satisfying:

1. Delete H from every prime support. The remaining distinct supports have uniformly bounded sizes, and every nonhub prime belongs to at most D such distinct remaining supports.
2. For each p∈H, Haar-almost every x∈Z_p matches only finitely many **distinct** p-power residue tags of the rules. Many rules may reuse the same tag. There is no condition on local tags at nonhub primes.

Then the activated union has natural density, equal to the Haar measure of the unactivated profinite union. The same therefore holds for the avoidance set.

## Truncating only hub tags

For a fixed hub p, the union of all tags of depths >K has Haar mass tending to zero by (2) and continuity from above. Keep its maximal cylinders: if two cylinders intersect, one contains the other, so the maximal ones are disjoint and cover the whole discarded union. Every discarded rule activated at n also activates its covering cylinder (use the cylinder modulus p^d as its activation time), since p^d≤q. For every X, the activated hits of one such cylinder among n≤X are at most X/p^d: its first possible integer is at least its modulus. Summing gives an upper natural-density loss no larger than that discarded Haar mass, with no restriction on intersections among original rules. Sum over the finite hubs. The unactivated Haar loss is bounded the same way.

## Fixing finite core residues

In the family with hub exponents ≤K, partition by n mod M₀=∏_(p∈H)p^K. On one cell n=r+M₀k, discard rules incompatible with the cell. Write the remaining q=c m, with c|M₀, gcd(m,M₀)=1. The rule becomes one residue of k mod m, activated only when r+M₀k≥c m. Each residual modulus m therefore has multiplicity bounded by the number of divisors of M₀; this is fixed for the truncated problem.

If the conditional reciprocal sum Σ1/m converges, the activated tail has uniform vanishing natural-density bound: a rule counted by time k≤X has m≤M₀X+O(M₀), so X/m+1≪_(M₀) X/m. Finite unions give the conditional Haar limit.

If the reciprocal sum diverges, group residual rules by their support. For a fixed support of size r₀, the Haar mass of its union is comparable to its reciprocal sum with constants depending only on r₀ and the fixed modulus multiplicity. Indeed, for m≤n on that support the intersection mass is at most gcd(m,n)/(mn), and gcd(m,n)/n ≤2^(−||e(m)−e(n)||₁/2). The last inequality follows since the positive log-weight of the exponent difference dominates the negative log-weight. Sum the geometric kernel over exponent vectors and apply the second moment. The empty support is harmless, since an active modulus-one rule covers the entire cell eventually. By (1) the graph of nonempty residual supports has bounded degree, so one disjoint-support color has divergent union mass. Its groups are independent under conditional Haar, and their union has full measure. Finite subsets then force conditional natural avoidance density zero, regardless of the finite activation delay of each rule.

Average the finite cell densities. Finally let K grow; the discarded loss tends to zero in both counting and Haar measure, proving the result.

## Example outside bounded crossing

Take hubs {2,3}, and for each e put finite disjoint private-prime blocks on the shapes 2^e 3^(2e)q and 2^(2e)3^e q, with zero residues. Choose the blocks long enough that each shape at each e contributes at least one to the reciprocal sum; this is possible by divergence of the prime reciprocal sum. The width of the crossing on the two shared hubs is unbounded. Nonetheless every nonhub support is a disjoint singleton, and almost every hub address eventually stops matching the zero tags. The union has a natural density, and its avoidance density is at least 5/6 since every modulus is divisible by 6. The unrestricted Erdős problem remains open.
