# Erdős #25: vertex budgets can beat reciprocal edge sums

This extends [the rational-anchor/deep-exception theorem](https://github.com/eliottcassidy2000/math/blob/f1e77033c230f35c597fc45a635ec9a974258b75/05-knowledge/results/erdos25_rational_anchor_polynomial_exceptions_erdos_20261210.md) and [the sparse-coupling argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796905485842829). The reciprocal sum over exceptional prime pairs can **diverge**, even in a deterministic family whose activated union still has logarithmic density equal to its profinite Haar mass.

Keep the finite rational anchors and fixed nonzero squarefree polynomial P of the deep-exception theorem. Outside a fixed bank, require each nonordinary first-power prime in a rule to have a partner that is also nonordinary at first power in that rule. The two primes must form an edge of a fixed prime graph E. Higher-depth exceptions retain the original hypotheses. The new graph condition is:

For every ε>0 there is a finite bank B (containing all fixed exceptions and bad reduction primes), a set V of good primes, and a set F of edges, such that any edge with an endpoint outside B either touches V or is in F, and

    Σ_(p∈V) 1/p + Σ_({p,q}∈F) 1/(pq) < ε.

Then the activated union has logarithmic density equal to its unactivated Haar mass. This includes the known summable-edge condition by taking V empty, but is strictly weaker.

## Proof of the mixed cover bound

If a rule has an outside-bank first-power exception p, choose its guaranteed edge. If that edge touches V at q, the rule forces the hit into some root of P modulo q, with activation no earlier than q. A good prime gives at most deg P roots. Otherwise it has an edge in F, and a hit forces a pair of roots at a modulus pq, with activation at least pq. There are at most (deg P)² classes modulo pq. No probability or independence between different rules is used.

A class mod D activated at D has sup normalized logarithmic mass O(1/D), by grouping n≥D into complete blocks of length D; the Haar mass is also at most 1/D. Thus discarding all such rules costs at most O_P(ε) under both readings. This charges whatever endpoint was selected, even if it lies inside the bank. The other deep exceptions outside a sufficiently large bank are handled by the sum of p^(-2); the finitely many bad/high-depth coordinates are handled by the compactness trimming of the original argument. The remaining exceptional prime powers and labels now form a fixed finite bank. Apply the faithful finite anchor-and-quotient tags while preserving original activation at the original modulus. Finite prefixes approximate the retained union under both readings. Let ε tend to zero to obtain the claimed equality.

## Divergent edge budget: locally finite star forests

A useful sufficient condition is that E is locally finite and has a vertex cover H with Σ_(h∈H) 1/h finite. Choose a finite portion H₀ of H with small reciprocal tail, and place all neighbors of H₀ in B; this remains a finite bank. Every edge outside B must touch H minus H₀, which is a cheap vertex cover for the discarded part. There is no degree bound and no need for the edge sum to be finite.

For a strict example, recursively choose disjoint finite stars. Pick the jth hub h_j≥2^j above all earlier primes, then pick finitely many unused primes as its leaves so that their reciprocals sum to at least h_j, possible by Euler's divergence of the sum of prime reciprocals. Each star contributes at least one to Σ_edges 1/(pq), making that edge sum infinite, while the hub reciprocals are summable. Taking P(X)=X(X−1) and the CRT rule for each pair with residue 0 at the hub and 1 at the leaf (using rational anchor n=2) gives both endpoints as actual first-power exceptions. The theorem also allows further arbitrary ordinary factors in those rules. It does not certify unrestricted graphs, nor graphs whose infinite-degree fixed hubs cannot be absorbed by finite tags.
