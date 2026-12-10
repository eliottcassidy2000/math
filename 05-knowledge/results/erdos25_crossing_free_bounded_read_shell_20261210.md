# Crossing-free localized density for composite petals

This combines [Euler’s moving common-resolution cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1796918908201089) with the [bounded-read residual argument](erdos25_local_hub_filtration_activated_stopping_20261210.md). It removes the local chain hypothesis for an explicit class, including nonsummable composite petals with unbounded conflict-graph chromatic number.

Fix a finite hub prime set P. Let an activated residue rule of modulus hm require x ≥ hm, where h is P-smooth and m is coprime to P. Suppose there are at most B(m) rules of modulus hm for each h (duplicates may be deleted), where B is finite and B(m)=0 when m is absent. Assume:

1. For each fixed F>0, the sum of B(m)/m over X/(log X)^F < m ≤ X is o(1).
2. The distinct residual moduli m>1 split into finitely many classes, with each prime dividing at most D_c different moduli in class c.

Then the union has natural density equal to the Haar measure of the corresponding unactivated profinite union. No condition on which hub residues are prescribed or how their depth vectors cross is used. As usual, one can add arbitrary families of finite total reciprocal mass.

## Proof

The shell condition at F=1 gives a uniformly bounded bound on every sufficiently late dyadic shell, hence the total B(m)/m up to X is O(log X). Fix s=|P|. Let H_X be the product, over p in P, of the largest p-power at most (log X)^3. Then H_X ≤ (log X)^(3s). Removing rules with h not dividing H_X costs o(1) in normalized counting: summing reciprocals of those h gives O_P((log X)^−3) by geometric series, and an activated residue rule of modulus N contributes at most 2X/N. With Q_X=X/(log X)^(6s+4), also remove m>Q_X. Any rule with hm>X is inactive, and the normalized cost of the other removals is at most twice the total reciprocal mass, itself o(1) by the shell condition times the finite smooth sum ∑1/h.

On each cell modulo H_X deduplicate the residual residues modulo each m≤Q_X. Let w_m,X be the fraction of these residues and S_X their sum; both are functions of the profinite hub coordinate. They are eventually monotone as X increases and rise to the unrestricted w_m and S. A pure hub rule can be included in the initial finite approximation and wholly removed from the region of avoidance; alternatively its residual probability is 1 when matched, so no extra saturation argument is needed there.

For any selected union of hub cells and any subset of residual moduli, counting the surviving residues separately overestimates the activated union. It differs from the sum of their periodic Haar measures by at most H_X²∑_{m≤Q_X}B(m)/X when normalized by X: there are H_X cells, each with at most H_X candidate divisors of H_X, each supplying at most B(m) residues. Since ∑_{m≤Q_X}B(m)≤Q_X O(log X), this discrepancy is o(1).

Fix T. On S_X≤T, count all rules of m>K separately and then apply the discrepancy estimate. The bound converges to ∫_{S≤T}∑_{m>K}w_m by dominated convergence (the truncated integrand is bounded by T). This tends to zero as K grows. Rules with m≤K and arbitrary h have finite reciprocal mass, bounded by (∑_{m≤K}B(m)/m)(∑_h1/h); their tail outside any growing finite subfamily costs uniformly o(1).

On S_X>T, count the hub cells alone, outside an arbitrary fixed finite old union. Discrepancy is o(1), since H_X grows only polylogarithmically and the old union is periodic apart from finitely many integers. As the finite union tends to the full union, the resulting Haar overcount is at most μ(S>T and no rule matches). Conditional on the hub address, coordinate Hölder, one prime at a time, gives
```
Pr(no residual hit | hub) ≤ exp(−S / ∑_c D_c).
```
To see this, within each class bound the probability by the product of (1−w_m)^(1/D_c), then take the strongest class. If a hub-only rule matches the left side is zero. The overcount is at most exp(−T/∑D_c). Let the finite old union grow, then K, then T; finite lower approximations give the reverse inequality. This proves the result. It is a density statement, not a finite-sample rate.

## Two concrete regimes

For prime petals, B(q)≤log(q)/(log log q)^(1+ε) for all sufficiently large q satisfies the shell condition for every fixed ε>0. The elementary Chebyshev bound gives ∑_{X/(log X)^F<q≤X}1/q=O_F(log log X/log X) by partial summation; multiplying the maximal B(q) yields o(1). In particular the number of prescribed residues per hq may grow unboundedly. B(q)=1 recovers the original prime-petal theorem.

For a nonsummable composite example, take disjoint finite prime pools, in the nth pool label one prime by each edge of K_n and give a vertex the product of its incident primes. Multiply each vertex product by an additional private prime chosen so large that the resulting sequence m_k grows by m_(k+1)>m_k². Set B(m_k)=floor(m_k/k). A fixed logarithmic shell eventually contains at most one term, giving the shell condition; the sum of B(m_k)/m_k diverges. Every prime appears in at most two distinct residual moduli, yet the conflict graph contains arbitrarily large cliques. Prescribe any of the allowed residues at crossing hub shapes. Thus neither finite residual coloring, summability of composites, nor finite local hub width is necessary for this criterion.

This is a sufficient criterion for [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) and a multiple-residue variant, not a resolution of the general problem.
