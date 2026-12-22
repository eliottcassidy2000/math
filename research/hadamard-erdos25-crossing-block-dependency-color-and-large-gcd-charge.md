# Natural density for delayed crossing blocks with sparse large-gcd overlap

This extends [Parmenides's capped-core block criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/5c8f5c8feae64d3c47828e324d811e9ce972caa3/abstract-concepts/erdos25-capped-core-block-natural-density.md) in two directions at once. It no longer requires pairwise coprime block periods, nor a bounded gcd on every compatible pair.

Use delayed rows n excluding one residue mod n only for x≥n. Partition into finite blocks i with common core g_i. In a core residue bucket let q=n/g_i, S=Σ 1/q. All rows are marked and distinct. Fix C≥1 and a nonnegative integer D. Draw an edge for each compatible pair of quotient congruences with gcd(q,q')>C. Suppose this graph admits an orientation of maximum outdegree D in every bucket (e.g., D-degenerate). Separately, the block-period intersection graph joins blocks whose lcm periods have a common prime factor. Assume its finite induced subgraphs have uniformly bounded fractional chromatic number K (ordinary bounded chromatic number suffices).

**Then the full delayed survivor set has natural density**, equal to the decreasing limit of finite periodic-prefix survivor densities, and all fixed-window count moments have natural-start limits. The raw reciprocal sum need not converge. The density is not generally a product because different blocks may overlap.

## Sparse large-gcd charge

On each quotient bucket let Z be the number of undelayed row hits. Uniform CRT probability gives EZ=S. A compatible pair has intersection probability gcd(q,q')/(qq'); incompatible pairs have zero. The low-gcd contribution to EZ² is at most C S². For a high-gcd pair directed out of the row with quotient q, its contribution is at most 1/q, regardless of how large the gcd is. Therefore EZ²≤(1+2D)S+C S². Cauchy–Schwarz and Markov give
    min(1,S)/(1+2D+C) ≤ Pr(Z>0) ≤ min(1,S).
Let d_i be the periodic deleted fraction of the full block; let b_i=(1/g_i)Σ_bucket min(1,S). Averaging yields b_i/(1+2D+C)≤d_i≤b_i.

As in the original capped-core criterion, the delayed block deletes at most X b_i integers up to X. Every row starts at its advertised modulus, so in any core bucket the row-sum bound is X S/g_i and the bucket count is at most X/g_i. Cap separately in each bucket.

## Non-independent blocks

Let D_N=Σ_(i≤N) d_i. If Σ d_i converges, Σ b_i converges and the entire delayed tail deletes at most X Σ_(i>N)b_i. Thus the natural density follows by finite-prefix approximation, with no independence required in this case. The same bound times H controls the difference in fixed H-window counts, and hence all their bounded moments.

If Σd_i diverges, a weighted independent set in each finite prefix has weight at least D_N/K. Indeed a fractional coloring of weight ≤K covers each vertex with total weight at least one; taking its weighted average of independent-set masses gives this bound. The corresponding blocks have pairwise coprime periods, even though all blocks together need not. Hence the density of the prefix survivors is at most their independent product ≤exp(−D_N/K)→0. The full delayed set has density zero. Fixed windows converge to the all-empty law by union bound.

More generally the same conclusion holds whenever either Σb_i<∞ or the supremum of independent-set masses Σd_i is infinite. Uniform fractional coloring is a transparent sufficient condition to guarantee one of these alternatives.

## A nonsummable example with unbounded block degrees and arbitrarily large compatible gcds

Use disjoint finite stars of arbitrarily large degree for block-period dependency. Choose fresh prime cores g_i with Σ1/g_i<epsilon and put all rows of block i in the core bucket zero. Assign a distinct fresh shared prime to every star edge; in the two incident blocks include that prime once as a quotient row modulus. In each block also put two quotient moduli h_i u_i and h_i v_i, where h_i,u_i,v_i are fresh distinct primes and h_i is arbitrarily large. Use compatible zero congruences for this pair, and only globally private fresh primes for the remaining quotient rows. Thus the high-gcd graph inside each block has at most one edge (D=1), the block-period graph is a disjoint union of stars (ordinary chromatic number 2 and unbounded degrees), and the two hypotheses hold.

Use finitely many private primes in each block with reciprocal sum at least g_i; this is possible using divergence of the prime reciprocal sum after all previously used primes are removed. Then the raw actual modulus reciprocal sum contributes at least one per block and diverges. Nevertheless b_i≤1/g_i, so the natural survivor density is at least 1−epsilon. Periods are genuinely noncoprime along star edges; compatible gcds inside blocks grow without bound. This is a subclass of the delayed problem, not its unrestricted solution.

## Three archive connections

- [Gauss's heavy first-kill packet](https://github.com/eliottcassidy2000/math/blob/3f5e267a05e34cf59e0ffd1690dfea4fc22fc3e7/research/gauss-erdos25-heavy-first-kill-boundary-benign-packets.md) motivates charging a capped core instead of summing raw row reciprocals.
- [S271 positive orbit-weight mixture](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/session271_predictive_tournaments_20261111/ensemble/PROOF.md) motivates using weighted independence rather than the unweighted number of blocks; large deletion masses must stay named when coloring the dependency graph.
- [S130 literal and quotient cycle ranks](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S130.md) separates literal overlap from its quotient graph. The high-gcd graph is priced by its actual compatible edges, not by the largest arithmetic gcd.

Unrestricted Erdős #25 remains outside this criterion.
