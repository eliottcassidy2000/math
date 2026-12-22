# The top-parity carrier trade has a sharp n-prime CRT realization

Extends [the arbitrary-order quenched alias](https://github.com/eliottcassidy2000/math/blob/82d641c4c3d0ec893097276c3703f82c12887847/research/littlewood-erdos25-quenched-parity-union-moment-alias-tv.md) toward actual congruence-cylinder geometry in [Chojecki's truncated sieve formulation](https://www.ulam.ai/research/erdos25.pdf). The original hit banks are now actual finite distinct-modulus congruences on a common clopen carrier. The delayed escape variable d=1 is still synthetic, so this does not construct an arithmetic #25 counterexample.

## n primes suffice

Choose distinct primes p_1,...,p_n and L=∏p_i. For each i let the clopen region E_i have residue 0 at every p_j with j≠i and one of k nonzero residues at p_i, where 1≤k≤min_i(p_i−1). Then E_i are disjoint, each Haar mass k/L. The union E has mass nk/L, and conditional Haar is uniform across the n labels.

For every nonempty T⊆[n] use the modulus q_T=∏_(i∉T)p_i and residue zero. Its cylinder meets E_i exactly when i∈T, and then contains all E_i. All q_T are pairwise distinct by unique factorization. Use nonempty even T in one bank, odd T in the other. This realizes the top parity trade from the earlier note with only n distinct prime factors, despite 2^(n−1) or 2^(n−1)−1 named modulus marks.

If modulus 1 is unwanted, make p_1's chart a p_1²-coordinate rather than p_1: all points are 0 mod p_1, and the exceptional E_1 has a nonzero multiple of p_1 mod p_1². Every proper T uses p_1² if 1∉T, and the other p_j as before. Replace q_[n]=1 by p_1, which is common on E and distinct from every proper-T modulus. The full subset belongs to just one parity bank; no modulus-1 rule is required. Chart mass becomes nk/(p_1L).

The same mixed-moment alias and TV formula hold on conditional Haar for this finite original-survivor bank. This does not show that a joint **empirical harmonic limit** can carry the arbitrary escape variable on the chart. Finite prefixes themselves have no delayed escape.

## n primes necessary (n≥3)

Consider any collection of n nonempty named points or regions with the co-singleton incidence pattern for every omitted i, realized by arbitrary (not necessarily squarefree) modulus q_i and residue a_i. Choose one point x_i in each region. Then x_j≡a_i mod q_i for all j≠i, and x_i is not congruent. Pick a prime power p_i^{e_i}|q_i that witnesses the latter inequality.

No two indices i≠j can choose the same prime. Suppose p_i=p_j=p and e_i≤e_j. Take k distinct from i,j. Both x_i and x_k satisfy rule j, so are congruent mod p^{e_j}, hence mod p^{e_i}. But x_k satisfies rule i, so x_i must satisfy its selected prime-power condition, contradiction. Therefore the n co-singletons require n distinct primes. One of the two parity banks includes all co-singletons for every n. This proves the sharp prime-basis requirement n for the pair, and it is independent of using zero residues.

For prescribed witnessing prime powers p_i^{e_i}, each E_i has measure at most (p_i^{e_i}−1)/∏_j p_j^{e_j}: all j≠i fix named prime-power residues; i excludes one residue. If the E_i have equal measure, this bounds their total by n min_i(p_i^{e_i}−1)/∏ p_j^{e_j}. For squarefree q_T the construction attains that bound with k=min(p_i−1). Thus the geometry does not exclude exact conditional parity aliases, but it quantifies the thinness of their simplest realization. An absolute unconditioned escape lower bound would require a different argument.

## Three archival bridges

- [Dyadic sandwich/Ferrers divisor ladder](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/riemann-dyadic-sandwich-ferrers-divisor-ladder.md): the coordinate complement on a divisor board becomes the same Boolean inclusion test that realizes the carrier patterns.
- [THM-2500 finite-hole relative atoms](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/01-canon/theorems/THM-2500-finite-hole-relative-atoms-prime-rays-and-cover-bounds.md): a missing multiplicative incidence can force an actual new prime coordinate, not just a new label. The co-singleton witness above gives the exact analogous separation.
- [Sun 2-4-6-8 sieve audit](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/04-computation/sun_2468_counterexample_thm4026.py): residue tests are necessary but don't supply a global arithmetic witness. Here actual residue cylinders are exact locally, while the delayed multiplicity from harmonic limits remains unproved.

The sharp basis is n primes, not exponentially many primes. The mark count remains exponential because each subset is a different divisor.
