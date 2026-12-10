# Erdős #25: pack whole sieve blocks on shared prime coordinates

2026-12-10. **Status: proved** a Haar covering test, its dual obstruction, and a restricted delayed-density consequence. Not a proof of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) for arbitrary families.

Group the rules into blocks B. Let U_B be the undelayed union in block B, W_B its Haar mass, and S_B the primes used by its moduli. Choose nonnegative block weights λ_B with

    Σ_{B:p∈S_B} λ_B ≤ 1   for each prime p.

Then the survivor Haar mass S satisfies

    S ≤ exp(−Σ_B λ_B · [−log(1−W_B)]).

In particular if the weighted sum diverges, the delayed union has **ordinary density one**, with no need for independent blocks. If each prime is used by at most k blocks, the choice λ_B=1/k works; this bounds reuse of a prime by blocks, not by the individual rules inside them.

There is also a dual necessary condition. If S>0, one can assign nonnegative prices y_p to the primes so that

    Σ_p y_p ≤ −log S,       Σ_{p∈S_B} y_p ≥ −log(1−W_B) for every finite-prime block B.

Thus a positive survivor mass forces a single summable prime-price certificate for all the whole-block log masses. It is not a sufficient condition for positive survivor mass.

## 1. Count the misses at block level

Haar on the profinite integers is product measure over the p-adic coordinates. Write f_B=1_{U_B^c}; it depends only on S_B. Apply [Finner's product-space Hölder inequality](https://doi.org/10.1214/aop/1176989534) to any finite collection of finite-prime blocks:

    E Π_B f_B ≤ Π_B (E f_B^(1/λ_B))^λ_B
      = Π_B (1−W_B)^λ_B.

Omit λ=0 blocks. For completeness the inequality results from integrating one prime at a time: at that coordinate apply Hölder with exponents 1/λ_B to the factors depending on it, and a constant factor of the unused weight. Replace those factors with their sectional L^(1/λ_B) norms. These norms still depend only on the remaining specified coordinates, and successive integrations build the full norm. A whole block with infinite prime support can be treated first by a finite rule prefix within it and then by monotone convergence, preserving the packing constraints throughout. Enlarge the finite set of blocks to prove the claimed bound. If a block alone has W_B=1 there is nothing to prove.

Haar mass one gives delayed ordinary density one: every fixed finite set of rules is eventually periodic with its undelayed Haar mass, these masses increase to one, and the full delayed hit count lies between that count and the full interval. This argument is uniform over simultaneous translates of a fixed sieve, since the finite periodic lower bounds are uniform.

## 2. The dual obstruction uses one set of prices

For a finite collection of finite-prime blocks the displayed packing is a finite linear program, with objective coefficients −log(1−W_B). Its dual minimizes Σ_p y_p subject to the block price inequalities. Every feasible packing has objective ≤−log S when S>0, so strong duality supplies prices of total cost at most −log S. Exhaust the countable collection of finite-prime blocks and pass to a coordinatewise convergent subsequence in [0,−log S]^primes, taking zero prices on unused primes in each finite stage. Each finite block inequality persists, and Fatou gives the same total cost. If desired include the finite prefixes of any infinite-prime block as additional tests; then the inequality for its full support follows from the prefix mass limit.

## 3. Why group before assigning the weights

Packing individual composite rules cannot by itself give divergence. Assign each such rule to its least prime p; m_i≥p² and the total assigned λ-weight at p is ≤1. Thus Σ_{m_i composite} λ_i/m_i≤Σ_p 1/p², and the analogous logarithmic objective also converges. The whole-block test bypasses that bottleneck by first measuring the union of all the composite rules in a block.

For example choose disjoint finite prime pools P_j with Σ_{p∈P_j}1/p between 1 and 2 and max_{p∈P_j}1/p tending to zero. In block j take all products of two distinct primes in P_j∪P_(j+1), with zero residue; if a product recurs in adjacent blocks, assign it once, keeping in block j all cross-pool pairs. The Haar event that at least one prime divides in each of those two pools then has mass bounded below by a positive constant. The block prime supports overlap in an entire pool, but each prime is used by at most two blocks. The packing proves density one for a family with **only composite moduli**. This simple witness is also accessible by separating even and odd blocks; the inequality itself does not require a coloring or pairwise-disjoint subfamilies.

A conditional version applies on an arbitrary fixed chart n=r mod D. In the coordinate n=r+Dk discard incompatible rules, and the rest become classes of modulus m_i/gcd(m_i,D) in k. If the grouped packing diverges in the reduced chart, the chart is fully hit in natural density by the same finite-prefix argument. If every chart modulo a fixed D either has this full-hit certificate or has a summable reciprocal sequence of reduced moduli, the full delayed sieve has its expected ordinary density. In the summable case the contribution of discarded tail rules among n≤X is at most 2X Σ_{tail}1/m_i (only m_i≤X can fire), and 1/m_i≤1/[m_i/gcd(m_i,D)]. Then add the finitely many chart limits.

This is a negative-overlap estimate for the **whole misses**, inspired by the recent [orthogonal cofactor comparison](https://github.com/eliottcassidy2000/math/commit/4ed73e5682faa908ea44a82aaf24bdceea1c3a18) and the historical [tournament block/complement decomposition](https://github.com/eliottcassidy2000/math/commit/54f9ed0597b40be88a8393452c94eeee89c3fa9c): do not charge a shared coordinate as independent repeatedly. The mathematical input is product Hölder, not a permanent or tournament identity. The certificate gives no useful log-density upper estimate in arbitrary charts with positive survivor mass and nonsummable rules.
