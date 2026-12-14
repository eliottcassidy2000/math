# Divisor energy gives an Erdős 25 density criterion without a support-size cap

Consider the [activated sieve in Erdős #25](https://erdosproblems.ai/problems/25) with one arbitrary residue class per distinct positive modulus m and finite activation time T_m≥m. For a finite subcollection R put
```
W(R) = Σ_(m∈R) 1/m,     A_d(R) = Σ_(m∈R,d|m) 1/m,
D(R) = Σ_(d≥2) φ(d) A_d(R)².
```
**Proved.** If the total reciprocal mass is finite, the avoidance set has natural density equal to its undelayed Haar mass, as usual. If it diverges and along an increasing exhaustion D(R)=o(W(R)²), the delayed avoidance set has natural density zero, for every choice of residues and of finite delays. There is no bound on prime incidence, exponents, or the number of prime factors of a modulus.

A weaker alternative also suffices: D(R)=O(W(R)²) along an exhaustion and for each fixed prime p the total Σ_(p|m)1/m is finite. Here the second moment only supplies a positive Haar hit fraction, which the tail zero–one law upgrades to full measure after deleting the rows that depend on each finite set of coordinates.

This extends the scope of the [bounded-support link criterion](https://github.com/eliottcassidy2000/math/blob/8b43581f152dab66d840098dcd1d401528b0d231/research/erdos25_overlapping_prime_supports_reciprocal_links_20261214.md) and offers a different test from [fractional prime-packet packing](https://github.com/eliottcassidy2000/math/blob/5b1a2f17db677543b49b36d3a1f5c8f55401358f/research/erdos25_natural_density_fractionally_overlapping_prime_packets_20261214.md). The tests are sufficient and are not equivalent in general. This does not settle unrestricted #25.

## Exact shared-divisor charge, independent of residues

The Haar hit count Z_R has expectation W(R). A joint hit of rows m,n has probability 0 if their residues are incompatible, and otherwise 1/lcm(m,n). Thus their covariance is at most (gcd(m,n)−1)/(mn), with equality for a compatible pair; the same inequality includes the diagonal. Use
```
gcd(m,n)−1 = Σ_(d|m,d|n,d≥2) φ(d).
```
By rearranging the finite sum, Var Z_R≤D(R). In particular this bound is sharp as a variance functional over all residue assignments: the common zero assignment makes all joint compatibility tests true. Then Chebyshev gives Haar avoidance of this prefix at most D(R)/W(R)². After all its finite delays have passed, its integer survival count is periodic and has the same natural density. Taking the exhaustion yields the first divergent conclusion. In the summable case the activated tail count at cutoff X is bounded by 2X times the reciprocal tail, since only m≤X can contribute. This gives the asserted equality with undelayed Haar.

For the weaker hypothesis omit all rows involving the first j primes. The omitted reciprocal mass is finite for each fixed j, so W for the retained finite prefixes is asymptotic to the original W. Their D is no larger. Cauchy–Schwarz applied to Z yields a fixed positive lower bound, independent of j, for the Haar probability of a union of retained rows. The decreasing intersection of these unions is a tail event of the independent prime coordinates: for any finite set of primes it can be defined by sufficiently late unions, none using those primes. Its measure is therefore one by the Kolmogorov zero–one law. This forces the full Haar union to have measure one; finite periodic prefixes then force the integer conclusion as before. A fixed bounded prime core may instead be read first, applying the respective test separately to the compatible outside moduli in every core class, with multiplicity.

## An arithmetic example with all bounded-support truncations summable

For each j choose k=k_j=max(2,floor(log log(j+16))) and a finite prime pool P_j; the pools are disjoint. Take its primes sufficiently large that max_(p∈P_j)1/p≤k^(-3), and take the reciprocal sum λ_j in [(k!)^(1/k),(k!)^(1/k)+k^(-3)]. Such finite pools exist by divergence of the prime harmonic sum, even after deleting all used primes. Use all products of exactly k distinct primes from this pool, with arbitrary residues and delays. The row mass per pool W_j is bounded above and below by absolute positive constants: k! W_j / λ_j^k is the probability of no repeated letter in k independent draws with atom masses (1/p)/λ_j, and the union bound for collisions gives ≥1−binom(k,2) max(1/p)/λ_j.

Fix a divisor d supported on r≥1 primes of a pool. Its load satisfies A_d≤d^(-1) λ_j^(k−r)/(k−r)!, and no nontrivial d lies in two pools. Since Σ_(d formed by r primes)1/d≤λ_j^r/r!, the energy per pool is at most
```
Σ_(r=1)^k λ_j^r/r! · [λ_j^(k−r)/(k−r)!]²
≤ [λ_j^k/k!]² exp(k²/λ_j) = exp(O(k)).
```
Here λ_j≳k, so the energy of the first J entire pools is O(J (log(J+16))^K) for an absolute K, whereas W≈J. Hence the full delayed avoidance density is zero. Every fixed bound on the number of prime factors keeps only finitely many pools and only finitely many rows. The argument has not extracted an already-divergent bounded-support subproblem. Pool independence can also be used after the within-pool variance test; the global divisor criterion itself does not require a partition.

For a reusable quick test when all row moduli have at most τ₀ divisors, if sup_(d≥2) d Σ_(d|m)1/m≤K, then D(R)≤K(τ₀−1) W(R), since φ(d)≤d. The direct D criterion can be substantially smaller than bounding each possible link separately.
