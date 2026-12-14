# Erdős 25: countably many overlapping prime packets

For a system of one delayed residue class mod each selected m, allow any fixed activation time T_m≥m. Fix a finite core of primes. Assign each noncore row to one packet containing its outside prime support. Suppose:
- each packet P_j has finite overlap price K_j=∏_(p∈P_j)(1+p^(−1/2))/(1−p^(−1/2));
- sup K_j<∞, and every outside prime belongs to at most D packets, with D fixed.

Then the avoidance set has **natural density**, with no need for a finite coloring of the packet-intersection graph. The density equals Haar measure of the unactivated avoidance set. As in the [disjoint-packet theorem](https://github.com/eliottcassidy2000/math/blob/62593754d2021b18dffa8249b5a9350ded9c32ca/research/erdos25_natural_density_disjoint_prime_packets.md), it suffices that the core parts all divide one fixed B, or that the unbounded-core rows come from roots of finitely many fixed nonzero integer polynomials (more generally, a periodic null-tail condition at the core). This is a restricted result for [Erdős #25](https://www.erdosproblems.com/25).

## Keep the common prime address, but charge it fractionally

Condition on n≡a mod B. Compatible noncore rows have outside modulus u and one class of measure 1/u in the coordinate n=a+Bk. Any pure-core row compatible in this stratum gives eventual avoidance zero, so set it aside. Write W_j(a)=∑1/u for the rows assigned to packet j. As in the disjoint-packet proof, δ_j(a), the Haar union measure in that packet, satisfies
```
W_j(a)/(2 τ(B) K_j) ≤ δ_j(a) ≤ W_j(a).
```
Indeed for u≤v the ratio of the intersection mass to 1/u is at most the symmetric kernel ∏p^(−|e_p−f_p|/2) on exponent vectors, since the upward weighted distance is at least half the full distance. Sum over the lattice, allowing at most τ(B) copies per outside modulus. The second-moment inequality gives the displayed lower bound. The comparison holds also for arbitrary subsets of rows and for infinite packets by finite exhaustion.

The new step is a product bound rather than a CRT equality. Choose a finite family of finite packet subunions. On the product of their prime-coordinate spaces, let f_j be the indicator of missing packet j and let θ_j>0 satisfy ∑_(j:p∈P_j) θ_j≤1 at each outside prime p. Repeated Hölder gives
```
E ∏ f_j ≤ ∏ (E f_j^(1/θ_j))^θ_j = ∏ (1−δ_j)^θ_j.
```
For clarity, integrate one prime at a time. At that prime, apply Hölder only to its incident functions with exponents 1/θ_j and pad the sum with the constant 1 if needed. For each incident function this replaces it by its L^(1/θ_j) norm in that coordinate. These successive norms have the same exponent for each fixed packet, so they combine into its full product norm. Nothing assumes that two overlapping packets have independent avoidance. In the bounded-occurrence theorem use θ_j=1/D. This is the [rational-frame screen](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-rational-anchor-phase-screens.md) distinction in a different form: condition on genuinely shared core data, and account for each other shared coordinate with a budget, not with fictitious independent copies.

## Density and a non-disjoint example

If ∑_j W_j(a)=∞, the uniform K_j bound implies ∑δ_j(a)=∞. The finite Hölder upper bounds can then be made arbitrarily small. Each finite family is eventually activated and has the stated periodic density, so the full avoidance set has density zero within this core class, and the corresponding Haar avoidance is zero. If ∑_j W_j(a)<∞, then the tail outside any growing finite family changes Haar measure by at most its W-tail. The conditional upper density of all its *activated* hits is at most (B+1) times the same tail, by counting at most X/(Bu)+1 terms per row through X, using u≤m≤X for an activated row. Thus both limits equal the common finite-cylinder limit. Average over the core classes. For unbounded core exponents truncate at a common depth; the discarded rows hit only the periodic neighborhoods of a fixed finite union of p-adic zero sets. Their measures tend to zero, so both the natural-density and Haar claims follow by squeezing. More generally, those periodic neighborhoods with masses tending to zero are precisely the null-tail assumption used.

For a class beyond disjoint packets, assign a distinct prime p_ij to every pair i<j with p_ij>2^(4(i+j)), and put it in packets i and j. Distribute the remaining primes into disjoint finite private groups Q_i with sums of p^(−1/2) between 1 and 2, possible since the excluded weighted sum is finite. Packet i comprises Q_i and its pair primes. Uniform price is bounded; each prime appears at most twice; every pair of packets intersects. Use all two-prime products from within each packet as rows, and also the singleton private-prime rows. No two distinct packets share a two-prime product. Any disjoint packet description for these moduli would have to merge all packets, because each pair of primes in a packet really occurs in a row and the packet intersection graph is complete. The merged packet has infinite price. The new theorem applies even with arbitrary residues and delays (indeed its avoidance density is zero since the remaining singleton reciprocal sum diverges).

The fractional inequality gives a nonuniform variant: allow distinct prices K_j and a feasible fractional address budget θ_j. In each fixed core stratum, if either ∑W_j is finite or ∑θ_j W_j/K_j diverges, that stratum has the expected natural density. No conclusion is claimed for the remaining intermediate case. In particular this does not cover unrestricted prime incidence in Erdős #25.
